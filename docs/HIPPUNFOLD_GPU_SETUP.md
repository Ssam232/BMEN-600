# Run HippUnfold on your GPU (Windows + Docker Desktop)

HippUnfold runs on the CPU by default. Its slowest step (the nnU-Net segmentation, `run_inference_nnunet`) can run on an
NVIDIA graphics card instead, which makes each participant noticeably faster. This guide also gives Docker more memory
and CPU so runs don't stall, while leaving enough for you to keep using the PC (e.g. QC in ITK-SNAP).

**You need:** Windows 10/11, an NVIDIA graphics card, Docker Desktop installed.
**Time:** about 10 minutes.
**How to use this guide:** open **PowerShell** (Start menu → type `PowerShell` → Enter). For each step, click the copy
button on the grey box, paste into PowerShell (right-click or Ctrl+V), press Enter, and compare with "You should see".

> ⚠️ Steps 3–5 restart Docker. **Any HippUnfold run in progress will stop.** Do this between runs. A stopped run can be
> resumed later (see step 8, `--rerun-incomplete`).

---

## Step 1 – Check the NVIDIA driver

```powershell
nvidia-smi
```

**You should see:** a table with your graphics card's name (e.g. `NVIDIA GeForce RTX 4070 SUPER`) and a `CUDA Version`.
**If you see** "nvidia-smi is not recognized": install the latest driver from the NVIDIA App / GeForce Experience
(or nvidia.com/drivers), restart, and try again.

---

## Step 2 – Update WSL (the Linux layer Docker runs on)

```powershell
wsl --update
```

**You should see:** "The most recent version of Windows Subsystem for Linux is already installed" or an update finishing.

---

## Step 3 – Give Docker more memory and CPU (automatic for your PC)

Copy the **whole** box at once. It looks at how much RAM and how many CPU threads your PC has, gives Docker most of it,
and keeps some back for Windows (about 30% of RAM, at least 6 GB, plus 2 CPU threads). Any existing settings file is
backed up first.

```powershell
$path    = "$env:USERPROFILE\.wslconfig"
$ramGB   = [math]::Floor((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory / 1GB)
$threads = (Get-CimInstance Win32_Processor | Measure-Object -Property NumberOfLogicalProcessors -Sum).Sum
$keepGB  = [math]::Max(6, [math]::Round($ramGB * 0.3))
$wslGB   = [math]::Max(4, $ramGB - $keepGB)
$wslCPU  = [math]::Max(2, $threads - 2)
if (Test-Path $path) { Copy-Item $path "$path.bak" -Force; "Old settings backed up to $path.bak" }
$cfg = @"
[wsl2]
# Docker gets most of the PC; the rest is kept for Windows and light use (QC, browser)
memory=${wslGB}GB
processors=$wslCPU
swap=8GB

[experimental]
# give unused memory back to Windows when nothing is running
autoMemoryReclaim=gradual
"@
Set-Content -Path $path -Value $cfg -Encoding ascii
"PC has $ramGB GB RAM and $threads CPU threads -> Docker gets $wslGB GB and $wslCPU threads"
Get-Content $path
```

**You should see:** a line like `PC has 31 GB RAM and 16 CPU threads -> Docker gets 22 GB and 14 threads`, then the
settings file printed out.

*If the PC still feels sluggish during runs later, open `C:\Users\<you>\.wslconfig` in Notepad, lower `memory=`
by 2 GB, save, and redo step 5.*

---

## Step 4 – Check Docker Desktop is using WSL 2

Open **Docker Desktop → Settings (gear icon) → General**. Find **"Choose Virtual Machine Manager (VMM)"** (older versions:
a checkbox "Use the WSL 2 based engine") and make sure it is set to **WSL 2**. Click **Apply & restart** if you changed it.

---

## Step 5 – Restart Docker so the new settings take effect

```powershell
wsl --shutdown
```

Then **quit Docker Desktop** (right-click its whale icon in the taskbar tray → Quit) and **open it again**. Wait until it
says *Engine running*. Then check the new memory:

```powershell
docker run --rm alpine free -g
```

**You should see:** a `Mem:` line whose first number (total) matches the GB from step 3 (give or take 1).

---

## Step 6 – Check Docker can use the graphics card

```powershell
docker run --rm -it --gpus=all nvcr.io/nvidia/k8s/cuda-sample:nbody nbody -gpu -benchmark
```

**You should see** (after a download the first time): your card's name, e.g.
`> Compute 8.9 CUDA device: [NVIDIA GeForce RTX 4070 SUPER]`, and a `GFLOP/s` number at the end.
Lines like `MapSMtoCores ... is undefined` or `"Ampere"` are harmless – ignore them.
**If you see** `could not select device driver "" with capabilities: [[gpu]]`: redo steps 2, 4 and 5, restart the PC,
and try again.

---

## Step 7 – Check HippUnfold itself can use the graphics card

HippUnfold keeps the segmentation software in its own environment inside the image, so this command finds it and tests
it. Copy it exactly (the doubled `''` quotes are intentional):

```powershell
docker run --rm --gpus all --entrypoint sh khanlab/hippunfold:latest -c 'for d in $(find / -path /proc -prune -o -type d -name torch -path \*site-packages/torch -print 2>/dev/null); do P=${d%/lib/python*}/bin/python; [ -x $P ] || continue; echo $P; $P -c ''import torch;ok=torch.cuda.is_available();print(torch.__version__, ok, torch.ones(10,device=torch.device(0)).sum().item() if ok else 0)''; done'
```

**You should see** (takes up to a minute) a few pairs of lines. **At least one** pair should end in `True 10.0`, e.g.:

```
/src/conda-envs/db80c6713810260c328cbbb8ae70176f_/bin/python
1.10.0 True 10.0
```

That is the environment HippUnfold uses for the segmentation step – your GPU works with it. Other pairs ending in
`False 0` (CPU-only versions used by other steps) are normal.
**If no line ends in `True 10.0`:** the GPU can't be used with this HippUnfold image – keep running on the CPU
(leave out the GPU flags in step 8).

---

## Step 8 – Run HippUnfold with the GPU

Add **two things** to your usual command:
- `--gpus all` right after `docker run` (lets the container see the graphics card)
- `--use-gpu` with the HippUnfold options (tells HippUnfold to use it)

Also recommended: `--rerun-incomplete` (safely resumes a run that was stopped) and `--cores 8` (with a GPU, 8 is a good
balance between speed and keeping the PC usable).

**Template** – change only the parts in CAPITALS:

```powershell
docker run -it --rm --gpus all --shm-size=8g -v "C:\Users\YOURNAME\Desktop:/data" khanlab/hippunfold:latest hippunfold /data/hippunfold/input/GROUP/BATCH /data/hippunfold/output/GROUP/BATCH participant --modality T1w --force_nnunet_model synthseg_v0.1 --use-gpu --rerun-incomplete --cores 8
```

**Example** (CN batch 6 then MCI batch 9, one after the other – paste both lines together):

```powershell
docker run -it --rm --gpus all --shm-size=8g -v "C:\Users\andul\Desktop:/data" khanlab/hippunfold:latest hippunfold /data/hippunfold/input/CN/6 /data/hippunfold/output/CN/6 participant --modality T1w --force_nnunet_model synthseg_v0.1 --use-gpu --rerun-incomplete --cores 8 ;
docker run -it --rm --gpus all --shm-size=8g -v "C:\Users\andul\Desktop:/data" khanlab/hippunfold:latest hippunfold /data/hippunfold/input/MCI/9 /data/hippunfold/output/MCI/9 participant --modality T1w --force_nnunet_model synthseg_v0.1 --use-gpu --rerun-incomplete --cores 8 ;
```

> ⚠️ There must be a **space** between the input path and the output path. `.../input/CN/6/data/hippunfold/output/CN/6`
> (no space) is a typo that breaks the run.

*Using the team's script instead? `python code/03_run_hippunfold.py --gpu` adds all of these flags for you.*

---

## Step 9 – Confirm the GPU is actually being used

While it runs, look for the `run_inference_nnunet` step in the scrolling text. Its `resources:` line should say
**`gpus=1`** (it said `gpus=0` before). You can also open **Task Manager → Performance → GPU**, click a graph title
and choose **Cuda** (or **Compute**): it should spike during that step.

---

## Quick fixes

| Problem | Fix |
|---|---|
| `nvidia-smi` not recognized | Install/update the NVIDIA driver, restart (step 1) |
| `could not select device driver "" with capabilities: [[gpu]]` | Steps 2, 4, 5, then restart the PC |
| Step 7 shows lines ending `not found` | Harmless (package folders, not environments) – look for the `True 10.0` line |
| Run still shows `gpus=0` | You missed `--use-gpu` (HippUnfold option) or `--gpus all` (after `docker run`) |
| HippUnfold errors right away about paths | Check the space between input and output paths, and that the input folder exists |
| PC laggy while running | Lower `--cores` (e.g. 6), pause Wallpaper Engine/Lively/games, or lower `memory=` (step 3 note) |
| "Killed" / out of memory | Lower `--cores`; each parallel job needs its own memory |
| Undo the memory settings | Delete `C:\Users\<you>\.wslconfig` (or rename `.wslconfig.bak` back), then step 5 |

**Never** run step 5 (`wsl --shutdown`) or restart Docker while a HippUnfold run is going unless you mean to stop it.
