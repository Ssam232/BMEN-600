"""Total intracranial volume (TIV) for every participant with SynthSeg (FreeSurfer 7.4.1, Docker).

HippUnfold measures only the hippocampus, so the head-size covariate ("eTIV") comes from SynthSeg, run on the
same T1 scans. SynthSeg writes a "total intracranial" volume (mm^3) for each scan; this script turns that into
etiv.csv (Subject, ID, eTIV), which step 6 (06_collect_volumes.py) reads automatically.

Two ways to use this file
  In the project:   python code/run_synthseg.py            (paths from config.py; writes data/raw/etiv.csv)
  On its own:       put this file in the folder that holds your HippUnfold "input" folder
                    (e.g. Desktop\\hippunfold\\), put license.txt next to it, and double-click it
                    (or: python run_synthseg.py). Results go to synthseg\\etiv.csv next to it.

Options
  --threads 8        CPU threads for SynthSeg (default 8; ~2 min per scan)
  --gpu              use the NVIDIA GPU instead of the CPU (experimental in this image; CPU is the safe choice)
  --input PATH       folder holding the T1 scans (searched recursively for sub-XXX_T1w.nii.gz)
  --license PATH     FreeSurfer licence file (default: license.txt next to this script / in the work folder)
  --no-license       run without a licence file (only if a test run shows SynthSeg doesn't need one)
  --participants X   participant spreadsheet (ID, Subject, Group) used to label etiv.csv
  --dry-run          only show what would be copied and run
  --force            redo every scan, even ones already segmented
  --parse-only       skip SynthSeg; just rebuild etiv.csv from the volumes already written

What it does
  1. Finds every sub-XXX_T1w.nii.gz under the input folder (all <Group>/<batch> folders) and copies it once into
     <work>/input/ (skips files already there). Warns about duplicates and about participants with no scan.
  2. Runs SynthSeg in Docker only on scans that have no segmentation yet, so it can be stopped and restarted:
       docker run --rm -v <work>:/data -e FS_LICENSE=/data/license.txt freesurfer/freesurfer:7.4.1
              mri_synthseg --i /data/todo --o /data/output --vol /data/volumes/run_<time>.csv
              --resample /data/resampled --robust --threads 8 --cpu
     For QC open resampled/<ID>_T1w_resampled.nii.gz in ITK-SNAP with output/<ID>_T1w_synthseg.nii.gz on top.
  3. Reads every volumes/*.csv, takes the "total intracranial" column and writes etiv.csv; prints a summary
     and flags implausible values (outside 1,000-2,200 cm^3) to check visually.
Runs locally; nothing leaves your computer. Do not run it at the same time as HippUnfold (both need the CPU/RAM).
"""
import argparse
import csv
import datetime as dt
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
try:                                   # inside the BMEN-600 project
    sys.path.insert(0, str(HERE))
    import config as cfg
    STANDALONE = False
except ImportError:                    # copied somewhere on its own
    cfg = None
    STANDALONE = True

IMAGE = getattr(cfg, "SYNTHSEG_IMAGE", "freesurfer/freesurfer:7.4.1")
THREADS = getattr(cfg, "SYNTHSEG_THREADS", 8)
TIV_COLUMN = "total intracranial"
ID_RE = re.compile(r"(sub-[A-Za-z0-9]+)")
PLAUSIBLE_CM3 = (1000, 2200)


# --------------------------------------------------------------------------- paths
def default_paths():
    if STANDALONE:
        work = HERE / "synthseg"
        parts = sorted(p for d in (HERE, HERE.parent) for p in d.glob("*Participants*.xlsx")
                       if not p.name.startswith("~$"))
        return dict(input=HERE / "input", work=work, out=work / "etiv.csv",
                    participants=parts[-1] if parts else None)
    return dict(input=cfg.HIPPUNFOLD_INPUT_DIR, work=cfg.SYNTHSEG_DIR, out=cfg.ETIV_FILE,
                participants=cfg.PARTICIPANTS_FILE)


def participant_id(path):
    m = ID_RE.search(Path(path).name)
    return m.group(1) if m else None


# --------------------------------------------------------------------------- 1. gather scans
def gather(input_dir, work, dry_run=False):
    """Copy every sub-XXX_T1w.nii(.gz) under input_dir into work/input/<ID>_T1w.nii.gz (once)."""
    found = {}
    dups = []
    for f in sorted(Path(input_dir).rglob("sub-*_T1w.nii*")):
        if f.is_dir() or Path(work) in f.parents:
            continue
        pid = participant_id(f)
        if pid in found:
            dups.append((pid, found[pid], f))
            continue
        found[pid] = f
    dest = Path(work) / "input"
    copied = 0
    if not dry_run:
        dest.mkdir(parents=True, exist_ok=True)
    for pid, src in found.items():
        target = dest / f"{pid}_T1w{'.nii.gz' if src.name.endswith('.nii.gz') else '.nii'}"
        if target.exists() and target.stat().st_size == src.stat().st_size:
            continue
        copied += 1
        if not dry_run:
            shutil.copy2(src, target)
    for pid, first, other in dups:
        same = first.stat().st_size == other.stat().st_size
        print(f"  NOTE: {pid} appears twice ({'identical size' if same else 'DIFFERENT files - check which is right'}):"
              f"\n        using {first}\n        ignoring {other}")
    return found, copied


def load_participants(participants_file):
    if not participants_file or not Path(participants_file).exists():
        print("  (no participants spreadsheet found - IDs will be used as they are)")
        return None
    import pandas as pd
    p = pd.read_excel(participants_file, dtype=str)
    p.columns = [str(c).strip() for c in p.columns]
    p = p.dropna(subset=["ID"])
    p["ID"] = p["ID"].str.strip()
    return p


def check_against_participants(found, participants_file):
    """Return the participants table (or None) and print who has no scan / who is not in the sample."""
    p = load_participants(participants_file)
    if p is None:
        return None
    missing = sorted(set(p.ID) - set(found))
    extra = sorted(set(found) - set(p.ID))
    print(f"  {len(set(found) & set(p.ID))} of {len(p)} participants have a T1 scan")
    if missing:
        print(f"  NO SCAN FOUND for {len(missing)}: {', '.join(missing)}")
    if extra:
        print(f"  Not in the participant list (ignored in etiv.csv): {', '.join(extra)}")
    return p


# --------------------------------------------------------------------------- 2. run SynthSeg
def done_ids(work):
    return {participant_id(f) for f in (Path(work) / "output").glob("sub-*_synthseg.nii*")} - {None}


def run_synthseg(work, ids_todo, license_file, threads, gpu, dry_run, use_license=True):
    work = Path(work)
    todo = work / "todo"
    stamp = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    while (work / "volumes" / f"run_{stamp}.csv").exists():   # never overwrite an earlier run's volumes
        stamp += "b"
    cmd = ["docker", "run", "--rm", *(["--gpus", "all"] if gpu else []),
           "-v", f"{work.resolve()}:/data", *(["-e", "FS_LICENSE=/data/license.txt"] if use_license else []), IMAGE,
           "mri_synthseg", "--i", "/data/todo", "--o", "/data/output",
           "--vol", f"/data/volumes/run_{stamp}.csv", "--resample", "/data/resampled", "--robust", "--threads", str(threads),
           *([] if gpu else ["--cpu"])]
    print(f"\nSynthSeg on {len(ids_todo)} scan(s) - about {2 * len(ids_todo)} min on the CPU.\n  " + " ".join(cmd))
    if dry_run:
        return 0
    if use_license and license_file.resolve() != (work / "license.txt").resolve():
        shutil.copy2(license_file, work / "license.txt")
    if todo.exists():
        shutil.rmtree(todo)
    todo.mkdir(parents=True)
    for pid in ids_todo:
        src = next((work / "input").glob(f"{pid}_T1w.nii*"))
        shutil.copy2(src, todo / src.name)
    for sub in ("output", "volumes", "resampled"):     # resampled/ = scan on the same grid as the segmentation (QC)
        (work / sub).mkdir(exist_ok=True)
    start = dt.datetime.now()
    with open(work / "synthseg_run.log", "a", encoding="utf-8") as log:
        log.write(f"\n=== {start:%Y-%m-%d %H:%M} {' '.join(cmd)}\n")
        log.flush()
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                encoding="utf-8", errors="replace")
        for line in proc.stdout:
            sys.stdout.write(line)
            log.write(line)
        code = proc.wait()
    print(f"SynthSeg finished with exit code {code} after {(dt.datetime.now() - start).total_seconds() / 60:.0f} min"
          f" (log: {work / 'synthseg_run.log'})")
    if code == 0:
        shutil.rmtree(todo, ignore_errors=True)
    return code


# --------------------------------------------------------------------------- 3. etiv.csv
def read_tiv(work):
    """{ID: TIV in mm^3} from every SynthSeg volume CSV in work/ (later runs win)."""
    files = sorted((Path(work) / "volumes").glob("*.csv")) + sorted(Path(work).glob("volumes*.csv"))
    tiv = {}
    for f in sorted(files, key=lambda p: p.stat().st_mtime):
        with open(f, newline="", encoding="utf-8-sig") as fh:
            col = None
            for row in csv.reader(fh):
                if not row:
                    continue
                norm = [c.strip().lower() for c in row]
                if norm[0] == "subject":                 # header (may repeat when runs append)
                    col = norm.index(TIV_COLUMN) if TIV_COLUMN in norm else None
                    if col is None:
                        print(f"  WARNING: no '{TIV_COLUMN}' column in {f.name}: {row[:4]} ...")
                    continue
                pid = participant_id(row[0])
                if col is None or pid is None:
                    continue
                try:
                    tiv[pid] = float(row[col])
                except (ValueError, IndexError):
                    print(f"  WARNING: unreadable value for {pid} in {f.name}")
    return tiv


def write_etiv(tiv, participants, out):
    import pandas as pd
    e = pd.DataFrame({"ID": list(tiv), "eTIV": list(tiv.values())})
    if participants is not None:
        cols = [c for c in ["Subject", "ID", "Group"] if c in participants]
        e = participants[cols].merge(e, on="ID", how="left")
    else:
        e.insert(0, "Subject", e.ID)
    e["eTIV"] = e.eTIV.round(1)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    e[["Subject", "ID", "eTIV"]].to_csv(out, index=False)

    cm3 = e.eTIV / 1000
    print(f"\nTotal intracranial volume (SynthSeg) for {int(cm3.notna().sum())} of {len(e)} participants")
    if cm3.notna().any():
        print(f"  median {cm3.median():.0f} cm3, range {cm3.min():.0f}-{cm3.max():.0f} cm3")
    if "Group" in e:
        for g, x in e.groupby("Group").eTIV:
            if x.notna().any():
                sd = f" (SD {x.std() / 1000:.0f})" if x.notna().sum() > 1 else ""
                print(f"  {g:4s} n={int(x.notna().sum()):3d}  mean {x.mean() / 1000:.0f} cm3{sd}")
    miss = e.loc[e.eTIV.isna(), "ID"].tolist()
    if miss:
        print(f"  MISSING ({len(miss)}): {', '.join(miss)}")
    odd = e.loc[(cm3 < PLAUSIBLE_CM3[0]) | (cm3 > PLAUSIBLE_CM3[1]), "ID"].tolist()
    if odd:
        print(f"  CHECK VISUALLY (outside {PLAUSIBLE_CM3[0]}-{PLAUSIBLE_CM3[1]} cm3): {', '.join(odd)}")
    print(f"\nSaved {out}")
    if STANDALONE:
        print("Copy it into the project's data/raw/ folder; step 6 (06_collect_volumes.py) picks it up automatically.")
    return e


# --------------------------------------------------------------------------- main
class _Tee:
    """Copy everything printed to the console into a log file too."""
    def __init__(self, path):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        self.f = open(path, "a", encoding="utf-8")
        self.out = sys.stdout

    def write(self, text):
        self.out.write(text)
        self.f.write(text)
        self.f.flush()

    def flush(self):
        self.out.flush()
        self.f.flush()


def main(argv=None):
    d = default_paths()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", type=Path, default=d["input"], help="folder with the T1 scans (default: %(default)s)")
    ap.add_argument("--work", type=Path, default=d["work"], help="SynthSeg working folder (default: %(default)s)")
    ap.add_argument("--out", type=Path, default=d["out"], help="etiv.csv to write (default: %(default)s)")
    ap.add_argument("--participants", type=Path, default=d["participants"])
    ap.add_argument("--license", type=Path, default=None)
    ap.add_argument("--no-license", action="store_true", help="run without a FreeSurfer licence file "
                    "(mri_synthseg itself does not appear to check one; use if the licence is not needed)")
    ap.add_argument("--threads", type=int, default=THREADS)
    ap.add_argument("--gpu", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--parse-only", action="store_true")
    ap.add_argument("--allow-with-hippunfold", action="store_true", help="run even if a HippUnfold container is running")
    ap.add_argument("--console-log", type=Path, default=None, help="also save everything printed here to this file")
    a = ap.parse_args(argv)
    if a.console_log:
        sys.stdout = _Tee(a.console_log)
        print(f"\n===== {dt.datetime.now():%Y-%m-%d %H:%M} run_synthseg.py {' '.join(sys.argv[1:])}")

    print(f"Scans from: {a.input}\nWork folder: {a.work}\n")
    if not a.parse_only:
        if not a.input.is_dir():
            sys.exit(f"Input folder not found: {a.input}\n(use --input to point at the folder holding AD/CN/MCI)")
        found, copied = gather(a.input, a.work, a.dry_run)
        print(f"  {len(found)} T1 scans found, {copied} {'to copy' if a.dry_run else 'copied'} into {a.work / 'input'}")
        participants = check_against_participants(found, a.participants)
        if not found:
            sys.exit("No sub-XXX_T1w.nii.gz files found.")

        finished = done_ids(a.work) & set(read_tiv(a.work))      # segmented AND volume recorded
        todo = sorted(found) if a.force else sorted(set(found) - finished)
        if a.force and not a.dry_run:
            shutil.rmtree(a.work / "volumes", ignore_errors=True)
        if not todo:
            print("\nEvery scan already has a SynthSeg segmentation (use --force to redo).")
        else:
            lic = a.license or next((p for p in [HERE / "license.txt", a.work / "license.txt",
                                                  HERE.parent / "license.txt"] if p.exists()), None)
            if not a.dry_run:
                if not a.no_license and (lic is None or not Path(lic).exists()):
                    sys.exit("FreeSurfer licence not found. Get the free license.txt from "
                             "https://surfer.nmr.mgh.harvard.edu/registration.html and put it next to this script "
                             "(or pass --license PATH).")
                if shutil.which("docker") is None:
                    sys.exit("'docker' was not found. Start Docker Desktop and try again.")
                busy = subprocess.run(["docker", "ps", "-q", "--filter", "ancestor=khanlab/hippunfold:latest"],
                                      capture_output=True, text=True)
                if busy.returncode != 0:
                    sys.exit("Docker is not responding. Open Docker Desktop, wait for 'Engine running', and try again.")
                if busy.stdout.strip() and not a.allow_with_hippunfold:
                    sys.exit("HippUnfold is running right now. Let it finish first (both need the CPU and memory), "
                             "or add --allow-with-hippunfold.")
            code = run_synthseg(a.work, todo, Path(lic) if lic else a.work / "license.txt", a.threads, a.gpu,
                                a.dry_run, use_license=not a.no_license)
            if a.dry_run:
                return
            if code != 0:
                print("SynthSeg reported an error - see the log. Scans that finished are kept; rerun to continue.")
    else:
        participants = load_participants(a.participants)

    tiv = read_tiv(a.work)
    if not tiv:
        sys.exit(f"No SynthSeg volumes found in {a.work / 'volumes'} yet.")
    write_etiv(tiv, participants, a.out)


if __name__ == "__main__":
    try:
        main()
    finally:
        if STANDALONE and sys.platform == "win32" and sys.stdin and sys.stdin.isatty():
            input("\nPress Enter to close...")
