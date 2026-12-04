"""Run HippUnfold on selected batches, one after another.

Default (no arguments) runs the batches still to do:  AD/3, CN/4, CN/6, then the whole MCI folder.

    python code/03_run_hippunfold.py                      # AD/3, CN/4, CN/6, MCI
    python code/03_run_hippunfold.py AD/5 CN/2            # any other batches
    python code/03_run_hippunfold.py MCI                  # a whole group folder (every batch inside it)
    python code/03_run_hippunfold.py --dry-run            # only print the commands
    python code/03_run_hippunfold.py --force              # rerun batches that already finished
    python code/03_run_hippunfold.py --gpu                # use the NVIDIA GPU for the nnU-Net step (much faster)

Input  (config.HIPPUNFOLD_INPUT_DIR):  <Group>/<batch>/sub-XXX/anat/sub-XXX_T1w.nii.gz   (one BIDS folder per batch)
Output (config.HIPPUNFOLD_DIRS[0]):    <Group>/<batch>/   - exactly where step 6 (06_collect_volumes.py) looks for it.
A log of each run is saved next to its output (hippunfold_run.log).

A batch is skipped when every participant in it already has both hemispheres' subfield maps in its output
folder, so the script can be restarted after an interruption. If one batch fails, the next one still runs;
a summary is printed at the end. Runs with Docker Desktop by default (config.HIPPUNFOLD_RUNNER); Docker must
be running. HippUnfold is slow (roughly tens of minutes per participant on a typical PC), so leave it running.
"""
import argparse
import datetime as dt
import json
import shutil
import subprocess
import sys
from pathlib import Path

import config as cfg

DEFAULT_BATCHES = ["AD/3", "CN/4", "CN/6", "MCI"]


def expand(spec):
    """'AD/3' -> [(AD, 3, input folder)];  'MCI' -> every batch folder inside MCI (or MCI itself if it holds sub-*)."""
    spec = spec.strip().strip("/\\").replace("\\", "/")
    group, _, batch = spec.partition("/")
    gdir = cfg.HIPPUNFOLD_INPUT_DIR / group
    if batch:
        return [(group, batch, gdir / batch)]
    if not gdir.is_dir():
        return [(group, "", gdir)]
    if any(p.is_dir() and p.name.startswith("sub-") for p in gdir.iterdir()):
        return [(group, "1", gdir)]          # group folder is itself a BIDS folder -> treat as batch 1
    batches = sorted((p for p in gdir.iterdir() if p.is_dir()), key=lambda p: (not p.name.isdigit(), p.name.zfill(4)))
    return [(group, p.name, p) for p in batches]


def subjects_in(bids):
    return sorted(p.name for p in bids.glob("sub-*") if p.is_dir() and any((p / "anat").glob("*_T1w.nii*")))


def finished(out, subjects):
    have = {f.name.split("_hemi-")[0] + f.name.split("_hemi-")[1][0]
            for f in out.rglob("*_hemi-*_desc-subfields*dseg.nii.gz")} if out.exists() else set()
    return all(f"{s}{h}" in have for s in subjects for h in "LR")


def command(bids, out, gpu=False):
    # --rerun-incomplete: safely resumes a batch that was stopped part-way
    args = ["participant", "--modality", "T1w", "-p", "--cores", str(cfg.HIPPUNFOLD_CORES), "--rerun-incomplete"]
    if gpu:
        args.append("--use-gpu")
    if cfg.HIPPUNFOLD_RUNNER == "docker":
        return ["docker", "run", "--rm", *(["--gpus", "all"] if gpu else []),
                "-v", f"{bids.resolve()}:/bids", "-v", f"{out.resolve()}:/output",
                cfg.HIPPUNFOLD_IMAGE, "/bids", "/output", *args]
    return ["hippunfold", str(bids.resolve()), str(out.resolve()), *args]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("batches", nargs="*", default=DEFAULT_BATCHES, help="e.g. AD/3 CN/4 MCI (default: %(default)s)")
    ap.add_argument("--dry-run", action="store_true", help="print the commands without running them")
    ap.add_argument("--force", action="store_true", help="rerun batches that already have complete outputs")
    ap.add_argument("--gpu", action="store_true", default=getattr(cfg, "HIPPUNFOLD_USE_GPU", False),
                    help="run nnU-Net inference on the NVIDIA GPU (needs Docker Desktop GPU support)")
    a = ap.parse_args(argv)

    exe = "docker" if cfg.HIPPUNFOLD_RUNNER == "docker" else "hippunfold"
    if not a.dry_run and shutil.which(exe) is None:
        sys.exit(f"'{exe}' was not found. Start Docker Desktop (or install HippUnfold), or set HIPPUNFOLD_RUNNER in config.py.")

    jobs = [j for spec in a.batches for j in expand(spec)]
    print(f"Input:  {cfg.HIPPUNFOLD_INPUT_DIR}\nOutput: {cfg.HIPPUNFOLD_DIRS[0]}\nBatches: "
          + ", ".join(f"{g}/{b}" for g, b, _ in jobs) + "\n")
    summary = []
    for group, batch, bids in jobs:
        name = f"{group}/{batch}" if batch else group
        if not bids.is_dir():
            summary.append((name, "SKIPPED - input folder not found: " + str(bids))); print(summary[-1][1]); continue
        subs = subjects_in(bids)
        if not subs:
            summary.append((name, "SKIPPED - no sub-*/anat/*_T1w.nii.gz in " + str(bids))); print(summary[-1][1]); continue
        out = cfg.HIPPUNFOLD_DIRS[0] / group / (batch or "1")
        if finished(out, subs) and not a.force:
            summary.append((name, f"already done ({len(subs)} participants)")); print(f"{name}: {summary[-1][1]}"); continue
        desc = bids / "dataset_description.json"     # BIDS needs this file; add a minimal one if missing
        if not desc.exists() and not a.dry_run:
            desc.write_text(json.dumps({"Name": f"BMEN600 {name}", "BIDSVersion": "1.8.0"}, indent=2))
        cmd = command(bids, out, a.gpu)
        print(f"=== {name}: {len(subs)} participants ({subs[0]} ... {subs[-1]})\n    {' '.join(cmd)}")
        if a.dry_run:
            summary.append((name, "dry run")); continue
        out.mkdir(parents=True, exist_ok=True)
        start = dt.datetime.now()
        with open(out / "hippunfold_run.log", "a", encoding="utf-8") as log:
            log.write(f"\n=== {start:%Y-%m-%d %H:%M} {' '.join(cmd)}\n"); log.flush()
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                    encoding="utf-8", errors="replace")
            for line in proc.stdout:
                sys.stdout.write(line); log.write(line)
            code = proc.wait()
        mins = (dt.datetime.now() - start).total_seconds() / 60
        ok = code == 0 and finished(out, subs)
        status = f"OK in {mins:.0f} min" if ok else (f"FAILED (exit code {code}) after {mins:.0f} min - see {out / 'hippunfold_run.log'}"
                                                      if code else f"finished but some outputs missing - see {out / 'hippunfold_run.log'}")
        summary.append((name, status)); print(f"=== {name}: {status}\n")

    print("\nSummary")
    for name, status in summary:
        print(f"  {name:8s} {status}")
    print("\nNext: visual QC (code/04_quality_control.md), then python code/06_collect_volumes.py  (reads every batch folder in", cfg.HIPPUNFOLD_DIRS[0], ")")


if __name__ == "__main__":
    main()
