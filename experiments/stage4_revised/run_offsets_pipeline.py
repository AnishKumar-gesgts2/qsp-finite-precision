"""Revised Stage 4 item 4.10: one command for the whole offset study, from the Stage 2 library.

    .venv/Scripts/python.exe experiments/stage4_revised/run_offsets_pipeline.py [--workers 12]
Steps (each resumable; finished list chunks and cached derived lists are reused, delete them to recompute):
  1 offsets_lists.py            derived lists (laurent, single precision, padded, low amplitude, narrow gap)
  2 run_offsets.py              the sweep, aggregation, conversion check            (~2.5 min on 12 workers)
  3 fit_offsets.py              exponent fits with uncertainty                      (~6 s)
  4 make_offsets_tables.py      markdown tables
  5 diagnose_offsets_mechanism.py   near-zero-phase diagnostic (lead)
Reads data/phases/stage2 and results/stage2; writes only under results/stage4_revised/.
"""
import argparse
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args()
    steps = [['offsets_lists.py', '--workers', str(a.workers)], ['run_offsets.py', '--workers', str(a.workers)],
             ['fit_offsets.py'], ['make_offsets_tables.py'], ['diagnose_offsets_mechanism.py']]
    for s in steps:
        t0 = time.time()
        print('>>', ' '.join(s), flush=True)
        subprocess.run([sys.executable, str(HERE / s[0])] + s[1:], cwd=ROOT, check=True)
        print(f'   done in {time.time() - t0:.0f}s', flush=True)


if __name__ == '__main__':
    main()
