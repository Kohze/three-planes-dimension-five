"""Run every mathematical certificate and cross-check for the manuscript."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without -O")

folder = Path(__file__).parent.resolve()
tests = [
    "check_first.py",
    "check_second.py",
    "cover.py",
    "rank_four.py",
    "replay.py",
    "norms.py",
]
for name in tests:
    print("Running", name, flush=True)
    subprocess.run([sys.executable, "-B", name], check=True, cwd=folder)
print("All six programs passed.")
