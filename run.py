"""Run from the project root with Python 3.10+ (numpy, pandas) and R (survey, foreign).
Supply CDC XPT files named in scripts/cohort.py in data/raw_2017_2020
(2017 to March 2020, P_ prefix) and data/raw (August 2021 to August 2023, _L suffix).
Usage: python run.py [path_to_prior_study]
Optional prior cohort comparison requires the masld-fib4-vcte-nhanes
v1.1.1 analysis directory with its NHANES inputs for scripts/02_build_cohort.py.
All generated data and estimates stay local. Use one directory per run.
"""
import sys
import subprocess
from pathlib import Path
root = Path(__file__).resolve().parent

def run(name, *args):
    executable = sys.executable if name.endswith(".py") else "Rscript"
    print("Running", name, flush=True)
    subprocess.run([executable, str(root / "scripts" / name), *args], cwd=root, check=True)

for script in ("cohort.py", "measurements.py", "validate_xpt.R", "capacity.R", "phenotypes.R",
               "sensitivity.R", "standardization.R"):
    run(script)
if len(sys.argv) > 1:
    run("overlap.py", str(Path(sys.argv[1]).resolve()))
run("paired.R")
run("band_capacity.R")
run("intervals.py")
run("verify.py")
