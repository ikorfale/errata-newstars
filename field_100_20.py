"""Third field (plan #1067 follow-up, 15.12): 100,+20 (l~197, b~+7), r=6', 1.5' tiles, 3 h fetch budget.
Mid-density field between the empty high-latitude cap (150,+60) and the Kepler field. Frozen rules, no changes."""
import os, subprocess, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
env = dict(os.environ, NEWSTARS_TOTAL_TIMEOUT="600", NEWSTARS_READ_TIMEOUT="240", NEWSTARS_ATTEMPTS="2",
           NEWSTARS_FIELD_BUDGET="10800", PYTHONUNBUFFERED="1")
PY = os.path.expanduser("~board/venv/bin/python")  # system python3 has no astropy (job 1215 failed on import)
sys.exit(subprocess.call([PY if os.path.exists(PY) else sys.executable, "-m", "newstars.cli", "field", "--ra", "100", "--dec", "20",
                          "--radius-arcmin", "6", "--tile-arcmin", "1.5"], env=env))
