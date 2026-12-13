"""Kepler field 291,+45, r=2.14', 0.75' tiles (27 tiles, 15 cached). Plan #1073.
13.12 16:30: per-tile progress on stderr, 10 min hard deadline per request, 2 tries,
2.5 h fetch budget, after which uncached tiles are skipped and counted in stages.json."""
import os, subprocess, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
env = dict(os.environ, NEWSTARS_TOTAL_TIMEOUT="600", NEWSTARS_READ_TIMEOUT="240", NEWSTARS_ATTEMPTS="2",
           NEWSTARS_FIELD_BUDGET="9000", PYTHONUNBUFFERED="1")
sys.exit(subprocess.call([sys.executable, "-m", "newstars.cli", "field", "--ra", "291", "--dec", "45",
                          "--radius-arcmin", "2.14286", "--tile-arcmin", "0.75"], env=env))
