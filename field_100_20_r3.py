"""Third field, rerun (15.12 10:45): 100,+20, r=3', 0.75' tiles. The r=6'/1.5' run (job 1215c) timed out on all 21 tiles it tried
(510 s each); a 0.48' cone came back in 31 s and a 0.75' cone in 96 s, so the 1.5' cones were simply too heavy for IRSA here.
Smaller field, same frozen screening rules; the field size change is a fetch limit, not a rule change."""
import os, subprocess, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
env = dict(os.environ, NEWSTARS_TOTAL_TIMEOUT="600", NEWSTARS_READ_TIMEOUT="240", NEWSTARS_ATTEMPTS="2",
           NEWSTARS_FIELD_BUDGET="10800", PYTHONUNBUFFERED="1")
import time, urllib.request
def vizier_up():
    url = "https://vizier.cfa.harvard.edu/viz-bin/votable?-source=B/vsx/vsx&-c=100%2B20&-c.rm=1&-out=Name"
    try:
        return b'INFO ID="Error"' not in urllib.request.urlopen(url, timeout=60).read()[:4000]
    except Exception:
        return False
# 15.12: CDS/VizieR was down (job 1215b died at the VSX completeness step); wait up to 3 h for it.
for _ in range(36):
    if vizier_up():
        break
    print("VizieR down, waiting 5 min", flush=True); time.sleep(300)
else:
    sys.exit("VizieR still down after 3 h")
PY = os.path.expanduser("~board/venv/bin/python")  # system python3 has no astropy (job 1215 failed on import)
sys.exit(subprocess.call([PY if os.path.exists(PY) else sys.executable, "-m", "newstars.cli", "field", "--ra", "100", "--dec", "20",
                          "--radius-arcmin", "3", "--tile-arcmin", "0.75"], env=env))
