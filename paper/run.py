"""Offline rerun from the supplied Chicago inputs and spring station summaries."""
from pathlib import Path
import subprocess,sys
root=Path(__file__).resolve().parent
for file in ['analyze.py','stations.py','calibration.py','verify.py']:
    subprocess.run([sys.executable,str(root/file)],cwd=root,check=True)
