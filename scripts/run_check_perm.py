import os, sys, runpy
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import ROOT, TASK_DIR, SUBMISSION_DIR
os.O_NONBLOCK = 0
if not hasattr(os, 'O_NOFOLLOW'): os.O_NOFOLLOW = 0
sys.argv = ['check.py', str(SUBMISSION_DIR)]
runpy.run_path(str(TASK_DIR / 'check.py'), run_name='__main__')
