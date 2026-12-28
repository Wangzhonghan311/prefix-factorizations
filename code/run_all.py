"""Run all checks from any directory. Compare stdout to checks/ in the bundle."""
from pathlib import Path
import os, subprocess, sys
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
base = Path(__file__).resolve().parent
env = dict(os.environ)
for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    env[var] = '1'
env.pop('PYTHONOPTIMIZE',None)
for name in ['verify','validate','truncation','rms','multilayer','rotations','crosscheck']:
    print('===',name,'===',flush=True)
    subprocess.run([sys.executable,'-B',str(base/(name+'.py'))],env=env,check=True)
print('All seven scripts passed.')
