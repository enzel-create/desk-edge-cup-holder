from pathlib import Path
if not Path('gc0.npz').exists():
    raise SystemExit('Full analysis requires replication-15.zip. For this two-case bundle run python comparison/pair.py from the repository root.')
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS']:
 os.environ[key]='1'
from stress import ordinary,run,runstress
from face import go
from pathlib import Path
import runpy,shutil
for h in [1.95,2.5,1.6]:
 for v in (range(15) if h!=1.6 else [0,13,14]):
  ordinary(v,h)
  if h==1.95:
   for m in [1.,.75]:run(v,m)
  runstress(v,h)
  if h==1.95:
   go(v)
   if not Path('v%d_1.npz'%v).exists():shutil.copyfile('v%d_0.npz'%v,'v%d_1.npz'%v)
for name in ['summ','perturb','figures','curves']:runpy.run_module(name,run_name='__main__')

