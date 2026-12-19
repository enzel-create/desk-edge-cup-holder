from lib import *
from pathlib import Path
from collections import Counter,defaultdict
import sys
O=Path('geometry').resolve()
paths=['Cup_01/work/full','Cup_02/work/full','Cup_02_80/work/full','H80_VD/work/V','H80_P24/work/All','H80_R24/work/All','H80_P24S/work/All']+['H80_B4/work/'+k for k in ['recheck_2','recheck_6','b3_2','b3_6','W39','W39_six','center6']]+['H80_P24S/work/Refit','H80_B4_S23_S26/opt/M5/M5','H80_M6/opt/K4/K4','H80_M7/check/M6_Dual_B4_8','H80_M7/check/M7_S6']
def one(j):
 out=Path('gc%d.npz'%j)
 if out.exists() and j!=15:return
 f=O/paths[j]/'plate_1.gcode'
 D=defaultdict(list);W=Counter()
 for i,n,z,ft,g,w,p in movements(f):
  W[ft]+=g
  if 'Support' in ft or ft in ['Brim','Skirt','Wipe tower']:continue
  v=g/(len(p)-1)
  for (x,y),(u,h)in zip(p,p[1:]):D[i].append((x,y,u,h,z,v,ft=='Sparse infill'))
 t={str(k):np.asarray(v) for k,v in sorted(D.items())}
 print(j,paths[j],round(sum(W.values()),3),[(k,round(x[:,5].sum(),3),np.round(np.r_[x[:,[0,1]].min(0),x[:,[0,1,4]].max(0)],1).tolist())for k,x in t.items()],flush=True)
 np.savez(out,**t)
