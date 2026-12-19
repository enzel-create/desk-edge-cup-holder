from face import *
import csv
D=Path('tables');D.mkdir(exist_ok=True)
M=json.load(open('inputs.json'))['M']
idlist=['C01','C02','H80','VD','P24','R24','P24S','PS2','B3','B4','H64','M5','M6','G0','S6']
def code(i):return 'V%02d'%(i+1)
def lines(v):return [code(v),idlist[v],labs[v]]
results=[];gates=[];daily=[];grids=[];cycles=[];drops=[];stat=[];pressure=[];record=[];series=[]
for v in range(15):
 for h in [1.6,2.5,1.95]:
  if not Path(f're_{v}_{h}.json').exists():
   assert h==1.6;continue
  sol=np.load(f'st_{v}_{h}.npz');R=json.load(open(f're_{v}_{h}.json'))
  s=sol['rows'];t0,t1,t2=[sol['time'+str(k)] for k in range(3)]
  p=np.array([p['stat'] for p in R]);r=p.max(0)
  d0=s[2,3]-s[0,3];d96=t2[-1,3]-t0[-1,3]
  grids.append(lines(v)+[h,sum(u['ne'] for u in R),s[0,2],s[2,2],d0,d96,r[2,0],r[2,1],p[:2,2,2].max(),float(sol['err'])])
 for j,load in enumerate(['empty','750g','1kg','left8','right8','out10','rim2.5N']):
  stat.append(lines(v)+[load,*s[j,2:3],s[j,3],s[j,3]-s[0,3],*s[j,4:],*r[j],*p[:2,j,0],p[-1,j,0],p[-2,j,0]if v else None])
 for it,(a,b,c) in enumerate(zip(t0,t1,t2)):
  daily.append(lines(v)+[a[0],a[2],b[2],c[2],b[3]-a[3],c[3]-a[3],c[3]-t2[0,3],a[3]])
 series.append(np.array([q[3:]for q in daily if q[0]==code(v)]).tolist())
 for j,q in enumerate(sol['impact']):
  drops.append(lines(v)+list(q)+list(r[71+j])+[p[:2,71+j,3].max()])
 for j in range(4):
  for i in range(16):
   idx=7+j*16+i
   pressure.append(lines(v)+[['center','left','right','outer'][j],s[idx,1],s[idx,3]-s[0,3],s[idx,2],*r[idx,:2]])
 val=r[7:71,:2].reshape(4,16,2).max(2);init=r[0,:2].max()
 def threshold(th,c=False):
  y=np.r_[init,val[0]if c else val.max(0)]
  k=np.flatnonzero(y>=th)
  if len(k)==0:return None
  i=k[0];return 0. if not i else (i-1+(th-y[i-1])/(y[i]-y[i-1]))*.125
 zf,zd,ze=zero(v)
 gates.append(lines(v)+[threshold(11,True),*[threshold(u)for u in [8,11,15]],val[:,7].max(),ze,zf,zd])
 f=np.array([p['fat'] for p in R]).max(0)
 for k,m in enumerate([1.,.75]):
  a=np.load(f'cy{v}_{m}_1.95.npz');last=a['rows'][-1]
  for row in a['rows']:cycles.append(lines(v)+[m,*row,*f[k],float(a['err'])])
  if not k:end=last[2]
 mg=sum(float(o['grams'])for o in R)
 g,t=M[v][2:4]
 results.append(lines(v)+[M[v][1],g,t,mg,s[0,2],s[1,2],s[2,2],s[1,3]-s[0,3],d0,d96,t0[-1,2],t2[-1,2],r[2,0],r[2,1],p[:2,2,2].max(),r[2,3],f[0,0],f[0,1],f[0,2],end,threshold(11),9.81/d0,9.81/d0/mg,sol['impact'][5,2],r[76,3],(s[3:6,3]-s[0,3]).max(),r[3:6,0].max(),t0[-1,2]/s[0,2],t2[-1,3]-t2[0,3],s[2,3],t1[-1,3]-t0[-1,3],f[1,0],r[0,0]])
def save(f,head,rows):
 cols=['ID','key','configuration']+head.split()
 assert all(len(r)==len(cols)for r in rows),(f,len(cols),len(rows[0]))
 with (D/(f+'.csv')).open('w',encoding='utf-8-sig',newline='') as z:
  wr=csv.writer(z);wr.writerow(cols);wr.writerows(rows)
save('versions','scope slice_g slice_s installed_g N_empty N_750g N_1kg d750_mm d1_mm d96_mm empty96_N full96_N VM1_MPa s1_MPa armP995_MPa top10_MPa eq_MPa eq1_MPa eq10_MPa final_on_N line11_kg k_N_mm k_per_g drop80_N drop80_top10_MPa offset_dmax_mm offset_VM_MPa retention96 drift96_mm total_mm d750_96_mm eq750_MPa idleVM_MPa',results)
save('static','case lower_N total_mm net_mm left_N right_N top_N err_N maxVM_MPa maxPrincipal_MPa P995_MPa hot10_MPa leftVM_MPa rightVM_MPa pan_or_basketVM_MPa ringVM_MPa',stat)
save('grid','h_mm elements empty_N loaded_N net_mm net96_mm VM_MPa principal_MPa armP995_MPa err_N',grids)
save('hold','hours idle_N N750 N1000 net750_mm net1000_mm absolute_growth_mm idle_mm',daily)
save('sensitivity','center11kg envelope8kg envelope11kg envelope15kg max1kg_MPa interference_removed_empty_N interference_removed_1kg_N interference_removed_d1_mm',gates)
save('cycle','kg cycle N_start N_at4s N_removal N_at8s global_history_peak_MPa global_history_top1_MPa global_history_top10_MPa max_half_range_MPa balance',cycles)
save('drop','mass_kg h_mm F_N travel_mm vm_MPa s1_MPa P995_MPa hot10_MPa armhot10_MPa',drops)
save('load','case kg net_mm normal_N vm_MPa s1_MPa',pressure)
d=dict(rows=results,history=series,grid=grids,bounds=gates,stat=stat,drop=drops,cycle=cycles,pressure=pressure)
Path('data.json').write_text(json.dumps(d,default=float))
for r in results:print(r[1],*['%.3f'%r[i]if r[i]!=None else '>'for i in [6,7,9,11,12,15,17,19,21,23,25,26,27,32]])

