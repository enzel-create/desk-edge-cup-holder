from loop import *
import scipy.linalg as sla
def princ(xx,yy,zz,xy,yz,xz):
 p=(xx+yy+zz)/3
 x=xx-p;y=yy-p;z=zz-p
 r=np.sqrt((x*x+y*y+z*z+2*(xy**2+yz**2+xz**2))/6).clip(1e-15)
 a=(x*y*z+2*xy*yz*xz-x*yz**2-y*xz**2-z*xy**2)/(2*r**3)
 return np.maximum(0,p+2*r*np.cos(np.arccos(a.clip(-1,1))/3))
def runstress(v,h):
 f=Path(f're_{v}_{h}.json')
 if f.exists():return
 t=time.time();s=Set(v,h);o=np.load(f'st_{v}_{h}.npz')
 ref=h==1.95;fc=[np.load(f'cy{v}_{m}_{h}.npz')for m in [1.,.75]] if ref else []
 out=[];mxerr=0
 # identical local parts can share factorization and stress recovery
 for j,(i,kind) in enumerate(s.tags):
  cf=lambda k:np.vstack([o['c'+str(k)][:83 if ref else 7],np.stack([o[f'hold{ix}_{k}']for ix in [0,1,2]]),*[q['c'+str(k)]for q in fc]])
  P=cf(j)
  if j==1 and s.tags[0]==s.tags[1] and np.max(abs(cf(0)-P))<1e-5:
   out.append(out[0]);continue
  S,T,V,phi,G,dof,fac,DB,ids,tri,tid=prepare(i,kind,h,True)
  def hi(a,vol=10.):
   ii=np.argsort(-a);w=V[ii];count=np.searchsorted(w.cumsum(),vol)
   return float((w[:count]@a[ii[:count]]+(vol-w[:count].sum())*a[ii[count]])/vol)
  def p995(a):
   ix=np.argsort(a);return float(a[ix[np.searchsorted(np.cumsum(V[ix]),.995*V.sum())]])
  U,ss,W=sla.svd(P,full_matrices=False)
  rank=int(sum(ss>1e-9));ft=W[:rank].T;am=(U[:,:rank]*ss[:rank]).T
  un=np.zeros((3*len(S),rank));rhs=G@ft
  for m in range(0,rank,14):un[dof,m:m+14]=fac.solve(rhs[dof,m:m+14])
  del fac
  st=np.empty((len(T),6,rank))
  for m in range(0,len(T),4000):
   sl=slice(m,m+4000);st[sl]=DB[sl]@un[ids[sl]]*phi[sl,None,None]**2
  del un,DB
  def stress(a):
   return (st.reshape(-1,rank)@am[:,a]).reshape(len(T),6,-1).transpose(1,0,2)
  stat=[];lim=86 if ref else 10
  for m in range(0,lim,10):
   tx=stress(slice(m,min(lim,m+10)));x,y,z,aa,b,c=tx
   vm=np.sqrt(.5*((x-y)**2+(y-z)**2+(z-x)**2)+3*(aa*aa+b*b+c*c))
   pp=princ(*tx)
   for l,(u,p) in enumerate(zip(vm.T,pp.T)):
    it=m+l;isref=it<7 or it>=lim-3 or it>=71
    if it==2 and ref:np.savez_compressed('face%d_%d.npz'%(v,j),S=S.astype('f'),T=tri.astype('i'),vm=u[tid].astype('f'),whole=u.astype('f'),peak=S[T[u.argmax()]].mean(0))
    stat.append([float(u.max()),float(p.max()),p995(u) if isref else 0,hi(u) if isref else 0])
  fat=[]
  for i0 in range(len(fc)):
   a0=lim+i0*76
   weights=np.diff(keep);w=np.r_[weights,0]+np.r_[0,weights];w=w/(2*(36500-1))
   cum=np.zeros(len(T));amp=0.
   for ix in range(0,len(keep),3):
    idx=slice(a0+ix*4,a0+min(len(keep),ix+3)*4);tx=stress(idx)
    q=princ(*tx).reshape(len(T),-1,4)
    cum+=q.max(2)**5.5@w[ix:ix+3]
    amp=max(amp,float(np.ptp(q,axis=2).max()/2))
   eq=cum**(1/5.5);fat.append([float(eq.max()),hi(eq,1),hi(eq),amp])
  out.append(dict(stat=stat,fat=fat,rank=rank,ne=len(T),grams=float(s.ps[j]['mass'])))
  del st,ids,G;gc.collect()
 print(v,h,round(time.time()-t,1),'s',np.round(np.max([p['stat'][2]for p in out],0),3),np.round(np.max([p['fat'][0]for p in out],0),3) if fc else '',flush=True)
 f.write_text(json.dumps(out))
if __name__=='__main__':
 for h in (1.95,2.5):
  for v in map(int,sys.argv[1:]):
   try:runstress(v,h)
   except:traceback.print_exc()

