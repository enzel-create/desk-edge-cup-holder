from cases import *
import scipy.linalg as ln
keep=[1,2,5,10,25,50,100,250,500,1000,2500,5000,7500,10000,15000,20000,25000,30000,36500]
def run(v,m,h=1.95,n=36500):
 file=Path(f'cy{v}_{m}_{h}.npz')
 if file.exists():return
 a=Set(v,h);tau,w=a.params
 lo=tau<.02;hi=tau>1e8;mid=~(lo|hi)
 tau=np.r_[np.average(tau[lo],weights=w[lo]),tau[mid],sum(w[hi])/sum(w[hi]/tau[hi])]
 w=np.r_[sum(w[lo]),w[mid],sum(w[hi])]
 x=4/tau;e=np.exp(-x);q=1.+np.expm1(-x)/x;t=x<1.e-4;q[t]=x[t]*(.5-x[t]/6+x[t]**2/24)
 p=-np.expm1(-x)-q;co=1+w@q
 n0=a.n;Q=a.Q;E=a.E
 H=np.zeros((len(tau),n0));cache=[None]*4
 ll=np.zeros((2,6));ll[:,0]=1;ll[0,1]=m
 b=ll@a.B.T;f=ll@a.F.T
 rows=[];C=[];err=0;st=time.time();reps=0;ix=None
 # The past state is continuous at loading and unloading. Only the compliant increment jumps.
 for k in range(1,n+1):
  take=k in keep;val=[]
  for stage in range(4):
   i=stage//2;hold=stage%2
   if hold:
    H*=e[:,None];H+=p[:,None]*last
   hist=w@H;c=b[i]+(a.delta+hist)/(co if hold else 1.)
   ck=cache[stage]
   if ck is not None:
    J,P,Pu,QJ,seed=ck
    values=Pu-P@c[J]
    rj=values[:len(J)];al=values[len(J):];last=QJ@rj+b[i]
    ok=rj.min()>-4.e-8 and (last+c-b[i]+al@E).min()>-1.e-8
   else:ok=False;seed=None
   if not ok:
    r,al,gap,used,it=active(Q,c,E,f[i],seed)
    J=np.flatnonzero(used);rj=r[J]
    QJ=np.ascontiguousarray(Q[:,J])
    K=np.block([[QJ[J],E[:,J].T],[E[:,J],-np.eye(a.m)*1e-10]])
    inv=ln.inv(K,check_finite=False)
    cache[stage]=(J,np.ascontiguousarray(inv[:,:len(J)]),inv[:,len(J):]@f[i],QJ,used)
    last=QJ@rj+b[i];reps+=1
   if hold:H+=q[:,None]*last
   if take:
    r=np.zeros(n0);r[J]=rj
    err=max(err,float(abs(E@r-f[i]).max()))
    val.append(r[a.below].sum());C.append(a.rect(r,ll[i]))
  if take:rows.append([k,*val])
  if k in (100,1000,10000,36500):print(v,m,k,round(time.time()-st,2),reps,round(val[1],4),err,flush=True)
 assert err<1e-5
 if n==36500:np.savez_compressed(file,rows=rows,err=err,**{'c'+str(i):np.array([cc[i]for cc in C])for i in range(len(a.ps))})
if __name__=='__main__':
 for v in map(int,sys.argv[1:]):
  for m in [1.,.75]:
   try:run(v,m)
   except:traceback.print_exc()

