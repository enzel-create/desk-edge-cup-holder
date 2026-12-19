from part import *
from scipy.integrate import cumulative_trapezoid
class Set:
 def __init__(self,v,h):
  self.v=v;self.h=h;self.tags=collect(v);ps=self.ps=[prepare(*i,h)for i in self.tags]
  a,b=[len(i['lab'])for i in ps[:2]];n=a+b
  self.ix=[np.arange(a),np.arange(a,n)]+([np.r_[:20,a:a+20]] if v==0 else [np.r_[12:20,a+12:a+20],np.r_[:12,a:a+12]])
  self.n=n;self.below=np.r_[ps[0]['lab']=='lower',ps[1]['lab']=='lower'];self.above=np.r_[ps[0]['lab']=='top',ps[1]['lab']=='top']
  m=len(ps)*3;self.m=m
  Q=np.zeros((n,n));E=np.zeros((m,n));F=np.zeros((m,6));B=np.zeros((n,6));Y=np.zeros((6,n));Z=np.zeros((6,6))
  self.L=[];delta=np.r_[ps[0]['delta'],ps[1]['delta']]
  for start in [0,a]:
   delta[start+12:start+16]=.55 if v==0 else 0.
   delta[start+16:start+20]=( -6.6 if v==0 else -11.8 if v==1 else 8.4)-float(ps[2]['hi'])
  for i,(p,ix,(j,k))in enumerate(zip(ps,self.ix,self.tags)):
   l=len(ix);C=p['A'];R=p['E'];s=slice(i*3,i*3+3)
   cols={'A':[0],'T':[0,1,2,3,4],'K':list(range(6)),'R':[0,5]}[k];U=np.eye(6)[cols];self.L.append(U)
   Q[np.ix_(ix,ix)]+=C[:l,:l];E[s,ix]=R[:,:l]
   B[ix]+=C[:l,l:]@U;F[s]=-R[:,l:]@U
   Y[:,ix]+=U.T@C[l:,:l];Z+=U.T@C[l:,l:]@U
  self.Q,self.E,self.B,self.F,self.Y,self.Z,self.delta=Q,E,B,F,Y,Z,delta
  self.mass=sum(p['mass']for p in ps)
  self.params=power();self.err=0.;self.buffer={};self.reset()
 def reset(self):
  self.warm={};self.tm=0.;self.last=np.zeros(self.n+1);self.hist=np.zeros((len(self.params[0]),self.n+1))
 def rect(self,r,l):return [np.r_[r[ix],U@l] for ix,U in zip(self.ix,self.L)]
 def step(self,mass,case=1,rim=0.,dt=0.,dyn=False):
  key=mass if dyn else 'single'
  tau,w=self.params
  if dt>0:
   x=dt/tau;e=np.exp(-x);q=1.+np.expm1(-x)/x;t=x<1.e-4;q[t]=x[t]*(.5-x[t]/6+x[t]**2/24)
   p=-np.expm1(-x)-q
   self.hist*=e[:,None];self.hist+=p[:,None]*self.last
   co=1+w@q
  else:co=1.
  hist=w@self.hist if dt or self.tm else np.zeros(self.n+1)
  l=np.zeros(6);l[0]=1;l[case]=mass;l[5]=rim
  b=self.B@l;f=self.F@l;c=b+(self.delta+hist[:-1])/co
  seed=self.warm.get(key)
  r,al,gap,used,it=active(self.Q,c,self.E,f,seed)
  self.warm[key]=used
  self.r=r;self.l=l
  self.last[:-1]=gap-c-self.E.T@al+b
  self.last[-1]=self.Y[1]@r+self.Z[1]@l
  dis=co*(self.last[-1]-al@self.F[:,1]/9.81)+hist[-1]
  if dt:self.hist+=q[:,None]*self.last
  self.tm+=dt
  low=r[self.below].sum();top=r[self.above].sum()
  err=abs(top-low-self.mass*.00981-9.81*mass-2.5*rim);self.err=max(self.err,err)
  assert err<1.e-5
  left=r[self.ix[0]][self.below[self.ix[0]]].sum()
  return [self.tm/3600,mass,low,dis,left,low-left,top,err]
def ordinary(v,h):
 path=Path(f'st_{v}_{h}.npz')
 if path.exists():return
 a=Set(v,h);st=time.time()
 res={};T=np.unique(np.r_[0,np.geomspace(.02,345600,120),3600*np.array([.25,.5,1,2,4,8,12,24,48,72,96])])
 for j,m in enumerate([0,.75,1.]):
  a.reset();rows=[]
  for t in T:
   rows.append(a.step(m,dt=t-a.tm))
   if t==345600:
    for k,q in enumerate(a.rect(a.r,a.l)):res[f'hold{j}_{k}']=q
  res['time'+str(j)]=np.array(rows)
 a.reset();rows=[];cf=[]
 def record(m,i=1,r=0.):
  rows.append(a.step(m,i,r))
  cf.append(a.rect(a.r,a.l))
 for mass,i,r in [(0.,1,0),(.75,1,0),(1.,1,0),(1.,2,0),(1.,3,0),(1.,4,0),(1.,1,1)]:record(mass,i,r)
 for i in [1,2,3,4]:
  for mass in np.arange(.125,2.01,.125):record(mass,i)
 # Work and displacement curve. Stress response recovered at the corresponding load using the contact solution.
 impact=[]
 u=rows[0][3]
 ff=np.unique(np.r_[np.linspace(0,20,41),np.linspace(22,120,50),np.linspace(125,450,66)])
 dz=np.array([a.step(f/9.81)[3]-u for f in ff]);work=cumulative_trapezoid(ff,dz,initial=0)
 assert np.min(np.diff(dz))>0
 for m in [.75,1.]:
  for ht in [1.,5.,10.,20.,40.,80.]:
   b=work-m*9.81*(ht+dz);assert b[-1]>0
   id1=np.where(b>=0)[0][0]
   f=np.interp(0,b[id1-1:id1+1],ff[id1-1:id1+1])
   record(f/9.81)
   impact.append([m,ht,f,rows[-1][3]-u])
 res['impact']=np.array(impact);res['rows']=np.array(rows);res['err']=a.err
 for k in range(len(a.ps)):res['c'+str(k)]=np.array([r[k]for r in cf])
 np.savez(path,**res)
 print(v,h,'sec',round(time.time()-st,2),'mass',round(a.mass,2),'F',np.round(res['rows'][:3,2],3),'disp',round(rows[2][3]-u,4),'96hr',round(res['time2'][-1,3]-res['time0'][-1,3],4),'err',a.err,flush=True)
if __name__=='__main__':
 for h in (1.95,2.5):
  for v in [14,13,0,1,2,3,4,5,6,7,8,9,10,11,12]:
   try:ordinary(v,h)
   except:traceback.print_exc()

