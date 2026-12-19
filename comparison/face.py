from cases import *
def zero(v,h=1.95):
 s=Set(v,h)
 for ix in s.ix[:2]:
  top=ix[s.above[ix]];low=ix[s.below[ix]]
  off=max(0.,-s.delta[top].min()-s.delta[low].min())
  s.delta[low]+=off
 rows=[s.step(m) for m in [0,.75,1]]
 return rows[2][2],rows[2][3]-rows[0][3],rows[0][2]
def go(v):
 h=1.95;s=Set(v,h);o=np.load(f'st_{v}_{h}.npz');r=json.load(open(f're_{v}_{h}.json'))
 for j,(i,kind) in enumerate(s.tags):
  q=o[f'c{j}'][2]
  if j==1 and s.tags[0]==s.tags[1]:
   diff=max(abs(q-o['c0'][2]))
   if diff<1e-6:continue
  S,T,V,phi,G,dof,fac,DB,ids,tri,tid=prepare(i,kind,h,True)
  u=np.zeros(3*len(S));u[dof]=fac.solve((G@q)[dof]);del fac
  x,y,z,a,b,c=((DB@u[ids][:,:,None])[:,:,0]*phi[:,None]**2).T
  vm=np.sqrt(.5*((x-y)**2+(y-z)**2+(z-x)**2)+3*(a*a+b*b+c*c))
  assert abs(vm.max()-r[j]['stat'][2][0])<1e-5
  np.savez_compressed('v%d_%d.npz'%(v,j),S=S.astype('f'),T=tri.astype('i'),vm=vm[tid].astype('f'),peak=S[T[vm.argmax()]].mean(0))
  print(v,j,'mapped',len(vm),flush=True)
  gc.collect()
if __name__=='__main__':
 for v in map(int,sys.argv[1:]):
  try:go(v)
  except:traceback.print_exc()

