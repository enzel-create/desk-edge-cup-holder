from grid import *
from scipy.sparse.linalg import splu
from scipy.special import softmax
from scipy.spatial import ConvexHull
import gc,traceback
def surf(T):
 f=T[:,[[0,1,2],[0,1,3],[1,2,3],[0,2,3]]].reshape(-1,3)
 U,ix,c=np.unique(np.sort(f,1),axis=0,return_counts=True,return_index=True)
 return U[c==1],ix[c==1]//4
def prepare(j,kind,h,solve=False):
 file=Path(f'c_{j}{kind}_{h}.npz')
 if not solve and file.exists():
  with np.load(file) as a:return {u:a[u] for u in a.files}
 st=time.time()
 S,T,V=nodes(j,kind,h);phi,mass=density(j,kind,h,S,T,V)
 x,y,z=S.T;n=len(S);tri,tid=surf(T)
 edge=np.zeros(n,bool);edge[tri]=True
 cx,cy,zt,floor,seat=spec(j);arm=kind=='A'
 def patch(xx,yy,zz,mode):
  t=S[:,:2]-[xx,yy];ch=(abs(z-zz)<.003)&edge&(np.linalg.norm(t,axis=1)<5.55)
  if mode=='foot' and j!=0:ch&=(abs(y-cy)>3.8)
  if mode=='foot' and j==0:ch&=(y>-71.6)
  d=t[ch];a=-(d*d).sum(1)/2
  for it in range(45):
   w=softmax(a);g=w@d
   if np.linalg.norm(g)<1e-7:break
   a-=d@np.linalg.solve((d.T*w)@d+np.eye(2)*.0001,g)
  assert np.linalg.norm(g)<1e-5,(j,kind,xx,yy,zz,d[:3],g)
  t=np.zeros(n);t[ch]=w;return t
 # Three identical support conditions per component remove six rigid-body modes only.
 rigid=np.c_[np.ones(n),(y+40.)/60,x/20]
 keep=np.ones_like(S,bool)
 def near(px,py,pz):return np.argmin((x-px)**2+(y-py)**2+(z-pz)**2)
 anchors=[near(0,0,0),near(-5,25,-64),near(5,-76,zt)] if arm else [near(-24,-56,z.mean()),near(24,-56,z.mean()),near(0,-89,z.mean())]
 keep[anchors,2]=False;keep[anchors[0],:2]=False;keep[anchors[2],0]=False;dof=np.flatnonzero(keep.ravel())
 cols=[];lab=[];gap=[]
 def add(q,s,g=0.):cols.append(q);lab.append(s);gap.append(g)
 for shift0 in ([0.] if arm else [-cx,cx]):
  if kind!='R':
   for xx in [-3.8,0.,3.8]:
    for dy in ([-3.,3.,9.,15.] if j==0 else [-16.,-8.,8.,16.]):
     add(patch(xx+shift0,cy+dy,zt,'foot')*(-1 if arm else 1),'foot')
  if kind!='T':
   for u in [0,1]:
    level=(-17.55 if arm and j==0 else seat) if not u else ((-6.6 if not j else seat+8.1) if arm else z.max())
    for xx in [-2.45,2.45]:
     for yy in [-15.6,-8.45]:
      add(patch(xx+shift0,yy,level,'seat')*((-1 if arm else 1)*(1 if not u else -1)),['seat','roof'][u])
 if arm:
  for key,mask,sg in [('top',(abs(z)<.12)&(y>1.5),1.),('lower',(z>=-64.49)&(z<-63)&(y>6.05)&(y<29.9),-1.)]:
   pts=np.flatnonzero(mask&edge)
   grid=np.c_[np.rint(x[pts]/1.7),np.rint(y[pts]/1.15)]
   ix=np.argsort(sg*z[pts]);ids=pts[ix[np.unique(grid[ix],axis=0,return_index=True)[1]]]
   assert len(ids)>3
   for i in ids:
    t=np.zeros(n);t[i]=sg;add(t,key,z[i] if sg==1 else -64-z[i])
 nc=len(cols)
 w=np.bincount(T.ravel(),weights=np.repeat(V*phi*.00124/4,4),minlength=n)
 if arm:
  a=np.load(f'gc{j}.npz');key=sorted(a.files,key=int)
  for k,yy,zz in [(1 if len(key)==2 else (-4 if len(key)>6 else -3),39,-65.5),(-2,-11,4.3 if j==0 else 2.55 if j==1 else 12.05)]:
   m=.19834 if yy<0 and len(key)==2 else a[key[k]][:,5].sum()
   assert (.15<m<.3 if yy<0 else 2<m<3.5),(j,k,m)
   ok=(abs(y-yy)<8)&(abs(z-zz)<1.4)
   wt=np.exp(-((y[ok]-yy)**2+x[ok]**2)/16.)
   w[ok]+=m*wt/wt.sum()
 cols.append(-w*.00981)
 if kind in ('K','T'):
  # Shared ring of pressure inside every tray floor and away from the slot openings.
  r=np.hypot(x,y-cy);M=np.array([np.ones(n),x,y-cy])
  U=tri[(abs(z[tri]-floor)<.005).all(1)]
  l,m,b=S[U].transpose(1,0,2)
  areas=np.linalg.norm(np.cross(m-l,b-l),axis=1)/6
  a=np.bincount(U.ravel(),weights=np.repeat(areas,3),minlength=n)*((r>28.5)&(r<30.5))
  for dx,dy in [(0,0),(-8,0),(8,0),(0,-10)]:
   lam=(M.T*a[:,None])@np.linalg.solve((M*a)@M.T,[1.,dx,dy])
   assert lam.min()>-1e-7,(kind,dx,dy,lam.min(),a.sum())
   cols.append(-9.81*lam)
 if kind in ('R','K'):
  q=edge&(z>z[y<cy].max()-.22)&(y<cy-32)&(abs(x)<10.)
  assert q.sum()>2,(j,kind,'rim')
  cols.append(-2.5*q/q.sum())
 B=np.array(cols).T;R=rigid.T@B
 G=sp.csc_matrix((np.ones(n),(np.arange(n)*3+2,np.arange(n))),shape=(3*n,n))@sp.csc_matrix(B)
 K,DB,ids=stiffness(S,T,V,phi**2)
 fac=splu(K[dof][:,dof],permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options={'SymmetricMode':True})
 del K
 if solve:return S,T,V,phi,G,dof,fac,DB,ids,tri,tid
 H=G[dof];C=np.empty((G.shape[1],G.shape[1]))
 for a in range(0,len(C),18):
  ix=slice(a,a+18);C[:,ix]=H.T@fac.solve(H[:,ix].toarray())
 assert np.allclose(C,C.T,atol=1e-7)
 d=dict(A=(C+C.T)/2,E=R,delta=np.array(gap),lab=np.array(lab),mass=w.sum(),ne=len(T),hi=z.max())
 np.savez(file,**d)
 print(h,j,kind,n,nc,round(w.sum(),3),round(time.time()-st,2),flush=True)
 return d
if __name__=='__main__':
 for h in [1.95,2.5]:
  for v in [14,13,0,1,2,3,4,5,6,7,8,9,10,11,12]:
   for j,k in collect(v):
    try:prepare(j,k,h);gc.collect()
    except:traceback.print_exc()

