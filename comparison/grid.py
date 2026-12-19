from tracks import *
from scipy.ndimage import gaussian_filter,map_coordinates
import gmsh,time,hashlib
homes=['Cup_01','Cup_02','Cup_02_80','H80_VD','H80_P24','H80_R24','H80_P24S','H80_P24S','H80_B3','H80_B4']
labs=['Cup 01','Cup 02 H50','Cup 02 H80','VD','P24','R24','P24S','P24S 2P','B3','B4','Hybrid 64','M5 hybrid','M6 hybrid','M6 dual B4','M7 S6']
def route(v):
 if v<7:return v,v,v
 if v<10:return (7+2*(v-7),8+2*(v-7),8+2*(v-7))
 if v<=12:return (14,13,[13,15,16][v-10])
 return v+4,v+4,v+4
def spec(v):
 cx,cy,z,f,zt=[(17.5,-65,-65.5,-59.5,-17),(14.75,-63,-65.5,-62.3,-19.9),(14.75,-63,-75.5,-72.3,.3)][min(v,2)]
 return cx,cy,z,f,zt
def base(j,kind):
 if kind=='A':
  if j in (0,1,2):return 'A'+str(j)
  if j==3:return 'A2'
  if j in (4,5):return 'A'+str(j)
  if j in (11,12,13,17):return 'A9'
  if j==18:return 'A14'
  return 'A6'
 if j==0:return 'K0'
 return kind+str({1:1,15:11,16:12,17:12,18:14}.get(j,2))
def src(tag):
 n=int(tag[1:]);k=tag[0];name=dict(A='Arm',T='Tray',R='Ring',K='Basket')[k]
 if k=='A' and n>3:return O/homes[min(n,6)]/'CAD'/('Arm_'+homes[min(n,6)][4:]+'.step')
 if n>=11:return O/({11:'H80_B4_S23_S26/opt/M5',12:'H80_M6/opt/K4',14:'H80_M7/opt/S6'}[n])/(name+'.step')
 return O/homes[n]/'CAD'/(name+'.step')
def mesh(tag,h):
 f=Path('mesh'+tag+str(h)+'.npz')
 if f.exists():
  with np.load(f) as l:return l['S'],l['T'],l['V']
 if tag in ('A9','A14'):
  S,T,V0=mesh('A6',h);x,y,z=S.T
  S[:,1:]+=np.stack(shift(y,z,'W39',x),1)
  if tag=='A14':S[:,1:]+=np.stack(deform(y,z,geo),1)
  for _ in range(65):
   q=S[T];A=q[:,1:]-q[:,:1];r=np.linalg.det(A)/6/V0
   if min(r)>.205:break
   if _==0:
    ff,cn=np.unique(np.sort(T[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3),1),axis=0,return_counts=True)
    free=np.ones(len(S),bool);free[ff[cn==1]]=False
   sel=r<.22;B=A[sel];J=T[sel]
   grad=np.cross(B[:,[1,2,0]],B[:,[2,0,1]])/(6*V0[sel,None,None])
   grad=np.concatenate([-grad.sum(1,keepdims=True),grad],1);grad[~free[J]]=0
   mul=(.24-r[sel])/(np.sum(grad**2,(1,2))+1e-12)
   np.add.at(S,J,grad*mul[:,None,None]*.7/np.bincount(J.ravel(),minlength=len(S))[J,None])
  V=np.linalg.det(S[T[:,1:]]-S[T[:,0:1]])/6
  print(tag,'min ratio',min(V/V0),flush=True)
 else:
  gm=gmsh;gm.initialize();gm.option.setNumber('General.Terminal',0);gm.model.add(tag)
  gm.model.occ.importShapes(str(src(tag)));gm.model.occ.synchronize()
  for k,v in [('Mesh.MeshSizeExtendFromBoundary',0),('Mesh.MeshSizeFromPoints',0),('Mesh.MeshSizeFromCurvature',0),('Mesh.Optimize',1),('Mesh.OptimizeThreshold',.46),('Mesh.Algorithm',6),('Mesh.Algorithm3D',1),('General.NumThreads',2)]:gm.option.setNumber(k,v)
  def size(dim,idx,x,y,z,lc):
   if tag[0]=='A':
    if -3<y<31 and -72<z<-62:return h*.52
    if y>-24 and (z>-24 or (y<6 and z<-54)):return h*.72
    return h
   if y>-24:return .62*h
   return .84*h
  gm.model.mesh.setSizeCallback(size);gm.model.mesh.generate(3)
  ids,xyz,_=gm.model.mesh.getNodes();raw=np.zeros((int(ids.max())+1,3));raw[ids]=xyz.reshape(-1,3)
  points=gm.model.mesh.getElementsByType(4)[1].astype(int);gm.finalize()
  idx,inv=np.unique(points,return_inverse=True);T=inv.reshape(-1,4);S=raw[idx];V=np.linalg.det(S[T[:,1:]]-S[T[:,:1]])/6
 print(tag,h,len(T),round(V.sum(),1),S.min(0).round(2),S.max(0).round(2),flush=True)
 assert V.min()>0
 np.savez(f,S=S,T=T,V=V);return S,T,V
def collect(v):
 l,r,b=route(v)
 return [(l,'A'),(r,'A')]+([(b,'K')] if v==0 else [(b,'R'),(b,'T')])
def nodes(j,kind,h):return mesh(base(j,kind),h)
def tracks(j,kind):
 a=np.load(f'gc{j}.npz')
 k=sorted(a.files,key=int)
 ix=0 if kind=='A'else (0 if j in (15,16) else 1 if j in (8,10,12,13) else 2)+int(kind=='T')
 return a[k[ix]]
def density(j,kind,h,S,T,V):
 name=f'phi{j}{kind}_{h}.npz';A=tracks(j,kind)
 if Path(name).exists():return np.load(name)['p'],A[:,5].sum()
 # Generate uniform arc-length samples, then compute the ratio of Gaussian-smoothed deposited and CAD volumes.
 a=A[:,:2];b=A[:,2:4];w=A[:,5];n=np.maximum(np.ceil(np.linalg.norm(b-a,axis=1)/.32).astype(int),1)
 idx=np.repeat(np.arange(len(A)),n);u=(np.arange(n.sum())-np.repeat(n.cumsum()-n,n)+.5)/n[idx]
 xy=a[idx]+(b-a)[idx]*u[:,None];zh=A[idx,4]-.1
 xy-=np.round((np.minimum(a.min(0),b.min(0))+np.maximum(a.max(0),b.max(0)))*.5,1)
 center=(S.min(0)+S.max(0))*.5
 if kind=='A':xyz=np.c_[S[:,0].max()-zh,xy[:,1]+center[1],xy[:,0]+center[2]]
 elif kind in ['K','R']:xyz=np.c_[xy[:,1]+center[0],-xy[:,0]+center[1],zh+S[:,2].min()]
 else:xyz=np.c_[xy+center[:2],zh+S[:,2].min()]
 q=S[T];x=q.mean(1);q=.552786405*x[:,None]+.447213595*q
 lo=S.min(0)-2.8;step=.44;shape=np.ceil((S.max(0)+3.-lo)/step).astype(int)
 def blur(x,y):
  ij=np.rint((x-lo)/step).astype(int)
  assert ij.min()>=0 and np.all(ij<shape),(j,kind,ij.min(0),ij.max(0),shape)
  a=np.bincount(np.ravel_multi_index(ij.T,shape),weights=y,minlength=int(np.prod(shape))).reshape(shape).astype('f')
  return gaussian_filter(a,.87/step)
 num=blur(xyz,(w/n)[idx]/.00124);den=blur(q.reshape(-1,3),np.repeat(V/4,4))
 p=map_coordinates(num/np.maximum(.003,den),((x-lo)/step).T,order=1).astype(float)
 l=0.;r=3.
 for _ in range(40):
  k=(l+r)/2;pp=np.clip(p*k,.055,1)
  if pp@V*.00124<w.sum():l=k
  else:r=k
 print('density',j,kind,round(w.sum(),3),round(k,3),round(pp@V*.00124,4),np.percentile(p,[5,50,95]).round(3),flush=True)
 assert abs(pp@V*.00124-w.sum())<.001,(pp@V*.00124,w.sum())
 np.savez(name,p=pp);return pp,w.sum()
if __name__=='__main__':
 for h in [1.95,2.5]:
  for v in range(15):
   for j,k in collect(v):
    s,t,V=nodes(j,k,h);density(j,k,h,s,t,V)

