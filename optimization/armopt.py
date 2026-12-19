from solid import *
from plan import tensor
from scipy.spatial import cKDTree
from scipy.sparse.linalg import splu
from scipy import sparse as sp
import shapely as sh
from shapely.ops import polygonize
from shapely.geometry import MultiLineString
L,R=[np.load(D/f'B4_{s}_loads.npz')for s in ['L','R']]
P=L['S'].copy();P[:,0]=abs(P[:,0])
cases=['empty','750g','1000g','偏载','向外','叠加','循环幅']
weights=np.array([.19,.12,.18,.17,.11,.12,.11])
def transfer(q):
    a,b=L['f'],R['f']
    f=(a+b)*.5
    f=np.column_stack([f[:,0],f[:,1],f[:,2],(a[:,3]+b[:,4])*.5,f[:,5],f[:,6],f[:,2]-f[:,0]])
    assert abs(f.sum(0)).max()<1e-6 and abs(P[:,1]@f).max()<1e-6
    dist,ids=cKDTree(q).query(P[:,-q.shape[1]:],k=10)
    w=1/np.maximum(dist,.16)**3;w/=w.sum(1)[:,None]
    y=q[ids,-2]-P[:,1,None];m=(y*w).sum(1);var=(w*(y-m[:,None])**2).sum(1)
    w*=1-m[:,None]*(y-m[:,None])/np.maximum(var[:,None],1.e-9)
    mat=sp.coo_matrix((w.ravel(),(ids.ravel(),np.repeat(np.arange(len(P)),10))),shape=(len(q),len(P))).tocsr()
    F=mat@f
    assert max(abs(F.sum(0)).max(),abs(q[:,-2]@F).max())<1.e-5
    return F
def opt(d3):
    if d3:
        dat=np.load(D/'Arm2.0_mesh.npz')
        S,T,V=dat['xp'],dat['T'],dat['vol'];xyz=S[T].mean(1)
        x,y,z=xyz.T
        _,DB,ids=fe.stiffness(S,T,V,np.ones(len(T)))
        nu=.35;mu=fe.E/(2*(1+nu));lam=fe.E*nu/((1+nu)*(1-2*nu))
        dm=np.diag([2*mu]*3+[mu]*3);dm[:3,:3]+=lam
        ke=(DB.transpose(0,2,1)@np.linalg.inv(dm)@DB)*V[:,None,None]
        nd=3;L0=12
        protect=(x>=6.1)|((y>2)&(z<-62))|((z>-15)&(y>-22))|((z>=-76.5)&(y<-35))
        bc=np.zeros(S.shape,bool);bc[S[:,0]<1e-7,0]=1
    else:
        # section of actual deformed solid at 5.45mm from midplane, outside socket
        m=tm.Trimesh(L['S'],L['T'][:,[0,1,2]],process=False)
        tt=L['T'];fc=tt[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3)
        face,ct=np.unique(np.sort(fc,axis=1),axis=0,return_counts=True)
        m.faces=face[ct==1]
        seg=tm.intersections.mesh_plane(m,[1,0,0],[5.45,0,0])[:,:,1:].round(6)
        reg=max(polygonize(MultiLineString(seg.tolist())),key=lambda p:p.area)
        h=.64
        X,Y=np.meshgrid(np.arange(-86,50,h),np.arange(-95,16,h))
        xyz=np.c_[X.ravel(),Y.ravel()];xyz=xyz[sh.contains_xy(reg,*xyz.T)]
        y,z=xyz.T
        assert len(xyz)>6000,(len(xyz),reg.bounds)
        S,T=np.unique((xyz[:,None,:]+h/2*np.array([[-1,-1],[1,-1],[1,1],[-1,1]])).reshape(-1,2).round(5),axis=0,return_inverse=True)
        T=T.reshape(-1,4);t=np.full(len(T),13.8);t[(y<-4.8)&(y>-21.8)&(z>.3)&(z<8.4)]=3.9
        ke=tensor(False,h,t);V=t*h*h;nd=2;L0=8
        ids=(S.shape[1]*T[:,:,None]+np.arange(2)).reshape(-1,8)
        bc=np.zeros(S.shape,bool)
        protect=((y>2)&(z<-62))|((z>-15)&(y>-22))|((z>=-76.5)&(y<-35))
    bc[np.argmin((S[:,-2]-5)**2+S[:,-1]**2),-2]=1
    for y0,z0 in [(0.,0.),(-82.,-75.5)]:bc[np.argmin((S[:,-2]-y0)**2+(S[:,-1]-z0)**2),-1]=1
    free=np.flatnonzero(~bc.ravel())
    f=np.zeros((nd*len(S),len(weights)));f[nd-1::nd,:]=transfer(S)*(.5 if d3 else 1.)
    protect|=(abs(f[nd-1::nd]).max(1)>.008)[T].any(1)
    rad=2.85 if d3 else 2.20;tree=cKDTree(xyz)
    def filt(coord):
        g=tree.sparse_distance_matrix(cKDTree(coord),rad,output_type='coo_matrix').tocsr();g.data=rad-g.data;return g
    H=filt(xyz)
    if d3:H+=filt(xyz*[-1,1,1])
    H=sp.diags(1/(H@V))@H@sp.diags(V)
    r=np.ones(len(T));ih=[];states=[];prev=None
    rows=np.repeat(ids,L0,axis=1).ravel().astype('i');cols=np.tile(ids,(1,L0)).ravel().astype('i')
    print('start',nd,len(T),V[protect].sum()/sum(V),flush=True)
    for j in range(23):
        eff=.008+.992*r**(1 if d3 else 3)
        K=sp.coo_matrix(((ke*eff[:,None,None]).ravel(),(rows,cols)),shape=(len(f),len(f))).tocsc()
        u=np.zeros_like(f);u[free]=splu(K[free][:,free],permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0).solve(f[free])
        c=(u*f).sum(0)
        if j==0:c0=c;assert min(c)>0
        e=(u[ids]*(ke@u[ids])).sum(1)
        w=weights*(1+10*np.maximum(c/c0-1,0));w/=w.sum()
        s=(e@(w/c0))/V
        if d3:
            s=(H@(s*r))/np.maximum(.01,H@r)
            if prev is not None:s=.58*prev+.42*s
            prev=s
            target=max(.69,1-.019*(j+1))
            order=np.argsort(np.where(protect,np.inf,s*(1+.045*r)))[::-1]
            trial=np.zeros_like(r);trial[order[:np.searchsorted(np.cumsum(V[order]),target*V.sum())+1]]=1
        else:
            s=H@(r*r*s)
            target=max(.78,1-.022*(j+1));lo=0;hi=s.max()*100
            for q in range(45):
                md=(lo+hi)/2
                trial=np.where(protect,1,np.clip(r*np.sqrt(s/md),np.maximum(.2,r-.12),np.minimum(1,r+.12)))
                if trial@V>target*V.sum():lo=md
                else:hi=md
        assert trial[protect].min()==1
        states.append(r.copy())
        ih.append([j,V@r/V.sum(),sum(trial<r),sum(trial>r),*(c/c0)])
        print(nd,j,np.round(ih[-1],4),flush=True)
        r=trial
    np.savez_compressed(D/f'Arm_{nd}D.npz',center=xyz,vol=V,states=states,history=ih,score=s,protect=protect)
    np.savetxt(D/f'Arm_{nd}D.csv',ih,delimiter=',',header='step,volume,cut,add,'+','.join(cases),comments='')
for dim in (False,True):opt(dim)
