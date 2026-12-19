"""Full solid tetrahedral comparison in the desk coordinate frame. Forces N, lengths mm."""
from fit import *
from scipy import sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
import gmsh as gm
import fem as fe
import json, time, csv

def meshfile(name,size,src=None,variant='ref'):
    out=D/f'{name}_{variant}_{size:g}.npz'
    if out.exists():
        f=np.load(out);return tuple(f[i] for i in ('S','T','V'))
    step=ROOT/'CAD'/('Ring_S26.step' if name=='Ring' else 'Tray_S23.step') if src is None else src
    gm.initialize();gm.option.setNumber('General.Terminal',0);gm.model.add(name)
    gm.model.occ.importShapes(str(step));gm.model.occ.synchronize()
    for k,v in [('Mesh.MeshSizeExtendFromBoundary',0),('Mesh.MeshSizeFromPoints',0),('Mesh.MeshSizeFromCurvature',0),('Mesh.Optimize',1),('Mesh.OptimizeThreshold',.4),('Mesh.Algorithm',6),('Mesh.Algorithm3D',1),('General.NumThreads',2)]:gm.option.setNumber(k,v)
    def density(dim,tag,x,y,z,h):
        if name=='Ring' and y>-26:return size*.68
        if name=='Tray' and abs(y-CY)<6 and abs(abs(x)-CX)<9:return size*.68
        return size
    gm.model.mesh.setSizeCallback(density)
    gm.model.mesh.generate(3)
    ids,xyz,_=gm.model.mesh.getNodes()
    raw=np.zeros((int(ids.max())+1,3));raw[ids]=xyz.reshape(-1,3)
    points=gm.model.mesh.getElementsByType(4)[1].astype(int)
    gm.finalize()
    idx,inv=np.unique(points,return_inverse=True);T=inv.reshape((-1,4));S=raw[idx];q=S[T]
    V=np.linalg.det(q[:,1:]-q[:,:1])/6
    print(name,variant,size,len(S),len(T),round(V.sum(),1),flush=True)
    assert V.min()>0
    np.savez(out,S=S,T=T,V=V)
    return S,T,V
def faceareas(S,T):
    f=T[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3)
    a,cnt=np.unique(np.sort(f,axis=1),axis=0,return_counts=True);a=a[cnt==1];u,v,w=S[a].swapaxes(0,1)
    ar=np.linalg.norm(np.cross(v-u,w-u),axis=1)/6
    return np.bincount(a.ravel(),weights=np.repeat(ar,3),minlength=len(S))
class Analysis:
    def __init__(self,name,size,src=None,variant='ref'):
        self.name=name;self.size=size
        S,T,V=self.S,self.T,self.V=meshfile(name,size,src,variant)
        self.xyz=S[T].mean(1)
        n=len(S);x,y,z=S.T;yy=y-CY;rr=np.hypot(x,yy)
        a=faceareas(S,T);bcs=np.zeros_like(S,bool);forces=[];c=[]
        def load(weight,vec,label):
            w=weight*a
            assert w.sum()>0
            forces.append((w[:,None]*np.array(vec)[None,:]/w.sum()).ravel());c.append(label)
        if name=='Ring':
            bore=np.hypot(abs(x)-CX,y-PIN)
            bcs[(bore<1.76)&(z>.6)&(z<7.4),:2]=True
            bcs[(y>-18)&((z<.31)|(z>7.69)),2]=1
            for ang,fn in [(-pi/9,'frontR'),(pi/9,'frontL'),(4*pi/9,'right'),(-4*pi/9,'left'),(0,'rear')]:
                if 'front' in fn:ang+=pi
                nx=sin(ang);ny=cos(ang)
                mask=(abs(x*nx+yy*ny-A)<.045)&(abs(x*ny-yy*nx)<7)&(z>1.55)&(z<6.45)
                load(mask,[5*nx,5*ny,0],fn)
            load((z>7.69)&(yy<-35)&(abs(x)<9),[0,0,-2.5],'rim_down')
        else:
            self.support=(z<Z+.001)&(abs(abs(x)-CX)<6.4)&(y>-83)&(y<-32)&(a>0)
            bcs[self.support,2]=True
            for xx,b in [(-CX,0),(-CX,1),(CX,1)]:
                idx=np.argmin((x-xx)**2+(y-CY+3.7)**2+(z-Z-1.2)**2)
                bcs[idx,b]=True
            band=(z>F-.01)&(z<F+.01)&(rr>=29)&(rr<31.7)
            for i,(dx,dy) in enumerate([(0,0),(0,-1),(-1,0),(1,0),(0,1)]):
                load(band*(1+.65*(x*dx+yy*dy)/np.maximum(rr,1)),[0,0,-9.81],['center','front','left','right','rear'][i])
        self.labels=c
        self.f=np.stack(forces,axis=1)
        self.bc=bcs.ravel()
        self.free=np.flatnonzero(~self.bc)
        self.area=a
        self.lock=((abs(self.f).max(1).reshape(-1,3).max(1)>1.e-10)|bcs.any(1))[T].any(1)
        _,self.DB,self.ids=fe.stiffness(S,T,V,np.ones(len(T)))
        E=fe.E;nu=.35;mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu))
        Dm=np.diag([2*mu]*3+[mu]*3);Dm[:3,:3]+=lam
        self.invD=np.linalg.inv(Dm)
        self.Ke=(self.DB.transpose(0,2,1)@self.invD@self.DB)*V[:,None,None]
        self.rows=np.repeat(self.ids,12,axis=1).ravel().astype('int32')
        self.cols=np.tile(self.ids,(1,12)).ravel().astype('int32')
    def matrix(self,rho):
        N=len(self.bc)
        return sp.coo_matrix(((self.Ke*rho[:,None,None]).ravel(),(self.rows,self.cols)),shape=(N,N)).tocsc()
    def factor(self,k,idx):
        return splu(k[idx][:,idx],permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options={'SymmetricMode':True})
    def solve(self,rho):
        k=self.matrix(rho);u=np.zeros_like(self.f);ix=self.free
        fac=self.factor(k,ix);u[ix]=fac.solve(self.f[ix]);del fac
        strain=self.DB@u[self.ids]
        e=(strain*(self.invD@strain)).sum(1)
        return (self.f*u).sum(0),e,u
    def metrics(self,rho,multi=False):
        comp,e,u=self.solve(rho)
        return self.evaluate(u,rho)
    def evaluate(self,u,rho):
        st=(self.DB@u[self.ids])*rho[:,None,None]
        x,y,z,a,b,c=st.transpose(1,0,2)
        vm=np.sqrt(.5*((x-y)**2+(y-z)**2+(z-x)**2)+3*(a*a+b*b+c*c))
        d=np.linalg.norm(u.reshape(-1,3,len(self.labels)),axis=1)
        def q(v,w,p):
            ix=np.argsort(v);j=np.searchsorted(np.cumsum(w[ix]),p*w.sum());return v[ix[j]]
        return {label:dict(work_Nmm=float(u[:,i]@self.f[:,i]),peak_mm=float(d[:,i].max()),vm995_MPa=float(q(vm[:,i],self.V,.995)),peak_MPa=float(vm[:,i].max()))for i,label in enumerate(self.labels)}
def optimize(name,size,end=.79,nsteps=13,tag='F1',load_w=None):
    t=time.time();p=Analysis(name,size,D/tag/(name+'.step'),tag);v=p.V;x,y,z=p.xyz.T;n=len(v)
    if tag in ['K4','F1']:
        from feedback import apply
        load_w=apply(p,tag)
    fix=p.lock.copy()
    if name=='Ring':
        fix|=(z<.9)|(z>7.1)|(y>-19)
    else:
        fix|=(z<Z+.48)|(z>F-1.12)|((abs(y-CY)<5)&(abs(abs(x)-CX)<8.25))
    rad=2.65
    tree=cKDTree(p.xyz)
    def weights(source):
        H=tree.sparse_distance_matrix(cKDTree(source),rad,output_type='coo_matrix').tocsr()
        H.data=(rad-H.data)
        return H
    H=weights(p.xyz)+weights(p.xyz*[-1,1,1])
    H=sp.diags(1/(H@v))@H@sp.diags(v)
    active=np.ones(n,bool);prev=None;hist=[];scores=[];states=[]
    print(name,'protected',v[fix].sum()/v.sum(),flush=True)
    for j in range(nsteps+1):
        comp,e,U=p.solve(np.where(active,1.,.008))
        if not j:
            start=comp.copy()
            (D/(tag+'_'+name+'homog.json')).write_text(json.dumps(p.evaluate(U,np.ones(n)),indent=1))
        sens=np.average(e/start,axis=1,weights=load_w)
        filtered=(H@(sens*active))/np.maximum(H@active,.01)
        avg=filtered if prev is None else .77*prev+.23*filtered
        prev=avg
        ratio=v@active/v.sum()
        target=max(end,1-.009*(j+1))
        order=np.argsort(np.where(fix,np.inf,avg*np.where(active,1.08,1.)))[::-1]
        trial=np.zeros(n,bool)
        trial[order[:np.searchsorted(np.cumsum(v[order]),target*v.sum())+1]]=True
        assert trial[fix].all()
        hist.append([j,ratio,float((comp/start).mean()),float((comp/start).max()),int((active&~trial).sum()),int((~active&trial).sum())])
        scores.append(avg);states.append(active.copy())
        print(name,j,np.round(hist[-1][1:4],4),hist[-1][4:],round(time.time()-t,1),flush=True)
        active=trial
    np.savez_compressed(D/(tag+'_'+name+'_evolution.npz'),center=p.xyz,vol=v,states=np.array(states),scores=np.array(scores),freeze=fix,history=hist)
    np.savetxt(D/(tag+'_'+name+'_history.csv'),np.array(hist),delimiter=',',header='step,volume,mean_C_ratio,max_C_ratio,next_removed,next_added',comments='')
