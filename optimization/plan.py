"""Q4 plane stress (ring) and Mindlin plate (tray). SIMP maps guide smooth design bands."""
import shapely as sh
import numpy as np, math, json, sys
from fit import *
from shapely.geometry import MultiLineString
from shapely.ops import polygonize
def section(m,z):
    arr=tm.intersections.mesh_plane(m,[0,0,1],[0,0,z])[:,:,:2].round(5).tolist()
    return list(polygonize(MultiLineString(arr)))

from scipy import sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
from pathlib import Path

def tensor(plate,h,t):
    E,nu=2200.,.35
    d=E/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]])
    nodes=np.array([[-1,-1],[1,-1],[1,1],[-1,1]])
    nd=3 if plate else 2
    b=np.zeros((4*nd,4*nd));s=b.copy()
    for a,g in [(-1/np.sqrt(3),.25),(1/np.sqrt(3),.25),(0,0)]:
        for y in ([a,-a] if g else [0.]):
            N=np.prod(1+nodes*[a,y],axis=1)*.25
            dx,dy=(nodes*(1+nodes[:,::-1]*[y,a])/(2*h)).T
            Bm=np.zeros((3,4*nd))
            Bm[0,nd-2::nd]=dx;Bm[1,nd-1::nd]=dy;Bm[2,nd-2::nd]=dy;Bm[2,nd-1::nd]=dx
            b+=Bm.T@d@Bm*h*h*g
            if plate:
                Bs=np.zeros((2,12));Bs[:,::3]=[dx,dy];Bs[0,1::3]=-N;Bs[1,2::3]=-N
                s+=Bs.T@Bs*E/(2*(1+nu))*5/6*h*h*(.018*g if g else .982)
    return (t[:,None,None]**3/12*b+t[:,None,None]*s) if plate else t[:,None,None]*b
def region(m,z):
    return max(section(m,z),key=lambda g:g.area if len(g.interiors)>0 else -1)
def grid(name,tag,feedback=None,h=.8,nstep=16):
    plate=name=='Tray';nd=3 if plate else 2
    m=mesh(cq.importers.importStep(str(D/tag/(name+'.step'))))
    dom=region(m,Z+2.56 if plate else 4.)
    x,y=np.meshgrid(np.arange(-60,60)+.5,np.arange(-62,78)+.5)
    c=np.c_[x.ravel(),y.ravel()]*h+[0,CY]
    c=c[sh.contains_xy(dom,*c.T)]
    x,y=c.T;rr=np.hypot(x,y-CY)
    if plate:
        edge=region(m,F+1.15)
        rim=sh.contains_xy(edge,x,y)
        rmp=json.loads((D/tag/'summary.json').read_text())['ramp']
        u=np.clip((rr-23.5)/rmp,0,1)
        t=np.where(rim,5.0,2.6+.6*u*u*(3-2*u))
        protect=(rr<23.5)|(abs(rr-30)<.8)
    else:
        t=np.full(len(c),7.4);protect=(y>-19.75)
    S,Q=np.unique((c[:,None,:]+h/2*np.array([[-1,-1],[1,-1],[1,1],[-1,1]])).reshape(-1,2).round(6),axis=0,return_inverse=True)
    Q=Q.reshape(-1,4);N=len(S);xx,yy=S.T
    ke=tensor(plate,h,t);ids=(Q[:,:,None]*nd+np.arange(nd)).reshape(len(Q),nd*4)
    rows=np.repeat(ids,4*nd,axis=1).ravel();cols=np.tile(ids,(1,4*nd)).ravel()
    bcs=np.zeros((N,nd),bool)
    forces=[]
    if not plate:
        bcs[np.hypot(abs(xx)-CX,yy-PIN)<2.19]=1
        for i in [-4,4,2,-2,0]:
            theta=i*2*pi/9;n=np.array([sin(theta),cos(theta)]);xy=S-[0,CY]
            mask=(np.abs(xy@n-A)<.64)&(abs(xy@np.array([n[1],-n[0]]))<7.)
            forces.append((mask[:,None]*5*n/mask.sum()).ravel())
    else:
        pts=np.array([(a+x,CY+y) for a in [-CX,CX] for x in (-4,0,4) for y in (-17,-12,-7,7,12,17)])
        dist=np.linalg.norm(S[:,None]-pts,axis=-1)
        # Update contact set from solved active bearing patches across both mixed orientations.
        if feedback:
            pressure=np.vstack([j['patch_N']['tray'] for side in feedback for k,j in side['cases'].items() if k!='empty'])
            hot=pressure.max(0)>.015
        else:hot=np.ones(len(pts),bool)
        bcs[dist[:,hot].min(1)<.9,0]=1
        band=(np.hypot(xx,yy-CY)>=29)&(np.hypot(xx,yy-CY)<31.7)
        X=np.c_[np.ones(N),xx,yy-CY]
        for uv in [[0,0],[0,-10],[-8,0],[8,0]]:
            wt=(X*band[:,None])@np.linalg.solve(X.T@(X*band[:,None]),[1,*uv])
            ff=np.zeros((N,3));ff[:,0]=-9.81*wt;forces.append(ff.ravel())
    loads=np.column_stack(forces)
    free=np.flatnonzero(~bcs.ravel())
    protect|=bcs[Q].any((1,2))|(np.abs(loads).sum(1).reshape(N,nd)[Q].sum((1,2))>0)
    tree=cKDTree(c);H=tree.sparse_distance_matrix(tree,2.25,output_type='coo_matrix').tocsr()
    H.data=2.25-H.data;H=sp.diags(1/H.sum(1).A.ravel())@H
    mirror=tree.query(c*[-1,1])[1];assert np.max(abs(c[mirror]-c*[-1,1]))<.005
    r=np.ones(len(t));hist=[]
    weights=np.ones(len(forces))
    if feedback:
        if plate:
            weights=np.array([1.,1.,1.,1.])
            for i,k in enumerate(['1000g','out10','left8','right8']):
                weights[i]=max(np.max(s['cases'][k]['patch_N']['tray']) for s in feedback)
        else:
            # Bias side push checks if global displacement uses up some clearance.
            tilt=max(abs(s['cases']['left8']['roll_deg']) for s in feedback)
            weights[2:4]*=1+min(1,80*np.deg2rad(tilt)/.283)
    frac=.88 if plate else .86
    for it in range(nstep+1):
        K=sp.coo_matrix(((ke*(.005+.995*r**3)[:,None,None]).ravel(),(rows,cols)),shape=(nd*N,nd*N)).tocsc()
        u=np.zeros_like(loads)
        u[free]=splu(K[free][:,free],permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.).solve(loads[free])
        comp=(loads*u).sum(0)
        if it==0:base=comp.copy()
        e=(u[ids]*(ke@u[ids])).sum(1)
        hist.append([it,r@t/t.sum(),np.average(comp/base,weights=weights),np.max(comp/base),*comp])
        s=H@(r*r*np.average(e/base,axis=1,weights=weights)/t)
        s=.5*(s+s[mirror])
        if it==nstep:break
        lim=max(frac,1-(it+1)*.012)*t.sum()
        lo,hi=0.,s.max()*500
        for j in range(50):
            mid=(lo+hi)/2
            trial=np.where(protect,1.,np.clip(r*np.sqrt(s/mid),np.maximum(.2,r-.10),np.minimum(1,r+.10)))
            if trial@t>lim:lo=mid
            else:hi=mid
        r=trial
    print(name,tag,len(c),'2D',hist[0],hist[-1],weights,flush=True)
    np.savez_compressed(D/f'{tag}_{name}_2D.npz',center=c,thickness=t,score=s,rho=r,history=np.array(hist),protect=protect,weights=weights)
    np.savetxt(D/f'{tag}_{name}_2D.csv',hist,delimiter=',',header='iter,fraction,normalized_work,max_ratio,'+('center,out,left,right' if plate else 'frontA,frontB,right,left,rear'),comments='')
if __name__=='__main__':
    k=sys.argv[1];fb=None if k=='K0' else [json.loads((D/f'{k}_current.json').read_text())]
    for nm in ['Ring','Tray']:grid(nm,k,fb)
