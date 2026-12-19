from solid import *
from scipy.special import softmax
from functools import lru_cache
def effective(nm,k,S,T,V,power=2):
    f=D/f'{k}_{nm}_shell.npz'
    if not f.exists():raise FileNotFoundError(f)
    data=np.load(f);ink=data['ink'];mass=float(data['mass']);c=data['center'];q=S[T];cen=q.mean(1)
    rho=([16,15] if k=='ref' else [a[1]for a in json.loads((D/k/'summary.json').read_text())['profile']])[int(nm=='Tray')]/100.
    a=np.zeros(len(q));sparse=np.zeros(len(q));strength=np.zeros(len(q))
    for i in range(4):
        x,y,z=(cen*.5527864045+q[:,i]*.4472135955-c).T
        px,py,h=(-y,x,2*(c[2]-.3)) if nm=='Ring' else (x,y,5.8)
        X=np.rint((px+60)*10).astype(int);Y=np.rint((py+50)*10).astype(int);L=np.clip(((z+h/2)*5).astype(int),0,len(ink)-1)
        skin=((ink[L,Y,X//8]>>(7-X%8))&1).astype(float)
        local=np.where((nm=='Ring')&(px<-h*0.-(tm_width(k)/2-23.8))&(abs(py)<23.),.45,rho)
        a+=skin/4;sparse+=(1-skin)*local/4;strength+=(1-skin)*local**power/4
    # Calibrate dense-path sampling to actual sliced grams.
    def st(q0):
        b=np.clip(a*q0+max(0,q0-1)*(1-a),0,1)
        return b
    lo,hi=0.,2.
    for _ in range(28):
        mid=.5*(lo+hi)
        f=st(mid);p=np.divide(sparse,1-a,out=np.full(len(a),rho),where=a<.9999)
        if ((f+(1-f)*p)@V)*.00124>mass:hi=mid
        else:lo=mid
    density=f+(1-f)*p
    eff=f+(1-f)*np.divide(strength,1-a,out=p**power,where=a<.9999)
    return eff,density,mass,mid
@lru_cache(None)
def tm_width(k):
    return tm.load_mesh(ROOT/'print/Ring_S26.stl' if k=='ref' else D/k/'Ring.stl').extents[1]
foot=[(x,CY+dy) for x in [-4.,0,4.] for dy in [-17.,-12.,-7.,7.,12.,17.]]
ear=[(x,y) for x in [-2.55,2.55] for y in [-17.2,-7.7]]
nt=len(foot);ne=len(ear);nc=nt+2*ne
def interp(S,x,y,z,kind):
    dx=S[:,0]-x;dy=S[:,1]-y
    ix=np.flatnonzero((abs(S[:,2]-z)<1.e-4)&(abs(dx)<4.4)&(abs(dy)<4.4))
    if kind=='foot':ix=ix[(abs(S[ix,1]-CY)>4.25)&(abs(S[ix,1]-CY)<21)]
    a=np.c_[dx[ix],dy[ix]]
    b=-.5*(a*a).sum(1)/(.94 if kind=='foot' else .72)**2
    for j in range(28):
        w=softmax(b);r=w@a
        if np.linalg.norm(r)<1e-9:break
        b-=a@np.linalg.solve((a.T*w)@a,r)
    assert np.linalg.norm(r)<1e-7,(x,y,z,r)
    p=np.zeros(len(S));p[ix]=w
    return p
def cup(S,T,dx,dy):
    x,y,z=S.T;y=y-CY;r=np.hypot(x,y)
    a=faceareas(S,T)*((abs(z-F)<.005)&(r>=29)&(r<31.7))
    m=np.array([np.ones_like(x),x,y])
    w=(a[:,None]*m.T)@np.linalg.solve((m*a)@m.T,[1.,dx,dy])
    assert min(w)>=-1e-12
    return w
def remove_modes(S,arm):
    x,y,z=S.T
    modes=np.column_stack([np.ones_like(z),(y+(-5 if arm else 55))/60,x/(10 if arm else 35)])
    ok=np.ones_like(S,bool)
    if arm:
        ok[np.argmin(x**2+(y-5.)**2+z**2),:2]=0
        ok[np.argmin(x*x+(y+15.)**2+(z+55)**2),0]=0
        points=[(0,0,0),(-4,25,-64),(5,-76,Z)]
    else:
        ok[np.argmax(y),:2]=0;ok[np.argmin(y),0]=0
        points=[(-24,-54,z.mean()),(24,-55,z.mean()),(0,-89,z.mean())]
    for xx,yy,zz in points:ok[np.argmin((x-xx)**2+(y-yy)**2+(z-zz)**2),2]=0
    return modes,np.flatnonzero(ok.ravel())
def apply(p,tag):
    samples=[json.loads((D/f'{tag}_current.json').read_text())]
    name=p.name
    W=p.S
    xx,yy,zz=W.T
    tray=name=='Tray'
    kind=name.lower()
    ref=[]
    forces=[];weights=[]; labels=[]
    for cx in (-CX,CX):
        if tray:
            for x,y in foot:ref.append(interp(W,cx+x,y,Z,'foot'))
        else:
            for h,sign in [(z0,1),(zz.max(),-1)]:
                for x,y in ear:ref.append(sign*interp(W,cx+x,y,h,'ear'))
    R=np.stack(ref,axis=1)
    rho,density,grams,cal=effective(name,tag,W,p.T,p.V)
    den=np.bincount(p.T.ravel(),weights=np.repeat(p.V*density/4,4),minlength=len(W))
    gravity=den/den.sum()*grams*.00981
    balance=np.vstack([np.ones_like(xx),xx,yy-CY])
    residual=[]
    for side,fs in enumerate(samples):
        for case in (['1000g','left8','right8','out10'] if tray else ['1000g','rim2p5']):
            f=R@np.array(fs['cases'][case]['patch_N'][kind])-gravity
            if tray:
                f-=9.81*cup(W,p.T,*dict(left8=(-8,0),right8=(8,0),out10=(0,-10)).get(case,(0,0)))
            elif case=='rim2p5':
                q=p.area*((zz>7.69)&(yy-CY<-35)&(abs(xx)<9))
                f-=2.5*q/q.sum()
            diff=balance@f
            residual.append(diff.tolist())
            # Coarser mesh has a slightly different center of mass. Correct its tiny residual wrench.
            f-=den*(balance.T@np.linalg.solve((balance*den)@balance.T,diff))
            assert np.abs(balance@f).max()<1e-7 and np.abs(diff).max()<.15
            g=np.zeros_like(W);g[:,2]=f
            forces.append(g.ravel());labels.append(f'{case}_{side}')
            weights.append(1. if tray else (1. if case=='rim2p5' else .11))
    (D/f'{tag}_{name}_feedback.json').write_text(json.dumps(dict(cases=labels,weights=weights,pre_correction=residual),indent=1))
    _,p.free=remove_modes(W,False)
    p.labels=labels;p.f=np.stack(forces,axis=1)
    print('Assembly field applied to',name,labels,'residual',np.abs(residual).max(),flush=True)
    return weights

if __name__=="__main__":
    for name,h,frac in [("Ring",1.42,.81),("Tray",1.28,.79)]:optimize(name,h,frac,22,"F1")
