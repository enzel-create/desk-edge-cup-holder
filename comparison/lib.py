import math,numpy as np, re
from scipy import sparse as sp
from scipy.special import gamma
from scipy.linalg import solve as sym,solve
from scipy.optimize import linprog
import json
E=2200.
def movements(file):
    x=y=0.;wid=.42;obj=0;feat='';n=0;z=0
    for l in open(file):
        if l.startswith('; CHANGE_LAYER'):n+=1
        elif l.startswith('; Z_HEIGHT:'):z=float(l.split(':')[-1])
        elif l.startswith('; start printing object, unique label id:'):obj=int(l.split(':')[-1])
        elif l.startswith('; stop printing object'):obj=0
        elif l.startswith('; FEATURE:'):feat=l.split(': ')[-1].strip()
        elif l.startswith('; LINE_WIDTH:'):wid=float(l.split(': ')[-1])
        elif obj and l.startswith(('G1 ','G2 ','G3 ')) and ('X' in l or 'Y' in l):
            a={k:float(v) for k,v in re.findall(r'([XYEIJ])([-0-9.]+)',l.split(';')[0])}
            u,v=a.get('X',x),a.get('Y',y)
            if a.get('E',0)>0:
                g=a['E']*math.pi*.875**2*.00124
                pts=[(x,y),(u,v)]
                if 'I' in a or 'J' in a:
                    ox,oy=x+a.get('I',0),y+a.get('J',0)
                    r=math.hypot(x-ox,y-oy);st=math.atan2(y-oy,x-ox);en=math.atan2(v-oy,u-ox)
                    d=1 if l[1]=='3' else -1;angle=(d*(en-st))%(2*math.pi)*d
                    k=math.ceil(abs(angle)*r/.16)+1
                    pts=[(ox+r*math.cos(st+angle*j/k),oy+r*math.sin(st+angle*j/k)) for j in range(k)]+[(u,v)]
                yield obj,n,z,feat,g,wid,pts
            x,y=u,v
def stiffness(S,T,vol,fr):
    n=len(S);x,y,z=S.T
    pts=S[T];center=pts.mean(1);J=pts[:,1:]-pts[:,:1];G=np.linalg.inv(J);G=np.concatenate([-G.sum(2,keepdims=True),G],axis=2)
    B=np.zeros((len(T),6,12))
    for j in range(3):B[:,j,j::3]=G[:,j,:]
    for j,(k,l) in enumerate([(0,1),(1,2),(0,2)]):
        B[:,j+3,k::3]=G[:,l,:];B[:,j+3,l::3]=G[:,k,:]
    nu=.35;mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu))
    D=np.diag([2*mu]*3+[mu]*3);D[:3,:3]+=lam
    DB=D@B
    row=T[:,:,None]*3+np.arange(3)
    ids=row.reshape(-1,12);data=(B.transpose(0,2,1)@DB)*(vol*fr)[:,None,None]
    K=sp.coo_matrix((data.ravel(),(np.repeat(ids,12,axis=1).ravel(),np.tile(ids,(1,12)).ravel())),shape=(3*n,3*n)).tocsc()
    del B,data,G
    return K,DB,ids
def shift(y,z,tag,x=0.):
    a,b,c,p,w=par[tag][:5]
    def clip(x):return np.clip(x,0.,1.)
    def smooth(x):
        s=clip(x);return s*s*(3-2*s)
    # Warp the outside of the vertical post linearly along its original straight edge.
    dy=-a*clip((-y-13.6)/4.4)*clip((-.15-z)/63.35)*smooth((z+75.5)/12)
    if int(tag[1:])>=10:dy*=smooth((y+35.)/9.)
    dz=-b*clip((-z-75.5)/15.4)*smooth((22.-y)/23.)
    dz-=c*smooth((y-6)/15)*smooth((33.5-y)/5.7)*smooth((-z-68)/7)
    dz+=p*smooth((y-3)/5)*smooth((17-y)/4)*smooth((z+67.9)/2)
    if isinstance(w,list) and len(w)==4:
        w0,t,u,r=w
        dz+=(w0+t*(y-24.6)-u*(y-24.6)**2-r*smooth((abs(x)-5.)/1.5))*smooth((y-18)/3.6)*smooth((31.5-y)/4.1)*smooth((z+68)/3)
        w=0
    if isinstance(w,list):
        # Linear slope follows bearing facet; smooth transitions outside the contact strip
        dz+=(w[0]+(w[1]-w[0])*clip((y-21.9)/5.45))*smooth((y-17.8)/4.1)*smooth((31.6-y)/4.25)*smooth((z+68)/3)
        w=0
    dz+=w*smooth((y-17.8)/3.8)*smooth((31.6-y)/7.6)*smooth((z+68)/3)
    if len(par[tag])>13:
        # Smooth backing under the free spring, between the crown and its shoulder
        d=par[tag][13]
        dz-=d*smooth((y-9.5)/6.)*smooth((29.-y)/6.)*smooth((-z-65.)/1.92)*smooth((z+70.65)/2.8)
    if len(par[tag])>14:
        dy-=par[tag][14]*smooth((y-16.7)/4.7)*smooth((32.4-y)/4.4)*smooth((z+72.)/4.8)*smooth((-z-55.)/4)
    if len(par[tag])>15:
        dy-=par[tag][15]*smooth((y-2.)/5.)*smooth((17.7-y)/5.8)*smooth((z+70.7)/3.5)*smooth((-z-55.)/4.)
        dz-=par[tag][16]*smooth((y+4)/11.)*smooth((26-y)/8.)*smooth((-z-68.2)/6.6)
    return dy,dz
def deform(y,z,g):
    a,b,c,p,*extra=g
    def sm(v):
        t=np.clip(v,0.,1.);return t*t*(3.-2*t)
    # Move material away from the neutral axis. Keep the inside chord and both sockets intact.
    belt=sm((-z-14.5)/13.)*sm((z+71.)/17.)*sm((y+36.)/10.)
    dy=-belt*sm((-y-7.6)/5.7)*(a+b*sm((y+18.6)/5.2))
    dz=c*sm((y+20.)/6.)*sm((-y-2.)/5.7)*(sm((z+39.)/15.)*sm((-z-14.5)/7.)-sm((-z-39.)/15.)*sm((z+70.)/14.))
    taper=sm((-z-59)/3) if extra else 1.
    dz+=p*sm((y-3.)/5.)*sm((17.-y)/4.)*sm((z+67.9)/2.)*taper
    if extra:
        dz+=extra[0]*sm((y-18)/3.6)*sm((31.5-y)/4.1)*sm((z+68)/3)*taper
    return dy,dz
def positive(Q,c,E,f):
    # A feasible active set fallback for large changes in initial seating.
    rng=np.random.default_rng(57)
    init=linprog(.25+rng.random(len(c)),A_eq=E,b_eq=f,bounds=(0,None),method='highs')
    assert init.success,init.message
    r=init.x;used=r>1e-11;d=len(f)
    for k in range(2400):
        j=np.flatnonzero(used)
        if np.linalg.matrix_rank(E[:,j])<d:
            for ix in np.flatnonzero(~used):
                if np.linalg.matrix_rank(E[:,np.r_[j,ix]])>np.linalg.matrix_rank(E[:,j]):
                    used[ix]=True;break
            continue
        H=np.block([[Q[np.ix_(j,j)],E[:,j].T],[E[:,j],np.zeros((d,d))]])
        s=solve(H,np.r_[-c[j],f],assume_a='sym',check_finite=False)
        target=s[:-d];a=s[-d:]
        if target.min()<-1.e-8:
            subset=target<-1.e-8
            frac=r[j[subset]]/(r[j[subset]]-target[subset]);b=frac.argmin()
            r[j]+=max(0,frac[b])*(target-r[j])
            h=j[subset][b];used[h]=False;r[h]=0;continue
        r[j]=target
        gap=Q@r+c+E.T@a
        if gap.min()<-1.e-8:used[gap.argmin()]=True
        else:
            assert abs(r@gap)<1e-5 and abs(E@r-f).max()<1e-5
            return r,a,gap,used,2000+k
    raise RuntimeError('seat contact')
def active(Q,c,E,f,used=None):
    n=len(c);d=len(f)
    if used is None:
        used=np.zeros(n,bool);used[::17]=True
        used[np.flatnonzero(abs(E[6:]).sum(0)>0)]=True
        used[c<-.275]=True
    else:used=used.copy()
    for i in range(1200):
        j=np.flatnonzero(used);r=np.zeros(n)
        H=np.block([[Q[np.ix_(j,j)],E[:,j].T],[E[:,j],-np.eye(d)*1e-10]])
        s=sym(H,np.r_[-c[j],f],assume_a='sym',check_finite=False)
        r[j]=s[:-d];a=s[-d:]
        if r.min()<-5.e-8:
            if i<24 and (r<-5e-8).sum()>4:
                fresh=used&(r>=-5e-8)
                if np.linalg.matrix_rank(E[:,fresh])==d:
                    used=fresh;continue
            used[r.argmin()]=False;continue
        gap=Q[:,j]@s[:-d]+c+E.T@a
        if gap.min()<-1.e-8:used[gap.argmin()]=True
        else:
            assert abs(r@gap)<1e-5 and abs(E@r-f).max()<1e-5
            return r,a,gap,used,i
    return positive(Q,c,E,f)
def power(alpha=.4,coeff=1343/111213/gamma(1.4)):
    # log quadrature of integral of (1-exp(-t/tau)) tau^alpha dlog(tau)
    h=.68;lt=np.arange(-34,37,h);tau=np.exp(lt)
    w=h*coeff*alpha/gamma(1-alpha)*np.exp(lt*alpha)
    x=np.geomspace(.01,365*86400,300)
    err=np.abs((-np.expm1(-x[:,None]/tau))@w/(coeff*x**alpha)-1)
    assert err.max()<1.e-4,err.max()
    return tau,w
par={'W39': [3.12, 1.85, 0.4, -0.0195, [0.023, 0.002, 0.0016, 0.0036], 4, 9, 44, -71.55, 19.85, 32.5, 1.5, 0, 0.37, 0.68, 1.12, 1.7]}
geo=[2.12, 1.598, 2.272, 0.039, 0.081]
