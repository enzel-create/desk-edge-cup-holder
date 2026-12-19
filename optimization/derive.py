from fit import *
def readZones():
 s=[]
 for n in ['2D','3D']:
    q=np.load(D/('Arm_'+n+'.npz'));y,z=q['center'].T[-2:];w=q['vol'];a=q['states'][-4:].mean(0)
    out=[]
    for region in [(y<-50)&(z<-75),(y<-24)&(y>-50)&(z<-75),(y<-10)&(y>=-24)&(z<-74),(z<-75)&(y>=-10)&(y<=13),(z>-59)&(z<-20)&(y<-12),(z>-59)&(z<-20)&(y>=-12),(z<-62)&(y>=13),(z>=0)&(y>=2)]:
        out.append(float(np.average(a[region],weights=w[region])))
    s.append(out)
 return np.array(s)
def scores(tag,nm):
    both=[]
    for dat in ('2D','evolution'):
        d=np.load(D/f'{tag}_{nm}_{dat}.npz')
        x,y=d['center'].T[:2];y=y-CY
        i=np.rint(np.arctan2(abs(x),y)*9/(2*pi)).astype(int)
        if dat=='2D':w=d['thickness'];sense=d['score']*d['rho']
        else:w=d['vol'];sense=d['scores'][-4:].mean(0)*d['states'][-4:].mean(0)
        use=(np.hypot(x,y)>29.0) if nm=='Tray' else (y<43)
        scores=[np.average(sense[(i==j)&use],weights=w[(i==j)&use]) for j in range(5)]
        v=np.sqrt(np.array(scores))
        both.append((v-v[1:].min())/np.ptp(v[1:]))
    return np.array(both).clip(0,1)
def options(tag,rb,tb,frac=.45):
    out=[]
    for nm,(lo,hi),fix in [('Ring',rb,5.4),('Tray',tb,2.4)]:
        s=scores(tag,nm)
        v=(s[0]*frac+s[1]*(1-frac))
        a=np.round(lo+(hi-lo)*v,2);a[0]=fix
        print(nm,s.round(2),a,flush=True);out.append(a)
    return out
def config7(tag):
    assert tag=="S6"
    params=json.loads((ROOT/"inputs/search.json").read_text())
    a,b,c,p,bias,nw,body,skin,core,up,rlo,rhi,tlo,thi,rd,td,*more=params[tag]
    field=readZones()
    low=.48*field[0,4]+.52*field[1,4]
    high=.48*field[0,5]+.52*field[1,5]
    relief=round(b*(1-low)/.565,3);extend=round(c*(high-low)/.491,3)
    zones=json.loads((D/'zones.json').read_text())['zones']
    data=np.load(D/'Arm_3D.npz');x,y,z=data['center'].T;u=data['states'][-4:].mean(0);v=data['vol']
    radii=[]
    for station in zones[0]['t']:
        w=v*(z<-72.)*np.exp(-.5*((y-station)/6.)**2)
        share=[np.average(u,weights=w*(abs(x-s)<.7)) for s in np.arange(.69,6.91,1.38)]
        radii.append(round(float(np.clip(6.90-1.38*sum(share)+bias,3.,5.9))*5)/5)
    if tag in ['S5','S7']: radii=[7.1 if v>=5.7 else v for v in radii]
    zones[0].update(r=radii,rho=core)
    zones[1]['rho']=up
    if len(more)>0: zones[2]['rho']=more[0]
    if len(more)>1: zones[0]['nw']=more[1]
    base='F1' if tag.startswith('S') else 'K4'
    ring,tray=options(base,(rlo,rhi),(tlo,thi),.45)
    return dict(tag=tag,geom=[a,relief,extend,p]+more[2:3],zones=zones,body=body,wall=nw,skin=skin,ring=ring.tolist(),tray=tray.tolist(),profile=[[3,rd],[more[3] if len(more)>3 else 3,td]],root=6.,ramp=4.7,lift=.4)

if __name__=="__main__":
    result=config7("S6")
    ref=json.loads((ROOT/"reference/S6.json").read_text())
    assert json.loads(json.dumps(result))==ref, result
    print("S6 parameter match")
