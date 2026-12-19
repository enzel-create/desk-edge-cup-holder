from fit import *
import fit
import trimesh as tr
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
def armdata(mm,cfg):
    raw=mm.vertices.copy()
    dy,dz=deform(raw[:,1]-18.5,raw[:,0]-38.15,cfg['geom'])
    raw[:,0]+=dz;raw[:,1]+=dy
    m=tr.Trimesh(raw,mm.faces.copy(),process=False)
    assert m.is_volume and m.body_count==1 and m.is_watertight and abs(m.bounds[0,2]+6.9)<1.e-5
    return m

def build():
    out=ROOT/"build"
    out.mkdir(exist_ok=True)
    cfg=json.loads((ROOT/"reference/S6.json").read_text())
    fit.RAMP=cfg["ramp"]
    for name,item in [("Ring",upper(cfg["ring"],cfg["root"],cfg["lift"],True)),("Tray",tray(cfg["tray"],.7)),("Catch",latch())]:
        assert item.val().isValid() and len(item.solids().vals())==1
        cq.exporters.export(item,str(out/(name+".step")))
        print(name,item.val().Volume())
    m=np.load(ROOT/"inputs/B4_arm.npz",allow_pickle=False)
    arm=armdata(tr.Trimesh(m["v"],m["f"],process=False),cfg)
    arm.apply_translation(-arm.bounds.mean(0))
    arm.apply_translation([0,0,-arm.bounds[0,2]])
    arm.export(out/"Arm.stl")
    print("Arm",arm.volume)
if __name__=="__main__":build()
