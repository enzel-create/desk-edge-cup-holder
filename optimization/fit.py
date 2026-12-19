"""Parametric M7 ring, tray and catches. Assembly coordinates in mm."""
import json,sys
from pathlib import Path
import numpy as np, cadquery as cq, trimesh as tm
from math import pi,sin,cos
ROOT=Path(__file__).resolve().parent
D=ROOT/"work"
CX=14.75
CY=-63.
JAW=-65.5
Z=-75.5
F=Z+3.2
TOP=F+80+.20
PIN=-11.
def box(a,b,c,x=0,y=0,z=0):
    return cq.Workplane('XY',origin=(x,y,z)).box(a,b,c,centered=(True,True,False))
def cyl(r,h,x=0,y=0,z=0):
    return cq.Workplane('XY',origin=(x,y,z)).circle(r).extrude(h)
def mesh(s):
    v,f=s.val().copy(mesh=False).tessellate(.028,.14)
    m=tm.Trimesh([p.toTuple() for p in v],f,process=True);m.update_faces(m.nondegenerate_faces());m.remove_unreferenced_vertices();m.fix_normals()
    return m
def roundx(p,sel,r):
    es=[e for e in p.edges().vals() if sel(*e.Center().toTuple())]
    return p.newObject(es).fillet(r)

def latch():
    Z=JAW
    # 20.0 mm tall, horizontal side loading before dropping onto the rail.
    b=(cq.Workplane('YZ',origin=(-3.95,0,0)).polyline([(32.5,Z),(32.5,Z+10.5),(46.8,Z+10.5),(46.8,Z),
          (42.9,Z),(42.9,Z-9.5),(34.4,Z-9.5),(34.4,Z)]).close().extrude(7.9))
    b=roundx(b,lambda x,y,z:abs(x)<.01 and z>Z+9,1.6)
    b=roundx(b,lambda x,y,z:abs(x)<.01 and z<Z-9,.7)
    return b.faces('>X or <X').edges().chamfer(.4)
def nonagon(a,z,h,r):
    R=a/cos(pi/9)
    pts=[(R*sin((2*i+1)*pi/9),CY+R*cos((2*i+1)*pi/9)) for i in range(9)]
    return cq.Workplane('XY',origin=(0,0,z)).polyline([v for j,v in enumerate(pts) if j!=25]).close().extrude(h).edges('|Z').fillet(r)
A=36.0
B=31.75
r=3.
H=7.4
z0=TOP-7.6
GAP=.40
def shaped(dist,z,h,radius):
    axes=np.arange(9)*pi*2/9
    normal=np.column_stack([np.sin(axes),np.cos(axes)])
    dd=np.array(list(dist)+list(dist[1:])[::-1])
    pts=[tuple(np.linalg.solve(normal[[i,(i+1)%9]],dd[[i,(i+1)%9]])+[0,CY]) for i in range(9)]
    return cq.Workplane('XY',origin=(0,0,z)).polyline(pts).close().extrude(h).edges('|Z').fillet(radius)
def upper(widths=None,root=5.5,lift=.0,wide=False):
    s=nonagon(A+5.4,z0,H,15.4) if widths is None else shaped(A+np.array(widths),z0,H,15.4)
    for x in (-CX,CX):
        s=s.union(box(9.,36.,H,x,-23.5,z0).edges('|Z').fillet(2.0))
    for u,rf in [(CX-4.5,1.65),(CX+4.5,root)]:
        es=[e for e in s.edges('|Z').vals() if -31<e.Center().y<-16 and abs(abs(e.Center().x)-u)<.001]
        assert len(es)==2,(u,[(e.Center().toTuple()) for e in es])
        s=s.newObject(es).fillet(rf)
    s=s.cut(nonagon(A,z0-1,H+2,r))
    s=s.faces('>Z or <Z').edges().fillet(1.1)
    for x in (-CX,CX):
        if lift>0:
            p=box(6.52,12.40,lift+.18,x,-12.95,z0+H-.18).edges('|Z').fillet(.9)
            if wide:
                p=box(7.28,13.15,lift+.3,x,-12.85,z0+H-.30).edges('|Z').fillet(1.6)
                p=p.faces('>Z').edges().fillet(.14)
            s=s.union(p)
        s=s.cut(cyl(1.7,15,x,PIN,z0-1))
        for z1,ra,rb in [(z0,2.05,1.7),(z0+H+lift-.35,1.7,2.05)]:
            s=s.cut(cq.Solid.makeCone(ra,rb,.35,cq.Vector(x,PIN,z1),cq.Vector(0,0,1)))
    return s
LAND_R=23.5
RAMP=5.0
TNECK=2.6
def seat_relief():
    # A single coplanar central area spanning both lugs, then a tangent cubic blend.
    z=Z+TNECK
    a=LAND_R
    d=RAMP
    h=F-z
    sec=(cq.Workplane('XZ',origin=(0,CY,z)).moveTo(0,0).lineTo(a,0)
        .bezier([(a+d/3,0),(a+d*2/3,h),(a+d,h)],includeCurrent=True)
        .lineTo(a+d,3).lineTo(0,3).close())
    return sec.revolve(360,(0,0),(0,1))
def slots(s,g=GAP,rc=.55):
    for x in (-CX,CX):
        w=box(13.8+g,7+g,9,x,CY,Z-2).edges('|Z').fillet(rc)
        s=s.cut(w)
    es=[e for e in s.edges().vals() if abs(e.Center().z-Z)<1e-5 and abs(abs(e.Center().x)-CX)<7.3 and abs(e.Center().y-CY)<4.0]
    assert len(es)==16,len(es)
    return s.newObject(es).chamfer(.40)
def tray(widths=None,rc=.55):
    a=B+2.4
    s=(nonagon(a,Z,5.8,8.4) if widths is None else shaped(B+np.array(widths),Z,5.8,8.4)).cut(nonagon(B,F,4,.8))
    # One recessed scallop on the exterior of the flat face towards the mounting lugs.
    s=s.faces('<Z').edges().chamfer(2.5)
    s=s.cut(cyl(3.25,9,0,CY+a+2.45,Z-1))
    es=[e for e in s.edges('|Z').vals() if abs(e.Center().x)<3.0 and e.Center().y>CY+a-.01]
    assert len(es)==2
    s=s.newObject(es).fillet(.65)
    s=s.faces('>Z').edges().fillet(.78)
    s=s.cut(seat_relief())
    return slots(s,rc=rc)
def printmesh(q):
    m=mesh(q)
    m.apply_translation([-m.bounds[:,0].mean(),-m.bounds[:,1].mean(),-m.bounds[0,2]])
    return m
