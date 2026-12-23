"""Independent prescribed paths, packed into one job to share Abaqus startup."""
from pathlib import Path
import csv
import sys

# 单独复核 SI 板材的单位不变性，长度、速度、密度、比热和应力同步换算。
mm = '--mm' in sys.argv

cube = [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
rows = []
nodes, elems, mats, init = [], [], [], []
bc = [[], []]

def case(group, speed=1., b=50., n=.5, c=None, ref=.001, temp=20., beta=None,
         nextv=None, spin=0., grad=0., skew=0., shear=0., m=1.):
    if mm and group!="FSW":
        return
    unit = 1000 if mm else 1
    for kind in ("C3D8RT","C3D4T"):
        idx = len(rows)+1
        geom = cube if kind=="C3D8RT" else [cube[k] for k in (0,1,3,4)]
        plate = group=="FSW"
        if plate:
            geom = [(4*x,4*y,4*z) for x,y,z in geom]
        ids = []
        for x,y,z in geom:
            node = len(nodes)+1
            ids.append(str(node))
            x += y*skew
            nodes.append(f"{node},{(x+idx*6)*unit},{y*unit},{z*unit}")
            init.append(f"{node},{temp+grad*x}")
            for j in range(2):
                v = nextv if j and nextv is not None else speed
                vel = (v*x+shear*y,0.,0.)
                if j and spin:
                    # 单步有限转动后停下由单独的材料点测试检查；这里施加切向速度。
                    vel = (-spin*y,spin*x*(1.+speed*.001),0.)
                for d,value in enumerate(vel,1):
                    bc[j].append(f"{node},{d},{d},{value*unit:.14g}")
        elems.extend([f"*Element,type={kind},elset=E{idx}",str(idx)+","+",".join(ids),
                      f"*Solid Section,elset=E{idx},material=M{idx}",","])
        mats.append(f"*Material,name=M{idx}")
        if plate:
            density = "2.7e-9,25." if mm else "2700.,25."
            modulus = "71000.,0.3,25." if mm else "7.1e10,0.3,25."
            law = "428.5,327.7" if mm else "4.285e8,3.277e8"
            mats.extend(["*Density",density,"*Elastic",modulus,"*Expansion","2.54e-05,100.",
                         "*Plastic,hardening=JOHNSON COOK",law+",1.008,1.31,855.,25."])
        else:
            mats.extend(["*Density","2.,","*Elastic","200000.,0.3",
                         "*Plastic,hardening=JOHNSON COOK",f"100.,{b},{n},{m},1000.,20."])
        if c is not None:
            mats.extend(["*Rate Dependent,type=JOHNSON COOK",f"{c},{ref}"])
        if plate:
            mats.extend(["*Conductivity","150.,25.","*Specific Heat","9.1e8,25." if mm else "910.,25."])
        else:
            mats.extend(["*Conductivity","1.,","*Specific Heat","1.,"])
        if beta is not None:
            mats.extend(["*Inelastic Heat Fraction",f"{beta},"])
        rows.append([idx,group,kind,ids[0],ids[-1],speed,b/1.e6 if mm else b,n,c,ref,temp,beta,nextv,spin,grad,skew,shear,m])

for b,n in [(0.,1.),(50.,1.),(50.,.5),(500.,.4),(327.,1.008)]:
    case("hardening",b=b,n=n)
for v in [-4.,-2.,-1.,1.5,3.]:
    case("axial",speed=v)
for c,r in [(.05,.001),(.01,.001),(.05,.1),(.00747,1.),(.02,.01)]:
    case("rate",c=c,ref=r,beta=.6)
for t in [0.,25.,250.,510.,850.]:
    case("thermal",temp=t,m=1.31)
for v in [0.,-1.,-3.]:
    case("reverse",speed=2.,nextv=v)
for w in [.5,2.,5.]:
    case("spin",speed=1.,spin=w)
for frac in [0.,.3,.9,1.]:
    case("adiabatic",speed=2.,beta=frac)
for grad in [1.,10.,50.]:
    case("conduction",grad=grad,beta=.6)
for s in [.125,.25,-.25]:
    case("skew",skew=s,shear=1.5)
for v in [.25,1.5,4.]:
    case("steps",nextv=v,beta=.6)
for v in [.5,1.,2.,4.]:
    case("rate_only",speed=v,b=0.,c=.05)
for temp in [20.,250.,650.]:
    for v in [10.,35.]:
        case("FSW",speed=v,b=3.277e8,n=1.008,m=1.31,temp=temp,c=.00747,ref=1.)
lines = ["*Heading","P46 D coupled solid paths","*Physical Constants,absolute zero=-273.15",
         "*Node,nset=ALL"]+nodes+elems+["*Elset,elset=CHECK,generate",f"1,{len(rows)},1"]+mats+["*Initial Conditions,type=TEMPERATURE"]+init
for j in range(2):
    lines.extend([f"*Step,name=LOAD{j+1},nlgeom=YES","*Dynamic Temperature-Displacement,Explicit,Direct User Control",
                  "0.0001,0.001","*Bulk Viscosity","0.,0.","*Boundary,type=VELOCITY"]+bc[j]+[
                  "*Output,field,number interval=10","*Node Output","NT,U","*Element Output",
                  "S,PEEQ,PE,TEMP,HFL,YIELDS,PENER","*Output,history,frequency=1","*Element Output,elset=CHECK","MISES","*End Step"])
Path("jc_paths.inp").write_text("\n".join(lines)+"\n")
with open("cases.csv","w",newline="") as f:
    csv.writer(f).writerows([["id","group","kind","first","last","speed","B","n","C","ref","T","beta","v2","spin","gradient","skew","shear","m"]]+rows)
