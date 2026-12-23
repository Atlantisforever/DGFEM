# Abaqus/Explicit 与 DGFEM 共用输入。毫米等单位不混用，取一致单位制。
from pathlib import Path

def write(name, nodes, elements, temps, bc, dt, extra=""):
    lines = ["*Heading",name,"*Node,nset=ALL"]
    for i,p in enumerate(nodes,1):
        lines.append("%d, %.12g, %.12g, %.12g" % ((i,)+p))
    for i,(kind,conn,mat) in enumerate(elements,1):
        lines += ["*Element,type=%s,elset=E%d"%(kind,i),
                  ", ".join(map(str,[i]+conn)),
                  "*Solid Section,elset=E%d,material=M%d"%(i,mat),","]
    for mat in sorted(set(e[2] for e in elements)):
        lines += ["*Material,name=M%d"%mat,"*Density","2.,","*Elastic","100.,0.25"]
        if mat==0:
            lines += ["*Conductivity","4.,","*Specific Heat","2.,"]
        elif mat==1:
            lines += ["*Conductivity","2.,0.","6.,80.","*Specific Heat","1.,0.","3.,80."]
        else:
            lines += ["*Conductivity","4.,","*Specific Heat","1.,0.","3.,80."]
    lines += ["*Initial Conditions,type=TEMPERATURE"]
    lines += ["%d, %.12g"%(i,t) for i,t in enumerate(temps,1)]
    lines += ["*Step,name=COND,nlgeom=YES","*Dynamic Temperature-Displacement,Explicit,Direct User Control",
              "%.12g, %.12g"%(dt,5*dt),"*Bulk Viscosity","0.,0.",bc]
    if extra: lines.append(extra)
    lines += ["*Output,field,number interval=20","*Node Output","NT, RFL, U, RF","*Element Output","HFL,TEMP,S","*End Step"]
    Path(name+".inp").write_text("\n".join(lines)+"\n")

cube=[(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
fixed="*Boundary\nALL,1,3"
def isolated():
    nodes,elems,temps=[],[],[]
    for i in range(32):
        tet=i%2 and i<16
        pts=[cube[j] for j in (0,1,3,4)] if tet else cube[:]
        if i in (6,7):
            pts=[(x+y*.25,2*y,z+.25*x) for x,y,z in pts]
        if i==10: pts[6]=(1.25,1,1)
        if i==11: pts[3]=(0.25,0.125,1.5)
        if 16<=i<24:
            pts[6]=(1.25,1.125,1.0625)
            pts[0]=(.125,.25,-.125)
            pts[4]=(-.25,.125,1.125)
        if i>=24:pts=[(x+.25*y,2*y,z+.25*x) for x,y,z in pts]
        ids=[]
        for a,(x,y,z) in enumerate(pts):
            nodes.append((x+3*i,y,z))
            ids.append(len(nodes))
            t=20+40*(a==i%8)
            if i<16:
                t=[20,20+40*x,20+40*(a==0),20+8*x+4*y+16*z,20+40*x,20+40*(a==0),20+40*(a==0),20+40*(a==0)][i//2]
            temps.append(t)
        elems.append(("C3D4T" if tet else "C3D8RT",ids,1 if i in (8,9,12,13) else 2 if i in (14,15) else 0))
    write("isolated",nodes,elems,temps,fixed,.01)

def shared():
    nodes,elems,temps=[],[],[]
    for mat in (0,1,2):
        for x in range(4):
            for y,z in [(0,0),(1,0),(0,1),(1,1)]:
                nodes.append((x,y+mat*3,z))
                temps.append([80,40,20,20][x])
        for x in range(3):
            elems.append(("C3D8RT",[16*mat+4*x+i for i in (1,5,6,2,3,7,8,4)],mat))
    write("shared",nodes,elems,temps,fixed,.01)

def frozen():
    bc="*Boundary,type=VELOCITY\nALL,2,3,0."
    for i,(x,y,z) in enumerate(cube,1):
        bc+="\n%d,1,1,%d."%(i,x)
    write("frozen",cube,[("C3D8RT",list(range(1,9)),0)],[20]*8,bc,.001)

isolated()
shared()
frozen()
def motion():
    bc="*Boundary,type=VELOCITY\nALL,2,3,0."
    pts=cube+[(x+2,y,z) for x,y,z in [cube[j] for j in (0,1,3,4)]]
    for i,(x,y,z) in enumerate(pts,1):
        bc+="\n%d,1,1,%d."%(i,x%2)
    write("motion",pts,[("C3D8RT",list(range(1,9)),0),("C3D4T",[9,10,11,12],0)],
          [20]*12,bc,.001)
motion()
# 对照同一几何、同一温度的两种运动学精度，以及自由回弹。
deck=Path("motion.inp").read_text()
order=deck.replace("*Solid Section,","*Solid Section, controls=AC,").replace(
    "*Initial Conditions","*Section Controls,name=AC,second order accuracy=YES\n1.,1.,1.\n*Initial Conditions")
Path("second.inp").write_text(order)
left=[1,4,5,8,9,11,12]
right=[2,3,6,7,10]
start="*Initial Conditions,type=velocity\n"+"".join("%d,1,1.\n"%i for i in right)
stop="*Boundary\nALL,2,3\n"+"".join("%d,1,1\n"%i for i in left)
free=deck.split("*Boundary")[0].replace("*Step",start+"*Step")+stop+"*Output"+deck.split("*Output")[1]
Path("free.inp").write_text(free)

# 冻温对照用的纯力学砖，与二阶热力砖对齐。
plain=Path("frozen.inp").read_text().replace("C3D8RT","C3D8R")
plain=plain.split("*Conductivity")[0]+"*Step"+plain.split("*Step")[1]
plain=plain.replace("*Dynamic Temperature-Displacement","*Dynamic").replace("NT, RFL, U, RF","U, RF").replace("HFL,TEMP,S","S")
Path("brick.inp").write_text(plain)

# 仅在测试驱动下推进的一维绝热余弦模态。
import math
n=64
pts=[(i/n,y,z) for i in range(n+1) for y,z in ((0,0),(1,0),(0,1),(1,1))]
cells=[("C3D8RT",[4*i+j for j in (1,5,6,2,3,7,8,4)],0) for i in range(n)]
write("cosine",pts,cells,[40+20*math.cos(math.pi*x) for x,y,z in pts],fixed,1/(6*n*n))
# 两种实体共用面通量、体热源，并固定部分节点温度。
def source():
    pts=cube+[(x+2,y,z) for x,y,z in [cube[j] for j in (0,1,3,4)]]
    faces="*Dflux\nE1,S2,8.\nE2,S3,8.\nE1,BF,4.\nE2,BF,4."
    bc=fixed+"\n*Boundary\n1,11,11,20.\n9,11,11,20."
    write("source",pts,[("C3D8RT",list(range(1,9)),0),("C3D4T",[9,10,11,12],0)],
          [20]*12,bc,.01,faces)
source()

