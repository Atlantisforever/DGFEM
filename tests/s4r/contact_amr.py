"""Verify the adaptive S4R contact deck and export a standalone plate mesh viewer."""
import argparse
import csv
import json
import math
import subprocess
from pathlib import Path


def frame(path, max_level=2):
    lines = path.read_text(encoding="utf8").splitlines()
    def block(name, size, skip=1):
        start = lines.index(name) + skip
        return lines[start:start+size]
    ph = next(row for row in lines if row.startswith("POINTS "))
    ch = next(row for row in lines if row.startswith("CELLS "))
    np = int(ph.split()[1])
    nc = int(ch.split()[1])
    points = [list(map(float,r.split())) for r in block(ph,np)]
    cells = [list(map(int,r.split()[1:])) for r in block(ch,nc)]
    ids = list(map(int,block("SCALARS GLOBAL_ELEMENT_ID unsigned_long 1",nc,2)))
    lvl = list(map(int,block("SCALARS LEVEL int 1",nc,2)))
    labels = list(map(int,block("SCALARS ModelNodeId int 1",np,2)))
    forces = [list(map(float,r.split())) for r in block("VECTORS CNORMF double",np)]
    pressure = list(map(float,block("SCALARS CPRESS double 1",np,2)))
    t = float(block("TimeValue 1 1 double",1)[0])
    assert len(set(ids)) == nc and set(lvl) <= set(range(max_level+1))
    assert all(math.isfinite(p) and p>=0 for p in pressure)
    assert all(all(map(math.isfinite,x)) for x in points)
    plate, upper = {}, {}
    grid = []
    for label, level, nodes in zip(ids,lvl,cells):
        if 385 <= label <= 684:
            assert level == 0
            upper.update((labels[i],i) for i in nodes)
        else:
            assert (label>684) == (level>0)
            plate.update((labels[i],i) for i in nodes)
            grid.append([level]+[round(v,4) for i in nodes for v in points[i][:2]])
    assert len(upper)==321 and not plate.keys() & upper.keys()
    assert len(plate)+len(upper)==len(set(labels))
    level1 = lvl.count(1)
    level2 = lvl.count(2)
    splits = (len(grid)-384)//3
    assert len(grid)>=384 and (len(grid)-384)%3==0
    residual = math.hypot(*(sum(forces[i][k] for i in [*plate.values(),*upper.values()]) for k in range(3)))
    assert residual<1.e-6, residual
    load = sum(forces[i][2] for i in upper.values())
    assert load>=-1.e-6
    refined_reaction_nodes = {
        labels[i] for i, force in enumerate(forces)
        if labels[i] > 746 and labels[i] in plate
        and sum(abs(component) for component in force) > 1.e-8
    }
    row = dict(time_ms=1000*t, plate_cells=len(grid), level0=len(grid)-level1-level2,
               level1=level1, level2=level2, refinement_splits=splits,
               total_cells=nc, refined_plate_contact_nodes=len(refined_reaction_nodes),
               upper_Fz_N=load, residual_N=residual)
    return row, grid


def check(folder, max_level=2, angle_threshold=4.0):
    history, frames = [], []
    for i in range(41):
        row, grid = frame(next(folder.glob(f"*_step1_{i}.vtk")), max_level)
        assert abs(row["time_ms"]-.3*i)<.001
        assert not history or row["refinement_splits"]>=history[-1]["refinement_splits"]
        if not history or history[-1]["refinement_splits"] != row["refinement_splits"]:
            print(i,row)
        history.append(row)
        frames.append([row,grid])
    assert history[0]["refinement_splits"]==0 and history[-1]["refinement_splits"]>=100
    assert history[0]["upper_Fz_N"]==0 and history[-1]["upper_Fz_N"]>0
    assert max(row["refined_plate_contact_nodes"] for row in history)>0, \
        "contact reactions never reached newly created active plate nodes"
    print("max force residual", max(row["residual_N"] for row in history))
    with (folder/"amr_history.csv").open("w",newline="") as f:
        out = csv.DictWriter(f,fieldnames=["frame"]+list(history[0]))
        out.writeheader()
        for i,row in enumerate(history):
            out.writerow(dict(frame=i,**row))
    html = HTML.replace("__DATA__",json.dumps(frames,separators=(",",":")))
    html = html.replace("__MAX_LEVEL__",str(max_level)).replace("__ANGLE_THRESHOLD__",f"{angle_threshold:g}")
    (folder/"amr_plate.html").write_text(html,encoding="utf8")


def run(exe, folder, base, max_level, angle_threshold):
    """Generate and solve an adaptive hemisphere deck with contact enabled."""
    folder.mkdir(parents=True, exist_ok=True)
    source = Path(base).resolve().read_text(encoding="ascii")
    marker = "*SURFACE INTERACTION, NAME=FRICTIONLESS"
    if source.count(marker) != 1:
        raise RuntimeError("expected one frictionless surface interaction in the base deck")
    if max_level not in (1,2) or not math.isfinite(angle_threshold) or angle_threshold <= 0.:
        raise ValueError("this regression supports MAX LEVEL 1 or 2 and a positive finite ANGLE CHANGE")
    adaptivity = (
        "** DGFEM only. Refine the plate in the evolving plastic zone.\n"
        "*DGFEM ADAPTIVITY, INSTANCE=LOWER-1, ELSET=SHELL, STEP=COMPRESSION\n"
        "FREQUENCY, 500\n"
        f"MAX LEVEL, {max_level}\n"
        "CRITERION, MAX IP PEEQ, 0.045\n"
        f"CRITERION, ANGLE CHANGE, {angle_threshold:.12g}\n"
    )
    deck = source.replace(marker, adaptivity + marker)
    stem = "s4r_hemisphere_plate_contact_amr"
    inp = folder / f"{stem}.inp"
    log = folder / f"{stem}.log"
    if inp.exists() or log.exists() or any(folder.glob(f"{stem}_*.vtk")):
        raise FileExistsError(f"refusing to overwrite an existing AMR run in {folder}")
    inp.write_text(deck, encoding="ascii")
    result = subprocess.run(
        [str(Path(exe).resolve()), str(inp), "-vtk"],
        cwd=folder,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=3600,
    )
    log.write_text(result.stdout, encoding="utf-8")
    if result.returncode:
        raise RuntimeError(f"adaptive contact solve failed; see {log.name}\n" + result.stdout[-2000:])


HTML="""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>S4R 半球压板 · 网格加密</title>
<style>
body{margin:0;background:#f3f6f9;color:#17334c;font:16px system-ui,"Microsoft Yahei",sans-serif}
main{max-width:940px;margin:auto;padding:3vh 4vw}h1{font-size:clamp(20px,3vw,30px);margin:8px 0}
small{color:#516579}header,footer{display:flex;align-items:center;justify-content:space-between;gap:14px;flex-wrap:wrap}
canvas{width:100%;max-height:57vh;object-fit:contain;background:white;border-radius:10px}
b{font-variant-numeric:tabular-nums}section{display:flex;align-items:center;gap:12px;margin:18px 0}
input{flex:1;min-width:60px;accent-color:#037d80}button{border:0;padding:9px 16px;border-radius:6px;cursor:pointer;color:white;background:#13506d}
output{font-variant-numeric:tabular-nums}footer{margin:14px 0}em{font-style:normal;color:#006969}
</style><main><small>DGFEM　/　S4R　/　COMPRESSION</small>
<header><h1>半球压板 · 下板网格加密</h1><b id="time"></b></header>
<footer><span id="total"></span><span id="counts"></span><span id="load"></span></footer>
<canvas width="1500" height="1040" id="plot"></canvas>
<section><button id="play">播放</button><input id="slider" type="range" min="0" max="40" step="1" value="40" aria-label="输出帧"><output id="index"></output></section>
<small>真实变形，沿 Z 轴俯视。仅显示下板，隐藏半球。每 500 个增量检查一次，最大积分点 PEEQ 达到 0.045 或转角变化达到 __ANGLE_THRESHOLD__° 时触发一分四，最多细化 __MAX_LEVEL__ 级。颜色表示单元等级。</small></main>
<script>
const frames=__DATA__, byId=id=>document.getElementById(id), slider=byId("slider"), ctx=byId("plot").getContext("2d");
function draw(){
const i=+slider.value,[r,cells]=frames[i];
ctx.clearRect(0,0,1500,1040);
for(const c of cells){
ctx.beginPath();for(let j=1;j<9;j+=2)ctx.lineTo(750+24*c[j],520-24*c[j+1]);
 ctx.closePath();ctx.fillStyle=c[0]===0?"#c3d6ee":c[0]===1?"#57cbb4":"#f2a65a";ctx.fill();ctx.lineWidth=1.6;ctx.strokeStyle="#173a52";ctx.stroke()
}
byId("time").textContent=r.time_ms.toFixed(4)+" ms";
byId("total").textContent="下板活动单元 "+r.plate_cells;
 byId("counts").innerHTML="蓝色 L0　"+r.level0+"　<em>绿色 L1　"+r.level1+"　橙色 L2　"+r.level2+"</em>";
byId("load").textContent="半球接触力 Fz　"+r.upper_Fz_N.toFixed(2)+" N";
byId("index").textContent="第 "+i+" / 40 帧";
}
let timer;function stop(){clearInterval(timer);timer=null;byId("play").textContent="播放"}
slider.oninput=()=>{stop();draw()};
byId("play").onclick=()=>{if(timer){stop();return}if(+slider.value===40)slider.value=0;draw();byId("play").textContent="暂停";
timer=setInterval(()=>{slider.value=+slider.value+1;draw();if(+slider.value===40)stop()},240)};
draw();</script></html>"""


if __name__=="__main__":
    parser = argparse.ArgumentParser(description="Run/check the S4R contact-AMR regression")
    parser.add_argument("folder", type=Path, help="new or existing run/output directory")
    parser.add_argument("--exe", type=Path, help="DGFEM.exe; when supplied, generate and run the AMR deck")
    parser.add_argument("--base", type=Path,
                        default=Path(__file__).with_name("s4r_hemisphere_plate_contact.inp"),
                        help="original contact INP used to generate the adaptive deck")
    parser.add_argument("--max-level", type=int, default=2)
    parser.add_argument("--angle-threshold", type=float, default=4.0, help="ANGLE CHANGE threshold in degrees")
    args = parser.parse_args()
    folder = args.folder.resolve()
    if args.max_level not in (1,2) or not math.isfinite(args.angle_threshold) or args.angle_threshold <= 0.:
        parser.error("--max-level must be 1 or 2 and --angle-threshold must be positive and finite")
    if args.exe:
        run(args.exe, folder, args.base, args.max_level, args.angle_threshold)
    check(folder, args.max_level, args.angle_threshold)
