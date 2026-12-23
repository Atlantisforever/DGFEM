"""Build the self-contained curves from the comparison CSV. No VTK files are needed."""
import csv
import json
from pathlib import Path
import sys


def read_data(source):
    data = {}
    with Path(source).open(encoding='ascii') as stream:
        for r in csv.DictReader(stream):
            d = data.setdefault(r['case'],{}).setdefault(r['field'],[])
            d.append([int(r[k]) for k in ('step','frame','inc')]+
                     [float(r[k]) for k in ('time','abaqus','dgfem')])
    if 'FSW_I' not in data:
        raise ValueError('run p46i_check.py with --fsw and --csv first')
    return data


def render(source,dest,base=None,film=None,predict=None,transfer=None,pair=None):
    data = read_data(source)
    runs = {'预测换步 · 投影传力' if base else '当前结果':data}
    for title,path in [('验收 · EXPLICIT PAIR',pair),('默认 · 保留历史与力偶补偿',base),
                       ('单改换步 · 预测与力偶补偿',predict),('单改传力 · 保留历史与投影',transfer),
                       ('诊断 · 预测与投影 · 对流不屏蔽',film)]:
        if path:
            other = read_data(path)
            if data.keys()!=other.keys():
                raise ValueError('different cases in '+title)
            for case,group in data.items():
                if group.keys()!=other[case].keys():
                    raise ValueError('different fields in '+case)
                for key,points in group.items():
                    if [p[:5] for p in points]!=[p[:5] for p in other[case][key]]:
                        raise ValueError('reference mismatch '+case+' '+key)
            runs[title] = other
    if pair:
        runs = {'验收 · EXPLICIT PAIR':runs.pop('验收 · EXPLICIT PAIR'),**runs}
    Path(dest).write_text(PAGE.replace('/*data*/',json.dumps(runs,separators=(',',':'),allow_nan=False)),
                          encoding='utf-8')


PAGE = """<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>P46 I · 换步时的状态继承</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f1f4f5;color:#183240;font:15px/1.6 "Segoe UI","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1130px;margin:auto;padding:28px 22px 55px}h1{font-size:29px;margin:6px 0}h2{font-size:18px;margin:0 0 12px}
header{display:flex;align-items:center;justify-content:space-between}small,p,.meta{color:#516775}a{color:#056664}
strong{display:block;font-size:21px}.tag{letter-spacing:2px;color:#176e72;font-weight:700}p{margin:4px 0 16px}
section,article{padding:18px 24px;border:1px solid #d9e3e5;background:white;border-radius:12px;margin-bottom:16px}
.stats{display:grid;grid-template-columns:repeat(3,1fr);gap:12px}.stats article{margin:0 0 16px}
.row,.keys{display:flex;align-items:center;gap:13px;flex-wrap:wrap}.row{justify-content:space-between}
select,button{background:#fff;color:#173344;border:1px solid #b6c9ce;border-radius:6px;padding:8px;font:inherit;max-width:100%;cursor:pointer}
button{color:#fff;background:#16545e;min-width:80px}svg{display:block;width:100%;overflow:visible;touch-action:pan-y;cursor:crosshair}
text{font:14px "Segoe UI",sans-serif;fill:#506473}.teal{color:#007773}.orange{color:#bf491d}.warn{color:#ab401a}
input{flex:1;min-width:120px;accent-color:#176e72}.values{display:flex;justify-content:space-around;background:#f3f7f8;padding:8px;flex-wrap:wrap;gap:8px}
table{border-collapse:collapse;width:100%}td,th{text-align:right;padding:6px;border-bottom:1px solid #e1e8ec}td:first-child,th:first-child{text-align:left}
tr[data-k]{cursor:pointer}tr[data-k]:hover,tr.active{background:#e3f3f1}#frame{min-width:230px}
@media(max-width:720px){main{padding:14px 8px}h1{font-size:23px}section,article{padding:12px}.stats{gap:4px}.stats article{padding:7px;font-size:12px}strong{font-size:16px}table{font-size:12px}td,th{padding:5px 3px}select{font-size:14px}svg{min-height:165px}header{flex-wrap:wrap}}
</style>
<main>
<header><span class="tag">DGFEM　 /　 P46 I</span><nav><a href="P46I.md">验证记录</a>　<a href="p46i_reference.csv">ODB 数据</a></nav></header>
<h1>热力耦合换步验证</h1>
<p>原网格短算覆盖下压、停留和起焊，共 2 + 2 ms。独立刚体算例另验证 8 s 运动轨迹。切换接触方案可对照同一帧。</p>
<div class="stats"><article>运动验证<strong>80,000 增量</strong>1,202 帧 VTK</article><article>对照样本<strong id="count"></strong>按步号和实际增量配对</article>
<article>严格精度<strong class="warn" id="status"></strong>目标 0.0001%</article></div>
<section>
<div class="keys"><label for="mode">接触方案</label><select id="mode"></select></div>
<p id="explain"></p>
<div class="row"><select id="job" aria-label="算例"></select><select id="metric" aria-label="指标"></select>
<div class="keys"><b class="teal">━━ Abaqus</b><b class="orange">┄┄ DGFEM</b></div></div>
<p class="meta" id="caption"></p>
<svg id="graph" viewBox="0 0 990 275" aria-label="双求解器历程曲线"></svg>
<div class="values"><span id="aval" class="teal"></span><span id="bval" class="orange"></span><span id="err"></span></div>
<div class="row" style="margin-top:14px"><button id="play">播放</button><input id="time" type="range" min="0" aria-label="帧"><span id="frame"></span></div>
</section><section><h2>各指标的最大误差</h2><p>点击一行定位最大差值。归一化误差等于最大绝对差除以 Abaqus 时程绝对峰值。参考峰值接近零时仍列出原始绝对差，标有「绝对」的项按 1e−10 绝对限值通过。</p>
<table><thead><tr><th>指标</th><th>Abaqus 峰值</th><th>最大绝对差</th><th>归一化误差</th><th>结果</th></tr></thead><tbody id="rows"></tbody></table></section>
<p>换步处有两个同时间点，拖动进度条可分别查看。压力和切向应力取各接触对的包络。小模型中应力与热流的分量编号从 0 开始，详见验证记录。</p>
<p>理论依据　<a href="https://docs.software.vt.edu/abaqusv2026/English/SIMACAETHERefMap/simathe-c-expdynamic.htm">显式积分</a>　<a href="https://docs.software.vt.edu/abaqusv2026/English/SIMACAETHERefMap/simathe-c-fricheatgen.htm">摩擦生热</a>　<a href="https://docs.software.vt.edu/abaqusv2026/English/SIMACAEITNRefMap/simaitn-c-expcontactconstraints.htm">接触传力</a>　<a href="https://docs.software.vt.edu/abaqusv2026/English/SIMACAEPRCRefMap/simaprc-c-thermal.htm">表面对流</a></p>
</main>
<script>
const runs=/*data*/;
let data=Object.values(runs)[0];
const names=['旋转滑移','热塑性拉伸','位移重新起算','低速黏着','黏着 · 减半步长','黏着 · 反转','滑动 · 减半步长','滑动 · 停转','滑动 · 反转','黏着 · 停转','加倍转速','滑动 · 加倍步长','法向卸载','旋转卸载'];
const by=id=>document.getElementById(id), fmt=x=>x===0?'0':Number(x.toPrecision(6)).toString();
const keys=Object.keys(data).reverse(), job=by('job'),metric=by('metric'),slider=by('time'),graph=by('graph');
let timer,rs,idx,ts,ys;
function stats(r){
 let a=Math.max(...r.map(x=>Math.abs(x[4]))),d=Math.max(...r.map(x=>Math.abs(x[4]-x[5])));
 return [a,d,a?fmt(100*d/a)+'%':'—',d<=Math.max(1e-10,a*1e-6)];
}
const mode=by('mode');
for(const title in runs)mode.add(new Option(title,title));
for(const tag of keys)job.add(new Option(tag==='FSW_I'?'FSW_I　原网格短算':tag+'　'+names[+tag.slice(1)-1],tag));
function switchRun(){
const k=metric.value,i=idx;
data=runs[mode.value];
let passed=0,total=0,frames=0,small=0;
for(const tag of keys){
 frames+=Object.values(data[tag])[0].length;
 for(const r of Object.values(data[tag])){total++;passed+=Number(stats(r)[3]);if(tag!=='FSW_I')small+=Number(stats(r)[3])}
}
by('count').textContent=keys.length+' 组 · '+frames+' 帧';
by('status').textContent=passed+' / '+total+' 通过';
by('status').className=total===passed?'teal':'warn';
const info=mode.value.includes('不屏蔽')?'单独更改 TRANSITION=NONE，仅用于诊断':
 mode.value.includes('EXPLICIT PAIR')?'保留原 SFILM。离散点接触不提供封闭面覆盖率。':'原生接触域按闭合状态屏蔽对流。';
by('explain').textContent='小算例 '+small+' / 158　·　原网格 '+(passed-small)+' / 17　·　'+info;
setJob(job.value || 'FSW_I');
if(k){select(k);show(i)}
}
function stop(){clearInterval(timer);timer=null;by('play').textContent='播放'}
function setJob(tag){
 job.value=tag;metric.replaceChildren();by('rows').replaceChildren();
 for(const [k,r] of Object.entries(data[tag])){
   metric.add(new Option(k,k));const [a,d,q,ok]=stats(r), tr=by('rows').insertRow();tr.dataset.k=k;
   const pass=d>a*1e-6?'通过（绝对）':'通过';
   for(const v of [k,fmt(a),fmt(d),q,ok?pass:'超差'])tr.insertCell().textContent=v;
   tr.lastChild.className=ok?'teal':'warn';
   tr.onclick=()=>{select(k);show(r.findIndex(x=>Math.abs(x[4]-x[5])===d))};
 }
 select(tag==='FSW_I'?'S':data[tag].PEEQ?'PEEQ':tag==='I13'?'RF':'RM');
}
function select(key){
 stop();metric.value=key;rs=data[job.value][key];slider.max=rs.length-1;
 document.querySelectorAll('tr[data-k]').forEach(r=>r.classList.toggle('active',r.dataset.k===key));
 const all=rs.flatMap(x=>[x[4],x[5]]),lo=Math.min(...all),hi=Math.max(...all),pad=(hi-lo)*.08||Math.abs(hi)*.06||1;
 const last=rs.at(-1)[3]; ts=t=>106+850*t/last;ys=v=>224-190*(v-lo+pad)/(hi-lo+2*pad);
 const mid=ts(rs.find(r=>r[0]===2)[3]);let g='';
 for(let j=0;j<5;j++){
   let y=224-190*j/4,v=lo-pad+(hi-lo+2*pad)*j/4;
   g+='<path stroke="#e1e9ec" d="M106 '+y+'H956"/><text text-anchor="end" x="96" y="'+(y+5)+'">'+Number(v.toPrecision(4))+'</text>';
   g+='<text text-anchor="middle" x="'+ts(last*j/4)+'" y="251">'+fmt(last*j/4)+'</text>';
 }
 g+='<path stroke="#7c929c" stroke-dasharray="4 4" d="M'+mid+' 25 V228"/><text x="'+(mid-78)+'" y="18">Step 1</text><text x="'+(mid+16)+'" y="18">Step 2</text>';
 for(const i of [4,5]){
   const color=i===4?'#007773':'#cf541c';
   g+='<polyline stroke="'+color+'" stroke-width="'+(i===4?3:2)+'" stroke-dasharray="'+(i===4?'none':'7 4')+'" fill="none" points="'+rs.map(r=>ts(r[3])+','+ys(r[i])).join(' ')+'"/>';
   for(const r of rs)g+='<circle cx="'+ts(r[3])+'" cy="'+ys(r[i])+'" r="'+(i===4?3.6:2.1)+'" fill="'+color+'"/>';
 }
 graph.innerHTML=g+'<g id="cursor"></g>';
 by('caption').textContent='横轴为总时间（s）　·　'+({Pmin:'有符号接触压力下包络',Pmax:'有符号接触压力上包络',CPRESS:'法向压力绝对峰值',CSHEAR:'切向应力模长峰值',RM:'参考点轴向力矩',RF:'参考点轴向反力',RFZ:'参考点行进方向反力',S:'应力分量绝对峰值',NT11:'节点温度峰值',HFL:'热流密度分量绝对峰值',PEEQ:'等效塑性应变峰值',TEMP:'积分点温度峰值',EMSF:'单元质量倍率峰值',VR:'工具角速度',U:'轴向位移',UZ:'行进方向位移'}[key]||key);
 show(rs.findIndex(r=>r[0]===2));
}
function show(i){
 idx=i;slider.value=i;let [s,j,n,t,a,b]=rs[i],x=ts(t);
 by('frame').textContent='Step '+s+' · 帧 '+j+' · 增量 '+n+' · '+fmt(t)+' s';
 by('aval').textContent='Abaqus　'+Number(a.toPrecision(10));by('bval').textContent='DGFEM　'+Number(b.toPrecision(10));by('err').textContent='绝对差　'+fmt(Math.abs(a-b));
 by('cursor').innerHTML='<path stroke="#183240" d="M'+x+' 28 V228"/><circle cx="'+x+'" cy="'+ys(a)+'" r="6" stroke="#007773" stroke-width="2" fill="white"/><path fill="#cf541c" d="M'+x+' '+(ys(b)-5)+' l5 5 -5 5 -5 -5Z"/>';
}
job.onchange=()=>setJob(job.value);metric.onchange=()=>select(metric.value);slider.oninput=()=>{stop();show(+slider.value)};
by('play').onclick=()=>{if(timer)return stop();if(idx===rs.length-1)show(0);by('play').textContent='暂停';
timer=setInterval(()=>{show(idx+1);if(idx===rs.length-1)stop()},Math.min(680,Math.max(80,6500/rs.length)))};
graph.onclick=e=>{stop();let p=graph.createSVGPoint();p.x=e.clientX;p.y=e.clientY;const x=p.matrixTransform(graph.getScreenCTM().inverse()).x;
let i=0;rs.forEach((r,k)=>{if(Math.abs(ts(r[3])-x)<Math.abs(ts(rs[i][3])-x))i=k});show(i)};
mode.onchange=switchRun;
switchRun();
</script></html>"""


if __name__=='__main__':
    render(*sys.argv[1:])
