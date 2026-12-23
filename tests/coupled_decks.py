from pathlib import Path

# 复用 B 阶段的两个实体与温度自由度。试验采用统一的无量纲数值。
base=Path('motion.inp').read_text()
head=base.split('*Initial Conditions')[0].replace('*Node,nset','*Physical Constants, absolute zero=-273.15\n*Node,nset')
head=head.replace('100.,0.25','100.,0.25,20.\n80.,0.25,40.')
head+='*Expansion,zero=20.\n0.001,\n*Initial Conditions,type=temperature\nALL,20.\n'
step='*Step,name=HEAT,nlgeom=YES\n*Dynamic Temperature-Displacement,Explicit,Direct User Control\n0.001,0.005\n*Bulk Viscosity\n0.,0.\n'
end='*Output,field,number interval=20\n*Node Output\nNT,RFL,U,RF\n*Element Output\nS,TEMP,HFL\n*End Step\n'
amp='*Amplitude,name=RISE\n0.,20.,0.005,40.\n'
temp='*Boundary,amplitude=RISE\nALL,11,11,1.\n'
clamp='*Boundary\nALL,1,3\n'
Path('locked.inp').write_text(head+amp+step+clamp+temp+end)
Path('unlocked.inp').write_text(head+amp+step+temp+end)
Path('exchange.inp').write_text(head+step+clamp+'*Dflux\nE1,BF,400.\nE2,BF,400.\n'+end)
# 两个单元同时匀速拉伸，体积比为 1+t，第二步翻倍 BF 并重置热源构形历史。
motion=base[base.index('*Step'):].split('*Output')[0]
bf='*Dflux\nE1,BF,400.\nE2,BF,400.\n'
Path('bfmove.inp').write_text(head+motion+bf+end)
Path('bfnext.inp').write_text(head+motion+bf+end+motion.replace('name=COND','name=NEXT')+bf.replace('400.','800.')+end)
for job,period in [('shortend','0.0045'),('longend','0.00451')]:
    control=motion.replace(',Direct User Control','').replace('0.001, 0.005',','+period+',,0.001')
    Path(job+'.inp').write_text(head+control+bf+end)
Path('fixedtail.inp').write_text(head+motion.replace('0.001, 0.005','0.001, 0.0045')+bf+end)
Path('pull.inp').write_text(head+base[base.index('*Step'):])
Path('auto.inp').write_text((head+amp+step+clamp+temp+end).replace(',Direct User Control','').replace('0.001,0.005',',0.005'))
Path('double.inp').write_text(head+amp+step+clamp+temp+end+step.replace('HEAT','HOLD')+end)
Path('unstable.inp').write_text((head+step+end).replace('0.001,0.005','1.,1.'))

# 非均匀热流与自由形变，同时检验受热面积和温度相关刚度。
Path("mixed.inp").write_text(head+step+"*Dflux\nE1,S2,80.\nE2,S3,80.\n"+end)
# 精确的自由热膨胀路径。末构形速度梯度在单增量内等于热应变。
scale=.02/(1.-.02)/.001
vel="*Boundary,type=VELOCITY\n"
for i,line in enumerate(base.split("*Node,nset=ALL\n")[1].split("*Element")[0].splitlines(),1):
    xyz=list(map(float,line.split(",")[1:]))
    if i>8:xyz[0]-=2
    for j,x in enumerate(xyz,1):vel+="%d,%d,%d,%.15g\n"%(i,j,j,x*scale)
Path("dilate.inp").write_text(head+step.replace("0.005","0.001")+vel+"*Boundary\nALL,11,11,40.\n"+end)
for src,dst in [('pull','adiabat'),('exchange','hot')]:
    content=Path(src+'.inp').read_text().replace("*Bulk Viscosity","*DGFEM THERMOELASTIC, REVERSIBLE=YES\n*Bulk Viscosity")
    Path(dst+'.inp').write_text(content)
Path('weak.inp').write_text(Path('hot.inp').read_text().replace('BF,400.', 'BF,4.e-7'))

# 两步热源继承、局部覆盖和清除。两个单元的温度应分别响应。
nextstep=step.replace('name=HEAT','name=NEXT')
for job,load in [('carry',''),('reset','*Dflux,op=new\n'),('change','*Dflux\nE1,BF,200.\n')]:
    Path(job+'.inp').write_text(Path('exchange.inp').read_text()+nextstep+load+end)
Path('limit.inp').write_text(Path('auto.inp').read_text().replace(',0.005\n',',0.005,,0.001\n'))
Path('hold.inp').write_text(head+amp+step+clamp+temp+end+nextstep+'*Boundary\nALL,11,11,40.\n'+end)
total=amp.replace('name=RISE','name=RISE,time=total time').replace('0.005,40.','0.005,40.,0.010,30.')
Path('total.inp').write_text(head+total+step+clamp+temp+end+nextstep+end)
Path('jump.inp').write_text(head+amp+step+clamp+'*Boundary\n1,11,11,40.\n9,11,11,40.\n'+end)

# 自动步长长程热源、温度相关割线膨胀与无源绝热扩散。
longstep=step.replace(',Direct User Control','').replace('0.001,0.005',',1.0,,0.001')
heat='*Dflux\nE1,BF,80.\nE2,BF,80.\n'
Path('longheat.inp').write_text(head+longstep+clamp+heat+end)
alpha=head.replace('zero=20.\n0.001,','zero=10.\n0.0005,20.\n0.0015,40.')
Path('secant.inp').write_text(alpha+longstep+clamp+heat+end)
cool=Path('shared.inp').read_text().replace(',Direct User Control','').replace('0.01, 0.05',',1.0,,0.001')
Path('diffuse.inp').write_text(cool)
Path('uncapped.inp').write_text(cool.replace(',1.0,,0.001',',10.0'))
for job,period in [('tail','1.0'),('partial','1.00005')]:
    path=longstep.replace(',1.0,,0.001',','+period+',,0.0001')
    Path(job+'.inp').write_text(head+path+clamp+heat+end)

# 常系数理想塑性，两种单元独立加载，同时开启可逆热交换及不可逆发热。
jc=base.replace("*Node,nset","*Physical Constants,absolute zero=-273.15\n*Node,nset")
jc=jc.replace("*Initial Conditions", "*Expansion,zero=20.\n0.001,\n"
              "*Plastic,hardening=JOHNSON COOK\n0.05,0.,1.,0.,1000.,20.\n"
              "*Inelastic Heat Fraction\n0.6,\n*Initial Conditions")
jc=jc.replace("*Bulk Viscosity","*DGFEM THERMOELASTIC, REVERSIBLE=YES\n*Bulk Viscosity")
Path("jc_exchange.inp").write_text(jc)
