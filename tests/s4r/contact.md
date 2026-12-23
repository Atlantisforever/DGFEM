# S4R 半球与平板接触回归

从仓库根目录运行。前三个测试使用临时目录，半球试验按原始 INP 输出 41 帧。

```powershell
$exe = 'build/windows-x64-release/DGFEM.exe'
python -B tests/s4r/contact_smoke.py $exe
python -B tests/s4r/contact_geometry.py $exe
python -B tests/s4r/contact_finite.py $exe --jobs 3
$dir = 'build/contact-test'
New-Item -ItemType Directory -Force -Path $dir
Copy-Item tests/s4r/s4r_hemisphere_plate_contact.inp $dir
& $exe "$dir/s4r_hemisphere_plate_contact.inp" -vtk
python tests/s4r/check_contact.py $dir "$dir/history.csv"
python -B tests/s4r/contact_amr.py build/contact-amr --exe $exe --max-level 2 --angle-threshold 4
python -B tests/s4r/contact_amr_load_rebind.py $exe build/contact-amr-load-rebind
```

AMR 回归耗时较长，脚本会生成输入和结果；重复运行时请换一个新目录，避免覆盖已有数据。每 500 个增量检查一次，PEEQ 达到 0.045 或转角变化达到 4° 时细化，最多两级。

## 接触算法

模型持有 `ContactManager`，每一行主从面定义对应一个 `ContactDomain`。求解前把实例中的单元面解析成 `ContactFace`，每增量用当前节点坐标刷新主面包围盒树。各域独立搜索，力和稳定频率平方上界分别累加。下一步继承已有接触对，可追加接触对。按 CPSET 选择输出，未指定时汇总所有对。共用节点的 CNORMF 向量相加，CPRESS 标量相加。不同方向的接触建议按组查看。

| 单元虚函数实现 | 面标签 | 投影 | 物理表面位置 |
|---|---|---|---|
| ShellElement，S4R | SPOS 或 SNEG | 双线性四边形 | 参考面加正负侧偏距 |
| ShellElement，S3、S3R | SPOS 或 SNEG | 三角形重心坐标，面外取最近边 | 同上 |
| C3D8R | S1 至 S6 | 外法向四边形 | 实体边界，附加厚度为零 |

壳体初始厚度为 t，截面偏置为 e。沿各侧外法向，SPOS 距离为 (0.5 − e)t，SNEG 距离为 (0.5 + e)t。共享从节点取相邻面片中的最小侧距。当前支持均质等厚截面，接触面到参考面的距离不能为负。实体按有符号间隙计算侵入，搜索盒额外扩展参考面特征长度的一半，该尺寸不计入厚度。

法向罚刚度取 0.1 × min(E₁L₁, E₂L₂)，L 对壳取厚度，对实体取参考面面积平方根。此系数为 DGFEM 的估计。压缩时反力按投影点形函数分配，分离时归零。接触贡献进入内力，当前命中的罚弹簧刚度参与稳定增量估计。

上述罚刚度和节点投影描述默认点面 HARD 路径。有限滑移接触对支持 HARD、LINEAR、主从加权、接触阻尼与库仑摩擦。直接面积分、罚 Mortar 和三种方法的大变形复查见 [P46 F 面面接触验证](../P46F_surface.md)。壳面侧距按初始均匀厚度确定，方向随当前构形更新。

S4R 无摩擦局部细化已接入活动面重解析，半球压板回归覆盖最高二级及 PEEQ/转角双判据。该回归不覆盖粗化或所有跨 Step 重绑情形。暂不支持自动全局接触、自接触、摩擦历史跨 AMR 转移及接触对删除。离散搜索不能保证捕获一步内跨越搜索区域的高速碰撞。

## 验证口径

- 双平板试验初始间隙 0.1 mm，压下 0.11 mm 后再卸载。每个从节点峰值 210 N，两侧合力大小均为 840 N。另检查无效权重、压力关系、输出集合及主从面共用节点时的拒绝路径。
- 几何回归覆盖 12 组主从面组合，另测壳偏置、切向滑移、多个接触对共用主面及 CPSET 筛选。
- 半球试验检查各帧合力、关于全局原点的合力矩、压力非负性、接触起始输出帧以及变形。分析脚本依照该文件的节点和单元顺序分组。前 425 个节点属平板，随后 321 个属半球。应力云图的额外绘图点不计入合力。
- AMR 脚本从固定网格半球输入生成最高二级的局部细化输入，验证接触面在活动子单元切换后重解析，并导出逐帧 L0/L1/L2 单元数、接触合力历史及可拖动网格动画。
- `contact_amr_load_rebind.py` 用短时程在自适应平板上施加 `DSLOAD`，验证切网时分布载荷和接触面都重新绑定到活动叶；同时检查新生成的平板节点确实接收到接触反力。
- CFORCE 输出节点矢量 CNORMF 和 CSHEARF。CSTRESS 输出 CPRESS 和 CSHEAR。当前节点影响面积由相邻面上形函数的面积积分累加得到，CPRESS 取分配的法向力标量除以该面积。按 ModelNodeId 去重。PEEQ 取单元所有截面点最大值。
- 脚本检验接触基本性质，不能代替求解器精度验收。与 Abaqus 比较时应保留各自的实际帧时刻。

如已有 Abaqus 的 hemisphere_contact_history.csv，在 check_contact.py 的命令末尾追加 `--reference <CSV路径>`，将同时生成 history.comparison.csv。参考值为零时相对误差留空。
