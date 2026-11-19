# 幅值数据结构与 INP 映射

本文说明 Abaqus `*AMPLITUDE` 关键字如何进入 DGFEM 的内存对象，以及每种定义的数据结构和求值关系。

## 1. 总体流程

```text
*AMPLITUDE 关键字行
    -> KeywordRecord
    -> Abaqus_Reader::handleAmplitude
    -> createAmplitude 创建派生对象
    -> 解析 rawLines 数据行
    -> FemModle::addAmplitude 注册
```

`KeywordRecord` 保存三类信息。

| 字段 | 内容 |
|---|---|
| `name` | 关键字名称，例如 `AMPLITUDE` |
| `options` | `NAME`、`DEFINITION`、`TIME`、`VALUE` 等选项 |
| `rawLines` | 关键字后面的原始数据行 |

`handleAmplitude` 负责把文本语义转换为对象。`createAmplitude` 负责选择具体派生类，数据行解析则由读取器按照定义类型分派。

## 2. 基类 `Amplitude`

源码位置为 `EngineModle/FEMModel/tool/Amplitude/Amplitude.h`。

| 成员 | INP 来源 | 含义 |
|---|---|---|
| `name_` | `NAME=` | 幅值名称，用于后续引用 |
| `timeMode_` | `TIME=` | `STEP TIME` 或 `TOTAL TIME` |
| `valueMode_` | `VALUE=` | `RELATIVE` 或 `ABSOLUTE` |
| `params_[0]` | `SCALEX=` | 时间缩放 |
| `params_[1]` | `SCALEY=` | 幅值缩放 |
| `params_[2]` | `SHIFTX=` | 时间平移 |
| `params_[3]` | `SHIFTY=` | 幅值平移 |

`params_` 默认值为 `{1, 1, 0, 0}`。基类不保存具体曲线数据，只负责公共参数和统一求值入口。

`Amplitude::evaluate(time)` 的计算顺序为：

```text
t' = (time - SHIFTX) / SCALEX
A  = SCALEY * value(t') + SHIFTY
```

其中 `value(t')` 由派生类实现。

## 3. `TABULAR`

对应类为 `TabularAmplitude`，也是未指定 `DEFINITION` 时的默认类型。

```text
*AMPLITUDE, NAME=LoadCurve
0.0, 0.0
0.2, 0.05
0.5, 0.5
0.8, 0.95
1.0, 1.0
```

内存结构为：

```cpp
std::vector<std::pair<double, double>> points_;
```

每个元素表示 `{time, amplitude}`。当前读取器会跨所有数据行收集数值，再按相邻两个数配成一个点，因此每两个连续值对应一个 `(x,y)`。

求值使用相邻点之间的线性插值，时间超出首尾范围时使用首值或末值。

## 4. `SMOOTH STEP`

对应类为 `SmoothStepAmplitude`。

```text
*AMPLITUDE, NAME=SmoothCurve, DEFINITION=SMOOTH STEP
0.0, 0.0
0.2, 0.05
0.5, 0.5
0.8, 0.95
1.0, 1.0
```

内存结构为扁平数组：

```cpp
std::vector<double> data_;
```

排列方式为：

```text
{ time_0, amplitude_0, time_1, amplitude_1, ... }
```

第 `i` 个点对应：

```text
time_i      = data_[2 * i]
amplitude_i = data_[2 * i + 1]
```

相邻点之间使用五次光滑阶跃函数：

```text
ξ = (t - t_i) / (t_(i+1) - t_i)
w = ξ^3 * (10 - 15ξ + 6ξ^2)
A = A_i + w * (A_(i+1) - A_i)
```

## 5. `EQUALLY SPACED`

对应类为 `EquallySpacedAmplitude`。

```text
*AMPLITUDE, NAME=Ramp, DEFINITION=EQUALLY SPACED,
FIXED INTERVAL=0.1, BEGIN=0.0
0.0, 1.0, 2.0, 3.0
4.0, 5.0
```

内存结构为：

```cpp
double interval_;
double begin_;
std::vector<double> values_;
```

第 `i` 个幅值的时间由下式生成：

```text
t_i = begin_ + i * interval_
A_i = values_[i]
```

因此数据行只保存幅值，不保存时间。`FIXED INTERVAL` 必须大于零，否则当前读取器跳过该幅值。

## 6. `PERIODIC`

对应类为 `PeriodicAmplitude`。

```text
*AMPLITUDE, NAME=PeriodicCurve, DEFINITION=PERIODIC
2, 6.283185307, 0.0, 0.0
1.0, 0.0, 0.5, 0.25
```

第一行映射为：

| 数据 | 成员 | 含义 |
|---|---|---|
| `N` | `nTerms_` | 谐波项数 |
| `ω0` | `omega0_` | 基础圆频率 |
| `t0` | `t0_` | 起始时间 |
| `a0` | `a0_` | 常数项 |

后续数据按 `a1,b1,a2,b2,...` 交替存入 `cosCoef_` 和 `sinCoef_`。

```text
s(t) = a0 + Σ[a_i cos(iω0(t-t0)) + b_i sin(iω0(t-t0))]
```

## 7. `MODULATED`

对应类为 `ModulatedAmplitude`。数据行只有五个值。

```text
*AMPLITUDE, NAME=ModulatedCurve, DEFINITION=MODULATED
a0, A, t0, ω0, φ0
```

映射为 `a0_`、`amp_`、`t0_`、`omega0_` 和 `phase_`，求值公式为：

```text
s(t) = a0 + A * cos(ω0 * (t - t0) + φ0)
```

## 8. `DECAY`

对应类为 `DecayAmplitude`。

```text
*AMPLITUDE, NAME=DecayCurve, DEFINITION=DECAY
a0, A, t0, τ
```

四个值映射到 `a0_`、`amp_`、`t0_` 和 `tau_`。

```text
t < t0  : s(t) = a0
t >= t0 : s(t) = a0 + A * (1 - exp(-(t - t0) / τ))
```

## 9. `SOLUTION DEPENDENT`

对应类为 `SolutionDependentAmplitude`。

```text
*AMPLITUDE, NAME=SolutionCurve, DEFINITION=SOLUTION DEPENDENT
initial, minimum, maximum
```

三个值映射到 `initial_`、`min_` 和 `max_`。读取阶段的 `value()` 返回初值，边界和上限预留给求解阶段根据状态变量推进。

## 10. INP 引用到边界条件和载荷

```text
*AMPLITUDE, NAME=PullRamp
0.0, 0.0
1.0, 1.0

*BOUNDARY, AMPLITUDE=PullRamp
PullSet, 1, 1, 10.0
```

读取边界条件或载荷时，`AMPLITUDE=PullRamp` 会保存为对象的 `amplitudeName_`。求解阶段通过：

```cpp
Amplitude* amplitude = model.findAmplitude(amplitudeName);
double factor = amplitude->evaluate(time);
```

取得当前时间的幅值系数，再与边界条件或载荷的基准值组合。

## 11. 所有权关系

```text
handleAmplitude
    -> std::unique_ptr<Amplitude> amp
    -> model.addAmplitude(std::move(amp))
    -> amplitudeStore_ 持有对象
    -> amplitudeByName_ 保存名称索引
```

`FemModle` 负责幅值对象的生命周期，不需要手动 `delete`。名称索引中的指针不拥有对象，只用于快速查找。

## 12. 当前实现边界

- 当前支持 `TABULAR`、`EQUALLY SPACED`、`SMOOTH STEP`、`PERIODIC`、`MODULATED`、`DECAY` 和 `SOLUTION DEPENDENT`。
- `BUBBLE`、`USER`、`ACTUATOR` 等未实现定义会输出警告并跳过。
- `TABULAR` 和 `SMOOTH STEP` 的数据会跨行收集后按相邻数值配对。
- Abaqus 官方规定 `SMOOTH` 主要用于 `TABULAR` 和 `EQUALLY SPACED` 在需要时间导数时的平滑处理。当前代码读取了该参数，但普通 `TABULAR` 和 `EQUALLY SPACED` 的导数平滑算法尚未接入 `value()`。

Abaqus 官方关键字说明见 [Abaqus 2026 *AMPLITUDE](https://docs.software.vt.edu/abaqusv2026/English/SIMACAEKEYRefMap/simakey-r-amplitude.htm)。
