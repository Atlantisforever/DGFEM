#pragma once
#include <array>

#include <optional>
#include <string>
#include <vector>

namespace DGFEM {

// 温度列为空表示常量。保留原表，阶段 A 不外推也不选取计算温度。
struct HeatRow {
    double value;                  // 密度、导热率、比热、膨胀系数或弹性模量
    std::optional<double> temp;    // 表格自变量
    double nu = 0.;                // 仅弹性表使用的泊松比
};

struct HeatProps {
    double zero = 0.; // *EXPANSION 的割线参考温度
    std::vector<HeatRow> rho, cond, cp, alpha, elastic;
    std::optional<std::array<double,6>> hardJC; // A, B, n, m, 熔化温度, 转变温度
    std::optional<std::array<double,2>> rateJC; // C, 参考塑性应变率
    std::optional<double> inelasticHeatFraction; // 省略关键字不生热，写关键字留空取 0.9
};

struct FilmBC {
    std::string surface;           // 装配表面名称
    double sink, coeff;            // 环境温度、换热系数
    std::string sinkAmp, filmAmp;  // 环境温度和换热系数可分别随时间变化
    bool touching = true;          // 闭合区停用对流
};

struct HeatLoad {
    std::string target; // 单元标签或 ELSET
    std::string face;   // BF 为体热源，S1 等为表面入热
    double value;       // 单位体积或单位面积的功率
};

struct WeldSource {
    double power;  // net absorbed power
    double sigma;  // Gaussian standard deviation
    std::array<double,3> start, end;
};

struct HeatStep {
    std::optional<WeldSource> weldSource; // active only in the defining step
    std::optional<bool> fluxNew; // 未定义 DFLUX 时继承，NEW 清空前步的分布热源
    bool reversible = false; // 额外的可逆热弹性热源，仅按显式请求开启
    std::vector<HeatLoad> sources;
    bool explicitTD = false;       // 显式温度-位移分析
    double fixedDt = 0.;           // 用户直接指定的增量，0 表示未指定
    std::vector<FilmBC> films;
    std::optional<bool> filmNew;   // NEW 先清空，MOD 仅替换指定表面
};

// 一次积分共用构形和材料查询。正的 outflow 是离开节点的热功率。
struct HeatTerms {
    double volume = 0.; // 当前构形体积，用于应力功与可逆热交换
    std::array<double,8> capacity{}; // 各节点集中热容量
    std::array<double,8> plastic{};  // 塑性生热节点功率，正值为流入
    std::array<double,8> outflow{};  // K T，按单元局部节点排列
    std::array<double,3> flux{};     // HFL，空间坐标下的热流密度
    double temp = 0.;               // 单元体积平均温度
    double dt = 0.;                 // 冻结系数下的热稳定步长下界
    double diffRate = 0.;           // 单元扩散控制频率
    double filmRate = 0.;           // 单位对流系数对应的单元控制频率
};

// 仅为具有温度自由度的节点保留热学装配量。温度本身使用 Node 的 DOF 11。
struct HeatSlot {
    int nodeId;                    // 模型节点号
    double capacity = 0.;          // 集中热容量，独立于力学质量
    double reaction = 0.;          // 给定温度所需的额外热功率
    double power = 0.;             // 节点净热功率，流入为正
    double film = 0.;              // 当前构形下对流入热功率，已计入 power
    double filmK = 0.;             // 该节点各面的 h A 之和，用于热稳定步长
    bool onFilm = false;           // 区分无膜条件与净换热为零
    double fric = 0.;              // 本增量分配的摩擦热量，下一次前向更新使用一次
    double fricRate = 0.;          // 对应的平均热功率，供反热流与输出使用
    bool onFric = false;           // 属于摩擦接触面，含当前未滑动的节点
};
} // namespace DGFEM
