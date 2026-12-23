#pragma once
#include "ContactManager.h"

namespace DGFEM {

// 投影到从面切平面后的二维坐标。坐标原点随从面移动。
struct ContactUV {
    double u = 0., v = 0.;
};

// 面面积分与罚 Mortar 共用重叠分片、摩擦本构和两侧力装配。
// 只有法向弱式的离散不同。每个主从方向保存自己的历史。
class SurfaceContact : public ContactDomain {
public:
    void accept() override;

protected:
    // 一条记录对应重叠三角形上的一个积分点，刚度和阻尼均按单位面积计。
    struct Sample {
        const Face* slave = nullptr;
        Hit hit;                         // 主面、主面形函数、投影方向和压入深度
        std::array<double,4> shape{};     // 从面形函数
        double area = 0., speed = 0.;     // 当前积分权重与法向相对速度
        double kn = 0., kt = 0., cn = 0., ct = 0.;
        double press = 0.;                // 未乘主从权重的接触压力
    };
    virtual void pressure(std::vector<Sample>& quad) const;
    virtual bool weightedGap() const { return false; }

private:
    struct State {
        std::array<double,3> slip{}, normal{};
        double kt = 0., speed = 0.;       // 切向斜率与上次接受的法向速度
    };
    // 重叠边界沿主面滑动时，按从面材料位置找旧分片，不能靠新旧积分点序号配对。
    struct Patch {
        std::array<ContactUV,3> corners{}; // 与六个积分点同一投影平面上的三角形
        std::array<State,6> state{};
    };
    struct Footprint {
        std::array<ContactUV,4> xy{};     // 该构形下从面角点的投影，每个从面只存一次
        std::vector<Patch> patches;
    };
    std::vector<Footprint> old_, trial_;  // 从面序号 -> 已接受、试算的重叠区域
    std::vector<Sample> quad_;
    void integrate(double dt, double visc) override;
    void visit(std::size_t id, const Box& box, std::size_t slave);
    void overlap(std::size_t slave, const Face& main);
    State history(std::size_t face, const Sample& q) const;
    static double interpolate(const Sample& q, std::array<double,3>& x, std::array<double,3>& vel);
    void stiffness(Sample& q, double visc);
    State scatter(const Sample& q, const State& prior, double dt);
};

// 采用从面一阶形函数作为乘子基，行和集中，显式消去法向乘子。
class MortarContact final : public SurfaceContact {
protected:
    void pressure(std::vector<Sample>& quad) const override;
    bool weightedGap() const override { return true; }
};
} // namespace DGFEM
