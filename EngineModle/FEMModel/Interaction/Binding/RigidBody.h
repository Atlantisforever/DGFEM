#pragma once

#include <array>
#include <unordered_map>
#include <vector>

namespace DGFEM {
class Node;
class Element;
class FemModle;
class DofManager;

// 用在线质心和中心二阶矩累计质量，避免远离原点时大数相减。
class RigidMass {
public:
    void add(double dm, const std::array<double,3>& x);
    double mass() const { return mass_; }
    const std::array<double,3>& center() const { return mean_; }
    std::array<std::array<double,3>,3> inertia() const;
private:
    double mass_ = 0.;
    std::array<double,3> mean_{}; // 质心
    std::array<std::array<double,3>,3> cov_{}; // ∫ρ(x−c)⊗(x−c)dV
};

// FemModle 持有。节点、单元仍由装配拓扑持有，参考点保存六个运动分量。
class RigidBody {
public:
    RigidBody(Node& ref, const std::vector<const Element*>& elems);
    Node& reference() const { return *ref_; }
    const std::vector<Node*>& nodes() const { return nodes_; }
    const std::vector<const Element*>& elements() const { return elems_; }
    double mass() const { return props_.mass(); }
    double contactMass(const Node& nd) const { return lump_.at(&nd); }
    std::array<double,3> center() const;
    std::array<std::array<double,3>,3> inertia() const;
    const std::array<double,6>& load() const { return load_; }
    const std::array<double,6>& reaction() const { return react_; }
    const std::array<double,6>& fieldRF() const { return fieldRF_; }
    double kinetic(const std::vector<double>* vel) const;

    void initMass(const DofManager& dofs);
    void move(double dt);
    // 切换分析步，先按参考点新速度更新从属节点，供接触装配使用。
    void syncSpeed() { sync(0.); }
    void dynamics(const FemModle& model, double halfDt);
private:
    void sync(double halfDt);
    void sumLoads();
    std::array<double,3> arm() const;
    Node* ref_; // 参考点可以偏离质心
    std::vector<const Element*> elems_;
    std::vector<Node*> nodes_; // 从属节点只随刚体运动，温度单独推进
    std::vector<std::array<double,3>> offset_; // 初始力臂
    RigidMass props_; // 参考构形质量属性
    std::unordered_map<const Node*,double> lump_; // 凝聚前的质量，仅供接触稳定步长估计
    std::array<double,6> load_{}; // 关于当前参考点的外力、外力矩
    std::array<double,6> react_{}; // 给定运动所需约束反力、反力矩
    std::array<double,6> fieldRF_{}; // 显式 RF/RM 输出，区别于含陀螺项的动力学反力
};
} // namespace DGFEM
