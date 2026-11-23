#pragma once

#include <array>
#include <bitset>
#include <cstddef>
#include <vector>

namespace DGFEM {

class Element;
class Part;
class DofManager;

// 节点：自持数值 + 拓扑指针的实体对象
//
// 源 Part 和实例 Part 持有各自的节点。模型与 Assembly 的直属节点由 FemModle 持有。
// 模型的 nodes() 提供计算节点的非拥有视图。
//
// 自由度布局（Vector 按 kMaxDof 容量预留，多场耦合扩展无需改结构）：
//   分量 0..2           平动 ux, uy, uz（实体单元）
//   分量 3..5           转动 rx, ry, rz（壳/梁单元）
//   分量 6..kMaxDof-1   多场耦合预留（温度、孔压、浓度、电势等）
//
// 成员关系（裸指针 + unique_ptr，双向）：
//   Node -> Element   elements_   本节点所连接的单元（反向邻接，双向绑定的回程）
//   Element -> Node   Element::nodes()（拓扑绑定后）/ Element::nodeIds()（模型节点号）
//   Node -> Part      owningPart_ 持有本节点内存的 Part（源定义/实例网格；模型直属为空）
//   Node -> Part      part_       当前拓扑归属的 Part（回程指针，绑定/重建时刷新）
//   Part -> Node      Part::nodeStore_（拥有）/ declaredNodes_、nodes_（指针视图）
//   FemModle -> Node  FemModle::nodeStore_（拥有模型/Assembly 直属节点）/ nodes_（全模型视图）
//   Node -> Instance  沿 owningPart_->instance() 追溯；实例网格节点由此定位到 *INSTANCE
class Node {
public:
    static constexpr int kDim = 3;                    // 空间维数
    static constexpr int kNDofTrans = 3;              // 平动自由度数（ux, uy, uz）
    static constexpr int kNDofRot   = 3;              // 转动自由度数（rx, ry, rz）
    static constexpr int kNDof      = kNDofTrans + kNDofRot;   // 力学自由度数 = 6
    static constexpr int kNDofReserve = 4;            // 多场耦合预留自由度数
    static constexpr int kMaxDof = kNDof + kNDofReserve;  // 每节点自由度容量 = 10

    // ---- 自由度分量索引（0-based）----
    static constexpr int kDofUx = 0, kDofUy = 1, kDofUz = 2;   // 平动
    static constexpr int kDofRx = 3, kDofRy = 4, kDofRz = 5;   // 转动
    static constexpr int kDofField0 = kNDof;                   // 多场预留起始分量

    Node() : Node(0, 0, 0., 0., 0.) {}
    Node(int id, double x, double y, double z = 0.0)
        : Node(id, id, x, y, z) {}
    Node(int id, int externalId, double x, double y, double z)
        : id_(id), externalId_(externalId), globalDofs_(kMaxDof, -1),
          xyz_{x, y, z}, inputCoordinates_{x, y, z} {}

    int getId() const { return id_; }           // 模型内唯一节点编号
    int externalId() const { return externalId_; }  // INP 中的原始节点号（作用域内唯一）

    // ---- 局部自由度 -> 整体自由度 映射（组装专用）----
    // 本节点 kNDof=6 个局部自由度（0..2 平动、3..5 转动），各自映射到
    // 整体系统的一个自由度编号；Vector 按 kMaxDof 容量预留（多场自由度
    // 映射留待多场耦合阶段），-1 = 未映射
    int globalDof(int localDof) const { return globalDofs_[static_cast<size_t>(localDof)]; }
    int globalDofForInputComponent(int component) const {
        return component >= 1 && component <= kMaxDof ? globalDof(component - 1) : -1;
    }
    const std::vector<int>& globalDofs() const { return globalDofs_; }
    using DofMask = std::bitset<kMaxDof>;
    const DofMask& activeDofs() const { return activeDofs_; }

    // ---- 几何 ----
    double x() const { return xyz_[0]; }
    double y() const { return xyz_[1]; }
    double z() const { return xyz_[2]; }
    std::vector<double> coords() const;
    void setCoords(double x, double y, double z = 0.0);
    const std::array<double, kDim>& inputCoordinates() const { return inputCoordinates_; }
    void setInputCoordinates(double x, double y, double z);

    // ---- 平动运动学（分量 0..2）----
    double  disp(int c) const { return disp_[static_cast<size_t>(c)]; }
    double& dispRef(int c)    { return disp_[static_cast<size_t>(c)]; }
    void    setDisp(int c, double v) { dispRef(c) = v; }
    std::array<double, kNDof> dispArray() const;      // 力学自由度整体读出（平动+转动）

    double  vel(int c) const { return vel_[static_cast<size_t>(c)]; }
    double& velRef(int c)    { return vel_[static_cast<size_t>(c)]; }
    void    setVel(int c, double v) { velRef(c) = v; }
    // vel/velN 是整数时间层 v^n，用于输出和速度边界条件。
    // velHalf 是交错半步速度 v^(n+1/2)，用于当前构形推进、内力和接触计算。
    double  velN(int c) const { return vel(c); }
    double& velNRef(int c) { return velRef(c); }
    void    setVelN(int c, double v) { setVel(c, v); }
    double  velHalf(int c) const { return velHalf_[static_cast<size_t>(c)]; }
    double& velHalfRef(int c) { return velHalf_[static_cast<size_t>(c)]; }
    void    setVelHalf(int c, double v) { velHalfRef(c) = v; }
    std::array<double, kNDof> velArray() const;      // v^n
    std::array<double, kNDof> velHalfArray() const;  // v^(n+1/2)

    double  accel(int c) const { return accel_[static_cast<size_t>(c)]; }
    double& accelRef(int c)    { return accel_[static_cast<size_t>(c)]; }
    void    setAccel(int c, double v) { accelRef(c) = v; }
    std::array<double, kNDof> accelArray() const;

    // ---- 转动运动学（分量 3..5，壳/梁单元使用）----
    double  rot(int c) const { return disp_[kDofRx + c]; }        // 转角
    double& rotRef(int c)    { return disp_[kDofRx + c]; }
    void    setRot(int c, double v) { rotRef(c) = v; }

    double  angVel(int c) const { return vel_[kDofRx + c]; }      // 角速度
    double& angVelRef(int c)    { return vel_[kDofRx + c]; }
    void    setAngVel(int c, double v) { angVelRef(c) = v; }
    double  angVelHalf(int c) const { return velHalf_[kDofRx + c]; }
    double& angVelHalfRef(int c) { return velHalf_[kDofRx + c]; }
    void    setAngVelHalf(int c, double v) { angVelHalfRef(c) = v; }

    double  angAccel(int c) const { return accel_[kDofRx + c]; }  // 角加速度
    double& angAccelRef(int c)    { return accel_[kDofRx + c]; }
    void    setAngAccel(int c, double v) { angAccelRef(c) = v; }

    // ---- 通用自由度访问（分量 0..kMaxDof-1，多场耦合预留）----
    double  dof(int i) const { return disp_[static_cast<size_t>(i)]; }
    double& dofRef(int i)    { return disp_[static_cast<size_t>(i)]; }
    void    setDof(int i, double v) { dofRef(i) = v; }

    double  dofVel(int i) const { return vel_[static_cast<size_t>(i)]; }
    void    setDofVel(int i, double v) { vel_[static_cast<size_t>(i)] = v; }
    double  dofVelHalf(int i) const { return velHalf_[static_cast<size_t>(i)]; }
    void    setDofVelHalf(int i, double v) { velHalf_[static_cast<size_t>(i)] = v; }

    double  dofAccel(int i) const { return accel_[static_cast<size_t>(i)]; }
    void    setDofAccel(int i, double v) { accel_[static_cast<size_t>(i)] = v; }

    // ---- 双向绑定：Node -> Element（反向邻接）----
    const std::vector<Element*>& elements() const { return elements_; }
    int  numElements() const { return static_cast<int>(elements_.size()); }
    void addElement(Element* e);       // 去重
    void removeElement(Element* e);
    void clearElements() { elements_.clear(); }
    bool isConnectedTo(const Element* e) const;

    // ---- 双向绑定：Node -> Part ----
    Part* part() const { return part_; }
    void  setPart(Part* p) { part_ = p; }

private:
    friend class DofManager;
    friend class Part;
    void setGlobalDof(int component, int globalDof) noexcept {
        const auto index = static_cast<std::size_t>(component);
        globalDofs_[index] = globalDof;
        activeDofs_[index] = globalDof > 0;
    }

    int id_ = 0;
    int externalId_ = 0;

    // 类间联络。DofManager 写入节点分量对应的全局方程号，未映射的分量为 -1。
    std::vector<int> globalDofs_;
    DofMask activeDofs_;
    // 装配坐标和输入坐标各保存三个分量。
    std::array<double, kDim> xyz_{};
    std::array<double, kDim> inputCoordinates_{};
    // 运动学按 kMaxDof 容量以 Vector 预留存储（平动+转动+多场）
    // （集中质量/转动惯量随显式求解阶段接入；阶段二不做任何求解计算）
    std::vector<double> disp_  = std::vector<double>(kMaxDof, 0.0);
    // 整数时间层速度 v^n：输出、速度边界条件和时间层记录使用
    std::vector<double> vel_   = std::vector<double>(kMaxDof, 0.0);
    // 交错半步速度 v^(n+1/2)：显式内力、接触和当前构形推进使用
    std::vector<double> velHalf_ = std::vector<double>(kMaxDof, 0.0);
    std::vector<double> accel_ = std::vector<double>(kMaxDof, 0.0);

    // 类间联络。以下指针均为非拥有引用，拓扑重建时刷新 part_ 和 elements_。
    Part* owningPart_ = nullptr;           // 持有本节点内存的 Part，由 Part::ownNode() 设置
    Part* part_ = nullptr;                 // 当前拓扑归属的 Part，供作用域查询和自由度统计
    std::vector<Element*> elements_;       // 所有引用本节点的单元，含可能的 Assembly 直属连接器

    // NOTE: Future data members are to be added HERE (kept clearly separated above);
    // follow the project rule: keep data centralized and clearly sectioned.
};

} // namespace DGFEM


