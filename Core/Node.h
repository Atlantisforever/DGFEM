#pragma once

#include <array>
#include <bitset>
#include <cstddef>
#include <optional>
#include <vector>

namespace DGFEM {

class Element;
class Part;
class DofManager;
class FemModle;
class RigidBody;
class AdaptiveMesh;

// 节点：自持数值 + 拓扑指针的实体对象
//
// 源 Part 和实例 Part 持有各自的节点。模型与 Assembly 的直属节点由 FemModle 持有。
// 模型的 nodes() 提供计算节点的非拥有视图。
//
// 自由度槽位（内部下标 = 常规 Abaqus DOF 编号 - 1）：
//   槽位 0..5            机械自由度 1..6（平动/转动）
//   槽位 6..33           常规 Abaqus DOF 7..34（翘曲、压力、温度及其他场变量）
// 预留容量仅提供编号和值的存储；某个元素/分析是否激活该 DOF、其物理方程是否实现，
// 仍由元素布局和相应物理场求解器分别决定。
//
// 成员关系（裸指针 + unique_ptr，双向）：
//   Node -> Element   elements_   本节点所连接的单元（反向邻接，双向绑定的回程）
//   Element -> Node   Element::nodes()（拓扑绑定后）/ Element::nodeIds()（模型节点号）
//   Node -> Part      owningPart_ 持有本节点内存的 Part（源定义/实例网格；模型直属为空）
//   Node -> Part      part_       当前拓扑归属的 Part（回程指针，绑定/重建时刷新）
//   Part -> Node      Part::nodeStore_（拥有）/ declaredNodes_、nodes_（指针视图）
//   FemModle -> Node  FemModle::nodeStore_（拥有模型/Assembly 直属节点）/ nodes_（全模型视图）
//   Node -> Instance  拓扑绑定后通过 Node::part() 再调用 Part::instance() 查找归属实例
class Node {
public:
    static constexpr int kDim = 3;                    // 空间维数
    static constexpr int kNDofTrans = 3;              // 平动自由度数（ux, uy, uz）
    static constexpr int kNDofRot   = 3;              // 转动自由度数（rx, ry, rz）
    static constexpr int kNDof      = kNDofTrans + kNDofRot;   // 力学自由度数 = 6
    static constexpr int kMaxAbaqusDofNumber = 34;    // 当前 Abaqus 常规节点 DOF 编号上限
    static constexpr int kMaxDof = kMaxAbaqusDofNumber; // 内部槽位 0..33 对应 Abaqus DOF 1..34
    static constexpr int kNDofReserve = kMaxDof - kNDof; // 力学 DOF 以外的常规场自由度容量

    // ---- 自由度分量索引（0-based）----
    static constexpr int dofIndexFromAbaqusNumber(int number) noexcept { return number - 1; }
    static constexpr int kDofUx = 0, kDofUy = 1, kDofUz = 2;
    static constexpr int kDofRx = 3, kDofRy = 4, kDofRz = 5;
    static constexpr int kDofWarping = 6;
    static constexpr int kDofPressure = 7;
    static constexpr int kDofElectricPotential = 8;
    static constexpr int kDofConnectorMaterialFlow = 9;
    static constexpr int kDofTemperature = 10;
    static constexpr int kDofSlurryConcentration = 30;
    static constexpr int kDofElectrolytePotential = 31;
    static constexpr int kDofIonConcentration = 32;
    static constexpr int kDofSpeciesConcentration = 33;
    static constexpr int kDofField0 = 6; // 兼容旧名称；并非所有多场变量的统一起始位置

    struct DofForce {
        double internal = 0.0;
        double external = 0.0;
        double damping = 0.0;
    };
    struct DofMotion {
        double disp = 0.0;
        double halfVel = 0.0;
    };

    Node() : Node(0, 0, 0., 0., 0.) {}
    Node(int id, double x, double y, double z = 0.0)
        : Node(id, id, x, y, z) {}
    Node(int id, int externalId, double x, double y, double z)
        : id_(id), externalId_(externalId), globalDofs_(kMaxDof, -1),
          xyz_{x, y, z}, inputCoordinates_{x, y, z} {
        solveDofs_.fill(-1);
    }

    int getId() const { return id_; }           // 模型内唯一节点编号
    int externalId() const { return externalId_; }  // INP 中的原始节点号（作用域内唯一）

    struct Origin {
        std::array<int, 2> endIds{}; // 生成边中点的两端全局节点号，按编号排序
        std::size_t parentId = 0;   // 生成中心点的母单元全局编号
    };
    const Origin& origin() const noexcept { return origin_; }
    bool hanging() const noexcept { return hanging_; }
    bool meshActive() const noexcept { return active_; }
    const RigidBody* rigid() const noexcept { return rigid_; }
    bool rigidRef() const noexcept { return isRef_; }

    // 稳定全局编号首次分配后保留，-1 表示该分量从未编号。
    int globalDof(int localDof) const {
        return localDof >= 0 && localDof < kMaxDof
            ? globalDofs_[static_cast<size_t>(localDof)] : -1;
    }
    // 根据 INP/Abaqus 的 1-based DOF 编号查询全局方程号。
    int globalDofForInputComponent(int abaqusDofNumber) const {
        return abaqusDofNumber >= 1 && abaqusDofNumber <= kMaxAbaqusDofNumber
            ? globalDof(dofIndexFromAbaqusNumber(abaqusDofNumber)) : -1;
    }
    const std::vector<int>& globalDofs() const { return globalDofs_; }
    // 当前求解槽从 1 连续编号，-1 表示该分量不参与本轮独立推进。
    int solveDof(int localDof) const noexcept {
        return localDof >= 0 && localDof < kMaxDof
            ? solveDofs_[static_cast<std::size_t>(localDof)] : -1;
    }
    using DofMask = std::bitset<kMaxDof>;
    const DofMask& activeDofs() const { return activeDofs_; }

    // ---- 几何 ----
    double x() const { return xyz_[0]; }
    double y() const { return xyz_[1]; }
    double z() const { return xyz_[2]; }
    std::vector<double> coords() const;
    // 装配后的参考坐标保持固定，当前坐标由已提交的平动位移得到。
    std::array<double, kDim> currentCoords() const {
        return {xyz_[0] + disp_[0], xyz_[1] + disp_[1], xyz_[2] + disp_[2]};
    }
    void setCoords(double x, double y, double z = 0.0);
    const std::array<double, kDim>& inputCoordinates() const { return inputCoordinates_; }
    void setInputCoordinates(double x, double y, double z);

    // 可选的节点厚度场值；仅在所属 ShellSection 启用 NODAL THICKNESS 时使用。
    std::optional<double> nodalThickness() const { return nodalThickness_; }
    void setNodalThickness(double thickness);
    void clearNodalThickness() noexcept { nodalThickness_.reset(); }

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

    // ---- 通用节点自由度值访问（内部槽位 0..kMaxDof-1）----
    // 温度仅由自由度 11 保存。初温用于参考构形的密度，推进温度不改变它。
    double temp() const { return dof(kDofTemperature); }
    double initTemp() const { return initTemp_; }
    void setInitTemp(double t) { initTemp_ = t; setDof(kDofTemperature, t); }
    double  dof(int i) const { return disp_[static_cast<size_t>(i)]; }
    double& dofRef(int i)    { return disp_[static_cast<size_t>(i)]; }
    void    setDof(int i, double v) { dofRef(i) = v; }

    double  dofVel(int i) const { return vel_[static_cast<size_t>(i)]; }
    void    setDofVel(int i, double v) { vel_[static_cast<size_t>(i)] = v; }
    double  dofVelHalf(int i) const { return velHalf_[static_cast<size_t>(i)]; }
    void    setDofVelHalf(int i, double v) { velHalf_[static_cast<size_t>(i)] = v; }

    double  dofAccel(int i) const { return accel_[static_cast<size_t>(i)]; }
    void    setDofAccel(int i, double v) { accel_[static_cast<size_t>(i)] = v; }

    // 每个机械自由度的显式更新。结果用于试算，验收后才写回节点。
    static double accelFromVel(double oldVel, double newVel, double dt) noexcept;
    static double advanceVel(double velocity, double acceleration, double dt) noexcept;
    static double advanceDisp(double disp, double halfVel, double dt) noexcept;
    void updateHalfVel(double halfDt);
    void setHalfVel(int comp, double vel);
    void updateDisp(double dt, bool nlgeom);
    void setMechDisp(int comp, double disp);

    // 已接受状态的机械装配结果。槽位 0..2 是集中质量与力，
    // 槽位 3..5 是集中转动惯量与力矩。阻尼项在运动方程右端被扣除。
    double dofMass(int i) const { return activeMechDof(i) ? mass_[i] : 0.0; }
    double dofIntForce(int i) const { return activeMechDof(i) ? intForces_[i] : 0.0; }
    double dofExtForce(int i) const { return activeMechDof(i) ? extForces_[i] : 0.0; }
    double dofDampForce(int i) const { return activeMechDof(i) ? dampForces_[i] : 0.0; }
    double dofForce(int i) const { return activeMechDof(i) ? forces_[i] : 0.0; }
    void clearForce() noexcept;
    // 累加单元分配到此自由度的平动质量或转动惯量。
    void addDofMass(int component, double value);
    void addIntForce(int comp, double force);
    void addExtForce(int comp, double force);
    void addDampForce(int comp, double force);
    DofForce dofForces(int comp) const noexcept {
        return {dofIntForce(comp), dofExtForce(comp), dofDampForce(comp)};
    }
    void setDofForces(int comp, const DofForce& force) noexcept;
    // 单元直接读取节点当前位移和半步速度。
    DofMotion Motion(int comp) const noexcept {
        return {dof(comp), dofVelHalf(comp)};
    }
    double forceAccel(int comp) const;

    // ---- 反向邻接到引用本节点的单元 ----
    const std::vector<Element*>& elements() const { return elements_; }
    int  numElements() const { return static_cast<int>(elements_.size()); }
    void addElement(Element* e);       // 去重
    void removeElement(Element* e);
    void clearElements() { elements_.clear(); }
    bool isConnectedTo(const Element* e) const;

    // ---- 节点拓扑归属，实例节点可继续回查 Instance ----
    Part* part() const { return part_; }
    void  setPart(Part* p) { part_ = p; }

private:
    using Mass = std::array<double, kNDof>;
    bool activeMechDof(int i) const noexcept {
        return i>=0 && i<kNDof && (activeDofs_[i] || (active_ && hanging_) ||
            (active_ && rigid_ && !isRef_ && i<kNDofTrans));
    }
    friend class DofManager;
    friend class FemModle;
    const RigidBody* rigid_ = nullptr; // 仅约束机械运动，热自由度仍然独立
    bool isRef_ = false; // 参考点由刚体方程求加速度
    // 同一校验可用于正式质量和候选装配缓冲区。
    void sumMass(Mass& mass, int comp, double val) const;
    friend class Part;
    friend class AdaptiveMesh;
    void swapMass(Mass& mass) noexcept {
        mass_.swap(mass);
    }
    void sumForce(int comp) noexcept;
    void setSolveDof(int component, int slot) noexcept {
        const auto index = static_cast<std::size_t>(component);
        solveDofs_[index] = slot;
        activeDofs_[index] = slot > 0;
    }

    int id_ = 0;
    int externalId_ = 0;
    Origin origin_{};       // 原始节点的来源保持全 0
    bool hanging_ = false; // 活动共边中点，受主节点控制，不独立推进
    double initTemp_ = 0.; // 初始温度
    bool active_ = false;   // 网格激活状态，建立自适应拓扑后按有效连接判定

    // 类间联络。DofManager 分别登记稳定编号和当前求解槽。
    std::vector<int> globalDofs_;         // 历史编号，休眠时保留
    std::array<int, kMaxDof> solveDofs_; // 当前求解槽，仅激活独立分量有效
    DofMask activeDofs_;
    // 装配坐标和输入坐标各保存三个分量。
    std::array<double, kDim> xyz_{};
    std::array<double, kDim> inputCoordinates_{};
    // 节点厚度场的可选值；未设置表示使用截面自身的均匀厚度。
    std::optional<double> nodalThickness_;
    // 节点解变量按常规 DOF 槽位存储；具体物理场是否参与求解取决于相应求解器。
    std::vector<double> disp_  = std::vector<double>(kMaxDof, 0.0);
    // 整数时间层速度 v^n：输出、速度边界条件和时间层记录使用
    std::vector<double> vel_   = std::vector<double>(kMaxDof, 0.0);
    // 交错半步速度 v^(n+1/2)：显式内力、接触和当前构形推进使用
    std::vector<double> velHalf_ = std::vector<double>(kMaxDof, 0.0);
    std::vector<double> accel_ = std::vector<double>(kMaxDof, 0.0);
    Mass mass_{};
    std::array<double, kNDof> intForces_{};  // 内力
    std::array<double, kNDof> extForces_{};  // 外力
    std::array<double, kNDof> dampForces_{}; // 阻尼力
    std::array<double, kNDof> forces_{};     // 合力：外力 - 内力 - 阻尼力

    // 类间联络。以下指针均为非拥有引用，拓扑重建时刷新 part_ 和 elements_。
    Part* owningPart_ = nullptr;           // 持有本节点内存的 Part，由 Part::ownNode() 设置
    Part* part_ = nullptr;                 // 当前拓扑归属的 Part，供作用域查询和自由度统计
    std::vector<Element*> elements_;       // 所有引用本节点的单元，含可能的 Assembly 直属连接器

    // NOTE: Future data members are to be added HERE (kept clearly separated above);
    // follow the project rule: keep data centralized and clearly sectioned.
};

} // namespace DGFEM


