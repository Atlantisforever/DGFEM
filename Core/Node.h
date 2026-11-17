#pragma once

#include <array>
#include <cstddef>
#include <vector>

namespace DGFEM {

class Element;
class Part;

// 节点：自持数值 + 拓扑指针的实体对象
//
// 由 FemModle 的 vector<unique_ptr<Node>> 拥有（地址稳定，可安全取指针），
// 指针视图 vector<Node*> nodes_ 提供按索引遍历。
//
// 自由度布局（Vector 按 kMaxDof 容量预留，多场耦合扩展无需改结构）：
//   分量 0..2           平动 ux, uy, uz（实体单元）
//   分量 3..5           转动 rx, ry, rz（壳/梁单元）
//   分量 6..kMaxDof-1   多场耦合预留（温度、孔压、浓度、电势等）
//
//   Node -> Element : elements_  本节点所连接的单元（反向邻接表，双向绑定的回程）
//   Element -> Node : Element::nodes() / Element::nodeIds()
//   Node -> Part    : part_      所属 Part（回程指针）
//   Part -> Node    : Part::nodes()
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

    Node() = default;
    Node(int id, double x, double y, double z = 0.0)
        : id_(id), xyz_{x, y, z} {}

    int getId() const { return id_; }   // 整体ID（inp 中的节点编号）

    // ---- 局部自由度 -> 整体自由度 映射（组装专用）----
    // 本节点 kNDof=6 个局部自由度（0..2 平动、3..5 转动），各自映射到
    // 整体系统的一个自由度编号；Vector 按 kMaxDof 容量预留（多场自由度
    // 映射留待多场耦合阶段），-1 = 未映射
    int globalDof(int localDof) const { return globalDofs_[static_cast<size_t>(localDof)]; }
    void setGlobalDof(int localDof, int g) { globalDofs_[static_cast<size_t>(localDof)] = g; }
    const std::vector<int>& globalDofs() const { return globalDofs_; }
    void assignGlobalDofs(int baseDof);   // 连续编号：globalDofs_[i] = baseDof + i

    // ---- 几何 ----
    double x() const { return xyz_[0]; }
    double y() const { return xyz_[1]; }
    double z() const { return xyz_[2]; }
    std::vector<double> coords() const;
    void setCoords(double x, double y, double z = 0.0);

    // ---- 平动运动学（分量 0..2）----
    double  disp(int c) const { return disp_[static_cast<size_t>(c)]; }
    double& dispRef(int c)    { return disp_[static_cast<size_t>(c)]; }
    void    setDisp(int c, double v) { dispRef(c) = v; }
    std::array<double, kNDof> dispArray() const;      // 力学自由度整体读出（平动+转动）

    double  vel(int c) const { return vel_[static_cast<size_t>(c)]; }
    double& velRef(int c)    { return vel_[static_cast<size_t>(c)]; }
    void    setVel(int c, double v) { velRef(c) = v; }
    std::array<double, kNDof> velArray() const;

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

    double  angAccel(int c) const { return accel_[kDofRx + c]; }  // 角加速度
    double& angAccelRef(int c)    { return accel_[kDofRx + c]; }
    void    setAngAccel(int c, double v) { angAccelRef(c) = v; }

    // ---- 通用自由度访问（分量 0..kMaxDof-1，多场耦合预留）----
    double  dof(int i) const { return disp_[static_cast<size_t>(i)]; }
    double& dofRef(int i)    { return disp_[static_cast<size_t>(i)]; }
    void    setDof(int i, double v) { dofRef(i) = v; }

    double  dofVel(int i) const { return vel_[static_cast<size_t>(i)]; }
    void    setDofVel(int i, double v) { vel_[static_cast<size_t>(i)] = v; }

    double  dofAccel(int i) const { return accel_[static_cast<size_t>(i)]; }
    void    setDofAccel(int i, double v) { accel_[static_cast<size_t>(i)] = v; }

    // ---- 集中质量/转动惯量（由单元装配而来，对角阵按自由度存储）----
    double mass() const { return lumpedMass_[0]; }        // 平动集中质量（每平动自由度）
    void   addMass(double m);                             // 加到平动分量 0..2
    double rotaryInertia(int c) const { return lumpedMass_[kDofRx + c]; }  // 转动惯量
    void   addRotaryInertia(double I);                    // 加到转动分量 3..5
    void   resetMass();                                   // 清零全部质量/惯量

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
    int id_ = 0;                 // 整体ID（inp 中的节点编号）

    // 局部自由度 -> 整体自由度编号映射（组装专用；-1 = 未映射）
    std::vector<int> globalDofs_ = std::vector<int>(kMaxDof, -1);
    // 节点坐标（x, y, z）：Vector 预留 kDim 个分量位置
    std::vector<double> xyz_ = std::vector<double>(kDim, 0.0);
    // 运动学与质量按 kMaxDof 容量以 Vector 预留存储（平动+转动+多场）
    std::vector<double> disp_  = std::vector<double>(kMaxDof, 0.0);
    std::vector<double> vel_   = std::vector<double>(kMaxDof, 0.0);
    std::vector<double> accel_ = std::vector<double>(kMaxDof, 0.0);
    std::vector<double> lumpedMass_ = std::vector<double>(kMaxDof, 0.0);  // 对角集中质量/转动惯量

    Part* part_ = nullptr;                 // 回程：所属 Part
    std::vector<Element*> elements_;       // 回程：连接的单元

    // NOTE: Future data members are to be added HERE (kept clearly separated above);
    // follow the project rule: keep data centralized and clearly sectioned.
};

} // namespace DGFEM
