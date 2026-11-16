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
// 数值（id / 坐标 / 位移 / 速度 / 加速度 / 集中质量）直接放在 Node 内：
// 不再有 NodeField SoA 块与 (field*, index) 视图；节点之间不再共享数值容器。
//
//   Node -> Element : elements_  本节点所连接的单元（反向邻接表，双向绑定的回程）
//   Element -> Node : Element::nodes() / Element::nodeIds()
//   Node -> Part    : part_      所属 Part（回程指针）
//   Part -> Node    : Part::nodes()
class Node {
public:
    static constexpr int kDim  = 3;   // 空间维数
    static constexpr int kNDof = 3;   // 每节点平动自由度（ux, uy, uz）

    Node() = default;
    Node(int id, double x, double y, double z = 0.0)
        : id_(id), xyz_{x, y, z} {}

    int getId() const { return id_; }

    // ---- 几何 ----
    double x() const { return xyz_[0]; }
    double y() const { return xyz_[1]; }
    double z() const { return xyz_[2]; }
    std::array<double, kDim> coords() const;
    void setCoords(double x, double y, double z = 0.0);

    // ---- 运动学（按分量访问）----
    double  disp(int c) const { return disp_[static_cast<size_t>(c)]; }
    double& dispRef(int c)    { return disp_[static_cast<size_t>(c)]; }
    void    setDisp(int c, double v) { dispRef(c) = v; }
    std::array<double, kNDof> dispArray() const;

    double  vel(int c) const { return vel_[static_cast<size_t>(c)]; }
    double& velRef(int c)    { return vel_[static_cast<size_t>(c)]; }
    void    setVel(int c, double v) { velRef(c) = v; }
    std::array<double, kNDof> velArray() const;

    double  accel(int c) const { return accel_[static_cast<size_t>(c)]; }
    double& accelRef(int c)    { return accel_[static_cast<size_t>(c)]; }
    void    setAccel(int c, double v) { accelRef(c) = v; }
    std::array<double, kNDof> accelArray() const;

    // ---- 集中质量（由单元装配而来）----
    double mass() const { return mass_; }
    void   addMass(double m) { mass_ += m; }
    void   resetMass() { mass_ = 0.0; }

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
    int id_ = 0;
    std::array<double, kDim>  xyz_{};
    std::array<double, kNDof> disp_{};
    std::array<double, kNDof> vel_{};
    std::array<double, kNDof> accel_{};
    double mass_ = 0.0;

    Part* part_ = nullptr;                 // 回程：所属 Part
    std::vector<Element*> elements_;       // 回程：连接的单元
};

} // namespace DGFEM
