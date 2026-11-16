#pragma once

#include <string>
#include <vector>

namespace DGFEM {

class Node;
class Part;
class Section;
class Material;
class MaterialPointState;

// 单元基类（超类）：实体/结构/特殊目的单元从此派生
//
// 成员关系（全部用 Vector + 指针表达，且双向可走）：
//
//   Element -> Node          nodeIds_  （节点 ID Vector，来自输入连接关系）
//                            nodes_    （节点指针 Vector，拓扑绑定后与 nodeIds_ 一一对应）
//   Node    -> Element       Node::elements()（反向邻接表）
//   Element -> IntegrationPoint   integrationPoints_（积分点指针 Vector）
//   IntegrationPoint -> Element   MaterialPointState::element()（回程指针）
//   Element -> Part          part_（回程指针）
//   Part    -> Element       Part::elements()
//
// 积分点对象本身由派生类持有（Q4 内为连续数组），基类只保存指针向量，
// 因此「多少个积分点就有多少个指针」而无需知道积分点如何存储。
class Element {
public:
    enum class Category { Solid, Structural, Cohesive, Unknown };

    Element(int id, std::string type, const std::vector<int>& nodeIds);
    Element(int id, std::string type, const int* nodeIds, int numNodes);
    virtual ~Element() = default;

    int getId() const { return id_; }
    const std::string& type() const { return type_; }

    // ---- 节点：ID Vector ----
    int numNodes() const { return static_cast<int>(nodeIds_.size()); }
    const std::vector<int>& nodeIds() const { return nodeIds_; }
    int nodeId(int a) const { return nodeIds_[static_cast<size_t>(a)]; }

    // ---- 节点：指针 Vector（由 FemModle::buildTopology 绑定）----
    const std::vector<Node*>& nodes() const { return nodes_; }
    Node* node(int a) const {
        return a < static_cast<int>(nodes_.size()) ? nodes_[static_cast<size_t>(a)] : nullptr;
    }
    bool topologyBound() const { return nodes_.size() == nodeIds_.size() && !nodes_.empty(); }
    void setNodePointers(std::vector<Node*> nodes);

    // ---- 双向绑定：Element <-> Part ----
    Part* part() const { return part_; }
    void  setPart(Part* p) { part_ = p; }

    // ---- 积分点：指针 Vector ----
    virtual int numIntegrationPoints() const { return static_cast<int>(integrationPoints_.size()); }
    const std::vector<MaterialPointState*>& integrationPoints() const { return integrationPoints_; }
    MaterialPointState* integrationPoint(int g) const {
        return g < static_cast<int>(integrationPoints_.size()) ? integrationPoints_[static_cast<size_t>(g)]
                                                              : nullptr;
    }

    virtual Category category() const { return Category::Unknown; }

    // 维度类型标识：1=1D（杆/梁），2=2D（平面/壳），3=3D（实体）
    virtual int dimension() const = 0;
    // 统一格式的字符串标签："1D" / "2D" / "3D"
    std::string dimensionLabel() const;

    // 建立本单元的积分点及其材料状态（派生类实现，必须填充 integrationPoints_）
    virtual void initializeIntegrationPoints(const Material& mat) = 0;

    // 截面（材料、厚度等截面属性经 Section 间接持有）
    void setSection(const Section* sec) { section_ = sec; }
    const Section* section() const { return section_; }

    // 几何与质量接口由派生类按单元类型实现
    // coords 布局：[3*a + c]，a 为局部节点号，c = x/y/z
    virtual double characteristicLength(const double* coords) const = 0;
    // out 长度 = numNodes()，由调用方复用缓冲区，避免逐单元堆分配
    virtual void lumpedMass(double density, double thickness,
                            const double* coords, double* out) const = 0;

protected:
    // 派生类建立积分点后登记指针；此处统一设置反向指针（ip -> element）
    void setIntegrationPoints(std::vector<MaterialPointState*> pts);

    int id_ = 0;
    std::string type_;

    std::vector<int> nodeIds_;                     // 节点 ID Vector
    std::vector<Node*> nodes_;                     // 节点指针 Vector
    std::vector<MaterialPointState*> integrationPoints_;   // 积分点指针 Vector

    Part* part_ = nullptr;                         // 回程：所属 Part
    const Section* section_ = nullptr;
};

} // namespace DGFEM
