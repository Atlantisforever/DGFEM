#pragma once

#include <array>
#include <string>
#include <vector>
#include <memory>

namespace DGFEM {
class Node;
class Part;
class Section;
class Material;
class MaterialPointState;

// 单元抽象基类（继承 + 多态的根节点）
//
// 所有具体单元（Q4 平面实体、S4R 壳、C3D8 实体、B31 梁、通用多边形……）
// 都从本类派生，通过虚函数向外部提供统一接口：
//   - 拓扑：nodeIds_（来自 inp 的连接关系）/ nodes_（buildTopology 绑定的指针）
//   - 积分点：integrationPoints_（派生类填充，见 initializeIntegrationPoints）
//   - 几何：dimension()/category()/vtkType()/characteristicLength()/lumpedMass()
//
// 设计为「抽象」：dimension/category/vtkType/initializeIntegrationPoints/
// characteristicLength/lumpedMass 均为纯虚或需派生实现，工厂 createElementByType
// 依据 Abaqus 单元类型字符串创建恰当的派生对象。
class Element {
public:
    enum class Category { Solid, Structural, Shell, Beam, Cohesive, Unknown };

    Element(int id, std::string type, const std::vector<int>& nodeIds);
    Element(int id, std::string type, const int* nodeIds, int numNodes);
    virtual ~Element() = default;

    // ---- 标识 ----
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
    void setNodePointers(std::vector<Node*> nodes) { nodes_ = std::move(nodes); }

    // ---- 双向绑定：Element <-> Part ----
    Part* part() const { return part_; }
    void setPart(Part* p) { part_ = p; }

    // ---- 积分点：指针 Vector ----
    virtual int numIntegrationPoints() const {
        return static_cast<int>(integrationPoints_.size());
    }
    const std::vector<MaterialPointState*>& integrationPoints() const {
        return integrationPoints_;
    }
    MaterialPointState* integrationPoint(int g) const {
        return g < static_cast<int>(integrationPoints_.size())
                   ? integrationPoints_[static_cast<size_t>(g)] : nullptr;
    }

    virtual Category category() const { return Category::Unknown; }

    // 是否缩减积分（S4R 的 "R" = Reduced integration）。默认 false（完全积分）；
    // 缩减积分单元由派生类覆盖，并通常配合沙漏控制使用。
    virtual bool reducedIntegration() const { return false; }

    // 空间/结构维度：1=杆梁, 2=平面/壳, 3=实体
    virtual int dimension() const = 0;
    std::string dimensionLabel() const;

    // 该单元在 VTK legacy 格式中的 cell type 整数（见 vtkCellType.h）
    virtual int vtkType() const = 0;

    // 建立积分点及其材料状态（派生类必须填充 integrationPoints_）
    virtual void initializeIntegrationPoints(const Material& mat) = 0;

    // ---- 截面（材料、厚度等经 Section 间接持有）----
    void setSection(const Section* sec) { section_ = sec; }
    const Section* section() const { return section_; }

    // coords 布局：[3*a + c]，a 局部节点号，c=x/y/z
    virtual double characteristicLength(const double* coords) const = 0;
    // out 长度 = numNodes()，集中质量写回调用方缓冲
    virtual void lumpedMass(double density, double thickness,
                            const double* coords, double* out) const = 0;

protected:
    // 派生类登记积分点指针时统一写入 ip->element 回程
    void setIntegrationPoints(std::vector<MaterialPointState*> pts);

    int id_ = 0;
    std::string type_;

    std::vector<int> nodeIds_;                        // 节点 ID Vector
    std::vector<Node*> nodes_;                        // 节点指针 Vector
    std::vector<MaterialPointState*> integrationPoints_; // 积分点指针 Vector

    Part* part_ = nullptr;                            // 回程：所属 Part
    const Section* section_ = nullptr;
};

// 工厂：由 Abaqus 单元类型字符串（大小写不敏感）创建具体单元对象。
// 支持的家族：CPS/CPE(平面实体)、S(壳)、C3D(实体)、B(梁)、T(桁架)、
//            以及通用多边形兜底。未知类型返回 nullptr。
std::unique_ptr<Element> createElementByType(const std::string& type, int id,
                                              const std::vector<int>& nodeIds);

} // namespace DGFEM
