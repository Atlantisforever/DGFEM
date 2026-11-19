#pragma once

#include <string>
#include <vector>
#include <memory>
#include <cstddef>

#include "MaterialPointState.h"

namespace DGFEM {
class Node;
class Part;
class Section;
class Material;

// 单元顶层基类（继承 + 多态的根节点）
//
// 全部数据集中在顶层基类：任何层级的派生类（CPS4、ShellElement、S4R、
// GenericElement……）不再持有任何数据成员，只实现行为（虚函数）。
//
// 数据分组：
//   - 拓扑：nodeIds_（来自 inp 的连接关系）/ nodes_（buildTopology 绑定的指针）
//   - 类型描述：dimension_/category_/vtkType_/numGaussPoints_/reducedIntegration_
//     （构造时由工厂经派生类构造函数传入，基类只读）
//   - 积分点：integrationPoints_ —— 唯一存储，基类拥有其生命周期；
//     allocateIntegrationPoints 统一分配，派生类只补充几何/积分信息
//   - 关联：part_/section_（回程/弱引用）
//
// 本类拥有裸指针资源，禁止拷贝；经 Part::elementStore_（unique_ptr）持有。
class Element {
public:
    enum class Category {
        Solid, Structural, Shell, Beam, Cohesive,
        Thermal, Acoustic, Electromagnetic, Coupled, Gasket, Surface, Unknown, Count
    };
    // 几何形状只描述单元拓扑，不参与力学计算。由工厂创建时根据
    // Abaqus 类型确定，供后续网格/云图输出模块统一查询。
    enum class GeometryShape {
        Unknown, Vertex1, Line2, Line3, Triangle3, Triangle6, Quad4, Quad8, Quad9,
        Tetra4, Tetra10, Hex8, Hex20, Wedge6, Wedge15, Pyramid5
    };

    // 完整构造：类型描述一并传入（派生类不保存任何数据）
    Element(int id, std::string type, const std::vector<int>& nodeIds,
            int dimension, Category category, int vtkType,
            int numGaussPoints, bool reducedIntegration = false);
    virtual ~Element();

    Element(const Element&) = delete;
    Element& operator=(const Element&) = delete;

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

    // ---- 类型描述（数据在基类，只读）----
    Category category() const { return category_; }
    GeometryShape geometryShape() const { return geometryShape_; }
    const char* geometryShapeName() const;
    // 空间/结构维度：1=杆梁, 2=平面/壳, 3=实体
    int dimension() const { return dimension_; }
    std::string dimensionLabel() const;
    // 该单元在 VTK legacy 格式中的 cell type 整数（见 vtkCellType.h）
    int vtkType() const { return vtkType_; }
    // 是否缩减积分（S4R 的 "R" = Reduced integration）；
    // 缩减积分单元通常配合沙漏控制使用。
    bool reducedIntegration() const { return reducedIntegration_; }
    int  numGaussPoints() const { return numGaussPoints_; }
    // Keep category metadata in the polymorphic base so diagnostics remain
    // valid when new element families are added.
    static constexpr std::size_t categoryCount() {
        return static_cast<std::size_t>(Category::Count);
    }
    static const char* categoryName(Category category);
    // 沙漏控制开关（缩减积分壳默认开启）
    bool hourglassControl() const { return hourglassControl_; }
    void setHourglassControl(bool on) { hourglassControl_ = on; }

    // ---- 积分点：指针 Vector（唯一存储，基类拥有生命周期）----
    int numIntegrationPoints() const {
        return static_cast<int>(integrationPoints_.size());
    }
    const std::vector<MaterialPointState*>& integrationPoints() const {
        return integrationPoints_;
    }
    MaterialPointState* integrationPoint(int g) const {
        return g < static_cast<int>(integrationPoints_.size())
                   ? integrationPoints_[static_cast<size_t>(g)] : nullptr;
    }

    // 建立积分点及其材料状态（派生类实现各自的积分方案）
    virtual void initializeIntegrationPoints(const Material& mat) = 0;

    // ---- 截面（材料、厚度等经 Section 间接持有）----
    void setSection(const Section* sec) { section_ = sec; }
    const Section* section() const { return section_; }

    // coords 布局：[3*a + c]，a 局部节点号，c=x/y/z
    // 特征长度：沙漏尺寸/稳定时间步估计用（显式阶段接入）
    virtual double characteristicLength(const double* coords) const = 0;

protected:
    // 派生类初始化积分点的统一入口：按 numGaussPoints_ 分配积分点状态并完成
    // 公共部分（历史变量按材料分配、绑定本构、写回程指针），返回指针数组
    // 供派生类补充几何/积分信息（自然坐标、权重、detJ）
    std::vector<MaterialPointState*>& allocateIntegrationPoints(const Material& mat);

    // ---- 全部数据（任何派生类不再持有数据成员）----
    int id_ = 0;
    std::string type_;

    std::vector<int> nodeIds_;                        // 节点 ID Vector
    std::vector<Node*> nodes_;                        // 节点指针 Vector

    int dimension_ = 0;                               // 1=杆梁, 2=平面/壳, 3=实体
    Category category_ = Category::Unknown;
    GeometryShape geometryShape_ = GeometryShape::Unknown;

    int vtkType_ = -1;                                // VTK legacy cell type
    int numGaussPoints_ = 0;                          // 积分点数量
    bool reducedIntegration_ = false;                 // 缩减积分标志
    bool hourglassControl_ = true;                    // 沙漏控制开关

    Part* part_ = nullptr;                            // 回程：所属 Part
    const Section* section_ = nullptr;
    std::vector<MaterialPointState*> integrationPoints_;  // 积分点（唯一存储，拥有资源）

    // NOTE: Future data members are to be added HERE in this top-level base class,
    // kept clearly separated in the section above;
    // derived classes must stay free of data members.
};

// 工厂：由 Abaqus 单元类型字符串（大小写不敏感）创建具体单元对象。
// 支持的家族：CPS/CPE(平面实体)、S(壳)、C3D(实体)、B(梁)、T(桁架)、
//            以及通用多边形兜底。未知类型返回 nullptr。
std::unique_ptr<Element> createElementByType(const std::string& type, int id,
                                             const std::vector<int>& nodeIds);

} // namespace DGFEM


