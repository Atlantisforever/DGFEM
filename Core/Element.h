#pragma once

#include <string>
#include <vector>
#include <memory>
#include <cstddef>
#include <optional>

#include "ElementDofLayout.h"
#include "MaterialPointState.h"

namespace DGFEM {
class Node;
class Part;
class Section;
class Material;
class TimeControl;
class Step;
class DistributedLoad;

struct ElementNodeCount {
    int minimum;
    int maximum; // 0 表示通用单元类型尚未登记固定上限

    bool allows(int count) const {
        return count >= minimum && (maximum == 0 || count <= maximum);
    }
};

ElementNodeCount connectivityNodeCount(const std::string& type);

// 单元顶层基类（继承 + 多态的根节点）
//
// 全部数据集中在顶层基类：任何层级的派生类（CPS4、ShellElement、S4R、
// GenericElement……）不再持有任何数据成员，只实现行为（虚函数）。
//
// 数据分组：
//   - 拓扑：nodeIds_ 保存连接编号，nodes_ 由 buildTopology 按连接顺序绑定
//   - 类型描述：dimension_/category_/vtkType_/numGaussPoints_/reducedIntegration_
//     （构造时由工厂经派生类构造函数传入，基类只读）
//   - 积分点：integrationPoints_ —— 唯一存储，基类拥有其生命周期；
//     allocateIntegrationPoints 统一分配，派生类只补充几何/积分信息
//   - 关联：part_/section_（回程/弱引用）
//
// 类间联络。单元的拓扑与截面引用是非拥有指针，积分点由单元释放。
//   Part -> Element    Part::elementStore_（unique_ptr 拥有）/ elements_（遍历视图）
//   FemModle -> Element FemModle::elementPtrs_（全模型视图，registerElement 登记）
//   Element -> Part    part_（所属计算 Part，addElement 时设置）
//   Element -> Node    nodeIds_（模型节点号，读取期）/ nodes_（buildTopology 绑定的指针）
//   Node -> Element    Node::elements_（反向邻接，buildTopology 填充）
//   Element -> Section section_（指向本 Part 持有的本地截面或计算副本）
//   实例单元沿 Element::part()、Part::instance()、Instance::assembly() 逐级查询归属。
//   Assembly 直属单元的 Part 没有实例，连接器的各端点可分别查询自己的归属实例。
//
// 本类拥有裸指针资源，禁止拷贝；经 Part::elementStore_（unique_ptr）持有。
class Element {
public:
    enum class Category {
        Solid, Structural, Shell, Beam, Cohesive, Connector, Mass, RotaryInertia,
        Spring, Rigid, Thermal, Acoustic, Electromagnetic, Coupled, Gasket, Surface,
        Unknown, Count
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
    // 不依赖截面的基础布局；截面相关单元在此返回 nullopt，避免返回不完整布局。
    virtual std::optional<ElementDofLayout> dofLayout() const;
    // 对截面相关单元生成完整布局；默认实现保留派生类的 dofLayout() 覆写。
    virtual std::optional<ElementDofLayout> dofLayout(const Section* section) const;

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
    // 单节点连接器只保存实际节点，另记缺省的地面端是否为第一端。
    bool connectorGroundAtFirstEnd() const { return connectorGroundAtFirstEnd_; }
    void setConnectorGroundAtFirstEnd(bool value) { connectorGroundAtFirstEnd_ = value; }

    // ---- 回指持有本单元的 Part，可经该 Part 查询所属实例 ----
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
    // 校验积分点指针仍属于本单元且索引未错配。
    bool integrationPointsValid() const;
    // 查询指定积分点在整体坐标下的 Cauchy 应力。由具体单元解释其存储分量和局部基。
    virtual std::optional<std::array<std::array<double, 3>, 3>> globalStress(int point) const;

    // 建立积分点及其材料状态（派生类实现各自的积分方案）
    virtual void initializeIntegrationPoints(const Material& mat) = 0;
    void clearIntegrationPoints();

    // ---- 截面（材料、厚度等经 Section 间接持有）----
    void setSection(const Section* sec) { section_ = sec; }
    const Section* section() const { return section_; }

    // coords 布局：[3*a + c]，a 局部节点号，c=x/y/z
    // 特征长度：沙漏尺寸/稳定时间步估计用（显式阶段接入）
    virtual double characteristicLength(const double* coords) const = 0;

    // 显式质量入口，由派生单元实现各自的质量算法。
    virtual void ComputeMass() const = 0;
    virtual double getTimeInc() const;
    virtual double getTimeInc(const Step&, const TimeControl&) const { return getTimeInc(); }
    virtual void getIntForce(const Step& step, TimeControl* clock) const;
    virtual void getExtForce(const DistributedLoad& load, const std::string& face,
                             double magnitude, bool nlgeom) const;

protected:
    // 校验质量组装所需的布局、材料和积分点，返回本单元的自由度布局。
    const ElementDofLayout& massInputs(const Material*& mat) const;
    // 按局部自由度布局，把已算好的质量和惯量累加到节点。
    void addNodalMass(const ElementDofLayout& layout, const std::vector<double>& mass) const;
    [[noreturn]] void failMass(const char* msg) const;
    // 供尚未实现显式质量算法的派生单元报告错误。
    [[noreturn]] void rejectMass() const;

    // 派生类初始化积分点的统一入口：按 numGaussPoints_ 分配积分点状态并完成
    // 公共部分（历史变量按材料分配、绑定本构、写回程指针），返回指针数组
    // 供派生类补充几何/积分信息（自然坐标、权重、detJ）
    std::vector<MaterialPointState*>& allocateIntegrationPoints(const Material& mat);
    std::vector<MaterialPointState*>& allocateIntegrationPoints(const Material& mat, std::size_t count);

    // ---- 全部数据（任何派生类不再持有数据成员）----
    int id_ = 0;
    std::string type_;

    // 类间联络。计算单元使用模型节点号，源 Part 内的模板单元暂用原始 INP 节点号。
    std::vector<int> nodeIds_;                        // buildTopology() 按此编号从模型查找节点
    std::vector<Node*> nodes_;                        // 非拥有节点指针，与 nodeIds_ 顺序相同，供单元读取节点状态
    bool connectorGroundAtFirstEnd_ = false;

    int dimension_ = 0;                               // 1=杆梁, 2=平面/壳, 3=实体
    Category category_ = Category::Unknown;
    GeometryShape geometryShape_ = GeometryShape::Unknown;

    int vtkType_ = -1;                                // VTK legacy cell type
    int numGaussPoints_ = 0;                          // 积分点数量
    bool reducedIntegration_ = false;                 // 缩减积分标志
    bool hourglassControl_ = true;                    // 沙漏控制开关

    Part* part_ = nullptr;                            // 非拥有回指，通向持有本单元的 Part 及其 Instance
    const Section* section_ = nullptr;                // 非拥有引用，访问所属 Part 的计算截面及模型材料
    std::vector<MaterialPointState*> integrationPoints_; // 单元持有积分点，由 clearIntegrationPoints() 逐个释放
};

// 工厂：由 Abaqus 单元类型字符串（大小写不敏感）创建具体单元对象。
// 支持的家族：CPS/CPE(平面实体)、S(壳)、C3D(实体)、B(梁)、T(桁架)、
//            以及通用单元。节点数错误时也保留单元，供拓扑阶段诊断。
std::unique_ptr<Element> createElementByType(const std::string& type, int id,
                                             const std::vector<int>& nodeIds);

} // namespace DGFEM
