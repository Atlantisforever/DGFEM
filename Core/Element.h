#pragma once

#include <array>
#include <string>
#include <vector>
#include <memory>
#include <cstddef>
#include <optional>

#include "ThermalInput.h"
#include "ElementDofLayout.h"
#include "MaterialPointState.h"

namespace DGFEM {
class Node;

// 接触面只借用节点。reach 为参考面至物理表面的距离，实体面为零。
struct ContactFace {
    std::array<Node*,4> nodes{};
    int count = 0;
    int side = 1;
    double reach = 0.;
    double scale = 0.; // 罚刚度使用的特征长度
    double rate2 = 0.; // 参考构形的波传播时间倒数平方，供自动切向罚刚度估计
    bool solid = false;
};
class Part;
class FemModle;
class RigidBody;
class AdaptiveMesh;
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
//   - 类型描述：dimension_/category_/vtkType_/rulePointCount_/reducedIntegration_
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
    // 模型内从 1 起连续登记，源 Part 的模板单元为 0。
    std::size_t globalElementId() const { return globalElementId_; }
    // 共边邻居。每条局部边预留两个槽，按边号和半边顺序存放。
    struct EdgeNeighbor {
        std::size_t elementId = 0; // 邻居全局编号，0 表示空槽
        int edgeIndex = -1;        // 邻居的局部边号，从 0 开始
        int coarseHalf = -1;       // 粗邻居边上的前半段 0 或后半段 1
        bool reversed = false;     // 两侧局部边的方向是否相反
    };
    static constexpr std::size_t kNeighborsPerEdge = 2;
    const std::vector<EdgeNeighbor>& edgeNeighbors() const noexcept { return edgeAdj_; }
    std::size_t parentId() const noexcept { return parentId_; }
    const std::array<std::size_t, 4>& childIds() const noexcept { return childIds_; }
    int level() const noexcept { return level_; }
    bool meshActive() const noexcept { return active_; }
    const RigidBody* rigid() const noexcept { return rigid_; }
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
    // 单元基础积分规则的点数。对壳单元，此值表示面内积分点数。
    int  numGaussPoints() const { return rulePointCount_; }
    // 实际分配的材料积分点数。包含壳截面厚度积分，初始化前为 0。
    std::size_t materialPointCount() const { return integrationPoints_.size(); }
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
        return g >= 0 && g < static_cast<int>(integrationPoints_.size())
                   ? integrationPoints_[static_cast<size_t>(g)] : nullptr;
    }
    // 校验积分点指针仍属于本单元且索引未错配。
    bool integrationPointsValid() const;
    // 查询指定积分点在整体坐标下的 Cauchy 应力。由具体单元解释其存储分量和局部基。
    virtual std::optional<std::array<std::array<double, 3>, 3>> globalStress(int point) const;

    // 建立积分点及其材料状态（派生类实现各自的积分方案）
    virtual void initializeIntegrationPoints(const Material& mat) = 0;
    // 自适应映射由具体单元定义。未实现的单元拒绝映射，避免误用壳单元的积分规则。
    virtual std::unique_ptr<Element> makeChild(int id, const std::vector<int>& ids) const;
    virtual void mapNode(Node& dst, const std::vector<Node*>& src) const;
    // 细化时由子单元接收母单元状态。
    virtual void mapRefine(const Element& parent);
    // 粗化时由母单元接收同组全部子单元的状态。
    virtual void mapCoarsen(const std::vector<const Element*>& children);
    void clearIntegrationPoints();

    // ---- 截面（材料、厚度等经 Section 间接持有）----
    void setSection(const Section* sec) { section_ = sec; }
    const Section* section() const { return section_; }

    // coords 布局：[3*a + c]，a 局部节点号，c=x/y/z
    // 特征长度：沙漏尺寸/稳定时间步估计用（显式阶段接入）
    virtual double characteristicLength(const double* coords) const = 0;

    // 按输入面标签提供接触几何，不支持的单元显式拒绝。
    virtual ContactFace contactFace(const std::string& label) const;
    // 兼容直接装配入口。各类型的质量算法由 massTerms() 提供。
    virtual void ComputeMass() const;
    // 仅显式声明热学能力的单元参与热装配。一次返回容量、内热流与稳定步长。
    // 本次温度试算只更新热力实体的运动学输入，不提交材料历史。
    virtual void setHeatTrial(double, double) {}
    virtual bool hasHeat() const { return false; }
    virtual HeatTerms heatTerms() const;
    virtual std::array<double,8> heatLoad(const HeatLoad& load) const;
    // 只计算单元贡献，顺序与当前 ElementDofLayout 一致。
    virtual std::vector<double> massTerms() const;
    // 物理质量由 massTerms() 提供。倍率仅作用于机械装配，不能传给材料或热容量。
    double massScale() const { return massScale_; }
    double elementDt() const { return elemDt_; }
    double coupledDt() const { return heatDt_>0. && heatDt_<elemDt_ ? heatDt_ : elemDt_; }
    virtual double rawTimeInc(const Step&, const TimeControl&) const;
    virtual double getTimeInc() const;
    // 返回单元目标步长。rawDt 可选，用于记录补偿前的稳定步长估计。
    virtual double getTimeInc(const Step&, const TimeControl&, double* rawDt = nullptr) const {
        const double dt = getTimeInc();
        if (rawDt) *rawDt = dt;
        return dt;
    }
    virtual void getIntForce(const Step& step, TimeControl* clock) const;
    virtual void getExtForce(const DistributedLoad& load, const std::string& face,
                             double magnitude, bool nlgeom) const;

private:
    friend class FemModle;
    friend class MassScaleManager;
    double massScale_ = 1.; // 相对初始物理质量的绝对倍率
    double elemDt_ = 0.;    // 当前机械增量，含缩放，不含接触
    double heatDt_ = 0.;    // 单元导热与对流上限，不参与机械缩放
    const RigidBody* rigid_ = nullptr; // 模型持有的刚体，普通单元为空
    friend class AdaptiveMesh;
    std::size_t globalElementId_ = 0;
    std::vector<EdgeNeighbor> edgeAdj_; // 共边邻接，每条边两个槽，通过全局编号查找邻居
    std::size_t parentId_ = 0;              // 直接母单元的全局编号，原始单元为 0
    std::array<std::size_t, 4> childIds_{}; // 一分四的子单元全局编号，粗化后保留
    int level_ = 0;                        // 本单元的细化等级，原始单元为 0
    bool active_ = true;                   // 网格激活状态，供自适应拓扑提交更新

protected:
    // 由具体单元按自身拓扑指定边数。每条边最多连接两个细一级的邻居。
    void initEdgeNeighbors(std::size_t edgeCount) {
        edgeAdj_.resize(edgeCount * kNeighborsPerEdge);
    }
    // 校验质量组装所需的布局、材料和积分点，返回本单元的自由度布局。
    const ElementDofLayout& massInputs(const Material*& mat) const;
    // 按局部自由度布局，把已算好的质量和惯量累加到节点。
    void addNodalMass(const ElementDofLayout& layout, const std::vector<double>& mass) const;
    [[noreturn]] void failMass(const char* msg) const;
    // 供尚未实现显式质量算法的派生单元报告错误。
    [[noreturn]] void rejectMass() const;

    // 默认按基础规则点数分配，也可显式指定总点数。
    // 此入口分配材料历史变量、绑定本构和回指，并返回积分点指针数组。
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
    std::array<double,2> shearRef_{}; // 自适应壳的横剪初始偏置，在局部切平面内表示

    int dimension_ = 0;                               // 1=杆梁, 2=平面/壳, 3=实体
    Category category_ = Category::Unknown;
    GeometryShape geometryShape_ = GeometryShape::Unknown;

    int vtkType_ = -1;                                // VTK legacy cell type
    int rulePointCount_ = 0;                         // 基础积分规则点数，壳单元为面内点数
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
