#pragma once

#include "../../Core/Node.h"
#include "../../Core/Element.h"
#include "../../Core/Set.h"
#include "../../Core/Section.h"
#include "../../Core/Part.h"
#include "../../Core/Assembly.h"
#include "../../Core/Step.h"
#include "../../Core/TimeControl.h"
#include "../../Core/Material.h"
#include "../../Boundary/BoundaryCondition.h"
#include "../../Boundary/Load.h"
#include "../../Output/OutputManager.h"

#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

namespace DGFEM {

// 有限元模型：模型数据与建模/求解流程合一（原 Model + FemModle 已合并为这一个类）
//
// 对应 Abaqus 关键字逻辑：
//   有限元模型有多个 Part，每个 Part 拥有多个单元；材料属于模型层。
//
// 层级关系完全由「Vector + 指针 + 回程指针」表达：
//
//   FemModle -> Part      parts_       （vector<Part*>，每个元素指向一个 Part）
//   Part     -> Element   Part::elements()    Element::part()   ← 单元由 Part 拥有
//   FemModle -> Element   elementPtrs_ （跨 Part 的汇总索引，不拥有）
//   FemModle -> Node      nodes_       （vector<Node*>，全局节点编号，不按 Part 切分）
//   Part     -> Node      Part::nodes()       Node::part()      ← 由单元引用去重得到
//   Element  -> Node      Element::nodeIds() / Element::nodes()   Node::elements()
//   Element  -> IntPt     Element::integrationPoints()            IntPt::element()
//   FemModle -> Material  materials_   （可被多个 Part 的截面引用）
//
// 数值层面：每个 Node 自持 id/坐标/位移/速度/加速度/质量；
// 节点对象由 Vector<unique_ptr<Node>> 拥有，nodes_ 为 Vector<Node*> 指针视图。
//
// 职责划分（同一类内的两个区块）：
//   「模型是什么」——节点、单元、Part、集合、材料、截面、边界、载荷、分析步；
//   「模型怎么算」——loadFromInp / buildDemoPlate / run（读取、建模、求解、输出）。
//
// 不可拷贝：各类之间靠指针互相引用，拷贝会悬空。
// 不再作为基类使用，析构函数为非虚。
class FemModle {
public:
    FemModle();
    explicit FemModle(std::string name);

    FemModle(const FemModle&) = delete;
    FemModle& operator=(const FemModle&) = delete;
    ~FemModle() = default;

    const std::string& name() const { return name_; }
    void setName(std::string n) { name_ = std::move(n); }

    // ---------------- 流程：读取 / 建模 / 求解 ----------------

    // 从 Abaqus inp 文件装载模型（阶段二）
    bool loadFromInp(const std::string& path);

    // 在内存中创建二维平面应力板模型（阶段一验收用）
    void buildDemoPlate(int nx, int ny, double lx, double ly);

    // 按 Step 类型选择求解器并执行（阶段三起真正有计算）
    void run();

    OutputManager& output() { return output_; }
    const OutputManager& output() const { return output_; }

    // ---------------- 数据：节点 ----------------
    // 返回持久节点对象的指针（由 nodeStore_ 拥有，地址稳定）
    Node* addNode(int id, double x, double y, double z = 0.0);
    Node* findNode(int id);
    const Node* findNode(int id) const;

    const std::vector<Node*>& nodes() const { return nodes_; }
    int numNodes() const { return static_cast<int>(nodes_.size()); }

    // ---------------- 数据：单元 ----------------
    // 单元由 Part 拥有；这里只维护跨 Part 的汇总索引（供求解/输出整段遍历）。
    // Part::addElement 内部调用 registerElement，一般不需要直接调用。
    void registerElement(Element* elem);
    Element* findElement(int id);
    const Element* findElement(int id) const;
    const std::vector<Element*>& elements() const { return elementPtrs_; }
    int numElements() const { return static_cast<int>(elementPtrs_.size()); }

    // ---------------- 数据：Part ----------------
    Part& createPart(const std::string& name);
    // 无 *PART 关键字的输入（模型级 inp / 内存建模）落到这里：无 Part 时建 PART-1
    Part& defaultPart();
    Part* findPart(const std::string& name);
    const std::vector<Part*>& parts() const { return parts_; }
    int numParts() const { return static_cast<int>(parts_.size()); }

    // 取单元节点坐标，写入调用方缓冲区（长度 3*numNodes，布局 [3*a + c]）
    // 通过单元的节点指针直接读取，不再做 id -> 索引 查找
    void elementNodeCoords(const Element& elem, double* out) const;

    // ---------------- 数据：集合 ----------------
    NodeSet& createNodeSet(const std::string& name);
    ElementSet& createElementSet(const std::string& name);
    NodeSet* findNodeSet(const std::string& name);
    ElementSet* findElementSet(const std::string& name);
    const std::map<std::string, NodeSet>& nodeSets() const { return nodeSets_; }
    const std::map<std::string, ElementSet>& elementSets() const { return elemSets_; }

    // ---------------- 数据：材料与截面 ----------------
    Material& addMaterial(std::unique_ptr<Material> mat);
    Material* findMaterial(const std::string& name);
    Section& addSection(std::unique_ptr<Section> sec);
    const std::map<std::string, std::unique_ptr<Material>>& materials() const { return materials_; }
    const std::vector<std::unique_ptr<Section>>& sections() const { return sections_; }

    // ---------------- 数据：边界与载荷 ----------------
    BoundaryCondition& addBoundaryCondition(std::unique_ptr<BoundaryCondition> bc);
    Load& addLoad(std::unique_ptr<Load> load);
    const std::vector<std::unique_ptr<BoundaryCondition>>& boundaryConditions() const { return bcs_; }
    const std::vector<std::unique_ptr<Load>>& loads() const { return loads_; }

    // ---------------- 数据：Assembly / Step / 时间 ----------------
    Assembly& assembly() { return assembly_; }
    const Assembly& assembly() const { return assembly_; }
    Step& addStep(Step step);
    const std::vector<Step>& steps() const { return steps_; }
    TimeControl& timeControl() { return timeControl_; }
    const TimeControl& timeControl() const { return timeControl_; }

    // ---------------- 装配接口 ----------------
    // 建立双向拓扑：单元 -> 节点指针、节点 -> 单元反向邻接
    void buildTopology();
    // 依据 *SOLID SECTION 的 elset->material 关系，为单元挂截面并建立积分点
    void finalizeElements();
    // 由单元集中质量装配节点质量
    void assembleLumpedMass();

    // 输出模型摘要（验收标准：节点、单元、材料、边界和集合的摘要）
    void summary(std::ostream& os) const;

private:
    // 模型名：不设硬编码默认值——由 *HEADING（读取 inp）或显式构造传入
    std::string name_;

    // Vector + 指针：nodeStore_ 拥有节点，nodes_ 为同序指针视图
    std::vector<std::unique_ptr<Node>> nodeStore_;
    std::vector<Node*> nodes_;            // 每个元素指向一个 Node

    std::vector<std::unique_ptr<Part>> partStore_;
    std::vector<Part*> parts_;            // 每个元素指向一个 Part（拥有其单元）

    std::vector<Element*> elementPtrs_;   // 跨 Part 的单元汇总索引（不拥有）

    std::map<std::string, NodeSet> nodeSets_;
    std::map<std::string, ElementSet> elemSets_;
    std::map<std::string, std::unique_ptr<Material>> materials_;
    std::vector<std::unique_ptr<Section>> sections_;
    std::vector<std::unique_ptr<BoundaryCondition>> bcs_;
    std::vector<std::unique_ptr<Load>> loads_;
    Assembly assembly_;
    std::vector<Step> steps_;
    TimeControl timeControl_;

    OutputManager output_;   // 求解流程的输出端

    // 装配期的复用缓冲（避免逐单元分配）
    std::vector<double> coordScratch_;
    std::vector<double> massScratch_;
};

} // namespace DGFEM
