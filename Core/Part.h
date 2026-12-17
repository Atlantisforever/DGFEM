#pragma once

#include "../EngineModle/FEMModel/tool/set/Sets.h"

#include <cstddef>
#include <memory>
#include <string>
#include <unordered_set>
#include <unordered_map>
#include <utility>
#include <vector>

namespace DGFEM {

class FemModle;
class Node;
class Element;
class Section;
class Instance;
class AdaptiveMesh;

// Part：有限元模型的组成部分（对应 Abaqus 的 *PART）
//
// Part 的三种角色由 isDefinition() 和 instance() 区分。
//   - 源定义 Part：isDefinition() == true，读入 *PART 时承载网格与截面声明
//   - 实例计算 Part：由 Instance 独占持有，网格/截面从源定义复制并按实例定位
//   - 模型直属 Part：Assembly 直属几何或无实例的平面 INP，由 FemModle 持有
//
// 类间联络。实例网格的所有权沿 FemModle -> Assembly -> Instance -> Part 建立。
//   Instance -> Part  Instance::part_（独占持有该实例的计算网格）
//   Part -> Instance  instance_（非拥有回指，源定义和直属网格为空）
//   Part -> FemModle  model_（非拥有回指，用于登记和替换模型单元视图）
//   Part -> Element   elementStore_（拥有 unique_ptr）/ elements_（遍历视图）
//   Part -> Node      nodeStore_（拥有实例/源定义网格的节点）/ declaredNodes_（声明序）、
//                     nodes_（绑定后的视图，含单元引用到的其它网格节点）
//   Part -> Section   sectionStore_（本 Part 的截面声明）/ resolvedSections_
//                     （按声明地址缓存的、绑定给单元的计算副本）
//   Element -> Part   Element::part()
//   Node -> Part      Node::part() 返回拓扑归属，内部 owningPart_ 记录存储归属
//
// 节点所有权随作用域变化：实例网格和源定义网格的节点在 nodeStore_；
// 模型与 Assembly 直属节点在 FemModle::nodeStore_，Part 只持有指针。
class Part {
public:
    // 构造/析构在 Part.cpp 定义（那里 Element 是完整类型，vector<unique_ptr> 可正确清理）
    explicit Part(std::string name, bool definition = false);
    ~Part();

    Part(const Part&) = delete;
    Part& operator=(const Part&) = delete;

    const std::string& name() const { return name_; }
    bool isDefinition() const { return definition_; }

    // ---- 非拥有回指到模型和实例 ----
    FemModle* model() const { return model_; }
    void setModel(FemModle* m) { model_ = m; }
    const Instance* instance() const { return instance_; }

    // ---- 单元：Part 拥有 ----
    Element& addElement(std::unique_ptr<Element> elem);
    const std::vector<Element*>& elements() const { return elements_; }
    int numElements() const { return static_cast<int>(elements_.size()); }
    bool edgeReady() const noexcept { return edgeReady_; }
    const std::unordered_set<std::size_t>& coarseIds() const noexcept { return coarseIds_; }

    // ---- 节点：读取时记录声明，拓扑绑定时合并单元引用 ----
    const std::vector<Node*>& nodes() const { return nodes_; }
    const std::vector<Node*>& declaredNodes() const { return declaredNodes_; }
    int numNodes() const { return static_cast<int>(nodes_.size()); }
    void bindNodes();
    void addNode(Node* node);
    Node* addDefinitionNode(int inputId, double x, double y, double z);
    Node* findDeclaredNodeByInputId(int inputId) const;
    Section& addSection(std::unique_ptr<Section> section);
    void inheritSectionsFrom(const Part& definition);
    void inheritSetsFrom(const Part& definition);
    std::vector<const Section*> sections() const;

    Node* findNode(int nodeId) const;
    Element* findElement(int elemId) const;

    void addNodeSet(const std::string& setName) { createNodeSet(setName); }
    NodeSet& createNodeSet(const std::string& setName);
    ElementSet& createElementSet(const std::string& setName);
    const NodeSet* findNodeSet(const std::string& setName) const { return sets_.findNodeSet(setName); }
    const ElementSet* findElementSet(const std::string& setName) const { return sets_.findElementSet(setName); }
    const SetCollection& sets() const { return sets_; }
    const std::vector<std::string>& nodeSetNames() const { return nodeSetNames_; }
    const std::vector<std::string>& elementSetNames() const { return elementSetNames_; }

private:
    friend class FemModle;
    friend class Instance;
    friend class AdaptiveMesh;
    void setInstance(const Instance* instance) { instance_ = instance; }
    Node* ownNode(std::unique_ptr<Node> node);
    void clearElements() noexcept;
    void getMassEl(int nodeId, std::vector<const Element*>& elems) const;
    Section& resolveSection(const Section& declaration);

    std::string name_;
    bool definition_ = false;
    bool edgeReady_ = false; // 初始共边邻接是否已构建
    // 模型节点号到本 Part 单元的拓扑索引，装配查询按激活状态过滤。
    mutable bool massAdjOk_ = false;
    mutable std::unordered_map<int, std::vector<const Element*>> massAdj_;
    // 粗化拓扑候选。按全局母单元号去重，保存直接子单元均为当前激活叶单元的休眠母单元。
    std::unordered_set<std::size_t> coarseIds_;

    // 类间联络。两个回指均为非拥有指针。
    FemModle* model_ = nullptr;          // 加入或替换计算单元时，同步更新模型的单元视图
    const Instance* instance_ = nullptr; // 回指持有本计算 Part 的实例，源定义和直属网格为空

    std::vector<std::unique_ptr<Node>> nodeStore_;         // 源定义或实例独占的节点
    std::vector<std::unique_ptr<Section>> sectionStore_;   // Part 本地截面
    std::unordered_map<const Section*, std::unique_ptr<Section>> resolvedSections_; // 截面声明地址到本 Part 持有的计算副本
    std::vector<std::unique_ptr<Element>> elementStore_;   // 拥有单元
    std::vector<Element*> elements_;                      // 非拥有视图，供模型按 Part 遍历单元
    std::unordered_map<int, std::size_t> elementIndex_;
    std::vector<Node*> nodes_;                            // 绑定后的节点视图，含声明节点及单元引用节点
    std::vector<Node*> declaredNodes_;                    // 本网格声明的节点，含孤立节点，用于实例定位
    std::unordered_set<const Node*> declaredNodeIndex_;   // 按节点地址去重声明记录
    std::unordered_map<int, Node*> declaredNodesByInputId_; // 本网格原始 INP 节点号到节点，供实例和集合解析

    std::vector<std::string> nodeSetNames_;
    std::vector<std::string> elementSetNames_;
    SetCollection sets_;
};

} // namespace DGFEM


