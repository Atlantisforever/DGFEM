#pragma once

#include <memory>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace DGFEM {

class FemModle;
class Node;
class Element;
class Section;

// Part：有限元模型的组成部分（对应 Abaqus 的 *PART）
// 单元的所有权在这里（elementStore_ 持有 unique_ptr）；FemModle 只做汇总索引。
//
// 成员关系（Vector + 指针，双向）：
//   Part  -> Element   elementStore_（拥有）/ elements_（指针视图）
//   Element -> Part    Element::part()
//   Part  -> Node      nodes_    （由单元的节点去重得到，不拥有）
//   Node  -> Part      Node::part()
//   Part  -> FemModle  model_    （回程指针）
class Part {
public:
    // 构造/析构在 Part.cpp 定义（那里 Element 是完整类型，vector<unique_ptr> 可正确清理）
    explicit Part(std::string name);
    ~Part();

    Part(const Part&) = delete;
    Part& operator=(const Part&) = delete;

    const std::string& name() const { return name_; }

    // ---- 双向绑定：Part <-> FemModle ----
    FemModle* model() const { return model_; }
    void setModel(FemModle* m) { model_ = m; }

    // ---- 单元：Part 拥有 ----
    Element& addElement(std::unique_ptr<Element> elem);
    const std::vector<Element*>& elements() const { return elements_; }
    int numElements() const { return static_cast<int>(elements_.size()); }

    // ---- 节点：由单元引用去重得到 ----
    const std::vector<Node*>& nodes() const { return nodes_; }
    int numNodes() const { return static_cast<int>(nodes_.size()); }
    void bindNodes();
    void addNode(Node* node);
    void addSection(const Section* section);
    const std::vector<const Section*>& sections() const { return sections_; }

    Node* findNode(int nodeId) const;
    Element* findElement(int elemId) const;

    void addNodeSet(const std::string& setName);
    void addElementSet(const std::string& setName);
    const std::vector<std::string>& nodeSetNames() const { return nodeSetNames_; }
    const std::vector<std::string>& elementSetNames() const { return elementSetNames_; }

private:
    std::string name_;
    FemModle* model_ = nullptr;

    std::vector<std::unique_ptr<Element>> elementStore_;   // 拥有单元
    std::vector<Element*> elements_;                       // 指针视图
    std::vector<Node*> nodes_;                             // 由单元节点去重
    std::unordered_set<const Node*> nodeIndex_;            // nodes_ 的 O(1) 去重索引
    std::vector<const Section*> sections_;

    std::vector<std::string> nodeSetNames_;
    std::vector<std::string> elementSetNames_;
};

} // namespace DGFEM


