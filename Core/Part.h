#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

class FemModle;
class Node;
class Element;
class Section;

// Part：有限元模型的组成部分（对应 Abaqus 的 *PART）
// "有限元模型有多个 Part，每个 Part 有多个单元" —— 单元的所有权在这里。
//
// 成员关系（Vector + 指针，双向）：
//   Part  -> Element   elementStore_（拥有）/ elements_（指针 Vector）
//   Element -> Part    Element::part()
//   Part  -> Node      nodes_    （由单元的节点去重得到，不拥有）
//   Node  -> Part      Node::part()
//   Part  -> FemModle  model_    （回程：本 Part 属于哪个有限元模型）
//   FemModle -> Part   FemModle::parts()
class Part {
public:
    // elementStore_ 持有 unique_ptr<Element>（此处 Element 仅为前置声明），
    // 构造与析构都会实例化 vector<unique_ptr<Element>> 的清理代码，
    // 因此二者都在 Part.cpp 中定义，那里 Element 是完整类型
    explicit Part(std::string name);
    ~Part();

    const std::string& name() const { return name_; }

    // ---- 双向绑定：Part <-> FemModle ----
    FemModle* model() const { return model_; }
    void      setModel(FemModle* m) { model_ = m; }

    // ---- 单元：Part 拥有，模型只做汇总索引 ----
    Element& addElement(std::unique_ptr<Element> elem);
    const std::vector<Element*>& elements() const { return elements_; }
    int numElements() const { return static_cast<int>(elements_.size()); }

    // ---- 节点：由单元引用去重得到（FemModle::buildTopology 调用 bindNodes）----
    const std::vector<Node*>& nodes() const { return nodes_; }
    int numNodes() const { return static_cast<int>(nodes_.size()); }
    void bindNodes();
    void addNode(Node* node);
    void addSection(const Section* section);
    const std::vector<const Section*>& sections() const { return sections_; }

    Node*    findNode(int nodeId) const;
    Element* findElement(int elemId) const;

    void addNodeSet(const std::string& setName);
    void addElementSet(const std::string& setName);
    const std::vector<std::string>& nodeSetNames() const { return nodeSetNames_; }
    const std::vector<std::string>& elementSetNames() const { return elementSetNames_; }

private:
    std::string name_;
    FemModle* model_ = nullptr;          // 回程

    std::vector<std::unique_ptr<Element>> elementStore_;   // 拥有
    std::vector<Element*>                 elements_;       // 指针 Vector（视图）
    std::vector<Node*>                    nodes_;
    std::vector<const Section*>           sections_;

    std::vector<std::string> nodeSetNames_;
    std::vector<std::string> elementSetNames_;
};

} // namespace DGFEM
