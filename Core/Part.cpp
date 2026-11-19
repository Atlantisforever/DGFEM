#include "Part.h"

#include "Element.h"
#include "Node.h"
#include "Section.h"
#include "../EngineModle/FEMModel/FemModle.h"

#include <algorithm>

namespace DGFEM {

Part::Part(std::string name) : name_(std::move(name)) {}
Part::~Part() = default;

Element& Part::addElement(std::unique_ptr<Element> elem) {
    Element& ref = *elem;
    ref.setPart(this);
    elements_.push_back(&ref);
    elementStore_.push_back(std::move(elem));

    // 若 FemModle 已注册，则同步登记到模型的汇总索引
    if (model_) model_->registerElement(&ref);
    return ref;
}

void Part::addNode(Node* node) {
    if (!node) return;
    // nodes_ 顺序保持首次出现顺序；nodeIndex_ 提供 O(1) 去重，
    // 避免大型部件（十万级节点）逐节点线性查找的 O(N^2) 开销。
    if (nodeIndex_.insert(node).second) {
        nodes_.push_back(node);
        node->setPart(this);
    }
}

void Part::bindNodes() {
    nodes_.clear();
    nodeIndex_.clear();
    for (Element* elem : elements_) {
        if (!elem) continue;
        for (Node* n : elem->nodes()) {
            if (n && nodeIndex_.insert(n).second) {
                nodes_.push_back(n);
                if (n->part() == nullptr) n->setPart(this);
            }
        }
    }
}

void Part::addSection(const Section* section) {
    if (section && std::find(sections_.begin(), sections_.end(), section) == sections_.end())
        sections_.push_back(section);
}

Node* Part::findNode(int nodeId) const {
    for (Node* n : nodes_) if (n && n->getId() == nodeId) return n;
    return nullptr;
}

Element* Part::findElement(int elemId) const {
    for (Element* e : elements_) if (e && e->getId() == elemId) return e;
    return nullptr;
}

void Part::addNodeSet(const std::string& setName) {
    if (std::find(nodeSetNames_.begin(), nodeSetNames_.end(), setName) == nodeSetNames_.end())
        nodeSetNames_.push_back(setName);
}

void Part::addElementSet(const std::string& setName) {
    if (std::find(elementSetNames_.begin(), elementSetNames_.end(), setName) == elementSetNames_.end())
        elementSetNames_.push_back(setName);
}

} // namespace DGFEM


