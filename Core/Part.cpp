#include "Part.h"

#include "Element.h"
#include "../EngineModle/FEMModel/FemModle.h"
#include "Node.h"
#include "Section.h"

#include <algorithm>

namespace DGFEM {

Part::Part(std::string name) : name_(std::move(name)) {}

Part::~Part() = default;

void Part::addNode(Node* node) {
    if (!node) return;
    if (std::find(nodes_.begin(), nodes_.end(), node) == nodes_.end()) {
        nodes_.push_back(node);
        if (!node->part()) node->setPart(this);
    }
}

void Part::addSection(const Section* section) {
    if (!section) return;
    if (std::find(sections_.begin(), sections_.end(), section) == sections_.end())
        sections_.push_back(section);
}

Element& Part::addElement(std::unique_ptr<Element> elem) {
    Element& ref = *elem;
    elementStore_.push_back(std::move(elem));
    elements_.push_back(&ref);
    ref.setPart(this);              // 反向绑定：Element -> Part
    if (model_) model_->registerElement(&ref);   // 汇总索引交给有限元模型
    return ref;
}

void Part::bindNodes() {
    nodes_.clear();
    for (const Element* e : elements_) {
        for (Node* n : e->nodes()) {
            if (!n) continue;
            addNode(n);
        }
    }
}

Node* Part::findNode(int nodeId) const {
    for (Node* n : nodes_)
        if (n && n->getId() == nodeId) return n;
    return nullptr;
}

Element* Part::findElement(int elemId) const {
    for (Element* e : elements_)
        if (e && e->getId() == elemId) return e;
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
