#include "Part.h"

#include "Element.h"
#include "Node.h"
#include "Section.h"
#include "../EngineModle/FEMModel/FemModle.h"

#include <algorithm>
#include <stdexcept>

namespace DGFEM {

Part::Part(std::string name, bool definition) : name_(std::move(name)), definition_(definition) {}
Part::~Part() = default;

Element& Part::addElement(std::unique_ptr<Element> elem) {
    Element& ref = *elem;
    ref.setPart(this);
    const auto found = elementIndex_.find(ref.getId());
    if (found != elementIndex_.end()) {
        // 重复标签采用最新连接，旧集合仍以该标签引用这个单元。
        const auto index = found->second;
        auto* previous = elements_[index];
        if (model_ && !definition_) model_->replaceElement(*previous, ref);
        for (Node* node : previous->nodes()) node->removeElement(previous);
        elements_[index] = &ref;
        elementStore_[index] = std::move(elem);
        edgeReady_ = false;
        massAdjOk_ = false;
        return ref;
    }
    if (elements_.size() == elements_.capacity()) elements_.reserve(elements_.size() * 2 + 1);
    if (elementStore_.size() == elementStore_.capacity()) elementStore_.reserve(elementStore_.size() * 2 + 1);
    elementIndex_.emplace(ref.getId(), elements_.size());
    try {
        if (model_ && !definition_) model_->registerElement(ref, *this, elements_.size());
    } catch (...) {
        elementIndex_.erase(ref.getId());
        throw;
    }
    elements_.push_back(&ref);
    elementStore_.push_back(std::move(elem));
    edgeReady_ = false;
    massAdjOk_ = false;
    return ref;
}

void Part::addNode(Node* node) {
    if (node && (node->owningPart_ || instance_) && node->owningPart_ != this)
        throw std::invalid_argument("Cannot declare a node owned by another mesh in Part '" + name_ + "'");
    if (node && declaredNodeIndex_.insert(node).second) {
        declaredNodes_.push_back(node);
        declaredNodesByInputId_.try_emplace(node->externalId(), node);
    }
}

Node* Part::addDefinitionNode(int inputId, double x, double y, double z) {
    if (auto* node = findDeclaredNodeByInputId(inputId)) {
        node->setInputCoordinates(x, y, z);
        return node;
    }
    // 四参构造：externalId 默认等于 id —— 模板节点的模型号就是 INP 局部号。
    Node* node = ownNode(std::make_unique<Node>(inputId, x, y, z));
    addNode(node);
    return node;
}

Node* Part::ownNode(std::unique_ptr<Node> node) {
    nodeStore_.push_back(std::move(node));
    Node* owned = nodeStore_.back().get();
    owned->owningPart_ = this;
    return owned;
}

void Part::clearElements() noexcept {
    edgeReady_ = false;
    massAdjOk_ = false;
    massAdj_.clear();
    coarseIds_.clear();
    elementIndex_.clear();
    elements_.clear();
    elementStore_.clear();
}

Node* Part::findDeclaredNodeByInputId(int inputId) const {
    const auto found = declaredNodesByInputId_.find(inputId);
    return found == declaredNodesByInputId_.end() ? nullptr : found->second;
}

void Part::bindNodes() {
    massAdjOk_ = false;
    nodes_ = declaredNodes_;
    auto nodeIndex = declaredNodeIndex_;
    for (const Element* elem : elements_)
        for (Node* node : elem->nodes())
            if (nodeIndex.insert(node).second) nodes_.push_back(node);

    for (Node* node : nodes_)
        if (!node->part()) node->setPart(this);
}

void Part::getMassEl(int nodeId, std::vector<const Element*>& elems) const {
    if (!massAdjOk_) {
        massAdj_.clear();
        for (const Element* elem : elements_) {
            for (int id : elem->nodeIds()) massAdj_[id].push_back(elem);
        }
        massAdjOk_ = true;
    }
    const auto found = massAdj_.find(nodeId);
    if (found != massAdj_.end()) {
        for (const Element* elem : found->second) {
            if (elem->meshActive()) elems.push_back(elem);
        }
    }
}

Section& Part::addSection(std::unique_ptr<Section> section) {
    if (!section) throw std::invalid_argument("Empty Part section");
    section->part_ = this;
    sectionStore_.push_back(std::move(section));
    return *sectionStore_.back();
}

void Part::inheritSectionsFrom(const Part& definition) {
    for (const auto& section : definition.sectionStore_) addSection(section->clone());
}

void Part::inheritSetsFrom(const Part& definition) {
    sets_ = definition.sets_;
    sets_.rebindOwner(this, Set::Scope::Part, name_);
    nodeSetNames_ = definition.nodeSetNames_;
    elementSetNames_ = definition.elementSetNames_;
}

Section& Part::resolveSection(const Section& declaration) {
    const auto found = resolvedSections_.find(&declaration);
    if (found != resolvedSections_.end()) return *found->second;
    auto local = declaration.clone();
    local->part_ = this;
    return *resolvedSections_.emplace(&declaration, std::move(local)).first->second;
}

std::vector<const Section*> Part::sections() const {
    std::vector<const Section*> result;
    result.reserve(sectionStore_.size() + resolvedSections_.size());
    for (const auto& section : sectionStore_) result.push_back(section.get());
    for (const auto& entry : resolvedSections_) result.push_back(entry.second.get());
    return result;
}

Node* Part::findNode(int nodeId) const {
    for (Node* n : nodes_) if (n && n->getId() == nodeId) return n;
    return nullptr;
}

Element* Part::findElement(int elemId) const {
    const auto found = elementIndex_.find(elemId);
    return found == elementIndex_.end() ? nullptr : elements_[found->second];
}

NodeSet& Part::createNodeSet(const std::string& setName) {
    if (auto* set = sets_.findNodeSet(setName)) return *set;
    auto& set = sets_.createNodeSet(setName, this, Set::Scope::Part, name_);
    nodeSetNames_.push_back(setName);
    return set;
}

ElementSet& Part::createElementSet(const std::string& setName) {
    if (auto* set = sets_.findElementSet(setName)) return *set;
    auto& set = sets_.createElementSet(setName, this, Set::Scope::Part, name_);
    elementSetNames_.push_back(setName);
    return set;
}

} // namespace DGFEM


