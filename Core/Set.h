#pragma once

#include <string>
#include <vector>
#include <utility>

namespace DGFEM {

// 节点集合 / 单元集合：对应 Abaqus 的 *NSET / *ELSET
class NodeSet {
public:
    NodeSet() = default;
    explicit NodeSet(std::string name) : name_(std::move(name)) {}

    const std::string& name() const { return name_; }
    void add(int nodeId);
    bool contains(int nodeId) const;
    const std::vector<int>& ids() const { return ids_; }
    size_t size() const { return ids_.size(); }

private:
    std::string name_;
    std::vector<int> ids_;
};

class ElementSet {
public:
    ElementSet() = default;
    explicit ElementSet(std::string name) : name_(std::move(name)) {}

    const std::string& name() const { return name_; }
    void add(int elemId);
    bool contains(int elemId) const;
    const std::vector<int>& ids() const { return ids_; }
    size_t size() const { return ids_.size(); }

private:
    std::string name_;
    std::vector<int> ids_;
};

} // namespace DGFEM
