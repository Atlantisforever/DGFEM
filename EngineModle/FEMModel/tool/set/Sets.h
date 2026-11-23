#pragma once

// 集合模块聚合头：Set（基类）+ NodeSet / ElementSet（派生类）
#include "Set.h"
#include "NodeSet.h"
#include "ElementSet.h"
#include "../../../../Core/Reader_KeyFile.h"

#include <map>

namespace DGFEM {

// 每个作用域拥有自己的集合目录；同名 NSET 和 ELSET 也分别登记。
class SetCollection {
public:
    NodeSet& createNodeSet(const std::string& name, const void* owner, Set::Scope scope,
                           const std::string& ownerName) {
        return create(nodeSets_, name, owner, scope, ownerName);
    }
    ElementSet& createElementSet(const std::string& name, const void* owner, Set::Scope scope,
                                 const std::string& ownerName) {
        return create(elementSets_, name, owner, scope, ownerName);
    }

    NodeSet* findNodeSet(const std::string& name) { return find(nodeSets_, name); }
    const NodeSet* findNodeSet(const std::string& name) const { return find(nodeSets_, name); }
    ElementSet* findElementSet(const std::string& name) { return find(elementSets_, name); }
    const ElementSet* findElementSet(const std::string& name) const { return find(elementSets_, name); }

    const std::map<std::string, NodeSet>& nodeSets() const { return nodeSets_; }
    const std::map<std::string, ElementSet>& elementSets() const { return elementSets_; }

    void rebindOwner(const void* owner, Set::Scope scope, const std::string& ownerName) {
        for (auto& entry : nodeSets_) entry.second.setOwner(owner, scope, ownerName);
        for (auto& entry : elementSets_) entry.second.setOwner(owner, scope, ownerName);
    }

private:
    template<class SetType>
    static SetType& create(std::map<std::string, SetType>& sets, const std::string& name,
                           const void* owner, Set::Scope scope, const std::string& ownerName) {
        auto [it, inserted] = sets.try_emplace(Reader_KeyFile::labelKey(name), name);
        if (inserted) {
            SetType& createdSet = it->second;
            createdSet.setOwner(owner, scope, ownerName);
        }
        return it->second;
    }

    template<class Map>
    static auto find(Map& sets, const std::string& name) -> decltype(&sets.begin()->second) {
        const auto it = sets.find(Reader_KeyFile::labelKey(name));
        return it != sets.end() ? &it->second : nullptr;
    }

    std::map<std::string, NodeSet> nodeSets_;
    std::map<std::string, ElementSet> elementSets_;
};

} // namespace DGFEM


