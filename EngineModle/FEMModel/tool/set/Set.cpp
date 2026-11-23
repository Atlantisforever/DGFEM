#include "Set.h"

#include <functional>
#include <stdexcept>

namespace DGFEM {

std::size_t Set::MemberHash::operator()(const Member& member) const {
    return std::hash<int>{}(member.id) ^ (std::hash<const Instance*>{}(member.instance) << 1) ^
           static_cast<std::size_t>(member.meshScope);
}

void Set::add(int id, const Instance* instance) {
    add(Member{id, instance});
}

void Set::add(Member member) {
    if (scope_ == Scope::Instance && member.instance == owner_) member.instance = nullptr;
    if (!memberIndex_.insert(member).second) return;
    members_.push_back(member);
    if (idIndex_.insert(member.id).second) ids_.push_back(member.id);
}

bool Set::contains(int id) const {
    return idIndex_.find(id) != idIndex_.end();
}

bool Set::contains(int id, const Instance* instance) const {
    return memberIndex_.count({id, instance, MeshScope::Owner}) ||
           memberIndex_.count({id, instance, MeshScope::Model}) ||
           memberIndex_.count({id, instance, MeshScope::Assembly});
}

void Set::requireResolved() const {
    if (!unresolvedReferences_.empty())
        throw std::runtime_error(std::string(kind()) + " '" + name_ + "' in '" + ownerName_ +
                                 "' has unresolved INP reference '" + unresolvedReferences_.front() + "'");
}

} // namespace DGFEM


