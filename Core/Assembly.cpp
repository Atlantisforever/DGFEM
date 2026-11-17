#include "Assembly.h"

#include "Part.h"

#include <algorithm>
#include <utility>

namespace DGFEM {

void Assembly::registerPart(Part* p) {
    if (!p) return;
    if (std::find(parts_.begin(), parts_.end(), p) == parts_.end())
        parts_.push_back(p);
}

Part* Assembly::findPart(const std::string& name) const {
    for (Part* p : parts_)
        if (p && p->name() == name) return p;
    return nullptr;
}

void Assembly::registerInstance(const std::string& instanceName, Part* part) {
    if (instanceName.empty() || !part) return;
    instances_[instanceName] = part;
    registerPart(part);   // 实例引用的 Part 同时进入总装集合
}

Part* Assembly::findInstance(const std::string& instanceName) const {
    const auto it = instances_.find(instanceName);
    return it != instances_.end() ? it->second : nullptr;
}

} // namespace DGFEM
