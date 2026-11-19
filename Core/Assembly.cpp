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

Instance* Assembly::registerInstance(const std::string& instanceName, Part* part) {
    if (instanceName.empty()) return nullptr;
    // 同名实例复用：*INSTANCE 块内数据行可能分多次到达
    if (Instance* existing = findInstance(instanceName)) {
        if (part) existing->setPart(part);
        registerPart(part);
        return existing;
    }
    auto inst = std::make_unique<Instance>(instanceName, part);
    Instance* raw = inst.get();
    instanceStore_.push_back(std::move(inst));
    instances_.push_back(raw);
    registerPart(part);   // 实例引用的 Part 同时进入总装集合
    return raw;
}

Instance* Assembly::findInstance(const std::string& instanceName) const {
    for (Instance* inst : instances_)
        if (inst && inst->name() == instanceName) return inst;
    return nullptr;
}

} // namespace DGFEM


