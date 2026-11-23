#include "Assembly.h"

#include "Part.h"
#include "Reader_KeyFile.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace DGFEM {

Section& Assembly::addSectionDeclaration(std::unique_ptr<Section> section) {
    if (!section) throw std::invalid_argument("Empty section declaration");
    sectionDeclarations_.push_back(std::move(section));
    return *sectionDeclarations_.back();
}

void Assembly::registerPart(Part* p) {
    if (!p) return;
    if (std::find(parts_.begin(), parts_.end(), p) == parts_.end())
        parts_.push_back(p);
}

Part* Assembly::findPart(const std::string& name) const {
    const auto key = Reader_KeyFile::labelKey(name);
    for (Part* p : parts_)
        if (p && Reader_KeyFile::labelKey(p->name()) == key) return p;
    return nullptr;
}

Instance& Assembly::registerInstance(const std::string& instanceName, std::unique_ptr<Part> part) {
    if (instanceName.empty() || findInstance(instanceName) || !part ||
        part->isDefinition() || part->instance())
        throw std::invalid_argument("Instance requires a unique name and an assembled Part: " + instanceName);
    if (instances_.size() == instances_.capacity()) instances_.reserve(instances_.size() * 2 + 1);
    if (parts_.size() == parts_.capacity()) parts_.reserve(parts_.size() * 2 + 1);
    instanceStore_.push_back(std::make_unique<Instance>(instanceName, std::move(part)));
    Instance& instance = *instanceStore_.back();
    instance.assembly_ = this;
    instances_.push_back(&instance);
    parts_.push_back(instance.part());
    return instance;
}

Instance* Assembly::findInstance(const std::string& instanceName) const {
    const auto key = Reader_KeyFile::labelKey(instanceName);
    for (Instance* inst : instances_)
        if (inst && Reader_KeyFile::labelKey(inst->name()) == key) return inst;
    return nullptr;
}

} // namespace DGFEM


