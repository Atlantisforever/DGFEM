#include "Assembly.h"

#include "Part.h"

#include <algorithm>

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

} // namespace DGFEM
