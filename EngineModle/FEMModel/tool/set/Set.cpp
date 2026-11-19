#include "Set.h"

#include <algorithm>

namespace DGFEM {

void Set::add(int id) {
    if (!contains(id)) ids_.push_back(id);
}

bool Set::contains(int id) const {
    return std::find(ids_.begin(), ids_.end(), id) != ids_.end();
}

} // namespace DGFEM


