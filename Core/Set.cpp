#include "Set.h"
#include <algorithm>
#include <utility>

namespace DGFEM {

void NodeSet::add(int nodeId) {
    if (!contains(nodeId)) ids_.push_back(nodeId);
}
bool NodeSet::contains(int nodeId) const {
    return std::find(ids_.begin(), ids_.end(), nodeId) != ids_.end();
}

void ElementSet::add(int elemId) {
    if (!contains(elemId)) ids_.push_back(elemId);
}
bool ElementSet::contains(int elemId) const {
    return std::find(ids_.begin(), ids_.end(), elemId) != ids_.end();
}

} // namespace DGFEM
