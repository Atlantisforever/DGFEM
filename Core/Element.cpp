#include "Element.h"

#include "Node.h"
#include "../Materials/IntegrationPointState/MaterialPointState.h"

#include <stdexcept>
#include <utility>

namespace DGFEM {

Element::Element(int id, std::string type, const std::vector<int>& nodeIds)
    : Element(id, std::move(type), nodeIds.data(), static_cast<int>(nodeIds.size())) {}

Element::Element(int id, std::string type, const int* nodeIds, int numNodes)
    : id_(id), type_(std::move(type)) {
    if (numNodes <= 0 || nodeIds == nullptr)
        throw std::invalid_argument("Element: empty connectivity");
    nodeIds_.assign(nodeIds, nodeIds + numNodes);
}

void Element::setNodePointers(std::vector<Node*> nodes) {
    if (nodes.size() != nodeIds_.size())
        throw std::invalid_argument("Element::setNodePointers: size mismatch with nodeIds()");
    nodes_ = std::move(nodes);
}

void Element::setIntegrationPoints(std::vector<MaterialPointState*> pts) {
    integrationPoints_ = std::move(pts);
    for (int g = 0; g < static_cast<int>(integrationPoints_.size()); ++g) {
        if (integrationPoints_[static_cast<size_t>(g)])
            integrationPoints_[static_cast<size_t>(g)]->setOwner(this, g);
    }
}

std::string Element::dimensionLabel() const {
    switch (dimension()) {
        case 1:  return "1D";
        case 2:  return "2D";
        case 3:  return "3D";
        default: return "UNKNOWN";
    }
}

} // namespace DGFEM
