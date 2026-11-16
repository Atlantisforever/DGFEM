#include "Node.h"

#include <algorithm>

namespace DGFEM {

std::array<double, Node::kDim> Node::coords() const {
    return xyz_;
}

void Node::setCoords(double x, double y, double z) {
    xyz_ = {x, y, z};
}

std::array<double, Node::kNDof> Node::dispArray() const {
    return disp_;
}

std::array<double, Node::kNDof> Node::velArray() const {
    return vel_;
}

std::array<double, Node::kNDof> Node::accelArray() const {
    return accel_;
}

void Node::addElement(Element* e) {
    if (!e) return;
    if (std::find(elements_.begin(), elements_.end(), e) == elements_.end())
        elements_.push_back(e);
}

void Node::removeElement(Element* e) {
    elements_.erase(std::remove(elements_.begin(), elements_.end(), e), elements_.end());
}

bool Node::isConnectedTo(const Element* e) const {
    return std::find(elements_.begin(), elements_.end(), e) != elements_.end();
}

} // namespace DGFEM
