#include "Node.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace DGFEM {

std::vector<double> Node::coords() const {
    return std::vector<double>(xyz_.begin(), xyz_.end());
}

void Node::setCoords(double x, double y, double z) {
    xyz_ = {x, y, z};
}

void Node::setInputCoordinates(double x, double y, double z) {
    inputCoordinates_ = {x, y, z};
    setCoords(x, y, z);
}

void Node::setNodalThickness(double thickness) {
    if (!std::isfinite(thickness) || thickness <= 0.0)
        throw std::invalid_argument("Nodal thickness must be finite and positive");
    nodalThickness_ = thickness;
}

std::array<double, Node::kNDof> Node::dispArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i) out[static_cast<size_t>(i)] = disp_[static_cast<size_t>(i)];
    return out;
}

std::array<double, Node::kNDof> Node::velArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i) out[static_cast<size_t>(i)] = vel_[static_cast<size_t>(i)];
    return out;
}

std::array<double, Node::kNDof> Node::velHalfArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i)
        out[static_cast<size_t>(i)] = velHalf_[static_cast<size_t>(i)];
    return out;
}

std::array<double, Node::kNDof> Node::accelArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i) out[static_cast<size_t>(i)] = accel_[static_cast<size_t>(i)];
    return out;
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


