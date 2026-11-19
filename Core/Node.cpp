#include "Node.h"

#include <algorithm>

namespace DGFEM {

std::vector<double> Node::coords() const {
    return xyz_;
}

void Node::setCoords(double x, double y, double z) {
    xyz_ = {x, y, z};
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

std::array<double, Node::kNDof> Node::accelArray() const {
    std::array<double, kNDof> out{};
    for (int i = 0; i < kNDof; ++i) out[static_cast<size_t>(i)] = accel_[static_cast<size_t>(i)];
    return out;
}

void Node::assignGlobalDofs(int baseDof) {
    // 连续编号：整体自由度 = 基址 + 局部自由度分量
    for (int i = 0; i < kMaxDof; ++i) globalDofs_[static_cast<size_t>(i)] = baseDof + i;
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


