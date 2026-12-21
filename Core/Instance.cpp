#include "Instance.h"
#include "Node.h"
#include "Part.h"

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace DGFEM {

Instance::Instance(std::string name, std::unique_ptr<Part> part)
    : name_(std::move(name)), part_(std::move(part)) {
    if (!part_) throw std::invalid_argument("Instance requires a Part");
    sourcePartName_ = part_->name();
    part_->setInstance(this);
}

Instance::~Instance() = default;

Node* Instance::findNode(int inputId) const {
    return part_->findDeclaredNodeByInputId(inputId);
}

Element* Instance::findElement(int inputId) const {
    return part_->findElement(inputId);
}

const NodeSet* Instance::findNodeSet(const std::string& name) const {
    if (const auto* set = sets_.findNodeSet(name)) return set;
    return part_->findNodeSet(name);
}

const ElementSet* Instance::findElementSet(const std::string& name) const {
    if (const auto* set = sets_.findElementSet(name)) return set;
    return part_->findElementSet(name);
}

void Instance::setTranslation(double dx, double dy, double dz) {
    if (placementApplied_) throw std::logic_error("Instance placement is already applied");
    if (!std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(dz))
        throw std::invalid_argument("Invalid instance translation");
    translation_ = {dx, dy, dz};
    hasTranslation_ = true;
}

void Instance::setRotation(const double point[3], const double axis[3], double angleDeg) {
    if (placementApplied_) throw std::logic_error("Instance placement is already applied");
    const double length = std::hypot(axis[0], axis[1], axis[2]);
    if (!std::isfinite(length) || length == 0.0 || !std::isfinite(angleDeg) ||
        !std::isfinite(point[0]) || !std::isfinite(point[1]) || !std::isfinite(point[2]))
        throw std::invalid_argument("Invalid instance rotation point, axis or angle");
    rotationPoint_ = {point[0], point[1], point[2]};
    rotationAxis_  = {axis[0], axis[1], axis[2]};
    rotationAngle_ = angleDeg;
    const double x = axis[0] / length, y = axis[1] / length, z = axis[2] / length;
    const double radians = angleDeg * (3.14159265358979323846 / 180.);
    const double c = std::cos(radians), s = std::sin(radians), k = 1. - c;
    rotationMatrix_ = {{{k*x*x + c, k*x*y - s*z, k*x*z + s*y},
                        {k*x*y + s*z, k*y*y + c, k*y*z - s*x},
                        {k*x*z - s*y, k*y*z + s*x, k*z*z + c}}};
    hasRotation_ = true;
}

void Instance::placeNode(Node& node) const {
    const auto& input = node.inputCoordinates();
    const auto& t = translation_;
    double x = input[0] + t[0], y = input[1] + t[1], z = input[2] + t[2];
    if (!hasRotation_) {
        node.setCoords(x, y, z);
        return;
    }
    // 先平移，再绕过点 a 的轴旋转。
    const auto& a = rotationPoint_;
    const auto& r = rotationMatrix_;
    x -= a[0];
    y -= a[1];
    z -= a[2];
    node.setCoords(r[0][0]*x + r[0][1]*y + r[0][2]*z + a[0],
                   r[1][0]*x + r[1][1]*y + r[1][2]*z + a[1],
                   r[2][0]*x + r[2][1]*y + r[2][2]*z + a[2]);
}

void Instance::applyPlacement() {
    if (placementApplied_) return;
    if (hasTranslation_ || hasRotation_)
        for (Node* node : part_->declaredNodes()) placeNode(*node);
    placementApplied_ = true;
}

std::string Instance::placementSummary() const {
    if (!hasTranslation_ && !hasRotation_) return "identity";
    std::ostringstream os;
    if (hasTranslation_)
        os << "t=(" << translation_[0] << "," << translation_[1] << "," << translation_[2] << ")";
    if (hasRotation_) {
        if (hasTranslation_) os << " ";
        os << "R(" << rotationAngle_ << "deg @ ("
           << rotationPoint_[0] << "," << rotationPoint_[1] << "," << rotationPoint_[2]
           << ") axis (" << rotationAxis_[0] << "," << rotationAxis_[1] << ","
           << rotationAxis_[2] << "))";
    }
    return os.str();
}

} // namespace DGFEM


