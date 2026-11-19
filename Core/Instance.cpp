#include "Instance.h"

#include <sstream>
#include <utility>

namespace DGFEM {

Instance::Instance(std::string name, Part* part)
    : name_(std::move(name)), part_(part) {}

void Instance::setTranslation(double dx, double dy, double dz) {
    translation_ = {dx, dy, dz};
    hasTranslation_ = true;
}

void Instance::setRotation(const double point[3], const double axis[3], double angleDeg) {
    rotationPoint_ = {point[0], point[1], point[2]};
    rotationAxis_  = {axis[0], axis[1], axis[2]};
    rotationAngle_ = angleDeg;
    hasRotation_ = true;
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


