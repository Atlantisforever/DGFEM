#include "Amplitude.h"

#include <stdexcept>
#include <utility>

namespace DGFEM {

Amplitude::Amplitude(std::string name)
    : name_(std::move(name)), params_{1.0, 1.0, 0.0, 0.0} {}

void Amplitude::setParams(std::vector<double> values) {
    if (values.size() != 4)
        throw std::invalid_argument("Amplitude: SCALEX/SCALEY/SHIFTX/SHIFTY needs exactly 4 values");
    params_ = std::move(values);
}

double Amplitude::evaluate(double time) const {
    // t' = (t - SHIFTX) / SCALEX ; A = SCALEY * f(t') + SHIFTY
    const double scaleX = param(Param::ScaleX);
    const double scaleY = param(Param::ScaleY);
    const double shiftX = param(Param::ShiftX);
    const double shiftY = param(Param::ShiftY);
    const double scaledTime = (time - shiftX) / scaleX;
    return scaleY * value(scaledTime) + shiftY;
}

} // namespace DGFEM


