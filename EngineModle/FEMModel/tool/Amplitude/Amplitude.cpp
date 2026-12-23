#include "Amplitude.h"

#include <stdexcept>
#include <algorithm>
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

std::optional<double> Amplitude::linearRate(double start, double end) const {
    double a, b;
    if (scaleX()==0.) throw std::runtime_error("zero amplitude time scale");
    a = (start-shiftX())/scaleX();
    b = (end-shiftX())/scaleX();
    if (b<a) std::swap(a,b);
    const auto rate = slope(a,b);
    if (!rate) return std::nullopt;
    return *rate*scaleY()/scaleX();
}

} // namespace DGFEM


