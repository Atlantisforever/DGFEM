#include "TimeControl.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace DGFEM {

TimeControl::TimeControl(double totalTime, double dt, double outputInterval)
    : totalTime_(totalTime), dt_(dt), outputInterval_(outputInterval) {}

void TimeControl::beginStep(double totalTime, double stepStartTime) {
    totalTime_ = totalTime;
    stepStartTime_ = stepStartTime;
    prevTime_ = 0.0;
    time_ = 0.0;
    prevHalfTime_ = 0.0;
    halfTime_ = 0.0;
    dt_ = 0.0;
    prevDt_ = 0.0;
    usedDt_ = 0.0;
    lastOutputTime_ = 0.0;
    stepCount_ = 0;
}

double TimeControl::nextDt() const {
    if (!std::isfinite(dt_) || dt_ <= 0.0) {
        throw std::runtime_error("explicit time increment must be positive and finite");
    }
    const double remaining = totalTime_ - time_;
    if (!std::isfinite(remaining) || remaining <= 0.0) {
        throw std::runtime_error("explicit time increment requires a positive remaining step duration");
    }
    return std::min(dt_, remaining);
}

void TimeControl::updateTime() {
    const double increment = nextDt();
    const double end = increment == totalTime_ - time_ ? totalTime_ : time_ + increment;
    if (!std::isfinite(end) || !(end > time_)) {
        throw std::runtime_error("explicit time increment does not advance time");
    }

    prevTime_ = time_;
    prevHalfTime_ = halfTime_;
    prevDt_ = usedDt_;
    usedDt_ = end - prevTime_;
    halfTime_ = prevTime_ + halfDt();
    time_ = end;
}

void TimeControl::upCounter() {
    if (stepCount_ == std::numeric_limits<int>::max()) {
        throw std::runtime_error("explicit increment counter exhausted");
    }
    ++stepCount_;
}

bool TimeControl::shouldOutput() const {
    if (outputInterval_ <= 0.0) return false;
    return time_ - lastOutputTime_ >= outputInterval_ - 1e-12;
}

std::string TimeControl::summaryLine() const {
    char buf[160];
    std::snprintf(buf, sizeof(buf),
                  "t = %.6e / %.6e, dt = %.6e, step = %d",
                  time_, totalTime_, usedDt_, stepCount_);
    return buf;
}

} // namespace DGFEM


