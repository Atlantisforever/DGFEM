#include "TimeControl.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace DGFEM {

TimeControl::TimeControl(double totalTime, double dt, double outputInterval)
    : totalTime_(totalTime), dt_(dt), rawDt_(dt), outputInterval_(outputInterval) {}

void TimeControl::beginStep(double totalTime, double stepStartTime) {
    totalTime_ = totalTime;
    stepStartTime_ = stepStartTime;
    prevTime_ = 0.0;
    time_ = 0.0;
    prevHalfTime_ = 0.0;
    halfTime_ = 0.0;
    setDt(0.0);
    maxDt_ = 0.0;
    prevDt_ = 0.0;
    usedDt_ = 0.0;
    timeMark_ = 0.0;
    lastOutputTime_ = 0.0;
    stepCount_ = 0;
}

double TimeControl::stepLimit() const {
    if (timeMark_ > time_) return std::min(totalTime_, timeMark_);
    return totalTime_;
}

double TimeControl::nextDt() const {
    if (!std::isfinite(dt_) || dt_ <= 0.0) {
        throw std::runtime_error("explicit time increment must be positive and finite");
    }
    const double remaining = stepLimit() - time_;
    if (!std::isfinite(remaining) || remaining <= 0.0) {
        throw std::runtime_error("explicit time increment requires a positive remaining step duration");
    }
    const double stable = maxDt_ > 0.0 ? std::min(dt_, maxDt_) : dt_;
    return std::min(stable, remaining);
}

void TimeControl::updateTime(double* carry) {
    const double limit = stepLimit();
    const double increment = nextDt();
    double end = limit;
    if (increment < limit - time_) {
        // Kahan 累加避免长时程末尾多出极小增量。实际步长仍由相邻时刻之差确定。
        const double delta = carry ? increment - *carry : increment;
        end = time_ + delta;
        if (carry) {
            if (limit-end <= 2.*std::numeric_limits<double>::epsilon()*std::abs(limit))
                end = limit;
            *carry = end==limit ? 0. : (end-time_)-delta;
        }
    } else if (carry) *carry = 0.;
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


