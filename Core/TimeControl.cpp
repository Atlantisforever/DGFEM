#include "TimeControl.h"
#include <cstdio>

namespace DGFEM {

TimeControl::TimeControl(double totalTime, double dt, double outputInterval)
    : totalTime_(totalTime), dt_(dt), outputInterval_(outputInterval) {}

bool TimeControl::advance() {
    time_ += dt_;
    ++stepCount_;
    return time_ >= totalTime_;
}

bool TimeControl::shouldOutput() const {
    if (outputInterval_ <= 0.0) return false;
    return time_ - lastOutputTime_ >= outputInterval_ - 1e-12;
}

std::string TimeControl::summaryLine() const {
    char buf[160];
    std::snprintf(buf, sizeof(buf),
                  "t = %.6e / %.6e, dt = %.6e, step = %d",
                  time_, totalTime_, dt_, stepCount_);
    return buf;
}

} // namespace DGFEM


