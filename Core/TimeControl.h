#pragma once

#include <string>

namespace DGFEM {

// 时间类：输出时间相关信息并控制计算过程
// 对应显式中心差分的交错时间层推进与输出节奏
class TimeControl {
public:
    TimeControl() = default;
    TimeControl(double totalTime, double dt, double outputInterval);

    double totalTime() const { return totalTime_; }
    double currentTime() const { return time_; }
    double dt() const { return dt_; }
    double outputInterval() const { return outputInterval_; }
    int stepCount() const { return stepCount_; }

    void setTotalTime(double t) { totalTime_ = t; }
    void setDt(double dt) { dt_ = dt; }
    void setOutputInterval(double interval) { outputInterval_ = interval; }

    // 推进一个时间步，返回是否到达终止时间
    bool advance();
    // 当前步是否需要输出（按输出时间间隔判定）
    bool shouldOutput() const;
    void markOutput() { lastOutputTime_ = time_; }

    std::string summaryLine() const;

private:
    double totalTime_ = 0.0;
    double time_ = 0.0;
    double dt_ = 0.0;
    double outputInterval_ = 0.0;
    double lastOutputTime_ = 0.0;
    int stepCount_ = 0;
};

} // namespace DGFEM


