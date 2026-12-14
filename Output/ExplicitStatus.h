#pragma once

#include <chrono>

namespace DGFEM {

class Element;
class Step;
class TimeControl;

// 终端中的显式状态表。一个作业共享 CPU 计时，各分析步独立计算输出进度。
class ExplicitStatus {
public:
    void start();
    void finish(bool success);
    void beginStep(const Step& step, const TimeControl& clock);
    bool due(const TimeControl& clock, bool outFrame, bool finished);
    void writeRow(const TimeControl& clock, const Element& critElem, double kinetic);

private:
    bool running_ = false;
    int stepNum_ = 0;
    int nextMark_ = 1;
    double cpuStart_ = -1.0;
    double cpuLast_ = -1.0;
    std::chrono::steady_clock::time_point pollAt_;
};

} // namespace DGFEM
