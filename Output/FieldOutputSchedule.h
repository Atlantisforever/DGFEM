#pragma once

#include <vector>

namespace DGFEM {

class Step;
class TimeControl;
struct OutputRequest;

// 每条 FIELD 请求独立推进时间位置。同一增量命中的请求合并成一帧。
class FieldOutputSchedule {
public:
    explicit FieldOutputSchedule(const Step& step, const std::vector<Step*>& steps = {});
    std::vector<const OutputRequest*> initial() const;
    std::vector<const OutputRequest*> advance(const TimeControl& clock, bool finished);
    double exactMark() const;

private:
    struct Rule {
        const OutputRequest* request;
        int count = 0; // NUMBER INTERVAL，按当前步时长重新分段
        int frequency = 0;
        double interval = 0.0;
        double next = 0.0;
        bool exact = false;
    };

    void merge(const Step& step);
    double duration_;
    std::vector<Rule> rules_;
};

} // namespace DGFEM
