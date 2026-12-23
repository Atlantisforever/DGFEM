#include "FieldOutputSchedule.h"

#include "../Core/Reader_KeyFile.h"
#include "../Core/Step.h"
#include "../Core/TimeControl.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace DGFEM {
namespace {

int readCount(const std::string& name, const std::string& raw) {
    const std::string val = Reader_KeyFile::trim(raw);
    int result = 0;
    const char* end = val.data() + val.size();
    const auto parsed = std::from_chars(val.data(), end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end || result < 0)
        throw std::runtime_error("*OUTPUT, FIELD: invalid " + name + "=" + raw);
    return result;
}

double readInterval(const std::string& raw) {
    std::string val = Reader_KeyFile::toUpper(Reader_KeyFile::trim(raw));
    std::replace(val.begin(), val.end(), 'D', 'E');
    double result = 0.0;
    const char* end = val.data() + val.size();
    const auto parsed = std::from_chars(val.data(), end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end || !std::isfinite(result) || result <= 0.0)
        throw std::runtime_error("*OUTPUT, FIELD: invalid TIME INTERVAL=" + raw);
    return result;
}

} // namespace

FieldOutputSchedule::FieldOutputSchedule(const Step& step, const std::vector<Step*>& steps)
    : duration_(step.timePeriod()) {
    // 仅继承请求定义。每个分析步从零开始计数，不能延续前一步的 next。
    const auto pos = std::find(steps.begin(),steps.end(),&step);
    if (pos!=steps.end()) {
        for (auto it=steps.begin(); it!=pos; ++it) merge(**it);
    }
    merge(step);
}

void FieldOutputSchedule::merge(const Step& step) {
    // OP 只作用于前序步的规则。同一步内不同区域、频率的请求可以并存。
    auto prior = rules_.size();
    for (const OutputRequest& req : step.outputRequests()) {
        if (req.mode!="FIELD" && req.mode!="HISTORY") continue;
        const auto& opts = req.options;
        const auto opt = opts.find("OP");
        const auto op = opt==opts.end() ? "NEW" : Reader_KeyFile::toUpper(Reader_KeyFile::trim(opt->second));
        if (op=="NEW") {
            rules_.erase(rules_.begin(),rules_.begin()+prior);
            prior = 0;
        } else if (op!="ADD" && op!="REPLACE") {
            throw std::runtime_error("*OUTPUT: expected OP=NEW, ADD or REPLACE");
        }
        if (req.mode!="FIELD") continue;
        const auto count = opts.find("NUMBER INTERVAL");
        const auto period = opts.find("TIME INTERVAL");
        auto freq = opts.find("FREQUENCY");
        if (freq == opts.end()) freq = opts.find("FREQ");
        const int nOpts = (count != opts.end()) + (period != opts.end()) + (freq != opts.end());
        if (nOpts > 1)
            throw std::runtime_error("*OUTPUT, FIELD: specify one output frequency per request");
        if (opts.count("TIME POINTS"))
            throw std::runtime_error("*OUTPUT, FIELD: TIME POINTS is not supported");

        Rule rule{&req};
        if (freq != opts.end()) {
            rule.frequency = readCount("FREQUENCY", freq->second);
            if (rule.frequency == 0) continue;
        } else if (period != opts.end()) {
            rule.interval = readInterval(period->second);
        } else {
            const int n = count == opts.end() ? 20 : readCount("NUMBER INTERVAL", count->second);
            if (n == 0) continue;
            rule.count = n;
            rule.interval = duration_ / n;
        }
        const auto marks = opts.find("TIME MARKS");
        if (marks != opts.end()) {
            const std::string val = Reader_KeyFile::toUpper(Reader_KeyFile::trim(marks->second));
            if (val != "YES" && val != "NO")
                throw std::runtime_error("*OUTPUT, FIELD: TIME MARKS must be YES or NO");
            rule.exact = val == "YES";
        }
        if (rule.frequency == 0) {
            if (rule.interval <= 0.0 || duration_ - rule.interval == duration_)
                throw std::runtime_error("*OUTPUT, FIELD: interval is too small for the step duration");
            rule.next = std::min(rule.interval, duration_);
        }
        if (op=="REPLACE") {
            // 相同输出节奏才替换。步内间隔数与绝对时间间隔属于不同类型。
            for (auto i=prior; i>0; --i) {
                const auto& old = rules_[i-1];
                if (old.count!=rule.count || old.frequency!=rule.frequency ||
                    old.interval!=rule.interval) continue;
                rules_.erase(rules_.begin()+(i-1));
                --prior;
            }
        }
        rules_.push_back(rule);
    }
}

std::vector<const OutputRequest*> FieldOutputSchedule::initial() const {
    std::vector<const OutputRequest*> due;
    due.reserve(rules_.size());
    for (const Rule& rule : rules_) due.push_back(rule.request);
    return due;
}

std::vector<const OutputRequest*> FieldOutputSchedule::advance(const TimeControl& clock, bool finished) {
    std::vector<const OutputRequest*> due;
    const double time = clock.currentTime();
    // 例如 3×0.2 与第 6000 个 0.0001 增量可能相差一个浮点末位。
    // 只对普通中间帧容许舍入误差，精确时间标记和步末仍须实际到达。
    const double tolTime = 4.0 * std::numeric_limits<double>::epsilon() * time;
    for (Rule& rule : rules_) {
        const double check = !rule.exact && rule.next < duration_ ? time + tolTime : time;
        if (rule.frequency > 0) {
            if (finished || clock.stepCount() % rule.frequency == 0) due.push_back(rule.request);
        } else if (finished || check >= rule.next) {
            due.push_back(rule.request);
            // 时间由步初原点算起；跨过几个间隔也只写当前实际状态。
            double mark = std::floor(check / rule.interval) + 1.0;
            double next = mark * rule.interval;
            if (next <= check) next = (mark + 1.0) * rule.interval;
            const double tol = 4.0 * std::numeric_limits<double>::epsilon() * duration_;
            if (duration_ - next <= tol) next = duration_;
            rule.next = std::min(next, duration_);
        }
    }
    return due;
}

double FieldOutputSchedule::exactMark() const {
    double next = duration_;
    for (const Rule& rule : rules_)
        if (rule.exact && rule.interval > 0.0) next = std::min(next, rule.next);
    return next;
}

} // namespace DGFEM
