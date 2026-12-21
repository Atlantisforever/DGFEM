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

FieldOutputSchedule::FieldOutputSchedule(const Step& step) : duration_(step.timePeriod()) {
    for (const OutputRequest& req : step.outputRequests()) {
        if (req.mode != "FIELD") continue;
        const auto& opts = req.options;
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
    for (Rule& rule : rules_) {
        if (rule.frequency > 0) {
            if (finished || clock.stepCount() % rule.frequency == 0) due.push_back(rule.request);
        } else if (finished || time >= rule.next) {
            due.push_back(rule.request);
            // 时间由步初原点算起；跨过几个间隔也只写当前实际状态。
            double mark = std::floor(time / rule.interval) + 1.0;
            double next = mark * rule.interval;
            if (next <= time) next = (mark + 1.0) * rule.interval;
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
