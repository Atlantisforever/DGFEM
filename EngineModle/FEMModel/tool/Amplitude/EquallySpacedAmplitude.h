#pragma once

#include "Amplitude.h"

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// DEFINITION=EQUALLY SPACED：Abaqus 要求 FIXED INTERVAL，BEGIN 默认 0。
// 数据行只给幅值序列 a0,a1,...，对应时刻 BEGIN + i*FIXED INTERVAL。
class EquallySpacedAmplitude : public Amplitude {
public:
    explicit EquallySpacedAmplitude(std::string name, double fixedInterval,
                                    double begin = 0.0)
        : Amplitude(std::move(name)), interval_(fixedInterval), begin_(begin) {}

    const char* definition() const override { return "EQUALLY SPACED"; }

    double fixedInterval() const { return interval_; }
    double begin() const { return begin_; }
    void addValue(double a) { values_.push_back(a); }
    std::size_t numValues() const { return values_.size(); }
    const std::vector<double>& values() const { return values_; }

protected:
    double value(double time) const override;

private:
    double interval_ = 0.0;
    double begin_ = 0.0;
    std::vector<double> values_;
};

} // namespace DGFEM


