#pragma once

#include "Amplitude.h"

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// DEFINITION=SMOOTH STEP：关键字行带 SMOOTH 参数（默认 0.25），
// 数据行为成对的 (time, amplitude)，例如 Abaqus inp：
//
//   *AMPLITUDE, NAME=SmoothStep, DEFINITION=SMOOTH STEP, SMOOTH=0.25
//   0., 0., 0.2, 0.05, 0.5, 0.5, 0.8, 0.95
//   1., 1.
//
// 数据按出现顺序存进扁平 std::vector：{t0, A0, t1, A1, ...}，
// 与数据行里的数字顺序一一对应；段内用 Abaqus 的五次光滑阶跃
// ξ^3(10-15ξ+6ξ^2) 插值（一阶、二阶导数在端点均为 0）。
class SmoothStepAmplitude : public Amplitude {
public:
    explicit SmoothStepAmplitude(std::string name, double smooth = 0.25);

    const char* definition() const override { return "SMOOTH STEP"; }

    // SMOOTH 参数：每个数据点前后用于二次光滑的时间区间比例，范围 [0, 0.5]
    double smooth() const { return smooth_; }
    void setSmooth(double s);

    // ---- 数据行：扁平 vector，偶数个数字，按 (time, amplitude) 成对 ----
    void addPoint(double time, double amplitude) {
        data_.push_back(time);
        data_.push_back(amplitude);
    }
    void addRow(const std::vector<double>& row);   // 直接吞入一整行数据
    void setData(std::vector<double> values);      // 整体替换，必须偶数个

    const std::vector<double>& data() const { return data_; }
    std::size_t numPoints() const { return data_.size() / 2; }
    std::vector<std::pair<double, double>> points() const;  // 便于按对遍历

protected:
    double value(double time) const override;

private:
    double smooth_ = 0.25;
    std::vector<double> data_;   // {t0, A0, t1, A1, ...}
};

} // namespace DGFEM


