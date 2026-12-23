#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// *AMPLITUDE 幅值曲线基类（Abaqus 关键字）
//
// 关键字参数：
//   NAME                     必需，曲线名称
//   DEFINITION               TABULAR（默认）/ EQUALLY SPACED / PERIODIC /
//                            SMOOTH STEP …，由派生类实现
//   TIME                     STEP TIME（默认）/ TOTAL TIME
//   VALUE                    RELATIVE（默认）/ ABSOLUTE
//   SCALEX/SCALEY/SHIFTX/SHIFTY  时间与幅值的缩放、平移（默认 1/1/0/0）
//   SMOOTH                      光滑参数（SMOOTH STEP/TABULAR 用，默认 0.25，范围 [0,0.5]）
//
// 继承关系：
//   Amplitude（基类，公共属性 + SCALEX/Y/SHIFTX/Y 应用）
//    ├── TabularAmplitude        DEFINITION=TABULAR
//    ├── EquallySpacedAmplitude  DEFINITION=EQUALLY SPACED
//    ├── SmoothStepAmplitude     DEFINITION=SMOOTH STEP
//    └── PeriodicAmplitude       DEFINITION=PERIODIC
//
// 基类不依赖任何数据行格式：派生类只需实现 value()（原始曲线）
// 与 definition()（关键字标识）；公共缩放/平移由 evaluate() 统一处理。
//
// SCALEX / SCALEY / SHIFTX / SHIFTY 四个参数统一存入 std::vector，
// 通过 Param 枚举索引访问，便于整体遍历与后续向量化。
class Amplitude {
public:
    enum class TimeMode  { StepTime, TotalTime };
    enum class ValueMode { Relative, Absolute };

    // std::vector 中四个缩放/平移参数的索引
    enum class Param : std::size_t { ScaleX = 0, ScaleY = 1, ShiftX = 2, ShiftY = 3 };

    explicit Amplitude(std::string name);
    virtual ~Amplitude() = default;

    Amplitude(const Amplitude&) = delete;
    Amplitude& operator=(const Amplitude&) = delete;

    const std::string& name() const { return name_; }
    void setName(std::string name) { name_ = std::move(name); }

    TimeMode  timeMode()  const { return timeMode_; }
    ValueMode valueMode() const { return valueMode_; }
    void setTimeMode(TimeMode m)  { timeMode_ = m; }
    void setValueMode(ValueMode m) { valueMode_ = m; }

    // ---- Vector 存储：SCALEX / SCALEY / SHIFTX / SHIFTY ----
    double param(Param p) const { return params_[static_cast<std::size_t>(p)]; }
    void   setParam(Param p, double v) { params_[static_cast<std::size_t>(p)] = v; }

    const std::vector<double>& params() const { return params_; }
    void setParams(std::vector<double> values);   // 必须恰好 4 个值

    double scaleX() const { return param(Param::ScaleX); }
    double scaleY() const { return param(Param::ScaleY); }
    double shiftX() const { return param(Param::ShiftX); }
    double shiftY() const { return param(Param::ShiftY); }
    void setScaleX(double v) { setParam(Param::ScaleX, v); }
    void setScaleY(double v) { setParam(Param::ScaleY, v); }
    void setShiftX(double v) { setParam(Param::ShiftX, v); }
    void setShiftY(double v) { setParam(Param::ShiftY, v); }

    // 关键字 DEFINITION 标识（如 "TABULAR"）
    virtual const char* definition() const = 0;

    // 对外求值：先缩放/平移时间，取派生类曲线值，再缩放/平移幅值
    double evaluate(double time) const;
    // 仅在整个时间段斜率恒定时返回精确斜率，其余情况由积分器差分。
    std::optional<double> linearRate(double start, double end) const;

protected:
    // 原始曲线 f(t)，由派生类实现
    virtual double value(double time) const = 0;
    virtual std::optional<double> slope(double, double) const { return std::nullopt; }

private:
    std::string name_;
    TimeMode  timeMode_  = TimeMode::StepTime;
    ValueMode valueMode_ = ValueMode::Relative;

    // { SCALEX, SCALEY, SHIFTX, SHIFTY }，默认 {1, 1, 0, 0}
    std::vector<double> params_;
};

} // namespace DGFEM


