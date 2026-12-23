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
    double prevTime() const { return prevTime_; }         // t^n
    double currentTime() const { return time_; }          // t^(n+1)
    double prevHalfTime() const { return prevHalfTime_; } // t^(n-1/2)，首增量前为步初时刻
    double halfTime() const { return halfTime_; }         // t^(n+1/2)
    double dt() const { return dt_; }
    double rawDt() const { return rawDt_; } // 所有活动单元未补偿步长的最小值
    double nextDt() const; // 下一增量受分析步终点和精确输出时刻约束。
    double prevDt() const { return prevDt_; } // 上一次实际增量 Δt^(n-1/2)
    // 同一时刻重算内力时不重复推进本构。
    TimeControl forceClock() const {
        TimeControl copy = *this;
        copy.usedDt_ = 0.;
        return copy;
    }
    double usedDt() const { return usedDt_; } // 本次实际增量 Δt^(n+1/2)
    double halfDt() const { return 0.5 * usedDt_; } // 本次实际增量的一半
    // 式 (6.2.1)：Δt^n = t^(n+1/2) - t^(n-1/2) = halfTime() - prevHalfTime()。
    // 有上一增量时，等价于 (prevDt() + usedDt()) / 2。
    // 首个增量从 t^0 起算，prevDt() 为 0，此时 centerDt() = halfDt()。
    double centerDt() const { return 0.5 * prevDt_ + halfDt(); }
    double outputInterval() const { return outputInterval_; }
    int stepCount() const { return stepCount_; }
    double analysisTime() const { return stepStartTime_ + time_; }
    double stepStart() const { return stepStartTime_; }
    double analysisEnd() const { return analysisEnd_; }
    void setAnalysisEnd(double duration) { analysisEnd_ = duration; }

    void beginStep(double totalTime, double stepStartTime);
    void setTotalTime(double t) { totalTime_ = t; }
    void setDt(double dt) { setDt(dt, dt); }
    void setDt(double dt, double raw) { dt_ = dt; rawDt_ = raw; }
    void setMaxDt(double dt) { maxDt_ = dt; }
    void setTimeMark(double mark) { timeMark_ = mark; }
    void setOutputInterval(double interval) { outputInterval_ = interval; }

    // 按 dt 更新分析步内的半步时刻和整步时刻。
    void updateTime(double* carry = nullptr); // 可选的本步时间累加舍入补偿，每步从零开始
    void upCounter();
    // 当前步是否需要输出（按输出时间间隔判定）
    bool shouldOutput() const;
    void markOutput() { lastOutputTime_ = time_; }

    std::string summaryLine() const;

private:
    double stepLimit() const;
    double totalTime_ = 0.0;
    double stepStartTime_ = 0.0; // 当前分析步在整个分析中的起始时刻
    double analysisEnd_ = 0.0;   // 全部分析步的计划总时长
    double prevTime_ = 0.0;
    double time_ = 0.0;
    double prevHalfTime_ = 0.0;
    double halfTime_ = 0.0; // 最近一次增量的步内半步时刻
    double dt_ = 0.0;     // 输出时刻和步长上限截断前的目标增量
    double rawDt_ = 0.0;  // 未补偿估计，仅供对照
    double maxDt_ = 0.0; // 用户给定的最大推进增量
    double prevDt_ = 0.0;
    double usedDt_ = 0.0; // 最近一次推进实际使用的增量
    double timeMark_ = 0.0; // 当前步内下一精确输出时刻，0 表示未设置
    double outputInterval_ = 0.0;
    double lastOutputTime_ = 0.0;
    int stepCount_ = 0;
};

} // namespace DGFEM


