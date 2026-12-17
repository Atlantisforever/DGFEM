#include "ExplicitStatus.h"

#include "../Core/Element.h"
#include "../Core/Instance.h"
#include "../Core/Part.h"
#include "../Core/Step.h"
#include "../Core/TimeControl.h"

#include <ctime>
#include <iomanip>
#include <iostream>
#include <sstream>

#ifdef _WIN32
#include <windows.h>
#endif

namespace DGFEM {
namespace {

constexpr int kMarks = 20;      // 每步按物理时间划分 20 个进度位置。
constexpr double kCpuGap = 120; // 距上一条有两个 CPU 分钟时，补一条状态记录。

#ifdef _WIN32
double fileSeconds(const FILETIME& time) {
    return (time.dwHighDateTime * 4294967296.0 + time.dwLowDateTime) * 1e-7;
}
#endif

double processCpu() {
#ifdef _WIN32
    FILETIME created, exited, kernel, user;
    if (GetProcessTimes(GetCurrentProcess(), &created, &exited, &kernel, &user)) {
        return fileSeconds(kernel) + fileSeconds(user);
    }
#else
    // POSIX std::clock() 返回进程 CPU 时间，MSVC 的实现使用实际经过时间。
    const std::clock_t ticks = std::clock();
    if (ticks != std::clock_t(-1)) return static_cast<double>(ticks) / CLOCKS_PER_SEC;
#endif
    return -1.0;
}

const char* critScope(const Element& elem) {
    const Part* part = elem.part();
    const Instance* inst = part ? part->instance() : nullptr;
    if (inst) return inst->name().c_str();
    return part ? part->name().c_str() : "-";
}

} // namespace

void ExplicitStatus::start() {
    running_ = true;
    stepNum_ = 0;
    cpuStart_ = processCpu();
    std::cout << "\nDGFEM/EXPLICIT ANALYSIS STATUS\n" << std::flush;
}

void ExplicitStatus::finish(bool success) {
    if (!running_) return;
    std::cout << (success ? "\nDGFEM/EXPLICIT ANALYSIS COMPLETED\n"
                          : "\nDGFEM/EXPLICIT ANALYSIS FAILED\n") << std::flush;
    running_ = false;
}

void ExplicitStatus::beginStep(const Step& step, const TimeControl& clock) {
    // 求解器也可以脱离 FemModle::run() 独立运行。
    if (!running_) {
        stepNum_ = 0;
        cpuStart_ = processCpu();
    }
    ++stepNum_;
    nextMark_ = 1;
    std::ostringstream row;
    row << std::scientific << std::uppercase << std::setprecision(6)
        << "\n STEP " << stepNum_ << "  " << step.name()
        << "  ORIGIN " << clock.stepStart() << "  DURATION " << clock.totalTime()
        << "\n INITIAL STABLE INCREMENT " << clock.rawDt()
        << "  FIRST INCREMENT " << clock.nextDt() << "\n\n"
        << " INCREMENT     STEP TIME    TOTAL TIME   CPU TIME (s)         RAW DT      TARGET DT"
           "        USED DT  KINETIC ENERGY  CRITICAL ELEMENT (INSTANCE/PART)\n";
    std::cout << row.str() << std::flush;
}

bool ExplicitStatus::due(const TimeControl& clock, bool outFrame, bool finished) {
    // 一个增量跨过多个进度位置时，只记录一次实际到达的时刻。
    const double progress = (clock.currentTime() / clock.totalTime()) * kMarks;
    const bool crossed = nextMark_ <= progress;
    while (nextMark_ <= progress) ++nextMark_;
    if (finished || outFrame || crossed) return true;

    // 限制进程 CPU 时间查询频率，避免在每个增量调用系统接口。
    const auto now = std::chrono::steady_clock::now();
    if (now < pollAt_) return false;
    pollAt_ = now + std::chrono::seconds(1);
    const double cpu = processCpu();
    return cpuLast_ >= 0.0 && cpu - cpuLast_ >= kCpuGap;
}

void ExplicitStatus::writeRow(const TimeControl& clock, const Element& critElem, double kinetic) {
    cpuLast_ = processCpu();
    pollAt_ = std::chrono::steady_clock::now() + std::chrono::seconds(1);
    std::ostringstream row;
    row << std::uppercase << std::scientific << std::setprecision(6)
        << std::setw(10) << clock.stepCount()
        << std::setw(14) << clock.currentTime()
        << std::setw(14) << clock.analysisTime()
        << std::setw(15);
    if (cpuStart_ >= 0.0 && cpuLast_ >= cpuStart_) {
        row << std::fixed << std::setprecision(3) << (cpuLast_ - cpuStart_);
    } else {
        row << '-';
    }
    row << std::scientific << std::setprecision(6) << std::setw(15) << clock.rawDt()
        << std::setw(15) << clock.dt()
        << std::setw(15);
    if (clock.stepCount() == 0) row << '-';
    else row << clock.usedDt();
    row << std::setw(16) << kinetic
        << "  " << critElem.getId() << " (" << critScope(critElem) << ")\n";
    std::cout << row.str() << std::flush;
}

} // namespace DGFEM
