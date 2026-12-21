#pragma once

#include "ExplicitStatus.h"
#include "Output.h"

#include <memory>
#include <string>
#include <utility>

namespace DGFEM {

class FemModle;

// OutputManager: facade that organizes the concrete output writers (phase-2
// task 3). It OWNS the writers (unique_ptr store) and exposes them through
// base-class Output pointers, following the project-wide store/view rule:
// data and classes are connected by pointers, ownership lives in one place.
//
//   Output (abstract base)
//     |-- VtkOutput      initial mesh and transient field frames
//     |-- AbaqusOutput   Abaqus-format results (stub until the solver stages)
//
// The VTK on/off control variable lives in main() (phase-2 task 1); this
// manager simply performs whatever write it is asked to route.
class OutputManager {
public:
    // Creates the VtkOutput and AbaqusOutput writers.
    explicit OutputManager(std::string outputDir = "out/vtk");

    // ---- Output directory, propagated to every writer ----
    const std::string& outputDir() const { return outputDir_; }
    void setOutputDir(std::string dir);

    // ---- Writer access through the base-class interface ----
    Output& vtk() const { return *vtk_; }
    Output& abaqus() const { return *abaqus_; }
    ExplicitStatus& explicitStatus() { return status_; }

    // ---- Convenience passthrough used by main: VTK geometry verification ----
    bool writeInitialMesh(const FemModle& model,
                          const std::string& fileName = "mesh_initial.vtk") const;
    void enableFrames(bool enabled) { frames_ = enabled; }
    void beginAnalysis() { nextFrame_ = 0; beginStep(1); }
    void beginStep(std::size_t stepNo) { stepNo_ = stepNo; stepFrame_ = 0; }
    void writeFrame(const FemModle& model, const Step& step, const TimeControl& time,
                    const std::vector<const OutputRequest*>& requests);

private:
    std::string outputDir_;            // kept for queries; pushed to writers
    std::unique_ptr<Output> vtk_;      // polymorphic view: VtkOutput
    std::unique_ptr<Output> abaqus_;   // polymorphic view: AbaqusOutput
    ExplicitStatus status_;           // 显式分析的终端进度
    bool frames_ = false;             // 由正常入口设置，其他调用者可显式开启
    std::size_t nextFrame_ = 0;        // 下一帧编号，从 0 开始，跨分析步连续
    std::size_t stepNo_ = 1;           // 当前分析步编号
    std::size_t stepFrame_ = 0;        // 下一帧在当前分析步内的编号
};

} // namespace DGFEM


