#pragma once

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
//     |-- VtkOutput      geometry-only VTK verification file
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

    // ---- Convenience passthrough used by main: VTK geometry verification ----
    bool writeInitialMesh(const FemModle& model,
                          const std::string& fileName = "mesh_initial.vtk") const;
    bool writeFrame(const FemModle& model, int frameIndex) const;

private:
    std::string outputDir_;            // kept for queries; pushed to writers
    std::unique_ptr<Output> vtk_;      // polymorphic view: VtkOutput
    std::unique_ptr<Output> abaqus_;   // polymorphic view: AbaqusOutput
};

} // namespace DGFEM


