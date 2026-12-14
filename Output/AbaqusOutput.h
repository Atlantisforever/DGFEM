#pragma once

#include "Output.h"

#include <string>

namespace DGFEM {

class FemModle;

// AbaqusOutput: placeholder writer for the Abaqus-format results
// (.odb-style field data / .dat-style printed output) that the solver stages
// will produce. The class is wired into the Output hierarchy now (phase-2
// task 3) so later stages only fill in the file writing itself.
//
// Current behavior: every write reports "not available yet" and succeeds -
// nothing is written until the solver stages land.
class AbaqusOutput : public Output {
public:
    explicit AbaqusOutput(std::string outputDir = "out/abaqus")
        : Output(std::move(outputDir)) {}

    std::string name() const override { return "AbaqusOutput"; }

    // Geometry verification happens through VtkOutput; writing an
    // Abaqus-format mesh file is deferred to the solver stages.
    bool writeInitialMesh(const FemModle& model,
                          const std::string& fileName) const override;

    // Result frames (.odb field frames) arrive with the solver stages.
    bool writeFrame(const FemModle& model, const OutputFrame& frame) const override;

    // NOTE: Future data members are to be added HERE in this class,
    // kept clearly separated in the section above.
};

} // namespace DGFEM


