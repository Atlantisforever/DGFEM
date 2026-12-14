#include "AbaqusOutput.h"

#include "../EngineModle/FEMModel/FemModle.h"

#include <iostream>
#include <utility>

namespace DGFEM {

bool AbaqusOutput::writeInitialMesh(const FemModle& model,
                                    const std::string& fileName) const {
    (void)model; (void)fileName;
    // Deferred on purpose: mesh verification output is VtkOutput's job in
    // this stage; the Abaqus-format writer starts with the solver stages.
    std::cout << "[" << name() << "] initial mesh: not implemented until the "
                 "solver stages - skipped\n";
    return true;
}

bool AbaqusOutput::writeFrame(const FemModle& model, const OutputFrame& frame) const {
    (void)model;
    std::cout << "[" << name() << "] frame " << frame.index
              << ": not implemented until the solver stages - skipped\n";
    return true;
}

} // namespace DGFEM


