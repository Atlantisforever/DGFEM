#include "Output.h"

#include "../EngineModle/FEMModel/FemModle.h"

#include <iostream>

namespace DGFEM {

bool Output::writeFrame(const FemModle& model, int frameIndex) const {
    (void)model;
    // No solver runs yet (phase-2 rule: no solving), so there are no result
    // fields to write; report clearly instead of failing.
    std::cout << "[" << name() << "] frame " << frameIndex
              << ": no solver results yet - skipped\n";
    return true;
}

} // namespace DGFEM


