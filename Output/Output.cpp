#include "Output.h"

#include "../EngineModle/FEMModel/FemModle.h"

#include <iostream>

namespace DGFEM {

bool Output::writeFrame(const FemModle& model, const OutputFrame& frame) const {
    (void)model;
    std::cout << "[" << name() << "] frame " << frame.index
              << ": frame output is unavailable for this format\n";
    return true;
}

} // namespace DGFEM


