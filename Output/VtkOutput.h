#pragma once

#include "Output.h"

#include <string>

namespace DGFEM {

class FemModle;

// VtkOutput: writes the finite element geometry as legacy ASCII VTK
// (UNSTRUCTURED_GRID) so the read-back of the .inp can be verified visually.
//
// Phase-1 rule (requirement 7): the VTK file contains ONLY the geometry -
//   POINTS     node coordinates
//   CELLS      element connectivity mapped to VTK point indices
//   CELL_TYPES element type per cell via the polymorphic Element::vtkType()
// No mass, no stress/strain or other result fields are written.
class VtkOutput : public Output {
public:
    explicit VtkOutput(std::string outputDir = "out/vtk")
        : Output(std::move(outputDir)) {}

    std::string name() const override { return "VtkOutput"; }

    // Write <outputDir>/<fileName>: geometry only (see class comment).
    bool writeInitialMesh(const FemModle& model,
                          const std::string& fileName) const override;

    // Result frames belong to the solver stages; skipped (base behavior).
    // bool writeFrame(...) inherited from Output.

    // NOTE: Future data members are to be added HERE in this class,
    // kept clearly separated in the section above.
};

} // namespace DGFEM


