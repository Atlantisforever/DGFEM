#pragma once

#include "CohesiveElement.h"

namespace DGFEM {

// Concrete class generated from the Abaqus keyword: *ELEMENT, TYPE=COH3D8.
class COH3D8 final : public CohesiveElement {
public:
    COH3D8(int id, const std::vector<int>& nodeIds);
};

} // namespace DGFEM


