#pragma once

#include "../../../../Core/MaterialPointState.h"

namespace DGFEM {

class FluidMaterialPointState final : public MaterialPointState {
public:
    const char* stateKind() const override { return "FluidMaterialPointState"; }
};

} // namespace DGFEM
