#pragma once
#include "MaterialPointState.h"

namespace DGFEM {

class CreepMaterialPointState : public MaterialPointState {
public:
    const char* stateKind() const override { return "CreepMaterialPointState"; }
};

} // namespace DGFEM


