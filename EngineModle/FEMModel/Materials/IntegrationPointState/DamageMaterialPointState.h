#pragma once
#include "MaterialPointState.h"

namespace DGFEM {

class DamageMaterialPointState : public MaterialPointState {
public:
    const char* stateKind() const override { return "DamageMaterialPointState"; }
};

} // namespace DGFEM


