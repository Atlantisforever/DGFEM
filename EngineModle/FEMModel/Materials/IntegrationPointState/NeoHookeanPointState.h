#pragma once
#include "HyperelasticMaterialPointState.h"

namespace DGFEM {

class NeoHookeanPointState : public HyperelasticMaterialPointState {
public:
    const char* stateKind() const override { return "NeoHookeanPointState"; }
};

} // namespace DGFEM


