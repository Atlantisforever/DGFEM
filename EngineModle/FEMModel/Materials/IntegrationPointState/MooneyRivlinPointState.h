#pragma once
#include "HyperelasticMaterialPointState.h"

namespace DGFEM {

class MooneyRivlinPointState : public HyperelasticMaterialPointState {
public:
    const char* stateKind() const override { return "MooneyRivlinPointState"; }
};

} // namespace DGFEM


