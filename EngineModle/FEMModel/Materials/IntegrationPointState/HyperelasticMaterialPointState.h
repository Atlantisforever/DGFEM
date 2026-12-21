#pragma once
#include "MaterialPointState.h"

namespace DGFEM {

class HyperelasticMaterialPointState : public MaterialPointState {
public:
    const char* stateKind() const override { return "HyperelasticMaterialPointState"; }
};

} // namespace DGFEM


