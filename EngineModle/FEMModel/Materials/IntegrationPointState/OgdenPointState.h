#pragma once
#include "HyperelasticMaterialPointState.h"

namespace DGFEM {

class OgdenPointState : public HyperelasticMaterialPointState {
public:
    const char* stateKind() const override { return "OgdenPointState"; }
};

} // namespace DGFEM


