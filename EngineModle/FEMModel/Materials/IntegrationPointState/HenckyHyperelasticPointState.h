#pragma once
#include "HyperelasticMaterialPointState.h"

namespace DGFEM {

class HenckyHyperelasticPointState : public HyperelasticMaterialPointState {
public:
    const char* stateKind() const override { return "HenckyHyperelasticPointState"; }
};

} // namespace DGFEM


