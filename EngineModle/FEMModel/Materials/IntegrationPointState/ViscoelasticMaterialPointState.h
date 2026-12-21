#pragma once
#include "MaterialPointState.h"

namespace DGFEM {

class ViscoelasticMaterialPointState : public MaterialPointState {
public:
    const char* stateKind() const override { return "ViscoelasticMaterialPointState"; }
};

} // namespace DGFEM


