#pragma once

#include "MaterialPointState.h"

namespace DGFEM {

// Integration-point state paired with PlasticMaterial.
// The history vector is owned by MaterialPointState and remains solver-ready.
class PlasticMaterialPointState : public MaterialPointState {
public:
    const char* stateKind() const override { return "PlasticMaterialPointState"; }
};

} // namespace DGFEM


