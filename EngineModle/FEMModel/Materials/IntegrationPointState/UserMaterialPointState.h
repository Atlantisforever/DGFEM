#pragma once
#include "MaterialPointState.h"

namespace DGFEM {

class UserMaterialPointState : public MaterialPointState {
public:
    const char* stateKind() const override { return "UserMaterialPointState"; }
};

} // namespace DGFEM


