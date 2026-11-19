#pragma once

#include "../../../../Core/MaterialPointState.h"

namespace DGFEM {

class GasketMaterialPointState final : public MaterialPointState {
public:
    const char* stateKind() const override { return "GasketMaterialPointState"; }

    double closure() const { return closure_; }
    void setClosure(double value) { closure_ = value; }
    double membraneStrain() const { return membraneStrain_; }
    void setMembraneStrain(double value) { membraneStrain_ = value; }
    double transverseShearStrain() const { return transverseShearStrain_; }
    void setTransverseShearStrain(double value) { transverseShearStrain_ = value; }

private:
    double closure_ = 0.0;
    double membraneStrain_ = 0.0;
    double transverseShearStrain_ = 0.0;
};

} // namespace DGFEM
