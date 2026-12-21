#pragma once
#include "GasketElasticity.h"
#include "GasketThicknessBehavior.h"
#include <memory>
#include <string>
#include <utility>
namespace DGFEM {
class GasketBehavior {
public:
    explicit GasketBehavior(std::string name) : name_(std::move(name)) {}
    const std::string& name() const { return name_; }
    void setMembrane(std::unique_ptr<MembraneElasticity> value) { membrane_ = std::move(value); }
    void setTransverseShear(std::unique_ptr<TransverseShearElasticity> value) { transverseShear_ = std::move(value); }
    void setThickness(std::unique_ptr<GasketThicknessBehavior> value) { thickness_ = std::move(value); }
    MembraneElasticity* membrane() const { return membrane_.get(); }
    TransverseShearElasticity* transverseShear() const { return transverseShear_.get(); }
    GasketThicknessBehavior* thickness() const { return thickness_.get(); }
private:
    std::string name_;
    std::unique_ptr<MembraneElasticity> membrane_;
    std::unique_ptr<TransverseShearElasticity> transverseShear_;
    std::unique_ptr<GasketThicknessBehavior> thickness_;
};
}
