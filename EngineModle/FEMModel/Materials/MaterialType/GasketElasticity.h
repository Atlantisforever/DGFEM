#pragma once
namespace DGFEM {
class GasketElasticity {
public:
    enum class Component { Membrane, TransverseShear };
    explicit GasketElasticity(Component component) : component_(component) {}
    virtual ~GasketElasticity() = default;
    Component component() const { return component_; }
    double value() const { return value_; }
    void setValue(double value) { value_ = value; }
private:
    Component component_;
    double value_ = 0.0;
};
class MembraneElasticity final : public GasketElasticity {
public: MembraneElasticity() : GasketElasticity(Component::Membrane) {}
};
class TransverseShearElasticity final : public GasketElasticity {
public: TransverseShearElasticity() : GasketElasticity(Component::TransverseShear) {}
};
}
