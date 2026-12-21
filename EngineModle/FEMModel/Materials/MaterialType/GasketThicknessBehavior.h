#pragma once
namespace DGFEM {
class GasketThicknessBehavior {
public:
    virtual ~GasketThicknessBehavior() = default;
    bool unloading() const { return unloading_; }
    void setUnloading(bool value) { unloading_ = value; }
    double value() const { return value_; }
    void setValue(double value) { value_ = value; }
private:
    bool unloading_ = false;
    double value_ = 0.0;
};
}
