#pragma once
#include "../../../Generic/GenericElement.h"
namespace DGFEM {
class Solid3DElement : public GenericElement {
public:
    // 由具体实体的 massTerms 提供质量，复用基类的激活检查与装配。
    void ComputeMass() const override { Element::ComputeMass(); }
    void setHeatTrial(double oldT, double newT) override {
        oldTemp_ = oldT;
        newTemp_ = newT;
    }
protected:
    double oldTemp_ = 0., newTemp_ = 0.; // 单点实体的步初、试算温度
    Solid3DElement(int id, std::string type, const std::vector<int>& nodes,
                   int vtkType, int gauss, bool reduced = false)
        : GenericElement(id, std::move(type), nodes, 3, Category::Solid,
                         vtkType, gauss, reduced) { setHourglassControl(reduced); }
};
}



