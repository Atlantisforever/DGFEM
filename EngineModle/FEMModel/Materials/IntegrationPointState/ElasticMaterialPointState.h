#pragma once

#include "MaterialPointState.h"

namespace DGFEM {

// 弹性材料积分点状态：与 ElasticMaterial 配套的多态状态子类。
//
// 线弹性本构无额外内部变量（历史变量数为 0），当前仅重载状态标识；
// 塑性/损伤等材料按同一模式派生（补充各自的历史变量与内部状态）。
// 由 Material::createPointState() 多态工厂创建，
// 经 Element::integrationPoints() 以基类指针统一持有。
class ElasticMaterialPointState : public MaterialPointState {
public:
    const char* stateKind() const override { return "ElasticMaterialPointState"; }
};

} // namespace DGFEM


