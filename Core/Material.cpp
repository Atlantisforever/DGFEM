#include "Material.h"

#include "MaterialPointState.h"
#include <stdexcept>

namespace DGFEM {

// 默认创建基类积分点状态；弹性/塑性等派生材料经重载返回各自的
// 积分点状态子类（多态工厂，见 ElasticMaterial 等）
std::unique_ptr<MaterialPointState> Material::createPointState() const {
    return std::make_unique<MaterialPointState>();
}

std::optional<double> Material::evalPoint(const MaterialPointState&,
                                          MaterialPointState&, double) const {
    throw std::runtime_error("explicit constitutive update is unavailable for material '" + name() + "'");
}

} // namespace DGFEM


