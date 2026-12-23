#pragma once

#include "../../../Core/Material.h"
#include <array>

namespace DGFEM {

// 小变形各向同性线弹性材料（*ELASTIC, TYPE=ISOTROPIC）
//
// 无数据成员：弹性参数（E、nu）存于顶层基类 Material，
// 经 Material::young()/poisson() 读取。
class ElasticMaterial : public Material {
public:
    ElasticMaterial(std::string name, double young, double poisson);

    std::string kind() const override { return "ELASTIC (ISOTROPIC)"; }
    bool supportsPlaneStress() const override { return true; }
    bool thermalSolid() const override { return true; }
    bool supportsSolidStress() const override { return true; }
    void updateMatPointSolid(const MaterialPointKinematics& kin, MaterialPointState& trial) const override;
    std::array<double, 3> updateMatPointShell(const MaterialPointKinematics& kin,
                                              MaterialPointState& state) const override;

    // 平面应力本构矩阵 D (3x3, Voigt {11,22,12})
    std::array<std::array<double, 3>, 3> planeStressMatrix() const;

    std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                        MaterialPointState& state) const override;

    // 多态工厂：弹性材料返回 ElasticMaterialPointState
    std::unique_ptr<MaterialPointState> createPointState() const override;

    // NOTE: Reserved section for future data members — add related content here.
    // (Currently empty by design: all data lives in the top-level base class Material.)
};

} // namespace DGFEM


