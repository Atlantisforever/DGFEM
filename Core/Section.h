#pragma once

#include <string>
#include <utility>

namespace DGFEM {

class Material;

// 截面基类：存放模型截面属性（对应 Abaqus *SECTION 家族）
// 派生类放在 section/ 文件夹内：
//   SolidSection（*SOLID SECTION）、ShellSection（*SHELL SECTION）、
//   BeamSection（*BEAM SECTION）
//
// Abaqus 组织逻辑：Section 以指针形式持有 Material（*SECTION, MATERIAL=名字
// 在读取阶段解析，finalizeElements 阶段解析为 Material*），单元经
// section 指针间接访问材料与几何厚度，不直接持有材料。
class Section {
public:
    explicit Section(std::string name) : name_(std::move(name)) {}
    virtual ~Section() = default;

    const std::string& name() const { return name_; }
    virtual std::string kind() const = 0;

    // ---- 单元集合名（截面作用范围，对应 *SECTION, ELSET=）----
    virtual const std::string& elsetName() const = 0;

    // ---- 材料名（读取期记录，装配期解析为 material() 指针）----
    virtual const std::string& materialName() const = 0;

    // ---- 几何厚度：实体/梁截面默认 1.0，壳截面为总厚度 ----
    virtual double thickness() const { return 1.0; }

    // ---- 材料指针（Abaqus: Section 组织 Material）----
    // 材料在读取期先以名字记录，模型装配期解析为指针并写入此处。
    const Material* material() const { return material_; }
    Material*       material()       { return material_; }
    void            setMaterial(Material* m) { material_ = m; }

private:
    std::string name_;
    Material* material_ = nullptr;   // 非拥有：生命周期由 FemModle::materials_ 管理
};

} // namespace DGFEM


