#pragma once

#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

class Material;
class Part;
class Instance;

// 截面基类：存放模型截面属性（对应 Abaqus *SECTION 家族）
// 派生类放在 section/ 文件夹内：
//   SolidSection（*SOLID SECTION）、ShellSection（*SHELL SECTION）、
//   BeamSection（*BEAM SECTION）、SurfaceSection（*SURFACE SECTION）
//
// 读取时记录 MATERIAL= 指定的材料名。finalizeElements() 按名称连接模型持有的 Material，
// 单元通过截面访问材料和厚度。
//
// 成员关系（三层存在形式；除 Material 外，指针均为非拥有引用）：
//   声明  Assembly::sectionDeclarations_（模型/Assembly 级）
//         或 Part::sectionStore_（*PART/*INSTANCE 内定义，携带 instanceScope_）
//   副本  Part::resolveSection() 以声明地址为键 clone() 到 resolvedSections_，
//         再经 Element::setSection() 绑定给该 Part 的单元
//   使用  Element::section_ -> Section -> material() -> Material
//   回指  part_（副本所属 Part）/ instanceScope_（声明所属实例，用于限定 ELSET 解析）
//   因此 Section 指针不能跨 Part 共享：每个计算 Part 必须持有自己的副本。
class Section {
public:
    explicit Section(std::string name) : name_(std::move(name)) {}
    virtual ~Section() = default;

    const std::string& name() const { return name_; }
    virtual std::string kind() const = 0;
    virtual std::unique_ptr<Section> clone() const = 0;
    const Part* part() const { return part_; }
    const Instance* instanceScope() const { return instanceScope_; }
    void setInstanceScope(const Instance* instance) { instanceScope_ = instance; }
    bool assemblyScoped() const { return assemblyScoped_; }
    void setAssemblyScoped() { assemblyScoped_ = true; }

    // ---- 单元集合名（截面作用范围，对应 *SECTION, ELSET=）----
    virtual const std::string& elsetName() const = 0;

    // ---- 材料名（读取期记录，装配期解析为 material() 指针）----
    virtual const std::string& materialName() const = 0;

    // ---- 几何厚度：实体/梁截面默认 1.0，壳截面为总厚度 ----
    virtual bool secondOrder() const { return true; } // 原有力学单元保持中点构形
    virtual double thickness() const { return 1.0; }

    // 厚度积分点数为 0 表示该截面不提供壳厚度积分。
    virtual int integrationPointsThroughThickness() const { return 0; }
    virtual bool usesSimpsonRule() const { return false; }
    virtual bool composite() const { return false; }
    virtual bool hasOrientation() const { return false; }
    virtual double offset() const { return 0.0; } // 参考面偏置与厚度之比
    virtual bool usesNodalThickness() const { return false; }
    virtual std::vector<double> layerThicknessesForTotal(double total) const { return {total}; }

    // 截面驱动的节点温度自由度数；热壳/热梁截面按各自厚度积分规则提供。
    virtual std::optional<int> sectionTemperatureDofCount() const { return std::nullopt; }

    // ---- 材料指针（Abaqus: Section 组织 Material）----
    // 材料在读取期先以名字记录，模型装配期解析为指针并写入此处。
    const Material* material() const { return material_; }
    Material*       material()       { return material_; }
    void            setMaterial(Material* m) { material_ = m; }

private:
    friend class Part;
    std::string name_;

    // 类间联络。截面匹配使用输入作用域，计算截面的生命周期由所属 Part 管理。
    const Part* part_ = nullptr;              // 非拥有回指，Part 本地存储或生成副本时设置
    const Instance* instanceScope_ = nullptr; // 非拥有引用，限定在该实例中解析截面的 ELSET
    bool assemblyScoped_ = false;             // 标记截面声明是否在 Assembly 作用域
    Material* material_ = nullptr;            // 非拥有引用，模型持有对象，单元通过此指针访问本构
};

} // namespace DGFEM


