#pragma once

#include <memory>
#include <string>
#include <array>
#include <optional>
#include "ThermalInput.h"
#include <map>
#include <utility>
#include <vector>

namespace DGFEM {

class MaterialPointState;
struct MaterialPointKinematics;

// Retained Abaqus material keyword input. This keeps source properties available
// even when the current constitutive implementation does not evaluate them yet.
struct MaterialKeywordData {
    std::string keyword;
    std::map<std::string, std::string> options;
    std::vector<std::string> rawLines;
};

// 材料顶层基类（继承 + 多态的根节点）：各向同性线弹性、塑性、超弹性等从此派生
//
// 全部数据集中在顶层基类：任何派生材料类（ElasticMaterial、未来的 PlasticMaterial…）
// 不再持有任何数据成员，只实现行为（虚函数）。
class Material {
public:
    explicit Material(std::string name) : name_(std::move(name)) {}
    virtual ~Material() = default;

    Material(const Material&) = delete;
    Material& operator=(const Material&) = delete;

    const std::string& name() const { return name_; }
    const std::vector<MaterialKeywordData>& inputKeywords() const { return inputKeywords_; }
    void setInputKeywords(std::vector<MaterialKeywordData> keywords) {
        inputKeywords_ = std::move(keywords);
    }

    const HeatProps& heat() const { return heat_; }
    void setHeat(const HeatProps& props);
    // 温度相关物性。密度以初温查询，其他物性以本次积分温度查询。
    virtual bool thermalSolid() const { return false; }
    // 初始温度施加后初始化材料历史。仅在分析起点调用，不推进塑性或耗散。
    virtual void initThermalPoint(double, MaterialPointState&) const {}
    virtual double densityAt(double t) const;
    virtual double conductAt(double t) const;
    virtual double heatCapAt(double t) const;
    virtual double expandAt(double t) const;
    virtual std::array<double,2> elasticAt(double t) const;
    double density() const { return density_; }
    void setDensity(double rho) { density_ = rho; }

    // ---- 弹性参数（数据在顶层基类；派生材料类无数据成员）----
    double young() const { return young_; }        // 弹性模量 E
    double poisson() const { return poisson_; }    // 泊松比 nu
    void   setElastic(double young, double poisson) { young_ = young; poisson_ = poisson; }

    virtual std::string kind() const = 0;

    // 该材料每个积分点需要的标量历史变量个数（线弹性为 0）。
    // 积分点状态据此一次性分配 history 存储。
    virtual int historySize() const { return 0; }

    // 本构接口：小应变线弹性只需 stress = D : strain
    // 返回 3 分量应力 {s11, s22, s12}（平面应力 Voigt 形式）
    virtual std::array<double, 3> computeStress(const std::array<double, 3>& strain,
                                                MaterialPointState& state) const = 0;

    // 壳本构由派生材料选择 Kin 的总量或率量。默认使用空间对数应变。
    // 返回步末切向基下的 Cauchy 应力，参考构形的共轭应力须由材料先转换。
    virtual std::array<double, 3> updateMatPointShell(const MaterialPointKinematics& kin,
                                                      MaterialPointState& state) const;
    // 局部本构积分次数。仅由支持重建子步运动学的壳单元调用。
    virtual int shellSubsteps(const MaterialPointKinematics&, const MaterialPointState&) const {
        return 1;
    }

    // 壳单元支持的各向同性平面应力响应，包括由截面应力恢复厚度对数应变。
    virtual bool supportsPlaneStress() const { return false; }
    // 壳面内沙漏的剪切刚度比例。未定义塑性修正的材料保持原刚度。
    virtual double shellHgRatio(const MaterialPointState&) const { return 1.; }
    // 三维应力采用 [11,22,33,12,13,23]，剪应变采用工程分量。
    virtual bool supportsSolidStress() const { return false; }
    // 换网格时仅旋转切平面分量，不产生新的应变增量。
    virtual void mapShell(MaterialPointState& point, double angle) const;
    virtual void updateMatPointSolid(const MaterialPointKinematics& kin,
                                     MaterialPointState& trial) const;
    virtual double thicknessLogStrain(const std::array<double, 3>& stress,
                                      const MaterialPointState&) const {
        return -poisson() * (stress[0] + stress[1]) / young();
    }

    // 多态工厂：创建与本材料匹配的积分点状态
    // （默认返回基类状态；弹性/塑性等派生材料重载返回各自的积分点状态子类）
    virtual std::unique_ptr<MaterialPointState> createPointState() const;

    // 从试算点读取本步应变，在同一试算点写入应力与历史。
    // 如支持能量核算，返回单位积分测度的储能与内部耗散之和。
    virtual std::optional<double> evalPoint(const MaterialPointState& committed,
                                           MaterialPointState& trial, double increment) const;
    // 初始力评估从已提交状态读取内能密度，供能量平衡使用。
    virtual std::optional<double> initEnergyDens(const MaterialPointState&) const {
        return std::nullopt;
    }

protected:
    static void mapPlane(MaterialPointState& point, double angle);
    // 平面应力客观增量的弹性预测，同时累加积分点的客观总应变。
    std::array<double, 3> planeElasticTrial(const MaterialPointKinematics& kin,
                                            MaterialPointState& state) const;
    // 在正交切向基中旋转对称张量，数组第三个分量存放张量剪切量。
    static std::array<double, 3> rotatePlaneTensor(const std::array<double, 3>& value, double angle);
    void solidElasticPredictor(const MaterialPointKinematics& kin, MaterialPointState& trial) const;
    void solidElasticPredictor(const MaterialPointKinematics& kin, MaterialPointState& trial,
                               std::array<double,6>* plasticStrain) const;
    // ---- 全部数据（任何派生材料类不再持有数据成员）----
    std::string name_;
    std::vector<MaterialKeywordData> inputKeywords_; // 保留读取到的 Abaqus 材料关键字及原始数据
    HeatProps heat_;
    double density_ = 0.0;     // 质量密度（*DENSITY）

    double young_ = 0.0;       // 弹性模量 E（*ELASTIC）
    double poisson_ = 0.0;     // 泊松比 nu（*ELASTIC）

    // NOTE: Future data members are to be added HERE in this top-level base class,
    // kept clearly separated in the section above;
    // derived classes must stay free of data members.
};

} // namespace DGFEM


