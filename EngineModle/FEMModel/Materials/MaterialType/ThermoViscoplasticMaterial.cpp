#include "ThermoViscoplasticMaterial.h"

#include "MaterialPointKinematics.h"
#include "../IntegrationPointState/PlasticMaterialPointState.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace DGFEM {
namespace {
// 一阶 Jaumann 输运项 dt*(W T - T W)，只作用在步初张量。
// 应变以工程剪切分量存储，计算对易子时要还原为张量剪切分量。
std::array<double,6> spinTerm(const MaterialPointKinematics& kin,
                              const std::array<double,6>& src, bool strain) {
    constexpr int slot[3][3] = {{0,3,4},{3,1,5},{4,5,2}};
    std::array<double,6> result{};
    double w[3][3], t[3][3];
    const auto& l = kin.velocityGradient;
    for (int i=0; i<3; ++i) {
        for (int j=0; j<3; ++j) {
            w[i][j] = .5*kin.dt*(l[i][j]-l[j][i]);
            t[i][j] = src[slot[i][j]]*(strain && i!=j ? .5 : 1.);
        }
    }
    for (int i=0; i<3; ++i) {
        for (int j=i; j<3; ++j) {
            double& value = result[slot[i][j]];
            for (int k=0; k<3; ++k) value += w[i][k]*t[k][j]-t[i][k]*w[k][j];
            if (strain && i!=j) value *= 2.;
        }
    }
    return result;
}

double misesDeviator(const MaterialPointState& point,
                     std::array<double,6>& deviator, double& mean) {
    double norm = 0.;
    mean = (point.stress(0)+point.stress(1)+point.stress(2))/3.;
    for (int c=0; c<6; ++c) {
        deviator[c] = point.stress(c)-(c<3 ? mean : 0.);
        norm += (c<3 ? 1. : 2.)*deviator[c]*deviator[c];
    }
    return std::sqrt(1.5*norm);
}
}


// 数据由积分点独占。试算与提交沿用基类 history 的拷贝和交换。
class ThermoPlasticPoint final : public PlasticMaterialPointState {
public:
    static constexpr int rate = 7;  // 滤波后的等效塑性应变率
    static constexpr int flow = 8;  // 上次接受的屈服应力
    static constexpr int work = 9;  // 当前体积下的累计塑性功密度
    static constexpr int jac = 10;  // 上次接受的体积比，初始为零

    static constexpr int power = 11; // 上次接受的塑性功增量 / 该增量步长

    double plasticPower() const override { return history()[power]; }
    const char* stateKind() const override { return "ThermoPlasticPoint"; }
    double vonMises() const override {
        std::array<double,6> dev;
        double mean;
        return misesDeviator(*this,dev,mean);
    }
    std::optional<double> yieldStress() const override { return history()[flow]; }
    std::optional<double> plasticEnergy() const override { return history()[work]; }
    std::optional<std::array<double,6>> plasticStrain() const override {
        std::array<double,6> pe;
        std::copy_n(history()+1,6,pe.begin());
        return pe;
    }
};

int ThermoViscoplasticMaterial::historySize() const {
    return ThermoPlasticPoint::power+1;
}

void ThermoViscoplasticMaterial::initThermalPoint(double temp, MaterialPointState& point) const {
    double flow, hard, visc;
    if (!supportsSolidStress() || point.historySize()!=historySize())
        throw std::runtime_error("missing initial Johnson-Cook point history");
    // YIELDS 在第 0 帧就应反映初温。保留首增量独立的塑性功积分约定。
    tangent(0.,0.,temp,flow,hard,visc);
    point.history()[ThermoPlasticPoint::flow] = flow;
}

// 在已接受的塑性历史和本次积分温度上求流动应力及偏导。
// 首次屈服没有塑性历史，避免对零点的分数次幂和对数求导。
void ThermoViscoplasticMaterial::tangent(double ep, double rate, double temp,
                                        double& flow, double& hard, double& visc) const {
    const auto& jc = *heat().hardJC;
    double theta, soft, base, factor;
    theta = std::clamp((temp-jc[5])/(jc[4]-jc[5]),0.,1.);
    soft = jc[3]==0. ? 1. : 1.-std::pow(theta,jc[3]);
    base = jc[0]+jc[1]*std::pow(ep,jc[2]);
    factor = 1.;
    visc = 0.;
    if (heat().rateJC && rate>(*heat().rateJC)[1]) {
        const auto& law = *heat().rateJC;
        factor += law[0]*std::log(rate/law[1]);
        visc = soft*base*law[0]/rate;
    }
    flow = soft*base*factor;
    hard = ep>0. ? soft*factor*jc[1]*jc[2]*std::pow(ep,jc[2]-1.) : 0.;
    if (!std::isfinite(flow) || !std::isfinite(hard) || !std::isfinite(visc))
        throw std::runtime_error("invalid Johnson-Cook tangent");
}

void ThermoViscoplasticMaterial::updateMatPointSolid(
        const MaterialPointKinematics& kin, MaterialPointState& trial) const {
    std::array<double,6> dev{}, pe{}; // 偏应力及工程塑性应变
    double mean, q, shear, ep, rate, temp;
    double flow, hard, visc, limit, slope, dep, yield, scale;
    double oldY, oldJ, work;
    constexpr double filter = .9; // 当前塑性率权重
    if (!supportsSolidStress() || trial.historySize()!=historySize())
        throw std::runtime_error("missing Johnson-Cook point history");
    if (!std::isfinite(kin.dt) || kin.dt<0. || !(kin.volRatio>0.) || !std::isfinite(kin.volRatio))
        throw std::runtime_error("invalid Johnson-Cook time or volume");
    trial.setPlasticWorkIncrement(0.);
    if (kin.dt==0.) return;

    double* hist = trial.history();
    ep = hist[0];
    rate = hist[ThermoPlasticPoint::rate];
    temp = kin.coupled ? kin.newTemp : (*heat().hardJC)[5];
    if (!(ep>=0.) || !(rate>=0.) || !std::isfinite(temp))
        throw std::runtime_error("invalid Johnson-Cook history or temperature");
    std::copy_n(hist+1,6,pe.begin());
    std::array<double,6> ds{}, de{}, dp{}; // 步初应力、机械应变、塑性应变的旋转项
    if (kin.endGrad) {
        MaterialPointKinematics local;
        std::array<double,6> s, e;
        for (int c=0; c<6; ++c) {
            s[c] = trial.stress(c);
            e[c] = trial.strain(c);
        }
        ds = spinTerm(kin,s,false);
        de = spinTerm(kin,e,true);
        dp = spinTerm(kin,pe,true);
        // 先在步初方向作塑性返回，再叠加旋转项，避免重复旋转应变增量。
        local = kin;
        local.velocityGradient = {};
        solidElasticPredictor(local,trial,&pe);
    } else {
        solidElasticPredictor(kin,trial,&pe);
    }
    q = misesDeviator(trial,dev,mean);
    const auto mod = kin.coupled ? elasticAt(temp) : std::array<double,2>{young(),poisson()};
    shear = mod[0]/(2.*(1.+mod[1]));
    tangent(ep,rate,temp,flow,hard,visc);

    // 速率增量为 filter*(dep/dt-rate)。与 J2 径向返回联立，
    // 弹性卸载时也必须推进滤波历史。
    limit = std::max(0.,flow-filter*visc*rate);
    slope = hard+filter*visc/kin.dt;
    dep = std::max(0.,q-limit)/(3.*shear+slope);
    yield = limit+slope*dep;
    if (!std::isfinite(q) || !std::isfinite(yield) || !std::isfinite(dep/kin.dt))
        throw std::runtime_error("invalid Johnson-Cook return");
    scale = dep>0. ? yield/q : 1.;
    for (int c=0; c<6; ++c) {
        if (dep>0.) pe[c] += (c<3 ? 1.5 : 3.)*dep*dev[c]/q;
        hist[c+1] = pe[c]+dp[c];
        trial.setStrain(c,trial.strain(c)+de[c]);
        const double stress = dep>0. ? scale*dev[c]+(c<3 ? mean : 0.) : trial.stress(c);
        trial.setStress(c,stress+ds[c]);
    }

    // 塑性功按平均屈服应力和中点体积积分。累计量按当前体积输出，
    // 热方程只使用本增量的贡献，热转换系数由求解器施加一次。
    oldJ = hist[ThermoPlasticPoint::jac];
    oldY = oldJ>0. ? hist[ThermoPlasticPoint::flow] : flow;
    if (oldJ==0.) oldJ = 1.;
    work = .5*(oldY+yield)*dep;
    // 由平均密度换算中点体积（两端体积的调和平均值）。
    // PENER 随体积输运，显式热源按增量末构形装配。
    const double ratio = oldJ/kin.volRatio;
    double& energy = hist[ThermoPlasticPoint::work];
    energy = energy*ratio+2.*ratio/(1.+ratio)*work;
    if (!std::isfinite(energy)) throw std::runtime_error("nonfinite plastic energy");
    hist[ThermoPlasticPoint::jac] = kin.volRatio;
    hist[ThermoPlasticPoint::flow] = yield;
    hist[ThermoPlasticPoint::rate] = (1.-filter)*rate+filter*(dep/kin.dt);
    hist[0] = ep+dep;
    // 到达熔点时清除硬化和速率记忆，保留体积响应和已耗散的能量。
    // 塑性应变张量仍记录不可逆变形，避免冷却后恢复旧的偏应力。
    const auto& jc = *heat().hardJC;
    if (jc[3]>0. && temp>=jc[4]) {
        hist[0] = 0.;
        hist[ThermoPlasticPoint::rate] = 0.;
        const double vol = (trial.strain(0)+trial.strain(1)+trial.strain(2))/3.;
        for (int c=0; c<6; ++c) {
            hist[c+1] = trial.strain(c)-(c<3 ? vol : 0.);
            trial.setStress(c,c<3 ? mean : 0.);
        }
    }
    // 在产生耗散时换算为功率，不能用下一增量的步长反推。
    hist[ThermoPlasticPoint::power] = work/kin.dt;
    if (!std::isfinite(hist[ThermoPlasticPoint::power]))
        throw std::runtime_error("nonfinite plastic dissipation rate");
    trial.setPlasticWorkIncrement(work);
}

std::array<double,3> ThermoViscoplasticMaterial::computeStress(
        const std::array<double,3>&, MaterialPointState&) const {
    throw std::logic_error("Johnson-Cook material only supports 3D solid stress");
}

std::unique_ptr<MaterialPointState> ThermoViscoplasticMaterial::createPointState() const {
    auto point = std::make_unique<ThermoPlasticPoint>();
    point->setHistorySize(historySize());
    return point;
}

} // namespace DGFEM
