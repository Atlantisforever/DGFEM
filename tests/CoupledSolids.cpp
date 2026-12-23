#include "Core/Element.h"
#include "Core/MaterialPointKinematics.h"
#include "EngineModle/FEMModel/Materials/MaterialFactory.h"
#include "Core/TimeControl.h"
#include "Core/Step.h"
#include "EngineModle/FEMModel/FemModle.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace {
using namespace DGFEM;

void require(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}

double mises3d(const MaterialPointState& point) {
    const double mean=(point.stress(0)+point.stress(1)+point.stress(2))/3.;
    double norm=0.;
    for (int c=0;c<6;++c) {
        const double s=point.stress(c)-(c<3 ? mean : 0.);
        norm+=(c<3 ? 1. : 2.)*s*s;
    }
    return std::sqrt(1.5*norm);
}

void verifyJohnsonCookMaterial() {
    MaterialDefinition definition;
    definition.name="JC";
    definition.plastic=true;
    definition.elastic=std::array<double,2>{200000.,.3};
    definition.heat.hardJC=std::array<double,6>{100.,50.,.5,1.,1000.,20.};
    definition.heat.rateJC=std::array<double,2>{.05,.001};
    definition.heat.inelasticHeatFraction=.6;
    std::string error;
    auto material=MaterialFactory::create(definition,error);
    require(material!=nullptr,"Johnson-Cook material construction failed");
    require(material->supportsSolidStress() && material->thermalSolid() &&
            material->historySize()>=7,"Johnson-Cook material capabilities");

    auto committed=material->createPointState();
    committed->setHistorySize(material->historySize());
    committed->setMaterial(material.get());
    auto trial=committed->makeTrial();
    MaterialPointKinematics kin;
    kin.coupled=true;
    kin.oldTemp=20.;
    kin.newTemp=510.;
    kin.dt=.001;
    kin.strainIncrement[3]=.01;
    kin.strainRate[3]=10.;
    kin.velocityGradient[0][1]=5000.;
    kin.velocityGradient[1][0]=5000.;
    material->updateMatPointSolid(kin,*trial);

    const double peeq=trial->equivalentPlasticStrain().value();
    const double rate=.9*peeq/kin.dt;
    const double theta=.5;
    const double expected=100.*(1.-theta);
    require(peeq>0. && std::abs(mises3d(*trial)-expected)<1.e-7,
            "Johnson-Cook rate/temperature return mapping");
    require(std::abs(trial->plasticWorkIncrement()-expected*peeq)<1.e-10,
            "Johnson-Cook plastic dissipation");
    require(committed->equivalentPlasticStrain().value()==0. &&
            committed->plasticWorkIncrement()==0.,
            "Johnson-Cook trial changed the accepted integration-point state");

    require(committed->plasticPower()==0. &&
            std::abs(trial->plasticPower()*kin.dt-expected*peeq)<1.e-12,
            "trial dissipation rate");
    const double accepted=peeq;
    committed->commitTrial(*trial);
    require(std::abs(committed->equivalentPlasticStrain().value()-accepted)<1.e-14 &&
            committed->plasticWorkIncrement()>0.,
            "Johnson-Cook state commit");
    auto zero=committed->makeTrial();
    kin.dt=0.;
    material->updateMatPointSolid(kin,*zero);
    require(zero->plasticWorkIncrement()==0. &&
            std::abs(zero->equivalentPlasticStrain().value()-accepted)<1.e-14,
            "zero-time Johnson-Cook evaluation repeated plastic heating");
    require(material->heat().inelasticHeatFraction.value()==.6,
            "Johnson-Cook inelastic heat fraction");

    kin.dt=.001;
    auto second=committed->makeTrial();
    material->updateMatPointSolid(kin,*second);
    const double increment=second->equivalentPlasticStrain().value()-accepted;
    const double base=100.+50.*std::sqrt(peeq);
    const double slope=25./std::sqrt(peeq);
    const double delta=.9*(increment/kin.dt-rate);
    const double secondYield=((base+slope*increment)*(1.+.05*std::log(rate/.001))
                             +base*.05*delta/rate)*(1.-theta);
    require(increment>0. && std::abs(mises3d(*second)-secondYield)<1.e-7,
            "Johnson-Cook plastic strain history was not used in the next return");
    require(std::abs(second->plasticWorkIncrement()-(.5*(expected+secondYield))*increment)<1.e-10,
            "Johnson-Cook second-increment plastic dissipation");
}

// 以已有塑性历史做纯刚体转动，选用中点运动学。先卸载到屈服面内，
// 这样旋转过程中新增的塑性功一定是数值错误。
void verifySpin() {
    MaterialDefinition def;
    def.name="spin";
    def.plastic=true;
    def.elastic=std::array<double,2>{200000.,.3};
    def.heat.hardJC=std::array<double,6>{100.,0.,1.,1.,1000.,20.};
    std::string error;
    auto mat=MaterialFactory::create(def,error);
    require(mat!=nullptr,"rotation material");
    auto state=mat->createPointState();
    state->setMaterial(mat.get());
    MaterialPointKinematics kin;
    kin.coupled=true;
    kin.dt=1.;
    kin.oldTemp=kin.newTemp=20.;
    kin.strainIncrement[0]=.002;
    mat->updateMatPointSolid(kin,*state);
    kin.strainIncrement[0]=-.0002;
    mat->updateMatPointSolid(kin,*state);
    kin.strainIncrement={};
    const double q=state->vonMises();
    const double pe=state->equivalentPlasticStrain().value();
    const double work=state->plasticEnergy().value();
    require(pe>0. && work>0. && q<100.,"rotation fixture");
    for (int axis=0; axis<3; ++axis) {
        for (double angle : {1.2,-2.8}) {
            const int i=(axis+1)%3;
            const int j=(axis+2)%3;
            kin.velocityGradient={};
            kin.velocityGradient[i][j]=-angle;
            kin.velocityGradient[j][i]=angle;
            auto trial=state->makeTrial();
            mat->updateMatPointSolid(kin,*trial);
            require(std::abs(trial->vonMises()-q)<1.e-10,"Mises changed in rotation");
            require(trial->equivalentPlasticStrain().value()==pe &&
                    trial->plasticEnergy().value()==work &&
                    trial->plasticWorkIncrement()==0.,"plastic work from rotation");
            const double expected=state->stress(i)*std::pow(std::cos(angle),2)
                                 +state->stress(j)*std::pow(std::sin(angle),2);
            require(std::abs(trial->stress(i)-expected)<1.e-10,"incorrect stress orientation");
        }
    }
    kin.velocityGradient={};
    kin.newTemp=1000.;
    mat->updateMatPointSolid(kin,*state);
    require(state->equivalentPlasticStrain().value()==0. &&
            state->vonMises()<1.e-10,"melt reset");
    kin.oldTemp=1000.;
    kin.newTemp=20.;
    mat->updateMatPointSolid(kin,*state);
    require(state->vonMises()<1.e-10,"cooling restored old deviator");
}

// 均匀受限加热的独立标量平衡解。采用二分法，与求解器的逐次迭代交叉验证。
double hydroTrace(double t) {
    return -6.*(120.-t)*0.001*(t-20.);
}

double hotRef() {
    double prev = 20.;
    for (int i=0; i<5; ++i) {
        double lo = prev, hi = prev+.2;
        for (int j=0; j<48; ++j) {
            const double t = .5*(lo+hi);
            const double mid = .5*(t+prev)+273.15;
            const double res = 4.*(t-prev)-.4+.001*mid*(hydroTrace(t)-hydroTrace(prev));
            if (res>0.) hi = t;
            else lo = t;
        }
        prev = .5*(lo+hi);
    }
    return prev;
}

// 同时开启两种热源。用受限拉伸的解析偏应力与体积应变独立核对每一增量，
// 排查温度迭代导致重复屈服、重复发热或节点热源重复装配。
void verifyExchange() {
    double prevT, prevQ, ep;
    prevT = 20.;
    prevQ = ep = 0.;
    for (int i=1; i<=5; ++i) {
        FemModle model;
        require(model.loadFromInp("jc_exchange.inp"),"missing coupled plastic deck");
        model.steps().at(0)->setTimePeriod(i*.001);
        model.run();
        const double vol = 1.+i*.001;
        const double de = .001/vol;
        const double dep = (80.*de-(i==1 ? .05 : 0.))/120.;
        ep += dep;
        const double temp = model.findNode(1)->temp();
        const double dT = temp-prevT;
        const double mid = 273.15+.5*(prevT+temp);
        const double rev = -mid*.001*vol*200.*(de-.003*dT);
        require(std::abs(4.*dT-rev-prevQ)<2.e-9,"reversible and plastic heat balance");
        prevQ = .6*.05*dep*vol;
        prevT = temp;
        for (const auto* el : model.elements()) {
            const auto* point = el->integrationPoint(0);
            require(std::abs(point->equivalentPlasticStrain().value()-ep)<1.e-12,
                    "repeated plastic history during feedback");
            require(std::abs(el->heatTerms().temp-temp)<1.e-10,"inconsistent uniform temperatures");
        }
        // 单元体积分别为 1 和 1/6，重复装配两次均应得到相同总功率。
        for (int k=0; k<2; ++k) {
            model.assembleHeat();
            double sum = 0.;
            for (const auto& slot : model.heatSlots()) sum += slot.power;
            require(std::abs(sum*.001-prevQ*7./6.)<1.e-12,"repeated heat assembly");
        }
    }
}

// 所有待测数值来自正式 run 入口。
void verify(const std::string& job, int stop = 0) {
    DGFEM::FemModle model;
    require(model.loadFromInp(job+".inp"),"input failed");
    // 中间时刻独立从初态复算，只截短末步，不改变幅值表。
    std::string name = job;
    if (stop) {
        auto* last = model.steps().back();
        const double dt = last->heat().fixedDt>0. ? last->heat().fixedDt : last->maxTimeIncrement();
        require(dt>0. && stop*dt<last->timePeriod(),"invalid intermediate time");
        last->setTimePeriod(stop*dt);
        name += "."+std::to_string(stop);
    }
    model.run();
    std::ofstream out(name+".result");
    require(out.good(),"cannot write result");
    out << std::setprecision(17);
    out << "TIME 0 " << model.timeControl().currentTime() << " " << model.timeControl().analysisTime() << "\n";
    const bool fixed = !stop && (job=="locked" || job=="auto" || job=="hold" || job=="limit");
    const int step = model.timeControl().stepCount();
    const bool heated = job=="longheat" || job=="secant";
    const bool cooling = job=="diffuse" || job=="uncapped";
    double energy = 0.; // 第一组绝热单元比热恒定，可直接对节点热容量求和。
    if (!stop && (job=="double" || job=="hold" || job=="total" || job=="carry" || job=="reset" || job=="change"))
        require(std::abs(model.timeControl().analysisTime()-.01)<1.e-14,"step time reset");
    if (job=="tail" || job=="partial") {
        const bool full = job=="tail";
        require(step==(full ? 10000 : 10001),"incorrect final increment count");
        require(std::abs(model.timeControl().usedDt()-(full ? .0001 : .000075))<1.e-14,"incorrect tail size");
    }
    else if (job=="uncapped") require(step>1 && model.timeControl().currentTime()==10.,"automatic time control");
    else if (stop) require(step==stop,"incorrect intermediate increment");
    else if (heated || cooling) require(step==1000,"long run increment count");
    else if (job=="dilate") require(step==1,"dilatation step");
    else if (job!="auto") require(step==5,"wrong increment count");
    const bool tail = job=="fixedtail" || job=="shortend" || job=="longend";
    if (tail) {
        const double dt = job=="fixedtail" ? .0009 : (job=="shortend" ? .00075 : .00051);
        require(std::abs(model.timeControl().usedDt()-dt)<1.e-14,"wrong last increment");
    }
    for (const auto& slot : model.heatSlots()) {
        const auto* nd = model.findNode(slot.nodeId);
        const int id = nd->externalId();
        if (tail) {
            // 匀速拉伸时 BF 最后两个增量分别使用第一、第二个增量末的体积。
            const double t = job=="fixedtail" ? .0009 : .001;
            const double heat = model.timeControl().currentTime() +
                                t*(model.timeControl().prevDt()+2.*model.timeControl().usedDt());
            require(std::abs(nd->temp()-(20.+100.*heat))<1.e-10,"incorrect moving BF energy");
        }
        // 首三次按步初体积，随后取第 1、2 次末体积。第二步首体积为 1.005 V0。
        if (job=="bfmove" || job=="bfnext") {
            const bool next = job=="bfnext";
            double expect = next ? 20.5003 : 20.;
            for (int j=0; j<step; ++j)
                expect += (next ? .2 : .1)*((next ? 1.005 : 1.)+.001*std::max(0,j-2));
            require(std::abs(nd->temp()-expect)<1.e-10,"moving volume BF history");
        }
        if (heated || job=="tail" || job=="partial")
            require(std::abs(nd->temp()-(20.+20.*model.timeControl().currentTime()))<1.e-9,"long heating balance");
        if (cooling && id<=16) energy += slot.capacity*nd->temp();
        out << "NT11 " << id << " " << nd->temp() << "\nRFL11 " << id << " " << slot.reaction;
        out << "\nU " << id;
        for (int j=0;j<3;++j) out << " " << nd->dof(j);
        out << "\n";
        // 全约束、无机械外载且加速度为零，反力等于节点内力。
        if (job=="locked") {
            out << "RF " << id;
            for (int j=0; j<3; ++j) out << " " << nd->dofIntForce(j);
            out << "\n";
        }
        if (stop==1 && job=="double")
            require(std::abs(slot.reaction)<1.e-10,"spurious reaction at step transition");
        if (stop==1 && job=="jump" && id==10)
            require(std::abs(nd->temp()-20.08)<1.e-10,"delayed heat conduction");
        if (stop) continue;
        if (fixed) require(std::abs(nd->temp()-40.)<1.e-8,"temperature BC failed");
        if (job=="double") require(std::abs(nd->temp()-1.)<1.e-10,"step amplitude persisted");
        if (job=="total") require(std::abs(nd->temp()-30.)<1.e-10,"total time amplitude failed");
        if (job=="carry") require(std::abs(nd->temp()-21.)<1.e-10,"lost distributed heat");
        if (job=="reset") require(std::abs(nd->temp()-20.5)<1.e-10,"heat reset failed");
        if (job=="change") require(std::abs(nd->temp()-(id<=8 ? 20.75 : 21.))<1.e-10,"heat override failed");
        if (job=="adiabat") require(nd->temp()<20.,"missing thermoelastic cooling");
        if (job=="hot") require(std::abs(nd->temp()-hotRef())<1.e-8,"thermoelastic energy balance");
        if (job=="weak") require(nd->temp()>20.+4.9e-10,"lost small temperature increments");
    }
    // 三个等体积砖单元，截面均温依次为 80、40、20、20，端部权重减半。
    if (cooling) require(std::abs(energy-440.)<1.e-9,"adiabatic heat imbalance");
    for (const auto* el : model.elements()) {
        const auto heat = el->heatTerms();
        out << "TEMP " << el->getId() << " " << heat.temp << "\nHFL " << el->getId();
        for (double q : heat.flux) out << " " << q;
        out << "\n";
        const auto s = el->globalStress(0).value();
        out << "S " << el->getId() << " " << s[0][0] << " " << s[1][1]
            << " " << s[2][2] << " " << s[0][1] << " " << s[0][2] << " " << s[1][2] << "\n";
        if (job=="dilate") require(std::abs(s[0][0])<1.e-10,"stress-free expansion");
        if (fixed) require(std::abs(s[0][0]+3.2)<1.e-10,"constrained thermal stress");
    }
}
}

int main() {
    try {
        verifyJohnsonCookMaterial();
        verifySpin();
        verifyExchange();
        for (const char* job : {"locked","unlocked","pull","exchange","auto","double","mixed","dilate","adiabat","hot",
                                "weak","limit","carry","reset","change","hold","total","jump",
                                "fixedtail","shortend","longend",
                                "longheat","secant","diffuse","uncapped","tail","partial","bfmove","bfnext",
                                "isolated","shared","source","motion","free","second"})
            verify(job);
        for (const char* job : {"bfmove","bfnext","isolated","shared","source","locked","unlocked","pull","exchange","jump",
                                "mixed","double","carry","reset","change","hold","total"})
            for (int i=1; i<5; ++i) verify(job,i);
        for (const char* job : {"longheat","secant","diffuse"})
            for (int i=50; i<1000; i+=50) verify(job,i);
        bool refused = false;
        try { verify("unstable"); }
        catch (const std::runtime_error& e) {
            refused = std::string(e.what()).find("stability limit")!=std::string::npos;
        }
        require(refused,"unsafe time increment");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
