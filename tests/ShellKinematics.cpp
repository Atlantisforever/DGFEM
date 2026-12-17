#include "Core/MaterialPointKinematics.h"
#include "Core/MaterialPointState.h"
#include "Core/Node.h"
#include "Core/Part.h"
#include "EngineModle/FEMModel/FemModle.h"
#include "Core/Step.h"
#include "Core/TimeControl.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S3.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S3R.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S4R.h"
#include "EngineModle/FEMModel/Materials/MaterialType/ElasticMaterial.h"
#include "EngineModle/FEMModel/Materials/MaterialType/PlasticMaterial.h"
#include "EngineModle/FEMModel/section/ShellSection.h"
#include <iostream>

namespace {
using namespace DGFEM;

void check(double value, double exact, const char* name) {
    if (!std::isfinite(value) || std::abs(value-exact)>1.e-10)
        throw std::runtime_error(name);
}

// 通过真实单元的虚调用检查每一层，S4R 额外强制两个材料子步。
class Probe final : public ElasticMaterial {
public:
    Probe() : ElasticMaterial("MAT",1000.,.3) { setDensity(1.); }
    mutable int calls = 0;
    int shellSubsteps(const MaterialPointKinematics&, const MaterialPointState&) const override {
        return 2;
    }
    std::array<double,3> updateMatPointShell(const MaterialPointKinematics& kin,
                                             MaterialPointState&) const override {
        const double g = kin.stepTime; // 简单剪切，剪切速率为 1
        const double r = std::hypot(2.,g);
        check(kin.green[0],0.,"E11");
        check(kin.green[1],.5*g*g,"E22");
        check(kin.green[2],g,"2E12");
        check(kin.almansi[0],0.,"e11");
        check(kin.almansi[1],-.5*g*g,"e22");
        check(kin.almansi[2],g,"2e12");
        check(kin.biot[0],2./r-1.,"U11-1");
        check(kin.biot[2],2.*g/r,"2U12");
        check(kin.strain[2],4.*std::asinh(g/2.)/r,"2LE12");
        check(kin.strainRate[3],1.,"2D12");
        check(kin.strainIncrement[3],kin.dt,"2D12 dt");
        ++calls;
        return {};
    }
};

// 强制两个材料子步，检查刚体转动不能在中间构形产生虚假应变。
class SpinProbe final : public ElasticMaterial {
public:
    SpinProbe() : ElasticMaterial("MAT",1000.,.3) { setDensity(1.); }
    double angle = 0.; // 绕第二切向的空间转角
    double stretch = 0.; // 沿第一切向的总伸长增量
    mutable int calls = 0;
    int shellSubsteps(const MaterialPointKinematics&, const MaterialPointState&) const override {
        return 2;
    }
    std::array<double,3> updateMatPointShell(const MaterialPointKinematics& kin,
                                             MaterialPointState&) const override {
        double scale, rate; // 子步末伸长比、半步伸长率
        scale = 1.+stretch*kin.stepTime;
        rate = stretch/(scale-.5*kin.dt*stretch);
        check(kin.strain[0],std::log(scale),"SO3 layer stretch");
        check(kin.strainRate[0],rate,"SO3 stretch rate");
        for (int i=1; i<6; ++i) check(kin.strainRate[i],0.,"SO3 spurious strain");
        check(kin.velocityGradient[0][2],angle,"SO3 spin");
        check(kin.velocityGradient[2][0],-angle,"SO3 spin transpose");
        ++calls;
        return {};
    }
};

void checkSpin(double angle, double stretch) {
    SpinProbe mat;
    ShellSection sec("ALL","MAT",.1);
    FemModle model;
    Step step("SPIN",Step::Type::ExplicitDynamic);
    TimeControl clock(1.,1.,0.);
    std::vector<int> ids{1,2,3,4};
    double x, u, w; // 初始横坐标、旋转后的两个位移分量

    mat.angle = angle;
    mat.stretch = stretch;
    sec.setMaterial(&mat);
    step.setNlgeom(true);
    clock.updateTime();
    model.addNode(1,0.,0.);
    model.addNode(2,1.,0.);
    model.addNode(3,1.,1.);
    model.addNode(4,0.,1.);
    auto& elem = model.defaultPart().addElement(std::make_unique<S4R>(1,ids));
    model.finalizeElements();
    model.buildDofManager();
    elem.setSection(&sec);
    elem.initializeIntegrationPoints(mat);
    for (Node* n : model.nodes()) {
        x = n->getId()==2 || n->getId()==3 ? 1. : 0.;
        u = x*((1.+stretch)*std::cos(angle)-1.);
        w = -x*(1.+stretch)*std::sin(angle);
        n->setDisp(0,u);
        n->setDisp(2,w);
        n->setRot(1,angle);
        n->setDofVelHalf(0,u);
        n->setDofVelHalf(2,w);
        n->setAngVelHalf(1,angle);
    }
    elem.getIntForce(step,&clock);
    check(mat.calls,10,"SO3 section substeps");
}

// 单位宽度方壳两侧施加相反的转角。中心线不伸长，归一化指向的导数为 2 tan(bend)。
// 叠加相同绕第二切向的刚体转动，五层局部应力与累积塑性应变应保持不变。
std::array<double,10> bendState(double angle, bool curv = false) {
    PlasticMaterial mat("P",{{150.,0.},{200.,.06}});
    ShellSection sec("ALL","P",.1);
    FemModle model;
    Step step("BEND",Step::Type::ExplicitDynamic);
    TimeControl clock(1.,1.,0.);
    std::vector<int> ids{1,2,3,4};
    std::array<double,10> result{};
    double bend, x, u, w, turn, z; // 半弯角、坐标、位移、节点总转角和截面高度

    bend = .18;
    mat.setElastic(70000.,.33);
    mat.setDensity(1.);
    sec.setMaterial(&mat);
    step.setNlgeom(true);
    clock.updateTime();
    model.addNode(1,0.,0.);
    model.addNode(2,1.,0.);
    model.addNode(3,1.,1.);
    model.addNode(4,0.,1.);
    auto& elem = model.defaultPart().addElement(std::make_unique<S4R>(1,ids));
    if (curv) dynamic_cast<S4R&>(elem).enableCurvature();
    model.finalizeElements();
    model.buildDofManager();
    elem.setSection(&sec);
    elem.initializeIntegrationPoints(mat);
    for (Node* n : model.nodes()) {
        x = n->getId()==2 || n->getId()==3 ? 1. : 0.;
        u = x*(std::cos(angle)-1.);
        w = -x*std::sin(angle);
        turn = angle+(2.*x-1.)*bend;
        n->setDisp(0,u);
        n->setDisp(2,w);
        n->setRot(1,turn);
        n->setDofVelHalf(0,u);
        n->setDofVelHalf(2,w);
        n->setAngVelHalf(1,turn);
    }
    elem.getIntForce(step,&clock);
    const auto& shell = dynamic_cast<const S4R&>(elem);
    for (int i=0; i<5; ++i) {
        const auto* pt = elem.integrationPoint(i);
        z = .05*pt->naturalCoords()[2];
        check(shell.sectionLogStrain(i)[0],curv ? 2.*z*bend : std::log1p(2.*z*std::tan(bend)),"bend layer strain");
        result[i] = pt->stress(0);
        result[5+i] = pt->equivalentPlasticStrain().value();
    }
    if (!(result[0]<0. && result[4]>0. && result[5]>0. && result[9]>0.))
        throw std::runtime_error("bending must yield both faces");
    return result;
}

// 在不同轴的端点转动下检查边剪切虚功。零时长不更新材料，关闭沙漏以隔离剪切项。
void checkEdge(bool full) {
    ElasticMaterial mat("MAT",1000.,.3);
    ShellSection sec("ALL","MAT",.1);
    FemModle model;
    Step step("EDGE",Step::Type::ExplicitDynamic);
    TimeControl clock(1.,.1,0.);
    std::vector<int> ids{1,2,3,4};
    std::array<double,4> work{}; // 前两项为横力，后两项为端点力矩
    double eps, sign, df, dm; // 中心差分扰动及力和力矩的混合导数

    mat.setDensity(1.);
    sec.setMaterial(&mat);
    step.setNlgeom(true);
    model.addNode(1,0.,0.);
    model.addNode(2,1.,0.);
    model.addNode(3,1.,1.);
    model.addNode(4,0.,1.);
    auto shell = std::make_unique<S4R>(1,ids);
    if (full) shell->enableEdgeSO3();
    shell->setHourglassControl(false);
    auto& elem = model.defaultPart().addElement(std::move(shell));
    model.finalizeElements();
    model.buildDofManager();
    elem.setSection(&sec);
    elem.initializeIntegrationPoints(mat);
    eps = 1.e-5;
    model.nodes()[1]->setRot(0,.61);
    model.nodes()[1]->setRot(2,.35);
    for (int i=0; i<4; ++i) {
        for (Node* n : model.nodes()) n->clearForce();
        sign = i%2 ? -1. : 1.;
        model.nodes()[0]->setRot(1,.43+(i<2 ? sign*eps : 0.));
        model.nodes()[1]->setDisp(2,.13+(i<2 ? 0. : sign*eps));
        elem.getIntForce(step,&clock);
        work[i] = i<2 ? model.nodes()[1]->dofIntForce(2) : model.nodes()[0]->dofIntForce(4);
    }
    df = (work[0]-work[1])/(2.*eps);
    dm = (work[2]-work[3])/(2.*eps);
    if (!std::isfinite(df-dm) || std::abs(df)<1.e-4 || std::abs(df-dm)>1.e-8)
        throw std::runtime_error("inconsistent edge shear virtual work");
}

void checkHg() {
    ElasticMaterial elastic("E",70000.,.33);
    PlasticMaterial plastic("P",{{150.,0.},{200.,.06}});
    plastic.setElastic(70000.,.33);
    auto point = plastic.createPointState();
    point->setHistorySize( plastic.historySize() );
    check(plastic.shellHgRatio(*point),1.,"initial stiffness");
    point->history()[0] = .03;
    const Material& mat = plastic;
    const double shear = 70000. / 2.66;
    check(mat.shellHgRatio(*point),175./(175.+3.*shear*.03),"plastic secant");
    check(point->history()[0],.03,"unchanged PEEQ");
    check(elastic.shellHgRatio(*point),1.,"elastic stiffness");
}

// 单位方壳，纯交替位移。G=1，密度=1，因此一个时间单位对应一个松弛时间。
void checkRelax() {
    ElasticMaterial mat("MAT",2.5,.25);
    ShellSection sec("ALL","MAT",.1);
    FemModle model;
    Step step("HOLD",Step::Type::ExplicitDynamic);
    TimeControl clock(1.,.2,0.);
    std::vector<int> ids{1,2,3,4};
    double amp, sign, exact, gain;
    mat.setDensity(1.);
    sec.setMaterial(&mat);
    step.setNlgeom(true);
    model.addNode(1,0.,0.);
    model.addNode(2,1.,0.);
    model.addNode(3,1.,1.);
    model.addNode(4,0.,1.);
    auto shell = std::make_unique<S4R>(1,ids);
    shell->enableRelaxHg();
    auto& elem = model.defaultPart().addElement(std::move(shell));
    model.finalizeElements();
    model.buildDofManager();
    elem.setSection(&sec);
    elem.initializeIntegrationPoints(mat);
    amp = .001;
    gain = -std::expm1(-.2)/.2;
    for (int j=0; j<3; ++j) {
        clock.updateTime();
        for (Node* node : model.nodes()) {
            sign = node->getId()%2 ? 1. : -1.;
            node->clearForce();
            node->setDisp(0,sign*amp);
            node->setDofVelHalf(0,j==0 ? sign*amp/.2 : 0.);
        }
        elem.getIntForce(step,&clock);
        exact = .05*.1*4.*amp*(1.+gain*std::exp(-.2*j));
        for (Node* node : model.nodes()) {
            sign = node->getId()%2 ? 1. : -1.;
            check(node->dofIntForce(0),sign*exact,"relaxation ramp and hold");
        }
    }
}

void run(std::unique_ptr<Element> shell, int count) {
    Probe mat;
    ShellSection sec("ALL","MAT",.1);
    FemModle model;
    Step step("SHEAR",Step::Type::ExplicitDynamic);
    TimeControl clock(1.,.2,0.);
    step.setNlgeom(true);
    clock.updateTime();
    sec.setMaterial(&mat);
    model.addNode(1,0.,0.);
    model.addNode(2,1.,0.);
    if (count==4) model.addNode(3,1.,1.);
    model.addNode(4,0.,1.);
    auto& elem = model.defaultPart().addElement(std::move(shell));
    model.finalizeElements();
    model.buildDofManager();
    elem.setSection(&sec);
    elem.initializeIntegrationPoints(mat);
    for (Node* node : model.nodes()) {
        if (node->getId()<3) continue;
        node->setDisp(0,.2);
        node->setDofVelHalf(0,1.);
    }
    elem.getIntForce(step,&clock);
    check(mat.calls,count==4 ? 10 : 5,"section point count");
    std::cout << elem.type() << " PASS " << mat.calls << '\n';
}
}

int main() {
    try {
        checkHg();
        checkRelax();
        checkEdge(false);
        checkEdge(true);
        checkSpin(1.2,0.);
        checkSpin(1.2,.2);
        checkSpin(-3.14159265,.2);
        checkSpin(1.e-9,0.);
        const auto base = bendState(0.);
        const auto spun = bendState(1.7);
        for (int i=0; i<10; ++i) check(spun[i],base[i],"SO3 plastic bending");
        const auto linear = bendState(0.,true);
        const auto turned = bendState(1.7,true);
        for (int i=0; i<10; ++i) check(turned[i],linear[i],"corotated curvature bending");
        std::cout << "S4R SO3 spin, stretch, plastic bending PASS\n";
        const std::vector<int> tri{1,2,4}, quad{1,2,3,4};
        run(std::make_unique<DGFEM::S3>(1,tri),3);
        run(std::make_unique<DGFEM::S3R>(1,tri),3);
        run(std::make_unique<DGFEM::S4R>(1,quad),4);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
