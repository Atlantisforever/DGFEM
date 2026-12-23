#include "EngineModle/FEMModel/FemModle.h"
#include "Core/Element.h"
#include "Core/TimeControl.h"
#include "Core/Step.h"
#include "EngineModle/FEMModel/Boundary/BoundaryCondition.h"
#include "EngineModle/FEMModel/Materials/MaterialType/ElasticMaterial.h"
#include <unordered_set>
#include <unordered_map>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <stdexcept>

namespace {
using namespace DGFEM;

void check(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}

// 两种构形的刚体转动、有限伸长和热稳定步长缩放。
void geometry(FemModle& model) {
    ElasticMaterial mat("table",100.,.25);
    HeatProps props;
    props.cond = {{1.,0.},{3.,20.},{4.,100.}};
    props.rho = {{2.,0.},{4.,20.}};
    props.elastic = {{100.,0.,.2},{80.,20.,.3}};
    props.alpha = {{-1.,0.},{1.,20.}};
    mat.setHeat(props);
    check(mat.conductAt(-1.)==1. && mat.conductAt(60.)==3.5 && mat.conductAt(200.)==4.,
          "table endpoints or interpolation");
    check(mat.densityAt(10.)==3. && mat.expandAt(10.)==0. && mat.elasticAt(10.)[0]==90.
          && mat.elasticAt(10.)[1]==.25,"temperature dependent data");
    bool rejected = false;
    props.cond[1].temp = 0.;
    try { mat.setHeat(props); } catch (const std::invalid_argument&) { rejected = true; }
    check(rejected,"duplicate table temperatures");

    double dt, cap, q;
    for (const Element* el : model.elements()) {
        if (el->getId()!=3 && el->getId()!=4) continue;
        const auto base = el->heatTerms();
        dt = base.dt;
        cap = base.capacity[0];
        q = base.flux[0];
        check(std::abs(q+160.)<1.e-10,"linear flux");
        for (Node* nd : el->nodes()) {
            nd->setDof(0,4.-nd->x()-nd->y());
            nd->setDof(1,nd->x()-nd->y());
        }
        const auto rot = el->heatTerms();
        check(std::abs(rot.flux[1]-q)<1.e-10 && std::abs(rot.flux[0])<1.e-10,"rotated flux");
        for (Node* nd : el->nodes()) {
            nd->setDof(0,nd->x());
            nd->setDof(1,nd->y());
            nd->setDof(2,nd->z());
        }
        const auto wide = el->heatTerms();
        check(std::abs(wide.flux[0]-.5*q)<1.e-10 && wide.capacity[0]==cap,"stretch");
        // 物质量不变，三维均匀膨胀两倍后 K 加倍，故热步长减半。
        check(std::abs(wide.dt-.5*dt)<1.e-12,"stretch stability");
        for (Node* nd : el->nodes())
            for (int j=0; j<3; ++j) nd->setDof(j,0.);
    }
}

void cosine(FemModle& model) {
    const double pi = std::acos(-1.);
    const double dt = model.steps().at(0)->heat().fixedDt;
    double err, heat;
    err = 0.;
    for (int i=0; i<=512; ++i) {
        check(model.assembleHeat()>=dt,"unstable diffusion");
        heat = 0.;
        for (const auto& slot : model.heatSlots()) {
            Node* nd = model.findNode(slot.nodeId);
            double exact;
            exact = 40.+20.*std::cos(pi*nd->x())*std::exp(-pi*pi*i*dt);
            err = std::max(err,std::abs(nd->temp()-exact));
            heat += slot.capacity*nd->temp();
            if (i<512) nd->setDof(Node::kDofTemperature,nd->temp()+dt*slot.power/slot.capacity);
        }
        check(std::abs(heat-160.)<1.e-9,"insulated energy drift");
    }
    std::cout << "Cosine max absolute error " << err << "\n";
    check(err<2.e-5,"analytical temperature mismatch");
}

// 预设匀速拉伸，反力在零加速度的约束节点上等于内力。
void motion(FemModle& model, std::ostream& out, bool freeEnd) {
    TimeControl clock;
    const Step& step = *model.steps().at(0);
    double dt, v;
    dt = step.heat().fixedDt;
    if (!model.hasHeatStep()) {
        model.buildDofManager();
        dt = .001;
    }
    std::unordered_map<int,double> fixedX;
    for (const auto& bc : step.boundaryConditions()) {
        if (bc->firstDof()!=1) continue;
        for (const Node* nd : model.resolveNodeTarget(bc->target(),&step))
            fixedX[nd->getId()] = bc->isVelocity() ? bc->value() : 0.;
    }
    check(freeEnd==(fixedX.size()<model.nodes().size()),"unexpected axial constraint count");
    clock.beginStep(5*dt,0.);
    clock.setDt(dt);
    out << std::setprecision(17);
    for (Element* el : model.elements()) {
        el->ComputeMass();
        check(el->getTimeInc(step,clock)>dt,"unstable mechanical test");
    }
    for (int i=0; i<=5; ++i) {
        if (i) clock.updateTime();
        for (Node* nd : model.nodes()) {
            v = nd->dofVel(0);
            if (fixedX.count(nd->getId())) v = fixedX.at(nd->getId());
            else if (i>0)
                v = nd->dofVelHalf(0)-dt*nd->dofIntForce(0)/nd->dofMass(0);
            nd->clearForce();
            nd->setDofVelHalf(0,v);
            nd->setDofVel(0,v);
            nd->setDof(0,nd->dof(0)+(i ? dt*v : 0.));
            check(nd->dofMass(0)>0. && nd->dofMass(10)==0.,"invalid mass layout");
        }
        if (model.hasHeatStep()) model.assembleHeat();
        for (const Element* el : model.elements()) {
            el->getIntForce(step,&clock);
            const auto s = el->globalStress(0).value();
            out << i << " S " << el->getId() << " " << s[0][0] << " " << s[1][1]
                << " " << s[2][2] << " " << s[0][1] << " " << s[0][2] << " " << s[1][2] << "\n";
            if (!el->hasHeat()) continue;
            const auto terms = el->heatTerms();
            out << i << " TEMP " << el->getId() << " " << terms.temp << "\n";
            out << i << " HFL " << el->getId();
            for (double q : terms.flux) out << " " << q;
            out << "\n";
        }
        for (const Node* nd : model.nodes()) {
            out << i << " NT11 " << nd->externalId() << " " << nd->temp() << "\n";
            out << i << " RF " << nd->externalId();
            for (int j=0; j<3; ++j) {
                bool freeX = j==0 && !fixedX.count(nd->getId());
                out << " " << (freeX ? 0. : nd->dofIntForce(j)+nd->dofDampForce(j));
            }
            out << "\n" << i << " U " << nd->externalId();
            for (int j=0; j<3; ++j) out << " " << nd->dof(j);
            out << "\n";
        }
    }
}

// 固定位移、绝热边界。只在测试中推进，不启动生产求解器。
void runHeat(FemModle& model, std::ostream& out, int count) {
    double dt, limit, net, cap;
    HeatTerms terms;
    const Step* step = model.steps().at(0);
    std::unordered_set<int> fixed;
    for (const auto& bc : step->boundaryConditions()) {
        if (bc->firstDof()!=11) continue;
        for (const auto* nd : model.resolveNodeTarget(bc->target(),step)) {
            check(nd->temp()==bc->value(),"test requires constant prescribed temperature");
            fixed.insert(nd->getId());
        }
    }
    dt = step->heat().fixedDt;
    out << std::setprecision(17);
    for (int i=0; i<=count; ++i) {
        limit = model.assembleHeat(step);
        check(dt>0. && dt<=limit,"invalid test time increment");
        net = cap = 0.;
        for (const auto& slot : model.heatSlots()) {
            const Node* nd = model.findNode(slot.nodeId);
            out << i << " NT11 " << nd->externalId() << " " << nd->temp() << "\n";
            out << i << " RFL11 " << nd->externalId() << " " << (fixed.count(slot.nodeId) ? -slot.power : 0.) << "\n";
            net += slot.power;
            cap += slot.capacity;
        }
        if (step->heat().sources.empty()) check(std::abs(net)<1.e-10*cap,"nonzero insulated power");
        for (const Element* el : model.elements()) {
            if (!el->meshActive() || !el->hasHeat()) continue;
            terms = el->heatTerms();
            out << i << " HFL " << el->getId();
            for (double q : terms.flux) out << " " << q;
            out << "\n" << i << " TEMP " << el->getId() << " " << terms.temp << "\n";
        }
        if (i==count) break;
        for (const auto& slot : model.heatSlots()) {
            Node* nd = model.findNode(slot.nodeId);
            if (fixed.count(slot.nodeId)) continue;
            nd->setDof(Node::kDofTemperature,nd->temp()+dt*slot.power/slot.capacity);
        }
    }
}
}

int main(int argc, char** argv) {
    try {
        if (argc<3) return 2;
        DGFEM::FemModle model;
        check(model.loadFromInp(argv[1]),"load failed");
        std::ofstream out(argv[2]);
        check(out.good(),"cannot create test output");
        const std::string mode = argc>3 ? argv[3] : "heat";
        if (mode=="cosine") cosine(model);
        else if (mode=="heat") {
            if (std::string(argv[1]).find("isolated.inp")!=std::string::npos) geometry(model);
            runHeat(model,out,5);
        } else motion(model,out,mode=="free");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
