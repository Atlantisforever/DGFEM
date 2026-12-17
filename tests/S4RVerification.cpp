#include "Core/Instance.h"
#include "EngineModle/FEMModel/Element/Structural/Shell/S4R.h"
#include "EngineModle/FEMModel/FemModle.h"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
std::string instanceName(const DGFEM::Part* part) {
    return part && part->instance() ? part->instance()->name() : "ROOT";
}

void writeResults(const DGFEM::FemModle& model, std::ostream& out) {
    out << std::setprecision(16);
    out << "kind,instance,label,section_point,U1,U2,U3,S11,S22,S12,PEEQ,E1X,E1Y,E1Z,E2X,E2Y,E2Z,J_SURFACE,"
           "IF1,IF2,IF3,IM1,IM2,IM3,LE11,LE22,LE12,step_time,RATE_INT11,RATE_INT22,RATE_INT12\n";
    for (const DGFEM::Node* node : model.nodes()) {
        out << "NODE," << instanceName(node->part()) << ',' << node->externalId() << ",0,";
        out << node->dof(0) << ',' << node->dof(1) << ',' << node->dof(2);
        for (int column = 0; column < 11; ++column) out << ',';
        for (int c = 0; c < DGFEM::Node::kNDof; ++c) out << ',' << node->dofIntForce(c);
        out << ",,,," << model.timeControl().currentTime() << ",,,\n";
    }
    for (const DGFEM::Element* element : model.elements()) {
        const auto* shell = dynamic_cast<const DGFEM::S4R*>(element);
        if (!shell || element->type() != "S4R") continue;
        for (const DGFEM::MaterialPointState* state : element->integrationPoints()) {
            const auto basis = shell->stressBasis(state->localIndex());
            out << "ELEMENT," << instanceName(element->part()) << ',' << element->getId()
                << ',' << state->localIndex() + 1 << ",,,," << state->stress(0)
                << ',' << state->stress(1) << ',' << state->stress(2) << ',';
            if (const auto peeq = state->equivalentPlasticStrain()) out << *peeq;
            for (const auto& axis : basis)
                for (double component : axis) out << ',' << component;
            out << ',' << state->detJ() << ",,,,,,";
            for (double value : shell->sectionLogStrain(state->localIndex())) out << ',' << value;
            out << ',' << model.timeControl().currentTime();
            // 随转系积分的应变历史仅供诊断，不能当成几何对数应变。
            for (int c = 0; c < 3; ++c) out << ',' << state->strain(c);
            out << '\n';
        }
    }
}
}

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: DGFEMS4RVerification <input.inp> <results.csv>");
        DGFEM::FemModle model;
        if (!model.loadFromInp(argv[1])) throw std::runtime_error("cannot load verification input");
        if (model.steps().empty()) throw std::runtime_error("verification input requires an explicit step");
        model.output().enableFrames(false);
        model.run();
        std::ofstream out(argv[2]);
        writeResults(model, out);
        if (!out) throw std::runtime_error("cannot write verification results");
    } catch (const std::exception& error) {
        std::cerr << "S4R verification: " << error.what() << '\n';
        return 1;
    }
}
