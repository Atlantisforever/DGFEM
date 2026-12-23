#include "EngineModle/FEMModel/FemModle.h"
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include "Core/Instance.h"
#include "Core/Part.h"

static std::string label(const DGFEM::Node& node) {
    const auto* part = node.part();
    std::string id = std::to_string(node.externalId());
    if (part && part->instance()) id = part->instance()->name()+"."+id;
    return id;
}

int main(int argc, char** argv) {
    try {
        if (argc<2 || argc>3) throw std::invalid_argument("expected input deck [--inspect]");
        DGFEM::FemModle model;
        if (!model.loadFromInp(argv[1])) return 2;
        if (argc==3 && std::string(argv[2])!="--inspect") throw std::invalid_argument("unknown option");
        if (argc==3) model.assembleMass();
        else model.run();
        if (model.bodies().empty()) throw std::runtime_error("expected at least one rigid body");
        std::cout << std::setprecision(17);
        for (const auto& body : model.bodies()) {
            const auto& ref = body->reference();
            for (int k=0; k<6; ++k) {
                if (!ref.rigidRef() || ref.rigid()!=body.get() || ref.solveDof(k)<=0)
                    throw std::runtime_error("invalid reference DOF");
            }
            std::cout << "BODY " << std::quoted(label(ref)) << " " << body->mass();
            for (double v : body->center()) std::cout << " " << v;
            for (const auto& row : body->inertia())
                for (double v : row) std::cout << " " << v;
            for (double v : body->fieldRF()) std::cout << " " << v;
            std::cout << " " << body->kinetic(nullptr) << " " << body->nodes().size();
            for (double v : body->reaction()) std::cout << " " << v;
            std::cout << "\n";
            for (const auto* nd : body->nodes()) {
                if (!nd->meshActive() || nd->solveDof(10)<=0 || nd->rigid()!=body.get())
                    throw std::runtime_error("invalid rigid thermal topology");
                for (int k=0; k<3; ++k) {
                    if (nd->solveDof(k)>0 || nd->globalDof(k)<=0)
                        throw std::runtime_error("dependent rigid DOF mismatch");
                }
            }
            for (const auto* el : body->elements()) {
                if (el->rigid()!=body.get() || !el->integrationPoint(0) ||
                    el->integrationPoint(0)->vonMises()!=0.)
                    throw std::runtime_error("unexpected rigid stress");
            }
        }
        if (argc==3) return 0;
        for (const auto* nd : model.nodes()) {
            std::cout << "NODE " << std::quoted(label(*nd));
            for (double x : nd->currentCoords()) std::cout << " " << x;
            for (double v : nd->velArray()) std::cout << " " << v;
            for (double v : nd->accelArray()) std::cout << " " << v;
            std::cout << " " << nd->temp();
            for (double v : nd->dispArray()) std::cout << " " << v;
            std::cout << "\n";
        }
        std::cout << "KIN " << model.kineticEnergy() << "\n";
    } catch (const std::exception& ex) {
        std::cerr << ex.what() << "\n";
        return 1;
    }
}
