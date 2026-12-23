#include "Core/Element.h"
#include "Core/MaterialPointState.h"
#include "EngineModle/FEMModel/FemModle.h"

#include <iostream>
#include <iomanip>
#include <stdexcept>

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::invalid_argument("expected one input deck");
        DGFEM::FemModle model;
        if (!model.loadFromInp(argv[1])) return 2;
        model.run();

        std::cout << std::setprecision(17);
        for (const auto* el : model.elements()) {
            const auto* ip = el->integrationPoint(0);
            const auto field = el->heatTerms();
            const auto pe = ip->plasticStrain().value();
            const int id = el->getId();
            std::cout << "FIELD Mises " << id << " " << ip->vonMises() << "\n";
            std::cout << "FIELD S " << id;
            for (int c=0; c<6; ++c) std::cout << " " << ip->stress(c);
            std::cout << "\nFIELD PE " << id;
            for (double value : pe) std::cout << " " << value;
            std::cout << "\nFIELD PEEQ " << id << " " << ip->equivalentPlasticStrain().value()
                      << "\nFIELD YIELDS " << id << " " << ip->yieldStress().value()
                      << "\nFIELD PENER " << id << " " << ip->plasticEnergy().value()
                      << "\nFIELD TEMP " << id << " " << field.temp
                      << "\nFIELD HFL " << id;
            for (double value : field.flux) std::cout << " " << value;
            std::cout << "\n";
        }
        const auto* element = model.findElement(1);
        const auto* point = element->integrationPoint(0);
        const auto peeq = point->equivalentPlasticStrain();
        if (!peeq) throw std::runtime_error("missing PEEQ history");

        std::cout << "JCRESULT PEEQ=" << *peeq
                  << " WORK=" << point->plasticWorkIncrement()
                  << " S11=" << point->stress(0)
                  << " S22=" << point->stress(1)
                  << " S33=" << point->stress(2)
                  << " T=" << element->heatTerms().temp << '\n';
        for (const auto& slot : model.heatSlots()) {
            const auto* node = model.findNode(slot.nodeId);
            std::cout << "FIELD RFL11 " << node->externalId() << " " << slot.reaction << '\n';
            std::cout << "NODE " << node->externalId()
                      << " U1=" << node->dof(0)
                      << " U2=" << node->dof(1)
                      << " U3=" << node->dof(2)
                      << " NT=" << node->temp() << '\n';
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
