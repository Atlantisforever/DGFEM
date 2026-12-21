#include "ContactManager.h"
#include "../../FemModle.h"
#include "Reader/Abaqus_Reader.h"

#include <algorithm>
#include <set>
#include <stdexcept>

namespace DGFEM {
namespace {

void validatePair(const InteractionObject* pair,
                  const std::vector<std::unique_ptr<InteractionObject>>& interactions) {
    const auto method = Abaqus_Reader::toUpper(pair->option("MECHANICAL CONSTRAINT"));
    const auto weight = pair->option("WEIGHT");
    std::size_t used = 0;
    if (method != "PENALTY" || weight.empty() || std::stod(weight, &used) != 0. ||
        used != weight.size() || pair->hasOption("SMALL SLIDING")) {
        throw std::runtime_error(
            "expected finite sliding *CONTACT PAIR, MECHANICAL CONSTRAINT=PENALTY, WEIGHT=0");
    }

    const auto property = Abaqus_Reader::labelKey(pair->option("INTERACTION"));
    bool match = false;
    bool found = property.empty();
    for (const auto& object : interactions) {
        if (object->keyword() == "SURFACE INTERACTION") {
            match = Abaqus_Reader::labelKey(object->name()) == property;
            if (match && found) throw std::runtime_error("duplicate contact property " + property);
            found = found || match;
        } else if (match && object->keyword() == "SURFACE BEHAVIOR") {
            const auto rule = Abaqus_Reader::toUpper(object->option("PRESSURE-OVERCLOSURE"));
            if ((!rule.empty() && rule != "HARD") || !object->data().empty()) {
                throw std::runtime_error("only hard normal contact is supported");
            }
        } else if (match && (object->keyword() == "FRICTION" ||
                             object->keyword() == "CONTACT DAMPING" ||
                             object->keyword() == "COHESIVE BEHAVIOR")) {
            throw std::runtime_error("unsupported contact property: " + object->keyword());
        }
    }
    if (!found) throw std::runtime_error("missing *SURFACE INTERACTION " + property);
}

} // namespace

// Compile persistent contact-pair/surface definitions into runtime active-face domains.
void FemModle::bindContact(const Step& step) {
    contact_.clear();
    const auto it = std::find(steps_.begin(), steps_.end(), &step);
    const int index = static_cast<int>(it - steps_.begin());
    std::set<std::pair<std::string, std::string>> seen;
    for (const auto& pair : interactions_) {
        if (pair->stepIndex() > index) continue;
        if (pair->keyword() == "CONTACT")
            throw std::runtime_error("*CONTACT is unsupported, use *CONTACT PAIR");
        if (pair->keyword() != "CONTACT PAIR") continue;
        if (pair->data().empty() || pair->stepIndex() < 0 ||
            (pair->hasOption("OP") && Abaqus_Reader::toUpper(pair->option("OP")) != "ADD")) {
            throw std::runtime_error("expected step *CONTACT PAIR with OP=ADD");
        }
        validatePair(pair.get(), interactions_);
        for (const auto& row : pair->data()) {
            const auto names = Abaqus_Reader::splitComma(row);
            if (names.size() != 2 || names[0].empty() || names[1].empty())
                throw std::runtime_error("contact requires two named surfaces");

            auto first = Abaqus_Reader::labelKey(names[0]);
            auto last = Abaqus_Reader::labelKey(names[1]);
            if (first > last) std::swap(first, last);
            if (!seen.emplace(first, last).second)
                throw std::runtime_error("duplicate contact pair " + row);

            auto& domain = contact_.create();
            const Step& declarationStep = *steps_.at(pair->stepIndex());
            for (int surfaceIndex = 0; surfaceIndex < 2; ++surfaceIndex) {
                const auto role = surfaceIndex == 0 ? ContactDomain::Role::Slave
                                                    : ContactDomain::Role::Main;
                for (const auto& face : loadFaces(names[surfaceIndex], &declarationStep))
                    domain.add(*face.elem, face.face, role);
            }
            domain.prepare(pair->option("CPSET"));
        }
    }
}

} // namespace DGFEM
