#include "Step.h"

namespace DGFEM {

std::string Step::typeName() const {
    switch (type_) {
        case Type::Static:          return "STATIC";
        case Type::ExplicitDynamic: return "DYNAMIC, EXPLICIT";
        default:                    return "UNKNOWN";
    }
}

void Step::addNodeOutputVars(std::vector<std::string> vars) {
    for (auto& v : vars) nodeOutVars_.push_back(std::move(v));
}

void Step::addElementOutputVars(std::vector<std::string> vars) {
    for (auto& v : vars) elemOutVars_.push_back(std::move(v));
}

} // namespace DGFEM
