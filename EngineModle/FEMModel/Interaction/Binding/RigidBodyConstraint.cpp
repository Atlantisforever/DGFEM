#include "RigidBodyConstraint.h"
#include "EngineModle/FEMModel/FemModle.h"
#include "Reader/Abaqus_Reader.h"

#include <string>

namespace DGFEM {

RigidBodyConstraint::RigidBodyConstraint(std::string refNode, std::string elset, int step, std::vector<std::string> data)
    : BindingConstraint("RIGID BODY", "", step, std::move(data)), refNode_(std::move(refNode)), elset_(std::move(elset)) {}

std::string RigidBodyConstraint::summary() const { return "ref node=" + refNode_ + ", elset=" + elset_; }

std::unique_ptr<RigidBody> RigidBodyConstraint::makeRigid(FemModle& model) const {
    if (stepIndex()>=0 || !data().empty() || refNode_.empty() || elset_.empty())
        throw std::invalid_argument("expected model-level *RIGID BODY with REF NODE and ELSET");
    for (const auto& opt : options()) {
        if (opt.first=="REF NODE" || opt.first=="ELSET") continue;
        if (opt.first=="ISOTHERMAL" && Abaqus_Reader::toUpper(opt.second)=="NO") continue;
        throw std::invalid_argument("unsupported *RIGID BODY option: "+opt.first);
    }
    const auto refs = model.resolveNodeTarget(refNode_);
    if (refs.size()!=1) throw std::invalid_argument("rigid body requires one reference node");
    const auto elems = model.resolveElementTarget(elset_,nullptr);
    Node* ref = model.findNode(refs.front()->getId());
    if (!ref) throw std::invalid_argument("unregistered rigid reference node");
    return std::make_unique<RigidBody>(*ref,elems);
}

} // namespace DGFEM

