#pragma once
#include "../InteractionObject.h"
#include "ContactLaw.h"

namespace DGFEM {
// 随所属 *SURFACE INTERACTION 顺序保存，分配比例指向从面。
class GapHeat final : public InteractionObject {
public:
    void configureContact(ContactLaw& law) const override { law.generation(eta_,share_); }
    GapHeat(int step, const std::vector<std::string>& rows, double eta, double share)
        : InteractionObject("GAP HEAT GENERATION","",step,rows), eta_(eta), share_(share) {}
    const char* category() const override { return "CONTACT"; }
    double fraction() const { return eta_; }
    double share() const { return share_; }
    std::string summary() const override {
        return "fraction=" + std::to_string(eta_) + " secondary=" + std::to_string(share_);
    }
private:
    double eta_, share_;
};
} // namespace DGFEM
