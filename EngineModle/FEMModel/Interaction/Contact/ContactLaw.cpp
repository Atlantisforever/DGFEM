#include "ContactLaw.h"
#include "../InteractionObject.h"
#include "Reader/Abaqus_Reader.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace DGFEM {
namespace {
double number(std::string text) {
    std::replace(text.begin(),text.end(),'D','E');
    std::replace(text.begin(),text.end(),'d','e');
    std::size_t used = 0;
    double x;
    try {
        x = std::stod(text,&used);
    } catch (const std::exception&) {
        throw std::runtime_error("invalid contact number: "+text);
    }
    if (used!=text.size() || !std::isfinite(x))
        throw std::runtime_error("invalid contact number: "+text);
    return x;
}

std::vector<std::string> columns(const std::string& row) {
    auto data = Abaqus_Reader::splitComma(row);
    while (!data.empty() && data.back().empty()) data.pop_back();
    return data;
}
}

void ContactLaw::normal(const InteractionObject& src) {
    if (normalSet_) throw std::runtime_error("duplicate *SURFACE BEHAVIOR");
    normalSet_ = true;
    for (const auto& opt : src.options())
        if (opt.first!="PRESSURE-OVERCLOSURE")
            throw std::runtime_error("unsupported *SURFACE BEHAVIOR option "+opt.first);
    const auto rule = Abaqus_Reader::toUpper(src.option("PRESSURE-OVERCLOSURE"));
    if ((rule.empty() || rule=="HARD") && src.data().empty()) return;
    if (rule!="LINEAR" || src.data().size()!=1)
        throw std::runtime_error("expected HARD or LINEAR pressure-overclosure");
    const auto data = columns(src.data().front());
    if (data.size()!=1) throw std::runtime_error("expected one LINEAR pressure slope");
    slope_ = number(data.front());
    if (slope_<=0.)
        throw std::runtime_error("LINEAR contact requires one positive pressure slope");
}

void ContactLaw::damping(const InteractionObject& src) {
    if (dampSet_ || src.data().size()!=1 ||
        Abaqus_Reader::toUpper(src.option("DEFINITION"))!="CRITICAL DAMPING FRACTION")
        throw std::runtime_error("expected one *CONTACT DAMPING, DEFINITION=CRITICAL DAMPING FRACTION");
    for (const auto& opt : src.options()) {
        if (opt.first=="TANGENT FRACTION") frac_ = number(opt.second);
        else if (opt.first!="DEFINITION")
            throw std::runtime_error("unsupported *CONTACT DAMPING option "+opt.first);
    }
    const auto data = columns(src.data().front());
    if (data.size()!=1) throw std::runtime_error("expected one critical damping fraction");
    damp_ = number(data.front());
    if (frac_<0. || damp_<0.) throw std::runtime_error("invalid contact damping");
    dampSet_ = true;
}

void ContactLaw::generation(double eta, double share) {
    if (heatSet_ || !std::isfinite(eta) || eta<0. || !(share>=0. && share<=1.))
        throw std::invalid_argument("duplicate or invalid GAP HEAT GENERATION");
    heatSet_ = true;
    eta_ = eta;
    share_ = share;
}

void ContactLaw::friction(const InteractionObject& src) {
    if (hasFriction() || src.data().empty())
        throw std::runtime_error("duplicate or empty *FRICTION");
    for (const auto& opt : src.options()) {
        if (opt.first!="SHEAR TRACTION SLOPE")
            throw std::runtime_error("unsupported *FRICTION option "+opt.first);
        tangent_ = number(opt.second);
        if (tangent_<=0.) throw std::runtime_error("expected positive SHEAR TRACTION SLOPE");
    }
    for (const auto& row : src.data()) {
        // 第二、三列保留给滑移速率和压力。不能把这些列误作温度。
        const auto data = columns(row);
        const bool fixed = data.size()==1 && src.data().size()==1;
        if (!fixed && (data.size()!=4 || !data[1].empty() || !data[2].empty()))
            throw std::runtime_error("expected *FRICTION mu or mu,,,temperature");
        const double mu = number(data[0]);
        const double temp = fixed ? 0. : number(data[3]);
        if (mu<0. || (!table_.empty() && temp<=table_.back().first))
            throw std::runtime_error("expected nonnegative friction and increasing temperatures");
        table_.emplace_back(temp,mu);
    }
}

double ContactLaw::mu(double temp) const {
    if (table_.empty()) return 0.;
    if (!std::isfinite(temp)) throw std::runtime_error("invalid interface temperature");
    for (std::size_t i=0; i<table_.size(); ++i) {
        const auto& b = table_[i];
        if (temp>b.first) continue;
        if (i==0) return b.second;
        const auto& a = table_[i-1];
        return a.second+(b.second-a.second)*(temp-a.first)/(b.first-a.first);
    }
    return table_.back().second;
}
} // namespace DGFEM
