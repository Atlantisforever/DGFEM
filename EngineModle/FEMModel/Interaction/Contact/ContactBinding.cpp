#include "ContactManager.h"
#include "../../FemModle.h"
#include "Reader/Abaqus_Reader.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace DGFEM {
namespace {

ContactLaw pairLaw(const InteractionObject& pair, double& weight,
                   const std::vector<std::unique_ptr<InteractionObject>>& items) {
    const auto method = Abaqus_Reader::toUpper(pair.option("MECHANICAL CONSTRAINT"));
    if (method!="PENALTY" || pair.hasOption("SMALL SLIDING"))
        throw std::runtime_error("expected finite sliding *CONTACT PAIR, MECHANICAL CONSTRAINT=PENALTY");
    for (const auto& opt : pair.options()) {
        const auto& key = opt.first;
        if (key!="INTERACTION" && key!="WEIGHT" && key!="MECHANICAL CONSTRAINT" &&
            key!="OP" && key!="CPSET" && key!="TYPE" && key!="DGFEM STEP START" &&
            key!="DGFEM TRANSFER" && key!="DGFEM FORMULATION")
            throw std::runtime_error("unsupported *CONTACT PAIR option "+key);
    }
    weight = .5; // 两个单元面默认平衡主从。WEIGHT 指第一面作为主面的权重。
    if (pair.hasOption("WEIGHT")) {
        const auto text = pair.option("WEIGHT");
        std::size_t used = 0;
        try {
            weight = std::stod(text,&used);
        } catch (const std::exception&) {
            throw std::runtime_error("invalid contact WEIGHT");
        }
        if (used!=text.size() || !std::isfinite(weight) || weight<0. || weight>1.)
            throw std::runtime_error("contact WEIGHT must be in [0,1]");
    }

    ContactLaw law;
    const auto property = Abaqus_Reader::labelKey(pair.option("INTERACTION"));
    bool match = false;
    if (property.empty()) return law;
    bool found = false;
    for (const auto& object : items) {
        if (object->keyword() == "SURFACE INTERACTION") {
            match = Abaqus_Reader::labelKey(object->name()) == property;
            if (match && found) throw std::runtime_error("duplicate contact property " + property);
            if (match && (!object->data().empty() || object->options().size()!=1))
                throw std::runtime_error("expected *SURFACE INTERACTION with NAME only");
            found = found || match;
        } else if (match && object->keyword() == "COHESIVE BEHAVIOR") {
            throw std::runtime_error("unsupported contact property: " + object->keyword());
        } else if (match) {
            object->configureContact(law);
        }
    }
    if (!found) throw std::runtime_error("missing *SURFACE INTERACTION " + property);
    return law;
}

} // namespace

// Compile persistent contact-pair/surface definitions into runtime active-face domains.
void FemModle::bindContact(const Step& step) {
    // 跨步延续 OP=ADD 已绑定的域，保存各接触对独立的黏着历史。
    // 拓扑发生变化时仍按当前活动面重新建立无摩擦域。
    const bool reuse = contact_.active() && adaptCfg_.empty();
    if (!reuse) contact_.clear();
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
        double weight;
        const auto law = pairLaw(*pair,weight,interactions_);
        // 显式点面接触对采用预测起步、投影传力。点约束与面覆盖状态分开。
        const bool discrete = pair->hasOption("DGFEM FORMULATION");
        if (discrete && Abaqus_Reader::toUpper(pair->option("DGFEM FORMULATION"))!="EXPLICIT PAIR")
            throw std::runtime_error("DGFEM FORMULATION requires EXPLICIT PAIR");
        if (discrete && (!step.heat().explicitTD || pair->hasOption("DGFEM STEP START") ||
                         pair->hasOption("DGFEM TRANSFER")))
            throw std::runtime_error("EXPLICIT PAIR requires coupled explicit contact without individual overrides");
        const auto mode = pair->hasOption("DGFEM STEP START")
            ? Abaqus_Reader::toUpper(pair->option("DGFEM STEP START"))
            : (discrete && law.hasFriction() ? "PREDICT" : "CARRY");
        if (mode!="CARRY" && mode!="PREDICT")
            throw std::runtime_error("DGFEM STEP START requires CARRY or PREDICT");
        if (mode=="PREDICT" && (!step.heat().explicitTD || !law.hasFriction()))
            throw std::runtime_error("PREDICT requires coupled explicit frictional contact");
        // DGFEM 显式接触离散选项。旧文件省略 TYPE 时仍使用点面算法。
        const auto type = pair->hasOption("TYPE")
            ? Abaqus_Reader::toUpper(pair->option("TYPE")) : "NODE TO SURFACE";
        const auto transfer = pair->hasOption("DGFEM TRANSFER")
            ? Abaqus_Reader::toUpper(pair->option("DGFEM TRANSFER")) : (discrete ? "PROJECTED" : "BALANCED");
        if (transfer!="BALANCED" && transfer!="PROJECTED")
            throw std::runtime_error("DGFEM TRANSFER requires BALANCED or PROJECTED");
        if (transfer=="PROJECTED" && type!="NODE TO SURFACE")
            throw std::runtime_error("PROJECTED transfer requires node-to-surface contact");
        if (law.hasFriction() && !adaptCfg_.empty())
            throw std::runtime_error("friction history transfer across AMR is unavailable");
        for (const auto& row : pair->data()) {
            const auto names = Abaqus_Reader::splitComma(row);
            if (names.size() != 2 || names[0].empty() || names[1].empty())
                throw std::runtime_error("contact requires two named surfaces");

            auto first = Abaqus_Reader::labelKey(names[0]);
            auto last = Abaqus_Reader::labelKey(names[1]);
            if (first > last) std::swap(first, last);
            if (!seen.emplace(first, last).second)
                throw std::runtime_error("duplicate contact pair " + row);

            if (reuse && pair->stepIndex()<index) continue;
            const Step& start = *steps_.at(pair->stepIndex());
            const auto firstSide = loadFaces(names[0],&start);
            const auto lastSide = loadFaces(names[1],&start);
            for (int pass=0; pass<2; ++pass) {
                const double scale = pass==0 ? 1.-weight : weight;
                if (scale==0.) continue;
                auto& domain = contact_.create(type);
                for (const auto& face : firstSide)
                    domain.add(*face.elem,face.face,pass==0 ? ContactDomain::Role::Slave : ContactDomain::Role::Main);
                for (const auto& face : lastSide)
                    domain.add(*face.elem,face.face,pass==0 ? ContactDomain::Role::Main : ContactDomain::Role::Slave);
                domain.prepare(pair->option("CPSET"),law,scale,step.heat().explicitTD,
                               pass==1,mode=="PREDICT",transfer=="PROJECTED",seen.size());
                if (step.heat().explicitTD && !discrete) domain.registerCoverage();
            }
        }
    }
}

} // namespace DGFEM
