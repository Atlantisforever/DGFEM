#pragma once

#include "../../Core/Section.h"

#include <string>
#include <utility>

namespace DGFEM {

// Eulerian material section: *EULERIAN SECTION, ELSET=...
// The material assignment is carried by the subsequent volume-fraction data,
// so the section itself only needs to retain the element-set scope.
class EulerianSection final : public Section {
public:
    std::unique_ptr<Section> clone() const override { return std::make_unique<EulerianSection>(*this); }

    explicit EulerianSection(std::string elsetName)
        : Section("EULERIAN SECTION"), elsetName_(std::move(elsetName)) {}

    std::string kind() const override { return "EULERIAN SECTION"; }
    const std::string& elsetName() const override { return elsetName_; }
    const std::string& materialName() const override { return materialName_; }

private:
    std::string elsetName_;
    std::string materialName_;
};

} // namespace DGFEM
