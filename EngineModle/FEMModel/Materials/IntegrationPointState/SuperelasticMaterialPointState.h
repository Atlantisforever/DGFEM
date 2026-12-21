#pragma once

#include "Core/MaterialPointState.h"

#include <array>
#include <stdexcept>

namespace DGFEM {

// Integration-point state paired with SuperelasticMaterial.
// The history slot is allocated and zeroed by MaterialPointState::setHistorySize().
class SuperelasticMaterialPointState final : public MaterialPointState {
public:
    static constexpr int kHistoryIndexMartensiteFraction = 0;
    SuperelasticMaterialPointState();

    const char* stateKind() const override { return "SuperelasticMaterialPointState"; }
    double martensiteFraction() const {
        return historySize() > kHistoryIndexMartensiteFraction
            ? history()[kHistoryIndexMartensiteFraction] : 0.0;
    }
    void setMartensiteFraction(double fraction) {
        if (historySize() <= kHistoryIndexMartensiteFraction)
            throw std::invalid_argument("superelastic point state has no martensite-fraction history");
        history()[kHistoryIndexMartensiteFraction] = fraction;
    }
};

} // namespace DGFEM
