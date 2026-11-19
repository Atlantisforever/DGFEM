#include "FixedMassScaling.h"

#include <sstream>

namespace DGFEM {

std::string FixedMassScaling::summary() const {
    std::ostringstream os;
    os << "elset=" << elset_ << ", type=" << type_;
    if (dt_ > 0.0) os << ", dt=" << dt_;
    if (factor_ > 0.0) os << ", factor=" << factor_;
    return os.str();
}

} // namespace DGFEM
