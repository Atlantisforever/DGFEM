#include "ChebyshevFilter.h"

#include <sstream>

namespace DGFEM {

std::string ChebyshevFilter::summary() const {
    std::ostringstream os;
    os << "cutoff=" << cutoffFrequency_ << ", ripple=" << ripple_
       << ", order=" << order_;
    return os.str();
}

} // namespace DGFEM
