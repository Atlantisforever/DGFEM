#include "ButterworthFilter.h"

#include <sstream>

namespace DGFEM {

std::string ButterworthFilter::summary() const {
    std::ostringstream os;
    os << "cutoff=" << cutoffFrequency_ << ", order=" << order_;
    return os.str();
}

} // namespace DGFEM
