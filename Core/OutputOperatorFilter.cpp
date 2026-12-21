#include "OutputOperatorFilter.h"

#include <sstream>

namespace DGFEM {

std::string OutputOperatorFilter::summary() const {
    std::ostringstream os;
    os << "operator=" << operation_;
    if (!invariant_.empty()) os << ", invariant=" << invariant_;
    os << ", limit=" << limit_;
    return os.str();
}

} // namespace DGFEM
