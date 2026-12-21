#include "RodElement.h"
#include "../../../Core/Material.h"
#include <cmath>
namespace DGFEM { void RodElement::initializeIntegrationPoints(const Material& m){allocateIntegrationPoints(m);} double RodElement::characteristicLength(const double* c) const {if(!c||numNodes()<2)return 0; double d=0; for(int i=0;i<3;i++){double v=c[3+i]-c[i];d+=v*v;} return std::sqrt(d);} }

