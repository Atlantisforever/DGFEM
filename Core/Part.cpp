#include "Part.h"

#include "Element.h"
#include "../EngineModle/FEMModel/FemModle.h"
#include "Node.h"
#include "Section.h"

#include <algorithm>

namespace DGFEM {

Part::Part(std::string name) : name_(std::move(name)) {}

Part::~Part() = default;



} // namespace DGFEM
