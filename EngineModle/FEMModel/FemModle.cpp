#include "FemModle.h"

#include "../../Boundary/BoundaryCondition.h"
#include "../../Boundary/Load.h"
#include "../../Core/Section.h"
#include "../../Materials/MaterialType/ElasticMaterial.h"
#include "../../Reader/Abaqus_Reader.h"
#include "../../Solvers/Solvers.h"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include <memory>
#include <stdexcept>

namespace DGFEM {

	FemModle::FemModle() = default;

	FemModle::FemModle(std::string filename) : name_(std::move(filename)) {}

} // namespace DGFEM
