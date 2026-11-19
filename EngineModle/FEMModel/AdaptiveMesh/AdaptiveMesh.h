#pragma once
#include <vector>
namespace DGFEM {
class FemModle;
struct MeshAdaptivityOptions { double refineThreshold=0.5; double coarsenThreshold=0.05; int maxLevels=3; };
class AdaptiveMesh { public: explicit AdaptiveMesh(MeshAdaptivityOptions options={}); void computeIndicators(const FemModle& model); void refine(FemModle& model); void coarsen(FemModle& model); void adapt(FemModle& model); const std::vector<double>& indicators() const; int level() const; private: MeshAdaptivityOptions options_; std::vector<double> indicators_; int level_=0; };
}


