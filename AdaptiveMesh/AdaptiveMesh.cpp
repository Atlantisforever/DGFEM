#include "AdaptiveMesh.h"
#include "../EngineModle/FEMModel/FemModle.h"
#include <algorithm>
namespace DGFEM {
AdaptiveMesh::AdaptiveMesh(MeshAdaptivityOptions options):options_(options){}
void AdaptiveMesh::computeIndicators(const FemModle& model){ indicators_.assign(model.elements().size(),0.0); for(size_t i=0;i<model.elements().size();++i) indicators_[i]=1.0; }
void AdaptiveMesh::refine(FemModle& model){ if(level_>=options_.maxLevels)return; ++level_; (void)model; }
void AdaptiveMesh::coarsen(FemModle& model){ if(level_>0)--level_; (void)model; }
void AdaptiveMesh::adapt(FemModle& model){ computeIndicators(model); if(!indicators_.empty() && *std::max_element(indicators_.begin(),indicators_.end())>=options_.refineThreshold) refine(model); }
const std::vector<double>& AdaptiveMesh::indicators()const{return indicators_;} int AdaptiveMesh::level()const{return level_;}
}
