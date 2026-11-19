#include "BindingObjectsBase.h"
namespace DGFEM { BindingConstraint::BindingConstraint(std::string keyword,std::string name,int step,std::vector<std::string> data):InteractionObject(std::move(keyword),std::move(name),step,std::move(data)){} const char* BindingConstraint::category() const{return "BINDING";} std::string BindingConstraint::summary() const{return "data lines="+std::to_string(data().size());} }

