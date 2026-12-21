#pragma once
#include "InteractionObject.h"
#include <map>
#include <memory>
#include <string>
#include <vector>
namespace DGFEM {
class InteractionFactory {
public:
    static std::unique_ptr<InteractionObject> create(
        const std::string& keyword,
        const std::map<std::string,std::string>& options,
        int stepIndex,
        const std::vector<std::string>& data);
};
}
