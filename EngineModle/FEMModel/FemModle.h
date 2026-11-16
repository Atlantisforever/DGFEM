#pragma once

#include "../../Core/Node.h"
#include "../../Core/Element.h"
#include "../../Core/Set.h"
#include "../../Core/Section.h"
#include "../../Core/Part.h"
#include "../../Core/Assembly.h"
#include "../../Core/Step.h"
#include "../../Core/TimeControl.h"
#include "../../Core/Material.h"
#include "../../Boundary/BoundaryCondition.h"
#include "../../Boundary/Load.h"
#include "../../Output/OutputManager.h"

#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

namespace DGFEM {

// Abaqus 风格有限元模型容器。
// 模型拥有对象，Part 和 Assembly 保存非拥有指针，Step 保存分析步数据。
class FemModle {
public:
    FemModle();
    explicit FemModle(std::string name);

    FemModle(const FemModle&) = delete;
    FemModle& operator=(const FemModle&) = delete;
    ~FemModle() = default;

    

private:
    // 模型对象所有权
    std::string name_;
  
    std::vector<Node*> nodes_;

    std::vector<Part*> parts_;            // 每个元素指向一个 Part（拥有其单元）


    std::map<std::string, std::unique_ptr<Material>> materials_;


    std::vector<Assembly* >assemblys_;
    std::vector<Step*> steps_;

};

} // namespace DGFEM
