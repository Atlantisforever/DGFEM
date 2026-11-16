#pragma once
#include <string>
#include <vector>
#include <memory>

namespace DGFEM {
class Node;
class Part;
class Section;
class Material;
class MaterialPointState;

class Element {
public:
    enum class Category { Solid, Structural, Cohesive, Unknown };
    Element(int id, std::string type, const std::vector<int>& nodeIds);
    Element(int id, std::string type, const int* nodeIds, int numNodes);
    virtual ~Element() = default;
    
protected:
   

    int id_ = 0;

    std::string type_;

    std::vector<int> nodeIds_;

    std::vector<Node*> nodes_;

    std::vector<MaterialPointState*> integrationPoints_;

    Part* part_ = nullptr;

    const Section* section_ = nullptr;
};

std::unique_ptr<Element> createElementByType(const std::string& type, int id,
                                              const std::vector<int>& nodeIds);
}
