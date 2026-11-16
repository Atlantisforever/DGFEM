#pragma once

#include <string>
#include <vector>

namespace DGFEM {

class Part;

// Assembly：Part 实例的总装（对应 Abaqus *ASSEMBLY）
//
// 只登记 Part 指针（Vector<Part*>），不拥有 Part：
// 所有权在 FemModle::partStore_，Assembly 表达的是「本次总装包含哪些 Part 实例」。
// 回程关系由 Part::model() 指向所属有限元模型。
class Assembly {
public:
    Assembly() = default;

    void registerPart(Part* p);
    Part* findPart(const std::string& name) const;

    const std::vector<Part*>& parts() const { return parts_; }
    size_t numParts() const { return parts_.size(); }

private:
    std::vector<Part*> parts_;
};

} // namespace DGFEM
