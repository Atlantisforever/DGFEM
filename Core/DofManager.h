#pragma once

#include "ElementDofLayout.h"

#include <cstddef>
#include <iosfwd>
#include <unordered_map>
#include <vector>

namespace DGFEM {

class Element;
class FemModle;
class Node;

class DofManager {
public:
    struct NodeDof {
        Node* node;    // 类间联络。由全局方程号反查节点，节点由其所属网格或模型持有
        int component; // 节点内部 0-based DOF 槽位；常规 Abaqus DOF 编号 = component + 1
    };

    // 表示方程编号与定位向量已经建立。几何、材料和边界的求解前校验由求解入口负责。
    bool ready() const noexcept { return ready_; }
    std::size_t numDofs() const noexcept { return nodeDofs_.size(); }
    // Global equation numbers are 1..numDofs(). Dense array indices are number - 1.
    const NodeDof* nodeDof(int globalDof) const noexcept;
    const ElementDofLayout& layout(const Element& element) const;
    const std::vector<int>& locationVector(const Element& element) const;
    void summary(const FemModle& model, std::ostream& out) const;

private:
    friend class FemModle;

    struct ElementDofs {
        ElementDofLayout layout;
        std::vector<int> location;
    };

    void build(FemModle& model);
    void clear() noexcept;

    bool ready_ = false;
    // 类间联络。下标为全局方程号减一，反查 Node 和分量。
    std::vector<NodeDof> nodeDofs_;
    std::unordered_map<const Element*, ElementDofs> elementDofs_; // 按非拥有单元指针查局部布局与定位向量
};

} // namespace DGFEM
