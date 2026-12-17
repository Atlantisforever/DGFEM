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
        Node* node;    // 类间联络。节点由其所属网格或模型持有
        int component; // 节点内部 0-based DOF 槽位；常规 Abaqus DOF 编号 = component + 1
        int globalId;  // 稳定全局编号，换网格后保留
    };

    // 表示方程编号与定位向量已经建立。几何、材料和边界的求解前校验由求解入口负责。
    bool ready() const noexcept { return ready_; }
    std::size_t numDofs() const noexcept { return ready_ ? nodeDofs_.size() : 0; }
    // 按稳定全局编号查当前计算记录，休眠或未编号时返回空。
    const NodeDof* nodeDof(int globalDof) const noexcept;
    // 按本轮连续求解槽查询，数组下标为 slot - 1。
    const NodeDof* activeDof(int slot) const noexcept;
    const ElementDofLayout& layout(const Element& element) const;
    // 按单元局部布局给出稳定全局号，用于跨网格状态查询。
    const std::vector<int>& locationVector(const Element& element) const;
    void summary(const FemModle& model, std::ostream& out) const;

private:
    friend class FemModle;

    struct ElementDofs {
        ElementDofLayout layout;
        std::vector<int> location;
    };

    void build(FemModle& model);
    void invalidate() noexcept { ready_ = false; } // 等拓扑提交后统一刷新活动布局
    void clear() noexcept;

    bool ready_ = false;
    int lastId_ = 0; // 历史已分配的最大自由度编号
    // 类间联络。下标为本轮连续求解槽减一。
    std::vector<NodeDof> nodeDofs_;
    std::unordered_map<int, int> dofSlots_; // 活动全局号到本轮求解槽
    std::unordered_map<const Element*, ElementDofs> elementDofs_; // 按非拥有单元指针查局部布局与定位向量
};

} // namespace DGFEM
