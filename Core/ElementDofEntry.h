#pragma once

#include <cstddef>

namespace DGFEM {

// 单元局部节点上的一个自由度。同一节点的不同自由度分别占一项。
struct ElementDofEntry {
    // Element::nodes() 中从 0 开始的局部下标。
    std::size_t nodeIndex;

    // 节点内部从 0 开始的自由度槽位。Abaqus 常规 DOF N 对应 N-1。
    // 电磁场等采用其他编号的变量由各自的物理场布局定义。
    int component;

    // 默认由本条目激活节点分量。设为 true 时，仅保留已被其他布局项
    // 激活的分量，例如 JOIN 连接器跟随已有转动自由度。
    bool requiresExistingActivation = false;
};

} // namespace DGFEM
