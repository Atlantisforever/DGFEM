#pragma once

#include <cstddef>
#include <initializer_list>
#include <vector>

namespace DGFEM {

// 单元局部自由度清单。每个 Entry 描述一个“局部节点 + 节点自由度分量”；
// entries 中的顺序就是单元局部向量的下标顺序。
struct ElementDofLayout {
    // 一个 Entry 表示“当前单元的一个局部节点上的一个自由度”。
    // 因此，同一局部节点可以对应多个 Entry，分别表示该节点参与的不同自由度分量。
    struct Entry {
        // 当前单元内的局部节点编号（从 0 开始），对应 Element::nodes() 的下标；
        // 它不是模型级节点编号。同一局部节点的多个自由度项会使用相同的 nodeIndex。
        std::size_t nodeIndex;

        // 节点自由度槽位（从 0 开始），不是 entries 中的位置。
        // 对 Abaqus 常规 DOF N，槽位为 N-1（例如平动 1..3、温度 11）。
        // 电磁场等不遵循该常规编号的变量，需由对应物理场布局另行定义。
        int component;

        // 是否要求该节点分量已被其他布局项激活：
        // false（默认）表示此项会激活节点分量；true 表示此项只参与单元定位，
        // 只有该节点分量已被激活时才保留（例如 JOIN 连接器跟随已有转动自由度）。
        bool requiresExistingActivation = false;
    };

    // 按单元局部自由度向量顺序保存所有 Entry。
    std::vector<Entry> entries;

    static ElementDofLayout uniform(std::size_t nodeCount,
                                    std::initializer_list<int> components) {
        ElementDofLayout layout;
        layout.entries.reserve(nodeCount * components.size());
        for (std::size_t node = 0; node < nodeCount; ++node)
            for (int component : components) layout.entries.push_back({node, component});
        return layout;
    }
};

} // namespace DGFEM
