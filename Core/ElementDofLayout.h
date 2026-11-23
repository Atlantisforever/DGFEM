#pragma once

#include <cstddef>
#include <initializer_list>
#include <vector>

namespace DGFEM {

// 项顺序就是单元局部向量的下标顺序；nodeIndex 对应 Element::nodes()。
struct ElementDofLayout {
    struct Entry {
        std::size_t nodeIndex;
        int component;
        // 该项只参与定位，不负责激活节点分量（例如 JOIN 跟随已有转动）。
        bool requiresExistingActivation = false;
    };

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
