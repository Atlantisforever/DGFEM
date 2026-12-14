#pragma once

#include "ElementDofEntry.h"

#include <cstddef>
#include <initializer_list>
#include <vector>

namespace DGFEM {

// 单元局部自由度清单，按单元局部向量的下标顺序存放。
struct ElementDofLayout {
    std::vector<ElementDofEntry> entries;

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
