#pragma once

#include "Set.h"

#include <string>
#include <utility>

namespace DGFEM {

// 节点集合：Abaqus *NSET（继承 Set 的名称/id 列表与操作）
class NodeSet : public Set {
public:
    NodeSet() = default;
    explicit NodeSet(std::string name) : Set(std::move(name)) {}

    // 成员保留 INP 节点号，实际装配节点由模型按成员作用域解析。
    const char* kind() const override { return "NSET"; }
};

} // namespace DGFEM


