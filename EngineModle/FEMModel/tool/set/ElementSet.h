#pragma once

#include "Set.h"

#include <string>
#include <utility>

namespace DGFEM {

// 单元集合：Abaqus *ELSET（继承 Set 的名称/id 列表与操作）
class ElementSet : public Set {
public:
    ElementSet() = default;
    explicit ElementSet(std::string name) : Set(std::move(name)) {}

    // 成员编号沿用 INP 单元号；实例限定成员同时保存 Instance。
    const char* kind() const override { return "ELSET"; }
};

} // namespace DGFEM


