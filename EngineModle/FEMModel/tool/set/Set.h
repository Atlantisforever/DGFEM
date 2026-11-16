#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// 集合基类：Abaqus *NSET / *ELSET 的公共部分
//   名称 + id 列表 + 去重加入 / 查询 / 遍历
// 派生类（NodeSet / ElementSet）只标明集合类别，不重复存储与操作。
class Set {
public:
    Set() = default;
    explicit Set(std::string name) : name_(std::move(name)) {}
    virtual ~Set() = default;

    const std::string& name() const { return name_; }
    void setName(std::string name) { name_ = std::move(name); }

    void add(int id);
    bool contains(int id) const;
    const std::vector<int>& ids() const { return ids_; }
    std::size_t size() const { return ids_.size(); }
    bool empty() const { return ids_.empty(); }

    // 集合类别标识：NSET / ELSET
    virtual const char* kind() const { return "SET"; }

protected:
    std::string name_;
    std::vector<int> ids_;
};

} // namespace DGFEM
