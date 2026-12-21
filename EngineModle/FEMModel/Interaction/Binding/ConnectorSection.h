#pragma once

#include "BindingObjectsBase.h"

namespace DGFEM {

class Part;
class Instance;

class ConnectorSection final : public BindingConstraint {
public:
    ConnectorSection(int step, std::vector<std::string> data);
    ConnectorSection(std::string elset, int step, std::vector<std::string> data);
    const std::string& elsetName() const { return name(); }
    void setScope(const Part* part, const Instance* instance, bool inAssembly) {
        part_ = part;
        instance_ = instance;
        assemblyScoped_ = inAssembly;
    }
    const Part* part() const { return part_; }
    const std::string& sourcePartName() const { return sourcePartName_; }
    void setSourcePartName(std::string name) { sourcePartName_ = std::move(name); }
    const Instance* instance() const { return instance_; }
    bool assemblyScoped() const { return assemblyScoped_; }
    
    std::string summary() const override;

private:
    // 类间联络。DofManager 用这些信息查找连接器所属作用域的 ELSET。
    const Part* part_ = nullptr;       // 非拥有引用，限定实际 Part 内的单元
    std::string sourcePartName_;       // 源 Part 释放后，按名称匹配其各个计算实例
    const Instance* instance_ = nullptr; // 非拥有引用，限定本实例的连接器单元
    bool assemblyScoped_ = false;       // 标记是否使用 Assembly 作用域解析 ELSET
};

} // namespace DGFEM
