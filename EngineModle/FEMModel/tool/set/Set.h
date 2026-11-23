#pragma once

#include <cstddef>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace DGFEM {

class FemModle;
class Part;
class Assembly;
class Instance;
class Step;

// 集合基类：Abaqus *NSET / *ELSET 的公共部分
//   名称 + id 列表 + 去重加入 / 查询 / 遍历
// 派生类（NodeSet / ElementSet）只标明集合类别，不重复存储与操作。
class Set {
public:
    enum class Scope { Model, Part, Assembly, Instance, Step };
    enum class MeshScope {
        Owner,    // 按集合所属对象/作用域解析成员所属网格（Part、Instance、Step 等）。
        Model,    // 明确解析到模型级几何网格 modelGeometryPart_。
        Assembly  // 明确解析到 Assembly 直属几何网格 geometryPart()。
    };
    struct Member {
        // 类间联络。成员按网格作用域解析原始 INP 标签。
        int id;                            // 原始 INP 节点号或单元号
        const Instance* instance = nullptr; // 非拥有引用，限定在该实例的计算 Part 中查询
        MeshScope meshScope = MeshScope::Owner; // 无实例限定时，选择集合所属、模型级或 Assembly 直属网格

        bool operator==(const Member& other) const {
            return id == other.id && instance == other.instance && meshScope == other.meshScope;
        }
    };
    Set() = default;
    explicit Set(std::string name) : name_(std::move(name)) {}
    virtual ~Set() = default;

    const std::string& name() const { return name_; }
    void setName(std::string name) { name_ = std::move(name); }

    void add(int id, const Instance* instance = nullptr);
    void add(Member member);
    bool contains(int id) const;
    bool contains(int id, const Instance* instance) const;
    bool contains(const Member& member) const { return memberIndex_.count(member) != 0; }
    // ids() 仅返回去重的原始 INP 标签，装配查找使用 members()。
    const std::vector<int>& ids() const { return ids_; }
    const std::vector<Member>& members() const { return members_; }
    std::size_t size() const { return members_.size(); }
    bool empty() const { return members_.empty(); }
    void addUnresolvedReference(const std::string& reference) { unresolvedReferences_.push_back(reference); }
    const std::vector<std::string>& unresolvedReferences() const { return unresolvedReferences_; }
    void requireResolved() const;

    // 集合类别标识：NSET / ELSET
    virtual const char* kind() const { return "SET"; }

    // 非拥有归属指针，标记集合声明所在的块。
    const void* owner() const { return owner_; }
    Scope scope() const { return scope_; }
    const std::string& ownerName() const { return ownerName_; }
    void setOwner(const void* owner, Scope scope, std::string name = {}) {
        owner_ = owner; scope_ = scope; ownerName_ = std::move(name);
    }

private:
    struct MemberHash {
        std::size_t operator()(const Member& member) const;
    };

    std::string name_;
    std::vector<int> ids_;
    std::unordered_set<int> idIndex_;
    std::vector<Member> members_;
    std::unordered_set<Member, MemberHash> memberIndex_;
    std::vector<std::string> unresolvedReferences_;
    // 类间联络。由 SetCollection 登记作用域，FemModle 按 scope_ 解释 owner_。
    const void* owner_ = nullptr; // 非拥有引用，指向 FemModle、Part、Assembly、Instance 或 Step
    Scope scope_ = Scope::Model; // 指明 owner_ 的实际类型，决定默认的成员解析作用域
    std::string ownerName_;      // 声明作用域名称，供诊断定位
};

} // namespace DGFEM


