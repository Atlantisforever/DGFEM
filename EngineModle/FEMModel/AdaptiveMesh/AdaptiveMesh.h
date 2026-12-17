#pragma once

#include <array>
#include <map>
#include <iosfwd>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace DGFEM {

class FemModle;
class Part;
class Element;
class Step;

struct AdaptRule {
    std::string method; // 判据名称，使用 INP 关键字的规范拼写
    double value;       // 阈值，单位由判据决定
};

struct AdaptConfig {
    std::string instName;  // Assembly 中的目标实例名
    std::string elset;     // 目标计算 Part 内的单元集合
    std::string stepName;  // 空值表示所有显式分析步
    int freq = 0;          // 每隔多少个已完成增量检查
    int maxLevel = 0;      // 最高细化等级
    std::vector<AdaptRule> refine; // 任一判据达到阈值即可标记细化
    std::vector<AdaptRule> coarsen; // 启用的粗化判据均须通过
    std::optional<double> jacRatio; // 候选网格 Jacobian 比下限
    bool enabled = true; // 装配后根据目标单元是否支持判据确认

    void writeInp(std::ostream& out) const;
};

struct MeshAdaptivityOptions {
    double refineThreshold = 0.5;
    double coarsenThreshold = 0.05;
    int maxLevels = 3;
};

class AdaptiveMesh {
public:
    struct HangNode {
        int nodeId = 0;                // 悬挂节点的全局编号
        std::array<int, 2> masters{}; // 粗边两端的全局节点号，等分中点的平动权重均为 0.5
    };

    explicit AdaptiveMesh(MeshAdaptivityOptions options = {});
    // 对选定实例中已绑定的初始共形壳网格构建共边邻接。
    // 按排序后的全局端点编号匹配共边，双向记录邻居、局部边号及相对方向。
    void buildEdges(Part& part) const;
    // 各时间层分别恢复运动。加速度在给定运动施加后通过约束反力求解。
    void motion(FemModle&, bool half) const;
    // 正常推进采用半步角速度，换网格同刻重算采用已投影的整步角速度。
    void enforce(FemModle&, bool half = true) const;
    const Element* advance(FemModle& model, const Step& step);
    const std::vector<HangNode>& hangingNodes() const noexcept { return hangNodes_; }

private:
    void interfaces(FemModle&, Part&);
    MeshAdaptivityOptions options_;
    std::map<std::pair<int,int>, int> midIds_; // 全局端点对定位历史中点
    std::size_t version_ = 0; // 仅在提交后递增
    std::size_t rejects_ = 0; // 对重复拒绝限频
    const Element* change(FemModle&, const Step&, Part&, std::vector<Element*>&,
                          bool, const AdaptConfig&, const std::set<std::size_t>& allowed,
                          std::size_t standard);
    void split(FemModle&, Element&, int&, int&);
    void switchSet(FemModle&, Element&, bool);
    void refresh(FemModle&, Part&);
    std::vector<HangNode> hangNodes_; // 当前候选网格的悬挂节点记录，拓扑提交前生成
};

} // namespace DGFEM


