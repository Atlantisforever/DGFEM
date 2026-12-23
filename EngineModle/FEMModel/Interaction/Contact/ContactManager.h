#pragma once
#include "ContactLaw.h"
#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace DGFEM {
class Element;
class FemModle;
class Node;
struct ContactMotion;
struct HeatSlot;

// 一个已解析接触对的运行时状态。Surface 是输入定义；ContactDomain 持有
// 当前活动网格上的面片和本接触对的节点结果，不拥有模型节点或单元。
class ContactDomain {
public:
    enum class Role { Slave, Main };
    virtual ~ContactDomain() = default;

    void add(const Element& elem, const std::string& label, Role role);
    void syncMass(const FemModle& model, const std::vector<double>& mass);
    void prepare(const std::string& name, const ContactLaw& law, double weight,
                 bool coupled = false, bool reverse = false, bool predict = false,
                 bool projected = false, std::size_t pairNo = 0);
    bool active() const { return !main_.empty(); }
    const std::string& name() const { return name_; }
    std::size_t pairNo() const { return pairNo_; }
    bool projected() const { return projected_; }
    void registerCoverage();
    double projectedArea(const Node* node, const std::array<double,3>& force) const;
    double shearArea(const Node* node, const std::array<double,3>& shear) const;
    double assemble(double dt, double visc);
    virtual void accept();
    double work() const { return work_; }
    double heatWork() const { return eta_*work_; }
    double heatAdjust() const { return adjust_; }
    void addHeat(std::vector<HeatSlot>& slots, const std::vector<std::size_t>& index, double dt) const;
    double covered(const Element* elem, const std::string& face, const Node* node) const;
    bool contains(const Node* node) const { return points_.count(node)!=0; }
    std::array<double,3> shear(const Node* node, bool stress) const;
    std::array<double,3> force(const Node* node) const;
    double pressure(const Node* node) const;
    double pressure(const Node* node, const std::array<double,3>& force) const;
protected:
    // 默认点面算法、面面积分和罚 Mortar 共用面几何、输出及时间步装配。
    virtual void integrate(double dt, double visc);
    struct Face;
    struct Point {
        Node* node = nullptr;
        // 非拥有关系。prepare 后主面表固定，接触域重建时一起失效。
        std::vector<const Face*> nearFaces; // 主节点相连的实体面片
        const Face* oldFace = nullptr; // 上次接受的闭合面，用当前构形更新其法向
        const Face* newFace = nullptr; // 本次闭合面，试算过程中不覆盖历史
        std::array<double,3> normal{}, force{};
        std::array<double,3> areaVec{}; // 输出所用的增量初节点面积向量
        std::vector<std::array<double,3>> facets; // 各相邻面的节点分摊面积向量，棱边处分别投影
        double outArea = 0.; // 投影格式的增量初分摊面积，默认格式用于输出压力
        std::array<double,3> shear{}; // 当前切向接触力，含本方向权重
        std::array<double,3> spring{}, trial{}; // 已接受与试算的黏着弹性滑移量
        std::array<double,3> oldN{}, newN{}; // 接触法线，跨面片时用于转移弹簧
        double area = 0., radius = 0., stiff = 0., row = 0.;
        double oldV = 0., newV = 0.; // 最近闭合速度，跨步零时刻保留法向阻尼
        double oldDepth = 0., newDepth = 0.; // 已接受和试算的闭合量，跨面时保持连续
        double oldKt = 0., newKt = 0.; // 增量两端的切向弹簧刚度，随接触面积变化
        double rate2 = 0.; // 原生算法使用相邻可变形单元中最大的频率平方
        double softRate = 0.; // 投影罚弹簧按节点相邻可变形面的最低正频率平方
        double physical = 0.; // 未缩放平动质量，只用于估计材料罚刚度
        bool driven = false; // 刚体参考点六分量均已指定，反力仍需装配
        double load = 0.; // 压力积分后的法向力
        double heat = 0.; // 本方向本次试算分配到节点的热量
        double savedQ = 0.; // 上次接受的节点热量，保留到下一次显式热更新
        bool main = false, slave = false;
        bool closed = false; // 点面几何闭合，LINEAR 卸载时不能用反力符号判断
    };
    struct Face {
        const Element* elem = nullptr;
        std::string label;
        std::array<double,4> area{}; // 面内各节点的分摊面积
        mutable std::array<double,4> closed{}; // 接触积分时累计的闭合面积
        bool probe = false; // 点面法从面用节点闭合状态
        std::array<Point*,4> pts;
        std::array<std::array<double,3>,4> pos;
        int side = 1, count = 0;
        bool solid = false;
        double pad = 0.; // 实体穿入搜索范围，不能当成物理厚度
        double initial = 0.; // 刚体横跨平面时的初始向内搜索余量
        double radius = 0., stiff = 0.;
        double slope = 0.; // 面积分 HARD 的单位面积罚斜率，量纲为压力 / 长度
    };
    struct Box {
        std::array<double,3> lo{}, hi{};
    };
    struct Hit {
        const Face* face = nullptr;
        std::array<double,4> shape{};
        std::array<double,3> normal{};
        double dist = 0., depth = 0.;
    };
    std::string name_;
    std::size_t pairNo_ = 0; // 同一接触对正反向共用，跨步延续
    ContactLaw law_;
    double weight_ = 1.; // 本次主从方向所占权重
    double eta_ = 0., share_ = .5;
    std::map<std::pair<const Element*,std::string>,const Face*> faces_; // 对流只查同一实体面
    double work_ = 0., loss_ = 0.; // 已接受的累计耗散、本次试算的摩擦耗散
    double lastDt_ = 0., trialDt_ = 0.; // 上个接受增量与本次试算时长，换步不清空 lastDt_
    static constexpr int kScanFreq = 100; // 有限滑移双表面接触对的全局搜索间隔
    int sinceScan_ = 0; // 本步上次全局搜索之后接受的增量数，试算不计数
    bool predict_ = false; // 可选的跨步切向预测，默认沿用已接受的摩擦历史
    bool projected_ = false; // 点面接触在投影点分配反力，不附加穿透力偶
    double initDepth_ = 0.; // 刚体从面初始横跨可变形平面时的搜索深度下限
    double adjust_ = 0.; // 预测替换待施加热量的累计差值，不计入机械耗散
    std::map<const Node*,Point> points_;
    std::vector<Face> main_, slave_;
    std::vector<Point*> probes_; // 从面共享节点只检测一次
    std::vector<Box> boxes_;
    void update(Face& face);
    static void addArea(Face& face, bool prior);
    static bool edgeHit(const Face& face, const Point& pt, double u, double v, Hit& hit);
    void initialRange();
    void updateRange();
    static double nodeMass(const Node& nd, int comp);
    // x、vel、temp 分别取从节点值或从面材料积分点的插值。
    double normalRate(const Hit& hit, double dt, const std::array<double,3>& x,
                      const std::array<double,3>& vel) const;
    void friction(Point& pt, const Hit& hit, double dt, double kt, double ct,
                  const std::array<double,3>& x, const std::array<double,3>& vel,
                  double temp);
private:
    ContactMotion motion(const Hit& hit, double dt, const std::array<double,3>& x,
                         const std::array<double,3>& vel) const;
    void apply(Point& pt, const Hit& hit, double dt, double visc);
    void project(const Face& face, const Point& pt, Hit& hit, bool follow = false) const;
    static bool interior(const Hit& hit);
    static bool adjacent(const Face& a, const Face& b);
    bool track(const Point& pt, Hit& hit) const;
    void search(std::size_t id, const Point& pt, Hit& hit) const;
};

// ContactManager 只协调多个独立接触对；几何搜索与力装配由各 ContactDomain 完成。
class ContactManager {
public:
    bool active() const { return !domains_.empty(); }
    void clear() { domains_.clear(); }
    void syncMass(const FemModle& model, const std::vector<double>& mass);
    ContactDomain& create(const std::string& type = "NODE TO SURFACE");
    double assemble(double dt, double visc);
    void accept();
    void addHeat(std::vector<HeatSlot>& slots, const std::vector<std::size_t>& index, double dt) const;
    double covered(const Element* elem, const std::string& face, const Node* node) const;
    std::vector<const ContactDomain*> select(const std::string& name) const;
private:
    std::vector<std::unique_ptr<ContactDomain>> domains_;
};
}
