#pragma once
#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace DGFEM {
class Element;
class Node;

// 一个已解析接触对的运行时状态。Surface 是输入定义；ContactDomain 持有
// 当前活动网格上的面片和本接触对的节点结果，不拥有模型节点或单元。
class ContactDomain {
public:
    enum class Role { Slave, Main };

    void add(const Element& elem, const std::string& label, Role role);
    void prepare(const std::string& name);
    bool active() const { return !main_.empty(); }
    const std::string& name() const { return name_; }
    double assemble();
    std::array<double,3> force(const Node* node) const;
    double pressure(const Node* node) const;
private:
    struct Point {
        Node* node = nullptr;
        std::array<double,3> normal{}, force{};
        double area = 0., radius = 0., stiff = 0., row = 0.;
        double load = 0.; // 压力积分后的法向力
        bool main = false, slave = false;
    };
    struct Face {
        std::array<Point*,4> pts;
        std::array<std::array<double,3>,4> pos;
        int side = 1, count = 0;
        bool solid = false;
        double pad = 0.; // 实体穿入搜索范围，不能当成物理厚度
        double radius = 0., stiff = 0.;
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
    std::map<const Node*,Point> points_;
    std::vector<Face> main_, slave_;
    std::vector<Point*> probes_; // 从面共享节点只检测一次
    std::vector<Box> boxes_;
    static void update(Face& face);
    static void project(const Face& face, const Point& pt, Hit& hit);
    void search(std::size_t id, const Point& pt, Hit& hit) const;
};

// ContactManager 只协调多个独立接触对；几何搜索与力装配由各 ContactDomain 完成。
class ContactManager {
public:
    bool active() const { return !domains_.empty(); }
    void clear() { domains_.clear(); }
    ContactDomain& create();
    double assemble();
    std::vector<const ContactDomain*> select(const std::string& name) const;
private:
    std::vector<std::unique_ptr<ContactDomain>> domains_;
};
}
