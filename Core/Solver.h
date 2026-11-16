#pragma once

#include <string>

namespace DGFEM {

class FemModle;

// 求解器顶层基类：显式、隐式、多场耦合等求解器从此派生
// （参考 Abaqus 的 Step -> Solver 关系）
class Solver {
public:
    virtual ~Solver();
    virtual std::string name() const = 0;
    virtual void solve(FemModle& model) = 0;
};

} // namespace DGFEM
