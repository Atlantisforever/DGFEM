#pragma once

#include <string>

namespace DGFEM {

class FemModle;
class Step;

// 求解器顶层基类：显式、隐式、多场耦合等求解器从此派生
// （参考 Abaqus 的 Step -> Solver 关系）
//
// 双接口设计（任务要求）：求解器同时面向「模型」与「分析步」——
//   solve(FemModle&, Step&)  模型提供数据（网格/材料/截面/边界），
//                            Step 提供本次求解的类型、时长、输出请求与边界。
// Step 内持有求解器对象（Step::setSolver），FemModle::run() 负责创建并注入。
class Solver {
public:
    virtual ~Solver();
    virtual std::string name() const = 0;
    // 求解某一分析步：model + step 双接口
    virtual void solve(FemModle& model, Step& step) = 0;
};

} // namespace DGFEM


