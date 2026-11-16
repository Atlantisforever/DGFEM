#pragma once

#include "../../../Core/Element.h"
#include "../../../Materials/IntegrationPointState/MaterialPointState.h"

#include <array>
#include <string>
#include <vector>

namespace DGFEM {

// 二维四节点双线性四边形单元（平面应力，实体单元分支）
// 节点顺序: 1:(-1,-1) 2:(1,-1) 3:(1,1) 4:(-1,1)，逆时针
//
// 节点关系由基类 Element 维护（nodeIds_ / nodes_ / integrationPoints_），
// 本类只负责两件事：
//   1) 4 个积分点对象的存储与初始化（分量主序 SoA，同分量跨积分点连续）；
//   2) Q4 的形函数、雅可比、B 矩阵、面积与集中质量。
class Q4 : public Element {
public:
    static constexpr int kNumNodes = 4;
    static constexpr int kNumGauss = 4;   // 2x2 完全积分
    static constexpr int kDim      = 2;

    Q4(int id, const std::vector<int>& nodeIds, std::string type = "CPS4");

    // 禁止拷贝：integrationPoints_ 与 ip->element() 都指向本对象内部数组，
    // 拷贝只会得到一批指向旧对象的悬空指针
    Q4(const Q4&) = delete;
    Q4& operator=(const Q4&) = delete;

private:

};

} // namespace DGFEM
