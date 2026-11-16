// 拓扑一致性自检（指针 Vector + 双向绑定）
//
// 目的：确认「类之间用 Vector<指针> 连接、并双向绑定」的改造在运行时成立。
//   1) Node 自持数值（id/xyz/u/v/a/mass）+ 拓扑指针，Vector<指针> 组织
//   2) FemModle -> Part / Element / Node 的指针 Vector
//   3) Element -> Node（ID Vector 与指针 Vector 一一对应）
//      Node -> Element（反向邻接表指回同一单元）
//   4) Part <-> Element / Node 回程指针，Part -> FemModle 回程
//   5) Element -> IntegrationPoint 指针 Vector
//      IntegrationPoint -> Element / Material 回程
//   6) 积分点数值仍为分量主序 SoA；写入经指针落到数组
//   7) 集中质量与体单元面积口径不变
//
// 返回 0 表示全部通过，便于后续接入 CTest / CI。

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Node.h"
#include "../Core/Part.h"
#include "../Core/Assembly.h"
#include "../Core/Element.h"
#include "../Element/Solid/2D/Q4.h"
#include "../Materials/MaterialType/ElasticMaterial.h"
#include "../Materials/IntegrationPointState/MaterialPointState.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <memory>
#include <vector>

namespace {

int g_fail = 0;

void check(bool ok, const char* what) {
    std::printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) ++g_fail;
}

bool near(double a, double b, double tol = 1e-12) {
    return std::fabs(a - b) <= tol * (1.0 + std::fabs(b));
}

} // namespace

int main() {
    // ---------- 0) 对象尺寸 ----------
    // Node = 数值(id/xyz/u/v/a/mass) + Part* + vector<Element*>
    std::printf("[0] 对象尺寸\n");
    std::printf("  sizeof(Node)               = %zu 字节（数值内联，拓扑为指针）\n",
                sizeof(DGFEM::Node));
    std::printf("  sizeof(MaterialPointState) = %zu 字节（SoA 视图 + 单元/材料回程）\n",
                sizeof(DGFEM::MaterialPointState));

    // ---------- 1) 建模：FemModle -> Element / Node ----------
    std::printf("[1] FemModle 的指针 Vector 与内联数值\n");
    DGFEM::FemModle model("TopoTest");
    for (int i = 1; i <= 4; ++i) model.addNode(i, (i == 2 || i == 3) ? 1.0 : 0.0,
                                              (i >= 3) ? 1.0 : 0.0, 0.0);
    check(model.numNodes() == 4, "FemModle 登记 4 个节点");
    check(model.nodes().size() == 4, "nodes() 为指针 Vector");
    check(model.nodes()[0]->getId() == 1 && model.nodes()[3]->getId() == 4, "节点指针顺序正确");

    // 数值内联：Node 句柄写入立即可读，不再经过 NodeField 视图
    model.nodes()[1]->setDisp(0, 0.25);
    check(near(model.nodes()[1]->disp(0), 0.25), "Node 自持位移写入可读");
    check(near(model.nodes()[1]->dispArray()[0], 0.25), "dispArray 读取同一数值");
    check(near(model.nodes()[0]->mass(), 0.0), "质量初值为 0");

    // 单元归 Part 所有：模型只做跨 Part 的汇总索引
    DGFEM::Part& part = model.createPart("PART-PLATE");
    part.addElement(std::make_unique<DGFEM::Q4>(1, std::vector<int>{1, 2, 3, 4}));
    check(model.numParts() == 1, "FemModle 登记 1 个 Part");
    check(part.numElements() == 1, "Part 拥有 1 个单元");
    check(model.numElements() == 1 && model.elements()[0] == part.elements()[0],
          "FemModle 汇总索引与 Part 的单元一致");
    DGFEM::Element* elem = model.findElement(1);
    DGFEM::Q4* q4 = dynamic_cast<DGFEM::Q4*>(elem);
    check(q4 != nullptr, "findElement 返回可下转的 Q4 指针");
    check(elem->part() == &part, "Element::part() 回指所属 Part");

    // ---------- 2) Element -> Node（ID Vector + 指针 Vector）----------
    std::printf("[2] Element -> Node 双向绑定\n");
    check(elem->nodeIds().size() == 4, "节点 ID Vector 长度 = 4");
    check(!elem->topologyBound(), "绑定前节点指针为空");
    model.buildTopology();
    check(elem->topologyBound(), "绑定后 nodes() 与 nodeIds() 等长");
    check(elem->nodeIds()[2] == 3 && elem->node(2)->getId() == 3, "ID Vector 与指针 Vector 对齐");
    check(elem->node(0)->x() == 0.0 && elem->node(1)->x() == 1.0, "指针可读到节点坐标");

    // 反向：Node -> Element
    int linked = 0;
    for (DGFEM::Node* n : model.nodes()) {
        if (n->numElements() == 1 && n->isConnectedTo(elem)) ++linked;
    }
    check(linked == 4, "4 个节点都反向指回该单元");

    // 幂等：重复绑定不应重复登记
    model.buildTopology();
    check(model.nodes()[0]->numElements() == 1, "重复 buildTopology 不产生重复邻接");

    // ---------- 3) Part <-> FemModle / Element / Node ----------
    std::printf("[3] Part 的指针 Vector 与回程指针\n");
    check(&part == model.parts()[0], "FemModle::parts() 指向该 Part");
    check(part.model() == &model, "Part::model() 回指 FemModle");
    check(part.nodes().size() == 4 && part.nodes()[0] == model.nodes()[0],
          "Part 的节点视图由单元引用去重得到");
    check(part.elements().size() == 1 && part.elements()[0] == elem, "Part 持有单元指针");
    check(elem->part() == &part, "Element::part() 回指 Part");
    check(model.nodes()[0]->part() == &part, "Node::part() 回指 Part");
    check(model.assembly().numParts() == 1 && model.assembly().parts()[0] == &part,
          "Assembly 登记同一 Part 指针");
    check(model.createPart("PART-PLATE").name() == part.name() && model.numParts() == 1,
          "同名 Part 复用，不重复创建");

    // ---------- 4) Element -> IntegrationPoint 指针 Vector ----------
    std::printf("[4] 积分点指针 Vector 与回程\n");
    DGFEM::ElasticMaterial steel("STEEL", 2.1e11, 0.3);
    check(elem->numIntegrationPoints() == 0, "初始化前无积分点指针");
    elem->initializeIntegrationPoints(steel);
    check(elem->numIntegrationPoints() == 4, "Q4 登记 4 个积分点指针");
    check(elem->integrationPoints().size() == 4, "integrationPoints() 是指针 Vector");

    DGFEM::MaterialPointState* ip0 = elem->integrationPoint(0);
    DGFEM::MaterialPointState* ip3 = elem->integrationPoint(3);
    check(ip0 && ip0->element() == elem, "积分点回指所属单元");
    check(ip3 && ip3->localIndex() == 3, "积分点记住本地序号");
    check(ip0->material() == &steel, "积分点持有材料指针");

    // 对象本体连续（Q4 内数组），可按指针算术顺序遍历
    check(elem->integrationPoint(1) == elem->integrationPoint(0) + 1,
          "4 个积分点对象连续存放");

    // ---------- 5) 积分点数值仍为 SoA 视图 ----------
    std::printf("[5] 积分点 SoA 视图与写入\n");
    check(ip0->strainComponent(0) + 1 == elem->integrationPoint(1)->strainComponent(0),
          "同分量跨积分点连续（分量主序）");
    check(ip0->strainComponent(1) != ip0->strainComponent(0), "不同分量指向不同数组");
    check(ip0->historySize() == 0, "线弹性无历史变量");

    const std::array<double, 3> eps{1.0e-3, 0.0, 0.0};
    const auto sig = steel.computeStress(eps, *elem->integrationPoint(2));
    const double c = 2.1e11 / (1.0 - 0.3 * 0.3);
    check(near(sig[0], c * 1.0e-3), "sigma_11 与平面应力解一致");
    check(near(elem->integrationPoint(2)->strain(0), 1.0e-3), "应变经指针写入 SoA 数组");
    check(near(elem->integrationPoint(1)->stress(0), 0.0), "相邻积分点未被串写");

    // ---------- 6) 几何与集中质量 ----------
    std::printf("[6] 几何与集中质量\n");
    double coords[12] = {0};
    model.elementNodeCoords(*elem, coords);
    check(near(coords[3 * 2 + 0], 1.0) && near(coords[3 * 2 + 1], 1.0),
          "elementNodeCoords 经节点指针取坐标");
    check(near(q4->area(coords), 1.0), "面积 = 1");
    double lm[4] = {0, 0, 0, 0};
    q4->lumpedMass(7800.0, 0.01, coords, lm);
    check(near(lm[0], 7800.0 * 0.01 / 4.0), "单节点集中质量 = rho*t*A/4");
    check(near(lm[0] + lm[1] + lm[2] + lm[3], 78.0), "行和 = rho*t*A = 78 kg");
    check(near(q4->characteristicLength(coords), 1.0), "特征长度 = sqrt(A) = 1");

    std::printf("\n%s (failures = %d)\n", g_fail == 0 ? "ALL CHECKS PASSED" : "CHECKS FAILED", g_fail);
    return g_fail == 0 ? 0 : 1;
}
