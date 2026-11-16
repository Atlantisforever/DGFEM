#include "OutputManager.h"
#include "../EngineModle/FEMModel/FemModle.h"
#include "../Element/Solid/2D/Q4.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <utility>

namespace DGFEM {

OutputManager::OutputManager(std::string outputDir)
    : outputDir_(std::move(outputDir)) {}

bool OutputManager::writeInitialMesh(const FemModle& model, const std::string& fileName) const {
    return writeVtk(model, outputDir_ + "/" + fileName, false);
}

bool OutputManager::writeFrame(const FemModle& model, int frameIndex) const {
    const std::string name = outputDir_ + "/frame_" + std::to_string(frameIndex) + ".vtk";
    return writeVtk(model, name, true);
}

bool OutputManager::writeVtk(const FemModle& model, const std::string& path, bool withStates) const {
    std::error_code ec;
    std::filesystem::create_directories(std::filesystem::path(path).parent_path(), ec);

    std::ofstream out(path);
    if (!out) {
        std::cerr << "[OutputManager] cannot open file: " << path << "\n";
        return false;
    }

    // 节点按 nodes_ 指针视图顺序输出，并建立 id -> vtk 点序 的映射
    const auto& nodes = model.nodes();
    const int nNodes = static_cast<int>(nodes.size());
    std::map<int, int> vtkIndex;
    for (int i = 0; i < nNodes; ++i) vtkIndex[nodes[static_cast<size_t>(i)]->getId()] = i;

    out << "# vtk DataFile Version 3.0\n";
    out << "DGFEM output\n";
    out << "ASCII\n";
    out << "DATASET UNSTRUCTURED_GRID\n";

    out << "POINTS " << nNodes << " double\n";
    for (const Node* n : nodes)
        out << n->x() << " " << n->y() << " " << n->z() << "\n";

    size_t totalCells = model.elements().size();
    size_t totalInts = 0;
    for (auto& e : model.elements()) totalInts += 1 + static_cast<size_t>(e->numNodes());

    out << "CELLS " << totalCells << " " << totalInts << "\n";
    for (auto& e : model.elements()) {
        const auto& ids = e->nodeIds();
        out << ids.size();
        for (int nid : ids) out << " " << vtkIndex.at(nid);
        out << "\n";
    }

    out << "CELL_TYPES " << totalCells << "\n";
    for (auto& e : model.elements()) {
        int vtkType = 7;  // VTK_POLYGON 兜底
        if (dynamic_cast<Q4*>(e)) vtkType = 9;  // VTK_QUAD
        out << vtkType << "\n";
    }

    // 节点数据：质量 + 位移（帧输出时）
    out << "POINT_DATA " << nNodes << "\n";
    out << "SCALARS lumped_mass double 1\nLOOKUP_TABLE default\n";
    for (const Node* n : nodes) out << n->mass() << "\n";

    if (withStates) {
        out << "VECTORS displacement double\n";
        for (const Node* n : nodes)
            out << n->disp(0) << " " << n->disp(1) << " " << n->disp(2) << "\n";
    }

    // 单元数据：单元 id + 维度类型（1=1D / 2=2D / 3=3D）
    out << "CELL_DATA " << totalCells << "\n";
    out << "SCALARS element_id int 1\nLOOKUP_TABLE default\n";
    for (auto& e : model.elements()) out << e->getId() << "\n";

    out << "SCALARS dimension int 1\nLOOKUP_TABLE default\n";
    for (auto& e : model.elements()) out << e->dimension() << "\n";

    if (withStates) {
        // 单元平均 von Mises（当前取第一个积分点代表，阶段三后改为四点半均）
        out << "SCALARS von_mises double 1\nLOOKUP_TABLE default\n";
        for (auto& e : model.elements()) {
            double vm = 0.0;
            auto* q4 = dynamic_cast<Q4*>(e);
            if (q4) {
                if (const MaterialPointState* ip = q4->integrationPoint(0))
                    vm = ip->vonMises();
            }
            out << vm << "\n";
        }
    }

    return true;
}

} // namespace DGFEM
