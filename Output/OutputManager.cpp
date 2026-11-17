#include "OutputManager.h"
#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Node.h"
#include "../Core/Element.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>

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

    const auto& nodes = model.nodes();
    const auto& elements = model.elements();
    const int nNodes = static_cast<int>(nodes.size());

    // id -> VTK 点序映射
    std::map<int, int> vtkIndex;
    for (int i = 0; i < nNodes; ++i) vtkIndex[nodes[static_cast<size_t>(i)]->getId()] = i;

    out << "# vtk DataFile Version 3.0\n";
    out << "DGFEM output - " << model.name() << "\n";
    out << "ASCII\n";
    out << "DATASET UNSTRUCTURED_GRID\n";

    out << "POINTS " << nNodes << " double\n";
    for (const Node* n : nodes)
        out << n->x() << " " << n->y() << " " << n->z() << "\n";

    size_t totalCells = elements.size();
    size_t totalInts = 0;
    for (const Element* e : elements) totalInts += 1 + static_cast<size_t>(e->numNodes());

    out << "CELLS " << totalCells << " " << totalInts << "\n";
    for (const Element* e : elements) {
        out << e->numNodes();
        for (int nid : e->nodeIds()) {
            auto it = vtkIndex.find(nid);
            if (it != vtkIndex.end()) out << " " << it->second;
        }
        out << "\n";
    }

    // 单元类型：通过多态 vtkType() 获取，泛化到任意已注册单元族
    out << "CELL_TYPES " << totalCells << "\n";
    for (const Element* e : elements) out << e->vtkType() << "\n";

    // 点数据
    out << "POINT_DATA " << nNodes << "\n";
    out << "SCALARS lumped_mass double 1\nLOOKUP_TABLE default\n";
    for (const Node* n : nodes) out << n->mass() << "\n";

    if (withStates) {
        out << "VECTORS displacement double\n";
        for (const Node* n : nodes)
            out << n->disp(0) << " " << n->disp(1) << " " << n->disp(2) << "\n";
    }

    // 单元数据
    out << "CELL_DATA " << totalCells << "\n";
    out << "SCALARS element_id int 1\nLOOKUP_TABLE default\n";
    for (const Element* e : elements) out << e->getId() << "\n";

    out << "SCALARS dimension int 1\nLOOKUP_TABLE default\n";
    for (const Element* e : elements) out << e->dimension() << "\n";

    return true;
}

} // namespace DGFEM
