#include "VtkOutput.h"

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Node.h"
#include "../Core/Element.h"
#include "../Core/Part.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <utility>

namespace DGFEM {

bool VtkOutput::writeInitialMesh(const FemModle& model,
                                 const std::string& fileName) const {
    const std::string path = outputDir_ + "/" + fileName;

    std::error_code ec;
    std::filesystem::create_directories(std::filesystem::path(path).parent_path(), ec);

    // Open the target file for the legacy VTK writer below.
    std::ofstream out(path);
    if (!out) {
        std::cerr << "[VtkOutput] cannot open file: " << path << "\n";
        return false;
    }

    const auto& nodes = model.nodes();
    const auto& elements = model.elements();
    const auto& assembly = model.assembly();
    const bool asmOut = !assembly.name().empty() || !assembly.instances().empty() ||
                                assembly.geometryPart();
    const auto inAssembly = [&](const Part* part) {
        return part && (part->instance() || part == assembly.geometryPart());
    };
    // 记录输出节点是否直属于 Assembly。
    std::vector<bool> asmNodes;
    if (asmOut) {
        asmNodes.resize(nodes.size());
        for (const Part* part : model.parts()) {
            if (!inAssembly(part)) continue;
            for (const Node* node : part->nodes()) {
                const int index = model.localIdOf(node->getId());
                if (index >= 0) asmNodes[static_cast<std::size_t>(index)] = true;
            }
        }
    }
    std::vector<const Node*> validNodes;
    validNodes.reserve(nodes.size());
    for (std::size_t i = 0; i < nodes.size(); ++i)
        if (nodes[i] && (!asmOut || asmNodes[i])) validNodes.push_back(nodes[i]);
    const int nNodes = static_cast<int>(validNodes.size());

    // Map model node IDs to dense VTK indices.
    std::map<int, int> vtkIndex;
    for (int i = 0; i < nNodes; ++i)
        vtkIndex[validNodes[static_cast<size_t>(i)]->getId()] = i;

    std::vector<const Element*> validElems;
    validElems.reserve(elements.size());
    for (const Element* element : elements) {
        if (!element || !element->topologyBound() || element->vtkType() < 0) continue;
        if (asmOut && !inAssembly(element->part())) continue;
        bool valid = true;
        for (int nodeId : element->nodeIds()) {
            if (vtkIndex.find(nodeId) == vtkIndex.end()) {
                valid = false;
                break;
            }
        }
        if (valid) validElems.push_back(element);
    }

    // ---- VTK header ----
    out << "# vtk DataFile Version 3.0\n";
    out << "DGFEM output - " << model.name() << "\n";
    out << "ASCII\n";
    out << "DATASET UNSTRUCTURED_GRID\n";

    // ---- POINTS: node coordinates (geometry only) ----
    out << "POINTS " << nNodes << " double\n";
    for (const Node* n : validNodes)
        out << n->x() << " " << n->y() << " " << n->z() << "\n";

    // ---- CELLS: element connectivity (counts + mapped point indices) ----
    size_t totalCells = validElems.size();
    size_t totalInts = 0;
    for (const Element* e : validElems)
        totalInts += 1 + static_cast<size_t>(e->numNodes());

    out << "CELLS " << totalCells << " " << totalInts << "\n";
    for (const Element* e : validElems) {
        out << e->numNodes();
        for (int nid : e->nodeIds()) {
            auto it = vtkIndex.find(nid);
            if (it != vtkIndex.end()) out << " " << it->second;
        }
        out << "\n";
    }

    // ---- CELL_TYPES: polymorphic per-element VTK cell type ----
    out << "CELL_TYPES " << totalCells << "\n";
    for (const Element* e : validElems) out << e->vtkType() << "\n";

    // Geometry only: no POINT_DATA / CELL_DATA blocks are written here
    // (phase-1 requirement 7 - the VTK file must not carry mass or fields).
    return true;
}

} // namespace DGFEM


