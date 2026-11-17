#include "VtkOutput.h"

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Core/Node.h"
#include "../Core/Element.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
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

    const auto& nodes = model.nodes();       // global node pointer view
    const auto& elements = model.elements(); // global element pointer view
    const int nNodes = static_cast<int>(nodes.size());

    // Map inp node id -> VTK point index (dense 0..nNodes-1).
    std::map<int, int> vtkIndex;
    for (int i = 0; i < nNodes; ++i)
        vtkIndex[nodes[static_cast<size_t>(i)]->getId()] = i;

    // ---- VTK header ----
    out << "# vtk DataFile Version 3.0\n";
    out << "DGFEM output - " << model.name() << "\n";
    out << "ASCII\n";
    out << "DATASET UNSTRUCTURED_GRID\n";

    // ---- POINTS: node coordinates (geometry only) ----
    out << "POINTS " << nNodes << " double\n";
    for (const Node* n : nodes)
        out << n->x() << " " << n->y() << " " << n->z() << "\n";

    // ---- CELLS: element connectivity (counts + mapped point indices) ----
    size_t totalCells = elements.size();
    size_t totalInts = 0;
    for (const Element* e : elements)
        totalInts += 1 + static_cast<size_t>(e->numNodes());

    out << "CELLS " << totalCells << " " << totalInts << "\n";
    for (const Element* e : elements) {
        out << e->numNodes();
        for (int nid : e->nodeIds()) {
            auto it = vtkIndex.find(nid);
            if (it != vtkIndex.end()) out << " " << it->second;
        }
        out << "\n";
    }

    // ---- CELL_TYPES: polymorphic per-element VTK cell type ----
    out << "CELL_TYPES " << totalCells << "\n";
    for (const Element* e : elements) out << e->vtkType() << "\n";

    // Geometry only: no POINT_DATA / CELL_DATA blocks are written here
    // (phase-1 requirement 7 - the VTK file must not carry mass or fields).
    return true;
}

} // namespace DGFEM
