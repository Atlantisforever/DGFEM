#include "OutputManager.h"
#include "../EngineModle/FEMModel/FemModle.h"
#include "../EngineModle/FEMModel/Element/Solid/2D/Q4.h"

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
    

    return true;
}

} // namespace DGFEM
