#include "OutputManager.h"

#include "VtkOutput.h"
#include "AbaqusOutput.h"

#include <utility>

namespace DGFEM {

OutputManager::OutputManager(std::string outputDir)
    : outputDir_(std::move(outputDir)) {
    // Ownership of the concrete writers lives here; the rest of the program
    // reaches them through the abstract Output interface (pointers only).
    vtk_    = std::make_unique<VtkOutput>(outputDir_);
    abaqus_ = std::make_unique<AbaqusOutput>(outputDir_ + "/abaqus");
}

void OutputManager::setOutputDir(std::string dir) {
    outputDir_ = std::move(dir);
    // Propagate: both writers resolve their file names inside this directory.
    if (vtk_)    vtk_->setOutputDir(outputDir_);
    if (abaqus_) abaqus_->setOutputDir(outputDir_ + "/abaqus");
}

bool OutputManager::writeInitialMesh(const FemModle& model,
                                     const std::string& fileName) const {
    // Route through the base-class interface: the call is dispatched
    // polymorphically to VtkOutput::writeInitialMesh.
    return vtk_ ? vtk_->writeInitialMesh(model, fileName) : false;
}

bool OutputManager::writeFrame(const FemModle& model, int frameIndex) const {
    return vtk_ ? vtk_->writeFrame(model, frameIndex) : false;
}

} // namespace DGFEM


