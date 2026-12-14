#pragma once

#include "Output.h"

#include <string>

namespace DGFEM {

class FemModle;

// Legacy ASCII VTK 非结构网格。初始网格用于核查拓扑，结果帧写入物理时间和场变量。
class VtkOutput : public Output {
public:
    explicit VtkOutput(std::string outputDir = "out/vtk")
        : Output(std::move(outputDir)) {}

    std::string name() const override { return "VtkOutput"; }

    // Write <outputDir>/<fileName>: geometry only (see class comment).
    bool writeInitialMesh(const FemModle& model,
                          const std::string& fileName) const override;

    bool writeFrame(const FemModle& model, const OutputFrame& frame) const override;
};

} // namespace DGFEM


