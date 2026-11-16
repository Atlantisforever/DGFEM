#pragma once

#include <string>
#include <vector>

namespace DGFEM {

class FemModle;

// 输出类：VTK 结果输出（legacy ASCII 格式起步，后续按 Abaqus 关键字组织扩展）
class OutputManager {
public:
    explicit OutputManager(std::string outputDir = "out/vtk");

    const std::string& outputDir() const { return outputDir_; }
    void setOutputDir(std::string dir) { outputDir_ = std::move(dir); }

    // 输出初始网格（阶段一验收）：几何 + 节点质量 + 单元/集合信息
    bool writeInitialMesh(const FemModle& model, const std::string& fileName = "mesh_initial.vtk") const;

    // 输出一帧结果（阶段三起使用；当前先支持位移/质量等节点量与单元类型）
    bool writeFrame(const FemModle& model, int frameIndex) const;

private:
    bool writeVtk(const FemModle& model, const std::string& path, bool withStates) const;

    std::string outputDir_;
};

} // namespace DGFEM
