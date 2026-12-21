#pragma once

#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

class FemModle;
class Step;
class TimeControl;
struct OutputRequest;

// 写帧期间只读引用当前已接受的状态及本时刻命中的输出请求。
struct OutputFrame {
    std::size_t index;
    const Step& step;
    const TimeControl& time;
    const std::vector<const OutputRequest*>& requests;
    std::size_t stepNo = 1;   // 分析步编号，从 1 开始
    std::size_t stepFrame = index; // 分析步内帧编号，从 0 开始
};

// 由 OutputManager 持有，派生类实现各自的文件格式。
class Output {
public:
    explicit Output(std::string outputDir = "out")
        : outputDir_(std::move(outputDir)) {}
    virtual ~Output() = default;

    // ---- Common output directory (each writer resolves its file names in it) ----
    const std::string& outputDir() const { return outputDir_; }
    void setOutputDir(std::string dir) { outputDir_ = std::move(dir); }

    // Writer identifier used in logs (e.g. "VtkOutput", "AbaqusOutput").
    virtual std::string name() const = 0;

    // Write the initial (undeformed) FE geometry for read-back verification.
    // fileName is interpreted relative to outputDir() by each writer.
    virtual bool writeInitialMesh(const FemModle& model,
                                  const std::string& fileName) const = 0;

    // 派生写入器从已接受的求解状态提取本帧请求的字段。
    virtual bool writeFrame(const FemModle& model, const OutputFrame& frame) const;

protected:
    std::string outputDir_;   // directory for every file this writer produces

    // NOTE: Future data members are to be added HERE in this base class,
    // kept clearly separated in the section above.
};

} // namespace DGFEM


