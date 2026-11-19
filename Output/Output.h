#pragma once

#include <string>
#include <utility>

namespace DGFEM {

class FemModle;

// Output: abstract base class for every output writer (phase-2 task 3).
//
// Derived writers (VtkOutput, AbaqusOutput, ...) implement the concrete file
// formats; OutputManager owns the writers and reaches them through this
// base-class interface, so the classes stay connected by pointers.
//
// Phase-2 contract: no solving is performed yet, therefore only geometry
// verification output exists. Per the phase-1 rule the VTK file contains the
// FE geometry ONLY (POINTS / CELLS / CELL_TYPES) - no mass, no result fields.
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

    // Write one result frame. Only meaningful once the solver stages exist;
    // the base implementation reports "skipped" and succeeds, so callers may
    // already route frames through this interface.
    virtual bool writeFrame(const FemModle& model, int frameIndex) const;

protected:
    std::string outputDir_;   // directory for every file this writer produces

    // NOTE: Future data members are to be added HERE in this base class,
    // kept clearly separated in the section above.
};

} // namespace DGFEM


