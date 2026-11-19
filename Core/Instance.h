#pragma once

#include <array>
#include <string>

namespace DGFEM {

class Part;

// Instance (Abaqus Keywords Reference Guide 2016, "*INSTANCE", ch09abk19):
// one named occurrence of a Part inside the Assembly.
//
// Keyword line: *INSTANCE, NAME=<instance name>, PART=<part name>
//   - With PART=  : the instance references an existing Part (geometry lives
//                   in the *PART block) and data lines give its placement.
//   - Without PART: nodes/elements are embedded directly in the instance
//                   block; the reader then creates a Part that carries the
//                   instance name and this Instance points to it.
//
// Data lines (both optional, in this order):
//   line 1: dx, dy, dz                    translation of the instance
//   line 2: a1, a2, a3, b1, b2, b3, t     rotate about the line through points
//                                         a and b, by angle t (degrees)
//
// Abaqus applies the translation BEFORE the rotation, i.e.
//   x' = R * (x + translation - a) + a.
//
// The placement is RECORDED here and applied in a later assembly stage, so
// no model data is silently dropped (phase-2 rule: nothing may be lost).
// The instance keeps a NON-OWNING pointer to its source Part; Part lifetime
// is owned by FemModle::partStore_ and Instance lifetime by Assembly, so the
// classes stay connected through pointers only.
class Instance {
public:
    Instance(std::string name, Part* part = nullptr);

    // ---- Identity: *INSTANCE, NAME= ----
    const std::string& name() const { return name_; }

    // ---- Source Part (non-owning back pointer; null for embedded until set) ----
    Part* part() const { return part_; }
    void  setPart(Part* p) { part_ = p; }

    // ---- Translation (data line 1: dx, dy, dz) ----
    const std::array<double, 3>& translation() const { return translation_; }
    void setTranslation(double dx, double dy, double dz);
    bool hasTranslation() const { return hasTranslation_; }

    // ---- Rotation (data line 2: point a, axis b, angle in degrees) ----
    const std::array<double, 3>& rotationPoint() const { return rotationPoint_; }
    const std::array<double, 3>& rotationAxis() const { return rotationAxis_; }
    double rotationAngle() const { return rotationAngle_; }   // degrees
    void setRotation(const double point[3], const double axis[3], double angleDeg);
    bool hasRotation() const { return hasRotation_; }

    // Human-readable placement description for logs and the model summary,
    // e.g. "t=(0,3,0) R(90deg @ (0,3,0) axis (0,3,1))"; "identity" if none.
    std::string placementSummary() const;

private:
    std::string name_;
    Part* part_ = nullptr;                        // non-owning: source Part

    std::array<double, 3> translation_ = {0.0, 0.0, 0.0};
    bool hasTranslation_ = false;

    std::array<double, 3> rotationPoint_ = {0.0, 0.0, 0.0};
    std::array<double, 3> rotationAxis_  = {0.0, 0.0, 0.0};
    double rotationAngle_ = 0.0;                  // degrees
    bool hasRotation_ = false;

    // NOTE: Future data members are to be added HERE in this top-level class,
    // kept clearly separated in the section above.
};

} // namespace DGFEM


