#include "BeamSection.h"

#include <cctype>
#include <utility>

namespace DGFEM {

namespace {
std::string upper(std::string s) {
    for (char& c : s)
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}
} // namespace

BeamSection::BeamSection(std::string elsetName, std::string materialName, std::string shape)
    : Section("SECTION_" + elsetName),
      elsetName_(std::move(elsetName)),
      materialName_(std::move(materialName)),
      shape_(parseShape(shape)) {}

void BeamSection::setShape(const std::string& name) {
    shape_ = parseShape(name);
}

BeamSection::Shape BeamSection::parseShape(const std::string& name) {
    const std::string s = upper(name);
    if (s == "ARBITRARY") return Shape::Arbitrary;
    if (s == "BOX")       return Shape::Box;
    if (s == "CIRC" || s == "CIRCULAR") return Shape::Circ;
    if (s == "HEX")       return Shape::Hex;
    if (s == "I" || s == "I-SECTION") return Shape::I;
    if (s == "L" || s == "L-SECTION") return Shape::L;
    if (s == "PIPE")      return Shape::Pipe;
    if (s == "RECT" || s == "RECTANGULAR") return Shape::Rect;
    if (s == "THICK PIPE") return Shape::ThickPipe;
    if (s == "TRAPEZOID" || s == "TRAPEZOIDAL") return Shape::Trapezoid;
    if (s == "ELBOW")     return Shape::Elbow;
    return Shape::General;
}

const char* BeamSection::shapeName() const {
    switch (shape_) {
        case Shape::Arbitrary: return "ARBITRARY";
        case Shape::Box:       return "BOX";
        case Shape::Circ:      return "CIRC";
        case Shape::Hex:       return "HEX";
        case Shape::I:         return "I";
        case Shape::L:         return "L";
        case Shape::Pipe:      return "PIPE";
        case Shape::Rect:      return "RECT";
        case Shape::ThickPipe: return "THICK PIPE";
        case Shape::Trapezoid: return "TRAPEZOID";
        case Shape::Elbow:     return "ELBOW";
        case Shape::General:   return "GENERAL";
    }
    return "GENERAL";
}

void BeamSection::addRow(const std::vector<double>& row) {
    data_.insert(data_.end(), row.begin(), row.end());
}

void BeamSection::setData(std::vector<double> values) {
    data_ = std::move(values);
}

void BeamSection::setAxis(double a1, double a2, double a3) {
    axis_ = {a1, a2, a3};
}

} // namespace DGFEM


