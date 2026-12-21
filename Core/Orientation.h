#pragma once

#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

// Abaqus *ORIENTATION model data retained for later section/material use.
class Orientation {
public:
    explicit Orientation(std::string name) : name_(std::move(name)) {}

    const std::string& name() const { return name_; }
    void setData(std::vector<std::vector<double>> rows) { rows_ = std::move(rows); }
    const std::vector<std::vector<double>>& data() const { return rows_; }

private:
    std::string name_;
    std::vector<std::vector<double>> rows_;
};

} // namespace DGFEM


