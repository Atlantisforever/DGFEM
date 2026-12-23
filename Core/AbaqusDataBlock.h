#pragma once

#include <string>
#include <map>
#include <utility>
#include <vector>

namespace DGFEM {

class AbaqusDataBlock {
public:
    AbaqusDataBlock(std::string keyword, std::vector<std::string> data)
        : keyword_(std::move(keyword)), data_(std::move(data)) {}
    virtual ~AbaqusDataBlock() = default;
    const std::string& keyword() const { return keyword_; }
    const std::vector<std::string>& data() const { return data_; }
    virtual const char* kind() const = 0;

private:
    std::string keyword_;
    std::vector<std::string> data_;
};

// 保存尚未接入数值内核的控制选项和所属分析步（-1 为模型级）。
class ControlBlock final : public AbaqusDataBlock {
public:
    ControlBlock(const std::string& key, const std::vector<std::string>& rows,
                 const std::map<std::string,std::string>& opts, int index)
        : AbaqusDataBlock(key, rows), options(opts), step(index) {}
    const char* kind() const override { return keyword().c_str(); }
    std::map<std::string,std::string> options;
    int step;
};

#define DGFEM_DATA_BLOCK_CLASS(Name, Text) \
class Name final : public AbaqusDataBlock { \
public: \
    explicit Name(std::vector<std::string> data) \
        : AbaqusDataBlock(Text, std::move(data)) {} \
    const char* kind() const override { return Text; } \
};

DGFEM_DATA_BLOCK_CLASS(FilterBlock, "FILTER")
DGFEM_DATA_BLOCK_CLASS(EosBlock, "EOS")
DGFEM_DATA_BLOCK_CLASS(ViscosityBlock, "VISCOSITY")
DGFEM_DATA_BLOCK_CLASS(FixedMassScalingBlock, "FIXED MASS SCALING")
DGFEM_DATA_BLOCK_CLASS(ContactInclusionsBlock, "CONTACT INCLUSIONS")
DGFEM_DATA_BLOCK_CLASS(ContactExclusionsBlock, "CONTACT EXCLUSIONS")
DGFEM_DATA_BLOCK_CLASS(ContactPropertyAssignmentBlock, "CONTACT PROPERTY ASSIGNMENT")

#undef DGFEM_DATA_BLOCK_CLASS

} // namespace DGFEM
