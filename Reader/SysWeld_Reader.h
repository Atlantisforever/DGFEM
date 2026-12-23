#pragma once

#include "Reader.h"

namespace DGFEM {

// 仅导入文本几何，支持直接定义和 SEARCH DATA n ASCII 引用。
class SysWeld_Reader final : public Reader {
public:
    bool read(const std::string& path, FemModle& model) override;
};

} // namespace DGFEM
