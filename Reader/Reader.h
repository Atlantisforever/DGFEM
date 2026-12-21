#pragma once

#include <string>

namespace DGFEM {

class FemModle;

// 读取文件的抽象基类：所有格式的读取器（Abaqus、Ls-dyna 等）从此派生。
// 派生类实现 read()，把文件内容解析并填充到 FemModle 中。
class Reader {
public:
    virtual ~Reader() = default;

    // 读取文件并填充模型；返回是否成功
    virtual bool read(const std::string& path, FemModle& model) = 0;
};

} // namespace DGFEM


