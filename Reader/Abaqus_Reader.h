#pragma once

#include "../Core/Reader_KeyFile.h"
#include "../Core/Step.h"

#include <string>

namespace DGFEM {

class FemModle;

// Abaqus .inp 读取器
// 阶段二支持关键字：
//   *PART *NODE *ELEMENT *NSET *ELSET *MATERIAL *ELASTIC *DENSITY
//   *SOLID SECTION *BOUNDARY *CLOAD *DLOAD
//   *STEP *STATIC *DYNAMIC,EXPLICIT *END STEP
//   *OUTPUT *NODE OUTPUT *ELEMENT OUTPUT
// 未知关键字输出警告并保留原始内容
class Abaqus_Reader : public Reader_KeyFile {
public:


private:
    // 读取过程中的上下文（当前 Part、当前材料、当前分析步等）

};

} // namespace DGFEM
