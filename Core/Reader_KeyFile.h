#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace DGFEM {

class FemModle;

// 关键字记录：一条关键字行 + 选项 + 后续数据行
struct KeywordRecord {
    std::string name;                                // 如 "NODE"、"DYNAMIC"
    std::map<std::string, std::string> options;      // NAME->值；无值选项的值为空串
    std::vector<std::string> rawLines;               // 原始数据行

    bool hasOption(const std::string& key) const { return options.count(key) > 0; }
    std::string option(const std::string& key, const std::string& def = "") const {
        auto it = options.find(key);
        return it == options.end() ? def : it->second;
    }
};

// 关键字文件读取基类（计划文档中的 Reader_KyeFie）
// Abaqus、Ls-dyna 等格式的读取器从此派生
class Reader_KeyFile {
public:
    virtual ~Reader_KeyFile() = default;

    // 读取文件并填充模型；返回是否成功
    virtual bool read(const std::string& path, FemModle& model) = 0;

    // 未识别关键字的告警记录（保留原始内容，避免信息静默丢失）
    const std::vector<KeywordRecord>& unknownKeywords() const { return unknown_; }

    // ---- 通用解析工具 ----
    static std::string trim(const std::string& s);
    static std::string toUpper(const std::string& s);
    static std::vector<std::string> splitComma(const std::string& line);
    // 解析 "*KEYWORD, OPT1=val, OPT2" -> {KEYWORD, {OPT1:val, OPT2:""}}
    static KeywordRecord parseKeywordLine(const std::string& line);
    static bool isKeywordLine(const std::string& line);   // 以 * 开头且非注释 **
    static bool isCommentLine(const std::string& line);   // 以 ** 开头
    static bool parseInt(const std::string& s, int& out);
    static bool parseDouble(const std::string& s, double& out);

protected:
    void recordUnknown(KeywordRecord rec);

private:
    std::vector<KeywordRecord> unknown_;
};

} // namespace DGFEM
