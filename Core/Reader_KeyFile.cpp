#include "Reader_KeyFile.h"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <iostream>

namespace DGFEM {

std::string Reader_KeyFile::trim(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

std::string Reader_KeyFile::toUpper(const std::string& s) {
    std::string r = s;
    std::transform(r.begin(), r.end(), r.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return r;
}

std::string Reader_KeyFile::labelKey(const std::string& label) {
    std::string key = trim(label);
    if (key.size() >= 2 && key.front() == '"' && key.back() == '"')
        return key.substr(1, key.size() - 2);
    key.erase(std::remove_if(key.begin(), key.end(),
                             [](unsigned char c) { return std::isspace(c) != 0; }), key.end());
    return toUpper(key);
}

std::size_t Reader_KeyFile::labelSeparator(const std::string& label) {
    bool quoted = false;
    for (std::size_t i = 0; i < label.size(); ++i) {
        if (label[i] == '"') quoted = !quoted;
        else if (label[i] == '.' && !quoted) return i;
    }
    return std::string::npos;
}

bool Reader_KeyFile::stripQualifier(std::string& label, const std::string& qualifier) {
    if (qualifier.empty()) return false;
    const auto separator = labelSeparator(label);
    if (separator == std::string::npos || labelKey(label.substr(0, separator)) != labelKey(qualifier))
        return false;
    label.erase(0, separator + 1);
    return true;
}

std::vector<std::string> Reader_KeyFile::splitComma(const std::string& line) {
    std::vector<std::string> parts;
    std::string cur;
    bool quoted = false;
    for (char c : line) {
        if (c == '"') quoted = !quoted;
        if (c == ',' && !quoted) { parts.push_back(trim(cur)); cur.clear(); }
        else cur.push_back(c);
    }
    parts.push_back(trim(cur));
    return parts;
}

bool Reader_KeyFile::isCommentLine(const std::string& line) {
    return line.size() >= 2 && line[0] == '*' && line[1] == '*';
}

bool Reader_KeyFile::isKeywordLine(const std::string& line) {
    return !line.empty() && line[0] == '*' && !isCommentLine(line);
}

KeywordRecord Reader_KeyFile::parseKeywordLine(const std::string& line) {
    KeywordRecord rec;
    const auto parts = splitComma(line);
    if (parts.empty()) return rec;
    rec.name = toUpper(parts[0].substr(1));   // 去掉 '*'
    for (size_t i = 1; i < parts.size(); ++i) {
        const auto& p = parts[i];
        const auto eq = p.find('=');
        if (eq == std::string::npos)
            rec.options[toUpper(p)] = "";
        else
            rec.options[toUpper(trim(p.substr(0, eq)))] = trim(p.substr(eq + 1));
    }
    return rec;
}

bool Reader_KeyFile::parseInt(const std::string& s, int& out) {
    char* end = nullptr;
    const long v = std::strtol(s.c_str(), &end, 10);
    if (end == s.c_str()) return false;
    out = static_cast<int>(v);
    return true;
}

bool Reader_KeyFile::parseDouble(const std::string& s, double& out) {
    char* end = nullptr;
    out = std::strtod(s.c_str(), &end);
    return end != s.c_str();
}

void Reader_KeyFile::recordUnknown(KeywordRecord rec) {
    std::cerr << "[Reader] WARNING: unsupported keyword *" << rec.name
              << " (" << rec.rawLines.size() << " data lines kept)\n";
    unknown_.push_back(std::move(rec));
}

} // namespace DGFEM


