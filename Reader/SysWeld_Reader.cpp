#include "SysWeld_Reader.h"
#include "EngineModle/FEMModel/FemModle.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace DGFEM {
namespace {
using Point = std::array<double,3>;

int positiveId(const std::string& s) {
    int id = 0;
    const auto end = s.data()+s.size();
    const auto r = std::from_chars(s.data(),end,id);
    if (r.ec != std::errc{} || r.ptr != end || id <= 0)
        throw std::invalid_argument("invalid positive ID: "+s);
    return id;
}

double coordinate(std::string s) {
    std::replace(s.begin(),s.end(),'D','E');
    // SYSWELD compact exponent, e.g. 1.0*-3 (Reference Manual, PDF p.64).
    const auto star = s.find('*');
    if (star != std::string::npos && star+1<s.size() && (s[star+1]=='-' || s[star+1]=='+'))
        s[star]='E';
    if (s.find_first_not_of("0123456789.E+-")!=std::string::npos)
        throw std::invalid_argument("invalid coordinate: "+s);
    std::size_t used = 0;
    const double value = std::stod(s,&used);
    if (used != s.size() || !std::isfinite(value))
        throw std::invalid_argument("invalid coordinate: "+s);
    return value;
}

// Topology for initial VTK inspection only. Do not infer material or integration rules.
const char* topology(int dim, bool axis, std::size_t count) {
    if (count == 2) return "DC1D2";
    if (dim == 2) {
        if (count == 3) return axis ? "CAX3" : "CPS3";
        if (count == 4) return axis ? "CAX4" : "CPS4";
    } else {
        if (count == 4) return "C3D4";
        if (count == 8) return "C3D8";
    }
    throw std::invalid_argument("unsupported connectivity for this mesh dimension");
}

struct Mesh {
    std::vector<std::pair<int,Point>> nodes;
    std::unordered_map<int,std::size_t> index;
    std::unordered_set<int> ids;
    std::vector<std::unique_ptr<Element>> elements;
    int dim = 0;
    bool axis = false;

    void node(int id, std::istringstream& row) {
        Point p{};
        int n = 0;
        for (std::string value; row >> value;) {
            if (n == 3) throw std::invalid_argument("too many coordinates");
            p[n++] = coordinate(value);
        }
        if (n < 2 || (dim && n != dim) || (axis && n != 2))
            throw std::invalid_argument("expected consistent 2D or 3D coordinates");
        dim = n;
        if (!index.emplace(id,nodes.size()).second)
            throw std::invalid_argument("duplicate node "+std::to_string(id));
        nodes.emplace_back(id,p);
    }

    void element(int id, std::istringstream& row) {
        if (!ids.insert(id).second) throw std::invalid_argument("duplicate element "+std::to_string(id));
        std::vector<int> conn;
        for (std::string value; row >> value;) {
            int nid = positiveId(value);
            if (!index.count(nid)) throw std::invalid_argument("undefined node "+value);
            if (std::find(conn.begin(),conn.end(),nid)!=conn.end())
                throw std::invalid_argument("repeated node "+value);
            conn.push_back(nid);
            if (conn.size()>8) throw std::invalid_argument("unsupported higher order element");
        }
        const char* type = topology(dim,axis,conn.size());
        if (dim==3 && conn.size()==4) {
            // A flat four-node face must not be silently turned into a tetrahedron.
            const auto& p = nodes[index.at(conn[0])].second;
            Point v[3];
            for (int j=0;j<3;++j)
                for (int k=0;k<3;++k) v[j][k]=nodes[index.at(conn[j+1])].second[k]-p[k];
            const double det = v[0][0]*(v[1][1]*v[2][2]-v[1][2]*v[2][1])
                             - v[0][1]*(v[1][0]*v[2][2]-v[1][2]*v[2][0])
                             + v[0][2]*(v[1][0]*v[2][1]-v[1][1]*v[2][0]);
            if (!std::isfinite(det) || det==0.) throw std::invalid_argument("ambiguous or flat 3D four-node element");
        }
        auto el = createElementByType(type,id,conn);
        if (!el) throw std::invalid_argument("unsupported element topology");
        elements.push_back(std::move(el));
    }
};

// SYSWELD 2019 Reference Manual §3.5.1 and Example Manual §1.3.
// Read one explicit geometry block. Never execute SIL, FORTRAN or transformation commands.
void parseMesh(const std::filesystem::path& path, Mesh& mesh, bool allowReference) {
    std::ifstream in(path,std::ios::binary);
    if (!in) throw std::runtime_error("cannot open "+path.string());
    enum class Block { Header, Title, Nodes, Elements };
    Block block = Block::Header;
    std::size_t lineNo = 0;
    try {
        for (std::string line; std::getline(in,line);) {
            ++lineNo;
            if (lineNo==1 && line.compare(0,3,"\xEF\xBB\xBF")==0) line.erase(0,3);
            if (line.find('\0')!=std::string::npos) throw std::invalid_argument("binary data not supported");
            auto semi = line.find(';');
            if (semi!=std::string::npos) line.resize(semi);
            for (char& c : line)
                if (c>='a' && c<='z') c = static_cast<char>(c-'a'+'A');
            const auto slash = line.find('/');
            if (slash!=std::string::npos) line.replace(slash,1," / ");
            std::istringstream row(line);
            std::string key, arg, extra;
            if (!(row>>key)) continue;
            if (block==Block::Title) { block=Block::Header; continue; }
            if (block==Block::Header && key=="DEFINITION") { block=Block::Title; continue; }
            if (block==Block::Header && key=="SEARCH" && allowReference) {
                std::string number, format;
                if (!(row>>arg>>number>>format) || arg!="DATA" || format!="ASCII" || row>>extra)
                    throw std::invalid_argument("expected SEARCH DATA n ASCII");
                const auto file = "DATA"+std::to_string(positiveId(number))+".ASC";
                const auto source = path.parent_path()/file;
                std::cout << "[DGFEM] Reader=SysWeld_Reader referenced=" << source.string() << '\n';
                parseMesh(source,mesh,false);
                return;
            }
            if (block==Block::Header && key=="OPTION") {
                while (row>>arg) {
                    if (arg=="AXISYMMETRICAL" || arg=="AXISYMMETRIC") mesh.axis=true;
                    if (arg=="BEAM" || arg=="SHELL") throw std::invalid_argument("unsupported element family "+arg);
                }
                continue;
            }
            if (block==Block::Header && (key=="GEOMETRY" || key=="TWO-DIMENSIONAL" ||
                                        key=="THREE-DIMENSIONAL" || key=="ONE-DIMENSIONAL")) {
                if (key=="TWO-DIMENSIONAL") mesh.dim=2;
                if (key=="THREE-DIMENSIONAL") mesh.dim=3;
                if (key=="ONE-DIMENSIONAL") throw std::invalid_argument("line generation not supported");
                continue;
            }
            if ((key=="NODE" || key=="NODES") && !(row>>arg)) {
                if (block==Block::Elements) throw std::invalid_argument("unexpected second mesh");
                block=Block::Nodes;
                continue;
            }
            if ((key=="ELEMENT" || key=="ELEMENTS") && !(row>>arg)) {
                if (mesh.nodes.empty()) throw std::invalid_argument("expected nodes before elements");
                block=Block::Elements;
                continue;
            }
            if (block==Block::Elements && (key=="MATERIAL" || key=="RETURN" ||
                    key=="CONSTRAINT" || key=="LOAD" || key=="TABLE")) {
                break;
            }
            if ((block!=Block::Nodes && block!=Block::Elements) || !(row>>arg) || arg!="/")
                throw std::invalid_argument("unsupported geometry record: "+key);
            if (block==Block::Nodes) mesh.node(positiveId(key),row);
            else mesh.element(positiveId(key),row);
        }
        if (in.bad()) throw std::runtime_error("read failure");
        if (mesh.elements.empty()) throw std::invalid_argument("no explicit geometry elements");
    } catch (const std::exception& ex) {
        throw std::runtime_error(path.string()+":"+std::to_string(lineNo)+": "+ex.what());
    }
}
} // namespace

bool SysWeld_Reader::read(const std::string& path, FemModle& model) {
    std::cout << "[DGFEM] Reader=SysWeld_Reader input=" << path << '\n';
    try {
        if (model.numNodes() || model.numElements()) throw std::invalid_argument("expected an empty model");
        Mesh mesh;
        parseMesh(path,mesh,true);
        Part& part = model.defaultPart();
        for (const auto& [id,p] : mesh.nodes) model.addNode(id,p[0],p[1],p[2],id,&part);
        for (auto& element : mesh.elements) part.addElement(std::move(element));
        std::cout << "[SysWeld_Reader] raw mesh only: " << mesh.nodes.size() << " nodes, "
                  << mesh.elements.size() << " elements. No commands, scaling or analysis applied.\n";
        return true;
    } catch (const std::exception& ex) {
        std::cerr << "[SysWeld_Reader] " << ex.what() << '\n';
        return false;
    }
}
} // namespace DGFEM
