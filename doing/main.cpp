// ============================================================================
// DGFEM main - program entry
//
// Pipeline (model and DOF preparation):
//   1. Print the startup banner
//   2. Get the inp file path (command line or interactive prompt)
//   3. Load an Abaqus model or inspect SYSWELD mesh geometry
//   4. Print the model summary (what has been parsed and assembled)
//   5. Write the initial mesh as a VTK file (gated by one control variable)
//   6. Prepare DOFs through the model's run entry point
//
// Command line:
//   DGFEM <file.inp> [-novtk | -vtk] [-sysweld] [-hg-relax] [-s4r-so3-edge] [-s4r-curvature]
//   DGFEM <file.inp|file.asc|file.dat> --mesh-only  (summary + initial VTK, no solve)
//   DGFEM <file.asc|file.dat> [-vtk]   (SYSWELD mesh only)
//     argv[1] = input file
//     argv[2] = optional VTK switch; -vtk enables output, -novtk disables it
//   When argv[1] is absent, the input path is requested from the console.
//
// Exit codes:
//   0 = success (including "VTK output disabled by switch")
//   1 = failed to read the inp file
//   2 = no inp file path provided
//   3 = VTK file write failed
//   4 = input file does not exist or is not a regular file
//   5 = input file contains no model data
//   6 = model run or DOF preparation failed
// ============================================================================
#include <exception>
#include <filesystem>
#include <iostream>
#include <string>

#include "../EngineModle/FEMModel/FemModle.h"
#include "../Solvers/SolverFactory.h"
#include "../Reader/SysWeld_Reader.h"
#include <cctype>
#include "../EngineModle/FEMModel/Element/Structural/Shell/S4R.h"

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#endif

namespace {

#ifdef _WIN32
// Original console text attributes (captured at startup, restored at exit).
WORD g_consoleAttr = FOREGROUND_RED | FOREGROUND_GREEN | FOREGROUND_BLUE;  // gray
HANDLE g_consoleHandle = INVALID_HANDLE_VALUE;

// Remember the console's current text color so it can be restored on exit.
void captureConsoleColor() {
    g_consoleHandle = GetStdHandle(STD_OUTPUT_HANDLE);
    CONSOLE_SCREEN_BUFFER_INFO info{};
    if (g_consoleHandle != nullptr && g_consoleHandle != INVALID_HANDLE_VALUE &&
        GetConsoleScreenBufferInfo(g_consoleHandle, &info)) {
        g_consoleAttr = info.wAttributes;
    }
}

// Switch the console text color.
// A safe no-op when stdout is redirected to a file (keeps captured logs clean).
void setConsoleColor(WORD attr) {
    if (g_consoleHandle == nullptr || g_consoleHandle == INVALID_HANDLE_VALUE) return;
    CONSOLE_SCREEN_BUFFER_INFO info{};
    if (GetConsoleScreenBufferInfo(g_consoleHandle, &info))
        SetConsoleTextAttribute(g_consoleHandle, attr);
}

#endif

// Restore the console color before any return from main.
void restoreConsoleColor() {
#ifdef _WIN32
    setConsoleColor(g_consoleAttr);
#endif
}

// ---------------------------------------------------------------------------
// Banner shown at every startup.
// ---------------------------------------------------------------------------
void printBanner() {
    std::cout << R"(
 ____   ____  _____ _____ __  __
|  _ \ / ___||  ___| ____|  \/  |
| | | | |  _ | |_  |  _| | |\/| |
| |_| | |_| ||  _| | |___| |  | |
|____/ \____||_|   |_____|_|  |_|
 )";
    std::cout << std::endl;
    std::cout << "                    by TJAtlantis" << std::endl;
}

} // namespace

// ============================================================================
// main
//
// Single-exit style: every failing step only records an exit code, the
// following steps are skipped, and main returns the code once at the end.
// ============================================================================
int main(int argc, char** argv) {
    // ---- console color: print everything in green ----------------------------
#ifdef _WIN32
    captureConsoleColor();                                     // remember default
    setConsoleColor(FOREGROUND_GREEN | FOREGROUND_INTENSITY);  // bright green
#endif

    // ---- Step 1: startup banner ---------------------------------------------
    printBanner();

    // ---- Step 2: read the two command-line parameters ------------------------
    // FIELD requests enable result frames by default. -vtk also writes the
    // initial verification mesh, and -novtk disables both kinds of VTK files.
    bool writeVtk = false;
    bool exportMeshOnly = false;
    bool resultVtk = true;
    std::string inpPath;
    std::string vtkArg ;

    // argv[1] is always interpreted as the input file when it exists.
    if (argc > 1) {
        inpPath = argv[1];
    }

    bool relaxHg = false;
    bool sysWeld = false;
    bool curvRate = false; // 固定网格 S4R 曲率增量对照
    bool edgeSO3 = false; // 仅切换 S4R 边中点插值，与沙漏算法独立
    for (int i=2; i<argc; ++i) {
        vtkArg = argv[i];
        if (vtkArg == "--mesh-only") {
            exportMeshOnly = true;
            continue;
        }
        if (vtkArg == "-sysweld" || vtkArg == "--sysweld") {
            sysWeld = true;
            continue;
        }
        if (vtkArg == "-s4r-curvature") {
            curvRate = true;
            continue;
        }
        if (vtkArg == "-s4r-so3-edge") {
            edgeSO3 = true;
            continue;
        }
        if (vtkArg == "-hg-relax") {
            relaxHg = true;
            continue;
        }
        if (vtkArg == "-vtk" || vtkArg == "--vtk") {
            writeVtk = true;
        } else if (vtkArg == "-novtk" || vtkArg == "--no-vtk") {
            resultVtk = false;
        } else {
            std::cerr << "Unknown option: " << vtkArg << " (use --mesh-only, -vtk, -novtk, -sysweld, -hg-relax, -s4r-so3-edge or -s4r-curvature)\n";
            return 2;
        }
    }

    // Without argv[1], allow an interactive path as a fallback.
    if (inpPath.empty()) {
        std::cout << "Enter the keyword file path: ";
        std::getline(std::cin, inpPath);
    }
    if (inpPath.empty()) {
        std::cerr << "No .inp file path provided.\n";
        return 2;
    }

    // Stop before entering the reader when the path itself is invalid.
    try {
        std::error_code fsError;
        const std::filesystem::path inputFile(inpPath);
        if (!std::filesystem::exists(inputFile, fsError) ||
            !std::filesystem::is_regular_file(inputFile, fsError)) {
            std::cerr << "[main] input file does not exist or is not a regular file: "
                      << inpPath << "\n";
            return 4;
        } else if (std::filesystem::file_size(inputFile, fsError) == 0) {
            std::cerr << "[main] input file is empty: " << inpPath << "\n";
            return 5;
        }
    } catch (const std::exception& ex) {
        std::cerr << "[main] invalid input path: " << ex.what() << "\n";
        return 4;
    }

    // ---- Step 3: load and finalize the model --------------------------------
    auto ext = std::filesystem::path(inpPath).extension().string();
    for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    const bool weldInput = ext == ".asc" || ext == ".dat";
    const bool meshOnly = exportMeshOnly || weldInput;
    if (exportMeshOnly && !resultVtk) {
        std::cerr << "--mesh-only cannot be combined with -novtk\n";
        return 2;
    }
    if (meshOnly && (sysWeld || relaxHg || edgeSO3 || curvRate)) {
        std::cerr << "Mesh inspection cannot be combined with solver options\n";
        return 2;
    }
    DGFEM::FemModle model;
    DGFEM::SysWeld_Reader weldReader;
    if (!(weldInput ? model.loadModel(inpPath, weldReader) : model.loadFromInp(inpPath))) {
        std::cerr << "[main] failed to read input file: " << inpPath << "\n";
        return 1;
    }

    // Abaqus decks may be valid model fragments containing only material,
    // amplitude, interaction, or analysis definitions. The reader already
    // reports malformed files, so an empty mesh alone is not a read failure.

    // ---- Step 4: print what has been read ------------------------------------
    if (relaxHg || edgeSO3 || curvRate) {
        if (curvRate && !model.adaptCfg().empty()) {
            std::cerr << "-s4r-curvature requires a fixed mesh\n";
            return 6;
        }
        // 自适应换网格尚未实现松弛支路历史的回投，避免静默丢失历史。
        if (relaxHg && !model.adaptCfg().empty()) {
            std::cerr << "-hg-relax requires a fixed mesh\n";
            return 6;
        }
        for (auto* elem : model.elements()) {
            auto* shell = dynamic_cast<DGFEM::S4R*>(elem);
            if (!shell) continue;
            if (relaxHg) shell->enableRelaxHg();
            if (curvRate && shell->type()=="S4R") shell->enableCurvature();
            if (edgeSO3) shell->enableEdgeSO3();
        }
        if (relaxHg) std::cout << "S4R hourglass: integral relaxation\n";
        if (curvRate) std::cout << "S4R incremental curvature and finite drilling angle\n";
        if (edgeSO3) std::cout << "S4R edge rotation: SO(3)\n";
    }
    model.summary(std::cout);

    // ---- Step 5: VTK output, gated by the control variable -------------------
    // The file goes to the inp file's directory so the read can be verified
    // in place; name = <inp stem>_initial.vtk. Skipped entirely when the
    // control variable writeVtk is false (nothing is written then).
    const auto& inp = model.inputFilePath();
    const std::filesystem::path vtkDir = inp.parent_path();
    model.output().setOutputDir(vtkDir.string());
    model.output().enableFrames(resultVtk);
    if (exportMeshOnly || writeVtk) {

        const std::string vtkName = inp.stem().string() + "_initial.vtk";
        // Keep the verification file beside the input deck so that the INP
        // file and its generated VTK representation stay together.
        // Routed through the Output hierarchy: OutputManager -> VtkOutput.
        if (model.output().writeInitialMesh(model, vtkName)) {
            std::cout << "[main] VTK written: "
                      << (vtkDir / vtkName).string() << "\n";
        } else {
            std::cerr << "[main] VTK write failed\n";
            return 3;
        }

    }

    // ---- Step 6: enter the model's run entry point ---------------------------
    if (meshOnly) return 0;
    try {
        if (sysWeld) DGFEM::bindSysWeldSolvers(model);
        model.run();
    } catch (const std::exception& error) {
        std::cerr << "[main] model run failed: " << error.what() << "\n";
        return 6;
    }

    return 0;
}


