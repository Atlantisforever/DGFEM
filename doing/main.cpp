// ============================================================================
// DGFEM main - program entry
//
// Pipeline (model and DOF preparation):
//   1. Print the startup banner
//   2. Get the inp file path (command line or interactive prompt)
//   3. Load the Abaqus keyword (.inp) file into a FemModle (reader + factory)
//   4. Print the model summary (what has been parsed and assembled)
//   5. Write the initial mesh as a VTK file (gated by one control variable)
//   6. Prepare DOFs through the model's run entry point
//
// Command line:
//   DGFEM <file.inp> [-novtk | -vtk]
//     argv[1] = input Abaqus keyword file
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
    // VTK output is opt-in. This prevents accidental files during ordinary
    // input validation and batch tests.
    // VS launch configurations often provide only the input path. Enable
    // mesh verification by default, while -novtk remains an explicit opt-out
    // for batch input-only tests.
    bool writeVtk = false;
    std::string inpPath;
    std::string vtkArg ;

    // argv[1] is always interpreted as the input file when it exists.
    if (argc > 1) {
        inpPath = argv[1];
    }

    // argv[2] controls VTK output. Unknown flags are reported but do not
    // change the safe default (no VTK file).
    if (argc > 2) {
        vtkArg = argv[2];
        if (vtkArg == "-vtk" || vtkArg == "--vtk") {
            writeVtk = true;
        } else if (vtkArg != "-novtk" && vtkArg != "--no-vtk") {
            std::cerr << "Unknown VTK flag: " << vtkArg
                      << " (use -vtk or -novtk)\n";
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

    // ---- Step 3: load the Abaqus keyword file into the model -----------------
    // The reader (inheritance chain: Reader -> Reader_KeyFile -> Abaqus_Reader)
    // parses the keywords and fills the FemModle through the factories.
    DGFEM::FemModle model;
    if (!model.loadFromInp(inpPath)) {
        std::cerr << "[main] failed to read input file: " << inpPath << "\n";
        return 1;
    }

    // Abaqus decks may be valid model fragments containing only material,
    // amplitude, interaction, or analysis definitions. The reader already
    // reports malformed files, so an empty mesh alone is not a read failure.

    // ---- Step 4: print what has been read ------------------------------------
    model.summary(std::cout);

    // ---- Step 5: VTK output, gated by the control variable -------------------
    // The file goes to the inp file's directory so the read can be verified
    // in place; name = <inp stem>_initial.vtk. Skipped entirely when the
    // control variable writeVtk is false (nothing is written then).
    if (writeVtk) {

        const auto& inp = model.inputFilePath();
        const std::string vtkName = inp.stem().string() + "_initial.vtk";
        // Keep the verification file beside the input deck so that the INP
        // file and its generated VTK representation stay together.
        const std::filesystem::path vtkDir = inp.parent_path();
        model.output().setOutputDir(vtkDir.string());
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
    try {
        model.run();
    } catch (const std::exception& error) {
        std::cerr << "[main] model run failed: " << error.what() << "\n";
        return 6;
    }

    return 0;
}


