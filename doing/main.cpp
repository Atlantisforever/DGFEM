// ============================================================================
// DGFEM main - program entry
//
// Pipeline (phase 2: model building only, no solving):
//   1. Print the startup banner
//   2. Get the inp file path (command line or interactive prompt)
//   3. Load the Abaqus keyword (.inp) file into a FemModle (reader + factory)
//   4. Print the model summary (what has been parsed and assembled)
//   5. Write the initial mesh as a VTK file (gated by one control variable)
//   6. Run the finite element computation (solver stage, currently a stub)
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
//   future: non-zero codes from the solver stage once it is wired in
// ============================================================================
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

// Remember the console's current text color so it can be restored on exit.
void captureConsoleColor() {
    CONSOLE_SCREEN_BUFFER_INFO info;
    if (GetConsoleScreenBufferInfo(GetStdHandle(STD_OUTPUT_HANDLE), &info)) {
        g_consoleAttr = info.wAttributes;
    }
}

// Switch the console text color.
// A safe no-op when stdout is redirected to a file (keeps captured logs clean).
void setConsoleColor(WORD attr) {
    SetConsoleTextAttribute(GetStdHandle(STD_OUTPUT_HANDLE), attr);
}
#endif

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

// ---------------------------------------------------------------------------
// Run the finite element computation (solver stage).
//
// Placeholder for now - the solver is not wired in yet. When implemented,
// this function must follow the same contract as every other stage:
// return 0 on success (converged / completed) and a non-zero error code
// on failure, so main can report the computation result through exitCode.
// ---------------------------------------------------------------------------
int runComputation(DGFEM::FemModle& model) {
    (void)model;  // unused until the solver stage lands
    std::cout << "[main] computation stage: not implemented yet - skipped\n";
    return 0;
}

} // namespace

// ============================================================================
// main
//
// Single-exit style: every failing step only records an exit code, the
// following steps are skipped, and main returns the code once at the end.
// ============================================================================
int main(int argc, char** argv) {
    // Final exit code (0 = success, 1/2/3 = see file header), returned once
    // at the single exit point below.
    int exitCode = 0;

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
    bool writeVtk = false;
    std::string inpPath;

    // argv[1] is always interpreted as the input file when it exists.
    if (argc > 1) {
        inpPath = argv[1];
    }

    // argv[2] controls VTK output. Unknown flags are reported but do not
    // change the safe default (no VTK file).
    if (argc > 2) {
        const std::string vtkArg = argv[2];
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
        exitCode = 2;                       // cannot continue without an inp path
    }

    // Stop before entering the reader when the path itself is invalid.
    if (exitCode == 0) {
        std::error_code fsError;
        const std::filesystem::path inputFile(inpPath);
        if (!std::filesystem::exists(inputFile, fsError) ||
            !std::filesystem::is_regular_file(inputFile, fsError)) {
            std::cerr << "[main] input file does not exist or is not a regular file: "
                      << inpPath << "\n";
            exitCode = 4;
        } else if (std::filesystem::file_size(inputFile, fsError) == 0) {
            std::cerr << "[main] input file is empty: " << inpPath << "\n";
            exitCode = 5;
        }
    }

    // ---- Step 3: load the Abaqus keyword file into the model -----------------
    // The reader (inheritance chain: Reader -> Reader_KeyFile -> Abaqus_Reader)
    // parses the keywords and fills the FemModle through the factories.
    DGFEM::FemModle model;
    if (exitCode == 0 && !model.loadFromInp(inpPath)) {
        std::cerr << "[main] failed to read input file: " << inpPath << "\n";
        exitCode = 1;
    }

    // A syntactically non-empty file must still produce model content.
    if (exitCode == 0 && model.numNodes() == 0 && model.numElements() == 0) {
        std::cerr << "[main] input file was read but contains no nodes or elements: "
                  << inpPath << "\n";
        exitCode = 5;
    }

    // ---- Step 4: print what has been read ------------------------------------
    if (exitCode == 0) {
        model.summary(std::cout);
    }

    // ---- Step 5: VTK output, gated by the control variable -------------------
    // The file goes to the inp file's directory so the read can be verified
    // in place; name = <inp stem>_initial.vtk. Skipped entirely when the
    // control variable writeVtk is false (nothing is written then).
    if (exitCode == 0 && writeVtk) {

        const std::filesystem::path inp = std::filesystem::absolute(inpPath);
        const std::string vtkName = inp.stem().string() + "_initial.vtk";
        model.output().setOutputDir(inp.parent_path().string());
        // Routed through the Output hierarchy: OutputManager -> VtkOutput.
        if (model.output().writeInitialMesh(model, vtkName)) {
            std::cout << "[main] VTK written: "
                      << (inp.parent_path() / vtkName).string() << "\n";
        } else {
            std::cerr << "[main] VTK write failed\n";
            exitCode = 3;
        }

    }

    // ---- Step 6: run the computation (solver stage, currently a stub) ---------
    // Runs only when every earlier stage succeeded; its return value decides
    // whether the whole job reports success.
    if (exitCode == 0) {
        exitCode = runComputation(model);
    }

    // ---- restore the console's default color ----------------------------------
#ifdef _WIN32
    setConsoleColor(g_consoleAttr);
#endif

    // ---- single exit point: every path ends here ------------------------------
    return exitCode;
}
