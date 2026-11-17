#include <iostream>
#include <filesystem>
#include <string>

#include "../EngineModle/FEMModel/FemModle.h"

int main(int argc, char** argv) {
    std::cout << R"(
 ____   ____  _____ _____ __  __
|  _ \ / ___||  ___| ____|  \/  |
| | | | |  _ | |_  |  _| | |\/| |
| |_| | |_| ||  _| | |___| |  | |
|____/ \____||_|   |_____|_|  |_|
 )";
    std::cout << std::endl;
    std::cout << "                    by TJAtlantis" << std::endl;

    std::string inpPath;
    if (argc >= 2) {
        inpPath = argv[1];
    } else {
        std::cout << "Enter the keyword file path: ";
        std::getline(std::cin, inpPath);
    }
    if (inpPath.empty()) {
        std::cerr << "No .inp file path provided.\n";
        return 2;
    }

    DGFEM::FemModle model;
    if (!model.loadFromInp(inpPath)) {
        std::cerr << "Failed to read inp: " << inpPath << "\n";
        return 1;
    }

    model.summary(std::cout);

    // VTK 输出到 inp 所在目录（便于就地检验读取是否正确）
    std::filesystem::path outDir;
    if (argc >= 3) {
        outDir = argv[2];
    } else {
        std::error_code ec;
        auto abs = std::filesystem::absolute(inpPath, ec);
        outDir = abs.parent_path();
    }
    model.output().setOutputDir(outDir.string());
    const std::string vtkName =
        std::filesystem::path(inpPath).stem().string() + "_initial.vtk";
    if (model.output().writeInitialMesh(model, vtkName)) {
        std::cout << "[main] VTK written: " << (outDir / vtkName).string() << "\n";
    } else {
        std::cerr << "[main] VTK write failed\n";
        return 3;
    }

    return 0;
}
