#include <iostream>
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

    // ---------- 阶段一验收：内存中创建二维模型并输出摘要 + VTK 初始网格 ----------
    std::cout << "\n===== [Stage 1] in-memory demo plate =====\n";
    {
        DGFEM::FemModle app;
        app.buildDemoPlate(4, 2, 2.0, 1.0);
        app.summary(std::cout);
        if (app.output().writeInitialMesh(app, "demo_plate_initial.vtk"))
            std::cout << "VTK initial mesh written: out/vtk/demo_plate_initial.vtk\n";
    }

    // ---------- 阶段二验收：读取 Abaqus inp ----------
    std::cout << "\n===== [Stage 2] parse Abaqus inp =====\n";
    const std::string inpPath =
        (argc > 1) ? argv[1] : "tests/inp/plate_explicit.inp";
    {
        DGFEM::FemModle app;
        if (!app.loadFromInp(inpPath)) {
            std::cerr << "failed to read inp: " << inpPath << "\n";
            return 1;
        }
        app.summary(std::cout);
        if (app.output().writeInitialMesh(app, "inp_plate_initial.vtk"))
            std::cout << "VTK initial mesh written: out/vtk/inp_plate_initial.vtk\n";

        // Step -> 求解器选择（阶段三实现真实求解）
        app.run();
    }

    return 0;
}
