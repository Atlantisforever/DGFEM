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

        DGFEM::FemModle app;

    // ---------- 阶段二验收：从 DOS 命令行读取 Abaqus inp ----------
    std::cout << "\n===== [Stage 2] parse Abaqus inp =====\n";
    std::string inpPath;
    if (argc >= 2) {
        inpPath = argv[1];
    } else {
        std::cout << "请输入 Abaqus .inp 文件路径: ";
        std::getline(std::cin, inpPath);
    }
    if (inpPath.empty()) {
        std::cerr << "未输入 .inp 文件路径。\n";
        return 2;
    }
    {
        DGFEM::FemModle app;
        /*if (!app.loadFromInp(inpPath)) {
            std::cerr << "failed to read inp: " << inpPath << "\n";
            return 1;
        }*/
        
        // Step -> 求解器选择（阶段三实现真实求解）
        /*app.run();*/
    }

    return 0;
}
