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

    std::string inpPath;
    if (argc >= 2) {
        inpPath = argv[1];
    }
    else {
        std::cout << "Enter the keyword file path: ";
        std::getline(std::cin, inpPath);
    }
    if (inpPath.empty()) {
        std::cerr << "No .inp file path provided.\n";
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
