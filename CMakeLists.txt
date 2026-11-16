cmake_minimum_required(VERSION 3.20)
project(DGFEM LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(MSVC)
    add_compile_options(/utf-8)
endif()

add_executable(DGFEM
    doing/main.cpp
    Core/Node.cpp
    Core/Element.cpp
    Core/Set.cpp
    Core/Section.cpp
    Core/Part.cpp
    Core/Assembly.cpp
    Core/Contact.cpp
    Core/TimeControl.cpp
    Core/Step.cpp
    Core/Material.cpp
    Core/Solver.cpp
    Core/Reader_KeyFile.cpp
    Materials/MaterialType/ElasticMaterial.cpp
    Materials/IntegrationPointState/MaterialPointState.cpp
    Element/Solid/2D/Q4.cpp
    Boundary/BoundaryCondition.cpp
    Boundary/Load.cpp
    Output/OutputManager.cpp
    Solvers/Explicit/ExplicitSolver.cpp
    Solvers/Static/StaticSolver.cpp
    Solvers/SolverFactory.cpp
    Reader/Abaqus_Reader.cpp
    EngineModle/FEMModel/FemModle.cpp
    AdaptiveMesh/AdaptiveMesh.cpp
)

target_include_directories(DGFEM PRIVATE Core AdaptiveMesh Reader . EngineModle/FEMModel)

# ---------------------------------------------------------------------------
# 拓扑/数据布局一致性自检：验证指针 Vector、双向绑定、SoA 视图与质量口径
# 运行：DGFEM_layout_check.exe（全部通过返回 0）
# ---------------------------------------------------------------------------
add_executable(DGFEM_layout_check
    tests/layout_check.cpp
    Core/Node.cpp
    Core/Element.cpp
    Core/Set.cpp
    Core/Section.cpp
    Core/Part.cpp
    Core/Assembly.cpp
    Core/Contact.cpp
    Core/TimeControl.cpp
    Core/Step.cpp
    Core/Material.cpp
    Core/Solver.cpp
    Core/Reader_KeyFile.cpp
    Materials/MaterialType/ElasticMaterial.cpp
    Materials/IntegrationPointState/MaterialPointState.cpp
    Element/Solid/2D/Q4.cpp
    Boundary/BoundaryCondition.cpp
    Boundary/Load.cpp
    Output/OutputManager.cpp
    Solvers/Explicit/ExplicitSolver.cpp
    Solvers/Static/StaticSolver.cpp
    Solvers/SolverFactory.cpp
    Reader/Abaqus_Reader.cpp
    EngineModle/FEMModel/FemModle.cpp
)

target_include_directories(DGFEM_layout_check PRIVATE Core Reader Output Solvers . EngineModle/FEMModel)
