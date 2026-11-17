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
    "EngineModle/FEMModel/tool/set/Set.cpp"
    "EngineModle/FEMModel/tool/Amplitude/Amplitude.cpp"
    "EngineModle/FEMModel/tool/Amplitude/TabularAmplitude.cpp"
    "EngineModle/FEMModel/tool/Amplitude/EquallySpacedAmplitude.cpp"
    "EngineModle/FEMModel/tool/Amplitude/SmoothStepAmplitude.cpp"
    "EngineModle/FEMModel/tool/Amplitude/PeriodicAmplitude.cpp"
    "EngineModle/FEMModel/tool/Amplitude/ModulatedAmplitude.cpp"
    "EngineModle/FEMModel/tool/Amplitude/DecayAmplitude.cpp"
    "EngineModle/FEMModel/tool/Amplitude/SolutionDependentAmplitude.cpp"
    "EngineModle/FEMModel/tool/Amplitude/AmplitudeFactory.cpp"
    "EngineModle/FEMModel/section/SolidSection.cpp"
    "EngineModle/FEMModel/section/ShellSection.cpp"
    "EngineModle/FEMModel/section/BeamSection.cpp"
    Core/Part.cpp
    Core/Assembly.cpp
    Core/Instance.cpp
    Core/Contact.cpp
    Core/TimeControl.cpp
    Core/Step.cpp
    Core/Material.cpp
    Core/Solver.cpp
    Core/Reader_KeyFile.cpp
    EngineModle/FEMModel/Materials/MaterialType/ElasticMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/PlasticMaterial.cpp
    Core/MaterialPointState.cpp
    "EngineModle/FEMModel/Element/Solid/2D/CPS4.cpp"
    EngineModle/FEMModel/Element/Structure/Shell/ShellElement.cpp
    EngineModle/FEMModel/Element/Structure/Shell/S4R.cpp
    EngineModle/FEMModel/Element/Generic/GenericElement.cpp
    EngineModle/FEMModel/Element/Structure/Beam/BeamElement.cpp
    "EngineModle/FEMModel/Element/SpecialElement/SpecialElement.cpp"
    "EngineModle/FEMModel/Element/SpecialElement/CohesiveElement.cpp"
    "EngineModle/FEMModel/Element/SpecialElement/COH3D8.cpp"
    "EngineModle/FEMModel/Element/Solid/3D/C3D4.cpp"
    "EngineModle/FEMModel/Element/Solid/3D/C3D10.cpp"
    "EngineModle/FEMModel/Element/Structure/Shell/S8R.cpp"
    "EngineModle/FEMModel/Element/Structure/Beam/B33.cpp"

    EngineModle/FEMModel/Boundary/BoundaryCondition.cpp
    EngineModle/FEMModel/Boundary/Load.cpp
    Output/Output.cpp
    Output/VtkOutput.cpp
    Output/AbaqusOutput.cpp
    Output/OutputManager.cpp
    Solvers/Explicit/ExplicitSolver.cpp
    Solvers/Static/StaticSolver.cpp
    Solvers/SolverFactory.cpp
    Reader/Abaqus_Reader.cpp
    Reader/Reader.cpp
    EngineModle/FEMModel/FemModle.cpp
    EngineModle/FEMModel/AdaptiveMesh/AdaptiveMesh.cpp
)

target_include_directories(DGFEM PRIVATE
    Core Reader Output Solvers .
    EngineModle/FEMModel
    EngineModle/FEMModel/AdaptiveMesh
    EngineModle/FEMModel/Boundary
    EngineModle/FEMModel/Element/Solid
    EngineModle/FEMModel/Materials/MaterialType
    EngineModle/FEMModel/section
    EngineModle/FEMModel/tool/set
    EngineModle/FEMModel/tool/Amplitude
)
