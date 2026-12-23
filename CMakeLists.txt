cmake_minimum_required(VERSION 3.20)

# CMake 3.25+ must use CMP0141 before project() to emit matching MSVC PDBs.
if(POLICY CMP0141)
    cmake_policy(SET CMP0141 NEW)
    set(CMAKE_MSVC_DEBUG_INFORMATION_FORMAT
        "$<$<CONFIG:Debug,RelWithDebInfo>:ProgramDatabase>")
endif()

project(DGFEM LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC" AND CMAKE_GENERATOR MATCHES "^Ninja")
    # Ninja compares the localized /showIncludes prefix byte for byte.
    # Read the compiler output without console-code-page conversion.
    set(include_probe "${CMAKE_BINARY_DIR}/CMakeFiles/DgfemIncludes")
    file(MAKE_DIRECTORY "${include_probe}")
    file(WRITE "${include_probe}/dgfem_dep_probe.h" "\n")
    file(WRITE "${include_probe}/probe.cpp" "#include \"dgfem_dep_probe.h\"\n")
    execute_process(
        COMMAND "${CMAKE_CXX_COMPILER}" /nologo /utf-8 /showIncludes /Zs probe.cpp
        WORKING_DIRECTORY "${include_probe}"
        OUTPUT_VARIABLE include_output
        RESULT_VARIABLE include_result
        ENCODING NONE
    )
    if(include_result EQUAL 0 AND include_output MATCHES
       "(^|\n)([^\r\n]*[ \t])[A-Za-z]:[^\r\n]*dgfem_dep_probe\\.h")
        set(CMAKE_CL_SHOWINCLUDES_PREFIX "${CMAKE_MATCH_2}")
    endif()
endif()

if(MSVC)
    add_compile_options(/utf-8 /EHsc)
    add_link_options("$<$<CONFIG:Debug>:/DEBUG>")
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
    Core/DofManager.cpp
    Core/Material.cpp
    Core/Heat.cpp
    Core/OutputFilter.cpp
    Core/ButterworthFilter.cpp
    Core/ChebyshevFilter.cpp
    Core/OutputOperatorFilter.cpp
    Core/MassScaling.cpp
    Core/MassScaleManager.cpp
    Core/FixedMassScaling.cpp
    Core/BulkViscosity.cpp
    EngineModle/FEMModel/Interaction/InteractionObjects.cpp
    Core/Solver.cpp
    Core/Reader_KeyFile.cpp
    EngineModle/FEMModel/Materials/MaterialType/ElasticMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialFactory.cpp
    EngineModle/FEMModel/Materials/MaterialType/PlasticMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/ThermoViscoplasticMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/HyperelasticMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/HenckyHyperelasticMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/NeoHookeanMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/MooneyRivlinMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/OgdenMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/SuperelasticMaterial.cpp
    EngineModle/FEMModel/Materials/IntegrationPointState/SuperelasticMaterialPointState.cpp
    EngineModle/FEMModel/Materials/MaterialType/FluidMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/ViscoelasticMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/CreepMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/DamageMaterial.cpp
    EngineModle/FEMModel/Materials/MaterialType/UserMaterial.cpp
    Core/MaterialPointState.cpp
    "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS4.cpp"
    EngineModle/FEMModel/Element/Structural/Shell/ShellElement.cpp
    EngineModle/FEMModel/Element/Structural/Shell/S3R.cpp
    EngineModle/FEMModel/Element/Structural/Shell/S4R.cpp
    EngineModle/FEMModel/Element/Thermal/DC1D2.cpp
    EngineModle/FEMModel/Element/Thermal/DC2D4.cpp
    EngineModle/FEMModel/Element/Thermal/C3D8T.cpp
    EngineModle/FEMModel/Element/Thermal/CAX4RT.cpp
    EngineModle/FEMModel/Element/Electromagnetic/EMC2D3.cpp
    EngineModle/FEMModel/Element/Electromagnetic/EMC3D8.cpp
    EngineModle/FEMModel/Element/Electromagnetic/EC3D8R.cpp
    EngineModle/FEMModel/Element/CoupledField/C3D4E.cpp
    EngineModle/FEMModel/Element/CoupledField/C3D8P.cpp
    EngineModle/FEMModel/Element/CoupledField/C3D10H.cpp
    EngineModle/FEMModel/Element/CoupledField/CPE4H.cpp
    EngineModle/FEMModel/Element/Acoustic/AC1D2.cpp
    EngineModle/FEMModel/Element/Acoustic/AC3D8.cpp
    EngineModle/FEMModel/Element/Acoustic/ACIN3D8.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D8.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D2.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D6.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D6N.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D8N.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D12M.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D12MN.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D18.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D18N.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D6T.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D6TN.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D8T.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GK3D8TN.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GKPE4.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GKPE6.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GKPS4.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GKPS4N.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GKPS6.cpp
    EngineModle/FEMModel/Element/Special/Gasket/GKPS6N.cpp
    EngineModle/FEMModel/Element/Generic/GenericElement.cpp
    "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS3.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS6.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPS8.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPE3.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPE4.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPE6.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/2D/CPE8.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/Axisymmetric/CAX3.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/Axisymmetric/CAX4.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/Axisymmetric/CAX6.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/Axisymmetric/CAX8.cpp"
    "EngineModle/FEMModel/Element/Structural/Rod/T2D2.cpp"
    "EngineModle/FEMModel/Element/Structural/Rod/T2D3.cpp"
    "EngineModle/FEMModel/Element/Structural/Rod/T3D2.cpp"
    "EngineModle/FEMModel/Element/Structural/Rod/T3D3.cpp"
    "EngineModle/FEMModel/Element/Structural/Shell/S3.cpp"
    "EngineModle/FEMModel/Element/Structural/Shell/S4.cpp"
    "EngineModle/FEMModel/Element/Structural/Shell/S6.cpp"
    "EngineModle/FEMModel/Element/Structural/Shell/S8.cpp"
    "EngineModle/FEMModel/Element/Structural/Beam/B21.cpp"
    "EngineModle/FEMModel/Element/Structural/Beam/B22.cpp"
    "EngineModle/FEMModel/Element/Structural/Beam/B31.cpp"
    "EngineModle/FEMModel/Element/Structural/Beam/B32.cpp"
    "EngineModle/FEMModel/Element/Special/Cohesive/COH2D4.cpp"
    "EngineModle/FEMModel/Element/Special/Cohesive/COH2D6.cpp"
    "EngineModle/FEMModel/Element/Special/Cohesive/COH3D6.cpp"
    "EngineModle/FEMModel/Element/Special/Connector/CONN3D2.cpp"
    "EngineModle/FEMModel/Element/Special/Mass/MASS.cpp"
    "EngineModle/FEMModel/Element/Special/Mass/ROTARYI.cpp"
    "EngineModle/FEMModel/Element/Special/Spring/SPRING1.cpp"
    "EngineModle/FEMModel/Element/Special/Spring/SPRING2.cpp"
    "EngineModle/FEMModel/Element/Special/Spring/SPRINGA.cpp"
    "EngineModle/FEMModel/Element/Special/Rigid/R3D3.cpp"
    "EngineModle/FEMModel/Element/Special/Rigid/R3D4.cpp"
    "EngineModle/FEMModel/Element/Structural/Rod/RodElement.cpp"
    EngineModle/FEMModel/Element/Structural/Beam/BeamElement.cpp
    "EngineModle/FEMModel/Element/Special/SpecialElement.cpp"
    "EngineModle/FEMModel/Element/Special/Cohesive/CohesiveElement.cpp"
    "EngineModle/FEMModel/Element/Special/Cohesive/COH3D8.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D4.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D10.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/Solid3DElement.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D5.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D6.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D8.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D8R.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D8RT.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D4T.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D20.cpp"
    "EngineModle/FEMModel/Element/Continuum/Solid/3D/C3D20R.cpp"
    "EngineModle/FEMModel/Element/Structural/Shell/S8R.cpp"
    "EngineModle/FEMModel/Element/Structural/Beam/B33.cpp"

    EngineModle/FEMModel/Boundary/BoundaryCondition.cpp
    EngineModle/FEMModel/Boundary/Load.cpp
    Output/Output.cpp
    Output/VtkOutput.cpp
    Output/AbaqusOutput.cpp
    Output/ExplicitStatus.cpp
    Output/FieldOutputSchedule.cpp
    Output/OutputManager.cpp
    Solvers/ExplicitDynamics/ExplicitSolver.cpp
    Solvers/Static/StaticSolver.cpp
    Solvers/Generic/GenericSolver.cpp
    Solvers/Buckle/BuckleSolver.cpp
    Solvers/Visco/ViscoSolver.cpp
    Solvers/Soils/SoilsSolver.cpp
    Solvers/Electromagnetic/ElectromagneticSolver.cpp
    Solvers/Magnetostatic/MagnetostaticSolver.cpp
    Solvers/Geostatic/GeostaticSolver.cpp
    Solvers/HeatTransfer/HeatTransferSolver.cpp
    Solvers/Frequency/FrequencySolver.cpp
    Solvers/CoupledTemperatureDisplacement/CoupledTemperatureDisplacementSolver.cpp
    Solvers/SysWeld/SysWeldSolver.cpp
    Solvers/SysWeld/SteadyStateDynamicsSolver.cpp
    Solvers/CoupledThermalElectrical/CoupledThermalElectricalSolver.cpp
    Solvers/SolverFactory.cpp
    Reader/Abaqus_Reader.cpp
    Reader/SysWeld_Reader.cpp
    Reader/Reader.cpp
    EngineModle/FEMModel/FemModle.cpp
    EngineModle/FEMModel/AdaptiveMesh/AdaptiveMesh.cpp
    EngineModle/FEMModel/AdaptiveMesh/ShellConstraints.cpp
)

file(GLOB INTERACTION_SOURCES CONFIGURE_DEPENDS
    "EngineModle/FEMModel/Interaction/*.cpp"
    "EngineModle/FEMModel/Interaction/Contact/*.cpp"
    "EngineModle/FEMModel/Interaction/Binding/*.cpp")
target_sources(DGFEM PRIVATE ${INTERACTION_SOURCES})

# Visual Studio CMake target debugging defaults. These properties apply when
# the startup item is shown as "DGFEM.exe - windows-x64-debug" and ensure the
# same input path and VTK switch reach main(argc, argv).
set_target_properties(DGFEM PROPERTIES
    VS_DEBUGGER_WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
    VS_DEBUGGER_COMMAND_ARGUMENTS
        "\"D:/Fem_Modle/DGFEM/phase4_all_element_types.inp\" -vtk"
)

target_include_directories(DGFEM PRIVATE
    Core Reader Output Solvers .
    EngineModle/FEMModel
    EngineModle/FEMModel/AdaptiveMesh
    EngineModle/FEMModel/Boundary
    EngineModle/FEMModel/Element/Continuum/Solid
    EngineModle/FEMModel/Materials/MaterialType
    EngineModle/FEMModel/section
    EngineModle/FEMModel/tool/set
    EngineModle/FEMModel/tool/Amplitude
)

option(DGFEM_BUILD_NODAL_THICKNESS_TESTS
    "Build focused Abaqus nodal-thickness regression tests" OFF)
if(DGFEM_BUILD_NODAL_THICKNESS_TESTS)
    enable_testing()
    get_target_property(DGFEM_TEST_SOURCES DGFEM SOURCES)
    list(REMOVE_ITEM DGFEM_TEST_SOURCES "doing/main.cpp")
    get_target_property(DGFEM_INCLUDE_DIRS DGFEM INCLUDE_DIRECTORIES)

    # Keep the test executable independent of the application entry point while
    # reusing the same production translation units and compile configuration.
    add_executable(DGFEMNodalThicknessTests
        tests/NodalThickness.cpp
        ${DGFEM_TEST_SOURCES}
    )
    target_include_directories(DGFEMNodalThicknessTests PRIVATE ${DGFEM_INCLUDE_DIRS})
    add_test(NAME DGFEM.NodalThickness COMMAND DGFEMNodalThicknessTests)
endif()

option(DGFEM_BUILD_THERMAL_TESTS "Build thermal solid verification driver" OFF)
if(DGFEM_BUILD_THERMAL_TESTS)
    get_target_property(DGFEM_HEAT_SOURCES DGFEM SOURCES)
    list(REMOVE_ITEM DGFEM_HEAT_SOURCES "doing/main.cpp")
    get_target_property(DGFEM_HEAT_INCLUDE DGFEM INCLUDE_DIRECTORIES)
    # 测试驱动共用生产代码，避免重复编译整个单元库。
    add_library(DGFEMHeatCore OBJECT ${DGFEM_HEAT_SOURCES})
    target_include_directories(DGFEMHeatCore PUBLIC ${DGFEM_HEAT_INCLUDE})
    add_executable(DGFEMThermalTests tests/ThermalSolids.cpp)
    add_executable(DGFEMCoupledTests tests/CoupledSolids.cpp)
    add_executable(DGFEMJohnsonCookReport tests/JohnsonCookReport.cpp)
    add_executable(DGFEMRigidTests tests/RigidSolids.cpp)
    foreach(driver DGFEMThermalTests DGFEMCoupledTests DGFEMJohnsonCookReport DGFEMRigidTests)
        target_link_libraries(${driver} PRIVATE DGFEMHeatCore)
    endforeach()
endif()

option(DGFEM_BUILD_DOF_LAYOUT_TESTS
    "Build focused Abaqus DOF-layout and numbering regression tests" OFF)
if(DGFEM_BUILD_DOF_LAYOUT_TESTS)
    enable_testing()
    get_target_property(DGFEM_DOF_TEST_SOURCES DGFEM SOURCES)
    list(REMOVE_ITEM DGFEM_DOF_TEST_SOURCES "doing/main.cpp")
    get_target_property(DGFEM_DOF_INCLUDE_DIRS DGFEM INCLUDE_DIRECTORIES)

    add_executable(DGFEMDofManagerTests
        tests/DofManagerFields.cpp
        ${DGFEM_DOF_TEST_SOURCES}
    )
    target_include_directories(DGFEMDofManagerTests PRIVATE ${DGFEM_DOF_INCLUDE_DIRS})
    add_test(NAME DGFEM.DofManagerFields COMMAND DGFEMDofManagerTests)
endif()

option(DGFEM_BUILD_SUPERELASTIC_TESTS
    "Build Abaqus superelastic material parsing regression tests" OFF)
if(DGFEM_BUILD_SUPERELASTIC_TESTS)
    enable_testing()
    get_target_property(DGFEM_SUPERELASTIC_TEST_SOURCES DGFEM SOURCES)
    list(REMOVE_ITEM DGFEM_SUPERELASTIC_TEST_SOURCES "doing/main.cpp")
    get_target_property(DGFEM_SUPERELASTIC_INCLUDE_DIRS DGFEM INCLUDE_DIRECTORIES)

    add_executable(DGFEMSuperelasticTests
        tests/SuperelasticMaterialRead.cpp
        ${DGFEM_SUPERELASTIC_TEST_SOURCES}
    )
    target_include_directories(DGFEMSuperelasticTests PRIVATE ${DGFEM_SUPERELASTIC_INCLUDE_DIRS})
    add_test(NAME DGFEM.SuperelasticMaterialRead COMMAND DGFEMSuperelasticTests)
endif()

option(DGFEM_BUILD_S4R_VERIFICATION "Build the S4R explicit INP and CSV verification driver" OFF)
if(DGFEM_BUILD_S4R_VERIFICATION)
    get_target_property(DGFEM_S4R_SOURCES DGFEM SOURCES)
    get_target_property(DGFEM_S4R_INCLUDE_DIRS DGFEM INCLUDE_DIRECTORIES)
    list(REMOVE_ITEM DGFEM_S4R_SOURCES "doing/main.cpp")
    add_executable(DGFEMS4RVerification tests/S4RVerification.cpp ${DGFEM_S4R_SOURCES})
    target_include_directories(DGFEMS4RVerification PRIVATE ${DGFEM_S4R_INCLUDE_DIRS})
    enable_testing()
    add_executable(DGFEMShellKin tests/ShellKinematics.cpp ${DGFEM_S4R_SOURCES})
    target_include_directories(DGFEMShellKin PRIVATE ${DGFEM_S4R_INCLUDE_DIRS})
    add_test(NAME DGFEM.ShellKinematics COMMAND DGFEMShellKin)
endif()





