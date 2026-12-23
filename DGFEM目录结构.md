# DGFEM 项目目录结构

```text
DGFEM/
├─ Core/
│  ├─ Element.h / Element.cpp
│  ├─ Node.h / Node.cpp
│  ├─ Material.h / Material.cpp
│  ├─ Section.h
│  ├─ Part.h / Part.cpp
│  ├─ Assembly.h / Assembly.cpp
│  ├─ Instance.h / Instance.cpp
│  ├─ Step.h / Step.cpp
│  ├─ Solver.h / Solver.cpp
│  └─ Reader_KeyFile.h / Reader_KeyFile.cpp
│
├─ EngineModle/
│  └─ FEMModel/
│     ├─ Element/
│     │  ├─ Generic/
│     │  │  ├─ GenericElement.h / GenericElement.cpp
│     │  │  ├─ ElementFamilies.h
│     │  │  └─ SpecializedElements.h
│     │  │
│     │  ├─ Continuum/
│     │  │  └─ Solid/
│     │  │     ├─ 2D/          （含 CPEG 广义平面应变）
│     │  │     ├─ 3D/          （含 C3D15、C3D8I、C3D8IH）
│     │  │     ├─ Axisymmetric/
│     │  │     └─ Cylindrical/ （CCL12、CCL24）
│     │  │
│     │  ├─ Thermal/
│     │  │  ├─ ThermalElement.h
│     │  │  ├─ DC1D2.h / DC1D2.cpp
│     │  │  ├─ DC2D4.h / DC2D4.cpp
│     │  │  ├─ C3D8T.h / C3D8T.cpp
│     │  │  └─ CAX4RT.h / CAX4RT.cpp
│     │  │
│     │  ├─ Acoustic/
│     │  │  ├─ AcousticElement.h
│     │  │  ├─ AC1D2.h / AC1D2.cpp
│     │  │  ├─ AC3D8.h / AC3D8.cpp
│     │  │  └─ ACIN3D8.h / ACIN3D8.cpp
│     │  │
│     │  ├─ Electromagnetic/
│     │  │  ├─ ElectromagneticElement.h
│     │  │  ├─ EMC2D3.h / EMC2D3.cpp
│     │  │  ├─ EMC3D8.h / EMC3D8.cpp
│     │  │  └─ EC3D8R.h / EC3D8R.cpp
│     │  │
│     │  ├─ CoupledField/
│     │  │  ├─ CoupledFieldElement.h
│     │  │  ├─ C3D4E.h / C3D4E.cpp
│     │  │  ├─ C3D8P.h / C3D8P.cpp
│     │  │  ├─ C3D10H.h / C3D10H.cpp
│     │  │  ├─ CPE4H.h / CPE4H.cpp
│     │  │  └─ Q3D8、Q3D8R、QEC3D8
│     │  │
│     │  ├─ Structural/
│     │  │  ├─ Beam/           （含 PIPE31）
│     │  │  ├─ Membrane/       （M3D 系列）
│     │  │  ├─ Shell/          （含 SC6R、SC8R 连续体壳）
│     │  │  └─ Rod/
│     │  │
│     │  └─ Special/
│     │     ├─ SpecialElement.h / SpecialElement.cpp
│     │     ├─ Cohesive/
│     │     │  ├─ CohesiveElement.h / CohesiveElement.cpp
│     │     │  ├─ COH2D4.h / COH2D4.cpp
│     │     │  ├─ COH2D6.h / COH2D6.cpp
│     │     │  ├─ COH3D6.h / COH3D6.cpp
│     │     │  ├─ COH3D8.h / COH3D8.cpp
│     │     │  └─ COHAX4、COHAX4P
│     │     ├─ Connector/
│     │     │  └─ CONN3D2.h / CONN3D2.cpp
│     │     ├─ Spring/
│     │     │  ├─ SPRING1.h / SPRING1.cpp
│     │     │  ├─ SPRING2.h / SPRING2.cpp
│     │     │  └─ SPRINGA.h / SPRINGA.cpp
│     │     ├─ Rigid/
│     │     │  ├─ R3D3.h / R3D3.cpp
│     │     │  └─ R3D4.h / R3D4.cpp
│     │     └─ Mass/
│     │        ├─ MASS.h / MASS.cpp
│     │        └─ ROTARYI.h / ROTARYI.cpp
│     │
│     ├─ Materials/
│     ├─ Boundary/
│     ├─ section/
│     ├─ tool/
│     ├─ AdaptiveMesh/
│     ├─ FemModle.h
│     └─ FemModle.cpp
│
├─ Reader/
│  ├─ Reader.h / Reader.cpp
│  └─ Abaqus_Reader.h / Abaqus_Reader.cpp
│
├─ Solvers/
│  ├─ Static/
│  ├─ ExplicitDynamics/
│  ├─ Buckle/
│  ├─ CoupledThermalElectrical/
│  ├─ CoupledTemperatureDisplacement/
│  ├─ Frequency/
│  ├─ HeatTransfer/
│  ├─ Geostatic/
│  ├─ Magnetostatic/
│  ├─ Electromagnetic/
│  ├─ Soils/
│  ├─ Visco/
│  ├─ SysWeld/
│  │  ├─ SysWeldSolver.h / SysWeldSolver.cpp
│  │  └─ SteadyStateDynamicsSolver.h / SteadyStateDynamicsSolver.cpp
│  ├─ Generic/
│  ├─ SolverFactory.h / SolverFactory.cpp
│  └─ Solvers.h
│
├─ Output/
├─ IO/
├─ doing/
├─ CMakeLists.txt
├─ CMakePresets.json
└─ CMakeSettings.json
```

## 继承关系

```text
Element
└─ GenericElement
   ├─ ThermalElement
   ├─ AcousticElement
   ├─ ElectromagneticElement
   └─ CoupledFieldElement

Element
├─ Solid elements
├─ Structural elements
│  ├─ BeamElement
│  ├─ ShellElement
│  └─ RodElement
└─ SpecialElement
   ├─ CohesiveElement
   ├─ ConnectorElement
   ├─ Spring elements
   ├─ Rigid elements
   └─ Mass elements
```

所有单元均位于 `EngineModle/FEMModel/Element` 下。`Core/Element` 保留公共单元接口和生命周期管理，具体单元实现按物理类型和结构类型分类保存。
