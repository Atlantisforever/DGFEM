#pragma once

// 幅值曲线模块聚合头：Amplitude（基类）+ 七种 DEFINITION 派生类 + 工厂
// 支持 Abaqus 2016 关键字手册 ch01abk10 中除 BUBBLE/USER/ACTUATOR 外的全部定义
#include "Amplitude.h"
#include "TabularAmplitude.h"
#include "EquallySpacedAmplitude.h"
#include "SmoothStepAmplitude.h"
#include "PeriodicAmplitude.h"
#include "ModulatedAmplitude.h"
#include "DecayAmplitude.h"
#include "SolutionDependentAmplitude.h"
#include "AmplitudeFactory.h"


