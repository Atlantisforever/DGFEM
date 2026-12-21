@echo off
rem DGFEM debug build helper: manual MSVC + SDK env (sandbox blocks reg.exe in vcvars64)
set VCTOOLS=E:\VsApp\setup\VC\Tools\MSVC\14.51.36231
set SDKVER=10.0.26100.0
set SDKROOT=E:\Windows Kits\10
set PATH=%VCTOOLS%\bin\Hostx64\x64;%SDKROOT%\Bin\%SDKVER%\x64;%PATH%
set INCLUDE=%VCTOOLS%\include;%SDKROOT%\Include\%SDKVER%\ucrt;%SDKROOT%\Include\%SDKVER%\um;%SDKROOT%\Include\%SDKVER%\shared;%SDKROOT%\Include\%SDKVER%\winrt
set LIB=%VCTOOLS%\lib\x64;%SDKROOT%\Lib\%SDKVER%\ucrt\x64;%SDKROOT%\Lib\%SDKVER%\um\x64
set CMAKE_EXE=E:\VsApp\setup\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe
set NINJA_EXE=E:\VsApp\setup\Common7\IDE\CommonExtensions\Microsoft\CMake\Ninja\ninja.exe
"%CMAKE_EXE%" -S D:\FEMSOLVER\DGFEM -B D:\FEMSOLVER\DGFEM\build\windows-x64-debug -G Ninja -DCMAKE_MAKE_PROGRAM="%NINJA_EXE%"
if errorlevel 1 exit /b 1
"%CMAKE_EXE%" --build D:\FEMSOLVER\DGFEM\build\windows-x64-debug
