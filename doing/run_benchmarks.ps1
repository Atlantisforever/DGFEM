param(
    [string]$Executable = (Join-Path $PSScriptRoot '..\build\windows-x64-release\DGFEM.exe'),
    [string]$BenchmarkRoot = 'D:\Fem_Modle\DGFEM\Abqus_Banchmark'
)

$ErrorActionPreference = 'Stop'
$files = Get-ChildItem -LiteralPath $BenchmarkRoot -Recurse -File -Filter '*.inp'
$passed = 0
$failed = 0

foreach ($file in $files) {
    $arguments = '"{0}" -novtk' -f $file.FullName
    $process = Start-Process -FilePath $Executable `
        -ArgumentList $arguments `
        -Wait -PassThru -WindowStyle Hidden

    if ($process.ExitCode -eq 0) {
        $passed++
        Write-Output "PASS $($file.FullName)"
    } else {
        $failed++
        Write-Output "FAIL [$($process.ExitCode)] $($file.FullName)"
    }
}

Write-Output "SUMMARY files=$($files.Count) passed=$passed failed=$failed"
