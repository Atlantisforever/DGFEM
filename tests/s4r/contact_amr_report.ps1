param(
    [string]$RunDirectory = (Join-Path $PSScriptRoot 'run_level2')
)
$ErrorActionPreference = 'Stop'

function Get-VtkBlock {
    param([string[]]$Lines, [string]$Header, [int]$Count, [int]$Skip = 1)
    $headerIndex = [Array]::IndexOf($Lines, $Header)
    if ($headerIndex -lt 0) { throw "Missing VTK field: $Header" }
    $first = $headerIndex + $Skip
    $last = $first + $Count - 1
    if ($Count -eq 1) { return @($Lines[$first]) }
    return $Lines[$first..$last]
}

$history = [System.Collections.Generic.List[object]]::new()
$vizFrames = [System.Collections.Generic.List[object]]::new()
$previousSplits = -1
$firstRefine = -1
$firstContact = -1
$initialNodeMax = -1
$maxRefinedPlateReactionNodes = 0
$stem = 's4r_hemisphere_plate_contact_amr'

for ($frame = 0; $frame -le 40; $frame++) {
    $path = Join-Path $RunDirectory ("{0}_step1_{1}.vtk" -f $stem, $frame)
    if (-not (Test-Path $path)) { throw "Missing output frame: $path" }
    $lines = [System.IO.File]::ReadAllLines($path)
    $pointHeader = $lines | Where-Object { $_.StartsWith('POINTS ') } | Select-Object -First 1
    $cellHeader = $lines | Where-Object { $_.StartsWith('CELLS ') } | Select-Object -First 1
    $pointCount = [int](($pointHeader -split '\s+')[1])
    $cellCount = [int](($cellHeader -split '\s+')[1])
    $time = [double](@(Get-VtkBlock $lines 'TimeValue 1 1 double' 1 1)[0])
    if ([Math]::Abs($time - 0.0003*$frame) -gt 1.0e-6) {
        throw "Unexpected frame time in $path`: $time"
    }

    $pointRows = @(Get-VtkBlock $lines $pointHeader $pointCount 1)
    $points = [System.Collections.Generic.List[double[]]]::new()
    foreach ($row in $pointRows) {
        $parts = @($row.Trim() -split '\s+')
        $points.Add([double[]]@([double]$parts[0], [double]$parts[1], [double]$parts[2]))
    }

    $cellRows = @(Get-VtkBlock $lines $cellHeader $cellCount 1)
    $cells = [System.Collections.Generic.List[int[]]]::new()
    foreach ($row in $cellRows) {
        $parts = @($row.Trim() -split '\s+')
        if ([int]$parts[0] -ne 4) { throw "Expected quadrilateral cells in $path" }
        $cells.Add([int[]]@([int]$parts[1], [int]$parts[2], [int]$parts[3], [int]$parts[4]))
    }

    $elementIds = @(Get-VtkBlock $lines 'SCALARS GLOBAL_ELEMENT_ID unsigned_long 1' $cellCount 2 |
        ForEach-Object { [long]$_ })
    $levels = @(Get-VtkBlock $lines 'SCALARS LEVEL int 1' $cellCount 2 |
        ForEach-Object { [int]$_ })
    $modelNodeIds = @(Get-VtkBlock $lines 'SCALARS ModelNodeId int 1' $pointCount 2 |
        ForEach-Object { [int]$_ })
    if ($frame -eq 0) { $initialNodeMax = ($modelNodeIds | Measure-Object -Maximum).Maximum }
    $forceRows = @(Get-VtkBlock $lines 'VECTORS CNORMF double' $pointCount 1)
    $pressure = @(Get-VtkBlock $lines 'SCALARS CPRESS double 1' $pointCount 2 |
        ForEach-Object { [double]$_ })

    $plateNodes = @{}
    $upperNodes = @{}
    $mesh = [System.Collections.Generic.List[object]]::new()
    $level0 = 0
    $level1 = 0
    $level2 = 0
    for ($cellIndex = 0; $cellIndex -lt $cellCount; $cellIndex++) {
        $globalId = $elementIds[$cellIndex]
        $level = $levels[$cellIndex]
        if ($level -lt 0 -or $level -gt 2) { throw "Unexpected AMR level $level in $path" }
        if ($globalId -ge 385 -and $globalId -le 684) {
            if ($level -ne 0) { throw "The hemisphere changed mesh level in $path" }
            $targetNodes = $upperNodes
        } else {
            if (($globalId -gt 684) -ne ($level -gt 0)) {
                throw "Element ID/level mismatch for $globalId in $path"
            }
            $targetNodes = $plateNodes
            if ($level -eq 0) { $level0++ }
            elseif ($level -eq 1) { $level1++ }
            else { $level2++ }

            $vertices = [System.Collections.Generic.List[double]]::new()
            $vertices.Add([double]$level)
            foreach ($pointIndex in $cells[$cellIndex]) {
                $vertices.Add([double]$points[$pointIndex][0])
                $vertices.Add([double]$points[$pointIndex][1])
            }
            $mesh.Add($vertices.ToArray())
        }
        foreach ($pointIndex in $cells[$cellIndex]) {
            $nodeLabel = [string]$modelNodeIds[$pointIndex]
            $targetNodes[$nodeLabel] = $true
        }
    }

    $plateCellCount = $level0 + $level1 + $level2
    if ($plateCellCount -lt 384 -or (($plateCellCount - 384) % 3) -ne 0) {
        throw "Adaptive plate cell count is inconsistent in $path`: $plateCellCount"
    }
    $splits = [int](($plateCellCount - 384) / 3)
    if ($splits -lt $previousSplits) { throw "Refinement was lost at frame $frame" }
    if ($splits -gt 0 -and $firstRefine -lt 0) { $firstRefine = $frame }
    $previousSplits = $splits

    $forceByNode = @{}
    $newPlateReactionNodes = @{}
    for ($pointIndex = 0; $pointIndex -lt $pointCount; $pointIndex++) {
        $nodeLabel = [string]$modelNodeIds[$pointIndex]
        $parts = @($forceRows[$pointIndex].Trim() -split '\s+')
        if (-not $forceByNode.ContainsKey($nodeLabel)) {
            $forceByNode[$nodeLabel] = [double[]]@(
                [double]$parts[0], [double]$parts[1], [double]$parts[2])
        }
        if ([int]$nodeLabel -gt $initialNodeMax -and $plateNodes.ContainsKey($nodeLabel) -and
            ([Math]::Abs([double]$parts[0]) + [Math]::Abs([double]$parts[1]) +
             [Math]::Abs([double]$parts[2])) -gt 1.0e-8) {
            $newPlateReactionNodes[$nodeLabel] = $true
        }
        if ([double]::IsNaN($pressure[$pointIndex]) -or
            [double]::IsInfinity($pressure[$pointIndex]) -or $pressure[$pointIndex] -lt -1.0e-10) {
            throw "Negative or invalid contact pressure in $path"
        }
    }

    $netForce = [double[]]@(0.0, 0.0, 0.0)
    foreach ($force in $forceByNode.Values) {
        for ($component = 0; $component -lt 3; $component++) {
            $netForce[$component] += $force[$component]
        }
    }
    $residual = [Math]::Sqrt(
        ($netForce[0]*$netForce[0]) + ($netForce[1]*$netForce[1]) + ($netForce[2]*$netForce[2]))
    $upperFz = 0.0
    foreach ($nodeLabel in $upperNodes.Keys) { $upperFz += $forceByNode[$nodeLabel][2] }
    if ($residual -gt 1.0e-6) { throw "Contact force imbalance $residual N in frame $frame" }
    if ($frame -eq 0 -and
        ([Math]::Abs($upperFz) -gt 1.0e-9 -or ($pressure | Measure-Object -Maximum).Maximum -gt 1.0e-9)) {
        throw 'Initial frame should have no contact'
    }
    if ($upperFz -gt 1.0e-9 -and $firstContact -lt 0) { $firstContact = $frame }
    if ($splits -gt 0 -and $upperFz -gt 1.0e-9) {
        $maxRefinedPlateReactionNodes = [Math]::Max(
            $maxRefinedPlateReactionNodes, $newPlateReactionNodes.Count)
    }

    $row = [pscustomobject][ordered]@{
        frame = $frame
        time_ms = 1000.0*$time
        plate_cells = $plateCellCount
        level0_cells = $level0
        level1_cells = $level1
        level2_cells = $level2
        refinement_splits = $splits
        plate_nodes = $plateNodes.Count
        hemisphere_nodes = $upperNodes.Count
        refined_plate_contact_nodes = $newPlateReactionNodes.Count
        upper_contact_Fz_N = $upperFz
        peak_CPRESS_MPa = ($pressure | Measure-Object -Maximum).Maximum
        force_residual_N = $residual
    }
    $history.Add($row)
    $vizFrames.Add([pscustomobject]@{ r = $row; cells = $mesh.ToArray() })
    Write-Host ("frame {0,2}: t={1,7:N3} ms  plate={2,4}  L0/L1/L2={3}/{4}/{5}  new-contact-nodes={6,3}  Fz={7,9:N2} N" -f `
        $frame, $row.time_ms, $plateCellCount, $level0, $level1, $level2, `
        $row.refined_plate_contact_nodes, $upperFz)
}

if ($history.Count -ne 41) { throw "Expected 41 frames, got $($history.Count)" }
$lastFrame = $history[$history.Count - 1]
if ($lastFrame.refinement_splits -lt 100) { throw 'Final mesh did not refine sufficiently' }
if ($lastFrame.upper_contact_Fz_N -le 0) { throw 'No contact reaction at the final frame' }
if ($maxRefinedPlateReactionNodes -le 0) {
    throw 'Contact reactions were not transferred to newly created active plate nodes after refinement'
}

$csvPath = Join-Path $RunDirectory 'amr_history.csv'
$history | Export-Csv -Path $csvPath -NoTypeInformation -Encoding utf8
$json = ConvertTo-Json -InputObject ($vizFrames.ToArray()) -Depth 10 -Compress

$html = @'
<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>S4R 半球压板接触 · 二级自适应网格</title>
<style>
body{margin:0;background:#f3f6f9;color:#17334c;font:16px system-ui,"Microsoft Yahei",sans-serif}
main{max-width:1000px;margin:auto;padding:3vh 4vw}h1{font-size:clamp(20px,3vw,30px);margin:8px 0}
small{color:#516579}header,footer{display:flex;align-items:center;justify-content:space-between;gap:14px;flex-wrap:wrap}
canvas{width:100%;max-height:62vh;object-fit:contain;background:white;border-radius:10px}
section{display:flex;align-items:center;gap:12px;margin:18px 0}input{flex:1;min-width:60px;accent-color:#037d80}
button{border:0;padding:9px 16px;border-radius:6px;cursor:pointer;color:white;background:#13506d}
b,output{font-variant-numeric:tabular-nums}em{font-style:normal;color:#006969}
.legend{display:flex;gap:18px;flex-wrap:wrap;margin:14px 0}.swatch{display:inline-block;width:13px;height:13px;margin-right:5px;border:1px solid #173a52}
</style><main><small>DGFEM / S4R / CONTACT + AMR</small>
<header><h1>半球压板 · 平板局部加密过程</h1><b id="time"></b></header>
<footer><span id="total"></span><span id="counts"></span><span id="load"></span></footer>
<div class="legend"><span><i class="swatch" style="background:#c3d6ee"></i>L0</span><span><i class="swatch" style="background:#57cbb4"></i>L1</span><span><i class="swatch" style="background:#f2a65a"></i>L2</span></div>
<canvas width="1500" height="1040" id="plot"></canvas>
<section><button id="play">播放</button><input id="slider" type="range" min="0" max="40" step="1" value="40" aria-label="输出帧"><output id="index"></output></section>
<small>41 帧，时间 0–12 ms；每 500 个增量检查，PEEQ ≥ 0.045 或转角变化 ≥ 4° 触发细化，最高 L2。显示真实变形后的下板网格，隐藏半球。</small></main>
<script>
const frames=__DATA__, byId=id=>document.getElementById(id), slider=byId("slider"), ctx=byId("plot").getContext("2d");
const colors=["#c3d6ee","#57cbb4","#f2a65a"];
function draw(){
 const i=+slider.value,{r,cells}=frames[i];
 ctx.clearRect(0,0,1500,1040);
 for(const c of cells){
  ctx.beginPath();for(let j=1;j<9;j+=2)ctx.lineTo(750+24*c[j],520-24*c[j+1]);
  ctx.closePath();ctx.fillStyle=colors[c[0]];ctx.fill();ctx.lineWidth=1.5;ctx.strokeStyle="#173a52";ctx.stroke();
 }
 byId("time").textContent=r.time_ms.toFixed(3)+" ms";
 byId("total").textContent="平板活动单元 "+r.plate_cells;
 byId("counts").innerHTML="L0 "+r.level0_cells+"　<em>L1 "+r.level1_cells+"　L2 "+r.level2_cells+"</em>";
 byId("load").textContent="半球接触力 Fz "+r.upper_contact_Fz_N.toFixed(2)+" N";
 byId("index").textContent="第 "+i+" / 40 帧";
}
let timer;function stop(){clearInterval(timer);timer=null;byId("play").textContent="播放"}
slider.oninput=()=>{stop();draw()};
byId("play").onclick=()=>{if(timer){stop();return}if(+slider.value===40)slider.value=0;draw();byId("play").textContent="暂停";timer=setInterval(()=>{slider.value=+slider.value+1;draw();if(+slider.value===40)stop()},240)};
draw();</script></html>
'@
$html = $html.Replace('__DATA__', $json)
$htmlPath = Join-Path $RunDirectory 'amr_plate.html'
[System.IO.File]::WriteAllText($htmlPath, $html, [System.Text.UTF8Encoding]::new($false))
Write-Host "CSV: $csvPath"
Write-Host "Viewer: $htmlPath"
Write-Host "First refinement frame: $firstRefine; first contact frame: $firstContact"
Write-Host "Maximum force residual: $(($history | Measure-Object force_residual_N -Maximum).Maximum) N"
