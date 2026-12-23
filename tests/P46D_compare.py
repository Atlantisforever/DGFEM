"""Generate Abaqus-vs-DGFEM curves and one-element contour comparisons.

Run with Abaqus Python 3.10, passing:
  abaqus python tests/P46D_compare.py <DGFEM-query.exe> <C3D8RT.inp> <C3D4T.inp> <C3D8RT.odb> <C3D4T.odb> <out-dir>

The query executable must print JCRESULT key=value fields and NODE label
U1=value U2=value U3=value NT=value records.
"""
import csv
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import odbAccess
from abaqusConstants import DOUBLE_PRECISION


FIELDS = ("PEEQ", "S11", "S22", "NT11")
CURVE_FIELDS = FIELDS + ("U1_NODE2",)
TIMES = tuple(i / 10000.0 for i in range(11))


def value_data(value):
    data = value.dataDouble if value.precision == DOUBLE_PRECISION else value.data
    if hasattr(data, "__len__"):
        return tuple(float(x) for x in data)
    return float(data)


def open_odb(path):
    odb = odbAccess.openOdb(str(path), readOnly=True)
    step = odb.steps[list(odb.steps.keys())[-1]]
    instance = list(odb.rootAssembly.instances.values())[0]
    return odb, step, instance


def read_abaqus(case, odb_path):
    odb, step, instance = open_odb(odb_path)
    try:
        nodes = {node.label: tuple(float(x) for x in node.coordinates)
                 for node in instance.nodes}
        connectivity = tuple(int(x) for x in instance.elements[0].connectivity)
        records = []
        for frame in step.frames:
            frame_fields = frame.fieldOutputs
            peeq_value = frame_fields["PEEQ"].values[0]
            stress_value = frame_fields["S"].values[0]
            peeq = float(value_data(peeq_value))
            stress = value_data(stress_value)
            nt = {v.nodeLabel: float(value_data(v))
                  for v in frame_fields["NT11"].values}
            displacement = {v.nodeLabel: value_data(v)
                            for v in frame_fields["U"].values}
            records.append({
                "time": float(frame.frameValue),
                "PEEQ": peeq,
                "S11": stress[0],
                "S22": stress[1],
                "S33": stress[2],
                "NT11": sum(nt.values()) / len(nt),
                "NT_nodes": nt,
                "U_nodes": {label: row[0] for label, row in displacement.items()},
            })
        if len(records) != 11:
            raise RuntimeError("%s expected 11 Abaqus frames, got %d" %
                               (case, len(records)))
        return records, nodes, connectivity
    finally:
        odb.close()


def parse_query(text):
    result = {}
    nodes = {}
    for line in text.splitlines():
        if line.startswith("JCRESULT "):
            for key, raw in re.findall(r"([A-Z0-9]+)=([-+0-9.eE]+)", line):
                result[key] = float(raw)
        elif line.startswith("NODE "):
            pieces = line.split()
            label = int(pieces[1])
            nodes[label] = {}
            for key, raw in re.findall(r"([A-Z][A-Z0-9]*)=([-+0-9.eE]+)", line):
                nodes[label][key] = float(raw)
    if not result or not nodes:
        raise RuntimeError("DGFEM query output is incomplete:\n" + text)
    return result, nodes


def run_dgfem_series(executable, inp_path, case, out_dir):
    source = inp_path.read_text()
    node_coordinates = parse_coordinates(inp_path)
    connectivity = parse_connectivity(inp_path)
    pattern = re.compile(
        r"(?im)(\*Dynamic Temperature-Displacement,Explicit,Direct User Control"
        r"\r?\n)([-+0-9.eE]+),([-+0-9.eE]+)"
    )
    records = []
    for index, end_time in enumerate(TIMES):
        if index == 0:
            records.append({
                "time": 0.0, "PEEQ": 0.0, "S11": 0.0, "S22": 0.0,
                "S33": 0.0, "NT11": 20.0,
                "NT_nodes": {label: 20.0 for label in node_coordinates},
                "U_nodes": {label: 0.0 for label in node_coordinates},
            })
            continue
        duration = "%.10g" % end_time
        deck, count = pattern.subn(
            r"\g<1>\g<2>," + duration,
            source, count=1
        )
        if count != 1:
            raise RuntimeError("could not update the direct-control step in " +
                               str(inp_path))
        with tempfile.NamedTemporaryFile(
                mode="w", suffix=".inp", prefix="P46D_%s_" % case,
                delete=False, encoding="ascii") as deck_file:
            deck_file.write(deck)
            deck_path = Path(deck_file.name)
        try:
            completed = subprocess.run(
                [str(executable), str(deck_path)],
                cwd=str(out_dir), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, encoding="utf-8", errors="replace", check=True
            )
        finally:
            deck_path.unlink(missing_ok=True)
        result, node_data = parse_query(completed.stdout)
        nt_nodes = {label: row["NT"] for label, row in node_data.items()}
        u_nodes = {label: row["U1"] for label, row in node_data.items()}
        records.append({
            "time": end_time,
            "PEEQ": result["PEEQ"],
            "S11": result["S11"],
            "S22": result["S22"],
            "S33": result["S33"],
            "NT11": sum(nt_nodes.values()) / len(nt_nodes),
            "NT_nodes": nt_nodes,
            "U_nodes": u_nodes,
        })
    return records, node_coordinates, connectivity


def parse_coordinates(path):
    text = path.read_text()
    block = re.search(r"(?ims)^\*Node[^\r\n]*\r?\n(.*?)(?=^\*)", text)
    if not block:
        raise RuntimeError("node block not found: " + str(path))
    result = {}
    for line in block.group(1).splitlines():
        fields = [part.strip() for part in line.split(",")]
        if len(fields) >= 4:
            result[int(fields[0])] = tuple(float(x) for x in fields[1:4])
    return result


def parse_connectivity(path):
    text = path.read_text()
    block = re.search(r"(?ims)^\*Element[^\r\n]*\r?\n(.*?)(?=^\*)", text)
    if not block:
        raise RuntimeError("element block not found: " + str(path))
    for line in block.group(1).splitlines():
        fields = [part.strip() for part in line.split(",")]
        if len(fields) >= 5:
            return tuple(int(x) for x in fields[1:])
    raise RuntimeError("element connectivity not found: " + str(path))


def write_series_csv(path, abaqus, dgfem):
    columns = ["time"]
    for field in FIELDS:
        columns.extend((field + "_Abaqus", field + "_DGFEM"))
    columns.extend(("U1_node2_Abaqus", "U1_node2_DGFEM"))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        for a, d in zip(abaqus, dgfem):
            row = {"time": a["time"]}
            for field in FIELDS:
                row[field + "_Abaqus"] = a[field]
                row[field + "_DGFEM"] = d[field]
            row["U1_node2_Abaqus"] = a["U_nodes"].get(2, float("nan"))
            row["U1_node2_DGFEM"] = d["U_nodes"].get(2, float("nan"))
            writer.writerow(row)


def make_curves(case, abaqus, dgfem, out_dir):
    fig, axes = plt.subplots(3, 2, figsize=(11, 10), constrained_layout=True)
    fields = (("PEEQ", "Equivalent plastic strain"),
              ("S11", "Stress S11"),
              ("S22", "Stress S22"),
              ("NT11", "Mean nodal temperature"),
              ("U1_NODE2", "Displacement U1 at node 2"))
    times = [record["time"] for record in abaqus]
    for axis, (field, title) in zip(axes.flat, fields):
        if field == "U1_NODE2":
            a_values = [r["U_nodes"][2] for r in abaqus]
            d_values = [r["U_nodes"][2] for r in dgfem]
        else:
            a_values = [r[field] for r in abaqus]
            d_values = [r[field] for r in dgfem]
        axis.plot(times, a_values, "o-", label="Abaqus")
        axis.plot(times, d_values, "s--", label="DGFEM")
        axis.set_title(title)
        axis.set_xlabel("Step time")
        axis.grid(True, alpha=.3)
        axis.legend()
    axes.flat[-1].set_visible(False)
    fig.suptitle(case + " Johnson-Cook coupled history")
    fig.savefig(out_dir / ("P46D_curves_%s.png" % case), dpi=180)
    plt.close(fig)


def element_faces(case, connectivity):
    if case == "C3D8RT":
        local = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
                 (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
    else:
        local = ((0, 2, 1), (0, 1, 3), (1, 2, 3), (2, 0, 3))
    return [tuple(connectivity[i] for i in face) for face in local]


def draw_cloud(axis, case, coords, connectivity, nodal_values, scalar,
               title, low, high, cmap):
    faces = element_faces(case, connectivity)
    polygons = []
    colors = []
    for face in faces:
        triangles = [(face[0], face[1], face[2])]
        if len(face) == 4:
            triangles.append((face[0], face[2], face[3]))
        for triangle in triangles:
            polygons.append([coords[label] for label in triangle])
            colors.append(sum(nodal_values[label] for label in triangle) / 3.0)
    collection = Poly3DCollection(polygons, linewidths=.6, edgecolors="black")
    collection.set_array(np.asarray(colors))
    collection.set_cmap(cmap)
    collection.set_norm(Normalize(vmin=low, vmax=high))
    axis.add_collection3d(collection)
    points = np.asarray(list(coords.values()))
    axis.set_xlim(points[:, 0].min(), points[:, 0].max() + 1.e-12)
    axis.set_ylim(points[:, 1].min(), points[:, 1].max() + 1.e-12)
    axis.set_zlim(points[:, 2].min(), points[:, 2].max() + 1.e-12)
    axis.set_box_aspect((1, 1, 1))
    axis.view_init(elev=22, azim=-55)
    axis.set_title(title + "\nmin %.7g  max %.7g" %
                   (min(scalar.values()), max(scalar.values())), fontsize=9)
    return collection


def make_clouds(case, abaqus, dgfem, coords, connectivity, out_dir):
    final_a, final_d = abaqus[-1], dgfem[-1]
    for field, title in (("NT11", "Nodal temperature NT11"),
                         ("S11", "Element stress S11 at integration point"),
                         ("PEEQ", "Element PEEQ at integration point")):
        if field == "NT11":
            values_a = final_a["NT_nodes"]
            values_d = final_d["NT_nodes"]
        else:
            values_a = {label: final_a[field] for label in connectivity}
            values_d = {label: final_d[field] for label in connectivity}
        low = min(min(values_a.values()), min(values_d.values()))
        high = max(max(values_a.values()), max(values_d.values()))
        if math.isclose(low, high):
            margin = max(abs(low) * 1.e-6, 1.e-9)
            low -= margin
            high += margin
        fig = plt.figure(figsize=(10, 4.5), constrained_layout=True)
        axes = [fig.add_subplot(1, 2, i + 1, projection="3d") for i in range(2)]
        cmap = plt.get_cmap("viridis")
        first = draw_cloud(axes[0], case, coords, connectivity, values_a,
                           values_a, "Abaqus " + title, low, high, cmap)
        draw_cloud(axes[1], case, coords, connectivity, values_d,
                   values_d, "DGFEM " + title, low, high, cmap)
        fig.colorbar(ScalarMappable(norm=Normalize(vmin=low, vmax=high), cmap=cmap),
                     ax=axes, shrink=.72, label=title)
        fig.suptitle("%s final field at t=%.4g" % (case, final_a["time"]))
        fig.savefig(out_dir / ("P46D_cloud_%s_%s.png" % (case, field)), dpi=180)
        plt.close(fig)


def summarize(case, abaqus, dgfem):
    summary = {}
    for field in CURVE_FIELDS:
        if field == "U1_NODE2":
            a_values = [r["U_nodes"][2] for r in abaqus]
            d_values = [r["U_nodes"][2] for r in dgfem]
        else:
            a_values = [r[field] for r in abaqus]
            d_values = [r[field] for r in dgfem]
        differences = [abs(a - d) for a, d in zip(a_values, d_values)]
        if field == "NT11":
            reference = [a - 20.0 for a in a_values]
        else:
            reference = a_values
        threshold = max(abs(x) for x in reference) * .1
        relative = [100.0 * diff / abs(ref)
                    for diff, ref in zip(differences, reference)
                    if abs(ref) >= threshold and abs(ref) > 1.e-14]
        worst = max(range(len(differences)), key=lambda i: differences[i])
        final_index = len(differences) - 1
        final_reference = abs(reference[final_index])
        summary[field] = {
            "max_abs": differences[worst],
            "max_abs_time": abaqus[worst]["time"],
            "max_rel_pct": max(relative) if relative else 0.0,
            "abaqus_final": a_values[-1],
            "dgfem_final": d_values[-1],
            "final_abs": differences[-1],
            "final_rel_pct": (100.0 * differences[-1] / final_reference
                              if final_reference > 1.e-14 else 0.0),
        }
    return summary


def main():
    if len(sys.argv) != 7:
        raise SystemExit("usage: abaqus python P46D_compare.py "
                         "<query.exe> <C3D8RT.inp> <C3D4T.inp> "
                         "<C3D8RT.odb> <C3D4T.odb> <out-dir>")
    executable = Path(sys.argv[1]).resolve()
    inp_paths = {"C3D8RT": Path(sys.argv[2]).resolve(),
                 "C3D4T": Path(sys.argv[3]).resolve()}
    odb_paths = {"C3D8RT": Path(sys.argv[4]).resolve(),
                 "C3D4T": Path(sys.argv[5]).resolve()}
    out_dir = Path(sys.argv[6]).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    all_summary = {}
    for case, inp in inp_paths.items():
        abaqus, coords_a, connectivity_a = read_abaqus(case, odb_paths[case])
        dgfem, coords_d, connectivity_d = run_dgfem_series(
            executable, inp, case, out_dir)
        if connectivity_a != connectivity_d:
            raise RuntimeError("%s connectivity differs: Abaqus=%r DGFEM=%r" %
                               (case, connectivity_a, connectivity_d))
        if set(coords_a) != set(coords_d):
            raise RuntimeError(case + " node labels differ between solvers")
        write_series_csv(out_dir / ("P46D_series_%s.csv" % case), abaqus, dgfem)
        make_curves(case, abaqus, dgfem, out_dir)
        make_clouds(case, abaqus, dgfem, coords_d, connectivity_d, out_dir)
        all_summary[case] = summarize(case, abaqus, dgfem)

    report = out_dir / "P46D_results.md"
    with report.open("w", encoding="utf-8") as stream:
        stream.write("# P46-D 小算例图形对照结果\n\n")
        stream.write("Abaqus/Explicit 2026 双精度与 DGFEM；单元均匀单轴拉伸，")
        stream.write("固定 `dt=1e-4`，共 10 增量。曲线逐帧对齐，云图为末帧 `t=0.001`。\n\n")
        stream.write("## 误差统计（十一个输出时刻）\n\n")
        stream.write("温度相对误差按相对初温 20 的温升计算；最大相对误差只统计")
        stream.write("参考量超过其本时程峰值 10% 的时刻，以免初始零值放大百分比。\n\n")
        stream.write("|单元|字段|最大绝对差|最大差时刻|最大相对误差（%）|Abaqus末值|DGFEM末值|末值绝对差|末值相对误差（%）|\n")
        stream.write("|---|---|---:|---:|---:|---:|---:|---:|---:|\n")
        for case in ("C3D8RT", "C3D4T"):
            for field in CURVE_FIELDS:
                row = all_summary[case][field]
                stream.write("|%s|%s|%.8g|%.7g|%.8g|%.9g|%.9g|%.8g|%.8g|\n" %
                             (case, field, row["max_abs"], row["max_abs_time"],
                              row["max_rel_pct"], row["abaqus_final"],
                              row["dgfem_final"], row["final_abs"],
                              row["final_rel_pct"]))
        stream.write("\n## 时程曲线\n\n")
        for case in ("C3D8RT", "C3D4T"):
            stream.write("### %s\n\n" % case)
            stream.write("![%s curves](P46D_curves_%s.png)\n\n" % (case, case))
        stream.write("## 末帧云图\n\n")
        stream.write("单单元结果没有足够空间分辨率展示真实热点形状；S11 与 PEEQ 为")
        stream.write("单积分点常量场。图中仅用于核对场值映射和两求解器数值，不代表网格收敛性。\n\n")
        for case in ("C3D8RT", "C3D4T"):
            stream.write("### %s：NT11\n\n" % case)
            stream.write("![%s NT11](P46D_cloud_%s_NT11.png)\n\n" % (case, case))
            stream.write("### %s：S11\n\n" % case)
            stream.write("![%s S11](P46D_cloud_%s_S11.png)\n\n" % (case, case))
            stream.write("### %s：PEEQ\n\n" % case)
            stream.write("![%s PEEQ](P46D_cloud_%s_PEEQ.png)\n\n" % (case, case))
        stream.write("## 解读\n\n")
        stream.write("这里仅展示原始两组单元拉伸对照。其他载荷路径与逐分量验收见阶段 D 报告。\n")
    print("REPORT", report)
    for case, fields in all_summary.items():
        print(case, fields)


if __name__ == "__main__":
    main()
