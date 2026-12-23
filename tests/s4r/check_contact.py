"""Validate raw contact resultants on the S4R hemisphere/plate benchmark."""
import argparse
import csv
from math import isfinite, hypot
from pathlib import Path


def read_frame(path, count):
    lines = path.read_text(encoding="utf8").splitlines()

    def field(header, size, skip=1):
        start = lines.index(header) + skip
        return [tuple(map(float, row.split())) for row in lines[start:start+size]]

    time = field("TimeValue 1 1 double", 1)[0][0]
    points = next(row for row in lines if row.startswith("POINTS "))
    size = int(points.split()[1])
    assert size >= count
    # Contour splitting appends display copies after the original model nodes.
    ids = "SCALARS ModelNodeId int 1"
    if ids in lines:
        labels = field(ids, size, 2)
        assert len(set(labels[:count])) == len(set(labels)) == count
    pos = field(points, count)
    disp = field("VECTORS U double", count)
    force = field("VECTORS CNORMF double", count)
    press = [row[0] for row in field("SCALARS CPRESS double 1", count, 2)]
    assert min(press) >= 0 and all(map(isfinite, press))
    torque = [0., 0., 0.]
    for x, f in zip(pos, force):
        for j in range(3):
            a, b = (j+1)%3, (j+2)%3
            torque[j] += x[a]*f[b] - x[b]*f[a]
    balance = hypot(*(sum(v) for v in zip(*force)))
    assert balance < 1.e-7 and hypot(*torque) < 1.e-6, (path, balance, torque)
    return time, disp, force, press, balance, hypot(*torque), lines


def check(folder, output, *, onset=10):
    rows = []
    for i in range(41):
        path = folder / f"s4r_hemisphere_plate_contact_step1_{i}.vtk"
        t, u, f, p, bal, moment, lines = read_frame(path, 746)
        assert abs(t - .0003*i) < 1.e-6
        start = lines.index("SCALARS PEEQ double 1") + 2
        peeq = list(map(float, lines[start:start+684]))
        assert len(peeq) == 684 and all(isfinite(v) and v >= 0 for v in peeq)
        row = dict(frame=i, time_s=t)
        for name, nodes, cells in (("lower", slice(0,425), slice(0,384)),
                                   ("upper", slice(425,746), slice(384,684))):
            row[name+"_min_U3_mm"] = min(v[2] for v in u[nodes])
            row[name+"_max_PEEQ"] = max(peeq[cells])
            row[name+"_CFN3_N"] = sum(v[2] for v in f[nodes])
            row[name+"_active_nodes"] = sum(hypot(*v) > 1.e-6 for v in f[nodes])
        row.update(upper_peak_CPRESS_MPa=max(p[425:]), residual_N=bal, moment_Nmm=moment)
        if max(p) == 0:
            assert all(hypot(*v) == 0 for v in f), row
        else:
            assert row["lower_CFN3_N"] < 0 < row["upper_CFN3_N"], row
        rows.append(row)
    assert rows[-1]["lower_min_U3_mm"] < -9 and rows[-1]["upper_max_PEEQ"] > 0
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(rows[-1])
    print("max residuals", max(r["residual_N"] for r in rows), max(r["moment_Nmm"] for r in rows))
    if onset is not None:
        check_onset(rows, onset)
    return rows


def check_onset(rows, onset):
    active = [r["frame"] for r in rows if r["upper_CFN3_N"]>0.]
    assert active == list(range(onset, 41)), (onset, active)


def compare(rows, reference, output):
    """Keep both actual times. Compare matching output intervals, without interpolation."""
    with reference.open(encoding="utf-8-sig") as stream:
        ref = list(csv.DictReader(stream))
    assert len(ref) == len(rows)
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["frame", "dgfem_s", "abaqus_s", "field", "dgfem", "abaqus",
                         "absolute_difference", "absolute_relative_percent"])
        for row, base in zip(rows, ref):
            assert row["frame"] == int(base["frame"])
            assert abs(row["time_s"] - float(base["time_s"])) < 1.e-6
            for name in base:
                if name in ("frame", "time_s"):
                    continue
                value = float(base[name])
                delta = abs(row[name] - value)
                pct = 100*delta/abs(value) if value else None
                writer.writerow([row["frame"], row["time_s"], base["time_s"], name,
                                 row[name], value, delta, pct])
                if row is rows[-1]:
                    print(name, row[name], value, pct)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    data = check(args.folder, args.output)
    if args.reference:
        compare(data, args.reference, args.output.with_suffix(".comparison.csv"))
