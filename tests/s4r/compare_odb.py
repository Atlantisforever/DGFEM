"""Use Abaqus Python to compare final nodal U and shell section-point S by INP label."""

import argparse
import csv
import math
from pathlib import Path

from odbAccess import openOdb


COMPONENTS = {"U": ("U1", "U2", "U3"), "S": ("S11", "S22", "S12")}
ZERO_TOLERANCE = {"U": 1e-8, "S": 1e-4}  # mm, MPa


def local_fields(path):
    result = {name: {} for components in COMPONENTS.values() for name in components}
    bases = {}
    with path.open(newline="", encoding="ascii") as file:
        for row in csv.DictReader(file):
            key = (row["instance"].upper(), int(row["label"]), int(row["section_point"]))
            group = "U" if row["kind"] == "NODE" else "S"
            if group == "S":
                bases[key] = [tuple(float(row[axis + coordinate]) for coordinate in "XYZ")
                              for axis in ("E1", "E2")]
            for name in COMPONENTS[group]:
                if key in result[name]:
                    raise ValueError("duplicate DGFEM result for " + str(key))
                result[name][key] = float(row[name])
    return result, bases


def stress_in_basis(stress, odb_basis, basis):
    if odb_basis is None or len(odb_basis) != 3:
        raise ValueError("Abaqus shell stress is missing local directions")
    projections = [[sum(a * b for a, b in zip(axis, old_axis)) for old_axis in odb_basis[:2]]
                   for axis in basis]
    (a, b), (c, d) = projections
    s11, s22, s12 = stress
    return (a*a*s11 + 2*a*b*s12 + b*b*s22,
            c*c*s11 + 2*c*d*s12 + d*d*s22,
            a*c*s11 + (a*d + b*c)*s12 + b*d*s22)


def odb_fields(path, step, end_time, bases):
    result = {name: {} for components in COMPONENTS.values() for name in components}
    odb = openOdb(str(path.resolve()), readOnly=True)
    try:
        frame = odb.steps[step].frames[-1]
        if not math.isclose(frame.frameValue, end_time, rel_tol=1e-5, abs_tol=1e-12):
            raise ValueError("Abaqus result has not reached the requested end time")
        for group, names in COMPONENTS.items():
            field = frame.fieldOutputs[group]
            indices = [field.componentLabels.index(name) for name in names]
            for value in field.values:
                if group == "U":
                    key = (value.instance.name.upper(), value.nodeLabel, 0)
                else:
                    key = (value.instance.name.upper(), value.elementLabel, value.sectionPoint.number)
                try:
                    components = value.data
                    basis = value.localCoordSystem if group == "S" else None
                except Exception:
                    components = value.dataDouble
                    basis = value.localCoordSystemDouble if group == "S" else None
                selected = tuple(components[index] for index in indices)
                if group == "S" and key in bases:
                    selected = stress_in_basis(selected, basis, bases[key])
                for name, component in zip(names, selected):
                    if key in result[name]:
                        raise ValueError("duplicate Abaqus result for " + str(key))
                    result[name][key] = component
    finally:
        odb.close()
    return result


def compare(name, calculated, reference, tolerance):
    if not reference or calculated.keys() != reference.keys():
        missing = sorted(reference.keys() - calculated.keys())[:5]
        extra = sorted(calculated.keys() - reference.keys())[:5]
        raise ValueError("{} labels differ. Missing {}. Extra {}.".format(name, missing, extra))
    peak = max(abs(value) for value in reference.values())
    max_error = 0.
    location = None
    for key, value in reference.items():
        actual = calculated[key]
        if not (math.isfinite(value) and math.isfinite(actual)):
            raise ValueError("non-finite result at " + str(key))
        error = abs(actual - value)
        if location is None or error > max_error:
            max_error, location = error, key
    relative = max_error / peak if peak > tolerance else None
    passed = max_error <= 0.01 * peak if relative is not None else max_error <= tolerance
    return (name, len(reference), peak, max_error, relative, *location, "PASS" if passed else "FAIL")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("odb", type=Path)
    parser.add_argument("local_csv", type=Path)
    parser.add_argument("report_csv", type=Path)
    parser.add_argument("end_time", type=float)
    parser.add_argument("--step", default="LOADING")
    args = parser.parse_args()
    calculated, bases = local_fields(args.local_csv)
    reference = odb_fields(args.odb, args.step, args.end_time, bases)
    rows = []
    for group, names in COMPONENTS.items():
        for name in names:
            rows.append(compare(name, calculated[name], reference[name], ZERO_TOLERANCE[group]))
    with args.report_csv.open("w", newline="", encoding="ascii") as file:
        writer = csv.writer(file)
        writer.writerow(("component", "sample_count", "reference_peak", "max_abs_error", "relative_error",
                         "instance", "label", "section_point", "status"))
        writer.writerows(rows)
    return 0 if all(row[-1] == "PASS" for row in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
