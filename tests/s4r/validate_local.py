"""Check analytic limits and nonlinear response indicators before ODB comparison."""

import csv
import math
import sys
from pathlib import Path


def rows(path):
    with path.open(newline="", encoding="ascii") as source:
        return list(csv.DictReader(source))


def number(row, field):
    value = float(row[field])
    if not math.isfinite(value):
        raise ValueError("non-finite result: {} at {}".format(field, row["label"]))
    return value


def max_abs(values, fields):
    return max(abs(number(row, field)) for row in values for field in fields)


def yield_stress(peeq):
    if peeq < .02:
        return 250. + 2500. * peeq
    return min(400., 300. + 1000. * (peeq - .02))


def max_yield_error(elements):
    errors = []
    for point in elements:
        s11, s22, s12 = (number(point, key) for key in ("S11", "S22", "S12"))
        peeq = number(point, "PEEQ")
        von_mises = math.sqrt(s11*s11 - s11*s22 + s22*s22 + 3.*s12*s12)
        errors.append(abs(von_mises - yield_stress(peeq)))
    return max(errors)


def green_naghdi_shear(gamma):
    # 精确积分旋转到极分解基里的变形率，再把应力转回全局基。
    modulus = 210000. / 2.6
    angle = -math.atan(.5*gamma)
    normal = -2.*modulus*math.log1p(.25*gamma*gamma)
    shear = modulus*(4.*math.atan(.5*gamma) - gamma)
    s11 = math.cos(2.*angle)*normal - math.sin(2.*angle)*shear
    s12 = math.sin(2.*angle)*normal + math.cos(2.*angle)*shear
    return s11, -s11, s12


def section_bending_checks(name, nodes, elements):
    checks = []
    force, moment = 0., 0.
    weights = (1, 4, 2, 4, 1)
    for point in elements:
        g = int(point["section_point"])
        z = -.5 + .25 * (g - 1)
        # At the center the interpolated director has length cos(theta).
        # Normalization gives the slope -tan(theta)/5 and derivative -sec²(theta)/5.
        stretch = math.sin(.2) / .2 - z * math.tan(.2) / 5.
        stress = 210000. / (1. - .3**2) * math.log(stretch)
        checks.append((name, "S11 at section point {}: log fibre stretch, MPa".format(g),
                       number(point, "S11"), stress, .02))
        checks.append((name, "Surface Jacobian at section point {}, mm^2".format(g),
                       number(point, "J_SURFACE"), 25. * stretch, 1e-6))
        dz = weights[g - 1] / 12. * math.exp(-.3 * (1. + .3) * stress / 210000.)
        force += 10. * stress * dz
        moment += 10. * z * stress * dz / math.cos(.2)**2
    right = [node for node in nodes if node["label"] in ("2", "4")]
    checks.extend(((name, "Right-edge internal force, N", sum(number(node, "IF1") for node in right), force, .003),
                   (name, "Right-edge internal moment, N mm", sum(number(node, "IM2") for node in right), moment, .003)))
    return checks


def validate(directory):
    checks = []
    summary = []

    for case in rows(directory / "cases.csv"):
        name = case["case"]
        result = rows(directory / (name + "_dgfem.csv"))
        nodes = [row for row in result if row["kind"] == "NODE"]
        elements = [row for row in result if row["kind"] == "ELEMENT"]
        nx, ny = int(case["nx"]), int(case["ny"])
        if len(nodes) != (nx + 1) * (ny + 1) or len(elements) != 5 * nx * ny:
            raise ValueError("missing nodes or section points in " + name)
        u = max_abs(nodes, ("U1", "U2", "U3"))
        stress = max_abs(elements, ("S11", "S22", "S12"))
        peeq = max(number(row, "PEEQ") for row in elements) if case["plastic"] == "True" else None
        summary.append((name, len(nodes), len(elements), u, stress, peeq))

        if name == "membrane_elastic":
            target = 210000. / (1. - .3**2) * math.log1p(.075 / 10.)
            checks.extend(((name, "U1: velocity integral, mm", u, .075, 2e-6),
                           (name, "S11: plane stress log extension, MPa", stress, target, .02)))
        if name in ("membrane_shear", "membrane_finite_shear"):
            gamma = .4 if case["loading"] == "finite_shear" else .075 / 10.
            for field, expected in zip(("S11", "S22", "S12"), green_naghdi_shear(gamma)):
                worst = max((number(point, field) for point in elements), key=lambda s: abs(s-expected))
                checks.append((name, field + ": Green-Naghdi simple shear, MPa", worst, expected, .02))
        if name in ("membrane_plastic", "membrane_plastic_reverse", "membrane_finite_shear_plastic"):
            checks.append((name, "von Mises consistency, MPa", max_yield_error(elements), 0., 1e-7))
            if peeq <= 0.:
                raise ValueError(name + " stayed elastic")
        if case["loading"] == "rotation":
            checks.append((name, "maximum spurious stress, MPa", stress, 0., .01))
        if name == "section_bend_elastic":
            checks.extend(section_bending_checks(name, nodes, elements))
        if name == "section_bend_plastic":
            low, high = elements[0], elements[-1]
            if number(low, "S11") * number(high, "S11") >= 0. or min(number(low, "PEEQ"), number(high, "PEEQ")) <= 0.:
                raise ValueError("opposed shell faces did not yield in section bending")
        if name.startswith("cantilever_"):
            bottom = next(row for row in elements if row["label"] == "1" and row["section_point"] == "1")
            top = next(row for row in elements if row["label"] == "1" and row["section_point"] == "5")
            if number(bottom, "S11") * number(top, "S11") >= 0.:
                raise ValueError(name + " has no bending stress reversal across the thickness")
        if case["loading"] in ("bend", "curved") and min(number(row, "U3") for row in nodes) >= 0.:
            raise ValueError(name + " did not deflect toward its applied load")

    peaks = {row[0]: row[-1] for row in summary}
    if (peaks["membrane_plastic_reverse"] <= peaks["membrane_plastic"] or
            peaks["cantilever_plastic"] <= 0.):
        raise ValueError("plastic unloading or face yielding did not exercise the material history")

    with (directory / "local_results.csv").open("w", newline="", encoding="ascii") as target:
        writer = csv.writer(target)
        writer.writerow(("case", "nodes", "section_points", "peak_abs_U_mm", "peak_abs_S_MPa", "peak_PEEQ"))
        writer.writerows(summary)
    with (directory / "local_validation.csv").open("w", newline="", encoding="ascii") as target:
        writer = csv.writer(target)
        writer.writerow(("case", "check", "computed", "analytic", "absolute_tolerance", "status"))
        passed = True
        for name, check, actual, expected, tolerance in checks:
            ok = abs(actual - expected) <= tolerance
            writer.writerow((name, check, actual, expected, tolerance, "PASS" if ok else "FAIL"))
            passed = passed and ok
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(validate(Path(sys.argv[1])))
