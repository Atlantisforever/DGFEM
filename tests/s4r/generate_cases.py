"""Generate the same INP files for DGFEM and Abaqus/Explicit (N, mm, tonne, s)."""

import argparse
import csv
import math
from pathlib import Path


def mesh(nx, ny, length, width, radius):
    nodes, elements = [], []
    for j in range(ny + 1):
        y = width * j / ny
        for i in range(nx + 1):
            x = length * i / nx
            if radius:
                angle = x / radius
                nodes.append((radius * math.sin(angle), y, radius * (1 - math.cos(angle))))
            else:
                nodes.append((x, y, 0.0))
    for j in range(ny):
        for i in range(nx):
            low = j * (nx + 1) + i + 1
            elements.append((low, low + 1, low + nx + 2, low + nx + 1))
    return nodes, elements


def set_lines(name, members):
    lines = ["*NSET, NSET=" + name + ", INSTANCE=SHELL-1"]
    for i in range(0, len(members), 12):
        lines.append(", ".join(map(str, members[i:i + 12])))
    return lines


def format_values(values):
    return ", ".join(format(value, ".12g") for value in values)


def rotation_loading(nodes, duration):
    amplitude, boundary = [], ["*BOUNDARY, TYPE=VELOCITY", "ALLN, 6, 6, {:.12g}".format(.2 / duration)]
    for node_id, (x, y, _) in enumerate(nodes, 1):
        for component in (1, 2):
            name = "V{}C{}".format(node_id, component)
            amplitude.append("*AMPLITUDE, NAME=" + name)
            for i in range(65):
                angle = .2 * i / 64
                rx = math.cos(angle) * (x - 5.) - math.sin(angle) * (y - 5.)
                ry = math.sin(angle) * (x - 5.) + math.cos(angle) * (y - 5.)
                velocity = (-ry if component == 1 else rx) * .2 / duration
                amplitude.append(format_values((duration * i / 64, velocity)))
            boundary.extend(("*BOUNDARY, TYPE=VELOCITY, AMPLITUDE=" + name,
                             "N{}, {}, {}, 1.".format(node_id, component, component)))
    return amplitude, boundary


def section_bending_loading(nodes, duration):
    # Endpoint positions and directors are prescribed for a cylindrical bend of radius 25 mm.
    amplitude = ["*AMPLITUDE, NAME=SECTION_BEND", format_values((0, 0, duration / 2, 2 / duration, duration, 0))]
    boundary = ["*BOUNDARY, TYPE=VELOCITY, AMPLITUDE=SECTION_BEND"]
    for node_id, (x, _, _) in enumerate(nodes, 1):
        angle = (x - 5.) / 25.
        target = (5. + 25. * math.sin(angle) - x, 25. * (1. - math.cos(angle)), -angle)
        for component, value in zip((1, 3, 5), target):
            boundary.append("N{}, {}, {}, {:.12g}".format(node_id, component, component, value))
    return amplitude, boundary


def make_deck(case, mode, plastic, nx=1, ny=1, length=10., width=10., radius=0., warp=0.):
    nodes, elements = mesh(nx, ny, length, width, radius)
    if warp:
        x, y, z = nodes[-1]
        nodes[-1] = (x, y, z + warp)
    bending = mode in ("bend", "curved")
    shearing = mode in ("shear", "finite_shear")
    duration = .00035 if bending else .00005
    thickness = 1.
    lines = ["*HEADING", "S4R explicit verification - " + case,
             "*PART, NAME=PANEL", "*NODE"]
    for label, xyz in enumerate(nodes, 1):
        lines.append(format_values((label, *xyz)))
    lines.append("*ELEMENT, TYPE=S4R, ELSET=SHELL")
    for label, conn in enumerate(elements, 1):
        lines.append(format_values((label, *conn)))
    lines.extend(("*SHELL SECTION, MATERIAL=STEEL, ELSET=SHELL", "1., 5",
                  "*END PART", "*ASSEMBLY, NAME=ASM", "*INSTANCE, NAME=SHELL-1, PART=PANEL",
                  "*END INSTANCE"))
    left = [1 + j * (nx + 1) for j in range(ny + 1)]
    right = [p + nx for p in left]
    lines.extend(set_lines("LEFT", left))
    lines.extend(set_lines("RIGHT", right))
    lines.extend(set_lines("ALLN", list(range(1, len(nodes) + 1))))
    if shearing:
        lines.extend(set_lines("BOTTOM", list(range(1, nx + 2))))
        lines.extend(set_lines("TOP", list(range(ny * (nx + 1) + 1, len(nodes) + 1))))
    if mode in ("rotation", "section_bend"):
        for i in range(1, len(nodes) + 1):
            lines.extend(set_lines("N" + str(i), [i]))
    lines.extend(("*END ASSEMBLY", "*MATERIAL, NAME=STEEL", "*ELASTIC", "210000., 0.3",
                  "*DENSITY", "7.85E-9"))
    if plastic:
        lines.extend(("*PLASTIC, HARDENING=ISOTROPIC", "250., 0.", "300., 0.02", "400., 0.12"))

    if bending:
        lines.extend(("*BOUNDARY", "LEFT, 1, 6", "*AMPLITUDE, NAME=RAMP",
                      format_values((0, 0, .80 * duration, 1, duration, 1))))
        load = 12. if plastic else 2.
        bc = ["*CLOAD, AMPLITUDE=RAMP", "RIGHT, 3, {:.12g}".format(-load / len(right))]
    elif mode == "rotation":
        lines.extend(("*BOUNDARY", "ALLN, 3, 5"))
        amplitude, bc = rotation_loading(nodes, duration)
        lines.extend(amplitude)
    elif mode == "section_bend":
        lines.extend(("*BOUNDARY", "ALLN, 2, 2", "ALLN, 4, 4", "ALLN, 6, 6"))
        amplitude, bc = section_bending_loading(nodes, duration)
        lines.extend(amplitude)
    else:
        lines.extend(("*BOUNDARY", "ALLN, 2, 6", "BOTTOM, 1, 1" if shearing else "LEFT, 1, 1"))
        lines.append("*AMPLITUDE, NAME=RAMP")
        ramp = (0., 0., .5*duration, 1., duration, 1.)
        if mode == "reverse":
            ramp = (0., 0., .125*duration, 1., .5*duration, 1., .625*duration, -1., duration, -1.)
        if mode == "finite_shear":
            ramp = (0., 0., duration, 1.)
        lines.extend(format_values(ramp[i:i+8]) for i in range(0, len(ramp), 8))
        speed = 16000. if plastic else 2000.
        target = "TOP" if shearing else "RIGHT"
        bc = ["*BOUNDARY, TYPE=VELOCITY, AMPLITUDE=RAMP", "{}, 1, 1, {}".format(target, speed)]
        if mode == "finite_shear":
            bc = ["*BOUNDARY, TYPE=DISPLACEMENT, AMPLITUDE=RAMP", "TOP, 1, 1, {:.12g}".format(.4*width)]
    time = ", {:.12g}".format(duration)
    if mode == "finite_shear":
        time += ", , 5e-10" if plastic else ", , 1e-8"
    if mode == "reverse":
        time += ", , 2e-9"
    lines.extend(("*STEP, NAME=LOADING, NLGEOM=YES", "*DYNAMIC, EXPLICIT",
                  time, "*BULK VISCOSITY", "0., 0."))
    lines.extend(bc)
    lines.extend(("*OUTPUT, FIELD, NUMBER INTERVAL=10", "*NODE OUTPUT", "U",
                  "*ELEMENT OUTPUT, ALLSECTIONPTS", "S, PEEQ" if plastic else "S", "*END STEP"))
    return "\n".join(lines) + "\n", (case, mode, plastic, nx, ny, duration, thickness)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--resolve-ramp", action="store_true",
                        help="Limit the increment of the analytic ramp tests to 1e-8 s")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    cases = [
        ("membrane_elastic", "pull", False),
        ("membrane_plastic", "pull", True),
        ("membrane_plastic_reverse", "reverse", True),
        ("membrane_shear", "shear", False),
        ("membrane_finite_shear", "finite_shear", False),
        ("membrane_finite_shear_plastic", "finite_shear", True),
        ("rigid_rotation", "rotation", False),
        ("warped_rigid_rotation", "rotation", False, 1, 1, 10., 10., 0., 1.2),
        ("section_bend_elastic", "section_bend", False),
        ("section_bend_plastic", "section_bend", True),
        ("cantilever_elastic", "bend", False, 6, 2, 16., 4.),
        ("cantilever_plastic", "bend", True, 6, 2, 16., 4.),
        ("curved_elastic", "curved", False, 6, 2, 16., 4., 20.),
    ]
    with (args.directory / "cases.csv").open("w", newline="", encoding="ascii") as manifest:
        writer = csv.writer(manifest)
        writer.writerow(("case", "loading", "plastic", "nx", "ny", "duration_s", "thickness_mm"))
        for case in cases:
            deck, metadata = make_deck(*case)
            if args.resolve_ramp and case[1] in ("pull","shear","section_bend"):
                deck = deck.replace(", 5e-05\n*BULK", ", 5e-05, , 1e-8\n*BULK")
            (args.directory / (case[0] + ".inp")).write_text(deck, encoding="ascii")
            writer.writerow(metadata)


if __name__ == "__main__":
    main()
