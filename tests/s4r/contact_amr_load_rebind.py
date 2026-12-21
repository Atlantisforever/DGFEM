"""Short regression: surface pressure and contact faces must follow AMR leaves."""
import argparse
import subprocess
from pathlib import Path


def block(lines, header, count, skip=1):
    start = lines.index(header) + skip
    result = lines[start:start + count]
    if len(result) != count:
        raise AssertionError(f"truncated VTK block {header}")
    return result


def make_deck(source):
    marker = "*SURFACE INTERACTION, NAME=FRICTIONLESS"
    if source.count(marker) != 1:
        raise RuntimeError("expected one frictionless interaction in the base deck")
    adaptivity = (
        "** Regression only: test active-face rebind for contact and DSLOAD.\n"
        "*DGFEM ADAPTIVITY, INSTANCE=LOWER-1, ELSET=SHELL, STEP=COMPRESSION\n"
        "FREQUENCY, 500\n"
        "MAX LEVEL, 2\n"
        "CRITERION, MAX IP PEEQ, 0.045\n"
        "CRITERION, ANGLE CHANGE, 4.\n"
    )
    source = source.replace(marker, adaptivity + marker, 1)

    pair = "UPPER_BOTTOM, LOWER_TOP\n"
    if source.count(pair) != 1:
        raise RuntimeError("expected one UPPER_BOTTOM/LOWER_TOP contact pair")
    source = source.replace(pair, pair + "*DSLOAD\nLOWER_TOP, P, 0.001\n", 1)

    duration = "*DYNAMIC, EXPLICIT\n, 0.012"
    if source.count(duration) != 1:
        raise RuntimeError("expected the 12 ms explicit step")
    source = source.replace(duration, "*DYNAMIC, EXPLICIT\n, 0.0045", 1)
    interval = "*OUTPUT, FIELD, NUMBER INTERVAL=40"
    if source.count(interval) != 1:
        raise RuntimeError("expected the 41-frame field output request")
    source = source.replace(interval, "*OUTPUT, FIELD, NUMBER INTERVAL=15", 1)
    return source


def inspect_frame(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    point_header = next(row for row in lines if row.startswith("POINTS "))
    cell_header = next(row for row in lines if row.startswith("CELLS "))
    point_count = int(point_header.split()[1])
    cell_count = int(cell_header.split()[1])
    ids = list(map(int, block(lines, "SCALARS ModelNodeId int 1", point_count, 2)))
    levels = list(map(int, block(lines, "SCALARS LEVEL int 1", cell_count, 2)))
    force_rows = [
        list(map(float, row.split()))
        for row in block(lines, "VECTORS CNORMF double", point_count)
    ]

    # Original lower/upper node labels are 1..425 and 426..746 respectively;
    # AMR-created lower-plate nodes have larger labels.
    upper_fz = sum(force[2] for node, force in zip(ids, force_rows) if 426 <= node <= 746)
    refined_plate_reaction_nodes = {
        node for node, force in zip(ids, force_rows)
        if node > 746 and sum(abs(component) for component in force) > 1.0e-8
    }
    return max(levels, default=0), upper_fz, refined_plate_reaction_nodes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument(
        "--base",
        type=Path,
        default=Path(__file__).with_name("s4r_hemisphere_plate_contact.inp"),
    )
    args = parser.parse_args()
    folder = args.run_directory.resolve()
    folder.mkdir(parents=True, exist_ok=True)
    stem = "contact_amr_surface_load_check"
    inp = folder / f"{stem}.inp"
    log = folder / "run.log"
    if inp.exists() or log.exists() or any(folder.glob(f"{stem}_*.vtk")):
        raise FileExistsError(f"refusing to overwrite an existing run in {folder}")

    source = args.base.resolve().read_text(encoding="ascii")
    inp.write_text(make_deck(source), encoding="ascii")
    result = subprocess.run(
        [str(args.exe.resolve()), str(inp), "-vtk"],
        cwd=folder,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=900,
    )
    log.write_text(result.stdout, encoding="utf-8")
    if result.returncode:
        raise RuntimeError(f"AMR load-rebind solve failed; see {log}\n{result.stdout[-3000:]}")
    if "DGFEM/EXPLICIT ANALYSIS COMPLETED" not in result.stdout:
        raise RuntimeError("explicit solver did not report successful completion")
    if "[AMR] version=" not in result.stdout:
        raise AssertionError("the short run did not exercise an AMR commit")

    frames = sorted(folder.glob(f"{stem}_step1_*.vtk"))
    if not frames:
        raise AssertionError("the short run produced no VTK frames")
    saw_refined_contact = False
    max_level = 0
    max_new_reaction_nodes = 0
    for frame in frames:
        level, upper_fz, new_nodes = inspect_frame(frame)
        max_level = max(max_level, level)
        max_new_reaction_nodes = max(max_new_reaction_nodes, len(new_nodes))
        if level > 0 and upper_fz > 1.0e-8 and new_nodes:
            saw_refined_contact = True
    if max_level < 1:
        raise AssertionError("no refined active plate elements appeared in the output")
    if not saw_refined_contact:
        raise AssertionError(
            "contact reaction was not transferred to newly created active plate nodes"
        )
    print(
        f"PASS AMR committed; level={max_level}; "
        f"max new plate reaction nodes={max_new_reaction_nodes}; "
        f"active-surface DSLOAD remained valid"
    )


if __name__ == "__main__":
    main()
