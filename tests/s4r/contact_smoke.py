"""Run the contact patch test with a DGFEM executable passed on the command line."""
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from check_contact import read_frame


def run(exe, folder, source):
    inp = folder / "contact_cycle.inp"
    inp.write_text(source, encoding="ascii")
    return subprocess.run([exe, inp, "-vtk"], cwd=folder, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=30)


def test_cycle(exe):
    source = Path(__file__).with_name("contact_cycle.inp").read_text(encoding="ascii")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        result = run(exe, folder, source)
        assert result.returncode == 0, result.stdout[-1000:]
        for i in range(11):
            path = folder / f"contact_cycle_step1_{i}.vtk"
            _, u, force, press, *_ = read_frame(path, 8)
            # Initial surface gap 0.1 mm. The top patch covers 4 mm^2, bottom 16 mm^2.
            load = 21000. * max(0., -u[4][2] - .1)
            if i in (0, 10):
                assert load == 0
            if i == 5:
                assert abs(load-210.) < 1.e-8
            for j, (x, y, z) in enumerate(force):
                assert abs(x)+abs(y) < 1.e-8
                assert abs(z - (-load if j < 4 else load)) < 1.e-8
                assert abs(press[j] - (load/4 if j < 4 else load)) < 1.e-8
        # Repeat the motion without declaring the pair again in step two.
        second = source[source.index("*STEP,"):]
        second = second[:second.index("*CONTACT PAIR")] + second[second.index("*BOUNDARY, TYPE"):]
        result = run(exe, folder, source + "\n" + second.replace("NAME=CYCLE", "NAME=REPEAT"))
        assert result.returncode == 0, result.stdout[-1000:]
        _, _, force, *_ = read_frame(folder / "contact_cycle_step2_5.vtk", 8)
        assert abs(sum(v[2] for v in force[4:])-840.) < 1.e-8
        # Reverse probes are outside the smaller patch. Only the forward half contributes.
        linear = "LINEAR\n21000.,\n*CONTACT DAMPING, DEFINITION=CRITICAL DAMPING FRACTION\n0.,"
        for deck, expected in [(source.replace("WEIGHT=0.", "WEIGHT=0.5"), 420.),
                               (source.replace("HARD", linear), 840.)]:
            result = run(exe, folder, deck)
            assert result.returncode == 0, result.stdout[-1000:]
            _, _, force, *_ = read_frame(folder / "contact_cycle_step1_5.vtk", 8)
            assert abs(sum(v[2] for v in force[4:])-expected) < 1.e-8
        for old, new, message in [
            ("WEIGHT=0.", "WEIGHT=1.1", b"WEIGHT must be in [0,1]"),
            ("PRESSURE-OVERCLOSURE=HARD", "PRESSURE-OVERCLOSURE=LINEAR", b"HARD or LINEAR"),
            ("CPSET=PAIR\nCFORCE", "CPSET=OTHER\nCFORCE", b"unknown contact output"),
            ("UPPER-1.SHELL, SNEG", "LOWER-1.SHELL, SNEG", b"contact surfaces share nodes"),
        ]:
            result = run(exe, folder, source.replace(old, new))
            assert result.returncode and message in result.stdout, result.stdout[-1000:]
    print("PASS compression, separation, force, pressure, moment, step inheritance and negative inputs")


if __name__ == "__main__":
    test_cycle(Path(sys.argv[1]).resolve())
