"""Contact geometry regression through the regular INP reader and explicit solver."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from check_contact import read_frame
from contact_smoke import run


def patch(name, kind, width, z):
    solid = kind == "C3D8R"
    levels = [z, z+1] if solid else [z]
    rows = ["*PART, NAME="+name, "*NODE, NSET=ALLN"]
    for i, height in enumerate(levels):
        for j, (x, y) in enumerate([(-1,-1), (1,-1), (1,1), (-1,1)]):
            rows.append(f"{4*i+j+1}, {width*x}, {width*y}, {height}")
    rows.append(f"*ELEMENT, TYPE={kind}, ELSET=SHELL")
    if solid:
        rows.extend(["1,1,2,3,4,5,6,7,8", "*SOLID SECTION, ELSET=SHELL, MATERIAL=STEEL", ","])
    else:
        rows.extend(["1,1,2,3,4"] if kind == "S4R" else ["1,1,2,3", "2,1,3,4"])
        rows.extend(["*SHELL SECTION, ELSET=SHELL, MATERIAL=STEEL", "1., 5"])
    return "\n".join(rows+["*END PART", ""])


def case(source, lower, upper):
    lo = lower == "C3D8R"
    hi = upper == "C3D8R"
    deck = source[:source.index("*PART,")]
    deck += patch("LOWER", lower, 2, -.5 if lo else 0.)
    deck += patch("UPPER", upper, 1, .6 if hi else 1.1)
    deck += source[source.index("*ASSEMBLY,"):]
    if lo:
        deck = deck.replace("SPOS", "S2").replace("LOWER-1.ALLN,1,6", "LOWER-1.ALLN,1,3")
    if hi:
        deck = deck.replace("SNEG", "S1").replace("UPPER-1.ALLN,4,6\n", "")
    return deck


def solve(exe, root, source, n):
    with TemporaryDirectory(dir=root) as folder:
        result = run(exe, Path(folder), source)
        assert result.returncode == 0, result.stdout[-1000:]
        for i in (0, 10, 5):
            path = Path(folder) / f"contact_cycle_step1_{i}.vtk"
            _, _, f, p, *_ = read_frame(path, n)
            if i != 5:
                assert max(p) == 0
        return [v[2] for v in f]


def test(exe):
    source = Path(__file__).with_name("contact_cycle.inp").read_text(encoding="ascii")
    with TemporaryDirectory() as root:
        for lower in ("S4R", "S3", "S3R", "C3D8R"):
            for upper in ("S4R", "S3R", "C3D8R"):
                n = 8 if lower == "C3D8R" else 4
                m = 8 if upper == "C3D8R" else 4
                f = solve(exe, root, case(source, lower, upper), n+m)
                expected = 1680. if n == m == 8 else 840.
                assert abs(sum(f[n:])-expected) < 1.e-7, (lower, upper, f)
                print(lower, upper, sum(f[n:]))
        # Shift each shell reference surface by 0.2 mm and retain the same physical gap.
        for lower in (True, False):
            parts = source.split("*SHELL SECTION,")
            j = 1 if lower else 2
            parts[j] = " OFFSET=0.2," + parts[j]
            height = "0.9" if lower else "1.3"
            shifted = "*SHELL SECTION,".join(parts).replace(",1.1\n", ","+height+"\n")
            f = solve(exe, root, shifted, 8)
            assert abs(sum(f[4:])-840.) < 1.e-7, f
        # Both reference surfaces coincide with the physical contact sides.
        parts = source.split("*SHELL SECTION,")
        parts[1] = " OFFSET=SPOS," + parts[1]
        parts[2] = " OFFSET=SNEG," + parts[2]
        shifted = "*SHELL SECTION,".join(parts).replace(",1.1\n", ",0.1\n")
        f = solve(exe, root, shifted, 8)
        assert abs(sum(f[4:])-840.) < 1.e-7, f
        # Frictionless in-plane translation leaves the normal resultant unchanged.
        sliding = source.replace("UPPER-1.ALLN,1,2", "UPPER-1.ALLN,2,2")
        sliding = sliding.replace("*OUTPUT,", "UPPER-1.ALLN,1,1,0.5\n*OUTPUT,")
        f = solve(exe, root, sliding, 8)
        assert abs(sum(f[4:])-840.) < 1.e-7 and abs(f[0]-f[1]) > 1., f
        # Two independent upper patches share one main surface.
        deck = source.replace("*END ASSEMBLY", """*INSTANCE, NAME=OTHER, PART=UPPER
0.25,0.,0.
*END INSTANCE
*SURFACE, TYPE=ELEMENT, NAME=SECOND
OTHER.SHELL, SNEG
*END ASSEMBLY""")
        deck = deck.replace("*STEP,", "OTHER.ALLN,1,2\nOTHER.ALLN,4,6\n*STEP,")
        deck = deck.replace("UPPER_BOTTOM, LOWER_TOP", """UPPER_BOTTOM, LOWER_TOP
*CONTACT PAIR, INTERACTION=FRICTIONLESS, MECHANICAL CONSTRAINT=PENALTY, WEIGHT=0., CPSET=MORE
SECOND, LOWER_TOP""").replace("*OUTPUT,", "OTHER.ALLN,3,3,-0.11\n*OUTPUT,")
        for request, expected in [(", CPSET=PAIR",840.), ("",1680.)]:
            selected = deck.replace("*CONTACT OUTPUT, CPSET=PAIR", "*CONTACT OUTPUT"+request)
            f = solve(exe, root, selected, 12)
            assert abs(sum(f[:4])+expected) < 1.e-7, f
    print("PASS contact geometry and CPSET")


if __name__ == "__main__":
    test(Path(sys.argv[1]).resolve())
