#!/usr/bin/env python3
"""Operadica reference: where the flux of a static line goes when the cup product changes on
one layer (Section 7.2 and Fig. 22 of Xu and Chen, arXiv:2410.11034; continuation of
cslayer_reference.py and cstwist_reference.py).

A static line runs along tau at (X0, Y0).  Below the layer the cup product is
DisplacedCup[(1, 1, 1)], above it DisplacedCup[(-1, 1, 1)], with the rules F and F' of
cslayer_reference.py on the layer.  All fluxes are those of the real part of dA^cl, in units
of the total flux of the line.

  plaquette (i, j) of the plane tau: the plaquette of the (x, y) plane with the corner
      (X0 + i, Y0 + j); its centre is at (i + 1/2, j + 1/2) from the line.
  arms: NE (r, r), NW (-1 - r, r), SW (-1 - r, -1 - r), SE (r, -1 - r), r = 0, 1, 2, ...
  half planes through the line: E (y = Y0, x > X0), N (x = X0, y > Y0), W, S.
  c_E, c_N, c_W, c_S: the flux that crosses the half plane, summed over tau, positive in the
      sense E -> N -> W -> S (the sense in which the displacement of the cup product turns,
      from (1, 1) to (-1, 1)).

Statement 1 was written before the computation.  Statements 2-5 were found with a version of
this program with numpy (not in the repository) and are reproduced here.

1. The phases of cslayer_reference.py are twice the flux that crosses a half plane:
       x = -2 c_E,   y = -2 c_N,
   with c_E = c_W, c_N = c_S and c_N - c_E = e / 2 (conservation of flux; e is the flux in
   the quadrants of the diagonal minus the flux in the two others).  So x + y = -(4 c_E + e).
2. Far below the layer the flux sits on the arms NE and SW, with alternating signs (compare
   Fig. 18(b) of the paper): at beta / k = 1 / 64 the plaquettes (r, r) carry 0.81, -0.55,
   0.37, -0.25, 0.17, ...  Far above it sits on the arms NW and SE, with the same numbers.
3. In time (tau): the arm SW ends before the layer, and at the distance r it ends about r
   planes before it; the arm NW starts after the layer, at the distance r about r planes
   after it.  The arm NE ends and the arm SE starts at the layer, at all distances within
   two planes.  (Section 7.2: "For the flux component located distance r from the anyon,
   the rotation roughly takes a time span of r / c".)
4. The flux that crosses the half plane E does so next to the line: more than 0.95 of c_E
   within two lattice spacings.  Across the half plane N the flux at the distance d has the
   sign of the tube (d, d) of the arm NE for d >= 1 (the sense NE -> NW), with 0.2 to 0.35
   of its size for 2 <= d <= 6, and these alternating terms nearly cancel in the sum.
5. So the flux does not cross the half planes as rigid tubes would.  If every tube carried
   its flux from NE to NW and from SW to SE, then c_N = (1 + e) / 4, c_E = (1 - e) / 4 and
   x + y = -1.  The computation at beta / k = 1 / 64 gives c_N = -0.15 (F) and -0.04 (F'),
   c_E = -0.56 (F) and -0.44 (F'), and x + y = +1.41 and +0.96: most of the flux that
   changes its quadrant crosses E and W next to the line, in the other sense, and how much
   crosses depends on the rule of the layer.

Run:  python3 reference/csflow_reference.py      (about one minute)
Only the standard library is used.
"""

import math

import cslayer_reference as cl
import csframing_reference as cf

LEVEL = 2
X0 = Y0 = 8


def static_line(ratio, size, length, product):
    """the three kinds of flux around the line at (X0, Y0): functions of (i, j, tau)"""
    strip = {((i, Y0, t), (1, 3)): 1 for i in range(X0, X0 + size // 2) for t in range(length)}
    _, field = cl.responses((size, size, length), product, ratio * LEVEL, LEVEL, [strip], fields=True)
    norm = LEVEL / (2 * math.pi)

    def flux(i, j, tau, plane):
        m, n = plane
        x = (X0 + i, Y0 + j, tau)
        xm = tuple(c + (1 if a == m - 1 else 0) for a, c in enumerate(x))
        xn = tuple(c + (1 if a == n - 1 else 0) for a, c in enumerate(x))
        return norm * (field(x, m) + field(xm, n) - field(xn, m) - field(x, n)).real

    sign = 1.0 if flux(0, 0, length // 4, (1, 2)) > 0 else -1.0
    return lambda i, j, tau, plane: sign * flux(i, j, tau, plane)


def crossings(flux, lower, half, reach):
    """c_E, c_N, c_W, c_S for the distances 0 .. reach - 1 (not summed over the distance)"""
    taus = range(lower - 1 - half, lower + half)
    return {"E": [-sum(flux(d, 0, t, (1, 3)) for t in taus) for d in range(reach)],
            "W": [sum(flux(-1 - d, 0, t, (1, 3)) for t in taus) for d in range(reach)],
            "N": [-sum(flux(0, d, t, (2, 3)) for t in taus) for d in range(reach)],
            "S": [sum(flux(0, -1 - d, t, (2, 3)) for t in taus) for d in range(reach)]}


ARMS = {"NE": lambda r: (r, r), "NW": lambda r: (-1 - r, r), "SW": lambda r: (-1 - r, -1 - r), "SE": lambda r: (r, -1 - r)}


def main():
    # 1. on a small lattice at beta / k = 0.1
    size, length, lower = 24, 32, 16
    found = {}
    ry, rx = cl.rect((2, 3), (3, 3, lower - 8), 6, 16), cl.rect((1, 3), (3, 3, lower - 8), 6, 16)
    products = {"F": cl.Product(length, [(lower, length, 1)]),
                "F'": cl.Product(length, [(lower, length, 1)], cl.figure_21b(lower - 1))}
    print("1. beta / k = 0.1, 24 x 24 x 32, the layer at the cubes tau = %d: c_E, c_N from the fields, x, y from rectangles 6 x 16" % (lower - 1))
    for name in ("F", "F'"):
        flux = static_line(0.1, size, length, products[name])
        c = {key: sum(values) for key, values in crossings(flux, lower, 7, 6).items()}
        y, x = [t.imag * LEVEL / math.pi for t in cl.responses((size, size, length), products[name], 0.1 * LEVEL, LEVEL, [ry, rx])]
        print("   %-2s: c_E %+.4f, c_N %+.4f, c_W %+.4f, c_S %+.4f; -2 c_E %+.4f, x %+.4f; -2 c_N %+.4f, y %+.4f"
              % (name, c["E"], c["N"], c["W"], c["S"], -2 * c["E"], x, -2 * c["N"], y))
        assert abs(c["E"] - c["W"]) < 1e-3 and abs(c["N"] - c["S"]) < 1e-3
        assert abs(x + 2 * c["E"]) < 3e-3 and abs(y + 2 * c["N"]) < 3e-3
        found[name] = c
    e_small = cf.quadrant_difference(0.1, 64)
    print("   c_N - c_E: %.4f (F), %.4f (F'); e / 2 = %.4f"
          % (found["F"]["N"] - found["F"]["E"], found["F'"]["N"] - found["F'"]["E"], e_small / 2))
    assert all(abs(found[name]["N"] - found[name]["E"] - e_small / 2) < 3e-3 for name in found)

    # 2.-5. at beta / k = 1 / 64
    ratio, size, length, lower = 1 / 64, 32, 64, 32
    e_here = cf.quadrant_difference(ratio, 128)
    ry, rx = cl.rect((2, 3), (3, 3, lower - 16), 14, 32), cl.rect((1, 3), (3, 3, lower - 16), 14, 32)
    products = {"F": cl.Product(length, [(lower, length, 1)]),
                "F'": cl.Product(length, [(lower, length, 1)], cl.figure_21b(lower - 1))}
    print("2.-5. beta / k = 1 / 64, 32 x 32 x 64, the layer at the cubes tau = %d (between the planes %d and %d); e = %.4f"
          % (lower - 1, lower - 1, lower, e_here))
    reach = 8
    for name in ("F", "F'"):
        flux = static_line(ratio, size, length, products[name])
        below = {arm: [flux(*(place(r) + (10, (1, 2)))) for r in range(reach)] for arm, place in ARMS.items()}
        above = {arm: [flux(*(place(r) + (54, (1, 2)))) for r in range(reach)] for arm, place in ARMS.items()}
        tube = below["NE"]
        if name == "F":
            print("   2. the plane tau = 10: NE %s" % " ".join("%+.3f" % t for t in tube))
            print("                          NW %s" % " ".join("%+.3f" % t for t in below["NW"][:4]))
            print("      the plane tau = 54: NW %s" % " ".join("%+.3f" % t for t in above["NW"]))
        assert all(a * b < 0 for a, b in zip(tube, tube[1:])) and 0.75 < tube[0] < 0.85
        assert all(abs(a - b) < 3e-3 for a, b in zip(below["NE"], below["SW"]))
        assert all(abs(a - b) < 6e-3 for a, b in zip(below["NE"][:6], above["NW"][:6]))
        assert all(abs(a - b) < 6e-3 for a, b in zip(below["NE"][:6], above["SE"][:6]))
        assert max(abs(t) for t in below["NW"][1:6]) < 2e-3 and max(abs(t) for t in above["NE"][1:6]) < 2e-3

        # 3. the first and the last plane on which the tube r of an arm has more than half of its flux
        planes = range(lower - 10, lower + 11)
        present = {arm: [[t for t in planes if flux(*(place(r) + (t, (1, 2)))) / tube[r] > 0.5] for r in range(6)]
                   for arm, place in ARMS.items()}
        last_sw = [max(ts) - (lower - 1) for ts in present["SW"]]
        first_nw = [min(ts) - lower for ts in present["NW"]]
        last_ne = [max(ts) - (lower - 1) for ts in present["NE"]]
        first_se = [min(ts) - lower for ts in present["SE"]]
        print("   %-2s 3. r = 0 .. 5: the last plane of SW %s and of NE %s (from the plane below the layer),"
              % (name, last_sw, last_ne))
        print("         the first plane of NW %s and of SE %s (from the plane above the layer)" % (first_nw, first_se))
        assert all(abs(t + r) <= 1 for r, t in enumerate(last_sw)) and all(abs(t - r) <= 1 for r, t in enumerate(first_nw))
        assert last_sw[5] <= -4 and first_nw[5] >= 4
        assert all(abs(t) <= 2 for t in last_ne) and all(abs(t) <= 2 for t in first_se)

        # 1., 4., 5. the flux across the half planes
        parts = crossings(flux, lower, 16, reach)
        c = {key: sum(values) for key, values in parts.items()}
        y, x = [t.imag * LEVEL / math.pi for t in cl.responses((size, size, length), products[name], ratio * LEVEL, LEVEL, [ry, rx])]
        print("      1. c_E %+.4f, c_N %+.4f; -2 c_E %+.4f, x %+.4f; -2 c_N %+.4f, y %+.4f; c_N - c_E %.4f, e / 2 %.4f"
              % (c["E"], c["N"], -2 * c["E"], x, -2 * c["N"], y, c["N"] - c["E"], e_here / 2))
        assert abs(c["E"] - c["W"]) < 1e-3 and abs(c["N"] - c["S"]) < 1e-3
        assert abs(x + 2 * c["E"]) < 0.01 and abs(y + 2 * c["N"]) < 0.03 and abs(c["N"] - c["E"] - e_here / 2) < 0.02
        near = sum(parts["E"][:2]) / c["E"]
        ratios = [parts["N"][d] / tube[d] for d in range(reach)]
        print("      4. across E at the distances 0 .. 3: %s; the part within two lattice spacings %.3f"
              % (" ".join("%+.4f" % t for t in parts["E"][:4]), near))
        print("         across N at the distances 0 .. 7: %s" % " ".join("%+.4f" % t for t in parts["N"]))
        print("         divided by the tube (d, d) of NE: %s" % " ".join("%+.2f" % t for t in ratios))
        assert near > 0.95 and all(0.2 < t < 0.35 for t in ratios[2:7]) and ratios[1] > 0.1
        rigid = ((1 - e_here) / 4, (1 + e_here) / 4)
        print("      5. rigid tubes from NE to NW would give c_E %+.4f, c_N %+.4f, x + y = -1; here x + y = %+.4f"
              % (rigid[0], rigid[1], x + y))
        assert c["E"] < -0.4 and c["N"] < 0 and x + y > 0.9
        found[name] = (c["E"], c["N"], x + y)
    assert abs(found["F"][0] + 0.556) < 5e-3 and abs(found["F'"][0] + 0.4415) < 5e-3
    assert abs(found["F"][2] - 1.415) < 6e-3 and abs(found["F'"][2] - 0.959) < 6e-3
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
