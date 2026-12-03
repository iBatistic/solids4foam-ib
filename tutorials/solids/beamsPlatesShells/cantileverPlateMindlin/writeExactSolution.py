#!/usr/bin/env python3
"""Write the load and the exact fields of the cantilever Mindlin plate case.

The plate 0 <= x <= L, 0 <= y <= W is clamped at x = 0, free at x = L, has
symmetry lines at y = 0 and y = W and carries the load p = p0 cos(k y),
k = pi/W. The exact solution of the Mindlin plate equations is then

    w = Wf(x) cos(k y), theta_x = X(x) cos(k y), theta_y = Y(x) sin(k y)

where Wf, X and Y satisfy a linear two-point boundary value problem in x,
with the three free edge conditions (zero shear force, bending moment and
twisting moment) at x = L. That problem is solved here by second-order
central differences on two grids with Richardson extrapolation, which gives
the reference to about nine significant figures. The shear strain is
grad(w) + theta.

The load is written to 0/finite-area/p from the template 0/finite-area/p.orig
and the exact deflection and rotation to 0/finite-area/wExact and thetaExact
for comparison. Run from the case directory after makeFaMesh.
"""

import math
import re
from pathlib import Path

# Plate dimensions, material and load, as in constant/ and
# system/blockMeshDict
L = 10.0
W = 10.0
H = 1.0
E = 2e11
NU = 0.3
KAPPA = 5.0 / 6.0
P0 = 1000.0

CASE = Path(".")
FA = CASE / "0" / "finite-area"
TEMPLATE = FA / "p.orig"


class LevyStrip:
    def __init__(self, L, W, E, nu, h, kappa, p0, n=4000):
        self.L, self.k, self.nu = L, math.pi / W, nu
        self.D = E * h**3 / (12.0 * (1.0 - nu**2))
        self.Gamma = kappa * 0.5 * E * h / (1.0 + nu)
        self.p0 = p0
        coarse = self._solve(n)
        fine = self._solve(2 * n)
        # Richardson extrapolation on the coarse nodes
        self.n = n
        self.dx = L / n
        self.u = [
            [(4.0 * fine[2 * i][c] - coarse[i][c]) / 3.0 for c in range(3)]
            for i in range(n + 1)
        ]

    def _solve(self, n):
        D, G, k, nu = self.D, self.Gamma, self.k, self.nu
        h = self.L / n
        A = [G, D, 0.5 * D * (1.0 - nu)]
        B = [
            [0.0, G, 0.0],
            [-G, 0.0, 0.5 * D * k * (1.0 + nu)],
            [0.0, -0.5 * D * k * (1.0 + nu), 0.0],
        ]
        C = [
            [-G * k * k, 0.0, G * k],
            [0.0, -0.5 * D * (1.0 - nu) * k * k - G, 0.0],
            [G * k, 0.0, -D * k * k - G],
        ]
        f = [-self.p0, 0.0, 0.0]

        def blocks(i):
            lower = [[0.0] * 3 for _ in range(3)]
            diag = [[0.0] * 3 for _ in range(3)]
            upper = [[0.0] * 3 for _ in range(3)]
            for r in range(3):
                for c in range(3):
                    a = A[r] / (h * h) if r == c else 0.0
                    b = B[r][c] / (2.0 * h)
                    lower[r][c] = a - b
                    diag[r][c] = C[r][c] - (2.0 * a)
                    upper[r][c] = a + b
            return lower, diag, upper

        # Unknowns at nodes 1..n; node 0 is clamped
        lowers, diags, uppers, rhs = [], [], [], []
        for i in range(1, n + 1):
            lo, di, up = blocks(i)
            r = f[:]
            if i == n:
                # Ghost node from the free edge conditions
                #   W' = -X, X' = -nu k Y, Y' = k X
                # u_{n+1} = u_{n-1} + 2 h T u_n
                T = [[0.0, -1.0, 0.0], [0.0, 0.0, -nu * k], [0.0, k, 0.0]]
                for rr in range(3):
                    for cc in range(3):
                        lo[rr][cc] += up[rr][cc]
                        for m in range(3):
                            di[rr][cc] += up[rr][m] * 2.0 * h * T[m][cc]
                up = [[0.0] * 3 for _ in range(3)]
            lowers.append(lo)
            diags.append(di)
            uppers.append(up)
            rhs.append(r)
        sol = _block_thomas(lowers, diags, uppers, rhs)
        return [[0.0, 0.0, 0.0]] + sol

    def _eval(self, x):
        """Wf, X, Y and their first derivatives at x by cubic interpolation."""
        n, dx = self.n, self.dx
        i = min(max(int(x / dx), 1), n - 2)
        nodes = [i - 1, i, i + 1, i + 2]
        xs = [j * dx for j in nodes]
        val = [0.0] * 3
        der = [0.0] * 3
        for a in range(4):
            la = 1.0
            dla = 0.0
            for b in range(4):
                if b != a:
                    la *= (x - xs[b]) / (xs[a] - xs[b])
            for b in range(4):
                if b != a:
                    term = 1.0 / (xs[a] - xs[b])
                    for c in range(4):
                        if c != a and c != b:
                            term *= (x - xs[c]) / (xs[a] - xs[c])
                    dla += term
            for c in range(3):
                val[c] += la * self.u[nodes[a]][c]
                der[c] += dla * self.u[nodes[a]][c]
        return val, der

    def w(self, x, y):
        return self._eval(x)[0][0] * math.cos(self.k * y)

    def theta(self, x, y):
        v = self._eval(x)[0]
        return v[1] * math.cos(self.k * y), v[2] * math.sin(self.k * y)

    def Q(self, x, y):
        v, d = self._eval(x)
        k = self.k
        return (
            self.Gamma * (d[0] + v[1]) * math.cos(k * y),
            self.Gamma * (-k * v[0] + v[2]) * math.sin(k * y),
        )

    def M(self, x, y):
        """Mxx, Myy, Mxy."""
        v, d = self._eval(x)
        k, nu, D = self.k, self.nu, self.D
        c, s = math.cos(k * y), math.sin(k * y)
        return (
            D * (d[1] + nu * k * v[2]) * c,
            D * (k * v[2] + nu * d[1]) * c,
            0.5 * D * (1.0 - nu) * (-k * v[1] + d[2]) * s,
        )

    def p(self, x, y):
        return self.p0 * math.cos(self.k * y)


def _solve3(a, b):
    """Solve the 3x3 systems a x = b for the columns of b."""
    n = 3
    m = [row[:] + [bc for bc in brow] for row, brow in zip(a, b)]
    cols = len(b[0])
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(m[r][c]))
        m[c], m[piv] = m[piv], m[c]
        for r in range(n):
            if r != c:
                fac = m[r][c] / m[c][c]
                for j in range(c, n + cols):
                    m[r][j] -= fac * m[c][j]
    return [[m[r][n + j] / m[r][r] for j in range(cols)] for r in range(n)]


def _block_thomas(lowers, diags, uppers, rhs):
    n = len(rhs)
    cp = [None] * n
    dp = [None] * n
    d = diags[0]
    sol = _solve3(d, [uppers[0][r] + [rhs[0][r]] for r in range(3)])
    cp[0] = [row[:3] for row in sol]
    dp[0] = [row[3] for row in sol]
    for i in range(1, n):
        lo = lowers[i]
        d = [
            [diags[i][r][c] - sum(lo[r][m] * cp[i - 1][m][c] for m in range(3))
             for c in range(3)]
            for r in range(3)
        ]
        r_ = [rhs[i][r] - sum(lo[r][m] * dp[i - 1][m] for m in range(3)) for r in range(3)]
        sol = _solve3(d, [uppers[i][r] + [r_[r]] for r in range(3)])
        cp[i] = [row[:3] for row in sol]
        dp[i] = [row[3] for row in sol]
    x = [None] * n
    x[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = [dp[i][r] - sum(cp[i][r][m] * x[i + 1][m] for m in range(3)) for r in range(3)]
    return x


def solution(thickness: float = H) -> LevyStrip:
    """The exact solution for the plate of the tutorial."""
    return LevyStrip(L, W, E, NU, thickness, KAPPA, P0)


def list_body(path: Path) -> str:
    text = path.read_text()
    text = text[text.index("}") + 1:]
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
    text = re.sub(r"//.*", "", text)
    match = re.search(r"(\d+)\s*\((.*)\)", text, re.DOTALL)
    if not match:
        raise SystemExit(f"no list found in {path}")
    return match.group(2)


def face_centre(points, face) -> tuple[float, float]:
    """Area-weighted centre of a polygon, as OpenFOAM computes it."""
    n = len(face)
    px = sum(points[i][0] for i in face) / n
    py = sum(points[i][1] for i in face) / n
    if n == 3:
        return px, py
    sum_a = sum_ax = sum_ay = 0.0
    for i in range(n):
        x1, y1 = points[face[i]][0], points[face[i]][1]
        x2, y2 = points[face[(i + 1) % n]][0], points[face[(i + 1) % n]][1]
        area = abs((x1 - px) * (y2 - py) - (x2 - px) * (y1 - py))
        sum_a += area
        sum_ax += area * (x1 + x2 + px) / 3.0
        sum_ay += area * (y1 + y2 + py) / 3.0
    return sum_ax / sum_a, sum_ay / sum_a


def write_field(template: str, name: str, cls: str, dimensions: str, values) -> None:
    """Write an area field with the given face values and plain edge values."""
    text = template.replace("object      p;", f"object      {name};")
    text = text.replace("areaScalarField", cls)
    text = re.sub(r"dimensions\s+\[[^\]]*\];", f"dimensions      {dimensions};", text)
    text = re.sub(r"//\s*Template for the load.*?\n\n", "", text, flags=re.DOTALL)
    if cls == "areaVectorField":
        body = "\n".join("(%.10g %.10g 0)" % v for v in values)
        entry = "internalField   nonuniform List<vector>\n%d\n(\n%s\n)\n;" % (len(values), body)
    else:
        body = "\n".join("%.10g" % v for v in values)
        entry = "internalField   nonuniform List<scalar>\n%d\n(\n%s\n)\n;" % (len(values), body)
    text, count = re.subn(r"internalField\s+uniform\s+[-+0-9.eE]+\s*;", entry, text)
    if count != 1:
        raise SystemExit(f"no uniform internalField found in {TEMPLATE}")
    (FA / name).write_text(text)
    print(f"Wrote {name} on {len(values)} faces")


def read_thickness() -> float:
    """Plate thickness from constant/solidProperties."""
    text = (CASE / "constant" / "solidProperties").read_text()
    match = re.search(r"plateThickness\s+plateThickness\s*\[[^\]]*\]\s*([-+0-9.eE]+)\s*;", text)
    if not match:
        raise SystemExit("plateThickness not found in constant/solidProperties")
    return float(match.group(1))


def main() -> None:
    poly = CASE / "constant" / "polyMesh"
    labels_file = CASE / "constant" / "finite-area" / "faMesh" / "faceLabels"
    if not (poly / "points").is_file() or not labels_file.is_file():
        raise SystemExit("create the mesh and run makeFaMesh before writeExactSolution.py")
    points = [
        tuple(float(v) for v in m.split())
        for m in re.findall(r"\(([^()]*)\)", list_body(poly / "points"))
    ]
    faces = [
        [int(v) for v in m.split()]
        for m in re.findall(r"\d+\s*\(([^()]*)\)", list_body(poly / "faces"))
    ]
    labels = [int(v) for v in list_body(labels_file).split()]
    centres = [face_centre(points, faces[label]) for label in labels]

    exact = solution(read_thickness())
    template = TEMPLATE.read_text()
    write_field(template, "p", "areaScalarField", "[1 -1 -2 0 0 0 0]", [exact.p(x, y) for x, y in centres])
    write_field(template, "wExact", "areaScalarField", "[0 1 0 0 0 0 0]", [exact.w(x, y) for x, y in centres])
    write_field(template, "thetaExact", "areaVectorField", "[0 0 0 0 0 0 0]", [exact.theta(x, y) for x, y in centres])


if __name__ == "__main__":
    main()
