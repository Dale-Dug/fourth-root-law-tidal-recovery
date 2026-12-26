#!/usr/bin/env python3
"""Independent symbolic replay for the exact synchronous collision reduction.

Only SymPy and the Python standard library are required.  Every Ricci component
is computed directly from the four-dimensional metric, without using the
warped-product identities as input.  The identities checked afterwards are
the proposed reduced equations.  A non-zero residual raises AssertionError.
"""
from __future__ import annotations

import json
from pathlib import Path
import sympy as s

t, z, x, y = coords = s.symbols("t z x y", real=True)
B = s.Function("B")(t, z)
P = s.Function("P")(t, z)
d = s.Function("d", positive=True)(t, z)
f_plus, f_minus = B + P, B - P
metric = s.diag(-1, d**2, s.exp(2*f_plus), s.exp(2*f_minus))
inverse = metric.inv()

def clean(expr):
    return s.factor(s.simplify(s.expand(expr)))

Gamma = [[[s.S.Zero for _ in range(4)] for _ in range(4)] for _ in range(4)]
for a in range(4):
    for b in range(4):
        for c in range(4):
            Gamma[a][b][c] = clean(sum(
                inverse[a, q] * (s.diff(metric[q, c], coords[b])
                                 + s.diff(metric[q, b], coords[c])
                                 - s.diff(metric[b, c], coords[q])) / 2
                for q in range(4)))

Ricci = s.zeros(4)
for b in range(4):
    for c in range(4):
        Ricci[b, c] = clean(sum(
            s.diff(Gamma[a][b][c], coords[a])
            - s.diff(Gamma[a][b][a], coords[c])
            + sum(Gamma[a][a][q]*Gamma[q][b][c]
                  - Gamma[a][c][q]*Gamma[q][b][a] for q in range(4))
            for a in range(4)))

def grad_dot(F, G):
    return -s.diff(F, t)*s.diff(G, t) + s.diff(F, z)*s.diff(G, z)/d**2

def box(F):
    return (-s.diff(F, t, 2) - s.diff(d, t)*s.diff(F, t)/d
            + s.diff(F, z, 2)/d**2 - s.diff(d, z)*s.diff(F, z)/d**3)

expected = s.zeros(4)
expected[0, 0] = -s.diff(d, t, 2)/d - 2*(s.diff(B, t, 2)
                       + s.diff(B, t)**2 + s.diff(P, t)**2)
expected[0, 1] = expected[1, 0] = -2*(s.diff(B, t, z)
                       - s.diff(d, t)*s.diff(B, z)/d
                       + s.diff(B, t)*s.diff(B, z)
                       + s.diff(P, t)*s.diff(P, z))
expected[1, 1] = d*s.diff(d, t, 2) - 2*(s.diff(B, z, 2)
                       - d*s.diff(d, t)*s.diff(B, t)
                       - s.diff(d, z)*s.diff(B, z)/d
                       + s.diff(B, z)**2 + s.diff(P, z)**2)
expected[2, 2] = -s.exp(2*f_plus)*(box(f_plus) + 2*grad_dot(B, f_plus))
expected[3, 3] = -s.exp(2*f_minus)*(box(f_minus) + 2*grad_dot(B, f_minus))

checks = {}
for i in range(4):
    for j in range(4):
        residual = clean(Ricci[i, j] - expected[i, j])
        assert residual == 0, ("Ricci", i, j, residual)
        checks[f"ricci_{i}{j}"] = True

evolution = {
    s.diff(B, t, 2): -s.diff(d, t)*s.diff(B, t)/d
        + s.diff(B, z, 2)/d**2 - s.diff(d, z)*s.diff(B, z)/d**3
        - 2*s.diff(B, t)**2 + 2*s.diff(B, z)**2/d**2,
    s.diff(P, t, 2): -s.diff(d, t)*s.diff(P, t)/d
        + s.diff(P, z, 2)/d**2 - s.diff(d, z)*s.diff(P, z)/d**3
        - 2*s.diff(B, t)*s.diff(P, t)
        + 2*s.diff(B, z)*s.diff(P, z)/d**2,
    s.diff(d, t, 2): d*(grad_dot(P, P) - grad_dot(B, B)),
}
scalar = clean(sum(inverse[i, j]*Ricci[i, j] for i in range(4) for j in range(4)))
for label, expr in [("fibre_plus_under_evolution", Ricci[2, 2]),
                    ("fibre_minus_under_evolution", Ricci[3, 3]),
                    ("scalar_under_evolution", scalar)]:
    residual = clean(expr.xreplace(evolution))
    assert residual == 0, (label, residual)
    checks[label] = True

# Verify an incoming Rosen wave with its scalar constraint r''=-(p')^2 r.
u = s.symbols("u", real=True)
r = s.Function("r", positive=True)(u)
p = s.Function("p")(u)
incoming_map = {B: s.log(r), P: p, d: s.S.One}
for expr in list(Ricci):
    for derivative in expr.atoms(s.Derivative):
        counts = dict(derivative.variable_count)
        order = sum(counts.values())
        sign = (-1)**counts.get(z, 0)
        if derivative.expr == B:
            incoming_map[derivative] = sign*s.diff(s.log(r), u, order)
        elif derivative.expr == P:
            incoming_map[derivative] = sign*s.diff(p, u, order)
        elif derivative.expr == d:
            incoming_map[derivative] = s.S.Zero
for i in range(4):
    for j in range(4):
        incoming = clean(Ricci[i, j].xreplace(incoming_map))
        residual = clean(incoming.subs(s.diff(r, u, 2), -s.diff(p, u)**2*r))
        assert residual == 0, ("incoming", i, j, residual)
checks["incoming_rosen_all_ricci_components"] = True

# The repaired all-ray estimate uses the first variation of the exact
# non-affine (coordinate-time) geodesic equation.  Compute that variation
# independently, retaining the phase-speed factors before taking norms.
eta = s.symbols("eta", real=True)
vz, vx, vy = s.symbols("v_z v_x v_y", real=True)
velocity = [s.S.One, vz, vx, vy]
linear_map = {B: s.S.Zero, d: s.S.One, P: eta*P}
for plane in Gamma:
    for row in plane:
        for expr in row:
            for derivative in expr.atoms(s.Derivative):
                if derivative.expr in (B, d):
                    linear_map[derivative] = s.S.Zero
                elif derivative.expr == P:
                    linear_map[derivative] = eta*derivative

acceleration = []
for a in [1, 2, 3]:
    expr = -sum(Gamma[a][j][k]*velocity[j]*velocity[k]
                for j in range(4) for k in range(4))
    expr += velocity[a]*sum(Gamma[0][j][k]*velocity[j]*velocity[k]
                            for j in range(4) for k in range(4))
    linear = clean(s.diff(expr.xreplace(linear_map), eta).subs(eta, 0))
    acceleration.append(linear)
Qv = vx**2 - vy**2
geodesic_expected = [
    (s.diff(P, z) + vz*s.diff(P, t))*Qv,
    -2*(s.diff(P, t) + vz*s.diff(P, z))*vx + s.diff(P, t)*Qv*vx,
    2*(s.diff(P, t) + vz*s.diff(P, z))*vy + s.diff(P, t)*Qv*vy,
]
for i in range(3):
    residual = clean(acceleration[i] - geodesic_expected[i])
    assert residual == 0, ("geodesic", i, residual)
    checks[f"nonaffine_geodesic_component_{i}"] = True

# Exact minimisation, not a floating point optimisation.
c, A = s.symbols("c A", positive=True)
objective = A/c**3 + s.Rational(3, 4)*c
optimal_fourth_power = 4*A
assert clean(s.diff(objective, c).subs(A, c**4/4)) == 0
assert clean(objective.subs(A, c**4/4) - c) == 0
A_collision = 6/(5*s.sqrt(3))
assert clean(optimal_fourth_power.subs(A, A_collision) - 24/(5*s.sqrt(3))) == 0
checks["collision_constant_exact"] = True

result = {
    "producer": Path(__file__).name,
    "sympy_version": s.__version__,
    "coordinate_order": [str(q) for q in coords],
    "metric": str(metric),
    "checks": checks,
    "all_passed": all(checks.values()),
    "ricci_nonzero_formulas": {
        f"R_{i}{j}": str(clean(Ricci[i, j]))
        for i in range(4) for j in range(i, 4) if Ricci[i, j] != 0
    },
    "scalar_curvature": str(scalar),
    "nonaffine_geodesic_linearisation_z_x_y": [str(q) for q in acceleration],
    "collision_constant_fourth_power": str(24/(5*s.sqrt(3))),
    "collision_constant_decimal": str(s.N((24/(5*s.sqrt(3)))**s.Rational(1,4), 50)),
    "scope": "Exact symbolic identities only. This replay does not by itself certify PDE existence, asymptotic error constants, or a global singularity.",
}
output = Path(__file__).with_name("collision_cas_results.json")
output.write_text(json.dumps(result, indent=2) + "\n")
print(f"PASS: {len(checks)} exact symbolic checks; output {output}")
