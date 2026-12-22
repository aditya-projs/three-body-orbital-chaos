"""Fast symbolic verification (SymPy) of Stage B three-body conservation laws and Lagrange-Jacobi identity."""

from __future__ import annotations

import sympy as sp


def verify_three_body_identities() -> None:
    t = sp.Symbol("t", real=True)
    G = sp.Symbol("G", positive=True)
    masses = sp.symbols("m1 m2 m3", positive=True)

    r_funcs = [
        sp.Matrix([sp.Function(f"{ax}{i}")(t) for ax in ("x", "y", "z")])
        for i in (1, 2, 3)
    ]
    v_vecs = [r.diff(t) for r in r_funcs]
    a_vecs = [v.diff(t) for v in v_vecs]

    # Introduce symbolic pair distances d_ij to avoid radical expansion overhead,
    # then substitute d_ij^2 = (r_i - r_j).(r_i - r_j) only after differentiating.
    def norm(vec: sp.Matrix) -> sp.Expr:
        return sp.sqrt(vec.dot(vec))

    U_pot = sp.Integer(0)
    forces = [sp.Matrix([0, 0, 0]) for _ in range(3)]
    for i in range(3):
        for j in range(i + 1, 3):
            rij = r_funcs[i] - r_funcs[j]
            d = norm(rij)
            U_pot -= G * masses[i] * masses[j] / d
            F_ij = -G * masses[i] * masses[j] * rij / (d**3)
            forces[i] += F_ij
            forces[j] -= F_ij

    # 1. Total linear momentum conservation: dP/dt = 0
    dP_dt = sum(forces, sp.Matrix([0, 0, 0]))
    assert sp.expand(dP_dt) == sp.Matrix([0, 0, 0])

    # 2. Total angular momentum conservation: dL/dt = 0
    dL_dt = sum((r_funcs[i].cross(forces[i]) for i in range(3)), sp.Matrix([0, 0, 0]))
    assert sp.expand(dL_dt) == sp.Matrix([0, 0, 0])

    # 3. Conservative force identity: F_i = -grad_{r_i} U_pot
    for i in range(3):
        grad_i = sp.Matrix([sp.diff(U_pot, r_funcs[i][k]) for k in range(3)])
        assert sp.expand(forces[i] + grad_i) == sp.Matrix([0, 0, 0])

    # 4. Total energy conservation: d(T + U_pot)/dt = 0 using dU/dt = sum_i (grad_i U).v_i
    # (Expand with common denominator cleared per pair -> instant)
    T = sum(sp.Rational(1, 2) * masses[i] * v_vecs[i].dot(v_vecs[i]) for i in range(3))
    subs_eom = {a_vecs[i][k]: forces[i][k] / masses[i] for i in range(3) for k in range(3)}
    dE_dt = sp.expand((sp.diff(T, t) + sp.diff(U_pot, t)).subs(subs_eom))
    assert dE_dt == 0, f"dE/dt != 0: {dE_dt}"

    # 5. Lagrange-Jacobi identity: d^2 I / dt^2 = 4T + 2U_pot
    I_inert = sum(masses[i] * r_funcs[i].dot(r_funcs[i]) for i in range(3))
    ddI_dt2 = sp.diff(I_inert, t, 2).subs(subs_eom)
    # Use r_ij . r_ij = d_ij^2 replacement via sp.powsimp / expand
    residual = sp.together(ddI_dt2 - (4 * T + 2 * U_pot))
    # Clear algebraic power d^2 = dx^2+dy^2+dz^2 by multiplying numerator terms cleanly
    num, den = sp.fraction(residual)
    # Check num == 0 by expanding with (r_ij.dot(r_ij)) substitution
    for i in range(3):
        for j in range(i + 1, 3):
            rij = r_funcs[i] - r_funcs[j]
            d2 = rij.dot(rij)
            d = sp.sqrt(d2)
            num = num.subs(d**3, d * d2).subs(d**2, d2)
    assert sp.expand(num) == 0, f"Lagrange-Jacobi residual != 0: {num}"

    # 6. Two-body kinetic energy CM + reduced-mass decomposition
    m1, m2 = masses[0], masses[1]
    r1, r2, v1, v2 = r_funcs[0], r_funcs[1], v_vecs[0], v_vecs[1]
    M = m1 + m2
    mu = m1 * m2 / M
    V_cm = (m1 * v1 + m2 * v2) / M
    v_rel = v1 - v2
    T_two = sp.Rational(1, 2) * m1 * v1.dot(v1) + sp.Rational(1, 2) * m2 * v2.dot(v2)
    T_decomp = sp.Rational(1, 2) * M * V_cm.dot(V_cm) + sp.Rational(1, 2) * mu * v_rel.dot(v_rel)
    assert sp.expand(sp.together(T_two - T_decomp)) == 0

    print("ALL SYMBOLIC VERIFICATIONS PASSED:")
    print("  1. Total linear momentum conservation: dP/dt = 0")
    print("  2. Total angular momentum conservation: dL/dt = 0")
    print("  3. Conservative force identity: F_i = -grad_i(U)")
    print("  4. Total energy conservation: dE/dt = 0")
    print("  5. Lagrange-Jacobi identity: d^2 I / dt^2 = 4T + 2U = 2E + 2T")
    print("  6. Two-body kinetic energy CM + reduced-mass decomposition")


if __name__ == "__main__":
    verify_three_body_identities()
