import numpy as np
from stage1_static_geometry import HP

Y, Z = 0, 1

LI   = 0.5 * (HP["LCF"][1:] + HP["LCR"][1:])
UI   = 0.5 * (HP["UCF"][1:] + HP["UCR"][1:])
LBJ0 = HP["LBJ"][1:]
UBJ0 = HP["UBJ"][1:]
WC0  = HP["WC"][1:]
CP0  = HP["CP"][1:]

L_LOWER   = float(np.linalg.norm(LBJ0 - LI))
L_UPPER   = float(np.linalg.norm(UBJ0 - UI))
L_UPRIGHT = float(np.linalg.norm(UBJ0 - LBJ0))

U0_VEC     = UBJ0 - LBJ0
U0_ANG     = float(np.arctan2(U0_VEC[Z], U0_VEC[Y]))
R_WC_LOCAL = WC0 - LBJ0
R_CP_LOCAL = CP0 - LBJ0
THETA0     = float(np.arctan2(LBJ0[Z] - LI[Z], LBJ0[Y] - LI[Y]))


def circle_intersection_2d(c1, r1, c2, r2, ref_pt):
    d_vec = c2 - c1
    d = float(np.linalg.norm(d_vec))
    if d > r1 + r2 or d < abs(r1 - r2) or d == 0.0:
        raise ValueError(f"No valid circle intersection: d={d:.4f}")
    a = (r1**2 - r2**2 + d**2) / (2.0 * d)
    h = np.sqrt(max(0.0, r1**2 - a**2))
    p_mid = c1 + (a / d) * d_vec
    perp = np.array([-d_vec[Z], d_vec[Y]]) / d
    root1, root2 = p_mid + h * perp, p_mid - h * perp
    return root1 if np.linalg.norm(root1 - ref_pt) <= np.linalg.norm(root2 - ref_pt) else root2


def rotate_2d(vec, angle_rad):
    c, s = np.cos(angle_rad), np.sin(angle_rad)
    return np.array([c * vec[Y] - s * vec[Z], s * vec[Y] + c * vec[Z]])


def solve_for_lower_arm_angle(theta, prev_ubj, ui=UI):
    l_upper = float(np.linalg.norm(UBJ0 - ui))
    lbj = LI + L_LOWER * np.array([np.cos(theta), np.sin(theta)])
    ubj = circle_intersection_2d(ui, l_upper, lbj, L_UPRIGHT, prev_ubj)
    u_vec = ubj - lbj
    delta_phi = float(np.arctan2(u_vec[Z], u_vec[Y])) - U0_ANG
    return {
        "theta": theta,
        "lbj": lbj,
        "ubj": ubj,
        "wc": lbj + rotate_2d(R_WC_LOCAL, delta_phi),
        "cp": lbj + rotate_2d(R_CP_LOCAL, delta_phi),
        "delta_phi": delta_phi,
        "camber_deg": -np.degrees(delta_phi),
    }


def solve_for_wheel_bump(bump_mm, prev_theta, prev_ubj, tol=1e-12, ui=UI):
    target_z = WC0[Z] + bump_mm
    t0 = prev_theta
    t1 = prev_theta + (1e-4 if bump_mm >= 0.0 else -1e-4)
    s0 = solve_for_lower_arm_angle(t0, prev_ubj, ui=ui)
    f0 = s0["wc"][Z] - target_z
    for _ in range(50):
        s1 = solve_for_lower_arm_angle(t1, s0["ubj"], ui=ui)
        f1 = s1["wc"][Z] - target_z
        if abs(f1) < tol:
            return s1
        denom = f1 - f0
        if abs(denom) < 1e-15:
            break
        t_next = t1 - f1 * (t1 - t0) / denom
        t0, f0, s0 = t1, f1, s1
        t1 = t_next
    raise RuntimeError(f"Secant solver failed for bump={bump_mm} mm")


def instant_centre_line_intersection(lbj, ubj, ui=UI):
    A = np.column_stack([lbj - LI, -(ubj - ui)])
    t, _ = np.linalg.solve(A, ui - LI)
    return LI + t * (lbj - LI)


def instant_centre_finite_diff(bump_mm, state, eps=1e-3, ui=UI):
    s_plus  = solve_for_wheel_bump(bump_mm + eps, state["theta"], state["ubj"], ui=ui)
    s_minus = solve_for_wheel_bump(bump_mm - eps, state["theta"], state["ubj"], ui=ui)
    d_wc = s_plus["wc"] - s_minus["wc"]
    d_phi = s_plus["delta_phi"] - s_minus["delta_phi"]
    return np.array([state["wc"][Y] - d_wc[Z] / d_phi, state["wc"][Z] + d_wc[Y] / d_phi])


def run_sweep(ui=UI):
    l_upper = float(np.linalg.norm(UBJ0 - ui))
    results = {}
    for sweep in (np.arange(0.0, 25.1, 1.0), np.arange(-1.0, -25.1, -1.0)):
        prev_t, prev_u = THETA0, UBJ0.copy()
        for b in sweep:
            st = solve_for_wheel_bump(float(b), prev_t, prev_u, ui=ui)
            assert abs(np.linalg.norm(st["lbj"] - LI) - L_LOWER) < 1e-9
            assert abs(np.linalg.norm(st["ubj"] - ui) - l_upper) < 1e-9
            assert abs(np.linalg.norm(st["ubj"] - st["lbj"]) - L_UPRIGHT) < 1e-9
            results[round(float(b), 4)] = st
            prev_t, prev_u = st["theta"], st["ubj"]
    return results


if __name__ == "__main__":
    results = run_sweep()
    st0, st10 = results[0.0], results[10.0]
    assert np.allclose(st0["wc"], WC0, atol=1e-9)
    assert np.allclose(st0["cp"], CP0, atol=1e-9)
    assert abs(st0["camber_deg"]) < 1e-9
    assert st10["camber_deg"] < 0.0 and abs(st10["camber_deg"] - (-0.47)) < 0.03
    ic_line = instant_centre_line_intersection(st0["lbj"], st0["ubj"])
    ic_fd   = instant_centre_finite_diff(0.0, st0)
    assert np.allclose(ic_line, ic_fd, atol=1e-2)
    print("All Stage 2 checks PASSED!")