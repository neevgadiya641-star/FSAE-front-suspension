import numpy as np
from stage1_static_geometry import HP

# Named 2D indices to avoid confusion with Stage 1's 3D [X, Y, Z] arrays
Y, Z = 0, 1

# 2D Front-View Hardpoints [Y, Z] in mm (+Y outboard, +Z up)
LI   = 0.5 * (HP["LCF"][1:] + HP["LCR"][1:])
UI   = 0.5 * (HP["UCF"][1:] + HP["UCR"][1:])
LBJ0 = HP["LBJ"][1:]
UBJ0 = HP["UBJ"][1:]
WC0  = HP["WC"][1:]
CP0  = HP["CP"][1:]

# Constant rigid link lengths (mm)
L_LOWER   = float(np.linalg.norm(LBJ0 - LI))
L_UPPER   = float(np.linalg.norm(UBJ0 - UI))
L_UPRIGHT = float(np.linalg.norm(UBJ0 - LBJ0))

# Static upright reference for rigid-body rotation of WC and CP
U0_VEC     = UBJ0 - LBJ0
U0_ANG     = float(np.arctan2(U0_VEC[Z], U0_VEC[Y]))
R_WC_LOCAL = WC0 - LBJ0
R_CP_LOCAL = CP0 - LBJ0
THETA0     = float(np.arctan2(LBJ0[Z] - LI[Z], LBJ0[Y] - LI[Y]))


def circle_intersection_2d(
    c1: np.ndarray, r1: float, c2: np.ndarray, r2: float, ref_pt: np.ndarray
) -> np.ndarray:
    """Intersection point [Y, Z] of two 2D circles closest to ref_pt (mm)."""
    d_vec = c2 - c1
    d = float(np.linalg.norm(d_vec))
    if d > r1 + r2 or d < abs(r1 - r2) or d == 0.0:
        raise ValueError(f"No valid circle intersection: d={d:.4f}, r1={r1:.4f}, r2={r2:.4f}")

    a = (r1**2 - r2**2 + d**2) / (2.0 * d)
    h = np.sqrt(max(0.0, r1**2 - a**2))
    p_mid = c1 + (a / d) * d_vec
    perp = np.array([-d_vec[Z], d_vec[Y]]) / d

    root1 = p_mid + h * perp
    root2 = p_mid - h * perp
    return root1 if np.linalg.norm(root1 - ref_pt) <= np.linalg.norm(root2 - ref_pt) else root2


def rotate_2d(vec: np.ndarray, angle_rad: float) -> np.ndarray:
    """Rotates a 2D vector [Y, Z] counter-clockwise by angle_rad (radians)."""
    c, s = np.cos(angle_rad), np.sin(angle_rad)
    return np.array([c * vec[Y] - s * vec[Z], s * vec[Y] + c * vec[Z]])


def solve_for_lower_arm_angle(theta: float, prev_ubj: np.ndarray) -> dict:
    """Computes upright hardpoints, WC, CP, and camber for a lower-arm angle theta (rad).
    Camber convention: negative = top of wheel leans inboard (+Y outboard).
    """
    lbj = LI + L_LOWER * np.array([np.cos(theta), np.sin(theta)])
    ubj = circle_intersection_2d(UI, L_UPPER, lbj, L_UPRIGHT, prev_ubj)

    u_vec = ubj - lbj
    delta_phi = float(np.arctan2(u_vec[Z], u_vec[Y])) - U0_ANG
    camber_deg = -np.degrees(delta_phi)

    wc = lbj + rotate_2d(R_WC_LOCAL, delta_phi)
    cp = lbj + rotate_2d(R_CP_LOCAL, delta_phi)

    return {
        "theta": theta,
        "lbj": lbj,
        "ubj": ubj,
        "wc": wc,
        "cp": cp,
        "delta_phi": delta_phi,
        "camber_deg": camber_deg,
    }


def solve_for_wheel_bump(
    bump_mm: float, prev_theta: float, prev_ubj: np.ndarray, tol: float = 1e-12
) -> dict:
    """Solves suspension state where wheel centre Z equals WC0_Z + bump_mm via secant method."""
    target_z = WC0[Z] + bump_mm
    t0 = prev_theta
    t1 = prev_theta + (1e-4 if bump_mm >= 0.0 else -1e-4)

    s0 = solve_for_lower_arm_angle(t0, prev_ubj)
    f0 = s0["wc"][Z] - target_z

    for _ in range(50):
        s1 = solve_for_lower_arm_angle(t1, s0["ubj"])
        f1 = s1["wc"][Z] - target_z
        if abs(f1) < tol:
            return s1
        denom = f1 - f0
        if abs(denom) < 1e-15:
            break
        t_next = t1 - f1 * (t1 - t0) / denom
        t0, f0, s0 = t1, f1, s1
        t1 = t_next

    raise RuntimeError(f"Secant solver failed to converge for bump={bump_mm} mm")


def instant_centre_line_intersection(lbj: np.ndarray, ubj: np.ndarray) -> np.ndarray:
    """Front-view Instant Centre [Y, Z] by intersecting lower and upper arm lines (mm)."""
    A = np.column_stack([lbj - LI, -(ubj - UI)])
    b = UI - LI
    t, _ = np.linalg.solve(A, b)
    return LI + t * (lbj - LI)


def instant_centre_finite_diff(bump_mm: float, state: dict, eps: float = 1e-3) -> np.ndarray:
    """Front-view Instant Centre [Y, Z] via central finite-difference rigid-body pole (mm)."""
    s_plus  = solve_for_wheel_bump(bump_mm + eps, state["theta"], state["ubj"])
    s_minus = solve_for_wheel_bump(bump_mm - eps, state["theta"], state["ubj"])

    d_wc = s_plus["wc"] - s_minus["wc"]
    d_phi = s_plus["delta_phi"] - s_minus["delta_phi"]

    y_ic = state["wc"][Y] - d_wc[Z] / d_phi
    z_ic = state["wc"][Z] + d_wc[Y] / d_phi
    return np.array([y_ic, z_ic])


def run_sweep() -> dict:
    """Sweeps wheel centre bump from -25 to +25 mm in 1 mm steps and validates invariants."""
    results = {}
    for sweep in (np.arange(0.0, 25.1, 1.0), np.arange(-1.0, -25.1, -1.0)):
        prev_t, prev_u = THETA0, UBJ0.copy()
        for b in sweep:
            st = solve_for_wheel_bump(float(b), prev_t, prev_u)
            assert abs(np.linalg.norm(st["lbj"] - LI) - L_LOWER) < 1e-9
            assert abs(np.linalg.norm(st["ubj"] - UI) - L_UPPER) < 1e-9
            assert abs(np.linalg.norm(st["ubj"] - st["lbj"]) - L_UPRIGHT) < 1e-9
            results[round(float(b), 4)] = st
            prev_t, prev_u = st["theta"], st["ubj"]
    return results


if __name__ == "__main__":
    results = run_sweep()

    st0 = results[0.0]
    assert np.allclose(st0["wc"], WC0, atol=1e-9)
    assert np.allclose(st0["cp"], CP0, atol=1e-9)
    assert abs(st0["camber_deg"]) < 1e-9

    st10 = results[10.0]
    assert st10["camber_deg"] < 0.0, "Camber must be negative in bump"
    assert abs(st10["camber_deg"] - (-0.47)) < 0.03, f"Got {st10['camber_deg']:.4f} deg"

    ic_line = instant_centre_line_intersection(st0["lbj"], st0["ubj"])
    ic_fd   = instant_centre_finite_diff(0.0, st0)
    assert np.allclose(ic_line, ic_fd, atol=1e-2), f"IC mismatch: {ic_line} vs {ic_fd}"

    print("All Stage 2 checks PASSED!\n")
    print(f"Static IC (Line Intersection): Y = {ic_line[Y]:.2f} mm, Z = {ic_line[Z]:.2f} mm")
    print(f"Static IC (Finite Difference): Y = {ic_fd[Y]:.2f} mm, Z = {ic_fd[Z]:.2f} mm\n")
    print(f"{'Bump (mm)':>10} | {'Camber (deg)':>12} | {'Axle Track Chg (mm)':>19} | {'WC_Y (mm)':>10} | {'CP_Y (mm)':>10}")
    print("-" * 73)
    for b in [-25.0, -10.0, 0.0, 10.0, 25.0]:
        s = results[b]
        # Full-axle track change (2x single-corner CP lateral shift)
        axle_track_chg = 2.0 * (s["cp"][Y] - CP0[Y])
        print(f"{b:10.1f} | {s['camber_deg']:12.3f} | {axle_track_chg:19.2f} | {s['wc'][Y]:10.2f} | {s['cp'][Y]:10.2f}")