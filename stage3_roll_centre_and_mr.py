import numpy as np
from stage1_static_geometry import HP
from stage2_kinematics import (
    Y, Z, LI, THETA0,
    rotate_2d,
    solve_for_wheel_bump,
    instant_centre_line_intersection,
    run_sweep,
)

# Damper hardpoints (DL moves rigidly with the lower wishbone; DU is fixed on chassis)
DL0_X  = float(HP["DL"][0])
DL0_YZ = HP["DL"][1:]
DU_3D  = HP["DU"]
R_DL_LOCAL = DL0_YZ - LI


def damper_length_at_theta(theta: float) -> float:
    """3D eye-to-eye damper length (mm) for a given lower-arm angle theta (rad).
    Assumes lower pivot axis is parallel to X, so DL_X remains constant.
    """
    dl_yz = LI + rotate_2d(R_DL_LOCAL, theta - THETA0)
    dl_3d = np.array([DL0_X, dl_yz[Y], dl_yz[Z]])
    return float(np.linalg.norm(DU_3D - dl_3d))


def roll_centre_height_mm(cp: np.ndarray, ic: np.ndarray) -> float:
    """Front-view Roll Centre height above the ground (mm) at vehicle centreline (Y = 0).
    Evaluates the CP-to-IC line at Y = 0 and subtracts cp[Z] (instantaneous ground height
    in the chassis-fixed frame).
    """
    dy = ic[Y] - cp[Y]
    if abs(dy) < 1e-12:
        raise ValueError("CP and IC share the same Y coordinate; roll centre is undefined.")
    t = -cp[Y] / dy
    rc_z_chassis = cp[Z] + t * (ic[Z] - cp[Z])
    return float(rc_z_chassis - cp[Z])


def motion_ratio_at_bump(bump_mm: float, state: dict, eps: float = 1e-3) -> float:
    """Instantaneous Motion Ratio (dL_damper / dZ_wheel_centre) via central finite difference.
    Defined relative to wheel centre vertical travel (not contact patch).
    Positive when damper compresses (length decreases) as wheel moves up (+bump).
    """
    s_plus  = solve_for_wheel_bump(bump_mm + eps, state["theta"], state["ubj"])
    s_minus = solve_for_wheel_bump(bump_mm - eps, state["theta"], state["ubj"])

    len_plus  = damper_length_at_theta(s_plus["theta"])
    len_minus = damper_length_at_theta(s_minus["theta"])
    return float(-(len_plus - len_minus) / (2.0 * eps))


def evaluate_stage3() -> dict:
    """Computes IC, Roll Centre height above ground, damper length, and MR across -25..+25 mm."""
    sweep_states = run_sweep()
    stage3_data = {}

    for bump, st in sweep_states.items():
        ic = instant_centre_line_intersection(st["lbj"], st["ubj"])
        rc_z = roll_centre_height_mm(st["cp"], ic)
        d_len = damper_length_at_theta(st["theta"])
        mr = motion_ratio_at_bump(bump, st)

        stage3_data[bump] = {
            "ic": ic,
            "rc_z": rc_z,
            "damper_len": d_len,
            "mr": mr,
        }
    return stage3_data


if __name__ == "__main__":
    data = evaluate_stage3()
    s0 = data[0.0]

    # Tightened static and travel assertions (RC measured above ground)
    assert np.isclose(s0["rc_z"], 57.94, atol=0.1), f"Static RC: {s0['rc_z']:.2f} mm"
    assert np.isclose(data[-25.0]["rc_z"], 93.5, atol=0.2), f"Droop RC: {data[-25.0]['rc_z']:.2f} mm"
    assert np.isclose(data[25.0]["rc_z"], 22.9, atol=0.2), f"Bump RC: {data[25.0]['rc_z']:.2f} mm"
    assert np.isclose(s0["mr"], 0.658, atol=0.005), f"Static MR: {s0['mr']:.4f}"
    assert np.isclose(s0["damper_len"], 331.84, atol=0.01)

    print("All Stage 3 checks PASSED!\n")
    print(f"{'Bump (mm)':>10} | {'IC_Y (mm)':>10} | {'IC_Z (mm)':>10} | {'RC_Z_gnd (mm)':>13} | {'Damper (mm)':>11} | {'Motion Ratio':>12}")
    print("-" * 81)
    for b in [-25.0, -10.0, 0.0, 10.0, 25.0]:
        row = data[b]
        print(
            f"{b:10.1f} | {row['ic'][Y]:10.2f} | {row['ic'][Z]:10.2f} | "
            f"{row['rc_z']:13.2f} | {row['damper_len']:11.2f} | {row['mr']:12.4f}"
        )