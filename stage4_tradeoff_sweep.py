import numpy as np
import matplotlib.pyplot as plt
from stage1_static_geometry import HP
from stage2_kinematics import (
    solve_for_wheel_bump,
    instant_centre_line_intersection,
    run_sweep,
)
from stage3_roll_centre_and_mr import damper_length_at_theta, roll_centre_height_mm


def evaluate_ui_z(ui_z: float) -> dict:
    """Runs -25..+25 mm bump sweep for a given UCF/UCR Z height (mm) by reusing Stage 2."""
    ui = np.array([0.5 * (HP["UCF"][1] + HP["UCR"][1]), ui_z])
    # Reuses Stage 2's solver and its 1e-9 link-length asserts at every bump step
    sweep_states = run_sweep(ui=ui)
    results = {}

    for bump, st in sweep_states.items():
        ic = instant_centre_line_intersection(st["lbj"], st["ubj"], ui=ui)
        rc_z = roll_centre_height_mm(st["cp"], ic)

        eps = 1e-3
        s_p = solve_for_wheel_bump(bump + eps, st["theta"], st["ubj"], ui=ui)
        s_m = solve_for_wheel_bump(bump - eps, st["theta"], st["ubj"], ui=ui)
        mr = -(damper_length_at_theta(s_p["theta"]) - damper_length_at_theta(s_m["theta"])) / (2.0 * eps)

        results[bump] = {
            "camber_deg": st["camber_deg"],
            "rc_z": rc_z,
            "mr": float(mr),
        }
    return results


if __name__ == "__main__":
    ui_z_values = [255.0, 265.0, 275.0, 285.0, 295.0]
    bumps = np.arange(-25.0, 25.1, 1.0)
    all_runs = {z_val: evaluate_ui_z(z_val) for z_val in ui_z_values}

    # Regression asserts: UI_Z = 275 mm (v1) must reproduce Stage 2 & Stage 3
    r275 = all_runs[275.0]
    assert np.isclose(r275[25.0]["camber_deg"], -1.231, atol=0.005), f"Got {r275[25.0]['camber_deg']:.4f}"
    assert np.isclose(r275[0.0]["rc_z"], 57.94, atol=0.1), f"Got {r275[0.0]['rc_z']:.4f}"
    assert np.isclose(r275[0.0]["mr"], 0.658, atol=0.003), f"Got {r275[0.0]['mr']:.4f}"
    print("Stage 4 regression checks PASSED!\n")

    # Summary trade-off table
    print(
        f"{'UI_Z (mm)':>10} | {'Static RC (mm)':>14} | {'RC drop droop->bump (mm)':>24} | "
        f"{'Camber @+25 (deg)':>17} | {'Gain/10mm @0':>12} | {'Static MR':>10}"
    )
    print("-" * 101)

    static_rcs = []
    camber_gains_10mm = []
    for z_val in ui_z_values:
        run = all_runs[z_val]
        rc_static = run[0.0]["rc_z"]
        rc_drop = run[-25.0]["rc_z"] - run[25.0]["rc_z"]
        camber_25 = run[25.0]["camber_deg"]
        gain_10 = 10.0 * (run[1.0]["camber_deg"] - run[-1.0]["camber_deg"]) / 2.0
        mr_static = run[0.0]["mr"]

        static_rcs.append(rc_static)
        camber_gains_10mm.append(gain_10)

        tag = " (v1)" if z_val == 275.0 else ""
        print(
            f"{z_val:10.1f} | {rc_static:14.2f} | {rc_drop:24.2f} | "
            f"{camber_25:17.3f} | {gain_10:12.3f} | {mr_static:10.4f}{tag}"
        )

    # 2x2 plot: 3 travel curves + 1 trade-off chart
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    ax_cam, ax_rc, ax_mr, ax_trade = axes.flat

    for z_val in ui_z_values:
        run = all_runs[z_val]
        cambers = [run[b]["camber_deg"] for b in bumps]
        rcs     = [run[b]["rc_z"] for b in bumps]
        mrs     = [run[b]["mr"] for b in bumps]

        below_ground = min(rcs) < 0.0
        lbl = f"UI_Z = {z_val:.0f} mm"
        if z_val == 275.0:
            lbl += " (v1)"
        if below_ground:
            lbl += " [INVALID: RC < 0]"
        lw = 2.5 if z_val == 275.0 else 1.5

        ax_cam.plot(bumps, cambers, label=lbl, linewidth=lw)
        ax_rc.plot(bumps, rcs, label=lbl, linewidth=lw)
        ax_mr.plot(bumps, mrs, label=lbl, linewidth=lw)

        if below_ground:
            min_idx = int(np.argmin(rcs))
            ax_rc.annotate(
                f"RC < 0 ({rcs[min_idx]:.1f} mm)\nUI_Z = {z_val:.0f} mm",
                xy=(bumps[min_idx], rcs[min_idx]),
                xytext=(bumps[min_idx] - 22.0, rcs[min_idx] + 18.0),
                arrowprops=dict(arrowstyle="->", color="red"),
                color="red",
                fontsize=8,
            )

    ax_rc.axhline(0, color="red", linestyle="--", linewidth=1.2, label="Ground (Z = 0)")

    ax_cam.set_title("Camber vs Wheel Travel")
    ax_cam.set_ylabel("Camber (deg)")
    ax_rc.set_title("Roll Centre Height (Above Ground)")
    ax_rc.set_ylabel("RC Height (mm)")
    ax_mr.set_title("Motion Ratio vs Wheel Travel")
    ax_mr.set_ylabel("Motion Ratio (dL / dZ_wc)")

    for ax in (ax_cam, ax_rc, ax_mr):
        ax.set_xlabel("Wheel Centre Bump (mm)")
        ax.axvline(0, color="gray", linestyle="--", linewidth=0.8)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)

    # 4th plot: Camber gain per 10 mm at zero travel vs Static RC height
    ax_trade.plot(static_rcs, camber_gains_10mm, marker="o", linewidth=2.0, color="tab:blue")
    for z_val, x_rc, y_gain in zip(ui_z_values, static_rcs, camber_gains_10mm):
        lbl = f"{z_val:.0f} mm" + (" (v1)" if z_val == 275.0 else "")
        ax_trade.annotate(
            lbl,
            xy=(x_rc, y_gain),
            xytext=(6, 5),
            textcoords="offset points",
            fontsize=8.5,
            fontweight="bold" if z_val == 275.0 else "normal",
        )
    ax_trade.set_title("Design Trade-Off: Camber Gain vs Static RC Height")
    ax_trade.set_xlabel("Static Roll Centre Height (mm)")
    ax_trade.set_ylabel("Camber Gain at Zero Travel (deg / 10 mm)")
    ax_trade.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig("stage4_tradeoff_plots.png", dpi=200)
    print("\nSaved plot to stage4_tradeoff_plots.png")
    plt.show()