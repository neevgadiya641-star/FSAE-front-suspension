import numpy as np

# Conventions: mm, +X rear, +Y outboard (front-right corner), +Z up
TYRE_RADIUS = 230.0

HP = {
    "WC":  np.array([0.0,    600.0, 230.0]),
    "LBJ": np.array([0.0,    565.0, 135.0]),
    "UBJ": np.array([17.0,   540.0, 325.0]),
    "LCF": np.array([-150.0, 220.0, 130.0]),
    "LCR": np.array([150.0,  220.0, 130.0]),
    "UCF": np.array([-130.0, 260.0, 275.0]),
    "UCR": np.array([130.0,  260.0, 275.0]),
    "DL":  np.array([0.0,    480.0, 134.0]),
    "DU":  np.array([0.0,    330.0, 430.0]),
}
# Derive static contact patch directly from wheel centre and tyre radius
HP["CP"] = HP["WC"] - np.array([0.0, 0.0, TYRE_RADIUS])


def link_length_yz(pt_a: np.ndarray, pt_b: np.ndarray) -> float:
    """Front-view (Y-Z) projected link length between two points (mm)."""
    dy = pt_b[1] - pt_a[1]
    dz = pt_b[2] - pt_a[2]
    return float(np.hypot(dy, dz))


def kingpin_inclination_deg(lbj: np.ndarray, ubj: np.ndarray) -> float:
    """KPI angle in Y-Z plane for front-right corner (+Y outboard), in degrees.
    Positive when UBJ is inboard of LBJ.
    """
    dy = lbj[1] - ubj[1]
    dz = ubj[2] - lbj[2]
    return float(np.degrees(np.arctan2(dy, dz)))


def caster_angle_deg(lbj: np.ndarray, ubj: np.ndarray) -> float:
    """Caster angle in X-Z plane for front-right corner (+X rear), in degrees.
    Positive when UBJ is rearward of LBJ.
    """
    dx = ubj[0] - lbj[0]
    dz = ubj[2] - lbj[2]
    return float(np.degrees(np.arctan2(dx, dz)))


def kingpin_ground_intercept(lbj: np.ndarray, ubj: np.ndarray) -> np.ndarray:
    """Point [X, Y, 0] where the steering axis intersects the ground plane (Z = 0), in mm."""
    direction = ubj - lbj
    t = -lbj[2] / direction[2]
    return lbj + t * direction


def scrub_radius_mm(lbj: np.ndarray, ubj: np.ndarray, cp: np.ndarray) -> float:
    """Lateral scrub radius at Z = 0 (mm).
    Positive when kingpin ground intercept is inboard of contact patch.
    """
    ground_pt = kingpin_ground_intercept(lbj, ubj)
    return float(cp[1] - ground_pt[1])


def mechanical_trail_mm(lbj: np.ndarray, ubj: np.ndarray, cp: np.ndarray) -> float:
    """Longitudinal mechanical trail at Z = 0 (mm).
    Positive when contact patch is rearward (+X) of kingpin ground intercept.
    """
    ground_pt = kingpin_ground_intercept(lbj, ubj)
    return float(cp[0] - ground_pt[0])


def damper_length_3d(dl: np.ndarray, du: np.ndarray) -> float:
    """Static 3D eye-to-eye damper length (mm)."""
    return float(np.linalg.norm(du - dl))


def run_checks() -> None:
    """Verifies pivot-axis assumptions and baseline static geometry targets."""
    # Guard assumption: inboard pivot axes are strictly parallel to X (zero anti-dive)
    assert np.allclose(HP["LCF"][1:], HP["LCR"][1:]), "Lower pivot axis is not parallel to X"
    assert np.allclose(HP["UCF"][1:], HP["UCR"][1:]), "Upper pivot axis is not parallel to X"

    li = 0.5 * (HP["LCF"] + HP["LCR"])
    ui = 0.5 * (HP["UCF"] + HP["UCR"])

    lower_len   = link_length_yz(li, HP["LBJ"])
    upper_len   = link_length_yz(ui, HP["UBJ"])
    upright_len = link_length_yz(HP["LBJ"], HP["UBJ"])
    kpi         = kingpin_inclination_deg(HP["LBJ"], HP["UBJ"])
    caster      = caster_angle_deg(HP["LBJ"], HP["UBJ"])
    scrub       = scrub_radius_mm(HP["LBJ"], HP["UBJ"], HP["CP"])
    trail       = mechanical_trail_mm(HP["LBJ"], HP["UBJ"], HP["CP"])
    damper_len  = damper_length_3d(HP["DL"], HP["DU"])

    print(f"Lower Arm (Y-Z):  {lower_len:.2f} mm")
    print(f"Upper Arm (Y-Z):  {upper_len:.2f} mm")
    print(f"Upright (Y-Z):    {upright_len:.2f} mm")
    print(f"KPI:              {kpi:.2f} deg")
    print(f"Caster:           {caster:.2f} deg")
    print(f"Scrub Radius:     {scrub:.2f} mm")
    print(f"Mechanical Trail: {trail:.2f} mm")
    print(f"Damper Length:    {damper_len:.2f} mm")

    assert np.isclose(lower_len, 345.04, atol=0.01)
    assert np.isclose(upper_len, 284.43, atol=0.01)
    assert np.isclose(upright_len, 191.64, atol=0.01)
    assert np.isclose(kpi, 7.50, atol=0.01)
    assert np.isclose(caster, 5.11, atol=0.01)
    assert np.isclose(scrub, 17.24, atol=0.01)
    assert np.isclose(trail, 12.08, atol=0.01)
    assert np.isclose(damper_len, 331.84, atol=0.01)
    print("All Stage 1 checks PASSED!")


if __name__ == "__main__":
    run_checks()