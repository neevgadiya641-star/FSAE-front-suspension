import numpy as np

# Baseline Hardpoints: [X, Y, Z] in mm (+X rear, +Y outboard, +Z up)
HP = {
    "WC":  np.array([0.0,    600.0, 230.0]),
    "CP":  np.array([0.0,    600.0,   0.0]),
    "LBJ": np.array([0.0,    565.0, 135.0]),
    "UBJ": np.array([17.0,   540.0, 325.0]),
    "LCF": np.array([-150.0, 220.0, 130.0]),
    "LCR": np.array([150.0,  220.0, 130.0]),
    "UCF": np.array([-130.0, 260.0, 275.0]),
    "UCR": np.array([130.0,  260.0, 275.0]),
    "DL":  np.array([0.0,    480.0, 134.0]),
    "DU":  np.array([0.0,    330.0, 430.0]),
}

def arm_length_yz(inboard_pt, ball_joint):
    """Front-view (Y-Z) projected arm length in mm."""
    dy = ball_joint[1] - inboard_pt[1]
    dz = ball_joint[2] - inboard_pt[2]
    return float(np.hypot(dy, dz))

# Test karo (Lower aur Upper arm ke inboard midpoints)
li = 0.5 * (HP["LCF"] + HP["LCR"])
ui = 0.5 * (HP["UCF"] + HP["UCR"])

lower_len = arm_length_yz(li, HP["LBJ"])
upper_len = arm_length_yz(ui, HP["UBJ"])

print(f"Lower Arm: {lower_len:.2f} mm")
print(f"Upper Arm: {upper_len:.2f} mm")

assert np.isclose(lower_len, 345.04, atol=0.01)
assert np.isclose(upper_len, 284.43, atol=0.01)
print("Step 1 PASSED!")

def kingpin_inclination_deg(lbj, ubj):
    """Front-view (Y-Z) tilt of steering axis in degrees."""
    dy = lbj[1] - ubj[1]  # UBJ is inboard of LBJ
    dz = ubj[2] - lbj[2]
    return float(np.degrees(np.arctan2(dy, dz)))

def caster_angle_deg(lbj, ubj):
    """Side-view (X-Z) tilt of steering axis in degrees."""
    dx = ubj[0] - lbj[0]  # UBJ is rearward (+X) of LBJ
    dz = ubj[2] - lbj[2]
    return float(np.degrees(np.arctan2(dx, dz)))

kpi = kingpin_inclination_deg(HP["LBJ"], HP["UBJ"])
caster = caster_angle_deg(HP["LBJ"], HP["UBJ"])

print(f"KPI:    {kpi:.2f} deg")
print(f"Caster: {caster:.2f} deg")

assert np.isclose(kpi, 7.50, atol=0.01)
assert np.isclose(caster, 5.11, atol=0.01)
print("Step 2 PASSED!")

def kingpin_ground_intercept(lbj, ubj):
    """Point [X, Y, 0] where steering axis hits the ground (Z = 0)."""
    direction = ubj - lbj
    t = -lbj[2] / direction[2]
    return lbj + t * direction

def scrub_radius_mm(lbj, ubj, cp):
    """Lateral distance (Y) at ground between kingpin intercept and CP."""
    ground_pt = kingpin_ground_intercept(lbj, ubj)
    return float(cp[1] - ground_pt[1])

def mechanical_trail_mm(lbj, ubj, cp):
    """Longitudinal distance (X) at ground between kingpin intercept and CP."""
    ground_pt = kingpin_ground_intercept(lbj, ubj)
    return float(cp[0] - ground_pt[0])

def damper_length_3d(dl, du):
    """Static 3D eye-to-eye length of the damper in mm."""
    return float(np.linalg.norm(du - dl))

scrub = scrub_radius_mm(HP["LBJ"], HP["UBJ"], HP["CP"])
trail = mechanical_trail_mm(HP["LBJ"], HP["UBJ"], HP["CP"])
damper_len = damper_length_3d(HP["DL"], HP["DU"])

print(f"Scrub Radius:     {scrub:.2f} mm")
print(f"Mechanical Trail: {trail:.2f} mm")
print(f"Damper Length:    {damper_len:.2f} mm")

assert np.isclose(scrub, 17.24, atol=0.01)
assert np.isclose(trail, 12.08, atol=0.01)
assert np.isclose(damper_len, 331.84, atol=0.01)
print("Step 3 PASSED! Stage 1 Complete!")