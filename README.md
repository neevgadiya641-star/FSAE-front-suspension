# FSAE Front-Right Double-Wishbone Suspension Kinematics

A modular 2D front-view kinematic solver and parametric trade-off study for a Formula Student-style front-right double-wishbone suspension, built in Python (`numpy`, `matplotlib`) and validated against independent hand calculations (CATIA V5 skeleton cross-check pending).

## Coordinate System, Baseline & Scope
- **Baseline Origin:** Hardpoints represent an assumed Formula Student-style layout, not taken from a specific car.
- **Frame:** `+X` rear, `+Y` outboard, `+Z` up (units in mm, tyre radius `230 mm`).
- **Scope:** 2D front-view (`Y–Z`) rigid-body kinematics over `±25 mm` wheel-centre vertical travel.
- **Assumptions & Limitations:**
  - Inboard wishbone pivot axes are parallel to `X` (zero anti-dive).
  - Links and upright are rigid; no steering tie-rod is modelled (bump steer excluded).
  - Contact patch (`CP`) is rigidly attached to the upright; real tyre shoulder roll shifts the contact point laterally by ~1–2 mm per degree of camber, so track-change figures are approximate.

## Assumed Requirements & Trade-Off Decision
To evaluate upper wishbone inboard height (`UCF_Z` / `UCR_Z`, denoted `UI_Z`), the `275 mm` baseline was swept from `255 mm` to `295 mm` in `10 mm` steps against **assumed requirements (to be replaced by vehicle-level values)**:
1. **Static Roll Centre Height:** `40–65 mm` above ground (balances roll moment against jacking forces and stays above ground at full bump).
2. **Camber Gain at Zero Travel:** `-0.45° to -0.60° per 10 mm` bump (partially offsets body roll during cornering; static camber supplies the remainder).

| `UI_Z` (mm) | Static RC (mm) | RC Drop `droop->bump` (mm) | Camber @ `+25 mm` (deg) | Gain / 10 mm @ `0` (deg) | Static MR | Status |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 255.0 | 84.94 | 69.59 | -1.707 | -0.660 | 0.6502 | Rejected (RC too high) |
| 265.0 | 71.58 | 70.06 | -1.471 | -0.566 | 0.6541 | Rejected (RC above target) |
| **275.0 (v1)** | **57.94** | **70.59** | **-1.231** | **-0.470** | **0.6580** | **Selected (v1)** |
| 285.0 | 44.00 | 71.15 | -0.985 | -0.371 | 0.6621 | Rejected (low camber gain) |
| 295.0 | 29.75 | 71.69 | -0.735 | -0.271 | 0.6663 | **Invalid** (RC = `-5.9 mm` @ `+25 mm`) |

**Key Findings & Design Margin:**
- **Trade-off rate:** Raising `UI_Z` by `10 mm` lowers static RC by `~14 mm` and reduces camber at `+25 mm` bump by `~0.24°`.
- **Feasible window & margin:** Against the assumed targets, the feasible window is **`UI_Z ≈ 270–277 mm`** (`270 mm`: RC `64.8 mm`, gain `-0.518°/10 mm`; `277 mm`: RC `55.2 mm`, gain `-0.450°/10 mm`). The `275 mm` v1 baseline meets both targets and stays safely above ground (`22.94 mm`) at full bump, but sits only `2 mm` inside the camber-gain limit. Centring it at **`273–274 mm`** is a more robust v2 choice.
- **Roll centre migration:** The `~70.6 mm` above-ground drop over `±25 mm` travel is dominated by the `50 mm` ride-height change; the geometry-driven chassis-frame shift is a moderate `~20.6 mm` (`68.6 mm` to `48.0 mm`). Sweeping `UI_Z` shifts the curve vertically (`69.6` to `71.7 mm` drop) but does not reduce migration—that requires changing lower-arm angle or arm-length ratio.
- **Motion ratio:** Mildly progressive (`0.644` in droop to `0.674` in bump, ~9.5% wheel-rate increase over `50 mm` travel).

![Stage 4 Trade-Off Plots](stage4_tradeoff_plots.png)

## CATIA V5 Validation Benchmarks (Baseline v1, `UI_Z = 275 mm`)
| Metric | Condition | Python Solver | CATIA V5 | Delta |
| :--- | :--- | :---: | :---: | :---: |
| Static Instant Centre (`Y, Z`) | `0 mm` | `(-620.19, 117.82) mm` | *TBD* | *TBD* |
| Camber | `-25 mm` droop | `+1.123°` | *TBD* | *TBD* |
| Camber | `+10 mm` bump | `-0.478°` | *TBD* | *TBD* |
| Camber | `+25 mm` bump | `-1.231°` | *TBD* | *TBD* |
| 3D Damper Length | `-25 mm` droop | `348.11 mm` | *TBD* | *TBD* |
| 3D Damper Length | `0 mm` static | `331.84 mm` | *TBD* | *TBD* |
| 3D Damper Length | `+25 mm` bump | `315.19 mm` | *TBD* | *TBD* |

## Baseline v1 Known Issues (For v2)
- **Damper packaging:** `331.84 mm` static eye-to-eye length is longer than typical compact FSAE coilovers.
- **Rim clearance:** UBJ packaging inside the wheel rim is tight.
- **Steering omitted:** Tie-rod hardpoints and bump-steer analysis are not yet included.

## Repository Structure & Usage
```bash
pip install -r requirements.txt
python stage1_static_geometry.py     # Hardpoints, KPI, caster, scrub, trail
python stage2_kinematics.py          # 2D circle-intersection & secant solver
python stage3_roll_centre_and_mr.py  # Above-ground RC & 3D damper motion ratio
python stage4_tradeoff_sweep.py      # UI_Z parametric sweep & 2x2 trade-off plots
```