# FSAE Front-Right Double Wishbone Suspension

2D front-view (Y-Z plane) kinematic model and CATIA V5 top-down master skeleton for a Formula Student-style front-right suspension corner with a direct-acting damper.

## Scope & Limitations
- Single corner (front-right, `+X` rear, `+Y` outboard, `+Z` up, units in mm).
- 2D front-view (`Y-Z`) kinematics only; inboard pivot axes assumed parallel to `X` (zero anti-dive).
- No tie rod modelled (bump steer and toe change are excluded).
- Rigid links and rigid tyre assumption.
- Contact patch (`CP`) is rigidly attached to the upright; real tyre shoulder roll shifts the contact point laterally by ~1–2 mm per degree of camber, so track-change values are approximate.

## Run Stage 1
```bash
pip install -r requirements.txt
python stage1_static_geometry.py