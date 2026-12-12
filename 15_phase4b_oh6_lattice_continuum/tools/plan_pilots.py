"""tools/plan_pilots.py -- pilot y-scans used only to place the production y values (Part 3).
Pilot 1: x = 0.30 (Phase-3 value) on the full 3B (beta_G, L) grid, pure SU(2), sequential scan
from the symmetric side (hot start) downwards; x = 0.0675 first-order control at beta_G = 8,
downward (hot) and upward (cold) scans.  Pilot data never enter the production fits."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GRID_3B = {6: [12, 16, 20], 8: [12, 16, 20, 24], 12: [18, 24, 30], 16: [24, 32, 40]}
items = []
ys = [round(v, 6) for v in np.arange(0.10, -0.381, -0.04)]
for bG, Ls in GRID_3B.items():
    for L in Ls:
        items.append(["scan", dict(bG=bG, L=L, x=0.30, z=0.0, u1=False, start="hot", ys=ys,
                                   n_therm0=2000, n_therm=300, n_meas=1500, n_or=4)])
ysA = [round(v, 6) for v in np.arange(0.004, -0.0201, -0.003)]
for L in [12, 16]:
    items.append(["scan", dict(bG=8, L=L, x=0.0675, z=0.0, u1=False, start="hot", ys=ysA,
                               n_therm0=2000, n_therm=500, n_meas=2000, n_or=4)])
    items.append(["scan", dict(bG=8, L=L, x=0.0675, z=0.0, u1=False, start="cold", ys=ysA[::-1],
                               n_therm0=2000, n_therm=500, n_meas=2000, n_or=4)])
out = os.path.join(HERE, "results", "raw", "plans", "pilot1.json")
json.dump({"items": items, "log": os.path.join(HERE, "results", "raw", "pilot1.log")}, open(out, "w"), indent=1)
print(out, len(items))
