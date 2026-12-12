"""digitize_dr16_params.py -- read the 3D parameters x(T), y(T), z(T), g_3^2/T of D'Onofrio &
Rummukainen (arXiv:1508.07161, Fig. "params", file params.eps of the arXiv source) as DATA.

The EPS (Grace output) is parsed as text only: polylines ("x y m", "x y l", "s") and text labels
("(...) show").  It is never executed or rendered.  Axis calibration is derived from the printed
tick labels: each numeric y-axis label is attached to the nearest tick mark above its baseline,
and a straight line value = a + b * Y is fitted per panel (residuals are reported).

Usage (run with python3 -I; the EPS is untrusted input):
    python3 -I tools/digitize_dr16_params.py PATH/params.eps OUT.json
"""
import hashlib
import json
import re
import sys


def parse(path):
    lines = open(path, encoding="latin-1").read().split("\n")
    polys, cur, labels = [], None, []
    for i, ln in enumerate(lines):
        t = ln.split()
        if len(t) == 3 and t[2] == "m":
            try:
                cur = [(float(t[0]), float(t[1]))]
            except ValueError:
                cur = None
        elif len(t) == 3 and t[2] == "l" and cur is not None:
            cur.append((float(t[0]), float(t[1])))
        elif ln.strip() == "s" and cur is not None:
            polys.append(cur)
            cur = None
        m = re.match(r"^\((.*)\) show$", ln.strip())
        if m:
            j = i - 1
            while j > 0 and not lines[j].strip().endswith(" m"):
                j -= 1
            x, y = map(float, lines[j].split()[:2])
            rot = any(("0.0000 0.0280 -0.0280" in lines[k] or "0.0000 0.0198" in lines[k]) for k in range(j, i))
            labels.append(dict(text=m.group(1), x=x, y=y, rot=rot))
    return polys, labels


def linfit(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((a - mx) ** 2 for a in xs)
    b = sum((a - mx) * (c - my) for a, c in zip(xs, ys)) / sxx
    a = my - b * mx
    res = max(abs(a + b * u - v) for u, v in zip(xs, ys))
    return a, b, res


def main(eps, out):
    polys, labels = parse(eps)
    curves = [p for p in polys if len(p) >= 8]
    ticks = [p for p in polys if len(p) == 2]
    hticks = sorted({round(p[0][1], 4) for p in ticks if abs(p[0][1] - p[1][1]) < 1e-9})
    vticks = sorted({round(p[0][0], 4) for p in ticks if abs(p[0][0] - p[1][0]) < 1e-9})
    num = re.compile(r"^-?\d+(\.\d+)?$")
    # T axis: labels below the frame
    tl = [l for l in labels if num.match(l["text"]) and l["y"] < 0.09]
    tcal = []
    for l in tl:
        xt = min(vticks, key=lambda v: abs(v - (l["x"] + 0.02)))
        tcal.append((xt, float(l["text"])))
    aT, bT, rT = linfit([c[0] for c in tcal], [c[1] for c in tcal])
    # y-axis panels: labels left of the frame, grouped by the panel band that contains them
    yl = [l for l in labels if num.match(l["text"]) and l["x"] < 0.14 and l["y"] > 0.09 and not l["rot"]]
    bands = [(0.1, 0.3, "z"), (0.3, 0.5, "x"), (0.5, 0.7, "y"), (0.7, 0.9, "g3sq_over_T")]
    cal = {}
    for lo, hi, name in bands:
        pts = []
        for l in yl:
            above = [h for h in hticks if 0.0 < h - l["y"] < 0.02]
            if above and lo - 1e-6 <= min(above) <= hi + 1e-6:
                pts.append((min(above), float(l["text"])))
        a, b, r = linfit([p[0] for p in pts], [p[1] for p in pts])
        cal[name] = dict(a=a, b=b, max_label_residual=r, n_labels=len(pts), band=[lo, hi])
    data = {}
    for c in curves:
        ymid = sum(p[1] for p in c) / len(c)
        name = [n for lo, hi, n in bands if lo <= ymid <= hi][0]
        data[name] = [[aT + bT * p[0], cal[name]["a"] + cal[name]["b"] * p[1]] for p in c]
    sha = hashlib.sha256(open(eps, "rb").read()).hexdigest()
    res = dict(source="D'Onofrio & Rummukainen, arXiv:1508.07161, arXiv source file params.eps",
               eps_sha256=sha, method="text parse of Grace EPS polylines; linear axis calibration from tick labels",
               T_axis=dict(a=aT, b=bT, max_label_residual=rT, n_labels=len(tcal)), calibration=cal,
               curves=data)
    json.dump(res, open(out, "w"), indent=1)
    for k, v in data.items():
        print(k, len(v), v[0], v[-1])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
