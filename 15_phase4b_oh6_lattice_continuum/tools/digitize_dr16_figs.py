"""digitize_dr16_figs.py -- read two figures of D'Onofrio & Rummukainen (arXiv:1508.07161) as DATA:

  phi22_max_cont.eps : pseudocritical temperature T_c(beta_G) (position of the susceptibility
                       maximum) vs 1/beta_G with error bars, and the linear continuum extrapolation
  phi22_vol_zoom.eps : susceptibility chi(T) for L/a = 24, 32, 60 (symbols with error bars and the
                       reweighted curves)

The EPS files (Grace output, arXiv source) are parsed as text only (polylines, EARC symbols, filled
polygons, text labels); nothing is executed or rendered.  Axis calibration uses the printed tick
labels matched to grid lines / tick marks; residuals of the calibration are reported.

Usage (untrusted input -> python3 -I):
  python3 -I tools/digitize_dr16_figs.py DIR_WITH_EPS OUT.json
"""
import hashlib
import json
import os
import re
import sys


def tokens(path):
    return open(path, encoding="latin-1").read().split("\n")


def parse(path):
    """Return polylines (with the fill colour that follows a closed path), EARC circles and labels."""
    L = tokens(path)
    polys, arcs, labels = [], [], []
    cur = None
    for i, ln in enumerate(L):
        t = ln.split()
        if len(t) == 3 and t[2] == "m":
            try:
                cur = [(float(t[0]), float(t[1]))]
            except ValueError:
                cur = None
            continue
        if len(t) == 3 and t[2] == "l" and cur is not None:
            cur.append((float(t[0]), float(t[1])))
            continue
        if cur is not None and ln.strip() in ("s", "c"):
            fill = None
            if ln.strip() == "c":
                for k in range(i + 1, min(i + 5, len(L))):
                    mm = re.match(r"^(Color\d+) SC$", L[k].strip())
                    if mm and L[k + 1].strip() == "fill":
                        fill = mm.group(1)
                        break
            polys.append(dict(pts=cur, closed=ln.strip() == "c", fill=fill))
            cur = None
            continue
        m = re.match(r"^n?\s*([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) 0 360 EARC c$", ln.strip())
        if m:
            fill = None
            for k in range(i + 1, min(i + 5, len(L))):
                mm = re.match(r"^(Color\d+) SC$", L[k].strip())
                if mm and L[k + 1].strip() == "fill":
                    fill = mm.group(1)
                    break
            arcs.append(dict(x=float(m.group(1)), y=float(m.group(2)), fill=fill))
        m = re.match(r"^\((.*)\) show$", ln.strip())
        if m:
            j = i - 1
            while j > 0 and not L[j].strip().endswith(" m"):
                j -= 1
            x, y = map(float, L[j].split()[:2])
            labels.append(dict(text=m.group(1), x=x, y=y))
    return polys, arcs, labels


def linfit(us, vs):
    n = len(us)
    mu, mv = sum(us) / n, sum(vs) / n
    b = sum((u - mu) * (v - mv) for u, v in zip(us, vs)) / sum((u - mu) ** 2 for u in us)
    a = mv - b * mu
    return a, b, max(abs(a + b * u - v) for u, v in zip(us, vs))


NUM = re.compile(r"^-?\d+(\.\d+)?$")


def axis_from_lines(lines_pos, labels, axis, frame):
    """Match numeric labels to the nearest line position (vertical lines for x, horizontal for y)."""
    pts = []
    for l in labels:
        if not NUM.match(l["text"]):
            continue
        if axis == "x" and frame[1] - 0.04 < l["y"] < frame[1] - 0.005 and l["x"] > frame[0] - 0.02:
            pos = min(lines_pos, key=lambda p: abs(p - (l["x"] + 0.0075 * len(l["text"]) / 2)))
            pts.append((pos, float(l["text"])))
        if axis == "y" and l["x"] < frame[0] - 0.005 and l["y"] > frame[1] - 0.02:
            cand = [p for p in lines_pos if 0 < p - l["y"] < 0.02]
            if cand:
                pts.append((min(cand), float(l["text"])))
    return linfit([p[0] for p in pts], [p[1] for p in pts]) + (len(pts),)


def fig_tc(path):
    polys, arcs, labels = parse(path)
    frame = (0.15, 0.55)
    vgrid = sorted({round(p["pts"][0][0], 4) for p in polys if len(p["pts"]) == 2 and
                    abs(p["pts"][0][0] - p["pts"][1][0]) < 1e-9 and abs(p["pts"][0][1] - p["pts"][1][1]) > 0.3})
    hgrid = sorted({round(p["pts"][0][1], 4) for p in polys if len(p["pts"]) == 2 and
                    abs(p["pts"][0][1] - p["pts"][1][1]) < 1e-9 and abs(p["pts"][0][0] - p["pts"][1][0]) > 0.3})
    ax, bx, rx, nx = axis_from_lines(vgrid, labels, "x", frame)
    ay, by, ry, ny = axis_from_lines(hgrid, labels, "y", frame)
    X = lambda u: ax + bx * u
    Y = lambda v: ay + by * v

    def errbar(xc, yc):
        ups = [p for p in polys if len(p["pts"]) == 2 and abs(p["pts"][0][0] - xc) < 1e-4 and
               abs(p["pts"][1][0] - xc) < 1e-4 and abs(p["pts"][0][1] - yc) < 1e-4]
        ext = [p["pts"][1][1] for p in ups]
        return (max(ext) - min(ext)) / 2 * by if len(ext) >= 2 else None

    points = []
    for a in arcs:
        points.append(dict(inv_beta_G=X(a["x"]), beta_G=1.0 / X(a["x"]), T_c=Y(a["y"]), err=errbar(a["x"], a["y"])))
    # continuum point: filled square at the 1/beta_G = 0 grid line
    sq = [p for p in polys if p["closed"] and p["fill"] and len(p["pts"]) == 4]
    cont = None
    for p in sq:
        xc = sum(q[0] for q in p["pts"]) / 4
        yc = sum(q[1] for q in p["pts"]) / 4
        if abs(X(xc)) < 0.01:
            xcb = min(vgrid, key=lambda g: abs(g - xc))
            cont = dict(inv_beta_G=X(xcb), T_c=Y(yc), err=errbar(xcb, yc))
    fit = [p for p in polys if len(p["pts"]) > 10][0]["pts"]
    line = [[X(u), Y(v)] for u, v in fit]
    slope = (line[-1][1] - line[0][1]) / (line[-1][0] - line[0][0])
    return dict(calib=dict(x=[ax, bx, rx, nx], y=[ay, by, ry, ny]), points=sorted(points, key=lambda d: d["beta_G"]),
                continuum=cont, fit_line=dict(T_at_0=line[0][1] - slope * line[0][0], slope_per_inv_beta_G=slope,
                                              n=len(line)))


def fig_vol(path):
    polys, arcs, labels = parse(path)
    frame = (0.15, 0.55)
    def major(cands, k):
        # tick marks starting on the frame edge; keep the longest ones (major ticks carry labels)
        lens = [abs(p["pts"][1][k] - p["pts"][0][k]) for p in cands]
        mx = max(ln for ln in lens if ln < 0.1)          # exclude frame edges / full grid lines
        return sorted({round(p["pts"][0][1 - k], 4) for p, ln in zip(cands, lens) if 0.75 * mx < ln < 0.1})
    vt = major([p for p in polys if len(p["pts"]) == 2 and abs(p["pts"][0][0] - p["pts"][1][0]) < 1e-9
                and abs(p["pts"][0][1] - frame[1]) < 1e-4], 1)
    ht = major([p for p in polys if len(p["pts"]) == 2 and abs(p["pts"][0][1] - p["pts"][1][1]) < 1e-9
                and abs(p["pts"][0][0] - frame[0]) < 1e-4], 0)
    ax, bx, rx, nx = axis_from_lines(vt, labels, "x", frame)
    ay, by, ry, ny = axis_from_lines(ht, labels, "y", frame)
    X = lambda u: ax + bx * u
    Y = lambda v: ay + by * v
    curves = [p["pts"] for p in polys if len(p["pts"]) > 40]
    # symbols per fill colour (legend: triangle/Color0 = L/a 24, square/Color4 = 32, circle/Color2 = 60)
    leg = {}
    for l in labels:
        m = re.match(r"^L/a = (\d+)$", l["text"])
        if m:
            near = [p for p in polys if p["closed"] and p["fill"] and abs(sum(q[1] for q in p["pts"]) / len(p["pts"])
                                                                         - (l["y"] + 0.008)) < 0.012
                    and sum(q[0] for q in p["pts"]) / len(p["pts"]) < l["x"]]
            near_arc = [a for a in arcs if abs(a["y"] - (l["y"] + 0.008)) < 0.012 and a["x"] < l["x"]]
            fill = near[0]["fill"] if near else (near_arc[0]["fill"] if near_arc else None)
            leg[fill] = int(m.group(1))
    sets = {}
    for p in polys:
        if p["closed"] and p["fill"] in leg and len(p["pts"]) in (3, 4):
            xc = sum(q[0] for q in p["pts"]) / len(p["pts"])
            yc = sum(q[1] for q in p["pts"]) / len(p["pts"]) if len(p["pts"]) == 4 else \
                (p["pts"][0][1] + 2 * p["pts"][1][1]) / 3          # triangle centroid
            if xc > frame[0] + 0.0 and yc > frame[1] + 0.0 and not (0.19 < xc < 0.38 and 0.60 < yc < 0.70):
                sets.setdefault(leg[p["fill"]], []).append([X(xc), Y(yc)])
    for a in arcs:
        if a["fill"] in leg and not (0.19 < a["x"] < 0.38 and 0.60 < a["y"] < 0.70):
            sets.setdefault(leg[a["fill"]], []).append([X(a["x"]), Y(a["y"])])
    out_curves = []
    order = sorted(sets)                 # Grace draws the sets in legend order (24, 32, 60)
    for ic, c in enumerate(curves):
        pts = [[X(u), Y(v)] for u, v in c]
        k = max(range(len(pts)), key=lambda i: pts[i][1])
        Lval = order[ic] if ic < len(order) else None
        sp = sets.get(Lval, [])
        d = 0.0
        for sx, sy in sp:
            j = min(range(len(pts)), key=lambda i: abs(pts[i][0] - sx))
            d += (pts[j][1] - sy) ** 2
        out_curves.append(dict(L_over_a=Lval, rms_to_own_symbols=(d / max(len(sp), 1)) ** 0.5, T_peak=pts[k][0],
                               chi_peak=pts[k][1], n=len(pts)))
    return dict(calib=dict(x=[ax, bx, rx, nx], y=[ay, by, ry, ny]), legend=leg,
                symbols={str(k): sorted(v) for k, v in sets.items()}, curves=out_curves)


def main(d, out):
    res = dict(source="D'Onofrio & Rummukainen, arXiv:1508.07161 (arXiv source files)")
    for name, fn in (("phi22_max_cont.eps", fig_tc), ("phi22_vol_zoom.eps", fig_vol)):
        p = os.path.join(d, name)
        res[name] = dict(sha256=hashlib.sha256(open(p, "rb").read()).hexdigest(), data=fn(p))
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1)[:4000])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
