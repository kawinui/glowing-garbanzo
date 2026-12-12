#!/usr/bin/env python3
"""
make_paper_figures_v2_1.py - Milestone v2.1, Module 2: the nine figures of Working Paper v2.1 (PDF vector + PNG 300 dpi).

Data policy (single source of truth, no heavy rerun). Every plotted number comes from
  * v2_1_master_metrics.json (Module 1 registry: metrics + tables), or
  * the M13 / M14 result files 12_phase4b_fp2_audit/results/M13_results.json and 13_phase4b_oh8_unpolarized_bkl/results/M14_results.json
    (read-only; arrays that the registry stores only as lengths: the FP-2 one-dimensional sweep records, the M14 pixel maps, the
    bounce-entry CMB series), or
  * the v2.0 figures themselves, taken byte-faithfully from the read-only snapshot inputs/v2_0_snapshot/11_working_paper_v2/paper_v2_en.pdf.
Every input file is checked against SHA256SUMS.txt (Module 1) before use; the gitignored M14 array caches are never read.

Figure provenance
  fig1, fig2, fig3, fig6  v2.0 vector figure, unchanged: the pdfTeX Form XObject of paper_v2_en.pdf (/PTEX.FileName ./figures/<name>.pdf)
                          is written to a standalone one-page PDF with MediaBox = /BBox. Their inputs (v1 module, M6..M12 arrays) are absent
                          from this workspace, so they cannot be redrawn; the v2.0 overlap audit is inherited from the snapshot
                          build/figures_report.json.
  fig4, fig5              composite: the v2.0 figure (top, unchanged) + one new panel row drawn here from M13 (FP-2/FP-2b).
  fig7                    regenerated from the registry (table zscores_all) with FP-2 (M13) and the M13 FP-1 f_NL point added.
  fig8, fig9              new (M13 heavy-mediator audit; M14 unpolarized 1+1D BKL spikes and bounce entry).
Gates per newly drawn canvas: no RuntimeWarning/UserWarning, finite plotted data, files > 20 kB, and the OVERLAP AUDIT of v2.0 (the function
overlap_audit of the snapshot make_paper_figures_v2.py, AST-imported read-only and executed unchanged) plus a v2.1 inset check (no host
line/marker/point/bar sample and no host text inside an inset's full extent, tick labels included).
Usage: python make_paper_figures_v2_1.py [--only fig7,fig9]
"""
import argparse
import ast
import hashlib
import json
import math
import subprocess
import sys
import time
import warnings
from pathlib import Path

sys.dont_write_bytecode = True
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import LineCollection, PathCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402
from pypdf import PdfReader, PdfWriter, Transformation  # noqa: E402
from pypdf.generic import DecodedStreamObject, DictionaryObject, NameObject  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SNAP = HERE / "inputs" / "v2_0_snapshot" / "11_working_paper_v2"
V20_PDF = SNAP / "paper_v2_en.pdf"
V20_FIGSCRIPT = SNAP / "make_paper_figures_v2.py"
V20_FIGREPORT = SNAP / "build" / "figures_report.json"
P_REG = HERE / "v2_1_master_metrics.json"
P_M13 = ROOT / "12_phase4b_fp2_audit" / "results" / "M13_results.json"
P_M14 = ROOT / "13_phase4b_oh8_unpolarized_bkl" / "results" / "M14_results.json"
FIG = HERE / "figures"
BUILD = HERE / "build"
TOOL = "make_paper_figures_v2_1.py"


# ====================================================================================================================== inputs (hash-checked)
def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


SUMS = {}
for _ln in (HERE / "SHA256SUMS.txt").read_text().splitlines():
    _h, _, _rel = _ln.partition("  ")
    if len(_h) == 64:
        SUMS[_rel.strip()] = _h


def checked(p):
    rel = str(Path(p).resolve().relative_to(ROOT))
    assert rel in SUMS, f"{rel} is not listed in SHA256SUMS.txt (run verify_v2_1_provenance.py first)"
    assert sha256(p) == SUMS[rel], f"{rel}: sha256 differs from SHA256SUMS.txt (Module 1)"
    return Path(p)


for _p in (V20_PDF, V20_FIGSCRIPT, V20_FIGREPORT, P_M13, P_M14):
    checked(_p)
REG = json.loads(P_REG.read_text())
M, TAB = REG["metrics"], REG["tables"]
for _p in (P_M13, P_M14):                                              # the registry was built from exactly these files
    _rel = str(_p.relative_to(ROOT))
    assert REG["checksums"].get(_rel) == sha256(_p), f"registry checksum of {_rel} differs"
J13 = json.loads(P_M13.read_text())
J14 = json.loads(P_M14.read_text())
V20_AUDIT = json.loads(V20_FIGREPORT.read_text())

# ====================================================================================================================== style (v1/v2.0 conventions)
C = dict(verm="#D55E00", blue="#0072B2", green="#009E73", orange="#E69F00", purple="#CC79A7", sky="#56B4E9", yellow="#F0E442",
         grey="#7F7F7F", black="#000000", indigo="#332288")
MARK = dict(lqc=C["verm"], dhost=C["blue"], cusc=C["orange"], b1k=C["green"], fp1=C["purple"], fp2=C["sky"], fp2b=C["indigo"])
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix", "font.size": 7.5,
    "axes.labelsize": 7.5, "axes.titlesize": 7.5, "legend.fontsize": 6.2, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "lines.linewidth": 1.2, "figure.constrained_layout.use": True, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
    "legend.framealpha": 1.0, "legend.edgecolor": "0.75",
})
PDF_META = {"Creator": TOOL, "CreationDate": None}


def fin(*xs):
    for x in xs:
        a = np.asarray(x, float)
        assert a.size and np.all(np.isfinite(a)), f"non-finite plotted value: {x}"
    return xs[0] if len(xs) == 1 else xs


def sci(x, n=1):
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10.0 ** e
    if round(abs(m), n) >= 10:
        m, e = m / 10, e + 1
    return rf"{m:.{n}f}\times10^{{{e}}}"


def panel(ax, s, loc="ul"):
    x, ha = (0.012, "left") if loc[1] == "l" else (0.988, "right")
    y, va = (0.988, "top") if loc[0] == "u" else (0.012, "bottom")
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight="bold", ha=ha, va=va)


# ====================================================================================================================== overlap audit
def _import_v20_audit():
    """Execute the v2.0 audit functions exactly as written in the read-only snapshot (no copy, no edit)."""
    tree = ast.parse(V20_FIGSCRIPT.read_text())
    want = ("_shrink", "_inter", "_inside", "_sample", "overlap_audit")
    nodes = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in want]
    assert sorted(n.name for n in nodes) == sorted(want), "v2.0 audit functions not found in the snapshot"
    ns = dict(np=np, Rectangle=Rectangle, LineCollection=LineCollection, PathCollection=PathCollection, HERE=HERE)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(V20_FIGSCRIPT), "exec"), ns)
    return ns


A20 = _import_v20_audit()


def _host_obstacles(fig, ax, r):
    """Same obstacle model as the v2.0 audit: line samples, marker discs, scatter points, errorbar segments, opaque bars."""
    out = []
    for ln in ax.lines:
        if not ln.get_visible() or ln.get_gid() == "nocheck" or len(ln.get_xydata()) == 0:
            continue
        P = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
        if ln.get_linestyle() not in ("None", "", " ") and ln.get_linewidth() > 0:
            out.append(("line", A20["_sample"](P)))
        if ln.get_marker() not in (None, "None", "", " "):
            rad = ln.get_markersize() * fig.dpi / 72 / 2
            out.append(("marker", np.vstack([P + rad * np.c_[np.cos(a), np.sin(a)] for a in np.linspace(0, 2 * np.pi, 9)] + [P])))
    for col in ax.collections:
        if not col.get_visible() or col.get_gid() == "nocheck":
            continue
        if isinstance(col, PathCollection):
            out.append(("point", col.get_offset_transform().transform(np.asarray(col.get_offsets(), float))))
        elif isinstance(col, LineCollection):
            for seg in col.get_segments():
                if len(seg):
                    out.append(("errorbar", A20["_sample"](col.get_transform().transform(np.asarray(seg, float)))))
    for p in ax.patches:
        alpha = p.get_alpha() if p.get_alpha() is not None else p.get_facecolor()[3]
        if isinstance(p, Rectangle) and p.get_visible() and p.get_gid() != "nocheck" and alpha > 0.6:
            bb = p.get_window_extent(r)
            if bb.width > 0 and bb.height > 0:
                X, Y = np.meshgrid(np.linspace(bb.x0, bb.x1, max(int(bb.width), 2)), np.linspace(bb.y0, bb.y1, max(int(bb.height), 2)))
                out.append(("bar", np.c_[X.ravel(), Y.ravel()]))
    return out


class FigView:
    """The figure exactly as the v2.0 audit expects it, except that `axes` also lists inset (child) axes.

    `Axes.inset_axes` registers the inset in `host.child_axes`, not in `Figure.axes`; without this view the v2.0
    audit would never see the inset's tick labels, title and annotations, nor the inset's own lines and markers.
    """

    def __init__(self, fig):
        self._fig = fig

    def __getattr__(self, k):
        return getattr(self._fig, k)

    @property
    def axes(self):
        out = []

        def walk(ax):
            out.append(ax)
            for ch in getattr(ax, "child_axes", []):
                walk(ch)
        for ax in self._fig.axes:
            walk(ax)
        return out


def inset_audit(fig, name):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bad, n = [], 0
    for host in fig.axes:
        hb = host.get_window_extent(r)
        for ins in fig.axes:
            ib = ins.get_window_extent(r)
            if ins is host or not (ib.x0 > hb.x0 and ib.x1 < hb.x1 and ib.y0 > hb.y0 and ib.y1 < hb.y1):
                continue
            n += 1
            tb = ins.get_tightbbox(r)
            box = (tb.x0 - 1, tb.y0 - 1, tb.x1 + 1, tb.y1 + 1)
            for kind, P in _host_obstacles(fig, host, r):
                if len(P) and A20["_inside"](P, box):
                    bad.append(f"inset ax{fig.axes.index(ins)} x host {kind}")
            texts = [t for t in host.texts if t.get_visible() and t.get_text().strip()]
            lg = host.get_legend()
            boxes = [A20["_shrink"](t.get_window_extent(r)) for t in texts] + ([A20["_shrink"](lg.get_window_extent(r), 0.0)] if lg else [])
            for b in boxes:
                if A20["_inter"](b, box):
                    bad.append(f"inset ax{fig.axes.index(ins)} x host text/legend")
    if bad:
        BUILD.mkdir(exist_ok=True)
        fig.savefig(BUILD / f"debug_{name}_inset.png", dpi=150)
    assert not bad, f"{name}: inset audit failed: " + "; ".join(sorted(set(bad)))
    return n


REPORT = {}


def audit(fig, name):
    view = FigView(fig)
    nb = A20["overlap_audit"](view, name)
    ni = inset_audit(view, name)
    return nb, ni


def png_from_pdf(pdf, png):
    subprocess.run(["pdftoppm", "-r", "300", "-png", "-singlefile", str(pdf), str(png.with_suffix(""))], check=True, capture_output=True)


def _finish(name, entry):
    for ext in ("pdf", "png"):
        f = FIG / f"{name}.{ext}"
        assert f.exists() and f.stat().st_size > 20_000, f"{f} missing or smaller than 20 kB"
        entry[f"bytes_{ext}"] = f.stat().st_size
        entry[f"sha256_{ext}"] = sha256(f)
    pg = PdfReader(FIG / f"{name}.pdf").pages
    assert len(pg) == 1
    entry["size_pt"] = [round(float(pg[0].mediabox.width), 2), round(float(pg[0].mediabox.height), 2)]
    REPORT[name] = entry
    return name


def save(fig, name, note):
    nb, ni = audit(fig, name)
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf", metadata=PDF_META)
    fig.savefig(FIG / f"{name}.png", dpi=300)
    plt.close(fig)
    return _finish(name, dict(origin="drawn (v2.1)", note=note, boxes_audited=nb, insets_audited=ni, overlaps=0))


# ====================================================================================================================== v2.0 vector figures
def v20_figures():
    rd = PdfReader(V20_PDF)
    found = {}
    for i, pg in enumerate(rd.pages, 1):
        res = pg.get("/Resources")
        if res is None or "/XObject" not in res:
            continue
        xd = res["/XObject"]
        for xn in xd:
            xo = xd[xn].get_object()
            fn = str(xo.get("/PTEX.FileName", ""))
            if fn:
                found[Path(fn).stem] = dict(page=i, xobject=str(xn), ptex=fn, bbox=[float(v) for v in xo["/BBox"]],
                                            matrix=None if xo.get("/Matrix") is None else [float(v) for v in xo["/Matrix"]])
    return rd, found


def extract_v20(name, dst):
    """Standalone one-page PDF that paints the v2.0 Form XObject unchanged (MediaBox = /BBox)."""
    rd, found = v20_figures()
    info = found[name]
    assert info["matrix"] is None and info["bbox"][:2] == [0.0, 0.0], (name, info)
    ref = rd.pages[info["page"] - 1]["/Resources"]["/XObject"].raw_get(info["xobject"])
    w = PdfWriter()
    page = w.add_blank_page(width=info["bbox"][2], height=info["bbox"][3])
    page[NameObject("/Resources")] = DictionaryObject({NameObject("/XObject"): DictionaryObject({NameObject("/Fig"): ref.clone(w)})})
    cs = DecodedStreamObject()
    cs.set_data(b"q /Fig Do Q")
    page[NameObject("/Contents")] = w._add_object(cs)
    w.add_metadata({"/Producer": TOOL, "/Title": f"{name} (v2.0, unchanged)"})
    with open(dst, "wb") as f:
        w.write(f)
    return info


def v20_verbatim(name, note):
    FIG.mkdir(exist_ok=True)
    info = extract_v20(name, FIG / f"{name}.pdf")
    png_from_pdf(FIG / f"{name}.pdf", FIG / f"{name}.png")
    entry = dict(origin="v2.0 vector figure, unchanged", note=note, source=str(V20_PDF.relative_to(ROOT)), source_sha256=sha256(V20_PDF),
                 page=info["page"], xobject=info["xobject"], ptex_filename=info["ptex"], bbox=info["bbox"],
                 boxes_audited=V20_AUDIT[name]["boxes_audited"], audit="inherited from the v2.0 build (snapshot build/figures_report.json)",
                 overlaps=0)
    return _finish(name, entry)


def save_composite(fig, name, note):
    """v2.0 figure (top, unchanged) above the new panel row drawn here (bottom); both 504 pt wide."""
    nb, ni = audit(fig, name)
    BUILD.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    top, bot = BUILD / f"{name}__v2_0_part.pdf", BUILD / f"{name}__v2_1_row.pdf"
    info = extract_v20(name, top)
    fig.savefig(bot, metadata=PDF_META)
    plt.close(fig)
    pt, pb = PdfReader(top).pages[0], PdfReader(bot).pages[0]
    wt, ht, wb, hb = (float(pt.mediabox.width), float(pt.mediabox.height), float(pb.mediabox.width), float(pb.mediabox.height))
    assert abs(wt - wb) < 0.01, (wt, wb)
    w = PdfWriter()
    page = w.add_blank_page(width=wt, height=ht + hb)
    page.merge_transformed_page(pb, Transformation())
    page.merge_transformed_page(pt, Transformation().translate(0, hb))
    w.add_metadata({"/Producer": TOOL, "/Title": f"{name} (v2.0 panels + v2.1 row)"})
    with open(FIG / f"{name}.pdf", "wb") as f:
        w.write(f)
    png_from_pdf(FIG / f"{name}.pdf", FIG / f"{name}.png")
    entry = dict(origin="composite: v2.0 vector figure (top, unchanged) + v2.1 panel row (bottom)", note=note,
                 source=str(V20_PDF.relative_to(ROOT)), source_sha256=sha256(V20_PDF), page=info["page"], xobject=info["xobject"],
                 ptex_filename=info["ptex"], v2_0_part_pt=[wt, ht], v2_1_row_pt=[wb, hb],
                 boxes_audited=V20_AUDIT[name]["boxes_audited"] + nb, boxes_audited_v2_0_part=V20_AUDIT[name]["boxes_audited"],
                 boxes_audited_v2_1_row=nb, insets_audited=ni, overlaps=0)
    return _finish(name, entry)


def fig1():
    return v20_verbatim("fig1_roots_trunk_phase3", "Phase 3 roots and trunk (OH-3, OH-6, OH-8 polarized bands); v2.0 figure unchanged")


def fig2():
    return v20_verbatim("fig2_lqc_gw_and_backreaction", "LQC GW and back-reaction (v1.0.1 Fig. 1); v2.0 figure unchanged")


def fig3():
    return v20_verbatim("fig3_dhost_quartic_and_matter", "DHOST Ia quartic floor and matter; v2.0 figure unchanged")


def fig6():
    return v20_verbatim("fig6_fp1_cyclic_hessian_bgv", "FP-1 cycles, screened Hessian and BGV; v2.0 figure unchanged")


# ====================================================================================================================== Fig. 4 (d), (e)  FP-2 / FP-2b row
EDGE_STYLE = [  # (predicate on the M13 class string, marker, colour, legend label) - same symbols as v2.0 Fig. 4c
    (lambda s: s == "pass", "o", C["green"], "pass"),
    (lambda s: s.startswith("ghost") and "superluminal" in s, "v", C["purple"], "superluminal + ghost/gradient"),
    (lambda s: s.startswith("ghost"), "s", C["blue"], r"ghost/gradient (+ $c_s^2<0$)"),
    (lambda s: s == "superluminal", "^", C["verm"], "superluminal"),
    (lambda s: s.startswith("fold"), "D", C["orange"], "clock stop (fold)"),
    (lambda s: s.startswith("no real X"), "x", C["grey"], r"no real $X$ (speed limit)"),
]


def edge_style(s):
    for pred, mk, col, lab in EDGE_STYLE:
        if pred(s):
            return mk, col, lab
    raise KeyError(f"unclassified M13 edge class: {s!r}")


def fig4():
    fig = plt.figure(figsize=(7.0, 2.55))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 2.15])
    ax = fig.add_subplot(gs[0])
    S1, S2, S2b = "m13.p2.fp1.s2.8001x121.", "m13.p2.s2.8001x121.", "m13.p5.fp2b.s2.8001x121."
    rows = [("FP-1", MARK["fp1"], M[S1 + "cs2_min"], M[S1 + "cs2_max"], M[S1 + "omc_min"],
             f"basin {M['m12.fp1_basin.pass']}/{M['m12.fp1_basin.n']} (M12)"),
            ("FP-2", MARK["fp2"], M[S2 + "cs2_min"], M[S2 + "cs2_max"], M[S2 + "omc_50d"],
             f"basin {M['m13.p2.basin.pass_all']}/{M['m13.p2.basin.records.n']} (3 grids, M13)"),
            ("FP-2b", MARK["fp2b"], M[S2b + "cs2_min"], M[S2b + "cs2_max"], M[S2b + "omc_50d"],
             f"basin {M['m13.p5.fp2b.basin20']}/{M['m13.p5.fp2b.basin_n']} (M13)")]
    for k in ("n_ghost", "n_grad", "n_super"):
        assert M[S1 + k] == 0 and M[S2 + k] == 0 and M[S2b + k] == 0
    for i, (lab, col, lo, hi, omc, basin) in enumerate(rows):
        y = 2 - i
        fin(lo, hi, omc)
        assert 0 < lo < hi < 1 and abs((1 - hi) - omc) / omc < 2e-3, (lab, lo, hi, omc)
        ax.barh(y, hi - lo, left=lo, height=0.34, color=col, edgecolor="k", lw=0.4)
        ax.text(0.03, y + 0.23, rf"$c_s^2\in[{lo:.3f},\,{hi:.4f}]$, $1-c_s^2\geq{sci(omc, 1)}$" + "\n" + basin,
                fontsize=5.4, va="bottom", ha="left")
    ax.axvline(1.0, color="k", lw=0.8)
    ax.text(0.985, 3.12, "luminal", fontsize=5.6, ha="right", va="center")
    ax.set_yticks([2, 1, 0]); ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(0, 1.1); ax.set_ylim(-0.4, 3.45)
    ax.set_xlabel(r"$c_s^2$ range, $8001\times121$ grid ($|t-t_B|\leq20$)", fontsize=6.6)
    panel(ax, "(d)", "ul")
    # ---- (e) FP-2 one-dimensional sweeps (M13) with the refined windows
    ax = fig.add_subplot(gs[1])
    order = ["h0", "kap", "V0", "lam", "c2", "c", "mu0"]
    lab = {"h0": r"$h_0$", "kap": r"$\hat\kappa$", "V0": r"$V_0$", "lam": r"$\lambda$", "c2": r"$c_2$", "c": r"$c$", "mu0": r"$\mu_0$"}
    fid = {p: M[f"m13.p5.pv.fp2.{p}"] for p in order}
    recs = J13["p2.edges.records"]
    assert len(recs) == M["m13.p2.edges.records.n"] == 101
    used, cnt = {}, {p: [0, 0] for p in order}
    for (p, val), cls in recs:
        mk, col, lb = edge_style(cls)
        y = len(order) - 1 - order.index(p)
        x = fin(val / fid[p])
        ax.plot(x, y, mk, color=col, ms=3.6, mec="k" if mk not in ("x",) else col, mew=0.3 if mk != "x" else 0.9, ls="",
                label=None if lb in used else lb)
        used[lb] = 1
        cnt[p][1] += 1
        cnt[p][0] += cls == "pass"
    for p in order:
        assert cnt[p] == [M[f"m13.p2.edges.{p}.n_pass"], M[f"m13.p2.edges.{p}.n"]], (p, cnt[p])
    yl = [len(order) - 1 - i for i in range(len(order))]
    ax.set_yticks(yl); ax.set_yticklabels([lab[p] for p in order])
    trans = blended_transform_factory(ax.transAxes, ax.transData)
    for p in order:
        ax.text(1.012, len(order) - 1 - order.index(p), f"{cnt[p][0]}/{cnt[p][1]}", transform=trans, fontsize=5.8, va="center", ha="left")
    for p, dy in (("h0", -0.5), ("mu0", -0.5)):
        F = "m13.p5.edges_fine.fp2." + p
        lo, hi = M[F + ".window_factor.0"], M[F + ".window_factor.1"]
        y = len(order) - 1 - order.index(p)
        ax.add_patch(Rectangle((lo, y - 0.3), hi - lo, 0.6, facecolor=C["green"], alpha=0.28, lw=0, gid="nocheck"))
        ax.text(lo * 0.985, y + dy, rf"refined window $[{lo:.3f},\,{hi:.3f}]$: {100 * M[F + '.rel_width']:.1f} %",
                fontsize=5.4, ha="right", va="center", color="#00664A")
    ax.plot([1.0, 1.0], [-0.75, len(order) - 0.3], color="k", lw=0.5, ls=":", gid="nocheck")
    ax.set_xscale("log")
    xs = [v / fid[p] for (p, v), _ in recs]
    ax.set_xlim(min(xs) / 1.6, max(xs) * 1.6); ax.set_ylim(-1.75, len(order) + 1.05)
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.2, 0.3, 0.5, 1.0, 2.0, 3.0]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r"parameter / FP-2 fiducial value (one-dimensional sweeps, M13)", fontsize=6.6)
    ax.legend(loc="upper center", ncol=3, fontsize=5.4, columnspacing=0.9, handletextpad=0.3, borderpad=0.35)
    W1 = M["m13.p5.edges_fine.fp1.V0.rel_width"]
    ax.text(0.012, 0.03, f"{int(M['m13.p2.edges.n_fold'])} folds, {int(M['m13.p2.edges.n_cusp'])} cusps; refined windows "
            f"({int(M['m13.p5.edges_fine.fp2.mu0.n_eval'])} evaluations each) vs FP-1 $V_0$: {100 * W1:.1f} %",
            transform=ax.transAxes, fontsize=5.4, va="bottom", ha="left")
    panel(ax, "(e)", "ul")
    return save_composite(fig, "fig4_cuscuton_to_fp1_escape", "v2.0 panels (a)-(c) + v2.1 row: (d) FP-1/FP-2/FP-2b sound-speed ranges and basins, "
                          "(e) FP-2 one-dimensional sweeps with refined windows (M13)")


# ====================================================================================================================== Fig. 5 (c)  FP-2 / FP-2b scale lines
def H_B_GeV(E):
    """H_B(E_B) from the registry convention conv.mu_relation: mu = M/H_B = (sqrt3/2)(M/E_B)^2, M = reduced Planck mass."""
    assert "(sqrt3/2)(M/E_B)^2" in M["conv.mu_relation"]
    return (2.0 / math.sqrt(3.0)) * np.asarray(E, float) ** 2 / M["conv.M_GeV"]


def fig5():
    fig = plt.figure(figsize=(7.0, 2.6))
    ax = fig.add_subplot(111)
    E = 10.0 ** np.arange(11, 18)
    HB = H_B_GeV(E)
    Ef = np.logspace(11, 17.4, 200)
    HBf = H_B_GeV(Ef)
    ax.plot(Ef, HBf, color=C["grey"], lw=1.0, label=r"$H_B$")
    sty = {"fp1": ("*", 5.2, "FP-1"), "fp2": ("o", 3.6, "FP-2"), "fp2b": ("p", 3.8, "FP-2b")}
    for m in ("fp2b", "fp2", "fp1"):                                  # dark FP-2b underneath so the nearly coincident lines stay visible
        mk, ms, nm = sty[m]
        L = fin(np.array([M[f"m13.p3.hm.{m}.Lmin.1e+{n}"] for n in range(11, 18)]))
        mh = M[f"m13.p3.hm.{m}.MH_min_global"]
        eb = M[f"m13.p3.hm.{m}.EB_close.global"]
        lw = {"fp1": 0.8, "fp2": 1.0, "fp2b": 1.9}[m]
        ax.plot(E, L * HB, "-", color=MARK[m], marker=mk, ms=ms, mec="k", mew=0.3, lw=lw,
                label=rf"$\Lambda_{{\rm sc,min}}$ ({nm}, M13 def.)")
        ax.plot(Ef, mh * HBf, "--", color=MARK[m], lw=lw, label=rf"$M_{{H,\min}}={mh:.2f}\,H_B$ ({nm})")
        ax.axvline(eb, color=MARK[m], ls="-." if m != "fp1" else ":", lw=0.9,
                   label=rf"{nm}: $H_B<M_H\leq\Lambda_{{\rm sc}}$ up to $E_B={sci(eb, 2)}$ GeV")
        # the closing point: Lambda_sc,min = M_H,min (log-interpolated) must sit at the registry E_B,close within the 7-point grid accuracy
        lx, ly = np.log10(E), np.log10(L / mh)
        i = int(np.where((ly[:-1] > 0) & (ly[1:] <= 0))[0][0])
        x0 = lx[i] + ly[i] * (lx[i + 1] - lx[i]) / (ly[i] - ly[i + 1])
        assert abs(x0 - math.log10(eb)) < 0.05, (m, 10 ** x0, eb)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e11, 2.5e17); ax.set_ylim(1e3, 1e22)
    ax.set_xlabel(r"$E_B$ [GeV]"); ax.set_ylabel("scale [GeV]")
    eb_max = [M[f"m13.p5.EBmax_M13.{m}"] for m in ("fp1", "fp2", "fp2b")]
    ttl = (r"$E_{B,\max}$ (min $\Lambda_{\rm sc}=10\,H_B$ over $|t-t_B|\leq2$, M13 def.): "
           + ", ".join(f"{v / 1e15:.2f}" for v in eb_max) + r"$\times10^{15}$ GeV (FP-1, FP-2, FP-2b)")
    ax.legend(loc="upper left", ncol=2, fontsize=5.5, columnspacing=0.9, handlelength=2.2, borderpad=0.4, title=ttl, title_fontsize=5.6)
    panel(ax, "(c)", "ur")
    return save_composite(fig, "fig5_strong_coupling_scales_1loop", "v2.0 panels (a)-(b) + v2.1 row (c): FP-2/FP-2b strong-coupling and "
                          "heavy-mediator scale lines; ordering window to 2.14e16 / 5.48e16 GeV (M13)")


# ====================================================================================================================== Fig. 7  grand scorecard (FP-2 added)
def fig7():
    fig = plt.figure(figsize=(7.0, 5.35))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0])
    ax = fig.add_subplot(gs[0]); right = gs[1].subgridspec(3, 1, height_ratios=[1, 1, 1.1])
    zr = TAB["zscores_all"]
    order = ["PPN gamma - 1", "PPN beta - 1", "WEP eta", "rho_0 (custodial)", "n_s (P-ACT-LB)", "n_s (Planck 2018)", "alpha_s (P-ACT-LB)",
             "alpha_s (Planck 2018)", "f_NL^local", "f_NL^equil", "N_eff (Planck 2018)", "N_eff (P-ACT-LB 2025)"]
    pretty = {"PPN gamma - 1": r"PPN $\gamma-1$", "PPN beta - 1": r"PPN $\beta-1$", "WEP eta": r"WEP $\eta$", "rho_0 (custodial)": r"EW $\rho_0$",
              "n_s (P-ACT-LB)": r"$n_s$ (P-ACT-LB)", "n_s (Planck 2018)": r"$n_s$ (Planck)", "alpha_s (P-ACT-LB)": r"$\alpha_s$ (P-ACT-LB)",
              "alpha_s (Planck 2018)": r"$\alpha_s$ (Planck)", "f_NL^local": r"$f_{\rm NL}^{\rm local}$", "f_NL^equil": r"$f_{\rm NL}^{\rm equil}$",
              "N_eff (Planck 2018)": r"$N_{\rm eff}$ (Planck)", "N_eff (P-ACT-LB 2025)": r"$N_{\rm eff}$ (P-ACT-LB)"}
    mods = [("LQC (M6/M7)", MARK["lqc"], "D", 0.0), ("DHOST Ia (M8/M9)", MARK["dhost"], "^", -0.32), ("cuscuton (M10)", MARK["cusc"], "s", -0.16),
            ("B1+K (M11)", MARK["b1k"], "o", 0.0), ("FP-1 (M12)", MARK["fp1"], "*", 0.16), ("FP-2 (M13)", MARK["fp2"], "h", 0.32),
            ("FP-1 (M13 recomputed)", MARK["fp1"], "d", 0.46), ("all (SM sector)", C["black"], "P", 0.0)]
    assert {r["model"] for r in zr} == {m_[0] for m_ in mods} and {r["obs"] for r in zr} == set(order)
    ax.axvspan(-5, 5, color=C["yellow"], alpha=0.22, lw=0, gid="nocheck"); ax.axvspan(-2, 2, color=C["sky"], alpha=0.30, lw=0, gid="nocheck")
    for p in ax.patches:
        p.set_gid("nocheck")
    xmax, seen = 7.0, set()
    for yi, o in enumerate(order[::-1]):
        for r in [r for r in zr if r["obs"] == o]:
            c_, mk, off = [(m_[1], m_[2], m_[3]) for m_ in mods if m_[0] == r["model"]][0]
            y_ = yi + off
            z = fin(r["z"])
            st = "PASS" if abs(z) <= 2 else ("TENSION" if abs(z) <= 5 else "FALSIFIED")
            assert st == r["status"], (r["obs"], r["model"], z, r["status"])
            if abs(z) > xmax:
                ax.annotate("", xy=(xmax - 0.1, y_), xytext=(xmax - 1.2, y_), arrowprops=dict(arrowstyle="-|>", color=c_, lw=1.0))
                ax.text(xmax - 1.35, y_, rf"$z={z:+.0f}$", fontsize=5.6, color=c_, ha="right", va="center")
                continue
            lab = r["model"] if r["model"] not in seen else None
            seen.add(r["model"])
            ax.plot(z, y_, mk, color=c_, ms=5.5 if mk == "*" else 4.0, mec="k", mew=0.3, mfc=(c_ if r["kind"] != "fit" else "white"), ls="",
                    label=lab)
    h, l = ax.get_legend_handles_labels()
    if "LQC (M6/M7)" not in l:
        h.append(Line2D([], [], marker="D", ls="", color=MARK["lqc"], mec="k", mew=0.3, ms=4)); l.append("LQC (M6/M7), off scale")
    l = [x.replace("FP-1 (M13 recomputed)", r"FP-1, M13 $f_{\rm NL}$ engine") for x in l]
    ax.set_yticks(range(len(order))); ax.set_yticklabels([pretty[o] for o in order[::-1]])
    ax.set_xlim(-xmax, xmax); ax.set_ylim(-1.75, len(order) + 1.5)
    ax.set_xlabel(r"$z=(\mathrm{prediction}-\mathrm{observation})/\sigma_{\rm obs}$")
    ax.legend(h, l, loc="upper center", ncol=3, fontsize=5.5, columnspacing=0.7, handletextpad=0.3)
    for yb in (1.5, 7.5, 8.5):
        ax.axhline(yb, color=C["grey"], lw=0.4, ls="-", gid="nocheck")
    n = {s: sum(r["status"] == s for r in zr) for s in ("PASS", "TENSION", "FALSIFIED")}
    ax.text(-6.85, -1.6, rf"$|z|\leq2$ PASS (inner band), $2<|z|\leq5$ TENSION (outer band), $|z|>5$ FALSIFIED;" + "\n"
            + f"open markers: fitted inputs; {len(zr)} rows: {n['PASS']} PASS, {n['TENSION']} TENSION, {n['FALSIFIED']} FALSIFIED",
            fontsize=5.5, va="bottom")
    panel(ax, "(a)", "ul")
    # ---- (b) relic tensors
    r_ax = fig.add_subplot(right[0]); f_ax = fig.add_subplot(right[1]); p_ax = fig.add_subplot(right[2])
    rr, bk, so = M["m12.relic_r"], M["obs.r_bk18"], M["obs.so_sigma_r"]
    row = [x for x in TAB["scorecard_M13"] if x["quantity"].startswith("r_0.05")]
    assert len(row) == 1
    r2 = row[0]["prediction"]
    assert abs(r2 / (rr * M["m13.p5.I3_ratio"]) - 1) < 1e-9, (r2, rr, M["m13.p5.I3_ratio"])
    r_ax.set_xscale("log"); r_ax.set_xlim(1e-76, 10.0)
    r_ax.axvline(bk, color=C["grey"], ls="--", lw=1.0); r_ax.axvline(so, color=C["verm"], ls="--", lw=1.0)
    r_ax.text(so / 3, 0.8, r"SO/LiteBIRD $\sigma(r)\sim$" + rf"${sci(so, 0)}$" + "\n" + rf"BK18 $r<{bk}$", ha="right", va="center", fontsize=5.6,
              color=C["verm"])
    r_ax.plot(rr, 0.47, "*", color=MARK["fp1"], ms=7, mec="k", mew=0.3)
    r_ax.text(rr * 1e4, 0.47, rf"FP-1 relic $r={sci(rr, 1)}$", fontsize=5.8, color=MARK["fp1"], va="center")
    r_ax.plot(r2, 0.2, "h", color=MARK["fp2"], ms=5.5, mec="k", mew=0.3)
    r_ax.text(r2 * 1e4, 0.2, rf"FP-2 relic $r={sci(r2, 1)}$", fontsize=5.8, color="#2A7FB0", va="center")
    r_ax.set_ylim(0, 1.05); r_ax.set_yticks([]); r_ax.set_xlabel(r"$r_{0.05}$", fontsize=6.8); r_ax.set_xticks([1e-70, 1e-50, 1e-30, 1e-10])
    panel(r_ax, "(b)", "ul")
    # ---- (c) local non-Gaussianity
    fl, sg = M["m12.fnl_local"], M["obs.spherex_sigma_fnl"]
    fl2 = [x for x in zr if x["model"] == "FP-2 (M13)" and x["obs"] == "f_NL^local"][0]["pred"]
    assert fl2 == fl
    f_ax.errorbar([M["obs.fnl_loc.val"]], [0.72], xerr=[M["obs.fnl_loc.err"]], fmt="o", color=C["grey"], ms=3.5, capsize=2, lw=1.0)
    f_ax.text(4.6, 0.72, "Planck 2018", fontsize=5.6, color=C["grey"], ha="left", va="center")
    f_ax.errorbar([fl], [0.3], xerr=[sg], fmt="*", color=MARK["fp1"], ms=6, capsize=2, lw=1.3)
    f_ax.text(0.6, 0.3, rf"FP-1 = FP-2: ${fl}$" + "\n" + rf"SPHEREx $\pm{sg}$: ${abs(M['m12.fnl_loc_over_spherex']):.1f}\sigma$", fontsize=5.6,
              color=MARK["fp1"], ha="left", va="center")
    f_ax.axvline(0, color="k", lw=0.5, ls=":")
    f_ax.set_xlim(-8, 12); f_ax.set_ylim(0, 1.0); f_ax.set_yticks([]); f_ax.set_xlabel(r"$f_{\rm NL}^{\rm local}$", fontsize=6.8)
    panel(f_ax, "(c)", "ul")
    # ---- (d) 2PN light bending (unchanged from v2.0)
    c_gr, c_ex = M["p3.oh45.c2PN_GR"] / math.pi, M["p3.oh45.c2PN_exp"] / math.pi
    p_ax.barh([1, 0], [c_gr, c_ex], color=[C["green"], C["orange"]], edgecolor="k", lw=0.4, height=0.5)
    p_ax.set_yticks([1, 0]); p_ax.set_yticklabels(["GR", "exponential"], fontsize=6.3)
    p_ax.text(c_gr + 0.04, 1, rf"${int(M['nb.s39.c2PN_GR_num'])}\pi/{int(M['nb.s39.c2PN_GR_den'])}$", va="center", fontsize=6.0)
    p_ax.text(c_ex + 0.04, 0, rf"${M['nb.s39.c2PN_exp_over_pi']:.0f}\pi$", va="center", fontsize=6.0)
    assert abs(c_gr - M["nb.s39.c2PN_GR_num"] / M["nb.s39.c2PN_GR_den"]) < 1e-12 and abs(c_ex - M["nb.s39.c2PN_exp_over_pi"]) < 1e-12
    p_ax.set_xlim(0, 5.4); p_ax.set_ylim(-0.5, 1.9)
    p_ax.set_xlabel(r"2PN light-bending coefficient $/\pi$ (of $\epsilon^2$)", fontsize=6.6)
    p_ax.text(0.02, 0.97, rf"difference $\pi/4\,\epsilon^2$ = {M['p3.oh45.dtheta_2PN_uas']:.1f} $\mu$as at the solar limb" + "\n"
              + rf"(2PN term {M['p3.oh45.theta_2PN_uas']:.1f} $\mu$as)", transform=p_ax.transAxes, va="top", fontsize=5.6)
    panel(p_ax, "(d)", "lr")
    return save(fig, "fig7_grand_scorecard_2026", "regenerated from the registry (zscores_all, 60 rows) with FP-2 (M13), the M13 FP-1 f_NL point "
                "and the FP-2 relic r")


# ====================================================================================================================== Fig. 8  FP-2 heavy-mediator audit (M13)
MODS13 = [("fp1", "FP-1", MARK["fp1"], "*", 5.2), ("fp2", "FP-2", MARK["fp2"], "o", 3.6), ("fp2b", "FP-2b", MARK["fp2b"], "p", 3.9)]


def fig8():
    fig = plt.figure(figsize=(7.0, 5.7))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.2, 1.0])
    axA, axB, axC, axD = (fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1]))
    HM = {r["model"]: r for r in TAB["m13_heavy_mediator"]}
    E = 10.0 ** np.arange(11, 18)
    # ---- (a) strong-coupling minima over |t - t_B| <= 2 (M13 definition) vs the heavy-mediator mass
    for m, nm, col, mk, ms in MODS13:
        L3 = fin(np.array([M[f"m13.p3.sc.{m}.g1.L3min.1e+{n}"] for n in range(11, 18)]))
        L4 = fin(np.array([M[f"m13.p3.sc.{m}.g1.L4min.1e+{n}"] for n in range(11, 18)]))
        Lhm = np.array([M[f"m13.p3.hm.{m}.Lmin.1e+{n}"] for n in range(11, 18)])
        assert np.allclose(Lhm, np.minimum(L3, L4), rtol=1e-12, atol=0)
        mh, eb = M[f"m13.p3.hm.{m}.MH_min_global"], M[f"m13.p3.hm.{m}.EB_close.global"]
        assert abs(HM[nm]["MH_min"] - mh) < 1e-12 and abs(HM[nm]["EB_close"] - eb) < 1e-3 * eb
        axA.plot(E, L3, "-", color=col, marker=mk, ms=ms, mec="k", mew=0.3, lw=1.1)
        axA.plot(E, L4, "--", color=col, lw=0.9)
        axA.axhline(mh, color=col, ls=":", lw=1.0)
        axA.plot(eb, mh, "o", ms=5.2, mfc="white", mec=col, mew=1.3, ls="")
    axA.axhline(10.0, color=C["grey"], ls="-.", lw=0.7)
    axA.set_xscale("log"); axA.set_yscale("log")
    axA.set_xlim(5e10, 2e17); axA.set_ylim(0.25, 2.2e4)
    axA.set_xlabel(r"$E_B$ [GeV]"); axA.set_ylabel(r"scale $/H_B$")
    h = [Line2D([], [], color=c_, marker=mk, ms=ms, mec="k", mew=0.3, lw=1.1, label=nm) for _, nm, c_, mk, ms in MODS13]
    h += [Line2D([], [], color="k", lw=1.1, label=r"min $\Lambda^{(3)}_{\rm sc}$"), Line2D([], [], color="k", lw=0.9, ls="--", label=r"min $\Lambda^{(4)}_{\rm sc}$"),
          Line2D([], [], color="k", lw=1.0, ls=":", label=r"$M_{H,\min}$"), Line2D([], [], color=C["grey"], lw=0.7, ls="-.", label=r"$10\,H_B$"),
          Line2D([], [], marker="o", ms=5.2, mfc="white", mec="k", mew=1.3, ls="", label="ordering closes")]
    axA.legend(handles=h, loc="upper right", ncol=2, fontsize=5.5, columnspacing=0.8, handlelength=2.0)
    ebc = [M[f"m13.p3.hm.{m}.EB_close.global"] for m, *_ in MODS13]
    axA.text(0.025, 0.03, r"$H_B<M_H\leq\Lambda_{\rm sc}$ closes at $E_B$ = " + ", ".join(rf"${sci(v, 2)}$" for v in ebc)
             + " GeV\n(FP-1, FP-2, FP-2b; minima over $|t-t_B|\\leq2$, M13 definition)", transform=axA.transAxes, fontsize=5.4, va="bottom")
    panel(axA, "(a)", "ul")
    # ---- (b) E_B,max: window |t - t_B| <= 2 vs t_B only vs M12 normalisation
    kinds = [("EBmax_M13", r"$|t-t_B|\leq2$ (M13 def.)", 0.26, dict()), ("EBmax_tB", r"$t_B$ only", 0.0, dict(hatch="/////", alpha=None)),
             ("EBmax_M12norm", "M12 normalisation", -0.26, dict())]
    for i, (m, nm, col, mk, ms) in enumerate(MODS13):
        y = 2 - i
        for key, kl, dy, kw in kinds:
            v = fin(HM[nm][key])
            if key == "EBmax_tB":
                axB.barh(y + dy, v - 1e13, left=1e13, height=0.22, facecolor="white", edgecolor=col, hatch="/////", lw=0.6)
            else:
                axB.barh(y + dy, v - 1e13, left=1e13, height=0.22, color=col, alpha=1.0 if key == "EBmax_M13" else 0.75, edgecolor="k", lw=0.4)
            axB.text(v * 1.12, y + dy, rf"${sci(v, 2)}$", fontsize=5.0, va="center", ha="left")
    assert abs(HM["FP-2"]["EBmax_M13"] / HM["FP-1"]["EBmax_M13"] - M["m13.p5.EB_ratio_fp2_fp1"]) < 1e-9
    assert abs(HM["FP-2"]["EBmax_tB"] / HM["FP-1"]["EBmax_tB"] - M["m13.p5.EB_tBonly_ratio_fp2_fp1"]) < 1e-9
    axB.plot([1e15, 1e15], [-0.5, 3.0], color=C["verm"], ls="--", lw=0.8)
    axB.text(1e15, 3.08, r"$E_B\geq10^{15}$ GeV required", fontsize=5.3, color=C["verm"], va="bottom", ha="center")
    axB.set_xscale("log"); axB.set_xlim(1e13, 3e18); axB.set_ylim(-1.45, 3.75)
    axB.set_yticks([2, 1, 0]); axB.set_yticklabels([nm for _, nm, *_ in MODS13])
    axB.set_xlabel(r"$E_{B,\max}$ [GeV] (min $\Lambda_{\rm sc}=10\,H_B$)")
    hb = [Patch(facecolor=C["grey"], edgecolor="k", lw=0.4, label=kinds[0][1]),
          Patch(facecolor="white", edgecolor=C["grey"], hatch="/////", lw=0.6, label=kinds[1][1]),
          Patch(facecolor=C["grey"], alpha=0.75, edgecolor="k", lw=0.4, label=kinds[2][1])]
    axB.legend(handles=hb, loc="upper right", fontsize=5.4, handlelength=1.6)
    axB.text(0.03, 0.03, rf"FP-2/FP-1: ${M['m13.p5.EB_ratio_fp2_fp1']:.3f}$ ($|t-t_B|\leq2$), ${M['m13.p5.EB_tBonly_ratio_fp2_fp1']:.3f}$ ($t_B$ only);"
             + "\n" + rf"$\Lambda^{{(3)}}_{{\rm sc}}(t_B)$ suppressed to ${M['m13.p5.L3tB_ratio_fp2_fp1']:.3f}\times$ FP-1",
             transform=axB.transAxes, fontsize=5.3, va="bottom")
    panel(axB, "(b)", "ul")
    # ---- (c) heavy-mediator diagnostics at M = M_H,min
    cats = [("R42_sup", "$R_{4/2}$\n(sup)"), ("R42_pt", "$R_{4/2}$\n(pointwise)"), ("chiH", r"max $\chi_H$"), ("epsX", "$\\epsilon_X=2c_2|X|$\n(max)")]
    for j, (key, _) in enumerate(cats):
        for i, (m, nm, col, mk, ms) in enumerate(MODS13):
            v = HM[nm][key]
            x = j + (i - 1) * 0.26
            if v is None:
                assert key == "epsX" and m == "fp1"
                axC.text(x, 2.4e-3, "n/a", fontsize=5.0, ha="center", va="bottom", rotation=90)
                continue
            fin(v)
            axC.bar(x, v - 1e-3, bottom=1e-3, width=0.24, color=col, edgecolor="k", lw=0.4)
            axC.text(x, v * 1.3, f"{v:.3g}", fontsize=4.9, ha="center", va="bottom", rotation=90)
    assert abs(HM["FP-2"]["epsX"] - M["m13.p3.hm.fp2.audit.epsX"]) < 1e-12 and HM["FP-2"]["epsX"] >= 1 and HM["FP-2b"]["epsX"] >= 1
    axC.axhline(1.0, color=C["verm"], ls="--", lw=0.8)
    axC.set_yscale("log"); axC.set_ylim(1e-3, 3e5); axC.set_xlim(-0.55, 3.55)
    axC.set_xticks(range(len(cats))); axC.set_xticklabels([c_[1] for c_ in cats], fontsize=6.0)
    axC.set_ylabel(r"diagnostic at $M=M_{H,\min}$")
    ku = (HM["FP-2"]["Kuv_min"], HM["FP-2b"]["Kuv_min"])
    assert min(ku) > 1
    axC.text(0.03, 0.975, r"$\epsilon_X\geq1$ for FP-2 and FP-2b: the $X^2$ term is not perturbative," + "\n"
             + "a heavy mediator is required (red flag); "
             + rf"$K_{{\rm UV,min}}={ku[0]:.3f},\ {ku[1]:.3f}>1$ ($c^2_{{\rm UV}}=1$)", transform=axC.transAxes, fontsize=5.3, va="top")
    axC.legend(handles=[Patch(facecolor=c_, edgecolor="k", lw=0.4, label=nm) for _, nm, c_, *_ in MODS13], loc="center right",
               bbox_to_anchor=(1.0, 0.62), fontsize=5.5, handlelength=1.2)
    panel(axC, "(c)", "ur")
    # ---- (d) refined one-dimensional windows (fine-tuning)
    FT = {r["param"]: r for r in TAB["m13_fine_tuning"]}
    rows = [("fp1.V0", r"FP-1 $V_0$", MARK["fp1"]), ("fp2.h0", r"FP-2 $h_0$", MARK["fp2"]), ("fp2.mu0", r"FP-2 $\mu_0$", MARK["fp2"])]
    short = {"superluminal": "superluminal", "window |t - t_B| <= 20 not reached": "window not reached",
             "ghost/gradient+negative cs2": "ghost/gradient", "fold (D_c -> 0)": "fold"}
    for i, (pk, nm, col) in enumerate(rows):
        r_ = FT[pk]
        y = 2 - i
        lo, hi = (v / r_["fiducial"] for v in r_["window"])
        fin(lo, hi)
        assert abs((hi - lo) - r_["rel_width"]) < 1e-12
        axD.barh(y, hi - lo, left=lo, height=0.3, color=col, edgecolor="k", lw=0.4)
        axD.plot(1.0, y, "|", color="k", ms=9, mew=1.0)
        axD.text(hi + 0.012, y, f"{100 * r_['rel_width']:.1f} %", fontsize=6.0, va="center", ha="left")
        axD.text(lo, y - 0.27, short[r_["class_lo"]], fontsize=5.0, va="top", ha="right")
        axD.text(hi, y - 0.27, short[r_["class_hi"]], fontsize=5.0, va="top", ha="left")
    axD.set_yticks([2, 1, 0]); axD.set_yticklabels([r_[1] for r_ in rows])
    axD.set_xlim(0.66, 1.34); axD.set_ylim(-0.85, 2.75)
    axD.set_xlabel("pass window / fiducial value (refined, M13)")
    axD.text(0.03, 0.03, rf"bisected edges, {FT['fp2.mu0']['n_eval']} evaluations each; FP-2 is" + "\n"
             + rf"${FT['fp1.V0']['rel_width'] / FT['fp2.mu0']['rel_width']:.1f}\times$ narrower than FP-1 in its thinnest direction",
             transform=axD.transAxes, fontsize=5.3, va="bottom")
    panel(axD, "(d)", "ul")
    return save(fig, "fig8_fp2_heavy_mediator_audit", "new: M13 strong-coupling minima vs heavy-mediator mass, E_B,max definitions, "
                "heavy-mediator diagnostics (R_4/2, chi_H, eps_X, K_UV) and refined one-dimensional windows")


# ====================================================================================================================== Fig. 9  OH-8 unpolarized BKL spikes and bounce entry (M14)
def fig9():
    fig = plt.figure(figsize=(7.0, 5.9))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.1], width_ratios=[1.0, 1.2])
    axA, axB, axC = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    # ---- (a) benchmark 1C: resolution convergence of the vacuum unpolarized spike
    C1 = J14["p1.1C"]
    Ns = [256, 512, 1024, 2048]
    ref = C1["VAC_N2048"]
    assert J14["p1.1C.pass"] and J14["p1.1C.spike_formed"]
    for q, lb, col, mk in (("P_spike_h", r"spike height $h_P$", C["verm"], "o"), ("P_spike_fwhm", "spike FWHM", C["blue"], "s"),
                           ("v_spike", r"$v(\theta^*)$", C["green"], "^")):
        rel = fin([abs(C1[f"VAC_N{N}"][q] - ref[q]) / abs(ref[q]) for N in Ns[:-1]])
        axA.plot(Ns[:-1], rel, "-", color=col, marker=mk, ms=3.8, mec="k", mew=0.3, lw=1.0, label=lb + r" vs $N=2048$")
    for q, lb, col, mk in (("CH_2", r"$\|C_H\|_2$ at $\tau=15$", C["black"], "D"), ("CM_2", r"$\|C_M\|_2$ at $\tau=15$", C["purple"], "v")):
        vals = fin([C1[f"VAC_N{N}"]["cons_at"]["15"][q] for N in Ns])
        axA.plot(Ns, vals, "--", color=col, marker=mk, ms=3.6, mec="k", mew=0.3, lw=0.9, label=lb)
    Nr = np.array([700.0, 2048.0])
    axA.plot(Nr, 2.0e-10 * (Nr / 700.0) ** -4, color=C["grey"], lw=0.8, ls=":", label=r"$\propto N^{-4}$")
    axA.set_xscale("log", base=2); axA.set_yscale("log")
    axA.set_xticks(Ns); axA.set_xticklabels([str(N) for N in Ns])
    axA.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axA.set_xlim(200, 2600); axA.set_ylim(1e-12, 3e7)
    axA.set_xlabel(r"grid points $N$ (benchmark 1C, $\Sigma^2_0=0.99$, $v_0=1.5$)"); axA.set_ylabel("relative difference / constraint norm")
    dt = J14["p1.1C.dt_halving"]
    ttl = (rf"$N=2048$: $h_P={ref['P_spike_h']:.4f}$, FWHM ${ref['P_spike_fwhm']:.4f}$, $v(\theta^*)={ref['v_spike']:.4f}>1$"
           + "\n" + rf"time step halved: $|\Delta h_P|={sci(dt['dP_h'], 1)}$")
    axA.legend(loc="upper right", fontsize=5.2, ncol=2, columnspacing=0.8, handlelength=1.8, title=ttl, title_fontsize=5.2)
    panel(axA, "(a)", "ll")
    # ---- (b) phase boundaries in the initial shear amplitude: GS threshold, critical bounce amplitude, onset of local bounce failure
    GS = {r["c"]: r for r in TAB["m14_gs_thresholds"]}
    CB = {r["family"]: r["thr"] for r in TAB["m14_crit_bounce"] if r["model"] == "fp1"}
    assert all(abs(r["thr"] - CB[r["family"]]) < 1e-12 for r in TAB["m14_crit_bounce"])
    ON = {r["family"]: r for r in TAB["m14_onset"]}
    rows = [("c4", 4, "POL", r"$c=4$ polarized", None, None), ("c4", 4, "U1_f1", r"$c=4$ U1, $f_Q=1$", None, None),
            ("c4", 4, "U1_f2", r"$c=4$ U1, $f_Q=2$", None, None), ("c4", 4, "U2", r"$c=4$ U2, $v=1.5$", None, None),
            ("c5", 5, "POL", r"$c=5$ polarized", "POL_c5_f0", "POL_c5_f0"), ("c5", 5, "U1_f1", r"$c=5$ U1, $f_Q=1$", "U1_c5_f1", "U1_c5_f1"),
            ("c5", 5, "U1_f2", r"$c=5$ U1, $f_Q=2$", None, None), ("c5", 5, "U2", r"$c=5$ U2, $v=1.5$", "U2_c5_v1.5", "U2_c5_v1.5"),
            ("c5", 5, "U2_DBI", r"$c=5$ U2, $v=1.5$, DBI", "U2_c5_v1.5_DBI", None)]
    ys = [9.2, 8.2, 7.2, 6.2, 4.6, 3.6, 2.6, 1.6, 0.6]
    for (cc, c, key, lb, fcb, fon), y in zip(rows, ys):
        axB.plot([0.90, 1.0], [y, y], color="0.82", lw=0.6, gid="nocheck")
        if key in GS[c]:
            v = fin(GS[c][key])
            lower = GS[c].get(f"{key}_status", "bisected") != "bisected"
            axB.plot(v, y, "o", ms=4.2, mfc="white" if lower else C["green"], mec=C["green"] if lower else "k", mew=0.9 if lower else 0.3, ls="")
            if lower:
                axB.annotate("", xy=(v + 0.009, y), xytext=(v + 0.0025, y), arrowprops=dict(arrowstyle="-|>", color=C["green"], lw=0.8))
        if fcb:
            axB.plot(CB[fcb], y - 0.27, "D", ms=4.0, color=C["verm"], mec="k", mew=0.3, ls="")
        if fon:
            o = ON[fon]
            if o["onset"] is not None:
                axB.plot(o["onset"], y + 0.27, "^", ms=4.4, color=C["orange"], mec="k", mew=0.3, ls="")
            else:
                axB.plot(o["lo"], y + 0.27, ">", ms=3.4, color=C["orange"], mec="k", mew=0.3, ls="")
    d4, d5 = GS[4], GS[5]
    shift = {(4, "U1_f1"): rf" ($\Delta={d4['d_f1']:+.4f}$)", (4, "U1_f2"): rf" ($\Delta={d4['d_f2']:+.4f}$)",
             (5, "U1_f1"): rf" ($\Delta\leq{d5['d_f1']:+.4f}$)", (5, "U1_f2"): rf" ($\Delta\leq{d5['d_f2']:+.4f}$)"}
    assert abs(d4["d_f1"] - (d4["U1_f1"] - d4["POL"])) < 1e-12 and abs(d5["d_f2"] - (d5["U1_f2"] - d5["POL"])) < 1e-12
    axB.set_yticks(ys); axB.set_yticklabels([r_[3] + shift.get((r_[1], r_[2]), "") for r_ in rows], fontsize=5.7)
    axB.set_xlim(0.90, 1.0); axB.set_ylim(-0.75, 12.2)
    axB.set_xlabel(r"initial shear amplitude $\Omega_{\sigma,0}$ ($\Omega_\star$ for U2)")
    hb = [Line2D([], [], marker="o", ls="", ms=4.2, color=C["green"], mec="k", mew=0.3, label="GS threshold (bisected)"),
          Line2D([], [], marker="o", ls="", ms=4.2, mfc="white", mec=C["green"], mew=0.9, label=r"GS up to the grid top ($\geq$)"),
          Line2D([], [], marker="D", ls="", ms=4.0, color=C["verm"], mec="k", mew=0.3, label=r"$\Omega_\sigma^{\rm crit,bounce}$ (FP-1 = FP-2)"),
          Line2D([], [], marker="^", ls="", ms=4.4, color=C["orange"], mec="k", mew=0.3, label="onset of local bounce failure"),
          Line2D([], [], marker=">", ls="", ms=3.4, color=C["orange"], mec="k", mew=0.3, label="no bounce failure up to here")]
    axB.legend(handles=hb, loc="upper left", ncol=2, fontsize=5.2, columnspacing=0.8, handletextpad=0.3)
    panel(axB, "(b)", "ur")
    # ---- (c) bounce entry: beta = k sqrt(Omega_sigma,entry) against the CMB bound
    cmb = J14["p4.cmb"]
    bound = cmb["fp1"]["beta_bound"]
    assert bound == M["m14.ref.m6.beta_bound"] == cmb["fp2"]["beta_bound"]
    for m, nm, col, mk in (("fp1", "FP-1", MARK["fp1"], "*"), ("fp2", "FP-2", MARK["fp2"], "o")):
        ser = cmb[m]["series"]
        x = fin(np.array([s["Om_s"] for s in ser])); y = fin(np.array([s["beta"] for s in ser]))
        k = cmb[m]["k"]
        lin = x <= 1e-4                                                 # k is the linear-regime fit (M14); nonlinear excess <= 4 % at 0.9
        assert np.allclose(y[lin], k * np.sqrt(x[lin]), rtol=1e-5) and 1 - 1e-5 < np.min(y / (k * np.sqrt(x))) and np.max(y / (k * np.sqrt(x))) < 1.05, m
        xf = np.logspace(-15, 0, 60)
        axC.plot(xf, k * np.sqrt(xf), "-", color=col, lw=1.0, label=rf"{nm}: $\beta\simeq k\sqrt{{\Omega_{{\sigma,\rm entry}}}}$, $k={sci(k, 2)}$ (markers: M14 series)")
        axC.plot(x, y, mk, color=col, ms=4.6 if mk == "*" else 3.2, mec="k", mew=0.3, ls="")
        oc = cmb[m]["Om_s_crit"]
        axC.plot([oc, oc], [1e-13, 1e-4], color=col, ls="--", lw=0.8, label=rf"{nm}: $\Omega^{{\rm crit}}_{{\sigma,\rm entry}}={sci(oc, 2)}$")
    axC.axhline(bound, color=C["verm"], lw=1.0, label=rf"CMB bound $|\beta|<{sci(bound, 2)}$")
    PX = {r["profile"]: r for r in TAB["m14_pixmap"]}
    pst = {"GS": ("s", C["green"], "GS"), "U2_0.95": ("^", C["blue"], r"U2 ($\Omega_\star=0.95$)"),
           "NC_U1": ("D", C["orange"], "near-critical U1"), "NC_U1_DBI": ("d", C["yellow"], "near-critical U1, DBI"),
           "NONGS": ("X", C["black"], "non-GS reference")}
    for prof, (mk, col, lb) in pst.items():
        px = [p for p in J14["p4.pixmap"][prof]["pixels"] if p["model"] == "fp2" and p["gmode"] == "rad" and p.get("beta") is not None and p["ok"]]
        xs, ys_ = fin(np.array([p["Sig2"] for p in px]), np.array([p["beta"] for p in px]))
        axC.plot(xs, ys_, mk, color=col, ms=2.2, mec="none", alpha=0.55, ls="", gid="nocheck")
        r_ = PX[prof]
        if prof == "NONGS":
            axC.plot(r_["Sig2_max"], 3e-6, mk, color=col, ms=5.0, mec="k", mew=0.3, ls="",
                     label=f"{lb}: worst pixel ($\\Omega_\\sigma={r_['Sig2_max']:.2f}$) does not bounce")
            assert not J14["p4.pixmap"]["NONGS"]["summary"]["fp2.rad"]["worst_ok"]
        else:
            axC.plot(r_["Sig2_max"], r_["beta"], mk, color=col, ms=5.0, mec="k", mew=0.3, ls="",
                     label=f"{lb}: worst pixel, " + ("CMB-safe" if r_["cmb_ok"] else "fails CMB"))
            assert (r_["beta"] < bound) == r_["cmb_ok"]
    axC.set_xscale("log"); axC.set_yscale("log")
    axC.set_xlim(1e-15, 3.0); axC.set_ylim(1e-16, 1e-4)
    axC.set_xlabel(r"shear at bounce entry $\Omega_{\sigma,\rm entry}$ (worst pixel: max over $\theta$)"); axC.set_ylabel(r"$\beta$ (CMB proxy)")
    axC.legend(loc="upper left", fontsize=5.3, ncol=2, columnspacing=0.9, handlelength=1.8)
    cbv = sorted({round(v, 4) for v in CB.values()})
    axC.text(0.40, 0.03, r"GS ($\Omega_\sigma<10^{-4}$) $\neq$ CMB-safe ($\Omega_{\sigma,\rm entry}<\Omega^{\rm crit}$): the near-critical U1 profiles are GS" + "\n"
             + r"but exceed the bound; $\Omega_\sigma^{\rm crit,bounce}$ = " + ", ".join(f"{v:.4f}" for v in cbv)
             + " (U1; U2 and U2 DBI; polarized)", transform=axC.transAxes, fontsize=5.3, va="bottom", ha="left")
    panel(axC, "(c)", "ur")
    # ---- inset (d): convergence of the constraint norms, case A (GS) vs case B (SP)
    ins = axC.inset_axes([0.735, 0.235, 0.215, 0.32])
    CO = {(r["case"], r["q"]): r for r in TAB["m14_conv_orders"]}
    Nn = np.array(J14["p3.conv"]["A"]["N"], float)
    assert list(Nn) == [256, 512, 1024, 2048] and J14["p3.conv"]["B"]["N"] == [256, 512, 1024, 2048]
    for case, col, mk in (("A", C["green"], "o"), ("B", C["verm"], "s")):
        r_ = CO[(case, "CM_2_max")]
        ins.plot(Nn, fin(r_["values"]), "-", color=col, marker=mk, ms=3.0, mec="k", mew=0.3, lw=0.9)
    ins.plot([300, 2048], [1.2e-5, 1.2e-5 * (2048 / 300) ** -4], color=C["grey"], lw=0.7, ls=":")
    ins.set_xscale("log", base=2); ins.set_yscale("log")
    ins.set_xticks([256, 2048]); ins.set_xticklabels(["256", "2048"], fontsize=5.2)
    ins.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ins.tick_params(axis="y", labelsize=5.2)
    ins.set_ylim(1e-9, 1e-1); ins.set_xlim(200, 2600)
    ins.set_title(r"max$_\tau\|C_M\|_2$ vs $N$", fontsize=5.6, pad=2)
    oa, ob = CO[("A", "CM_2_max")]["order"], CO[("B", "CM_2_max")]["order"]
    ins.text(0.04, 0.05, f"case A: order {oa:.2f}", transform=ins.transAxes, fontsize=5.0, color="#00664A", va="bottom")
    ins.text(0.96, 0.56, f"case B: order {ob:.2f}\n(no convergence)", transform=ins.transAxes, fontsize=5.0, color=C["verm"], va="center", ha="right")
    return save(fig, "fig9_oh8_unpolarized_bkl_and_bounce", "new: M14 benchmark 1C convergence, unpolarized phase boundaries (GS, critical "
                "bounce amplitude, onset), bounce-entry beta vs the CMB bound with pixel maps; inset: case A vs case B convergence")


FIGS = dict(fig1=fig1, fig2=fig2, fig3=fig3, fig4=fig4, fig5=fig5, fig6=fig6, fig7=fig7, fig8=fig8, fig9=fig9)
NAMES = dict(fig1="fig1_roots_trunk_phase3", fig2="fig2_lqc_gw_and_backreaction", fig3="fig3_dhost_quartic_and_matter",
             fig4="fig4_cuscuton_to_fp1_escape", fig5="fig5_strong_coupling_scales_1loop", fig6="fig6_fp1_cyclic_hessian_bgv",
             fig7="fig7_grand_scorecard_2026", fig8="fig8_fp2_heavy_mediator_audit", fig9="fig9_oh8_unpolarized_bkl_and_bounce")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    args = ap.parse_args()
    names = [n for n in FIGS if not args.only or n in args.only.split(",")]
    _, found = v20_figures()
    assert sorted(found) == sorted(NAMES[f"fig{i}"] for i in range(1, 8)), sorted(found)
    done = []
    for n in names:
        t0 = time.time()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            out = FIGS[n]()
        bad = [x for x in w if issubclass(x.category, (RuntimeWarning, UserWarning)) and "font cache" not in str(x.message)]
        assert not bad, f"{n}: warnings -> " + "; ".join(f"{x.category.__name__}: {str(x.message)[:140]}" for x in bad[:4])
        assert out == NAMES[n]
        done.append(out)
        e = REPORT[out]
        print(f"[v2.1-figures] {out}.pdf/.png ({e['origin']}; {time.time() - t0:.1f}s, 0 warnings, "
              f"overlap audit OK over {e['boxes_audited']} text/legend boxes, {e.get('insets_audited', 0)} inset(s))")
    BUILD.mkdir(exist_ok=True)
    rep = BUILD / "figures_report.json"
    old = json.loads(rep.read_text()) if rep.exists() else {}
    old.update(REPORT)
    old = {k: old[k] for k in sorted(old)}
    if not args.only:
        assert len(done) == 9 and sorted(old) == sorted(NAMES.values())
        for ext in ("pdf", "png"):
            fs = sorted(FIG.glob(f"fig[1-9]_*.{ext}"))
            assert [f.stem for f in fs] == sorted(NAMES.values()), (ext, fs)
    rep.write_text(json.dumps(old, indent=1) + "\n")
    print(f"[v2.1-figures] OK: {len(done)} figure(s); report {rep.relative_to(HERE)}")


if __name__ == "__main__":
    main()
