#!/usr/bin/env python3
"""
regress_engine_v2_0.py - regression of the reconstructed build engine (paper_engine_v2_1.py) against the delivered v2.0 paper.

The v2.0 build steps (snapshot build_paper_v2.py: build_tables(), the derived values, fill -> md_render, md2tex -> fill(tex)
-> UNI) are driven with paper_engine_v2_1 in v2.0 mode (V21 = False) on the v2.0 template and the v2.0 registry of the
read-only snapshot.  The result is compared with the delivered paper_v2_en.tex and paper_v2_en.md:
  * running text (everything outside longtables): line-by-line equality;
  * tables: same number of tables and rows; same multiset of numbers in every table; cell text equality is reported;
  * the Thai edition (fill + tag labels) against paper_v2_complete_th.md;
  * sha256 of all three rebuilt files against the delivered v2.0 files (byte identity).
Writes build/engine_regression_v2_0.json.  Exit code 0 only if all three files are byte-identical to v2.0.
"""
import ast
import hashlib
import importlib.util
import json
import re
import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent.parent
SNAP = HERE / "inputs" / "v2_0_snapshot" / "11_working_paper_v2"
spec = importlib.util.spec_from_file_location("paper_engine_v2_1", str(HERE / "paper_engine_v2_1.py"))
E = importlib.util.module_from_spec(spec)
sys.modules["paper_engine_v2_1"] = E
spec.loader.exec_module(E)
E.V21 = False


def v20_build_tables(M, TAB):
    """the v2.0 build_tables(), f4 and zf, exec'd unchanged from the snapshot with the engine as `b1`."""
    src = (SNAP / "build_paper_v2.py").read_text()
    tree = ast.parse(src)
    parts = [ast.get_source_segment(src, n) for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in ("f4", "zf", "build_tables")]
    ns = {"re": re, "b1": E._B1Shim, "cell": E.cell, "mdtable": E.mdtable, "M": M, "TAB": TAB}
    exec(compile("\n\n".join(parts), "build_paper_v2.py", "exec"), ns)
    return ns["build_tables"]()


def split_tables(tex):
    tabs = re.findall(r"\{\\scriptsize\\setlength.*?\\end\{longtable\}\n\}", tex, re.S)
    text = re.sub(r"\{\\scriptsize\\setlength.*?\\end\{longtable\}\n\}", "@@TABLE@@", tex, flags=re.S)
    return text, tabs


NUMRE = re.compile(r"-?\d+(?:\.\d+)?")


def main():
    MET = json.loads((SNAP / "v2_master_metrics.json").read_text())
    M, TAB = MET["metrics"], MET["tables"]
    E.V.clear()
    E.V.update(M)
    en_md = (SNAP / "templates" / "paper_v2_en.md.tmpl").read_text()
    T = v20_build_tables(M, TAB)
    heads = re.findall(r"^# (.*)", en_md.split("@appendix")[0], re.M)
    V = E.V
    V["claimscope_section"] = 1 + [h.startswith("Ledger") for h in heads].index(True)
    V["n_sections"] = len(heads)
    V["cross_n"] = len(TAB["cross_checks"]) if "cross_checks" in TAB else len(MET.get("cross_checks", []))
    V["gates_prov_n"] = len(TAB["gates"]) if "gates" in TAB else len(MET.get("gates", []))
    V["oh_n"] = len(TAB["oh_ledger"])
    V["errata_n"] = len(TAB["errata"])
    V["z_n"] = len(TAB["zscores"])
    V["score_n"] = len(TAB["scorecard_M12"])
    V["conv_n"] = len(TAB["convergence_M12"])
    V["d.robust_pct"] = M["m12.robust.pass"] / M["m12.robust.n"]
    V["d.EB_ratio_M11"] = M["m12.ratio_EBwindow_M11"]
    V["d.window_ratio_1e15"] = M["m12.so.Lambda_sc_min_over_HB.1e15"] / M["m12.MH_min_over_HB"]
    meta = E.meta_of(en_md)
    md_filled = E.fill(en_md, T)
    md_out = E.md_render(md_filled)
    title = E.fill(meta["title"], T)
    md_out = f"# {title}\n\n**{E.fill(meta['author'], T)}** — {E.fill(meta['date'], T)}\n\n" + md_out
    body = E.md2tex(E.strip_meta(en_md), meta)
    tex_tpl = (E.PREAMBLE_V20.replace("@TITLE@", E.esc(meta["title"])).replace("@AUTHOR@", E.esc(meta["author"]).replace("; ", r"\\ "))
               .replace("@DATE@", E.esc(meta["date"])) + body + "\n\\end{document}\n")
    tex_tables = {k: E.md2tex(v, meta) for k, v in T.items()}
    tex = E.fill(tex_tpl, tex_tables, tex=True)
    for a, b in E.UNI.items():
        tex = tex.replace(a, b)
    th_md = (SNAP / "templates" / "paper_v2_complete_th.md.tmpl").read_text()
    th_out = E.fill(th_md, T)
    th_out = re.sub(r"\[\[(PT|VC|EJ|CA|OL)\]\]", lambda m: f"**[{E.TAGS[m.group(1)][1]}]**", th_out)
    ref_tex = (SNAP / "paper_v2_en.tex").read_text()
    ref_md = (SNAP / "paper_v2_en.md").read_text()
    out = HERE / "build" / "engine_regression"
    out.mkdir(parents=True, exist_ok=True)
    (out / "v2_0_rebuilt.tex").write_text(tex)
    (out / "v2_0_rebuilt.md").write_text(md_out)
    (out / "v2_0_rebuilt_th.md").write_text(th_out)
    sha = lambda x: hashlib.sha256(x.encode()).hexdigest()
    ref_th = (SNAP / "paper_v2_complete_th.md").read_text()
    ident = {"paper_v2_en.tex": [sha(tex), sha(ref_tex)], "paper_v2_en.md": [sha(md_out), sha(ref_md)], "paper_v2_complete_th.md": [sha(th_out), sha(ref_th)]}
    a_txt, a_tabs = split_tables(tex)
    b_txt, b_tabs = split_tables(ref_tex)
    al, bl = a_txt.split("\n"), b_txt.split("\n")
    txt_diff = [(i + 1, x, y) for i, (x, y) in enumerate(zip(al, bl)) if x != y]
    if len(al) != len(bl):
        txt_diff.append((min(len(al), len(bl)), f"<{len(al)} lines>", f"<{len(bl)} lines>"))
    tab_rows = [(len(x.split("\\\\\n")), len(y.split("\\\\\n"))) for x, y in zip(a_tabs, b_tabs)]
    num_ok = [Counter(NUMRE.findall(re.sub(r"p\{\\dimexpr[^}]*\}", "", x))) == Counter(NUMRE.findall(re.sub(r"p\{\\dimexpr[^}]*\}", "", y)))
              for x, y in zip(a_tabs, b_tabs)]
    cell_lines = sum(1 for x, y in zip(a_tabs, b_tabs) for p, q in zip(x.split("\n"), y.split("\n")) if p != q)
    cell_total = sum(len(y.split("\n")) for y in b_tabs)
    md_split = lambda s: re.sub(r"(?m)^\|.*\n", "", s)
    mdl_a, mdl_b = md_split(md_out).split("\n"), md_split(ref_md).split("\n")
    md_diff = [(i + 1, x, y) for i, (x, y) in enumerate(zip(mdl_a, mdl_b)) if x != y]
    if len(mdl_a) != len(mdl_b):
        md_diff.append((min(len(mdl_a), len(mdl_b)), f"<{len(mdl_a)} lines>", f"<{len(mdl_b)} lines>"))
    md_tab_a = re.findall(r"(?m)^\|.*$", md_out)
    md_tab_b = re.findall(r"(?m)^\|.*$", ref_md)
    rep = dict(byte_identical={k: v[0] == v[1] for k, v in ident.items()}, sha256_rebuilt_vs_v2_0=ident, tex_text_lines=len(bl), tex_text_lines_differing=len(txt_diff), tex_tables=(len(a_tabs), len(b_tabs)),
               tex_table_rows_equal=all(x == y for x, y in tab_rows) and len(a_tabs) == len(b_tabs),
               tex_table_numbers_equal=all(num_ok) and len(a_tabs) == len(b_tabs), tex_table_lines_differing=cell_lines, tex_table_lines=cell_total,
               md_text_lines=len(mdl_b), md_text_lines_differing=len(md_diff), md_table_lines_equal=md_tab_a == md_tab_b,
               md_table_lines=(len(md_tab_a), len(md_tab_b)), first_text_diffs=[list(d) for d in txt_diff[:6]], first_md_diffs=[list(d) for d in md_diff[:6]])
    (HERE / "build" / "engine_regression_v2_0.json").write_text(json.dumps(rep, indent=1))
    ok = not txt_diff and not md_diff and rep["tex_table_rows_equal"] and rep["tex_table_numbers_equal"] and rep["md_table_lines_equal"] and all(rep["byte_identical"].values())
    print(f"[engine-regression] tex text {len(bl) - len(txt_diff)}/{len(bl)} lines identical; tables {len(a_tabs)}/{len(b_tabs)}, rows equal "
          f"{rep['tex_table_rows_equal']}, numbers equal {rep['tex_table_numbers_equal']}, cell lines identical {cell_total - cell_lines}/{cell_total}; "
          f"md text {len(mdl_b) - len(md_diff)}/{len(mdl_b)} identical, md tables identical {rep['md_table_lines_equal']}; byte-identical "
          + ", ".join(f"{k} {v}" for k, v in rep["byte_identical"].items()) + f" -> {'OK' if ok else 'DIFF'}")
    for d in txt_diff[:4] + md_diff[:3]:
        print("  line", d[0], "\n   ours:", d[1][:300], "\n   v2.0:", d[2][:300])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
