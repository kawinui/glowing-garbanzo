#!/usr/bin/env python3
"""Extract verified bibliographic data (title, authors, journal reference, DOI) from the arXiv abstract
pages fetched for M15 (public bibliographic IDs only).  The pages are untrusted input: they are parsed
as text with regular expressions, nothing in them is executed or followed.

Run with:  python3 -I tools/extract_bib.py <papers_dir> <out_json>
(each paper in its own sub-directory <papers_dir>/<id>/abs.html, fetched with the generic User-Agent
m15-bibliographic-fetch/1.0).
"""
import hashlib
import html
import json
import os
import re
import sys


def field(page, label):
    m = re.search(r'<td class="tablecell label">\s*' + label + r'\s*</td>\s*<td class="tablecell[^"]*">(.*?)</td>', page, re.S)
    if not m:
        return None
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", m.group(1)))).strip()


def main(papers, out):
    rows = {}
    for d in sorted(os.listdir(papers)):
        p = os.path.join(papers, d, "abs.html")
        if not os.path.isfile(p):
            continue
        raw = open(p, "rb").read()
        page = raw.decode("utf-8", "replace")
        meta = lambda n: [html.unescape(v) for v in re.findall(r'<meta name="citation_%s" content="([^"]*)"' % n, page)]
        aid = (meta("arxiv_id") or [d.replace("_", "/")])[0]
        rows[aid] = dict(arxiv_id=aid, title=(meta("title") or [None])[0], authors=meta("author"),
                         date=(meta("date") or [None])[0], doi=(meta("doi") or [None])[0],
                         journal_ref=field(page, r"Journal&nbsp;reference:"),
                         report_no=field(page, r"Report&nbsp;number:"),
                         abs_html_sha256=hashlib.sha256(raw).hexdigest(),
                         eprint_sha256=(hashlib.sha256(open(os.path.join(papers, d, "eprint.bin"), "rb").read()).hexdigest()
                                        if os.path.isfile(os.path.join(papers, d, "eprint.bin")) else None))
    json.dump(dict(source="arXiv abstract pages (arxiv.org/abs/<id>), fetched 2026-12-12 with User-Agent "
                          "m15-bibliographic-fetch/1.0; parsed as text only", papers=rows),
              open(out, "w"), indent=1, ensure_ascii=False)
    for k, r in rows.items():
        print(k, "|", r["title"], "|", "; ".join(r["authors"]), "|", r["journal_ref"], "|", r["doi"])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
