#!/usr/bin/env python3
"""Extract the 17 text files of the v2.0 bundle and check sizes / SHA-256 against the bundled SHA256SUMS.txt."""
import re, sys, os, hashlib
src, out = sys.argv[1], sys.argv[2]
s = open(src, encoding='utf-8').read()
hdr = list(re.finditer(r'^## FILE (\d+)/(\d+): `([^`]+)` \((\d+) bytes\)\n', s, re.M))
files = {}
for i, m in enumerate(hdr):
    start = m.end()
    end = hdr[i + 1].start() if i + 1 < len(hdr) else len(s)
    body = s[start:end]
    body = body[1:] if body.startswith('\n') else body
    if body.startswith('~~~~~'):
        nl = body.index('\n')
        close = body.rindex('\n~~~~~')
        txt = body[nl + 1:close]
    else:
        txt = re.sub(r'\n*---\n*$', '', body.rstrip('\n') + '\n').rstrip('\n')
    files[m.group(3)] = (txt, int(m.group(4)))
sums = {}
for ln in files['11_working_paper_v2/SHA256SUMS.txt'][0].splitlines():
    p = ln.split(None, 1)
    if len(p) == 2 and len(p[0]) == 64:
        sums[p[1].strip().lstrip('*')] = p[0]
for path, (txt, nb) in files.items():
    best = None
    for cand in (txt, txt + '\n', txt + '\n\n'):
        b = cand.encode('utf-8')
        h = hashlib.sha256(b).hexdigest()
        key = path.split('11_working_paper_v2/', 1)[1]
        if len(b) == nb:
            best = (cand, h, sums.get(key))
            break
    if best is None:
        print('SIZE MISMATCH', path, nb, len(txt.encode()))
        best = (txt + '\n', hashlib.sha256((txt + '\n').encode()).hexdigest(), sums.get(path.split('11_working_paper_v2/', 1)[1]))
    cand, h, ref = best
    dst = os.path.join(out, path)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    open(dst, 'w', encoding='utf-8').write(cand)
    print('%-60s %7d bytes  sha %s  ref %s  %s' % (path, len(cand.encode()), h[:12], (ref or '-')[:12], 'MATCH' if ref == h else ('NO-REF' if ref is None else 'DIFF')))
