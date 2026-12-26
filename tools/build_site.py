#!/usr/bin/env python3
"""Build docs/index.html from site/partials/*.html (stdlib only).

Usage:  python3 tools/build_site.py

Conventions in the partials
  {{Chinese||English}}      -> two <span>s; CSS shows one according to <html data-lang>
  @@MOL_name@@           -> inline SVG skeletal formula from site/mols.py
  'zh||en' in JS strings and data-* attributes is split at runtime by T().
"""
import pathlib, re, sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "site"))
from mols import MOLS  # noqa: E402

parts = sorted((ROOT / "site" / "partials").glob("*.html"))
html = "".join(p.read_text(encoding="utf8") for p in parts)
html = re.sub(r"@@MOL_(\w+)@@", lambda m: MOLS[m.group(1)], html)


def bi(m):
    zh, en = m.group(1), m.group(2)
    return f'<span class="zh">{zh}</span><span class="en">{en}</span>'


html, n = re.subn(r"\{\{(.*?)\|\|(.*?)\}\}", bi, html, flags=re.S)
left = re.findall(r"@@\w+@@|\{\{", html)
if left:
    sys.exit(f"unresolved markers: {sorted(set(left))}")
out = ROOT / "docs" / "index.html"
out.write_text(html, encoding="utf8")
(ROOT / "docs" / ".nojekyll").write_text("")
print(f"built {out.relative_to(ROOT)}: {len(html):,} chars, {n} bilingual strings, {len(parts)} partials")
