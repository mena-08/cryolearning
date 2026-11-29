#!/usr/bin/env python3
"""Scaffold a new chapter.

    python3 tools/new_chapter.py p09 p09-phase-plates "Phase plates"

creates chapters/p09-phase-plates/{index.html,widgets.js} from the standard
template and prints the entry to paste into assets/js/course.js.
Add --maps if the chapter's widgets use the embedded EMDB volumes (CXV.map).
"""
import argparse
import html
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

PAGE = """<!doctype html>
<html lang="en" data-theme="dark">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title} — Cryo-EM &amp; Cryo-ET</title>
<link rel="stylesheet" href="../../assets/vendor/katex/katex.min.css">
<link rel="stylesheet" href="../../assets/css/site.css">
<script src="../../assets/js/theme.js"></script>
</head>
<body data-chapter="{id}">
<main>
<article class="chapter" id="{id}">
  <div class="chapnum">Chapter {id}</div>
  <h1>{title}</h1>
  <p class="standfirst">One or two sentences: what the reader will understand by the end.</p>

  <h2 id="{id}-s1">1. First section</h2>
  <p>Text. Inline maths \\(E = mc^2\\) and display maths \\[ \\lambda = h/p \\] are typeset by KaTeX.</p>

  <div id="w{id}-demo"></div>

  <h2 id="{id}-s2">Recap</h2>
  <ul class="chk-list">
    <li>Key point.</li>
  </ul>
</article>
</main>

<!-- shared libraries (order matters) -->
<script src="../../assets/vendor/katex/katex.min.js"></script>
<script src="../../assets/vendor/katex/auto-render.min.js"></script>
<script src="../../assets/js/course.js"></script>
<script src="../../assets/js/cx.js"></script>
{maps}<script src="../../assets/js/cxvol.js"></script>
<script src="../../assets/js/cxs.js"></script>
<script src="../../assets/js/shell.js"></script>
<!-- this chapter's interactives -->
<script src="widgets.js"></script>
</body>
</html>
"""

WIDGETS = """/* {title}: interactives.
   Each CX.widget(...) fills the <div id="w{id}-..."> of the same name in index.html.
   The toolkit (CX, CXS, CXV) is documented in the repository README. */
(function () {{
"use strict";
const S = CXS;

CX.widget('w{id}-demo', {{
  title: 'A first widget',
  caption: 'Replace me.',
  width: 880, height: 300,
  controls: [
    {{ id: 'a', label: 'Amplitude', min: 0, max: 60, step: 1, value: 30, unit: 'px' }},
  ],
  animate: true,
  draw(g, v, api) {{
    const T = CX.theme();
    S.wave(g, 40, 150, 840, 150, {{ amp: v.a, lambda: 120, phase: -v.t * 3, color: T.ac }});
    api.readout('<span class="k">amplitude</span> <b>' + v.a + ' px</b>');
  }},
}});

}})();
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("id", help="chapter id, e.g. p09 or ch17 (letters and digits only)")
    ap.add_argument("slug", help="folder name under chapters/, e.g. p09-phase-plates")
    ap.add_argument("title")
    ap.add_argument("--maps", action="store_true", help="also load assets/data/emdb-maps.js")
    a = ap.parse_args()
    if not a.id.isalnum():
        sys.exit("id must be letters and digits only")
    d = ROOT / "chapters" / a.slug
    if d.exists():
        sys.exit(f"{d} already exists")
    d.mkdir(parents=True)
    maps = '<script src="../../assets/data/emdb-maps.js"></script>\n' if a.maps else ""
    (d / "index.html").write_text(PAGE.format(id=a.id, title=html.escape(a.title), maps=maps), encoding="utf-8")
    (d / "widgets.js").write_text(WIDGETS.format(id=a.id, title=a.title), encoding="utf-8")
    print(f"created {d.relative_to(ROOT)}/index.html and widgets.js")
    print("now add this entry to a part in assets/js/course.js:\n")
    print(f"        {{ id: '{a.id}', slug: '{a.slug}', short: '{a.title}', title: '{a.title}',\n"
          f"          blurb: 'One sentence for the landing page.' }},")


if __name__ == "__main__":
    main()
