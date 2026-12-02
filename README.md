# Cryo-EM & Cryo-ET — an interactive course

A static website that teaches cryo-electron microscopy and tomography, from "why electrons?" to
running a full processing pipeline. No build step, no server code, no dependencies to install:
every page is plain HTML, CSS and JavaScript.

- **Visual primer** (`p01`–`p08`): animated, almost equation-free chapters that build intuition.
- **In-depth course** (`ch00`–`ch16`, `ch90`): the same topics with derivations, worked numbers and
  quantitative widgets.

Each chapter also offers **See it in code**: a short, optional JavaScript example beside a
matching visual, with concrete inputs, expected output and a plain-language interpretation.
Copy it into a browser console or run it with Node.js; no libraries are needed.

## Preview locally

Open `index.html` in a browser. Everything works straight from the file system. If you prefer a
server:

```sh
python3 -m http.server 8000      # then visit http://localhost:8000
```

## Publish on GitHub Pages

```sh
git remote add origin git@github.com:<user>/<repo>.git
git push -u origin main
```

Then in the repository: **Settings → Pages → Build and deployment → Deploy from a branch →
`main` / `(root)`**. The site appears at `https://<user>.github.io/<repo>/`. The empty `.nojekyll`
file tells GitHub to serve the files as they are.

`.gitignore` keeps the reference PDFs and the original single-file course out of the repository.
The books are copyrighted: do not publish them.

## Layout

```
index.html                     landing page (cards generated from the manifest)
resources/index.html           books and lectures, mapped to chapters
resources/references.html      linked bibliography and claim-level source notes
resources/references.json      editable source records for the bibliography
chapters/<slug>/index.html     one chapter: the text
chapters/<slug>/widgets.js     that chapter's interactives
assets/js/course.js            THE MANIFEST: which chapters exist, in what order
assets/js/shell.js             sidebar, top bar, theme, table of contents, prev/next, progress, quizzes
assets/js/home.js              builds the landing page from the manifest
assets/js/cx.js                CX   – plots and the widget framework
assets/js/cxs.js               CXS  – scene drawing: rays, waves, lenses, labels
assets/js/cxvol.js             CXV  – 3-D volumes, projections, animation timeline
assets/js/theme.js             applies the saved light/dark theme before first paint
assets/css/site.css            the design system
assets/css/home.css            landing-page layout
assets/data/emdb-maps.js       real EMDB density (apoferritin, TRPV1, in-situ ribosome), 64³ each
assets/vendor/katex/           KaTeX, with fonts embedded
tools/new_chapter.py           scaffolds a new chapter
tools/check.js                 checks links, ids and every widget (Node only, nothing to install)
tools/browser_test.js          optional cross-engine, theme and touch-emulation checks
tools/image_model_test.js      numerical checks of CTF and Poisson image formation
tools/build_references.js      regenerates the bibliography from its JSON records
```

A chapter is self-contained: its folder holds everything specific to it. Shared behaviour
lives in `assets/`. Pages are edited directly; only the bibliography is generated from JSON.

## Common tasks

**Edit a chapter.** Change `chapters/<slug>/index.html` (text) or `widgets.js` (interactives) and
reload the page. If the browser shows the old version, do a hard reload (it caches scripts).

**Check your work.**

```sh
node tools/check.js                      # every chapter
node tools/check.js p04-image-formation  # one chapter
```

This verifies that links and anchors resolve, that every chapter is in the manifest, and it runs
every widget on every step, at several times, with each control at its minimum, middle and
maximum, reporting any exception. It cannot see whether a drawing looks right; open the page for
that.

For real-browser checks (optional developer dependencies, not needed by the site):

```sh
npm install --no-save playwright
npx playwright install chromium firefox webkit
# Omit the chapter in browser_test.js to check every page; --shots /tmp/cryo-shots saves previews.
node tools/browser_test.js p04-image-formation
node tools/guided_test.js --browsers chromium,firefox,webkit  # guided presets, keyboard controls and optional analysis
node tools/code_examples_test.js         # execute every published snippet and check its output
node tools/code_examples_browser_test.js # check disclosure, copyable code and mobile layout
```

The harness covers both themes on desktop and portrait/landscape touch-emulated phones.
Emulation is not a substitute for testing on physical touch devices.

Run `node tools/image_model_test.js` after changing the shared image-formation model.
Edit `resources/references.json` to update bibliography records or claim notes, then run
`node tools/build_references.js`. The generated page remains plain HTML.

**Add a chapter.**

```sh
python3 tools/new_chapter.py p09 p09-phase-plates "Phase plates"
```

then paste the printed entry into the right part of `assets/js/course.js`. The sidebar, landing
page and previous/next links pick it up from there.

**Reorder, rename or regroup chapters.** Edit `assets/js/course.js` only.

**Remove a chapter.** Delete its folder and its manifest entry, and search the other chapters for
links to it (`grep -r "<slug>/index.html" chapters`).

**Restyle.** Colours, fonts and spacing are CSS variables at the top of `assets/css/site.css`.

## Authoring contract

### The page

Every chapter page has the same skeleton (generate it with `tools/new_chapter.py`):

```html
<body data-chapter="p02">                      <!-- must match the id in course.js -->
<main>
<article class="chapter" id="p02">
  <div class="chapnum">Visual primer · P2</div>
  <h1>Title</h1>
  <p class="standfirst">What the reader gets from this chapter.</p>
  <h2 id="p02-s1">1. Section</h2>              <!-- every h2 needs an id: it becomes the sidebar TOC -->
  ...
  <div id="wp02-gun"></div>                    <!-- an empty div is the mount point of a widget -->
</article>
</main>
... the shared <script> tags, then <script src="widgets.js"></script>
```

- Section ids are `<chapterid>-s<N>`, widget ids `w<chapterid>-<name>`.
- Links to another chapter are relative and name the file: `../ch06-ctf/index.html#ch06-s3`.
  Always include `index.html`, so the site also works when opened from disk.
- Maths: `\( inline \)` and `\[ display \]`, typeset by KaTeX.
- Do not add the sidebar, table of contents or previous/next links by hand; `shell.js` builds them.
- Load `assets/data/emdb-maps.js` (1.4 MB) only in chapters whose widgets call `CXV.map(...)`.

### Text components (all in `site.css`)

| Markup | Use |
|---|---|
| `<p class="standfirst">` | chapter summary under the title |
| `<p class="lead">` | a larger opening paragraph |
| `<div class="goals"><span class="lbl">…</span><ul class="chk-list">…` | learning goals |
| `<div class="bigidea"><span class="lbl">…</span><p>…</p></div>` | the one sentence to remember |
| `<div class="callout note\|warn\|insight\|practice\|analogy"><span class="lbl">…</span><p>…` | side notes |
| `<div class="box derivation\|example\|worked"><div class="hd">…</div><div class="bd">…` | derivations and worked examples |
| `<div class="keyeq"><span class="tag">…</span>\[ … \]</div>` | a key equation |
| `<ul class="watch"><li><a href="https://youtu.be/ID">Title<small>who · length</small></a></li>` | lecture links |
| `<a class="deeper" href="…"><b>Go deeper →</b> …</a>` | pointer from the primer to the in-depth chapter |
| `<div class="quiz" data-answer="2"><p class="q">…</p><button>…</button>…<p class="why">…</p></div>` | multiple choice; `data-answer` is the 1-based index of the right option |
| `<div class="grid2">` | two columns |
| `<figure class="figure"><svg …/><figcaption>…` | a static diagram |
| `<ul class="chk-list">` | recap list |
| `<details class="code-example"><summary>See it in code: …</summary><div class="code-body">…` | optional standalone code, output and visual interpretation |
| `<ul class="sources">` | references |

### Widgets: `CX.widget(id, spec)`

```js
CX.widget('wp04-defocus', {
  title: 'Defocus changes what you see',
  caption: 'One or two sentences telling the reader what to look at and what to try.',
  width: 880, height: 400,              // logical pixels; the canvas scales with the page
  primary: ['df'],                       // primer: one main lever; other controls stay available under Adjust parameters
  presets: [
    { label: 'Near focus', values: { df: 0.2 } },
    { label: 'More contrast', values: { df: 2 } },
  ],
  controls: [
    { id: 'df', label: 'Defocus', min: 0.2, max: 4, step: 0.1, value: 1.5, unit: 'µm' },   // slider
    { id: 'mode', type: 'select', label: 'Show', value: 'a', options: [['a', 'A'], ['b', 'B']] },
    { id: 'env', type: 'check', label: 'Envelope', value: true },
    { id: 'again', type: 'button', label: 'New noise' },      // v.again counts the clicks
    { id: 'go', type: 'play', label: 'Animate' },             // a play/pause checkbox
  ],
  animate: true,          // draw() runs every frame while the widget is on screen; v.t = seconds
  steps: [                // optional Back/Next narration; v.step = index, v.stepT = seconds in this step
    { title: 'The wave arrives', text: 'HTML shown under the canvas for this step.' },
  ],
  drag: true,             // with onmouse: touch drags on the canvas do not scroll the page
  onmouse(x, y, v, api, kind) { /* kind: 'down' | 'drag' | 'move' | 'leave'; return false to skip a redraw */ },
  draw(g, v, api) {       // g: CanvasRenderingContext2D, already cleared to the widget background
    const T = CX.theme();                 // colours of the current theme: T.ac, T.ac2 … T.tx, T.line, T.pane
    const p = api.plot({ rect: [0, 0, 440, 400], xlim: [0, 1], ylim: [-1, 1], xlabel: 'x', ylabel: 'y' });
    p.line(xs, ys, { color: T.ac, label: 'curve' }); p.legend();
    api.image([440, 0, 440, 400], data, nx, ny, { cmap: 'gray', title: 'An image' });
    api.readout('<span class="k">label</span> <b>value</b>');
    api.summary('A short, plain-language result.');  // optional; always visible
    api.set('df', 2.0);                   // move a control from code (used by animations)
  },
});
```

Rules that keep widgets robust:

- `draw` must be a pure function of `v` plus whatever state the widget keeps in its own closure. It
  is called on every control change, on theme change, and every frame when animating.
- Take every colour from `CX.theme()` so that both themes work; never hard-code a text colour.
- Widgets paint lazily when they scroll into view and stop animating when they scroll out, so a
  page can hold many of them.
- Precompute anything expensive outside `draw` and cache by parameter value.
- Primer widgets lead with `primary` controls and optional comparison `presets`. Their full readout
  stays under **How it works & data**; secondary controls stay under **Adjust parameters**.
- Keep quantitative details available, but give the reader one useful interaction before asking
  them to tune a model. In-depth chapter controls remain fully exposed.

**CX** (`assets/js/cx.js`)

| | |
|---|---|
| `api.plot(opts)` → plot | `opts`: `rect`, `xlim`, `ylim`, `xlog`, `ylog`, `xlabel`, `ylabel`, `title`, `xticks`, `yticks`, `xfmt`, `yfmt`, `margin`, `grid` |
| plot methods | `line(xs, ys, {color,width,dash,alpha,label})`, `fill`, `points`, `bars`, `rect`, `hline`, `vline`, `ann(x,y,text,{…})`, `arrow`, `legend({loc})`, `imshow`, `colorbar`, `X(v)`, `Y(v)`, `invX`, `invY` |
| `api.image(rect, data, nx, ny, opts)` | a square image panel; `opts`: `cmap`, `title`, `xlabel`, `vmin`, `vmax`, `sym`, `percentile`, `smooth`, `scalebar`; returns `{x, y, side}` |
| arrays | `CX.linspace`, `CX.zeros`, `CX.map(arr, f)`, `CX.minmax`, `CX.clamp` |
| Fourier | `CX.fft1(re, im, inverse)`, `CX.fft2(re, im, n, inverse)`, `CX.fftshift2(a, n)` (lengths must be powers of two) |
| random | `CX.rng(seed)` → `() => [0,1)`, `CX.gaussian(r)`, `CX.poisson(r, mean)` |
| physics | `CX.PH.lambda(V)` Å, `beta(V)`, `gamma(V)`, `sigma(V)`, `chi(k, λ, Cs_mm, df_Å)`, `ctf(k, λ, Cs_mm, df_Å, w, phase)` |
| colour maps | `gray`, `viridis`, `inferno`, `magma`, `plasma`, `rdbu`, `coolwarm`, `emgray` |

**CXS** (`assets/js/cxs.js`) — pictures rather than charts. Every function takes `g` first.

| | |
|---|---|
| timing | `seg(t, a, b)` 0→1 across a time window, `ease`, `easeOut`, `pulse(t, period)`, `loop(t, period)`, `lerp`, `clamp01` |
| colour | `rgba(color, alpha)`, `mix(c1, c2, t)` |
| primitives | `line`, `path(g, pts, {close, fill})`, `arrow(…, {both})`, `circle`, `rrect`, `glow(g, x, y, r, color, alpha)` |
| text | `text(g, str, x, y, {size, color, align, baseline, bold, mono, box})` (use `\n` for lines), `callout(g, str, x, y, tx, ty)` |
| waves | `wave(g, x1, y1, x2, y2, {lambda, amp, phase, env})`, `wavefronts(g, x, y, w, h, {lambda, angle, phase})`, `ripples(g, x, y, {lambda, phase, rmax})` |
| microscope parts | `lens(g, cx, cy, {halfW, coilW, coilH, strength})`, `aperture(g, cx, cy, {halfW, hole})`, `panel(g, x, y, w, h, {title})` |

All options accept `alpha`, and alpha composes with whatever the caller has set. In column
drawings the optic axis is vertical and electrons travel down.

**CXV** (`assets/js/cxvol.js`) — real density.

```js
const vol = CXV.map('apoferritin_overview');   // also 'trpv1_overview', 'trpv1_detail', 'ribosome_insitu'
vol.n; vol.apix;                               // 64 voxels per side, ångström per voxel
vol.project(2);                                // Float32Array n×n: projection along z
vol.rotproj(phi, theta, psi);                  // projection along any direction (degrees, ZYZ)
vol.slice(2, 32);  vol.lowpass(8).project(2);  // central slice; low-pass to 8 Å, then project
CXV.provenance('apoferritin_overview');        // "EMD-… · title · deposited at … Å" for a readout
CXV.timeline(v, api, { play: 'go', pos: 'frame', max: 40, period: 5 });   // drives a slider while playing
```

For simulated recordings, `CXV.toPhase(projection, peakRadians, solventFloor)` converts
arbitrary map density into an explicitly chosen teaching phase scale, not a calibrated potential.
`CXV.expose(phase, n, angstromsPerPixel, options)` applies the weak-phase CTF and optional
Poisson counting noise. Options include `defocus` (µm, underfocus positive), `kv`, `cs` (mm),
`w` (amplitude contrast), `bfactor` (Å²), `dose` (electrons/Å²) and a seeded `rng`.
Without `dose` the result is intensity with mean one; with `dose` it is electron counts.
`CX.PH.ctf` and `CXV.ctf1` use the same normalized transfer:
`T = -sin(chi - asin(w) - phasePlate)`, with intensity contrast `-2 * phase * T`.
Positive `phasePlate` (radians) advances scattered waves relative to the unscattered beam.
The approximation omits multiple scattering and is unsuitable for strong phase objects.

### House style for the visual primer

1. One idea per section. Open with the idea in plain words, then show it, then name it.
2. Every section that can be shown, is shown: an animation or something to drag. Prefer one
   picture that moves to three that do not.
3. Step-through widgets (`steps`) for anything that happens in stages.
4. No equation unless it is the point. If one appears, every symbol is named in the same sentence.
5. Captions tell the reader what to look at and what to try.
6. End with a recap list, two or three `.quiz` blocks, a `.deeper` link into the in-depth course,
   and a sources list.
7. Cite measured values; label chosen simulation settings and show the assumptions behind derived examples.
8. Pair optional code with a specific visual and explain what the numbers mean in that picture.
   Keep snippets short, dependency-free and explicit about units and teaching assumptions. Use
   `<code class="language-javascript">` inside a keyboard-focusable `<pre>`, and publish the
   exact logged result in `<pre class="code-output"><samp>…</samp></pre>`. Label the language and
   how to run it; verify with `node tools/code_examples_test.js`. Do not make code or a derivation
   a prerequisite for understanding the main visual.

## Sources

The primer follows the arc of Grant Jensen's lecture series *Getting Started in Cryo-EM* (Caltech)
and draws on three books for facts and emphasis; each chapter lists what it used. All text and
drawings on the site are original. Where a widget shows a real molecule, the density is deposited
EMDB data and its readout carries the accession code; other specimens are synthetic teaching models.

- F. Förster and A. Briegel (eds.), *Cryo-Electron Tomography: Structural Biology in situ*, Springer 2024.
- T. Gonen and B. L. Nannenga (eds.), *CryoEM: Methods and Protocols*, Methods in Molecular Biology 2215, Springer 2021.
- R. Singh, *Transmission Electron Microscopy Sample Preparation*, Springer 2024.
