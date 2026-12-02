/* Landing page: chapter cards built from the manifest, a progress line, and the hero animation.
   Loaded after shell.js, which provides window.SHELL. */
(function () {
"use strict";
const C = window.COURSE, SH = window.SHELL, esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;');

/* ---------------------------------------------------------- chapter cards */
const host = document.getElementById('home-parts'), done = SH.progress.all();
let html = '';
C.parts.forEach((p, i) => {
  const heading = '<h2>' + esc(p.title) + '</h2>';
  html += i === 0 ? '<section class="part-block primer" id="visual-primer">' + heading :
    '<details class="part-block course-part"' + (i === 1 ? ' id="in-depth" open' : '') + '><summary>' + heading +
    '<span class="part-count">' + p.chapters.length + ' chapters</span></summary>';
  html += (p.intro ? '<p class="intro">' + esc(p.intro) + '</p>' : '') + '<div class="cards">';
  p.chapters.forEach(c => {
    html += '<a class="card' + (done[c.id] ? ' done' : '') + '" data-ch="' + c.id + '" href="' + c.url + '">' +
      '<span class="tick">\u2713</span>' + (c.num ? '<span class="n">' + esc(isNaN(c.num) ? c.num : 'Chapter ' + c.num) + '</span>' : '') +
      '<span class="t">' + esc(c.title) + '</span><span class="b">' + esc(c.blurb || '') + '</span>' +
      (c.mins ? '<span class="m">about ' + c.mins + ' min</span>' : '') + '</a>';
  });
  html += '</div>' + (i === 0 ? '</section>' : '</details>');
});
host.innerHTML = html;

/* ------------------------------------------------- where the reader is up to */
const nDone = SH.chapters.filter(c => done[c.id]).length;
const lastDone = SH.chapters.reduce((last, c, i) => done[c.id] ? i : last, -1);
const next = SH.chapters.slice(lastDone + 1).find(c => !done[c.id]) || SH.chapters.find(c => !done[c.id]);
const cta = document.getElementById('cta-primer');
if (nDone) {
  if (next) { cta.href = next.url; cta.textContent = 'Continue: ' + next.short + ' \u2192'; }
  else { cta.href = '#visual-primer'; cta.textContent = 'Revisit the visual primer \u2192'; }
  document.getElementById('home-progress').textContent = nDone + ' of ' + SH.chapters.length + ' chapters complete. Saved on this browser.';
  document.getElementById('cta-restart').hidden = false;
}

/* ------------------------------------------------------------ hero animation
   One electron wave: flat crests come down, the sample dents them, the lens gathers the
   scattered part and the picture builds up on the detector, one count at a time. */
const cv = document.getElementById('hero-canvas');
if (cv && window.CX && window.CXS) {
  const S = CXS, W = 520, H = 400, g = CX.hidpi(cv, W, H);
  cv.style.width = '';                              /* the stylesheet sizes the hero canvas */
  const r = CX.rng(9), hits = [], AX = W / 2;
  const blob = x => Math.exp(-Math.pow((x - AX + 46) / 34, 2)) + 0.7 * Math.exp(-Math.pow((x - AX - 58) / 24, 2));
  let t = 0, last = 0, visible = true, raf = 0;
  const motion = matchMedia('(prefers-reduced-motion: reduce)'), toggle = document.getElementById('hero-toggle');
  let paused = motion.matches;
  function paintToggle() {
    toggle.textContent = paused ? 'Play illustration' : 'Pause illustration';
    toggle.setAttribute('aria-pressed', String(paused));
  }
  function frame(ts) {
    raf = 0; if (!visible) return;
    const dt = last && !paused ? Math.min(0.1, (ts - last) / 1000) : 0; last = ts; t += dt;
    const T = CX.theme();
    g.clearRect(0, 0, W, H);
    /* incoming and dented crests */
    for (let n = 0; n < 9; n++) {
      const y = 12 + (t * 20 + n * 26) % 234; if (y > 236) continue;
      const depth = S.clamp01((y - 96) / 24), pts = [];
      for (let x = 90; x <= W - 90; x += 6) pts.push([x, y + depth * 9 * blob(x)]);
      S.path(g, pts, { color: T.ac, width: 2, alpha: Math.min(1, (y - 12) / 14, (236 - y) / 30) });
    }
    /* sample */
    S.rrect(g, 80, 96, W - 160, 24, 4, { fill: S.rgba(T.ac, 0.12), color: T.line });
    g.save(); g.fillStyle = S.rgba(T.ac2, 0.55);
    g.beginPath(); g.ellipse(AX - 46, 108, 46, 9, 0, 0, S.TAU); g.fill();
    g.beginPath(); g.ellipse(AX + 58, 108, 30, 7, 0, 0, S.TAU); g.fill(); g.restore();
    S.text(g, 'sample', 86, 86, { size: 11, color: T.tx3 });
    /* lens */
    S.lens(g, AX, 252, { halfW: 150, coilW: 22, coilH: 26 });
    S.text(g, 'lens', AX + 182, 252, { size: 11, color: T.ac5 });
    g.save(); g.globalAlpha = 0.5;
    [-1, -0.5, 0, 0.5, 1].forEach(u => S.path(g, [[AX + u * 150, 252], [AX - u * 150, 356]], { color: T.ac, width: 1 }));
    g.restore();
    /* detector: counts arrive at random, fewer behind the denser parts */
    S.rrect(g, 80, 358, W - 160, 26, 3, { fill: T.pane, color: T.ac3 });
    S.text(g, 'detector', 86, 348, { size: 11, color: T.tx3 });
    for (let k = 0; k < 3; k++) {
      const x = 84 + r() * (W - 168), src = W - x;              /* the image is inverted */
      if (r() > 0.25 + 0.75 * (1 - 0.8 * Math.min(1, blob(src)))) continue;
      hits.push([x, 361 + r() * 20, t]);
    }
    while (hits.length > 1400) hits.shift();
    hits.forEach(h => { g.globalAlpha = Math.max(0.25, 1 - (t - h[2]) / 12); g.fillStyle = T.ac3; g.fillRect(h[0], h[1], 1.6, 1.6); });
    g.globalAlpha = 1;
    if (!paused) raf = requestAnimationFrame(frame);
  }
  const kick = () => { if (!raf && visible) { last = 0; raf = requestAnimationFrame(frame); } };
  toggle.onclick = () => { paused = !paused; paintToggle(); kick(); };
  motion.addEventListener('change', e => { paused = e.matches; paintToggle(); kick(); });
  new MutationObserver(kick).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
  paintToggle();
  if ('IntersectionObserver' in window) new IntersectionObserver(es => { visible = es[0].isIntersecting; kick(); }).observe(cv);
  kick();
}
})();
