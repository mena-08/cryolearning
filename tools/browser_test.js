#!/usr/bin/env node
/* Cross-browser test of the whole site in real browser engines (optional; tools/check.js
   needs nothing, this needs Playwright).

   One-time setup, anywhere outside or inside the repository (node_modules is git-ignored):
       npm install --no-save playwright && npx playwright install chromium firefox webkit

   Run:
       node tools/browser_test.js                         all pages, three engines
       node tools/browser_test.js p04-image-formation     one chapter
       node tools/browser_test.js --browsers webkit --shots /tmp/shots

   For every engine (Chromium = Chrome/Edge, Firefox, WebKit = Safari) it opens every page
   straight from the file system and checks:
     desktop, dark and light theme
       - no script error and no "widget error" on load, while every widget scrolls into view,
         while every slider goes to min / max / default, every checkbox and select is toggled,
         every button and every step is pressed, and the mouse is dragged across every canvas;
       - every canvas has actually been drawn on (it is not one flat colour);
       - the enlarge button fills the window and restores;
       - quizzes accept the right answer; maths typeset without errors;
       - draw time of every widget (reported; flagged above 30 ms).
     phone, upright (390 x 844) and sideways (844 x 390), touch input
       - the page is not wider than the screen;
       - the contents button opens the sidebar;
       - every widget draws; a tap and a touch drag on every canvas raise no error, and on
         widgets that respond to dragging the page does not scroll under the finger;
       - an enlarged widget's canvas fits the screen.
   --shots DIR also saves a PNG of every canvas in both themes (for looking at them).
   Exit status 1 if anything failed. "Touch" here is the engine's own touch emulation, which
   exercises the same pointer-event code paths as a finger; it is not a physical device. */
'use strict';
const fs = require('fs'), path = require('path'), url = require('url');
let pw;
try { pw = require('playwright'); }
catch (e) { console.error('Playwright is not installed. See the setup lines at the top of tools/browser_test.js.'); process.exit(2); }

const ROOT = path.resolve(__dirname, '..');
const args = process.argv.slice(2);
const opt = (name, dflt) => { const i = args.indexOf('--' + name); if (i < 0) return dflt; const v = args[i + 1]; args.splice(i, 2); return v; };
const engines = opt('browsers', 'chromium,firefox,webkit').split(',');
const shots = opt('shots', null);
const want = args.filter(a => !a.startsWith('--'));
const slugs = fs.readdirSync(path.join(ROOT, 'chapters')).filter(d => fs.statSync(path.join(ROOT, 'chapters', d)).isDirectory()).sort();
let pages = [['home', 'index.html'], ['resources', 'resources/index.html']].concat(slugs.map(s => [s, 'chapters/' + s + '/index.html']));
if (fs.existsSync(path.join(ROOT, 'resources/references.html'))) pages.splice(2, 0, ['references', 'resources/references.html']);
if (want.length) pages = pages.filter(p => want.includes(p[0]));
const fileUrl = rel => url.pathToFileURL(path.join(ROOT, rel)).href;
if (shots) fs.mkdirSync(shots, { recursive: true });

const failures = [], warnings = [], timings = [];
const sleep = ms => new Promise(r => setTimeout(r, ms));

/* runs in the page: scroll each widget into view, let it paint, and report on its canvas */
async function inspectWidgets(wantPng) {
  const out = [];
  for (const h of Array.from(document.querySelectorAll('.widget'))) {
    const c = h.querySelector('canvas'), g = c.getContext('2d'), seen = new Set();
    c.scrollIntoView({ block: 'center' });
    const deadline = performance.now() + 5000;
    /* Lazy painting follows IntersectionObserver, not a fixed number of animation frames.
       Wait for visible content rather than forcing a render or assuming a timer was enough. */
    do {
      seen.clear();
      for (let j = 1; j < 12; j++) for (let i = 1; i < 24; i++) {
        const d = g.getImageData(Math.floor(c.width * i / 24), Math.floor(c.height * j / 12), 1, 1).data;
        seen.add(d[0] << 16 | d[1] << 8 | d[2]);
      }
      if (seen.size >= 4 && !h.textContent.includes('Computing in small batches')) break;
      if (performance.now() > deadline) throw new Error(h.id + ' did not finish painting');
      await new Promise(r => setTimeout(r, 16));
    } while (true);
    let ms = 0;
    if (h._cx) { const t0 = performance.now(); for (let k = 0; k < 8; k++) { if (h._cx.spec.animate) h._cx.v.t += 0.03; h._cx.render(); } ms = (performance.now() - t0) / 8; }
    const r = c.getBoundingClientRect();
    out.push({ id: h.id, colours: seen.size, ms: ms, cssW: r.width, drag: !!(h._cx && h._cx.spec.drag), mouse: !!(h._cx && h._cx.spec.onmouse),
      animate: !!(h._cx && h._cx.spec.animate), png: wantPng ? c.toDataURL('image/png') : null });
  }
  return out;
}
/* runs in the page: drive every control of every widget; returns nothing, errors surface through the console */
async function exerciseControls() {
  const fire = (el, type) => el.dispatchEvent(new Event(type, { bubbles: true }));
  for (const h of Array.from(document.querySelectorAll('.widget'))) {
    h.scrollIntoView({ block: 'center' });
    await new Promise(r => setTimeout(r, 30));
    const advanced = h.querySelector('.wadvanced');
    if (advanced && !advanced.open) advanced.querySelector('summary').click();
    for (const preset of h.querySelectorAll('.wpresets button')) preset.click();
    for (const s of Array.from(h.querySelectorAll('.wctl input[type=range]'))) {
      const v0 = s.value;
      for (const v of [s.min, s.max, v0]) { s.value = v; fire(s, 'input'); }
    }
    for (const s of Array.from(h.querySelectorAll('.wctl select'))) {
      const v0 = s.value;
      for (const o of Array.from(s.options)) { s.value = o.value; fire(s, 'change'); }
      s.value = v0; fire(s, 'change');
    }
    for (const c of Array.from(h.querySelectorAll('.wctl input[type=checkbox]'))) { c.click(); await new Promise(r => setTimeout(r, 60)); c.click(); }
    for (const b of Array.from(h.querySelectorAll('.wctl button'))) b.click();
    const next = h.querySelector('.wsteps .snext');
    if (next) { const n = h.querySelectorAll('.wsteps .sdots button').length; for (let k = 0; k < n; k++) { next.click(); await new Promise(r => setTimeout(r, 40)); } }
    const pause = h.querySelector('.wpause'); if (pause) { pause.click(); pause.click(); }
    const deadline = performance.now() + 5000;
    while (h.textContent.includes('Computing in small batches')) {
      if (performance.now() > deadline) throw new Error(h.id + ' reconstruction did not finish after controls');
      await new Promise(r => setTimeout(r, 25));
    }
    if (advanced && advanced.open) advanced.querySelector('summary').click();
  }
}

async function runPage(ctx, engine, profile, name, rel, o) {
  const page = await ctx.newPage(), errs = [], where = engine + ' ' + profile + ' ' + name;
  page.setDefaultTimeout(5000);
  console.log('  checking ' + where);
  page.on('pageerror', e => errs.push('script error: ' + e.message));
  page.on('console', m => { if (m.type() === 'error' && !/favicon/.test(m.text())) errs.push('console: ' + m.text().slice(0, 200)); });
  const fail = msg => { const message = where + ': ' + msg; failures.push(message); console.error('  FAIL ' + message); };
  try {
    await page.goto(fileUrl(rel), { waitUntil: 'load' });
    await page.addStyleTag({ content: 'html{scroll-behavior:auto !important}' });   /* the test jumps; it does not glide */
    await sleep(150);
    const initialTheme = await page.getAttribute('html', 'data-theme');
    await page.click('#themebtn');
    if (await page.getAttribute('html', 'data-theme') === initialTheme) fail('theme button did not switch theme');
    if (await page.getAttribute('html', 'data-theme') !== o.theme) {
      await page.click('#themebtn');
    }
    const info = await page.evaluate(() => ({
      over: document.documentElement.scrollWidth - window.innerWidth, nav: document.querySelectorAll('#nav a[data-ch]').length,
      katexErr: document.querySelectorAll('.katex-error').length, rawTex: /\\\(|\\\[/.test(document.querySelector('main').innerText),
    }));
    if (info.over > 1) fail('page is ' + info.over + ' px wider than the window');
    if (info.nav < 20) fail('sidebar has only ' + info.nav + ' chapter links');
    if (info.katexErr) fail(info.katexErr + ' maths typesetting error(s)');
    if (info.rawTex) fail('untypeset maths delimiters are visible');

    const ws = await page.evaluate(inspectWidgets, !!(shots && o.shots));
    for (const w of ws) {
      if (w.colours < 4) fail('#' + w.id + ' canvas looks blank (' + w.colours + ' colours)');
      if (o.mobile && w.cssW > o.width) fail('#' + w.id + ' canvas is wider than the screen');
      timings.push([w.ms, where + ' #' + w.id]);
      if (w.png) fs.writeFileSync(path.join(shots, w.id + '-' + o.theme + '-' + engine + '.png'), Buffer.from(w.png.split(',')[1], 'base64'));
    }

    if (o.controls) {
      await page.evaluate(exerciseControls);
      /* the mouse: move, press, drag, release on every canvas */
      for (const w of ws) {
        const c = page.locator('#' + w.id + ' canvas'); await c.scrollIntoViewIfNeeded(); const b = await c.boundingBox(); if (!b) continue;
        await page.mouse.move(b.x + b.width * 0.3, b.y + b.height * 0.4); await page.mouse.down();
        await page.mouse.move(b.x + b.width * 0.6, b.y + b.height * 0.55, { steps: 4 }); await page.mouse.up();
      }
      /* enlarge and restore the first widget */
      if (ws.length) {
        const h = '#' + ws[0].id; await page.locator(h).scrollIntoViewIfNeeded();
        await page.click(h + ' .wfull');
        const full = await page.evaluate(sel => { const e = document.querySelector(sel), r = e.getBoundingClientRect(); return e.classList.contains('full') && r.width >= innerWidth - 1 && r.height >= innerHeight - 1; }, h);
        if (!full) fail(h + ' did not enlarge to fill the window');
        await page.keyboard.press('Escape');
        if (await page.evaluate(sel => document.querySelector(sel).classList.contains('full'), h)) fail(h + ' did not restore on Escape');
      }
      /* quizzes: the marked answer is accepted */
      const quiz = await page.evaluate(() => Array.from(document.querySelectorAll('.quiz')).map(q => {
        const k = parseInt(q.getAttribute('data-answer'), 10), bs = q.querySelectorAll('button');
        if (!(k >= 1 && k <= bs.length)) return 'data-answer out of range'; bs[k - 1].click();
        return q.classList.contains('answered') && bs[k - 1].classList.contains('right') ? null : 'right answer not accepted';
      }).filter(Boolean));
      quiz.forEach(q => fail('quiz: ' + q));
    }

    if (o.mobile) {
      /* sidebar */
      const nav = page.locator('#nav');
      const hidden = await nav.evaluate(e => e.getBoundingClientRect().right <= 1);
      await page.locator('#navbtn').tap();
      await page.waitForFunction(() => document.getElementById('nav').getBoundingClientRect().left >= -1);
      await page.locator('#navshade').tap({ position: { x: o.width - 8, y: 10 } });
      await page.waitForFunction(() => document.getElementById('nav').getBoundingClientRect().right <= 1);
      const navOk = hidden;
      if (!navOk) fail('sidebar does not open and close from the contents button');
      /* touch: a tap, then a drag, on every canvas */
      for (const w of ws) {
        const c = page.locator('#' + w.id + ' canvas'); await c.scrollIntoViewIfNeeded(); const b = await c.boundingBox(); if (!b) continue;
        await page.touchscreen.tap(b.x + b.width * 0.5, b.y + b.height * 0.5);
        const moved = await page.evaluate(async sel => {
          const c = document.querySelector(sel), r = c.getBoundingClientRect(), y0 = window.scrollY;
          const ev = (type, fx, fy) => c.dispatchEvent(new PointerEvent(type, { bubbles: true, cancelable: true, pointerId: 7, pointerType: 'touch', isPrimary: true,
            clientX: r.left + r.width * fx, clientY: r.top + r.height * fy, buttons: type === 'pointerup' ? 0 : 1 }));
          ev('pointerdown', 0.3, 0.4); for (let k = 1; k <= 5; k++) ev('pointermove', 0.3 + 0.06 * k, 0.4 + 0.03 * k); ev('pointerup', 0.6, 0.55);
          await new Promise(r2 => setTimeout(r2, 40));
          return { scrolled: Math.abs(window.scrollY - y0), touchAction: getComputedStyle(c).touchAction };
        }, '#' + w.id + ' canvas');
        if (w.drag && moved.touchAction !== 'none') fail('#' + w.id + ' is draggable but touch-action is "' + moved.touchAction + '": the page would scroll under the finger');
        if (w.mouse && !w.drag && !/pan-y/.test(moved.touchAction)) warnings.push(where + ' #' + w.id + ': touch-action is "' + moved.touchAction + '"');
      }
      /* enlarged canvas fits the screen */
      if (ws.length) {
        const h = '#' + ws[0].id; await page.locator(h).scrollIntoViewIfNeeded(); await page.locator(h + ' .wfull').tap();
        const fit = await page.evaluate(sel => { const e = document.querySelector(sel), c = e.querySelector('canvas').getBoundingClientRect();
          return { full: e.classList.contains('full'), w: c.width, h: c.height, iw: innerWidth, ih: innerHeight }; }, h);
        if (!fit.full) fail(h + ' did not enlarge on tap');
        else if (fit.w > fit.iw + 1) fail(h + ' enlarged canvas is wider than the screen');
        else if (o.width > o.height && fit.h > fit.ih + 1) fail(h + ' enlarged canvas is taller than the sideways screen');
        else if (o.width < o.height && ws[0].cssW && fit.w < ws[0].cssW - 1) fail(h + ' enlarged canvas is smaller than the normal one');
        await page.locator(h + ' .wfull').tap();
      }
    }
    await sleep(60);
  } catch (e) { fail('test aborted: ' + e.message.split('\n')[0]); }
  Array.from(new Set(errs)).forEach(e => fail(e));
  await page.close();
}

(async () => {
  const PROFILES = [
    ['desktop dark', { width: 1280, height: 900, theme: 'dark', controls: true, shots: true }],
    ['desktop light', { width: 1280, height: 900, theme: 'light', controls: true, shots: true }],
    ['phone upright', { width: 390, height: 844, mobile: true, theme: 'dark' }],
    ['phone sideways', { width: 844, height: 390, mobile: true, theme: 'dark' }],
    ['phone upright light', { width: 390, height: 844, mobile: true, theme: 'light' }],
    ['phone sideways light', { width: 844, height: 390, mobile: true, theme: 'light' }],
  ];
  for (const engine of engines) {
    const t0 = Date.now(), before = failures.length;
    let browser;
    try { browser = await pw[engine].launch(); }
    catch (e) { failures.push(engine + ': could not start (' + e.message.split('\n')[0] + ')'); continue; }
    for (const [pname, o] of PROFILES) {
      const copt = { viewport: { width: o.width, height: o.height }, deviceScaleFactor: o.mobile ? 3 : 1, hasTouch: !!o.mobile };
      if (o.mobile && engine !== 'firefox') copt.isMobile = true;            /* Firefox has no mobile-emulation switch */
      const ctx = await browser.newContext(copt);
      for (const [name, rel] of pages) await runPage(ctx, engine, pname, name, rel, o);
      await ctx.close();
    }
    console.log((failures.length === before ? 'ok   ' : 'FAIL ') + engine + ' ' + browser.version() + '  ' + pages.length + ' pages x ' + PROFILES.length +
      ' profiles  (' + ((Date.now() - t0) / 1000).toFixed(0) + ' s)');
    await browser.close();
  }
  timings.sort((a, b) => b[0] - a[0]);
  console.log('\nslowest widget draws (ms per frame):'); timings.slice(0, 8).forEach(t => console.log('  ' + t[0].toFixed(1).padStart(6) + '  ' + t[1]));
  timings.filter(t => t[0] > 30 && /desktop dark/.test(t[1])).forEach(t => warnings.push('slow draw ' + t[0].toFixed(0) + ' ms: ' + t[1]));
  if (warnings.length) { console.log('\nwarnings:'); Array.from(new Set(warnings)).forEach(w => console.log('  ' + w)); }
  if (failures.length) { console.log('\n' + failures.length + ' failure(s):'); failures.forEach(f => console.log('  ' + f)); }
  else console.log('\nall good');
  process.exit(failures.length ? 1 : 0);
})();
