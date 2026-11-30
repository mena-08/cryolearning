#!/usr/bin/env node
/* Site checker. Run it after editing anything:

       node tools/check.js                 every chapter
       node tools/check.js p04-image-formation ch06-ctf

   For each chapter it
     1. checks that the page declares an id listed in assets/js/course.js,
     2. checks that every local link and #anchor in the page resolves,
     3. loads the chapter's widgets.js against a stand-in for the browser and
        draws every widget at several times, on every step, and with each
        control at its minimum, middle and maximum, reporting any exception,
     4. checks that every widget mount point in the page got a widget, and
        that no widget is left without a mount point.
   It needs only Node; nothing is installed. Exit status is 1 if anything failed. */
'use strict';
const fs = require('fs'), path = require('path'), vm = require('vm');
const ROOT = path.resolve(__dirname, '..');
const read = p => fs.readFileSync(path.join(ROOT, p), 'utf8');
let failures = 0;
const fail = (where, msg) => { failures++; console.log('  FAIL ' + where + ': ' + msg); };

/* ------------------------------------------------ manifest ------------- */
const mctx = { window: {} }; vm.createContext(mctx); vm.runInContext(read('assets/js/course.js'), mctx);
const chapters = []; mctx.window.COURSE.parts.forEach(p => p.chapters.forEach(c => chapters.push(c)));
const bySlug = {}; chapters.forEach(c => { bySlug[c.slug] = c; });

/* ------------------------------------------------ fake browser --------- */
function makeCtx2d(canvas) {
  const grad = { addColorStop() {} };
  const own = { canvas: canvas };
  const fns = {
    measureText: s => ({ width: String(s).length * 6.2 }),
    createImageData: (w, h) => ({ width: w, height: h, data: new Uint8ClampedArray(w * h * 4) }),
    getImageData: (x, y, w, h) => ({ width: w, height: h, data: new Uint8ClampedArray(w * h * 4) }),
    createRadialGradient: () => grad, createLinearGradient: () => grad, createPattern: () => ({}),
    getLineDash: () => [], isPointInPath: () => false,
  };
  const noop = () => undefined;
  return new Proxy(own, { get: (t, k) => (k in t ? t[k] : (fns[k] || noop)), set: (t, k, v) => { t[k] = v; return true; } });
}
function makeEl(tag) {
  const el = {
    tagName: (tag || 'div').toUpperCase(), style: { setProperty(name, value) { this[name] = value; } }, children: [], _q: {}, _html: '', textContent: '', value: '', checked: false,
    classList: { add() {}, remove() {}, toggle() {}, contains: () => false },
    appendChild(c) { this.children.push(c); return c; }, addEventListener() {}, removeEventListener() {},
    setAttribute() {}, getAttribute: () => null, setPointerCapture() {}, closest: () => null, focus() {},
    getBoundingClientRect: () => ({ left: 0, top: 0, width: 880, height: 400 }),
    querySelector(s) { return this._q[s] || (this._q[s] = makeEl(s === 'canvas' ? 'canvas' : 'div')); },
    querySelectorAll() { return []; },
    get innerHTML() { return this._html; }, set innerHTML(h) { this._html = h; this._q = {}; },
  };
  if (el.tagName === 'CANVAS') {
    el.width = 300; el.height = 150; let c = null;
    el.getContext = () => c || (c = makeCtx2d(el));
    el.toDataURL = () => '';
  }
  return el;
}
function sandbox(mountIds) {
  const hosts = {}; mountIds.forEach(id => { hosts[id] = makeEl('div'); });
  const errors = [], warns = [];
  const win = {
    console: { log() {}, warn: (...a) => warns.push(a.join(' ')), error: (...a) => errors.push(a.map(x => (x && x.stack) || String(x)).join(' ')) },
    document: {
      documentElement: makeEl('html'), body: makeEl('body'),
      getElementById: id => hosts[id] || null, createElement: makeEl,
      querySelector: () => null, querySelectorAll: () => [], addEventListener() {},
    },
    getComputedStyle: () => ({ getPropertyValue: () => '' }),
    requestAnimationFrame: () => 0, cancelAnimationFrame() {}, addEventListener() {}, removeEventListener() {},
    performance: { now: () => 0 }, atob: s => Buffer.from(s, 'base64').toString('binary'),
    setTimeout: () => 0, clearTimeout() {}, devicePixelRatio: 1, innerWidth: 1280, innerHeight: 800,
    Math, Date, JSON, Object, Array, Number, String, Boolean, Symbol, Error, RegExp, Map, Set, Promise, Infinity, NaN, isNaN, isFinite, parseFloat, parseInt,
    Float32Array, Float64Array, Uint8Array, Uint8ClampedArray, Int32Array, Uint16Array, Int16Array, Uint32Array, Int8Array, ArrayBuffer,
  };
  win.window = win; win.self = win; win.globalThis = win;
  vm.createContext(win);
  return { win, hosts, errors, warns };
}

/* ------------------------------------------------ per chapter ---------- */
function checkChapter(slug) {
  const dir = 'chapters/' + slug, before = failures;
  if (!fs.existsSync(path.join(ROOT, dir, 'index.html'))) { fail(slug, 'no index.html'); return; }
  const html = read(dir + '/index.html');

  /* 1. id */
  const id = (html.match(/<body[^>]*data-chapter="([^"]+)"/) || [])[1];
  if (!id) fail(slug, 'no <body data-chapter>');
  else if (!bySlug[slug]) fail(slug, 'folder is not listed in assets/js/course.js');
  else if (bySlug[slug].id !== id) fail(slug, 'data-chapter="' + id + '" but the manifest says "' + bySlug[slug].id + '"');
  if (id && !new RegExp('<article[^>]*id="' + id + '"').test(html)) fail(slug, 'no <article id="' + id + '">');

  /* 2. links */
  const ids = new Set(); html.replace(/\sid="([^"]+)"/g, (m, a) => { ids.add(a); return m; });
  const idsOf = {};
  html.replace(/(?:href|src)="([^"]+)"/g, (m, url) => {
    if (/^(https?:|mailto:|data:)/.test(url)) return m;
    const [file, hash] = url.split('#');
    if (!file) { if (hash && hash !== 'top' && !ids.has(hash)) fail(slug, 'link to missing anchor #' + hash); return m; }
    const target = path.normalize(path.join(dir, file));
    if (!fs.existsSync(path.join(ROOT, target))) { fail(slug, 'broken link ' + url); return m; }
    if (hash && /\.html$/.test(target)) {
      const set = idsOf[target] || (idsOf[target] = new Set((read(target).match(/\sid="([^"]+)"/g) || []).map(s => s.slice(5, -1))));
      if (!set.has(hash)) fail(slug, 'link to missing anchor ' + url);
    }
    return m;
  });
  if (/<h2(?![^>]*\sid=)/.test(html)) fail(slug, 'an <h2> has no id (the sidebar table of contents needs one)');

  /* 3. widgets */
  const mounts = (html.match(/<div id="w[^"]*"\s*>\s*<\/div>/g) || []).map(s => s.match(/id="([^"]+)"/)[1]);
  const wpath = dir + '/widgets.js';
  if (!fs.existsSync(path.join(ROOT, wpath))) { if (mounts.length) fail(slug, 'widget mount points but no widgets.js'); }
  else {
    const sb = sandbox(mounts), run = f => vm.runInContext(read(f), sb.win, { filename: f });
    try {
      run('assets/js/cx.js');
      if (html.includes('emdb-maps.js')) run('assets/data/emdb-maps.js');
      run('assets/js/cxvol.js'); run('assets/js/cxs.js');
      run(wpath);
    } catch (e) { fail(slug, 'widgets.js threw while loading: ' + (e.stack || e).toString().split('\n').slice(0, 3).join(' | ')); }
    sb.warns.filter(w => /no element/.test(w)).forEach(w => fail(slug, w + ' (widget without a mount point in index.html)'));
    mounts.forEach(mid => {
      const cx = sb.hosts[mid]._cx;
      if (!cx) { fail(slug + ' #' + mid, 'mount point has no widget'); return; }
      const spec = cx.spec, v = cx.v, base = Object.assign({}, v);
      const draw = label => {
        const n = sb.errors.length; cx.render();
        if (sb.errors.length > n) fail(slug + ' #' + mid, label + ': ' + sb.errors[sb.errors.length - 1].split('\n').slice(0, 2).join(' | '));
      };
      const nSteps = spec.steps ? spec.steps.length : 1;
      for (let s = 0; s < nSteps; s++) [0, 0.37, 1.9, 7.3, 31].forEach(t => { v.step = s; v.t = t; v.stepT = t; draw('step ' + s + ', t=' + t); });
      v.step = 0;
      (spec.controls || []).forEach(c => {
        let vals;
        if (c.type === 'check' || c.type === 'play') vals = [true, false];
        else if (c.type === 'select') vals = c.options.map(o => o[0]);
        else if (c.type === 'button') vals = [1, 2];
        else vals = [c.min, (c.min + c.max) / 2, c.max];
        vals.forEach(val => { v[c.id] = val; v.t = 2.2; draw(c.id + '=' + val); v.t = 2.25; draw(c.id + '=' + val); });
        v[c.id] = base[c.id];
      });
      if (spec.onmouse) [[100, 100, 'down'], [300, 180, 'drag'], [500, 120, 'move'], [-1, -1, 'leave']].forEach(m => {
        try { spec.onmouse(m[0], m[1], v, cx.api, m[2]); } catch (e) { fail(slug + ' #' + mid, 'onmouse(' + m[2] + '): ' + e.message); }
        draw('after mouse ' + m[2]);
      });
    });
  }
  console.log((failures === before ? 'ok   ' : 'FAIL ') + slug + '  (' + mounts.length + ' widgets)');
}

/* ------------------------------------------------ run ------------------ */
const want = process.argv.slice(2);
const slugs = want.length ? want : fs.readdirSync(path.join(ROOT, 'chapters')).filter(d => fs.statSync(path.join(ROOT, 'chapters', d)).isDirectory()).sort();
slugs.forEach(checkChapter);
if (!want.length) chapters.forEach(c => { if (!fs.existsSync(path.join(ROOT, 'chapters', c.slug, 'index.html'))) fail('manifest', 'chapter "' + c.slug + '" is listed in course.js but has no folder'); });
console.log(failures ? '\n' + failures + ' problem(s)' : '\nall good');
process.exit(failures ? 1 : 0);
