/* =======================================================================
   shell.js - everything a page shares: sidebar, top bar, colour theme,
   per-chapter table of contents, previous/next links, progress ticks,
   maths typesetting and the .quiz component.

   A page only has to provide <main> with its content and, for a chapter,
   <body data-chapter="ID"> where ID is listed in assets/js/course.js.
   Load order: katex, course.js, cx.js, [cxvol.js, cxs.js], shell.js, then the
   page's own script.
   ======================================================================= */
(function () {
"use strict";
const C = window.COURSE;
/* site root, derived from this script's own URL so pages work at any depth,
   from a web server or straight from the file system */
const ROOT = new URL('../../', document.currentScript.src).href;
const here = document.body.getAttribute('data-chapter') || '';
const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

const flat = [];
C.parts.forEach(p => p.chapters.forEach(c => {
  c.part = p; c.url = ROOT + 'chapters/' + c.slug + '/index.html'; flat.push(c);
}));
const idx = flat.findIndex(c => c.id === here), cur = flat[idx] || null;

/* ----------------------------------------------------------- progress --- */
const progress = {
  all() { try { return JSON.parse(localStorage.getItem('cryo-done') || '{}'); } catch (e) { return {}; } },
  has(id) { return !!this.all()[id]; },
  set(id, on) {
    const d = this.all(); if (on) d[id] = 1; else delete d[id];
    try { localStorage.setItem('cryo-done', JSON.stringify(d)); } catch (e) {}
    document.querySelectorAll('[data-ch="' + id + '"]').forEach(a => a.classList.toggle('done', !!on));
  },
};

/* ---------------------------------------------------------------- nav --- */
const done = progress.all();
let h = '<a class="brand" href="' + ROOT + 'index.html"><b>' + esc(C.title) + '</b><span>' + esc(C.tagline) + '</span></a>';
C.parts.forEach((p, i) => {
  const current = p.chapters.some(c => c.id === here);
  h += '<details class="navgroup"' + (current || (!cur && i === 0) ? ' open' : '') + '><summary class="part">' + esc(p.title) + '</summary>';
  p.chapters.forEach(c => {
    h += '<a href="' + c.url + '" data-ch="' + c.id + '"' + (c.id === here ? ' aria-current="page"' : '') + ' class="' + (c.id === here ? 'active ' : '') + (done[c.id] ? 'done' : '') + '">' +
         (c.num ? '<span class="num">' + esc(c.num) + '</span>' : '') + esc(c.short) + '<span class="tick">\u2713</span></a>';
    if (c.id === here) h += '<div class="toc" aria-label="In this chapter"></div>';
  });
  h += '</details>';
});
h += '<div class="navfoot"><a href="' + ROOT + 'resources/index.html"' +
     (document.body.getAttribute('data-page') === 'resources' ? ' class="active"' : '') + '>Books &amp; lectures</a></div>';
const nav = document.createElement('nav'); nav.id = 'nav'; nav.setAttribute('aria-label', 'Course contents'); nav.innerHTML = h;

const bar = document.createElement('div'); bar.id = 'topbar';
bar.innerHTML = '<button id="navbtn" type="button" aria-controls="nav" aria-expanded="false">\u2630 Contents</button>' +
  '<span class="tb-title">' + esc(cur ? cur.short : 'A visual guide to cryo-electron microscopy') + '</span><button id="themebtn" type="button"></button>';
const shade = document.createElement('button'); shade.id = 'navshade'; shade.type = 'button'; shade.setAttribute('aria-label', 'Close contents');
const read = document.createElement('div'); read.id = 'readbar'; read.innerHTML = '<i></i>';
const main = document.querySelector('main');
if (!main.id) main.id = 'main-content';
const skip = document.createElement('a'); skip.className = 'skip-link'; skip.href = '#' + main.id; skip.textContent = 'Skip to content';
document.body.prepend(skip, nav, bar, shade, read);

const navbtn = document.getElementById('navbtn'), narrow = matchMedia('(max-width:1100px)');
function openNav(on) {
  nav.classList.toggle('open', on); shade.classList.toggle('open', on);
  navbtn.setAttribute('aria-expanded', String(on));
  nav.inert = narrow.matches && !on;
}
navbtn.onclick = () => openNav(!nav.classList.contains('open'));
narrow.addEventListener('change', () => openNav(false));
openNav(false);
document.addEventListener('keydown', e => {
  if (e.key === 'Escape' && nav.classList.contains('open')) { openNav(false); navbtn.focus(); }
});
shade.onclick = () => openNav(false);
/* Touch browsers may suppress the compatibility click after a page scroll. */
shade.addEventListener('pointerup', e => { if (e.pointerType === 'touch') openNav(false); });
const act = nav.querySelector('a.active');
if (act) nav.scrollTop = Math.max(0, act.offsetTop - nav.clientHeight / 3);

/* -------------------------------------------------------------- theme --- */
const root = document.documentElement, tbtn = document.getElementById('themebtn');
function setTheme(t) {
  root.setAttribute('data-theme', t);
  tbtn.textContent = t === 'dark' ? 'Light mode' : 'Dark mode';
  try { localStorage.setItem('cryo-theme', t); } catch (e) {}
  if (window.CX) CX.rerenderAll();
}
setTheme(root.getAttribute('data-theme') || 'dark');
tbtn.onclick = () => setTheme(root.getAttribute('data-theme') === 'dark' ? 'light' : 'dark');

/* -------------------------------------------------------------- maths --- */
if (window.renderMathInElement) {
  renderMathInElement(document.body, {
    delimiters: [{ left: '\\[', right: '\\]', display: true }, { left: '\\(', right: '\\)', display: false }],
    throwOnError: false, errorColor: '#ff7b8a', trust: false,
  });
}

/* --------------------------------------------------- chapter furniture --- */
const article = document.querySelector('article.chapter');
if (cur && article) {
  const orientation = document.createElement('div'); orientation.className = 'chapter-context';
  orientation.innerHTML = '<a href="' + ROOT + 'index.html">' + esc(cur.part.title) + '</a><span>' +
    (cur.part.chapters.indexOf(cur) + 1) + ' of ' + cur.part.chapters.length +
    (cur.mins ? ' \u00b7 About ' + cur.mins + ' min' : '') + '</span>';
  article.prepend(orientation);
  /* table of contents from the chapter's own <h2 id> headings */
  const heads = Array.prototype.slice.call(article.querySelectorAll('h2[id]'));
  const toc = nav.querySelector('.toc');
  toc.innerHTML = heads.map(x => '<a href="#' + x.id + '">' + esc(x.textContent) + '</a>').join('');
  toc.addEventListener('click', () => openNav(false));
  const links = Array.prototype.slice.call(toc.querySelectorAll('a'));

  /* reading progress + highlight of the section in view */
  let queued = false;
  function onScroll() {
    queued = false;
    const max = document.documentElement.scrollHeight - innerHeight;
    read.firstChild.style.width = (max > 0 ? Math.min(100, scrollY / max * 100) : 0) + '%';
    let k = -1; heads.forEach((x, i) => { if (x.getBoundingClientRect().top < 140) k = i; });
    const title = bar.querySelector('.tb-title');
    title.textContent = cur.short + (k >= 0 ? ' / ' + heads[k].textContent : '');
    links.forEach((a, i) => a.classList.toggle('here', i === k));
  }
  addEventListener('scroll', () => { if (!queued) { queued = true; requestAnimationFrame(onScroll); } }, { passive: true });
  onScroll();

  /* mark-complete button and previous / next */
  const prev = flat[idx - 1], next = flat[idx + 1];
  const foot = document.createElement('div'); foot.className = 'chapfoot';
  foot.innerHTML = '<button type="button" class="donebtn"></button><div class="chapnav">' +
    (prev ? '<a href="' + prev.url + '"><span class="d">Previous</span>' + esc(prev.title) + '</a>' : '<span></span>') +
    (next ? '<a class="r" href="' + next.url + '"><span class="d">Next</span>' + esc(next.title) + '</a>' : '<span></span>') + '</div>';
  article.appendChild(foot);
  const db = foot.querySelector('.donebtn');
  const paint = () => { const on = progress.has(here); db.classList.toggle('on', on); db.textContent = on ? '\u2713 Completed \u2014 click to undo' : 'Mark this chapter as complete'; };
  db.onclick = () => { progress.set(here, !progress.has(here)); paint(); };
  paint();
}

/* --------------------------------------------------------------- quiz ---
   <div class="quiz" data-answer="2">      (1-based index of the right option)
     <p class="q">Question</p>
     <button>Option</button> <button>Option</button> ...
     <p class="why">Shown once the right option is chosen.</p>
   </div>                                                                     */
document.querySelectorAll('.quiz').forEach(q => {
  const right = parseInt(q.getAttribute('data-answer'), 10) - 1;
  const opts = Array.prototype.slice.call(q.querySelectorAll('button'));
  opts.forEach((b, i) => {
    b.type = 'button';
    b.onclick = () => {
      b.classList.add(i === right ? 'right' : 'wrong');
      if (i === right) q.classList.add('answered');
    };
  });
});

/* external links open in a new tab */
document.querySelectorAll('main a[href^="http"]').forEach(a => { a.target = '_blank'; a.rel = 'noopener'; });

/* wide tables scroll sideways inside their own box instead of widening the page */
document.querySelectorAll('main table').forEach(t => {
  const w = document.createElement('div'); w.className = 'tablewrap';
  t.parentNode.insertBefore(w, t); w.appendChild(t);
});

/* typesetting changes heights: re-anchor a deep link once layout has settled */
if (location.hash.length > 1) {
  const el = document.getElementById(decodeURIComponent(location.hash.slice(1)));
  if (el) requestAnimationFrame(() => el.scrollIntoView());
}

window.SHELL = { root: ROOT, chapters: flat, current: cur, progress: progress };
})();
