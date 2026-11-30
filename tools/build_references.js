#!/usr/bin/env node
/* Regenerate the static literature page after editing resources/references.json. */
'use strict';
const fs = require('node:fs'), path = require('node:path'), vm = require('node:vm');
const root = path.resolve(__dirname, '..');
const records = JSON.parse(fs.readFileSync(path.join(root, 'resources/references.json'), 'utf8'));
const ctx = { window: {} }; vm.runInNewContext(fs.readFileSync(path.join(root, 'assets/js/course.js'), 'utf8'), ctx);
const chapters = new Map(ctx.window.COURSE.parts.flatMap(p => p.chapters).map(c => [c.id, c]));
const esc = value => String(value == null ? '' : value).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const chapterLink = id => {
  const c = chapters.get(id);
  if (!c) throw new Error('Unknown cited chapter: ' + id);
  return `<a href="../chapters/${esc(c.slug)}/index.html">${esc(c.short || c.title)}</a>`;
};
const groups = new Map(), keys = new Map();
for (const r of records) {
  const identity = r.doi ? r.doi.toLowerCase().replace(/^https?:\/\/doi.org\//, '') : r.url || r.key;
  if (keys.has(r.key) && keys.get(r.key) !== identity) throw new Error('Conflicting reference key: ' + r.key);
  keys.set(r.key, identity);
  if (!groups.has(identity)) groups.set(identity, { ...r, aliases: new Set(), chapters: new Set(), checks: [] });
  const g = groups.get(identity); g.aliases.add(r.key);
  for (const c of r.citedIn || []) g.chapters.add(c);
  for (const check of r.checks || []) {
    if (!['confirmed', 'corrected', 'unverifiable'].includes(check.status)) throw new Error('Invalid check status: ' + check.status);
    if (!g.checks.some(x => JSON.stringify(x) === JSON.stringify(check))) g.checks.push(check);
  }
}
const entries = Array.from(groups.values()).sort((a, b) => a.authors.localeCompare(b.authors) || String(a.year).localeCompare(String(b.year)) || a.title.localeCompare(b.title));
const sections = entries.map(r => {
  const url = r.url || (r.doi ? 'https://doi.org/' + r.doi : '');
  const citation = [r.container, r.volume && (r.volume + (r.issue ? '(' + r.issue + ')' : '')), r.pages].filter(Boolean).map(esc).join(', ');
  const aliases = Array.from(r.aliases).filter(k => k !== r.key).map(k => `<span id="${esc(k)}"></span>`).join('');
  const checks = r.checks.map(c => `<li><strong>${esc(c.status)}</strong> — ${chapterLink(c.chapter)}: ${esc(c.claim)}${c.note ? '<br>' + esc(c.note) : ''}</li>`).join('\n');
  return `<section id="${esc(r.key)}">${aliases}
<h3>${esc(r.authors)} (${esc(r.year)})</h3>
<p>${url ? '<a href="' + esc(url) + '">' + esc(r.title) + '</a>' : esc(r.title)}. <em>${citation}</em>.</p>
${r.chapters.size ? '<p>Used in: ' + Array.from(r.chapters).sort().map(chapterLink).join(' · ') + '.</p>' : ''}
${checks ? '<details><summary>Claim checks and limitations</summary><ul class="sources">' + checks + '</ul></details>' : ''}
</section>`;
}).join('\n');
const html = `<!doctype html>
<html lang="en" data-theme="dark">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Literature references — Cryo-EM &amp; Cryo-ET</title>
<link rel="stylesheet" href="../assets/css/site.css">
<script src="../assets/js/theme.js"></script>
</head>
<body data-page="resources"><main><article class="chapter" id="references">
<div class="chapnum">Reference</div><h1>Literature references</h1>
<p class="standfirst">Sources for the in-depth course, with separate notes on what each source supports. The visual primer also links its sources within each chapter.</p>
<p><a href="index.html">Books and lectures</a> maps the teaching materials to the course.</p>
<h2 id="ref-scope">How to read these checks</h2>
<p>Bibliographic records were checked against publisher, Crossref, PubMed or other authoritative records. That verifies a paper's identity, not every statement attributed to it. Expand each entry for the evidence and its limits.</p>
<ul class="chk-list"><li><strong>Confirmed:</strong> supported by the source described in the note; some checks use an abstract or a book rather than full paper text.</li><li><strong>Corrected:</strong> the course wording, number or attribution was changed to match the checked source.</li><li><strong>Unverifiable:</strong> the available source did not establish the specific claim. Treat it as uncertain, not as a measured result.</li></ul>
<p>Illustrative model parameters and calculated examples are not experimental measurements. Teaching simulations omit effects identified in their captions; a checked citation is not a validation of a simulation.</p>
<h2 id="ref-list">Bibliography</h2>
${sections}
</article></main><script src="../assets/js/course.js"></script><script src="../assets/js/shell.js"></script></body></html>
`;
fs.writeFileSync(path.join(root, 'resources/references.html'), html);
console.log(`Built ${entries.length} references with ${keys.size} citation anchors.`);
