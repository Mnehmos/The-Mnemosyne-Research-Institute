// Work board + Papers. No build step: pages read JSON/Markdown from this repo at runtime.
(function () {
  'use strict';

  // Tiny DOM helper: el('div', {class: 'x'}, child, 'text', ...). Text is always escaped.
  function el(tag, attrs, ...kids) {
    const n = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (v == null || v === false) continue;
      if (k === 'class') n.className = v; else n.setAttribute(k, v);
    }
    for (const k of kids.flat()) if (k != null) n.append(k instanceof Node ? k : String(k));
    return n;
  }
  const badge = (key, label, help) => el('span', { class: 'badge badge-' + key, title: help || '' }, label);
  const fetchJSON = (u) => fetch(u, { cache: 'no-cache' }).then((r) => { if (!r.ok) throw new Error(u + ' ' + r.status); return r.json(); });
  const fail = (root, msg) => { root.replaceChildren(el('p', { class: 'empty' }, msg)); };
  // Only allow http(s) links and same-site relative links from the data files.
  const safeHref = (h) => (/^(https?:\/\/|[\w.-]+\.html|[\w./-]+$)/i.test(h || '') && !/^\s*javascript:/i.test(h) ? h : '#');
  const external = (h) => /^https?:\/\//.test(h) ? { target: '_blank', rel: 'noopener' } : {};

  // ---------------- Work board ----------------
  async function renderWork(root) {
    let d;
    try { d = await fetchJSON('data/work.json'); } catch (e) { return fail(root, 'Could not load the work list.'); }

    const legend = el('div', { class: 'legend' },
      Object.entries(d.statuses).map(([k, s]) => el('span', { class: 'legend-item' }, badge(k, s.label), s.help)));

    const params = new URLSearchParams(location.search);
    let current = params.get('program') || 'all';
    const filters = el('div', { class: 'filters', role: 'group', 'aria-label': 'Filter by program' });
    const grid = el('div', { class: 'work-grid' });
    const opts = [['all', 'Everything'], ...Object.entries(d.programs)];

    function draw() {
      filters.replaceChildren(...opts.map(([k, label]) => {
        const b = el('button', { class: 'chip', type: 'button', 'aria-pressed': String(k === current) }, label);
        b.addEventListener('click', () => {
          current = k;
          const u = new URL(location.href);
          k === 'all' ? u.searchParams.delete('program') : u.searchParams.set('program', k);
          history.replaceState(null, '', u);
          draw();
        });
        return b;
      }));
      const items = d.items.filter((it) => current === 'all' || it.program === current);
      grid.replaceChildren(...(items.length ? items.map((it) => {
        const st = d.statuses[it.status] || { label: it.status };
        return el('article', { class: 'work-card' },
          el('div', { class: 'work-head' },
            el('span', { class: 'work-program' }, d.programs[it.program] || it.program),
            badge(it.status, st.label, st.help)),
          el('h3', {}, it.title),
          el('p', { class: 'qa' }, el('b', {}, 'Question. '), it.question),
          el('p', { class: 'qa' }, el('b', {}, 'Where it stands. '), it.answer),
          el('div', { class: 'work-links' },
            (it.links || []).map((l) => el('a', { href: safeHref(l.href), ...external(l.href) }, l.label + (external(l.href).target ? ' ↗' : ' →'))),
            it.updated ? el('span', { class: 'work-updated' }, 'Updated ' + it.updated) : null));
      }) : [el('p', { class: 'empty' }, 'Nothing here yet.')]));
    }
    draw();
    root.replaceChildren(legend, filters, grid);
  }

  // ---------------- Papers list ----------------
  async function renderPapers(root) {
    let d;
    try { d = await fetchJSON('papers/index.json'); } catch (e) { return fail(root, 'Could not load the paper list.'); }
    const papers = (d.papers || []).slice().sort((a, b) => String(b.date).localeCompare(String(a.date)));
    if (!papers.length) return fail(root, 'No papers published yet.');
    root.replaceChildren(el('div', { class: 'paper-list' }, papers.map((p) => {
      const read = 'paper.html?id=' + encodeURIComponent(p.id);
      return el('article', { class: 'paper-item' },
        el('div', { class: 'paper-meta' }, badge('draft', p.status || 'Paper'), '  ', [p.program, p.date].filter(Boolean).join(' · ')),
        el('h3', {}, el('a', { href: read }, p.title)),
        el('div', { class: 'paper-meta' }, p.authors || ''),
        el('p', { class: 'paper-abstract' }, p.abstract || ''),
        el('div', { class: 'paper-actions' },
          el('a', { class: 'btn btn-sm btn-primary', href: read }, 'Read'),
          p.pdf ? el('a', { class: 'btn btn-sm btn-outline', href: safeHref('papers/' + p.id + '/' + p.pdf) }, 'PDF') : null,
          p.source ? el('a', { class: 'btn btn-sm btn-outline', href: safeHref(p.source), target: '_blank', rel: 'noopener' }, 'Data & code ↗') : null));
    })));
  }

  // ---------------- Single paper ----------------
  // Math ($…$, $$…$$) is pulled out before Markdown parsing so underscores and backslashes survive.
  function renderMarkdownWithMath(md) {
    const math = [];
    const stash = (tex, display) => { math.push({ tex, display }); return '@@MATH' + (math.length - 1) + '@@'; };
    // Leave fenced and inline code alone.
    const code = [];
    md = md.replace(/```[\s\S]*?```|`[^`\n]*`/g, (m) => { code.push(m); return '@@CODE' + (code.length - 1) + '@@'; });
    md = md.replace(/\$\$([\s\S]+?)\$\$/g, (_, t) => stash(t, true));
    md = md.replace(/(^|[^\\$])\$([^\s$](?:[^$\n]*?[^\s$])?)\$/g, (_, pre, t) => pre + stash(t, false));
    md = md.replace(/@@CODE(\d+)@@/g, (_, i) => code[+i]);
    let html = window.marked.parse(md, { gfm: true });
    html = html.replace(/@@MATH(\d+)@@/g, (_, i) => {
      const m = math[+i];
      try { return window.katex.renderToString(m.tex, { displayMode: m.display, throwOnError: false }); }
      catch (e) { return m.tex; }
    });
    return window.DOMPurify.sanitize(html);
  }

  async function renderPaper(root) {
    const id = new URLSearchParams(location.search).get('id') || '';
    if (!/^[a-z0-9-]+$/.test(id)) return fail(root, 'Paper not found.');
    let d, md;
    try {
      d = await fetchJSON('papers/index.json');
      const r = await fetch('papers/' + id + '/paper.md', { cache: 'no-cache' });
      if (!r.ok) throw new Error(r.status);
      md = await r.text();
    } catch (e) { return fail(root, 'Paper not found.'); }
    const p = (d.papers || []).find((x) => x.id === id) || { title: id };
    document.title = p.title + ' — Mnemosyne Research Institute';
    const body = el('div', { class: 'prose' });
    body.innerHTML = renderMarkdownWithMath(md);
    root.replaceChildren(
      el('header', { class: 'reader-head' },
        el('a', { class: 'reader-back', href: 'papers.html' }, '← All papers'),
        el('h1', {}, p.title),
        el('div', { class: 'paper-meta' }, badge('draft', p.status || 'Paper'), '  ', [p.authors, p.date].filter(Boolean).join(' · ')),
        p.notice ? el('div', { class: 'notice' }, p.notice) : null,
        el('div', { class: 'paper-actions', style: 'margin-top:1rem' },
          p.pdf ? el('a', { class: 'btn btn-sm btn-outline', href: safeHref('papers/' + p.id + '/' + p.pdf) }, 'Download PDF') : null,
          el('button', { class: 'btn btn-sm btn-outline', type: 'button', onclick: 'window.print()' }, 'Print / save as PDF'),
          p.source ? el('a', { class: 'btn btn-sm btn-outline', href: safeHref(p.source), target: '_blank', rel: 'noopener' }, 'Data & code ↗') : null)),
      body);
  }

  const root = document.getElementById('app');
  if (!root) return;
  ({ work: renderWork, papers: renderPapers, paper: renderPaper }[root.dataset.page] || (() => {}))(root);
})();
