// charts.js: the report's charts on the live page (a plugin, rust/crates/og-live/src/charts.rs).
// When state.json says the run's <sample>_charts.json exists, it is fetched from the run
// folder (same origin, nothing else) and each chart's SVG is shown with its caveat. A click on
// a mark opens a panel with the mark's detail, the chart's caveat, a link to the reads in the
// genome viewer (viewer/#<locus>) and a link to the section of the report. On a person's page each
// chart goes into its card (a [data-chart-slot=<chart id>] person.js draws), else into this plugin's
// panel. A mark the page keeps closed (person.js's PGP.markClosed: on a child's page, every mark until the
// results have answered; a child's report with a result to act on still closed never reaches the page, see
// the report gate in core.js) is left out of the drawing, its title and its detail with it, wherever the
// figure sits; the figure is drawn again with it once the page can show it. No inline script, no style
// attribute, no eval: the SVG is parsed as XML and holds no script.
(function () {
  'use strict';
  if (!window.PGP) { return; }
  var list = null, side = null, shownKey = null, request = null, figs = [];

  function el(tag, attrs, text) {
    var e = document.createElement(tag);
    Object.keys(attrs || {}).forEach(function (k) { e.setAttribute(k, attrs[k]); });
    if (text !== undefined && text !== null) { e.textContent = String(text); }
    return e;
  }

  function panel(box) {
    box.appendChild(el('h2', {}, 'Charts'));
    list = el('div', { 'class': 'charts' });
    list.appendChild(el('p', { 'class': 'muted' }, 'The charts appear when the report step has written them.'));
    side = el('div', { 'class': 'chart-detail', 'aria-live': 'polite' });
    side.hidden = true;
    box.appendChild(side);
    box.appendChild(list);
  }

  function openMark(sp, m, fig) {
    if (fig && fig.parentNode) { fig.parentNode.insertBefore(side, fig.nextSibling); }
    side.textContent = '';
    side.hidden = false;
    side.setAttribute('data-mark', m.id);
    side.appendChild(el('h3', {}, m.label));
    if (m.detail) { side.appendChild(el('p', {}, m.detail)); }
    side.appendChild(el('p', { 'class': 'caveat' }, m.caveat || sp.caveat));
    var links = el('p', {});
    if (m.locus) {
      // The demo (a replay) has no reads: say so here, not on the page the link would open.
      links.appendChild(document.documentElement.getAttribute('data-mode') === 'replay'
        ? el('span', { 'class': 'viewer' }, 'Reads: not in the demo')
        : el('a', { href: 'viewer/#' + m.locus, 'class': 'viewer' }, 'See the reads at ' + m.locus));
      links.appendChild(document.createTextNode(' · '));
    }
    links.appendChild(window.PGPUI.reportLink({ href: 'report.html#' + (m.anchor || ''), 'class': 'report' },
      'Open it in the report', window.PGP.state.report_pending));
    side.appendChild(links);
    var close = el('button', { type: 'button' }, 'Close');
    close.addEventListener('click', function () { side.hidden = true; side.textContent = ''; });
    side.appendChild(close);
  }

  // The ids of the marks of SP the page keeps closed now.
  function closedMarks(sp) {
    var ask = window.PGP.markClosed;
    return ask ? (sp.marks || []).filter(function (m) { return ask(sp.id, m.id); }).map(function (m) { return m.id; }) : [];
  }

  function chart(sp, closed) {
    var fig = el('figure', { 'class': 'chart', 'data-chart': sp.id });
    fig.pgpSpec = sp;
    fig.pgpClosed = closed.join(' ');
    fig.appendChild(el('h3', {}, sp.title));
    fig.appendChild(el('p', { 'class': 'caveat muted' }, sp.caveat));
    var doc = new DOMParser().parseFromString(sp.svg, 'image/svg+xml');
    if (doc.documentElement && doc.documentElement.nodeName === 'svg') {
      fig.appendChild(document.importNode(doc.documentElement, true));
    }
    Array.prototype.forEach.call(fig.querySelectorAll('a[data-mark]'), function (a) {
      if (closed.indexOf(a.getAttribute('data-mark')) >= 0) { a.parentNode.removeChild(a); }
    });
    var byId = {};
    (sp.marks || []).forEach(function (m) { if (closed.indexOf(m.id) < 0) { byId[m.id] = m; } });
    Array.prototype.forEach.call(fig.querySelectorAll('a[data-mark]'), function (a) {
      a.addEventListener('click', function (e) {
        e.preventDefault();
        var m = byId[a.getAttribute('data-mark')];
        if (m) { openMark(sp, m, fig); }
      });
    });
    return fig;
  }

  // Each figure into its card's slot when the page has one, else into the panel; drawn again first when the
  // marks the page keeps closed have changed (a result opened, the family's answer arrived).
  function place() {
    figs = figs.map(function (fig) {
      var closed = closedMarks(fig.pgpSpec);
      if (closed.join(' ') === fig.pgpClosed) { return fig; }
      var again = chart(fig.pgpSpec, closed);
      if (fig.parentNode) { fig.parentNode.replaceChild(again, fig); }
      if (side.getAttribute('data-mark') && closed.indexOf(side.getAttribute('data-mark')) >= 0) { side.hidden = true; side.textContent = ''; }
      return again;
    });
    figs.forEach(function (fig) {
      var slot = document.querySelector('[data-chart-slot="' + fig.getAttribute('data-chart') + '"]');
      var to = slot || list;
      if (fig.parentNode !== to) { to.appendChild(fig); }
    });
  }
  document.addEventListener('pgp:cards', function () { if (list) { place(); } });

  function clear() {
    shownKey = null;
    request = null;
    figs.forEach(function (f) { if (f.parentNode) { f.parentNode.removeChild(f); } });
    figs = [];
    list.textContent = '';
    list.appendChild(el('p', { 'class': 'muted' }, 'The charts appear when the report step has written them.'));
    side.hidden = true;
    side.textContent = '';
    document.documentElement.removeAttribute('data-pgp-charts');
  }

  function draw(data) {
    if (!data || !data.charts) { return; }
    figs.forEach(function (f) { if (f.parentNode) { f.parentNode.removeChild(f); } });
    list.textContent = '';
    figs = data.charts.map(function (sp) { return chart(sp, closedMarks(sp)); });
    place();
    document.documentElement.setAttribute('data-pgp-charts', String(data.charts.length));
  }

  var reportPending, filtered = false;
  function onState(state) {
    if (!list) { return; }
    var nextFiltered = window.PGPUI.filteredResults(state);
    if (nextFiltered !== filtered) { clear(); }
    filtered = nextFiltered;
    if (reportPending !== state.report_pending && side) {
      reportPending = state.report_pending;
      side.hidden = true;
      side.textContent = '';
    }
    var c = state && state.plugins && state.plugins.charts;
    if (c && 'data' in c) {
      if (!c.data) {
        if (request || document.documentElement.hasAttribute('data-pgp-charts')) { clear(); }
        return;
      }
      shownKey = null;
      request = null;
      draw(c.data);
      return;
    }
    if (!c || !c.file) {
      // The file went away (step 24 deletes it before it writes the report again).
      if (request || document.documentElement.hasAttribute('data-pgp-charts')) { clear(); }
      return;
    }
    var key = c.file;
    if (key === shownKey) { return; }
    shownKey = key;
    var mine = request = {};
    fetch(encodeURIComponent(c.file), { credentials: 'same-origin', cache: 'no-store' })
      // A refused or missing file (an expired session, a file mid-rewrite) clears the key, so the next state retries.
      // The same filename can come back after a change to the reporting scope.
      .then(function (r) {
        if (mine !== request) { return null; }
        if (!r.ok) { shownKey = null; return null; }
        return r.json();
      })
      .then(function (data) { if (mine === request) { draw(data); } })
      .catch(function () { if (mine === request) { shownKey = null; } });
  }

  window.PGP.register({ name: 'charts', panel: panel, onState: onState });
}());
