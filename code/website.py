"""Static site generator for the interactive figures.

Produces one self-contained ``index.html`` suitable for GitHub Pages, laid out
like the lab's other screen data pages (github.com/liaulab/2026_PRC2): a
header with a light/dark toggle, a retractable sidebar listing each analysis,
and a main pane that lays the chosen analysis's figures out as cards in a
responsive grid. No build step, no framework, no server.

Design points, all of which follow that page:

* **The figure list is embedded in the page**, not fetched. A ``fetch()`` of a
  sibling file is blocked on a plain ``file://`` page, which is how a static
  site is opened most of the time, so ``index.html`` works by double-clicking
  it. ``figures/manifest.json`` is still written, as the record of what the
  notebook produced.
* **Each figure is a lazily loaded ``<iframe>``**, unloaded again once it
  has been scrolled well away, so an analysis with sixty figures costs
  nothing to open or to scroll through, and plotly.js is cached once across
  all of them.
* **Figures fill their card.** ``interactive.save`` writes every figure
  auto-sized, and the card takes the figure's own aspect ratio, so nothing is
  drawn at a small fixed size in the corner of a large frame.
* **Shared legends.** Where every figure in a block carries the same legend,
  it is drawn once as a color-key bar above the block and the figures are
  loaded with ``#nolegend``, which their own page script reads to drop the
  inline copy. Opened on its own, a figure still shows its legend.

Unlike that page, the sections and their figures are not hand-listed here:
they come from the manifest the notebook writes, so a figure added to the
notebook appears on the site without editing this file. Only the sidebar
order, labels and descriptions live in ``SECTIONS``.
"""

from __future__ import annotations

import html
import json
from datetime import date
from pathlib import Path

# ---------------------------------------------------------------------------
# SECTION DEFINITIONS
# ---------------------------------------------------------------------------
# One sidebar entry per section, in this order.
#
#   slug            the manifest's section key and the figures/ subfolder
#   title           sidebar label and page heading
#   blurb           one line shown above the figures
#   min_width       narrowest a grid column may get, in px (default 460)
#   columns         a fixed number of figures per row, each one column wide,
#                   in place of as many min_width columns as fit; the row
#                   still drops to fewer on a window too narrow for them
#   legend          'common' (default): a block whose figures all carry the
#                   same legend gets it once, as a color-key bar, and the
#                   figures drop their inline copy. 'union': the bar lists
#                   every entry any figure of the block has, for panels that
#                   share one palette but do not each draw every series (a
#                   gene with no hit in some condition). 'inline': every
#                   figure keeps its own legend.

DEFAULT_MIN_WIDTH = 460

SECTIONS = [
    {
        'slug': 'scatterplots-gof',
        'title': 'GOF Scatterplots',
        'blurb': 'Resistance screens: base-editing Z-score against amino-acid '
                 'position, one panel per gene, every inhibitor on the same axes. '
                 'Circles are ABE, diamonds CBE. Open a panel on its own for a '
                 'legend that hides or isolates a condition when clicked.',
        'columns': 3,
        'legend': 'union',
    },
    {
        'slug': 'scatterplots-lof',
        'title': 'LOF Scatterplots',
        'blurb': 'Dropout beside hyperactivation: base-editing Z-score against '
                 'amino-acid position, one panel per gene. Circles are ABE, '
                 'diamonds CBE.',
        'columns': 3,
        'legend': 'union',
    },
    {
        'slug': 'scatterplots-meki',
        'title': 'MEKi Scatterplots',
        'blurb': 'MEK-inhibitor screens: base-editing Z-score against amino-acid '
                 'position, one panel per gene, every condition on the same axes. '
                 'Circles are ABE, diamonds CBE. Open a panel on its own for a '
                 'legend that hides or isolates a condition when clicked.',
        'columns': 3,
        'legend': 'union',
    },
    {
        'slug': 'boxplots',
        'title': 'Boxplots',
        'blurb': 'Z-score distribution of every guide targeting each gene, one panel '
                 'per screen, editor and condition, with the non-targeting and '
                 'essential-splice-site controls on the same axis. The last block '
                 'brackets the two-sided Mann-Whitney U test of controls against '
                 'essential guides, within each editor.',
    },
    {
        'slug': 'hit-counts',
        'title': 'Hit Counts',
        'blurb': 'Guides per gene that hyperactivate the pathway (above) or drop '
                 'out untreated (below), stacked by editor. The LOF library has '
                 'no ERK guides; the second panel adds the hits of the separate '
                 'ERK-focused hyperactivation screen.',
    },
    {
        'slug': 'pocket-pdb',
        'title': 'Pocket Hits (co-crystal)',
        'blurb': 'Resistance hits classified as inside or outside the drug-binding '
                 'pocket, using five inhibitor co-crystal structures.',
        'min_width': 380,
    },
    {
        'slug': 'pocket-alphafold',
        'title': 'Pocket Hits (AlphaFold)',
        'blurb': 'The same analysis extended to every paralog, using AlphaFold '
                 'models with the inhibitor aligned into the pocket.',
        'min_width': 380,
    },
    {
        'slug': 'cbioportal',
        'title': 'cBioPortal Lollipops',
        'blurb': 'Pocket distance, validated screen hits and patient mutation counts '
                 'on one position axis.',
        # Each gene has at most two: its co-crystal and its AlphaFold panel.
        'columns': 2,
    },
    {
        'slug': 'splice-heatmaps',
        'title': 'Splice Heatmaps',
        'blurb': 'Mean Z-score per gene and condition for the essential-splice-site '
                 'guides, i.e. the phenotype of ablating each node. Each panel is '
                 'drawn across the whole pathway and across the RAF paralogs alone.',
    },
    {
        'slug': 'sankey',
        'title': 'Sankey',
        'blurb': 'Where each inhibitor’s validated resistance hits fall in the '
                 'pathway. Grey links are on-target, pink downstream, blue upstream.',
    },
    {
        'slug': 'trajectory',
        'title': 'GMM Trajectory',
        'blurb': 'Guides clustered on their inhibitor-response profiles. Each '
                 'clustered heatmap is blocked by cluster and carries a gene bar '
                 'per guide; the validation screen additionally gets a '
                 'minimum-spanning-tree pseudotime through the mixture components.',
    },
    {
        'slug': 'lof-vs-dms',
        'title': 'Hyperactivation vs DMS',
        'blurb': 'Guides that hyperactivate the pathway, compared against published '
                 'deep mutational scanning data for PTPN11, KRAS and MAPK1.',
    },
]

SECTION_BY_SLUG = {s['slug']: s for s in SECTIONS}

SITE_TITLE = 'MAPK base-editor screens'
SITE_SUBTITLE = "Companion to the manuscript's static figures."

# ---------------------------------------------------------------------------
# MANIFEST -> PAGE DATA
# ---------------------------------------------------------------------------


def _common_legend(entries: list[dict]):
    """The legend every figure of a block shares, or None.

    Figures agree when their legends list the same labels in the same colors.
    A block with any legend-less figure, or with figures on different schemes,
    keeps its inline legends.
    """
    legends = [entry.get('legend') for entry in entries]
    if not legends or not legends[0]:
        return None
    key = [(item['label'], item['color']) for item in legends[0]]
    # A bar of swatches can only tell entries apart by color. Where two share
    # one (editors drawn in one color and told apart by marker shape), the
    # inline legend, which shows the markers, is the one that reads.
    if len({color for _, color in key}) < len(key):
        return None
    for legend in legends[1:]:
        if not legend or [(i['label'], i['color']) for i in legend] != key:
            return None
    return legends[0]


def _union_legend(entries: list[dict]):
    """Every legend entry any figure of a block carries, first seen first.

    For panels drawn from one palette that do not each show every series.
    Returns None if a label turns up in two colors, since the bar could then
    not be right for both figures.
    """
    colors: dict[str, str] = {}
    for entry in entries:
        for item in entry.get('legend') or []:
            if colors.setdefault(item['label'], item['color']) != item['color']:
                return None
    return [{'label': label, 'color': color} for label, color in colors.items()] or None


_LEGEND_MODES = {
    'common': _common_legend,
    'union': _union_legend,
    'inline': lambda entries: None,
}


def _figure(entry: dict, title: str, note: str) -> dict:
    return {'src': entry['path'], 'title': title, 'note': note,
            'w': entry.get('width'), 'h': entry.get('height')}


def _segments(section: dict, entries: list[dict]) -> list[dict]:
    """Blocks of figures for one section, in manifest order.

    The manifest files each figure under a group (a gene, a structure, a
    screen). A group becomes a headed block. Where every group holds a single
    figure the headings would only repeat the card titles, so the section is
    one block and each card is titled by its group instead.
    """
    groups: dict[str, list[dict]] = {}
    for entry in entries:
        groups.setdefault(entry['group'], []).append(entry)

    legend_for = _LEGEND_MODES[section.get('legend', 'common')]

    if len(groups) > 1 and all(len(items) == 1 for items in groups.values()):
        flat = [items[0] for items in groups.values()]
        return [{
            'heading': None,
            'legend': legend_for(flat),
            'figures': [
                _figure(e, e['group'],
                        ' · '.join(t for t in (e['title'], e.get('caption')) if t))
                for e in flat],
        }]

    return [{
        'heading': group if len(groups) > 1 else None,
        'legend': legend_for(items),
        'figures': [_figure(e, e['title'], e.get('caption') or '') for e in items],
    } for group, items in groups.items()]


def site_data(manifest: list[dict], summary_rows: list[dict] | None = None) -> dict:
    """Everything ``index.html`` embeds: sections, their blocks, the overview."""
    by_section: dict[str, list[dict]] = {}
    for entry in manifest:
        by_section.setdefault(entry['section'], []).append(entry)

    # Known sections in sidebar order, then anything the notebook added that
    # SECTIONS does not describe yet, so a new figure family is never dropped.
    ordered = [s for s in SECTIONS if s['slug'] in by_section]
    ordered += [{'slug': slug, 'title': slug, 'blurb': ''}
                for slug in by_section if slug not in SECTION_BY_SLUG]

    sections = []
    for section in ordered:
        entries = by_section[section['slug']]
        sections.append({
            'slug': section['slug'],
            'title': section['title'],
            'blurb': section['blurb'],
            'minWidth': section.get('min_width', DEFAULT_MIN_WIDTH),
            'columns': section.get('columns'),
            'count': len(entries),
            'segments': _segments(section, entries),
        })

    return {
        'sections': sections,
        'screens': [
            {'screen': str(r['screen']), 'editor': str(r['editor']),
             'guides': int(r['guides']), 'genes': int(r['genes']),
             'conditions': int(r['conditions'])}
            for r in (summary_rows or [])],
        'total': len(manifest),
        'built': date.today().isoformat(),
    }


# ---------------------------------------------------------------------------
# PAGE TEMPLATE
# ---------------------------------------------------------------------------
# A plain string with three ``__TOKEN__`` placeholders, rather than an
# f-string, so the CSS and JavaScript braces need no escaping.

PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>__TITLE__</title>
<style>
  :root {
    --bg: #f7f7f8;
    --panel: #ffffff;
    --text: #1a1a1a;
    --muted: #6b6b6b;
    --border: #d9d9d9;
    --accent: #4C72B0;
    --accent-text: #ffffff;
    --nav-hover: #eceef1;
  }
  html[data-theme="dark"] {
    --bg: #16181c;
    --panel: #ffffff;      /* the plot card itself stays light: figure axis
                              text and ticks are drawn black and are only
                              legible on a light background */
    --text: #e8e8e8;
    --muted: #9a9a9a;
    --border: #33363c;
    --accent: #7CCDF4;
    --accent-text: #10131a;
    --nav-hover: #1f2329;
  }
  * { box-sizing: border-box; }
  html, body { height: 100%; }
  body {
    margin: 0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Arial, sans-serif;
    background: var(--bg);
    color: var(--text);
    display: flex;
    flex-direction: column;
    height: 100vh;
    overflow: hidden;
  }
  header {
    display: flex;
    align-items: center;
    justify-content: space-between;
    padding: 12px 20px;
    border-bottom: 1px solid var(--border);
    flex-wrap: wrap;
    gap: 10px;
    flex-shrink: 0;
  }
  header h1 { font-size: 1.05rem; margin: 0; font-weight: 600; }
  header p { margin: 2px 0 0; font-size: 0.8rem; color: var(--muted); }
  #theme-toggle, #nav-toggle {
    border: 1px solid var(--border);
    background: var(--panel);
    color: #1a1a1a;
    border-radius: 6px;
    padding: 6px 12px;
    cursor: pointer;
    font-size: 0.85rem;
  }
  .header-left { display: flex; align-items: center; gap: 14px; }
  /* The figure list retracts out of the way; the button that hid it stays in
     the header, in the same place, to bring it back. */
  #nav-toggle { font-size: 1rem; line-height: 1; padding: 7px 11px; }
  #layout { flex: 1 1 auto; display: flex; min-height: 0; }
  nav#sidebar {
    width: 250px;
    flex-shrink: 0;
    border-right: 1px solid var(--border);
    overflow-y: auto;
    padding: 10px 0;
  }
  /* Retracted: taken out of the layout entirely, so main gets the width back
     and the nav buttons leave the tab order. Deliberately not animated -- a
     width transition can be left stranded part-way by a browser that
     throttles it, and a half-open sidebar is worse than an instant one. */
  html[data-nav="hidden"] nav#sidebar { display: none; }
  .nav-item {
    display: block;
    width: 100%;
    text-align: left;
    background: none;
    border: 0;
    padding: 9px 20px;
    font: inherit;
    font-size: 0.87rem;
    color: var(--text);
    cursor: pointer;
    border-left: 3px solid transparent;
  }
  .nav-item:hover { background: var(--nav-hover); }
  .nav-item.active {
    border-left-color: var(--accent);
    background: var(--nav-hover);
    font-weight: 600;
  }
  .nav-count { color: var(--muted); font-weight: 400; }
  .nav-rule { border: 0; border-top: 1px solid var(--border); margin: 8px 0; }
  main {
    flex: 1 1 auto;
    min-width: 0;
    overflow-y: auto;
    padding: 20px 28px 48px;
  }
  #category-title { font-size: 1.05rem; font-weight: 600; margin: 0 0 6px; }
  #category-desc {
    font-size: 0.85rem;
    color: var(--muted);
    margin: 0 0 18px;
    max-width: 90ch;
  }
  #figures-container { display: flex; flex-direction: column; gap: 26px; }
  .segment-block { display: flex; flex-direction: column; gap: 12px; }
  .segment-heading {
    font-size: 0.92rem;
    font-weight: 600;
    margin: 0;
    padding-bottom: 6px;
    border-bottom: 1px solid var(--border);
  }
  .segment-heading .nav-count { margin-left: 6px; font-size: 0.8rem; }
  .figure-grid { display: grid; gap: 20px; align-items: start; }
  .legend-bar {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 8px 20px;
    padding: 8px 14px;
    background: var(--panel);
    border: 1px solid var(--border);
    border-radius: 8px;
    font-size: 0.78rem;
    color: #1a1a1a;
  }
  .legend-swatch { display: inline-flex; align-items: center; gap: 6px; white-space: nowrap; }
  .legend-dot {
    width: 11px;
    height: 11px;
    border-radius: 3px;
    border: 1px solid rgba(0, 0, 0, 0.25);
    flex-shrink: 0;
  }
  .figure-card {
    background: var(--panel);
    border: 1px solid var(--border);
    border-radius: 10px;
    overflow: hidden;
    display: flex;
    flex-direction: column;
    min-width: 0;
  }
  .figure-title {
    font-size: 0.82rem;
    font-weight: 600;
    padding: 9px 12px;
    border-bottom: 1px solid var(--border);
    color: #1a1a1a;
    background: #fbfbfc;
    flex-shrink: 0;
    display: flex;
    align-items: baseline;
    gap: 10px;
  }
  .figure-title .name { flex: 0 1 auto; }
  .figure-title .note {
    flex: 1 1 auto;
    font-weight: 400;
    font-size: 0.76rem;
    color: #6b6b6b;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
  }
  .figure-title a {
    flex-shrink: 0;
    font-weight: 400;
    font-size: 0.76rem;
    color: #4C72B0;
    text-decoration: none;
  }
  .figure-title a:hover { text-decoration: underline; }
  .figure-frame-wrap { width: 100%; overflow: hidden; flex: 1 1 auto; }
  .figure-frame { width: 100%; height: 100%; border: 0; display: block; }
  #empty-state { color: #8a8a8a; font-size: 0.9rem; padding: 60px 0; }
  /* Overview */
  .overview { max-width: 90ch; font-size: 0.9rem; line-height: 1.55; }
  .overview table {
    border-collapse: collapse;
    margin-top: 14px;
    font-size: 0.85rem;
    background: var(--panel);
    color: #1a1a1a;
    border: 1px solid var(--border);
    border-radius: 8px;
  }
  .overview th, .overview td { padding: 6px 14px; text-align: left; border-bottom: 1px solid #e6e6e6; }
  .overview td.num, .overview th.num { text-align: right; font-variant-numeric: tabular-nums; }
  .overview tr:last-child td { border-bottom: 0; }
  .overview .cards { display: grid; grid-template-columns: repeat(auto-fill, minmax(240px, 1fr)); gap: 12px; margin: 14px 0 6px; padding: 0; list-style: none; }
  .overview .cards button {
    width: 100%; height: 100%; text-align: left; cursor: pointer; font: inherit;
    background: var(--panel); color: #1a1a1a; border: 1px solid var(--border);
    border-radius: 8px; padding: 10px 12px;
  }
  .overview .cards button:hover { border-color: var(--accent); }
  .overview .cards strong { display: block; font-size: 0.88rem; }
  .overview .cards span { font-size: 0.78rem; color: #6b6b6b; }
  footer {
    flex-shrink: 0;
    padding: 6px 20px;
    font-size: 0.72rem;
    color: var(--muted);
    border-top: 1px solid var(--border);
  }
  footer a { color: inherit; }
  /* On a narrow window the grid is one column, and a card asked to span two
     would force a second one off the edge. */
  @media (max-width: 900px) {
    nav#sidebar { width: 200px; }
    main { padding: 16px 14px 40px; }
    .figure-card { grid-column: auto !important; }
  }
</style>
</head>
<body>
<header>
  <div class="header-left">
    <button id="nav-toggle" type="button" aria-controls="sidebar" aria-expanded="true"
            title="Hide the figure list">&#9776;</button>
    <div>
      <h1>__TITLE__</h1>
      <p>__SUBTITLE__</p>
    </div>
  </div>
  <button id="theme-toggle" type="button">Dark mode</button>
</header>

<div id="layout">
  <nav id="sidebar" aria-label="Figure categories"></nav>
  <main id="main-content">
    <h2 id="category-title"></h2>
    <div id="category-desc"></div>
    <div id="figures-container">
      <div id="empty-state">Loading figure list&hellip;</div>
    </div>
  </main>
</div>

<footer>
  Figures generated with <a href="https://github.com/liaulab/be-scan">be_scan</a> and Plotly.
  Print-ready SVGs of every figure are in the repository under <code>Outputs/</code>;
  screen data is in <code>TableS1-ScreenData.xlsx</code>. Built <span id="built"></span>.
</footer>

<script>
// The figure list is embedded rather than fetched, so this page works when it
// is opened as a plain file:// document, where fetch() of a sibling file is
// blocked. Written by code/website.py from figures/manifest.json.
var SITE = __SITE_DATA__;
</script>
<script>
(function () {
  "use strict";

  var OVERVIEW = "overview";
  var DEFAULT_HEIGHT = "480px";   // a figure whose size the manifest lacks
  var MIN_HEIGHT = 280, MAX_HEIGHT = 560;
  var GRID_GAP = 20;              // matches .figure-grid's gap
  var NARROWEST = 300;            // a column in a fixed-count grid, at least

  var root = document.documentElement;
  var toggle = document.getElementById("theme-toggle");
  var navToggle = document.getElementById("nav-toggle");
  var sidebar = document.getElementById("sidebar");
  var titleBox = document.getElementById("category-title");
  var descBox = document.getElementById("category-desc");
  var container = document.getElementById("figures-container");
  var main = document.getElementById("main-content");

  document.getElementById("built").textContent = SITE.built;

  // ---- light / dark -------------------------------------------------------
  function setTheme(mode) {
    root.setAttribute("data-theme", mode);
    toggle.textContent = mode === "dark" ? "Light mode" : "Dark mode";
    try { localStorage.setItem("mapk-theme", mode); } catch (e) {}
  }
  var savedTheme = "light";
  try {
    savedTheme = localStorage.getItem("mapk-theme")
      || (window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light");
  } catch (e) {}
  setTheme(savedTheme);
  toggle.addEventListener("click", function () {
    setTheme(root.getAttribute("data-theme") === "dark" ? "light" : "dark");
  });

  // ---- retractable figure list -------------------------------------------
  // Each figure is a plotly plot sized to its container, and the container
  // changes width when the list goes away, so every iframe is told to
  // re-measure (plotly redraws on its own window's resize event).
  function nudgeFigures() {
    var frames = container.querySelectorAll("iframe");
    Array.prototype.forEach.call(frames, function (frame) {
      try {
        frame.contentWindow.dispatchEvent(new Event("resize"));
      } catch (e) {
        // cross-origin (file://) or not loaded yet -- the iframe's own resize
        // event fires when its box changes, which covers it
      }
    });
  }
  function setNav(state) {
    var hidden = state === "hidden";
    root.setAttribute("data-nav", hidden ? "hidden" : "shown");
    navToggle.setAttribute("aria-expanded", hidden ? "false" : "true");
    navToggle.title = (hidden ? "Show" : "Hide") + " the figure list";
    try { localStorage.setItem("mapk-nav", hidden ? "hidden" : "shown"); } catch (e) {}
    nudgeFigures();
    window.setTimeout(nudgeFigures, 150);
  }
  var savedNav = "shown";
  try { savedNav = localStorage.getItem("mapk-nav") || "shown"; } catch (e) {}
  setNav(savedNav);
  navToggle.addEventListener("click", function () {
    setNav(root.getAttribute("data-nav") === "hidden" ? "shown" : "hidden");
  });

  // ---- building blocks ----------------------------------------------------
  function el(tag, className, text) {
    var node = document.createElement(tag);
    if (className) node.className = className;
    if (text !== undefined && text !== null) node.textContent = text;
    return node;
  }

  function buildLegendBar(legend) {
    var bar = el("div", "legend-bar");
    legend.forEach(function (entry) {
      var item = el("span", "legend-swatch");
      var dot = el("span", "legend-dot");
      dot.style.background = entry.color || "#999";
      item.appendChild(dot);
      item.appendChild(el("span", null, entry.label));
      bar.appendChild(item);
    });
    return bar;
  }

  // Figures load lazily, as their cards approach the viewport, which is what
  // keeps an analysis of sixty figures cheap to open. A figure that has been
  // on screen and is then scrolled well away is unloaded again, and reloaded
  // if the reader comes back, so a long scroll through a large analysis does
  // not leave every plot it passed held in memory. Loading is left to the
  // browser (loading="lazy") so that nothing depends on this observer to show
  // a figure the first time.
  var frameWatcher = null;
  if ("IntersectionObserver" in window) {
    frameWatcher = new IntersectionObserver(function (changes) {
      changes.forEach(function (change) {
        var frame = change.target;
        if (change.isIntersecting) {
          frame.dataset.seen = "1";
          if (!frame.hasAttribute("src")) frame.src = frame.dataset.src;
        } else if (frame.dataset.seen && frame.hasAttribute("src")) {
          frame.removeAttribute("src");
        }
      });
    }, { root: main, rootMargin: "600px 0px" });
  }
  function watchFrame(frame) {
    frame.loading = "lazy";
    frame.src = frame.dataset.src;
    if (frameWatcher) frameWatcher.observe(frame);
  }

  // How many grid columns a figure takes: one for a figure about as wide as a
  // column, two for a wide one (a 22-gene boxplot, a lollipop), the whole row
  // for anything wider still. Keeps a wide figure from being squeezed into a
  // narrow card and its axis labels from colliding.
  function columnSpan(fig, minWidth) {
    if (!fig.w) return 1;
    var span = Math.round(fig.w / (minWidth * 1.25));
    return span >= 3 ? "full" : Math.max(1, span);
  }

  function buildFigureGrid(section, segment) {
    var grid = el("div", "figure-grid");
    if (section.columns) {
      // A set number per row: each column is at least an Nth of the row (less
      // the gaps), so exactly N fit, and never narrower than NARROWEST, so a
      // small window drops to fewer per row instead of crushing the figures.
      var gaps = (section.columns - 1) * GRID_GAP;
      grid.style.gridTemplateColumns =
        "repeat(auto-fill, minmax(max(" + NARROWEST + "px, calc((100% - " + gaps +
        "px) / " + section.columns + ")), 1fr))";
    } else {
      grid.style.gridTemplateColumns =
        "repeat(auto-fill, minmax(min(" + section.minWidth + "px, 100%), 1fr))";
    }

    segment.figures.forEach(function (fig) {
      var card = el("div", "figure-card");
      var span = section.columns ? 1 : columnSpan(fig, section.minWidth);
      if (span === "full") card.style.gridColumn = "1 / -1";
      else if (span > 1) card.style.gridColumn = "span " + span;

      var title = el("div", "figure-title");
      title.appendChild(el("span", "name", fig.title));
      var note = el("span", "note", fig.note || "");
      if (fig.note) note.title = fig.note;
      title.appendChild(note);
      var open = el("a", null, "Open");
      open.href = fig.src;
      open.target = "_blank";
      open.rel = "noopener";
      open.title = "Open this figure on its own, with its legend";
      title.appendChild(open);
      card.appendChild(title);

      var wrap = el("div", "figure-frame-wrap");
      if (fig.w && fig.h) {
        // The card takes the figure's own proportions, so it fills the card
        // exactly at any column width -- within limits: a short, wide figure
        // (a distance histogram) is not squeezed below a readable height in a
        // narrow column, and a narrow, tall one (a two-box boxplot) does not
        // tower over its neighbours. A figure designed taller than the upper
        // limit, such as a clustered heatmap, keeps its designed height.
        wrap.style.aspectRatio = fig.w + " / " + fig.h;
        wrap.style.minHeight = MIN_HEIGHT + "px";
        wrap.style.maxHeight = Math.max(MAX_HEIGHT, fig.h) + "px";
      } else {
        wrap.style.height = DEFAULT_HEIGHT;
      }

      var frame = el("iframe", "figure-frame");
      frame.title = fig.title;
      // #nolegend is read by the figure's own page script (see
      // code/interactive.py), which drops its inline legend: the shared bar
      // above the block is the legend for these.
      frame.dataset.src = fig.src + (segment.legend ? "#nolegend" : "");
      watchFrame(frame);
      wrap.appendChild(frame);
      card.appendChild(wrap);
      grid.appendChild(card);
    });
    return grid;
  }

  function clearFigures() {
    if (frameWatcher) frameWatcher.disconnect();
    container.innerHTML = "";
  }

  function renderSection(section) {
    titleBox.textContent = section.title;
    descBox.textContent = section.blurb || "";
    clearFigures();
    if (!section.segments.length) {
      container.appendChild(el("div", null, "No figures found.")).id = "empty-state";
      return;
    }
    section.segments.forEach(function (segment) {
      var block = el("div", "segment-block");
      if (segment.heading) {
        var heading = el("h3", "segment-heading", segment.heading);
        heading.appendChild(el("span", "nav-count", "(" + segment.figures.length + ")"));
        block.appendChild(heading);
      }
      if (segment.legend) block.appendChild(buildLegendBar(segment.legend));
      block.appendChild(buildFigureGrid(section, segment));
      container.appendChild(block);
    });
  }

  function renderOverview() {
    titleBox.textContent = "Overview";
    descBox.textContent = "";
    clearFigures();
    var box = el("div", "overview");
    box.appendChild(el("p", null,
      "Interactive versions of the manuscript's screen figures: " + SITE.total +
      " figures across " + SITE.sections.length + " analyses. Pick an analysis " +
      "from the list on the left; hover any point for its guide and score, drag " +
      "to zoom, double-click to reset."));

    var cards = el("ul", "cards");
    SITE.sections.forEach(function (section) {
      var item = el("li");
      var button = el("button");
      button.type = "button";
      button.appendChild(el("strong", null, section.title));
      button.appendChild(el("span", null, section.count + (section.count === 1 ? " figure" : " figures")));
      button.addEventListener("click", function () { select(section.slug); });
      item.appendChild(button);
      cards.appendChild(item);
    });
    box.appendChild(cards);

    if (SITE.screens.length) {
      var table = el("table");
      var head = el("tr");
      [["Screen", ""], ["Editor", ""], ["Guides", "num"], ["Genes", "num"], ["Conditions", "num"]]
        .forEach(function (h) { head.appendChild(el("th", h[1], h[0])); });
      table.appendChild(head);
      SITE.screens.forEach(function (row) {
        var tr = el("tr");
        tr.appendChild(el("td", null, row.screen));
        tr.appendChild(el("td", null, row.editor));
        tr.appendChild(el("td", "num", row.guides.toLocaleString()));
        tr.appendChild(el("td", "num", row.genes));
        tr.appendChild(el("td", "num", row.conditions));
        table.appendChild(tr);
      });
      box.appendChild(table);
    }
    container.appendChild(box);
  }

  // ---- navigation ---------------------------------------------------------
  var bySlug = {};
  SITE.sections.forEach(function (section) { bySlug[section.slug] = section; });

  function select(slug, fromHash) {
    if (slug !== OVERVIEW && !bySlug[slug]) slug = OVERVIEW;
    Array.prototype.forEach.call(sidebar.querySelectorAll(".nav-item"), function (btn) {
      btn.classList.toggle("active", btn.dataset.slug === slug);
    });
    if (slug === OVERVIEW) renderOverview(); else renderSection(bySlug[slug]);
    main.scrollTop = 0;
    // The address carries the analysis, so a link to one can be shared and the
    // back button steps between them.
    if (!fromHash) {
      try { history.pushState(null, "", "#" + slug); } catch (e) { location.hash = slug; }
    }
  }

  function navButton(slug, label, count) {
    var btn = el("button", "nav-item", label + " ");
    btn.type = "button";
    btn.dataset.slug = slug;
    if (count !== undefined) btn.appendChild(el("span", "nav-count", "(" + count + ")"));
    btn.addEventListener("click", function () { select(slug); });
    sidebar.appendChild(btn);
  }

  navButton(OVERVIEW, "Overview");
  sidebar.appendChild(el("hr", "nav-rule"));
  SITE.sections.forEach(function (section) {
    navButton(section.slug, section.title, section.count);
  });

  function fromAddress() {
    select(decodeURIComponent(location.hash.replace(/^#/, "")) || OVERVIEW, true);
  }
  window.addEventListener("popstate", fromAddress);
  window.addEventListener("hashchange", fromAddress);
  fromAddress();
})();
</script>
</body>
</html>
"""

# Pages the multi-page layout this replaced used to write; removed on build so
# a site rebuilt in place does not keep dead pages beside the new index.
_LEGACY_PAGES = [
    'scatterplots-gof', 'scatterplots-lof', 'scatterplots-meki', 'pocket-pdb',
    'pocket-alphafold', 'splice-heatmaps', 'boxplots', 'sankey', 'trajectory',
    'lof-vs-dms', 'cbioportal', 'hit-counts', 'replicates',
]


def build_index(manifest: list[dict], summary_rows: list[dict] | None = None) -> str:
    """The whole site as one HTML document."""
    data = json.dumps(site_data(manifest, summary_rows), ensure_ascii=False,
                      separators=(',', ':'))
    # A figure title could in principle contain "</script>"; this keeps the
    # embedded JSON from ending the script block early.
    data = data.replace('</', '<\\/')
    return (PAGE.replace('__TITLE__', html.escape(SITE_TITLE))
                .replace('__SUBTITLE__', html.escape(SITE_SUBTITLE))
                .replace('__SITE_DATA__', data))


def build_site(manifest: list[dict] | str | Path, site_root: Path,
               summary_rows: list[dict] | None = None) -> dict:
    """Write the site. Returns the figure count per section, plus the total."""
    if isinstance(manifest, (str, Path)):
        manifest = json.loads(Path(manifest).read_text())

    site_root = Path(site_root)
    site_root.mkdir(parents=True, exist_ok=True)

    # GitHub Pages runs Jekyll by default, which skips files and directories
    # beginning with an underscore. This turns that off.
    (site_root / '.nojekyll').write_text('')

    for slug in _LEGACY_PAGES:
        (site_root / f'{slug}.html').unlink(missing_ok=True)
    legacy_css = site_root / 'assets' / 'style.css'
    if legacy_css.exists():
        legacy_css.unlink()
        if not any(legacy_css.parent.iterdir()):
            legacy_css.parent.rmdir()

    (site_root / 'index.html').write_text(build_index(manifest, summary_rows),
                                          encoding='utf-8')

    written = {}
    for entry in manifest:
        written[entry['section']] = written.get(entry['section'], 0) + 1
    written['index.html'] = len(manifest)
    return written
