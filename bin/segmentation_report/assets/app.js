/* Segmentation model evaluation report. Shell behavior follows bases2fastq QC report v2. */
const PAYLOAD = JSON.parse(document.getElementById('qc-payload').textContent);
const LOGO_SVG = __LOGO_SVG__;
const THEME_ICON_MOON_SVG = __THEME_ICON_MOON_SVG__;
const THEME_ICON_SUN = __THEME_ICON_SUN__;

const PLOT_CONFIG = { displaylogo: false, responsive: true, modeBarButtonsToRemove: ['lasso2d', 'select2d'] };

function el(tag, attrs, children) {
  const node = document.createElement(tag);
  if (attrs) {
    for (const k of Object.keys(attrs)) {
      const v = attrs[k];
      if (v == null || v === false) continue;
      if (k === 'class') node.className = v;
      else if (k === 'style' && typeof v === 'object') Object.assign(node.style, v);
      else if (k === 'html') node.innerHTML = v;
      else if (k.startsWith('on') && typeof v === 'function') node.addEventListener(k.slice(2).toLowerCase(), v);
      else node.setAttribute(k, v);
    }
  }
  const list = children == null ? [] : (Array.isArray(children) ? children : [children]);
  for (const child of list) {
    if (child == null || child === false) continue;
    node.appendChild(typeof child === 'string' ? document.createTextNode(child) : child);
  }
  return node;
}

function themeVar(name, fallback) {
  const value = getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  return value || fallback;
}

function isDarkTheme() {
  return document.documentElement.getAttribute('data-theme') === 'dark';
}

function plotLayout(overrides) {
  const text = themeVar('--qc-text', '#21272A');
  const text2 = themeVar('--qc-text-2', '#505050');
  const grid = themeVar('--qc-line', '#E1E6EF');
  const base = {
    paper_bgcolor: 'rgba(0,0,0,0)',
    plot_bgcolor: 'rgba(0,0,0,0)',
    font: { family: '-apple-system, BlinkMacSystemFont, "Segoe UI", Inter, "Helvetica Neue", Arial, sans-serif', size: 12, color: text2 },
    margin: { t: 16, r: 16, b: 72, l: 56 },
    showlegend: false,
    hoverlabel: {
      bgcolor: themeVar('--qc-hover-bg', '#FFFFFF'),
      bordercolor: themeVar('--qc-hover-border', '#E1E6EF'),
      font: {
        family: '-apple-system, BlinkMacSystemFont, "Segoe UI", Inter, "Helvetica Neue", Arial, sans-serif',
        size: 12,
        color: themeVar('--qc-hover-text', '#000000'),
      },
    },
    xaxis: { gridcolor: grid, zeroline: false, linecolor: grid, color: text2, automargin: true, title: { font: { color: text2 } } },
    yaxis: { gridcolor: grid, zeroline: false, linecolor: grid, color: text2, automargin: true, title: { font: { color: text2 } } },
  };
  return Object.assign(base, overrides || {});
}

let _cardExpandSeq = 0;

function card(title, subtitle, body, options) {
  const opts = options || {};
  const bodyEl = el('div', { class: 'card-body' + (opts.flush ? ' flush' : '') });
  (Array.isArray(body) ? body : [body]).forEach((part) => {
    if (part) bodyEl.appendChild(part);
  });
  let expandRegion = null;
  let expandBtn = null;
  if (opts.expandable && opts.expandable.body) {
    _cardExpandSeq += 1;
    const regionId = 'card-expand-' + _cardExpandSeq;
    const showLabel = opts.expandable.label || 'Show definitions';
    const hideLabel = opts.expandable.collapseLabel || showLabel.replace(/^Show\b/i, 'Hide');
    const expandBody = Array.isArray(opts.expandable.body) ? opts.expandable.body : [opts.expandable.body];
    expandRegion = el('div', { class: 'card-expand-region', id: regionId, hidden: '' }, expandBody.filter(Boolean));
    const labelSpan = el('span', { class: 'card-expand-label' }, showLabel);
    expandBtn = el('button', {
      type: 'button',
      class: 'card-expand-toggle',
      'aria-expanded': 'false',
      'aria-controls': regionId,
      onClick: () => {
        const open = expandBtn.getAttribute('aria-expanded') === 'true';
        expandBtn.setAttribute('aria-expanded', open ? 'false' : 'true');
        labelSpan.textContent = open ? showLabel : hideLabel;
        if (open) expandRegion.setAttribute('hidden', '');
        else {
          expandRegion.removeAttribute('hidden');
          drawCharts(expandRegion);
        }
        const grid = expandRegion.closest('.chart-grid') || expandRegion;
        requestAnimationFrame(() => fitChartPlots(grid));
      },
    }, [
      el('span', { class: 'card-expand-chevron', 'aria-hidden': 'true' }),
      labelSpan,
    ]);
  }
  return el('div', { class: 'card' }, [
    title ? el('div', { class: 'card-head' }, [
      el('div', { class: 'card-head-main' }, [
        el('div', { class: 'title' }, title),
        subtitle ? el('div', { class: 'subtitle' }, subtitle) : null,
      ]),
      expandBtn,
    ]) : null,
    expandRegion,
    bodyEl,
  ]);
}

function infoGrid(rows) {
  const grid = el('div', { class: 'info-grid' });
  rows.filter((row) => row[1] != null && String(row[1]).trim() !== '').forEach((row) => {
    grid.appendChild(el('div', { class: 'k' }, row[0]));
    grid.appendChild(el('div', { class: 'v' }, String(row[1])));
  });
  return grid;
}

function sideLabel(side) {
  const text = String(side || '').trim();
  const match = text.match(/^side\s*([A-Za-z])$/i);
  return match ? 'Side ' + match[1].toUpperCase() : text;
}

function instrumentLabel(info) {
  const name = String((info && info.instrument_name) || '').trim();
  const side = sideLabel(info && info.side);
  if (name && side) return name + ': ' + side;
  return name || side;
}

function kitLabel(kitType) {
  const labels = {
    KitTypeDirectInSampleSequencing: 'Cytos Cell Screening',
    KitTypeTissue: 'Panos Cell Profiling',
  };
  return labels[kitType] || kitType || '';
}

function fmtDate(value) {
  if (!value) return '';
  const trimmed = String(value).replace(/(\.\d{3})\d+/, '$1');
  const date = new Date(trimmed);
  return isNaN(date.getTime()) ? String(value) : date.toLocaleString();
}

function rankingSortValue(cell) {
  const raw = cell && cell.text != null
    ? String(cell.text)
    : String((cell && cell.html) || '').replace(/<[^>]+>/g, ' ');
  const cleaned = raw.replace(/,/g, '').replace(/%/g, '').replace(/#/g, '').trim();
  if (cleaned !== '' && !isNaN(Number(cleaned))) return Number(cleaned);
  return raw.replace(/\s+/g, ' ').trim().toLowerCase();
}

function fillRankingCell(td, cell) {
  if (!cell) return;
  if (cell.html) td.innerHTML = cell.html;
  else td.textContent = cell.text == null ? '' : String(cell.text);
  if (cell.rank != null) {
    td.appendChild(el('span', { class: cell.rank === 1 ? 'rk top' : 'rk' }, ' (#' + cell.rank + ')'));
  }
}

function bindRankingTable(wrap, searchInput, statEl, headers, rows, defaultSort) {
  let state = { sort: defaultSort, dir: 'asc', filter: '' };
  function render() {
    let view = rows.slice();
    if (state.filter) {
      const query = state.filter.toLowerCase();
      view = view.filter((row) => (row.cells || []).some((cell) => (
        String(rankingSortValue(cell)).toLowerCase().includes(query)
      )));
    }
    view.sort((a, b) => {
      const va = rankingSortValue((a.cells || [])[state.sort]);
      const vb = rankingSortValue((b.cells || [])[state.sort]);
      const cmp = (typeof va === 'number' && typeof vb === 'number') ? (va - vb) : String(va).localeCompare(String(vb));
      return state.dir === 'asc' ? cmp : -cmp;
    });
    statEl.textContent = view.length + ' / ' + rows.length + ' rows';
    wrap.replaceChildren();
    const table = el('table', { class: 'qc' });
    const head = el('tr');
    headers.forEach((header, index) => {
      const th = el('th', { class: index === 0 ? null : 'num', role: 'button' }, header);
      if (state.sort === index) th.setAttribute('data-sort-active', state.dir);
      th.addEventListener('click', () => {
        if (state.sort === index) state.dir = state.dir === 'asc' ? 'desc' : 'asc';
        else { state.sort = index; state.dir = 'asc'; }
        render();
      });
      head.appendChild(th);
    });
    table.appendChild(el('thead', null, head));
    const body = el('tbody');
    view.forEach((row) => {
      body.appendChild(el('tr', { class: row.best ? 'best' : null }, (row.cells || []).map((cell, index) => {
        const td = el('td', { class: index === 0 ? null : 'num' });
        fillRankingCell(td, cell);
        return td;
      })));
    });
    table.appendChild(body);
    wrap.appendChild(table);
  }
  searchInput.addEventListener('input', () => {
    state.filter = searchInput.value || '';
    render();
  });
  render();
}

function rankingTable(spec, title, options) {
  if (!spec || !(spec.rows || []).length) {
    return el('p', { class: 'empty' }, 'No ranking for this group.');
  }
  const headers = spec.headers || [];
  const rankIndex = headers.findIndex((header) => /overall rank/i.test(header));
  const search = el('input', { type: 'search', placeholder: 'Filter models\u2026', 'aria-label': 'Filter models' });
  const stat = el('span', { class: 'pill' }, '');
  const tableWrap = el('div', { class: 'table-scroll' });
  const notes = ((options && options.definitions) || []).filter(Boolean);
  const cardOpts = { flush: true };
  if (notes.length) {
    cardOpts.expandable = { body: notes.map((text) => el('p', { class: 'note' }, text)) };
  }
  const cardEl = card(title || 'Model ranking', null, null, cardOpts);
  cardEl.querySelector('.card-body').append(
    el('div', { class: 'toolbar' }, [search, stat]),
    tableWrap,
  );
  bindRankingTable(tableWrap, search, stat, headers, spec.rows, rankIndex >= 0 ? rankIndex : 0);
  return cardEl;
}

function buildHeader() {
  const info = PAYLOAD.info || {};
  const metaParts = [
    el('span', {
      class: (info.type === 'Tissue' || info.type === 'Spatial Profiling') ? 'badge spatial' : 'badge cyto',
    }, (info.type === 'Tissue' || info.type === 'Spatial Profiling')
      ? 'Spatial Profiling'
      : (info.type === 'Cell' || !info.type ? 'Cell Screening' : info.type)),
    info.instrument_name
      ? el('span', { class: 'run-instrument' }, info.instrument_name + (info.instrument_type ? ' (' + info.instrument_type + ')' : ''))
      : null,
    info.side ? el('span', null, info.side) : null,
    info.date ? el('span', null, fmtDate(info.date)) : null,
  ].filter(Boolean);
  const sub = [];
  metaParts.forEach((node, index) => {
    if (index) sub.push(el('span', { class: 'sep', 'aria-hidden': 'true' }, '\u2022'));
    sub.push(node);
  });
  const themeBtn = el('button', {
    class: 'theme-toggle',
    type: 'button',
    onClick: () => {
      const next = isDarkTheme() ? '' : 'dark';
      if (next) document.documentElement.setAttribute('data-theme', next);
      else document.documentElement.removeAttribute('data-theme');
      try { localStorage.setItem('seg-theme-v1', next); } catch (e) {}
      syncThemeToggle(themeBtn);
      restylePlots();
    },
  });
  syncThemeToggle(themeBtn);
  return el('header', { class: 'app-header' }, [
    el('div', { class: 'header-row' }, [
      el('div', { class: 'logo' }, [
        el('span', { class: 'logo-mark', html: LOGO_SVG, title: 'Element Biosciences' }),
        'Segmentation Model Evaluation',
      ]),
      el('div', { class: 'run-meta' }, [
        el('div', { class: 'run-name' }, info.name || 'Run'),
        el('div', { class: 'run-sub' }, sub),
      ]),
      el('div', { class: 'header-spacer' }),
      themeBtn,
    ]),
  ]);
}

function syncThemeToggle(btn) {
  const dark = isDarkTheme();
  btn.setAttribute('aria-label', dark ? 'Switch to light mode' : 'Switch to dark mode');
  btn.title = dark ? 'Switch to light mode' : 'Switch to dark mode';
  btn.replaceChildren(dark
    ? el('img', { class: 'theme-toggle__icon', src: THEME_ICON_SUN, alt: '', width: 20, height: 20, draggable: false })
    : el('span', { class: 'theme-toggle__icon theme-toggle__icon--svg', html: THEME_ICON_MOON_SVG }));
}

let activeTab = 'overview';

// Tissue runs are described with sections / tissue types / "Tissue Layout"; cell runs with wells / cell types.
function isTissueRun() {
  const info = PAYLOAD.info || {};
  return PAYLOAD.unit === 'section' || info.type === 'Tissue' || info.type === 'Spatial Profiling';
}

// "Section 1" / "Well A1": the label used by the side tabs and page headings (the manifest name has its own column).
function sectionBase(group) {
  if (!group) return '';
  if (PAYLOAD.unit === 'section' && group.section != null) return 'Section ' + group.section;
  const well = group.well || group.title || '';
  if (!well) return '';
  return (isTissueRun() ? 'Section ' : 'Well ') + well;
}

function navTabs() {
  const tabs = [{ id: 'overview', label: 'Overview' }];
  const groups = PAYLOAD.groups || [];
  if (groups.length) groups.forEach((group) => tabs.push({ id: group.id, label: sectionBase(group) }));
  else tabs.push({ id: 'details', label: PAYLOAD.unit === 'section' ? 'Section details' : 'Well details' });
  return tabs;
}

function buildNav() {
  const nav = el('nav', { class: 'sidebar-nav', 'aria-label': 'Report sections' });
  navTabs().forEach((tab) => {
    nav.appendChild(el('button', {
      type: 'button',
      'aria-selected': tab.id === activeTab ? 'true' : 'false',
      'data-tab': tab.id,
      onClick: () => activateTab(tab.id),
    }, tab.label));
  });
  return nav;
}

function activateTab(id, anchor) {
  activeTab = id;
  document.querySelectorAll('.sidebar-nav button').forEach((button) => {
    button.setAttribute('aria-selected', button.getAttribute('data-tab') === id ? 'true' : 'false');
  });
  document.querySelectorAll('main .section').forEach((section) => {
    section.setAttribute('data-active', section.getAttribute('data-tab') === id ? 'true' : 'false');
  });
  const page = document.querySelector('main .section[data-tab="' + id + '"]');
  if (page) drawCharts(page);
  requestAnimationFrame(() => requestAnimationFrame(() => fitChartPlots(page || document)));
  if (anchor) {
    const node = document.getElementById(anchor);
    if (node) node.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }
}

function openGroup(groupId) {
  activateTab(groupId);
}

function sectionOverview() {
  const info = PAYLOAD.info || {};
  const root = el('section', { class: 'section', 'data-tab': 'overview', 'data-active': 'true' });
  const unit = PAYLOAD.unit === 'section' ? 'section' : 'well';
  const agreement = PAYLOAD.unit === 'section'
    ? String(PAYLOAD.agreement || '').replace('The suggested model differs between sections, so these sections need different models.', '').trim()
    : (PAYLOAD.agreement || '');
  root.append(
    el('h2', null, 'Run Overview'),
    el('p', { class: 'lead' },
      'Suggested models are recommended using a data-driven approach. Every Cellpose model is evaluated on multiple metrics '
      + '(such as cell count, mean cell area, cells with a nucleus, nuclei outside cells and image-based measures), and the model '
      + 'with the best combined rank is suggested. The top model may therefore not match the ' + (isTissueRun() ? 'tissue' : 'cell')
      + ' type assigned in the run manifest: the assigned type describes the sample, while the suggestion reflects which model '
      + 'segments this run’s images best.'),
    el('p', { class: 'lead' },
      'Review the suggested segmentation model for each ' + unit + '. For ' + unit
      + ' specific details, select a row to dive into details.'
      + (PAYLOAD.crop_note ? ' ' + PAYLOAD.crop_note + '.' : '')
      + (agreement ? ' ' + agreement : '')),
    el('p', { class: 'lead' },
      'This analysis produces three outputs: this report, a zip with the per-tile outputs (' + (info.name || 'run') + '_per_tile_outputs.zip), '
      + 'and a suggested model manifest (SuggestedModelManifest.csv), a revised copy of the run manifest that can be fed into cells2stats.'),
  );
  const summary = card('Run Summary', null, infoGrid([
    ['Run', info.name],
    ['Instrument', instrumentLabel(info)],
    ['Description', info.description || '—'],
    ['Date', info.date ? fmtDate(info.date) : ''],
    ['Kit', kitLabel(info.kit_type)],
    ['Run Folder', info.run_folder],
  ]));
  const flow = flowcellCard();
  const map = tissueMapCard();
  const pair = map || flow;
  if (pair) {
    root.append(el('div', { class: 'overview-pair-slot' }, [
      el('div', { class: 'cards overview-pair' }, [pair, summary]),
    ]));
  } else root.append(el('div', { class: 'cards cards-1' }, [summary]));
  root.append(el('div', { class: 'cards cards-1' }, [
    card('Recommended model', 'Select a row to open that ' + (PAYLOAD.unit === 'section' ? 'section' : 'well') + '.', overviewTable()),
  ]));
  return root;
}

function overviewTable() {
  const groups = PAYLOAD.groups || [];
  if (!groups.length) return el('div', { class: 'empty' }, 'No per-group results found.');
  const unit = PAYLOAD.unit === 'section' ? 'Section' : 'Well Location';
  const tilesHeader = PAYLOAD.unit === 'section' ? 'Tiles' : 'No. Evaluated Tiles';
  const tissue = isTissueRun();
  const showTranscripts = groups.some((group) => group.has_transcripts);
  const headers = [unit, tissue ? 'Section Label' : 'Well Label', tissue ? 'Tissue Type in Manifest' : 'Cell Type in Manifest', tilesHeader, 'Suggested model', 'Cells / tile', 'Mean area (µm²)', 'Cells with nucleus', 'Nuclei outside cells']
    .concat(showTranscripts ? ['On-target transcripts in cell'] : []);
  const table = el('table', { class: 'qc overview-table' });
  table.appendChild(el('thead', null, el('tr', null, headers.map((header, index) => el('th', { class: index < 5 ? null : 'num' }, header)))));
  const body = el('tbody');
  groups.forEach((group) => {
    const suggested = el('td', { html: group.suggested_html + (group.tied ? ' (tied)' : '') });
    const row = el('tr', { onClick: () => openGroup(group.id) }, [
      el('td', null, tissue ? String(group.section != null ? group.section : (group.well || group.title || '')) : (group.well || group.title || '')),
      el('td', null, String(group.manifest_name || '').trim() || '—'),
      el('td', null, group.cell_type || 'not specified'),
      el('td', { class: 'num' }, String(group.n_tiles)),
      suggested,
      el('td', { class: 'num' }, group.cells || ''),
      el('td', { class: 'num' }, group.area || ''),
      el('td', { class: 'num' }, group.nucleus || ''),
      el('td', { class: 'num' }, group.nuclei_outside || ''),
      showTranscripts ? el('td', { class: 'num' }, group.transcripts || '') : null,
    ].filter(Boolean));
    body.appendChild(row);
  });
  table.appendChild(body);
  return el('div', { class: 'table-scroll' }, table);
}

// One color per model row, chosen by the report script and shared by every plot and the layout card.
function modelColor(model) {
  return (PAYLOAD.model_colors || {})[model] || null;
}

const MODEL_PALETTE = [
  '#2C72E2', '#0A7537', '#D539A4', '#EF6B51', '#47CDE6',
  '#1E4F9E', '#60B42A', '#81CBFF', '#8E24AA', '#FB8C00',
  '#00897B', '#5E35B1',
];
const UNEVALUATED_FILL = '#E4E6EB';
const FLOW_SWAP_SVG = '<svg width="13" height="13" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M4 8h14M14 4l4 4-4 4M20 16H6M10 12l-4 4 4 4"></path></svg>';
const FLOW_CHECK_SVG = '<svg width="12" height="12" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="3.2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M5 12.5l4.5 4.5L19 7.5"></path></svg>';

function parseWellCoord(well) {
  const match = String(well || '').match(/^([A-Za-z]+)(\d+)$/);
  if (!match) return null;
  return { row: match[1].toUpperCase(), col: parseInt(match[2], 10) };
}

function flowcellAction(well) {
  if (!well.model) return 'none';
  if (well.changed) return 'change';
  if (well.was || well.cell_type) return 'keep';
  return 'run';
}

function flowcellGrid(flow) {
  const wells = flow.wells || [];
  const layout = String(flow.layout || '');
  const placed = wells.map((well) => ({ well, coord: parseWellCoord(well.well) }));
  if (layout === 'TwelveWellStandard') {
    placed.sort((a, b) => {
      const ac = a.coord || { col: 0, row: a.well.well };
      const bc = b.coord || { col: 0, row: b.well.well };
      return ac.col - bc.col || String(ac.row).localeCompare(String(bc.row));
    });
    return { columns: 6, wells: placed.map((item) => item.well) };
  }
  const known = placed.filter((item) => item.coord);
  const rows = [...new Set(known.map((item) => item.coord.row))].sort();
  const cols = [...new Set(known.map((item) => item.coord.col))].sort((a, b) => a - b);
  if (!rows.length || !cols.length) return { columns: Math.min(wells.length, 6) || 1, wells };
  const byId = {};
  known.forEach((item) => { byId[item.coord.row + item.coord.col] = item.well; });
  const ordered = [];
  rows.forEach((row) => cols.forEach((col) => { if (byId[row + col]) ordered.push(byId[row + col]); }));
  return { columns: cols.length, wells: ordered };
}

function wellLayoutLabel(layout) {
  const text = String(layout || '');
  if (/forty[\s-]?eight|\b48\b/i.test(text)) return '48-well';
  if (/twelve|\b12\b/i.test(text)) return '12-well';
  if (/^one|one[\s-]?well|\b1\b/i.test(text)) return '1-well';
  return '';
}

function flowcellCard() {
  const flow = PAYLOAD.flowcell;
  if (!flow || !(flow.wells || []).length) return null;
  const layoutLabel = wellLayoutLabel(flow.layout);
  const layoutName = isTissueRun() ? 'Tissue Layout' : 'Flow cell layout';
  const cardEl = card(layoutName, null, flowcellBody(flow));
  const title = cardEl.querySelector('.card-head .title');
  if (title && layoutLabel) {
    title.replaceChildren(
      el('span', { class: 'flow-title-name' }, layoutName),
      el('span', { class: 'flow-title-layout' }, ' ' + layoutLabel),
    );
  }
  return cardEl;
}

function flowcellBody(flow) {
  const grid = flowcellGrid(flow);
  const models = [];
  grid.wells.forEach((well) => {
    if (well.model && !models.includes(well.model)) models.push(well.model);
  });
  const wellColor = {};
  grid.wells.forEach((well) => { if (well.model && well.color) wellColor[well.model] = well.color; });
  const colorOf = (model) => wellColor[model] || modelColor(model) || MODEL_PALETTE[models.indexOf(model) % MODEL_PALETTE.length];
  const tiles = el('div', { class: 'flow-grid', style: { gridTemplateColumns: 'repeat(' + grid.columns + ', minmax(0, 1fr))' } });
  grid.wells.forEach((well) => {
    const action = flowcellAction(well);
    const evaluated = action !== 'none';
    const fill = evaluated ? colorOf(well.model) : UNEVALUATED_FILL;
    const was = well.was || well.cell_type || 'manifest type';
    const label = [
      well.well,
      action === 'change' ? 'new recommendation, was ' + was : null,
      action === 'keep' ? 'keep manifest type' : null,
      action === 'none' ? 'not evaluated' : null,
      well.model ? 'run ' + well.model : null,
    ].filter(Boolean).join(', ');
    const tile = el(well.group_id ? 'button' : 'div', {
      type: well.group_id ? 'button' : null,
      class: 'flow-tile is-' + action,
      title: label,
      'aria-label': label,
      style: {
        background: fill,
        color: evaluated ? '#FFFFFF' : '#3B4150',
        border: evaluated ? '1px solid rgba(0,0,0,0.28)' : '1px solid #B9BFC9',
      },
      onClick: well.group_id ? () => openGroup(well.group_id) : null,
    });
    if (action === 'change' || action === 'keep') {
      tile.appendChild(el('span', {
        class: 'flow-strip is-' + action,
        title: action === 'change' ? 'Was ' + was : 'Keep',
      }, [
        el('span', { class: 'flow-strip-icon', html: action === 'change' ? FLOW_SWAP_SVG : FLOW_CHECK_SVG }),
        el('span', { class: 'flow-strip-text' }, action === 'change' ? 'Was ' + was : 'Keep'),
      ]));
    }
    tile.appendChild(el('span', { class: 'flow-body' }, [
      el('span', { class: 'flow-id' }, well.well),
      evaluated ? el('span', { class: 'flow-model' }, well.model) : null,
    ]));
    tiles.appendChild(tile);
  });
  const layoutEl = el('div', { class: 'flow-layout' }, [
    flowToolbar(grid.wells),
    tiles,
    flowcellLegend(models, grid.wells, colorOf),
  ]);
  const toggle = layoutEl.querySelector('.flow-toggle-input');
  if (toggle) {
    toggle.addEventListener('change', () => {
      layoutEl.classList.toggle('is-highlight', toggle.checked);
    });
  }
  return layoutEl;
}

function flowCount(n, one, many) {
  return n + ' ' + (n === 1 ? one : many);
}

function flowToolbar(wells) {
  const actions = wells.map(flowcellAction);
  const nChange = actions.filter((action) => action === 'change').length;
  return el('div', { class: 'flow-toolbar' }, [
    nChange ? el('div', { class: 'flow-pills' }, [
      el('span', { class: 'flow-pill is-change' }, flowCount(nChange, 'new recommendation', 'new recommendations')),
    ]) : null,
    el('label', { class: 'flow-toggle' }, [
      el('input', { type: 'checkbox', class: 'flow-toggle-input', 'aria-label': 'Highlight changes only' }),
      el('span', { class: 'flow-switch', 'aria-hidden': 'true' }),
      el('span', { class: 'flow-toggle-label' }, 'Highlight changes only'),
    ]),
  ]);
}

function flowcellLegend(models, wells, colorOf) {
  const legend = el('div', { class: 'flow-legend' }, [
    el('div', { class: 'flow-legend-group' }, [
      el('div', { class: 'flow-legend-k' }, 'Model'),
      el('div', { class: 'flow-legend-items' }, [
        ...models.map((model) => el('span', { class: 'flow-key' }, [
          el('span', { class: 'flow-swatch', style: { background: colorOf(model) } }),
          model,
        ])),
        nNoneIn(wells) ? el('span', { class: 'flow-key' }, [
          el('span', { class: 'flow-swatch is-none' }),
          'Not evaluated',
        ]) : null,
      ]),
    ]),
  ]);
  return legend;
}

function nNoneIn(wells) {
  return wells.some((well) => flowcellAction(well) === 'none');
}

function tissueMapCard() {
  const wells = (PAYLOAD.tissue_map && PAYLOAD.tissue_map.wells) || [];
  if (!wells.length) return null;
  const body = el('div');
  wells.forEach((well) => body.appendChild(wellView(well)));
  return card('Tissue Layout', null, body);
}

function wellView(well) {
  const frame = el('div', { class: 'well-frame is-sections' });
  if (well.thumbnail) frame.appendChild(el('img', { src: well.thumbnail, alt: 'Stitched thumbnail', class: 'well-frame-base' }));
  const overlay = well.border ? el('img', { src: well.border, alt: 'Tissue section outlines', class: 'well-frame-border' }) : null;
  if (overlay) frame.appendChild(overlay);
  (well.markers || []).forEach((marker) => {
    const node = el('button', {
      type: 'button',
      class: 'section-marker',
      title: marker.label || ('Section ' + marker.section),
      onClick: () => marker.group_id && openGroup(marker.group_id),
    }, String(marker.section));
    node.style.left = marker.x + '%';
    node.style.top = marker.y + '%';
    node.style.background = marker.color || '#1B2E65';
    node.style.color = '#fff';
    frame.appendChild(node);
  });
  const head = [];
  if (well.thumbnail && well.border) {
    const box = el('input', { type: 'checkbox' });
    box.checked = true;
    box.addEventListener('change', () => frame.classList.toggle('is-sections', box.checked));
    head.push(el('label', { class: 'group-toggle' }, [box, 'Show sections']));
  }
  head.push(el('span', { class: 'well-view-note' }, 'Stitched image. Numbers sit on each tissue section.'));
  const legend = el('div', { class: 'section-legend' }, (well.legend || []).map((item) => (
    el('span', { class: 'section-legend-item' }, [
      el('span', { class: 'section-swatch', style: { background: item.color || '#9AA0A6' } }),
      item.label,
    ])
  )));
  return el('div', { class: 'well-view' }, [
    el('div', { class: 'well-view-head' }, head),
    frame,
    legend,
  ]);
}

function detailPages() {
  const groups = PAYLOAD.groups || [];
  if (!groups.length) {
    const root = el('section', { class: 'section', 'data-tab': 'details' });
    root.append(el('div', { class: 'empty' }, 'No per-group results found.'));
    return [root];
  }
  return groups.map((group) => {
    const root = el('section', { class: 'section', 'data-tab': group.id });
    root.appendChild(groupBlock(group));
    return root;
  });
}

function groupBlock(group) {
  const root = el('article', { class: 'group-block', id: group.id });
  root.append(
    el('h2', null, sectionBase(group) || group.heading),
    el('p', { class: 'celltype' }, (isTissueRun() ? 'Tissue type' : 'Cell type') + ' (from the run manifest): ' + (group.cell_type || 'not specified')),
  );
  root.append(rankingTable(group.ranking, 'Model ranking', { definitions: group.notes || [] }));
  if (group.image) root.append(imageMetricsCard(group.image));
  if (group.region_html) root.append(regionCard(group.region_html));
  appendChartGrids(root, group.charts || [], group.region_id || null);
  return root;
}

function imageDefinitions(image) {
  const body = el('div');
  body.append(el('div', { class: 'title', style: { marginBottom: '8px' } }, 'Image-based metrics (cell runs)'));
  (image.notes || []).forEach((text) => body.append(el('p', { class: 'note' }, text)));
  body.append(rankingTable(image.ranking, 'Image-based metrics'));
  appendChartGrids(body, image.charts || [], null);
  return body;
}

function imageMetricsCard(image) {
  const options = { expandable: { body: imageDefinitions(image), label: 'Show definitions' } };
  return el('div', { class: 'cards cards-1' }, [card('Image-based metrics', null, null, options)]);
}

function regionCard(html) {
  const host = el('div', { class: 'region-host' });
  let title = 'Top models in a representative region';
  if (html) {
    host.innerHTML = html;
    const heading = host.querySelector('h3, h5');
    if (heading) {
      title = heading.textContent;
      heading.remove();
    }
  }
  return el('div', { class: 'cards cards-1' }, [card(title, null, html ? host : null)]);
}

function recommendedModels(charts) {
  const scatter = (charts || []).find((chart) => chart.kind === 'scatter');
  if (!scatter) return [];
  return (scatter.points || []).filter((point) => point.top).map((point) => point.model);
}

function appendChartGrids(parent, charts, regionId) {
  const recommended = recommendedModels(charts);
  const metrics = (charts || []).filter((chart) => chart.kind !== 'hist');
  const distributions = (charts || []).filter((chart) => chart.kind === 'hist');
  if (metrics.length) parent.append(chartGrid(metrics, regionId, recommended));
  if (!distributions.length) return;
  const note = distributions.map((chart) => chart.note).find(Boolean);
  if (note) parent.append(el('p', { class: 'note' }, note));
  parent.append(chartGrid(distributions.map((chart) => Object.assign({}, chart, { note: null })), null, recommended));
}

function chartGrid(charts, regionId, recommended) {
  const stack = el('div', { class: 'cards chart-grid chart-stack' });
  stack._charts = charts;
  stack._regionId = regionId;
  stack._recommended = recommended || [];
  return stack;
}

function renderChart(host, chart, regionId, recommended) {
  if (chart.kind === 'scatter') renderScatter(host, chart, regionId);
  else if (chart.kind === 'bar') renderBar(host, chart, recommended);
  else if (chart.kind === 'hist') renderHist(host, chart, recommended);
}

function chartCard(title, note, body, options) {
  if (note && options && options.definitions) {
    return card(title, null, body, {
      expandable: { body: el('p', { class: 'note' }, note) },
    });
  }
  return card(title, null, [note ? el('p', { class: 'note' }, note) : null, body]);
}

function renderScatter(host, chart, regionId) {
  const plot = el('div', { class: 'plot' });
  host.appendChild(chartCard(chart.title, chart.note, plot, { definitions: true }));
  const points = chart.points || [];
  // One color for every model; only the best-ranked model is the gold star (square = 2ch).
  Plotly.newPlot(plot, [{
    type: 'scatter',
    mode: 'markers',
    x: points.map((point) => point.x),
    y: points.map((point) => point.y),
    marker: {
      size: points.map((point) => point.top ? 20 : 11),
      symbol: points.map((point) => point.top ? 'star' : (point.ch2 ? 'square' : 'circle')),
      color: points.map((point) => point.top ? BRAND.gold : BRAND.blue),
      line: { color: points.map((point) => point.top ? '#8A6A00' : '#ffffff'), width: 1 },
    },
    customdata: points.map((point) => [point.model, point.rank, point.cells, point.area, point.why]),
    hovertemplate: '%{customdata[0]}<br>group rank #%{customdata[1]}<br>%{x:.0f} cells / tile<br>%{y:.1f} µm²<extra></extra>',
  }], plotLayout({
    xaxis: Object.assign(plotLayout().xaxis, { title: { text: 'Cell count (mean across tiles)' } }),
    yaxis: Object.assign(plotLayout().yaxis, { title: { text: 'Mean cell area (µm²)' } }),
  }), PLOT_CONFIG);
  if (regionId) {
    plot.on('plotly_hover', (event) => {
      const point = (event.points || [])[0];
      if (!point) return;
      showRegionCard(event.event, regionId, point.customdata);
    });
    plot.on('plotly_unhover', hideRegionCard);
  }
}

const BRAND = {
  blue: '#1E66DC',
  coral: '#EF6B51',
  gold: '#F3BA25',
};

function boldRecommendedTicks(plot) {
  const wanted = new Set(plot._recommendedModels || []);
  plot.querySelectorAll('.xtick text').forEach((node) => {
    const label = (node.textContent || '').trim();
    node.setAttribute('font-weight', wanted.has(label) ? '700' : '400');
  });
}

function renderBar(host, chart, recommended) {
  const plot = el('div', { class: 'plot' });
  host.appendChild(chartCard(chart.title, chart.note, plot));
  const traces = [{
    type: 'bar',
    x: chart.models,
    y: chart.means,
    marker: {
      color: (chart.models || []).map((model, index) => modelColor(model) || (chart.colors || [])[index] || '#C1C7CD'),
      line: { color: 'rgba(0,0,0,0.3)', width: 1 },
    },
    error_y: chart.sds ? { type: 'data', array: chart.sds, visible: true, color: themeVar('--text', '#21272A'), thickness: 1.2 } : undefined,
    hovertemplate: '%{x}<br>mean %{y:.2f}<extra></extra>',
    name: 'Mean',
  }];
  if ((chart.tiles || []).length) {
    traces.push({
      type: 'scatter',
      mode: 'markers',
      x: chart.tiles.map((dot) => dot.model),
      y: chart.tiles.map((dot) => dot.value),
      marker: { color: themeVar('--text', '#21272A'), size: 7, line: { color: '#fff', width: 0.6 } },
      hovertemplate: '%{x}<br>tile %{y:.2f}<extra></extra>',
      name: 'Tile',
    });
  }
  const yaxis = Object.assign(plotLayout().yaxis, { title: { text: chart.ylabel || '' }, rangemode: 'tozero' });
  if (/cells without nucleus/i.test(chart.title || '')) yaxis.range = [0, 100];
  const emphasize = /^Mean Cell Area/i.test(chart.title || '') ? (recommended || []) : [];
  if (emphasize.length) plot._recommendedModels = emphasize;
  Plotly.newPlot(plot, traces, plotLayout({
    yaxis: yaxis,
    xaxis: Object.assign(plotLayout().xaxis, { tickangle: -35 }),
  }), PLOT_CONFIG).then(() => {
    if (!emphasize.length) return;
    boldRecommendedTicks(plot);
    plot.on('plotly_afterplot', () => boldRecommendedTicks(plot));
  });
}

function renderHist(host, chart, recommended) {
  const picked = new Set(recommended || []);
  (chart.models || []).forEach((model, index) => {
    const plot = el('div', { class: 'plot' });
    const ink = themeVar('--text', '#21272A');
    const title = chart.title + ' — ' + model;
    const heading = picked.has(model)
      ? [title, el('span', { class: 'rec-badge' }, 'Recommended')]
      : title;
    host.appendChild(chartCard(heading, null, plot));
    Plotly.newPlot(plot, [{
      type: 'bar',
      x: chart.centers,
      y: (chart.densities || [])[index] || [],
      marker: { color: modelColor(model) || (chart.colors || [])[index] || '#C1C7CD', line: { color: 'rgba(0,0,0,0.3)', width: 1 } },
      hovertemplate: '%{x:.1f} µm²<br>density %{y:.4f}<extra>' + model + '</extra>',
    }], plotLayout({
      margin: { t: 8, r: 8, b: 36, l: 44 },
      shapes: [
        { type: 'line', x0: chart.means[index], x1: chart.means[index], y0: 0, y1: 1, yref: 'paper', line: { color: ink, width: 1.5, dash: 'dash' } },
        { type: 'line', x0: chart.medians[index], x1: chart.medians[index], y0: 0, y1: 1, yref: 'paper', line: { color: ink, width: 1.5 } },
      ],
      xaxis: Object.assign(plotLayout().xaxis, { title: { text: 'µm²' }, range: [chart.x_min, chart.x_max] }),
      yaxis: Object.assign(plotLayout().yaxis, { title: { text: 'Density' }, rangemode: 'tozero' }),
    }), PLOT_CONFIG);
  });
}

function fitChartPlots(root) {
  const scope = root && root.querySelectorAll ? root : document;
  const entries = [...scope.querySelectorAll('.chart-grid .card')].map((card) => {
    const body = card.querySelector('.card-body');
    const plot = body && body.querySelector('.plot');
    return body && plot ? { card, body, plot } : null;
  }).filter(Boolean);
  // Drop the height locked in while definitions were open, so the row can shrink.
  entries.forEach(({ plot }) => { plot.style.height = ''; });
  entries.forEach(({ body, plot }) => {
    const style = getComputedStyle(body);
    const pad = (parseFloat(style.paddingTop) || 0) + (parseFloat(style.paddingBottom) || 0);
    const extra = [...body.children].reduce((sum, node) => sum + (node === plot ? 0 : node.offsetHeight), 0);
    const height = Math.max(240, Math.round(body.clientHeight - pad - extra));
    plot.style.height = height + 'px';
    if (plot._fullLayout) {
      try { Plotly.relayout(plot, { height: height, autosize: true }); } catch (e) {}
    }
  });
}

function drawCharts(root) {
  if (!root) return;
  root.querySelectorAll('.chart-stack').forEach((stack) => {
    if (stack.dataset.drawn === '1') return;
    if (stack.closest('[hidden]')) return;
    stack.dataset.drawn = '1';
    (stack._charts || []).forEach((chart) => renderChart(stack, chart, stack._regionId, stack._recommended));
  });
}

function restylePlots() {
  const text2 = themeVar('--qc-text-2', '#505050');
  const grid = themeVar('--qc-line', '#E1E6EF');
  const hoverBg = themeVar('--qc-hover-bg', '#FFFFFF');
  const hoverBorder = themeVar('--qc-hover-border', '#E1E6EF');
  const hoverText = themeVar('--qc-hover-text', '#000000');
  document.querySelectorAll('.plot').forEach((plot) => {
    if (!plot._fullLayout) return;
    try {
      Plotly.relayout(plot, {
        'font.color': text2,
        'hoverlabel.bgcolor': hoverBg,
        'hoverlabel.bordercolor': hoverBorder,
        'hoverlabel.font.color': hoverText,
        'xaxis.color': text2,
        'xaxis.gridcolor': grid,
        'xaxis.linecolor': grid,
        'yaxis.color': text2,
        'yaxis.gridcolor': grid,
        'yaxis.linecolor': grid,
      });
    } catch (e) {}
  });
}

const hoverCard = el('div', { class: 'hp-card' });
hoverCard.style.display = 'none';

function showRegionCard(event, regionId, custom) {
  const box = document.getElementById(regionId);
  if (!box || !custom) return;
  const model = custom[0];
  const panel = Array.prototype.find.call(box.querySelectorAll('figure.rv-panel'), (figure) => figure.dataset.model === model);
  if (!panel) return;
  hoverCard.replaceChildren();
  // Always the outlines: the hover card shows this model's segmentation outlines, whichever view (mask, difference)
  // the region toggle of the well is set to.
  const wrap = el('div', { 'data-active': 'outline' });
  const legend = box.querySelector('.rv-legend');
  if (legend) wrap.appendChild(legend.cloneNode(true));
  wrap.appendChild(panel.cloneNode(true));
  wrap.appendChild(el('p', { class: 'note' }, 'Group rank #' + custom[1] + ' | ' + custom[2] + ' cells per tile | mean area ' + custom[3] + ' µm²'));
  if (custom[4]) wrap.appendChild(el('p', null, custom[4]));
  hoverCard.appendChild(wrap);
  hoverCard.style.display = 'block';
  placeHoverCard(event);
}

function placeHoverCard(event) {
  if (!event) return;
  const x = Math.max(8, Math.min(event.clientX + 18, window.innerWidth - hoverCard.offsetWidth - 8));
  const y = Math.max(8, Math.min(event.clientY + 18, window.innerHeight - hoverCard.offsetHeight - 8));
  hoverCard.style.left = x + 'px';
  hoverCard.style.top = y + 'px';
}

function hideRegionCard() {
  hoverCard.style.display = 'none';
}

function bindRegionToggles() {
  document.addEventListener('change', (event) => {
    const input = event.target;
    if (!input || input.type !== 'radio') return;
    const box = input.closest('.rv');
    if (box && input.checked) box.dataset.active = input.value;
  });
  document.addEventListener('toggle', (event) => {
    const details = event.target;
    if (!details || details.tagName !== 'DETAILS' || !details.open) return;
    details.querySelectorAll('.plot').forEach((plot) => {
      try { Plotly.Plots.resize(plot); } catch (e) {}
    });
  }, true);
}

function boot() {
  try {
    const saved = localStorage.getItem('seg-theme-v1');
    if (saved === 'dark') document.documentElement.setAttribute('data-theme', 'dark');
  } catch (e) {}
  const app = document.getElementById('app');
  const main = el('main', null, [sectionOverview()].concat(detailPages()));
  const column = el('div', { class: 'app-main-column' }, main);
  app.replaceChildren(el('div', { class: 'app-root' }, [
    buildHeader(),
    el('div', { class: 'app-layout' }, [buildNav(), column]),
  ]));
  app.removeAttribute('data-loading');
  document.body.appendChild(hoverCard);
  bindRegionToggles();
  window.addEventListener('resize', () => {
    const page = document.querySelector('main .section[data-active="true"]');
    fitChartPlots(page || document);
  });
  activateTab('overview');
}

boot();
