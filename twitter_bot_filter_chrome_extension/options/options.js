import * as LS from '../src/labelstore.js';

const VERSION = chrome.runtime.getManifest().version;
const DEFAULTS = { enabled: true, threshold: 0.5, mode: 'highlight', askRandom: true, randomRate: 0.03 };
// Same migration as src/content.js: the old default 'collapse' becomes 'highlight' once.
function normSettings(s) {
  const o = Object.assign({}, DEFAULTS, s || {});
  if (!(o.uiVersion >= 2)) { if (o.mode === 'collapse') o.mode = 'highlight'; o.uiVersion = 2; }
  return o;
}
const PAGE = 50;
const $ = (id) => document.getElementById(id);

let settings = Object.assign({}, DEFAULTS);
let page = 0;

function el(tag, attrs, text) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (k === 'class') e.className = v; else e.setAttribute(k, v);
  }
  if (text !== undefined) e.textContent = text;
  return e;
}

// ---------- settings ----------
async function loadSettings() {
  const s = await chrome.storage.local.get('settings');
  settings = normSettings(s.settings);
  $('enabled').checked = settings.enabled;
  $('threshold').value = settings.threshold;
  $('thresholdOut').textContent = Number(settings.threshold).toFixed(2);
  $('mode').value = settings.mode;
  $('askRandom').checked = settings.askRandom;
  $('randomRate').value = String(settings.randomRate);
  $('modelInfo').textContent = 'E5 cross-encoder · v2 · epoch 2 · 192 tokens · direct p(bot). Replies only.';
}
const saveSettings = () => chrome.storage.local.set({ settings });
for (const id of ['enabled', 'askRandom']) {
  $(id).addEventListener('change', () => { settings[id] = $(id).checked; saveSettings(); });
}
$('threshold').addEventListener('input', () => {
  settings.threshold = Number($('threshold').value);
  $('thresholdOut').textContent = settings.threshold.toFixed(2);
  saveSettings();
});
$('mode').addEventListener('change', () => { settings.mode = $('mode').value; saveSettings(); });
$('randomRate').addEventListener('change', () => { settings.randomRate = Number($('randomRate').value); saveSettings(); });

// ---------- labels ----------
async function renderCounts() {
  const c = await LS.counts();
  $('labelCounts').textContent = `${c.total} labels: ${c.bot} bot · ${c.human} not a bot · ${c.unsure} unsure · ${c.sampled} from random checks`;
  const last = await LS.getMeta('lastExport');
  $('lastExport').textContent = last ? `Last export: ${new Date(last.at).toLocaleString()} (${last.count} labels).` : 'No export yet.';
}

function cellText(td, text) {
  const d = el('div', { class: 'clip', title: text || '' }, text || '');
  td.append(d);
}

async function renderTable() {
  const res = await LS.list({
    label: $('fLabel').value || undefined,
    search: $('fSearch').value,
    sampledOnly: $('fRandom').checked,
    offset: page * PAGE,
    limit: PAGE,
  });
  const tb = $('labels').tBodies[0];
  tb.textContent = '';
  for (const r of res.rows) {
    const tr = tb.insertRow();
    tr.dataset.id = r.tweetId;
    tr.insertCell().append(el('span', { class: 'nowrap', title: r.history.map((e) => `${new Date(e.ts).toLocaleString()} ${e.label} (${e.source})`).join('\n') },
      new Date(r.labeledAt).toLocaleDateString() + (r.history.length > 1 ? ` (${r.history.length}×)` : '')));
    const sel = el('select', { class: 'lab-' + r.label, 'aria-label': 'Label' });
    for (const [v, t] of [['bot', 'Bot'], ['human', 'Not a bot'], ['unsure', 'Unsure']]) {
      const o = el('option', { value: v }, t);
      if (v === r.label) o.selected = true;
      sel.append(o);
    }
    sel.addEventListener('change', async () => {
      await LS.putLabel({ tweetId: r.tweetId, history: [{ label: sel.value, ts: Date.now(), source: 'settings' }] });
      refresh();
    });
    tr.insertCell().append(sel);
    const score = r.context && typeof r.context.score === 'number' ? r.context.score : null;
    tr.insertCell().textContent = score === null ? '–' : Math.round(score * 100) + '%';
    tr.insertCell().textContent = r.source + (r.sampled ? ' ★' : '');
    tr.insertCell().textContent = r.author && r.author.screenName ? '@' + r.author.screenName : '';
    tr.insertCell().textContent = r.kind === 'post' ? 'Post' : 'Reply';
    const t1 = tr.insertCell(); t1.className = 'text'; cellText(t1, r.reply && r.reply.text);
    const t2 = tr.insertCell(); t2.className = 'text'; cellText(t2, r.parent && r.parent.text);
    const act = tr.insertCell(); act.className = 'nowrap';
    const a = el('a', { href: `https://x.com/i/status/${r.tweetId}`, target: '_blank', rel: 'noopener noreferrer' }, 'Open');
    const del = el('button', { type: 'button', title: 'Delete this label' }, 'Delete');
    del.addEventListener('click', async () => {
      if (!confirm('Delete this label? This cannot be undone.')) return;
      await LS.deleteLabel(r.tweetId);
      refresh();
    });
    act.append(a, ' ', del);
  }
  const from = res.rows.length ? page * PAGE + 1 : 0;
  $('pageInfo').textContent = res.total !== null ? `${from}–${page * PAGE + res.rows.length} of ${res.total}` : `${from}–${page * PAGE + res.rows.length}`;
  $('prev').disabled = page === 0;
  $('next').disabled = !res.hasMore;
}

function refresh() { return Promise.all([renderCounts(), renderTable()]); }

let searchTimer = null;
$('fSearch').addEventListener('input', () => { clearTimeout(searchTimer); searchTimer = setTimeout(() => { page = 0; renderTable(); }, 250); });
$('fLabel').addEventListener('change', () => { page = 0; renderTable(); });
$('fRandom').addEventListener('change', () => { page = 0; renderTable(); });
$('prev').addEventListener('click', () => { if (page > 0) { page--; renderTable(); } });
$('next').addEventListener('click', () => { page++; renderTable(); });
$('refresh').addEventListener('click', refresh);
window.addEventListener('focus', refresh);

$('export').addEventListener('click', async () => {
  const text = await LS.exportJSONL(VERSION);
  const count = text.split('\n').filter(Boolean).length - 1;
  const blob = new Blob([text], { type: 'application/x-ndjson' });
  const a = el('a', { href: URL.createObjectURL(blob), download: `xbf-labels-${new Date().toISOString().slice(0, 10)}.jsonl` });
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
  await LS.setMeta('lastExport', { at: Date.now(), count });
  $('ioStatus').textContent = `Exported ${count} labels.`;
  renderCounts();
});

$('import').addEventListener('change', async (e) => {
  const f = e.target.files[0];
  e.target.value = '';
  if (!f) return;
  $('ioStatus').textContent = 'Importing…';
  try {
    const r = await LS.importJSONL(await f.text());
    $('ioStatus').textContent = `Imported ${r.added} labels${r.bad ? `, skipped ${r.bad} bad lines` : ''}. Labels that were already here are merged (full history kept).`;
  } catch (err) {
    $('ioStatus').textContent = 'Import failed: ' + err.message;
  }
  page = 0;
  refresh();
});

chrome.storage.onChanged.addListener((ch, area) => { if (area === 'local' && ch.settings) loadSettings(); });

loadSettings().then(refresh);
