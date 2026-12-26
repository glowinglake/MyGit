import * as LS from '../src/labelstore.js';

const C = window.XBFCal;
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
let customCalibrator = null;
let pendingCalibrator = null;
let retraining = false;
let currentInspectJson = '';
let page = 0;

function el(tag, attrs, text) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (k === 'class') e.className = v; else e.setAttribute(k, v);
  }
  if (text !== undefined) e.textContent = text;
  return e;
}

// ---------- settings & model ----------
function renderModelInfo() {
  if (C && C.isValid(customCalibrator)) {
    const when = customCalibrator.trainedAt ? new Date(customCalibrator.trainedAt).toLocaleString() : 'saved';
    const c = customCalibrator.counts;
    const nTxt = c ? ` on ${c.n} replies (${c.bots} bot / ${c.humans} not a bot)` : '';
    const aucTxt = typeof customCalibrator.cvAuc === 'number' ? ` · 5-fold CV AUC ${customCalibrator.cvAuc.toFixed(3)}` : '';
    $('modelInfo').textContent = `Retrained calibrator on E5 cross-encoder (v2 epoch 2) · trained ${when}${nTxt}${aucTxt}.`;
    $('resetModel').hidden = false;
  } else {
    $('modelInfo').textContent = 'Shipped E5 cross-encoder · v2 · epoch 2 · 192 tokens · direct p(bot). Replies only.';
    $('resetModel').hidden = true;
  }
}

async function loadSettings() {
  const s = await chrome.storage.local.get(['settings', 'customCalibrator']);
  settings = normSettings(s.settings);
  customCalibrator = (C && C.isValid(s.customCalibrator)) ? s.customCalibrator : null;
  $('enabled').checked = settings.enabled;
  $('threshold').value = settings.threshold;
  $('thresholdOut').textContent = Number(settings.threshold).toFixed(2);
  $('mode').value = settings.mode;
  $('askRandom').checked = settings.askRandom;
  $('randomRate').value = String(settings.randomRate);
  renderModelInfo();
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
async function getEligibleReplies() {
  const out = [];
  await LS.forEach((r) => {
    if ((r.label === 'bot' || r.label === 'human') && r.kind !== 'post' &&
        r.reply && r.reply.text && r.parent && r.parent.text) {
      out.push(r);
    }
  });
  return out;
}

async function updateRetrainAvailability() {
  if (!C || retraining) return;
  const eligible = await getEligibleReplies();
  const bots = eligible.filter((r) => r.label === 'bot').length;
  const humans = eligible.length - bots;
  const ready = bots >= C.MIN_PER_CLASS && humans >= C.MIN_PER_CLASS;
  $('retrain').disabled = !ready;
  if (!$('retrainResult').hidden) return;
  if (!ready) {
    $('retrainStatus').textContent = `Need at least ${C.MIN_PER_CLASS} bot and ${C.MIN_PER_CLASS} not-a-bot labeled replies with parent posts to retrain (currently ${bots} bot, ${humans} not a bot).`;
  } else if (!$('retrainStatus').dataset.sticky) {
    $('retrainStatus').textContent = `Ready: ${eligible.length} labeled replies with parent posts (${bots} bot, ${humans} not a bot).`;
  }
}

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

async function openInspect(tweetId) {
  const r = await LS.getRecord(tweetId);
  if (!r) return;
  $('inspectTitle').textContent = `Label · ${r.tweetId}`;
  const ctx = r.context || {};
  const parts = [
    `Label: ${r.label}`,
    `Type: ${r.kind === 'post' ? 'Post' : 'Reply'}`,
    typeof ctx.score === 'number' ? `Score: ${(ctx.score * 100).toFixed(1)}%` : 'Score: –',
  ];
  if (typeof ctx.rawScore === 'number' && ctx.calibrated) {
    parts.push(`Raw CE: ${(ctx.rawScore * 100).toFixed(1)}%`);
  }
  if (r.author && r.author.screenName) parts.push(`Author: @${r.author.screenName}`);
  if (r.source) parts.push(`Source: ${r.source}${r.sampled ? ' (random check)' : ''}`);
  if (r.labeledAt) parts.push(`Updated: ${new Date(r.labeledAt).toLocaleString()}`);
  $('inspectMeta').textContent = parts.join(' · ');

  const body = $('inspectBody');
  body.textContent = '';

  const addBlock = (heading, text) => {
    const box = el('div', { class: 'inspect-block' });
    box.append(el('div', { class: 'inspect-label' }, heading));
    box.append(el('div', { class: 'inspect-text' }, text || '(none)'));
    body.append(box);
  };
  addBlock('Parent post', r.parent && r.parent.text);
  addBlock(r.kind === 'post' ? 'Post' : 'Reply', r.reply && r.reply.text);

  const histBox = el('div', { class: 'inspect-block' });
  histBox.append(el('div', { class: 'inspect-label' }, `History (${(r.history || []).length})`));
  const ul = el('ul', { class: 'inspect-history' });
  for (const h of r.history || []) {
    const sc = typeof h.score === 'number' ? ` · score ${(h.score * 100).toFixed(1)}%` : '';
    ul.append(el('li', {}, `${new Date(h.ts).toLocaleString()} — ${h.label} (${h.source || 'unknown'}${sc})`));
  }
  histBox.append(ul);
  body.append(histBox);

  currentInspectJson = JSON.stringify(r, null, 2);
  $('inspectJson').textContent = currentInspectJson;
  $('inspectCopyStatus').textContent = '';
  $('inspectDialog').showModal();
}

async function renderTable() {
  const res = await LS.list({
    label: $('fLabel').value || undefined,
    kind: $('fKind').value || undefined,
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
    const view = el('button', { type: 'button', title: 'Inspect full label record' }, 'View');
    view.addEventListener('click', () => openInspect(r.tweetId));
    const a = el('a', { href: `https://x.com/i/status/${r.tweetId}`, target: '_blank', rel: 'noopener noreferrer' }, 'Open');
    const del = el('button', { type: 'button', title: 'Delete this label' }, 'Delete');
    del.addEventListener('click', async () => {
      if (!confirm('Delete this label? This cannot be undone.')) return;
      await LS.deleteLabel(r.tweetId);
      refresh();
    });
    act.append(view, ' ', a, ' ', del);
  }
  const from = res.rows.length ? page * PAGE + 1 : 0;
  $('pageInfo').textContent = res.total !== null ? `${from}–${page * PAGE + res.rows.length} of ${res.total}` : `${from}–${page * PAGE + res.rows.length}`;
  $('prev').disabled = page === 0;
  $('next').disabled = !res.hasMore;
}

function refresh() { return Promise.all([renderCounts(), renderTable(), updateRetrainAvailability()]); }

// ---------- retrain ----------
function fmtPct(v) { return v == null ? '–' : (v * 100).toFixed(1) + '%'; }
function fmtNum(v) { return v == null ? '–' : v.toFixed(3); }

function renderEvalTable(ev) {
  const tbl = $('evalTable');
  tbl.textContent = '';
  const hasRnd = ev.randomCounts && ev.randomCounts.bots >= 5 && ev.randomCounts.humans >= 5;
  const thead = tbl.createTHead();
  const hr = thead.insertRow();
  hr.append(el('th', {}, 'Metric'), el('th', {}, 'Current'), el('th', {}, 'Retrained (5-fold CV)'));
  if (hasRnd) hr.append(el('th', {}, 'Random current'), el('th', {}, 'Random retrained'));

  const tb = tbl.createTBody();
  const rows = [
    ['ROC-AUC', 'auc', fmtNum, true],
    [`F1 (at ${settings.threshold.toFixed(2)})`, 'f1', fmtPct, true],
    ['Precision', 'precision', fmtPct, true],
    ['Recall (bots caught)', 'recall', fmtPct, true],
    ['Humans falsely flagged', 'humansHidden', fmtPct, false],
  ];
  const cmpClass = (cur, nxt, higherBetter) => {
    if (cur == null || nxt == null || Math.abs(nxt - cur) < 0.005) return '';
    return (higherBetter ? nxt > cur : nxt < cur) ? 'better' : 'worse';
  };
  for (const [label, key, fmt, hi] of rows) {
    const tr = tb.insertRow();
    tr.append(el('td', {}, label));
    tr.append(el('td', {}, fmt(ev.current[key])));
    tr.append(el('td', { class: cmpClass(ev.current[key], ev.retrained[key], hi) }, fmt(ev.retrained[key])));
    if (hasRnd) {
      tr.append(el('td', {}, fmt(ev.randomCurrent[key])));
      tr.append(el('td', { class: cmpClass(ev.randomCurrent[key], ev.randomRetrained[key], hi) }, fmt(ev.randomRetrained[key])));
    }
  }
}

$('retrain').addEventListener('click', async () => {
  if (!C || retraining) return;
  retraining = true;
  pendingCalibrator = null;
  $('retrain').disabled = true;
  $('retrainResult').hidden = true;
  delete $('retrainStatus').dataset.sticky;
  $('retrainStatus').textContent = 'Loading labeled replies…';
  try {
    const eligible = await getEligibleReplies();
    const ceById = new Map();
    const needCE = [];
    for (const r of eligible) {
      const ctx = r.context || {};
      if (ctx.model === C.CE_MODEL && typeof ctx.rawScore === 'number') {
        ceById.set(r.tweetId, ctx.rawScore);
      } else if (ctx.model === C.CE_MODEL && !ctx.calibrated && ctx.scorer === 'e5-cross-encoder' && typeof ctx.score === 'number') {
        ceById.set(r.tweetId, ctx.score);
      } else {
        needCE.push(r);
      }
    }
    const BATCH = 8;
    for (let i = 0; i < needCE.length; i += BATCH) {
      $('retrainStatus').textContent = `Scoring with E5 cross-encoder: ${i}/${needCE.length}…`;
      const chunk = needCE.slice(i, i + BATCH);
      const res = await chrome.runtime.sendMessage({
        type: 'xbf-cross-score',
        posts: chunk.map((r) => r.parent.text),
        replies: chunk.map((r) => r.reply.text),
      });
      if (!res || res.error || !Array.isArray(res.probs) || res.probs.length !== chunk.length) {
        throw new Error((res && res.error) || 'cross-encoder scoring failed');
      }
      chunk.forEach((r, idx) => ceById.set(r.tweetId, res.probs[idx]));
    }
    $('retrainStatus').textContent = 'Running 5-fold account-grouped cross-validation…';
    const samples = C.buildSamples(eligible, ceById);
    const c = C.counts(samples);
    if (c.bots < C.MIN_PER_CLASS || c.humans < C.MIN_PER_CLASS) {
      throw new Error(`Need at least ${C.MIN_PER_CLASS} bot and ${C.MIN_PER_CLASS} not-a-bot replies with parent posts.`);
    }
    const ev = C.evaluate(samples, customCalibrator, settings.threshold);
    const weights = C.fit(samples);
    pendingCalibrator = {
      model: C.CE_MODEL,
      weights,
      trainedAt: Date.now(),
      counts: c,
      cvAuc: ev.retrained.auc,
      version: VERSION,
    };
    renderEvalTable(ev);
    const topAux = C.AUX_FEATURES
      .map((k) => [k, weights[k]])
      .filter(([, v]) => Math.abs(v) >= 0.05)
      .sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]))
      .slice(0, 4)
      .map(([k, v]) => `${k} ${v >= 0 ? '+' : ''}${v.toFixed(2)}`);
    $('evalNote').textContent =
      `Evaluated on ${c.n} replies (${c.bots} bot, ${c.humans} not a bot). ` +
      `Learned bias=${weights.bias.toFixed(2)}, ce_logit=${weights.ce_logit.toFixed(2)}` +
      (topAux.length ? `, top signals: ${topAux.join(', ')}.` : '.');
    $('retrainResult').hidden = false;
    $('retrainStatus').textContent = 'Review the 5-fold CV results below, then choose whether to apply.';
  } catch (err) {
    $('retrainStatus').dataset.sticky = '1';
    $('retrainStatus').textContent = 'Retrain failed: ' + (err && err.message ? err.message : String(err));
  } finally {
    retraining = false;
    updateRetrainAvailability();
  }
});

$('apply').addEventListener('click', async () => {
  if (!pendingCalibrator) return;
  await chrome.storage.local.set({ customCalibrator: pendingCalibrator });
  customCalibrator = pendingCalibrator;
  pendingCalibrator = null;
  $('retrainResult').hidden = true;
  $('retrainStatus').dataset.sticky = '1';
  $('retrainStatus').textContent = 'Applied retrained model. Open X tabs rescore automatically.';
  renderModelInfo();
});

$('discard').addEventListener('click', () => {
  pendingCalibrator = null;
  $('retrainResult').hidden = true;
  $('retrainStatus').dataset.sticky = '1';
  $('retrainStatus').textContent = 'Discarded retrained model.';
});

$('resetModel').addEventListener('click', async () => {
  await chrome.storage.local.remove('customCalibrator');
  customCalibrator = null;
  pendingCalibrator = null;
  $('retrainResult').hidden = true;
  $('retrainStatus').dataset.sticky = '1';
  $('retrainStatus').textContent = 'Reset to shipped E5 cross-encoder.';
  renderModelInfo();
});

// ---------- inspect dialog ----------
$('inspectClose').addEventListener('click', () => $('inspectDialog').close());
$('inspectDialog').addEventListener('click', (e) => {
  if (e.target === $('inspectDialog')) $('inspectDialog').close();
});
$('inspectCopy').addEventListener('click', async () => {
  if (!currentInspectJson) return;
  try {
    await navigator.clipboard.writeText(currentInspectJson);
    $('inspectCopyStatus').textContent = 'Copied JSON to clipboard.';
  } catch (err) {
    $('inspectCopyStatus').textContent = 'Copy failed: ' + err.message;
  }
});

// ---------- filters, paging, export/import ----------
let searchTimer = null;
$('fSearch').addEventListener('input', () => { clearTimeout(searchTimer); searchTimer = setTimeout(() => { page = 0; renderTable(); }, 250); });
$('fLabel').addEventListener('change', () => { page = 0; renderTable(); });
$('fKind').addEventListener('change', () => { page = 0; renderTable(); });
$('fRandom').addEventListener('change', () => { page = 0; renderTable(); });
$('prev').addEventListener('click', () => { if (page > 0) { page--; renderTable(); } });
$('next').addEventListener('click', () => { page++; renderTable(); });
$('refresh').addEventListener('click', () => { delete $('retrainStatus').dataset.sticky; refresh(); });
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
  delete $('retrainStatus').dataset.sticky;
  refresh();
});

chrome.storage.onChanged.addListener((ch, area) => {
  if (area === 'local' && (ch.settings || ch.customCalibrator)) loadSettings();
});

loadSettings().then(refresh);
