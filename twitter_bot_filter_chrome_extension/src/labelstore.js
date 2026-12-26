// Label store: IndexedDB in the extension origin. No cap; never deleted by the
// extension. One record per tweet with the full label history (append-only).
// Used by the service worker (writes from content scripts) and the options page.

export const DB_NAME = 'xbf';
export const DB_VERSION = 1;
export const SCHEMA = 1;
export const LABEL_VALUES = ['bot', 'human', 'unsure'];

let dbp = null;
let dbName = DB_NAME;

export function _useDatabase(name) { dbName = name; dbp = null; } // tests

export function openDB() {
  if (dbp) return dbp;
  dbp = new Promise((resolve, reject) => {
    const r = indexedDB.open(dbName, DB_VERSION);
    r.onupgradeneeded = () => {
      const db = r.result;
      if (!db.objectStoreNames.contains('labels')) {
        const s = db.createObjectStore('labels', { keyPath: 'tweetId' });
        s.createIndex('labeledAt', 'labeledAt');
        s.createIndex('label_time', ['label', 'labeledAt']);
        s.createIndex('authorId', 'authorId');
        s.createIndex('sampled', 'sampled');
      }
      if (!db.objectStoreNames.contains('meta')) db.createObjectStore('meta', { keyPath: 'key' });
    };
    r.onsuccess = () => resolve(r.result);
    r.onerror = () => reject(r.error);
  });
  return dbp;
}

function txDone(tx) {
  return new Promise((resolve, reject) => {
    tx.oncomplete = () => resolve();
    tx.onerror = () => reject(tx.error);
    tx.onabort = () => reject(tx.error || new Error('transaction aborted'));
  });
}

function req(r) {
  return new Promise((resolve, reject) => { r.onsuccess = () => resolve(r.result); r.onerror = () => reject(r.error); });
}

function validate(rec) {
  if (!rec || typeof rec.tweetId !== 'string' || !/^\d+$/.test(rec.tweetId)) throw new Error('bad tweetId');
  if (!Array.isArray(rec.history) || !rec.history.length) throw new Error('no history');
  for (const e of rec.history) {
    if (!LABEL_VALUES.includes(e.label)) throw new Error('bad label ' + e.label);
    if (typeof e.ts !== 'number') throw new Error('bad ts');
  }
}

function defined(o) {
  const out = {};
  for (const k in o) if (o[k] !== undefined && o[k] !== null) out[k] = o[k];
  return out;
}

// Merge an incoming record into the stored one. History is a union sorted by
// time; the last event decides the label. Snapshot data (reply, parent,
// author, context) comes from the newest record that has it.
export function mergeRecord(old, inc) {
  const seen = new Set();
  const history = [];
  for (const e of [...((old && old.history) || []), ...(inc.history || [])].sort((a, b) => a.ts - b.ts)) {
    const k = e.ts + '|' + e.label + '|' + (e.source || '');
    if (seen.has(k)) continue;
    seen.add(k);
    history.push(e);
  }
  const incNewer = !old || history[history.length - 1].ts <= Math.max(...(inc.history || []).map((e) => e.ts), 0);
  const base = incNewer ? Object.assign({}, old || {}, defined(inc)) : Object.assign({}, defined(inc), old);
  const last = history[history.length - 1];
  return Object.assign(base, {
    schema: SCHEMA,
    history,
    label: last.label,
    labeledAt: last.ts,
    source: last.source || '',
    firstLabeledAt: history[0].ts,
    sampled: Math.max((old && old.sampled) || 0, inc.sampled || 0, history.some((e) => e.source === 'random') ? 1 : 0),
    authorId: (base.author && (base.author.id || base.author.screenName)) || base.authorId || '',
  });
}

export async function putMany(records) {
  records.forEach(validate);
  const db = await openDB();
  const tx = db.transaction('labels', 'readwrite');
  const st = tx.objectStore('labels');
  for (const rec of records) {
    const g = st.get(rec.tweetId);
    g.onsuccess = () => st.put(mergeRecord(g.result, rec));
  }
  await txDone(tx);
  return records.length;
}

export function putLabel(record) { return putMany([record]); }

export async function getRecord(id) {
  const db = await openDB();
  return req(db.transaction('labels').objectStore('labels').get(id));
}

export async function getLabels(ids) {
  const db = await openDB();
  const st = db.transaction('labels').objectStore('labels');
  const out = {};
  await Promise.all(ids.map((id) => req(st.get(id)).then((r) => { if (r) out[id] = r.label; })));
  return out;
}

export async function deleteLabel(id) {
  const db = await openDB();
  const tx = db.transaction('labels', 'readwrite');
  tx.objectStore('labels').delete(id);
  await txDone(tx);
}

export async function counts() {
  const db = await openDB();
  const st = db.transaction('labels').objectStore('labels');
  const byLabel = st.index('label_time');
  const c = { total: await req(st.count()), sampled: await req(st.index('sampled').count(1)) };
  for (const l of LABEL_VALUES) c[l] = await req(byLabel.count(IDBKeyRange.bound([l, -Infinity], [l, Infinity])));
  return c;
}

/**
 * Newest first. opts: { label, search, sampledOnly, offset, limit }
 * Returns { rows, hasMore, total } (total only when there is no text search).
 */
export async function list(opts) {
  opts = opts || {};
  const offset = opts.offset || 0, limit = opts.limit || 50;
  const search = (opts.search || '').trim().toLowerCase();
  const db = await openDB();
  const st = db.transaction('labels').objectStore('labels');
  let src, range = null, total = null;
  if (opts.label) {
    src = st.index('label_time');
    range = IDBKeyRange.bound([opts.label, -Infinity], [opts.label, Infinity]);
  } else src = st.index('labeledAt');
  const filtering = !!search || !!opts.sampledOnly || !!opts.kind;
  if (!filtering) total = await req(src.count(range || undefined));
  const rows = [];
  let skipped = 0, hasMore = false;
  await new Promise((resolve, reject) => {
    const cur = src.openCursor(range, 'prev');
    let advanced = false;
    cur.onerror = () => reject(cur.error);
    cur.onsuccess = () => {
      const c = cur.result;
      if (!c) return resolve();
      if (!filtering && !advanced && offset) { advanced = true; c.advance(offset); return; }
      const r = c.value;
      const kind = r.kind === 'post' ? 'post' : 'reply';
      const ok = (!opts.sampledOnly || r.sampled === 1) && (!opts.kind || kind === opts.kind) && (!search ||
        [(r.reply && r.reply.text), (r.parent && r.parent.text), (r.author && r.author.screenName), r.tweetId]
          .some((s) => s && String(s).toLowerCase().includes(search)));
      if (ok) {
        if (filtering && skipped < offset) skipped++;
        else if (rows.length < limit) rows.push(r);
        else { hasMore = true; return resolve(); }
      }
      c.continue();
    };
  });
  if (total !== null) hasMore = offset + rows.length < total;
  return { rows, hasMore, total };
}

// Calls fn(record) for every record, oldest first. Used by export and training.
export async function forEach(fn) {
  const db = await openDB();
  const st = db.transaction('labels').objectStore('labels');
  await new Promise((resolve, reject) => {
    const cur = st.index('labeledAt').openCursor();
    cur.onerror = () => reject(cur.error);
    cur.onsuccess = () => { const c = cur.result; if (!c) return resolve(); fn(c.value); c.continue(); };
  });
}

// JSONL: one header line, then one record per line.
export async function exportJSONL(extVersion) {
  const lines = [];
  await forEach((r) => lines.push(JSON.stringify(r)));
  const header = { xbf_export: 1, schema: SCHEMA, exportedAt: new Date().toISOString(), extVersion: extVersion || '', count: lines.length };
  return [JSON.stringify(header), ...lines].join('\n') + '\n';
}

export async function importJSONL(text) {
  let added = 0, bad = 0;
  const batch = [];
  for (const line of String(text).split('\n')) {
    if (!line.trim()) continue;
    let r;
    try { r = JSON.parse(line); } catch (e) { bad++; continue; }
    if (r.xbf_export) continue;
    try { validate(r); batch.push(r); } catch (e) { bad++; }
    if (batch.length >= 500) added += await putMany(batch.splice(0));
  }
  if (batch.length) added += await putMany(batch);
  return { added, bad };
}

// v0.2/v0.3 labels in chrome.storage.local: { id: {y, x, ts, text, parentText, author} }
export function fromLegacy(obj) {
  const out = [];
  for (const [id, l] of Object.entries(obj || {})) {
    if (!l || !/^\d+$/.test(id) || (l.y !== 0 && l.y !== 1)) continue;
    out.push({
      tweetId: id,
      history: [{ label: l.y ? 'bot' : 'human', ts: l.ts || 0, source: 'migrated' }],
      reply: { id, text: l.text || '' },
      parent: l.parentText ? { text: l.parentText } : null,
      author: l.author ? { screenName: l.author } : null,
      context: { features: l.x || null },
    });
  }
  return out;
}

export async function getMeta(key) {
  const db = await openDB();
  const r = await req(db.transaction('meta').objectStore('meta').get(key));
  return r ? r.value : undefined;
}

export async function setMeta(key, value) {
  const db = await openDB();
  const tx = db.transaction('meta', 'readwrite');
  tx.objectStore('meta').put({ key, value });
  await txDone(tx);
}
