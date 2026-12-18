// Label store (IndexedDB) and retrain tests. Needs the dev package fake-indexeddb:
//   XBF_FAKE_IDB=/path/to/node_modules/fake-indexeddb node --test tests/store.test.js
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('fs');
const path = require('path');
require(path.join(process.env.XBF_FAKE_IDB || 'fake-indexeddb', 'auto'));
const F = require('../src/features.js');
const R = require('../src/retrain.js');

let LS;
test.before(async () => {
  const src = fs.readFileSync(path.join(__dirname, '../src/labelstore.js'), 'utf8');
  LS = await import('data:text/javascript,' + encodeURIComponent(src));
});

let dbn = 0;
const fresh = () => LS._useDatabase('xbf-test-' + (++dbn));
const rec = (id, label, ts, extra) => Object.assign({
  tweetId: id, history: [{ label, ts, source: 'bar' }],
  reply: { id, text: 'reply ' + id, inReplyToId: '9' }, author: { id: 'a' + id, screenName: 'user' + id },
}, extra || {});

test('store: put, merge history, latest label wins, no cap', async () => {
  fresh();
  await LS.putLabel(rec('1', 'bot', 100));
  await LS.putLabel(rec('1', 'human', 200));
  await LS.putLabel({ tweetId: '1', history: [{ label: 'unsure', ts: 150, source: 'import' }] }); // older event
  const r = await LS.getRecord('1');
  assert.equal(r.label, 'human');
  assert.deepEqual(r.history.map((e) => e.label), ['bot', 'unsure', 'human']);
  assert.equal(r.reply.text, 'reply 1');            // snapshot kept
  assert.equal(r.firstLabeledAt, 100);
  const many = [];
  for (let i = 0; i < 6000; i++) many.push(rec(String(1000 + i), i % 2 ? 'bot' : 'human', 1000 + i));
  await LS.putMany(many);
  const c = await LS.counts();
  assert.equal(c.total, 6001);                       // more than the old 5000 cap
  assert.equal(c.bot, 3000);
  assert.equal(c.human, 3001);
});

test('store: validation rejects bad records', async () => {
  fresh();
  await assert.rejects(LS.putLabel({ tweetId: 'abc', history: [{ label: 'bot', ts: 1 }] }));
  await assert.rejects(LS.putLabel({ tweetId: '5', history: [{ label: 'spam', ts: 1 }] }));
  await assert.rejects(LS.putLabel({ tweetId: '5', history: [] }));
});

test('store: getLabels, list with filter, search, paging, random-sample flag, delete', async () => {
  fresh();
  const rs = [];
  for (let i = 0; i < 120; i++) rs.push(rec(String(i + 1), i % 3 === 0 ? 'bot' : 'human', 1000 + i));
  rs[5].history[0].source = 'random'; rs[5].sampled = 1;
  rs[6].reply.text = 'Absolutely fascinating insight 🚀';
  await LS.putMany(rs);
  assert.deepEqual(await LS.getLabels(['1', '2', '999']), { 1: 'bot', 2: 'human' });
  const p0 = await LS.list({ limit: 50 });
  assert.equal(p0.total, 120);
  assert.equal(p0.rows[0].tweetId, '120');           // newest first
  assert.ok(p0.hasMore);
  const p2 = await LS.list({ offset: 100, limit: 50 });
  assert.equal(p2.rows.length, 20);
  assert.ok(!p2.hasMore);
  const bots = await LS.list({ label: 'bot', limit: 100 });
  assert.equal(bots.total, 40);
  assert.ok(bots.rows.every((r) => r.label === 'bot'));
  assert.ok(bots.rows[0].labeledAt > bots.rows[1].labeledAt);
  const s = await LS.list({ search: 'FASCINATING' });
  assert.deepEqual(s.rows.map((r) => r.tweetId), ['7']);
  const sa = await LS.list({ search: '@nobody'.slice(1) });
  assert.equal(sa.rows.length, 0);
  const rnd = await LS.list({ sampledOnly: true });
  assert.deepEqual(rnd.rows.map((r) => r.tweetId), ['6']);
  assert.equal((await LS.counts()).sampled, 1);
  await LS.putLabel({ tweetId: '6', history: [{ label: 'bot', ts: 5000, source: 'settings' }] });
  assert.equal((await LS.getRecord('6')).sampled, 1); // stays in the random set after a change
  await LS.deleteLabel('7');
  assert.equal((await LS.counts()).total, 119);
});

test('store: export -> import round trip into an empty store; import merges', async () => {
  fresh();
  await LS.putMany([rec('11', 'bot', 1), rec('12', 'human', 2)]);
  await LS.putLabel(rec('11', 'unsure', 3));
  const text = await LS.exportJSONL('0.4.0');
  const lines = text.trim().split('\n');
  assert.equal(JSON.parse(lines[0]).xbf_export, 1);
  assert.equal(JSON.parse(lines[0]).count, 2);
  fresh();
  await LS.putLabel(rec('11', 'human', 10)); // newer than the exported events
  const r = await LS.importJSONL(text + '{bad json\n{"tweetId":"x"}\n');
  assert.equal(r.added, 2);
  assert.equal(r.bad, 2);
  const r11 = await LS.getRecord('11');
  assert.equal(r11.label, 'human');
  assert.equal(r11.history.length, 3);
  assert.equal((await LS.getRecord('12')).label, 'human');
});

test('store: legacy chrome.storage labels convert', () => {
  const out = LS.fromLegacy({ 123: { y: 1, ts: 5, text: 'hi', parentText: 'p', author: 'bob', x: { llm_phrases: 1 } }, bad: { y: 1 }, 7: { y: 3 } });
  assert.equal(out.length, 1);
  assert.equal(out[0].history[0].label, 'bot');
  assert.equal(out[0].reply.text, 'hi');
  assert.equal(out[0].author.screenName, 'bob');
});

test('retrain: head moves toward the labels, stays near the prior with no signal', () => {
  const D = 384;
  let seed = 11;
  const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647) - 0.5;
  const unit = (v) => { const n = Math.hypot(...v); return v.map((x) => x / n); };
  const dir = unit(Array.from({ length: D }, rnd));
  const prior = { w: new Array(D).fill(0), b: 0 };
  const X = [], y = [];
  for (let i = 0; i < 200; i++) {
    const lab = i % 2;
    X.push(unit(Array.from({ length: D }, (_, j) => rnd() + (lab ? 0.08 : -0.08) * dir[j] * 20)));
    y.push(lab);
  }
  const h = R.fitHead(X, y, prior);
  const pairs = X.map((x, i) => [F.headScore(x, h), y[i]]);
  assert.ok(F.auc(pairs) > 0.95);
  const same = R.fitHead([], [], { w: dir, b: 0.3 });
  assert.deepEqual(same.w, dir);
  assert.equal(same.b, 0.3);
});

test('retrain: buildSamples + evaluate + trainBoth on store-shaped records', () => {
  const D = 384;
  let seed = 5;
  const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647) - 0.5;
  const emb = new Map();
  const recs = [];
  const head = { w: Array.from({ length: D }, () => rnd() * 0.1), b: 0 };
  for (let i = 0; i < 120; i++) {
    const bot = i % 2 === 0;
    const text = bot ? `Absolutely fascinating point number ${i} — truly a game-changer! 🚀` : `nah tbh ${i} seems off lol`;
    const v = Array.from({ length: D }, (_, j) => rnd() + (bot ? 0.3 : -0.3) * (j < 20 ? 1 : 0));
    emb.set(R.textKey(text), v);
    recs.push({
      tweetId: String(500 + i), label: bot ? 'bot' : 'human', labeledAt: 1e12, firstLabeledAt: 1e12, sampled: i % 4 < 2 ? 1 : 0,
      authorId: 'u' + (i % 30),
      reply: { id: String(500 + i), text, inReplyToId: '1', createdAt: 1e12 - 1000 },
      parent: { id: '1', text: 'post', createdAt: 1e12 - 60000 },
      author: { id: 'u' + (i % 30), screenName: 'u' + (i % 30), createdAt: 1e12 - 400 * 86400000, followers: 100, following: 100, statuses: 1000 },
    });
  }
  recs.push(Object.assign({}, recs[0], { tweetId: '9999', label: 'unsure' }));
  const S = R.buildSamples(recs, emb);
  assert.equal(S.length, 120);                         // unsure not used
  assert.ok(S.every((s) => s.emb && s.x.text_model === 0));
  const cur = { head, weights: F.DEFAULT_WEIGHTS };
  const ev = R.evaluate(S, cur, 0.6);
  assert.equal(ev.counts.n, 120);
  assert.equal(ev.randomCounts.n, 60);
  assert.ok(ev.retrained.auc >= 0.95, JSON.stringify(ev.retrained));
  const fin = R.trainBoth(S, cur);
  assert.equal(fin.head.w.length, D);
  assert.ok(fin.weights.text_model > F.DEFAULT_WEIGHTS.text_model - 1);
});

test('fit with prior stays at the prior when data carries no signal', () => {
  const S = [];
  for (let i = 0; i < 100; i++) S.push({ x: {}, y: i % 2 });
  const w = F.fit(S, { prior: F.DEFAULT_WEIGHTS, lambda: 0.05, iters: 500 });
  for (const k of F.FEATURES) assert.equal(w[k], F.DEFAULT_WEIGHTS[k], k);
});

test('retrain: replies and posts have separate weights; a set is fitted only with enough labels of its type', () => {
  const D = 384;
  let seed = 11;
  const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647) - 0.5;
  const emb = new Map();
  const mk = (i, kind, bot) => {
    const text = `${kind} ${bot ? 'Truly a game-changer, exciting times ahead!' : 'meh, not sure about this one'} ${i}`;
    emb.set(R.textKey(text), Array.from({ length: D }, (_, j) => rnd() + (bot ? 0.3 : -0.3) * (j < 20 ? 1 : 0)));
    return {
      tweetId: String(3000 + i), label: bot ? 'bot' : 'human', labeledAt: 1e12, firstLabeledAt: 1e12, sampled: 0,
      authorId: 'k' + (i % 25), kind: kind === 'post' ? 'post' : undefined,
      reply: kind === 'post' ? { id: String(3000 + i), text, createdAt: 1e12 - 1000 } : { id: String(3000 + i), text, inReplyToId: '1', createdAt: 1e12 - 1000 },
      parent: kind === 'post' ? null : { id: '1', text: 'post', createdAt: 1e12 - 60000 },
      author: { id: 'k' + (i % 25), screenName: 'k' + (i % 25), createdAt: 1e12 - 400 * 86400000, followers: 100, following: 100, statuses: 1000 },
    };
  };
  const recs = [];
  for (let i = 0; i < 80; i++) recs.push(mk(i, 'reply', i % 2 === 0));   // old-style records: no "kind" = reply
  for (let i = 80; i < 90; i++) recs.push(mk(i, 'post', i % 2 === 0));   // only 5 + 5 posts
  const S = R.buildSamples(recs, emb);
  assert.equal(S.filter((s) => s.kind === 'post').length, 10);
  assert.ok(S.filter((s) => s.kind === 'post').every((s) => s.x.echo_similarity === 0 && s.x.reply_speed === 0));
  const cur = { head: { w: new Array(D).fill(0), b: 0 }, weights: F.DEFAULT_WEIGHTS, postWeights: F.DEFAULT_POST_WEIGHTS };
  let fin = R.trainBoth(S, cur);
  assert.deepEqual(fin.fitted, { reply: true, post: false });
  assert.deepEqual(fin.postWeights, F.DEFAULT_POST_WEIGHTS);             // too few posts: kept
  assert.notDeepEqual(fin.weights, F.DEFAULT_WEIGHTS);
  for (let i = 90; i < 140; i++) recs.push(mk(i, 'post', i % 2 === 0));
  const S2 = R.buildSamples(recs, emb);
  fin = R.trainBoth(S2, cur);
  assert.deepEqual(fin.fitted, { reply: true, post: true });
  assert.notDeepEqual(fin.postWeights, F.DEFAULT_POST_WEIGHTS);
  const ev = R.evaluate(S2, cur, 0.6);
  assert.equal(ev.byKind.reply.counts.n, 80);
  assert.equal(ev.byKind.post.counts.n, 60);
  assert.ok(ev.byKind.post.retrained.auc >= 0.9, JSON.stringify(ev.byKind.post.retrained));
});

test('retrain: evaluate with explicit prior avoids leaking a customHead into CV folds', () => {
  const D = 384;
  let seed = 19;
  const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647) - 0.5;
  const base = { head: { w: new Array(D).fill(0), b: 0 }, weights: F.DEFAULT_WEIGHTS, postWeights: F.DEFAULT_POST_WEIGHTS };
  // Pure random noise labels: honest CV from base must stay near 0.5 AUC even if cur was overfit.
  const samples = [];
  for (let i = 0; i < 60; i++) {
    const emb = Array.from({ length: D }, rnd);
    samples.push({ id: String(i), kind: 'reply', y: i % 2, group: 'g' + i, random: false, emb, x: {} });
  }
  const overfitCur = R.trainBoth(samples, base, { lambda: 0, iters: 500 });
  const ev = R.evaluate(samples, overfitCur, 0.6, { prior: base, iters: 200 });
  assert.ok(ev.current.auc > 0.9, 'overfit current sees training data: ' + ev.current.auc);
  assert.ok(ev.retrained.auc < 0.75, 'retrained from base prior does not leak overfitCur: ' + ev.retrained.auc);
});
