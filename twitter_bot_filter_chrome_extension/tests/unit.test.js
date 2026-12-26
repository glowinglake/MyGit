const test = require('node:test');
const assert = require('node:assert/strict');
const X = require('../src/extract.js');
const F = require('../src/features.js');
const fx = require('./fixture.js');

function load() {
  const r = X.extractAll(fx.tweetDetail());
  const T = new Map(r.tweets.map((t) => [t.id, t]));
  const U = new Map(r.users.map((u) => [u.id, u]));
  const feat = (id, extra) => {
    const t = T.get(id);
    return F.computeFeatures(t, T.get(t.inReplyToId), U.get(t.authorId), Object.assign({ now: fx.NOW }, extra));
  };
  return { T, U, feat };
}

test('extract: tweets, users, both user shapes, visibility wrapper, mention prefix removed', () => {
  const { T, U } = load();
  assert.equal(T.size, 4);
  assert.equal(U.size, 4);
  assert.equal(U.get('200').screenName, 'growth_mindset84521'); // new shape (core.*)
  assert.equal(U.get('100').screenName, 'researcher');          // old shape (legacy.*)
  assert.ok(U.get('200').defaultImage && U.get('200').blue);
  assert.ok(T.has('1002'));                                      // TweetWithVisibilityResults
  assert.equal(T.get('1001').inReplyToId, '1000');
  assert.ok(T.get('1001').text.startsWith('Absolutely'));
  assert.ok(U.get('400').youFollow);
  assert.ok(Math.abs(U.get('300').createdAt - (fx.NOW - 2500 * fx.day)) < 2000);
});

test('features: bot reply scores high, human reply scores low (lexical fallback)', () => {
  const { feat } = load();
  const b = feat('1001'), h = feat('1002');
  assert.equal(b.simSource, 'lexical');
  assert.equal(F.FEATURES.length, 16);
  for (const k of F.FEATURES) assert.ok(b.features[k] >= 0 && b.features[k] <= 1, k);
  const pb = F.score(b.features).p, ph = F.score(h.features).p;
  assert.ok(pb > 0.9, 'bot p=' + pb);
  assert.ok(ph < 0.2, 'human p=' + ph);
  assert.equal(b.features.reply_speed, 1);
  assert.equal(b.features.blue_low_followers, 1);
  assert.equal(h.features.tidy_structure, 0); // slang
});

test('features: E5 embedding similarity, thread-relative echo, and thread-clone similarity', () => {
  const { feat } = load();
  // E5 scale: unrelated pairs average ~0.80, strong rephrases >= 0.94
  const hi = feat('1001', { embSim: 0.94 }), lo = feat('1001', { embSim: 0.80 });
  assert.equal(hi.simSource, 'embedding');
  assert.equal(hi.features.echo_similarity, 1);
  assert.equal(lo.features.echo_similarity, 0);
  // Thread-relative echo damps a reply sitting at the thread median
  const noCtx = feat('1001', { embSim: 0.87 }).features.echo_similarity;
  const atMed = feat('1001', { embSim: 0.87, threadEmbSims: [0.86, 0.87, 0.87, 0.88] }).features.echo_similarity;
  assert.ok(atMed < noCtx, `${atMed} < ${noCtx}`);
  // Thread-clone similarity fires on peer clones, stays 0 on normal peers or short reactions
  const cloned = feat('1001', { embSim: 0.90, peerEmbSims: [0.92, 0.91, 0.90] }).features.thread_clone_similarity;
  const normal = feat('1001', { embSim: 0.84, peerEmbSims: [0.82, 0.83, 0.81] }).features.thread_clone_similarity;
  assert.ok(cloned > 0.7, String(cloned));
  assert.equal(normal, 0);
  const shortReact = F.computeFeatures({ text: 'Thanks!', inReplyToId: '1' }, { text: 'Parent post' }, null, {
    embSim: 0.85, peerEmbSims: [0.96, 0.95, 0.94],
  }).features.thread_clone_similarity;
  assert.equal(shortReact, 0);
});

test('features: CJK segmentation, overlap, phrases, opener, and tidy structure', () => {
  const parent = { id: 'p1', text: '开源小模型如果数据清洗做得足够好，在代码生成任务上已经能追平甚至超过参数量大得多的模型，这对降低推理成本非常关键。', createdAt: fx.NOW - 60000 };
  const zhBot = { id: 'r1', inReplyToId: 'p1', text: '说得太对了！这充分说明了高质量的数据清洗对开源小模型的重要性，在代码生成任务上媲美大模型，确实能降低推理成本。', createdAt: fx.NOW - 40000 };
  const zhHuman = { id: 'r2', inReplyToId: 'p1', text: '哈哈我们在生产测过7B，跨文件重构还是不如70B稳', createdAt: fx.NOW - 1000 };
  assert.ok(F.tokens(zhBot.text).length >= 10, 'Chinese text segmented into words');
  const b = F.computeFeatures(zhBot, parent, null, { now: fx.NOW }).features;
  const h = F.computeFeatures(zhHuman, parent, null, { now: fx.NOW }).features;
  assert.ok(b.lexical_overlap > 0.3, 'zh lexical_overlap=' + b.lexical_overlap);
  assert.ok(b.llm_phrases >= 0.5, 'zh llm_phrases=' + b.llm_phrases);
  assert.equal(b.sycophantic_opener, 1);
  assert.ok(b.tidy_structure >= 0.6, 'zh tidy_structure=' + b.tidy_structure);
  assert.equal(h.sycophantic_opener, 0);
  assert.equal(h.tidy_structure, 0); // slang suppresses tidy_structure
  assert.ok(F.score(b).p > F.score(h).p);
});

test('exemptions: followed accounts, org badges, non-replies, OP self-replies', () => {
  const { T, U } = load();
  const f = T.get('1003');
  assert.equal(F.isExempt(f, T.get('1000'), U.get('400')), true);
  assert.equal(F.isExempt(T.get('1000'), null, U.get('100')), true);
  assert.equal(F.isExempt(T.get('1001'), T.get('1000'), U.get('200')), false);
  assert.equal(F.isExempt(T.get('1001'), T.get('1000'), Object.assign({}, U.get('200'), { verifiedType: 'Business' })), true);
  assert.equal(F.isExempt({ inReplyToId: '1000', authorId: '100' }, T.get('1000'), U.get('100')), true);
});

test('self-similarity catches templated replies under different posts', () => {
  const { feat } = load();
  const same = feat('1001', { authorOtherTexts: ['Absolutely fascinating! This highlights how open models trained on curated data can rival much larger models for coding tasks — a true game-changer for developer costs. 🚀'] });
  const diff = feat('1001', { authorOtherTexts: ['anyone know a good ramen place near the station?'] });
  assert.ok(same.features.self_similarity > 0.6, String(same.features.self_similarity));
  assert.equal(diff.features.self_similarity, 0);
});

test('reply speed decays from 1 at 60 s to 0 at 30 min', () => {
  const p = { createdAt: 0, text: 'x' }, a = null;
  const at = (s) => F.computeFeatures({ text: 'ok', inReplyToId: '1', createdAt: s * 1000 }, p, a, {}).features.reply_speed;
  assert.equal(at(30), 1);
  assert.ok(at(300) > 0 && at(300) < 1);
  assert.equal(at(1800), 0);
  assert.equal(at(-5), 0);
});

test('fit recovers a separating rule; cross-validation is honest', () => {
  let seed = 7;
  const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647);
  const S = [];
  for (let i = 0; i < 300; i++) {
    const y = i % 2;
    const x = {};
    for (const k of F.FEATURES) x[k] = rnd() * 0.5;
    x.llm_phrases = y ? 0.5 + rnd() * 0.5 : rnd() * 0.4;
    x.reply_speed = y ? 0.4 + rnd() * 0.6 : rnd() * 0.6;
    S.push({ x, y });
  }
  const w = F.fit(S);
  assert.ok(w.llm_phrases > 2 && w.reply_speed > 0.5, JSON.stringify(w));
  assert.ok(Math.abs(w.tidy_structure) < 1);
  const m = F.metrics(S, w, 0.5);
  assert.ok(m.auc > 0.95 && m.f1 > 0.85, JSON.stringify(m));
  const cv = F.crossValidate(S, 0.5, 5);
  assert.ok(cv.auc > 0.9 && cv.n === 300, JSON.stringify(cv));
});

test('metrics: AUC with ties and confusion counts', () => {
  assert.equal(F.auc([[0.9, 1], [0.1, 0]]), 1);
  assert.equal(F.auc([[0.5, 1], [0.5, 0]]), 0.5);
  assert.equal(F.auc([[0.2, 1], [0.8, 0]]), 0);
  const m = F.metrics([{ x: { llm_phrases: 1 }, y: 1 }, { x: {}, y: 0 }], { bias: -1, llm_phrases: 3 }, 0.5);
  assert.deepEqual([m.tp, m.fp, m.fn, m.tn], [1, 0, 0, 1]);
});

test('text head: shipped weights load, score a vector, feed text_model', () => {
  const H = require('../src/text_head.js');
  assert.equal(H.dim, 384);
  assert.equal(H.w.length, 384);
  const zero = new Array(384).fill(0);
  assert.ok(Math.abs(F.headScore(zero, H) - 1 / (1 + Math.exp(-H.b))) < 1e-9);
  assert.equal(F.headScore([1, 2], H), null);   // wrong size
  assert.equal(F.headScore(null, H), null);
  // the direction of w is the most bot-like unit vector
  const n = Math.sqrt(H.w.reduce((s, v) => s + v * v, 0));
  assert.ok(F.headScore(H.w.map((v) => v / n), H) > 0.9);
  assert.ok(F.headScore(H.w.map((v) => -v / n), H) < 0.1);
  const { feat } = load();
  assert.equal(feat('1002').features.text_model, 0);           // no embedding -> 0
  assert.equal(feat('1002', { textModel: 0.7 }).features.text_model, 0.7);
});

test('original posts: scored with post weights, parent features 0, own posts and retweets exempt', () => {
  const { T, U } = load();
  const bot = U.get('200');
  const post = { id: '2001', text: 'Absolutely fascinating to see how AI is truly transforming the landscape of innovation — exciting times ahead! 🚀', authorId: '200', createdAt: fx.NOW - 60000, inReplyToId: null };
  assert.equal(F.kindOf(post), 'post');
  assert.equal(F.kindOf(T.get('1001')), 'reply');
  assert.equal(F.isExempt(post, null, bot), true);                                  // old behaviour: replies only
  assert.equal(F.isExempt(post, null, bot, { posts: true }), false);
  assert.equal(F.isExempt(post, null, bot, { posts: true, viewerId: '200' }), true); // your own post
  assert.equal(F.isExempt(post, null, Object.assign({}, bot, { youFollow: true }), { posts: true }), true);
  assert.equal(F.isExempt({ text: 'RT @someone: hello', authorId: '300' }, null, U.get('300'), { posts: true }), true);
  const { features } = F.computeFeatures(post, null, bot, { now: fx.NOW, textModel: 0.9 });
  assert.equal(features.echo_similarity, 0);
  assert.equal(features.lexical_overlap, 0);
  assert.equal(features.reply_speed, 0);
  assert.ok(F.DEFAULT_POST_WEIGHTS.bias > F.DEFAULT_WEIGHTS.bias);
  assert.ok(F.score(features, F.DEFAULT_POST_WEIGHTS).p > F.score(features, F.DEFAULT_WEIGHTS).p);
  assert.ok(F.score(features, F.DEFAULT_POST_WEIGHTS).p >= 0.6, String(F.score(features, F.DEFAULT_POST_WEIGHTS).p));
  const human = { id: '2002', text: 'shipping the new build tonight, wish me luck', authorId: '300', createdAt: fx.NOW - 60000, inReplyToId: null };
  const h = F.computeFeatures(human, null, U.get('300'), { now: fx.NOW, textModel: 0.1 });
  assert.ok(F.score(h.features, F.DEFAULT_POST_WEIGHTS).p < 0.2, String(F.score(h.features, F.DEFAULT_POST_WEIGHTS).p));
});

test('calibrator: identity prior matches raw CE prob, fit calibrates, 5-fold CV evaluates cleanly', () => {
  const C = require('../src/calibrator.js');
  const { T, U } = load();
  const priorCal = { model: C.CE_MODEL, weights: C.defaultWeights() };
  assert.equal(C.isValid(priorCal), true);
  assert.equal(C.isValid({ model: 'other-model', weights: C.defaultWeights() }), false);
  for (const p of [0.12, 0.5, 0.749, 0.91]) {
    const out = C.apply(p, T.get('1001'), T.get('1000'), U.get('200'), priorCal, { now: fx.NOW });
    assert.ok(Math.abs(out - p) < 1e-4, `prior mismatch: ${p} vs ${out}`);
  }
  const records = [];
  const ceById = new Map();
  for (let i = 0; i < 30; i++) {
    const bot = i % 2 === 1;
    const id = String(5000 + i);
    records.push({
      tweetId: id,
      label: bot ? 'bot' : 'human',
      kind: 'reply',
      sampled: i < 20 ? 1 : 0,
      authorId: 'a' + i,
      firstLabeledAt: fx.NOW,
      reply: {
        id, inReplyToId: '1000', createdAt: fx.NOW - (bot ? 59000 : 1000),
        text: bot
          ? 'Absolutely spot on! This truly highlights a game-changer for developer workflows in today\'s landscape.'
          : 'nah we tried this last week and it broke prod lol',
      },
      parent: { id: '1000', createdAt: fx.NOW - 60000, text: 'Small open models are getting good for developer workflows.' },
      author: { id: 'a' + i, createdAt: fx.NOW - (bot ? 10 : 1000) * fx.day, followers: bot ? 5 : 500, following: 200, defaultImage: bot },
    });
    // Intentionally under-confident raw CE scores shifted down so calibration must adjust bias + aux features
    ceById.set(id, bot ? 0.42 : 0.25);
  }
  const samples = C.buildSamples(records, ceById);
  assert.equal(samples.length, 30);
  const ev = C.evaluate(samples, null, 0.5);
  assert.equal(ev.counts.bots, 15);
  assert.equal(ev.counts.humans, 15);
  assert.ok(ev.retrained.auc > 0.95, JSON.stringify(ev.retrained));
  assert.ok(ev.retrained.recall > ev.current.recall, JSON.stringify({ cur: ev.current, ret: ev.retrained }));
  assert.ok(ev.randomRetrained && ev.randomRetrained.n === 20);
  const w = C.fit(samples);
  assert.ok(w.ce_logit >= 0.2, JSON.stringify(w));
  assert.ok(w.bias > 0, JSON.stringify(w));
});
