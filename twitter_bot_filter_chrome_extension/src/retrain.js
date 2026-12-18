// Retraining on the user's labels (runs in the options page and in Node tests).
// 1. Text head: logistic regression on the 384-dim multilingual-e5-small embedding, pulled
//    toward the current head (L2 to the prior), so few labels cannot wreck it.
// 2. Combination layer: the 15 feature weights, pulled toward the current weights.
//    Replies and original posts have separate weight sets; each set is refitted
//    only when its kind has enough labels (minPerClass bot and not-bot).
// Fair test: 5-fold cross-validation grouped by account.
(function (root) {
  'use strict';
  const F = root.XBF || (typeof require !== 'undefined' ? require('./features.js') : null);

  function sigmoid(z) { return 1 / (1 + Math.exp(-z)); }

  function hashStr(s) {
    let h = 2166136261;
    for (let i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 16777619); }
    return h >>> 0;
  }

  /**
   * X: array of vectors, y: 0/1, prior: {w, b}. opts: {lambda, iters, lr}
   * Minimises balanced log loss + lambda * ||w - prior.w||^2.
   */
  function fitHead(X, y, prior, opts) {
    opts = opts || {};
    const lambda = opts.lambda !== undefined ? opts.lambda : 0.0003; // chosen by research/sim_lambda.js
    const iters = opts.iters || 1000;
    const lr = opts.lr || 2.0;
    const d = prior.w.length, n = X.length;
    const w = Float64Array.from(prior.w);
    let b = prior.b;
    if (!n) return { w: Array.from(w), b };
    const pos = y.reduce((s, v) => s + v, 0);
    const cw1 = pos ? n / (2 * pos) : 1, cw0 = n - pos ? n / (2 * (n - pos)) : 1;
    const g = new Float64Array(d);
    for (let it = 0; it < iters; it++) {
      g.fill(0);
      let gb = 0;
      for (let i = 0; i < n; i++) {
        const x = X[i];
        let z = b;
        for (let j = 0; j < d; j++) z += w[j] * x[j];
        const e = (sigmoid(z) - y[i]) * (y[i] ? cw1 : cw0);
        gb += e;
        for (let j = 0; j < d; j++) g[j] += e * x[j];
      }
      for (let j = 0; j < d; j++) w[j] -= lr * (g[j] / n + 2 * lambda * (w[j] - prior.w[j]));
      b -= lr * gb / n;
    }
    return { w: Array.from(w, (v) => Number(v.toPrecision(6))), b: Number(b.toPrecision(6)) };
  }

  const keyOf = (t) => (F.clean(t || '') || '.');
  // Labels saved before posts were scored have no "kind": they are replies.
  const kindOfRecord = (r) => (r.kind === 'post' ? 'post' : 'reply');
  const MIN_PER_CLASS = 20;

  /**
   * records: label-store records (label bot/human only are used)
   * emb: Map(cleanText -> vector) for reply and parent texts
   * Returns samples with head-independent features; text_model is set per head.
   */
  function buildSamples(records, emb) {
    const use = records.filter((r) => (r.label === 'bot' || r.label === 'human') && r.reply && r.reply.text);
    const byAuthor = new Map();
    const byParent = new Map();
    for (const r of use) {
      const a = r.authorId || '';
      if (a) {
        if (!byAuthor.has(a)) byAuthor.set(a, []);
        byAuthor.get(a).push(r);
      }
      const kind = kindOfRecord(r);
      const pid = kind === 'reply' && r.reply.inReplyToId ? String(r.reply.inReplyToId) : '';
      const e = emb.get(keyOf(r.reply.text)) || null;
      if (pid && e) {
        const pe = r.parent && r.parent.text ? emb.get(keyOf(r.parent.text)) || null : null;
        if (!byParent.has(pid)) byParent.set(pid, []);
        byParent.get(pid).push({ tweetId: r.tweetId, authorId: a, emb: e, parentSim: pe ? F.cosineVec(e, pe) : null });
      }
    }
    return use.map((r) => {
      const kind = kindOfRecord(r);
      const e = emb.get(keyOf(r.reply.text)) || null;
      const parent = kind === 'reply' && r.parent && r.parent.text ? r.parent : null;
      const pe = parent ? emb.get(keyOf(parent.text)) || null : null;
      const pid = kind === 'reply' && r.reply.inReplyToId ? String(r.reply.inReplyToId) : '';
      const siblings = pid ? (byParent.get(pid) || []) : [];
      const threadEmbSims = [];
      const peerEmbSims = [];
      if (e && siblings.length > 1) {
        for (const s of siblings) {
          if (typeof s.parentSim === 'number') threadEmbSims.push(s.parentSim);
          if (s.tweetId !== r.tweetId && (!r.authorId || s.authorId !== r.authorId) && peerEmbSims.length < 40) {
            peerEmbSims.push(F.cosineVec(e, s.emb));
          }
        }
      }
      const others = (byAuthor.get(r.authorId) || [])
        .filter((o) => o.tweetId !== r.tweetId && kindOfRecord(o) === kind &&
          (kind === 'post' || !r.reply.inReplyToId || o.reply.inReplyToId !== r.reply.inReplyToId))
        .map((o) => o.reply.text).slice(-20);
      const author = r.author ? Object.assign({}, r.author) : null;
      const reply = kind === 'reply' ? Object.assign({ inReplyToId: r.reply.inReplyToId || '1' }, r.reply) : r.reply;
      const { features } = F.computeFeatures(reply, parent, author, {
        now: r.firstLabeledAt || r.labeledAt || Date.now(),
        embSim: e && pe ? F.cosineVec(e, pe) : null,
        threadEmbSims: threadEmbSims.length >= 3 ? threadEmbSims : null,
        peerEmbSims: peerEmbSims.length >= 2 ? peerEmbSims : null,
        textModel: null,
        authorOtherTexts: others,
      });
      return { id: r.tweetId, kind, y: r.label === 'bot' ? 1 : 0, group: r.authorId || r.tweetId, random: r.sampled === 1, emb: e, x: features };
    });
  }

  function withHead(samples, head) {
    return samples.map((s) => ({ x: Object.assign({}, s.x, { text_model: s.emb ? F.headScore(s.emb, head) || 0 : 0 }), y: s.y, kind: s.kind || 'reply' }));
  }

  const curPostWeights = (cur) => cur.postWeights || F.DEFAULT_POST_WEIGHTS;
  const weightsFor = (m, kind) => (kind === 'post' ? curPostWeights(m) : m.weights);

  // Account-grouped inner out-of-fold text_model predictions so the combination
  // layer does not overfit to in-sample text-head scores.
  function withOofHead(samples, priorHead, opts) {
    const k = 5;
    const fold = (s) => hashStr(String(s.group || s.id || '')) % k;
    const innerOpts = Object.assign({}, opts, { iters: Math.min((opts && opts.iters) || 1000, 400) });
    const scores = new Array(samples.length).fill(0);
    for (let f = 0; f < k; f++) {
      const tr = samples.filter((s) => fold(s) !== f && s.emb);
      const teIdx = samples.map((s, i) => (fold(s) === f ? i : -1)).filter((i) => i >= 0);
      if (!teIdx.length) continue;
      const c = counts(tr);
      const h = c.bots && c.humans ? fitHead(tr.map((s) => s.emb), tr.map((s) => s.y), priorHead, innerOpts) : priorHead;
      for (const i of teIdx) scores[i] = samples[i].emb ? (F.headScore(samples[i].emb, h) || 0) : 0;
    }
    return samples.map((s, i) => ({ x: Object.assign({}, s.x, { text_model: scores[i] }), y: s.y, kind: s.kind || 'reply' }));
  }

  /**
   * prior: {head, weights, postWeights}. The text head trains on all labels (replies
   * and posts). Each weight set trains on its own kind using out-of-fold text_model
   * predictions, only with minPerClass+ labels per class; otherwise it stays as in prior.
   * Returns {head, weights, postWeights, fitted: {reply, post}}.
   */
  function trainBoth(samples, prior, opts) {
    opts = opts || {};
    const min = opts.minPerClass !== undefined ? opts.minPerClass : MIN_PER_CLASS;
    const withE = samples.filter((s) => s.emb);
    const head = fitHead(withE.map((s) => s.emb), withE.map((s) => s.y), prior.head, opts);
    const out = { head, weights: prior.weights, postWeights: curPostWeights(prior), fitted: { reply: false, post: false } };
    const eligible = ['reply', 'post'].filter((kind) => {
      const c = counts(samples.filter((s) => (s.kind || 'reply') === kind));
      return c.bots >= min && c.humans >= min;
    });
    if (eligible.length) {
      const oof = withOofHead(samples, prior.head, opts);
      for (const kind of eligible) {
        const sub = oof.filter((s) => s.kind === kind);
        const fitted = F.fit(sub, { prior: weightsFor(prior, kind), lambda: 0.05, biasLambda: 0.02, balanced: true, iters: 1500 });
        if (kind === 'post') out.postWeights = fitted; else out.weights = fitted;
        out.fitted[kind] = true;
      }
    }
    return out;
  }

  function counts(samples) {
    const pos = samples.filter((s) => s.y === 1).length;
    return { n: samples.length, bots: pos, humans: samples.length - pos };
  }

  /**
   * Compare the current active model (cur) with a model retrained from prior
   * (opts.prior, defaulting to cur). Passing the shipped model as opts.prior
   * prevents CV fold leakage and label double-counting on repeated retrains.
   * cur: {head, weights, postWeights}; returns {current, retrained, randomCurrent, randomRetrained, counts, byKind}
   */
  function evaluate(samples, cur, threshold, opts) {
    const k = 5;
    const base = (opts && opts.prior) || cur;
    const fold = (s) => hashStr(String(s.group)) % k;
    const pairsCur = withHead(samples, cur.head).map((s) => [F.score(s.x, weightsFor(cur, s.kind)).p, s.y]);
    const pairsNew = new Array(samples.length);
    for (let f = 0; f < k; f++) {
      const train = samples.filter((s) => fold(s) !== f);
      const testIdx = samples.map((s, i) => (fold(s) === f ? i : -1)).filter((i) => i >= 0);
      if (!testIdx.length) continue;
      const t1 = counts(train);
      const m = t1.bots && t1.humans ? trainBoth(train, base, opts) : base;
      const test = withHead(testIdx.map((i) => samples[i]), m.head);
      test.forEach((s, j) => { pairsNew[testIdx[j]] = [F.score(s.x, weightsFor(m, s.kind)).p, s.y]; });
    }
    const rnd = samples.map((s, i) => (s.random ? i : -1)).filter((i) => i >= 0);
    const sub = (pairs) => rnd.map((i) => pairs[i]);
    const M = (pairs) => metricsFromPairs(pairs, threshold);
    return {
      counts: counts(samples),
      randomCounts: counts(rnd.map((i) => samples[i])),
      current: M(pairsCur),
      retrained: M(pairsNew),
      randomCurrent: rnd.length ? M(sub(pairsCur)) : null,
      randomRetrained: rnd.length ? M(sub(pairsNew)) : null,
      byKind: Object.fromEntries(['reply', 'post'].map((kind) => {
        const idx = samples.map((s, i) => ((s.kind || 'reply') === kind ? i : -1)).filter((i) => i >= 0);
        const pick = (pairs) => idx.map((i) => pairs[i]);
        return [kind, { counts: counts(idx.map((i) => samples[i])), current: idx.length ? M(pick(pairsCur)) : null, retrained: idx.length ? M(pick(pairsNew)) : null }];
      })),
    };
  }

  function metricsFromPairs(pairs, threshold) {
    let tp = 0, fp = 0, fn = 0, tn = 0;
    for (const [p, y] of pairs) {
      const pred = p >= threshold;
      if (pred && y) tp++; else if (pred) fp++; else if (y) fn++; else tn++;
    }
    const precision = tp + fp ? tp / (tp + fp) : null;
    const recall = tp + fn ? tp / (tp + fn) : null;
    return {
      n: pairs.length, tp, fp, fn, tn, precision, recall,
      f1: precision && recall ? 2 * precision * recall / (precision + recall) : null,
      humansHidden: fp + tn ? fp / (fp + tn) : null,
      auc: F.auc(pairs),
    };
  }

  const api = { fitHead, buildSamples, withHead, trainBoth, evaluate, textKey: keyOf, hashStr, kindOfRecord, MIN_PER_CLASS };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.XBFR = api;
})(typeof window !== 'undefined' ? window : globalThis);
