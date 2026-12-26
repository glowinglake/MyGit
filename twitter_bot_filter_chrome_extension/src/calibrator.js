// In-browser calibration & feature residual layer on top of the E5 cross-encoder.
// At the prior (bias=0, ce_logit=1, all auxiliary weights=0), apply() returns
// the exact shipped cross-encoder probability p(bot). Retraining pulls gently
// toward this prior so small label sets calibrate cleanly without overfitting.
(function (root) {
  'use strict';
  const F = root.XBF || (typeof require !== 'undefined' ? require('./features.js') : null);

  const CE_MODEL = 'e5-cross-encoder-v2-192-epoch2';
  const MIN_PER_CLASS = 10;
  const AUX_FEATURES = [
    'llm_phrases',
    'lexical_overlap',
    'sycophantic_opener',
    'tidy_structure',
    'emoji_hashtag_tail',
    'new_account',
    'reply_speed',
    'default_profile',
    'self_similarity',
  ];
  const KEYS = ['ce_logit', ...AUX_FEATURES];

  function sigmoid(z) { return 1 / (1 + Math.exp(-z)); }
  function logit(p) {
    const c = Math.min(1 - 1e-4, Math.max(1e-4, Number(p) || 0.5));
    return Math.log(c / (1 - c));
  }
  function hashStr(s) {
    let h = 2166136261;
    for (let i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 16777619); }
    return h >>> 0;
  }

  function defaultWeights() {
    const w = { bias: 0, ce_logit: 1 };
    for (const k of AUX_FEATURES) w[k] = 0;
    return w;
  }

  function isValid(cal) {
    return !!(cal && cal.model === CE_MODEL && cal.weights && typeof cal.weights.ce_logit === 'number' && typeof cal.weights.bias === 'number');
  }

  function extractVector(ceProb, reply, parent, author, ctx) {
    const { features } = F.computeFeatures(reply, parent, author, ctx || {});
    const x = { ce_logit: logit(ceProb) };
    for (const k of AUX_FEATURES) x[k] = features[k] || 0;
    return x;
  }

  function scoreVec(x, weights) {
    const w = weights || defaultWeights();
    let z = w.bias || 0;
    for (const k of KEYS) z += (w[k] || 0) * (x[k] || 0);
    return sigmoid(z);
  }

  function apply(ceProb, reply, parent, author, cal, ctx) {
    if (!isValid(cal)) return ceProb;
    return scoreVec(extractVector(ceProb, reply, parent, author, ctx), cal.weights);
  }

  // Class-balanced L2-regularized logistic regression pulled toward the identity
  // prior (bias=0, ce_logit=1, auxiliary weights=0).
  function fit(samples, opts) {
    opts = opts || {};
    const auxLambda = opts.auxLambda !== undefined ? opts.auxLambda : 0.15;
    const ceLambda = opts.ceLambda !== undefined ? opts.ceLambda : 0.05;
    const biasLambda = opts.biasLambda !== undefined ? opts.biasLambda : 0.03;
    const iters = opts.iters || 1200;
    const lr = opts.lr || 0.25;
    const prior = defaultWeights();
    const w = Object.assign({}, prior);
    const n = samples.length;
    if (!n) return w;
    const pos = samples.filter((s) => s.y === 1).length;
    if (!pos || pos === n) return w;
    const cw1 = n / (2 * pos);
    const cw0 = n / (2 * (n - pos));

    for (let it = 0; it < iters; it++) {
      const g = { bias: 0 };
      for (const k of KEYS) g[k] = 0;
      for (const s of samples) {
        const err = (scoreVec(s.x, w) - s.y) * (s.y ? cw1 : cw0);
        g.bias += err;
        for (const k of KEYS) g[k] += err * (s.x[k] || 0);
      }
      w.bias -= lr * (g.bias / n + biasLambda * (w.bias - prior.bias));
      w.ce_logit -= lr * (g.ce_logit / n + ceLambda * (w.ce_logit - prior.ce_logit));
      // Keep ce_logit positive so calibration never inverts the cross-encoder.
      if (w.ce_logit < 0.2) w.ce_logit = 0.2;
      for (const k of AUX_FEATURES) {
        w[k] -= lr * (g[k] / n + auxLambda * (w[k] - prior[k]));
      }
    }
    const out = { bias: Number(w.bias.toPrecision(5)) };
    for (const k of KEYS) out[k] = Number(w[k].toPrecision(5));
    return out;
  }

  function buildSamples(records, ceById) {
    const use = records.filter((r) => (r.label === 'bot' || r.label === 'human') &&
      r.kind !== 'post' && r.reply && r.reply.text && r.parent && r.parent.text &&
      typeof ceById.get(r.tweetId) === 'number');
    const byAuthor = new Map();
    for (const r of use) {
      const a = r.authorId || '';
      if (!a) continue;
      if (!byAuthor.has(a)) byAuthor.set(a, []);
      byAuthor.get(a).push(r);
    }
    return use.map((r) => {
      const others = (byAuthor.get(r.authorId) || [])
        .filter((o) => o.tweetId !== r.tweetId && (!r.reply.inReplyToId || o.reply.inReplyToId !== r.reply.inReplyToId))
        .map((o) => o.reply.text).slice(-20);
      const reply = Object.assign({ inReplyToId: r.reply.inReplyToId || '1' }, r.reply);
      const x = extractVector(ceById.get(r.tweetId), reply, r.parent, r.author || null, {
        now: r.firstLabeledAt || r.labeledAt || Date.now(),
        authorOtherTexts: others,
      });
      return {
        id: r.tweetId,
        y: r.label === 'bot' ? 1 : 0,
        group: r.authorId || r.tweetId,
        random: r.sampled === 1,
        x,
      };
    });
  }

  function counts(samples) {
    const bots = samples.filter((s) => s.y === 1).length;
    return { n: samples.length, bots, humans: samples.length - bots };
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

  // 5-fold account-grouped CV, always training folds from the shipped prior.
  function evaluate(samples, curCal, threshold, opts) {
    const k = 5;
    const fold = (s) => hashStr(String(s.group)) % k;
    const curW = isValid(curCal) ? curCal.weights : defaultWeights();
    const pairsCur = samples.map((s) => [scoreVec(s.x, curW), s.y]);
    const pairsNew = new Array(samples.length);
    for (let f = 0; f < k; f++) {
      const train = samples.filter((s) => fold(s) !== f);
      const testIdx = samples.map((s, i) => (fold(s) === f ? i : -1)).filter((i) => i >= 0);
      if (!testIdx.length) continue;
      const c = counts(train);
      const w = c.bots && c.humans ? fit(train, opts) : defaultWeights();
      for (const i of testIdx) pairsNew[i] = [scoreVec(samples[i].x, w), samples[i].y];
    }
    const rnd = samples.map((s, i) => (s.random ? i : -1)).filter((i) => i >= 0);
    const M = (pairs) => metricsFromPairs(pairs, threshold);
    return {
      counts: counts(samples),
      randomCounts: counts(rnd.map((i) => samples[i])),
      current: M(pairsCur),
      retrained: M(pairsNew),
      randomCurrent: rnd.length ? M(rnd.map((i) => pairsCur[i])) : null,
      randomRetrained: rnd.length ? M(rnd.map((i) => pairsNew[i])) : null,
    };
  }

  const api = {
    CE_MODEL, MIN_PER_CLASS, AUX_FEATURES, KEYS,
    defaultWeights, isValid, extractVector, scoreVec, apply, fit, buildSamples, counts, evaluate,
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.XBFCal = api;
})(typeof window !== 'undefined' ? window : globalThis);
