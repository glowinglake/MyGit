// Reply and post features, logistic score, weight fitting and metrics.
// Original posts (not replies) use the same features; the 3 parent features
// (echo_similarity, lexical_overlap, reply_speed) are 0 for them, and they use
// their own weight set (DEFAULT_POST_WEIGHTS).
// Used by content.js, options.js and the Node tests.
(function (root) {
  'use strict';

  const FEATURES = [
    'llm_phrases',        // stock LLM praise / filler phrases
    'echo_similarity',    // reply means the same as the parent (embedding cosine)
    'lexical_overlap',    // reply reuses the parent's content words
    'sycophantic_opener', // "Great point!", "Absolutely!", "This is so true"
    'tidy_structure',     // polished: capitalised, punctuated, em dash, mid length
    'emoji_hashtag_tail', // ends on emoji or hashtags
    'new_account',
    'low_followers',
    'blue_low_followers', // paid check mark with a small audience (reply boost)
    'follow_ratio',
    'high_volume',        // posts per day over account life
    'reply_speed',        // seconds after the parent
    'default_profile',         // default avatar, empty bio, digits-suffix handle
    'self_similarity',         // same template under different parents
    'thread_clone_similarity', // matches other replies under the same parent
    'text_model',              // trained head on the multilingual-e5-small embedding (text_head.js)
  ];

  const DEFAULT_WEIGHTS = {
    bias: -4.2,
    llm_phrases: 2.2,
    echo_similarity: 2.0,
    lexical_overlap: 1.0,
    sycophantic_opener: 1.4,
    tidy_structure: 0.8,
    emoji_hashtag_tail: 0.6,
    new_account: 1.2,
    low_followers: 0.8,
    blue_low_followers: 1.3,
    follow_ratio: 0.6,
    high_volume: 1.0,
    reply_speed: 1.2,
    default_profile: 0.7,
    self_similarity: 1.8,
    thread_clone_similarity: 1.5,
    text_model: 3.5,
  };

  // Original posts: same weights, but the bias is 0.4 higher, because the 3
  // parent features are always 0. This is an estimate (no post data with all
  // signals); Retrain fits these weights from your post labels.
  const DEFAULT_POST_WEIGHTS = Object.assign({}, DEFAULT_WEIGHTS, { bias: -3.8 });

  const kindOf = (t) => (t && t.inReplyToId ? 'reply' : 'post');

  const LLM_PHRASES = [
    'great point', 'absolutely', 'this highlights', 'highlights the', "it's crucial", 'crucial',
    'delve', 'testament to', 'game[- ]?changer', "couldn't agree more", 'fascinating',
    'underscores?', 'navigat(e|ing) the', 'landscape', 'a reminder that', 'important to note',
    'interesting perspective', 'spot on', 'well said', 'well put', 'food for thought',
    'thought[- ]provoking', 'resonates', 'key takeaway', 'exciting times', 'the power of',
    'real[- ]world', 'great insights?', 'insightful', 'such an? (important|insightful|great|interesting|powerful)',
    'the future of', "in today's", 'journey', 'foster(s|ing)?', 'seamless(ly)?', 'elevate',
    'unlock(s|ing)?', 'dive (into|deeper)', 'pivotal', 'paramount', 'invaluable', 'holistic',
    'nuanced', 'robust', 'truly', 'remarkable', 'embrac(e|ing)', 'empower(s|ing)?',
    'showcas(e|es|ing)', 'sheds? light', 'plays? a (crucial|key|vital|pivotal) role',
    "here's to", 'kudos', 'cheers to', 'exactly this', "can't wait to see",
    'well[- ]deserved', 'mind[- ]blowing', 'what a (great|powerful|beautiful|fantastic)',
    'love (this|the|how|that)', 'this is (so|such) (true|important|key)', 'spot-on',
    'reminds us', 'worth (noting|considering)', 'the key is', "it's all about",
  ].map((p) => new RegExp('(^|[^\\p{L}])' + p + '(?=$|[^\\p{L}])', 'iu')).concat([
    // Common Chinese LLM reply-bot clichés (matched without ASCII word boundaries).
    '说得太对了', '说得很有道理', '深有同感', '深以为然', '确实如此', '非常认同',
    '完全同意', '非常赞同', '值得深思', '引人深思', '发人深省', '一针见血',
    '说到点子上了', '核心在于', '关键在于', '本质上是', '归根结底', '总的来说',
    '总而言之', '综上所述', '不可否认', '毫无疑问', '至关重要的?', '这提醒我们',
    '这充分说明', '充分体现了?', '生动体现了?', '未来可期', '拭目以待',
    '太精准了', '精准洞察', '真知灼见', '醍醐灌顶', '降本增效', '生态闭环',
    '不是[^，。！？]{1,20}[，,]?而是', '不仅是?[^，。！？]{1,20}[，,]?更是?',
  ].map((p) => new RegExp(p, 'u')));

  const EN_OPENER = /^(great|absolutely|love this|exactly|so true|this is (so|such|a|an|exactly|huge|great|incredible|why)|wow|interesting|fascinating|what an? |totally|indeed|well said|spot on|couldn'?t agree|agreed|100%|such an? |amazing|incredible|powerful|true[,.!]|brilliant|fantastic|yes[,!]|this[.!])/i;
  const CJK_OPENER = /^(说得太对了|说得对|说得好|说得很有道理|深有同感|深以为然|确实如此|非常认同|完全同意|太同意了|太对了|太真实了|确实[，,!！。]|没错[，,!！。]|赞同[，,!！。]|同意[，,!！。]|认同[，,!！。]|很有道理|一针见血|非常赞同|好观点|精准[，,!！。]|确实是这样)/u;
  const EN_SLANG = /\b(lol|lmao|lmfao|wtf|tbh|imo|imho|ngl|bro|bruh|af|smh|fr|idk|rn|u|ur|gonna|wanna|ya|yall|y'all|ffs)\b/i;
  const CJK_SLANG = /(哈哈|笑死|卧槽|我靠|牛逼|离谱|绷不住|逆天|抽象|乐死|啥玩意|寄了|赢麻|典中典|乐了|整活|爆典)/u;
  const EMOJI_TAIL = /(\p{Extended_Pictographic}|\p{Emoji_Modifier}|️|‍)\s*$/u;
  const CJK_RE = /[\p{Script=Han}\p{Script=Hiragana}\p{Script=Katakana}\p{Script=Hangul}]/u;
  const CJK_CHAR_RE = /[\p{Script=Han}\p{Script=Hiragana}\p{Script=Katakana}\p{Script=Hangul}]/gu;
  const SEGMENTER = typeof Intl !== 'undefined' && Intl.Segmenter
    ? new Intl.Segmenter('und', { granularity: 'word' })
    : null;

  const STOPWORDS = new Set(('a an the and or but if then so of to in on at by for with from as is are was were be been being it its ' +
    "it's this that these those i you he she we they me him her us them my your his our their not no yes do does did " +
    'have has had will would can could should just very really more most also than too into about over out up down ' +
    'what who how why when where which there here all any some such own same only one').split(' '));
  const CJK_STOPWORDS = new Set(('的 了 是 在 我 你 他 她 它 们 这 那 个 和 与 也 都 就 很 把 被 对 给 从 到 为 以 及 或 但 而 ' +
    '如果 因为 所以 但是 而且 或者 这个 那个 这些 那些 一个 一些 什么 怎么 可以 没有 不是 就是 还是 只是 已经 非常 真的 其实 觉得 我们 你们 他们 自己 这样 那样').split(' '));

  function sigmoid(z) { return 1 / (1 + Math.exp(-z)); }

  // Trained text head: p = sigmoid(b + w . embedding). Returns null if unusable.
  function headScore(vec, head) {
    if (!vec || !head || !head.w || vec.length !== head.w.length) return null;
    let z = head.b;
    for (let i = 0; i < vec.length; i++) z += head.w[i] * vec[i];
    return sigmoid(z);
  }

  function clamp(x) { return x < 0 ? 0 : x > 1 ? 1 : x; }

  function clean(text) {
    return String(text || '')
      .replace(/https?:\/\/\S+/g, ' ')
      .replace(/(^|\s)@\w+/g, ' ')
      .trim();
  }

  function tokens(text) {
    const c = clean(text);
    if (!c) return [];
    if (SEGMENTER) {
      const out = [];
      for (const s of SEGMENTER.segment(c)) {
        if (s.isWordLike) out.push(s.segment.toLowerCase());
      }
      return out;
    }
    return (c.toLowerCase().match(/[\p{L}\p{N}']+/gu) || []);
  }

  function stem(w) {
    return w.replace(/'s$/, '').replace(/(ing|ed|es|s)$/, '') || w;
  }

  function contentWords(text) {
    const out = [];
    for (const w of tokens(text)) {
      if (CJK_RE.test(w)) {
        if (w.length >= 2 && !CJK_STOPWORDS.has(w)) out.push(w);
      } else if (w.length > 2 && !STOPWORDS.has(w)) {
        out.push(stem(w));
      }
    }
    return out;
  }

  function median(nums) {
    const s = nums.slice().sort((a, b) => a - b);
    const m = s.length >> 1;
    return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
  }

  function bag(words) {
    const m = new Map();
    for (const w of words) m.set(w, (m.get(w) || 0) + 1);
    return m;
  }

  function cosineBags(a, b) {
    if (!a.size || !b.size) return 0;
    let dot = 0, na = 0, nb = 0;
    for (const [k, v] of a) { na += v * v; if (b.has(k)) dot += v * b.get(k); }
    for (const v of b.values()) nb += v * v;
    return dot / Math.sqrt(na * nb);
  }

  function cosineVec(a, b) {
    let dot = 0, na = 0, nb = 0;
    for (let i = 0; i < a.length; i++) { dot += a[i] * b[i]; na += a[i] * a[i]; nb += b[i] * b[i]; }
    return na && nb ? dot / Math.sqrt(na * nb) : 0;
  }

  // Skeleton similarity for templated replies: all words, stop words kept.
  function templateSimilarity(a, b) {
    return cosineBags(bag(tokens(a)), bag(tokens(b)));
  }

  const DAY = 86400000;

  /**
   * reply, parent: tweet records from extract.js (parent may be null)
   * author: user record (may be null)
   * ctx: {
   *   now, embSim: number|null, threadEmbSims: number[]|null,
   *   peerEmbSims: number[]|null, textModel: number|null, authorOtherTexts: string[]
   * }
   */
  function computeFeatures(reply, parent, author, ctx) {
    ctx = ctx || {};
    const now = ctx.now || Date.now();
    const text = clean(reply.text);
    const words = tokens(text);
    const cjkCount = (text.match(CJK_CHAR_RE) || []).length;
    const f = {};

    let hits = 0;
    for (const re of LLM_PHRASES) if (re.test(text)) hits++;
    f.llm_phrases = clamp(hits / 2);

    let simSource = 'none';
    if (parent && typeof ctx.embSim === 'number') {
      // Calibrated for multilingual-e5-small (unrelated pairs average ~0.80).
      const absEcho = clamp((ctx.embSim - 0.82) / 0.12);
      if (Array.isArray(ctx.threadEmbSims) && ctx.threadEmbSims.length >= 3) {
        const med = median(ctx.threadEmbSims);
        const relEcho = clamp((ctx.embSim - med - 0.015) / 0.065);
        f.echo_similarity = clamp(0.6 * absEcho + 0.4 * relEcho);
      } else {
        f.echo_similarity = absEcho;
      }
      simSource = 'embedding';
    } else if (parent) {
      const s = cosineBags(bag(contentWords(text)), bag(contentWords(parent.text)));
      f.echo_similarity = clamp((s - 0.15) / 0.5);
      simSource = 'lexical';
    } else {
      f.echo_similarity = 0;
    }

    const rw = [...new Set(contentWords(text))];
    if (parent && rw.length >= 4) {
      const pw = new Set(contentWords(parent.text));
      f.lexical_overlap = clamp(rw.filter((w) => pw.has(w)).length / rw.length / 0.6);
    } else f.lexical_overlap = 0;

    f.sycophantic_opener = EN_OPENER.test(text) || CJK_OPENER.test(text) ? 1 : 0;

    const slang = EN_SLANG.test(text) || CJK_SLANG.test(text);
    let tidy = 0;
    if (!slang && text.length) {
      if (cjkCount >= 6) {
        const endPunct = /[。！？.!?…]["'”」』)）]?\s*(\p{Extended_Pictographic}|️|‍|\s)*$/u.test(text);
        const innerPunct = /[，、；：,]/.test(text);
        if (endPunct && innerPunct) tidy += 0.35;
        if (text.length >= 20 && text.length <= 180) tidy += 0.3;
        if (/—|–|——|不是[^，。！？]{1,20}[，,]?而是|不仅是?[^，。！？]{1,20}[，,]?更是?/u.test(text)) tidy += 0.35;
      } else {
        const capStart = /^[\p{Lu}\p{N}"'“]/u.test(text);
        const endPunct = /[.!?…]["'”)]?\s*(\p{Extended_Pictographic}|️|‍|\s)*$/u.test(text);
        if (capStart && endPunct) tidy += 0.35;
        if (words.length >= 12 && words.length <= 70) tidy += 0.3;
        if (/—|–/.test(text)) tidy += 0.35;
      }
    }
    f.tidy_structure = clamp(tidy);

    let tail = 0;
    if (EMOJI_TAIL.test(text)) tail += 0.6;
    if ((reply.hashtagCount || 0) > 0 || /#\w+\s*$/.test(text)) tail += 0.4;
    f.emoji_hashtag_tail = clamp(tail);

    const days = author && author.createdAt ? Math.max((now - author.createdAt) / DAY, 0.5) : null;
    f.new_account = days === null ? 0 : days < 30 ? 1 : clamp(1 - Math.log(days / 30) / Math.log(24));

    const fol = author ? author.followers : null;
    f.low_followers = fol === null || fol === undefined ? 0 : clamp(1 - Math.log10(fol + 1) / 3);

    f.blue_low_followers = author && author.blue && !author.verifiedType && fol !== null
      ? (fol < 500 ? 1 : fol < 2000 ? 0.5 : 0) : 0;

    f.follow_ratio = author && author.following !== null && fol !== null
      ? clamp((author.following / (fol + 1) - 1) / 9) : 0;

    f.high_volume = author && author.statuses !== null && days !== null
      ? clamp(Math.log10(Math.max(author.statuses / Math.max(days, 1), 1)) / 2) : 0;

    if (parent && typeof reply.createdAt === 'number' && typeof parent.createdAt === 'number') {
      const dt = (reply.createdAt - parent.createdAt) / 1000;
      f.reply_speed = dt < 0 ? 0 : dt <= 60 ? 1 : clamp(1 - Math.log(dt / 60) / Math.log(30));
    } else f.reply_speed = 0;

    let dp = 0;
    if (author) {
      if (author.defaultImage) dp += 0.5;
      if (!author.description || !author.description.trim()) dp += 0.3;
      if (/\d{5,}$/.test(author.screenName || '')) dp += 0.2;
    }
    f.default_profile = clamp(dp);

    let ss = 0;
    for (const o of ctx.authorOtherTexts || []) ss = Math.max(ss, templateSimilarity(text, o));
    f.self_similarity = clamp((ss - 0.35) / 0.45);

    // Peer reply clone similarity in the same thread (top-3 mean E5 cosine).
    // Guarded on non-trivial length so short reactions ("Thanks!", "哈哈") are not flagged.
    if (parent && Array.isArray(ctx.peerEmbSims) && ctx.peerEmbSims.length >= 2 && (words.length >= 5 || cjkCount >= 8)) {
      const sorted = ctx.peerEmbSims.slice().sort((a, b) => b - a);
      const k = Math.min(3, sorted.length);
      let top = 0;
      for (let i = 0; i < k; i++) top += sorted[i];
      f.thread_clone_similarity = clamp((top / k - 0.845) / 0.085);
    } else {
      f.thread_clone_similarity = 0;
    }

    f.text_model = typeof ctx.textModel === 'number' ? clamp(ctx.textModel) : 0;

    return { features: f, simSource };
  }


  function score(features, weights) {
    const w = weights || DEFAULT_WEIGHTS;
    let z = w.bias || 0;
    const contrib = [];
    for (const k of FEATURES) {
      const c = (w[k] || 0) * (features[k] || 0);
      z += c;
      if (c) contrib.push([k, c]);
    }
    contrib.sort((a, b) => b[1] - a[1]);
    return { p: sigmoid(z), z, contrib };
  }

  // Tweets we never mark. opts.posts: score original posts too.
  // opts.viewerId: the signed-in account (its own posts are never marked).
  function isExempt(reply, parent, author, opts) {
    opts = opts || {};
    if (!reply.inReplyToId && !opts.posts) return true;       // not a reply
    if (opts.viewerId && reply.authorId === opts.viewerId) return true; // your own tweet
    if (/^RT @\w+:/.test(reply.text || '')) return true;      // retweet wrapper
    if (author && author.youFollow) return true;               // you follow them
    if (author && author.verifiedType) return true;            // org / gov badge
    if (parent && parent.authorId && parent.authorId === reply.authorId) return true; // thread by OP
    return false;
  }

  // L2-regularised logistic regression, full-batch gradient descent.
  // samples: [{ x: {feature: value}, y: 0|1 }]
  // opts.prior: start from these weights and pull toward them (not toward 0).
  function fit(samples, opts) {
    opts = opts || {};
    const lambda = opts.lambda !== undefined ? opts.lambda : 0.02;
    const iters = opts.iters || 3000;
    const lr = opts.lr || 0.5;
    const n = samples.length;
    if (!n) return Object.assign({}, DEFAULT_WEIGHTS);
    const pos = samples.filter((s) => s.y === 1).length;
    const cw1 = opts.balanced && pos ? n / (2 * pos) : 1;
    const cw0 = opts.balanced && (n - pos) ? n / (2 * (n - pos)) : 1;
    const prior = opts.prior || null;
    const biasLambda = opts.biasLambda !== undefined ? opts.biasLambda : (prior ? lambda * 0.25 : 0);
    const w = {};
    for (const k of FEATURES) w[k] = prior ? (prior[k] || 0) : 0;
    w.bias = prior ? (prior.bias || 0) : Math.log((pos + 1) / (n - pos + 1));
    for (let it = 0; it < iters; it++) {
      const g = { bias: 0 };
      for (const k of FEATURES) g[k] = 0;
      for (const s of samples) {
        const err = (score(s.x, w).p - s.y) * (s.y ? cw1 : cw0);
        g.bias += err;
        for (const k of FEATURES) g[k] += err * (s.x[k] || 0);
      }
      w.bias -= lr * (g.bias / n + (prior && biasLambda ? biasLambda * (w.bias - (prior.bias || 0)) : 0));
      for (const k of FEATURES) w[k] -= lr * (g[k] / n + lambda * (w[k] - (prior ? (prior[k] || 0) : 0)));
    }
    return w;
  }

  function auc(pairs) {
    // pairs: [[p, y]]; rank-based (Mann-Whitney), ties count half.
    const P = pairs.filter((q) => q[1] === 1).length;
    const N = pairs.length - P;
    if (!P || !N) return null;
    const sorted = pairs.slice().sort((a, b) => a[0] - b[0]);
    let rankSum = 0;
    for (let i = 0; i < sorted.length;) {
      let j = i;
      while (j < sorted.length && sorted[j][0] === sorted[i][0]) j++;
      const avg = (i + j + 1) / 2;
      for (let k = i; k < j; k++) if (sorted[k][1] === 1) rankSum += avg;
      i = j;
    }
    return (rankSum - P * (P + 1) / 2) / (P * N);
  }

  function metricsFromPairs(pairs, threshold) {
    let tp = 0, fp = 0, fn = 0, tn = 0;
    for (const [p, y] of pairs) {
      const pred = p >= threshold ? 1 : 0;
      if (pred && y) tp++; else if (pred && !y) fp++; else if (!pred && y) fn++; else tn++;
    }
    const precision = tp + fp ? tp / (tp + fp) : null;
    const recall = tp + fn ? tp / (tp + fn) : null;
    const f1 = precision && recall ? 2 * precision * recall / (precision + recall) : null;
    return { n: pairs.length, tp, fp, fn, tn, precision, recall, f1, auc: auc(pairs) };
  }

  function metrics(samples, weights, threshold) {
    return metricsFromPairs(samples.map((s) => [score(s.x, weights).p, s.y]), threshold === undefined ? 0.6 : threshold);
  }

  // k-fold cross-validation: honest estimate of what fitting would give.
  function crossValidate(samples, threshold, k, opts) {
    k = k || 5;
    let seed = 12345;
    const rnd = () => ((seed = (seed * 1103515245 + 12345) & 0x7fffffff) / 0x7fffffff);
    const idx = samples.map((_, i) => i).sort(() => rnd() - 0.5);
    const pairs = [];
    for (let f = 0; f < k; f++) {
      const test = idx.filter((_, i) => i % k === f).map((i) => samples[i]);
      const train = idx.filter((_, i) => i % k !== f).map((i) => samples[i]);
      if (!test.length || !train.length) continue;
      const w = fit(train, opts);
      for (const s of test) pairs.push([score(s.x, w).p, s.y]);
    }
    return metricsFromPairs(pairs, threshold === undefined ? 0.6 : threshold);
  }

  const api = {
    FEATURES, DEFAULT_WEIGHTS, DEFAULT_POST_WEIGHTS, kindOf, computeFeatures, headScore, score, isExempt, fit, metrics, crossValidate, auc,
    cosineVec, templateSimilarity, tokens, contentWords, clean,
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.XBF = api;
})(typeof window !== 'undefined' ? window : globalThis);
