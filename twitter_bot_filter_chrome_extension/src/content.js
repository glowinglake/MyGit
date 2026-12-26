// Isolated world. Gets records from hook.js, scores replies with the bundled
// epoch-2 E5 cross-encoder, marks bots (grey background, or collapse / remove),
// adds an xbf button to X's action bar, and sends labels to the service worker
// (IndexedDB in the extension origin).
(() => {
  'use strict';
  const F = window.XBF;
  const C = window.XBFCal;
  const VERSION = chrome.runtime.getManifest().version;
  const CE_MODEL = 'e5-cross-encoder-v2-192-epoch2';
  const CE_MAX_LEN = 192;
  const tweets = new Map();
  const users = new Map();
  const domTweets = new Map();    // DOM fallback for X's new Tailwind/SW frontend when GraphQL isn't intercepted
  const domUsers = new Map();
  const ce = new Map();           // reply tweetId -> direct p(bot) from the cross-encoder
  const ceWanted = new Set();
  const ceInFlight = new Set();
  const seenAncestors = new Set(); // non-reply ancestor ids above the focal post
  const revealed = new Set();
  const scoreCache = new Map();
  const labelCache = new Map();    // tweetId -> 'bot' | 'human' | 'unsure' | null (none)
  const labelWanted = new Set();
  const askedAt = new Map();       // tweetId -> score when a random prompt was shown
  let ceBroken = 0;
  let ceRetryAt = 0;
  let ceRetryTimer = null;

  // mode: 'highlight' (grey background, default), 'dim', 'collapse' or 'remove'.
  const DEFAULTS = { enabled: true, threshold: 0.5, mode: 'highlight', askRandom: true, randomRate: 0.03 };
  // Old settings (no uiVersion) have mode 'collapse' as the old default: move them to 'highlight' once.
  function normSettings(s) {
    const o = Object.assign({}, DEFAULTS, s || {});
    if (!(o.uiVersion >= 2)) { if (o.mode === 'collapse') o.mode = 'highlight'; o.uiVersion = 2; }
    return o;
  }
  let settings = Object.assign({}, DEFAULTS);
  let customCalibrator = null;
  // The signed-in account (X's "twid" cookie, "u=<id>"): its own posts are never marked.
  function viewerId() {
    const m = document.cookie.match(/(?:^|;\s*)twid=(?:u%3D|u=|"u=)(\d+)/);
    return m ? m[1] : null;
  }

  function applyStored(s) {
    if ('settings' in s) settings = normSettings(s.settings);
    if ('customCalibrator' in s) customCalibrator = (C && C.isValid(s.customCalibrator)) ? s.customCalibrator : null;
  }
  (async () => {
    try {
      const s = await chrome.storage.local.get(['settings', 'customCalibrator']);
      applyStored({ settings: s.settings, customCalibrator: s.customCalibrator });
      rescoreAll();
    } catch (e) { /* extension context may be reloading */ }
  })();
  chrome.storage.onChanged.addListener((ch, area) => {
    if (area !== 'local') return;
    const s = {};
    if (ch.settings) s.settings = ch.settings.newValue;
    if (ch.customCalibrator) s.customCalibrator = ch.customCalibrator.newValue;
    if (!('settings' in s) && !('customCalibrator' in s)) return;
    applyStored(s);
    ceBroken = 0;
    ceRetryAt = 0;
    rescoreAll();
  });

  function isLiveContext() { return !!(chrome.runtime && chrome.runtime.id); }

  function getTweet(id) { return tweets.get(id) || domTweets.get(id) || null; }
  function getUser(id) { return users.get(id) || domUsers.get(id) || null; }

  function resolveParent(t) {
    if (!t || !t.inReplyToId) return null;
    const direct = getTweet(t.inReplyToId);
    if (direct) return direct;
    if (t.conversationId && t.conversationId !== t.id) {
      const conv = getTweet(t.conversationId);
      if (conv) return Object.assign({}, conv, { createdAt: null });
    }
    return null;
  }

  // ---- records from the page ----
  window.addEventListener('message', (ev) => {
    if (ev.source !== window || !ev.data || ev.data.__xbf !== 'records') return;
    for (const u of ev.data.users || []) users.set(u.id, Object.assign(users.get(u.id) || {}, u));
    for (const t of ev.data.tweets || []) {
      tweets.set(t.id, t);
    }
    scoreCache.clear();
    scheduleScan();
  });

  // ---- cross-encoder scores via service worker -> offscreen document ----
  const CE_BATCH = 4;
  let ceTimer = null;
  let ceRunning = false;
  function wantCE(id) {
    if (ce.has(id) || ceWanted.has(id) || ceInFlight.has(id)) return;
    if (ceBroken >= 3) {
      if (Date.now() < ceRetryAt) return;
      ceBroken = 0;
    }
    ceWanted.add(id);
    if (!ceTimer && !ceRunning) ceTimer = setTimeout(flushCE, 60);
  }
  async function flushCE() {
    ceTimer = null;
    if (ceRunning) return;
    if (!isLiveContext()) { mo.disconnect(); return; }
    // Score currently visible replies first so on-screen badges appear right away.
    const visible = new Set();
    const vh = window.innerHeight || 900;
    for (const a of tweetArticles()) {
      const id = a.dataset.xbfId || articleId(a);
      if (!id || !ceWanted.has(id)) continue;
      const r = a.getBoundingClientRect();
      if (r.bottom >= -200 && r.top <= vh + 200) visible.add(id);
    }
    const ordered = [...ceWanted].sort((a, b) => (visible.has(b) ? 1 : 0) - (visible.has(a) ? 1 : 0));
    const ids = [], posts = [], replies = [];
    for (const id of ordered) {
      if (ce.has(id) || ceInFlight.has(id)) { ceWanted.delete(id); continue; }
      if (ids.length >= CE_BATCH) break;
      const t = getTweet(id);
      const p = t && F.kindOf(t) === 'reply' ? resolveParent(t) : null;
      if (!p || !p.text) { ceWanted.delete(id); continue; }
      ceWanted.delete(id);
      ceInFlight.add(id);
      ids.push(id); posts.push(p.text); replies.push(t.text || '');
    }
    if (!ids.length) return;
    ceRunning = true;
    try {
      const r = await chrome.runtime.sendMessage({ type: 'xbf-cross-score', posts, replies });
      if (!r || r.error || !Array.isArray(r.probs) || r.probs.length !== ids.length) {
        throw new Error((r && r.error) || 'bad cross-encoder response');
      }
      ids.forEach((id, i) => { ce.set(id, r.probs[i]); ceInFlight.delete(id); });
      ceBroken = 0;
      ceRetryAt = 0;
      if (ceRetryTimer) { clearTimeout(ceRetryTimer); ceRetryTimer = null; }
      scoreCache.clear();
      scheduleScan();
    } catch (e) {
      ceBroken++;
      ids.forEach((id) => ceInFlight.delete(id));
      console.warn('[xbf] cross-encoder error' + (ceBroken >= 3 ? ' (paused 30s):' : ':'), e && e.message);
      if (ceBroken >= 3) {
        ceRetryAt = Date.now() + 30000;
      }
      if (!ceRetryTimer) {
        ceRetryTimer = setTimeout(() => {
          ceRetryTimer = null;
          if (ceBroken >= 3) { ceBroken = 0; ceRetryAt = 0; }
          scoreCache.clear();
          scheduleScan();
        }, ceBroken >= 3 ? 30000 : 1500);
      }
    } finally {
      ceRunning = false;
    }
    if (ceWanted.size && ceBroken < 3 && !ceTimer) ceTimer = setTimeout(flushCE, 10);
  }

  // ---- labels (stored by the service worker) ----
  let labelTimer = null;
  function wantLabel(id) {
    if (labelCache.has(id) || labelWanted.has(id)) return;
    labelWanted.add(id);
    if (!labelTimer) labelTimer = setTimeout(flushLabels, 100);
  }
  async function flushLabels() {
    labelTimer = null;
    const ids = [...labelWanted];
    labelWanted.clear();
    try {
      const r = await chrome.runtime.sendMessage({ type: 'xbf-label-get', ids });
      const got = (r && r.labels) || {};
      ids.forEach((id) => labelCache.set(id, got[id] || null));
      scheduleScan();
    } catch (e) {
      ids.forEach((id) => labelCache.set(id, null));
    }
  }

  // Uniform random sample of scored replies (by tweet id), for an honest test set.
  function isRandomPick(id) {
    if (!settings.askRandom) return false;
    let h = 2166136261;
    for (let i = 0; i < id.length; i++) { h ^= id.charCodeAt(i); h = Math.imul(h, 16777619); }
    return (h >>> 0) / 4294967296 < settings.randomRate;
  }

  function authorOtherTexts(reply) {
    if (!reply || !reply.authorId) return [];
    const out = [];
    for (const t of tweets.values()) {
      if (t.authorId === reply.authorId && t.id !== reply.id &&
          (!reply.inReplyToId || t.inReplyToId !== reply.inReplyToId) && t.text) {
        out.push(t.text);
        if (out.length >= 20) break;
      }
    }
    return out;
  }

  // ---- scoring ----
  // Replies only. By default, uses the direct E5 cross-encoder p(bot). When the
  // user applies a retrained calibrator in Settings, applies it on top of the
  // cross-encoder log-odds + auxiliary features.
  function scoreTweet(id) {
    if (scoreCache.has(id)) return scoreCache.get(id);
    const reply = getTweet(id);
    let res = null;
    if (reply && F.kindOf(reply) === 'reply') {
      const parent = resolveParent(reply);
      const author = getUser(reply.authorId);
      if (parent && parent.text && !F.isExempt(reply, parent, author, { viewerId: viewerId() })) {
        wantCE(id);
        if (ce.has(id)) {
          const rawP = ce.get(id);
          const calibrated = !!(C && C.isValid(customCalibrator));
          const p = calibrated
            ? C.apply(rawP, reply, parent, author, customCalibrator, { now: Date.now(), authorOtherTexts: authorOtherTexts(reply) })
            : rawP;
          res = { p, rawP, calibrated, author, parent, kind: 'reply' };
        }
      }
    }
    scoreCache.set(id, res);
    return res;
  }

  function rescoreAll() { scoreCache.clear(); scheduleScan(); }

  // ---- DOM ----
  let scanTimer = null;
  function scheduleScan() { if (!scanTimer) scanTimer = setTimeout(scan, 80); }
  function topArticle(node) {
    let cur = node && node.closest ? node.closest('article') : null;
    while (cur && cur.parentElement && cur.parentElement.closest('article')) {
      cur = cur.parentElement.closest('article');
    }
    return cur;
  }
  function tweetArticles() {
    const legacy = document.querySelectorAll('article[data-testid="tweet"]');
    if (legacy.length) return [...legacy];
    return [...document.querySelectorAll('article')].filter((a) => !a.parentElement || !a.parentElement.closest('article'));
  }

  function articleText(article) {
    const legacy = [...article.querySelectorAll('[data-testid="tweetText"]')].filter((el) => el.closest('article') === article);
    if (legacy.length) return legacy.map((el) => el.innerText.trim()).filter(Boolean).join('\n');
    const langEls = [...article.querySelectorAll('[lang][dir="auto"]')].filter((el) => el.closest('article') === article && !el.closest('button'));
    if (langEls.length) return langEls.map((el) => el.innerText.trim()).filter(Boolean).join('\n');
    // Fallback for tweets without a lang attribute (emojis, numbers, links, short text)
    const dirEls = [...article.querySelectorAll('div[dir="auto"]')].filter((el) => {
      if (el.closest('article') !== article) return false;
      if (el.closest('a, button, [role="button"], [role="link"]')) return false;
      const cls = typeof el.className === 'string' ? el.className : '';
      if (/\bfont-(?:semibold|bold|medium)\b/.test(cls)) return false;
      const t = el.innerText.trim();
      if (!t || /^@[A-Za-z0-9_]+$/.test(t)) return false;
      return true;
    });
    const leafDirEls = dirEls.filter((el) => !dirEls.some((other) => other !== el && el.contains(other)));
    if (leafDirEls.length) return leafDirEls.map((el) => el.innerText.trim()).filter(Boolean).join('\n');
    return '';
  }

  function articleHandle(article) {
    for (const a of article.querySelectorAll('a[href*="/status/"]')) {
      const nestedArt = a.closest('article');
      if (nestedArt && nestedArt !== article) continue;
      const m = (a.getAttribute('href') || '').match(/^\/([^/]+)\/status\/\d+/);
      if (m && m[1] !== 'i') return m[1];
    }
    for (const a of article.querySelectorAll('a[href^="/"]')) {
      const nestedArt = a.closest('article');
      if (nestedArt && nestedArt !== article) continue;
      const m = (a.getAttribute('href') || '').match(/^\/([A-Za-z0-9_]{1,15})(?:[?#]|$)/);
      if (m && !/^(home|explore|notifications|messages|search|settings|compose|i|intent|hashtag)$/i.test(m[1])) return m[1];
    }
    return '';
  }

  // Fallback when X's new Tailwind/Service-Worker frontend loads a /status/<id>
  // thread without passing TweetDetail through window.fetch/XHR.
  function syncDomTweets(articles) {
    const um = location.pathname.match(/^\/([^/]+)\/status\/(\d+)/);
    if (!um || !articles.length) return;
    const focalHandle = um[1];
    const focalId = um[2];
    let focalIdx = articles.findIndex((a) => articleId(a) === focalId);
    if (focalIdx < 0) {
      focalIdx = articles.findIndex((a) => !!a.querySelector(`a[href*="/status/${focalId}"]`));
    }
    if (focalIdx < 0 && !getTweet(focalId)) {
      const h0 = articleHandle(articles[0]);
      if (h0 && h0.toLowerCase() === focalHandle.toLowerCase()) focalIdx = 0;
    }

    let changed = false;
    if (focalIdx >= 0) {
      for (let i = 0; i < focalIdx; i++) {
        const aid = articleId(articles[i]);
        if (aid) seenAncestors.add(aid);
      }
      const focalArt = articles[focalIdx];
      let focalText = articleText(focalArt);
      if (!focalText) {
        const quoteArt = focalArt.querySelector('article');
        if (quoteArt) focalText = articleText(quoteArt);
      }
      const focalAuthorId = 'dom:' + focalHandle.toLowerCase();
      if (focalText && !tweets.has(focalId)) {
        const prev = domTweets.get(focalId);
        if (!prev || prev.text !== focalText) {
          domTweets.set(focalId, {
            id: focalId, text: focalText, authorId: focalAuthorId,
            createdAt: null, inReplyToId: null, inReplyToUserId: null, conversationId: focalId,
          });
          domUsers.set(focalAuthorId, { id: focalAuthorId, screenName: focalHandle, youFollow: false, verifiedType: null });
          changed = true;
        }
      }
    } else if (!getTweet(focalId)) {
      // Focal post hasn't been seen yet (neither in DOM nor cache).
      return;
    }

    // When the user scrolls down and X virtualizes the focal post out of the
    // DOM (focalIdx < 0), keep scoring mounted replies using the cached focal post.
    const startIdx = focalIdx >= 0 ? focalIdx + 1 : 0;
    for (let i = startIdx; i < articles.length; i++) {
      const art = articles[i];
      const id = articleId(art);
      if (!id || id === focalId || seenAncestors.has(id) || tweets.has(id)) continue;
      const text = articleText(art);
      if (!text) continue;
      const handle = articleHandle(art);
      const authorId = handle ? 'dom:' + handle.toLowerCase() : 'dom:' + id;
      const prev = domTweets.get(id);
      if (!prev || prev.text !== text || prev.inReplyToId !== focalId) {
        domTweets.set(id, {
          id, text, authorId,
          createdAt: null, inReplyToId: focalId, inReplyToUserId: null, conversationId: focalId,
        });
        if (handle) domUsers.set(authorId, { id: authorId, screenName: handle, youFollow: false, verifiedType: null });
        changed = true;
      }
    }
    if (changed) scoreCache.clear();
  }

  function scan() {
    scanTimer = null;
    if (!isLiveContext()) { mo.disconnect(); return; }
    const articles = tweetArticles();
    syncDomTweets(articles);
    articles.forEach(processArticle);
  }

  function articleId(article) {
    let directFallback = null;
    let quoteFallback = null;
    for (const a of article.querySelectorAll('a[href*="/status/"]')) {
      const href = a.getAttribute('href') || '';
      const m = href.match(/\/status\/(\d+)(?:\/|$|\?|#)/);
      if (!m) continue;
      // Avoid picking an embedded quote-tweet's link/timestamp.
      const nestedArt = a.closest('article');
      const roleLink = a.closest('[role="link"]');
      const inQuote = (nestedArt && nestedArt !== article) || a.closest('[data-testid="quoteTweet"]') || (roleLink && roleLink !== a);
      const isExactStatus = /\/status\/\d+(?:[?#]|$)/.test(href);
      if (a.querySelector('time')) {
        if (!inQuote) return m[1];
        if (!quoteFallback) quoteFallback = m[1];
      } else if (!inQuote && isExactStatus && !directFallback) {
        directFallback = m[1];
      }
    }
    return directFallback || quoteFallback;
  }

  // X's own action bar (reply, repost, like, ...). The xbf button goes at its end.
  function actionBar(article) {
    const r = article.querySelector('[data-testid="reply"]');
    const g = r && r.closest('[role="group"]');
    if (g && article.contains(g) && g.closest('article') === article) return g;
    const all = [...article.querySelectorAll('[role="group"]')].filter((el) => el.closest('article') === article);
    return all.length ? all[all.length - 1] : null;
  }

  function reset(article) {
    article.querySelectorAll('.xbf-bar, .xbf-act').forEach((n) => n.remove());
    if (menuFor === article.dataset.xbfId) closeMenu();
    delete article.dataset.xbfState;
    delete article.dataset.xbfScore;
    delete article.dataset.xbfSim;
  }

  function guard(node) {
    for (const ev of ['click', 'mousedown', 'mouseup', 'pointerdown', 'pointerup']) {
      node.addEventListener(ev, (e) => { e.stopPropagation(); if (ev === 'click') e.preventDefault(); });
    }
  }

  function processArticle(article) {
    const id = articleId(article);
    if ((article.dataset.xbfId || '') !== (id || '')) reset(article);
    article.dataset.xbfId = id || '';
    if (!id) return;
    const r = scoreTweet(id);
    if (!r || !settings.enabled) { reset(article); return; }
    wantLabel(id);
    const lab = labelCache.get(id) || null;
    const isBot = lab === 'bot' || (lab !== 'human' && r.p >= settings.threshold);
    article.dataset.xbfScore = r.p.toFixed(3);
    article.dataset.xbfSim = r.calibrated ? 'cross-encoder+calibrator' : 'cross-encoder';
    // States: ask (random check), flagged (grey background), collapsed / shown
    // (collapse mode), removed, plain (scored, not a bot).
    // Random checks come first and cover flagged replies too, so the sample stays uniform.
    let state = 'plain';
    if (labelCache.has(id) && !lab && isRandomPick(id)) state = 'ask';
    else if (isBot) {
      if (settings.mode === 'collapse') state = revealed.has(id) ? 'shown' : 'collapsed';
      else if (settings.mode === 'remove') state = 'removed';
      else if (settings.mode === 'dim') state = 'dimmed';
      else state = 'flagged';
    }
    if (state === 'ask' && !askedAt.has(id)) askedAt.set(id, r.p);
    if (state === 'plain') delete article.dataset.xbfState; else article.dataset.xbfState = state;
    renderCollapsedBar(article, r, state, lab);
    renderButton(article, id, r, state, lab);
    if (menuFor === id) renderMenu(id);
  }

  const LAB_TEXT = { bot: 'You marked: bot', human: 'You marked: not a bot', unsure: 'You marked: unsure' };
  const KEYS_HINT = 'Keys: Alt+B bot, Alt+N not a bot, Alt+U unsure (mouse over the reply).';

  function el(tag, cls, text) {
    const e = document.createElement(tag);
    if (cls) e.className = cls;
    if (text !== undefined) e.textContent = text;
    return e;
  }

  // Collapse mode only: one line in place of the hidden reply.
  function renderCollapsedBar(article, r, state, lab) {
    let bar = article.querySelector(':scope > .xbf-bar');
    if (state !== 'collapsed') { if (bar) bar.remove(); return; }
    if (!bar) {
      bar = el('div', 'xbf-bar');
      bar.setAttribute('role', 'note');
      guard(bar);
      bar.addEventListener('click', (e) => {
        const b = e.target.closest('button');
        if (b) onAction(b.dataset.act, article.dataset.xbfId);
      });
      article.prepend(bar);
    }
    const pct = Math.round(r.p * 100);
    const who = r.author && r.author.screenName ? '@' + r.author.screenName : '';
    const msg = (lab ? LAB_TEXT[lab] : `Likely LLM ${r.kind === 'post' ? 'bot post' : 'reply bot'} · ${pct}%`) + (who ? ' · ' + who : '');
    if (bar.dataset.key === msg) return;
    bar.dataset.key = msg;
    bar.textContent = '';
    bar.append(el('span', 'xbf-msg', msg));
    const b = el('button', 'xbf-btn', 'Show');
    b.type = 'button';
    b.dataset.act = 'show';
    bar.append(b);
  }

  const ICON = '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M12 2a1.5 1.5 0 0 1 1 2.6V6h4a3 3 0 0 1 3 3v8a3 3 0 0 1-3 3H7a3 3 0 0 1-3-3V9a3 3 0 0 1 3-3h4V4.6A1.5 1.5 0 0 1 12 2zM7 8a1 1 0 0 0-1 1v8a1 1 0 0 0 1 1h10a1 1 0 0 0 1-1V9a1 1 0 0 0-1-1H7zm2.5 3a1.5 1.5 0 1 1 0 3 1.5 1.5 0 0 1 0-3zm5 0a1.5 1.5 0 1 1 0 3 1.5 1.5 0 0 1 0-3zM1 11h1v4H1v-4zm21 0h1v4h-1v-4z"/></svg>';

  // The xbf button in X's action bar. It opens the menu with score, signals and labels.
  function renderButton(article, id, r, state, lab) {
    const group = actionBar(article);
    let wrap = article.querySelector('.xbf-act');
    if (state === 'removed' || state === 'collapsed') { if (wrap) wrap.remove(); return; }
    // Fallback if X changes its action bar: put the button at the top of the reply.
    const host = group || article;
    if (!wrap || wrap.parentElement !== host) {
      if (wrap) wrap.remove();
      wrap = el('div', 'xbf-act');
      const b = el('button', 'xbf-actbtn');
      b.type = 'button';
      b.innerHTML = ICON + '<span class="xbf-pct"></span>';
      guard(wrap);
      b.addEventListener('click', () => toggleMenu(article.dataset.xbfId, b));
      wrap.append(b);
      if (group) group.append(wrap); else { wrap.classList.add('xbf-act-top'); article.prepend(wrap); }
    }
    const b = wrap.firstChild;
    const pct = Math.round(r.p * 100);
    b.dataset.state = state;
    b.dataset.label = lab || '';
    const txt = state === 'ask' ? '?' : pct + '%';
    const pctEl = b.querySelector('.xbf-pct');
    if (pctEl.textContent !== txt) pctEl.textContent = txt;
    const tip = state === 'ask' ? 'Random check: is this a bot?' : `Bot score ${pct}%` + (lab ? ' · ' + LAB_TEXT[lab] : '');
    if (b.title !== tip) { b.title = tip; b.setAttribute('aria-label', 'Bot filter: ' + tip); }
  }

  // ---- menu (one popover for the page) ----
  let menu = null;
  let menuFor = null;
  let menuAnchor = null;
  function closeMenu() {
    if (menu) menu.remove();
    menu = null; menuFor = null; menuAnchor = null;
  }
  function toggleMenu(id, anchor) {
    if (menuFor === id) { closeMenu(); return; }
    closeMenu();
    menuFor = id;
    menuAnchor = anchor;
    menu = el('div', 'xbf-menu');
    menu.setAttribute('role', 'dialog');
    menu.setAttribute('aria-label', 'Bot filter');
    menu.dataset.theme = pageIsDark() ? 'dark' : 'light';
    guard(menu);
    menu.addEventListener('click', (e) => {
      const b = e.target.closest('button');
      if (b && menuFor) onAction(b.dataset.act, menuFor);
    });
    document.body.append(menu);
    renderMenu(id);
  }
  // X has its own light / dim / dark themes; read the page background.
  function pageIsDark() {
    const m = getComputedStyle(document.body).backgroundColor.match(/\d+(\.\d+)?/g);
    if (!m || m.length < 3 || (m.length > 3 && Number(m[3]) === 0)) return matchMedia('(prefers-color-scheme: dark)').matches;
    return 0.299 * m[0] + 0.587 * m[1] + 0.114 * m[2] < 128;
  }
  function renderMenu(id) {
    if (!menu || menuFor !== id) return;
    const r = scoreTweet(id);
    if (!r || !menuAnchor || !menuAnchor.isConnected) { closeMenu(); return; }
    const lab = labelCache.get(id) || null;
    const art = menuAnchor.closest('article');
    const state = (art && art.dataset.xbfState) || 'plain';
    const pct = Math.round(r.p * 100);
    const who = r.author && r.author.screenName ? '@' + r.author.screenName : '';
    const key = [state, pct, lab, who, r.calibrated ? 1 : 0, Math.round(r.rawP * 1000)].join('|');
    if (menu.dataset.key !== key) {
      menu.dataset.key = key;
      menu.textContent = '';
      if (state === 'ask') menu.append(el('div', 'xbf-m-ask', 'Random check: is this a bot?'));
      const flaggedLike = state === 'flagged' || state === 'shown' || state === 'dimmed';
      menu.append(el('div', 'xbf-m-title', `Bot score ${pct}%` + (flaggedLike ? (r.kind === 'post' ? ' · likely LLM bot post' : ' · likely LLM reply bot') : '')));
      if (who) menu.append(el('div', 'xbf-m-line', who));
      if (lab) menu.append(el('div', 'xbf-m-line', LAB_TEXT[lab]));
      const why = r.calibrated
        ? `E5 cross-encoder (retrained) · raw ${(r.rawP * 100).toFixed(1)}% → ${(r.p * 100).toFixed(1)}%`
        : `E5 cross-encoder · p(bot) = ${(r.p * 100).toFixed(1)}% · reply + parent post`;
      menu.append(el('div', 'xbf-m-why', why));
      const btns = el('div', 'xbf-btns');
      const add = (act, label) => {
        const b = el('button', 'xbf-btn', label);
        b.type = 'button';
        b.dataset.act = act;
        if (act === lab) { b.setAttribute('aria-pressed', 'true'); b.classList.add('xbf-on'); }
        btns.append(b);
      };
      add('bot', 'Bot');
      add('human', 'Not a bot');
      add('unsure', 'Unsure');
      if (state === 'shown') add('hide', 'Hide');
      menu.append(btns);
      menu.append(el('div', 'xbf-m-hint', KEYS_HINT));
    }
    placeMenu();
  }
  function placeMenu() {
    if (!menu || !menuAnchor) return;
    const a = menuAnchor.getBoundingClientRect();
    const w = menu.offsetWidth, h = menu.offsetHeight;
    let left = Math.min(Math.max(8, a.right - w), window.innerWidth - w - 8);
    let top = a.bottom + 6;
    if (top + h > window.innerHeight - 8 && a.top - h - 6 > 8) top = a.top - h - 6;
    menu.style.left = left + 'px';
    menu.style.top = top + 'px';
  }
  document.addEventListener('pointerdown', (e) => {
    if (menu && !menu.contains(e.target) && !(menuAnchor && menuAnchor.contains(e.target))) closeMenu();
  }, true);
  document.addEventListener('keydown', (e) => { if (e.key === 'Escape' && menu) closeMenu(); }, true);
  window.addEventListener('scroll', () => { if (menu) placeMenu(); }, true);
  window.addEventListener('resize', () => { if (menu) placeMenu(); });

  function buildRecord(id, label) {
    const r = scoreTweet(id);
    const t = getTweet(id);
    if (!t) return null;
    const parent = (r && r.parent) || getTweet(t.inReplyToId) || null;
    const author = getUser(t.authorId);
    const source = askedAt.has(id) ? 'random' : (r && r.p >= settings.threshold ? 'flagged' : 'bar');
    return {
      tweetId: id,
      history: [{ label, ts: Date.now(), source, score: r ? Number(r.p.toFixed(4)) : null }],
      sampled: source === 'random' ? 1 : 0,
      kind: F.kindOf(t),   // 'reply' or 'post'; the field "reply" holds the labeled tweet in both cases
      reply: t,
      parent,
      author,
      context: {
        score: r ? Number(r.p.toFixed(4)) : null,
        rawScore: r && typeof r.rawP === 'number' ? Number(r.rawP.toFixed(4)) : null,
        calibrated: !!(r && r.calibrated),
        threshold: settings.threshold,
        model: CE_MODEL,
        maxLength: CE_MAX_LEN,
        scorer: r && r.calibrated ? 'e5-cross-encoder+calibrator' : 'e5-cross-encoder',
        extVersion: VERSION,
        path: location.pathname,
      },
    };
  }

  async function onAction(act, id) {
    if (!id) return;
    if (act === 'show') revealed.add(id);
    else if (act === 'hide') revealed.delete(id);
    else if (act === 'bot' || act === 'human' || act === 'unsure') {
      const rec = buildRecord(id, act);
      if (!rec) return;
      labelCache.set(id, act);
      if (act === 'human') revealed.add(id); else if (act === 'bot') revealed.delete(id);
      closeMenu();
      try {
        const res = await chrome.runtime.sendMessage({ type: 'xbf-label-put', record: rec });
        if (!res || res.error) throw new Error((res && res.error) || 'no answer');
      } catch (e) {
        labelCache.delete(id);
        console.warn('[xbf] label not saved:', e && e.message);
      }
    }
    scheduleScan();
  }

  // ---- keyboard: Alt+B / Alt+N / Alt+U on the reply under the mouse ----
  let hovered = null;
  document.addEventListener('mouseover', (e) => {
    const a = e.target && e.target.closest && (e.target.closest('article[data-testid="tweet"]') || topArticle(e.target));
    hovered = a || null;
  }, true);
  document.addEventListener('keydown', (e) => {
    if (!e.altKey || e.ctrlKey || e.metaKey || e.repeat) return;
    const act = { KeyB: 'bot', KeyN: 'human', KeyU: 'unsure' }[e.code];
    if (!act || !hovered || !hovered.isConnected || !hovered.dataset.xbfScore) return;
    const t = e.target;
    if (t && (t.isContentEditable || /^(INPUT|TEXTAREA|SELECT)$/.test(t.tagName))) return;
    e.preventDefault();
    e.stopPropagation();
    onAction(act, hovered.dataset.xbfId);
  }, true);

  const mo = new MutationObserver(scheduleScan);
  mo.observe(document.documentElement, { childList: true, subtree: true });
})();
