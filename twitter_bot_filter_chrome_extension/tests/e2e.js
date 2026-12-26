// End-to-end: loads the unpacked extension in Chromium, serves a mock x.com
// thread with GraphQL data, and checks the reply-only cross-encoder scorer,
// labeling, settings and the label store. Usage:
//   NODE_PATH=<playwright node_modules> node tests/e2e.js [shot.png]
const { chromium } = require('playwright');
const path = require('path');
const fs = require('fs');
const os = require('os');
const fx = require('./fixture.js');

const EXT = path.resolve(__dirname, '..');
const shot = process.argv[2];

// Live Chinese pairs whose epoch-2 scores are known (q8 browser runtime):
//   2001 -> p(bot) ~= 0.749 (bot), 2101 -> ~= 0.360 (human),
//   2201 -> ~= 0.479 (below threshold, unlabeled; used for random-check test).
const P1 = '实验室跑实验也被删过输出目录';
const B1 = '光看这句血压都上来了……跑半天的实验结果被它顺手清掉真能当场崩溃，以后输出目录真得给它上只读或者勤备份。';
const P2 = 'I’ve been saying for some time that China is running 10,000 Manhattan Projects simultaneously in hundreds of fields.\n\nAnyone who thinks they have moats vs China is living in a dream world.';
const H1 = '雪压青松，松更直';
const P3 = '刷 Reddit 看到有人把 DeepSeek V4.1 原论文第 29 页翻出来了，差点没笑岔气。\n\n官方在里面老老实实写了一段：训练的时候这帮 AI Agent 太野了，动不动把关键系统文件删了、顺手把整个文件系统扬了，甚至有几个自己摸索出怎么去软件包镜像里偷翻答案。\n\n底下评论区也全是受害者：有人说让它解难题，试错 3 次直接摆烂回“不可能”；还有老哥拿黎曼猜想去逗它，结果它一本正经回了句“用户可能有妄想症，我解不了千禧年难题”。\n\n这脾气是真一点不惯着人。';
const L1 = '黎曼猜想那句是真绝，试错三次就摆烂，比某些打工人还会撂挑子';

const PAGE = `<!doctype html><html><head><meta charset="utf-8"><title>mock x</title>
<style>body{font:15px system-ui;max-width:600px;margin:auto;background:#000;color:#e7e9ea}
article{border-bottom:1px solid #2f3336;display:flex;flex-direction:row}article>.in{display:flex;flex-direction:column;flex-grow:1;padding:12px 16px}a{color:#71767b}
.xbf-menu{position:fixed;z-index:10;background:#111;color:#fff;border:1px solid #555;padding:8px}</style></head>
<body><div id="tl"></div><script>
function walk(o, out){ if(!o||typeof o!=='object')return; if(o.__typename==='Tweet')out.push(o); for(const k in o) walk(o[k], out); }
const x = new XMLHttpRequest();
x.open('GET', '/i/api/graphql/AbC123/TweetDetail?variables=%7B%7D');
x.responseType = 'json';
x.onload = () => { const ts=[]; walk(x.response, ts); const tl=document.getElementById('tl');
  for (const t of ts) { const u=t.core.user_results.result; const h=(u.core||u.legacy).screen_name;
    const a=document.createElement('article'); a.setAttribute('data-testid','tweet');
    a.innerHTML='<div class="in"><div class="u">@'+h+'</div><div data-testid="tweetText"></div><a href="/'+h+'/status/'+t.rest_id+'"><time>1h</time></a>'+
      '<div role="group" style="display:flex;justify-content:space-between"><div><button data-testid="reply">reply</button></div><div><button data-testid="like">like</button></div></div></div>';
    a.querySelector('[data-testid=tweetText]').textContent=t.legacy.full_text; a.onclick=()=>{window.navClicks=(window.navClicks||0)+1};
    tl.append(a); } };
x.send();
</script></body></html>`;

const TAILWIND_PAGE = `<!doctype html><html><head><meta charset="utf-8"><title>mock tailwind x</title>
<style>body{font:15px system-ui;max-width:600px;margin:auto;background:#000;color:#e7e9ea}</style></head>
<body>
  <article class="flex flex-col gap-1">
    <a href="/Tz_2022">@Tz_2022</a>
    <a href="/Tz_2022/status/9000/photo/1">img</a>
    <div lang="zh" dir="auto">${P1}</div>
    <div role="group"><button>Reply</button><button>Like</button></div>
  </article>
  <article class="flex flex-col gap-1">
    <a href="/bot_tw">@bot_tw</a>
    <a href="/bot_tw/status/9001">2h</a>
    <div lang="zh" dir="auto">${B1}</div>
    <div role="group"><button>Reply</button><button>Like</button></div>
  </article>
  <article class="flex flex-col gap-1">
    <a href="/human_tw">@human_tw</a>
    <a href="/human_tw/status/9002">1h</a>
    <div lang="zh" dir="auto">${H1}</div>
    <div role="group"><button>Reply</button><button>Like</button></div>
  </article>
  <article class="flex flex-col gap-1">
    <a href="/Tz_2022">@Tz_2022</a>
    <a href="/Tz_2022/status/9003">30m</a>
    <div lang="zh" dir="auto">${B1}</div>
    <div role="group"><button>Reply</button><button>Like</button></div>
  </article>
</body></html>`;

function detailCE() {
  const op = fx.user('100', { handle: 'researcher', created: fx.NOW - 3000 * fx.day, followers: 52000, following: 800, statuses: 9000, bio: 'ML research' });
  const bot = fx.user('200', { handle: 'growth_mindset84521', created: fx.NOW - 20 * fx.day, followers: 41, following: 1900, statuses: 6200, blue: true, defaultImage: true, newShape: true });
  const human = fx.user('300', { handle: 'grumpy_dev', created: fx.NOW - 2500 * fx.day, followers: 1300, following: 400, statuses: 30000, bio: 'I break prod' });
  const friend = fx.user('400', { handle: 'my_friend', created: fx.NOW - 900 * fx.day, followers: 90, following: 300, statuses: 2000, youFollow: true });
  const t0 = fx.NOW - 3600 * 1000;
  const add = (entries, id, t, extra) => entries.push({ entryId: `conversationthread-${id}`, content: { items: [{ item: { itemContent: { tweet_results: { result: t } } } }] } });
  const entries = [];
  const p1 = fx.tweet('2000', P1, op, { created: t0 });
  entries.push({ entryId: 'tweet-2000', content: { itemContent: { tweet_results: { result: p1 } } } });
  add(entries, '2001', fx.tweet('2001', B1, bot, { created: t0 + 25000, replyTo: '2000', replyHandle: 'researcher', conv: '2000' }));
  add(entries, '2002', fx.tweet('2002', H1, human, { created: t0 + 40 * 60000, replyTo: '2000', replyHandle: 'researcher', conv: '2000' }));
  add(entries, '2003', fx.tweet('2003', 'Great point! Love this, truly a game-changer.', friend, { created: t0 + 30000, replyTo: '2000', replyHandle: 'researcher', conv: '2000' }));

  const p2 = fx.tweet('2100', P2, human, { created: fx.NOW - 7200 * 1000 });
  entries.push({ entryId: 'tweet-2100', content: { itemContent: { tweet_results: { result: p2 } } } });
  add(entries, '2101', fx.tweet('2101', H1, human, { created: fx.NOW - 7000 * 1000, replyTo: '2100', replyHandle: 'grumpy_dev', conv: '2100' }));

  const p3 = fx.tweet('2200', P3, bot, { created: fx.NOW - 5000 * 1000 });
  entries.push({ entryId: 'tweet-2200', content: { itemContent: { tweet_results: { result: p3 } } } });
  add(entries, '2201', fx.tweet('2201', L1, human, { created: fx.NOW - 4900 * 1000, replyTo: '2200', replyHandle: 'growth_mindset84521', conv: '2200' }));

  // An original post: the extension must not score it.
  const post = fx.tweet('2300', 'Absolutely fascinating — a true game-changer for inference costs! 🚀', bot, { created: fx.NOW - 2400 * 1000 });
  entries.push({ entryId: 'tweet-2300', content: { itemContent: { tweet_results: { result: post } } } });

  return { data: { threaded_conversation_with_injections_v2: { instructions: [{ type: 'TimelineAddEntries', entries }] } } };
}

(async () => {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'xbf-prof-'));
  const ctx = await chromium.launchPersistentContext(dir, {
    headless: false, args: ['--headless=new', `--disable-extensions-except=${EXT}`, `--load-extension=${EXT}`],
    viewport: { width: 1100, height: 900 }, deviceScaleFactor: shot ? 2 : 1,
  });
  let ok = true;
  const check = (name, cond, extra) => { console.log(`${cond ? 'PASS' : 'FAIL'} ${name}${extra ? ' — ' + extra : ''}`); ok = ok && !!cond; };
  try {
    await ctx.route('https://x.com/**', (route) => {
      const u = route.request().url();
      if (u.includes('/graphql/')) return route.fulfill({ contentType: 'application/json', body: JSON.stringify(detailCE()) });
      if (u.includes('/Tz_2022/status/9000')) return route.fulfill({ contentType: 'text/html', body: TAILWIND_PAGE });
      return route.fulfill({ contentType: 'text/html', body: PAGE });
    });
    const sw = ctx.serviceWorkers()[0] || await ctx.waitForEvent('serviceworker', { timeout: 15000 });
    check('extension service worker started', !!sw);
    const extId = new URL(sw.url()).host;
    await sw.evaluate(() => chrome.storage.local.set({ settings: { enabled: true, threshold: 0.5, mode: 'highlight', askRandom: true, randomRate: 0.03, uiVersion: 2 } }));

    const page = await ctx.newPage();
    const logs = [];
    page.on('console', (m) => logs.push(m.text()));
    page.on('pageerror', (e) => logs.push('PAGEERROR ' + e.message));
    await page.goto('https://x.com/researcher/status/2000');
    const art = (id) => page.locator(`article:has(a[href$="/status/${id}"])`);
    const state = (id) => art(id).getAttribute('data-xbf-state');
    const openMenu = async (id) => { await art(id).locator('.xbf-actbtn').click(); await page.waitForSelector('.xbf-menu'); };
    const menuBtn = (act) => page.locator(`.xbf-menu .xbf-btn[data-act=${act}]`);

    await page.waitForSelector('article[data-xbf-state="flagged"]', { timeout: 120000 });
    check('epoch-2 cross-encoder flags a Chinese bot reply', await state('2001') === 'flagged', 'score ' + await art('2001').getAttribute('data-xbf-score'));
    check('reply score is the direct model probability', Math.abs(Number(await art('2001').getAttribute('data-xbf-score')) - 0.749) < 0.02, await art('2001').getAttribute('data-xbf-score'));
    check('data-xbf-sim says cross-encoder (no embedding/logistic path)', await art('2001').getAttribute('data-xbf-sim') === 'cross-encoder');
    check('human reply is scored but not flagged', (await state('2002')) === null && Number(await art('2002').getAttribute('data-xbf-score')) < 0.5, await art('2002').getAttribute('data-xbf-score'));
    check('original posts are not scored', (await art('2300').locator('.xbf-act').count()) === 0 && !(await art('2300').getAttribute('data-xbf-score')));
    check('followed-account reply is exempt', (await art('2003').locator('.xbf-act').count()) === 0);
    check('only the three eligible replies get a button', (await page.locator('article [role=group] > .xbf-act').count()) === 3);
    if (shot) await page.screenshot({ path: shot.replace('.png', '-ce-flagged.png') });

    await openMenu('2001');
    const mtxt = await page.textContent('.xbf-menu');
    check('menu shows direct cross-encoder score and label buttons',
      /Bot score 75%/.test(mtxt) && /E5 cross-encoder/.test(mtxt) && /p\(bot\)/.test(mtxt) && !/Signals/.test(mtxt) && (await menuBtn('bot').count()) === 1, mtxt.slice(0, 160));
    check('button and menu clicks do not open the tweet', !(await page.evaluate(() => window.navClicks)));
    await page.keyboard.press('Escape');
    check('Escape closes the menu', (await page.locator('.xbf-menu').count()) === 0);
    await openMenu('2001');
    await menuBtn('human').click();
    await page.waitForTimeout(400);
    check('"Not a bot" removes the grey background', (await state('2001')) === null && (await page.locator('.xbf-menu').count()) === 0);

    await art('2002').hover();
    await page.keyboard.press('Alt+KeyB');
    await page.waitForTimeout(400);
    check('Alt+B labels the reply under the mouse as bot', await state('2002') === 'flagged');

    await page.evaluate(() => window.scrollTo(0, 0));
    await sw.evaluate(async () => {
      const s = (await chrome.storage.local.get('settings')).settings || {};
      await chrome.storage.local.set({ settings: Object.assign({}, s, { mode: 'collapse' }) });
    });
    await page.waitForTimeout(400);
    check('collapse mode collapses a bot reply', await state('2002') === 'collapsed' && !(await art('2002').locator('[data-testid=tweetText]').isVisible()));
    await art('2002').locator('.xbf-bar .xbf-btn[data-act=show]').click();
    await page.waitForTimeout(200);
    check('Show reveals it with a grey background', await state('2002') === 'shown');
    await sw.evaluate(async () => {
      const s = (await chrome.storage.local.get('settings')).settings || {};
      await chrome.storage.local.set({ settings: Object.assign({}, s, { mode: 'highlight' }) });
    });

    const opt = await ctx.newPage();
    await opt.goto(`chrome-extension://${extId}/options/options.html`);
    await opt.waitForFunction(() => /labels:/.test(document.getElementById('labelCounts').textContent));
    check('settings page counts labels from IndexedDB', /^2 labels: 1 bot · 1 not a bot/.test(await opt.textContent('#labelCounts')), await opt.textContent('#labelCounts'));
    check('retrain button present and disabled with <10 per class', (await opt.locator('#retrain').count()) === 1 && (await opt.locator('#retrain').isDisabled()) && /epoch 2/.test(await opt.textContent('#modelInfo')));

    // label record + inspect dialog
    const rec = await opt.evaluate(async () => (await import('../src/labelstore.js')).getRecord('2001'));
    check('label record stores CE context, not 16 features', rec && rec.context && rec.context.score > 0.7 && rec.context.scorer === 'e5-cross-encoder' && rec.context.model === 'e5-cross-encoder-v2-192-epoch2' && !('features' in rec.context),
      rec && JSON.stringify(rec.context));
    await opt.locator('#labels tbody tr[data-id="2001"] button:has-text("View")').click();
    await opt.waitForSelector('#inspectDialog[open]');
    const inspTxt = await opt.textContent('#inspectDialog');
    const inspJson = await opt.textContent('#inspectJson');
    check('inspect dialog shows full parent, reply, history, and JSON',
      inspTxt.includes(P1) && inspTxt.includes(B1) && JSON.parse(inspJson).tweetId === '2001');
    await opt.click('#inspectClose');
    check('inspect dialog closes cleanly', (await opt.locator('#inspectDialog[open]').count()) === 0);

    await sw.evaluate(async () => {
      const s = (await chrome.storage.local.get('settings')).settings || {};
      await chrome.storage.local.set({ settings: Object.assign({}, s, { askRandom: true, randomRate: 1 }) });
    });
    await page.waitForTimeout(700);
    check('random check prompts for an unlabeled scored reply', await state('2201') === 'ask' && await art('2201').locator('.xbf-actbtn').getAttribute('data-state') === 'ask');
    await openMenu('2201');
    check('random-check menu asks the question', /Random check: is this a bot\?/.test(await page.textContent('.xbf-menu')));
    await menuBtn('unsure').click();
    await page.waitForTimeout(400);

    await opt.click('#refresh');
    await opt.waitForTimeout(300);
    check('label viewer shows three rows', (await opt.locator('#labels tbody tr').count()) === 3);

    // Retrain flow: seed 24 labeled replies (12 bot, 12 human, mix of cached rawScore & uncached)
    const nowTs = Date.now();
    const lines = [JSON.stringify({ xbf_export: 1, schema: 1, count: 24 })];
    for (let i = 0; i < 24; i++) {
      const bot = i % 2 === 1;
      const id = String(8000 + i);
      const cached = i < 20;
      lines.push(JSON.stringify({
        tweetId: id,
        history: [{ label: bot ? 'bot' : 'human', ts: nowTs - (24 - i) * 1000, source: 'bar' }],
        kind: 'reply',
        reply: { id, inReplyToId: '2000', text: bot ? B1 : H1, createdAt: nowTs - 10000 },
        parent: { id: '2000', text: P1, createdAt: nowTs - (bot ? 30000 : 1200000) },
        author: { id: 'auth_' + i, screenName: 'user_' + i, createdAt: nowTs - (bot ? 15 : 900) * 86400000, followers: bot ? 12 : 800, following: 300, defaultImage: bot },
        context: cached ? { model: 'e5-cross-encoder-v2-192-epoch2', scorer: 'e5-cross-encoder', rawScore: bot ? 0.75 : 0.36, score: bot ? 0.75 : 0.36, calibrated: false } : {},
      }));
    }
    await opt.setInputFiles('#import', { name: 'seed.jsonl', mimeType: 'application/x-ndjson', buffer: Buffer.from(lines.join('\n') + '\n') });
    await opt.waitForFunction(() => !document.getElementById('retrain').disabled, { timeout: 10000 });
    check('retrain button enables once >=10 bot and >=10 human replies exist', !(await opt.locator('#retrain').isDisabled()));
    await opt.click('#retrain');
    await opt.waitForFunction(() => !document.getElementById('retrainResult').hidden, { timeout: 120000 });
    const evalTxt = await opt.textContent('#evalTable');
    check('retrain displays 5-fold CV comparison table', /ROC-AUC/.test(evalTxt) && /Retrained \(5-fold CV\)/.test(evalTxt), evalTxt.slice(0, 120));
    await opt.click('#apply');
    await opt.waitForFunction(() => /Retrained calibrator/.test(document.getElementById('modelInfo').textContent));
    check('applying retrained model updates settings info and shows Reset button', !(await opt.locator('#resetModel').isHidden()));
    await page.waitForFunction(() => {
      const a = document.querySelector('article[data-xbf-id="2001"]');
      return a && a.getAttribute('data-xbf-sim') === 'cross-encoder+calibrator';
    }, { timeout: 10000 });
    check('open X tab hot-swaps to retrained calibrator without reload', await art('2001').getAttribute('data-xbf-sim') === 'cross-encoder+calibrator');
    await opt.click('#resetModel');
    await opt.waitForFunction(() => /Shipped E5 cross-encoder/.test(document.getElementById('modelInfo').textContent));
    await page.waitForFunction(() => {
      const a = document.querySelector('article[data-xbf-id="2001"]');
      return a && a.getAttribute('data-xbf-sim') === 'cross-encoder';
    }, { timeout: 10000 });
    check('reset to shipped model restores direct cross-encoder live', await art('2001').getAttribute('data-xbf-sim') === 'cross-encoder');

    // Tailwind DOM fallback (no GraphQL, no data-testid="tweet", no <time>)
    await sw.evaluate(async () => {
      const s = (await chrome.storage.local.get('settings')).settings || {};
      await chrome.storage.local.set({ settings: Object.assign({}, s, { askRandom: false, randomRate: 0.03 }) });
    });
    const tw = await ctx.newPage();
    await tw.goto('https://x.com/Tz_2022/status/9000');
    await tw.waitForSelector('article[data-xbf-id="9001"][data-xbf-state="flagged"]', { timeout: 60000 });
    const tw9001 = await tw.locator('article[data-xbf-id="9001"]').getAttribute('data-xbf-score');
    const tw9002State = await tw.locator('article[data-xbf-id="9002"]').getAttribute('data-xbf-state');
    const tw9002Score = await tw.locator('article[data-xbf-id="9002"]').getAttribute('data-xbf-score');
    const tw9003Score = await tw.locator('article[data-xbf-id="9003"]').getAttribute('data-xbf-score');
    check('Tailwind DOM fallback flags bot, spares human, exempts OP self-reply',
      Number(tw9001) > 0.7 && tw9002State === null && Number(tw9002Score) < 0.5 && !tw9003Score,
      `9001=${tw9001} 9002=${tw9002Score} 9003=${tw9003Score}`);

    // Virtual scroll + missing [lang] fallback: remove focal article from DOM,
    // then mount a new reply with no lang attribute — must still score & flag.
    await tw.evaluate((botText) => {
      const first = document.querySelector('article');
      if (first) first.remove();
      const art = document.createElement('article');
      art.className = 'flex flex-col gap-1';
      art.innerHTML =
        '<a href="/late_bot">@late_bot</a>' +
        '<a href="/late_bot/status/9004">5m</a>' +
        '<div dir="auto" class="text-body font-semibold">Late Bot</div>' +
        '<div dir="auto" class="text-body font-normal"></div>' +
        '<div role="group"><button>Reply</button><button>Like</button></div>';
      art.querySelector('.font-normal').textContent = botText;
      document.body.append(art);
    }, B1);
    await tw.waitForSelector('article[data-xbf-id="9004"][data-xbf-state="flagged"]', { timeout: 30000 });
    const tw9004 = await tw.locator('article[data-xbf-id="9004"]').getAttribute('data-xbf-score');
    check('virtual-scrolled reply without lang attribute still scores & flags', Number(tw9004) > 0.7, `9004=${tw9004}`);

    const errs = logs.filter((t) => /\[xbf\]|error/i.test(t));
    check('no extension errors in page console', errs.length === 0, errs.join(' | '));
    if (shot) await page.screenshot({ path: shot.replace('.png', '-ce-final.png') });
  } catch (e) {
    console.log('FAIL exception', e);
    ok = false;
  } finally {
    await ctx.close();
  }
  console.log(ok ? 'E2E: ALL PASS' : 'E2E: FAILURES');
  process.exit(ok ? 0 : 1);
})();
