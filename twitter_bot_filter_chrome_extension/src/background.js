// Service worker: owns the offscreen document (cross-encoder model) and the label store.
import * as LS from './labelstore.js';

const OFFSCREEN = 'src/offscreen.html';
let creating = null;

async function ensureOffscreen() {
  const url = chrome.runtime.getURL(OFFSCREEN);
  const have = await chrome.runtime.getContexts({ contextTypes: ['OFFSCREEN_DOCUMENT'], documentUrls: [url] });
  if (have.length) return;
  if (!creating) {
    creating = chrome.offscreen.createDocument({
      url: OFFSCREEN,
      reasons: ['WORKERS'],
      justification: 'Run the local E5 cross-encoder (WebAssembly) to score replies against their parent posts.',
    }).finally(() => { creating = null; });
  }
  await creating;
}

// Labels saved by v0.2/v0.3 in chrome.storage.local move to IndexedDB once.
const migrated = (async () => {
  try {
    const s = await chrome.storage.local.get('labels');
    if (s.labels && Object.keys(s.labels).length) {
      const n = await LS.putMany(LS.fromLegacy(s.labels));
      await LS.setMeta('migratedFromStorage', { count: n, at: Date.now() });
    }
    if (s.labels) await chrome.storage.local.remove('labels');
  } catch (e) {
    console.warn('[xbf] label migration failed; old labels kept in storage', e);
  }
})();

const handlers = {
  'xbf-cross-score': async (msg) => {
    await ensureOffscreen();
    return chrome.runtime.sendMessage({ target: 'xbf-offscreen', type: 'cross-score', posts: msg.posts, replies: msg.replies });
  },
  'xbf-label-put': async (msg) => { await migrated; await LS.putLabel(msg.record); return { ok: true }; },
  'xbf-label-get': async (msg) => { await migrated; return { labels: await LS.getLabels(msg.ids || []) }; },
};

chrome.runtime.onMessage.addListener((msg, _sender, send) => {
  if (!msg || msg.target || !handlers[msg.type]) return;
  handlers[msg.type](msg).then(send, (e) => send({ error: String((e && e.message) || e) }));
  return true;
});

chrome.action.onClicked.addListener(() => chrome.runtime.openOptionsPage());
