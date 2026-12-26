// Runs the bundled epoch-2 E5 cross-encoder (post, reply) classifier locally.
// It returns p(bot) directly from the model. Nothing leaves the device.
import { AutoTokenizer, AutoModelForSequenceClassification, Tensor, env } from '../lib/transformers.min.js';

const MODEL = 'e5-cross-encoder-v2-192-epoch2';
const MAX_LENGTH = 192; // must match training and the reported live-label evaluation

env.allowRemoteModels = false;
env.allowLocalModels = true;
env.localModelPath = chrome.runtime.getURL('models/');
env.useBrowserCache = false;
env.backends.onnx.wasm.wasmPaths = chrome.runtime.getURL('lib/');
env.backends.onnx.wasm.numThreads = 1; // no cross-origin isolation here

let classifier = null;
function getClassifier() {
  if (!classifier) {
    classifier = (async () => {
      const [tokenizer, model] = await Promise.all([
        AutoTokenizer.from_pretrained(MODEL),
        AutoModelForSequenceClassification.from_pretrained(MODEL, { dtype: 'q8', device: 'wasm' }),
      ]);
      return { tokenizer, model };
    })().catch((err) => { classifier = null; throw err; });
  }
  return classifier;
}

// ONNX Runtime Web WASM cannot run overlapping inference calls on the same
// session ("Session already started"). Serialize all scoring requests.
let queue = Promise.resolve();
function enqueue(fn) {
  const task = queue.then(fn, fn);
  queue = task.then(() => undefined, () => undefined);
  return task;
}

// Hugging Face's Python tokenizer truncates a pair with its "longest first"
// strategy. Transformers.js 3.8.1's `truncation: true` instead cuts the whole
// sequence from the end, which drops most or all of the reply on long posts.
// The epoch-2 evaluation used the Python strategy, so reproduce it here:
// shorten the longer side one token at a time until the pair fits 192.
function truncatePair(ids, sepId, maxLen) {
  if (ids.length <= maxLen) return ids;
  const seps = [];
  for (let i = 0; i < ids.length; i++) if (ids[i] === sepId) seps.push(i);
  if (seps.length !== 3) return ids.slice(0, maxLen); // defensive fallback for unusual input
  let pLen = seps[0] - 1;
  let rLen = seps[2] - seps[1] - 1;
  let total = ids.length;
  while (total > maxLen) {
    if (pLen > 0 && (pLen >= rLen || rLen === 0)) { pLen--; total--; }
    else if (rLen > 0) { rLen--; total--; }
    else break;
  }
  return [
    ids[0], ...ids.slice(1, 1 + pLen), ids[seps[0]], ids[seps[1]],
    ...ids.slice(seps[1] + 1, seps[1] + 1 + rLen), ids[seps[2]],
  ];
}

// Return p(bot) for pairs of (parent post, reply). Tokenization matches the
// Python evaluation used for the checkpoint: text_pair mode, pair-aware
// longest-first truncation to 192 tokens. The E5 `query: ` prefix used for the
// old embedding features must NOT be added for this classifier.
async function scorePairs(posts, replies) {
  if (!Array.isArray(posts) || !Array.isArray(replies) || posts.length !== replies.length) {
    throw new Error('posts and replies must be equal-length arrays');
  }
  if (!posts.length) return [];
  const { tokenizer, model } = await getClassifier();
  const raw = await tokenizer(posts, {
    text_pair: replies,
    truncation: false,
    padding: false,
    return_tensor: false,
  });
  const ids = raw.input_ids.map((row) => truncatePair(row, tokenizer.sep_token_id, MAX_LENGTH));
  // Dynamic padding to the longest item in this batch (<= MAX_LENGTH) avoids
  // running attention over unused pad tokens while keeping logits identical.
  const seqLen = Math.max(1, ...ids.map((row) => row.length));
  const padId = BigInt(tokenizer.pad_token_id);
  const flatIds = new BigInt64Array(ids.length * seqLen);
  const flatMask = new BigInt64Array(ids.length * seqLen);
  for (let b = 0; b < ids.length; b++) {
    const row = ids[b];
    const base = b * seqLen;
    for (let i = 0; i < seqLen; i++) {
      if (i < row.length) {
        flatIds[base + i] = BigInt(row[i]);
        flatMask[base + i] = 1n;
      } else {
        flatIds[base + i] = padId;
      }
    }
  }
  const inputIds = new Tensor('int64', flatIds, [ids.length, seqLen]);
  const attentionMask = new Tensor('int64', flatMask, [ids.length, seqLen]);
  const out = await model({ input_ids: inputIds, attention_mask: attentionMask });
  const rows = out.logits.tolist();
  return rows.map((row) => {
    const m = Math.max(row[0], row[1]);
    const e0 = Math.exp(row[0] - m), e1 = Math.exp(row[1] - m);
    return e1 / (e0 + e1);
  });
}

chrome.runtime.onMessage.addListener((msg, _sender, send) => {
  if (!msg || msg.target !== 'xbf-offscreen' || msg.type !== 'cross-score') return;
  (async () => {
    try {
      const probs = await enqueue(() => scorePairs(msg.posts, msg.replies));
      send({ probs });
    } catch (e) {
      send({ error: String((e && e.message) || e) });
    }
  })();
  return true;
});
