# Twitter Bot Filter — Chrome extension (`xbf`)

A local Chrome Manifest V3 extension that marks likely **LLM-bot replies** on X
with a grey background. Scoring uses an E5 cross-encoder running entirely in
your browser (ONNX Runtime WebAssembly). There is no server, account, or API
call, and no data leaves your machine.

This is **v0.6.0**: the reply score is the fine-tuned epoch-2 E5 cross-encoder's
direct `p(bot)` probability. There is no feature vector or logistic layer after
it. Original posts are not scored; all languages are passed to the model.

## Quick start

1. Clone the repository (or download the GitHub ZIP):

   ```bash
   git clone https://github.com/glowinglake/MyGit.git
   cd MyGit/twitter_bot_filter_chrome_extension
   ```

2. Download the bundled model files. They are a GitHub Release asset because
   the 113 MB ONNX file is above GitHub's normal 100 MB file limit:

   ```bash
   bash scripts/fetch-model.sh
   ```

   This downloads ~80 MB compressed and fills in:

   ```text
   models/e5-cross-encoder-v2-192-epoch2/
     config.json
     tokenizer.json
     tokenizer_config.json
     onnx/model_quantized.onnx
   ```

   If you prefer to do it manually, download
   [`xbf-e5-cross-encoder-v2-192-epoch2.tar.gz`](https://github.com/glowinglake/MyGit/releases/download/xbf-v0.6.0-model/xbf-e5-cross-encoder-v2-192-epoch2.tar.gz)
   and extract it into `models/e5-cross-encoder-v2-192-epoch2/`. The script also
   checks the archive SHA-256:
   `cc77b5e1de6c877b1424ff83c780c0af3493522de1808c339c71b440146fb0fc`.

3. In Chrome, open `chrome://extensions`, turn on **Developer mode**, click
   **Load unpacked**, and select this folder (the one containing
   `manifest.json`).

4. Refresh x.com. Replies that score at or above the threshold get a grey
   background (or dim / collapse / remove — see Settings). Every scored reply
   gets a robot score button in X's action bar.

No build step is needed. If your Chrome enforces an `ExtensionSettings` policy,
unpacked extensions can be blocked; use a personal browser profile.

## Using it

- Click a reply's xbf button to see its score and choose **Bot**,
  **Not a bot**, or **Unsure**. Hover a reply and press **Alt+B**, **Alt+N**,
  or **Alt+U** to label it from the keyboard.
- **Random checks** ask about a uniform sample of scored replies (3% by
  default). These answers are the honest evaluation set.
- **Threshold**: the score is already a probability, so a new profile starts at
  0.5. On the small live evaluation set, 0.5 caught 8/13 bots with 2/8 human
  false positives; 0.6 caught 7/13 with 0/8. Adjust in Settings.
- **Scoring scope**: replies only. A reply needs a parent post; original posts
  are left unscored and have no xbf button.
- Always exempt: accounts you follow, accounts with an organization/government
  badge, the post author's own replies, your own accounts (from X's `twid`
  cookie), and retweets.
- Labels live in IndexedDB. **Uninstalling the extension deletes them.** Export
  them from Settings as JSONL; import merges history. Click **View** on any row
  in Settings to inspect the full record (parent post, reply, history, raw JSON),
  or inspect an exported JSONL file locally in the terminal:

  ```bash
  node scripts/inspect-labels.js path/to/xbf-labels.jsonl
  ```

- **In-browser Retrain**: once you have at least 10 `bot` and 10 `not a bot`
  labeled replies with parent posts, open Settings → **Scoring model** and click
  **Retrain on my labels**. It fits a regularized calibrator on top of the E5
  cross-encoder log-odds plus 9 lightweight reply/account signals, shows a
  5-fold account-grouped CV comparison against the current scorer, and lets you
  apply (hot-swapping open X tabs without reload) or reset to the shipped model.

## What is in this folder

| Path | Purpose |
|---|---|
| `manifest.json` | Chrome Manifest V3 entry point |
| `src/` | Content script, GraphQL hook, offscreen model, label store |
| `options/` | Settings, label viewer, export/import UI |
| `lib/` | Bundled Transformers.js and ONNX Runtime Web (licences included) |
| `models/e5-cross-encoder-v2-192-epoch2/` | Model card; **weights fetched by script** |
| `scripts/fetch-model.sh` | Downloads and verifies the model release asset |
| `scripts/inspect-labels.js` | Local CLI to inspect exported label JSONL files |
| `tests/` | Unit, label-store, and real-Chromium E2E tests |
| `research/` | Training data, scripts, and evaluation notes |
| `docs/` | Historical v0.5 research notes (old logistic scorer) |

## Model details

- **Model:** `multilingual-e5-small` (384-d, 12 layers) as a merged LoRA
  `(post, reply)` sequence classifier. Labels: `0 = human`, `1 = bot`.
- **Checkpoint:** epoch 2 of the 4-epoch, 192-token v2 run, seed 42.
- **Runtime:** int8 ONNX, 113 MB, loaded in an offscreen document with
  Transformers.js. The tokenizer is called on a pair, then capped at 192 tokens
  with Hugging Face's Python **longest-first** pair truncation (Transformers.js
  3.8.1's built-in pair truncation differs and is skipped).
- **Input order:** parent post first, reply second (`text_pair`). Do **not** add
  the old E5 `query: ` prefix.
- **Training data:** `research/data/zh_pairs_v2.jsonl` — 2,400 Chinese pairs:
  1,200 pre-ChatGPT human replies (LCCC/Weibo + Zhihu-26k) and 1,200
  DeepSeek-generated low-information rephrase replies. It is intentionally
  Chinese-only; the extension still sends all languages to the model as
  requested.
- **The legacy v0.5 16-feature logistic scorer** is still in `src/features.js`,
  `src/text_head.js`, `src/retrain.js` for history/tests, but is not used by the
  active scorer. `features.js` is loaded only for its `kindOf` / `isExempt`
  helpers.

### Evaluation

On 21 live X replies (13 bot / 8 human; 16 Chinese, 5 English):

| Runtime | All AUC | Chinese AUC | English AUC |
|---|---:|---:|---:|
| PyTorch float32 | 0.8269 | **0.9583** | 0.2500 |
| Bundled int8 ONNX in Chromium | 0.8558 | 0.9375 | 0.5000 |

This is a very small screening set. The validation-best epoch was 4; epoch 2
was chosen because of its live Chinese result, so treat the numbers as
optimistic. English has only 5 examples. See
[`research/CROSS_ENCODER_EVAL.md`](research/CROSS_ENCODER_EVAL.md) and
[`research/checkpoints/e5-cross-encoder-v2-192-epoch2/README.md`](research/checkpoints/e5-cross-encoder-v2-192-epoch2/README.md).

## Reproducing or retraining

The heavier PyTorch checkpoint and raw upstream datasets are intentionally not
in Git. The scripts and the exact 2,400-pair training file are:

- `research/data/zh_pairs_v2.jsonl`
- `research/train_cross_encoder.py`
- `research/prep_neg_pairs_v2.py` (rebuild negatives from LCCC/Zhihu)
- `research/gen_pos_deepseek.py` (regenerate positives; needs
  `DEEPSEEK_API_KEY` in the environment)
- `research/materialize_epoch.py` (turn a saved epoch snapshot into a merged
  Hugging Face model and quantized ONNX)
- `research/requirements.txt`

The training recipe, dataset attribution/licences and exact commands are in
[`research/README.md`](research/README.md) and
[`research/data/README.md`](research/data/README.md).

## Tests

```bash
npm install
npx playwright install chromium   # first time only
npm test
```

- `npm run test:unit` — legacy utility/feature tests
- `npm run test:store` — IndexedDB label store + old retrain utilities
- `npm run test:e2e` — loads this real extension in Chromium against a mock
  x.com GraphQL page and checks the cross-encoder path, threshold, exclusions,
  labels, random checks and Settings

Requires Node 20+ and a machine that can run Chromium (the E2E script uses
`--headless=new`).

## Known limits

- The live evaluation is 21 replies; this is not a definitive verdict.
- The model was trained on Chinese pairs; all-language use is enabled by request
  and may be poor in other languages.
- Int8 quantization changes scores slightly (see table).
- X changes its DOM and GraphQL. If replies stop being scored, inspect
  `src/extract.js` and `articleId()` / `actionBar()` in `src/content.js`.
- Do not commit personal label exports: they can contain your timeline's posts
  and account details.

## Credits / licences

- transformers.js — Apache-2.0 (`lib/LICENSE.transformers.txt`)
- ONNX Runtime Web — MIT (`lib/LICENSE.onnxruntime.txt`)
- multilingual-e5-small base model ([intfloat/multilingual-e5-small](https://huggingface.co/intfloat/multilingual-e5-small)) and its ONNX conversion ([Xenova/multilingual-e5-small](https://huggingface.co/Xenova/multilingual-e5-small)) — MIT
- Dataset sources and licences: [`research/data/README.md`](research/data/README.md)
