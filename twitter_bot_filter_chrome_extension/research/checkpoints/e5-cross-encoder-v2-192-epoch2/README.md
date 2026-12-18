# E5 cross-encoder v2 — epoch 2 of 4 (192-token)

This is the checkpoint shipped by the extension: epoch 2 of the 4-epoch,
192-token v2 run (seed 42). It was selected because it had the best live
Chinese result, although **epoch 4 was the best validation epoch** (0.9633 vs
0.8766). Do not over-read the 21-example comparison below: the epoch was chosen
on those same labels.

## Evaluation

21 live X replies (13 bot / 8 human; 16 Chinese, 5 English), max length 192:

| Slice | n | Float32 AUC | F1 @ 0.5 |
|---|---:|---:|---:|
| All replies | 21 | 0.8269 | 0.696 |
| Chinese replies | 16 | **0.9583** | 0.800 |
| English replies | 5 | 0.2500 | 0.000 |
| Unseen validation pairs | 480 | 0.8766 | 0.817 |

The bundled **int8 ONNX** scores slightly differently in Chromium: all AUC
0.8558 / Chinese AUC 0.9375 (0.8462 / 0.9375 in an ONNX Runtime CPU batch
evaluation). The 0.9583 number is from the float32 PyTorch checkpoint, which is
not redistributed. The 449 MB PyTorch weights and the personal live labels are
not in Git.

## What is distributed

The extension-facing artifact is downloaded by `scripts/fetch-model.sh` into
`models/e5-cross-encoder-v2-192-epoch2/`:

- `config.json`
- `tokenizer.json`, `tokenizer_config.json`
- `onnx/model_quantized.onnx` — int8 ONNX, 112.9 MB, SHA-256
  `b4a90ccd5eabc181bfcf9f908c06b587a1cf12962c5ff0d1ff46bc71505cb34f`

Model type: merged LoRA `BertForSequenceClassification`,
`intfloat/multilingual-e5-small`, labels `0 = human`, `1 = bot`.
Use pair input `(post, reply)`, max length **192**, and no old `query: ` prefix.

## Provenance and reproduction

- Training data: `research/data/zh_pairs_v2.jsonl` (2,400 Chinese pairs:
  1,200 LCCC/Zhihu pre-ChatGPT human replies + 1,200 DeepSeek-generated bot
  rephrases).
- Fixing the v1 register shortcut (casual/slang bots vs formal human replies)
  used 50% casual Weibo + 50% articulate Zhihu negatives and v2 bot personas.
- The exact training command and the `materialize_epoch.py` export step are in
  `research/README.md`.
- Re-running the 4-epoch, 192-token training reproduced the training metrics
  exactly; the rerun's epoch-4 weights matched the earlier v2 model bit for
  bit. The epoch-2 snapshot was materialized from that rerun.
- Original training date: 2026-12-17, Apple M1 MPS.
