# Research and training

The extension uses a `multilingual-e5-small` LoRA cross-encoder trained on
2,400 synthetic `(post, reply)` pairs. The distributed model is **epoch 2 of
the 4-epoch, 192-token v2 run** (seed 42).

## What is in this folder

| File | Purpose |
|---|---|
| `data/zh_pairs_v2.jsonl` | Exact final training data (2,400 pairs, 892 KB) |
| `train_cross_encoder.py` | LoRA training + optional live evaluation + ONNX export |
| `gen_pos_deepseek.py` | Builds the 1,200 synthetic bot positives (needs `DEEPSEEK_API_KEY`) |
| `prep_neg_pairs_v2.py` | Builds the 1,200 pre-2022 human negatives from LCCC + Zhihu |
| `materialize_epoch.py` | Rebuilds a merged Hugging Face model from a per-epoch PEFT snapshot |
| `CROSS_ENCODER_EVAL.md` | Results of the combined cross-encoder + logistic ablation |
| `checkpoints/e5-cross-encoder-v2-192-epoch2/README.md` | Epoch-2 provenance and metrics |

Raw LCCC/Zhihu downloads, the 449 MB PyTorch checkpoint and old v1 data are not
committed. See [`data/README.md`](data/README.md) for sources and licences.

## Retrain from the distributed data

```bash
python3 -m venv .venv
. .venv/bin/activate
pip install -r research/requirements.txt

python research/train_cross_encoder.py \
  --data research/data/zh_pairs_v2.jsonl \
  --out-dir runs/xbf-v2-4ep \
  --epochs 4 --batch-size 16 --max-len 192 --lr 2e-4 \
  --lora-r 8 --lora-dropout 0.15 --label-smoothing 0.05 \
  --save-epochs-dir runs/xbf-v2-snapshots
```

That 4-epoch run saves its validation-best checkpoint (epoch 4) in
`runs/xbf-v2-4ep`. The shipped model is the **epoch-2** snapshot instead,
because its live Chinese result was better. After the training run:

```bash
python research/materialize_epoch.py \
  --epoch-dir runs/xbf-v2-snapshots/epoch-2 \
  --out-dir models/e5-cross-encoder-v2-192-epoch2 \
  --onnx
```

`materialize_epoch.py` downloads/loads the base
`intfloat/multilingual-e5-small` from Hugging Face and writes config,
tokenizer, merged `model.safetensors` and `onnx/model_quantized.onnx`.

The original 21 live X labels used to compare epochs were personal timeline
labels and are not published. Passing `--live labels.jsonl` (same fields as
the eval rows) is supported by `train_cross_encoder.py`.

## Rebuild the data from raw sources

1. Download pre-2020 LCCC (`lccc_valid.jsonl.gz`, `lccc_test.jsonl.gz`) and
   pre-2022 Zhihu-26k (`zhihu_26k.tsv`) from the dataset pages listed in
   [`data/README.md`](data/README.md). Put those three files in one directory.
2. Run `prep_neg_pairs_v2.py <source-dir> research/data/neg_pairs_v2.jsonl`.
3. Put `DEEPSEEK_API_KEY` in the environment and run:

   ```bash
   python research/gen_pos_deepseek.py \
     research/data/neg_pairs_v2.jsonl \
     research/data/pos_pairs_v2.jsonl
   ```

4. Join matched pairs by `group_id` (human `y=0` then bot `y=1`) into
   `zh_pairs_v2.jsonl`. The distributed file can be used directly without
   rerunning steps 1–3.

## Key preprocessing details

- Pair order is always **post first, reply second**: `tokenizer(post, text_pair=reply)`.
- Maximum sequence length is **192** tokens.
- Truncation follows Hugging Face's Python `longest_first` strategy. The
  browser uses the same rule in `src/offscreen.js`; the built-in
  Transformers.js pair truncation is different.
- Do not add the old E5 `query: ` instruction prefix.
- Labels are `0 = human`, `1 = bot`.
