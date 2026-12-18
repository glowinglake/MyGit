# E5 cross-encoder — v2 epoch 2, 192-token

This is the merged `intfloat/multilingual-e5-small` LoRA cross-encoder from
epoch 2 of the 4-epoch, 192-token v2 run. It is used by the extension to
classify a `(parent post, reply)` pair; label 0 is human and label 1 is bot.

- `onnx/model_quantized.onnx` — int8 ONNX, 112.9 MB, loaded by
  Transformers.js in the extension's offscreen document.
- `config.json`, `tokenizer.json`, `tokenizer_config.json` — tokenizer/config.
- `max_length=192`, pair input, no `query: ` prefix.
- Training/evaluation provenance:
  `research/checkpoints/e5-cross-encoder-v2-192-epoch2/README.md`.

Base model: `intfloat/multilingual-e5-small` (MIT). ONNX base conversion:
`Xenova/multilingual-e5-small`.
