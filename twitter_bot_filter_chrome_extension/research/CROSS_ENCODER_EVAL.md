# Cross-encoder evaluation notes

These notes cover two different questions on the same small private evaluation
set: 21 live X replies (13 bot / 8 human; 16 Chinese, 5 English). The labels
came from the author's timeline and are **not** in this repository.

## 1. Which epoch? (192 tokens)

The v2 LoRA cross-encoder was trained for four epochs. On the 21 live replies:

| Epoch | All AUC | Chinese AUC | English AUC |
|---|---:|---:|---:|
| 1 | 0.3077 | 0.2708 | 0.0000 |
| **2 (shipped)** | **0.8269** | **0.9583** | 0.2500 |
| 3 | 0.6442 | 0.7083 | 0.2500 |
| 4 (best validation) | 0.6346 | 0.7083 | 0.2500 |

Unseen validation (480 pairs): epoch 2 = 0.8766, epoch 4 = 0.9633. Epoch 2 was
shipped because of its live Chinese result; this is a screening result and
uses the labels both for selection and reporting.

The first v1 cross-encoder was not used: it learned a register shortcut
("formal text = bot, casual slang = human"). The v2 dataset added casual Weibo
negatives, articulate Zhihu negatives and casual/witty synthetic bot personas.
Its epoch-2 Chinese AUC rose from 0.6875 (v1) to 0.9583.

## 2. Should the cross-encoder feed the old logistic layer? (384 tokens)

A later run checked whether adding a second, 384-token cross-encoder to the old
16-feature logistic model improved over either alone. The checkpoints below are
the 384-token reruns, not the shipped 192-token epoch-2 model.

| Score | All AUC | ZH AUC | EN AUC |
|---|---:|---:|---:|
| Former v0.5 xbf score (16 features) | 0.7500 | 0.8333 | 0.7500 |
| E5 `echo_similarity` alone | **0.9904** | **0.9792** | **1.0000** |
| CE alone — 2 epochs @ 384 | 0.5288 | 0.5625 | 0.0000 |
| CE alone — 4 epochs @ 384 | 0.6827 | 0.7708 | 0.5000 |
| CE + non-embedding features — 2 epochs | 0.6250 | 0.7083 | 0.5000 |
| CE + non-embedding features — 4 epochs | 0.7115 | 0.8333 | 0.5000 |
| 15 features, CE replaces `text_model` — 2 epochs | 0.8558 | 0.9375 | 0.7500 |
| 15 features, CE replaces `text_model` — 4 epochs | 0.8654 | 0.9583 | 0.7500 |
| All 16 features + CE — 2 epochs | 0.7500 | 0.8333 | 0.7500 |
| All 16 features + CE — 4 epochs | 0.8077 | 0.9167 | 0.7500 |

The best combination beat the old shipped logistic score (0.7500) but did not
beat the single `echo_similarity` feature (0.9904). Extra checks gave the same
answer: a brute-force linear blend of echo + CE never exceeded 0.9904, and a
leave-one-out logistic fit gave 0.9423 for echo alone, 0.9423 for echo + 2-ep
CE and 0.9231 for echo + 4-ep CE.

That ablation argued against adding the CE to the logistic ensemble. It does
not rule out the separate **direct, CE-only** scorer that v0.6.0 uses.

## Caveats

- 21 examples is tiny; several labels were used repeatedly for model selection.
- The ablation used hand-picked outer-layer weights, not a well-sized tune set.
- The 384-token rerun did not reproduce the 192-token epoch-2 Chinese result.
- The shipped runtime is int8 ONNX: in Chromium it scores 0.8558 all / 0.9375
  Chinese instead of the float32 0.8269 / 0.9583 from the table above.
