# Data provenance and licences

Only the compact final training file `zh_pairs_v2.jsonl` is committed.

| Data | Use | Source | Licence |
|---|---|---|---|
| LCCC (pre-2020 Weibo conversations) | 600 human negatives | [thu-coai/lccc](https://huggingface.co/datasets/thu-coai/lccc) / [silver/lccc](https://huggingface.co/datasets/silver/lccc); Wang et al., NLPCC 2020, [arXiv:2008.03946](https://arxiv.org/abs/2008.03946) | MIT |
| Zhihu-26k (`create_time` before 2022-11-01) | 600 human negatives | [liyucheng/zhihu_26k](https://huggingface.co/datasets/liyucheng/zhihu_26k) | CC-BY-2.0 |
| DeepSeek `deepseek-chat` | 1,200 synthetic bot positives | generated locally with `research/gen_pos_deepseek.py` | synthetic output; no input text beyond the paired post |

`zh_pairs_v2.jsonl` has 2,400 rows (1,200 pairs, one human + one synthetic bot
reply per `group_id`), each with `y` (`1 = bot`, `0 = human`), `lang`, `source`
and `group_id`. The script `prep_neg_pairs_v2.py` is the builder for the
negatives; `gen_pos_deepseek.py` is the builder for the positives.

## Not redistributed here

- **Raw LCCC/Zhihu downloads**: large and covered by the upstream licences
  above; download from the linked dataset pages.
- **BotSim-24** and **fox8-23 / tweet-human-vs-ai-v5** raw data: used for the
  previous v0.5 embedding+logistic scorer only. BotSim-24 was dropped because
  its redistribution licence was unclear. See
  [`docs/v0.5-research.md`](../../docs/v0.5-research.md).
- **Personal evaluation labels** and X timeline exports: not public.

If reusing the negatives, keep the LCCC and Zhihu attribution above. The
generated positive replies are synthetic and may contain artifacts typical of
LLM output.
