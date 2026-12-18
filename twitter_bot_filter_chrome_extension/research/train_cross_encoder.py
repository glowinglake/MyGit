# Fine-tune intfloat/multilingual-e5-small with LoRA as a (post, reply) cross-encoder classifier.
# Evaluates on an unseen-post validation split AND on your held-out live X labels,
# then merges LoRA weights and exports an int8-quantized ONNX model ready for transformers.js.
#
# See research/README.md for the full recipe. Minimal usage (from the repo root):
#   python research/train_cross_encoder.py \
#       --data research/data/zh_pairs_v2.jsonl \
#       --out-dir runs/xbf-v2-4ep --epochs 4 --batch-size 16 --max-len 192 \
#       --lr 2e-4 --lora-r 8 --lora-dropout 0.15 --label-smoothing 0.05 \
#       --save-epochs-dir runs/xbf-v2-snapshots
import argparse, json, math, os, random, time
import numpy as np
import torch
from torch.utils.data import Dataset, DataLoader
from transformers import AutoTokenizer, AutoModelForSequenceClassification, get_cosine_schedule_with_warmup
from peft import LoraConfig, get_peft_model, TaskType
from sklearn.metrics import roc_auc_score, f1_score, accuracy_score

BASE_MODEL = 'intfloat/multilingual-e5-small'

def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)

class PairDataset(Dataset):
    def __init__(self, rows):
        self.rows = rows
    def __len__(self):
        return len(self.rows)
    def __getitem__(self, i):
        r = self.rows[i]
        return r.get('post') or '', r.get('reply') or '', int(r['y'])

def make_collate(tok, max_len):
    def collate(batch):
        posts, replies, ys = zip(*batch)
        enc = tok(list(posts), list(replies), truncation=True, max_length=max_len, padding=True, return_tensors='pt')
        enc['labels'] = torch.tensor(ys, dtype=torch.long)
        return enc
    return collate

@torch.no_grad()
def predict_probs(model, rows, tok, max_len, device, batch_size=32):
    model.eval()
    dl = DataLoader(PairDataset(rows), batch_size=batch_size, shuffle=False, collate_fn=make_collate(tok, max_len))
    probs = []
    for batch in dl:
        batch = {k: v.to(device) for k, v in batch.items() if k != 'labels'}
        logits = model(**batch).logits
        p = torch.softmax(logits, dim=-1)[:, 1].detach().cpu().numpy()
        probs.append(p)
    return np.concatenate(probs) if probs else np.array([])

def eval_subset(name, rows, probs, thr=0.5):
    if not rows:
        return None
    y = np.array([r['y'] for r in rows])
    auc = roc_auc_score(y, probs) if len(set(y)) == 2 else float('nan')
    pred = (probs >= thr).astype(int)
    acc = accuracy_score(y, pred)
    f1 = f1_score(y, pred, zero_division=0)
    h_mask = y == 0
    b_mask = y == 1
    fpr = float(pred[h_mask].mean()) if h_mask.any() else float('nan')
    tpr = float(pred[b_mask].mean()) if b_mask.any() else float('nan')
    print(f'  {name:24s} (n={len(rows):4d}, b={int(b_mask.sum()):3d}/h={int(h_mask.sum()):3d}): '
          f'AUC={auc:.4f}  Acc={acc:.3f}  F1={f1:.3f}  TPR@0.5={tpr:.3f}  FPR@0.5={fpr:.3f}', flush=True)
    return auc

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True)
    ap.add_argument('--live', default='')
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--epochs', type=int, default=4)
    ap.add_argument('--batch-size', type=int, default=16)
    ap.add_argument('--max-len', type=int, default=192)
    ap.add_argument('--lr', type=float, default=3e-4)
    ap.add_argument('--lora-r', type=int, default=8)
    ap.add_argument('--lora-dropout', type=float, default=0.1)
    ap.add_argument('--label-smoothing', type=float, default=0.0)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--skip-onnx', action='store_true')
    ap.add_argument('--save-epochs-dir', default='',
                    help='optional directory to save a PEFT state_dict after every epoch')
    args = ap.parse_args()

    set_seed(args.seed)
    if torch.backends.mps.is_available():
        device = torch.device('mps')
    elif torch.cuda.is_available():
        device = torch.device('cuda')
    else:
        device = torch.device('cpu')
    print(f'Using device: {device}', flush=True)

    rows = [json.loads(l) for l in open(args.data, encoding='utf-8') if l.strip()]
    groups = sorted({r['group_id'] for r in rows})
    rng = random.Random(args.seed)
    rng.shuffle(groups)
    n_val_g = max(1, int(len(groups) * 0.2))
    val_g = set(groups[:n_val_g])
    train_rows = [r for r in rows if r['group_id'] not in val_g]
    val_rows = [r for r in rows if r['group_id'] in val_g]
    print(f'Split by group_id: train={len(train_rows)} ({len(groups)-n_val_g} posts), val={len(val_rows)} ({n_val_g} unseen posts)', flush=True)

    live_rows = []
    if args.live and os.path.exists(args.live):
        live_rows = [json.loads(l) for l in open(args.live, encoding='utf-8') if l.strip()]
    live_replies = [r for r in live_rows if r.get('kind') == 'reply' and r.get('post')]
    live_replies_zh = [r for r in live_replies if r.get('lang') == 'zh']
    live_replies_en = [r for r in live_replies if r.get('lang') == 'en']
    live_posts = [r for r in live_rows if r.get('kind') == 'post']

    print(f'Loading {BASE_MODEL}...', flush=True)
    tok = AutoTokenizer.from_pretrained(BASE_MODEL)
    base = AutoModelForSequenceClassification.from_pretrained(
        BASE_MODEL, num_labels=2, id2label={0: 'human', 1: 'bot'}, label2id={'human': 0, 'bot': 1}
    )
    lora_cfg = LoraConfig(
        task_type=TaskType.SEQ_CLS,
        r=args.lora_r,
        lora_alpha=args.lora_r * 2,
        lora_dropout=args.lora_dropout,
        target_modules=['query', 'key', 'value'],
        modules_to_save=['classifier'],
    )
    model = get_peft_model(base, lora_cfg)
    model.print_trainable_parameters()
    model.to(device)

    train_dl = DataLoader(
        PairDataset(train_rows), batch_size=args.batch_size, shuffle=True,
        collate_fn=make_collate(tok, args.max_len),
    )
    total_steps = len(train_dl) * args.epochs
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=0.01)
    sched = get_cosine_schedule_with_warmup(opt, num_warmup_steps=max(1, int(total_steps * 0.1)), num_training_steps=total_steps)

    best_val_auc = -1.0
    best_state = None
    loss_fn = torch.nn.CrossEntropyLoss(label_smoothing=args.label_smoothing)
    t0 = time.time()

    for ep in range(1, args.epochs + 1):
        model.train()
        loss_sum = 0.0
        for step, batch in enumerate(train_dl, 1):
            labels = batch.pop('labels').to(device)
            batch = {k: v.to(device) for k, v in batch.items()}
            opt.zero_grad()
            logits = model(**batch).logits
            loss = loss_fn(logits, labels)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            sched.step()
            loss_sum += float(loss.detach().cpu())
        avg_loss = loss_sum / len(train_dl)
        print(f'\n--- Epoch {ep}/{args.epochs} (loss={avg_loss:.4f}, elapsed={time.time()-t0:.1f}s) ---', flush=True)
        val_p = predict_probs(model, val_rows, tok, args.max_len, device)
        val_auc = eval_subset('val (unseen posts)', val_rows, val_p)
        if live_replies:
            lr_p = predict_probs(model, live_replies, tok, args.max_len, device)
            eval_subset('LIVE replies (all)', live_replies, lr_p)
            if live_replies_zh:
                idx = [i for i, r in enumerate(live_replies) if r.get('lang') == 'zh']
                eval_subset('LIVE replies (ZH)', live_replies_zh, lr_p[idx])
            if live_replies_en:
                idx = [i for i, r in enumerate(live_replies) if r.get('lang') == 'en']
                eval_subset('LIVE replies (EN)', live_replies_en, lr_p[idx])
        if live_posts:
            lp_p = predict_probs(model, live_posts, tok, args.max_len, device)
            eval_subset('LIVE posts (no parent)', live_posts, lp_p)

        if val_auc is not None and val_auc > best_val_auc:
            best_val_auc = val_auc
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}

        if args.save_epochs_dir:
            ep_dir = os.path.join(args.save_epochs_dir, f'epoch-{ep}')
            os.makedirs(ep_dir, exist_ok=True)
            torch.save(
                {k: v.detach().cpu().clone() for k, v in model.state_dict().items()},
                os.path.join(ep_dir, 'peft_state_dict.pt'),
            )
            torch.save(
                {'epoch': ep, 'val_auc': float(val_auc)},
                os.path.join(ep_dir, 'meta.pt'),
            )

    if best_state is not None:
        model.load_state_dict(best_state)
    print(f'\n=== Best Checkpoint Evaluation (val AUC={best_val_auc:.4f}) ===', flush=True)
    if live_replies:
        lr_p = predict_probs(model, live_replies, tok, args.max_len, device)
        eval_subset('LIVE replies (all)', live_replies, lr_p)
        if live_replies_zh:
            idx = [i for i, r in enumerate(live_replies) if r.get('lang') == 'zh']
            eval_subset('LIVE replies (ZH)', live_replies_zh, lr_p[idx])
        if live_replies_en:
            idx = [i for i, r in enumerate(live_replies) if r.get('lang') == 'en']
            eval_subset('LIVE replies (EN)', live_replies_en, lr_p[idx])
        print('\n--- Per-reply scores on your LIVE X replies (sorted by model p) ---', flush=True)
        order = np.argsort(-lr_p)
        for i in order:
            r = live_replies[i]
            tag = 'BOT  ' if r['y'] == 1 else 'HUMAN'
            print(f"  p={lr_p[i]:.3f} [{tag} {r['lang']}] P: {r['post'][:40]} | R: {r['reply'][:65]}", flush=True)

    # Merge LoRA into base model and save PyTorch + int8 ONNX
    os.makedirs(args.out_dir, exist_ok=True)
    merged = model.merge_and_unload().to('cpu').eval()
    merged.save_pretrained(args.out_dir)
    tok.save_pretrained(args.out_dir)
    print(f'\nSaved merged PyTorch model -> {args.out_dir}', flush=True)

    if not args.skip_onnx:
        onnx_dir = os.path.join(args.out_dir, 'onnx')
        os.makedirs(onnx_dir, exist_ok=True)
        fp32_path = os.path.join(onnx_dir, 'model.onnx')
        q8_path = os.path.join(onnx_dir, 'model_quantized.onnx')
        dummy = tok(['测试原帖'], ['测试回复'], return_tensors='pt')
        input_names = ['input_ids', 'attention_mask']
        dummy_args = (dummy['input_ids'], dummy['attention_mask'])
        dyn = {'input_ids': {0: 'batch', 1: 'seq'}, 'attention_mask': {0: 'batch', 1: 'seq'}, 'logits': {0: 'batch'}}
        torch.onnx.export(
            merged, dummy_args, fp32_path,
            input_names=input_names, output_names=['logits'],
            dynamic_axes=dyn, opset_version=14, dynamo=False,
        )
        from onnxruntime.quantization import quantize_dynamic, QuantType
        quantize_dynamic(fp32_path, q8_path, weight_type=QuantType.QUInt8)
        os.remove(fp32_path)
        sz = os.path.getsize(q8_path) / (1024 * 1024)
        print(f'Exported int8 ONNX -> {q8_path} ({sz:.1f} MB)', flush=True)

if __name__ == '__main__':
    main()
