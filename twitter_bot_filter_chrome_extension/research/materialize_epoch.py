# Turn one epoch snapshot saved by train_cross_encoder.py (--save-epochs-dir)
# into a merged Hugging Face model, optionally with int8 ONNX.
#   python research/materialize_epoch.py --epoch-dir runs/xbf-v2-snapshots/epoch-2 \
#       --out-dir models/e5-cross-encoder-v2-192-epoch2 --onnx
import argparse, json, os, shutil, torch
from transformers import AutoTokenizer, AutoModelForSequenceClassification
from peft import LoraConfig, get_peft_model, TaskType

BASE_MODEL = 'intfloat/multilingual-e5-small'

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--epoch-dir', required=True)
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--onnx', action='store_true')
    args = ap.parse_args()

    state_path = os.path.join(args.epoch_dir, 'peft_state_dict.pt')
    state = torch.load(state_path, map_location='cpu', weights_only=True)
    tok = AutoTokenizer.from_pretrained(BASE_MODEL)
    base = AutoModelForSequenceClassification.from_pretrained(
        BASE_MODEL, num_labels=2, id2label={0: 'human', 1: 'bot'},
        label2id={'human': 0, 'bot': 1},
    )
    cfg = LoraConfig(
        task_type=TaskType.SEQ_CLS, r=8, lora_alpha=16, lora_dropout=0.15,
        target_modules=['query', 'key', 'value'], modules_to_save=['classifier'],
    )
    model = get_peft_model(base, cfg)
    missing = model.load_state_dict(state, strict=True)
    print('loaded state:', missing, flush=True)
    os.makedirs(args.out_dir, exist_ok=True)
    merged = model.merge_and_unload().to('cpu').eval()
    merged.save_pretrained(args.out_dir)
    tok.save_pretrained(args.out_dir)
    print('saved merged model ->', args.out_dir, flush=True)

    if args.onnx:
        onnx_dir = os.path.join(args.out_dir, 'onnx')
        os.makedirs(onnx_dir, exist_ok=True)
        fp32_path = os.path.join(onnx_dir, 'model.onnx')
        q8_path = os.path.join(onnx_dir, 'model_quantized.onnx')
        dummy = tok(['测试原帖'], ['测试回复'], return_tensors='pt')
        torch.onnx.export(
            merged, (dummy['input_ids'], dummy['attention_mask']), fp32_path,
            input_names=['input_ids', 'attention_mask'], output_names=['logits'],
            dynamic_axes={'input_ids': {0: 'batch', 1: 'seq'},
                          'attention_mask': {0: 'batch', 1: 'seq'},
                          'logits': {0: 'batch'}},
            opset_version=14, dynamo=False,
        )
        from onnxruntime.quantization import quantize_dynamic, QuantType
        quantize_dynamic(fp32_path, q8_path, weight_type=QuantType.QUInt8)
        os.remove(fp32_path)
        print('exported', q8_path, os.path.getsize(q8_path) / (1024*1024), 'MB', flush=True)

if __name__ == '__main__':
    main()
