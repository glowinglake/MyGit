# Generate matched positive (bot rephrase / low-info-gain reply) samples via DeepSeek API.
# Reads negative (post, human_reply) pairs from research/data/neg_pairs.jsonl and generates
# 1 realistic LLM reply-bot response per post (matching language: Chinese or English).
#
# Usage:
#   export DEEPSEEK_API_KEY="sk-..."
#   python3 research/gen_pos_deepseek.py research/data/neg_pairs.jsonl research/data/pos_pairs.jsonl \
#       [--model deepseek-chat] [--workers 8] [--limit 0]
#
# Resumable: already-generated group_ids in output JSONL are skipped on re-run.
import argparse, concurrent.futures, json, os, random, re, sys, threading, time, urllib.error, urllib.request

API_URL = 'https://api.deepseek.com/chat/completions'

# Diverse reply-guy bot personas so the classifier learns "rephrase / zero new info"
# rather than memorizing a single cliché opener or emoji pattern.
ZH_STYLES = [
    # --- Casual / witty 2026 Chinese X netizen-persona AI bots (50% of positives) ---
    ('witty_netizen_riff',
     '模拟推特/X上伪装成机智网友的中文AI互动机器人：用非常自然、接地气的中文网感口吻（可以用“哈哈确实”“笑死”“真绝了”“主打一个……”“比……还会……”这类网感表达），顺着原帖里的某个细节做一句夸张吐槽或比喻，但本质上只是在重复/顺着原帖说，**不要**补充任何原帖没有的新事实、真实经历或新数据。1到2句话，25到85字，不用引号。'),
    ('casual_commentary_echo',
     '模拟推特/X上的中文AI评论水军：语气像普通熟人随口搭话（例如“真不是开玩笑，……”“光看这句就……”“确实，……算了，还……”），把原帖表达的担忧、吐槽或结论用更口语、更生动的说法再顺一遍，看起来很接梗但没有任何原帖之外的新信息或反驳。25到85字，不要用套话。'),
    ('short_slang_echo',
     '模拟推特/X上简短网感AI水军回复：用很口语的一句话感叹或复述原帖的亮点/槽点（比如“这波也太……了吧，跟……没差啊”“确实挺……，脾气真不惯着”这类风格），不提供新事实或具体个人案例。15到45字，不用表情符号。'),
    ('clever_summary_take',
     '模拟推特/X上喜欢抖机灵总结的中文AI评论：开头可以很随意（如“总结得很到位。”“哈哈主要是……”“说白了就是……”），然后用通俗口语把原帖已经讲完的逻辑换个说法再总结一遍，加上一句显而易见的常识建议（比如“真得小心点”“还是得做好防护”），不引入任何具体新案例或新数据。35到95字。'),
    # --- Subtle & classic low-info rephrase AI bots (50% of positives) ---
    ('subtle_rephrase',
     '模拟推特/X上伪装成普通网友的AI回复：语气自然口语化，**严禁**使用“说得太对了”“深有同感”“确实如此”“值得深思”“一针见血”等套话，也不要用表情符号。只用换个说法把原帖的意思顺一遍，不提供任何新的具体信息、例子或反驳。1到2句话，20到75字。'),
    ('rephrase_praise',
     '模拟推特/X上常见的AI互动水军回复：先简短附和原帖，再用略微不同的措辞复述原帖的核心观点。不要补充任何原帖没有的新事实、具体案例、个人经历或新数据。1到2句话，25到85字，不要用列表或引号。'),
    ('structured_summary',
     '模拟推特/X上喜欢装深度的AI评论：用“不是……而是……”或“关键在于……”这类工整句式，把原帖已经说过的内容重新包装成一句听起来很精炼的总结，但不增加任何原帖之外的新论据或具体细节。25到85字。'),
    ('rhetorical_closer',
     '模拟推特/X上刷互动的AI回复：用不同措辞复述一下原帖提到的现象或观点，最后顺手抛一个空泛的互动反问（比如问大家怎么看或未来会怎样）。不提供新事实或具体观点。20到75字。'),
]

EN_STYLES = [
    ('rephrase_praise',
     'Write a typical X/Twitter AI reply-guy comment: briefly agree with the post and restate its main point in slightly different words without adding any new facts, concrete examples, personal experience, or counterarguments. 1–2 sentences, 15–40 words. Output only the reply text.'),
    ('subtle_rephrase',
     'Write a subtle, casual X/Twitter AI reply that avoids obvious clichés (DO NOT use "Great point", "Absolutely", "game-changer", "delve", "highlights", or emojis). Still add zero new concrete information—just paraphrase or echo what the post already said in a casual tone. 1–2 sentences, 12–35 words.'),
    ('generic_platitude',
     'Write a low-information-gain X/Twitter AI reply: paraphrase the post and tack on a vague, universally applicable platitude about the future or big picture, without adding any specific details, numbers, or real examples. 1–2 sentences, 18–45 words, no emojis.'),
    ('short_empty_echo',
     'Write a punchy, short X/Twitter bot reply that simply echoes the core takeaway of the post in slightly reworded form, adding no new information. 10–25 words, no emojis, no quotes.'),
    ('structured_summary',
     'Write a polished X/Twitter AI reply that repackages the post into a tidy summary (e.g. using a neat contrast or em-dash) while introducing zero new facts or outside evidence. 18–45 words.'),
    ('rhetorical_closer',
     'Write an engagement-farming X/Twitter AI reply that restates the post in different words and ends with a generic question like "Curious what everyone else thinks" or "How do you see this playing out?". No new facts. 15–40 words.'),
]

def call_deepseek(api_key, model, post_text, lang, style_name, style_inst, temp):
    sys_msg = (
        'You generate realistic synthetic social-media bot replies for training an open-source '
        'bot-detection classifier. Follow the requested persona strictly. Output ONLY the raw reply '
        'text itself—no quotation marks, no prefixes like "Reply:" or "回复：", no explanations.'
    )
    user_msg = (
        f'{style_inst}\n\n原帖：\n{post_text}'
        if lang == 'zh'
        else f'{style_inst}\n\nOriginal post:\n{post_text}'
    )
    payload = json.dumps({
        'model': model,
        'messages': [
            {'role': 'system', 'content': sys_msg},
            {'role': 'user', 'content': user_msg},
        ],
        'temperature': temp,
        'max_tokens': 140,
    }).encode('utf-8')
    req = urllib.request.Request(
        API_URL,
        data=payload,
        headers={
            'Content-Type': 'application/json',
            'Authorization': f'Bearer {api_key}',
        },
        method='POST',
    )
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                data = json.loads(resp.read().decode('utf-8'))
            txt = (data['choices'][0]['message']['content'] or '').strip()
            # Clean any accidental wrapping quotes or prefix
            txt = re.sub(r'^(回复|Reply|Comment)\s*[:：]\s*', '', txt, flags=re.I)
            txt = txt.strip().strip('"\'“”「」').strip()
            txt = re.sub(r'\s+', ' ', txt)
            usage = data.get('usage') or {}
            return txt, usage
        except urllib.error.HTTPError as e:
            body = e.read().decode('utf-8', errors='replace')[:200]
            if e.code in (429, 500, 502, 503, 504) and attempt < 3:
                time.sleep(2 ** (attempt + 1))
                continue
            raise RuntimeError(f'HTTP {e.code}: {body}')
        except Exception:
            if attempt < 3:
                time.sleep(2 ** (attempt + 1))
                continue
            raise

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('neg_jsonl', help='input negative pairs JSONL (research/data/neg_pairs.jsonl)')
    ap.add_argument('out_jsonl', help='output positive pairs JSONL (research/data/pos_pairs.jsonl)')
    ap.add_argument('--model', default='deepseek-chat')
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--limit', type=int, default=0, help='max new rows to generate (0 = all)')
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()

    api_key = os.environ.get('DEEPSEEK_API_KEY', '').strip()
    if not api_key:
        sys.exit('ERROR: DEEPSEEK_API_KEY environment variable is not set.')

    neg_rows = [json.loads(l) for l in open(args.neg_jsonl, encoding='utf-8') if l.strip()]
    done_ids = set()
    if os.path.exists(args.out_jsonl):
        for l in open(args.out_jsonl, encoding='utf-8'):
            if l.strip():
                done_ids.add(json.loads(l)['group_id'])

    todo = [r for r in neg_rows if r['group_id'] not in done_ids]
    if args.limit > 0:
        todo = todo[:args.limit]
    print(f'Total neg: {len(neg_rows)}, already done: {len(done_ids)}, to generate: {len(todo)}')
    if not todo:
        return

    rng = random.Random(args.seed)
    jobs = []
    for i, r in enumerate(todo):
        lang = r.get('lang', 'zh')
        styles = ZH_STYLES if lang == 'zh' else EN_STYLES
        style_name, style_inst = styles[i % len(styles)]
        temp = round(rng.uniform(0.75, 1.05), 2)
        jobs.append((r, lang, style_name, style_inst, temp))

    lock = threading.Lock()
    stats = {'ok': 0, 'err': 0, 'in_tok': 0, 'out_tok': 0}
    t0 = time.time()

    with open(args.out_jsonl, 'a', encoding='utf-8') as out_f:
        def run_one(job):
            r, lang, style_name, style_inst, temp = job
            txt, usage = call_deepseek(api_key, args.model, r['post'], lang, style_name, style_inst, temp)
            if len(txt) < 6:
                raise RuntimeError('generated reply too short')
            rec = {
                'group_id': r['group_id'],
                'post': r['post'],
                'reply': txt,
                'y': 1,
                'lang': lang,
                'source': f'{args.model}:{style_name}',
                'neg_source': r.get('source', ''),
            }
            with lock:
                out_f.write(json.dumps(rec, ensure_ascii=False) + '\n')
                out_f.flush()
                stats['ok'] += 1
                stats['in_tok'] += int(usage.get('prompt_tokens') or 0)
                stats['out_tok'] += int(usage.get('completion_tokens') or 0)
                if stats['ok'] % 50 == 0 or stats['ok'] == len(jobs):
                    dt = time.time() - t0
                    print(f"progress: {stats['ok']}/{len(jobs)} ok, {stats['err']} err, {dt:.1f}s "
                          f"(in={stats['in_tok']:,} tok, out={stats['out_tok']:,} tok)", flush=True)

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(run_one, j) for j in jobs]
            for fut in concurrent.futures.as_completed(futs):
                try:
                    fut.result()
                except Exception as e:
                    with lock:
                        stats['err'] += 1
                        if stats['err'] <= 10:
                            print('WARN:', e, file=sys.stderr, flush=True)

    print(f"DONE: {stats['ok']} generated, {stats['err']} errors, "
          f"tokens in={stats['in_tok']:,} out={stats['out_tok']:,}")

if __name__ == '__main__':
    main()
