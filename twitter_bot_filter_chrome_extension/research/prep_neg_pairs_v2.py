# Build register-balanced (50% casual Weibo LCCC + 50% articulate Zhihu pre-Nov-2022)
# and length-matched (16-120 chars) Chinese negative pairs so the cross-encoder cannot
# use "casual slang = human" or "long = human" as shortcuts.
import collections, csv, gzip, json, os, random, re, sys

csv.field_size_limit(10 * 1024 * 1024)
root, out = sys.argv[1], sys.argv[2]
rng = random.Random(101)

CJK_RE = re.compile(r'[\u4e00-\u9fff]')
SPAM_RE = re.compile(r'([！!？?~～呜哈呵啊哦嗯。\.])\1{3,}')
URL_RE = re.compile(r'https?://\S+')

def unspace_zh(s):
    s = URL_RE.sub(' ', str(s or ''))
    s = re.sub(r'(?<![A-Za-z])\s+|\s+(?![A-Za-z])', '', s)
    return re.sub(r'\s+', ' ', s).strip()

def clean_zh(s):
    s = URL_RE.sub(' ', str(s or ''))
    s = re.sub(r'[-=_—~*#]{4,}', ' ', s)
    s = re.sub(r'\s+', ' ', s).strip()
    return s

def cjk_len(s): return len(CJK_RE.findall(s))
def char_overlap(a, b):
    sa, sb = set(CJK_RE.findall(a)), set(CJK_RE.findall(b))
    return len(sa & sb) / max(len(sb), 1)

seen_posts = set()

# 1. Pre-2020 Weibo LCCC (casual register, reply 16-115 chars)
lccc_pool = []
for fn in ('lccc_valid.jsonl.gz', 'lccc_test.jsonl.gz'):
    p = os.path.join(root, fn)
    if not os.path.exists(p): continue
    for line in gzip.open(p, 'rt', encoding='utf-8'):
        d = json.loads(line)
        if not isinstance(d, list) or len(d) < 2: continue
        post, reply = unspace_zh(d[0]), unspace_zh(d[1])
        if not (25 <= len(post) <= 220 and 16 <= len(reply) <= 115): continue
        if cjk_len(post) < 16 or cjk_len(reply) < 12: continue
        if SPAM_RE.search(post) or SPAM_RE.search(reply): continue
        if char_overlap(post, reply) > 0.72 or post in seen_posts: continue
        seen_posts.add(post)
        lccc_pool.append({
            'group_id': f'zh2_lccc_{len(lccc_pool):05d}',
            'post': post, 'reply': reply, 'y': 0, 'lang': 'zh', 'source': 'lccc_pre2020_weibo',
        })

# 2. Pre-Nov-2022 Zhihu (articulate/analytical register, reply 22-120 chars)
zhihu_pool = []
seen_q = set()
zp = os.path.join(root, 'zhihu_26k.tsv')
with open(zp, encoding='utf-8', errors='replace') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        ct = (row.get('create_time') or '').strip()
        if not ct or ct >= '2022-11-01': continue
        qid = (row.get('question_id') or '').strip()
        if not qid or qid in seen_q: continue
        try:
            up = float(row.get('upvotes') or 0)
        except ValueError:
            up = 0.0
        if up < 1: continue
        post, reply = clean_zh(row.get('INSTRUCTION')), clean_zh(row.get('RESPONSE'))
        if not (16 <= len(post) <= 200 and 22 <= len(reply) <= 120): continue
        if cjk_len(post) < 10 or cjk_len(reply) < 16: continue
        if SPAM_RE.search(post) or SPAM_RE.search(reply): continue
        if post in seen_posts: continue
        seen_q.add(qid)
        seen_posts.add(post)
        zhihu_pool.append({
            'group_id': f'zh2_zhihu_{qid}',
            'post': post, 'reply': reply, 'y': 0, 'lang': 'zh', 'source': 'zhihu_pre2022', 'created': ct[:10],
        })

rng.shuffle(lccc_pool)
rng.shuffle(zhihu_pool)
rows = lccc_pool[:600] + zhihu_pool[:600]
rng.shuffle(rows)

with open(out, 'w', encoding='utf-8') as f:
    for r in rows:
        f.write(json.dumps(r, ensure_ascii=False) + '\n')

ls = sorted(len(r['reply']) for r in rows)
print(f'Pools: lccc={len(lccc_pool)}, zhihu={len(zhihu_pool)}')
print(f'Wrote {len(rows)} rows -> {out} | by source:', dict(collections.Counter(r['source'] for r in rows)))
print(f'Reply len: mean={sum(ls)/len(ls):.1f}, p10={ls[len(ls)//10]}, p50={ls[len(ls)//2]}, p90={ls[9*len(ls)//10]}')
