#!/usr/bin/env node
// Inspect exported xbf labels locally in the terminal.
// Usage:
//   node scripts/inspect-labels.js [path/to/labels.jsonl] [--label bot|human|unsure]
//       [--kind reply|post] [--random] [--search TEXT] [--limit 20] [--json]
'use strict';
const fs = require('fs');
const path = require('path');
const F = require('../src/features.js');

const DEFAULT_FILE = path.resolve(__dirname, '../research/data/labels.jsonl');

function parseArgs(argv) {
  const opts = { file: null, label: '', kind: '', random: false, search: '', limit: 20, json: false };
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i];
    if (a === '--label') opts.label = (argv[++i] || '').toLowerCase();
    else if (a === '--kind') opts.kind = (argv[++i] || '').toLowerCase();
    else if (a === '--search') opts.search = (argv[++i] || '').toLowerCase();
    else if (a === '--limit') opts.limit = Math.max(0, Number(argv[++i]) || 20);
    else if (a === '--random') opts.random = true;
    else if (a === '--json') opts.json = true;
    else if (a === '-h' || a === '--help') {
      console.log('Usage: node scripts/inspect-labels.js [labels.jsonl] [--label bot|human|unsure] [--kind reply|post] [--random] [--search TEXT] [--limit 20] [--json]');
      process.exit(0);
    } else if (!opts.file) opts.file = a;
  }
  return opts;
}

function normLabel(r) {
  if (r.label) return r.label;
  if (Array.isArray(r.history) && r.history.length) {
    return r.history.slice().sort((a, b) => a.ts - b.ts).pop().label;
  }
  return '';
}

function main() {
  const opts = parseArgs(process.argv.slice(2));
  const file = opts.file || DEFAULT_FILE;
  if (!fs.existsSync(file)) {
    console.error(`No label file found at: ${file}`);
    console.error('Export your labels from the extension Options page ("Export labels (JSONL)") and save as research/data/labels.jsonl, or pass the file path as an argument.');
    process.exit(1);
  }

  const lines = fs.readFileSync(file, 'utf8').split('\n').filter((l) => l.trim());
  const recs = [];
  for (const l of lines) {
    let r;
    try { r = JSON.parse(l); } catch { continue; }
    if (r.xbf_export) continue;
    r._label = normLabel(r);
    r._kind = r.kind === 'post' ? 'post' : 'reply';
    r._ts = r.labeledAt || (r.history && r.history.length ? r.history[r.history.length - 1].ts : 0);
    r._score = r.context && typeof r.context.score === 'number' ? r.context.score : null;
    recs.push(r);
  }
  recs.sort((a, b) => b._ts - a._ts);

  const cjk = /[\u4e00-\u9fff]/;
  const counts = { total: recs.length, bot: 0, human: 0, unsure: 0, sampled: 0, reply: 0, post: 0, zh: 0, en: 0 };
  const scoredPairs = [];
  for (const r of recs) {
    if (r._label in counts) counts[r._label]++;
    if (r.sampled === 1) counts.sampled++;
    counts[r._kind]++;
    const txt = (r.reply && r.reply.text) || '';
    if (cjk.test(txt)) counts.zh++; else counts.en++;
    if ((r._label === 'bot' || r._label === 'human') && r._score !== null) {
      scoredPairs.push([r._score, r._label === 'bot' ? 1 : 0]);
    }
  }
  const auc = scoredPairs.length ? F.auc(scoredPairs) : null;

  const filtered = recs.filter((r) => {
    if (opts.label && r._label !== opts.label) return false;
    if (opts.kind && r._kind !== opts.kind) return false;
    if (opts.random && r.sampled !== 1) return false;
    if (opts.search) {
      const hay = [r.reply && r.reply.text, r.parent && r.parent.text, r.author && r.author.screenName, r.tweetId]
        .filter(Boolean).join(' ').toLowerCase();
      if (!hay.includes(opts.search)) return false;
    }
    return true;
  });

  if (opts.json) {
    console.log(JSON.stringify({ file, counts, auc, matched: filtered.length, rows: filtered.slice(0, opts.limit) }, null, 2));
    return;
  }

  console.log(`File: ${file}`);
  console.log(`Total: ${counts.total} | bot=${counts.bot}  human=${counts.human}  unsure=${counts.unsure} | random=${counts.sampled}`);
  console.log(`Kinds: reply=${counts.reply}  post=${counts.post} | Lang: zh=${counts.zh}  other=${counts.en}` +
    (auc !== null ? ` | Recorded-score AUC=${auc.toFixed(3)} (n=${scoredPairs.length})` : ''));
  console.log(`Showing ${Math.min(opts.limit, filtered.length)} of ${filtered.length} matching records (newest first):\n`);

  for (const r of filtered.slice(0, opts.limit)) {
    const dt = r._ts ? new Date(r._ts).toISOString().slice(0, 16).replace('T', ' ') : 'unknown-date';
    const sc = r._score !== null ? `${Math.round(r._score * 100)}%` : '–';
    const who = r.author && r.author.screenName ? '@' + r.author.screenName : '(unknown)';
    const rnd = r.sampled ? ' ★random' : '';
    console.log(`[${dt}] ${r._label.toUpperCase().padEnd(6)} ${r._kind.padEnd(5)} score=${sc.padStart(4)} ${who}${rnd} (id=${r.tweetId})`);
    if (r.parent && r.parent.text) console.log(`  Parent: ${String(r.parent.text).replace(/\s+/g, ' ').slice(0, 180)}`);
    console.log(`  Reply : ${String((r.reply && r.reply.text) || '').replace(/\s+/g, ' ').slice(0, 220)}`);
    console.log('');
  }
}

main();
