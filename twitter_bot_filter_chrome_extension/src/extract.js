// Turns X GraphQL JSON into flat tweet and user records.
// Runs in the page (MAIN world) next to hook.js, and in Node for tests.
(function (root) {
  'use strict';

  function num(n) {
    if (n === null || n === undefined || n === '') return null;
    const v = Number(n);
    return Number.isFinite(v) ? v : null;
  }

  function parseDate(s) {
    if (!s) return null;
    const t = Date.parse(s);
    return Number.isNaN(t) ? null : t;
  }

  function normUser(u) {
    if (!u || !u.rest_id) return null;
    const L = u.legacy || {};
    const C = u.core || {};
    const avatar = (u.avatar && u.avatar.image_url) || L.profile_image_url_https || '';
    const rel = u.relationship_perspectives || {};
    return {
      id: String(u.rest_id),
      screenName: C.screen_name || L.screen_name || '',
      name: C.name || L.name || '',
      createdAt: parseDate(C.created_at || L.created_at),
      followers: num(L.followers_count),
      following: num(L.friends_count),
      statuses: num(L.statuses_count),
      blue: !!u.is_blue_verified,
      verifiedType: L.verified_type || (u.verification && u.verification.verified_type) || null,
      defaultImage: !!L.default_profile_image || /default_profile/.test(avatar),
      description: (u.profile_bio && u.profile_bio.description) || L.description || '',
      youFollow: !!(L.following || rel.following),
    };
  }

  // Remove the leading "@a @b" block of a reply.
  function visibleText(legacy, noteText) {
    if (noteText) return noteText.replace(/^(\s*@\w+)+\s*/, '');
    const full = legacy.full_text || '';
    const r = legacy.display_text_range;
    if (Array.isArray(r) && r.length === 2) {
      // display_text_range counts code points, not UTF-16 units.
      return Array.from(full).slice(r[0], r[1]).join('');
    }
    return full.replace(/^(\s*@\w+)+\s*/, '');
  }

  function normTweet(t) {
    if (!t) return null;
    if (t.__typename === 'TweetWithVisibilityResults' && t.tweet) t = t.tweet;
    const L = t.legacy;
    if (!t.rest_id || !L || typeof L.full_text !== 'string') return null;
    const note = t.note_tweet && t.note_tweet.note_tweet_results &&
      t.note_tweet.note_tweet_results.result && t.note_tweet.note_tweet_results.result.text;
    const ent = L.entities || {};
    const userRes = t.core && t.core.user_results && t.core.user_results.result;
    return {
      id: String(t.rest_id),
      text: visibleText(L, note),
      authorId: String(L.user_id_str || (userRes && userRes.rest_id) || ''),
      createdAt: parseDate(L.created_at),
      inReplyToId: L.in_reply_to_status_id_str || null,
      inReplyToUserId: L.in_reply_to_user_id_str || null,
      conversationId: L.conversation_id_str || null,
      lang: L.lang || null,
      urlCount: (ent.urls || []).length,
      hashtagCount: (ent.hashtags || []).length,
      likes: num(L.favorite_count),
    };
  }

  // Walk the whole response. X moves fields between versions, so we do
  // not depend on one path; we look for Tweet and User shaped objects.
  function extractAll(json) {
    const tweets = new Map();
    const users = new Map();
    const stack = [json];
    const seen = new Set();
    let guard = 0;
    while (stack.length && guard++ < 200000) {
      const o = stack.pop();
      if (!o || typeof o !== 'object' || seen.has(o)) continue;
      seen.add(o);
      if (o.__typename === 'User' || (o.rest_id && o.legacy && o.legacy.screen_name !== undefined)) {
        const u = normUser(o);
        if (u) users.set(u.id, u);
      } else if (o.rest_id && o.legacy && typeof o.legacy.full_text === 'string') {
        const tw = normTweet(o);
        if (tw) tweets.set(tw.id, tw);
      }
      for (const k in o) {
        const v = o[k];
        if (v && typeof v === 'object') stack.push(v);
      }
    }
    return { tweets: [...tweets.values()], users: [...users.values()] };
  }

  const api = { extractAll, normUser, normTweet };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.XBFX = api;
})(typeof window !== 'undefined' ? window : globalThis);
