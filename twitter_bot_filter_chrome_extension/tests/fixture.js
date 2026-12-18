// Builds X-shaped GraphQL responses for the tests and the mock page.
const NOW = Date.parse('2026-12-01T12:00:00Z');
const day = 86400000;
const tw = (ms) => new Date(ms).toUTCString().replace(/^(\w+), (\d+) (\w+) (\d+) (\S+) GMT$/, '$1 $3 $2 $5 +0000 $4');

function user(id, o) {
  const newShape = !!o.newShape;
  const u = {
    __typename: 'User', rest_id: id, is_blue_verified: !!o.blue,
    legacy: {
      followers_count: o.followers, friends_count: o.following, statuses_count: o.statuses,
      default_profile_image: !!o.defaultImage, description: o.bio || '', following: !!o.youFollow,
    },
  };
  if (newShape) {
    u.core = { screen_name: o.handle, name: o.handle, created_at: tw(o.created) };
    u.avatar = { image_url: o.defaultImage ? 'https://abs.twimg.com/sticky/default_profile_images/default_profile_normal.png' : 'https://pbs.twimg.com/x.jpg' };
  } else {
    Object.assign(u.legacy, { screen_name: o.handle, name: o.handle, created_at: tw(o.created) });
  }
  return u;
}

function tweet(id, text, u, o) {
  o = o || {};
  const full = o.replyTo ? `@${o.replyHandle || 'someone'} ${text}` : text;
  const prefix = o.replyTo ? `@${o.replyHandle || 'someone'} `.length : 0;
  const t = {
    __typename: 'Tweet', rest_id: id,
    core: { user_results: { result: u } },
    legacy: {
      full_text: full, created_at: tw(o.created), user_id_str: u.rest_id,
      in_reply_to_status_id_str: o.replyTo || undefined, conversation_id_str: o.conv || id,
      display_text_range: [prefix, Array.from(full).length], lang: 'en',
      entities: { hashtags: o.hashtags || [], urls: [] }, favorite_count: 3,
    },
  };
  if (o.visibility) return { __typename: 'TweetWithVisibilityResults', tweet: t };
  return t;
}

function tweetDetail() {
  const op = user('100', { handle: 'researcher', created: NOW - 3000 * day, followers: 52000, following: 800, statuses: 9000, bio: 'ML research' });
  const bot = user('200', { handle: 'growth_mindset84521', created: NOW - 20 * day, followers: 41, following: 1900, statuses: 6200, blue: true, defaultImage: true, newShape: true });
  const human = user('300', { handle: 'grumpy_dev', created: NOW - 2500 * day, followers: 1300, following: 400, statuses: 30000, bio: 'I break prod' });
  const friend = user('400', { handle: 'my_friend', created: NOW - 900 * day, followers: 90, following: 300, statuses: 2000, youFollow: true });

  const t0 = NOW - 3600 * 1000;
  const parent = tweet('1000', 'New paper: small language models trained on synthetic data can match larger models on narrow classification tasks, at a tiny fraction of the inference cost.', op, { created: t0 });
  const botReply = tweet('1001', 'Absolutely fascinating! This highlights how small language models trained on synthetic data can rival much larger models for narrow tasks — a true game-changer for inference costs. 🚀', bot, { created: t0 + 25000, replyTo: '1000', replyHandle: 'researcher', conv: '1000' });
  const humanReply = tweet('1002', 'tbh the eval set looks tiny, did u check for leakage between the synthetic train data and test? smells like it', human, { created: t0 + 40 * 60000, replyTo: '1000', replyHandle: 'researcher', conv: '1000', visibility: true });
  const friendReply = tweet('1003', 'Great point! Love this, truly a game-changer.', friend, { created: t0 + 30000, replyTo: '1000', replyHandle: 'researcher', conv: '1000' });

  return {
    data: { threaded_conversation_with_injections_v2: { instructions: [{ type: 'TimelineAddEntries', entries: [
      { entryId: 'tweet-1000', content: { itemContent: { tweet_results: { result: parent } } } },
      { entryId: 'conversationthread-1001', content: { items: [{ item: { itemContent: { tweet_results: { result: botReply } } } }] } },
      { entryId: 'conversationthread-1002', content: { items: [{ item: { itemContent: { tweet_results: { result: humanReply } } } }] } },
      { entryId: 'conversationthread-1003', content: { items: [{ item: { itemContent: { tweet_results: { result: friendReply } } } }] } },
    ] }] } },
  };
}

module.exports = { NOW, day, tweetDetail, user, tweet };
