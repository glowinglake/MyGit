// MAIN world, document_start. Reads X's own GraphQL responses (no extra
// requests) and sends flat records to the content script.
(function () {
  'use strict';
  const X = window.XBFX;
  if (!X || window.__xbfHooked) return;
  window.__xbfHooked = true;
  const GQL = /\/graphql\//;

  function emit(json) {
    try {
      const r = X.extractAll(json);
      if (r.tweets.length || r.users.length) {
        window.postMessage({ __xbf: 'records', tweets: r.tweets, users: r.users }, location.origin);
      }
    } catch (e) { /* never break the page */ }
  }

  const ofetch = window.fetch;
  window.fetch = async function (...args) {
    const res = await ofetch.apply(this, args);
    try {
      const a = args[0];
      const url = typeof a === 'string' ? a : (a && a.url) || '';
      if (GQL.test(url)) res.clone().json().then(emit, () => {});
    } catch (e) { /* ignore */ }
    return res;
  };

  const XHR = XMLHttpRequest.prototype;
  const oopen = XHR.open;
  const osend = XHR.send;
  XHR.open = function (method, url) {
    this.__xbfUrl = String(url);
    return oopen.apply(this, arguments);
  };
  XHR.send = function () {
    if (GQL.test(this.__xbfUrl || '')) {
      this.addEventListener('load', function () {
        try {
          let j = null;
          if (this.responseType === 'json') j = this.response;
          else if (this.responseType === '' || this.responseType === 'text') j = JSON.parse(this.responseText);
          if (j) emit(j);
        } catch (e) { /* ignore */ }
      });
    }
    return osend.apply(this, arguments);
  };
})();
