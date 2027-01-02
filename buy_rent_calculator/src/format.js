(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) {
    module.exports = api;
  }
  root.BuyRentCalc = root.BuyRentCalc || {};
  root.BuyRentCalc.format = api;
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

/**
 * Display formatting helpers using standard Intl.NumberFormat.
 */

const usd0 = new Intl.NumberFormat('en-US', {
  style: 'currency',
  currency: 'USD',
  maximumFractionDigits: 0,
});

const usd2 = new Intl.NumberFormat('en-US', {
  style: 'currency',
  currency: 'USD',
  minimumFractionDigits: 2,
  maximumFractionDigits: 2,
});

const num2 = new Intl.NumberFormat('en-US', {
  minimumFractionDigits: 2,
  maximumFractionDigits: 2,
});

const num0 = new Intl.NumberFormat('en-US', {
  maximumFractionDigits: 0,
});

function fmtCurrency(value, decimals = 0) {
  if (value === Infinity) return 'Any rent';
  if (value === -Infinity) return '—';
  if (!Number.isFinite(value)) return '—';
  return decimals === 2 ? usd2.format(value) : usd0.format(value);
}

function fmtSignedCurrency(value, decimals = 0) {
  if (!Number.isFinite(value)) return '—';
  if (Math.abs(value) < (decimals === 2 ? 0.005 : 0.5)) {
    return decimals === 2 ? '$0.00' : '$0';
  }
  const abs = Math.abs(value);
  const formatted = decimals === 2 ? usd2.format(abs) : usd0.format(abs);
  return value > 0 ? `+${formatted}` : `−${formatted}`;
}

function fmtAccounting(value, decimals = 2) {
  if (!Number.isFinite(value)) return '—';
  const rounded = decimals === 2 ? Math.round(value * 100) / 100 : Math.round(value);
  if (Object.is(rounded, -0) || rounded === 0) {
    return decimals === 2 ? '0.00' : '0';
  }
  const abs = decimals === 2 ? num2.format(Math.abs(rounded)) : num0.format(Math.abs(rounded));
  return rounded < 0 ? `(${abs})` : abs;
}

function fmtCurrencyCompact(value) {
  if (!Number.isFinite(value)) return '—';
  const abs = Math.abs(value);
  const sign = value < 0 ? '−' : '';
  if (abs >= 1e6) return `${sign}$${(abs / 1e6).toFixed(abs >= 1e7 ? 1 : 2)}M`;
  if (abs >= 1e3) return `${sign}$${(abs / 1e3).toFixed(abs >= 1e5 ? 0 : 1)}k`;
  return `${sign}$${abs.toFixed(0)}`;
}

function fmtPercent(decimalValue, decimals = 2) {
  if (!Number.isFinite(decimalValue)) return '—';
  return `${(decimalValue * 100).toFixed(decimals)}%`;
}

function fmtPR(value, decimals = 2) {
  if (value === Infinity) return '∞';
  if (!Number.isFinite(value)) return '—';
  return value.toFixed(decimals);
}

function fmtCompactSigned(value) {
  if (!Number.isFinite(value)) return '—';
  if (Math.abs(value) < 500) return '$0';
  const prefix = value > 0 ? '+' : '';
  return prefix + fmtCurrencyCompact(value);
}

function escapeHtml(str) {
  return String(str ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;');
}

/**
 * Turns plain text containing http(s) URLs into safe HTML with clickable links.
 */
function linkifyNote(text) {
  if (!text) return '';
  const escaped = escapeHtml(text);
  return escaped.replace(
    /(https?:\/\/[^\s)]+)/g,
    '<a href="$1" target="_blank" rel="noopener noreferrer">$1</a>'
  );
}

  return {
    fmtCurrency,
    fmtSignedCurrency,
    fmtAccounting,
    fmtCurrencyCompact,
    fmtPercent,
    fmtPR,
    fmtCompactSigned,
    escapeHtml,
    linkifyNote,
  };
});
