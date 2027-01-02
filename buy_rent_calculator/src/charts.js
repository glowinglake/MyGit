(function (root, factory) {
  const api = factory(root);
  if (typeof module === 'object' && module.exports) {
    module.exports = api;
  }
  root.BuyRentCalc = root.BuyRentCalc || {};
  root.BuyRentCalc.charts = api;
})(typeof globalThis !== 'undefined' ? globalThis : this, function (root) {
  'use strict';

/**
 * Lightweight, zero-dependency interactive SVG chart renderers.
 */

const {
  escapeHtml,
  fmtCurrency,
  fmtCurrencyCompact,
  fmtPR,
  fmtSignedCurrency,
} = root.BuyRentCalc.format;
const { computeSeriesForPR } = root.BuyRentCalc.model;

function niceMax(val) {
  if (!Number.isFinite(val) || val <= 0) return 10;
  const pow = Math.pow(10, Math.floor(Math.log10(val)));
  const frac = val / pow;
  if (frac <= 1) return 1 * pow;
  if (frac <= 1.5) return 1.5 * pow;
  if (frac <= 2) return 2 * pow;
  if (frac <= 2.5) return 2.5 * pow;
  if (frac <= 3) return 3 * pow;
  if (frac <= 4) return 4 * pow;
  if (frac <= 5) return 5 * pow;
  if (frac <= 6) return 6 * pow;
  if (frac <= 8) return 8 * pow;
  return 10 * pow;
}

function niceTicks(minVal, maxVal, count = 5) {
  const span = maxVal - minVal;
  if (!Number.isFinite(span) || span <= 0) {
    return [minVal];
  }
  const rawStep = span / count;
  const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const norm = rawStep / mag;
  let step;
  if (norm <= 1) step = 1 * mag;
  else if (norm <= 2) step = 2 * mag;
  else if (norm <= 2.5) step = 2.5 * mag;
  else if (norm <= 5) step = 5 * mag;
  else step = 10 * mag;

  const start = Math.floor(minVal / step) * step;
  const end = Math.ceil(maxVal / step) * step;
  const ticks = [];
  for (let v = start; v <= end + step * 0.001; v += step) {
    ticks.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  }
  return ticks;
}

function positionTooltip(container, tooltip, mouseX, mouseY) {
  const rect = container.getBoundingClientRect();
  const tipRect = tooltip.getBoundingClientRect();
  let left = mouseX + 14;
  let top = mouseY - tipRect.height - 10;
  if (left + tipRect.width > rect.width - 8) {
    left = mouseX - tipRect.width - 14;
  }
  if (left < 8) left = 8;
  if (top < 8) {
    top = mouseY + 14;
  }
  if (top + tipRect.height > rect.height - 8) {
    top = rect.height - tipRect.height - 8;
  }
  tooltip.style.left = `${left}px`;
  tooltip.style.top = `${top}px`;
}

function createTooltip(container) {
  const el = document.createElement('div');
  el.className = 'chart-tooltip';
  el.hidden = true;
  container.appendChild(el);
  return el;
}

function buildSvgPath(points) {
  if (!points.length) return '';
  let d = '';
  let open = false;
  for (const pt of points) {
    if (!pt || !Number.isFinite(pt.x) || !Number.isFinite(pt.y)) {
      open = false;
      continue;
    }
    d += open ? ` L${pt.x.toFixed(1)},${pt.y.toFixed(1)}` : `M${pt.x.toFixed(1)},${pt.y.toFixed(1)}`;
    open = true;
  }
  return d;
}

/**
 * Chart 1: Break-even Monthly Rent (or P/R Ratio) by Year of Sale (Years 1..30)
 */
function renderBreakEvenChart(container, result, { metric = 'rent' } = {}) {
  container.innerHTML = '';
  const { sellYearly, bestSell, neverSell, targetRentAnalysis } = result.comparison;
  const W = 860;
  const H = 400;
  const pad = { top: 32, right: 32, bottom: 48, left: 76 };
  const plotW = W - pad.left - pad.right;
  const plotH = H - pad.top - pad.bottom;

  const isRent = metric === 'rent';
  const gridVals = sellYearly.map((d) => (isRent ? d.gridBreakEvenRent : d.gridBreakEvenPR));
  const exactVals = sellYearly.map((d) => {
    const v = isRent ? d.exactBreakEvenRent : d.exactBreakEvenPR;
    return Number.isFinite(v) ? v : null;
  });
  const nsVal = isRent ? neverSell.gridBreakEvenRent : neverSell.gridBreakEvenPR;
  const nsExactVal = isRent ? neverSell.exactBreakEvenRent : neverSell.exactBreakEvenPR;
  const hasAnyOOB =
    sellYearly.some((d) => d.outOfBounds !== null) || neverSell.outOfBounds !== null;

  const targetVal = targetRentAnalysis
    ? isRent
      ? targetRentAnalysis.monthlyRent
      : targetRentAnalysis.pr
    : null;

  // Determine y-axis range sensibly so extreme Year 1 spikes don't crush Year 3-30 legibility
  const coreCandidates = [
    ...gridVals.filter((v) => Number.isFinite(v)),
    ...(Number.isFinite(nsVal) ? [nsVal] : []),
    ...(Number.isFinite(nsExactVal) && nsExactVal < (isRent ? 200000 : 80) ? [nsExactVal] : []),
    ...(targetVal && Number.isFinite(targetVal) ? [targetVal] : []),
  ];
  const oobExactClipped = exactVals.filter(
    (v) => v !== null && v < (isRent ? 150000 : 80)
  );
  const allVals = [...coreCandidates, ...oobExactClipped];
  let maxVal = allVals.length ? Math.max(...allVals) : isRent ? 30000 : 40;
  let minVal = allVals.length ? Math.min(...allVals) : 0;
  if (isRent) {
    minVal = 0;
    maxVal = maxVal * 1.06;
  } else {
    minVal = Math.max(0, Math.floor((minVal - 2) / 5) * 5);
    maxVal = Math.ceil((maxVal + 2) / 5) * 5;
  }

  const ticks = niceTicks(minVal, maxVal, 6);
  const yMin = ticks[0];
  const yMax = ticks[ticks.length - 1];
  const ySpan = yMax - yMin || 1;

  const xOf = (year) => pad.left + ((year - 1) / 29) * plotW;
  const yOf = (val) => pad.top + plotH - ((val - yMin) / ySpan) * plotH;

  const gridLinePts = sellYearly.map((d, i) => ({
    x: xOf(d.year),
    y: yOf(gridVals[i]),
  }));

  const exactLinePts = sellYearly.map((d, i) => {
    const v = exactVals[i];
    if (v === null) return null;
    const clamped = Math.max(yMin, Math.min(yMax, v));
    return { x: xOf(d.year), y: yOf(clamped) };
  });

  const gridPath = buildSvgPath(gridLinePts);
  const exactPath = hasAnyOOB ? buildSvgPath(exactLinePts) : '';
  const areaPath =
    gridPath +
    ` L${xOf(30).toFixed(1)},${(pad.top + plotH).toFixed(1)} L${xOf(1).toFixed(1)},${(pad.top + plotH).toFixed(1)} Z`;

  const bestX = xOf(bestSell.year);
  const bestY = yOf(isRent ? bestSell.gridBreakEvenRent : bestSell.gridBreakEvenPR);

  const nsLineVal = Number.isFinite(nsExactVal) && nsExactVal <= yMax && nsExactVal >= yMin ? nsExactVal : nsVal;
  const nsY = Number.isFinite(nsLineVal) ? yOf(Math.max(yMin, Math.min(yMax, nsLineVal))) : null;
  const targetY =
    targetVal !== null && Number.isFinite(targetVal) && targetVal >= yMin && targetVal <= yMax
      ? yOf(targetVal)
      : null;

  const yTicksSvg = ticks
    .map(
      (t) => `
      <line x1="${pad.left}" y1="${yOf(t).toFixed(1)}" x2="${W - pad.right}" y2="${yOf(t).toFixed(1)}" class="chart-grid-line" />
      <text x="${pad.left - 10}" y="${(yOf(t) + 4).toFixed(1)}" text-anchor="end" class="chart-axis-text">${
        isRent ? fmtCurrencyCompact(t) : t.toFixed(0)
      }</text>
    `
    )
    .join('');

  const xTickYears = [1, 5, 10, 15, 20, 25, 30];
  const xTicksSvg = xTickYears
    .map(
      (yr) => `
      <text x="${xOf(yr).toFixed(1)}" y="${H - 16}" text-anchor="middle" class="chart-axis-text">Yr ${yr}</text>
    `
    )
    .join('');

  const oobDots = sellYearly
    .filter((d) => d.outOfBounds !== null)
    .map((d) => {
      const val = isRent ? d.gridBreakEvenRent : d.gridBreakEvenPR;
      return `<circle cx="${xOf(d.year).toFixed(1)}" cy="${yOf(val).toFixed(1)}" r="3" class="chart-dot-oob" />`;
    })
    .join('');

  const yr30SellY = yOf(gridVals[29]);
  const nsLabelY = nsY !== null ? (nsY >= yr30SellY - 18 ? nsY + 15 : nsY - 7) : null;
  const nsSvg =
    nsY !== null
      ? `<line x1="${pad.left}" y1="${nsY.toFixed(1)}" x2="${W - pad.right}" y2="${nsY.toFixed(1)}" class="chart-ref-ns" />
         <text x="${W - pad.right - 4}" y="${nsLabelY.toFixed(1)}" text-anchor="end" class="chart-label-ns">Never-Sell: ${
           isRent ? fmtCurrency(nsLineVal) + '/mo' : fmtPR(nsLineVal) + ' P/R'
         }</text>`
      : '';

  const targetSvg =
    targetY !== null
      ? `<line x1="${pad.left}" y1="${targetY.toFixed(1)}" x2="${W - pad.right}" y2="${targetY.toFixed(1)}" class="chart-ref-target" />
         <text x="${pad.left + 6}" y="${(targetY - 5).toFixed(1)}" text-anchor="start" class="chart-label-target">Your Rent: ${
           isRent ? fmtCurrency(targetVal) + '/mo' : fmtPR(targetVal) + ' P/R'
         }</text>`
      : '';

  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.setAttribute('class', 'chart-svg');
  svg.setAttribute('role', 'img');
  svg.setAttribute(
    'aria-label',
    `Break-even ${isRent ? 'monthly rent' : 'price-to-rent ratio'} by year of sale from year 1 to year 30`
  );

  svg.innerHTML = `
    <defs>
      <linearGradient id="be-area-grad" x1="0" y1="0" x2="0" y2="1">
        <stop offset="0%" stop-color="#2563eb" stop-opacity="0.16" />
        <stop offset="100%" stop-color="#2563eb" stop-opacity="0.01" />
      </linearGradient>
    </defs>
    ${yTicksSvg}
    ${xTicksSvg}
    <path d="${areaPath}" fill="url(#be-area-grad)" />
    ${hasAnyOOB ? `<path d="${exactPath}" class="chart-line-exact" />` : ''}
    <path d="${gridPath}" class="chart-line-primary" />
    ${oobDots}
    ${nsSvg}
    ${targetSvg}
    <circle cx="${bestX.toFixed(1)}" cy="${bestY.toFixed(1)}" r="6" class="chart-dot-best" />
    <line x1="0" y1="${pad.top}" x2="0" y2="${pad.top + plotH}" class="chart-hover-line" visibility="hidden" />
    <circle cx="0" cy="0" r="5" class="chart-hover-dot" visibility="hidden" />
    <rect x="${pad.left}" y="${pad.top}" width="${plotW}" height="${plotH}" fill="transparent" class="chart-hit-area" />
  `;

  container.appendChild(svg);
  const tooltip = createTooltip(container);
  const hoverLine = svg.querySelector('.chart-hover-line');
  const hoverDot = svg.querySelector('.chart-hover-dot');
  const hitArea = svg.querySelector('.chart-hit-area');

  hitArea.addEventListener('pointermove', (e) => {
    const svgRect = svg.getBoundingClientRect();
    const scaleX = W / svgRect.width;
    const svgX = (e.clientX - svgRect.left) * scaleX;
    const rawYr = 1 + ((svgX - pad.left) / plotW) * 29;
    const yr = Math.max(1, Math.min(30, Math.round(rawYr)));
    const d = sellYearly[yr - 1];
    const cx = xOf(yr);
    const cy = yOf(isRent ? d.gridBreakEvenRent : d.gridBreakEvenPR);

    hoverLine.setAttribute('x1', cx.toFixed(1));
    hoverLine.setAttribute('x2', cx.toFixed(1));
    hoverLine.setAttribute('visibility', 'visible');
    hoverDot.setAttribute('cx', cx.toFixed(1));
    hoverDot.setAttribute('cy', cy.toFixed(1));
    hoverDot.setAttribute('visibility', 'visible');

    let verdictHtml = '';
    if (targetRentAnalysis) {
      const sav = targetRentAnalysis.sellRealByYear[yr - 1];
      const favorsBuy = sav >= 0;
      verdictHtml = `<div class="tip-row tip-divider">
        <span>Your Rent (${fmtCurrency(targetRentAnalysis.monthlyRent)}/mo)</span>
        <strong class="${favorsBuy ? 'txt-buy' : 'txt-rent'}">${favorsBuy ? 'BUY' : 'RENT'} (${fmtSignedCurrency(sav)})</strong>
      </div>`;
    }

    const oobHtml = d.outOfBounds
      ? `<div class="tip-row tip-warn">
          <span>Out of grid (${d.outOfBounds === 'low' ? '< 10.5' : '> 44.0'})</span>
          <strong>Exact: ${fmtPR(d.exactBreakEvenPR)} / ${fmtCurrency(d.exactBreakEvenRent)}</strong>
        </div>`
      : `<div class="tip-row tip-muted">
          <span>Exact unclamped</span>
          <span>${fmtPR(d.exactBreakEvenPR)} / ${fmtCurrency(d.exactBreakEvenRent)}</span>
        </div>`;

    tooltip.innerHTML = `
      <div class="tip-title">Sell in Year ${yr}${yr === bestSell.year ? ' <span class="tip-badge">Best Year</span>' : ''}</div>
      <div class="tip-row"><span>Break-even Rent</span><strong>${fmtCurrency(d.gridBreakEvenRent)}/mo</strong></div>
      <div class="tip-row"><span>Break-even P/R</span><strong>${fmtPR(d.gridBreakEvenPR)}</strong></div>
      ${oobHtml}
      ${verdictHtml}
    `;
    tooltip.hidden = false;
    const cRect = container.getBoundingClientRect();
    positionTooltip(container, tooltip, e.clientX - cRect.left, e.clientY - cRect.top);
  });

  hitArea.addEventListener('pointerleave', () => {
    hoverLine.setAttribute('visibility', 'hidden');
    hoverDot.setAttribute('visibility', 'hidden');
    tooltip.hidden = true;
  });
}

/**
 * Chart 2: Buy Savings in Today's Dollars by Year of Sale (diverging bar chart)
 */
function renderSavingsOverTimeChart(container, result, selectedPR) {
  container.innerHTML = '';
  const series = computeSeriesForPR(result, selectedPR);
  const W = 860;
  const H = 340;
  const pad = { top: 28, right: 28, bottom: 46, left: 78 };
  const plotW = W - pad.left - pad.right;
  const plotH = H - pad.top - pad.bottom;

  const vals = series.sellReal;
  const rawMin = Math.min(0, ...vals);
  const rawMax = Math.max(0, ...vals);
  const ticks = niceTicks(rawMin === 0 ? -1000 : rawMin, rawMax === 0 ? 1000 : rawMax, 6);
  const yMin = ticks[0];
  const yMax = ticks[ticks.length - 1];
  const ySpan = yMax - yMin || 1;
  const yOf = (v) => pad.top + plotH - ((v - yMin) / ySpan) * plotH;
  const zeroY = yOf(0);

  const slotW = plotW / 30;
  const barW = Math.max(6, slotW * 0.62);

  const yTicksSvg = ticks
    .map(
      (t) => `
      <line x1="${pad.left}" y1="${yOf(t).toFixed(1)}" x2="${W - pad.right}" y2="${yOf(t).toFixed(1)}" class="${
        t === 0 ? 'chart-zero-line' : 'chart-grid-line'
      }" />
      <text x="${pad.left - 10}" y="${(yOf(t) + 4).toFixed(1)}" text-anchor="end" class="chart-axis-text">${fmtCurrencyCompact(t)}</text>
    `
    )
    .join('');

  const barsSvg = vals
    .map((v, i) => {
      const yr = i + 1;
      const x = pad.left + i * slotW + (slotW - barW) / 2;
      const yVal = yOf(v);
      const top = Math.min(yVal, zeroY);
      const h = Math.max(1.5, Math.abs(yVal - zeroY));
      const cls = v >= 0 ? 'chart-bar-buy' : 'chart-bar-rent';
      return `<rect x="${x.toFixed(1)}" y="${top.toFixed(1)}" width="${barW.toFixed(1)}" height="${h.toFixed(1)}" rx="2" class="${cls}" data-yr="${yr}" />`;
    })
    .join('');

  const xTickYears = [1, 5, 10, 15, 20, 25, 30];
  const xTicksSvg = xTickYears
    .map((yr) => {
      const cx = pad.left + (yr - 0.5) * slotW;
      return `<text x="${cx.toFixed(1)}" y="${H - 16}" text-anchor="middle" class="chart-axis-text">Yr ${yr}</text>`;
    })
    .join('');

  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.setAttribute('class', 'chart-svg');
  svg.setAttribute('role', 'img');
  svg.setAttribute('aria-label', `Buy savings in today's dollars by year of sale at P/R ${fmtPR(series.pr)}`);
  svg.innerHTML = `
    ${yTicksSvg}
    ${barsSvg}
    ${xTicksSvg}
    <rect x="${pad.left}" y="${pad.top}" width="${plotW}" height="${plotH}" fill="transparent" class="chart-hit-area" />
  `;

  container.appendChild(svg);
  const tooltip = createTooltip(container);
  const hitArea = svg.querySelector('.chart-hit-area');
  const bars = svg.querySelectorAll('rect[data-yr]');
  let activeBar = null;

  hitArea.addEventListener('pointermove', (e) => {
    const svgRect = svg.getBoundingClientRect();
    const scaleX = W / svgRect.width;
    const svgX = (e.clientX - svgRect.left) * scaleX;
    const idx = Math.max(0, Math.min(29, Math.floor((svgX - pad.left) / slotW)));
    const yr = idx + 1;
    const real = series.sellReal[idx];
    const nom = series.sellNominal[idx];
    const equity =
      result.own.rows.homeValue[yr] - result.own.rows.mortgagePrincipal[yr];

    if (activeBar) activeBar.classList.remove('is-hovered');
    activeBar = bars[idx];
    if (activeBar) activeBar.classList.add('is-hovered');

    tooltip.innerHTML = `
      <div class="tip-title">Sell in Year ${yr} (P/R ${fmtPR(series.pr)})</div>
      <div class="tip-row"><span>Buy Savings (Today's $)</span><strong class="${real >= 0 ? 'txt-buy' : 'txt-rent'}">${fmtSignedCurrency(real)}</strong></div>
      <div class="tip-row tip-muted"><span>Nominal Savings</span><span>${fmtSignedCurrency(nom)}</span></div>
      <div class="tip-row tip-muted"><span>Home Equity</span><span>${fmtCurrency(equity)}</span></div>
      <div class="tip-row tip-divider"><span>Verdict</span><strong class="${real >= 0 ? 'txt-buy' : 'txt-rent'}">${real >= 0 ? 'BUY wins' : 'RENT wins'}</strong></div>
    `;
    tooltip.hidden = false;
    const cRect = container.getBoundingClientRect();
    positionTooltip(container, tooltip, e.clientX - cRect.left, e.clientY - cRect.top);
  });

  hitArea.addEventListener('pointerleave', () => {
    if (activeBar) activeBar.classList.remove('is-hovered');
    activeBar = null;
    tooltip.hidden = true;
  });
}

/**
 * Chart 3: Cumulative Net Worth Reduction (Years 0..30, nominal $)
 */
function renderNetWorthChart(container, result, selectedPR) {
  container.innerHTML = '';
  const series = computeSeriesForPR(result, selectedPR);
  const { netWorthReducedAdjCapGains, netWorthReducedNoSell } = result.own.rows;
  const rentCurve = series.rentNetOfDeposit;

  const W = 860;
  const H = 340;
  const pad = { top: 28, right: 28, bottom: 46, left: 78 };
  const plotW = W - pad.left - pad.right;
  const plotH = H - pad.top - pad.bottom;

  const allVals = [...netWorthReducedAdjCapGains, ...netWorthReducedNoSell, ...rentCurve];
  const rawMin = Math.min(0, ...allVals);
  const rawMax = Math.max(1000, ...allVals);
  const ticks = niceTicks(rawMin, rawMax, 6);
  const yMin = ticks[0];
  const yMax = ticks[ticks.length - 1];
  const ySpan = yMax - yMin || 1;

  const xOf = (yr) => pad.left + (yr / 30) * plotW;
  const yOf = (v) => pad.top + plotH - ((v - yMin) / ySpan) * plotH;

  const rentPath = buildSvgPath(rentCurve.map((v, y) => ({ x: xOf(y), y: yOf(v) })));
  const ownSellPath = buildSvgPath(netWorthReducedAdjCapGains.map((v, y) => ({ x: xOf(y), y: yOf(v) })));
  const ownNoSellPath = buildSvgPath(netWorthReducedNoSell.map((v, y) => ({ x: xOf(y), y: yOf(v) })));

  const yTicksSvg = ticks
    .map(
      (t) => `
      <line x1="${pad.left}" y1="${yOf(t).toFixed(1)}" x2="${W - pad.right}" y2="${yOf(t).toFixed(1)}" class="${
        t === 0 ? 'chart-zero-line' : 'chart-grid-line'
      }" />
      <text x="${pad.left - 10}" y="${(yOf(t) + 4).toFixed(1)}" text-anchor="end" class="chart-axis-text">${fmtCurrencyCompact(t)}</text>
    `
    )
    .join('');

  const xTicksSvg = [0, 5, 10, 15, 20, 25, 30]
    .map((yr) => `<text x="${xOf(yr).toFixed(1)}" y="${H - 16}" text-anchor="middle" class="chart-axis-text">Yr ${yr}</text>`)
    .join('');

  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
  svg.setAttribute('class', 'chart-svg');
  svg.setAttribute('role', 'img');
  svg.setAttribute('aria-label', `Cumulative net worth reduction from year 0 to year 30 at P/R ${fmtPR(series.pr)}`);
  svg.innerHTML = `
    ${yTicksSvg}
    ${xTicksSvg}
    <path d="${rentPath}" class="chart-line-rent" />
    <path d="${ownSellPath}" class="chart-line-sell" />
    <path d="${ownNoSellPath}" class="chart-line-nosell" />
    <line x1="0" y1="${pad.top}" x2="0" y2="${pad.top + plotH}" class="chart-hover-line" visibility="hidden" />
    <circle cx="0" cy="0" r="4" class="chart-dot-rent" visibility="hidden" />
    <circle cx="0" cy="0" r="4" class="chart-dot-sell" visibility="hidden" />
    <circle cx="0" cy="0" r="4" class="chart-dot-nosell" visibility="hidden" />
    <rect x="${pad.left}" y="${pad.top}" width="${plotW}" height="${plotH}" fill="transparent" class="chart-hit-area" />
  `;

  container.appendChild(svg);
  const tooltip = createTooltip(container);
  const hoverLine = svg.querySelector('.chart-hover-line');
  const dotRent = svg.querySelector('.chart-dot-rent');
  const dotSell = svg.querySelector('.chart-dot-sell');
  const dotNoSell = svg.querySelector('.chart-dot-nosell');
  const hitArea = svg.querySelector('.chart-hit-area');

  hitArea.addEventListener('pointermove', (e) => {
    const svgRect = svg.getBoundingClientRect();
    const scaleX = W / svgRect.width;
    const svgX = (e.clientX - svgRect.left) * scaleX;
    const yr = Math.max(0, Math.min(30, Math.round(((svgX - pad.left) / plotW) * 30)));
    const cx = xOf(yr);
    const rv = rentCurve[yr];
    const sv = netWorthReducedAdjCapGains[yr];
    const nv = netWorthReducedNoSell[yr];
    const gap = rv - sv;

    hoverLine.setAttribute('x1', cx.toFixed(1));
    hoverLine.setAttribute('x2', cx.toFixed(1));
    hoverLine.setAttribute('visibility', 'visible');
    dotRent.setAttribute('cx', cx.toFixed(1));
    dotRent.setAttribute('cy', yOf(rv).toFixed(1));
    dotRent.setAttribute('visibility', 'visible');
    dotSell.setAttribute('cx', cx.toFixed(1));
    dotSell.setAttribute('cy', yOf(sv).toFixed(1));
    dotSell.setAttribute('visibility', 'visible');
    dotNoSell.setAttribute('cx', cx.toFixed(1));
    dotNoSell.setAttribute('cy', yOf(nv).toFixed(1));
    dotNoSell.setAttribute('visibility', 'visible');

    tooltip.innerHTML = `
      <div class="tip-title">Year ${yr} Net Worth Cost (Nominal $)</div>
      <div class="tip-row"><span class="legend-dot dot-rent">Renting (net of deposit)</span><strong>${fmtCurrency(rv)}</strong></div>
      <div class="tip-row"><span class="legend-dot dot-sell">Buying (sell w/ costs &amp; tax)</span><strong>${fmtCurrency(sv)}</strong></div>
      <div class="tip-row"><span class="legend-dot dot-nosell">Buying (never sell)</span><strong>${fmtCurrency(nv)}</strong></div>
      <div class="tip-row tip-divider"><span>Sell-vs-Rent Gap</span><strong class="${gap >= 0 ? 'txt-buy' : 'txt-rent'}">${fmtSignedCurrency(gap)}</strong></div>
    `;
    tooltip.hidden = false;
    const cRect = container.getBoundingClientRect();
    positionTooltip(container, tooltip, e.clientX - cRect.left, e.clientY - cRect.top);
  });

  hitArea.addEventListener('pointerleave', () => {
    hoverLine.setAttribute('visibility', 'hidden');
    dotRent.setAttribute('visibility', 'hidden');
    dotSell.setAttribute('visibility', 'hidden');
    dotNoSell.setAttribute('visibility', 'hidden');
    tooltip.hidden = true;
  });
}

function renderChartLegend(items) {
  return `<div class="chart-legend">${items
    .map(
      (it) =>
        `<span class="chart-legend-item"><span class="chart-swatch ${escapeHtml(it.cls)}"></span>${escapeHtml(it.label)}</span>`
    )
    .join('')}</div>`;
}

  return {
    renderBreakEvenChart,
    renderSavingsOverTimeChart,
    renderNetWorthChart,
    renderChartLegend,
  };
});
