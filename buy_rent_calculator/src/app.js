(function (root) {
  'use strict';

/**
 * Interactive UI controller for the Buy vs. Rent Calculator web app.
 */

const {
  INPUT_METADATA,
  WORKBOOK_DEFAULTS,
  calculateModel,
  resolveInputs,
} = root.BuyRentCalc.model;
const {
  escapeHtml,
  fmtAccounting,
  fmtCompactSigned,
  fmtCurrency,
  fmtPR,
  fmtPercent,
  fmtSignedCurrency,
  linkifyNote,
} = root.BuyRentCalc.format;
const {
  renderBreakEvenChart,
  renderChartLegend,
  renderNetWorthChart,
  renderSavingsOverTimeChart,
} = root.BuyRentCalc.charts;

const ALL_FIELDS = INPUT_METADATA.flatMap((sec) => sec.fields);
const FIELD_BY_KEY = Object.fromEntries(ALL_FIELDS.map((f) => [f.key, f]));

const state = {
  rawInputs: { ...WORKBOOK_DEFAULTS },
  activeTab: 'overview',
  chartMetric: 'rent', // 'rent' | 'pr'
  selectedPR: null, // null => auto-follow target rent or closest to best sell break-even
  rentSubTab: 'total', // 'total' | 'annual'
  rentFilterPR: '',
  heatmapCompact: false,
  lastResult: null,
};

// DOM references
const appShell = document.getElementById('app-shell');
const btnToggleSidebar = document.getElementById('btn-toggle-sidebar');
const btnModeFixed = document.getElementById('btn-mode-fixed');
const btnModeStrict = document.getElementById('btn-mode-strict');
const strictBanner = document.getElementById('strict-banner');
const btnReset = document.getElementById('btn-reset');
const inputTargetRent = document.getElementById('input-target-rent');
const btnClearTarget = document.getElementById('btn-clear-target');
const targetRentMeta = document.getElementById('target-rent-meta');
const sidebarSections = document.getElementById('sidebar-sections');
const btnExpandAll = document.getElementById('btn-expand-all');
const btnCollapseAll = document.getElementById('btn-collapse-all');

const tabButtons = Array.from(document.querySelectorAll('.tab-btn'));
const panels = {
  overview: document.getElementById('panel-overview'),
  comparison: document.getElementById('panel-comparison'),
  own: document.getElementById('panel-own'),
  rent: document.getElementById('panel-rent'),
  notes: document.getElementById('panel-notes'),
};

function toDisplayInputValue(field, rawDecimal) {
  if (!Number.isFinite(rawDecimal)) return '';
  if (field.unit === 'percent') {
    const pct = rawDecimal * 100;
    return Number(pct.toFixed(4)).toString();
  }
  return Number(rawDecimal.toFixed(4)).toString();
}

function fromDisplayInputValue(field, text) {
  const n = Number(text);
  if (!Number.isFinite(n)) return null;
  if (field.unit === 'percent') return n / 100;
  return n;
}

function buildSidebarInputs() {
  sidebarSections.innerHTML = '';
  for (const sec of INPUT_METADATA) {
    const details = document.createElement('details');
    details.className = 'input-section';
    details.open = Boolean(sec.defaultOpen);
    details.dataset.sectionId = sec.id;

    const summary = document.createElement('summary');
    summary.textContent = sec.title;
    details.appendChild(summary);

    const body = document.createElement('div');
    body.className = 'input-section-body';

    if (sec.note) {
      const p = document.createElement('p');
      p.className = 'section-note';
      p.textContent = sec.note;
      body.appendChild(p);
    }

    for (const f of sec.fields) {
      const row = document.createElement('div');
      row.className = 'field-row';

      const labelLine = document.createElement('div');
      labelLine.className = 'field-label-line';

      const label = document.createElement('label');
      label.className = 'field-label';
      label.htmlFor = `sb-${f.key}`;
      label.textContent = f.label;
      if (f.note) label.title = f.note;

      const cellRef = document.createElement('span');
      cellRef.className = 'field-cell-ref';
      cellRef.textContent = f.cell.replace('Inputs!', '');

      labelLine.append(label, cellRef);
      row.appendChild(labelLine);

      const wrap = document.createElement('div');
      wrap.className = 'input-wrap';
      wrap.dataset.wrapKey = f.key;

      if (f.unit === 'currency') {
        const pre = document.createElement('span');
        pre.className = 'input-affix prefix';
        pre.textContent = '$';
        wrap.appendChild(pre);
      }

      const input = document.createElement('input');
      input.id = `sb-${f.key}`;
      input.type = 'number';
      input.inputMode = 'decimal';
      input.dataset.key = f.key;
      input.step = String(f.step);
      if (f.min !== undefined) input.min = String(f.min);
      if (f.max !== undefined) input.max = String(f.max);
      if (f.note) input.title = f.note;
      wrap.appendChild(input);

      if (f.unit === 'percent' || f.unit === 'years') {
        const suf = document.createElement('span');
        suf.className = 'input-affix suffix';
        suf.textContent = f.unit === 'percent' ? '%' : 'yrs';
        wrap.appendChild(suf);
      }

      row.appendChild(wrap);

      if (f.linkKey) {
        const linkLabel = document.createElement('label');
        linkLabel.className = 'link-toggle';
        const cb = document.createElement('input');
        cb.type = 'checkbox';
        cb.dataset.linkKey = f.linkKey;
        cb.id = `sb-link-${f.key}`;
        const span = document.createElement('span');
        span.textContent = `Auto-link ${f.linkLabel}`;
        linkLabel.append(cb, span);
        row.appendChild(linkLabel);
      }

      body.appendChild(row);
    }

    details.appendChild(body);
    sidebarSections.appendChild(details);
  }
}

function syncInputControls(resolved, skipKey = null) {
  for (const f of ALL_FIELDS) {
    const isLinked = f.linkKey ? Boolean(resolved[f.linkKey]) : false;
    const displayVal = toDisplayInputValue(f, resolved[f.key]);

    // Sync sidebar and inline (Notes tab) controls matching this key
    const inputs = document.querySelectorAll(`input[data-key="${f.key}"]`);
    for (const el of inputs) {
      el.disabled = isLinked;
      const wrap = el.closest('.input-wrap');
      if (wrap) wrap.classList.toggle('is-linked', isLinked);
      if (el === skipKey) continue;
      if (document.activeElement === el && !isLinked) continue;
      el.value = displayVal;
    }

    if (f.linkKey) {
      const cbs = document.querySelectorAll(`input[data-link-key="${f.linkKey}"]`);
      for (const cb of cbs) {
        cb.checked = isLinked;
      }
    }
  }

  // Target rent
  if (document.activeElement !== inputTargetRent) {
    inputTargetRent.value =
      resolved.targetMonthlyRent !== null ? String(resolved.targetMonthlyRent) : '';
  }
  btnClearTarget.hidden = resolved.targetMonthlyRent === null;

  if (resolved.targetMonthlyRent !== null && resolved.homePrice > 0) {
    const pr = resolved.homePrice / (12 * resolved.targetMonthlyRent);
    targetRentMeta.innerHTML = `Implied P/R ratio: <strong>${fmtPR(pr)}</strong> &middot; Annual rent: <strong>${fmtCurrency(resolved.targetMonthlyRent * 12)}</strong>`;
  } else {
    targetRentMeta.textContent =
      'Enter a monthly rent to see a personalized Buy vs. Rent verdict and highlight charts & tables.';
  }

  // Mode toggle
  const strict = resolved.strictWorkbookMode;
  btnModeFixed.classList.toggle('is-active', !strict);
  btnModeFixed.setAttribute('aria-pressed', String(!strict));
  btnModeStrict.classList.toggle('is-active', strict);
  btnModeStrict.setAttribute('aria-pressed', String(strict));
  strictBanner.hidden = !strict;
}

function getEffectiveSelectedPR(result) {
  if (result.comparison.targetRentAnalysis) {
    return result.comparison.targetRentAnalysis.pr;
  }
  if (state.selectedPR !== null && Number.isFinite(state.selectedPR) && state.selectedPR > 0) {
    return state.selectedPR;
  }
  // Default to closest grid P/R to best sell break-even (or 25.0 if out of range)
  const exact = result.comparison.bestSell.exactBreakEvenPR;
  if (Number.isFinite(exact) && exact >= 10.5 && exact <= 44.0) {
    return Math.round(exact * 2) / 2;
  }
  return 25.0;
}

function heatmapStyle(value, maxAbs) {
  if (!Number.isFinite(value) || maxAbs <= 0) return '';
  const ratio = Math.min(1, Math.pow(Math.abs(value) / maxAbs, 0.55));
  if (Math.abs(value) < 500) return 'background:#ffffff;color:#475569;';
  if (value > 0) {
    const alpha = 0.06 + ratio * 0.44;
    const textCol = alpha > 0.34 ? '#064e3b' : '#065f46';
    return `background:rgba(16, 185, 129, ${alpha.toFixed(3)});color:${textCol};`;
  }
  const alpha = 0.06 + ratio * 0.44;
  const textCol = alpha > 0.34 ? '#7f1d1d' : '#991b1b';
  return `background:rgba(239, 68, 68, ${alpha.toFixed(3)});color:${textCol};`;
}

function oobBadgeHtml(oob, gridMax) {
  if (!oob) return '';
  const label = oob === 'low' ? '< 10.5 P/R (Out of bounds)' : `> ${gridMax.toFixed(1)} P/R (Out of bounds)`;
  return `<span class="badge badge-oob">${escapeHtml(label)}</span>`;
}

/* ---------------- Tab Renderers ---------------- */

function renderOverview(result) {
  const { inputs, own, comparison } = result;
  const { neverSell, bestSell, targetRentAnalysis } = comparison;
  const activePR = getEffectiveSelectedPR(result);
  const activeRent = inputs.homePrice > 0 ? inputs.homePrice / (activePR * 12) : 0;

  let verdictHtml = '';
  if (targetRentAnalysis) {
    const yr5 = targetRentAnalysis.sellRealByYear[4];
    const yr10 = targetRentAnalysis.sellRealByYear[9];
    const yrBest = targetRentAnalysis.sellRealByYear[bestSell.year - 1];
    const ns = targetRentAnalysis.neverSellReal;
    const beHold = targetRentAnalysis.breakEvenHoldingYear;
    const bannerCls = yrBest >= 0 ? 'is-buy' : 'is-rent';
    verdictHtml = `
      <div class="verdict-banner ${bannerCls}">
        <div class="verdict-top">
          <h2 class="verdict-headline">
            At ${fmtCurrency(targetRentAnalysis.monthlyRent)}/mo (P/R ${fmtPR(targetRentAnalysis.pr)}):
            ${
              yrBest >= 0
                ? `<span class="txt-buy">BUYING wins</span> if you hold &ge; ${beHold ?? bestSell.year} yr${(beHold ?? bestSell.year) === 1 ? '' : 's'}`
                : `<span class="txt-rent">RENTING wins</span> across every 1–30 yr sale horizon`
            }
          </h2>
          <span class="badge ${yrBest >= 0 ? 'badge-buy' : 'badge-rent'}">
            ${beHold !== null ? `Break-even hold: Year ${beHold}` : 'Never breaks even by Yr 30'}
          </span>
        </div>
        <div class="verdict-grid">
          <div class="verdict-pill">
            <div class="verdict-pill-label">Sell Year 5 (Today's $)</div>
            <div class="verdict-pill-value ${yr5 >= 0 ? 'txt-buy' : 'txt-rent'}">${yr5 >= 0 ? 'BUY' : 'RENT'} ${fmtSignedCurrency(yr5)}</div>
          </div>
          <div class="verdict-pill">
            <div class="verdict-pill-label">Sell Year 10 (Today's $)</div>
            <div class="verdict-pill-value ${yr10 >= 0 ? 'txt-buy' : 'txt-rent'}">${yr10 >= 0 ? 'BUY' : 'RENT'} ${fmtSignedCurrency(yr10)}</div>
          </div>
          <div class="verdict-pill">
            <div class="verdict-pill-label">Sell Best Yr (${bestSell.year})</div>
            <div class="verdict-pill-value ${yrBest >= 0 ? 'txt-buy' : 'txt-rent'}">${yrBest >= 0 ? 'BUY' : 'RENT'} ${fmtSignedCurrency(yrBest)}</div>
          </div>
          <div class="verdict-pill">
            <div class="verdict-pill-label">Never Sell (Yr 30)</div>
            <div class="verdict-pill-value ${ns >= 0 ? 'txt-buy' : 'txt-rent'}">${ns >= 0 ? 'BUY' : 'RENT'} ${fmtSignedCurrency(ns)}</div>
          </div>
        </div>
      </div>
    `;
  }

  const nsExactLine =
    neverSell.outOfBounds !== null
      ? `<div class="kpi-sub txt-warn"><strong>Exact unclamped:</strong> ${fmtPR(neverSell.exactBreakEvenPR)} P/R &middot; ${fmtCurrency(neverSell.exactBreakEvenRent, 2)}/mo</div>`
      : `<div class="kpi-sub">Exact unclamped: ${fmtPR(neverSell.exactBreakEvenPR)} P/R &middot; ${fmtCurrency(neverSell.exactBreakEvenRent, 2)}/mo</div>`;

  const sellExactLine =
    bestSell.outOfBounds !== null
      ? `<div class="kpi-sub txt-warn"><strong>Exact unclamped:</strong> ${fmtPR(bestSell.exactBestPR)} P/R &middot; ${fmtCurrency(bestSell.exactBestRent, 2)}/mo (Yr ${bestSell.exactBestYear})</div>`
      : `<div class="kpi-sub">Exact unclamped: ${fmtPR(bestSell.exactBreakEvenPR)} P/R &middot; ${fmtCurrency(bestSell.exactBreakEvenRent, 2)}/mo</div>`;

  const prOptions = comparison.sellPrRatios
    .map((pr) => {
      const rent = inputs.homePrice > 0 ? inputs.homePrice / (pr * 12) : 0;
      const sel = !targetRentAnalysis && Math.abs(pr - activePR) < 1e-6 ? 'selected' : '';
      return `<option value="${pr}" ${sel}>P/R ${pr.toFixed(1)} (${fmtCurrency(rent)}/mo)</option>`;
    })
    .join('');

  panels.overview.innerHTML = `
    ${verdictHtml}

    <div class="kpi-grid">
      <div class="kpi-card">
        <div class="kpi-eyebrow">
          <span>Sell in Future Model (Best Yr ${bestSell.year})</span>
          ${oobBadgeHtml(bestSell.outOfBounds, 44.0)}
        </div>
        <div class="kpi-value">${fmtCurrency(bestSell.gridBreakEvenRent, 2)}<span style="font-size:15px;font-weight:500;color:var(--text-muted)">/mo</span></div>
        <div class="kpi-sub">Break-even P/R: <strong>${fmtPR(bestSell.gridBreakEvenPR)}</strong> (grid 10.5–44.0)</div>
        ${sellExactLine}
        <div class="kpi-meta">If you can rent below this amount, <strong>RENT!</strong> &middot; Workbook cells <code>B9:B11</code></div>
      </div>

      <div class="kpi-card">
        <div class="kpi-eyebrow">
          <span>Never Sell Model (30-Yr)</span>
          ${oobBadgeHtml(neverSell.outOfBounds, 49.5)}
        </div>
        <div class="kpi-value">${fmtCurrency(neverSell.gridBreakEvenRent, 2)}<span style="font-size:15px;font-weight:500;color:var(--text-muted)">/mo</span></div>
        <div class="kpi-sub">Break-even P/R: <strong>${fmtPR(neverSell.gridBreakEvenPR)}</strong> (grid 10.5–49.5)</div>
        ${nsExactLine}
        <div class="kpi-meta">${
          inputs.strictWorkbookMode
            ? 'Strict mode: adds security deposit (<code>+B91</code>)'
            : 'Fixed mode: subtracts security deposit (<code>−B91</code>)'
        } &middot; Workbook cells <code>B3:B4</code></div>
      </div>

      <div class="kpi-card">
        <div class="kpi-eyebrow">
          <span>Purchase &amp; Tax Snapshot</span>
          <span class="badge ${inputs.strictWorkbookMode ? 'badge-oob' : 'badge-fixed'}">${
            inputs.strictWorkbookMode ? 'Strict Parity' : 'Fixed Default'
          }</span>
        </div>
        <div class="kpi-mini-grid">
          <div>
            <div class="kpi-mini-label">Down Payment</div>
            <div class="kpi-mini-val">${fmtCurrency(own.constants.downPayment)}</div>
          </div>
          <div>
            <div class="kpi-mini-label">Total Initial Cash</div>
            <div class="kpi-mini-val">${fmtCurrency(own.constants.totalInitCosts)}</div>
          </div>
          <div>
            <div class="kpi-mini-label">Initial Loan</div>
            <div class="kpi-mini-val">${fmtCurrency(own.constants.initMortgage)}</div>
          </div>
          <div>
            <div class="kpi-mini-label">Annual P&amp;I Payment</div>
            <div class="kpi-mini-val">${fmtCurrency(own.constants.fixedAnnualPmt)}</div>
          </div>
          <div>
            <div class="kpi-mini-label">Yr 0 Property Tax</div>
            <div class="kpi-mini-val">${fmtCurrency(own.rows.assessedPropertyTax[0])}</div>
          </div>
          <div>
            <div class="kpi-mini-label">Combined Cap Gains</div>
            <div class="kpi-mini-val">${fmtPercent(own.constants.overallCapGains, 1)}</div>
          </div>
        </div>
        <div class="kpi-meta">Yr 0 Net Annual Own Cost (after tax savings): <strong>${fmtCurrency(own.rows.netAnnualCosts[0])}</strong></div>
      </div>
    </div>

    <div class="charts-stack">
      <div class="card">
        <div class="card-header">
          <div>
            <h2 class="card-title">Break-Even Threshold by Year of Sale</h2>
            <p class="card-subtitle">Hover across Years 1–30 to compare Sell-in-Future vs. Never-Sell thresholds.</p>
          </div>
          <div class="subtab-bar" role="group" aria-label="Chart metric">
            <button type="button" class="subtab-btn ${state.chartMetric === 'rent' ? 'is-active' : ''}" data-chart-metric="rent">Monthly Rent ($/mo)</button>
            <button type="button" class="subtab-btn ${state.chartMetric === 'pr' ? 'is-active' : ''}" data-chart-metric="pr">P/R Ratio</button>
          </div>
        </div>
        <div id="chart-breakeven" class="chart-box"></div>
        ${renderChartLegend([
          { cls: 'sw-primary', label: 'Sell-in-Future (grid 10.5–44.0)' },
          { cls: 'sw-ns', label: 'Never-Sell (Yr 30)' },
          ...(targetRentAnalysis ? [{ cls: 'sw-target', label: 'Your Target Rent' }] : []),
          ...(comparison.sellYearly.some((d) => d.outOfBounds) || neverSell.outOfBounds
            ? [{ cls: 'sw-exact', label: 'Exact unclamped curve' }]
            : []),
        ])}
      </div>

      <div class="charts-row-2">
        <div class="card">
          <div class="card-header">
            <div>
              <h2 class="card-title">Buy Savings by Sale Year (Today's $)</h2>
              <p class="card-subtitle">${
                targetRentAnalysis
                  ? `Showing Your Target Rent: ${fmtCurrency(targetRentAnalysis.monthlyRent)}/mo (P/R ${fmtPR(targetRentAnalysis.pr)})`
                  : `Showing P/R ${fmtPR(activePR)} (${fmtCurrency(activeRent)}/mo)`
              }</p>
            </div>
            ${
              targetRentAnalysis
                ? `<span class="badge badge-info">Locked to Your Rent</span>`
                : `<div class="chart-controls">
                     <label for="select-chart-pr">Scenario:</label>
                     <select id="select-chart-pr">${prOptions}</select>
                   </div>`
            }
          </div>
          <div id="chart-savings" class="chart-box"></div>
          ${renderChartLegend([
            { cls: 'sw-buy', label: 'Buying saves money (> $0)' },
            { cls: 'sw-rent', label: 'Renting saves money (< $0)' },
          ])}
        </div>

        <div class="card">
          <div class="card-header">
            <div>
              <h2 class="card-title">Cumulative Net Worth Cost (Nominal $)</h2>
              <p class="card-subtitle">Lower is better — compares total wealth consumed over Years 0–30.</p>
            </div>
          </div>
          <div id="chart-networth" class="chart-box"></div>
          ${renderChartLegend([
            { cls: 'sw-line-rent', label: 'Renting (net of deposit)' },
            { cls: 'sw-line-sell', label: 'Buying (sell w/ closing & cap gains)' },
            { cls: 'sw-line-nosell', label: 'Buying (never sell)' },
          ])}
        </div>
      </div>
    </div>
  `;

  renderBreakEvenChart(document.getElementById('chart-breakeven'), result, {
    metric: state.chartMetric,
  });
  renderSavingsOverTimeChart(document.getElementById('chart-savings'), result, activePR);
  renderNetWorthChart(document.getElementById('chart-networth'), result, activePR);

  panels.overview.querySelectorAll('[data-chart-metric]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.chartMetric = btn.dataset.chartMetric;
      renderOverview(state.lastResult);
    });
  });

  const selPr = document.getElementById('select-chart-pr');
  if (selPr) {
    selPr.addEventListener('change', () => {
      state.selectedPR = Number(selPr.value);
      renderOverview(state.lastResult);
    });
  }
}

function renderComparison(result) {
  const { inputs, comparison } = result;
  const {
    sellPrRatios,
    sellMonthlyRents,
    sellSavingsMatrix,
    sellYearly,
    bestSell,
    neverSellRows,
    neverSell,
    targetRentAnalysis,
  } = comparison;
  const activePR = getEffectiveSelectedPR(result);

  // Max abs value for heatmap scaling (trim extreme 1% so mid-range pops)
  const absVals = [];
  for (let i = 0; i < sellSavingsMatrix.length; i += 1) {
    for (let y = 0; y < 30; y += 1) {
      absVals.push(Math.abs(sellSavingsMatrix[i][y]));
    }
  }
  absVals.sort((a, b) => a - b);
  const scaleMax = absVals[Math.floor(absVals.length * 0.92)] || 1;

  const yearHeaders = Array.from({ length: 30 }, (_, i) => `<th>Yr ${i + 1}</th>`).join('');
  const bePrRow = sellYearly
    .map(
      (d) =>
        `<td class="${d.outOfBounds ? 'txt-warn' : ''}" title="${
          d.outOfBounds ? `Exact unclamped: ${fmtPR(d.exactBreakEvenPR)}` : ''
        }">${fmtPR(d.gridBreakEvenPR)}${d.outOfBounds ? '*' : ''}</td>`
    )
    .join('');
  const beRentRow = sellYearly
    .map(
      (d) =>
        `<td class="${d.outOfBounds ? 'txt-warn' : ''}" title="${
          d.outOfBounds ? `Exact unclamped: ${fmtCurrency(d.exactBreakEvenRent)}` : ''
        }">${fmtCurrency(d.gridBreakEvenRent, 2)}</td>`
    )
    .join('');
  const exactPrRow = sellYearly
    .map((d) => `<td class="txt-muted">${fmtPR(d.exactBreakEvenPR)}</td>`)
    .join('');

  const lpRow = sellYearly
    .map((d) => `<td>${fmtAccounting(d.intermediate.leastPosCost, 2)}</td>`)
    .join('');
  const lpPrRow = sellYearly
    .map((d) => `<td>${d.intermediate.leastPosPR.toFixed(2)}</td>`)
    .join('');
  const lnRow = sellYearly
    .map((d) => `<td>${fmtAccounting(d.intermediate.leastNegCost, 2)}</td>`)
    .join('');
  const lnPrRow = sellYearly
    .map((d) => `<td>${d.intermediate.leastNegPR.toFixed(2)}</td>`)
    .join('');

  const heatmapRows = sellPrRatios
    .map((pr, i) => {
      const isSelected = !targetRentAnalysis && Math.abs(pr - activePR) < 1e-6;
      const isTarget = targetRentAnalysis && targetRentAnalysis.closestSellIndex === i;
      const rowCls = [
        'is-clickable',
        isSelected ? 'is-selected' : '',
        isTarget ? 'is-target' : '',
      ]
        .filter(Boolean)
        .join(' ');
      const cells = sellSavingsMatrix[i]
        .map((v) => {
          const disp = state.heatmapCompact ? fmtCompactSigned(v) : fmtAccounting(v, 0);
          return `<td class="heatmap-cell" style="${heatmapStyle(v, scaleMax)}" title="P/R ${pr.toFixed(1)}: ${fmtSignedCurrency(v)}">${disp}</td>`;
        })
        .join('');
      return `<tr class="${rowCls}" data-pr="${pr}">
        <td class="sticky-col col-pr">${pr.toFixed(1)}</td>
        <td class="sticky-col-2">${fmtCurrency(sellMonthlyRents[i], 2)}</td>
        ${cells}
      </tr>`;
    })
    .join('');

  const nsTableRows = neverSellRows
    .map((r, i) => {
      const isTarget = targetRentAnalysis && targetRentAnalysis.closestRentIndex === i;
      const nomCls = r.nominalSavings >= 0 ? 'txt-buy' : 'txt-rent';
      return `<tr class="${isTarget ? 'is-target' : ''}">
        <td class="sticky-col col-pr">${r.pr.toFixed(1)}</td>
        <td>${fmtCurrency(r.monthlyRent, 2)}</td>
        <td class="${nomCls}">${fmtAccounting(r.nominalSavings, 2)}</td>
        <td class="${nomCls}">${fmtAccounting(r.realSavings, 2)}</td>
      </tr>`;
    })
    .join('');

  panels.comparison.innerHTML = `
    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">Break-Even Summary by Year of Sale (Rows 6–8)</h2>
          <p class="card-subtitle">
            Best year to sell: <strong>Year ${bestSell.year}</strong> &middot;
            Break-even P/R: <strong>${fmtPR(bestSell.gridBreakEvenPR)}</strong> &middot;
            Break-even rent: <strong>${fmtCurrency(bestSell.gridBreakEvenRent, 2)}/mo</strong>
            ${oobBadgeHtml(bestSell.outOfBounds, 44.0)}
          </p>
        </div>
        ${
          sellYearly.some((d) => d.outOfBounds)
            ? `<span class="badge badge-oob">* Out of grid bounds (10.5–44.0); see Exact unclamped row</span>`
            : ''
        }
      </div>
      <div class="table-scroll is-auto">
        <table class="data-table">
          <thead>
            <tr>
              <th class="sticky-col">Year of sale</th>
              ${yearHeaders}
            </tr>
          </thead>
          <tbody>
            <tr><td class="sticky-col">Break-even P/R (grid)</td>${bePrRow}</tr>
            <tr><td class="sticky-col">Break-even rent ($/mo)</td>${beRentRow}</tr>
            <tr><td class="sticky-col txt-muted">Exact unclamped P/R</td>${exactPrRow}</tr>
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">Actual Savings from Buying — Sell in Future (Today's Dollars, Rows 14–82)</h2>
          <p class="card-subtitle">
            Green = Buy wins; Red = Rent wins. Click any P/R row to sync it with the Overview charts.
            ${
              targetRentAnalysis
                ? `Highlighted row = closest to your rent (${fmtCurrency(targetRentAnalysis.monthlyRent)}/mo, P/R ${fmtPR(targetRentAnalysis.pr)}).`
                : ''
            }
          </p>
        </div>
        <div class="chart-controls">
          <div class="subtab-bar">
            <button type="button" class="subtab-btn ${!state.heatmapCompact ? 'is-active' : ''}" data-hm-mode="full">Full $</button>
            <button type="button" class="subtab-btn ${state.heatmapCompact ? 'is-active' : ''}" data-hm-mode="compact">Compact</button>
          </div>
          <button type="button" id="btn-jump-closest" class="btn btn-secondary">Jump to ${
            targetRentAnalysis ? 'Your Rent' : 'Break-Even'
          }</button>
        </div>
      </div>
      <div id="heatmap-scroll" class="table-scroll">
        <table class="data-table" id="sell-heatmap-table">
          <thead>
            <tr>
              <th class="sticky-col col-pr">P/R</th>
              <th class="sticky-col-2">Monthly rent</th>
              ${yearHeaders}
            </tr>
          </thead>
          <tbody>${heatmapRows}</tbody>
        </table>
      </div>

      <details class="inline-details" style="margin-top:12px;">
        <summary>Intermediate interpolation calculations (Workbook rows 85–88)</summary>
        <div class="inline-details-body">
          <div class="table-scroll is-auto">
            <table class="data-table">
              <thead>
                <tr>
                  <th class="sticky-col">Metric</th>
                  ${yearHeaders}
                </tr>
              </thead>
              <tbody>
                <tr><td class="sticky-col">least_positive_buy_cost</td>${lpRow}</tr>
                <tr><td class="sticky-col">least_positive_buy_PR</td>${lpPrRow}</tr>
                <tr><td class="sticky-col">least_negative_buy_cost</td>${lnRow}</tr>
                <tr><td class="sticky-col">least_negative_buy_PR</td>${lnPrRow}</tr>
              </tbody>
            </table>
          </div>
        </div>
      </details>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">30-Year Outlook — Never Selling (Rows 92–171)</h2>
          <p class="card-subtitle">
            Grid break-even: <strong>${fmtPR(neverSell.gridBreakEvenPR)} P/R</strong> (${fmtCurrency(neverSell.gridBreakEvenRent, 2)}/mo)
            &middot; Exact unclamped: <strong>${fmtPR(neverSell.exactBreakEvenPR)} P/R</strong> (${fmtCurrency(neverSell.exactBreakEvenRent, 2)}/mo)
            ${oobBadgeHtml(neverSell.outOfBounds, 49.5)}
            &middot; ${inputs.strictWorkbookMode ? 'Strict (+B91 deposit)' : 'Fixed (−B91 deposit)'}
          </p>
        </div>
      </div>
      <div class="table-scroll is-short">
        <table class="data-table">
          <thead>
            <tr>
              <th class="sticky-col col-pr">P/R</th>
              <th>Monthly rent ($/mo)</th>
              <th>Savings from BUY (Nominal $)</th>
              <th>In today's dollars ($)</th>
            </tr>
          </thead>
          <tbody>${nsTableRows}</tbody>
        </table>
      </div>
      <details class="inline-details" style="margin-top:12px;">
        <summary>Intermediate never-sell interpolation (Workbook L93:M94)</summary>
        <div class="inline-details-body">
          <table class="data-table" style="width:auto;min-width:340px;">
            <thead>
              <tr><th style="text-align:left;">Metric</th><th>Savings</th><th>P/R</th></tr>
            </thead>
            <tbody>
              <tr>
                <td style="text-align:left;">least_positive_buy</td>
                <td>${fmtAccounting(neverSell.intermediate.leastPosCost, 2)}</td>
                <td>${neverSell.intermediate.leastPosPR.toFixed(2)}</td>
              </tr>
              <tr>
                <td style="text-align:left;">least_negative_buy</td>
                <td>${fmtAccounting(neverSell.intermediate.leastNegCost, 2)}</td>
                <td>${neverSell.intermediate.leastNegPR.toFixed(2)}</td>
              </tr>
            </tbody>
          </table>
        </div>
      </details>
    </div>
  `;

  panels.comparison.querySelectorAll('[data-hm-mode]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.heatmapCompact = btn.dataset.hmMode === 'compact';
      renderComparison(state.lastResult);
    });
  });

  panels.comparison.querySelectorAll('#sell-heatmap-table tbody tr[data-pr]').forEach((tr) => {
    tr.addEventListener('click', () => {
      state.selectedPR = Number(tr.dataset.pr);
      panels.comparison
        .querySelectorAll('#sell-heatmap-table tbody tr.is-selected')
        .forEach((el) => el.classList.remove('is-selected'));
      tr.classList.add('is-selected');
    });
  });

  const btnJump = document.getElementById('btn-jump-closest');
  if (btnJump) {
    btnJump.addEventListener('click', () => {
      const container = document.getElementById('heatmap-scroll');
      const targetRow =
        container.querySelector('tr.is-target') || container.querySelector('tr.is-selected');
      if (targetRow) {
        targetRow.scrollIntoView({ block: 'center', behavior: 'smooth' });
      }
    });
  }
}

function renderOwnTab(result) {
  const { constants, years, rows } = result.own;
  const { inputs } = result;
  const yearHeaders = years.map((y) => `<th>Yr ${y}</th>`).join('');

  const sections = [
    {
      title: 'Core mortgage costs / stats',
      items: [
        { label: 'Home value (Row 15)', arr: rows.homeValue },
        { label: 'Mortgage principal (Row 16)', arr: rows.mortgagePrincipal },
        { label: 'Interest paid (Row 17)', arr: rows.interestPaid },
        { label: 'Principal paid (Row 18)', arr: rows.principalPaid },
        { label: 'Inflation-linked costs (Row 20)', arr: rows.inflationLinkedCosts },
        { label: 'Assessed property tax (Row 21)', arr: rows.assessedPropertyTax },
        { label: 'Property tax w/out Prop 13 (Row 22)', arr: rows.propertyTaxWithoutProp13 },
      ],
    },
    {
      title: 'Inflation-adjusted tax numbers',
      items: [
        { label: 'Federal standard deduction (Row 26)', arr: rows.fedStdDed },
        { label: 'Federal SALT limit (Row 27)', arr: rows.fedSaltLimit },
        { label: 'State income taxes paid, before mortgage (Row 28)', arr: rows.stateTaxBefore },
        { label: 'State income taxes paid, after mortgage (Row 29)', arr: rows.stateTaxAfter },
        { label: 'Additional itemizations — Federal (Row 30)', arr: rows.fedOtherItem },
        { label: 'State standard deduction (Row 31)', arr: rows.stateStdDed },
        {
          label: `State additional itemizations (Row 32 — ${inputs.strictWorkbookMode ? 'strict: =B30' : 'fixed: =B22'})`,
          arr: rows.stateOtherItem,
        },
      ],
    },
    {
      title: 'Federal taxes',
      items: [
        { label: 'Property tax itemization, SALT limited (Row 35)', arr: rows.fedPropTaxItem },
        { label: 'Mortgage itemization (Row 36)', arr: rows.fedMortItem },
        { label: 'Total itemizations w/ housing (Row 37)', arr: rows.fedTotalItemWithHousing },
        { label: 'Total itemizations w/out housing (Row 38)', arr: rows.fedTotalItemWithoutHousing },
        { label: 'Federal taxable income reduction (Row 39)', arr: rows.fedTaxableReduction },
        { label: 'Federal taxes reduction (Row 40)', arr: rows.fedTaxReduction, total: true },
      ],
    },
    {
      title: 'State taxes',
      items: [
        { label: 'State mortgage itemization (Row 43)', arr: rows.stateMortItem },
        { label: 'State taxable income reduction (Row 44)', arr: rows.stateTaxableReduction },
        { label: 'State taxes reduction (Row 45)', arr: rows.stateTaxReduction, total: true },
      ],
    },
    {
      title: 'Annual net costs',
      items: [
        { label: 'Total income tax reductions, fed + state (Row 48)', arr: rows.totalTaxReduction },
        { label: 'Total gross costs (Row 49)', arr: rows.totalGrossCosts },
        { label: 'NET costs after tax reduction (Row 50)', arr: rows.netAnnualCosts, total: true },
      ],
    },
    {
      title: 'Cumulative cost & selling with cap gains taxes',
      items: [
        { label: 'Total paid w/ investment loss (Row 53)', arr: rows.totalPaidWithInvLoss },
        { label: 'Net worth reduced — no sell (Row 54)', arr: rows.netWorthReducedNoSell, total: true },
        { label: 'Net worth reduced w/ selling closing costs (Row 55)', arr: rows.netWorthReducedWithClosing },
        { label: 'Cap gains taxes on sell (Row 60)', arr: rows.capGainsTaxOnSell },
        { label: 'Net worth reduction adj w/ cap gains (Row 61)', arr: rows.netWorthReducedAdjCapGains, total: true },
      ],
    },
  ];

  const bodyHtml = sections
    .map((sec) => {
      const head = `<tr class="is-section-row"><td colspan="32">${escapeHtml(sec.title)}</td></tr>`;
      const lines = sec.items
        .map(
          (item) =>
            `<tr class="${item.total ? 'is-total-row' : ''}">
              <td class="sticky-col col-label">${escapeHtml(item.label)}</td>
              ${item.arr.map((v) => `<td>${fmtAccounting(v, 2)}</td>`).join('')}
            </tr>`
        )
        .join('');
      return head + lines;
    })
    .join('');

  panels.own.innerHTML = `
    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">Computed Constants (Own yearly Calc!B3:B9, B58:B59)</h2>
          <p class="card-subtitle">Annual mortgage compounding matches the workbook formula: <code>r / (1 - (1+r)^-n)</code>.</p>
        </div>
      </div>
      <div class="constants-strip">
        <div class="constant-tile">
          <div class="constant-tile-label">Down payment (B3)</div>
          <div class="constant-tile-val">${fmtCurrency(constants.downPayment, 2)}</div>
        </div>
        <div class="constant-tile">
          <div class="constant-tile-label">Initial mortgage (B4)</div>
          <div class="constant-tile-val">${fmtCurrency(constants.initMortgage, 2)}</div>
        </div>
        <div class="constant-tile">
          <div class="constant-tile-label">Fixed-rate pmt % (B5)</div>
          <div class="constant-tile-val">${fmtPercent(constants.fixedRatePct, 2)}</div>
        </div>
        <div class="constant-tile">
          <div class="constant-tile-label">Annual payment (B6)</div>
          <div class="constant-tile-val">${fmtCurrency(constants.fixedAnnualPmt, 2)}</div>
        </div>
        <div class="constant-tile">
          <div class="constant-tile-label">Inflation-linked costs (B8)</div>
          <div class="constant-tile-val">${fmtCurrency(constants.initInflCosts, 2)}</div>
        </div>
        <div class="constant-tile">
          <div class="constant-tile-label">Total initial costs (B9)</div>
          <div class="constant-tile-val">${fmtCurrency(constants.totalInitCosts, 2)}</div>
        </div>
        <div class="constant-tile">
          <div class="constant-tile-label">Overall cap gains (B58)</div>
          <div class="constant-tile-val">${fmtPercent(constants.overallCapGains, 2)}</div>
        </div>
        <div class="constant-tile">
          <div class="constant-tile-label">Cap gains exclusion (B59)</div>
          <div class="constant-tile-val">${fmtCurrency(constants.capGainsExcl, 2)}</div>
        </div>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">Yearly Ownership Schedule (Years 0–30)</h2>
          <p class="card-subtitle">All currency amounts in nominal dollars; Year 0 cash flows enter Year 1 cumulative totals.</p>
        </div>
      </div>
      <div class="table-scroll">
        <table class="data-table">
          <thead>
            <tr>
              <th class="sticky-col col-label">Line Item</th>
              ${yearHeaders}
            </tr>
          </thead>
          <tbody>${bodyHtml}</tbody>
        </table>
      </div>
    </div>
  `;
}

function renderRentTab(result) {
  const { rent, comparison } = result;
  const yearHeaders = rent.years.map((y) => `<th>Yr ${y}</th>`).join('');
  const extraRow = rent.extraCosts.map((v) => `<td>${fmtAccounting(v, 2)}</td>`).join('');

  const filterNum = Number(state.rentFilterPR);
  const hasFilter = state.rentFilterPR.trim() !== '' && Number.isFinite(filterNum);
  const isTotal = state.rentSubTab === 'total';
  const matrix = isTotal ? rent.totalPaid : rent.annualRent;

  const rowsHtml = rent.prRatios
    .map((pr, i) => {
      if (hasFilter && Math.abs(pr - filterNum) > 2.51) return '';
      const isTarget =
        comparison.targetRentAnalysis && comparison.targetRentAnalysis.closestRentIndex === i;
      const cells = matrix[i].map((v) => `<td>${fmtAccounting(v, 2)}</td>`).join('');
      return `<tr class="${isTarget ? 'is-target' : ''}">
        <td class="sticky-col col-pr">${pr.toFixed(1)}</td>
        ${cells}
      </tr>`;
    })
    .join('');

  panels.rent.innerHTML = `
    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">Additional Renter Costs per Year (Inflation-Increasing, Row 86)</h2>
          <p class="card-subtitle">Starts at Renter's insurance (<code>Inputs!B41</code>) and grows by inflation each year.</p>
        </div>
      </div>
      <div class="table-scroll is-auto">
        <table class="data-table">
          <thead>
            <tr><th class="sticky-col">Year</th>${yearHeaders}</tr>
          </thead>
          <tbody>
            <tr><td class="sticky-col">Costs</td>${extraRow}</tr>
          </tbody>
        </table>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">${
            isTotal
              ? 'Total Paid incl. Investment Opportunity Cost (Rows 90–169)'
              : 'Annual Rent Paid per Year (Rows 3–82)'
          }</h2>
          <p class="card-subtitle">${
            isTotal
              ? 'Year 0 is the security deposit; each subsequent year compounds at post-tax investment returns.'
              : 'Year 0 = Home price / (P/R); compounds annually by Rental Appreciation %.'
          }</p>
        </div>
        <div class="filter-bar">
          <div class="subtab-bar">
            <button type="button" class="subtab-btn ${isTotal ? 'is-active' : ''}" data-rent-sub="total">Total Paid w/ Opp. Cost</button>
            <button type="button" class="subtab-btn ${!isTotal ? 'is-active' : ''}" data-rent-sub="annual">Annual Rent Paid</button>
          </div>
          <input
            type="number"
            id="input-rent-filter"
            class="filter-input"
            step="0.5"
            min="10.5"
            max="49.5"
            placeholder="Near P/R (±2.5)"
            value="${escapeHtml(state.rentFilterPR)}"
            aria-label="Filter P/R ratio within plus or minus 2.5"
          />
        </div>
      </div>
      <div class="table-scroll">
        <table class="data-table">
          <thead>
            <tr>
              <th class="sticky-col col-pr">P/R</th>
              ${yearHeaders}
            </tr>
          </thead>
          <tbody>${rowsHtml || `<tr><td colspan="32" style="text-align:center;padding:18px;">No P/R rows within ±2.5 of ${escapeHtml(state.rentFilterPR)}</td></tr>`}</tbody>
        </table>
      </div>
    </div>
  `;

  panels.rent.querySelectorAll('[data-rent-sub]').forEach((btn) => {
    btn.addEventListener('click', () => {
      state.rentSubTab = btn.dataset.rentSub;
      renderRentTab(state.lastResult);
    });
  });

  const filterInput = document.getElementById('input-rent-filter');
  if (filterInput) {
    filterInput.addEventListener('input', () => {
      state.rentFilterPR = filterInput.value;
      const selStart = filterInput.selectionStart;
      renderRentTab(state.lastResult);
      const next = document.getElementById('input-rent-filter');
      if (next) {
        next.focus();
        try {
          next.setSelectionRange(selStart, selStart);
        } catch {
          // ignore on number inputs
        }
      }
    });
  }
}

function renderNotesTab(result) {
  const { inputs } = result;
  const rowsHtml = INPUT_METADATA.map((sec) => {
    const head = `<tr class="is-section-row"><td colspan="4">${escapeHtml(sec.title)}</td></tr>`;
    const fields = sec.fields
      .map((f) => {
        const isLinked = f.linkKey ? Boolean(inputs[f.linkKey]) : false;
        const val = toDisplayInputValue(f, inputs[f.key]);
        const prefix = f.unit === 'currency' ? '<span class="input-affix prefix">$</span>' : '';
        const suffix =
          f.unit === 'percent'
            ? '<span class="input-affix suffix">%</span>'
            : f.unit === 'years'
            ? '<span class="input-affix suffix">yrs</span>'
            : '';
        const linkHtml = f.linkKey
          ? `<label class="link-toggle" style="margin-top:4px;"><input type="checkbox" data-link-key="${f.linkKey}" ${
              isLinked ? 'checked' : ''
            } /><span>Auto-link <code>${escapeHtml(f.linkFormula)}</code></span></label>`
          : '';
        return `<tr>
          <td><strong>${escapeHtml(f.label)}</strong></td>
          <td><code>${escapeHtml(f.cell)}</code></td>
          <td>
            <div class="input-wrap ${isLinked ? 'is-linked' : ''}">
              ${prefix}
              <input type="number" data-key="${f.key}" step="${f.step}" value="${escapeHtml(val)}" ${
          isLinked ? 'disabled' : ''
        } aria-label="${escapeHtml(f.label)}" />
              ${suffix}
            </div>
            ${linkHtml}
          </td>
          <td class="inline-note-cell">${linkifyNote(f.note) || '<span class="txt-muted">—</span>'}</td>
        </tr>`;
      })
      .join('');
    return head + fields;
  }).join('');

  panels.notes.innerHTML = `
    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">Workbook Fixes, Assumptions &amp; Limitations</h2>
          <p class="card-subtitle">Verified cell-by-cell against all 8,153 numeric cells in <code>Copy of Buy_Rent calculator.xlsx</code>.</p>
        </div>
      </div>
      <div class="notes-grid">
        <div class="note-box">
          <h3><span class="badge badge-fixed">3 Default Fixes</span> Bug-Fixed Default Mode</h3>
          <ul>
            <li><strong>State itemizations (<code>Inputs!B22</code>):</strong> Workbook cell <code>Own!B32</code> referenced Federal non-SALT itemizations (<code>=B30</code>, $15,000) instead of <code>Inputs!B22</code> ($0). Fixed by default.</li>
            <li><strong>Mortgage term payoff (<code>Inputs!B6</code>):</strong> Workbook continued subtracting principal payments past the loan length if changed from 30 yrs (creating negative balances). Fixed mode clamps balance at $0 and stops P&amp;I after <code>B6</code> years (also handles 0% APR and 100% down).</li>
            <li><strong>Never-sell deposit sign (<code>Comparison!B93:B171</code>):</strong> Workbook added <code>+Rent!B91</code> instead of subtracting it like the Sell model. Fixed mode subtracts the security deposit consistently.</li>
          </ul>
          <p>Toggle <strong>Strict Excel Parity</strong> in the header to compare against the original spreadsheet formulas verbatim.</p>
        </div>

        <div class="note-box">
          <h3><span class="badge badge-info">Model Notes</span> Intentional Workbook Conventions Kept</h3>
          <ul>
            <li><strong>Raw inflation precision:</strong> <code>Inputs!B13</code> stores <code>0.025</code> (2.50%) even though Excel's <code>0%</code> format displays <code>3%</code>. The app uses exact <code>2.50%</code>.</li>
            <li><strong>Annual mortgage compounding:</strong> Payment rate uses <code>r / (1 - (1+r)^-n)</code> annually rather than monthly compounding.</li>
            <li><strong>Today's-dollar discounting:</strong> Real dollars multiply by <code>(1 - inflation)^y</code> rather than dividing by <code>(1 + inflation)^y</code>.</li>
            <li><strong>Fixed cap gains exclusion:</strong> <code>Own!B59</code> ($500,000) is uninflated and exposed here as an editable input.</li>
            <li><strong>Unlinked/scratch cells:</strong> Unreferenced cells <code>Inputs!A61:A62</code> and errored scratch block <code>Comparison!Y140:AD171</code> (<code>#DIV/0!</code>) are omitted.</li>
          </ul>
        </div>

        <div class="note-box">
          <h3><span class="badge badge-oob">Limitations</span> Bounds &amp; Tax Approximations</h3>
          <ul>
            <li><strong>Grid bounds:</strong> The original workbook's 0.5-step sensitivity grid stops at <code>10.5–44.0</code> P/R (Sell) and <code>10.5–49.5</code> P/R (Never Sell). When inputs push the answer outside these bounds, this app flags it and displays the <strong>exact closed-form unclamped P/R &amp; rent</strong>.</li>
            <li><strong>Flat marginal rates:</strong> Does not model progressive tax bracket straddling on large capital gains or Alternative Minimum Tax (AMT).</li>
            <li><strong>California itemized phaseout:</strong> As noted in <code>Inputs!C25</code>, high-income CA itemized deduction phaseouts (&gt;$194k single / &gt;$390k married) are not modeled.</li>
          </ul>
        </div>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <h2 class="card-title">All Editable Inputs &amp; Original Author Notes</h2>
          <p class="card-subtitle">Edits here stay synchronized with the left sidebar.</p>
        </div>
      </div>
      <div class="table-scroll is-auto">
        <table class="data-table inline-input-table">
          <thead>
            <tr>
              <th style="text-align:left;">Parameter</th>
              <th style="text-align:left;">Workbook Cell</th>
              <th style="text-align:left;">Value</th>
              <th style="text-align:left;">Original Workbook Note</th>
            </tr>
          </thead>
          <tbody>${rowsHtml}</tbody>
        </table>
      </div>
    </div>
  `;
}

function renderActiveTab(result) {
  switch (state.activeTab) {
    case 'overview':
      renderOverview(result);
      break;
    case 'comparison':
      renderComparison(result);
      break;
    case 'own':
      renderOwnTab(result);
      break;
    case 'rent':
      renderRentTab(result);
      break;
    case 'notes':
      renderNotesTab(result);
      break;
  }
}

function recomputeAndRender(skipInputEl = null) {
  const result = calculateModel(state.rawInputs);
  state.lastResult = result;
  syncInputControls(result.inputs, skipInputEl);
  renderActiveTab(result);
}

function setActiveTab(tabName) {
  state.activeTab = tabName;
  for (const btn of tabButtons) {
    const active = btn.dataset.tab === tabName;
    btn.classList.toggle('is-active', active);
    btn.setAttribute('aria-selected', String(active));
    btn.tabIndex = active ? 0 : -1;
  }
  for (const [key, panel] of Object.entries(panels)) {
    panel.hidden = key !== tabName;
  }
  if (state.lastResult) {
    renderActiveTab(state.lastResult);
  }
}

/* ---------------- Event Binding ---------------- */

function handleFieldInput(e) {
  const target = e.target;
  if (!(target instanceof HTMLInputElement)) return;

  if (target.dataset.linkKey) {
    const linkKey = target.dataset.linkKey;
    state.rawInputs[linkKey] = target.checked;
    // When unlinking, snapshot current resolved value so field doesn't jump
    if (!target.checked) {
      const resolved = resolveInputs(state.rawInputs);
      if (linkKey === 'linkRentAppr') state.rawInputs.rentAppr = resolved.rentAppr;
      if (linkKey === 'linkStateCapGains') state.rawInputs.stateCapGains = resolved.stateCapGains;
      if (linkKey === 'linkPropTaxCap') state.rawInputs.propTaxMaxInc = resolved.propTaxMaxInc;
    }
    recomputeAndRender();
    return;
  }

  const key = target.dataset.key;
  if (!key || !FIELD_BY_KEY[key]) return;
  if (target.value.trim() === '') return; // don't break mid-edit
  const field = FIELD_BY_KEY[key];
  const parsed = fromDisplayInputValue(field, target.value);
  if (parsed === null) return;
  state.rawInputs[key] = parsed;
  recomputeAndRender(target);
}

function handleFieldBlur(e) {
  const target = e.target;
  if (!(target instanceof HTMLInputElement)) return;
  const key = target.dataset.key;
  if (!key || !FIELD_BY_KEY[key]) return;
  const field = FIELD_BY_KEY[key];
  const resolved = resolveInputs(state.rawInputs);
  target.value = toDisplayInputValue(field, resolved[key]);
}

function init() {
  buildSidebarInputs();

  // Delegate input/change/blur from sidebar & notes tab
  sidebarSections.addEventListener('input', handleFieldInput);
  sidebarSections.addEventListener('change', handleFieldInput);
  sidebarSections.addEventListener('blur', handleFieldBlur, true);
  panels.notes.addEventListener('input', handleFieldInput);
  panels.notes.addEventListener('change', handleFieldInput);
  panels.notes.addEventListener('blur', handleFieldBlur, true);

  // Target rent
  inputTargetRent.addEventListener('input', () => {
    const val = inputTargetRent.value.trim();
    state.rawInputs.targetMonthlyRent = val === '' ? null : Number(val);
    recomputeAndRender(inputTargetRent);
  });
  btnClearTarget.addEventListener('click', () => {
    state.rawInputs.targetMonthlyRent = null;
    inputTargetRent.value = '';
    recomputeAndRender();
  });

  // Expand / collapse all sections
  btnExpandAll.addEventListener('click', () => {
    sidebarSections.querySelectorAll('details').forEach((d) => {
      d.open = true;
    });
  });
  btnCollapseAll.addEventListener('click', () => {
    sidebarSections.querySelectorAll('details').forEach((d) => {
      d.open = false;
    });
  });

  // Sidebar toggle
  btnToggleSidebar.addEventListener('click', () => {
    const collapsed = appShell.classList.toggle('sidebar-collapsed');
    btnToggleSidebar.setAttribute('aria-expanded', String(!collapsed));
  });

  // Calculation mode toggle
  btnModeFixed.addEventListener('click', () => {
    state.rawInputs.strictWorkbookMode = false;
    recomputeAndRender();
  });
  btnModeStrict.addEventListener('click', () => {
    state.rawInputs.strictWorkbookMode = true;
    recomputeAndRender();
  });

  // Reset defaults
  btnReset.addEventListener('click', () => {
    state.rawInputs = { ...WORKBOOK_DEFAULTS };
    state.selectedPR = null;
    inputTargetRent.value = '';
    recomputeAndRender();
  });

  // Tab clicks + keyboard navigation
  tabButtons.forEach((btn, idx) => {
    btn.addEventListener('click', () => setActiveTab(btn.dataset.tab));
    btn.addEventListener('keydown', (e) => {
      let nextIdx = null;
      if (e.key === 'ArrowRight') nextIdx = (idx + 1) % tabButtons.length;
      else if (e.key === 'ArrowLeft') nextIdx = (idx - 1 + tabButtons.length) % tabButtons.length;
      else if (e.key === 'Home') nextIdx = 0;
      else if (e.key === 'End') nextIdx = tabButtons.length - 1;
      if (nextIdx !== null) {
        e.preventDefault();
        tabButtons[nextIdx].focus();
        setActiveTab(tabButtons[nextIdx].dataset.tab);
      }
    });
  });

  recomputeAndRender();
}

init();
})(typeof globalThis !== 'undefined' ? globalThis : this);
