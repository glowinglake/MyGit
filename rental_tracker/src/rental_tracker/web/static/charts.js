/* Pure-SVG HiDPI charts with interactive mouseover tooltips (100% offline). */
(function () {
  "use strict";

  function fmtMoney(v) {
    if (v == null || isNaN(v)) return "—";
    return "$" + Math.round(v).toLocaleString("en-US");
  }

  function showTooltip(tooltipEl, x, y, html) {
    if (!tooltipEl) return;
    tooltipEl.innerHTML = html;
    tooltipEl.hidden = false;
    const pad = 14;
    let left = x + pad;
    let top = y - 16;
    const rect = tooltipEl.getBoundingClientRect();
    if (left + rect.width > window.innerWidth - 10) left = x - rect.width - pad;
    if (top < 8) top = y + pad;
    tooltipEl.style.left = `${left}px`;
    tooltipEl.style.top = `${top}px`;
  }

  function hideTooltip(tooltipEl) {
    if (tooltipEl) tooltipEl.hidden = true;
  }

  function niceMax(val) {
    if (!val || val <= 0) return 10;
    const mag = Math.pow(10, Math.floor(Math.log10(val)));
    const norm = val / mag;
    if (norm <= 1.5) return 1.5 * mag;
    if (norm <= 2) return 2 * mag;
    if (norm <= 5) return 5 * mag;
    return 10 * mag;
  }

  function shortPeriod(label) {
    if (!label) return "";
    if (label.length === 7) {
      const names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
      const m = parseInt(label.slice(5, 7), 10);
      return names[m - 1] || label;
    }
    return label.slice(5);
  }

  function renderSparkline(points, width = 94, height = 22) {
    const valid = (points || []).filter((p) => p && p.price != null);
    if (valid.length === 0) return "";
    if (valid.length === 1) {
      return `<svg width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" aria-hidden="true"><line x1="2" y1="${height/2}" x2="${width-4}" y2="${height/2}" stroke="#cbd5e1" stroke-width="1.5"/><circle cx="${width-4}" cy="${height/2}" r="2.6" fill="#006aff"/></svg>`;
    }
    const vals = valid.map((p) => p.price);
    const min = Math.min(...vals);
    const max = Math.max(...vals);
    const span = Math.max(1, max - min);
    const padX = 3;
    const padY = 4;
    const coords = valid.map((p, i) => {
      const x = padX + (i / (valid.length - 1)) * (width - padX * 2);
      const y = height - padY - ((p.price - min) / span) * (height - padY * 2);
      return [x, y];
    });
    const d = coords.map(([x, y], i) => `${i === 0 ? "M" : "L"}${x.toFixed(1)},${y.toFixed(1)}`).join(" ");
    const dropped = vals[vals.length - 1] < vals[0];
    const stroke = dropped ? "#0d8a52" : "#006aff";
    const last = coords[coords.length - 1];
    return `<svg width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" aria-hidden="true"><path d="${d}" fill="none" stroke="${stroke}" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"/><circle cx="${last[0].toFixed(1)}" cy="${last[1].toFixed(1)}" r="2.6" fill="${stroke}"/></svg>`;
  }

  function renderInventoryChart(host, series, tooltipEl) {
    if (!host) return;
    if (!series || !series.length) {
      host.innerHTML = `<div class="chart-empty">No time-series data for current filters</div>`;
      return;
    }
    const W = 600, H = 205;
    const m = { top: 14, right: 14, bottom: 28, left: 42 };
    const pw = W - m.left - m.right;
    const ph = H - m.top - m.bottom;

    const maxVal = niceMax(Math.max(...series.map((s) => Math.max(s.active_count || 0, s.new_listings || 0, s.closed_listings || 0))));
    const n = series.length;
    const xAt = (i) => (n === 1 ? m.left + pw / 2 : m.left + (i / (n - 1)) * pw);
    const yAt = (v) => m.top + ph - (v / maxVal) * ph;

    let grid = "";
    for (let k = 0; k <= 4; k++) {
      const val = (maxVal / 4) * k;
      const y = yAt(val);
      grid += `<line x1="${m.left}" y1="${y}" x2="${W - m.right}" y2="${y}" stroke="#edf1f7" stroke-width="1"/>`;
      grid += `<text x="${m.left - 8}" y="${y + 4}" text-anchor="end" font-size="10.5" fill="#6f7e94">${Math.round(val)}</text>`;
    }

    const barSlot = Math.max(4, Math.min(20, pw / Math.max(n, 4) * 0.28));
    let bars = "";
    series.forEach((s, i) => {
      const cx = xAt(i);
      const nh = ph - (yAt(s.new_listings || 0) - m.top);
      const ch = ph - (yAt(s.closed_listings || 0) - m.top);
      bars += `<rect x="${(cx - barSlot - 1).toFixed(1)}" y="${yAt(s.new_listings || 0).toFixed(1)}" width="${barSlot.toFixed(1)}" height="${Math.max(0, nh).toFixed(1)}" rx="2" fill="#0d8a52" opacity="0.72"/>`;
      bars += `<rect x="${(cx + 1).toFixed(1)}" y="${yAt(s.closed_listings || 0).toFixed(1)}" width="${barSlot.toFixed(1)}" height="${Math.max(0, ch).toFixed(1)}" rx="2" fill="#94a3b8" opacity="0.72"/>`;
    });

    const linePts = series.map((s, i) => `${xAt(i).toFixed(1)},${yAt(s.active_count || 0).toFixed(1)}`);
    const areaPath = `M${xAt(0).toFixed(1)},${(m.top + ph).toFixed(1)} L${linePts.join(" L")} L${xAt(n - 1).toFixed(1)},${(m.top + ph).toFixed(1)} Z`;
    const linePath = `M${linePts.join(" L")}`;

    const labelStep = Math.max(1, Math.ceil(n / 12));
    const xLabels = series.map((s, i) => {
      if (i % labelStep !== 0 && i !== n - 1) return "";
      return `<text x="${xAt(i).toFixed(1)}" y="${H - 8}" text-anchor="middle" font-size="10.5" fill="#6f7e94">${shortPeriod(s.period)}</text>`;
    }).join("");

    const hits = series.map((s, i) => {
      const x = xAt(i);
      const hw = n === 1 ? pw : pw / n;
      return `<rect class="chart-hit" data-idx="${i}" x="${(x - hw / 2).toFixed(1)}" y="${m.top}" width="${hw.toFixed(1)}" height="${ph}" fill="transparent"/>`;
    }).join("");

    host.innerHTML = `<svg viewBox="0 0 ${W} ${H}">
      ${grid}
      <path d="${areaPath}" fill="#006aff" opacity="0.09"/>
      ${bars}
      <path d="${linePath}" fill="none" stroke="#006aff" stroke-width="2.2" stroke-linejoin="round"/>
      ${series.map((s, i) => `<circle cx="${xAt(i).toFixed(1)}" cy="${yAt(s.active_count || 0).toFixed(1)}" r="2.8" fill="#006aff"/>`).join("")}
      ${xLabels}
      ${hits}
    </svg>`;

    host.querySelectorAll(".chart-hit").forEach((el) => {
      el.addEventListener("mousemove", (e) => {
        const s = series[parseInt(el.dataset.idx, 10)];
        showTooltip(
          tooltipEl,
          e.clientX,
          e.clientY,
          `<strong>${s.period}</strong><br/>Active: ${s.active_count}<br/>New: ${s.new_listings} · Closed: ${s.closed_listings}<br/>Price drops: ${s.price_drop_events}`
        );
      });
      el.addEventListener("mouseleave", () => hideTooltip(tooltipEl));
    });
  }

  function renderRentTrendChart(host, series, tooltipEl) {
    if (!host) return;
    const valid = (series || []).filter((s) => s.median_rent != null || s.zori_benchmark != null);
    if (!valid.length) {
      host.innerHTML = `<div class="chart-empty">No rent trend data for current filters</div>`;
      return;
    }
    const W = 600, H = 205;
    const m = { top: 14, right: 14, bottom: 28, left: 54 };
    const pw = W - m.left - m.right;
    const ph = H - m.top - m.bottom;

    const allVals = [];
    series.forEach((s) => {
      if (s.median_rent != null) allVals.push(s.median_rent);
      if (s.mean_rent != null) allVals.push(s.mean_rent);
      if (s.zori_benchmark != null) allVals.push(s.zori_benchmark);
    });
    const rawMin = Math.min(...allVals);
    const rawMax = Math.max(...allVals);
    const minVal = Math.max(0, Math.floor((rawMin * 0.9) / 250) * 250);
    const maxVal = Math.ceil((rawMax * 1.06) / 250) * 250;
    const span = Math.max(500, maxVal - minVal);

    const n = series.length;
    const xAt = (i) => (n === 1 ? m.left + pw / 2 : m.left + (i / (n - 1)) * pw);
    const yAt = (v) => m.top + ph - ((v - minVal) / span) * ph;

    let grid = "";
    for (let k = 0; k <= 4; k++) {
      const val = minVal + (span / 4) * k;
      const y = yAt(val);
      grid += `<line x1="${m.left}" y1="${y}" x2="${W - m.right}" y2="${y}" stroke="#edf1f7" stroke-width="1"/>`;
      grid += `<text x="${m.left - 8}" y="${y + 4}" text-anchor="end" font-size="10.5" fill="#6f7e94">$${(val / 1000).toFixed(1)}k</text>`;
    }

    const buildPath = (key) => {
      let d = "";
      let started = false;
      series.forEach((s, i) => {
        const v = s[key];
        if (v == null) { started = false; return; }
        d += `${started ? "L" : "M"}${xAt(i).toFixed(1)},${yAt(v).toFixed(1)} `;
        started = true;
      });
      return d.trim();
    };

    const medPath = buildPath("median_rent");
    const meanPath = buildPath("mean_rent");
    const zoriPath = buildPath("zori_benchmark");

    const labelStep = Math.max(1, Math.ceil(n / 12));
    const xLabels = series.map((s, i) => {
      if (i % labelStep !== 0 && i !== n - 1) return "";
      return `<text x="${xAt(i).toFixed(1)}" y="${H - 8}" text-anchor="middle" font-size="10.5" fill="#6f7e94">${shortPeriod(s.period)}</text>`;
    }).join("");

    const hits = series.map((s, i) => {
      const x = xAt(i);
      const hw = n === 1 ? pw : pw / n;
      return `<rect class="chart-hit" data-idx="${i}" x="${(x - hw / 2).toFixed(1)}" y="${m.top}" width="${hw.toFixed(1)}" height="${ph}" fill="transparent"/>`;
    }).join("");

    host.innerHTML = `<svg viewBox="0 0 ${W} ${H}">
      ${grid}
      ${meanPath ? `<path d="${meanPath}" fill="none" stroke="#5b6472" stroke-width="1.6" stroke-dasharray="4 4"/>` : ""}
      ${zoriPath ? `<path d="${zoriPath}" fill="none" stroke="#0d8a52" stroke-width="2.1"/>` : ""}
      ${medPath ? `<path d="${medPath}" fill="none" stroke="#006aff" stroke-width="2.4"/>` : ""}
      ${series.map((s, i) => s.median_rent != null ? `<circle cx="${xAt(i).toFixed(1)}" cy="${yAt(s.median_rent).toFixed(1)}" r="2.8" fill="#006aff"/>` : "").join("")}
      ${xLabels}
      ${hits}
    </svg>`;

    host.querySelectorAll(".chart-hit").forEach((el) => {
      el.addEventListener("mousemove", (e) => {
        const s = series[parseInt(el.dataset.idx, 10)];
        let html = `<strong>${s.period}</strong><br/>Median: ${fmtMoney(s.median_rent)}<br/>Mean: ${fmtMoney(s.mean_rent)}`;
        if (s.zori_benchmark != null) html += `<br/>ZORI SFR: ${fmtMoney(s.zori_benchmark)}`;
        if (s.median_rent_per_sqft != null) html += `<br/>$/sqft: $${s.median_rent_per_sqft.toFixed(2)}`;
        showTooltip(tooltipEl, e.clientX, e.clientY, html);
      });
      el.addEventListener("mouseleave", () => hideTooltip(tooltipEl));
    });
  }

  function renderHistogramChart(host, bins, tooltipEl) {
    if (!host) return;
    if (!bins || !bins.length) {
      host.innerHTML = `<div class="chart-empty">No rent distribution data</div>`;
      return;
    }
    const W = 600, H = 190;
    const m = { top: 20, right: 12, bottom: 32, left: 36 };
    const pw = W - m.left - m.right;
    const ph = H - m.top - m.bottom;

    const maxCnt = niceMax(Math.max(...bins.map((b) => b.count)));
    const slot = pw / bins.length;
    const barW = Math.max(8, slot * 0.68);

    let grid = "";
    for (let k = 0; k <= 3; k++) {
      const v = (maxCnt / 3) * k;
      const y = m.top + ph - (v / maxCnt) * ph;
      grid += `<line x1="${m.left}" y1="${y}" x2="${W - m.right}" y2="${y}" stroke="#edf1f7" stroke-width="1"/>`;
      grid += `<text x="${m.left - 6}" y="${y + 4}" text-anchor="end" font-size="10.5" fill="#6f7e94">${Math.round(v)}</text>`;
    }

    const bars = bins.map((b, i) => {
      const bh = (b.count / maxCnt) * ph;
      const x = m.left + i * slot + (slot - barW) / 2;
      const y = m.top + ph - bh;
      const shortLbl = b.label.replace(/\$(\d+\.\d)k–\$(\d+\.\d)k/, "$$$1–$2k");
      return `
        <rect class="hist-bar" data-idx="${i}" x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${barW.toFixed(1)}" height="${Math.max(0, bh).toFixed(1)}" rx="3" fill="#006aff" opacity="0.86"/>
        ${b.count > 0 ? `<text x="${(x + barW / 2).toFixed(1)}" y="${(y - 4).toFixed(1)}" text-anchor="middle" font-size="10" font-weight="600" fill="#4e5d73">${b.count}</text>` : ""}
        <text x="${(x + barW / 2).toFixed(1)}" y="${H - 10}" text-anchor="middle" font-size="9.5" fill="#6f7e94">${shortLbl}</text>
      `;
    }).join("");

    host.innerHTML = `<svg viewBox="0 0 ${W} ${H}">${grid}${bars}</svg>`;
    host.querySelectorAll(".hist-bar").forEach((el) => {
      el.addEventListener("mousemove", (e) => {
        const b = bins[parseInt(el.dataset.idx, 10)];
        showTooltip(tooltipEl, e.clientX, e.clientY, `<strong>${b.label}/mo</strong><br/>${b.count} home${b.count === 1 ? "" : "s"}`);
      });
      el.addEventListener("mouseleave", () => hideTooltip(tooltipEl));
    });
  }

  function renderPropertyPriceChart(host, priceHistory, tooltipEl) {
    if (!host) return;
    const pts = (priceHistory || []).filter((p) => p && p.price != null);
    if (!pts.length) {
      host.innerHTML = `<div class="chart-empty">No price history recorded</div>`;
      return;
    }
    const W = 740, H = 175;
    const m = { top: 18, right: 20, bottom: 28, left: 56 };
    const pw = W - m.left - m.right;
    const ph = H - m.top - m.bottom;

    const vals = pts.map((p) => p.price);
    const minVal = Math.max(0, Math.floor((Math.min(...vals) * 0.92) / 100) * 100);
    const maxVal = Math.ceil((Math.max(...vals) * 1.06) / 100) * 100;
    const span = Math.max(300, maxVal - minVal);
    const n = pts.length;
    const xAt = (i) => (n === 1 ? m.left + pw / 2 : m.left + (i / (n - 1)) * pw);
    const yAt = (v) => m.top + ph - ((v - minVal) / span) * ph;

    let grid = "";
    for (let k = 0; k <= 3; k++) {
      const val = minVal + (span / 3) * k;
      const y = yAt(val);
      grid += `<line x1="${m.left}" y1="${y}" x2="${W - m.right}" y2="${y}" stroke="#edf1f7" stroke-width="1"/>`;
      grid += `<text x="${m.left - 8}" y="${y + 4}" text-anchor="end" font-size="10.5" fill="#6f7e94">${fmtMoney(val)}</text>`;
    }

    // Build step path
    let d = "";
    pts.forEach((p, i) => {
      const x = xAt(i), y = yAt(p.price);
      if (i === 0) d += `M${x.toFixed(1)},${y.toFixed(1)}`;
      else {
        const prevY = yAt(pts[i - 1].price);
        d += ` L${x.toFixed(1)},${prevY.toFixed(1)} L${x.toFixed(1)},${y.toFixed(1)}`;
      }
    });

    const dots = pts.map((p, i) => {
      const color = p.event_type === "price_change" ? "#0d8a52" : (p.event_type === "closed" ? "#5b6472" : "#006aff");
      return `<circle class="prop-dot" data-idx="${i}" cx="${xAt(i).toFixed(1)}" cy="${yAt(p.price).toFixed(1)}" r="4.5" fill="${color}" stroke="#fff" stroke-width="1.5"/>`;
    }).join("");

    const labelStep = Math.max(1, Math.ceil(n / 8));
    const labels = pts.map((p, i) => {
      if (i % labelStep !== 0 && i !== n - 1) return "";
      return `<text x="${xAt(i).toFixed(1)}" y="${H - 8}" text-anchor="middle" font-size="10" fill="#6f7e94">${p.date}</text>`;
    }).join("");

    host.innerHTML = `<svg viewBox="0 0 ${W} ${H}">${grid}<path d="${d}" fill="none" stroke="#006aff" stroke-width="2.2"/>${dots}${labels}</svg>`;
    host.querySelectorAll(".prop-dot").forEach((el) => {
      el.addEventListener("mousemove", (e) => {
        const p = pts[parseInt(el.dataset.idx, 10)];
        showTooltip(tooltipEl, e.clientX, e.clientY, `<strong>${p.date}</strong><br/>${fmtMoney(p.price)}/mo<br/>Event: ${p.event_type}`);
      });
      el.addEventListener("mouseleave", () => hideTooltip(tooltipEl));
    });
  }

  window.BayCharts = {
    renderSparkline,
    renderInventoryChart,
    renderRentTrendChart,
    renderHistogramChart,
    renderPropertyPriceChart,
  };
})();
