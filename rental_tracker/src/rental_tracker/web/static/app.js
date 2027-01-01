/* Main controller for BayRent Archive Zillow-style local web UI. */
(function () {
  "use strict";

  const state = {
    meta: null,
    activeTab: "listings",
    granularity: "month",
    groupBy: "city",
    sort: "last_seen:desc",
    page: 1,
    pageSize: 24,
    useMapBounds: false,
    mapBounds: null,
    filters: {
      search: "",
      mode: "all",
      active_from: "",
      active_to: "",
      min_price: "",
      max_price: "",
      min_beds: "",
      min_baths: "",
      property_types: ["Single Family", "Townhouse"],
      min_sqft: "",
      max_sqft: "",
      min_lot: "",
      max_lot: "",
      subregions: ["Peninsula", "South Bay"],
      status: "all",
      min_year_built: "",
      max_year_built: "",
      min_dom: "",
      source: "",
      price_drop_only: false,
    },
  };

  let bayMap = null;
  const tooltipEl = document.getElementById("svg-tooltip");

  function esc(val) {
    if (val == null) return "";
    return String(val)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function fmtMoney(v) {
    if (v == null || isNaN(v)) return "—";
    return "$" + Math.round(v).toLocaleString("en-US");
  }

  function fmtShort(v) {
    if (v == null || isNaN(v)) return "—";
    return v >= 1000 ? `$${(v / 1000).toFixed(1).replace(/\.0$/, "")}k` : `$${Math.round(v)}`;
  }

  function fmtInt(v) {
    if (v == null || isNaN(v)) return "—";
    return Math.round(v).toLocaleString("en-US");
  }

  function buildQueryParams(extras = {}) {
    const p = new URLSearchParams();
    const f = state.filters;
    if (f.search.trim()) p.set("search", f.search.trim());
    p.set("mode", f.mode);
    if (f.mode === "period") {
      if (f.active_from) p.set("active_from", f.active_from);
      if (f.active_to) p.set("active_to", f.active_to);
    }
    if (f.min_price !== "") p.set("min_price", f.min_price);
    if (f.max_price !== "") p.set("max_price", f.max_price);
    if (f.min_beds !== "") p.set("min_beds", f.min_beds);
    if (f.min_baths !== "") p.set("min_baths", f.min_baths);
    if (f.property_types.length > 0 && state.meta && f.property_types.length < state.meta.property_types.length) {
      p.set("property_types", f.property_types.join(","));
    } else if (f.property_types.length > 0 && (!state.meta || state.meta.property_types.length === 0)) {
      p.set("property_types", f.property_types.join(","));
    }
    if (f.min_sqft !== "") p.set("min_sqft", f.min_sqft);
    if (f.max_sqft !== "") p.set("max_sqft", f.max_sqft);
    if (f.min_lot !== "") p.set("min_lot", f.min_lot);
    if (f.max_lot !== "") p.set("max_lot", f.max_lot);
    if (f.subregions.length > 0 && state.meta && f.subregions.length < state.meta.subregions.length) {
      p.set("subregions", f.subregions.join(","));
    }
    if (f.status && f.status !== "all") p.set("status", f.status);
    if (f.min_year_built !== "") p.set("min_year_built", f.min_year_built);
    if (f.max_year_built !== "") p.set("max_year_built", f.max_year_built);
    if (f.min_dom !== "") p.set("min_dom", f.min_dom);
    if (f.source) p.set("source", f.source);
    if (f.price_drop_only) p.set("price_drop_only", "true");

    if (state.useMapBounds && state.mapBounds) {
      p.set("min_lat", state.mapBounds.min_lat.toFixed(5));
      p.set("max_lat", state.mapBounds.max_lat.toFixed(5));
      p.set("min_lon", state.mapBounds.min_lon.toFixed(5));
      p.set("max_lon", state.mapBounds.max_lon.toFixed(5));
    }
    Object.entries(extras).forEach(([k, v]) => {
      if (v != null && v !== "") p.set(k, v);
    });
    return p;
  }

  function updateHeaderHeightVar() {
    const hdr = document.getElementById("app-header");
    if (hdr) {
      document.documentElement.style.setProperty("--header-height", `${hdr.offsetHeight}px`);
    }
  }

  function closeAllMenus() {
    document.querySelectorAll(".popover.is-open").forEach((el) => el.classList.remove("is-open"));
    document.querySelectorAll(".filter-btn[aria-expanded='true']").forEach((btn) => btn.setAttribute("aria-expanded", "false"));
  }

  function updateFilterButtonBadges() {
    const f = state.filters;

    // 1. Period
    const bPeriod = document.getElementById("btn-filter-period");
    const lblPeriod = bPeriod.querySelector(".filter-btn-label");
    if (f.mode === "current") {
      lblPeriod.textContent = "Active Now";
      bPeriod.classList.add("is-active");
    } else if (f.mode === "period" && (f.active_from || f.active_to)) {
      lblPeriod.textContent = `${f.active_from || "…"} → ${f.active_to || "…"}`;
      bPeriod.classList.add("is-active");
    } else {
      lblPeriod.textContent = "Time Period";
      bPeriod.classList.remove("is-active");
    }

    // 2. Price
    const bPrice = document.getElementById("btn-filter-price");
    const lblPrice = bPrice.querySelector(".filter-btn-label");
    if (f.min_price !== "" || f.max_price !== "") {
      lblPrice.textContent = `${f.min_price ? fmtShort(+f.min_price) : "$0"} – ${f.max_price ? fmtShort(+f.max_price) : "Any"}`;
      bPrice.classList.add("is-active");
    } else {
      lblPrice.textContent = "Price";
      bPrice.classList.remove("is-active");
    }

    // 3. Beds & Baths
    const bBeds = document.getElementById("btn-filter-beds");
    const lblBeds = bBeds.querySelector(".filter-btn-label");
    if (f.min_beds !== "" || f.min_baths !== "") {
      const parts = [];
      if (f.min_beds !== "") parts.push(`${f.min_beds}+ BD`);
      if (f.min_baths !== "") parts.push(`${f.min_baths}+ BA`);
      lblBeds.textContent = parts.join(", ");
      bBeds.classList.add("is-active");
    } else {
      lblBeds.textContent = "Beds & Baths";
      bBeds.classList.remove("is-active");
    }

    // 4. Home Type
    const bType = document.getElementById("btn-filter-type");
    const lblType = bType.querySelector(".filter-btn-label");
    const allTypes = state.meta && state.meta.property_types.length ? state.meta.property_types : ["Single Family", "Townhouse"];
    if (f.property_types.length > 0 && f.property_types.length < allTypes.length) {
      lblType.textContent = f.property_types.length === 1 ? f.property_types[0] : `${f.property_types.length} Types`;
      bType.classList.add("is-active");
    } else {
      lblType.textContent = "Home Type";
      bType.classList.remove("is-active");
    }

    // 5. Size & Lot
    const bSize = document.getElementById("btn-filter-size");
    const lblSize = bSize.querySelector(".filter-btn-label");
    if (f.min_sqft || f.max_sqft || f.min_lot || f.max_lot) {
      const parts = [];
      if (f.min_sqft || f.max_sqft) parts.push(`${f.min_sqft || "0"}–${f.max_sqft || "∞"} sf`);
      if (f.min_lot || f.max_lot) parts.push(`Lot ${f.min_lot || "0"}+`);
      lblSize.textContent = parts.join(" · ");
      bSize.classList.add("is-active");
    } else {
      lblSize.textContent = "Size & Lot";
      bSize.classList.remove("is-active");
    }

    // 6. More
    const bMore = document.getElementById("btn-filter-more");
    const lblMore = bMore.querySelector(".filter-btn-label");
    let moreCount = 0;
    if (f.status !== "all") moreCount++;
    if (f.min_year_built || f.max_year_built) moreCount++;
    if (f.min_dom) moreCount++;
    if (f.source) moreCount++;
    if (f.price_drop_only) moreCount++;
    if (state.meta && f.subregions.length < state.meta.subregions.length) moreCount++;
    lblMore.textContent = moreCount > 0 ? `More (${moreCount})` : "More";
    bMore.classList.toggle("is-active", moreCount > 0);
  }

  function renderActiveFilterChips() {
    const host = document.getElementById("active-filter-chips");
    const chips = [];
    const f = state.filters;

    if (f.search.trim()) chips.push([`Search: "${f.search.trim()}"`, () => { f.search = ""; document.getElementById("filter-search").value = ""; }]);
    if (f.mode === "current") chips.push(["Active Now", () => { f.mode = "all"; syncInputsFromState(); }]);
    if (f.mode === "period" && (f.active_from || f.active_to)) chips.push([`Period: ${f.active_from || "…"} → ${f.active_to || "…"}`, () => { f.mode = "all"; f.active_from = ""; f.active_to = ""; syncInputsFromState(); }]);
    if (f.min_price !== "" || f.max_price !== "") chips.push([`Rent: ${f.min_price ? fmtShort(+f.min_price) : "$0"}–${f.max_price ? fmtShort(+f.max_price) : "Any"}`, () => { f.min_price = ""; f.max_price = ""; syncInputsFromState(); }]);
    if (f.min_beds !== "") chips.push([`${f.min_beds}+ Beds`, () => { f.min_beds = ""; syncInputsFromState(); }]);
    if (f.min_baths !== "") chips.push([`${f.min_baths}+ Baths`, () => { f.min_baths = ""; syncInputsFromState(); }]);
    if (f.min_sqft || f.max_sqft) chips.push([`House: ${f.min_sqft || "0"}–${f.max_sqft || "Any"} sqft`, () => { f.min_sqft = ""; f.max_sqft = ""; syncInputsFromState(); }]);
    if (f.min_lot || f.max_lot) chips.push([`Lot: ${f.min_lot || "0"}–${f.max_lot || "Any"} sqft`, () => { f.min_lot = ""; f.max_lot = ""; syncInputsFromState(); }]);
    if (f.status !== "all") chips.push([`Status: ${f.status}`, () => { f.status = "all"; syncInputsFromState(); }]);
    if (f.price_drop_only) chips.push(["Price Drops Only", () => { f.price_drop_only = false; syncInputsFromState(); }]);
    if (f.source) chips.push([`Source: ${f.source}`, () => { f.source = ""; syncInputsFromState(); }]);
    if (state.meta && f.subregions.length < state.meta.subregions.length) {
      chips.push([`Area: ${f.subregions.join(", ")}`, () => { f.subregions = [...state.meta.subregions]; syncInputsFromState(); }]);
    }
    if (state.meta && f.property_types.length < state.meta.property_types.length) {
      chips.push([`Type: ${f.property_types.join(", ")}`, () => { f.property_types = [...state.meta.property_types]; syncInputsFromState(); }]);
    }
    if (state.useMapBounds && state.mapBounds) {
      chips.push(["Map bounds active", () => {
        state.useMapBounds = false;
        document.getElementById("toggle-map-bounds").checked = false;
      }]);
    }

    if (!chips.length) {
      host.hidden = true;
      host.innerHTML = "";
      return;
    }
    host.hidden = false;
    host.innerHTML = "";
    chips.forEach(([label, onClear]) => {
      const tag = document.createElement("span");
      tag.className = "filter-tag";
      tag.innerHTML = `${esc(label)} <button type="button" aria-label="Remove filter">&times;</button>`;
      tag.querySelector("button").addEventListener("click", () => {
        onClear();
        state.page = 1;
        refreshAll();
      });
      host.appendChild(tag);
    });
  }

  function renderKpis(summary) {
    if (!summary) return;
    document.getElementById("kpi-total").textContent = fmtInt(summary.total_count);
    document.getElementById("kpi-total-sub").textContent = `${summary.active_count} act · ${summary.closed_count} clsd`;
    document.getElementById("tab-listings-count").textContent = summary.total_count;

    document.getElementById("kpi-median-rent").textContent = fmtMoney(summary.median_rent);
    document.getElementById("kpi-rent-iqr").textContent = summary.p25_rent != null
      ? `${fmtShort(summary.p25_rent)}–${fmtShort(summary.p75_rent)} IQR`
      : "—";

    document.getElementById("kpi-rpsf").textContent = summary.median_rent_per_sqft != null
      ? `$${summary.median_rent_per_sqft.toFixed(2)}`
      : "—";
    document.getElementById("kpi-size-sub").textContent = summary.median_sqft != null
      ? `Med ${fmtInt(summary.median_sqft)} sf`
      : "—";

    document.getElementById("kpi-dom").textContent = summary.median_dom != null ? `${Math.round(summary.median_dom)}d` : "—";
    document.getElementById("kpi-lot-sub").textContent = summary.median_lot_size != null
      ? `Lot ${fmtInt(summary.median_lot_size)} sf`
      : "—";

    document.getElementById("kpi-drop-pct").textContent = `${summary.price_drop_pct}%`;
    document.getElementById("kpi-drop-sub").textContent = summary.avg_price_drop != null
      ? `Avg -${fmtShort(summary.avg_price_drop)}`
      : `${summary.price_drop_count} homes`;
  }

  function shortDateWin(start, end) {
    const s = (start || "").slice(5).replace("-", "/");
    const e = (end || "").slice(5).replace("-", "/");
    return `${s}–${e}`;
  }

  function renderListings(data) {
    const grid = document.getElementById("cards-grid");
    const empty = document.getElementById("empty-state");
    const pager = document.getElementById("pagination-bar");
    const items = data.items || [];

    if (!items.length) {
      grid.innerHTML = "";
      empty.hidden = false;
      pager.hidden = true;
      const msg = document.getElementById("empty-state-msg");
      if (state.meta && state.meta.property_count === 0) {
        msg.textContent = "Your SQLite archive is empty. Load the sample 2026 Peninsula & South Bay dataset or import your own CSV/JSON.";
        document.getElementById("btn-empty-seed").hidden = false;
      } else {
        msg.textContent = "No rentals match the active filters or map area. Try widening your date range, price, or lot size.";
        document.getElementById("btn-empty-seed").hidden = true;
      }
      return;
    }

    empty.hidden = true;
    grid.innerHTML = items.map((it) => {
      const hasDrop = Number(it.price_drop_count) > 0 && Number(it.total_price_change) < 0;
      const cardCls = `listing-card ${it.status === "closed" ? "status-closed" : ""} ${hasDrop ? "has-drop" : ""}`;
      const spark = window.BayCharts.renderSparkline(it.price_sparkline, 74, 20);
      const dropBadge = hasDrop ? `<span class="badge badge-drop">↓ ${fmtMoney(Math.abs(it.total_price_change))}</span>` : "";
      const statusBadge = it.status === "active"
        ? `<span class="badge badge-active">Active</span>`
        : `<span class="badge badge-closed">Closed</span>`;
      const sqftText = it.square_footage ? `<strong>${fmtInt(it.square_footage)}</strong> sqft` : "— sqft";
      const lotText = it.lot_size ? `Lot <strong>${fmtInt(it.lot_size)}</strong>` : "";

      return `
        <article class="${cardCls}" data-pid="${it.property_id}">
          <div class="card-top-row">
            <div class="card-price">${fmtMoney(it.current_price)}<span>/mo</span></div>
            <div class="card-badges">${dropBadge}${statusBadge}</div>
          </div>
          <div class="card-specs">
            <span><strong>${it.bedrooms ?? "—"}</strong> bd</span>
            <span class="spec-sep">·</span>
            <span><strong>${it.bathrooms ?? "—"}</strong> ba</span>
            <span class="spec-sep">·</span>
            <span>${sqftText}</span>
            ${lotText ? `<span class="spec-sep">·</span><span>${lotText}</span>` : ""}
          </div>
          <div class="card-address" title="${esc(it.formatted_address)}">${esc(it.formatted_address)}</div>
          <div class="card-sub">
            <span>${esc(it.property_type || "—")} · ${esc(it.subregion || "—")}</span>
            <span>${it.rent_per_sqft != null ? `$${it.rent_per_sqft.toFixed(2)}/sf` : ""}</span>
          </div>
          <div class="card-spark-row">
            <span title="${esc(it.effective_start_date)} to ${esc(it.effective_end_date)}">${esc(shortDateWin(it.effective_start_date, it.effective_end_date))} · ${it.days_on_market ?? 0}d</span>
            ${spark}
          </div>
        </article>
      `;
    }).join("");

    grid.querySelectorAll(".listing-card").forEach((card) => {
      const pid = parseInt(card.dataset.pid, 10);
      card.addEventListener("mouseenter", () => bayMap && bayMap.highlightPin(pid, true));
      card.addEventListener("mouseleave", () => bayMap && bayMap.highlightPin(pid, false));
      card.addEventListener("click", () => openPropertyModal(pid));
    });

    if (data.total_pages > 1) {
      pager.hidden = false;
      pager.innerHTML = `
        <button type="button" class="btn btn-outline btn-sm" id="btn-prev-page" ${data.page <= 1 ? "disabled" : ""}>← Prev</button>
        <span>Page ${data.page} of ${data.total_pages} (${fmtInt(data.total)} homes)</span>
        <button type="button" class="btn btn-outline btn-sm" id="btn-next-page" ${data.page >= data.total_pages ? "disabled" : ""}>Next →</button>
      `;
      const prev = document.getElementById("btn-prev-page");
      const next = document.getElementById("btn-next-page");
      if (prev) prev.addEventListener("click", () => { if (state.page > 1) { state.page--; loadListings(); } });
      if (next) next.addEventListener("click", () => { if (state.page < data.total_pages) { state.page++; loadListings(); } });
    } else {
      pager.hidden = true;
    }
  }

  function renderAggregates(data) {
    renderKpis(data.summary);
    window.BayCharts.renderInventoryChart(document.getElementById("chart-inventory"), data.time_series, tooltipEl);
    window.BayCharts.renderRentTrendChart(document.getElementById("chart-rent-trend"), data.time_series, tooltipEl);
    window.BayCharts.renderHistogramChart(document.getElementById("chart-histogram"), data.histogram, tooltipEl);

    const tbody = document.getElementById("breakdown-tbody");
    const rows = data.breakdown || [];
    if (!rows.length) {
      tbody.innerHTML = `<tr><td colspan="9" style="text-align:center;color:#6f7e94;padding:20px;">No matching records to aggregate</td></tr>`;
      return;
    }
    tbody.innerHTML = rows.map((r) => `
      <tr class="is-clickable" data-group-by="${esc(r.group_by)}" data-group-val="${esc(r.group)}">
        <td><strong>${esc(r.group)}</strong></td>
        <td class="num">${r.total_count}</td>
        <td class="num">${r.active_count}</td>
        <td class="num">${r.closed_count}</td>
        <td class="num">${fmtMoney(r.median_rent)}</td>
        <td class="num">${r.median_rent_per_sqft != null ? `$${r.median_rent_per_sqft.toFixed(2)}` : "—"}</td>
        <td class="num">${r.median_lot_size != null ? fmtInt(r.median_lot_size) : "—"}</td>
        <td class="num">${r.median_dom != null ? `${Math.round(r.median_dom)}d` : "—"}</td>
        <td class="num">${r.price_drop_pct}%</td>
      </tr>
    `).join("");

    tbody.querySelectorAll("tr.is-clickable").forEach((tr) => {
      tr.addEventListener("click", () => {
        const gb = tr.dataset.groupBy;
        const val = tr.dataset.groupVal;
        if (gb === "city" || gb === "zip_code") {
          state.filters.search = val;
          document.getElementById("filter-search").value = val;
        } else if (gb === "subregion") {
          state.filters.subregions = [val];
        } else if (gb === "property_type") {
          state.filters.property_types = [val];
        } else if (gb === "bedrooms" && val !== "Unknown") {
          state.filters.min_beds = val.replace(/\D+/g, "");
        } else if (gb === "sqft_bucket") {
          if (val.startsWith("<")) { state.filters.min_sqft = ""; state.filters.max_sqft = "1399"; }
          else if (val.includes("1,400")) { state.filters.min_sqft = "1400"; state.filters.max_sqft = "1799"; }
          else if (val.includes("1,800")) { state.filters.min_sqft = "1800"; state.filters.max_sqft = "2199"; }
          else if (val.includes("2,200")) { state.filters.min_sqft = "2200"; state.filters.max_sqft = "2799"; }
          else if (val.includes("2,800")) { state.filters.min_sqft = "2800"; state.filters.max_sqft = ""; }
        } else if (gb === "lot_bucket") {
          if (val.startsWith("<")) { state.filters.min_lot = ""; state.filters.max_lot = "2499"; }
          else if (val.includes("2,500")) { state.filters.min_lot = "2500"; state.filters.max_lot = "4999"; }
          else if (val.includes("5,000")) { state.filters.min_lot = "5000"; state.filters.max_lot = "7499"; }
          else if (val.includes("7,500")) { state.filters.min_lot = "7500"; state.filters.max_lot = "9999"; }
          else if (val.includes("10,000")) { state.filters.min_lot = "10000"; state.filters.max_lot = ""; }
        }
        syncInputsFromState();
        state.page = 1;
        switchTab("listings");
        refreshAll();
      });
    });
  }

  function showPinPopup(pin) {
    const card = document.getElementById("map-popup-card");
    const dropText = pin.had_price_drop ? `<span class="badge badge-drop">↓ ${fmtMoney(Math.abs(pin.total_price_change || 0))}</span>` : "";
    const statusText = pin.status === "active"
      ? `<span class="badge badge-active">Active</span>`
      : `<span class="badge badge-closed">Closed</span>`;
    card.innerHTML = `
      <div class="popup-head">
        <div class="popup-price">${fmtMoney(pin.price)}/mo</div>
        <button type="button" class="popup-close" id="btn-popup-close" aria-label="Close popup">&times;</button>
      </div>
      <div class="popup-specs">${pin.beds ?? "—"} bd · ${pin.baths ?? "—"} ba · ${pin.sqft ? fmtInt(pin.sqft) : "—"} sqft${pin.lot_size ? ` · Lot ${fmtInt(pin.lot_size)}` : ""}</div>
      <div class="popup-addr">${esc(pin.address)}</div>
      <div class="popup-actions">
        <div style="display:flex;gap:4px;">${dropText}${statusText}</div>
        <button type="button" class="btn-link" id="btn-popup-history">View History →</button>
      </div>
    `;
    card.hidden = false;
    document.getElementById("btn-popup-close").addEventListener("click", () => { card.hidden = true; });
    document.getElementById("btn-popup-history").addEventListener("click", () => openPropertyModal(pin.property_id));
  }

  async function loadMeta() {
    const resp = await fetch("/api/meta");
    state.meta = await resp.json();
    const sum = document.getElementById("db-status-summary");
    if (state.meta.property_count > 0) {
      sum.textContent = `${state.meta.property_count} homes · ${state.meta.event_count} events (${state.meta.min_date || "—"} to ${state.meta.max_date || "—"})`;
    } else {
      sum.textContent = "Empty SQLite DB · Ready to import";
    }

    // Populate dynamic property types & subregions while keeping Peninsula/South Bay & SFH/TH defaults checked
    const typeHost = document.getElementById("type-checkbox-list");
    const knownTypes = state.meta.property_types.length
      ? state.meta.property_types
      : ["Single Family", "Townhouse"];
    typeHost.innerHTML = knownTypes.map((t) => {
      const checked = state.filters.property_types.includes(t) ? "checked" : "";
      return `<label class="check-item"><input type="checkbox" value="${esc(t)}" ${checked} /> ${esc(t)}</label>`;
    }).join("");

    const subHost = document.getElementById("subregion-checkbox-list");
    const knownSubs = state.meta.subregions.length ? state.meta.subregions : ["Peninsula", "South Bay"];
    subHost.innerHTML = knownSubs.map((s) => {
      const checked = state.filters.subregions.includes(s) ? "checked" : "";
      return `<label class="check-item"><input type="checkbox" value="${esc(s)}" ${checked} /> ${esc(s)}</label>`;
    }).join("");

    const srcSel = document.getElementById("filter-source");
    srcSel.innerHTML = `<option value="">All Sources</option>` +
      (state.meta.sources || []).map((s) => `<option value="${esc(s)}">${esc(s)}</option>`).join("");
    srcSel.value = state.filters.source;

    // Update quota bar in Data Modal (HouseData primary, show RentCast if used)
    const q = (state.meta.quotas && state.meta.quotas.housedata) || state.meta.quota;
    document.getElementById("quota-label").textContent = `${q.used} / ${q.cap} calls (${q.remaining} left)`;
    const pct = q.cap > 0 ? Math.min(100, Math.round((q.used / q.cap) * 100)) : 0;
    document.getElementById("quota-bar-fill").style.width = `${pct}%`;
    const rcNote = document.getElementById("rentcast-quota-note");
    if (rcNote) {
      const rc = state.meta.quotas && state.meta.quotas.rentcast;
      const hh = state.meta.quotas && state.meta.quotas.homeharvest;
      const notes = [];
      if (rc && rc.used > 0) notes.push(`RentCast: ${rc.used} / ${rc.cap} calls`);
      if (hh && hh.used > 0) notes.push(`HomeHarvest fallback: ${hh.used} queries`);
      rcNote.textContent = notes.length ? ` · ${notes.join(" · ")}.` : "";
    }

    const demoLbl = document.getElementById("demo-status-label");
    demoLbl.textContent = state.meta.has_demo_data
      ? `Currently loaded (${state.meta.demo_episode_count} demo episodes tagged demo_seed).`
      : `Not currently loaded. Seed 160 Peninsula & South Bay SFH/Townhouse rentals across 2026.`;
  }

  async function loadListings() {
    const [sortBy, sortDir] = state.sort.split(":");
    const params = buildQueryParams({
      sort_by: sortBy,
      sort_dir: sortDir || "desc",
      page: state.page,
      page_size: state.pageSize,
    });
    const resp = await fetch(`/api/listings?${params.toString()}`);
    const data = await resp.json();
    renderKpis(data.summary);
    renderListings(data);
    if (bayMap) bayMap.setPins(data.map_pins || []);
  }

  async function loadAggregates() {
    const params = buildQueryParams({
      granularity: state.granularity,
      group_by: state.groupBy,
    });
    const resp = await fetch(`/api/aggregates?${params.toString()}`);
    const data = await resp.json();
    renderAggregates(data);
  }

  async function refreshAll() {
    updateFilterButtonBadges();
    renderActiveFilterChips();
    if (state.activeTab === "aggregates") {
      await Promise.all([loadAggregates(), loadListings()]);
    } else {
      await loadListings();
    }
  }

  function switchTab(tabName) {
    state.activeTab = tabName;
    document.getElementById("tab-listings").classList.toggle("active", tabName === "listings");
    document.getElementById("tab-listings").setAttribute("aria-selected", tabName === "listings" ? "true" : "false");
    document.getElementById("tab-aggregates").classList.toggle("active", tabName === "aggregates");
    document.getElementById("tab-aggregates").setAttribute("aria-selected", tabName === "aggregates" ? "true" : "false");

    document.getElementById("panel-listings").hidden = tabName !== "listings";
    document.getElementById("panel-aggregates").hidden = tabName !== "aggregates";
    document.getElementById("listings-sort-wrap").hidden = tabName !== "listings";
    document.getElementById("agg-granularity-wrap").hidden = tabName !== "aggregates";

    if (tabName === "aggregates") loadAggregates();
  }

  async function openPropertyModal(propertyId) {
    const modal = document.getElementById("property-modal");
    const body = document.getElementById("prop-modal-body");
    body.innerHTML = `<div style="padding:24px;text-align:center;color:#6f7e94;">Loading property history…</div>`;
    modal.hidden = false;

    const resp = await fetch(`/api/properties/${propertyId}`);
    if (!resp.ok) {
      body.innerHTML = `<div style="padding:24px;color:#c62828;">Could not load property #${propertyId}.</div>`;
      return;
    }
    const d = await resp.json();
    const p = d.property;
    const latestEp = d.episodes[0] || {};
    document.getElementById("prop-modal-title").textContent = p.formatted_address;
    document.getElementById("prop-modal-subtitle").textContent =
      `${p.property_type || "—"} · ${p.subregion || "—"} · ${p.county ? p.county + " County" : ""} · Canonical Key: ${p.canonical_address_key}`;

    const epsHtml = d.episodes.map((e) => `
      <tr>
        <td>#${e.episode_id}</td>
        <td>${esc(e.source)}</td>
        <td><span class="badge ${e.status === "active" ? "badge-active" : "badge-closed"}">${esc(e.status)}</span></td>
        <td>${esc(e.effective_start_date)}</td>
        <td>${esc(e.effective_end_date)}</td>
        <td class="num">${fmtMoney(e.initial_price)}</td>
        <td class="num">${fmtMoney(e.current_price)}</td>
        <td class="num">${e.days_on_market ?? 0}d</td>
        <td class="num">${e.price_drop_count || 0}</td>
      </tr>
    `).join("");

    const evsHtml = d.events.map((ev) => `
      <tr>
        <td>${esc(ev.observed_date)}</td>
        <td>Ep#${ev.episode_id}</td>
        <td><strong>${esc(ev.event_type)}</strong></td>
        <td class="num">${ev.prev_price != null ? fmtMoney(ev.prev_price) : "—"}</td>
        <td class="num">${ev.price != null ? fmtMoney(ev.price) : "—"}</td>
        <td>${esc(ev.status || "")}</td>
      </tr>
    `).join("");

    const compsHtml = (d.comps || []).map((c) => `
      <tr class="is-clickable" data-comp-pid="${c.property_id}">
        <td>${esc(c.formatted_address)}</td>
        <td>${c.bedrooms ?? "—"}/${c.bathrooms ?? "—"}</td>
        <td class="num">${c.square_footage ? fmtInt(c.square_footage) : "—"}</td>
        <td class="num">${c.lot_size ? fmtInt(c.lot_size) : "—"}</td>
        <td class="num">${fmtMoney(c.current_price)}</td>
        <td class="num">${c.rent_per_sqft != null ? `$${c.rent_per_sqft.toFixed(2)}` : "—"}</td>
      </tr>
    `).join("");

    const rawJson = d.latest_snapshot ? JSON.stringify(d.latest_snapshot.payload, null, 2) : "No raw snapshot stored.";

    body.innerHTML = `
      <div class="spec-grid">
        <div class="spec-box"><div class="spec-box-label">Latest Rent</div><div class="spec-box-value">${fmtMoney(latestEp.current_price)}/mo</div></div>
        <div class="spec-box"><div class="spec-box-label">Beds / Baths</div><div class="spec-box-value">${p.bedrooms ?? "—"} BD / ${p.bathrooms ?? "—"} BA</div></div>
        <div class="spec-box"><div class="spec-box-label">House Size</div><div class="spec-box-value">${p.square_footage ? fmtInt(p.square_footage) + " sqft" : "—"}</div></div>
        <div class="spec-box"><div class="spec-box-label">Lot Size</div><div class="spec-box-value">${p.lot_size ? fmtInt(p.lot_size) + " sqft" : "—"}</div></div>
        <div class="spec-box"><div class="spec-box-label">Year Built</div><div class="spec-box-value">${p.year_built || "—"}</div></div>
        <div class="spec-box"><div class="spec-box-label">HOA Fee</div><div class="spec-box-value">${p.hoa_fee != null ? fmtMoney(p.hoa_fee) + "/mo" : "—"}</div></div>
        <div class="spec-box"><div class="spec-box-label">Total Drops</div><div class="spec-box-value">${latestEp.price_drop_count || 0}</div></div>
        <div class="spec-box"><div class="spec-box-label">Coordinates</div><div class="spec-box-value" style="font-size:12px;">${p.latitude != null ? p.latitude.toFixed(4) + ", " + p.longitude.toFixed(4) : "—"}</div></div>
      </div>

      <h3 class="section-subhead" style="margin-top:0;">Rent History Over Time</h3>
      <div class="chart-card" style="padding:10px 12px;">
        <div id="prop-price-chart" class="svg-chart-host" style="min-height:155px;"></div>
      </div>

      <h3 class="section-subhead">Listing Episodes (${d.episodes.length})</h3>
      <div class="table-scroll">
        <table class="data-table data-table-compact">
          <thead><tr><th>Ep</th><th>Source</th><th>Status</th><th>Start</th><th>End</th><th class="num">Initial</th><th class="num">Final</th><th class="num">DOM</th><th class="num">Drops</th></tr></thead>
          <tbody>${epsHtml}</tbody>
        </table>
      </div>

      <h3 class="section-subhead">Chronological Events (${d.events.length})</h3>
      <div class="table-scroll" style="max-height:210px;overflow-y:auto;">
        <table class="data-table data-table-compact">
          <thead><tr><th>Date</th><th>Ep</th><th>Event</th><th class="num">Prev</th><th class="num">Price</th><th>Status</th></tr></thead>
          <tbody>${evsHtml}</tbody>
        </table>
      </div>

      ${compsHtml ? `
        <h3 class="section-subhead">Nearby Comparable Rentals in SQLite</h3>
        <div class="table-scroll">
          <table class="data-table data-table-compact">
            <thead><tr><th>Address</th><th>BD/BA</th><th class="num">SqFt</th><th class="num">Lot</th><th class="num">Rent</th><th class="num">$/sqft</th></tr></thead>
            <tbody>${compsHtml}</tbody>
          </table>
        </div>
      ` : ""}

      <details style="margin-top:16px;">
        <summary style="cursor:pointer;font-weight:700;font-size:13px;color:#4e5d73;">Inspect Latest Raw JSON Snapshot</summary>
        <pre class="json-viewer">${esc(rawJson)}</pre>
      </details>
    `;

    window.BayCharts.renderPropertyPriceChart(document.getElementById("prop-price-chart"), d.price_history, tooltipEl);
    body.querySelectorAll("tr[data-comp-pid]").forEach((tr) => {
      tr.addEventListener("click", () => openPropertyModal(parseInt(tr.dataset.compPid, 10)));
    });
  }

  async function loadRunsTable() {
    const resp = await fetch("/api/runs");
    const data = await resp.json();
    const tbody = document.getElementById("runs-tbody");
    const runs = data.runs || [];
    if (!runs.length) {
      tbody.innerHTML = `<tr><td colspan="9" style="text-align:center;color:#6f7e94;padding:12px;">No ingestion runs recorded yet.</td></tr>`;
      return;
    }
    tbody.innerHTML = runs.slice(0, 15).map((r) => `
      <tr>
        <td>#${r.run_id}</td>
        <td>${esc((r.started_at || "").slice(0, 10))}</td>
        <td>${esc(r.source)}</td>
        <td>${esc(r.status)}</td>
        <td class="num">${r.api_requests_used}</td>
        <td class="num">${r.records_fetched}</td>
        <td class="num">${r.new_episodes}</td>
        <td class="num">${r.closed_episodes}</td>
        <td>${esc(r.query_scope)}</td>
      </tr>
    `).join("");
  }

  function syncInputsFromState() {
    const f = state.filters;
    document.getElementById("filter-search").value = f.search;
    document.querySelectorAll("#period-mode-group .seg-btn").forEach((b) => {
      b.classList.toggle("active", b.dataset.mode === f.mode);
    });
    document.getElementById("filter-active-from").value = f.active_from;
    document.getElementById("filter-active-to").value = f.active_to;
    document.getElementById("period-dates-row").style.opacity = f.mode === "period" ? "1" : "0.55";

    document.getElementById("filter-min-price").value = f.min_price;
    document.getElementById("filter-max-price").value = f.max_price;

    document.querySelectorAll("#beds-seg .seg-btn").forEach((b) => b.classList.toggle("active", b.dataset.val === f.min_beds));
    document.querySelectorAll("#baths-seg .seg-btn").forEach((b) => b.classList.toggle("active", b.dataset.val === f.min_baths));

    document.querySelectorAll("#type-checkbox-list input[type='checkbox']").forEach((cb) => {
      cb.checked = f.property_types.includes(cb.value);
    });

    document.getElementById("filter-min-sqft").value = f.min_sqft;
    document.getElementById("filter-max-sqft").value = f.max_sqft;
    document.getElementById("filter-min-lot").value = f.min_lot;
    document.getElementById("filter-max-lot").value = f.max_lot;

    document.querySelectorAll("#subregion-checkbox-list input[type='checkbox']").forEach((cb) => {
      cb.checked = f.subregions.includes(cb.value);
    });
    document.querySelectorAll("#status-seg .seg-btn").forEach((b) => b.classList.toggle("active", b.dataset.val === f.status));
    document.getElementById("filter-min-year").value = f.min_year_built;
    document.getElementById("filter-max-year").value = f.max_year_built;
    document.getElementById("filter-min-dom").value = f.min_dom;
    document.getElementById("filter-source").value = f.source;
    document.getElementById("filter-price-drop-only").checked = f.price_drop_only;
  }

  function resetAllFilters() {
    state.filters = {
      search: "",
      mode: "all",
      active_from: "",
      active_to: "",
      min_price: "",
      max_price: "",
      min_beds: "",
      min_baths: "",
      property_types: state.meta && state.meta.property_types.length ? [...state.meta.property_types] : ["Single Family", "Townhouse"],
      min_sqft: "",
      max_sqft: "",
      min_lot: "",
      max_lot: "",
      subregions: state.meta && state.meta.subregions.length ? [...state.meta.subregions] : ["Peninsula", "South Bay"],
      status: "all",
      min_year_built: "",
      max_year_built: "",
      min_dom: "",
      source: "",
      price_drop_only: false,
    };
    state.useMapBounds = false;
    document.getElementById("toggle-map-bounds").checked = false;
    state.page = 1;
    syncInputsFromState();
    refreshAll();
  }

  function wireEvents() {
    // Dropdown toggle behavior
    document.querySelectorAll(".filter-dropdown").forEach((wrap) => {
      const btn = wrap.querySelector(".filter-btn");
      const pop = wrap.querySelector(".popover");
      btn.addEventListener("click", (e) => {
        e.stopPropagation();
        const isOpen = pop.classList.contains("is-open");
        closeAllMenus();
        if (!isOpen) {
          pop.classList.add("is-open");
          btn.setAttribute("aria-expanded", "true");
        }
      });
      pop.addEventListener("click", (e) => e.stopPropagation());
    });

    document.addEventListener("click", closeAllMenus);
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape") {
        closeAllMenus();
        document.getElementById("property-modal").hidden = true;
        document.getElementById("data-modal").hidden = true;
      }
    });

    // Search debounce
    let searchTimer = null;
    document.getElementById("filter-search").addEventListener("input", (e) => {
      clearTimeout(searchTimer);
      searchTimer = setTimeout(() => {
        state.filters.search = e.target.value;
        state.page = 1;
        refreshAll();
      }, 220);
    });

    // Period controls
    document.querySelectorAll("#period-mode-group .seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("#period-mode-group .seg-btn").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
        document.getElementById("period-dates-row").style.opacity = btn.dataset.mode === "period" ? "1" : "0.55";
      });
    });
    document.querySelectorAll("#period-presets .preset-chip").forEach((chip) => {
      chip.addEventListener("click", () => {
        document.querySelectorAll("#period-mode-group .seg-btn").forEach((b) => b.classList.toggle("active", b.dataset.mode === "period"));
        document.getElementById("filter-active-from").value = chip.dataset.from;
        document.getElementById("filter-active-to").value = chip.dataset.to;
        document.getElementById("period-dates-row").style.opacity = "1";
      });
    });

    // Price presets
    document.querySelectorAll("#menu-price .preset-chip").forEach((chip) => {
      chip.addEventListener("click", () => {
        document.getElementById("filter-min-price").value = chip.dataset.pmin;
        document.getElementById("filter-max-price").value = chip.dataset.pmax;
      });
    });

    // Beds & Baths segmented
    document.querySelectorAll("#beds-seg .seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("#beds-seg .seg-btn").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
      });
    });
    document.querySelectorAll("#baths-seg .seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("#baths-seg .seg-btn").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
      });
    });

    // Size & Lot presets
    document.querySelectorAll("#menu-size .preset-chip").forEach((chip) => {
      chip.addEventListener("click", () => {
        document.getElementById("filter-min-sqft").value = chip.dataset.smin;
        document.getElementById("filter-max-sqft").value = chip.dataset.smax;
        document.getElementById("filter-min-lot").value = chip.dataset.lmin;
        document.getElementById("filter-max-lot").value = chip.dataset.lmax;
      });
    });

    // Status segmented
    document.querySelectorAll("#status-seg .seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("#status-seg .seg-btn").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
      });
    });

    // Apply handlers
    document.querySelectorAll("[data-apply]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const which = btn.dataset.apply;
        if (which === "period") {
          const activeMode = document.querySelector("#period-mode-group .seg-btn.active")?.dataset.mode || "all";
          state.filters.mode = activeMode;
          state.filters.active_from = document.getElementById("filter-active-from").value;
          state.filters.active_to = document.getElementById("filter-active-to").value;
          if ((state.filters.active_from || state.filters.active_to) && activeMode === "all") {
            state.filters.mode = "period";
          }
        } else if (which === "price") {
          state.filters.min_price = document.getElementById("filter-min-price").value;
          state.filters.max_price = document.getElementById("filter-max-price").value;
        } else if (which === "beds") {
          state.filters.min_beds = document.querySelector("#beds-seg .seg-btn.active")?.dataset.val || "";
          state.filters.min_baths = document.querySelector("#baths-seg .seg-btn.active")?.dataset.val || "";
        } else if (which === "type") {
          const checked = Array.from(document.querySelectorAll("#type-checkbox-list input:checked")).map((c) => c.value);
          state.filters.property_types = checked;
        } else if (which === "size") {
          state.filters.min_sqft = document.getElementById("filter-min-sqft").value;
          state.filters.max_sqft = document.getElementById("filter-max-sqft").value;
          state.filters.min_lot = document.getElementById("filter-min-lot").value;
          state.filters.max_lot = document.getElementById("filter-max-lot").value;
        } else if (which === "more") {
          state.filters.subregions = Array.from(document.querySelectorAll("#subregion-checkbox-list input:checked")).map((c) => c.value);
          state.filters.status = document.querySelector("#status-seg .seg-btn.active")?.dataset.val || "all";
          state.filters.min_year_built = document.getElementById("filter-min-year").value;
          state.filters.max_year_built = document.getElementById("filter-max-year").value;
          state.filters.min_dom = document.getElementById("filter-min-dom").value;
          state.filters.source = document.getElementById("filter-source").value;
          state.filters.price_drop_only = document.getElementById("filter-price-drop-only").checked;
        }
        closeAllMenus();
        state.page = 1;
        refreshAll();
      });
    });

    // Clear per-menu handlers
    document.querySelectorAll("[data-clear]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const which = btn.dataset.clear;
        if (which === "period") {
          state.filters.mode = "all"; state.filters.active_from = ""; state.filters.active_to = "";
        } else if (which === "price") {
          state.filters.min_price = ""; state.filters.max_price = "";
        } else if (which === "beds") {
          state.filters.min_beds = ""; state.filters.min_baths = "";
        } else if (which === "type") {
          state.filters.property_types = state.meta && state.meta.property_types.length ? [...state.meta.property_types] : ["Single Family", "Townhouse"];
        } else if (which === "size") {
          state.filters.min_sqft = ""; state.filters.max_sqft = ""; state.filters.min_lot = ""; state.filters.max_lot = "";
        } else if (which === "more") {
          state.filters.subregions = state.meta && state.meta.subregions.length ? [...state.meta.subregions] : ["Peninsula", "South Bay"];
          state.filters.status = "all"; state.filters.min_year_built = ""; state.filters.max_year_built = "";
          state.filters.min_dom = ""; state.filters.source = ""; state.filters.price_drop_only = false;
        }
        syncInputsFromState();
        state.page = 1;
        refreshAll();
      });
    });

    document.getElementById("btn-reset-all").addEventListener("click", resetAllFilters);
    document.getElementById("btn-empty-reset").addEventListener("click", resetAllFilters);
    document.getElementById("btn-export-csv").addEventListener("click", () => {
      const p = buildQueryParams();
      window.location.href = `/api/export.csv?${p.toString()}`;
    });

    // Tabs & sort & granularity & groupBy
    document.querySelectorAll(".tab-btn").forEach((btn) => {
      btn.addEventListener("click", () => switchTab(btn.dataset.tab));
    });
    document.getElementById("sort-select").addEventListener("change", (e) => {
      state.sort = e.target.value;
      state.page = 1;
      loadListings();
    });
    document.querySelectorAll("#granularity-seg .seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("#granularity-seg .seg-btn").forEach((b) => b.classList.remove("active"));
        btn.classList.add("active");
        state.granularity = btn.dataset.gran;
        loadAggregates();
      });
    });
    document.getElementById("groupby-select").addEventListener("change", (e) => {
      state.groupBy = e.target.value;
      loadAggregates();
    });

    // Map controls
    document.getElementById("toggle-map-bounds").addEventListener("change", (e) => {
      state.useMapBounds = e.target.checked;
      state.page = 1;
      refreshAll();
    });
    document.getElementById("map-color-by").addEventListener("change", (e) => {
      if (bayMap) bayMap.setColorBy(e.target.value);
    });
    document.getElementById("btn-map-fit").addEventListener("click", () => {
      if (bayMap) bayMap.fitPins();
    });

    // Modals
    document.getElementById("btn-close-prop-modal").addEventListener("click", () => {
      document.getElementById("property-modal").hidden = true;
    });
    document.getElementById("property-modal").addEventListener("click", (e) => {
      if (e.target.id === "property-modal") e.target.hidden = true;
    });

    document.getElementById("btn-open-data-modal").addEventListener("click", async () => {
      document.getElementById("data-modal").hidden = false;
      await loadMeta();
      await loadRunsTable();
    });
    document.getElementById("btn-close-data-modal").addEventListener("click", () => {
      document.getElementById("data-modal").hidden = true;
    });
    document.getElementById("data-modal").addEventListener("click", (e) => {
      if (e.target.id === "data-modal") e.target.hidden = true;
    });

    // Demo seed & clear
    const runSeed = async () => {
      const resp = await fetch("/api/demo/seed", { method: "POST" });
      if (resp.ok) {
        await loadMeta();
        state.filters.subregions = [...state.meta.subregions];
        state.filters.property_types = [...state.meta.property_types];
        syncInputsFromState();
        await loadRunsTable();
        await refreshAll();
        if (bayMap) bayMap.fitPins();
      }
    };
    document.getElementById("btn-seed-demo").addEventListener("click", runSeed);
    document.getElementById("btn-empty-seed").addEventListener("click", runSeed);
    document.getElementById("btn-clear-demo").addEventListener("click", async () => {
      const resp = await fetch("/api/demo", { method: "DELETE" });
      if (resp.ok) {
        await loadMeta();
        await loadRunsTable();
        await refreshAll();
      }
    });

    // Upload forms
    document.getElementById("form-upload-listings").addEventListener("submit", async (e) => {
      e.preventDefault();
      const fb = document.getElementById("listings-upload-feedback");
      fb.className = "form-feedback";
      fb.textContent = "Uploading…";
      const fd = new FormData(e.target);
      const resp = await fetch("/api/import/listings", { method: "POST", body: fd });
      const data = await resp.json();
      if (!resp.ok) {
        fb.className = "form-feedback err";
        fb.textContent = data.detail || "Upload failed.";
        return;
      }
      fb.className = "form-feedback ok";
      fb.textContent = `Imported ${data.records_fetched} rows (${data.new_properties} new props, ${data.price_changes} price changes).`;
      await loadMeta();
      await loadRunsTable();
      await refreshAll();
    });

    document.getElementById("form-upload-zori").addEventListener("submit", async (e) => {
      e.preventDefault();
      const fb = document.getElementById("zori-upload-feedback");
      fb.className = "form-feedback";
      fb.textContent = "Uploading…";
      const fd = new FormData(e.target);
      if (!e.target.querySelector("[name='bay_area_only']").checked) fd.set("bay_area_only", "false");
      const resp = await fetch("/api/import/zori", { method: "POST", body: fd });
      const data = await resp.json();
      if (!resp.ok) {
        fb.className = "form-feedback err";
        fb.textContent = data.detail || "Upload failed.";
        return;
      }
      fb.className = "form-feedback ok";
      fb.textContent = `Imported ${data.regions_imported} regions (${data.points_upserted} points).`;
      await loadMeta();
      if (state.activeTab === "aggregates") await loadAggregates();
    });

    window.addEventListener("resize", updateHeaderHeightVar);
  }

  async function init() {
    updateHeaderHeightVar();
    bayMap = new window.BayMap("map-canvas", "map-mode-badge", {
      onPinHover: (pid, hovered) => {
        const card = document.querySelector(`.listing-card[data-pid="${pid}"]`);
        if (card) card.classList.toggle("is-highlighted", hovered);
      },
      onPinClick: (pin) => showPinPopup(pin),
      onBoundsChange: (bounds) => {
        state.mapBounds = bounds;
        if (state.useMapBounds) {
          state.page = 1;
          refreshAll();
        }
      },
    });
    wireEvents();
    await loadMeta();
    state.filters.subregions = state.meta.subregions.length ? [...state.meta.subregions] : ["Peninsula", "South Bay"];
    state.filters.property_types = state.meta.property_types.length ? [...state.meta.property_types] : ["Single Family", "Townhouse"];
    syncInputsFromState();
    await refreshAll();
    updateHeaderHeightVar();
  }

  document.addEventListener("DOMContentLoaded", init);
})();
