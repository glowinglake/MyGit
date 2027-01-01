/* Interactive Peninsula & South Bay map controller.
 * Uses Leaflet + CartoDB Positron tiles when online; automatically falls back
 * to an interactive pure-SVG Bay Area coordinate map when offline/CDN-blocked.
 */
(function () {
  "use strict";

  // Simplified SF Bay water polygon (lon, lat) covering Peninsula & South Bay
  const BAY_WATER_POLY = [
    [-122.40, 37.67], [-122.36, 37.62], [-122.31, 37.59], [-122.25, 37.56],
    [-122.22, 37.52], [-122.17, 37.48], [-122.11, 37.46], [-122.06, 37.43],
    [-122.02, 37.42], [-121.97, 37.44], [-122.01, 37.49], [-122.08, 37.53],
    [-122.14, 37.57], [-122.18, 37.62], [-122.22, 37.68], [-122.40, 37.68],
  ];

  const HWY_101 = [
    [-122.39, 37.64], [-122.35, 37.58], [-122.30, 37.55], [-122.26, 37.51],
    [-122.21, 37.48], [-122.15, 37.45], [-122.08, 37.40], [-122.01, 37.38],
    [-121.93, 37.36], [-121.88, 37.33], [-121.82, 37.27],
  ];

  const HWY_280 = [
    [-122.42, 37.61], [-122.38, 37.55], [-122.31, 37.50], [-122.26, 37.44],
    [-122.20, 37.40], [-122.12, 37.36], [-122.06, 37.33], [-121.99, 37.32],
    [-121.91, 37.32],
  ];

  const CITY_LABELS = [
    ["Burlingame", 37.584, -122.366],
    ["San Mateo", 37.560, -122.325],
    ["Foster City", 37.556, -122.262],
    ["San Carlos", 37.507, -122.262],
    ["Redwood City", 37.485, -122.230],
    ["Menlo Park", 37.453, -122.182],
    ["Palo Alto", 37.440, -122.142],
    ["Mountain View", 37.390, -122.082],
    ["Los Altos", 37.375, -122.118],
    ["Sunnyvale", 37.368, -122.035],
    ["Cupertino", 37.323, -122.035],
    ["Santa Clara", 37.354, -121.955],
    ["Campbell", 37.287, -121.950],
    ["Saratoga", 37.264, -122.023],
    ["Los Gatos", 37.235, -121.962],
    ["San Jose", 37.318, -121.895],
  ];

  function formatShortPrice(price) {
    if (price == null || isNaN(price)) return "—";
    if (price >= 10000) return `$${(price / 1000).toFixed(1)}k`;
    if (price >= 1000) return `$${(price / 1000).toFixed(1).replace(/\.0$/, "")}k`;
    return `$${Math.round(price)}`;
  }

  function pinColor(pin, colorBy) {
    if (colorBy === "price") {
      const p = pin.price || 0;
      if (p < 4200) return "#0d8a52";
      if (p < 5500) return "#006aff";
      if (p < 7500) return "#0b46a8";
      return "#b45309";
    }
    if (colorBy === "rpsf") {
      const r = pin.rent_per_sqft || 0;
      if (r < 2.6) return "#0d8a52";
      if (r < 3.4) return "#006aff";
      if (r < 4.2) return "#0b46a8";
      return "#b45309";
    }
    if (pin.status === "closed") return "#5b6472";
    if (pin.had_price_drop) return "#0d8a52";
    return "#006aff";
  }

  class BayMap {
    constructor(containerId, badgeId, callbacks) {
      this.container = document.getElementById(containerId);
      this.badge = document.getElementById(badgeId);
      this.cb = callbacks || {};
      this.mode = "svg";
      this.colorBy = "status";
      this.pins = [];
      this.leafletMap = null;
      this.leafletMarkers = new Map();
      this.svgMarkerEls = new Map();
      this.bounds = {
        minLat: 37.19,
        maxLat: 37.63,
        minLon: -122.43,
        maxLon: -121.82,
      };
      this.isDragging = false;
      this.dragStart = null;
      this._initSvgMap();
      this._tryLoadLeaflet();
    }

    _tryLoadLeaflet() {
      // Load Leaflet opportunistically with quick timeout so offline environments stay instant
      let settled = false;
      const timer = setTimeout(() => {
        settled = true;
      }, 2200);

      const css = document.createElement("link");
      css.rel = "stylesheet";
      css.href = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.css";
      document.head.appendChild(css);

      const script = document.createElement("script");
      script.src = "https://unpkg.com/leaflet@1.9.4/dist/leaflet.js";
      script.async = true;
      script.onload = () => {
        clearTimeout(timer);
        if (settled || !window.L) return;
        // Probe one free OpenStreetMap tile quickly before replacing the crisp SVG map
        const probe = new Image();
        let done = false;
        const pTimer = setTimeout(() => { done = true; }, 1800);
        probe.onload = () => {
          clearTimeout(pTimer);
          if (done) return;
          this._upgradeToLeaflet();
        };
        probe.onerror = () => { clearTimeout(pTimer); done = true; };
        probe.src = "https://tile.openstreetmap.org/11/328/795.png";
      };
      script.onerror = () => {
        clearTimeout(timer);
      };
      document.head.appendChild(script);
    }

    _upgradeToLeaflet() {
      if (this.mode === "leaflet" || !window.L) return;
      this.mode = "leaflet";
      this.container.innerHTML = "";
      this.svgMarkerEls.clear();
      const map = window.L.map(this.container, { zoomControl: false }).setView([37.41, -122.08], 11);
      window.L.control.zoom({ position: "bottomright" }).addTo(map);
      window.L.tileLayer("https://tile.openstreetmap.org/{z}/{x}/{y}.png", {
        maxZoom: 18,
        attribution: "&copy; OpenStreetMap contributors",
      }).addTo(map);
      map.on("moveend", () => {
        if (this.cb.onBoundsChange) {
          const b = map.getBounds();
          this.cb.onBoundsChange({
            min_lat: b.getSouth(),
            max_lat: b.getNorth(),
            min_lon: b.getWest(),
            max_lon: b.getEast(),
          });
        }
      });
      this.leafletMap = map;
      if (this.badge) this.badge.textContent = "OpenStreetMap";
      this.setPins(this.pins);
    }

    _initSvgMap() {
      this.container.innerHTML = "";
      const wrap = document.createElement("div");
      wrap.style.cssText = "position:relative;width:100%;height:100%;overflow:hidden;background:#e8eef6;cursor:grab;user-select:none;";
      const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
      svg.setAttribute("class", "bay-svg-bg");
      svg.style.cssText = "position:absolute;inset:0;width:100%;height:100%;display:block;";
      const layer = document.createElement("div");
      layer.style.cssText = "position:absolute;inset:0;pointer-events:none;";

      wrap.appendChild(svg);
      wrap.appendChild(layer);
      this.container.appendChild(wrap);
      this.svgWrap = wrap;
      this.svgEl = svg;
      this.pinLayer = layer;

      // Drag to pan
      wrap.addEventListener("mousedown", (e) => {
        if (e.target.closest(".map-pill")) return;
        this.isDragging = true;
        this.dragStart = { x: e.clientX, y: e.clientY, bounds: { ...this.bounds } };
        wrap.style.cursor = "grabbing";
      });
      window.addEventListener("mousemove", (e) => {
        if (!this.isDragging || !this.dragStart) return;
        const rect = wrap.getBoundingClientRect();
        const dx = e.clientX - this.dragStart.x;
        const dy = e.clientY - this.dragStart.y;
        const lonSpan = this.dragStart.bounds.maxLon - this.dragStart.bounds.minLon;
        const latSpan = this.dragStart.bounds.maxLat - this.dragStart.bounds.minLat;
        const dLon = -(dx / rect.width) * lonSpan;
        const dLat = (dy / rect.height) * latSpan;
        this.bounds = {
          minLon: this.dragStart.bounds.minLon + dLon,
          maxLon: this.dragStart.bounds.maxLon + dLon,
          minLat: this.dragStart.bounds.minLat + dLat,
          maxLat: this.dragStart.bounds.maxLat + dLat,
        };
        this._renderSvg();
      });
      window.addEventListener("mouseup", () => {
        if (!this.isDragging) return;
        this.isDragging = false;
        wrap.style.cursor = "grab";
        this._emitSvgBounds();
      });
      wrap.addEventListener("wheel", (e) => {
        e.preventDefault();
        const factor = e.deltaY > 0 ? 1.15 : 0.87;
        const cLat = (this.bounds.minLat + this.bounds.maxLat) / 2;
        const cLon = (this.bounds.minLon + this.bounds.maxLon) / 2;
        const hLat = Math.max(0.03, Math.min(0.65, ((this.bounds.maxLat - this.bounds.minLat) / 2) * factor));
        const hLon = Math.max(0.04, Math.min(0.85, ((this.bounds.maxLon - this.bounds.minLon) / 2) * factor));
        this.bounds = {
          minLat: cLat - hLat,
          maxLat: cLat + hLat,
          minLon: cLon - hLon,
          maxLon: cLon + hLon,
        };
        this._renderSvg();
        this._emitSvgBounds();
      }, { passive: false });

      window.addEventListener("resize", () => {
        if (this.mode === "svg") this._renderSvg();
      });
      this._renderSvg();
    }

    _emitSvgBounds() {
      if (this.cb.onBoundsChange) {
        this.cb.onBoundsChange({
          min_lat: this.bounds.minLat,
          max_lat: this.bounds.maxLat,
          min_lon: this.bounds.minLon,
          max_lon: this.bounds.maxLon,
        });
      }
    }

    _project(lon, lat, w, h) {
      const x = ((lon - this.bounds.minLon) / (this.bounds.maxLon - this.bounds.minLon)) * w;
      const y = ((this.bounds.maxLat - lat) / (this.bounds.maxLat - this.bounds.minLat)) * h;
      return [x, y];
    }

    _renderSvg() {
      if (!this.svgEl || !this.svgWrap) return;
      const rect = this.svgWrap.getBoundingClientRect();
      const w = Math.max(300, rect.width);
      const h = Math.max(300, rect.height);
      this.svgEl.setAttribute("viewBox", `0 0 ${w} ${h}`);

      const landRect = `<rect x="0" y="0" width="${w}" height="${h}" fill="#f1f4f1"/>`;

      // Subtle coordinate grid
      let grid = "";
      for (let lat = 37.1; lat <= 37.8; lat += 0.1) {
        const [, y] = this._project(this.bounds.minLon, lat, w, h);
        if (y >= 0 && y <= h) grid += `<line x1="0" y1="${y}" x2="${w}" y2="${y}" stroke="#e3e8ee" stroke-width="1"/>`;
      }
      for (let lon = -122.6; lon <= -121.6; lon += 0.1) {
        const [x] = this._project(lon, this.bounds.minLat, w, h);
        if (x >= 0 && x <= w) grid += `<line x1="${x}" y1="0" x2="${x}" y2="${h}" stroke="#e3e8ee" stroke-width="1"/>`;
      }

      const bayPts = BAY_WATER_POLY.map(([lon, lat]) => {
        const [x, y] = this._project(lon, lat, w, h);
        return `${x.toFixed(1)},${y.toFixed(1)}`;
      }).join(" ");
      const bayWater = `<polygon points="${bayPts}" fill="#cde2f6" stroke="#b3cde8" stroke-width="1.5"/>`;

      const toPath = (coords) => coords.map(([lon, lat], i) => {
        const [x, y] = this._project(lon, lat, w, h);
        return `${i === 0 ? "M" : "L"}${x.toFixed(1)},${y.toFixed(1)}`;
      }).join(" ");

      const roads = `
        <path d="${toPath(HWY_101)}" fill="none" stroke="#f2cf94" stroke-width="3" stroke-linecap="round" opacity="0.85"/>
        <path d="${toPath(HWY_280)}" fill="none" stroke="#d5dde8" stroke-width="2.6" stroke-linecap="round" opacity="0.9"/>
      `;

      const labels = CITY_LABELS.map(([name, lat, lon]) => {
        const [x, y] = this._project(lon, lat, w, h);
        if (x < -40 || x > w + 40 || y < -20 || y > h + 20) return "";
        return `<text x="${x.toFixed(1)}" y="${y.toFixed(1)}" text-anchor="middle" font-size="11" font-weight="600" fill="#596a80" stroke="#f1f4f1" stroke-width="3" paint-order="stroke">${name}</text>`;
      }).join("");

      const bayLabelPos = this._project(-122.14, 37.54, w, h);
      const bayText = `<text x="${bayLabelPos[0].toFixed(1)}" y="${bayLabelPos[1].toFixed(1)}" text-anchor="middle" font-size="12" font-style="italic" font-weight="600" fill="#5a85b0" opacity="0.85">San Francisco Bay</text>`;

      this.svgEl.innerHTML = landRect + grid + bayWater + roads + bayText + labels;

      // Render HTML price pill markers
      this.pinLayer.innerHTML = "";
      this.svgMarkerEls.clear();
      this.pins.forEach((pin) => {
        const [x, y] = this._project(pin.lon, pin.lat, w, h);
        if (x < -30 || x > w + 30 || y < -20 || y > h + 20) return;
        const el = document.createElement("button");
        el.type = "button";
        el.className = "map-pill";
        if (pin.status === "closed") el.classList.add("pin-closed");
        else if (pin.had_price_drop && this.colorBy === "status") el.classList.add("pin-drop");
        el.style.cssText = `position:absolute;left:${x.toFixed(1)}px;top:${y.toFixed(1)}px;transform:translate(-50%,-50%);pointer-events:auto;background:${pinColor(pin, this.colorBy)};`;
        el.textContent = formatShortPrice(pin.price);
        el.title = `${pin.address} · ${formatShortPrice(pin.price)}/mo`;
        el.addEventListener("mouseenter", () => {
          el.classList.add("is-hovered");
          if (this.cb.onPinHover) this.cb.onPinHover(pin.property_id, true);
        });
        el.addEventListener("mouseleave", () => {
          el.classList.remove("is-hovered");
          if (this.cb.onPinHover) this.cb.onPinHover(pin.property_id, false);
        });
        el.addEventListener("click", (e) => {
          e.stopPropagation();
          if (this.cb.onPinClick) this.cb.onPinClick(pin);
        });
        this.pinLayer.appendChild(el);
        this.svgMarkerEls.set(pin.property_id, el);
      });
    }

    setPins(pins) {
      this.pins = pins || [];
      if (this.mode === "leaflet" && this.leafletMap) {
        this.leafletMarkers.forEach((m) => this.leafletMap.removeLayer(m));
        this.leafletMarkers.clear();
        this.pins.forEach((pin) => {
          const bg = pinColor(pin, this.colorBy);
          const icon = window.L.divIcon({
            className: "leaflet-pill-wrap",
            html: `<div class="map-pill" data-pid="${pin.property_id}" style="background:${bg}">${formatShortPrice(pin.price)}</div>`,
            iconSize: [0, 0],
          });
          const marker = window.L.marker([pin.lat, pin.lon], { icon }).addTo(this.leafletMap);
          marker.on("mouseover", () => this.cb.onPinHover && this.cb.onPinHover(pin.property_id, true));
          marker.on("mouseout", () => this.cb.onPinHover && this.cb.onPinHover(pin.property_id, false));
          marker.on("click", () => this.cb.onPinClick && this.cb.onPinClick(pin));
          this.leafletMarkers.set(pin.property_id, marker);
        });
      } else {
        this._renderSvg();
      }
    }

    setColorBy(colorBy) {
      this.colorBy = colorBy || "status";
      this.setPins(this.pins);
    }

    highlightPin(propertyId, active) {
      if (this.mode === "leaflet") {
        const m = this.leafletMarkers.get(propertyId);
        if (m && m.getElement()) {
          const pill = m.getElement().querySelector(".map-pill");
          if (pill) pill.classList.toggle("is-hovered", active);
        }
      } else {
        const el = this.svgMarkerEls.get(propertyId);
        if (el) el.classList.toggle("is-hovered", active);
      }
    }

    fitPins() {
      if (!this.pins.length) {
        this.bounds = { minLat: 37.19, maxLat: 37.63, minLon: -122.43, maxLon: -121.82 };
        if (this.mode === "leaflet" && this.leafletMap) {
          this.leafletMap.setView([37.41, -122.08], 11);
        } else {
          this._renderSvg();
        }
        return;
      }
      const lats = this.pins.map((p) => p.lat);
      const lons = this.pins.map((p) => p.lon);
      const minLat = Math.min(...lats);
      const maxLat = Math.max(...lats);
      const minLon = Math.min(...lons);
      const maxLon = Math.max(...lons);
      const padLat = Math.max(0.025, (maxLat - minLat) * 0.12);
      const padLon = Math.max(0.03, (maxLon - minLon) * 0.12);
      if (this.mode === "leaflet" && this.leafletMap) {
        this.leafletMap.fitBounds([[minLat - padLat, minLon - padLon], [maxLat + padLat, maxLon + padLon]]);
      } else {
        this.bounds = {
          minLat: minLat - padLat,
          maxLat: maxLat + padLat,
          minLon: minLon - padLon,
          maxLon: maxLon + padLon,
        };
        this._renderSvg();
      }
    }
  }

  window.BayMap = BayMap;
})();
