// A classic script works from Finder. Keep the PNG until a complete plot is ready.
(() => {
  "use strict";
  const bundle = document.currentScript.dataset.plotly;
  const scripts = new Map();

  function load(src) {
    if (!scripts.has(src)) {
      scripts.set(src, new Promise((resolve, reject) => {
        const tag = document.createElement("script");
        tag.src = src;
        tag.onload = () => {
          tag.remove();
          resolve(tag.shuck);
        };
        tag.onerror = reject;
        document.head.append(tag);
      }));
    }
    return scripts.get(src);
  }

  function decode(encoded, Type = Float64Array) {
    const raw = atob(encoded);
    const bytes = new Uint8Array(raw.length);
    for (let i = 0; i < bytes.length; i++) bytes[i] = raw.charCodeAt(i);
    return new Type(bytes.buffer);
  }

  function vectors(s, role = "science") {
    const wave = decode(s.wave), flux = decode(s.flux), error = decode(s.error);
    const mask = decode(s.mask, Uint16Array);
    const positive = role === "standard" || role === "model";
    const length = wave.length + s.gaps.length;
    const [x, f, sigma, snr] = Array.from({length: 4}, () => new Float64Array(length).fill(NaN));
    // Leave NaNs at flagged pixels and insert a break (keeping both endpoints)
    // where a wavelength interval is missing from the native table.
    for (let i = 0, jump = 0; i < wave.length; i++) {
      if (i === s.gaps[jump]) jump++;
      if (mask[i] || !Number.isFinite(wave[i]) || !Number.isFinite(flux[i]) ||
          (positive && flux[i] <= 0) ||
          (role === "science" && (!Number.isFinite(error[i]) || error[i] <= 0))) continue;
      const j = i + jump;
      x[j] = wave[i];
      f[j] = flux[i];
      sigma[j] = error[i];
      if (sigma[j] > 0) snr[j] = f[j] / sigma[j];
    }
    // A single point flanked by gaps has no line segment.
    const markers = [];
    for (let i = 0; i < length; i++) {
      if (Number.isFinite(x[i]) && !Number.isFinite(x[i-1]) && !Number.isFinite(x[i+1])) {
        markers.push(i);
      }
    }
    const scale = positive ? s.positive : s.median;
    return {x, f, sigma, snr, markers, scale, order: s.order};
  }

  function add(parent, tag, text = "", className = "") {
    const node = document.createElement(tag);
    node.textContent = text;
    node.className = className;
    parent.append(node);
    return node;
  }

  function button(parent, label, action) {
    const node = add(parent, "button", label);
    node.type = "button";
    node.onclick = action;
    return node;
  }

  // Compose off the page. Plotly snapshots the live axes, domains and trace
  // visibility without changing the layout or reflowing the viewer.
  async function exportPNG(graph, data) {
    const scale = 2;
    const legend = data.legend ? data.legend(graph) : graph.data.filter(t =>
      t.mode === "lines" && t.visible !== false && t.visible !== "legendonly"
    ).map(t => ({
      label: /^\d+$/.test(t.name) ? "Order " + t.name : t.name,
      color: t.line.color
    }));
    const plot = new Image();
    plot.src = await Plotly.toImage(graph, {
      format: "png", scale, width: graph.clientWidth, height: graph.clientHeight
    });
    await plot.decode();
    const canvas = document.createElement("canvas");
    const ctx = canvas.getContext("2d");
    const width = plot.naturalWidth / scale;
    const margin = 18, available = width - 2 * margin;
    const rows = [];
    let y = margin;
    function heading(text, font, height, color) {
      if (!text) return;
      ctx.font = font;
      let line = "";
      for (const word of text.split(" ")) {
        if (line && ctx.measureText(line + " " + word).width > available) {
          rows.push({line, font, y, color});
          y += height;
          line = "";
        }
        line += (line ? " " : "") + word;
      }
      rows.push({line, font, y, color});
      y += height;
    }
    heading(data.title, "600 17px system-ui", 25, "#1d303b");
    heading(data.subtitle, "14px system-ui", 21, "#476170");
    const keyFont = "12px system-ui";
    ctx.font = keyFont;
    let x = margin;
    y += 4;
    for (const item of legend) {
      const size = 24 + ctx.measureText(item.label).width;
      if (x > margin && x + size > width - margin) {
        x = margin;
        y += 19;
      }
      Object.assign(item, {x, y});
      x += size + 16;
    }
    const offset = (y + (legend.length ? 19 : 0)) * scale;
    canvas.width = plot.naturalWidth;
    canvas.height = plot.naturalHeight + offset;
    ctx.fillStyle = "white";
    ctx.fillRect(0, 0, canvas.width, offset);
    ctx.drawImage(plot, 0, offset);
    ctx.scale(scale, scale);
    ctx.textBaseline = "top";
    for (const row of rows) {
      ctx.font = row.font;
      ctx.fillStyle = row.color;
      ctx.fillText(row.line, margin, row.y, available);
    }
    ctx.font = keyFont;
    for (const item of legend) {
      ctx.fillStyle = item.color;
      if (item.symbol) ctx.fillText(item.symbol, item.x + 5, item.y);
      else ctx.fillRect(item.x, item.y + 6, 18, 3);
      ctx.fillStyle = "#1d303b";
      ctx.fillText(item.label, item.x + 24, item.y);
    }
    canvas.toBlob(blob => {
      const link = document.createElement("a");
      link.href = URL.createObjectURL(blob);
      link.download = data.title.replace(/[^\w-]+/g, "_") + ".png";
      link.click();
      setTimeout(() => URL.revokeObjectURL(link.href), 30000);
    }, "image/png");
  }

  // Expand an overlap on its own scale. Only the display limits change.
  function overlapRange(traces, [lo, hi], fallback) {
    const samples = [];
    for (const t of traces) {
      for (let i = 0; i < t.x.length; i++) {
        if (t.x[i] >= lo && t.x[i] <= hi) samples.push(t.f[i]);
      }
    }
    samples.sort((a, b) => a - b);
    const n = Math.floor(samples.length * 0.005);
    const min = samples[n], max = samples[samples.length - 1 - n];
    const pad = (max - min) * 0.15;
    return pad > 0 ? [min - pad, max + pad] : fallback;
  }

  function traceIndices(graph, index) {
    return graph.data.flatMap((trace, i) => trace.meta === index ? [i] : []);
  }

  function comparison(panel, graph, data, series, traces, reset) {
    const toolbar = add(panel, "div", "", "overlaps");
    const select = add(toolbar, "select");
    select.setAttribute("aria-label", "Inspect adjacent orders");
    select.add(new Option("Inspect an overlap…", ""));
    let worst;
    for (const [i, pair] of data.pairs.entries()) {
      const value = pair.mismatch_pct;
      if (!pair.range_um) continue;
      const label = value == null ? "unmeasured" : value.toFixed(2) + "%";
      select.add(new Option(pair.orders.join(" / ") + " · " + label, String(i)));
      if (value != null && (worst == null ||
          Math.abs(value) > Math.abs(data.pairs[worst].mismatch_pct))) worst = i;
    }
    const orders = add(panel, "div", "", "orders");
    const chips = traces.map((trace, i) => {
      const chip = button(orders, trace.name, event => {
        if (event.shiftKey) show([i]);
        else {
          const visible = graph.data[i].visible === false;
          chip.setAttribute("aria-pressed", visible);
          Plotly.restyle(graph, {visible}, traceIndices(graph, i));
        }
      });
      chip.title = "Click to toggle · Shift-click to isolate";
      chip.style.setProperty("--order", trace.line.color);
      chip.setAttribute("aria-pressed", true);
      return chip;
    });
    function show(indices) {
      const visible = chips.map((chip, i) => {
        const on = !indices || indices.includes(i);
        chip.setAttribute("aria-pressed", on);
        return on;
      });
      return Plotly.restyle(graph, {visible: graph.data.map(t => visible[t.meta])});
    }
    function inspect() {
      if (!select.value) return reset();
      const pair = data.pairs[select.value];
      const indices = series.flatMap((s, i) =>
        s.order == null || pair.orders.includes(s.order) ? [i] : []);
      const range = overlapRange(indices.map(i => series[i]), pair.range_um, data.view.flux);
      show(indices);
      Plotly.relayout(graph, {"xaxis.range": pair.range_um.slice(), "yaxis.range": range});
      const noise = pair.pixel_error_pct;
      info.textContent = pair.samples + " matched samples" +
        (noise == null ? "" : " · typical ratio error " + noise.toFixed(2) + "%");
    }
    select.onchange = inspect;
    if (worst != null) button(toolbar, "Largest mismatch", () => {
      select.value = String(worst);
      inspect();
    });
    button(toolbar, "All orders", () => show());
    const info = add(toolbar, "span", "", "muted");
    const help = "Click to toggle · Shift-click to isolate · Shading marks overlaps";
    info.textContent = help;
    return () => {
      select.value = "";
      info.textContent = help;
      show();
    };
  }

  const axis = {gridcolor: "#e0e8eb", zerolinecolor: "#9dabb2", automargin: true};
  const physical = {...axis, exponentformat: "power", showexponent: "all"};
  const wavelength = "Vacuum wavelength (µm)";
  const orderColor = order => "hsl(" + (order * 137.51 % 360) + ",60%,39%)";
  const axisId = i => i === 0 ? "" : String(i + 1);
  const title = text => ({text, font: {size: 13}});
  const finite = Number.isFinite;
  const fixed = (v, places = 2) => finite(v) ? v.toFixed(places) : "—";
  const pointIndex = p => p.data.customdata?.[p.pointNumber] ?? p.pointNumber;

  function original({data, sources, graph, controls, tools, layout}) {
    const absolute = data.kind === "absolute";
    const series = [...(sources.merged?.spectra || []),
      ...(absolute ? sources.corrected.spectra : data.spectra)].map(s => vectors(s));
    const v = data.view;
    const flux = {text: "Flux density (" + data.unit + ")", font: {size: 13}};
    Object.assign(layout, {
      margin: {l: 74, t: 15, b: 64, r: 24},
      xaxis: {...axis, title: {text: wavelength}, range: v.wavelength.slice(),
        anchor: absolute ? "y" : "y3"},
      yaxis: {...physical, title: flux, range: v.flux.slice(), domain: absolute ? [0, 1] : [.49, 1]},
      shapes: (absolute ? data.pairs.map(p => p.range_um) : data.overlaps).filter(Boolean)
        .map(([x0, x1]) => ({type: "rect", x0, x1, yref: "paper", y0: 0, y1: 1, layer: "below",
          line: {width: 0}, fillcolor: "rgba(65,108,136,0.085)"}))
    });
    if (!absolute) {
      layout.yaxis2 = {...physical, title: {text: "1σ error"}, domain: [.24, .43],
        range: data.error_range.slice(), nticks: 4};
      layout.yaxis3 = {...axis, title: {text: "S/N"}, domain: [0, .18],
        range: data.snr_range.slice(), nticks: 4};
    }
    const traces = [], points = [];
    function line(s, y, name, color, yaxis = "y", width = 1) {
      const base = {yaxis, name, type: "scattergl", meta: traces.length,
        hovertemplate: "%{x:.9f} µm<extra>" + name + "</extra>"};
      traces.push({...base, x: s.x, y, mode: "lines", connectgaps: false,
        line: {color, width, simplify: false}});
      // Sparse marker traces also keep the SVG fallback small.
      if (s.markers.length) points.push({...base, mode: "markers", marker: {color, size: 3},
        x: s.markers.map(i => s.x[i]), y: s.markers.map(i => y[i]), customdata: s.markers});
    }
    if (absolute) {
      for (const s of series) {
        if (s.order == null) line(s, s.f, "Merged", "#172630", "y", 2);
        else line(s, s.f, String(s.order), orderColor(s.order));
      }
    } else {
      const s = series[0];
      line(s, s.f, "Flux density", "#155c8b");
      line(s, s.sigma, "Uncertainty", "#a4551b", "y2");
      line(s, s.snr, "S/N", "#00746c", "y3");
    }
    function hover(point) {
      const s = series[absolute ? point.data.meta : 0];
      const i = pointIndex(point);
      if (!Number.isFinite(s.f[i])) return;
      const label = s.order == null ? "Merged" : "Order " + s.order;
      return label + " · " + s.x[i].toFixed(9) + " µm · Flux " +
        s.f[i].toExponential(6) + " ± " + s.sigma[i].toExponential(4) + " " + data.unit +
        " (1σ) · S/N " + s.snr[i].toFixed(3) + " · mask 0";
    }
    function restore(full) {
      if (absolute) clear();
      const update = {"xaxis.range": v.wavelength.slice(),
        "yaxis.range": (full ? v.full : v.flux).slice()};
      if (!absolute) {
        update["yaxis2.range"] = (full ? data.error_full : data.error_range).slice();
        update["yaxis3.range"] = data.snr_range.slice();
      }
      return Plotly.relayout(graph, update);
    }
    let clear;
    function setup() {
      if (absolute) clear = comparison(tools, graph, data, series, traces, () => restore(false));
      else {
        const toggle = button(controls, "Uncertainty", () => {
          const visible = graph.data[1].visible === false;
          toggle.setAttribute("aria-pressed", visible);
          Plotly.update(graph, {visible}, {"yaxis2.visible": visible,
            "yaxis.domain": [visible ? .49 : .24, 1]}, traceIndices(graph, 1));
        });
        toggle.setAttribute("aria-pressed", true);
      }
    }
    return {traces: [...traces, ...points], hover, restore, setup};
  }

  // One selector controls a physical echelle order across every panel.
  // A visibility change never recomputes the saved continuum stack.
  function orderControls({tools, graph, data}, spectra, switches) {
    const bar = add(tools, "div", "", "overlaps");
    const select = add(bar, "select");
    select.setAttribute("aria-label", "Isolate order");
    const chips = add(tools, "div", "", "orders");
    const active = new Set(), disabled = new Set();
    const orders = new Map(), toggles = new Map();
    const view = data.view;
    select.add(new Option("All orders", "all"));
    select.add(new Option("Custom selection", "custom", false, false));
    select.options[1].disabled = true;
    for (const [role, label, off] of switches) {
      const chip = button(bar, label, () => {
        if (disabled.has(role)) disabled.delete(role);
        else disabled.add(role);
        update();
      });
      toggles.set(role, chip);
      chip.setAttribute("aria-pressed", !off);
      if (off) disabled.add(role);
    }
    add(bar, "span", "Click to toggle · Shift-click to isolate", "muted");
    for (const s of spectra) {
      active.add(s.order);
      select.add(new Option("Order " + s.order, s.order));
      const chip = button(chips, s.order, event => {
        if (event.shiftKey) return isolate(s.order);
        if (active.has(s.order)) active.delete(s.order);
        else active.add(s.order);
        update();
      });
      chip.style.setProperty("--order", orderColor(s.order));
      chip.setAttribute("aria-pressed", true);
      orders.set(s.order, chip);
    }
    function update(ranges = {}) {
      for (const [n, chip] of orders) chip.setAttribute("aria-pressed", active.has(n));
      for (const [k, chip] of toggles) chip.setAttribute("aria-pressed", !disabled.has(k));
      select.value = active.size === orders.size ? "all" :
        active.size === 1 ? String([...active][0]) : "custom";
      const visible = graph.data.map(({meta}) =>
        (meta.order == null || active.has(meta.order)) && !disabled.has(meta.role));
      return Plotly.update(graph, {visible}, ranges);
    }
    function isolate(n) {
      active.clear();
      if (n == null) for (const k of orders.keys()) active.add(k);
      else active.add(n);
      const x = n == null ? [] : spectra.find(s => s.order === n).x.filter(finite);
      const lo = Math.min(...x), hi = Math.max(...x), pad = (hi - lo) * .025;
      return update({"xaxis.range": pad > 0 ? [lo - pad, hi + pad] : view.wavelength.slice()});
    }
    select.onchange = () => isolate(select.value === "all" ? null : Number(select.value));
    return ranges => {
      for (const n of orders.keys()) active.add(n);
      disabled.clear();
      for (const [role, , off] of switches) if (off) disabled.add(role);
      return update(ranges);
    };
  }

  function orderLegend(graph) {
    const key = new Map();
    for (const t of graph.data) {
      if (t.visible === false || t.visible === "legendonly") continue;
      const {order, role, label} = t.meta;
      if (order != null) key.set(order, {label: "Order " + order, color: orderColor(order)});
      if (label) key.set(role, {label, color: t.line?.color || t.marker.color});
    }
    return [...key.values()];
  }

  function spectraView(ctx) {
    const {data, sources, graph, layout, tools} = ctx;
    const tell = data.kind === "telluric", folded = data.kind === "continuum";
    const spectra = (sources.corrected || sources.combined).spectra.map(s => vectors(s));
    const traces = [], samples = [], switches = [];
    const initial = {}, expanded = {};
    const v = data.view;
    data.legend = orderLegend;

    function setAxis(key, spec, range, full = range) {
      layout[key] = {...spec, range: range.slice()};
      initial[key + ".range"] = range;
      expanded[key + ".range"] = full;
    }
    function line(s, role, name, yaxis, unit, color, width = 1) {
      const normalized = ["standard", "model", "combined", "corrected", "raw"].includes(role);
      const y = normalized ? s.f.map(f => s.scale ? f / s.scale : NaN) :
        role === "snr" ? s.snr : s.f;
      const label = color ? name : null;
      color ||= orderColor(s.order);
      const index = samples.push({s, unit, normalized}) - 1;
      const meta = {order: s.order, role, label, index};
      const base = {name, meta, type: "scattergl", yaxis, visible: role !== "raw",
        hovertemplate: "%{x:.9f} µm<extra>" + name + " · " + s.order + "</extra>"};
      traces.push({...base, x: s.x, y, mode: "lines", connectgaps: false,
        opacity: folded ? .68 : 1, line: {color, width, simplify: false}});
      if (s.markers.length) traces.push({...base, mode: "markers", marker: {color, size: 4},
        x: s.markers.map(i => s.x[i]), y: s.markers.map(i => y[i]), customdata: s.markers});
    }
    if (folded) {
      setAxis("xaxis", {...axis, title: title(wavelength)}, v.wavelength);
      setAxis("yaxis", {...physical, title: title("Flux density<br>(" + data.unit + ")"),
        domain: [.73, 1], nticks: 5}, v.flux, v.full);
      for (const s of spectra) line(s, "flux", "Corrected", "y", data.unit);
      continuum(data, traces, switches, setAxis);
    } else {
      const panels = Object.entries(v.panels);
      setAxis("xaxis", {...axis, title: title(wavelength), anchor: "y" + panels.length}, v.wavelength);
      const labels = {standard: "Standard / Vega<br>normalized", response: "Multiplier<br>(" +
        data.multiplier + ")", flux: tell ? "Science<br>normalized" : "Median-normalized flux",
        snr: tell ? "Corrected S/N" : "S/N"};
      const notes = [];
      panels.forEach(([key, panel], i) => {
        const top = 1 - i / panels.length;
        setAxis("yaxis" + axisId(i), {...physical, title: title(labels[key]), nticks: 5,
          domain: [i === panels.length - 1 ? 0 : top - 1 / panels.length + .04, top]},
          panel.limits, panel.full);
        const name = {standard: "Standard / Vega", flux: "Flux", response: "Multiplier", snr: "S/N"}[key];
        if (panel.outside) notes.push(name + " outside limits " + panel.outside.toLocaleString());
        if (!panel.total) notes.push(name + " · No valid samples");
      });
      data.note = notes.join(" · ");
      if (tell) {
        switches.push(["standard", "Observed standard"], ["model", "Modified Vega"]);
        if (data.uncorrected) switches.push(["raw", "Uncorrected science", true]);
        const byOrder = rows => new Map(rows.map(r => [r.order, r]));
        const standard = byOrder(sources.standard.spectra);
        const models = byOrder(sources.response.models), response = byOrder(sources.response.spectra);
        const raw = byOrder(sources.combined?.spectra || []);
        for (const {order: n} of spectra) {
          const r = response.get(n);
          line(vectors(standard.get(n), "standard"), "standard", "Observed standard", "y",
            "DN/s", "#155c8b");
          line(vectors({wave: r.wave, ...models.get(n)}, "model"), "model", "Modified Vega",
            "y", data.unit, "#c5601a", 1.7);
          line(vectors(r, "response"), "response", "Multiplier", "y2", data.multiplier);
          if (data.uncorrected && raw.has(n)) line(vectors(raw.get(n)), "raw",
            "Uncorrected science", "y3", "DN/s", "#25333e", 1.5);
        }
      }
      for (const s of spectra) {
        line(s, tell ? "corrected" : "combined", tell ? "Corrected" : "Combined",
          tell ? "y3" : "y", data.unit);
        line(s, "snr", "S/N", tell ? "y4" : "y2", data.unit);
      }
    }
    function hover(p) {
      const t = p.data, meta = t.meta, i = pointIndex(p);
      if (meta.index == null) return continuumHover(data.metrics, p);
      const {s, unit, normalized} = samples[meta.index];
      if (!finite(s.f[i])) return;
      const fields = ["Order " + s.order, s.x[i].toFixed(9) + " µm"];
      if (meta.role !== "snr") fields.push(t.name);
      if (normalized) fields.push("Normalized " + fixed(s.f[i] / s.scale, 6));
      let raw = s.f[i].toExponential(6);
      const error = s.sigma[i] > 0 && finite(s.sigma[i]);
      if (error) raw += " ± " + s.sigma[i].toExponential(4);
      fields.push(raw + " " + unit);
      if (error) fields.push("S/N " + fixed(s.snr[i], 3));
      return fields.join(" · ");
    }
    let clear;
    function setup() {
      clear = orderControls(ctx, spectra, switches);
      if (data.scales?.length) {
        const details = add(tools, "details");
        add(details, "summary", "Exposure scale factors (" + data.scales.length + ")");
        const list = add(details, "div", "", "scales");
        for (const [file, scale] of data.scales)
          add(list, "div", file + " · " + (scale == null ? "—" : "× " + scale));
      }
    }
    function restore(full) {
      const ranges = Object.fromEntries(Object.entries(full ? expanded : initial)
        .map(([k, v]) => [k, v.slice()]));
      if (!full) return clear(ranges);
      return Plotly.relayout(graph, ranges);
    }
    const hint = folded ? "Hover for native flux or bin support · The median and dispersion use all contributing orders." : null;
    return {traces, hover, setup, restore, hint};
  }

  function continuum(data, traces, switches, setAxis) {
    const m = data.metrics;
    const percent = v => finite(v) ? 100 * (v - 1) : null;
    const extent = values => {
      const points = values.filter(finite);
      const min = Math.min(0, ...points), max = Math.max(0, ...points);
      const pad = (max - min) * .09 || 1;
      return [min - pad, max + pad];
    };
    setAxis("xaxis2", {...axis, anchor: "y2", title: title("Fractional position along order")}, [0, 1]);
    setAxis("yaxis2", {...axis, anchor: "x2", domain: [.32, .59], title: title("Residual (%)")},
      extent(m.profiles.flat().map(percent)));
    setAxis("xaxis3", {...axis, anchor: "y3", title: title("Echelle order"), tickformat: "d"},
      [Math.min(...m.orders) - .6, Math.max(...m.orders) + .6]);
    setAxis("yaxis3", {...axis, anchor: "x3", domain: [0, .18], nticks: 4,
      title: title("Center / edge<br>− 1 (%)")}, extent(m.per_order_contrast_pct));
    switches.push(["continuum", "Continuum"], ["profiles", "Profiles"],
      ["stack", "Median"], ["band", "16–84% band"]);
    const phase = {type: "scatter", x: m.phase, xaxis: "x2", yaxis: "y2",
      connectgaps: false, hovertemplate: "%{y:.3f}%<extra>%{fullData.name}</extra>"};
    for (const [i, order] of m.orders.entries()) {
      const color = orderColor(order);
      traces.push({x: m.bin_wavelength_um[i], y: m.continuum[i], type: "scatter", mode: "lines",
        name: "Continuum", meta: {role: "continuum", order, label: "Continuum"},
        line: {color: "#182b38", width: 2}, hovertemplate: "%{x:.8f} µm<extra>Continuum</extra>"});
      traces.push({...phase, name: "Order " + order, mode: "lines+markers", opacity: .43,
        line: {color, width: 1}, marker: {size: 3}, y: m.profiles[i].map(percent),
        meta: {role: "profiles", order}});
      traces.push({xaxis: "x3", yaxis: "y3", type: "scatter", mode: "markers",
        name: "Order " + order, x: [order], y: [m.per_order_contrast_pct[i]],
        marker: {color, size: 9}, meta: {role: "contrast", order},
        hovertemplate: "Order %{x} · %{y:.3f}%<extra></extra>"});
    }
    // Separate polygons cannot bridge a phase bin with insufficient support.
    for (let start = 0; start < m.phase.length;) {
      if (m.q16[start] == null) { start++; continue; }
      let end = start + 1;
      while (end < m.phase.length && m.q16[end] != null) end++;
      const x = m.phase.slice(start, end);
      traces.push({...phase, name: "16–84%", meta: {role: "band", label: "16–84% dispersion"},
        x: x.concat(x.slice().reverse()), mode: "lines", hoverinfo: "skip", hovertemplate: null,
        y: m.q16.slice(start, end).concat(m.q84.slice(start, end).reverse()).map(percent),
        fill: "toself", fillcolor: "rgba(65,123,143,.22)", line: {width: 0, color: "#6795a5"}});
      start = end;
    }
    traces.push({...phase, y: m.stack.map(percent), name: "Median", mode: "lines+markers",
      meta: {role: "stack", label: "Stack median"}, line: {color: "#132f44", width: 3},
      marker: {size: 6}});
  }

  function continuumHover(m, point) {
    const {role, order} = point.data.meta, i = point.pointNumber;
    const prefix = order == null ? "Stack" : "Order " + order;
    if (role === "contrast") return prefix + " · Center-to-edge contrast " + fixed(point.y, 3) + "%";
    if (role === "continuum") return prefix + " · " + fixed(point.x, 9) +
      " µm · Continuum " + point.y.toExponential(6) + " erg s⁻¹ cm⁻² Å⁻¹";
    const pct = v => v == null ? "—" : fixed(100 * (v - 1), 3) + "%";
    return prefix + " · Position " + fixed(m.phase[i], 3) + " · Residual " + fixed(point.y, 3) +
      "% · Median " + pct(m.stack[i]) + " · 16–84% " + pct(m.q16[i]) + " to " + pct(m.q84[i]) +
      " · " + m.orders_per_bin[i] + " orders";
  }

  function exposureView({figure, graph, tools, data, layout}) {
    const styles = {
      "Measured": ["circle", "#537940", "Measured slit"],
      "Fallback": ["triangle-up", "#c46727", "Reference-window fallback"],
      "Fixed windows": ["square", "#295f87", "Fixed windows"],
      "Unavailable": ["x", "#657079", "Geometry unavailable"]
    };
    const rows = data.rows, traces = [];
    const geometry = r => styles[r.geometry] || styles.Unavailable;
    const flags = r => data.flags.filter(f => f.subject === r.name).map(f => f.metric);
    const used = new Set(rows.map(geometry));
    const symbols = {circle: "●", square: "■", "triangle-up": "▲", x: "×"};
    const key = [...used].map(([symbol, color, label]) => ({color, label, symbol: symbols[symbol]}));
    data.legend = () => key;
    const bar = add(tools, "div", "", "overlaps");
    const select = add(bar, "select");
    select.setAttribute("aria-label", "Select exposure");
    select.add(new Option("Select exposure…", ""));
    rows.forEach((r, i) => select.add(new Option(r.identifier + " · " +
      (r.utc ? r.utc.slice(11, 19) + " UTC" : "UTC unavailable") + (flags(r).length ? " · Advisory" : ""), i)));
    const link = add(bar, "a");
    for (const [symbol, color, label] of used) {
      const item = add(bar, "span", "", "geometry");
      add(item, "b", symbols[symbol]).style.color = color;
      add(item, "span", label);
    }
    const concerns = rows.filter(r => flags(r).length).map(r => r.identifier + " · " + flags(r).join(" · "));
    if (concerns.length) add(tools, "div", concerns.join(" / "), "axis-note");
    add(tools, "div", "FWHM, aperture and trace RMS may share a group fit. Missing values are omitted.", "muted");
    const times = rows.map(r => r.utc ? Date.parse(r.utc + "Z") : NaN).filter(finite);
    const lo = Math.min(...times), hi = Math.max(...times);
    const margin = Math.max(30000, (hi - lo) * .09);
    const range = times.length ? [lo - margin, hi + margin].map(t => new Date(t).toISOString().slice(0, -1)) : null;
    const cols = graph.clientWidth < 700 ? 1 : 3;
    if (cols === 1) graph.style.height = "1580px";
    const height = 9 / cols;
    layout.annotations = [];
    layout.margin = {l: 50, r: 25, t: 32, b: 70};
    const initial = {};
    data.fields.forEach(([field, label], i) => {
      const id = axisId(i), xname = "xaxis" + id, yname = "yaxis" + id;
      const col = i % cols, row = Math.floor(i / cols);
      const left = col * (1.06 / cols), top = 1 - row / height;
      const width = cols === 1 ? 1 : 1.06 / cols - .06;
      const bottom = row === height - 1 ? 0 : top - .76 / height;
      const present = rows.filter(r => r.utc && finite(r[field])).length;
      const last = row === height - 1;
      layout[xname] = {...axis, type: "date", matches: i ? "x" : undefined,
        domain: [left, left + width], anchor: "y" + id, range: range?.slice(),
        showticklabels: last && !!range, nticks: 4, tickformat: hi - lo < 300000 ? "%H:%M:%S" : "%H:%M",
        title: last ? title("Exposure start (UTC)") : undefined};
      layout[yname] = {...axis, anchor: "x" + id, domain: [bottom, top],
        showticklabels: !!present, zeroline: !!present, nticks: 5};
      const caption = {xref: "paper", yref: "paper", x: left, xanchor: "left", showarrow: false};
      layout.annotations.push({...caption, text: label +
        (present && present < rows.length ? " · " + present + "/" + rows.length : ""),
        y: top, yanchor: "bottom", font: {size: 13}});
      if (!present) layout.annotations.push({...caption, text: "Measurement unavailable",
        xanchor: "center", x: left + width / 2, y: (top + bottom) / 2});
      if (range) initial[xname + ".range"] = range;
      initial[yname + ".autorange"] = true;
      const advisory = (r) => flags(r).length && i < 2 && finite(r[field]);
      traces.push({type: "scatter", mode: i < 2 ? "markers+text" : "markers",
        text: rows.map(r => advisory(r) ? r.identifier : ""), textposition: "top center",
        textfont: {color: "#864417"}, cliponaxis: false, name: label,
        xaxis: "x" + id, yaxis: "y" + id, x: rows.map(r => r.utc), y: rows.map(r => r[field]),
        marker: {color: rows.map(r => geometry(r)[1]), symbol: rows.map(r => geometry(r)[0]),
          size: rows.map(r => advisory(r) ? 12 : 9)},
        hovertemplate: "%{x|%H:%M:%S} UTC · %{y:.6g}<extra>" + label + "</extra>"});
    });
    const hint = "Hover for exposure details · Select a point to highlight it and open its extraction.";
    const summary = r => [r.identifier, r.name, r.utc ? r.utc.replace("T", " ") + " UTC" : "UTC unavailable",
      r.seconds == null ? "Integration unavailable" : r.seconds + " s", geometry(r)[2], ...flags(r)].join(" · ");
    function highlight(value) {
      select.value = value;
      const r = rows[value];
      if (r) {
        link.href = figure.dataset.gallery + "#exp-" + (Number(value) + 1);
        link.textContent = "Open extraction " + r.identifier + " ↗";
      } else {
        link.removeAttribute("href");
        link.textContent = "";
      }
      return Plotly.restyle(graph, {"marker.line.width": [rows.map(item => item === r ? 2.5 : 0)],
        "marker.line.color": "#102834"});
    }
    select.onchange = () => highlight(select.value);
    function attach() {
      graph.on("plotly_click", e => highlight(String(e.points[0].pointNumber)));
    }
    function hover(p) {
      const r = rows[p.pointNumber];
      return summary(r) + " · " + p.data.name + " " + Number(p.y.toPrecision(7));
    }
    function restore() {
      highlight("");
      return Plotly.relayout(graph, structuredClone(initial));
    }
    return {traces, attach, hover, hint, restore};
  }

  const options = {displayModeBar: false, responsive: true, doubleClick: false, showTips: false};
  let webgl;
  async function plot(graph, traces, layout) {
    const draw = () => Plotly.newPlot(graph, traces, layout, options);
    if (!traces.some(t => t.type === "scattergl")) return draw();
    try {
      if (webgl == null) {
        const context = document.createElement("canvas").getContext("webgl2");
        webgl = !!context;
        context?.getExtension("WEBGL_lose_context")?.loseContext();
      }
      if (!webgl) throw new Error("WebGL unavailable");
      await draw();
      if (!graph.querySelector(".gl-canvas")) throw new Error("No canvas");
    } catch {
      Plotly.purge(graph);
      for (const trace of traces) trace.type = "scatter";
      await draw();
    }
  }

  async function payloads(attrs) {
    const sources = {};
    const names = ["merged", "corrected", "combined", "response", "standard"];
    await Promise.all([load(bundle), ...["spectrum", ...names].filter(k => attrs[k]).map(async k => {
      const source = await load(attrs[k]);
      const stamp = k === "spectrum" ? attrs.signature : attrs[k + "Signature"];
      if (!source || source.signature !== stamp) throw new Error("Stale spectral payload");
      sources[k] = source;
    })]);
    return sources;
  }

  async function render(figure) {
    const sources = await payloads(figure.dataset);
    const data = sources.spectrum;
    const panel = add(figure, "div", "", "viewer pending " + data.kind);
    const heading = add(panel, "div", "", "view-heading");
    add(heading, "strong", data.title);
    add(heading, "span", data.subtitle, "muted");
    const controls = add(panel, "div", "", "view-controls");
    const tools = add(panel, "div");
    const readout = add(panel, "div", "", "readout");
    const graph = add(panel, "div", "", "spectrum");
    const layout = {
      font: {family: "system-ui, sans-serif", color: "#1d303b", size: 12},
      margin: {l: 76, t: 15, b: 58, r: 24}, showlegend: false,
      hovermode: "closest", hoverdistance: 30
    };
    const builder = ["merge", "absolute"].includes(data.kind) ? original :
      data.kind === "exposures" ? exposureView : spectraView;
    const view = builder({data, sources, figure, graph, controls, tools, layout});
    const guide = ["combination", "telluric"].includes(data.kind)
      ? add(panel, "div", "", "wavelength-guide") : null;
    if (guide) guide.hidden = true;
    const hint = view.hint || "Hover over a spectrum to inspect a native sample.";
    readout.textContent = hint;
    const mode = value => {
      pan.setAttribute("aria-pressed", value === "pan");
      zoom.setAttribute("aria-pressed", value === "zoom");
      Plotly.relayout(graph, {dragmode: value});
    };
    const zoom = button(controls, "Zoom", () => mode("zoom"));
    const pan = button(controls, "Pan", () => mode("pan"));
    zoom.setAttribute("aria-pressed", true);
    pan.setAttribute("aria-pressed", false);
    button(controls, "Reset", () => {
      if (graph.layout.dragmode === "pan") mode("zoom");
      view.restore(false);
    });
    if (data.kind !== "exposures") button(controls, "Full range", () => view.restore(true));
    view.setup?.();
    button(controls, "Export PNG", () => exportPNG(graph, data));
    add(controls, "span", data.note, "axis-note");

    // Plotly allocates multiple canvases per GL plot. Keep the user layout and
    // visibility but release offscreen plots when a third GL viewer is needed.
    let state = [view.traces, layout];
    async function resume() {
      await plot(graph, ...state);
      const hideGuide = () => { if (guide) guide.hidden = true; };
      graph.on("plotly_relayout", () => {
        hideGuide();
        readout.textContent = hint;
      });
      graph.on("plotly_unhover", hideGuide);
      graph.on("plotly_hover", event => {
        const point = event.points[0];
        readout.textContent = view.hover(point) || hint;
        // Mark the exact wavelength across physically linked panels without
        // relayout or interpolation. This transient pointer is omitted on export.
        if (guide && point.xaxis) {
          const x = point.xaxis;
          guide.style.left = graph.offsetLeft + x._offset + x.l2p(point.x) + "px";
          guide.style.top = graph.offsetTop + graph.layout.margin.t + "px";
          guide.style.height = graph.clientHeight - graph.layout.margin.t - graph.layout.margin.b + "px";
          guide.hidden = false;
        }
      });
      view.attach?.();
      figure.prepend(panel);
      panel.classList.remove("pending");
      figure.classList.add("interactive");
      if (graph.querySelector(".gl-canvas")) {
        active.set(figure, () => {
          hideGuide();
          state = [graph.data, graph.layout];
          Plotly.purge(graph);
          figure.classList.remove("interactive");
          panel.classList.add("pending");
        });
        trim();
      }
    }
    await resume();
    return resume;
  }

  const active = new Map(), nearby = new Set(), jobs = new WeakMap();
  function trim() {
    for (const [figure, suspend] of active) {
      if (active.size <= 2) break;
      if (nearby.has(figure)) continue;
      suspend();
      active.delete(figure);
    }
  }
  const observer = new IntersectionObserver(entries => {
    for (const {target: figure, isIntersecting} of entries) {
      if (!isIntersecting) {
        nearby.delete(figure);
        continue;
      }
      nearby.add(figure);
      if (figure.classList.contains("interactive")) continue;
      const previous = jobs.get(figure);
      const task = previous ? previous.then(async resume => {
        if (!figure.classList.contains("interactive")) await resume();
        return resume;
      }) : render(figure);
      jobs.set(figure, task);
      task.then(() => {
        if (!active.has(figure) && figure.classList.contains("interactive")) observer.unobserve(figure);
      }).catch(() => {
        observer.unobserve(figure);
        figure.querySelector(".viewer")?.remove();
        figure.classList.remove("interactive");
      });
    }
    trim();
  }, {rootMargin: "180px"});
  document.querySelectorAll("figure[data-spectrum]").forEach(f => observer.observe(f));
})();
