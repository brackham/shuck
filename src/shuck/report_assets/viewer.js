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

  function vectors(s) {
    const wave = decode(s.wave), flux = decode(s.flux), error = decode(s.error);
    const mask = decode(s.mask, Uint16Array);
    const length = wave.length + s.gaps.length;
    const [x, f, sigma, snr] = Array.from({length: 4}, () => new Float64Array(length).fill(NaN));
    // Leave NaNs at flagged pixels and insert a break (keeping both endpoints)
    // where a wavelength interval is missing from the native table.
    for (let i = 0, jump = 0; i < wave.length; i++) {
      if (i === s.gaps[jump]) jump++;
      if (mask[i] || !Number.isFinite(wave[i]) || !Number.isFinite(flux[i]) ||
          !Number.isFinite(error[i]) || error[i] <= 0) continue;
      const j = i + jump;
      x[j] = wave[i];
      f[j] = flux[i];
      sigma[j] = error[i];
      snr[j] = f[j] / sigma[j];
    }
    // A single point flanked by gaps has no line segment.
    const markers = [];
    for (let i = 0; i < length; i++) {
      if (Number.isFinite(x[i]) && !Number.isFinite(x[i-1]) && !Number.isFinite(x[i+1])) {
        markers.push(i);
      }
    }
    return {x, f, sigma, snr, markers, order: s.order};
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
    const legend = graph.data.filter(t =>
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
      ctx.fillRect(item.x, item.y + 6, 18, 3);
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

  async function render(figure) {
    const {spectrum, signature, merged, mergedSignature} = figure.dataset;
    const [, data, shared] = await Promise.all([load(bundle), load(spectrum), merged && load(merged)]);
    if (data.signature !== signature || (merged && shared.signature !== mergedSignature)) {
      throw new Error("Stale spectral payload");
    }
    const absolute = data.kind === "absolute";
    const series = [...(shared ? shared.spectra : []), ...data.spectra].map(vectors);
    const panel = add(figure, "div", "", "viewer pending");
    const heading = add(panel, "div", "", "view-heading");
    add(heading, "strong", data.title);
    add(heading, "span", data.subtitle, "muted");
    const controls = add(panel, "div", "", "view-controls");
    const tools = add(panel, "div");
    const hint = "Hover over a spectrum to inspect a native sample.";
    const readout = add(panel, "div", hint, "readout");
    const graph = add(panel, "div", "", "spectrum");
    const v = data.view;
    const axis = {gridcolor: "#e0e8eb", zerolinecolor: "#9dabb2", automargin: true};
    const physical = {...axis, exponentformat: "power", showexponent: "all" };
    const flux = {text: "Flux density (" + data.unit + ")", font: {size: 13}};
    const layout = {
      font: {family: "system-ui, sans-serif", color: "#1d303b", size: 12},
      margin: {l: 74, t: 15, b: 64, r: 24}, showlegend: false,
      hovermode: "closest", hoverdistance: 30,
      xaxis: {...axis, title: {text: "Vacuum wavelength (µm)"}, range: v.wavelength.slice(),
        anchor: absolute ? "y" : "y3"},
      yaxis: {...physical, title: flux, range: v.flux.slice(), domain: absolute ? [0, 1] : [.49, 1]},
      shapes: (absolute ? data.pairs.map(p => p.range_um) : data.overlaps).filter(Boolean)
        .map(([x0, x1]) => ({type: "rect", x0, x1, yref: "paper", y0: 0, y1: 1, layer: "below",
          line: {width: 0}, fillcolor: "rgba(65,108,136,0.085)"}))
    };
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
        else line(s, s.f, String(s.order), "hsl(" + (s.order * 137.51 % 360) + ",60%,39%)");
      }
    } else {
      const s = series[0];
      line(s, s.f, "Flux density", "#155c8b");
      line(s, s.sigma, "Uncertainty", "#a4551b", "y2");
      line(s, s.snr, "S/N", "#00746c", "y3");
    }
    const options = {displayModeBar: false, responsive: true, doubleClick: false, showTips: false};
    const plot = () => Plotly.newPlot(graph, [...traces, ...points], layout, options);
    try {
      const context = document.createElement("canvas").getContext("webgl2");
      if (!context) throw new Error("WebGL unavailable");
      context.getExtension("WEBGL_lose_context")?.loseContext();
      await plot();
      if (!graph.querySelector(".gl-canvas")) throw new Error("No canvas");
    } catch {
      Plotly.purge(graph);
      for (const trace of [...traces, ...points]) trace.type = "scatter";
      await plot();
    }
    graph.on("plotly_relayout", () => { readout.textContent = hint; });
    graph.on("plotly_hover", event => {
      const point = event.points[0];
      const s = series[absolute ? point.data.meta : 0];
      const i = point.data.customdata?.[point.pointNumber] ?? point.pointNumber;
      if (!Number.isFinite(s.f[i])) return;
      const label = s.order == null ? "Merged" : "Order " + s.order;
      readout.textContent = label + " · " + s.x[i].toFixed(9) + " µm · Flux " +
        s.f[i].toExponential(6) + " ± " + s.sigma[i].toExponential(4) + " " + data.unit +
        " (1σ) · S/N " + s.snr[i].toFixed(3) + " · mask 0";
    });
    const mode = value => {
      pan.setAttribute("aria-pressed", value === "pan");
      zoom.setAttribute("aria-pressed", value === "zoom");
      Plotly.relayout(graph, {dragmode: value});
    };
    const zoom = button(controls, "Zoom", () => mode("zoom"));
    const pan = button(controls, "Pan", () => mode("pan"));
    zoom.setAttribute("aria-pressed", true);
    pan.setAttribute("aria-pressed", false);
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
    button(controls, "Reset", () => {
      if (graph.layout.dragmode === "pan") mode("zoom");
      restore(false);
    });
    button(controls, "Full range", () => restore(true));
    let clear;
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
    button(controls, "Export PNG", () => exportPNG(graph, data));
    add(controls, "span", data.note, "axis-note");
    figure.prepend(panel);
    panel.classList.remove("pending");
    figure.classList.add("interactive");
  }

  const observer = new IntersectionObserver(entries => {
    for (const entry of entries) {
      if (!entry.isIntersecting) continue;
      observer.unobserve(entry.target);
      render(entry.target).catch(() => {
        entry.target.querySelector(".viewer")?.remove();
        entry.target.classList.remove("interactive");
      });
    }
  }, {rootMargin: "180px"});
  document.querySelectorAll("figure[data-spectrum]").forEach(f => observer.observe(f));
})();
