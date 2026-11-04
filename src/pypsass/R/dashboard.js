/* Controls of the pyPSASS dashboard: contigs, region and metrics. */
(function () {
  "use strict";

  // A blank page would look like a page without results.
  window.addEventListener("error", (event) => {
    const message = document.getElementById("message");
    message.textContent = "The dashboard could not load: " + event.message;
    message.hidden = false;
    document.getElementById("plot").hidden = true;
  });

  const COLORS = { female: "#D55E00", male: "#0072B2", ink: "#222222", band: "#F3F3F3" };
  const TABLES = [
    { key: "windows", file: "windows.tsv", title: "" },
    { key: "snps", file: "pool_specific_snps.tsv", title: "SNP " },
    { key: "fst_sites", file: "fst_sites.tsv", title: "site " },
  ];
  const PANEL_HEIGHT = 170;
  const MAX_TICKS = 30;
  const MIN_TICK_GAP = 0.03; // fraction of the x axis between contig labels
  const MAX_BANDS_CONTIGS = 200; // above this, shading every other contig makes each redraw slow

  const data = JSON.parse(document.getElementById("data").textContent);
  const element = (id) => document.getElementById(id);
  const plot = element("plot");
  const number = new Intl.NumberFormat("en-US");

  const state = {
    contigs: new Set(data.contigs.name.map((_, i) => i)),
    metrics: new Set(data.default_metrics.map((m) => "windows:" + m)),
    range: null, // x range, in plot coordinates; null for the selected contigs in full
  };

  // Rows of each table by contig, so that a selection costs its own size only.
  for (const { key } of TABLES) {
    const rows = data.contigs.name.map(() => []);
    data[key].contig.forEach((contig, i) => rows[contig].push(i));
    data[key].rowsByContig = rows;
  }

  const plotlyText = (text) =>
    String(text).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  const selected = () => [...state.contigs].sort((a, b) => a - b);
  const spanOf = (i) => data.contigs.end[i] - data.contigs.start[i];

  // x of each contig's base 0: a single contig keeps its real coordinates.
  function layoutContigs(contigs) {
    if (contigs.length === 1) return new Map([[contigs[0], 0]]);
    const offsets = new Map();
    let total = 0;
    for (const i of contigs) {
      offsets.set(i, total - data.contigs.start[i]);
      total += spanOf(i);
    }
    return offsets;
  }

  function fullRange(contigs) {
    if (contigs.length === 1) return [data.contigs.start[contigs[0]], data.contigs.end[contigs[0]]];
    return [0, contigs.reduce((sum, i) => sum + spanOf(i), 0)];
  }

  // The x positions and hover labels of a table, shared by its panels until the contigs change.
  let coordinateCache = new Map();

  function coordinates(key, pool, contigs, offsets) {
    const cacheKey = key + ":" + pool;
    if (coordinateCache.has(cacheKey)) return coordinateCache.get(cacheKey);
    const table = data[key];
    const x = [];
    const text = [];
    const rows = [];
    for (const contig of contigs) {
      const name = plotlyText(data.contigs.name[contig]);
      for (const row of table.rowsByContig[contig]) {
        if (pool && table.pool[row] !== pool) continue;
        rows.push(row);
        x.push(table.pos[row] + offsets.get(contig));
        text.push(name + ":" + number.format(table.pos[row]));
      }
      // no line between two contigs
      rows.push(-1);
      x.push(null);
      text.push("");
    }
    const result = { x, text, rows };
    coordinateCache.set(cacheKey, result);
    return result;
  }

  function points(key, pool, metric, contigs, offsets) {
    const { x, text, rows } = coordinates(key, pool, contigs, offsets);
    const values = data[key].values[metric];
    // null stays null: a gap, never 0
    return { x, text, y: rows.map((row) => (row < 0 ? null : values[row])) };
  }

  function trace(values, axis, color, name, mode) {
    return {
      type: "scattergl",
      mode,
      x: values.x,
      y: values.y,
      text: values.text,
      name,
      showlegend: Boolean(name),
      yaxis: axis,
      connectgaps: false,
      line: { color, width: 1 },
      marker: { color, size: mode === "markers" ? 3 : 4 },
      hovertemplate: "%{text}<br>%{y}<extra>" + (name || "") + "</extra>",
    };
  }

  function windowColor(metric) {
    if (/(^|_)female(_|$)/.test(metric)) return COLORS.female;
    if (/(^|_)male(_|$)/.test(metric)) return COLORS.male;
    return COLORS.ink;
  }

  function tracesOf(key, metric, axis, contigs, offsets, seenPools) {
    if (key === "windows") {
      const mode = contigs.length === 1 ? "lines+markers" : "markers";
      return [trace(points(key, "", metric, contigs, offsets), axis, windowColor(metric), "", mode)];
    }
    if (key === "snps") {
      return ["female", "male"].map((pool) => {
        const label = pool[0].toUpperCase() + pool.slice(1) + "-specific";
        const t = trace(points(key, pool, metric, contigs, offsets), axis, COLORS[pool], label, "markers");
        t.legendgroup = pool;
        t.showlegend = !seenPools.has(pool);
        seenPools.add(pool);
        return t;
      });
    }
    return [trace(points(key, "", metric, contigs, offsets), axis, COLORS.ink, "", "markers")];
  }

  function contigAxis(contigs, offsets) {
    if (contigs.length === 1) {
      return { title: { text: plotlyText(data.contigs.name[contigs[0]]) + " position (bp)" } };
    }
    const [, total] = fullRange(contigs);
    const tickvals = [];
    const ticktext = [];
    let previous = -Infinity;
    for (const i of contigs) {
      const mid = offsets.get(i) + data.contigs.start[i] + spanOf(i) / 2;
      if (tickvals.length < MAX_TICKS && mid - previous >= MIN_TICK_GAP * total) {
        tickvals.push(mid);
        ticktext.push(plotlyText(data.contigs.name[i]));
        previous = mid;
      }
    }
    return { title: { text: "Contig" }, tickmode: "array", tickvals, ticktext, tickangle: -45 };
  }

  function contigBands(contigs, offsets) {
    if (contigs.length === 1 || contigs.length > MAX_BANDS_CONTIGS) return [];
    return contigs
      .filter((_, rank) => rank % 2 === 1)
      .map((i) => ({
        type: "rect",
        xref: "x",
        yref: "paper",
        x0: offsets.get(i) + data.contigs.start[i],
        x1: offsets.get(i) + data.contigs.end[i],
        y0: 0,
        y1: 1,
        fillcolor: COLORS.band,
        line: { width: 0 },
        layer: "below",
      }));
  }

  function showMessage(text) {
    const message = element("message");
    message.textContent = text;
    message.hidden = !text;
    plot.hidden = Boolean(text);
  }

  function render() {
    const contigs = selected();
    const metrics = [];
    for (const { key, title } of TABLES) {
      for (const metric of data[key].metrics) {
        if (state.metrics.has(key + ":" + metric)) metrics.push({ key, metric, title: title + metric });
      }
    }
    syncRegion(contigs);
    if (contigs.length === 0 || metrics.length === 0) {
      showMessage(contigs.length === 0 ? "Select at least one contig." : "Select at least one metric.");
      return; // the plot stays, hidden: purging it would also remove its event listeners
    }
    showMessage("");

    const offsets = layoutContigs(contigs);
    const traces = [];
    const layout = {
      height: Math.max(metrics.length * PANEL_HEIGHT + 90, 300),
      margin: { l: 72, r: 16, t: 28, b: 90 },
      hovermode: "closest",
      dragmode: "zoom",
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#ffffff",
      font: { size: 11, color: COLORS.ink },
      legend: { orientation: "h", x: 1, xanchor: "right", y: 1, yanchor: "bottom" },
      shapes: contigBands(contigs, offsets),
      xaxis: {
        ...contigAxis(contigs, offsets),
        range: state.range || fullRange(contigs),
        showgrid: false,
        showline: true,
        zeroline: false,
        anchor: "y" + (metrics.length === 1 ? "" : metrics.length), // below the last panel
      },
    };
    const gap = 0.12 / metrics.length;
    const seenPools = new Set();
    metrics.forEach((panel, rank) => {
      const suffix = rank === 0 ? "" : String(rank + 1);
      const top = 1 - rank / metrics.length;
      layout["yaxis" + suffix] = {
        domain: [Math.max(top - 1 / metrics.length + gap, 0), top],
        title: { text: plotlyText(panel.title), font: { size: 11 } },
        fixedrange: true, // a drag selects a region along the genome
        gridcolor: "#E3E3E3",
        zeroline: false,
        showline: true,
        anchor: "x",
      };
      traces.push(...tracesOf(panel.key, panel.metric, "y" + suffix, contigs, offsets, seenPools));
    });
    Plotly.react(plot, traces, layout, {
      responsive: true,
      displaylogo: false,
      // Plotly's own reset returns to the first range ever drawn, not that of the current contigs
      doubleClick: false,
      modeBarButtonsToRemove: ["resetScale2d", "autoScale2d", "select2d", "lasso2d"],
    });
  }

  // --- region ---

  function syncRegion(contigs) {
    const single = contigs.length === 1;
    const note = element("region-note");
    note.classList.remove("error");
    for (const id of ["region-start", "region-end", "region-apply"]) element(id).disabled = !single;
    if (!single) {
      element("region-start").value = "";
      element("region-end").value = "";
      note.textContent = "Drag on a panel to zoom. Exact positions need one selected contig.";
      return;
    }
    // x is the 1-based position, so the region holds the whole positions in the x range
    const [lo, hi] = state.range || fullRange(contigs);
    const start = Math.max(Math.ceil(lo), data.contigs.start[contigs[0]] + 1);
    const end = Math.min(Math.floor(hi), data.contigs.end[contigs[0]]);
    element("region-start").value = start <= end ? start : ""; // empty off the contig
    element("region-end").value = start <= end ? end : "";
    note.textContent = "";
  }

  function applyRegion() {
    const contigs = selected();
    if (contigs.length !== 1) return;
    const start = Number(element("region-start").value);
    const end = Number(element("region-end").value);
    const lo = data.contigs.start[contigs[0]] + 1;
    const hi = data.contigs.end[contigs[0]];
    if (!Number.isInteger(start) || !Number.isInteger(end) || start < lo || end > hi || start > end) {
      const note = element("region-note");
      note.textContent = `Enter whole numbers with start not above end, from ${number.format(lo)} to ${number.format(hi)}.`;
      note.classList.add("error");
      return;
    }
    // half a base beyond each end: all of the region's positions, and no others
    state.range = [start - 0.5, end + 0.5];
    render();
  }

  function resetRegion() {
    state.range = null;
    render();
  }

  function onRelayout(event) {
    if (event["xaxis.range[0]"] !== undefined) {
      state.range = [event["xaxis.range[0]"], event["xaxis.range[1]"]];
      syncRegion(selected());
    } else if (event["xaxis.range"]) {
      state.range = event["xaxis.range"].slice();
      syncRegion(selected());
    }
  }

  // --- controls ---

  function checkboxRow(labelText, checked, onChange) {
    const row = document.createElement("div");
    row.className = "row";
    const label = document.createElement("label");
    const box = document.createElement("input");
    box.type = "checkbox";
    box.checked = checked;
    box.addEventListener("change", () => onChange(box.checked));
    const text = document.createElement("span");
    text.textContent = labelText;
    label.append(box, text);
    row.append(label);
    return { row, box };
  }

  const contigRows = [];

  function setContigs(next) {
    state.contigs = next;
    state.range = null;
    coordinateCache = new Map();
    contigRows.forEach(({ box }, i) => { box.checked = state.contigs.has(i); });
    updateContigCount();
    render();
  }

  function updateContigCount() {
    element("contig-count").textContent = `${state.contigs.size} of ${data.contigs.name.length}`;
  }

  function visibleContigs() {
    return contigRows.flatMap(({ row }, i) => (row.hidden ? [] : [i]));
  }

  function buildContigs() {
    const list = element("contig-list");
    data.contigs.name.forEach((name, i) => {
      const { row, box } = checkboxRow(name, true, (checked) => {
        const next = new Set(state.contigs);
        if (checked) next.add(i);
        else next.delete(i);
        setContigs(next);
      });
      const only = document.createElement("button");
      only.type = "button";
      only.className = "only";
      only.textContent = "only";
      only.setAttribute("aria-label", "Show only " + name);
      only.addEventListener("click", () => setContigs(new Set([i])));
      row.append(only);
      list.append(row);
      contigRows.push({ row, box, name: name.toLowerCase() });
    });
    element("contig-search").addEventListener("input", (event) => {
      const query = event.target.value.trim().toLowerCase();
      contigRows.forEach(({ row, name }) => { row.hidden = !name.includes(query); });
    });
    // All and None apply to the contigs that the search shows
    element("contigs-all").addEventListener("click", () => {
      setContigs(new Set([...state.contigs, ...visibleContigs()]));
    });
    element("contigs-none").addEventListener("click", () => {
      const next = new Set(state.contigs);
      visibleContigs().forEach((i) => next.delete(i));
      setContigs(next);
    });
    updateContigCount();
  }

  function buildMetrics() {
    const list = element("metric-list");
    for (const { key, file } of TABLES) {
      const heading = document.createElement("h3");
      heading.textContent = file;
      list.append(heading);
      if (data[key].n_total === 0) {
        const note = document.createElement("p");
        note.className = "note";
        note.textContent = "No rows in this run.";
        list.append(note);
      }
      for (const metric of data[key].metrics) {
        const id = key + ":" + metric;
        const { row } = checkboxRow(metric, state.metrics.has(id), (checked) => {
          if (checked) state.metrics.add(id);
          else state.metrics.delete(id);
          render();
        });
        list.append(row);
      }
    }
  }

  function buildNotices() {
    const notices = element("notices");
    const how = {
      windows: "evenly spaced rows",
      snps: "evenly spaced rows",
      fst_sites: "the highest Fst",
    };
    for (const { key, file } of TABLES) {
      const { n_total: total, n_kept: kept } = data[key];
      if (kept < total) {
        const notice = document.createElement("p");
        notice.textContent =
          `${file}: showing ${number.format(kept)} of ${number.format(total)} rows (${how[key]}); ` +
          `${number.format(total - kept)} rows are left out here but remain in the file.`;
        notices.append(notice);
      }
    }
  }

  buildContigs();
  buildMetrics();
  buildNotices();
  element("region-apply").addEventListener("click", applyRegion);
  element("region-reset").addEventListener("click", resetRegion);
  Plotly.newPlot(plot, [], {});
  plot.on("plotly_relayout", onRelayout);
  plot.on("plotly_doubleclick", resetRegion);
  render();
})();
