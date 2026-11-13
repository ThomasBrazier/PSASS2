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

  // the second tone, used for every other contig
  const ALTERNATE = { "#D55E00": "#F2A65E", "#0072B2": "#7CC4EE", "#222222": "#9A9A9A" };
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
    yRanges: new Map(), // y range set with the mouse, by panel ("table:metric")
  };
  const DEPTH_RANGE = [0, 6]; // default y range of the relative depth
  const defaultYRange = (metric) => (/^rel_depth_/.test(metric) ? DEPTH_RANGE : null);
  let panelIds = []; // panel of each y axis, in order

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
    const odd = [];
    for (const [rank, contig] of contigs.entries()) {
      const name = plotlyText(data.contigs.name[contig]);
      for (const row of table.rowsByContig[contig]) {
        if (pool && table.pool[row] !== pool) continue;
        rows.push(row);
        odd.push(rank % 2 === 1);
        x.push(table.pos[row] + offsets.get(contig));
        text.push(name + ":" + number.format(table.pos[row]));
      }
      // no line between two contigs
      rows.push(-1);
      odd.push(false);
      x.push(null);
      text.push("");
    }
    const result = { x, text, rows, odd };
    coordinateCache.set(cacheKey, result);
    return result;
  }

  function points(key, pool, metric, contigs, offsets) {
    const { x, text, rows, odd } = coordinates(key, pool, contigs, offsets);
    const values = data[key].values[metric];
    // null stays null: a gap, never 0
    return { x, text, odd, y: rows.map((row) => (row < 0 ? null : values[row])) };
  }

  function trace(values, axis, color, name, mode) {
    // consecutive contigs alternate between two tones, in the marker-only multi-contig view
    const tones = mode === "markers" ? values.odd.map((o) => (o ? ALTERNATE[color] : color)) : color;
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
      marker: { color: tones, size: mode === "markers" ? 3 : 4 },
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
    panelIds = metrics.map((panel) => panel.key + ":" + panel.metric);
    metrics.forEach((panel, rank) => {
      const yRange = state.yRanges.get(panelIds[rank]) || defaultYRange(panel.metric);
      const suffix = rank === 0 ? "" : String(rank + 1);
      const top = 1 - rank / metrics.length;
      layout["yaxis" + suffix] = {
        domain: [Math.max(top - 1 / metrics.length + gap, 0), top],
        title: { text: plotlyText(panel.title), font: { size: 11 } },
        fixedrange: true, // a drag selects a region along the genome; y is rescaled on its labels
        ...(yRange ? { range: yRange.slice(), autorange: false } : { autorange: true }),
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
    followPlot();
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

  // --- y axes: wheel or drag on the labels of a panel rescales it, a double click resets it ---

  const Y_ZOOM = 1.15; // per wheel notch
  let yDrag = null;

  // The y axis under the mouse, if the mouse is on its labels.
  function yAxisAt(event) {
    const full = plot._fullLayout;
    if (!full) return null;
    const box = plot.getBoundingClientRect();
    const x = event.clientX - box.left;
    const y = event.clientY - box.top;
    for (let n = 0; n < panelIds.length; n++) {
      const axis = full["yaxis" + (n === 0 ? "" : n + 1)];
      if (!axis) continue;
      if (x < 0 || x > full.margin.l || y < axis._offset || y > axis._offset + axis._length) continue;
      return { n, axis, y };
    }
    return null;
  }

  function setYRange(hit, range) {
    state.yRanges.set(panelIds[hit.n], range);
    Plotly.relayout(plot, {
      ["yaxis" + (hit.n === 0 ? "" : hit.n + 1) + ".range"]: range,
      ["yaxis" + (hit.n === 0 ? "" : hit.n + 1) + ".autorange"]: false,
    });
  }

  function onYWheel(event) {
    const hit = yAxisAt(event);
    if (!hit) return;
    event.preventDefault();
    const [lo, hi] = hit.axis.range;
    const at = hi - ((hit.y - hit.axis._offset) / hit.axis._length) * (hi - lo);
    const factor = event.deltaY > 0 ? Y_ZOOM : 1 / Y_ZOOM;
    setYRange(hit, [at + (lo - at) * factor, at + (hi - at) * factor]);
  }

  function onYDown(event) {
    const hit = yAxisAt(event);
    if (!hit || event.button !== 0) return;
    event.preventDefault();
    yDrag = { hit, y: event.clientY, range: hit.axis.range.slice() };
  }

  function onYMove(event) {
    if (!yDrag) return;
    const { hit, range } = yDrag;
    const shift = ((event.clientY - yDrag.y) / hit.axis._length) * (range[1] - range[0]);
    setYRange(hit, [range[0] + shift, range[1] + shift]);
  }

  function onYDoubleClick(event) {
    const hit = yAxisAt(event);
    if (!hit) return;
    state.yRanges.delete(panelIds[hit.n]);
    render();
  }

  function onYHover(event) {
    plot.style.cursor = !yDrag && !yAxisAt(event) ? "" : "ns-resize";
  }

  function onRelayout(event) {
    if (event["xaxis.range[0]"] !== undefined) {
      state.range = [event["xaxis.range[0]"], event["xaxis.range[1]"]];
      syncRegion(selected());
      followPlot();
    } else if (event["xaxis.range"]) {
      state.range = event["xaxis.range"].slice();
      syncRegion(selected());
      followPlot();
    }
  }

  // --- IGV: the reads of BAM files opened in this browser ---
  //
  // The files are read on this computer only. Without a reference sequence, mismatches are coloured
  // at the SNPs of the VCF only: the sequence given to IGV is the VCF REF at each SNP and the reads'
  // majority base elsewhere, where the reads are also set to it (in memory) and coverage is never
  // coloured.

  const IGV_MAX_SPAN = 50000; // bp; IGV shows no reads over wider ranges
  const POOL_COLORS = { female: COLORS.female, male: COLORS.male };
  const SNP_BASES = new Set(["A", "C", "G", "T"]);
  // run: the files of the pypsass run, served by pypsass-view (null for files opened from disk)
  const igvState = { browser: null, files: [], roles: new Map(), run: null, shown: null, timer: null };

  const isIndex = (name) => /\.(bai|csi|tbi)$/i.test(name);
  const isBam = (name) => /\.bam$/i.test(name);
  const isVcf = (name) => /\.vcf(\.b?gz)?$/i.test(name);

  function indexOf(file) {
    const stem = file.name.replace(/\.bam$/i, "");
    const names = [".bai", ".csi", ".tbi"].flatMap((ext) => [file.name + ext, stem + ext]);
    return igvState.files.find((f) => names.includes(f.name)) || null;
  }

  function igvStatus(text, isError = false) {
    const status = element("igv-status");
    status.textContent = text;
    status.classList.toggle("error", isError);
  }

  // The pool of each opened BAM (and the VCF): by the file names of this run, then by the name.
  function guessRoles(files) {
    const roles = new Map();
    const taken = new Set();
    const assign = (file, role) => { roles.set(file, role); if (role) taken.add(role); };
    const exact = { [data.igv.female_bam]: "female", [data.igv.male_bam]: "male", [data.igv.vcf]: "vcf" };
    for (const file of files) if (exact[file.name] && !taken.has(exact[file.name])) assign(file, exact[file.name]);
    for (const file of files) {
      if (roles.has(file)) continue;
      const name = file.name.toLowerCase();
      if (isVcf(name)) assign(file, taken.has("vcf") ? "" : "vcf");
      else if (name.includes("female") && !taken.has("female")) assign(file, "female");
      else if (name.includes("male") && !name.includes("female") && !taken.has("male")) assign(file, "male");
      else assign(file, ["female", "male"].find((pool) => !taken.has(pool)) || "");
    }
    return roles;
  }

  function buildAssignments() {
    const box = element("igv-assign");
    box.replaceChildren();
    for (const [file, role] of igvState.roles) {
      const row = document.createElement("label");
      row.className = "row";
      const name = document.createElement("span");
      name.textContent = file.name;
      const select = document.createElement("select");
      const choices = isVcf(file.name)
        ? [["vcf", "VCF"], ["", "not used"]]
        : [["female", "Female BAM"], ["male", "Male BAM"], ["", "not used"]];
      for (const [value, text] of choices) select.add(new Option(text, value, false, value === role));
      select.addEventListener("change", () => {
        igvState.roles.set(file, select.value);
        buildIgv();
      });
      row.append(name, select);
      box.append(row);
    }
  }

  function chosenFiles() {
    const chosen = {};
    const problems = [];
    for (const [file, role] of igvState.roles) {
      if (!role) continue;
      if (chosen[role]) {
        problems.push(`two files for ${role === "vcf" ? "the VCF" : "the " + role + " pool"}`);
        continue;
      }
      const index = indexOf(file);
      if (!index) problems.push(`no index for ${file.name} (open its .bai, .csi or .tbi with it)`);
      else chosen[role] = { url: file, index };
    }
    return { chosen, problems };
  }

  async function snpSites(vcfTrack, chr, start, end) {
    const sites = new Map(); // 0-based position -> REF
    if (!vcfTrack) return sites;
    for (const v of await vcfTrack.featureSource.getFeatures({ chr, start, end })) {
      const alts = String(v.alternateBases).split(",");
      if (SNP_BASES.has(v.referenceBases) && alts.every((a) => SNP_BASES.has(a))) {
        sites.set(v.pos - 1, v.referenceBases);
      }
    }
    return sites;
  }

  function majorityBase(item) {
    let best = "N";
    let most = 0;
    for (const base of SNP_BASES) {
      const count = item["pos" + base] + item["neg" + base];
      if (count > most) { most = count; best = base; }
    }
    return best;
  }

  const readsOf = (a) => (a.paired ? [a.firstAlignment, a.secondAlignment].filter(Boolean) : [a]);

  // Gives an alignment container a sequence that differs from the reads at VCF SNPs only.
  async function colourByVcf(container, vcfTrack) {
    const { start, end, coverageMap: coverage } = container;
    const sites = await snpSites(vcfTrack, container.chr, start, end);
    const reference = new Array(end - start);
    for (let bp = start; bp < end; bp++) {
      const item = coverage.coverage[bp - coverage.bpStart];
      reference[bp - start] = sites.has(bp) ? sites.get(bp) : item ? majorityBase(item) : "N";
      if (item && !sites.has(bp)) item.isMismatch = () => false;
    }
    for (const read of container.alignments.flatMap(readsOf)) {
      if (!read.seq || read.seq === "*" || !read.blocks) continue;
      const seq = read.seq.split("");
      for (const block of read.blocks) {
        if (block.type !== "M") continue; // soft clips and insertions keep their bases
        for (let j = 0; j < block.len; j++) {
          const bp = block.start + j;
          if (bp >= start && bp < end && !sites.has(bp)) seq[block.seqOffset + j] = reference[bp - start];
        }
      }
      read.seq = seq.join("");
    }
    coverage.refSeq = container.sequence = reference.join("");
  }

  async function buildIgv() {
    if (igvState.browser) {
      igv.removeBrowser(igvState.browser);
      igvState.browser = null;
      igvState.shown = null;
    }
    const { chosen, problems } = igvState.run
      ? { chosen: igvState.run.files, problems: igvState.run.problems }
      : chosenFiles();
    if (!chosen.female && !chosen.male) {
      igvStatus(problems.concat("open the female and male BAM files and their indexes").join("; "), true);
      return;
    }
    const sizes = data.igv.contigs.map((name, i) => `${name}\t${data.igv.lengths[i]}\n`).join("");
    try {
      const browser = await igv.createBrowser(element("igv"), {
        reference: {
          id: "pypsass",
          name: "Assembly",
          format: "chromsizes",
          fastaURL: URL.createObjectURL(new Blob([sizes], { type: "text/plain" })),
        },
        loadDefaultGenomes: false,
        search: false, // no web search service: the page makes no network request
        tracks: [],
      });
      igvState.browser = browser;
      const vcfTrack = chosen.vcf
        ? await browser.loadTrack({ type: "variant", format: "vcf", name: "VCF",
            url: chosen.vcf.url, indexURL: chosen.vcf.index })
        : null;
      for (const pool of ["female", "male"]) {
        if (!chosen[pool]) continue;
        const track = await browser.loadTrack({
          type: "alignment",
          format: "bam",
          name: pool[0].toUpperCase() + pool.slice(1),
          url: chosen[pool].url,
          indexURL: chosen[pool].index,
          // the reads that pypsass counts in depth
          filter: { vendorFailed: true, duplicates: true, secondary: true, supplementary: true,
                    mq: data.igv.min_mapq },
          alleleFreqThreshold: 0.01,
          coverageColor: POOL_COLORS[pool],
          visibilityWindow: IGV_MAX_SPAN,
        });
        // the original reads the alignments, then asks the genome (no sequence here) for one
        track.featureSource.getAlignments = async function (chr, bpStart, bpEnd) {
          const container = await this.bamReader.readAlignments(chr, bpStart, bpEnd);
          if (container.hasAlignments) await colourByVcf(container, vcfTrack);
          return container;
        };
      }
      browser.on("locuschange", onIgvLocus);
      const loaded = ["female", "male", "vcf"].filter((role) => chosen[role]);
      igvStatus(
        problems.concat(
          `showing ${loaded.join(", ")}` +
            (igvState.run ? " (the files of the pypsass run)" : "") +
            (chosen.vcf ? "; colours mark the VCF SNP alleles only" : "; open the VCF to colour its SNPs"),
        ).join("; "),
        problems.length > 0,
      );
      followPlot();
    } catch (error) {
      igvStatus("IGV could not open the files: " + (error.message || error), true);
    }
  }

  // The locus of the plots, 0-based half-open, when one contig is selected.
  function plotLocus() {
    const contigs = selected();
    if (contigs.length !== 1) return null;
    const [lo, hi] = state.range || fullRange(contigs);
    let start = Math.max(Math.ceil(lo) - 1, 0);
    let end = Math.min(Math.floor(hi), data.contigs.end[contigs[0]]);
    const wide = end - start > IGV_MAX_SPAN;
    if (wide) {
      start = Math.max(Math.round((start + end - IGV_MAX_SPAN) / 2), 0);
      end = start + IGV_MAX_SPAN;
    }
    return { chr: data.contigs.name[contigs[0]], start, end, wide };
  }

  const sameLocus = (a, b) =>
    a && b && a.chr === b.chr && Math.abs(a.start - b.start) < 1 && Math.abs(a.end - b.end) < 1;

  function followPlot() {
    const browser = igvState.browser;
    if (!browser) return;
    const locus = plotLocus();
    const note = element("igv-panel").querySelector(".igv-follow") || document.createElement("p");
    note.className = "note igv-follow";
    element("igv-status").after(note);
    if (!locus) {
      note.textContent = "Select one contig to move IGV with the plots.";
      return;
    }
    note.textContent = locus.wide
      ? `IGV shows the middle ${number.format(IGV_MAX_SPAN)} bp: zoom the plots to that or less to follow them.`
      : "";
    if (sameLocus(locus, igvState.shown)) return;
    igvState.shown = locus;
    browser.updateLoci([{ chr: locus.chr, start: locus.start, end: locus.end }]);
  }

  // IGV moved (drag, zoom, locus box): the plots follow, once the move settles.
  function onIgvLocus(frames) {
    clearTimeout(igvState.timer);
    igvState.timer = setTimeout(() => {
      const frame = frames[0];
      const locus = { chr: frame.chr, start: frame.start, end: frame.end };
      if (sameLocus(locus, igvState.shown)) return;
      const contig = data.contigs.name.indexOf(frame.chr);
      if (contig < 0) return; // not an analysed contig: nothing to show in the plots
      igvState.shown = locus;
      if (state.contigs.size !== 1 || !state.contigs.has(contig)) {
        state.contigs = new Set([contig]);
        coordinateCache = new Map();
        contigRows.forEach(({ box }, i) => { box.checked = i === contig; });
        updateContigCount();
      }
      // IGV shows at least 40 bp, also beyond the end of a shorter contig
      const start = Math.max(frame.start, data.contigs.start[contig]);
      const end = Math.min(frame.end, data.contigs.end[contig]);
      state.range = [start + 0.5, end + 0.5];
      render();
    }, 200);
  }

  function buildIgvPanel() {
    if (!data.igv) return;
    window.pypsassIgv = () => igvState.browser; // for the browser tests and the developer console
    // Each button keeps its own files, so the BAMs and the VCF can be opened in two steps.
    const picked = { bam: [], vcf: [] };
    for (const kind of ["bam", "vcf"]) {
      element(`igv-${kind}-files`).addEventListener("change", (event) => {
        igvState.run = null;
        picked[kind] = [...event.target.files];
        igvState.files = [...picked.bam, ...picked.vcf];
        const dataFiles = igvState.files.filter((f) => !isIndex(f.name) && (isBam(f.name) || isVcf(f.name)));
        igvState.roles = guessRoles(dataFiles);
        buildAssignments();
        buildIgv();
      });
    }
    igvStatus("Open the female and male BAM files with their indexes, and the VCF with its index.");
    if (location.protocol === "http:" || location.protocol === "https:") findRunFiles();
  }

  // Served by pypsass-view: the files of the run are a click away.
  async function findRunFiles() {
    let manifest;
    try {
      const response = await fetch("files.json", { cache: "no-store" });
      if (!response.ok) return; // served by something else: the file picker remains
      manifest = await response.json();
    } catch {
      return;
    }
    const files = {};
    for (const role of ["female", "male", "vcf"]) {
      if (manifest[role]) files[role] = { url: manifest[role].url, index: manifest[role].index };
    }
    if (!files.female && !files.male) {
      igvStatus(["pypsass-view serves no BAM file", ...(manifest.problems || [])].join("; "), true);
      return;
    }
    const button = element("igv-run-files");
    const loadRunFiles = () => {
      igvState.run = { files, problems: manifest.problems || [] };
      igvState.roles = new Map();
      element("igv-assign").replaceChildren();
      buildIgv();
    };
    button.hidden = false;
    button.textContent = "Reload the reads of this run";
    button.addEventListener("click", loadRunFiles);
    loadRunFiles(); // served by pypsass-view: no click needed
  }

  // --- controls ---

  // One sentence per column, shown when the mouse is over a metric.
  const METRIC_HELP = {
    windows: {
      n_sites_used: "VCF SNP sites used in the window (after the mask and --biallelic-snps).",
      n_sites_dropped: "VCF SNP sites of the window left out (masked, or multiallelic with --biallelic-snps).",
      n_callable_sites: "Unmasked bases of the window.",
      fst: "Window Fst between the pools, from the allele counts of its used sites.",
      pc1_female: "Loading of the female pool on the first PCA axis of the window's SNPs.",
      pc1_male: "Loading of the male pool on the first PCA axis of the window's SNPs.",
      pc1_var: "Share of the window's SNP variance on the first PCA axis.",
      avg_het_female: "Female pool unbiased heterozygosity summed over used sites, per callable base.",
      avg_het_male: "Male pool unbiased heterozygosity summed over used sites, per callable base.",
      pi_female: "Female pool nucleotide diversity per callable base.",
      pi_male: "Male pool nucleotide diversity per callable base.",
      female_snps: "Sites with an allele at the heterozygous frequency in the female pool and the homozygous one in the male pool.",
      male_snps: "Sites with an allele at the heterozygous frequency in the male pool and the homozygous one in the female pool.",
      depth_female: "Female pool read depth over the window.",
      depth_male: "Male pool read depth over the window.",
      avg_mapq_female: "Mean mapping quality of the female pool's read bases in the window.",
      avg_mapq_male: "Mean mapping quality of the male pool's read bases in the window.",
      prop_multiallelic_sites: "VCF SNP records with more than 2 alleles (before any filter), divided by the callable bases.",
      n_indels: "Indel records of the VCF in the window (before any filter).",
      prop_indels: "Indel records of the VCF divided by the callable bases.",
      prop_multimap_female: "Share of the female pool's read bases from multimapping reads.",
      prop_multimap_male: "Share of the male pool's read bases from multimapping reads.",
      rel_depth_female: "Female window depth divided by the pool's median window depth.",
      rel_depth_male: "Male window depth divided by the pool's median window depth.",
      depth_ratio_log2: "log2(female relative depth / male relative depth).",
      sex_linkage_score: "Mean robust z-score of Fst, |depth log2 ratio|, specific-SNP density and |pi difference|; positive when the male pool carries the specific SNPs (XY-like), negative for female (ZW-like).",
    },
    snps: {
      n_alleles: "Alleles of the site (REF plus ALT).",
      pool: "Pool the allele is specific to.",
      allele: "The pool-specific allele.",
      freq_female: "Frequency of the allele in the female pool.",
      freq_male: "Frequency of the allele in the male pool.",
      mapq_female: "Mean mapping quality of the female pool's reads at the site.",
      mapq_male: "Mean mapping quality of the male pool's reads at the site.",
    },
    fst_sites: {
      n_alleles: "Alleles of the site (REF plus ALT).",
      fst: "Fst between the pools at the site, from its allele counts.",
      mapq_female: "Mean mapping quality of the female pool's reads at the site.",
      mapq_male: "Mean mapping quality of the male pool's reads at the site.",
    },
  };

  function checkboxRow(labelText, checked, onChange, help) {
    const row = document.createElement("div");
    row.className = "row";
    const label = document.createElement("label");
    const box = document.createElement("input");
    box.type = "checkbox";
    box.checked = checked;
    box.addEventListener("change", () => onChange(box.checked));
    const text = document.createElement("span");
    text.textContent = labelText;
    if (help) label.title = help;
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
        }, METRIC_HELP[key] && METRIC_HELP[key][metric]);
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

  // --- alignment bar: a vertical line over the plots and the reads, moved with the mouse ---

  const bar = { x: null, dragging: false }; // x in pixels, from the left of <main>

  function placeBar() {
    const el = element("align-bar");
    const main = el.parentElement;
    el.hidden = !element("bar-show").checked;
    if (el.hidden) return;
    if (bar.x === null) bar.x = main.clientWidth / 2;
    bar.x = Math.min(Math.max(bar.x, 0), main.clientWidth - 1);
    el.style.left = bar.x + "px";
    el.style.height = main.scrollHeight + "px";
    // the genomic position under the bar, while it is over the plot area
    const label = el.querySelector(".label");
    const axis = plot._fullLayout && plot._fullLayout.xaxis;
    label.textContent = "";
    if (axis && !plot.hidden) {
      const x = bar.x + main.getBoundingClientRect().left - plot.getBoundingClientRect().left;
      if (x >= axis._offset && x <= axis._offset + axis._length) {
        const value = axis.p2d(x - axis._offset);
        label.textContent = state.contigs.size === 1 ? number.format(Math.round(value)) : "";
      }
    }
  }

  function setupBar() {
    const el = element("align-bar");
    const main = el.parentElement;
    element("bar-show").addEventListener("change", placeBar);
    el.addEventListener("mousedown", (event) => {
      bar.dragging = true;
      event.preventDefault();
    });
    el.addEventListener("dblclick", () => {
      bar.x = null;
      placeBar();
    });
    window.addEventListener("mousemove", (event) => {
      if (!bar.dragging) return;
      bar.x = event.clientX - main.getBoundingClientRect().left;
      placeBar();
    });
    window.addEventListener("mouseup", () => (bar.dragging = false));
    window.addEventListener("resize", placeBar);
    plot.on("plotly_afterplot", placeBar); // the plot's size and ranges move the label and height
    if (window.ResizeObserver) new ResizeObserver(placeBar).observe(main);
  }

  buildContigs();
  buildMetrics();
  buildNotices();
  buildIgvPanel();
  element("region-apply").addEventListener("click", applyRegion);
  element("region-reset").addEventListener("click", resetRegion);
  Plotly.newPlot(plot, [], {});
  setupBar();
  plot.on("plotly_relayout", onRelayout);
  plot.on("plotly_doubleclick", resetRegion);
  plot.addEventListener("wheel", onYWheel, { passive: false });
  plot.addEventListener("mousedown", onYDown);
  plot.addEventListener("dblclick", onYDoubleClick);
  plot.addEventListener("mousemove", onYHover);
  window.addEventListener("mousemove", onYMove);
  window.addEventListener("mouseup", () => (yDrag = null));
  render();
})();
