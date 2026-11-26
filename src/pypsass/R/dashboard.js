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
  const RATIO_RANGE = [0, 3]; // default y range of the female / male depth ratio
  const defaultYRange = (metric) =>
    metric === "depth_ratio" ? RATIO_RANGE : /^rel_depth_/.test(metric) ? DEPTH_RANGE : null;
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

  // Female-specific SNPs in excess (positive) in the female colour, male-specific (negative) in
  // the male one, no difference in grey; the line joining the windows stays neutral.
  // `centre` is the value of no difference: 0 for SNP counts, 1 for the depth ratio.
  function signedTrace(values, axis, mode, centre) {
    const t = trace(values, axis, COLORS.ink, "", mode);
    const tone = (color, odd) => (mode === "markers" && odd ? ALTERNATE[color] : color);
    t.marker.color = values.y.map((y, i) =>
      tone(y > centre ? COLORS.female : y < centre ? COLORS.male : COLORS.ink, values.odd[i]));
    return t;
  }

  function windowColor(metric) {
    if (/(^|_)female(_|$)/.test(metric)) return COLORS.female;
    if (/(^|_)male(_|$)/.test(metric)) return COLORS.male;
    return COLORS.ink;
  }

  function tracesOf(key, metric, axis, contigs, offsets, seenPools) {
    if (key === "windows") {
      const mode = contigs.length === 1 ? "lines+markers" : "markers";
      const values = points(key, "", metric, contigs, offsets);
      if (metric === "diff_female_male_snps") return [signedTrace(values, axis, mode, 0)];
      if (metric === "depth_ratio") return [signedTrace(values, axis, mode, 1)];
      return [trace(values, axis, windowColor(metric), "", mode)];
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
    syncSnapshot();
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
  function viewInterval() {
    const contigs = selected();
    if (contigs.length !== 1) return null;
    const [lo, hi] = state.range || fullRange(contigs);
    const start = Math.max(Math.ceil(lo) - 1, 0);
    const end = Math.min(Math.floor(hi), data.contigs.end[contigs[0]]);
    return { chr: data.contigs.name[contigs[0]], start, end };
  }

  function plotLocus() {
    const view = viewInterval();
    if (!view) return null;
    let { start, end } = view;
    const wide = end - start > IGV_MAX_SPAN;
    if (wide) {
      start = Math.max(Math.round((start + end - IGV_MAX_SPAN) / 2), 0);
      end = start + IGV_MAX_SPAN;
    }
    return { chr: view.chr, start, end, wide };
  }

  // --- saved intervals: snapshots of the view, exported as BED ---

  // An entry is {segments}: the displayed region cut by contig, each segment 0-based and half-open.
  const saved = [];
  const segmentLabel = (g) => `${g.chr}:${g.start + 1}-${g.end}`;
  const intervalLabel = (s) =>
    s.segments.length === 1
      ? segmentLabel(s.segments[0])
      : `${segmentLabel(s.segments[0])} … ${segmentLabel(s.segments[s.segments.length - 1])} (${s.segments.length} contigs)`;

  // The displayed region, as one segment per selected contig it covers (x is concatenated when
  // several contigs are selected).
  function viewSegments() {
    const contigs = selected();
    const offsets = layoutContigs(contigs);
    const [lo, hi] = state.range || fullRange(contigs);
    const segments = [];
    for (const i of contigs) {
      const shift = offsets.get(i);
      const a = Math.max(lo, shift + data.contigs.start[i]);
      const b = Math.min(hi, shift + data.contigs.end[i]);
      if (b <= a) continue;
      const start = Math.max(Math.ceil(a - shift) - 1, 0);
      const end = Math.min(Math.floor(b - shift), data.contigs.end[i]);
      if (end > start) segments.push({ chr: data.contigs.name[i], start, end });
    }
    return segments;
  }

  function syncSnapshot() {
    element("snap-add").disabled = viewSegments().length === 0;
    element("snap-note").textContent = "";
  }

  // Served over http (pypsass-view), the list lives in the run's pypsass_intervals.bed;
  // opened from disk, it is kept in the browser's localStorage, under a key of the run's contigs
  // (pages opened from disk can share one storage), and Export BED is the way to get a file.
  const INTERVALS_FILE = "pypsass_intervals.bed";
  const served = location.protocol === "http:" || location.protocol === "https:";
  let loaded = !served;
  let writing = Promise.resolve();

  const bedText = () =>
    saved
      .flatMap((s) => s.segments.map((g) => [g.chr, g.start, g.end, intervalLabel(s)].join("\t") + "\n"))
      .join("");

  function parseBed(text) {
    const found = [];
    let group = null; // the multi-contig entry being read: consecutive lines sharing its name
    for (const line of text.split(/\r?\n/)) {
      if (!line.trim() || /^(#|track|browser)/.test(line)) continue;
      const [chr, start, end, name] = line.split("\t");
      const [a, b] = [Number(start), Number(end)];
      if (!chr || !Number.isInteger(a) || !Number.isInteger(b) || a < 0 || b <= a) continue;
      const segment = { chr, start: a, end: b };
      if (name && name !== segmentLabel(segment)) {
        if (!group || group.name !== name) {
          group = { name, entry: { segments: [] } };
          found.push(group.entry);
        }
        group.entry.segments.push(segment);
      } else {
        group = null;
        found.push({ segments: [segment] });
      }
    }
    return found;
  }

  const sameEntry = (a, b) =>
    a.segments.length === b.segments.length &&
    a.segments.every((g, i) => g.chr === b.segments[i].chr && g.start === b.segments[i].start && g.end === b.segments[i].end);

  const addUnique = (entry) => {
    if (saved.some((s) => sameEntry(s, entry))) return false;
    saved.push(entry);
    return true;
  };

  function storageKey() {
    const text = data.contigs.name.map((n, i) => `${n}:${data.contigs.end[i]}`).join("|");
    let h = 0;
    for (const c of text) h = (Math.imul(h, 31) + c.codePointAt(0)) | 0;
    return "pypsass:intervals:" + (h >>> 0).toString(36);
  }

  function persistLocal() {
    const note = element("snap-note");
    try {
      if (saved.length) localStorage.setItem(storageKey(), bedText());
      else localStorage.removeItem(storageKey());
      note.textContent = saved.length ? "Kept in this browser; Export BED for a file." : "";
    } catch {
      note.textContent = "Could not keep the list across reloads: Export BED keeps it.";
    }
  }

  function loadLocal() {
    try {
      const text = localStorage.getItem(storageKey());
      if (text) parseBed(text).forEach(addUnique);
    } catch {
      // storage blocked: the list stays in the page
    }
    renderSaved();
  }

  function persist() {
    if (!served) return persistLocal();
    if (!loaded) return;
    const body = bedText();
    writing = writing
      .then(() => fetch(INTERVALS_FILE, { method: "PUT", body, headers: { "Content-Type": "text/plain" } }))
      .then((response) => {
        if (!response.ok) throw new Error(String(response.status));
        element("snap-note").textContent = "";
      })
      .catch(() => {
        element("snap-note").textContent =
          `Could not save ${INTERVALS_FILE}: open the dashboard with pypsass-view. Export BED keeps the list.`;
      });
  }

  async function loadSaved() {
    if (!served) return;
    try {
      const response = await fetch(INTERVALS_FILE, { cache: "no-store" });
      if (response.ok) {
        const before = saved.splice(0);
        parseBed(await response.text()).forEach(addUnique);
        const added = before.map(addUnique).includes(true);
        loaded = true;
        renderSaved();
        if (added) persist();
      }
      else if (response.status === 404 && saved.length) {
        loaded = true; // no file yet: write what was saved while waiting
        persist();
      }
    } catch {
      // no server behind the page: the list stays in the page
    }
    loaded = true;
  }

  function renderSaved() {
    const list = element("snap-list");
    list.replaceChildren();
    saved.forEach((s, i) => {
      const row = document.createElement("div");
      row.className = "row";
      const go = document.createElement("button");
      go.type = "button";
      go.className = "snap-go";
      go.textContent = intervalLabel(s);
      go.title = "Show this interval";
      go.addEventListener("click", () => restoreInterval(s));
      const del = document.createElement("button");
      del.type = "button";
      del.className = "only snap-del";
      del.textContent = "✕";
      del.title = "Remove";
      del.setAttribute("aria-label", "Remove " + intervalLabel(s));
      del.addEventListener("click", () => {
        saved.splice(i, 1);
        renderSaved();
        persist();
      });
      row.append(go, del);
      list.append(row);
    });
    element("snap-export").disabled = saved.length === 0;
    element("snap-clear").disabled = saved.length === 0;
    element("snap-count").textContent = saved.length ? String(saved.length) : "";
  }

  function addSnapshot() {
    const segments = viewSegments();
    if (!segments.length || !addUnique({ segments })) return;
    renderSaved();
    persist();
  }

  function restoreInterval(s) {
    const indices = s.segments.map((g) => data.contigs.name.indexOf(g.chr));
    if (indices.some((i) => i < 0)) return;
    state.contigs = new Set(indices);
    const offsets = layoutContigs(selected());
    const first = s.segments[0];
    const last = s.segments[s.segments.length - 1];
    state.range = [
      offsets.get(indices[0]) + first.start + 0.5,
      offsets.get(indices[indices.length - 1]) + last.end + 0.5,
    ];
    coordinateCache = new Map();
    contigRows.forEach(({ box }, i) => { box.checked = state.contigs.has(i); });
    updateContigCount();
    render();
  }

  function exportBed() {
    if (!saved.length) return;
    const url = URL.createObjectURL(new Blob([bedText()], { type: "text/plain" }));
    const link = document.createElement("a");
    link.href = url;
    link.download = INTERVALS_FILE;
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  // Add the intervals of a BED file (e.g. a list exported earlier) to the saved ones, skipping
  // duplicates and the contigs this run does not have.
  async function importBed(file) {
    if (!file) return;
    const note = element("snap-note");
    const found = parseBed(await file.text());
    const usable = found.filter((s) => s.segments.every((g) => data.contigs.name.includes(g.chr)));
    const added = usable.filter(addUnique).length;
    renderSaved();
    persist();
    const skipped = found.length - usable.length;
    note.textContent =
      `Imported ${added} of ${found.length} interval${found.length === 1 ? "" : "s"}` +
      (skipped ? ` (${skipped} on contigs not in this run)` : "") + ".";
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
      prop_female_snps: "Female-specific SNPs over the SNPs used in the window (NA without used sites).",
      prop_male_snps: "Male-specific SNPs over the SNPs used in the window (NA without used sites).",
      ratio_male_female_snps: "Male-specific SNPs divided by female-specific SNPs (NA without female-specific SNPs).",
      diff_female_male_snps: "Female-specific minus male-specific SNPs of the window: 0 no difference, negative male-biased, positive female-biased.",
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
      depth_ratio: "Female relative depth / male relative depth: 1 equal depth, above 1 more female depth, below 1 more male depth.",
      depth_ratio_log2: "log2(female relative depth / male relative depth).",
      sex_linkage_score: "Mean robust z-score of Fst, |depth log2 ratio|, specific-SNP density and |pi difference|; positive when the male pool carries the specific SNPs (XY-like), negative for female (ZW-like).",
    },
    snps: {
      n_alleles: "Alleles of the site (REF plus ALT).",
      pool: "Pool the allele is specific to.",
      allele: "The pool-specific allele.",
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

  // ---- Summary sheet: mapping and genome statistics, genome-wide Fst, folded SFS ----
  const SUMMARY_HELP = {
    uniquely_mapped: "Mapped reads that are not multimapping (NH of 1, or MAPQ above 0 without an NH tag).",
    multi_mapped: "Mapped reads with NH above 1 (or MAPQ 0 without an NH tag).",
    unmapped: "Reads without an alignment.",
    total: "Primary reads of the whole BAM file (secondary and supplementary alignments are not counted).",
    mapped_pct: "Uniquely and multi-mapped reads as a percentage of all reads.",
    duplicates: "Mapped reads flagged as duplicates (0x400); they are left out of depth and MAPQ.",
    duplicates_pct: "Duplicates as a percentage of the mapped reads.",
    mean_depth: "Mean read depth over the analysed, unmasked bases.",
  };
  const fmt = (x, digits) =>
    x === null || x === undefined ? "NA" : digits === undefined ? number.format(x) : x.toFixed(digits);

  function summaryTable(title, header, rows) {
    const table = document.createElement("table");
    table.className = "summary";
    const caption = document.createElement("caption");
    caption.textContent = title;
    table.appendChild(caption);
    const head = table.createTHead().insertRow();
    header.forEach((h) => {
      const th = document.createElement("th");
      th.textContent = h;
      head.appendChild(th);
    });
    const body = table.createTBody();
    rows.forEach(([label, help, ...cells]) => {
      const tr = body.insertRow();
      const th = document.createElement("th");
      th.scope = "row";
      th.textContent = label;
      if (help) th.title = help;
      tr.appendChild(th);
      cells.forEach((c) => (tr.insertCell().textContent = c));
    });
    return table;
  }

  function buildSummary() {
    const s = data.summary;
    const root = element("summary");
    const f = s.pools.female, m = s.pools.male;
    const pair = (key, digits) => [fmt(f[key], digits), fmt(m[key], digits)];
    const reads = [
      ["Uniquely mapped reads", SUMMARY_HELP.uniquely_mapped, ...pair("uniquely_mapped")],
      ["Multi-mapped reads", SUMMARY_HELP.multi_mapped, ...pair("multi_mapped")],
      ["Unmapped reads", SUMMARY_HELP.unmapped, ...pair("unmapped")],
      ["Total reads", SUMMARY_HELP.total, ...pair("total")],
      ["Mapped (%)", SUMMARY_HELP.mapped_pct, ...pair("mapped_pct", 2)],
      ["Duplicates", SUMMARY_HELP.duplicates, ...pair("duplicates")],
      ["Duplicates (% of mapped)", SUMMARY_HELP.duplicates_pct, ...pair("duplicates_pct", 2)],
      ["Mean depth", SUMMARY_HELP.mean_depth, ...pair("mean_depth", 1)],
    ];
    root.appendChild(summaryTable("Mapping (QC) per pool", ["", "Female", "Male"], reads));
    const k = s.sites;
    const sites = [
      ["VCF records", "Every record of the VCF (in the region), of any kind.", fmt(k.vcf_records)],
      ["Dropped: indels", "Records with an allele of another length than REF.", fmt(k.indels)],
      ["Dropped: other records", "Records that are neither SNPs nor indels.", fmt(k.other)],
      ["Multiallelic SNPs", "SNPs with several ALT alleles (dropped by --biallelic-snps).", fmt(k.multiallelic_snps)],
      ["SNP sites kept", "SNP sites left after the filters on the records and the mask.", fmt(k.snps)],
      ["Dropped: below min depth (" + s.min_depth + ")", "Kept SNP sites below --min-depth in a pool.", fmt(k.below_min_depth)],
      ["SNP sites used", "Sites with depth in both pools and a difference between them: the Fst sites.", fmt(k.usable)],
    ];
    root.appendChild(summaryTable("Sites before and after filtering", ["", "Sites"], sites));
    const fst = document.createElement("p");
    fst.id = "genome-fst";
    fst.innerHTML = "Genome-wide Fst between the pools: <b></b>";
    fst.querySelector("b").textContent = fmt(s.fst, 4);
    fst.title = "1 - sum of the within-pool diversity / sum of the between-pool diversity over all used sites.";
    root.appendChild(fst);
    const note = document.createElement("p");
    note.className = "note";
    note.textContent =
      "SFS of the biallelic SNPs: the reads of each site are projected to " + s.sfs_samples +
      " reads (hypergeometric), so sites with fewer reads in a pool are skipped (female " +
      number.format(f.sfs_skipped) + ", male " + number.format(m.sfs_skipped) + "). " +
      "Bars give the share of the " + number.format(Math.round(f.sfs_sites)) + " / " +
      number.format(Math.round(m.sfs_sites)) + " (female / male) sites kept. " +
      "The folded SFS counts the minor allele; the unfolded SFS counts the ALT allele " +
      "(the VCF has no ancestral allele, so it is not a derived-allele SFS).";
    const spectra = [
      ["sfs-plot", "sfs", "Folded", "Minor allele count"],
      ["sfs-unfolded-plot", "sfs_unfolded", "Unfolded", "ALT allele count"],
    ];
    for (const [id, key, label, xlabel] of spectra) {
      if (!f[key]) continue; // a summary.json from an older version
      const chart = document.createElement("div");
      chart.id = id;
      root.appendChild(chart);
      const bins = f[key].map((_, i) => i);
      Plotly.newPlot(
        chart,
        [["female", f], ["male", m]].map(([pool, p]) => ({
          type: "bar", name: pool, x: bins, y: p[key], marker: { color: COLORS[pool] },
        })),
        {
          barmode: "group", height: 320, margin: { l: 60, r: 20, t: 30, b: 50 },
          title: { text: label + " site frequency spectrum (" + s.sfs_samples + " reads)", font: { size: 13 } },
          xaxis: { title: xlabel, dtick: Math.max(1, Math.ceil(bins.length / 16)) },
          yaxis: { title: "Proportion of sites", rangemode: "tozero" },
          legend: { orientation: "h", y: 1.12 },
        },
        { displaylogo: false, responsive: true }
      );
    }
    root.appendChild(note);
    const sized = [["female", f], ["male", m]].filter(([, p]) => p.sfs_pool);
    if (sized.length) {
      const chart = document.createElement("div");
      chart.id = "sfs-pool-plot";
      root.appendChild(chart);
      Plotly.newPlot(
        chart,
        sized.map(([pool, p]) => ({
          type: "bar", name: pool, x: p.sfs_pool.map((_, i) => i + 1), y: p.sfs_pool,
          marker: { color: COLORS[pool] },
        })),
        {
          barmode: "group", height: 320, margin: { l: 60, r: 20, t: 30, b: 50 },
          title: { text: "Folded site frequency spectrum (pool model)", font: { size: 13 } },
          xaxis: { title: "Minor allele copies in the pool" },
          yaxis: { title: "Proportion of polymorphic sites", rangemode: "tozero" },
          showlegend: true, legend: { orientation: "h", y: 1.12 },
        },
        { displaylogo: false, responsive: true }
      );
      const model = document.createElement("p");
      model.className = "note";
      model.textContent =
        "Maximum-likelihood estimate accounting for the pool size, read depth, sequencing error (" +
        s.sequencing_error + ") and the detection thresholds (at least " + s.min_alternate_count +
        " reads and a fraction of " + s.min_alternate_fraction + " of each allele). With more " +
        "chromosomes than reads, the rarest classes are unreliable.";
      root.appendChild(model);
    }
  }

  // Observed female / male histograms with the expected position of each segregation case.
  const SYSTEM_COLORS = { autosomal: "#222222", XY: "#0072B2", ZW: "#D55E00" };
  const SEGREGATION_CHARTS = ["segregation-freq-plot", "segregation-depth-plot"];

  function segregationChart(id, histogram, theory, layout) {
    const chart = document.createElement("div");
    chart.id = id;
    element("summary").appendChild(chart);
    const centres = histogram.counts.map((_, i) => +(i * histogram.step).toFixed(4));
    const heatmap = {
      type: "heatmap", x: centres, y: centres, hoverongaps: false, showlegend: false,
      z: histogram.counts.map((row) => row.map((n) => (n > 0 ? Math.log10(n) : null))),
      customdata: histogram.counts,
      colorscale: "Viridis",
      colorbar: { title: "log10 count", thickness: 12, len: 0.5, y: 0.2 },
      hovertemplate: "female %{x}<br>male %{y}<br>count %{customdata}<extra></extra>",
    };
    // the size comes from the CSS, so that it holds when the sheet is shown and resized
    Plotly.newPlot(
      chart,
      [heatmap, ...theory],
      Object.assign(
        { margin: { l: 60, r: 20, t: 40, b: 50 }, legend: { x: 1.02, y: 1 }, hovermode: "closest" },
        layout
      ),
      { displaylogo: false, responsive: true }
    );
  }

  // one legend entry per system, which shows or hides all its lines and points
  function theoryTraces(items, trace) {
    const seen = new Set();
    return items.map((item) => {
      const first = !seen.has(item.system);
      seen.add(item.system);
      return {
        type: "scatter", legendgroup: item.system, name: item.system, showlegend: first,
        hovertemplate: item.label + "<extra></extra>", ...trace(item),
      };
    });
  }

  // White under the theory, so that it stands out from the dark cells; hidden with its system.
  function halo(traces) {
    return traces.map((trace) => ({
      ...trace, showlegend: false, hoverinfo: "skip", hovertemplate: undefined,
      ...(trace.mode === "lines"
        ? { line: { color: "#fff", width: 5 } }
        : { marker: { color: "#fff", size: trace.marker.size + 6 } }),
    }));
  }

  function squareAxes(xTitle, yTitle, range) {
    const axis = (title) => ({ title, range, constrain: "domain", zeroline: false, showgrid: false });
    return { xaxis: axis(xTitle), yaxis: { ...axis(yTitle), scaleanchor: "x" } };
  }

  function buildSegregation() {
    const segregation = data.summary.segregation;
    if (!segregation) return; // a summary.json from an older version
    const lines = theoryTraces(segregation.lines, (line) => ({
      mode: "lines", x: [line.x0, line.x1], y: [line.y0, line.y1],
      line: { color: SYSTEM_COLORS[line.system], width: 2, dash: line.dashed ? "dash" : "solid" },
    }));
    const dots = theoryTraces(segregation.dots, (dot) => ({
      mode: "markers", x: [dot.x], y: [dot.y], showlegend: false,
      marker: { color: SYSTEM_COLORS[dot.system], size: 10 },
    }));
    const theory = [...halo(lines), ...lines, ...halo(dots), ...dots];
    const box = (b, color, width) => ({
      type: "rect", x0: b.x0, x1: b.x1, y0: b.y0, y1: b.y1, line: { color, width },
    });
    segregationChart("segregation-freq-plot", segregation.frequencies, theory, {
      title: { text: "Allele frequencies: observed and expected", font: { size: 13 } },
      ...squareAxes("Female pool ALT frequency", "Male pool ALT frequency", [-0.02, 1.02]),
      shapes: segregation.bands.flatMap((b) => [box(b, "#fff", 4), box(b, COLORS[b.pool], 1.5)]),
    });
    const points = theoryTraces(segregation.depth_points, (point) => ({
      mode: "markers", x: [point.x], y: [point.y],
      marker: { color: "#fff", size: 11, line: { color: SYSTEM_COLORS[point.system], width: 2.5 } },
    }));
    segregationChart("segregation-depth-plot", segregation.depth, [...halo(points), ...points], {
      title: { text: "Relative depth: observed and expected", font: { size: 13 } },
      ...squareAxes("Female relative depth", "Male relative depth", [-0.05, 2.5]),
      annotations: segregation.depth_points.map((p) => {
        // the normal windows lie along the diagonal: its label goes below and to the right
        const normal = p.x === 1 && p.y === 1;
        return {
          x: normal ? 1.2 : p.x, y: normal ? 0.88 : p.y, text: p.label, showarrow: false,
          yshift: normal ? 0 : 14, xanchor: p.x >= 2 ? "center" : "left",
          font: { size: 11, color: SYSTEM_COLORS[p.system] }, bgcolor: "#fff",
        };
      }),
    });
    const note = document.createElement("p");
    note.className = "note";
    note.textContent =
      "Frequencies: " + number.format(segregation.frequencies.n_sites) + " biallelic SNPs with " +
      "depth of at least " + data.summary.min_depth + " in both pools. Lines give the expected " +
      "ALT frequencies of each case as f goes from 0 to 1, dots the fixed differences (f = 1), " +
      "boxes the male- (blue) and female-specific (orange) SNP bands. Depth: " +
      number.format(segregation.depth.n_windows) + " windows (" +
      number.format(segregation.depth.n_outside) + " beyond the axes); the expected points " +
      "assume a reference of the homogametic sex.";
    element("summary").appendChild(note);
  }

  function setupTabs() {
    if (!data.summary) return;
    buildSummary();
    buildSegregation();
    const tabs = ["genome", "summary"];
    function show(name) {
      document.body.classList.toggle("summary-tab", name === "summary");
      element("summary").hidden = name !== "summary";
      tabs.forEach((t) => element("tab-" + t).setAttribute("aria-selected", String(t === name)));
      // a chart drawn while hidden has no size
      const charts = name === "summary"
        ? ["sfs-plot", "sfs-unfolded-plot", "sfs-pool-plot", ...SEGREGATION_CHARTS].map((id) => document.getElementById(id)).filter(Boolean)
        : [plot];
      charts.forEach((c) => Plotly.Plots.resize(c));
    }
    tabs.forEach((t) => element("tab-" + t).addEventListener("click", () => show(t)));
  }

  buildContigs();
  buildMetrics();
  buildNotices();
  buildIgvPanel();
  setupTabs();
  element("region-apply").addEventListener("click", applyRegion);
  element("region-reset").addEventListener("click", resetRegion);
  element("snap-add").addEventListener("click", addSnapshot);
  element("snap-export").addEventListener("click", exportBed);
  element("snap-import").addEventListener("click", () => element("snap-file").click());
  element("snap-file").addEventListener("change", (event) => {
    importBed(event.target.files[0]);
    event.target.value = ""; // the same file can be chosen again
  });
  element("snap-clear").addEventListener("click", () => {
    saved.length = 0;
    renderSaved();
    persist();
  });
  renderSaved();
  if (served) loadSaved();
  else loadLocal();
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
