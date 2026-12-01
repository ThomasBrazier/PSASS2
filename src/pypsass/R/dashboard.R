# Interactive dashboard of a pypsass run: one HTML file with its data, needing no server or internet.
#
# Usage: Rscript dashboard.R windows.tsv pool_specific_snps.tsv pool_specific_indels.tsv fst_sites.tsv
#        contigs.tsv output.html n_windows n_snps n_indels n_fst assets_dir [igv=igv.json]
#        [summary=summary.json]
# The tables hold the rows to show; n_* are the rows of the full tables, which the page states.
# contigs.tsv has the analysed contigs in display order: contig, start, end (0-based, half-open).
# dashboard.js and dashboard.css, in assets_dir, are inlined with plotly.js. With igv.json (contig
# lengths, BAM and VCF file names, minimum MAPQ), the page gets an IGV panel and igv.min.js, also from
# assets_dir, is inlined too. The output only appears once complete.

COORDINATES = c("contig", "start", "end", "pos")
# a small set: every panel draws all its points, so each one makes the page slower
DEFAULT_METRICS = c("fst", "diff_female_male_snps", "depth_ratio", "sex_linkage_score",
                    "post_joint_xy", "post_joint_zw")
# window columns holding words: not metrics
TEXT_COLUMNS = c("depth_class", "sex_call")
SNP_METRICS = c("mapq_female", "mapq_male")
FST_METRICS = c("fst", "mapq_female", "mapq_male")

read_table = function(path, text_columns) {
  # as text first, so that only numeric columns have missing values: "NA" and "T" can be contig names
  table = read.delim(path, check.names = FALSE, colClasses = "character", na.strings = character(0))
  numeric_columns = setdiff(names(table), text_columns)
  table[numeric_columns] = lapply(table[numeric_columns], function(x) {
    values = type.convert(x, na.strings = "NA", as.is = TRUE)
    if (is.logical(values)) as.numeric(values) else values # a column without any value
  })
  table
}

encode_table = function(rows, name, contigs, metrics, total, extra = list()) {
  contig = match(rows$contig, contigs) - 1L
  if (anyNA(contig)) {
    stop(name, " has contigs missing from the analysed ones: ",
         paste(head(unique(rows$contig[is.na(contig)]), 5), collapse = ", "))
  }
  c(
    list(
      n_total = jsonlite::unbox(total),
      n_kept = jsonlite::unbox(nrow(rows)),
      contig = contig,
      pos = as.integer(rows$pos),
      metrics = metrics,
      values = setNames(lapply(metrics, function(m) as.numeric(rows[[m]])), metrics)
    ),
    lapply(extra, function(column) rows[[column]])
  )
}

read_text = function(path) readChar(path, file.size(path), useBytes = TRUE)

main = function(args) {
  if (length(args) < 11) {
    stop("usage: dashboard.R windows.tsv snps.tsv indels.tsv fst.tsv contigs.tsv output.html ",
         "n_windows n_snps n_indels n_fst assets_dir [igv=igv.json] [summary=summary.json]")
  }
  extra = if (length(args) > 11) args[12:length(args)] else character()
  extra_file = function(name) {
    prefix = paste0(name, "=")
    found = extra[startsWith(extra, prefix)]
    if (length(found)) substring(found[1], nchar(prefix) + 1) else NULL
  }
  windows = read_table(args[1], c("contig", TEXT_COLUMNS))
  snps = read_table(args[2], c("contig", "pool", "ref", "allele"))
  indels = read_table(args[3], c("contig", "pool", "ref", "allele"))
  fst = read_table(args[4], "contig")
  contigs = read_table(args[5], "contig")
  output = args[6]
  totals = as.integer(args[7:10]) # exact: decimal numbers are rounded in the JSON
  assets = args[11]
  igv_file = extra_file("igv")
  igv = if (!is.null(igv_file)) jsonlite::read_json(igv_file, simplifyVector = TRUE) else NULL
  summary_file = extra_file("summary")

  window_metrics = setdiff(names(windows), c(COORDINATES, TEXT_COLUMNS))
  data = list(
    contigs = list(
      name = contigs$contig,
      start = as.integer(contigs$start),
      end = as.integer(contigs$end)
    ),
    default_metrics = intersect(DEFAULT_METRICS, window_metrics),
    windows = encode_table(windows, "windows.tsv", contigs$contig, window_metrics, totals[1]),
    snps = encode_table(snps, "pool_specific_snps.tsv", contigs$contig,
                        intersect(SNP_METRICS, names(snps)), totals[2],
                        extra = list(pool = "pool")),
    indels = encode_table(indels, "pool_specific_indels.tsv", contigs$contig,
                          intersect(SNP_METRICS, names(indels)), totals[3],
                          extra = list(pool = "pool")),
    fst_sites = encode_table(fst, "fst_sites.tsv", contigs$contig,
                             intersect(FST_METRICS, names(fst)), totals[4])
  )
  if (!is.null(igv)) {
    data$igv = list(
      contigs = as.character(igv$contigs),
      lengths = as.integer(igv$lengths), # exact: decimal numbers are rounded in the JSON
      female_bam = jsonlite::unbox(igv$female_bam),
      male_bam = jsonlite::unbox(igv$male_bam),
      vcf = jsonlite::unbox(igv$vcf),
      min_mapq = jsonlite::unbox(as.integer(igv$min_mapq))
    )
  }
  json = jsonlite::toJSON(data, na = "null", digits = I(6), auto_unbox = FALSE)
  if (!is.null(summary_file)) {
    # the summary is already JSON, written by pypsass: embed it as the "summary" key
    json = paste0(sub("\\}\\s*$", "", as.character(json)), ",\"summary\":",
                  trimws(read_text(summary_file)), "}")
  }
  # no "<" in the JSON means that no contig name can close the script element
  json = gsub("<", "\\u003c", as.character(json), fixed = TRUE)

  css = read_text(file.path(assets, "dashboard.css"))
  script = read_text(file.path(assets, "dashboard.js"))
  plotly_js = read_text(file.path(system.file("htmlwidgets/lib/plotlyjs", package = "plotly"),
                                  "plotly-latest.min.js"))
  plotly_js = gsub("</script", "<\\/script", plotly_js, fixed = TRUE, useBytes = TRUE)
  igv_js = if (is.null(igv)) NULL else
    gsub("</script", "<\\/script", read_text(file.path(assets, "igv.min.js")), fixed = TRUE,
         useBytes = TRUE)

  # a failure must not replace the dashboard of an earlier run by a partial page
  temporary = paste0(output, ".tmp")
  on.exit(unlink(temporary))
  connection = file(temporary, open = "wb")
  write_part = function(...) writeLines(paste0(...), connection, useBytes = TRUE)
  write_part("<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n",
             "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n",
             "<title>pyPSASS dashboard</title>\n<style>")
  write_part(css)
  write_part("</style>\n</head>\n<body>\n",
             "<aside id=\"controls\" class=\"genome-only\"><h1>pyPSASS</h1>\n",
             "<section><h2>Contigs</h2><input id=\"contig-search\" type=\"search\" ",
             "placeholder=\"Search contigs\" aria-label=\"Search contigs\">\n",
             "<div class=\"actions\"><button id=\"contigs-all\" type=\"button\">All</button>",
             "<button id=\"contigs-none\" type=\"button\">None</button>",
             "<span id=\"contig-count\"></span></div>\n",
             "<div id=\"contig-list\" class=\"list\"></div></section>\n",
             "<section><h2>Region</h2><div class=\"region\">",
             "<label>Start <input id=\"region-start\" type=\"number\" min=\"1\" step=\"1\"></label>",
             "<label>End <input id=\"region-end\" type=\"number\" min=\"1\" step=\"1\"></label></div>\n",
             "<div class=\"actions\"><button id=\"region-apply\" type=\"button\">Zoom</button>",
             "<button id=\"region-reset\" type=\"button\">Reset</button></div>\n",
             "<p id=\"region-note\" class=\"note\"></p></section>\n",
             "<section><h2>Saved intervals <span id=\"snap-count\"></span></h2>",
             "<div class=\"actions\"><button id=\"snap-add\" type=\"button\">Snapshot</button>",
             "<button id=\"snap-export\" type=\"button\">Export BED</button>",
             "<button id=\"snap-import\" type=\"button\">Import BED</button>",
             "<input id=\"snap-file\" type=\"file\" accept=\".bed,.txt,text/plain\" hidden>",
             "<button id=\"snap-clear\" type=\"button\">Clear</button></div>\n",
             "<p id=\"snap-note\" class=\"note\"></p>",
             "<div id=\"snap-list\" class=\"list\"></div></section>\n",
             "<section><h2>Alignment bar</h2><label class=\"row\"><input id=\"bar-show\" type=\"checkbox\">",
             "<span>Show a vertical bar</span></label>\n",
             "<p class=\"note\">Drag it over the plots and the reads to compare positions; ",
             "double-click it to centre it.</p></section>\n",
             "<section><h2>Metrics</h2><div id=\"metric-list\"></div></section>\n",
             "</aside>\n<main>",
             if (is.null(summary_file)) "" else paste0(
               "<nav id=\"tabs\" role=\"tablist\">",
               "<button type=\"button\" role=\"tab\" id=\"tab-genome\" aria-selected=\"true\">Genome</button>",
               "<button type=\"button\" role=\"tab\" id=\"tab-summary\" aria-selected=\"false\">Summary</button>",
               "</nav>\n<section id=\"summary\" hidden></section>\n"),
             "<details id=\"help\" class=\"genome-only\" open><summary>How to use this dashboard</summary><ul>",
             "<li><b>Choose</b> contigs, region and metrics in the left panel; each metric is a panel ",
             "(hover a metric for how it is calculated).</li>",
             "<li><b>Zoom</b>: drag a box along a panel to select a region; all panels follow. ",
             "With one contig, Start and End give an exact region.</li>",
             "<li><b>Unzoom</b>: double-click in a plot to return to the selected contigs in full.</li>",
             "<li><b>Rescale the Y axis</b>: scroll or drag on a panel's Y-axis labels (left margin) to ",
             "zoom or move that axis; double-click the labels to reset it. Relative depth starts at 0&ndash;6.</li>",
             "<li><b>Vertical bar</b>: tick <i>Show a vertical bar</i> in the left panel, then drag the ",
             "line across the plots and reads to compare positions; double-click it to centre it.</li>",
             "</ul></details>\n",
             "<div id=\"notices\" class=\"genome-only\"></div><p id=\"message\" hidden></p>",
             "<div id=\"plot\" class=\"genome-only\"></div><div id=\"align-bar\" class=\"genome-only\" hidden><span class=\"label\"></span></div>\n",
             if (is.null(igv)) "" else paste0(
               "<section id=\"igv-panel\" class=\"genome-only\"><h2>Reads (IGV)</h2>\n",
               "<div class=\"igv-files\"><button id=\"igv-run-files\" type=\"button\" hidden>",
               "Load the reads of this run</button>\n",
               "<label class=\"file-button\">Open BAM + index",
               "<input id=\"igv-bam-files\" type=\"file\" multiple accept=\".bam,.bai,.csi\"></label>\n",
               "<label class=\"file-button\">Open VCF",
               "<input id=\"igv-vcf-files\" type=\"file\" multiple accept=\".vcf,.gz,.bgz,.tbi,.csi\"></label>\n",
               "<span class=\"note\">Read on this computer only, never uploaded.</span></div>\n",
               "<div id=\"igv-assign\"></div><p id=\"igv-status\" class=\"note\"></p>\n",
               "<div id=\"igv\"></div></section>\n"),
             "</main>\n",
             "<script type=\"application/json\" id=\"data\">")
  write_part(json)
  write_part("</script>\n<script>")
  write_part(plotly_js)
  write_part("</script>\n<script>")
  if (!is.null(igv_js)) {
    write_part(igv_js)
    write_part("</script>\n<script>")
  }
  write_part(script)
  write_part("</script>\n</body>\n</html>")
  close(connection)
  if (!file.rename(temporary, output)) stop("cannot write ", output)
}

main(commandArgs(trailingOnly = TRUE))
