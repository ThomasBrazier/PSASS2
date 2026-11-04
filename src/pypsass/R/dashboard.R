# Interactive dashboard of a pypsass run: one HTML file with its data, needing no server or internet.
#
# Usage: Rscript dashboard.R windows.tsv pool_specific_snps.tsv fst_sites.tsv contigs.tsv output.html
#        max_rows max_windows assets_dir
# contigs.tsv has the analysed contigs in display order: contig, start, end (0-based, half-open).
# dashboard.js and dashboard.css, in assets_dir, are inlined with plotly.js. Anything printed is a
# notice for the user. The output only appears once complete.

COORDINATES = c("contig", "start", "end", "pos")
DEFAULT_METRICS = c("fst", "shared_axis_var", "female_snps", "male_snps", "depth_ratio_log2")
SNP_METRICS = c("freq_female", "freq_male", "mapq_female", "mapq_male")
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

# Sorted indices of the rows kept: the highest values of `by`, or evenly spaced rows without it.
kept_rows = function(n, max_rows, by = NULL) {
  if (n <= max_rows) return(seq_len(n))
  if (is.null(by)) return(unique(round(seq(1, n, length.out = max_rows))))
  sort(head(order(by, decreasing = TRUE, na.last = TRUE), max_rows))
}

encode_table = function(table, name, contigs, metrics, kept, extra = list()) {
  rows = table[kept, , drop = FALSE]
  contig = match(rows$contig, contigs) - 1L
  if (anyNA(contig)) {
    stop(name, " has contigs missing from the analysed ones: ",
         paste(head(unique(rows$contig[is.na(contig)]), 5), collapse = ", "))
  }
  if (nrow(rows) < nrow(table)) {
    cat(sprintf("%s: the dashboard shows %d of %d rows\n", name, nrow(rows), nrow(table)))
  }
  c(
    list(
      n_total = jsonlite::unbox(nrow(table)),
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
  if (length(args) != 8) {
    stop("usage: dashboard.R windows.tsv snps.tsv fst.tsv contigs.tsv output.html max_rows ",
         "max_windows assets_dir")
  }
  windows = read_table(args[1], "contig")
  snps = read_table(args[2], c("contig", "pool", "allele"))
  fst = read_table(args[3], "contig")
  contigs = read_table(args[4], "contig")
  output = args[5]
  max_rows = as.integer(args[6])
  max_windows = as.integer(args[7])
  assets = args[8]

  window_metrics = setdiff(names(windows), COORDINATES)
  data = list(
    contigs = list(
      name = contigs$contig,
      start = as.integer(contigs$start),
      end = as.integer(contigs$end)
    ),
    default_metrics = intersect(DEFAULT_METRICS, window_metrics),
    windows = encode_table(windows, "windows.tsv", contigs$contig, window_metrics,
                           kept_rows(nrow(windows), max_windows)),
    snps = encode_table(snps, "pool_specific_snps.tsv", contigs$contig,
                        intersect(SNP_METRICS, names(snps)), kept_rows(nrow(snps), max_rows),
                        extra = list(pool = "pool")),
    fst_sites = encode_table(fst, "fst_sites.tsv", contigs$contig,
                             intersect(FST_METRICS, names(fst)),
                             kept_rows(nrow(fst), max_rows, by = fst$fst))
  )
  json = jsonlite::toJSON(data, na = "null", digits = I(6), auto_unbox = FALSE)
  # no "<" in the JSON means that no contig name can close the script element
  json = gsub("<", "\\u003c", as.character(json), fixed = TRUE)

  css = read_text(file.path(assets, "dashboard.css"))
  script = read_text(file.path(assets, "dashboard.js"))
  plotly_js = read_text(file.path(system.file("htmlwidgets/lib/plotlyjs", package = "plotly"),
                                  "plotly-latest.min.js"))
  plotly_js = gsub("</script", "<\\/script", plotly_js, fixed = TRUE, useBytes = TRUE)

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
             "<aside id=\"controls\"><h1>pyPSASS</h1>\n",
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
             "<section><h2>Metrics</h2><div id=\"metric-list\"></div></section>\n",
             "</aside>\n<main><div id=\"notices\"></div><p id=\"message\" hidden></p>",
             "<div id=\"plot\"></div></main>\n",
             "<script type=\"application/json\" id=\"data\">")
  write_part(json)
  write_part("</script>\n<script>")
  write_part(plotly_js)
  write_part("</script>\n<script>")
  write_part(script)
  write_part("</script>\n</body>\n</html>")
  close(connection)
  if (!file.rename(temporary, output)) stop("cannot write ", output)
}

main(commandArgs(trailingOnly = TRUE))
