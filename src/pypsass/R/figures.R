# Figures of a pypsass run: a JPEG and an RDS per figure (see the README for reusing the RDS files).
#
# Usage: Rscript figures.R windows.tsv contigs.tsv figure_dir top_contigs circular(0|1) [summary.json]
# contigs.tsv has the analysed contigs in display order: contig, start, end (0-based, half-open).

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

if (capabilities("cairo")) options(bitmapType = "cairo") # no X11 needed

FEMALE = c(dark = "#D55E00", light = "#F0A97A")
MALE = c(dark = "#0072B2", light = "#7FB8D8")
NEUTRAL = c(dark = "#222222", light = "#9A9A9A")
GUIDE = "#6B6B6B"
BAND = "#F3F3F3"

WIDTH_MM = 180
DPI = 300
JPEG_QUALITY = 95
MAX_LABELLED_CONTIGS = 30
MIN_LABEL_GAP = 0.03 # fraction of the genome between contig labels, so that they never overlap
MAX_RATIO = 3 # depth ratios (F/M, natural scale) are squished to 0 - this value

FST_LABEL = expression(F[ST])
RATIO_LABEL = "Depth ratio (F/M)"
DISPLAY_NOTE = paste0("FST clipped to 0-1 for display; depth ratio limited to 0-", MAX_RATIO,
                       ".")

theme_pypsass = function() {
  theme_classic(base_size = 8) +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      panel.grid.major.y = element_line(colour = "#E3E3E3", linewidth = 0.25),
      axis.line = element_line(linewidth = 0.3),
      axis.ticks = element_line(linewidth = 0.3),
      legend.position = "none",
      plot.tag = element_text(size = 9, face = "bold"),
      plot.caption = element_text(size = 6, colour = GUIDE)
    )
}

save_jpeg = function(plot, path, height_mm) {
  ggsave(path, plot, device = "jpeg", width = WIDTH_MM, height = height_mm, units = "mm",
         dpi = DPI, quality = JPEG_QUALITY, bg = "white")
}

save_figure = function(plot, stem, height_mm) {
  save_jpeg(plot, paste0(stem, ".jpeg"), height_mm)
  saveRDS(plot, paste0(stem, ".rds"))
}

# Display values, with the raw window table reduced to what the figures draw.
prepare_windows = function(windows, contigs) {
  windows$contig = as.character(windows$contig)
  windows$diff_snps = windows$female_snps - windows$male_snps
  windows$diff_indels = windows$female_indels - windows$male_indels
  windows$fst_plot = pmin(pmax(windows$fst, 0), 1)
  windows$ratio_plot = pmin(pmax(windows$depth_ratio, 0), MAX_RATIO)
  windows[windows$contig %in% contigs$contig, ]
}

# Cumulative genome coordinates, in Mb, and each contig's alternating shade.
genome_layout = function(contigs) {
  contigs$span = contigs$end - contigs$start
  contigs$offset = c(0, head(cumsum(contigs$span), -1))
  contigs$shade = ifelse(seq_len(nrow(contigs)) %% 2 == 1, "dark", "light")
  contigs$mid_mb = (contigs$offset + contigs$span / 2) / 1e6
  contigs$xmin_mb = contigs$offset / 1e6
  contigs$xmax_mb = (contigs$offset + contigs$span) / 1e6
  contigs
}

add_genome_coordinates = function(windows, layout) {
  i = match(windows$contig, layout$contig)
  windows$x = (windows$pos - layout$start[i] + layout$offset[i]) / 1e6
  windows$shade = layout$shade[i]
  windows
}

# Contigs to label, from the left, skipping those too close to the previous label.
labelled_contigs = function(layout) {
  min_gap = MIN_LABEL_GAP * max(layout$xmax_mb)
  labelled = integer(0)
  for (i in seq_len(nrow(layout))) {
    if (length(labelled) == MAX_LABELLED_CONTIGS) break
    if (length(labelled) == 0 || layout$mid_mb[i] - layout$mid_mb[tail(labelled, 1)] >= min_gap) {
      labelled = c(labelled, i)
    }
  }
  labelled
}

genome_x_scale = function(layout, show_labels) {
  labelled = labelled_contigs(layout)
  scale_x_continuous(
    breaks = if (show_labels) layout$mid_mb[labelled] else NULL,
    labels = if (show_labels) layout$contig[labelled] else NULL,
    limits = c(0, max(layout$xmax_mb)),
    expand = c(0, 0),
    name = if (show_labels) "Contig" else NULL
  )
}

genome_panel = function(data, y, label, palette, y_scale, layout, show_x) {
  ggplot(data, aes(x = .data$x, y = .data[[y]], colour = .data$shade)) +
    geom_point(size = 0.25, stroke = 0, alpha = 0.8, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = palette) +
    y_scale +
    genome_x_scale(layout, show_x) +
    labs(y = label) +
    theme_pypsass() +
    theme(
      axis.text.x = if (show_x) element_text(angle = 45, hjust = 1) else element_blank(),
      axis.ticks.x = if (show_x) element_line(linewidth = 0.3) else element_blank()
    )
}

snp_scale = function(max_snps) {
  scale_y_continuous(limits = c(0, max(1, max_snps)), expand = expansion(mult = c(0.02, 0.05)))
}

fst_scale = function() scale_y_continuous(limits = c(0, 1), expand = expansion(mult = 0.02))

ratio_scale = function() {
  scale_y_continuous(limits = c(0, MAX_RATIO), expand = expansion(mult = 0.05))
}

# Female-minus-male SNPs or indels: female colour above 0, male colour below, neutral at 0.
SIGN_LABEL = "Female - male SNPs"
INDEL_SIGN_LABEL = "Female - male indels"
# set by main() with --indel-size-weight on, when the counts are sums of indel sizes
indel_unit = ""

sign_palette = function() {
  c(female_dark = FEMALE[["dark"]], female_light = FEMALE[["light"]],
    male_dark = MALE[["dark"]], male_light = MALE[["light"]],
    zero_dark = NEUTRAL[["dark"]], zero_light = NEUTRAL[["light"]])
}

sign_colour = function(value, shade = "dark") {
  paste0(ifelse(is.na(value) | value == 0, "zero", ifelse(value > 0, "female", "male")), "_", shade)
}

diff_scale = function(values) {
  largest = suppressWarnings(max(abs(values), na.rm = TRUE))
  limit = if (is.finite(largest) && largest > 0) largest else 1
  scale_y_continuous(limits = c(-limit, limit), expand = expansion(mult = 0.05))
}

diff_panel = function(data, column, label, layout, show_x) {
  data$sign_shade = sign_colour(data[[column]], data$shade)
  ggplot(data, aes(x = .data$x, y = .data[[column]], colour = .data$sign_shade)) +
    geom_point(size = 0.25, stroke = 0, alpha = 0.8, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = sign_palette()) +
    diff_scale(data[[column]]) +
    genome_x_scale(layout, show_x) +
    labs(y = label) +
    theme_pypsass() +
    theme(
      axis.text.x = if (show_x) element_text(angle = 45, hjust = 1) else element_blank(),
      axis.ticks.x = if (show_x) element_line(linewidth = 0.3) else element_blank()
    ) +
    ratio_guide()
}

diff_contig_panel = function(data, column, label, x_name) {
  data$sign = sign_colour(data[[column]])
  ggplot(data, aes(x = .data$x, y = .data[[column]])) +
    geom_line(colour = NEUTRAL[["light"]], linewidth = 0.3, na.rm = TRUE) +
    geom_point(aes(colour = .data$sign), size = 0.35, stroke = 0, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = sign_palette()) +
    diff_scale(data[[column]]) +
    scale_x_continuous(expand = expansion(mult = 0.01)) +
    labs(x = x_name, y = label) +
    theme_pypsass() +
    ratio_guide()
}

max_snps = function(data) {
  suppressWarnings(max(data$male_snps, data$female_snps, na.rm = TRUE))
}

max_indels = function(data) {
  suppressWarnings(max(data$male_indels, data$female_indels, na.rm = TRUE))
}

ratio_guide = function() geom_hline(yintercept = 0, colour = GUIDE, linewidth = 0.25)

# Depth ratio F/M: 1 means equal depth; female colour above 1, male colour below.
depth_guide = function() geom_hline(yintercept = 1, colour = GUIDE, linewidth = 0.25)

depth_panel = function(data, layout, show_x) {
  data$sign_shade = sign_colour(data$ratio_plot - 1, data$shade)
  ggplot(data, aes(x = .data$x, y = .data$ratio_plot, colour = .data$sign_shade)) +
    geom_point(size = 0.25, stroke = 0, alpha = 0.8, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = sign_palette()) +
    ratio_scale() +
    genome_x_scale(layout, show_x) +
    labs(y = RATIO_LABEL) +
    theme_pypsass() +
    theme(
      axis.text.x = if (show_x) element_text(angle = 45, hjust = 1) else element_blank(),
      axis.ticks.x = if (show_x) element_line(linewidth = 0.3) else element_blank()
    ) +
    depth_guide()
}

depth_contig_panel = function(data, x_name) {
  data$ratio_sign = sign_colour(data$ratio_plot - 1)
  ggplot(data, aes(x = .data$x, y = .data$ratio_plot)) +
    geom_line(colour = NEUTRAL[["light"]], linewidth = 0.3, na.rm = TRUE) +
    geom_point(aes(colour = .data$ratio_sign), size = 0.35, stroke = 0, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = sign_palette()) +
    ratio_scale() +
    scale_x_continuous(expand = expansion(mult = 0.01)) +
    labs(x = x_name, y = RATIO_LABEL) +
    theme_pypsass() +
    depth_guide()
}

stack_panels = function(panels, heights, caption = NULL) {
  wrap_plots(panels, ncol = 1) +
    plot_layout(heights = heights) +
    plot_annotation(tag_levels = "A", caption = caption,
                    theme = theme(plot.caption = element_text(size = 6, colour = GUIDE)))
}

manhattan_figure = function(data, layout) {
  snps = snp_scale(max_snps(data))
  indels = snp_scale(max_indels(data))
  stack_panels(
    list(
      genome_panel(data, "male_snps", "Male SNPs", MALE, snps, layout, FALSE),
      genome_panel(data, "female_snps", "Female SNPs", FEMALE, snps, layout, FALSE),
      diff_panel(data, "diff_snps", SIGN_LABEL, layout, FALSE),
      genome_panel(data, "male_indels", paste0("Male indels", indel_unit), MALE, indels, layout, FALSE),
      genome_panel(data, "female_indels", paste0("Female indels", indel_unit), FEMALE, indels, layout, FALSE),
      diff_panel(data, "diff_indels", paste0(INDEL_SIGN_LABEL, indel_unit), layout, FALSE),
      genome_panel(data, "fst_plot", FST_LABEL, NEUTRAL, fst_scale(), layout, FALSE),
      depth_panel(data, layout, TRUE)
    ),
    c(1, 1, 1, 1, 1, 1, 1, 1.25),
    DISPLAY_NOTE
  )
}

contig_panel = function(data, y, label, colour, y_scale, x_name) {
  ggplot(data, aes(x = .data$x, y = .data[[y]])) +
    geom_line(colour = colour, linewidth = 0.3, na.rm = TRUE) +
    geom_point(colour = colour, size = 0.35, stroke = 0, shape = 16, na.rm = TRUE) +
    y_scale +
    scale_x_continuous(expand = expansion(mult = 0.01)) +
    labs(x = x_name, y = label) +
    theme_pypsass()
}

contig_figure = function(data, contig) {
  span = diff(range(c(data$start, data$end)))
  unit = if (span < 1e6) 1e3 else 1e6
  data$x = data$pos / unit
  x_name = paste0(contig, " position (", if (unit == 1e3) "kb" else "Mb", ")")
  snps = snp_scale(max_snps(data))
  indels = snp_scale(max_indels(data))
  no_x = theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
                axis.ticks.x = element_blank())
  stack_panels(
    list(
      contig_panel(data, "male_snps", "Male SNPs", MALE[["dark"]], snps, x_name) + no_x,
      contig_panel(data, "female_snps", "Female SNPs", FEMALE[["dark"]], snps, x_name) +
        no_x,
      diff_contig_panel(data, "diff_snps", SIGN_LABEL, x_name) + no_x,
      contig_panel(data, "male_indels", paste0("Male indels", indel_unit), MALE[["dark"]], indels, x_name) + no_x,
      contig_panel(data, "female_indels", paste0("Female indels", indel_unit), FEMALE[["dark"]], indels, x_name) +
        no_x,
      diff_contig_panel(data, "diff_indels", paste0(INDEL_SIGN_LABEL, indel_unit), x_name) + no_x,
      contig_panel(data, "fst_plot", FST_LABEL, NEUTRAL[["dark"]], fst_scale(), x_name) + no_x,
      depth_contig_panel(data, x_name)
    ),
    c(1, 1, 1, 1, 1, 1, 1, 1.1),
    DISPLAY_NOTE
  )
}

diversity_panel = function(data, columns, label, layout, show_x) {
  long = rbind(
    data.frame(x = data$x, value = data[[columns[["female"]]]], pool = "Female"),
    data.frame(x = data$x, value = data[[columns[["male"]]]], pool = "Male")
  )
  long$pool = factor(long$pool, levels = c("Female", "Male"))
  bands = layout[layout$shade == "light", c("xmin_mb", "xmax_mb")]
  ggplot(long, aes(x = .data$x, y = .data$value, colour = .data$pool)) +
    geom_rect(data = bands, inherit.aes = FALSE, fill = BAND,
              aes(xmin = .data$xmin_mb, xmax = .data$xmax_mb, ymin = -Inf, ymax = Inf)) +
    geom_point(size = 0.25, stroke = 0, alpha = 0.6, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = c(Female = FEMALE[["dark"]], Male = MALE[["dark"]]), name = NULL,
                        guide = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    genome_x_scale(layout, show_x) +
    labs(y = label) +
    theme_pypsass() +
    theme(
      axis.text.x = if (show_x) element_text(angle = 45, hjust = 1) else element_blank(),
      axis.ticks.x = if (show_x) element_line(linewidth = 0.3) else element_blank()
    )
}

diversity_figure = function(data, layout) {
  diversity_panel(data, c(female = "avg_het_female", male = "avg_het_male"),
                  "Mean heterozygosity", layout, TRUE) +
    theme(legend.position = "bottom")
}

# --- circular plot (sgtr) ---

MAX_CIRCOS_SECTORS = 24
MIN_SECTOR_FRACTION = 0.01

# sgtr's own pooling of unplaced contigs fails on current R ("cannot xtfrm data frames"). Its
# chromosome map avoids that code: small contigs are pooled here, and every sector is mapped.
circos_data = function(windows, layout) {
  by_size = layout$contig[order(-layout$span)]
  large = layout$span >= MIN_SECTOR_FRACTION * sum(layout$span)
  kept = intersect(head(by_size, MAX_CIRCOS_SECTORS), layout$contig[large])
  if (length(kept) == 0) kept = by_size[1]
  pooled = layout[!layout$contig %in% kept, ]
  other = "Other"
  while (other %in% kept) other = paste0(other, "_")
  offsets = setNames(c(0, head(cumsum(pooled$span), -1)), pooled$contig)
  spans = setNames(layout$span, layout$contig)
  in_pool = windows$contig %in% pooled$contig
  position = windows$pos - layout$start[match(windows$contig, layout$contig)]
  position[in_pool] = position[in_pool] + offsets[windows$contig[in_pool]]
  length_of = spans[windows$contig]
  length_of[in_pool] = sum(pooled$span)
  sectors = ifelse(in_pool, other, windows$contig)
  sectors[sectors == "NA"] = "NA_contig" # sgtr would read this name as a missing value
  data.frame(
    Contig = sectors,
    Position = position,
    Length = unname(length_of),
    Fst = windows$fst_plot,
    Snps_females = windows$female_snps,
    Snps_males = windows$male_snps,
    Snps_diff = windows$diff_female_male_snps,
    Indels_females = windows$female_indels,
    Indels_males = windows$male_indels,
    Indels_diff = windows$diff_female_male_indels,
    Depth_ratio = windows$ratio_plot
  )
}

# sgtr colours each point from its value: female above `centre`, male below. The functions are
# saved in circos.rds, so they carry their colours instead of reading this script's globals.
circos_colour_by_sign = function(centre, female, male, neutral) {
  force(centre); force(female); force(male); force(neutral)
  function(value) {
    ifelse(is.na(value) | value == centre, neutral, ifelse(value > centre, female, male))
  }
}

sign_circos_colour = circos_colour_by_sign(0, FEMALE[["dark"]], MALE[["dark"]], NEUTRAL[["dark"]])

# Depth ratio: female colour above 1 (more female depth), male below.
depth_circos_colour = circos_colour_by_sign(1, FEMALE[["dark"]], MALE[["dark"]], NEUTRAL[["dark"]])

circos_tracks = function(data) {
  count_limits = function(female, male) c(0, max(1, suppressWarnings(max(female, male, na.rm = TRUE))))
  diff_limits = function(diff) {
    limit = suppressWarnings(max(abs(diff), na.rm = TRUE))
    if (!is.finite(limit) || limit == 0) limit = 1
    c(-limit, limit)
  }
  snps = count_limits(data$Snps_females, data$Snps_males)
  indels = count_limits(data$Indels_females, data$Indels_males)
  list(
    sgtr::single_metric_track("Fst", label = "Fst", colors = NEUTRAL[["dark"]], ylim = c(0, 1)),
    sgtr::single_metric_track("Snps_females", label = "F\nSNPs", colors = FEMALE[["dark"]],
                              ylim = snps),
    sgtr::single_metric_track("Snps_males", label = "M\nSNPs", colors = MALE[["dark"]], ylim = snps),
    sgtr::single_metric_track("Snps_diff", label = "F-M\nSNPs", colors = sign_circos_colour,
                              ylim = diff_limits(data$Snps_diff)),
    sgtr::single_metric_track("Indels_females", label = paste0("F\nindel", if (nzchar(indel_unit)) " bp" else ""), colors = FEMALE[["dark"]],
                              ylim = indels),
    sgtr::single_metric_track("Indels_males", label = paste0("M\nindel", if (nzchar(indel_unit)) " bp" else ""), colors = MALE[["dark"]],
                              ylim = indels),
    sgtr::single_metric_track("Indels_diff", label = paste0("F-M\nindel", if (nzchar(indel_unit)) " bp" else ""), colors = sign_circos_colour,
                              ylim = diff_limits(data$Indels_diff)),
    sgtr::single_metric_track("Depth_ratio", label = "Depth\nratio", colors = depth_circos_colour,
                              ylim = c(0, MAX_RATIO))
  )
}

# The RDS holds the data, the tracks and a function drawing them, since sgtr draws with base
# graphics and returns no plot object.
circos_figure = function(data) {
  force(data)
  list(
    data = data,
    tracks = circos_tracks(data),
    draw = function(tracks, output_file, size_mm = 240, res = 300, pointsize = 4,
                    point_size = 0.15) {
      table_file = tempfile(fileext = ".tsv")
      map_file = tempfile(fileext = ".tsv")
      on.exit(unlink(c(table_file, map_file)), add = TRUE)
      writeLines("#source:pypsass", table_file)
      suppressWarnings(utils::write.table(data, table_file, sep = "\t", quote = FALSE,
                                          row.names = FALSE, na = "NA", append = TRUE))
      sectors = unique(data$Contig)
      utils::write.table(data.frame(sectors, sectors), map_file, sep = "\t", quote = FALSE,
                         row.names = FALSE, col.names = FALSE)
      grDevices::jpeg(output_file, width = size_mm, height = size_mm, units = "mm", res = res,
                      quality = 95, pointsize = pointsize)
      on.exit(grDevices::dev.off(), add = TRUE, after = FALSE)
      suppressWarnings(sgtr::plot_circos(table_file, tracks, chromosomes_file = map_file,
                                         default_point_size = point_size))
      invisible(output_file)
    }
  )
}

save_circos = function(windows, layout, stem) {
  figure = circos_figure(circos_data(windows, layout))
  figure$draw(figure$tracks, paste0(stem, ".jpeg"))
  saveRDS(figure, paste0(stem, ".rds"))
}

# --- site frequency spectra, from summary.json ---

sfs_figure = function(summary, key, folded) {
  bins = seq_along(summary$pools$female[[key]]) - 1
  spectra = do.call(rbind, lapply(c("female", "male"), function(pool) {
    data.frame(pool = pool, bin = bins, share = summary$pools[[pool]][[key]])
  }))
  allele = if (folded) "Minor" else "ALT"
  caption = if (folded) {
    "Folded: the minor allele, as the VCF has no ancestral allele."
  } else {
    "Unfolded: counts the ALT allele, not a derived allele."
  }
  ggplot(spectra, aes(bin, share, fill = pool)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    scale_fill_manual(values = c(female = FEMALE[["dark"]], male = MALE[["dark"]]), name = NULL) +
    scale_x_continuous(breaks = scales::breaks_pretty(10)) +
    labs(x = paste(allele, "allele count"), y = "Proportion of sites",
         title = paste0(if (folded) "Folded" else "Unfolded", " site frequency spectrum (",
                        summary$sfs_samples, " reads)"),
         caption = caption) +
    theme_pypsass() +
    theme(legend.position = "top", plot.title = element_text(size = 9))
}

# Folded pool-model spectrum, for the pools whose size was given.
pool_sfs_figure = function(summary) {
  spectra = do.call(rbind, lapply(c("female", "male"), function(pool) {
    share = summary$pools[[pool]]$sfs_pool
    if (is.null(share)) return(NULL)
    data.frame(pool = pool, bin = seq_along(share), share = share)
  }))
  ggplot(spectra, aes(bin, share, fill = pool)) +
    geom_col(position = position_dodge(width = 0.8, preserve = "single"), width = 0.75) +
    scale_fill_manual(values = c(female = FEMALE[["dark"]], male = MALE[["dark"]]), name = NULL) +
    scale_x_continuous(breaks = scales::breaks_pretty(10)) +
    labs(x = "Minor allele copies in the pool", y = "Proportion of polymorphic sites",
         title = "Folded site frequency spectrum (pool model)") +
    theme_pypsass() +
    theme(legend.position = "top", plot.title = element_text(size = 9))
}

# --- observed vs expected segregation, from summary.json ---

SYSTEM_COLOURS = c(autosomal = NEUTRAL[["dark"]], XY = MALE[["dark"]], ZW = FEMALE[["dark"]])

# Non-empty bins of a counts[male, female] matrix, bins centred on multiples of step.
heatmap_cells = function(histogram) {
  counts = histogram$counts
  at = which(counts > 0, arr.ind = TRUE)
  data.frame(x = (at[, 2] - 1) * histogram$step, y = (at[, 1] - 1) * histogram$step,
             count = counts[at])
}

segregation_base = function(histogram, what) {
  ggplot() +
    geom_tile(aes(x, y, fill = count), heatmap_cells(histogram), width = histogram$step,
              height = histogram$step) +
    scale_fill_viridis_c(trans = "log10", name = what) +
    scale_colour_manual(values = SYSTEM_COLOURS, name = "Expected",
                        limits = names(SYSTEM_COLOURS)) +
    theme_pypsass() +
    theme(legend.position = "right", plot.title = element_text(size = 9),
          panel.grid.major.y = element_blank())
}

segregation_frequency_figure = function(segregation) {
  lines = segregation$lines
  bands = segregation$bands
  bands$fill = ifelse(bands$pool == "male", MALE[["dark"]], FEMALE[["dark"]])
  # white under the boxes, lines and dots, so that they stand out from the dark cells
  segregation_base(segregation$frequencies, "Sites") +
    geom_rect(aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), bands, fill = NA,
              colour = "white", linewidth = 0.9) +
    geom_rect(aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), bands, fill = NA,
              colour = bands$fill, linewidth = 0.35) +
    geom_segment(aes(x0, y0, xend = x1, yend = y1), lines, colour = "white", linewidth = 1.2) +
    geom_segment(aes(x0, y0, xend = x1, yend = y1, colour = system), lines, linewidth = 0.5,
                 linetype = ifelse(lines$dashed, "42", "solid")) +
    geom_point(aes(x, y), segregation$dots, colour = "white", size = 3) +
    geom_point(aes(x, y, colour = system), segregation$dots, size = 2) +
    geom_label(aes(label_x, label_y, label = label, angle = angle, hjust = hjust), lines,
               size = 2, colour = unname(SYSTEM_COLOURS[lines$system]), fill = "white",
               linewidth = 0, label.padding = unit(0.08, "lines")) +
    coord_equal(xlim = c(-0.02, 1.02), ylim = c(-0.02, 1.02), expand = FALSE) +
    labs(x = "Female pool ALT frequency", y = "Male pool ALT frequency",
         title = "Allele frequencies: observed and expected",
         caption = paste0(format(segregation$frequencies$n_sites, big.mark = ","),
                          " biallelic SNPs. Boxes: male- (blue) and female-specific ",
                          "(orange) SNP bands."))
}

segregation_depth_figure = function(segregation) {
  depth = segregation$depth
  points = segregation$depth_points
  # labels to the right of their point, centred above it near the right edge
  edge = points$x >= 2
  points$hjust = ifelse(edge, 0.5, 0)
  points$label_x = points$x + ifelse(edge, 0, 0.05)
  points$label_y = points$y + ifelse(edge, 0.12, 0.07)
  # the normal windows lie along the diagonal: its label goes below and to the right of them
  normal = points$x == 1 & points$y == 1
  points$label_x[normal] = 1.2
  points$label_y[normal] = 0.88
  segregation_base(depth, "Windows") +
    geom_point(aes(x, y), points, size = 3.8, colour = "white") +
    geom_point(aes(x, y, colour = system), points, size = 2.5, shape = 21, fill = "white",
               stroke = 1) +
    geom_label(aes(label_x, label_y, label = label, hjust = hjust), points, size = 2,
               colour = unname(SYSTEM_COLOURS[points$system]), fill = "white",
               linewidth = 0, label.padding = unit(0.08, "lines")) +
    coord_equal(xlim = c(-0.05, 2.5), ylim = c(-0.05, 2.5), expand = FALSE) +
    labs(x = "Female relative depth", y = "Male relative depth",
         title = "Relative depth: observed and expected",
         caption = paste0(format(depth$n_windows, big.mark = ","), " windows (",
                          depth$n_outside, " beyond the axes). Expectations assume a reference ",
                          "of the homogametic sex."))
}

# --- selection of the per-contig figures ---

top_contigs = function(windows, layout, n) {
  score = tapply(windows$female_snps + windows$male_snps, windows$contig, max, na.rm = TRUE)
  score = as.numeric(score[layout$contig])
  score[is.na(score)] = 0
  head(layout$contig[order(-score, -layout$span)], n)
}

contig_file_names = function(contigs) {
  make.unique(gsub("[^A-Za-z0-9._-]", "_", contigs), sep = "_")
}

# As text first, so that only numeric columns have missing values: "NA" and "T" can be contig names.
read_table = function(path) {
  table = read.delim(path, colClasses = "character", na.strings = character(0))
  numeric_columns = setdiff(names(table), "contig")
  table[numeric_columns] = lapply(table[numeric_columns], function(x) {
    values = type.convert(x, na.strings = "NA", as.is = TRUE)
    if (is.logical(values)) as.numeric(values) else values # a column without any value
  })
  table
}

# Sex-linkage model: XY in the male colour, ZW in the female one.
sex_series_panel = function(data, columns, label, y_scale, layout, show_x) {
  long = rbind(
    data.frame(x = data$x, y = data[[columns[1]]], system = rep("XY", nrow(data))),
    data.frame(x = data$x, y = data[[columns[2]]], system = rep("ZW", nrow(data)))
  )
  long$y = as.numeric(long$y)
  ggplot(long, aes(x = .data$x, y = .data$y, colour = .data$system)) +
    geom_point(size = 0.7, stroke = 0, alpha = 0.8, shape = 16, na.rm = TRUE) +
    scale_colour_manual(values = c(XY = MALE[["dark"]], ZW = FEMALE[["dark"]]), name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    y_scale +
    genome_x_scale(layout, show_x) +
    labs(y = label) +
    theme_pypsass() +
    theme(
      legend.position = "top",
      axis.text.x = if (show_x) element_text(angle = 45, hjust = 1) else element_blank(),
      axis.ticks.x = if (show_x) element_line(linewidth = 0.3) else element_blank()
    )
}

posterior_figure = function(genome, layout) {
  scale = function() scale_y_continuous(limits = c(0, 1), expand = expansion(mult = 0.03))
  sets = list(
    list(c("post_freq_xy", "post_freq_zw"), "P, allele frequencies"),
    list(c("post_depth_xy", "post_depth_zw"), "P, depth"),
    list(c("post_joint_xy", "post_joint_zw"), "P, integrated")
  )
  panels = lapply(seq_along(sets), function(i) {
    sex_series_panel(genome, sets[[i]][[1]], sets[[i]][[2]], scale(), layout, i == length(sets))
  })
  wrap_plots(panels, ncol = 1, guides = "collect") + plot_annotation(tag_levels = "A") &
    theme(legend.position = "top")
}

divergence_figure = function(genome, layout) {
  sex_series_panel(genome, c("dxy", "dzw"), "Divergence between gametologs (per bp)",
                   scale_y_continuous(expand = expansion(mult = 0.05)), layout, TRUE) +
    labs(caption = "Meaningful in windows called sex-linked only.")
}

main = function(args) {
  if (!length(args) %in% c(5, 6)) {
    stop("usage: figures.R windows.tsv contigs.tsv figure_dir top_contigs circular(0|1) [summary.json]")
  }
  contigs = read_table(args[2])
  windows = read_table(args[1])
  figure_dir = args[3]
  n_top = as.integer(args[4])
  circular = args[5] == "1"

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  layout = genome_layout(contigs)
  windows = prepare_windows(windows, contigs)
  genome = add_genome_coordinates(windows, layout)
  if (length(args) == 6) {
    summary = jsonlite::read_json(args[6], simplifyVector = TRUE)
    if (identical(summary$indel_size_weight, "on")) indel_unit <<- " (bp)"
  }
  tracks = c("male_snps", "female_snps", "diff_snps", "male_indels", "female_indels", "diff_indels",
             "fst_plot", "ratio_plot")
  drawn = genome[, c("contig", "x", "shade", tracks, "avg_het_female", "avg_het_male")]

  manhattan = drawn[, c("x", "shade", tracks)]
  save_figure(manhattan_figure(manhattan, layout), file.path(figure_dir, "manhattan"), 300)
  diversity = drawn[, c("x", "avg_het_female", "avg_het_male")]
  save_figure(diversity_figure(diversity, layout), file.path(figure_dir, "diversity"), 70)
  if (circular) save_circos(windows, layout, file.path(figure_dir, "circos"))
  if (!is.null(genome$post_freq_xy)) {
    save_figure(posterior_figure(genome, layout), file.path(figure_dir, "sex_posteriors"), 150)
    if (any(!is.na(c(genome$dxy, genome$dzw)))) {
      save_figure(divergence_figure(genome, layout), file.path(figure_dir, "sex_divergence"), 70)
    }
  }

  if (length(args) == 6) {
    if (!is.null(summary$pools$female$sfs_unfolded)) {
      save_figure(sfs_figure(summary, "sfs", TRUE), file.path(figure_dir, "sfs_folded"), 90)
      save_figure(sfs_figure(summary, "sfs_unfolded", FALSE), file.path(figure_dir, "sfs_unfolded"), 90)
    }
    if (!is.null(summary$pools$female$sfs_pool) || !is.null(summary$pools$male$sfs_pool)) {
      save_figure(pool_sfs_figure(summary), file.path(figure_dir, "sfs_pool"), 90)
    }
  }

  if (length(args) == 6 && !is.null(summary$segregation)) {
    save_figure(segregation_frequency_figure(summary$segregation),
                file.path(figure_dir, "segregation_frequencies"), 150)
    save_figure(segregation_depth_figure(summary$segregation),
                file.path(figure_dir, "segregation_depth"), 150)
  }

  selected = top_contigs(windows, layout, n_top)
  if (length(selected) > 0) {
    contig_dir = file.path(figure_dir, "contigs")
    dir.create(contig_dir, showWarnings = FALSE)
    stems = file.path(contig_dir, contig_file_names(selected))
    for (i in seq_along(selected)) {
      own = windows[windows$contig == selected[i], c("start", "end", "pos", tracks)]
      save_figure(contig_figure(own, selected[i]), stems[i], 265)
    }
  }
}

# not when sourced for its helpers (hypotheses.R)
if (sys.nframe() == 0) main(commandArgs(trailingOnly = TRUE))
