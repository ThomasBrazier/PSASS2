# Six-panel comparison of the segregation hypotheses of two haplotype assemblies.
#
# Usage: Rscript hypotheses.R figures.R windows.tsv contigs.tsv output_stem window_size step
# windows.tsv: assembly (1, 2), contig, start, end (1-based, inclusive), z_snps, w_snps, x_snps.
# contigs.tsv: assembly, contig, start, end (0-based, half-open), in display order.
# The layout, scales and theme are those of figures.R.

HYPOTHESIS_LABELS = c(z = "Z model", w = "W model", x = "X model")

hypothesis_panel = function(data, column, label, layout, y_max, title, show_x) {
  data$y = data[[column]]
  data = data[data$y > 0, ] # windows without such SNPs are not drawn
  panel = genome_panel(data, "y", label, NEUTRAL, snp_scale(y_max), layout, show_x)
  if (!is.null(title)) panel = panel + ggtitle(title)
  panel
}

hypotheses_figure = function(windows, contigs, caption) {
  y_max = max(0, windows$z_snps, windows$w_snps, windows$x_snps)
  panels = list()
  # filled by column: A-C are Hap1, D-F are Hap2, one row per model
  for (assembly in 1:2) {
    layout = genome_layout(contigs[contigs$assembly == assembly, ])
    own = windows[windows$assembly == assembly, ]
    own$pos = (own$start + own$end) / 2
    own = add_genome_coordinates(own, layout)
    for (name in names(HYPOTHESIS_LABELS)) {
      panels[[length(panels) + 1]] = hypothesis_panel(
        own, paste0(name, "_snps"), paste0(HYPOTHESIS_LABELS[[name]], ": SNPs per window"),
        layout, y_max, if (name == "z") paste0("Hap", assembly) else NULL, name == "x"
      )
    }
  }
  wrap_plots(panels, ncol = 2, byrow = FALSE) +
    plot_annotation(tag_levels = "A", caption = caption,
                    theme = theme(plot.caption = element_text(size = 6, colour = GUIDE)))
}

main_hypotheses = function(args) {
  windows = read_table(args[2])
  contigs = read_table(args[3])
  stem = args[4]
  caption = paste0("Sex-linked SNPs per ", as.numeric(args[5]) / 1e3, "-kb window (",
                   as.numeric(args[6]) / 1e3, "-kb step); windows without any are not drawn.")
  save_figure(hypotheses_figure(windows, contigs, caption), stem, 200)
}

args = commandArgs(trailingOnly = TRUE)
source(args[1]) # figures.R only runs its own main when it is the script
main_hypotheses(args)
