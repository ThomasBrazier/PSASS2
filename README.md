# pyPSASS

A Python port of [PSASS](https://github.com/SexGenomicsToolkit/PSASS) (pooled sequencing analysis for sex signal).

pyPSASS compares a female pool and a male pool and looks for sex-linked regions. **A single command,
`pypsass`, runs the whole analysis** (there are no subcommands):

- allele counts and frequencies come from the **VCF** (`AD` field, one sample per pool);
- read depth comes from the two **BAM** files, and is used only for depth ratios and the figures. A
  read counts on its aligned bases (CIGAR `M`, `=` and `X`; not on deletions or skipped bases).

## Install

pyPSASS needs Python >= 3.11. The figures and dashboard also need R, which pip cannot install, so the
recommended route is a conda environment with everything in it (latest version from GitHub):

```bash
micromamba env create -f https://raw.githubusercontent.com/ThomasBrazier/PSASS2/main/environment.yml
micromamba activate pypsass
pypsass --help
```

Analysis only, without R (run with `--no-plot`):

```bash
pipx install git+https://github.com/ThomasBrazier/PSASS2.git
```

Update to the latest version:

```bash
pip install --upgrade --force-reinstall --no-deps git+https://github.com/ThomasBrazier/PSASS2.git
```

Without R and its packages (ggplot2, patchwork, sgtr, circlize, plotly, jsonlite), `pypsass` stops at
startup unless run with `--no-plot`.

Development: `uv sync && uv run pytest`.

## Usage

```bash
pypsass \
    --vcf pools.vcf.gz --female-sample FEMALES --male-sample MALES \
    --female-bam females.bam --male-bam males.bam \
    -o results/
```

Contig names may contain `:` (e.g. `h1tg000017l:20-644237`): `--region` first looks for a contig
with exactly the given name, and `{name}:start-end` (as in htslib) restricts such a contig to a
range. BAM and VCF must also use the same contigs: the contigs declared in the
VCF header (`##contig`) must match the BAM header names, and lengths when the VCF gives them. A VCF
without `##contig` lines is checked on its sites instead.

Inputs: a VCF with an `AD` field containing both pool samples (found by name, `--female-sample` and
`--male-sample`, whatever the order of the VCF's sample columns), and one coordinate-sorted, indexed BAM
per pool (same reference as the VCF). All statistics use SNPs only, except the [pool-specific indels](#pool-specific-indels): a record with any other allele (indel, MNP, `*`, symbolic) is not a SNP, even if it also has SNP alleles. By default multiallelic sites are analysed allele by
allele (REF and every comma-separated ALT keep their own `AD` count); with `--biallelic-snps` only sites
whose ALT field holds exactly one allele are kept (judged on the VCF, not on which alleles have reads).

| Option | Default | Meaning |
|---|---|---|
| `-o`, `--output-dir` | `pypsass_out` | output directory |
| `--region` | whole genome | restrict to `chr` or `chr:start-end` (1-based); `{chr}:start-end` if the name holds `:` |
| `--mask` | none | BED file (0-based, half-open) of regions excluded from the whole analysis |
| `--biallelic-snps` | off | keep only SNPs with exactly one ALT allele; multiallelic sites are dropped |
| `--min-depth` | 10 | minimum depth in **both** pools for a site to be used (at least 2) |
| `--indel-size-weight` | `off` | `on`: a [pool-specific indel](#pool-specific-indels) counts as many sites as its size in bp |
| `--window-size` | 100000 | window size (bp) |
| `--output-resolution` | 10000 | distance between window starts (bp); must not exceed `--window-size` |
| `--freq-het`, `--range-het` | 0.5, 0.15 | frequency (± range) of an allele in the pool that carries it heterozygously; `--range-het MIN,MAX` gives the frequency interval itself and `--freq-het` is then unused |
| `--freq-hom`, `--range-hom` | 1, 0.05 | frequency (± range) of that allele in the other pool; `--range-hom MIN,MAX` works the same way |
| `--min-fst` | 0.1 | minimum per-site Fst written to `fst_sites.tsv` |
| `--min-map-quality` | 20 | minimum mapping quality of the reads counted in depth; MAPQ, multimapping and callable-base columns use all reads |
| `--figure-contigs` | 20 | number of contigs with their own figure (0 for none) |
| `--sfs-samples` | 30 | reads each site is projected to for the site frequency spectra (sites with fewer reads in a pool are skipped) |
| `--pool-size-female`, `--pool-size-male` | none | diploid individuals in the pool; gives its [pool-model SFS](#pool-model-sfs), and is used by the [sex-linkage model](#sex-linkage-model) |
| `--min-alternate-count`, `--min-alternate-fraction` | 2, 0.05 | FreeBayes thresholds used to call the VCF (FreeBayes defaults); used by the pool-model SFS only, they do not filter sites elsewhere |
| `--sequencing-error` | 0.001 | probability that a read shows the other allele, for the pool-model SFS and the sex-linkage model |
| `--sex-model` | `auto` | [sex-linkage model](#sex-linkage-model): `auto` fits no sex chromosome, XY, ZW and both and selects by BIC; `xy`, `zw`, `both`; `off` |
| `--sex-likelihood` | `auto` | `exact` sums over the chromosomes of each pool, `betabinomial` approximates it; `auto` is exact up to 200 individuals per pool |
| `--overdispersion` | `estimate` | over-dispersion of the read counts beyond pool sampling |
| `--estimate-error` | | fit the sequencing error, starting from `--sequencing-error` (experimental: biased upwards in simulations, 0.023 for a true 0.001) |
| `--min-minor-reads` | 2 | reads of the minor allele over both pools for a site to enter the model |
| `--min-model-sites` | 5 | sites a window needs for a frequency posterior |
| `--posterior-threshold` | 0.5 | posterior above which a window is called in `sex_call` |
| `--bootstrap` | 0 | parametric bootstrap replicates under the no-sex-chromosome model |
| `--sex-min-block` | 2 × `--window-size` | bp a run of consecutive windows must span to count for the [sex system](#sex-system) |
| `--no-plot` | | skip the figures and dashboard (no R needed) |
| `-t`, `--threads` | 1 | processes analysing chunks of the contigs in parallel (see below) |
| `--no-progress` | | do not show the progress of the analysis |

Contigs are analysed in chunks of about 5 Mb. With `--threads N`, N processes analyse chunks at the
same time. Each one also uses a thread to decompress the BAM files and needs a few hundred MB of
memory. The outputs are the same for any `--threads`. The VCF is read once, before the chunks, so
its size sets most of the memory of the main process. On a terminal, a progress bar shows the
contigs done and the share of the genome length analysed. Without a terminal (e.g. in a cluster job
log), a line is logged every 5% instead.

## Outputs (in the output directory)

- `windows.tsv`: one row per sliding window: `contig start end pos n_sites_used n_sites_dropped n_callable_sites fst pc1_female pc1_male pc1_var avg_het_female
  avg_het_male female_snps male_snps prop_female_snps prop_male_snps ratio_male_female_snps diff_female_male_snps n_indels_used female_indels male_indels prop_female_indels prop_male_indels ratio_male_female_indels diff_female_male_indels depth_female depth_male avg_mapq_female avg_mapq_male prop_multiallelic_sites n_indels prop_indels prop_multimap_female prop_multimap_male rel_depth_female rel_depth_male depth_ratio depth_ratio_log2 sex_linkage_score`, plus `n_callable_both` (bases callable in both pools) and,
  unless `--sex-model off`, the columns of the [sex-linkage model](#sex-linkage-model). `pos` is the window
  centre. `n_sites_used`, `n_sites_dropped` and `n_callable_sites` count the window's sites (see
  [Site counts](#site-counts)).
  `pc1_female`, `pc1_male` and `pc1_var` are the loadings of each pool on the first axis of a PCA of the
  window's SNPs, and the share of variance on that axis (see [Window PCA](#window-pca-pc1_female-pc1_male-and-pc1_var);
  `NA` below 2 used sites or without variance). `avg_het_female` / `avg_het_male` are each pool's summed unbiased heterozygosity
  `(1 - Σp²)·n/(n-1)` over the window's used sites (the same sites for both pools), per
  callable base (`NA` without callable bases). Relative depth is the window depth divided by the pool's median window depth;
  `depth_ratio` is `rel_depth_female / rel_depth_male` on its natural scale (1: equal depth) and
  `depth_ratio_log2` its log2 (both `NA` when undefined). The figures and the dashboard show
  `depth_ratio` (0 to 3, coloured by the pool with the higher depth).
  `sex_linkage_score` combines the sex signals into one signed score (see
  [Sex-linkage score](#sex-linkage-score)).
- `summary.json`: the data of the dashboard's **Summary** sheet: per pool the uniquely mapped, multi-mapped and
  unmapped reads, mapped and duplicate percentages and mean depth; the genome-wide Fst (`1 - Σhw/Σhb` over all
  used sites, not an average of windows); the site counts before and after filtering (VCF records, indels and
  other records, multiallelic SNPs, SNP sites kept, below `--min-depth`, used); and each pool's folded and
  unfolded site frequency spectra. The SFS covers the biallelic SNPs: the reads of each site are projected to
  `--sfs-samples` reads (default 30) by hypergeometric sampling, and sites with fewer reads in a pool are
  skipped (counted in `sfs_skipped`). `sfs` is folded (minor allele) because the VCF has no ancestral allele; `sfs_unfolded` counts the
  ALT allele (bins 0..`--sfs-samples`), so it is not a derived-allele spectrum.
- `sfs.tsv`: the [pool-model SFS](#pool-model-sfs), only with a pool size: `pool spectrum copies
  chromosomes frequency proportion n_sites`. `spectrum` is `folded` (`copies` of the minor allele) or
  `unfolded` (of the ALT allele), `frequency` is `copies / chromosomes`, and `n_sites` is the number
  of sites used for the pool.
- the [sex system](#sex-system), unless `--sex-model off`: in `summary.json` (`sex_system`), `qc_report.txt`
  and the dashboard's **Summary** sheet.
- `sex_model_sites.tsv`: one row per site of the [sex-linkage model](#sex-linkage-model), unless
  `--sex-model off`.
- `pool_specific_snps.tsv`: `contig pos n_alleles pool ref allele mapq_female mapq_male`.
- `pool_specific_indels.tsv`: `contig pos n_alleles pool ref allele size mapq_female mapq_male` of the
  [pool-specific indels](#pool-specific-indels); the MAPQ is that of the record's position.
- `fst_sites.tsv`: `contig pos n_alleles fst mapq_female mapq_male` for sites with Fst ≥ `--min-fst`.

`n_alleles` is the number of alleles of the site in the VCF (REF + ALTs; 2 for a biallelic SNP).
- `figure/`: the figures (see [Figures](#figures)).
- `dashboard.html`: the interactive dashboard (see [Dashboard](#dashboard)).
- `dashboard_files.json`: the absolute paths of the BAM and VCF files of the run and of their indexes, for
  `pypsass-view` (see [Reads (IGV)](#dashboard)). An unindexed VCF is left out, with a warning.
- `qc_report.txt`: tab-separated read counts per pool (`uniquely_mapped multi_mapped unmapped total
  duplicates duplicates_pct`)
  and mean depth per contig (`contig bases masked_bases female_mean_depth male_mean_depth`).

In the QC report, reads are counted over the whole BAM, even with `--region`, each read once from
its primary record (the mates of a pair are two reads; duplicates and QC-fail reads are included). A
mapped read is multi-mapped if its `NH` tag is above 1 or, without that tag, if its mapping quality
is 0. `duplicates` are the mapped reads flagged as duplicates (flag 0x400, e.g. by `samtools markdup`),
also counted as uniquely or multi-mapped, and `duplicates_pct` is their percentage of the mapped reads.
Duplicates are excluded from depth and MAPQ; their number per pool is also logged. pyPSASS does not
detect duplicates itself: it warns when a BAM has no flagged duplicate, as duplicates were then
probably not marked. Read counts ignore `--mask`. Mean depth is over the analysed, unmasked bases of each contig
(the region, if given) with the same filters as the depth columns of `windows.tsv`, including
`--min-map-quality` (`NA` for a fully masked contig).

## Figures

Each figure is a JPEG (180 mm wide, 240 mm for `circos`, 300 dpi) with an RDS file of the same name,
to change it later.

| File in `figure/` | Content |
|---|---|
| `manhattan` | male SNPs, female SNPs, their difference (female - male, coloured by sign), the same three for the pool-specific indels, Fst and depth ratio along the genome |
| `diversity` | mean heterozygosity of each pool along the genome |
| `circos` | the same tracks as `manhattan` (each difference as one track coloured by sign) in a circular plot made with [sgtr](https://github.com/SexGenomicsToolkit/sgtr) (not with `--region`) |
| `sfs_folded`, `sfs_unfolded` | the folded (minor allele) and unfolded (ALT allele) site frequency spectra of the two pools, from `summary.json`; each is its own figure |
| `segregation_frequencies` | heatmap of the female vs male ALT frequency of the biallelic SNPs, with the [expected position of each segregation case](#observed-and-expected-segregation) |
| `segregation_depth` | heatmap of the female vs male relative depth of the windows, with the expected depth classes |
| `sfs_pool` | the folded [pool-model SFS](#pool-model-sfs), only with a pool size |
| `sex_posteriors` | XY and ZW posteriors of the frequency, depth and integrated [sex-linkage models](#sex-linkage-model) along the genome |
| `sex_divergence` | divergence between the gametologs (`dxy`, `dzw`) along the genome |
| `contigs/<contig>` | the `manhattan` panels along one contig, for the `--figure-contigs` contigs with the highest window count of pool-specific SNPs (`female_snps + male_snps`) |

For display, Fst is clipped to 0-1 and the log2 depth ratio to ±3. Windows without a value, such as
masked ones, are gaps. Contigs follow the BAM header order. In the genome-wide figures, labels are
skipped where they would overlap. In `circos`, contigs below 1% of the genome, or beyond the 24
largest, are pooled into one `Other` sector, and a contig named `NA` is labelled `NA_contig`. Characters of contig names unsafe in file names become
`_`. A later run in the same directory overwrites figures but does not remove other files of
`figure/contigs/`.

`manhattan`, `diversity` and the contig figures are ggplot2/patchwork objects:

```r
library(ggplot2); library(patchwork)
p = readRDS("figure/manhattan.rds")
p = p & theme(text = element_text(size = 10))  # `&` changes all panels, p[[3]] selects one
ggsave("manhattan.jpeg", p, width = 180, height = 300, units = "mm", dpi = 300)
```

sgtr draws with base graphics and returns no plot object, so `circos.rds` holds the `data`, the
`tracks`, and a `draw` function:

```r
fig = readRDS("figure/circos.rds")
fig$tracks[[1]]$metrics[[1]]$colors = "darkgreen"
fig$draw(fig$tracks, "circos.jpeg", size_mm = 240, res = 300)  # needs sgtr; writes a JPEG
```

## Dashboard

`dashboard.html` opens with a double-click and needs no R, server or internet, so it can also be sent as a
file. It is generated from R and holds its data, plotly.js and igv.js. It is not a Shiny app, since Shiny
needs a running R server.

- **Contigs:** search, tick one, several or all, or use `only` to show one. All and None apply to the
  contigs that the search shows.
- **Region:** drag on any panel to zoom, and double-click or use Reset to undo. With one selected contig,
  Start and End set an exact region (1-based, both included).
- **Many contigs:** above 200 selected contigs, they are no longer shaded alternately, to keep the page
  responsive.
- **Metrics:** tick the columns of `windows.tsv`, `pool_specific_snps.tsv`, `pool_specific_indels.tsv`
  and `fst_sites.tsv` to show,
  with one panel each. The columns of `windows.tsv` are grouped by approach: **Core signals** (Fst,
  pool-specific SNPs and indels, depth ratio, sex-linkage score), **Model decision** (the three posterior
  tracks), **Data** (PCA, site and callable-base counts, depth, mapping quality and other values behind
  the core signals) and **Model details** (intermediate values of the sex-linkage models). Each group can
  be folded, and the panels follow the order of the list. Missing values are gaps. Hover a metric for a short description of how it is
  calculated.
- **Sex-linkage tracks:** `posterior_frequency`, `posterior_depth` and `posterior_integrated` are shown by
  default, each with the XY (blue) and ZW (orange) posteriors of the [sex-linkage model](#sex-linkage-model)
  and a dotted line at `--posterior-threshold`. The **Summary** sheet has a table of the fitted models.
- **Saved intervals:** *Snapshot* saves the displayed region to a list (with several contigs selected, one segment per contig it covers) (click an
  entry to return to it, ✕ to remove it); *Export BED* downloads the list as a 0-based BED file and *Import BED* adds the intervals of such a file
  to the list (duplicates and contigs absent from the run are skipped). The list
  survives a reload: with `pypsass-view` it is kept in the run's `pypsass_intervals.bed`; when the
  dashboard is opened from disk it is kept in the browser (per browser and per run, lost if the site data
  is cleared), so use *Export BED* for a file.
- **Alignment bar:** tick *Show a vertical bar* to get a black line over the plots and the reads. Drag it
  to compare positions across tracks (with one contig, it shows the position under it); double-click it
  to centre it.
- **Reads (IGV):** under the plots, an embedded [igv.js](https://github.com/igvteam/igv.js) viewer shows
  the reads of the two pools' BAM files, and the VCF. The dashboard holds no reads, and the BAMs stay where
  they are. There are two ways to load them:
  - **Served by `pypsass-view`:** the files given to `pypsass` (`--female-bam`, `--male-bam` and `--vcf`,
    with their indexes) are linked to the dashboard, and the reads load by themselves when the page opens (**Reload the reads of
    this run** reloads them). `pypsass --view` serves the dashboard right after the analysis. Use this
    when the browser runs on another computer than the files (a server, a dev container), since a file
    picker only shows the files of the browser's computer:

    ```bash
    pypsass-view pypsass_out          # then open http://127.0.0.1:8765/
    ```

    The command serves `dashboard.html` and the files listed in `dashboard_files.json`, and nothing else, to
    this computer only (`--host 0.0.0.0` serves them to the whole network; `--port` changes the port;
    `--open` opens a browser). It needs the files where they were for the run. Over SSH or in a dev
    container, forward the port (VS Code does it by itself).
  - **Opened from disk:** a page opened from disk cannot read files by their path, so **Open BAM and VCF
    files** loads the BAM files with their indexes (`.bai` or `.csi`), and optionally the bgzipped VCF with
    its index (`.tbi` or `.csi`). They are read on your computer only: nothing is uploaded and the page makes
    no network request. Files are matched to the female and male pools and the VCF by the names of this
    run, and can be reassigned with the menus.

  IGV shows a coverage track and the reads of each pool, filtered as
  for depth (no duplicate, secondary, supplementary or QC-fail reads, nor reads below
  `--min-map-quality`), and the VCF records.
  - **Linked to the plots:** with one contig selected, IGV shows the plots' region (the middle 50 kb of a
    wider one), and dragging or zooming in IGV moves the plots.
  - **Colours:** pyPSASS uses no reference FASTA, so IGV has no reference sequence. Read bases and coverage
    bars are coloured only at the SNPs of the opened VCF, where a read carries another allele than the VCF
    REF. Other differences, such as sequencing errors and variants outside the VCF, are not coloured. Without
    the VCF, nothing is coloured.
  - igv.js 3.8.10 is included under the MIT license (`src/pypsass/R/igv.LICENSE`).

To keep the page loadable, it holds at most 1,000,000 windows (evenly spaced) and 200,000 rows of each site
table (`fst_sites.tsv`: the highest Fst; `pool_specific_snps.tsv` and `pool_specific_indels.tsv`: evenly
spaced). The page and the run's
log say when rows are left out. Evenly spaced windows can miss a narrow peak, so in that case check the TSV
files or use a coarser `--output-resolution`. Values are rounded to 6 significant digits, so use the TSV
files for exact values.

The tests of the page's controls need a browser, and skip without one:

```bash
uv run playwright install chromium-headless-shell
uv run pytest tests/test_dashboard_browser.py
```

The headless browser needs system libraries such as glib, nss and libgbm. Without root access, install them
in a separate environment and point the browser to it, e.g. `micromamba create -n browser-libs -c
conda-forge glib atk-1.0 at-spi2-atk at-spi2-core dbus xorg-libxcomposite xorg-libxdamage xorg-libxfixes
xorg-libxrandr libgbm libxkbcommon alsa-lib nss nspr`, then
`LD_LIBRARY_PATH=$HOME/micromamba/envs/browser-libs/lib uv run pytest`.

## Method

### Site counts

The VCF only holds variant sites, so each window gets three counts. gVCF input is not supported:
only SNP records are read, and invariant bases come from the BAM depth.

- **`n_sites_used`**: the window's VCF SNP sites that enter the statistics. A site is used when it
  lies outside the `--mask` regions, has `AD` depth ≥ `--min-depth` in **both** pools, and the pools
  are not fixed for the same allele.
- **`n_sites_dropped`**: the window's VCF SNP sites (after `--mask` and `--biallelic-snps`, which
  remove sites earlier) that are not used: below `--min-depth` in at least one pool, or fixed for the
  same allele in both. So `n_sites_used + n_sites_dropped` is the number of SNP sites read in the
  window. Records dropped as non-SNPs are not counted (they are logged at the start).
- **`n_callable_sites`**: the window's unmasked bases with BAM read depth ≥ `--min-depth` in at least
  one pool, counting reads of any mapping quality (as the VCF's `AD` does), unlike the depth columns. Bases without a VCF site count as invariant.

`n_callable_sites` is the denominator of per-site averages: `avg_het_*`, `prop_multiallelic_sites` and `prop_indels`
divide by it, with a numerator summed over the sites (or VCF records) on callable bases. A count of used sites would
be a wrong denominator, as it ignores the invariant bases: two windows with the same heterozygous
sites would look the same whatever their coverage. `n_sites_dropped` flags windows where many sites
were lost, whose statistics rest on fewer sites.

- Per-site statistics only use sites with depth ≥ `--min-depth` in both pools.
- Allele frequencies are `AD` count / total depth of the pool, for every allele of the site.
- Per-site Fst is `1 - Hw/Hb`, with `Hw` the mean of the pools' unbiased heterozygosities
  `(1 - Σp²)·n/(n-1)` and `Hb = 1 - Σ p1·p2` (sums over alleles; equal to `2pq·n/(n-1)` and
  `p1·q2 + p2·q1` at biallelic sites). Window Fst is the ratio of sums
  `1 - ΣHw/ΣHb`, in the spirit of Karlsson et al. (2007). This is an approximation: values can differ
  slightly from the C implementation of PSASS.
- `--mask` removes masked bases from all statistics. Masked VCF sites are dropped from every output
  table and window statistic. Masked bases are left out of window and contig mean depth. Windows keep their genomic coordinates, so a partly masked window summarises fewer
  bases; a fully masked one has `n_sites_used` and `n_callable_sites` 0 and `NA` statistics. Masking is per base: a read
  crossing a mask boundary still counts on its unmasked bases. A site's depth and frequencies come from its
  `AD` counts, whichever reads gave them. QC read counts are not masked.
- MAPQ comes from the BAM files, since a VCF has no MAPQ per pool. It uses all the reads of the depth
  columns **and** those below `--min-map-quality`, so that it shows what the depth leaves out. A SNP's `mapq_*` is the mean over the pool's reads aligned to that base, whichever
  allele they carry. A window's `avg_mapq_*` is the mean over all read bases on its unmasked bases, so
  it is weighted by coverage. Both are `NA` without reads.
- `prop_multiallelic_sites` is the number of SNP records of the VCF with more than 2 alleles (REF + ALT),
  on callable bases, divided by `n_callable_sites`; `NA` without callable bases. `n_indels` is the number
  of indel records on callable bases (a record that is not a SNP and has an allele of A/C/G/T/N letters
  of another length than REF; MNPs, `*` and symbolic alleles are not) and `prop_indels` is `n_indels / n_callable_sites`. Both are measured on the VCF records
  before any filter (depth, `--min-depth`, `--biallelic-snps`); only `--mask` removes records.
  `prop_multimap_female` / `prop_multimap_male` are the share of the pool's read bases, on the window's
  unmasked bases, from multimapping reads (`NH` above 1, or MAPQ 0 when there is no `NH` tag). Like MAPQ,
  they ignore `--min-map-quality`; `NA` without reads.
- An allele is **specific to a pool** when it is at `--freq-het` ± `--range-het` in that pool and at
  `--freq-hom` ± `--range-hom` in the other one (REF and each ALT allele are tested; `allele` in `pool_specific_snps.tsv` is the specific allele itself,
  so a multiallelic site can give a row per allele). Window columns
  `female_snps` / `male_snps` count such sites. `prop_female_snps` / `prop_male_snps` divide those counts by
  `n_sites_used` (the window's SNPs), and `ratio_male_female_snps` is `male_snps / female_snps`
  (each `NA` when its denominator is 0). `diff_female_male_snps` is `female_snps - male_snps`: 0 means no
  difference, a negative value a male bias and a positive value a female bias.

### Pool-specific indels

Female- and male-specific indels are called with the same rule, options and `--min-depth` as the SNPs,
on the VCF's indel records (those `n_indels` counts, which include complex records, such as freebayes
writes, whose length changes). Every allele of a record is tested, REF and any ALT of the same length as
REF included, so the specific allele is not always a length variant: compare `allele` with `ref` in
`pool_specific_indels.tsv`. A record counts at most once per pool. Records with more than 8 ALT alleles
are dropped (and logged). `--mask` and `--region` apply, by the record's position; `--biallelic-snps`
does not.

The window columns mirror the SNP ones: `female_indels`, `male_indels`, `diff_female_male_indels`,
`ratio_male_female_indels`, and `prop_female_indels` / `prop_male_indels` over `n_indels_used`, the
indel records of the window with enough depth in both pools and a difference between them. Indels
enter `sex_linkage_score` but no other statistic (not Fst, heterozygosity, the PCA, the SFS or the
sex-linkage model).

By default each indel counts as one site. With `--indel-size-weight on`, it counts its size in bp, so
a 10 bp indel counts as 10 sites:

- **Size.** The length difference between the specific allele and its partner, the most-read other
  allele of the pool where the specific allele is heterozygous, and at least 1. REF is often the
  specific allele (the one the X or Z carries): with a 10 bp deletion on the Y, REF is male-specific and
  counts 10. A partner that is not a sequence (`*`, symbolic) gives 1. `size` in
  `pool_specific_indels.tsv` gives it for each row, with or without the option.
- **Once per record.** A record with several specific alleles in a pool counts the largest size.
- **Weighted:** `female_indels`, `male_indels`, `diff_female_male_indels`,
  `ratio_male_female_indels` and, through the indel density, `sex_linkage_score`. The score leaves a
  signal without spread out: where most windows have no specific indel, weighting does not change it.
- **Not weighted:** `n_indels_used`, `prop_female_indels` and `prop_male_indels` (record counts, so a
  proportion stays at most 1), `n_indels` and `prop_indels`, the SNP columns, the sex-linkage model and
  the sex system.
- **Caution.** A few long indels can dominate a window, and `AD` is least reliable for long indels:
  compare runs with the option off and on. There is no size cap.

Read these counts with more caution than the SNP ones: `AD` of an indel is less reliable, as reads
that end near it often align without the gap and so count for REF.

### Pool-model SFS

`sfs` and `sfs_unfolded` describe reads, not chromosomes, and lack rare alleles that were not
sampled or not called. With `--pool-size-female` / `--pool-size-male`, `summary.json` also gives
`sfs_pool` (minor allele on 1..N copies) and `sfs_pool_unfolded` (ALT allele on 1..2N-1 copies) for
a pool of N diploid individuals: the shares of the pool's polymorphic sites, estimated by maximum
likelihood.

- **Sampling.** An allele on `j` of the `2N` chromosomes appears in each read with probability
  `(j/2N)(1 - e) + (1 - j/2N)e`, with `e` the `--sequencing-error`.
- **Detection.** Only biallelic SNPs with depth `d >= --min-depth` and at least
  `max(--min-alternate-count, ceil(--min-alternate-fraction * d))` reads of **each** allele in that
  pool are used. The likelihood is conditioned on this, which corrects for the missed sites.
  Give the thresholds of your VCF (see its `##commandline`), or stricter ones.
- **Limits.** The correction relies on the model: all individuals contribute equally, and
  monomorphic sites called variant because of errors are not modelled. When `2N` exceeds the read
  depth, neighbouring classes cannot be told apart, and the 1 and 2 copy classes in particular are
  unreliable: sum classes into wider bins before interpreting them. The EM stops after at most
  10,000 iterations.
- **Check the threshold.** Errors seen in 2 reads that pass the threshold are counted as rare
  alleles, then inflated by the correction for missed sites. Run with `--min-alternate-count` 2, 3
  and 4 (no new variant calling is needed): trust the rare classes only
  where the results agree.

The pool sampling model follows Futschik & Schlötterer (2010, *Genetics* 186: 207). It is not their
estimator of diversity, nor the error-robust tests of Achaz (2008, *Genetics* 179: 1409).

### Observed and expected segregation

Two descriptive plots, also on the dashboard's **Summary** sheet, set the data against the
expectations of Figure 1 of the modelling proposal (`modelling_sex_linked_sites.md`). No model is
fitted. Their data are in `summary.json` (`segregation`).

- **Frequencies.** Biallelic SNPs with depth of at least `--min-depth` in both pools, by female
  (x) and male (y) ALT frequency, in bins 0.02 wide. Lines: autosomal `(f, f)`, the XY subtypes
  (blue) and ZW subtypes (orange) as `f` goes from 0 to 1; dots: fixed X–Y or Z–W differences;
  boxes: where the `--freq-het` / `--freq-hom` bands call a pool-specific SNP.
- **Relative depth.** Windows of `windows.tsv` by `rel_depth_female` (x) and `rel_depth_male` (y),
  from 0 to 2.5 in bins 0.05 wide; windows beyond are counted but not drawn. Points: the expected
  depth classes with a reference of the homogametic sex.

Colour shows the count on a log scale.

### Sex-linkage score

`sex_linkage_score` summarises independent signals of a sex-determining region in one number per
window, as no single one is reliable alone (young regions can have little Fst, and coverage can
disagree with differentiation). Four signals are each standardised over all windows of the run with a
robust z-score, `(x - median) / (1.4826·MAD)`, so the sex-linked windows, a minority, hardly move the
reference:

- `fst`;
- `|depth_ratio_log2|`, the depth difference between the pools;
- the density of pool-specific SNPs, `(female_snps + male_snps) / n_callable_sites`;
- the density of pool-specific indels, `(female_indels + male_indels) / n_callable_sites`.

Negative z-scores count as 0, and the score is the mean of the signals defined in the window (`NA` when
none is). It is a rank for finding candidate windows, not a p-value. The z-scores need many windows
that are mostly autosomal, and a signal without spread (MAD 0) is left out.

The **sign** gives the system: positive when the male pool carries the pool-specific SNPs (XY-like),
negative when the female pool does (ZW-like). With equal counts, the depth decides. Where one pool nearly
has no reads (relative depth below 0.1, and above 0.2 in the other pool), the sign is that of the pool with
the sequence: positive for male-limited, negative for female-limited. Otherwise the pool with the lower
depth is taken as hemizygous, unless the depths differ more than 4-fold (the sign is then that of the
deeper pool): a lower male depth (`depth_ratio_log2` > 0) gives a positive score and a
lower female depth a negative one. The score is positive when neither says anything.

### Sex-linkage model

pyPSASS fits a probabilistic model of sex-linkage to the two pools, adapted from SDpop (Käfer et al.
2021). The full method is in [`modelling_sex_linked_sites.md`](modelling_sex_linked_sites.md), and an
illustrated explanation with the simulation results in [`docs/sex_model.html`](docs/sex_model.html)
(open it in a browser). For a step-by-step explanation of the goal, method and drawbacks of each
step, see [`docs/sex_model_explained.md`](docs/sex_model_explained.md). Three posteriors are given for XY and for ZW linkage, as dashboard tracks
(`posterior_frequency`, `posterior_depth`, `posterior_integrated`):

| Columns of `windows.tsv` | Model |
|---|---|
| `post_freq_a`, `post_freq_xy`, `post_freq_zw`, `log10_bf_xy`, `log10_bf_zw`, `n_sites_model` | allele frequencies: geometric mean of the site likelihoods, without a prior |
| `post_depth_<class>`, `post_depth_xy`, `post_depth_zw`, `depth_class` | relative depth: mixture over hemizygous, sex-limited and duplicated classes |
| `post_joint_xy`, `post_joint_zw`, `sex_call` | both, on joint window classes |
| `d_x`, `d_y`, `dxy`, `d_z`, `d_w`, `dzw` | diversity and divergence of the gametologs, for windows called sex-linked |

`sex_model_sites.tsv` has the site posteriors with (`prior_post_*`) and without (`post_*`) the genome-wide
prior. `summary.json` (`sex_model`) has the fitted parameters, BIC of each model and the selected one.

Read the posteriors with these points in mind:

- A window without any signal sits **near 1/3** in `post_freq_*` (three types, no prior), not near 0.
- The default threshold 0.5 was set on simulated data without sex-linkage (see `docs/sex_model.html`).
- The depth posterior is 0 in young sex-linked regions, where both gametologs map.
- `y_specific` / `w_specific` mean male- / female-limited depth: one pool below 0.1 of the median, the other
  above 0.2, whatever the copy number. A male-limited B chromosome looks the same as Y-specific sequence.
- When no sex chromosome is selected genome-wide (`auto` mode), the window and site posteriors only compare
  the types with each other and are weak evidence; the QC report and the dashboard say so.
- Give `--pool-size-female` and `--pool-size-male` when you know them. Without them an effective size is
  estimated from the data.
- The model assumes both pools come from one population, and the depth model that most of the genome is
  autosomal. With `--region` the depth median is that of the region.

### Sex system

After the sex-linkage models, one verdict is given for the run:

| Result | Values |
|---|---|
| `system` | `XY`, `ZW`, `none`, `ambiguous` |
| `genome_sex` | `heterogametic` (the reference holds Y or W sequence), `homogametic` (X or Z only), `undetermined` |
| `reference_sex` | `male`, `female` or null: XY heterogametic and ZW homogametic are male, the other two female |

It rests on **blocks**: runs of consecutive windows of one contig spanning at least `--sex-min-block` bp.
There are three kinds per system: sex-limited depth (`depth_class` `y_specific` / `w_specific`), hemizygous
depth (`x_hemi` / `z_hemi`) and frequencies (`post_freq_xy` / `post_freq_zw` of at least
`--posterior-threshold`). The **genome-wide model** supports a system when BIC selects it on all sites, its
ΔBIC is also negative on the thinned sites and, with `--bootstrap` of at least 20, its p-value is below 0.05.
A system with a block or this support is a candidate:

1. Both XY and ZW are candidates: `ambiguous`.
2. One candidate, with a depth block, or with the support of the genome-wide model: that system.
3. One candidate with frequency blocks only: `ambiguous`.
4. No candidate, but BIC selects a system on all sites: `ambiguous`.
5. Otherwise: `none`.

The reference is `heterogametic` with a sex-limited block, and `homogametic` with hemizygous blocks and no
sex-limited one. Otherwise, and without a called system, it is `undetermined`. `summary.json` also lists the
reason, notes, the block lengths of each system and the blocks themselves (`regions`).

Read the verdict with these points in mind:

- A call without the support of the genome-wide model carries a note. With sex-limited depth, that note
  says that **a B chromosome limited to one sex looks the same as Y or W sequence**.
- `reference_sex` describes the assembled sequence, not the sequenced individual: one haplotype of a male
  may hold only the X.
- The result depends on `--sex-min-block`. On the datasets it was set on, blocks of one window (equal to
  `--window-size`) let noise support both systems. The default was chosen on those same data and was not
  validated on independent ones.
- Contigs shorter than `--sex-min-block` never count, so fragmented assemblies lose power.
- With `--sex-model xy` or `zw`, frequencies only test that system. With `--region` the system is not
  inferred (`ambiguous`).

### Hypothesis-driven sex linkage

An optional step to compare mutually exclusive segregation hypotheses across two haplotype assemblies.
Map the pools to each assembly, call variants separately, run `pypsass` on each as usual, then set the
two finished runs side by side with `pypsass-hypotheses`:

```bash
pypsass ... -o results-hap1   # reads mapped to Hap1
pypsass ... -o results-hap2   # reads mapped to Hap2
pypsass-hypotheses --hap1 results-hap1 --hap2 results-hap2 -o hypotheses
```

| Option | Default | Meaning |
|---|---|---|
| `--hap1`, `--hap2` | | output directories of the two runs |
| `-o`, `--output-dir` | `pypsass_hypotheses` | output directory |
| `--window-size`, `--step` | 10000, 1000 | windows of the counts (bp), independent of those of the runs |
| `--min-contig-length` | 0 | leave out shorter contigs, e.g. to keep the assembled chromosomes only |
| `--no-plot` | | write the tables only (no R needed) |

| Hypothesis | The reference is | Female pool | Male pool | Pool-specific SNP |
|---|---|---|---|---|
| Z | the Z | heterozygous | homozygous REF | female-specific, allele = REF |
| W | the W | heterozygous | homozygous ALT | female-specific, allele ≠ REF |
| X | the X | homozygous REF | heterozygous | male-specific, allele = REF |

"Heterozygous" and "homozygous" are the frequency bands of `--freq-het` and `--freq-hom`, and sites pass
`--min-depth`, `--mask` and `--biallelic-snps` as for the other statistics. A position counts at most
once per hypothesis.

It reads `pool_specific_snps.tsv`, `windows.tsv` (for the analysed contigs) and `summary.json` of each
run, and writes:

- `hypotheses_by_contig.tsv`: `assembly contig length hypothesis snps snps_per_mb`;
- `hypothesis_windows.tsv`: `assembly contig start end z_snps w_snps x_snps`, only windows with a count;
- `hypotheses.jpeg` / `.rds`: Z, W and X by row (A-C Hap1, D-F Hap2), with a shared y-axis.

The two runs must have the same frequency bands, `--min-depth` and `--biallelic-snps`. Runs of versions
that did not write the `ref` column of `pool_specific_snps.tsv` must be run again.

Reading a dense cluster, with a female reference:

| Cluster | Reading |
|---|---|
| Z in one haplotype, W on the homologous chromosome of the other | ZW system; the haplotype with the **W** cluster carries the W |
| X in both | XY system |
| none | no sex chromosome detectable this way |

No system is called: compare the panels. Limits: only regions where reads of both gametologs map are
seen, so old, diverged strata are missed (see the depth ratio). REF must be the allele of the mapped
assembly. With a male reference, a Y haplotype would need a fourth hypothesis, which is not counted.

### Window PCA: `pc1_female`, `pc1_male` and `pc1_var`

In each window, a PCA is run on the allele frequencies of the window's used sites (`n_sites_used`), in the
spirit of lostruct and winpca. Each allele of a site is one point `(f, m)`: its frequency in the female
and in the male pool (read counts only decide which sites are used, via `--min-depth`). Using every
allele makes the results independent of which allele the VCF calls REF. The PCA is centred on the
window mean and uses the covariance matrix.

- **`pc1_female`, `pc1_male`** are the loadings of each pool on the first axis: the coordinates of a
  unit vector, so `pc1_female² + pc1_male² = 1`. The sign of an axis is arbitrary, so it is set so that
  `pc1_female ≥ 0`; the sign of `pc1_male` then tells whether the pools vary together or in opposite
  directions.
- **`pc1_var`** is the share of the variance on that axis (0.5 to 1; the second axis has `1 - pc1_var`).
  Loadings of a window with a low share are less meaningful.

Compare the two loadings along the genome:

| `pc1_female`, `pc1_male` | Meaning |
|---|---|
| about 0.71, 0.71 | the pools vary together: similar coordinates |
| about 0.71, -0.71 | the pools vary in opposite directions |
| about 1, 0 | only the female pool varies (male nearly fixed or constant) |
| about 0, 1 | only the male pool varies |

Both are `NA` with fewer than 2 used sites or without variance. Windows in which the loadings leave
the genome-wide pattern are candidates for sex-linked regions; `female_snps` and `male_snps` tell XY
from ZW. See [Expected signals by sex-chromosome scenario](#expected-signals-by-sex-chromosome-scenario)
for what each system should give.

### Expected signals by sex-chromosome scenario

What each metric should show depends on the sex-determination system, on how far the sex chromosomes have
diverged, and on how the reads of the two gametologs (X/Y or Z/W) map. This section gives the expectations
for an ideal case (large pools, even depth, the same number of individuals in each pool) so that windows can
be read against them. Real data add noise, and depth and Fst are only as clean as the mapping.

**Site model.** For a biallelic site, let `x` be the ALT frequency among the X (or Z) copies and `y` among
the Y (or W) copies. The frequency of each pool is the mean over its chromosomes:

| Site | Female pool | Male pool | Difference |
|---|---|---|---|
| autosomal, or no sex chromosomes | `p` | `p` | 0 |
| XY, X and Y reads on the same locus (collapsed) | `x` | `(x + y) / 2` | `(y - x) / 2` |
| ZW, Z and W reads on the same locus (collapsed) | `(z + w) / 2` | `z` | `(w - z) / 2` |
| X-linked (XY) or Z-linked (ZW) with no Y or W reads (hemizygous) | `x` | `x` | 0 (the depth differs) |

The difference between the pools is at most 0.5, reached when the X and the Y (or Z and W) are fixed for
different alleles. The pool-specific rule (`--freq-het` against `--freq-hom`) then selects the allele
**that the X (or Z) carries**: with X fixed REF and Y fixed ALT, the female pool is at REF 1 and the male pool
at REF 0.5, so REF is the male-specific allele, and it is the one reported in `pool_specific_snps.tsv`, not
the Y allele. With X fixed ALT and Y fixed REF it is ALT. It is flagged only when the X (or Z) copies are
fixed, or nearly, for that allele.

**Reference genome.** A reference from the **homogametic** sex (XX or ZZ) holds only the X (or Z). Y (or W)
reads then map onto the X (or Z) where they are similar enough (collapsed), onto paralogs, or not at all
(hemizygous). A reference from the **heterogametic** sex (XY or ZW) also holds the Y (or W), whose reads come
from one pool only. A haplotype assembly can hold the X in one haplotype and the Y in the other, so check
which one is used. Sites with a Y- or W-only region fail `--min-depth` in the other pool: they count in
`n_sites_dropped`, not in `n_sites_used`.

**Expected values.** `depth_ratio` is `rel_depth_female / rel_depth_male`: each pool's depth is divided by its
median window depth, so 1 means the depth of a typical (mostly autosomal) window.

| Scenario | `depth_ratio` | `fst` | pool-specific SNPs | `avg_het_*` | `pc1_female`, `pc1_male` | `sex_linkage_score` |
|---|---|---|---|---|---|---|
| **Autosome**, or **no sex chromosomes** | 1 | about 0 (slightly above or below by chance) | none, apart from chance and paralog artefacts | equal | about 0.71, 0.71 | around 0 (the reference of the z-scores) |
| **XY, collapsed**, X and Y fixed for different alleles | 1 | about 0.5 (`Hw` 0.25, `Hb` 0.5), not 1 | `male_snps` high, `female_snps` 0 (`diff_female_male_snps` < 0) | male higher (0.5 heterozygosity at each such site, 0 in the female pool) | about 1, 0 | positive, high |
| **ZW, collapsed**, Z and W fixed for different alleles | 1 | about 0.5 | `female_snps` high, `male_snps` 0 (`diff_female_male_snps` > 0) | female higher | about 0, 1 | negative, high |
| **XY or ZW, collapsed, one gametolog polymorphic** (young or partly differentiated) | 1 | between 0 and 0.5 (about 0.1 for X at ALT 0.5 with Y fixed ALT, about 0.24 for X fixed REF with Y at ALT 0.5) | none: the rule needs the pools at 0.5 and 1 | the heterogametic pool higher | from 0.71, 0.71 to 1, 0 | small |
| **X and Y (or Z and W) fixed for the same allele** | 1 | not applicable | none | none | none | no variant: absent from the VCF (or in `n_sites_dropped` if the pools are fixed for the same allele) |
| **XY, hemizygous X** (Y degenerated, or its reads not mapped here) | about 2 | about 0 | none | equal, about 3/4 of the autosomal value under neutrality (smaller effective size of the X) | about 0.71, 0.71 | positive (sign from the depth, no SNP bias) |
| **ZW, hemizygous Z** | about 0.5 | about 0 | none | equal, about 3/4 of the autosomal value | about 0.71, 0.71 | negative |
| **Y-specific region** (heterogametic reference) | about 0 (the female pool has no reads) | `NA` (no site used) | none: the sites fail `--min-depth` in the female pool | 0 in both pools (no site used) | `NA` | positive (sign from the male-limited depth) |
| **W-specific region** (heterogametic reference) | very high (the male pool has no reads) | `NA` | none | 0 in both pools (no site used) | `NA` | negative (sign from the female-limited depth) |
| **Pseudoautosomal region**, or the recombining edge of a sex-linked region | 1 | rises towards the sex-determining locus: the difference between the pools falls as `(1 - 2r)` with the recombination fraction `r` | a few near the locus (small `r`), none far from it | equal | from 0.71, 0.71 to 1, 0 | rises towards the locus |
| **Young sex-determining region**, a single sex-linked locus | 1 | small over a window (few sites differ) | a narrow peak of `male_snps` or `female_snps` | equal outside the peak | about 0.71, 0.71 except in the peak | small except over the peak |
| **B chromosome** (supernumerary, absent from some individuals) | `n_B,female / n_B,male`, the mean B copy numbers of the pools, over a broad block (often a whole contig) | low to moderate (B alleles are at frequency `n_B / (n_B + 2)` per pool, so the pools differ if their copy numbers differ) | rare: it needs the pools at 0.5 and 1, i.e. one B in each individual of one sex and none in the other | higher where B copies add variation | about 0.71, 0.71 | mostly set by the depth signal; its sign follows the pool with more B |

Notes:

- **Sign of `sex_linkage_score`:** positive for a male-carried signal (XY-like), negative for a female-carried
  one (ZW-like), set by the pool-specific SNP counts and, when they are equal, by the depth (see
  [Sex-linkage score](#sex-linkage-score)).
- **Pool without reads:** if the female pool has no reads, `depth_ratio` is 0. If the male pool has none, the
  ratio divides by 0 and is `NA`. `depth_ratio_log2` is `NA` in both cases, but the score still takes the
  sign of the pool with the sequence. Mismapped reads often leave a few reads in the absent pool, so look at `depth_female` and
  `depth_male` themselves.
- **Mapping artefacts** (Y reads mapped onto the X, repeats, paralogs) lower `avg_mapq_*`, raise
  `prop_multimap_*` and `prop_multiallelic_sites`, and can make a hemizygous or Y-specific region look
  collapsed, with heterozygosity in the male pool. Check these columns where a signal looks unusual.
- **Window mixing:** a window can contain several cases (a collapsed region next to a hemizygous one) and
  averages the signals of its sites. The values above are for a window holding one case.
- **Ceiling of Fst:** with pools of equal size, a fixed X/Y (or Z/W) difference reaches 0.5, not 1, since the
  homogametic pool has no Y (or W) chromosomes.
