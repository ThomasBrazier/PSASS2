# The pyPSASS sex-linkage model

Which windows are XY or ZW linked, judged from two pools: the method, its outputs, and how it was tested.

- [What it does](#what-it-does)
- [Pool data and segregation types](#pool-data-and-segregation-types)
- [The method](#the-method)
- [Reading the results](#reading-the-results)
- [Options and outputs](#options-and-outputs)
- [How the simulations are generated](#how-the-simulations-are-generated)
- [Results](#results)
- [Where the method differs from the first proposal](#where-the-method-differs-from-the-first-proposal)
- [Limits](#limits)

## What it does

pyPSASS compares one female and one male pool. For every window it now gives the posterior probability of XY and of ZW linkage three ways: from **allele frequencies**, from **read depth**, and from **both**. The frequency model adapts SDpop (Käfer et al. 2021) from genotyped individuals to pool read counts.

![Allele counts feed the frequency model and BAM depth the depth model; both feed the integrated posterior.](sex_model_figures/allele-counts-feed-the-frequency-model-and-bam-dep.svg)

*The three posteriors and what each is computed from.*

> **Reading the tracks.** A frequency posterior has no prior, so a window without any signal sits near **1/3**, not 0. The depth posterior stays at 0 in young sex-linked regions, where both gametologs map. The threshold of `sex_call` is 0.5.

## Pool data and segregation types

![Two sampling steps: chromosomes into the pool, then reads from it.](sex_model_figures/two-sampling-steps-chromosomes-into-the-pool-then.svg)

*A pool read is two samplings away from the population frequency.*

Each SNP is autosomal, XY gametologous or ZW gametologous. A gametologous site has one copy polymorphic and the other fixed, giving four subtypes. The table gives the expected frequency of allele b in each pool.

| type and subtype | female pool | male pool | note |
|----|----|----|----|
| A, autosomal | f | f | null; also absorbs haploid, paralog and hemizygous sites |
| XY1: X polymorphic, Y fixed a | f | f/2 |  |
| XY2: X polymorphic (a), Y fixed b | 1 − f | 1 − f/2 |  |
| XY3: Y polymorphic, X fixed a | 0 | f/2 | male-specific SNP when f is near 1 |
| XY4: Y polymorphic (a), X fixed b | 1 | 1 − f/2 | male-specific SNP when f is near 1 |
| ZW1 to ZW4 | as the male column of XY | as the female column of XY | pools swapped |

![Expected pool frequencies and depths of each segregation case](../figures/modelling_sex_linked_cases.svg)

*(A) Expected pool frequencies. Pools can only tell gametologous sites apart from the rest. (B) Expected relative depth. For sex-limited sequence the depth model no longer uses the point drawn but a region: one pool below 0.1, the other above 0.2.*

## The method

Notation: N<sub>F</sub>, N<sub>M</sub> diploid individuals in the pools; for one SNP, k reads of allele b among n reads of a pool; p̂ = k/n; e the sequencing error. The equations are written for XY. ZW is computed as XY with the two pools swapped.

### 1. Sites

SNPs with at least `--min-depth` reads in both pools are reduced to their two most read alleles over both pools (a the first, b the second). A site is kept if each pool has at least 2 reads of a or b, and the rarer of the two alleles has at least `--min-minor-reads` reads over both pools. Counts come from the VCF's `AD` field.

### 2. Over-dispersion

The two pools of an autosomal site differ by more than read sampling, because each pool holds a finite number of chromosomes. This excess is estimated before the model is fitted:

```text
h = [p̂F(1 − p̂M) + p̂M(1 − p̂F)] / 2          estimate of p(1 − p)
c = 1/nF + 1/nM
φ_tot = median over blocks of 200 sites of
        Σ[(p̂F − p̂M)² − h·c] / Σ[h·(2 − c)],   then ÷ (1 − 2e)², kept in [0, 0.5]
```

With fewer than 5 blocks, one ratio over all sites is used. The median keeps a sex-linked minority of the genome from inflating the estimate. If a pool size is missing, it is replaced by an effective size 1/(2φ_tot), rounded and kept in \[1, 10 000\], and φ₀ = 0. With both sizes, φ₀ = max(0, φ_tot − \[1/(2N<sub>F</sub>) + 1/(2N<sub>M</sub>)\]/2). A value given with `--overdispersion` is used as it is.

### 3. Plug-in allele frequencies

f is computed from the reads for each site and subtype; it is not a free parameter. Each read frequency is corrected for error, x̃ = (p̂ − e)/(1 − 2e), and the two pools are weighted by the number of distinct chromosomes their reads are expected to see, w(C, n) = C·n/(C + n − 1). Results are kept in \[0, 1\].

```text
autosomal   wF = w(2N_F, nF),  wM = w(2N_M, nM)      f = (wF·x̃F + wM·x̃M)/(wF + wM)
XY          wF = w(2N_F, nF),  wM = w(N_M, nM/2)     (X reads of the males)
  XY1       f = [wF·x̃F + wM·2x̃M] / (wF + wM)
  XY2       f = [wF·(1 − x̃F) + wM·2(1 − x̃M)] / (wF + wM)
  XY3       f = 2x̃M
  XY4       f = 2(1 − x̃M)
```

### 4. Likelihood of a site

The number J of chromosomes carrying b in each pool of 2N chromosomes depends on the type:

| type | female pool | male pool |
|----|----|----|
| autosomal | Bin(2N<sub>F</sub>, f) | Bin(2N<sub>M</sub>, f) |
| XY1: X polymorphic, Y fixed a | Bin(2N<sub>F</sub>, f) | Bin(N<sub>M</sub>, f) |
| XY2: X polymorphic, Y fixed b | Bin(2N<sub>F</sub>, 1 − f) | N<sub>M</sub> + Bin(N<sub>M</sub>, 1 − f) |
| XY3: Y polymorphic, X fixed a | 0 | Bin(N<sub>M</sub>, f) |
| XY4: Y polymorphic, X fixed b | 2N<sub>F</sub> | N<sub>M</sub> + Bin(N<sub>M</sub>, 1 − f) |

The exact likelihood sums over J (used up to 200 individuals per pool). BB(k; n, λ, φ) is the beta-binomial of mean λ and intra-class correlation φ, a binomial when φ is 0:

```text
λ(x) = e + x(1 − 2e)
P(k | n, type) = Σ_J P(J | type, f) · BB(k; n, λ(J/2N), φ₀)
M(type) = P(k_F | n_F, type) · P(k_M | n_M, type)
```

Larger pools use one beta-binomial per pool, with mean λ(E\[J\]/2N) and φ = (1 − 2e)²·Var(J/2N)/\[λ(1 − λ)\] + φ₀. The four subtypes of a system are then summed, ρ being the share of sites polymorphic on X:

```text
B_A  = M(A)
B_XY = Σ_l α_l · M(XY_l),     α = (ρ/2, ρ/2, (1 − ρ)/2, (1 − ρ)/2)
```

### 5. Fit and model choice

EM fits the type proportions π and ρ over all sites i, for four models: no sex chromosome (A only), XY, ZW and both.

```text
s_ij = π_j·B_ij / Σ_j' π_j'·B_ij'          probability that site i is of type j
a_il = α_l·M_il / B_i,XY                  probability of subtype l, given XY
π_j  = Σ_i s_ij / n_sites
ρ    = Σ_i s_i,XY·(a_i1 + a_i2) / Σ_i s_i,XY
BIC  = −2·ln L + k·ln n_sites
```

The EM stops once the relative change of the parameters has stayed below 10⁻⁴ for 10 iterations (at most 1000). k counts π and ρ of each system, one more for an estimated φ₀ and one for an estimated e (`--estimate-error`, fitted numerically). BIC picks among the first three models; the fourth is a diagnostic. Linked sites make BIC over-confident, so it is also computed on one random site per window-sized block. `--bootstrap` draws autosomal read counts from the fitted null model at the observed depths and refits; each p-value is (1 + replicates at least as extreme)/(1 + replicates).

### 6. Sites and windows

```text
post(j | site)    = B_j / Σ_j' B_j'                       (no genome-wide prior)
prior_post(j)     = π_j·B_j / Σ_j' π_j'·B_j'              (π of the selected model)
ℓ_j(window)       = mean of ln B_j over the window's sites
post(j | window)  = exp ℓ_j / Σ_j' exp ℓ_j'
log10 BF(XY)      = (ℓ_XY − ℓ_A) / ln 10
```

A window needs `--min-model-sites` sites (5). The geometric mean counts a window as about one site, so linked sites cannot pile up into false certainty; it also keeps posteriors moderate. With no sex chromosome selected, these posteriors still compare the three types with each other.

### 7. Gametolog frequencies and divergence

For each site, the frequencies of b on the X and on the Y average the subtypes with weights a_l, f_l being the plug-in frequency of subtype l:

```text
f_X = a1·f1 + a2·(1 − f2) + a4
f_Y = a2 + a3·f3 + a4·(1 − f4)
d_x = Σ 2·f_X(1 − f_X)·C/(C − 1) / L_both        C = 2N_F + N_M
d_y = Σ 2·f_Y(1 − f_Y)·C/(C − 1) / L_both        C = N_M
dxy = Σ [f_X(1 − f_Y) + f_Y(1 − f_X)] / L_both
```

The sums run over the window's model sites. L_both (`n_callable_both`) counts the bases with at least `--min-depth` reads in both pools, **reads of any mapping quality**, as the sites themselves are counted from all the reads of the VCF. These values mean something only in windows with gametologs.

### 8. Depth

The depth of a window counts reads of mapping quality `--min-map-quality` (20) or more, outside duplicates, secondary and supplementary records. Without that filter, reads of paralogs give depth to sequence that a pool does not have. Each pool's window depth is divided by its median window depth, r, and the model uses y = (log2 r_F, log2 r_M), with r floored at 0.02.

| depth class | female r | male r | density of y |
|----|----|----|----|
| normal | 1 | 1 | Gaussian, mean log2 of the pair, covariance Σ |
| X-hemizygous | 1 | 0.5 | Gaussian |
| male-limited (y_specific) | \< 0.1 | \> 0.2, any | uniform over this region |
| Z-hemizygous | 0.5 | 1 | Gaussian |
| female-limited (w_specific) | \> 0.2, any | \< 0.1 | uniform over this region |
| duplicated | κ | κ | Gaussian |
| outlier | any | any | uniform over the rest of the range |

Inside a sex-limited region (one pool below 0.1, the other above 0.2) the background has density 0, so that it does not compete with the sex-limited class. The proportions ω, the shared covariance Σ and κ are fitted by EM on non-overlapping windows (at least 10):

```text
r_wc = ω_c·g_c(y_w) / Σ_c' ω_c'·g_c'(y_w)
ω_c  = mean over windows of r_wc,                 kept ≥ 0.001, then rescaled
κ    = 2^(mean log2 depth of the duplicated class), kept in [2, 6]
Σ    = Σ_w Σ_(Gaussian c) r_wc·(y_w − μ_c)(y_w − μ_c)ᵀ / Σ r_wc
```

The standard deviations of Σ are kept ≥ 0.1 and its correlation within ±0.9. The EM starts from ω = 0.88 for normal and 0.02 for each other class, and stops when the log likelihood no longer increases (at most 500 iterations). Because of these bounds the likelihood need not rise at every step, so the fit may stop short of the maximum.

`post_depth_<class>` are r_wc with the fitted ω. `post_depth_xy` adds X-hemizygous and male-limited, `post_depth_zw` Z-hemizygous and female-limited.

### 9. Integration and calls

Each window gets a joint class c, with a depth class and a frequency term. Allele ratios and total depth are taken as independent given the class, and the prior is **uniform** over joint classes (the fitted ω are not used here):

```text
post(c | window) ∝ L_freq(c) · g_(depth class of c)(y)
L_freq = exp ℓ_A, exp ℓ_XY or exp ℓ_ZW (section 6), or the mean of the ones listed
P(XY)  = sum over the XY classes
```

In windows with fewer than `--min-model-sites` sites, the young classes are dropped and the frequency term is the same for all others: depth alone decides.

| joint class | depth | frequency term | counts towards |
|----|----|----|----|
| autosomal | normal | A | no |
| young XY (ZW) | normal | XY (ZW) | XY (ZW) |
| X- (Z-) hemizygous | heterogametic pool halved | mean of A and XY (ZW) | XY (ZW) |
| male- (female-) limited, y_specific (w_specific) | one pool below 0.1, the other above 0.2 | mean of A and XY (ZW) | XY (ZW) |
| duplicated | both doubled | A | no |
| outlier | uniform | mean of A, XY, ZW | no |

`sex_call` is the most probable joint class if its group (all XY classes, all ZW classes, or the class alone) reaches `--posterior-threshold`; otherwise `autosomal` when the best class is autosomal and `uncertain` when not. Two rules then override it, for each system whose frequency posterior reaches the threshold: `xy_partially_diverged` if the depth posterior of the same system also does, `conflict` if that of the other system does.

### 10. Sex-linkage score

A rank for finding candidate windows, not a probability. Fst, \|log2 depth ratio\| and the densities of pool-specific SNPs and indels are each turned into a robust z-score over all windows; negative values count as 0:

```text
z = max(0, (x − median) / (1.4826·MAD))
score = sign · mean of the defined z
```

The sign is that of male-specific minus female-specific SNPs. When they are equal, depth decides: towards the pool with the sequence where one pool is nearly without reads (the regions of section 8) or the depths differ more than 4-fold; otherwise the pool with the lower depth is taken as hemizygous (lower male depth: positive, XY-like). Positive when neither says anything.

| joint class | depth | frequency term | counts towards |
|----|----|----|----|
| autosomal | normal | A | no |
| young XY (ZW) | normal | XY (ZW) | XY (ZW) |
| X- (Z-) hemizygous | heterogametic pool halved | mean of A and XY (ZW) | XY (ZW) |
| male- (female-) limited, y_specific (w_specific) | one pool below 0.1, the other above 0.2 | mean of A and XY (ZW) | XY (ZW) |
| duplicated | both doubled | A | no |
| outlier | uniform | mean of A, XY, ZW | no |

## Reading the results

### Three tracks

| track | what it uses | what it cannot see |
|----|----|----|
| posterior_frequency | allele counts at the window's SNPs | hemizygous and sex-limited sequence, which has no SNP contrast; near 1/3 without signal |
| posterior_depth | relative depth of the two pools | young sex-linked regions, where both gametologs map: it stays at 0 |
| posterior_integrated | both | frequencies weigh as one site, so a clear depth signal outweighs them |

### The values of `sex_call`

Read ZW for XY where the system is swapped.

| sex_call | meaning | check before concluding |
|----|----|----|
| autosomal | no evidence of sex-linkage | not proof of autosomal inheritance |
| xy_young | frequencies favour XY, depth normal | selected model, number of sites |
| x_hemizygous | male depth about half | mappability and multimapping in the male pool |
| y_specific | male-limited depth | B chromosome; contamination or mis-sexed individuals |
| xy_partially_diverged | XY frequencies and XY depth | whether the sites and the depth come from the same stretches of the window |
| conflict | frequencies favour one system, depth the other | the checklist below |
| duplicated | both pools above normal depth | collapsed repeats or paralogs |
| outlier | depth fits no class | mappability; copy number below 0.2 in a limited window |
| uncertain | best class below the threshold | neighbouring windows |

### How far to trust a number

- The threshold of 0.5 was calibrated on windows without sex-linkage using the **frequency** posterior only. It is not established for the depth or integrated posteriors.
- In a sex-limited region the depth posterior is close to 1 **by construction**: it states that the window is inside the 0.1 / 0.2 cut-offs, not a calibrated probability.
- When no sex chromosome is selected genome-wide (`m0`), window and site posteriors only compare the three types with each other. They are weak evidence; the QC report and the dashboard say so.
- Male-limited sequence shows an association with males. It does not prove an XY pair: a male-limited B chromosome gives the same depth.

### When frequencies and depth disagree

1.  Which model was selected genome-wide? Look at ΔBIC on the Summary sheet.
2.  How many sites support the window (`n_sites_model`)?
3.  Look at `depth_female` and `depth_male` themselves, not only their ratio.
4.  Look at `prop_multimap_*` and `avg_mapq_*`. They use all reads, so they show what the mapping-quality filter removed. A pool with little depth and mostly multimapping reads probably does not have the sequence.
5.  Compare runs with different `--min-map-quality`, or with a `--mask` of non-mappable sequence. Unmappable bases dilute depth, and a filter widens the spread of depth, so that more windows are `outlier`.
6.  Judge the whole contig or block, not single windows.

Two more cautions: `--region` rescales depth to the median of the region, so do not use it to test a depth signal; and `d_x`, `d_y`, `dxy` mean something only in windows with gametologs.

## The verdict: sex system and sex of the reference

The last step turns the windows and the genome-wide fit into one answer: a system (`XY`, `ZW`, `none` or
`ambiguous`) and whether the reference holds the sex-limited sequence (`heterogametic`, `homogametic` or
`undetermined`). It counts runs of consecutive windows of at least `--sex-min-block` bp (default: two window
sizes), because isolated windows of every class occur without sex-linkage, and BIC on linked sites is
over-confident. The rules are listed in the *Sex system* section of the README.

Its limits: the thresholds were not calibrated by simulation; a male-limited B chromosome is reported as Y
sequence (flagged in a note when the genome-wide model does not support XY); a heterogametic reference whose
Y windows are below 0.2 of the median depth is read as homogametic or undetermined; and contigs shorter than
the minimum block are ignored.

## Options and outputs

| option | default | meaning |
|----|----|----|
| --min-map-quality | 20 | of the reads counted in depth; not of MAPQ, multimapping or callable bases |
| --sex-model | auto | auto, xy, zw, both, off |
| --pool-size-female / -male | none | diploid individuals; estimated (effective) if absent |
| --sex-likelihood | auto | exact up to 200 individuals per pool, else beta-binomial |
| --sequencing-error | 0.001 | e |
| --estimate-error | off | fit e (biased upwards, see Limits) |
| --overdispersion | estimate | φ₀ |
| --min-minor-reads | 2 | minor-allele reads over both pools for a site |
| --min-model-sites | 5 | sites a window needs for a frequency posterior |
| --posterior-threshold | 0.5 | threshold of sex_call |
| --bootstrap | 0 | replicates under the no-sex-chromosome model |

| output | content |
|----|----|
| windows.tsv | post_freq\_\*, log10_bf\_\*, post_depth\_\*, post_joint\_\*, depth_class, sex_call, d_x, d_y, dxy (and Z/W) |
| sex_model_sites.tsv | per site: counts, posteriors with and without the genome prior, best subtype, allele frequency on each gametolog |
| summary.json → sex_model | π, ρ, e, φ₀, log L, BIC and thinned BIC per model; selected model; effective pool size; depth mixture; bootstrap |
| dashboard.html | tracks posterior_frequency, posterior_depth, posterior_integrated; model table on the Summary sheet |
| figure/ | sex_posteriors, sex_divergence |

## How the simulations are generated

The simulator is part of pyPSASS (`src/pypsass/simulate.py`). It has two levels: independent sites, to test the estimation, and a small synthetic genome, to test the pipeline. **No external population-genetic simulator is used.** There is no genealogy, linkage, recombination, mutation or selection process, and no read is mapped. Coalescent \[[12](#ref-msprime)\] and forward \[[13](#ref-slim)\] simulators could add these; neither was run.

### Independent sites (`simulate_sites`)

Each site follows the generative model that is later fitted: the segregation types of SDpop \[[1](#ref-kafer)\] and two successive samplings for pools, of chromosomes into the pool and of reads from the pool \[[2](#ref-futschik)\].

1.  **Type.** Autosomal with probability 1 − π<sub>XY</sub> − π<sub>ZW</sub>; each XY (ZW) subtype 1 to 4 with probability π(ρ/2, ρ/2, (1 − ρ)/2, (1 − ρ)/2). Subtypes 1 and 2 are polymorphic on X (Z), 3 and 4 on Y (W). With `clustered`, the sex-linked sites are moved to one stretch at the end.
2.  **Population frequency.** f ~ Beta(0.1, 0.1), a U-shaped distribution, redrawn while outside \[1/(4C), 1 − 1/(4C)\], with C = N<sub>F</sub> + N<sub>M</sub>.
3.  **Chromosomes in each pool.** Binomial draws given the type: for an autosomal site, 2N<sub>F</sub> and 2N<sub>M</sub> chromosomes at frequency f; for XY subtype 1, the female pool draws 2N<sub>F</sub> X at f, and only the N<sub>M</sub> male X chromosomes can carry the allele (the Y are fixed for the other one). The other subtypes follow the table of [segregation types](#pool-data-and-segregation-types). This gives the pool frequencies x<sub>F</sub> and x<sub>M</sub>.
4.  **Depth.** n ~ negative binomial with mean `depth` and shape k = 10 (variance = mean + mean²/k), independently for each pool and site.
5.  **Reads.** With p = e + x(1 − 2e), the count of reads carrying the allele is Binomial(n, p). If φ₀ \> 0, p is first drawn from a Beta distribution with parameters p(1 − φ₀)/φ₀ and (1 − p)(1 − φ₀)/φ₀ (a beta-binomial).
6.  **Filter**, as pyPSASS does: at least 10 reads in each pool and 2 reads of the minor allele over both pools. Fewer sites than `n_sites` therefore remain.

| parameter | default | meaning |
|----|----|----|
| `n_sites` | 20000 | sites drawn, before filtering |
| `size_female`, `size_male` | 20, 20 | diploid individuals per pool, N |
| `depth` | 50 | mean read depth per pool and site |
| `pi_xy`, `pi_zw` | 0.02, 0 | shares of XY and ZW gametologous sites (the study uses π<sub>XY</sub> = 0.05) |
| `rho` | 0.5 | share of gametologous sites polymorphic on X (Z) |
| `error` | 0.001 | probability e of reading the other allele |
| `phi0` | 0 | extra over-dispersion φ₀ of the reads |
| `clustered` | True | sex-linked sites in one stretch rather than scattered |

The frequency and depth distributions are choices made for this study, not estimates from data.

### A synthetic genome (`simulate_genome`)

A VCF and two BAM files that the whole pipeline analyses.

| feature | value |
|----|----|
| autosome `chrA` | 600,000 bp |
| sex chromosome `chrS` | PAR 100,000 bp, young stratum 150,000 bp, old stratum 150,000 bp |
| SNP density | one drawn per 500 bp, at distinct random positions |
| pools | 20 females, 20 males |
| mean depth | 30; halved in the heterogametic pool in the old stratum |
| young stratum | 90% of SNPs gametologous, ρ = 0.5 |
| reads | 100 bp, MAPQ 60, e = 0.001 |
| system, seed | XY, 1 |

- The PAR and the autosome are autosomal. In the young stratum both gametologs are present, and gametologous SNPs are drawn as above. In the old stratum the sex-limited copy is lost: the heterogametic pool samples only N chromosomes of the shared copy, at half the depth.
- `AD` is written straight into the VCF, with depths drawn as above. Sites without any read of the alternate allele are left out, as a variant caller would not report them.
- BAM reads are placed uniformly, their number in a region drawn from a Poisson distribution giving the mean depth. They carry placeholder sequences and only serve for depth. Their depth is therefore drawn independently of the `AD` counts, unlike in real data.

![Synthetic genome: an autosome and a sex chromosome with a pseudo-autosomal region, a young and an old stratum.](sex_model_figures/synthetic-genome-an-autosome-and-a-sex-chromosome.svg)

*N = 20 per pool, depth 30, one SNP per 500 bp; 90% of the young stratum's SNPs are gametologous.*

### The study

`scripts/run_sex_model_simulations.py` runs the experiments below. A run is one simulated data set (for `share.tsv`, one set of windows). The numbers of runs are read from the result tables.

| table | what varies | sites | replicates | runs | random seed |
|----|----|----|----|----|----|
| `null_windows.tsv` | no sex-linked site; (N, depth) = (5, 50), (10, 20), (20, 50), (50, 100); windows of 5, 10, 25, 50, 200 sites | 40,000 | 1 | 20 | 2000 |
| `grid.tsv` | N = 5, 10, 20, 50 × depth 10, 20, 50, 100; pool sizes given or not | 20,000 | 3 | 96 | 1000 + replicate |
| `sweeps.tsv` | one at a time: π<sub>XY</sub> 0, 0.001, 0.01, 0.05; ρ 0.1, 0.5, 0.9; e 0.001, 0.01 with e fixed or fitted; φ₀ 0, 0.02, with and without sex-linkage; sites scattered (π 0.05, 0.3) or in one stretch (π 0.3); pool sizes given or not | 20,000 | 3 | 108 | 1000 + replicate |
| `share.tsv` | windows with 10, 30, 50, 80 or 100 % gametologous sites; (N, depth) = (10, 20), (20, 50), (50, 100). Parameters are fitted on a first set of sites (π<sub>XY</sub> = 0.05), then applied to 400 new windows of 50 sites | 20,000 + 400 × 50 | 3 | 45 | 3000 + replicate |
| `roc.tsv`, `calibration.tsv` | (N, depth) = (10, 20), (20, 50), (50, 100); π<sub>XY</sub> = 0.05, pool sizes given | 60,000 | 1 | 3 | 7 |

### Depth studies

The studies above concern allele frequencies. Two more concern depth:

- **`depth_classes.tsv`**: relative depths of windows drawn directly (log-normal noise) and classified by the depth model, fitted with 5000 autosomal windows. Scenarios: autosomal windows at three noise levels; windows where both pools, or one pool more than the other, have lost depth (0.1 to 0.4, as filtered repeats would); hemizygous windows; and sex-limited windows over copy numbers 0.1 to 2 and leftover depth 0 to 0.15 in the other pool.
- **`mismapping.tsv`**: `simulate_genome` with an extra contig `chrB` (100 kb, depth only, no SNP) that only males have, run through the whole pipeline. Female reads are mismapped onto it at 0 to 0.3 of the autosomal depth with MAPQ 0 or 60; male copy number 0.1 to 1; `--min-map-quality` 0 or 20. Reads are placed at random, so this tests the depth rules, not a read mapper.

### How each data set is analysed and measured

- **Same code as a real run:** the over-dispersion is calibrated (with an effective pool size when no pool sizes are given), the four models are fitted by EM, and one is selected by BIC \[[3](#ref-schwarz)\].
- **Windows** are 50 consecutive kept sites (other sizes where stated); a window posterior is the normalised geometric mean of its site likelihoods.
- **Detection** is the share of windows with more than 90 % XY sites whose P(XY) reaches the threshold (0.5 or 0.8). **False calls** are the same share among windows with no XY site. In `share.tsv`, detection counts all the windows of a given share of gametologous sites.
- **Single sites** are ranked by log B(XY) − log B(A) against the true type: area under the ROC curve \[[4](#ref-fawcett)\] and average precision, which is informative when positives are rare \[[5](#ref-davis)\].
- **Calibration** compares the prior-weighted P(XY) of sites, in 10 bins of equal width, with the share of sites that are truly XY.
- **Parameter recovery** compares the fitted π<sub>XY</sub> with the share of XY sites among those kept, and the fitted ρ and e with the values used.

These data follow the model's own assumptions. Good results show that the estimation works, not that real data behave this way.

### Software

| software | role in the simulations | reference |
|----|----|----|
| Python 3.12.16 | language of the simulator and of pyPSASS | – |
| NumPy 2.5.4 | random draws (`numpy.random.default_rng`) and array computation | \[[6](#ref-numpy)\] |
| SciPy 1.18.1 | numerics of the model fitted to the simulated data | \[[7](#ref-scipy)\] |
| scikit-learn 1.9.1 | ROC and precision-recall curves, area under them | \[[8](#ref-sklearn)\] |
| pandas 3.1.0 | result tables | \[[9](#ref-pandas)\] |
| pysam 0.24.1 (SAMtools 1.24, HTSlib) | writes and indexes the synthetic BAM files | \[[10](#ref-htslib), [11](#ref-samtools)\] |
| scikit-allel 1.3.13 | reads the synthetic VCF in pyPSASS | – |

Versions are those installed when this page was built; the project locks them in `uv.lock`. To reproduce the tables and the page:

```text
uv run python scripts/run_sex_model_simulations.py --replicates 3 --processes 4
uv run python scripts/make_sex_model_docs.py
```

### References

1.  <span id="ref-kafer">Käfer J, Lartillot N, Marais GAB, Picard F (2021) Detecting sex-linked genes using genotyped individuals sampled in natural populations. *Genetics* 218: iyab053. [doi:10.1093/genetics/iyab053](https://doi.org/10.1093/genetics/iyab053)</span>
2.  <span id="ref-futschik">Futschik A, Schlötterer C (2010) The next generation of molecular markers from massively parallel sequencing of pooled DNA samples. *Genetics* 186: 207–218.</span>
3.  <span id="ref-schwarz">Schwarz G (1978) Estimating the dimension of a model. *Ann Stat* 6: 461–464. [doi:10.1214/aos/1176344136](https://doi.org/10.1214/aos/1176344136)</span>
4.  <span id="ref-fawcett">Fawcett T (2006) An introduction to ROC analysis. *Pattern Recognit Lett* 27: 861–874. [doi:10.1016/j.patrec.2005.10.010](https://doi.org/10.1016/j.patrec.2005.10.010)</span>
5.  <span id="ref-davis">Davis J, Goadrich M (2006) The relationship between Precision-Recall and ROC curves. *Proc 23rd Int Conf Machine Learning*: 233–240.</span>
6.  <span id="ref-numpy">Harris CR et al. (2020) Array programming with NumPy. *Nature* 585: 357–362. [doi:10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2)</span>
7.  <span id="ref-scipy">Virtanen P et al. (2020) SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat Methods* 17: 261–272. [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2)</span>
8.  <span id="ref-sklearn">Pedregosa F et al. (2011) Scikit-learn: machine learning in Python. *J Mach Learn Res* 12: 2825–2830.</span>
9.  <span id="ref-pandas">McKinney W (2010) Data structures for statistical computing in Python. *Proc 9th Python in Science Conf*: 56–61. [doi:10.25080/Majora-92bf1922-00a](https://doi.org/10.25080/Majora-92bf1922-00a)</span>
10. <span id="ref-htslib">Bonfield JK et al. (2021) HTSlib: C library for reading/writing high-throughput sequencing data. *GigaScience* 10: giab007. [doi:10.1093/gigascience/giab007](https://doi.org/10.1093/gigascience/giab007)</span>
11. <span id="ref-samtools">Li H et al. (2009) The Sequence Alignment/Map format and SAMtools. *Bioinformatics* 25: 2078–2079.</span>
12. <span id="ref-msprime">Baumdicker F et al. (2022) Efficient ancestry and mutation simulation with msprime 1.0. *Genetics* 220: iyab229. [doi:10.1093/genetics/iyab229](https://doi.org/10.1093/genetics/iyab229)</span>
13. <span id="ref-slim">Haller BC, Messer PW (2023) SLiM 4: multispecies eco-evolutionary modeling. *Am Nat* 201: E127–E139. [doi:10.1086/723601](https://doi.org/10.1086/723601)</span>

## Results

### The synthetic XY genome, analysed end to end

*Legend: blue = XY; orange = ZW.*

![Frequency posterior along chrS](sex_model_figures/frequency-posterior-along-chrs.svg)![Depth posterior along chrS](sex_model_figures/depth-posterior-along-chrs.svg)![Integrated posterior along chrS](sex_model_figures/integrated-posterior-along-chrs.svg)

*chrS: PAR 0–100 kb, young stratum 100–250 kb, old stratum 250–400 kb. Frequencies find the young stratum, depth the old one, the integrated posterior both. Dashed line: the threshold.*

Selected model: **XY**, π̂ = 0.136, ΔBIC = -526 against no sex chromosome. Thinned to one site per window (50 sites), ΔBIC is 1.3: with so few sites it no longer supports a sex chromosome.

### In short

- Windows without sex-linkage: at most 0.50 with 10 sites or more; with 5 sites, under 0.8% reach 0.5.
- XY was selected in 95 of 96 runs of the pool size × depth grid; the highest rate of false window calls there was 0.0%.
- Fully gametologous windows reaching 0.5: at least 96% for N ≥ 10 and depth ≥ 20, but only 28% to 63% for N = 5.
- π is close to the truth when sex-linked sites are one stretch and a minority; ρ is biased upwards.

### Choosing the threshold: windows without sex-linkage

*Legend: light blue = N=5, depth 50; blue = N=10, depth 20; dark blue = N=20, depth 50; grey = N=50, depth 100.*

![Null window posteriors fall as windows hold more sites](sex_model_figures/null-window-posteriors-fall-as-windows-hold-more-s.svg)

*Dashed line: the default threshold, 0.5. Windows without any sex-linked site.*

| N   | depth | sites per window | windows | median | 99th | 99.9th | max  | share ≥ 0.5 |
|-----|-------|------------------|---------|--------|------|--------|------|-------------|
| 5   | 50    | 5                | 6744    | 0.30   | 0.49 | 0.58   | 0.62 | 0.79%       |
| 5   | 50    | 10               | 3372    | 0.29   | 0.41 | 0.46   | 0.50 | 0.00%       |
| 5   | 50    | 25               | 1348    | 0.28   | 0.35 | 0.37   | 0.38 | 0.00%       |
| 5   | 50    | 50               | 674     | 0.28   | 0.32 | 0.33   | 0.33 | 0.00%       |
| 5   | 50    | 200              | 168     | 0.27   | 0.30 | 0.30   | 0.30 | 0.00%       |
| 10  | 20    | 5                | 5089    | 0.29   | 0.46 | 0.54   | 0.67 | 0.39%       |
| 10  | 20    | 10               | 2544    | 0.28   | 0.40 | 0.45   | 0.50 | 0.00%       |
| 10  | 20    | 25               | 1017    | 0.27   | 0.34 | 0.38   | 0.38 | 0.00%       |
| 10  | 20    | 50               | 508     | 0.27   | 0.32 | 0.32   | 0.32 | 0.00%       |
| 10  | 20    | 200              | 127     | 0.26   | 0.28 | 0.28   | 0.28 | 0.00%       |
| 20  | 50    | 5                | 6423    | 0.25   | 0.46 | 0.58   | 0.67 | 0.47%       |
| 20  | 50    | 10               | 3211    | 0.24   | 0.37 | 0.43   | 0.46 | 0.00%       |
| 20  | 50    | 25               | 1284    | 0.22   | 0.31 | 0.34   | 0.35 | 0.00%       |
| 20  | 50    | 50               | 642     | 0.22   | 0.27 | 0.30   | 0.31 | 0.00%       |
| 20  | 50    | 200              | 160     | 0.21   | 0.24 | 0.25   | 0.25 | 0.00%       |
| 50  | 100   | 5                | 6621    | 0.19   | 0.46 | 0.54   | 0.72 | 0.45%       |
| 50  | 100   | 10               | 3310    | 0.17   | 0.34 | 0.42   | 0.45 | 0.00%       |
| 50  | 100   | 25               | 1324    | 0.15   | 0.26 | 0.30   | 0.31 | 0.00%       |
| 50  | 100   | 50               | 662     | 0.14   | 0.21 | 0.24   | 0.25 | 0.00%       |
| 50  | 100   | 200              | 165     | 0.13   | 0.16 | 0.16   | 0.16 | 0.00%       |

### Power: how much of a window must be gametologous

*Legend: light blue = N=10, depth 20; blue = N=20, depth 50; dark blue = N=50, depth 100.*

![Detection at threshold 0.5](sex_model_figures/detection-at-threshold-0-5.svg)

*Threshold 0.5. Windows of 50 sites.*

*Legend: light blue = N=10, depth 20; blue = N=20, depth 50; dark blue = N=50, depth 100.*

![Detection at threshold 0.8](sex_model_figures/detection-at-threshold-0-8.svg)

*Threshold 0.8. Windows of 50 sites.*

### Pool size × depth

20,000 sites with π<sub>XY</sub> = 0.05, ρ = 0.5; means of the replicates. Detection is on windows of 50 sites that are all gametologous; false calls on windows with none.

### Pool sizes known to the model

| N | depth | XY selected | π̂ / true | ρ̂ | site AUC | detected, 0.5 | detected, 0.8 | false, 0.5 |
|----|----|----|----|----|----|----|----|----|
| 5 | 10 | 100% | 0.072 / 0.048 | 1.00 | 0.73 | 28% | 0% | 0.0% |
| 5 | 20 | 100% | 0.055 / 0.049 | 1.00 | 0.71 | 60% | 0% | 0.0% |
| 5 | 50 | 100% | 0.040 / 0.049 | 1.00 | 0.67 | 48% | 0% | 0.0% |
| 5 | 100 | 100% | 0.043 / 0.048 | 1.00 | 0.66 | 58% | 0% | 0.0% |
| 10 | 10 | 100% | 0.073 / 0.058 | 1.00 | 0.77 | 78% | 0% | 0.0% |
| 10 | 20 | 100% | 0.054 / 0.051 | 1.00 | 0.77 | 97% | 0% | 0.0% |
| 10 | 50 | 100% | 0.047 / 0.049 | 1.00 | 0.75 | 96% | 9% | 0.0% |
| 10 | 100 | 100% | 0.043 / 0.049 | 0.86 | 0.85 | 100% | 40% | 0.0% |
| 20 | 10 | 100% | 0.071 / 0.059 | 1.00 | 0.81 | 100% | 0% | 0.0% |
| 20 | 20 | 100% | 0.059 / 0.055 | 1.00 | 0.79 | 100% | 0% | 0.0% |
| 20 | 50 | 100% | 0.048 / 0.051 | 0.72 | 0.90 | 100% | 96% | 0.0% |
| 20 | 100 | 100% | 0.047 / 0.049 | 0.66 | 0.91 | 100% | 100% | 0.0% |
| 50 | 10 | 100% | 0.078 / 0.063 | 1.00 | 0.82 | 100% | 0% | 0.0% |
| 50 | 20 | 100% | 0.068 / 0.058 | 0.96 | 0.86 | 100% | 58% | 0.0% |
| 50 | 50 | 100% | 0.055 / 0.053 | 0.65 | 0.93 | 100% | 100% | 0.0% |
| 50 | 100 | 100% | 0.051 / 0.051 | 0.59 | 0.94 | 100% | 100% | 0.0% |

### Pool sizes unknown to the model

| N | depth | XY selected | π̂ / true | ρ̂ | site AUC | detected, 0.5 | detected, 0.8 | false, 0.5 |
|----|----|----|----|----|----|----|----|----|
| 5 | 10 | 67% | 0.070 / 0.048 | 1.00 | 0.72 | 28% | 0% | 0.0% |
| 5 | 20 | 100% | 0.058 / 0.049 | 1.00 | 0.71 | 63% | 0% | 0.0% |
| 5 | 50 | 100% | 0.041 / 0.049 | 1.00 | 0.67 | 48% | 0% | 0.0% |
| 5 | 100 | 100% | 0.044 / 0.048 | 1.00 | 0.66 | 54% | 0% | 0.0% |
| 10 | 10 | 100% | 0.075 / 0.058 | 1.00 | 0.77 | 78% | 0% | 0.0% |
| 10 | 20 | 100% | 0.056 / 0.051 | 1.00 | 0.77 | 97% | 0% | 0.0% |
| 10 | 50 | 100% | 0.047 / 0.049 | 1.00 | 0.75 | 96% | 9% | 0.0% |
| 10 | 100 | 100% | 0.043 / 0.049 | 0.85 | 0.85 | 100% | 42% | 0.0% |
| 20 | 10 | 100% | 0.070 / 0.059 | 1.00 | 0.81 | 100% | 0% | 0.0% |
| 20 | 20 | 100% | 0.059 / 0.055 | 1.00 | 0.79 | 100% | 0% | 0.0% |
| 20 | 50 | 100% | 0.048 / 0.051 | 0.72 | 0.90 | 100% | 98% | 0.0% |
| 20 | 100 | 100% | 0.047 / 0.049 | 0.66 | 0.91 | 100% | 100% | 0.0% |
| 50 | 10 | 100% | 0.078 / 0.063 | 1.00 | 0.82 | 100% | 0% | 0.0% |
| 50 | 20 | 100% | 0.069 / 0.058 | 0.96 | 0.87 | 100% | 58% | 0.0% |
| 50 | 50 | 100% | 0.055 / 0.053 | 0.65 | 0.93 | 100% | 100% | 0.0% |
| 50 | 100 | 100% | 0.052 / 0.051 | 0.59 | 0.94 | 100% | 100% | 0.0% |

### One parameter at a time

N = 20, depth 50, π<sub>XY</sub> = 0.05, ρ = 0.5, e = 0.001 unless stated.

| sweep | pool sizes | π | ρ | e | φ₀ | selected | π̂ / true | ρ̂ | ê |
|----|----|----|----|----|----|----|----|----|----|
| pi_xy | known | 0 | 0.5 | 0.001 | 0 | m0 ×3 | 0.0000 / 0.0000 | 1.00 | 0.0010 |
| pi_xy | unknown | 0 | 0.5 | 0.001 | 0 | m0 ×3 | 0.0000 / 0.0000 | 1.00 | 0.0010 |
| pi_xy | known | 0.001 | 0.5 | 0.001 | 0 | xy ×3 | 0.0008 / 0.0009 | 0.67 | 0.0010 |
| pi_xy | unknown | 0.001 | 0.5 | 0.001 | 0 | xy ×3 | 0.0009 / 0.0009 | 0.67 | 0.0010 |
| pi_xy | known | 0.01 | 0.5 | 0.001 | 0 | xy ×3 | 0.0096 / 0.0106 | 0.94 | 0.0010 |
| pi_xy | unknown | 0.01 | 0.5 | 0.001 | 0 | xy ×3 | 0.0097 / 0.0106 | 0.93 | 0.0010 |
| pi_xy | known | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0484 / 0.0507 | 0.72 | 0.0010 |
| pi_xy | unknown | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0484 / 0.0507 | 0.72 | 0.0010 |
| rho | known | 0.05 | 0.1 | 0.001 | 0 | xy ×3 | 0.0469 / 0.0488 | 0.30 | 0.0010 |
| rho | unknown | 0.05 | 0.1 | 0.001 | 0 | xy ×3 | 0.0467 / 0.0488 | 0.30 | 0.0010 |
| rho | known | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0484 / 0.0507 | 0.72 | 0.0010 |
| rho | unknown | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0484 / 0.0507 | 0.72 | 0.0010 |
| rho | known | 0.05 | 0.9 | 0.001 | 0 | xy ×3 | 0.0479 / 0.0537 | 1.00 | 0.0010 |
| rho | unknown | 0.05 | 0.9 | 0.001 | 0 | xy ×3 | 0.0480 / 0.0537 | 1.00 | 0.0010 |
| error | known | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0484 / 0.0507 | 0.72 | 0.0010 |
| error | unknown | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0484 / 0.0507 | 0.72 | 0.0010 |
| error | known | 0.05 | 0.5 | 0.001 (fitted) | 0 | xy ×3 | 0.0536 / 0.0507 | 0.65 | 0.0233 |
| error | unknown | 0.05 | 0.5 | 0.001 (fitted) | 0 | xy ×3 | 0.0536 / 0.0507 | 0.65 | 0.0232 |
| error | known | 0.05 | 0.5 | 0.01 | 0 | xy ×3 | 0.0410 / 0.0502 | 0.92 | 0.0010 |
| error | unknown | 0.05 | 0.5 | 0.01 | 0 | xy ×3 | 0.0421 / 0.0502 | 0.91 | 0.0010 |
| error | known | 0.05 | 0.5 | 0.01 (fitted) | 0 | xy ×3 | 0.0481 / 0.0502 | 0.69 | 0.0265 |
| error | unknown | 0.05 | 0.5 | 0.01 (fitted) | 0 | xy ×3 | 0.0493 / 0.0502 | 0.69 | 0.0262 |
| phi0 | known | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0484 / 0.0507 | 0.72 | 0.0010 |
| phi0 | unknown | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0484 / 0.0507 | 0.72 | 0.0010 |
| phi0 | known | 0.05 | 0.5 | 0.001 | 0.02 | xy ×3 | 0.0497 / 0.0511 | 0.84 | 0.0010 |
| phi0 | unknown | 0.05 | 0.5 | 0.001 | 0.02 | xy ×3 | 0.0486 / 0.0511 | 0.96 | 0.0010 |
| null phi0 | known | 0 | 0.5 | 0.001 | 0 | m0 ×3 | 0.0000 / 0.0000 | 1.00 | 0.0010 |
| null phi0 | unknown | 0 | 0.5 | 0.001 | 0 | m0 ×3 | 0.0000 / 0.0000 | 1.00 | 0.0010 |
| null phi0 | known | 0 | 0.5 | 0.001 | 0.02 | m0 ×3 | 0.0000 / 0.0000 | 1.00 | 0.0010 |
| null phi0 | unknown | 0 | 0.5 | 0.001 | 0.02 | m0 ×3 | 0.0000 / 0.0000 | 1.00 | 0.0010 |
| interspersed | known | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0380 / 0.0513 | 0.94 | 0.0010 |
| interspersed | unknown | 0.05 | 0.5 | 0.001 | 0 | xy ×3 | 0.0364 / 0.0513 | 0.99 | 0.0010 |
| interspersed | known | 0.3 | 0.5 | 0.001 | 0 | xy ×3 | 0.1968 / 0.3066 | 1.00 | 0.0010 |
| interspersed | unknown | 0.3 | 0.5 | 0.001 | 0 | xy ×3 | 0.1679 / 0.3066 | 1.00 | 0.0010 |
| clustered | known | 0.3 | 0.5 | 0.001 | 0 | xy ×3 | 0.2983 / 0.3075 | 0.68 | 0.0010 |
| clustered | unknown | 0.3 | 0.5 | 0.001 | 0 | xy ×3 | 0.2975 / 0.3075 | 0.67 | 0.0010 |

### Single sites

*Legend: light blue = N=10, depth 20; blue = N=20, depth 50; dark blue = N=50, depth 100.*

![Site roc curves](sex_model_figures/site-roc-curves.svg)

*Single sites, ranked by log B(XY) − log B(A).*

*Legend: light blue = N=10, depth 20; blue = N=20, depth 50; dark blue = N=50, depth 100.*

![Site pr curves](sex_model_figures/site-pr-curves.svg)

*Single sites, ranked by log B(XY) − log B(A).*

*Legend: light blue = N=10, depth 20; blue = N=20, depth 50; dark blue = N=50, depth 100.*

![Calibration of prior-weighted site posteriors](sex_model_figures/calibration-of-prior-weighted-site-posteriors.svg)

*Prior-weighted site posteriors (bins of at least 20 sites). On the dashed line they are calibrated.*

### Depth classes

Windows whose class is the most probable one, over 3 replicates of 200 windows. The background sd is that of ln depth of the autosomal windows used in the fit.

| background sd | scenario | noise | normal | outlier | hemizygous | sex-limited | duplicated |
|----|----|----|----|----|----|----|----|
| 0.1 | X hemizygous | 0.1 | 0.0% | 0.0% | 100.0% | 0.0% | 0.0% |
| 0.1 | Z hemizygous | 0.1 | 0.5% | 0.0% | 99.5% | 0.0% | 0.0% |
| 0.1 | null autosomal | 0.1 | 100.0% | 0.0% | 0.0% | 0.0% | 0.0% |
| 0.1 | null autosomal | 0.2 | 96.7% | 1.7% | 1.5% | 0.0% | 0.2% |
| 0.1 | null autosomal | 0.4 | 46.7% | 36.7% | 15.2% | 0.0% | 1.5% |
| 0.1 | null both reduced | 0.3 | 0.0% | 99.3% | 0.0% | 0.7% | 0.0% |
| 0.1 | null female lower | 0.3 | 0.0% | 91.3% | 0.0% | 8.7% | 0.0% |
| 0.1 | null male lower | 0.3 | 0.0% | 90.7% | 0.0% | 9.3% | 0.0% |
| 0.16 | X hemizygous | 0.1 | 0.3% | 0.0% | 99.7% | 0.0% | 0.0% |
| 0.16 | Z hemizygous | 0.1 | 1.3% | 0.0% | 98.7% | 0.0% | 0.0% |
| 0.16 | null autosomal | 0.1 | 100.0% | 0.0% | 0.0% | 0.0% | 0.0% |
| 0.16 | null autosomal | 0.2 | 99.7% | 0.0% | 0.3% | 0.0% | 0.0% |
| 0.16 | null autosomal | 0.4 | 74.3% | 7.8% | 14.2% | 0.0% | 3.7% |
| 0.16 | null both reduced | 0.3 | 0.2% | 99.2% | 0.0% | 0.7% | 0.0% |
| 0.16 | null female lower | 0.3 | 0.0% | 91.3% | 0.0% | 8.7% | 0.0% |
| 0.16 | null male lower | 0.3 | 0.0% | 90.7% | 0.0% | 9.3% | 0.0% |

**False sex-limited calls reach 9%** on windows without sex-linkage, where both pools have little depth and one has less than the other. Very noisy autosomal windows are also called hemizygous, up to 15% of them.

Male-limited sequence called `y_specific`, by the female pool's leftover depth (rows) and the male copy number (columns), averaged over the two backgrounds. The drops at leakage 0.1 and copy 0.2 are the cut-offs themselves, not statistical power.

| leakage \\ copy | 0.1 | 0.2 | 0.25 | 0.5  | 1    | 2    |
|-----------------|-----|-----|------|------|------|------|
| 0               | 0%  | 49% | 98%  | 100% | 100% | 100% |
| 0.02            | 0%  | 44% | 99%  | 100% | 100% | 100% |
| 0.05            | 0%  | 51% | 98%  | 100% | 100% | 100% |
| 0.1             | 0%  | 26% | 52%  | 47%  | 50%  | 51%  |
| 0.15            | 0%  | 0%  | 0%   | 0%   | 0%   | 0%   |

### Mismapped reads

Share of the windows of the male-limited contig with each `sex_call` (3 replicates). Female reads are mismapped onto it at the given depth relative to the autosomes. The right answer is `y_specific`.

- With mismapped reads of MAPQ 0, the filter at 20 recovers `y_specific` at copy numbers from 0.25.
- Mismapped reads of MAPQ 60 pass any filter. Enough of them leave the contig `outlier`, or give a **wrong** call: `z_hemizygous` or `w_specific`.

| mismapped MAPQ | mismapped depth | --min-map-quality | male copy | y_specific | outlier | z_hemizygous | w_specific |
|----|----|----|----|----|----|----|----|
| – | 0 | 0 | 0.1 | 0% | 100% | 0% | 0% |
| – | 0 | 0 | 0.25 | 100% | 0% | 0% | 0% |
| – | 0 | 0 | 0.5 | 100% | 0% | 0% | 0% |
| – | 0 | 0 | 1 | 100% | 0% | 0% | 0% |
| – | 0 | 20 | 0.1 | 0% | 100% | 0% | 0% |
| – | 0 | 20 | 0.25 | 100% | 0% | 0% | 0% |
| – | 0 | 20 | 0.5 | 100% | 0% | 0% | 0% |
| – | 0 | 20 | 1 | 100% | 0% | 0% | 0% |
| 0 | 0.05 | 0 | 0.1 | 0% | 100% | 0% | 0% |
| 0 | 0.05 | 0 | 0.25 | 100% | 0% | 0% | 0% |
| 0 | 0.05 | 0 | 0.5 | 100% | 0% | 0% | 0% |
| 0 | 0.05 | 0 | 1 | 100% | 0% | 0% | 0% |
| 0 | 0.05 | 20 | 0.1 | 0% | 100% | 0% | 0% |
| 0 | 0.05 | 20 | 0.25 | 100% | 0% | 0% | 0% |
| 0 | 0.05 | 20 | 0.5 | 100% | 0% | 0% | 0% |
| 0 | 0.05 | 20 | 1 | 100% | 0% | 0% | 0% |
| 0 | 0.12 | 0 | 0.1 | 0% | 100% | 0% | 0% |
| 0 | 0.12 | 0 | 0.25 | 0% | 100% | 0% | 0% |
| 0 | 0.12 | 0 | 0.5 | 0% | 100% | 0% | 0% |
| 0 | 0.12 | 0 | 1 | 0% | 100% | 0% | 0% |
| 0 | 0.12 | 20 | 0.1 | 0% | 100% | 0% | 0% |
| 0 | 0.12 | 20 | 0.25 | 100% | 0% | 0% | 0% |
| 0 | 0.12 | 20 | 0.5 | 100% | 0% | 0% | 0% |
| 0 | 0.12 | 20 | 1 | 100% | 0% | 0% | 0% |
| 0 | 0.3 | 0 | 0.1 | 0% | 63% | 0% | 37% |
| 0 | 0.3 | 0 | 0.25 | 0% | 100% | 0% | 0% |
| 0 | 0.3 | 0 | 0.5 | 0% | 100% | 0% | 0% |
| 0 | 0.3 | 0 | 1 | 0% | 33% | 67% | 0% |
| 0 | 0.3 | 20 | 0.1 | 0% | 100% | 0% | 0% |
| 0 | 0.3 | 20 | 0.25 | 100% | 0% | 0% | 0% |
| 0 | 0.3 | 20 | 0.5 | 100% | 0% | 0% | 0% |
| 0 | 0.3 | 20 | 1 | 100% | 0% | 0% | 0% |
| 60 | 0.05 | 0 | 0.1 | 0% | 100% | 0% | 0% |
| 60 | 0.05 | 0 | 0.25 | 100% | 0% | 0% | 0% |
| 60 | 0.05 | 0 | 0.5 | 100% | 0% | 0% | 0% |
| 60 | 0.05 | 0 | 1 | 100% | 0% | 0% | 0% |
| 60 | 0.05 | 20 | 0.1 | 0% | 100% | 0% | 0% |
| 60 | 0.05 | 20 | 0.25 | 100% | 0% | 0% | 0% |
| 60 | 0.05 | 20 | 0.5 | 100% | 0% | 0% | 0% |
| 60 | 0.05 | 20 | 1 | 100% | 0% | 0% | 0% |
| 60 | 0.12 | 0 | 0.1 | 0% | 100% | 0% | 0% |
| 60 | 0.12 | 0 | 0.25 | 0% | 100% | 0% | 0% |
| 60 | 0.12 | 0 | 0.5 | 0% | 100% | 0% | 0% |
| 60 | 0.12 | 0 | 1 | 0% | 100% | 0% | 0% |
| 60 | 0.12 | 20 | 0.1 | 0% | 100% | 0% | 0% |
| 60 | 0.12 | 20 | 0.25 | 0% | 100% | 0% | 0% |
| 60 | 0.12 | 20 | 0.5 | 0% | 100% | 0% | 0% |
| 60 | 0.12 | 20 | 1 | 0% | 100% | 0% | 0% |
| 60 | 0.3 | 0 | 0.1 | 0% | 63% | 0% | 37% |
| 60 | 0.3 | 0 | 0.25 | 0% | 100% | 0% | 0% |
| 60 | 0.3 | 0 | 0.5 | 0% | 100% | 0% | 0% |
| 60 | 0.3 | 0 | 1 | 0% | 33% | 67% | 0% |
| 60 | 0.3 | 20 | 0.1 | 0% | 63% | 0% | 37% |
| 60 | 0.3 | 20 | 0.25 | 0% | 100% | 0% | 0% |
| 60 | 0.3 | 20 | 0.5 | 0% | 100% | 0% | 0% |
| 60 | 0.3 | 20 | 1 | 0% | 33% | 67% | 0% |

## Where the method differs from the first proposal

Simulation without any sex chromosome showed that the proposed estimator reported sex-linkage. The fitted f absorbs about half of the variance between two pools, so the over-dispersion came out too small and the sex-linked types absorbed the excess. The beta-binomial approximation added false positives for small pools. Both were replaced.

| N (not given) | depth | first proposal, no sex chromosome simulated | implemented |
|----|----|----|----|
| 20 | 50 | XY, π̂ = 0.064 | no sex chromosome |
| 10 | 50 | ZW, π̂ = 0.19 | no sex chromosome |
| 10 | 20 | ZW, π̂ = 0.10 | no sex chromosome |
| 5 | 100 | XY, π̂ = 0.03 (even with the new φ estimate, beta-binomial) | no sex chromosome (exact sum) |

These "first proposal" values were recorded during development on 10,000 sites; the replaced code is not kept, so the page cannot recompute them. Two other changes: the threshold default is 0.5 rather than 0.8 (calibrated above), and the integrated posterior uses joint classes rather than a decision table.

## Limits

- **ρ is biased upwards**, up to 1 when sites carry little information: Y-polymorphic sites with rare alleles look autosomal. Do not read ρ as an estimate of Y diversity.
- **π is underestimated when sex-linked sites are a large share** of all sites, or are scattered, because they inflate the over-dispersion estimate (see the sweeps).
- **Do not rely on `--estimate-error`**: in the sweeps it fits e ≈ 0.023 when the true value is 0.001. Keep the error fixed.
- **Small pools have little power**: with N = 5, fewer than two thirds of fully gametologous windows reach 0.5, and π is overestimated at depth 10.
- Haploid, paralog and hemizygous sites look autosomal in allele frequencies.
- Both pools must come from one population; every library difference is confounded with sex.
- The depth model assumes most windows are autosomal; with `--region` it is unreliable.
- **Mismapping with high mapping quality** is removed by no filter and can still give a wrong call (see the mismapping results).
- **Sex-limited sequence below 0.2** of the median depth in the pool that has it is left as `outlier`.
- The depth EM may stop before the maximum likelihood (section 8).
- **Not tested:** linkage (coalescent simulations), mapping bias on SNPs, mis-sexed individuals, unequal DNA contributions, and any real dataset with a known sex-determining region.

The equations and the full discussion are in `modelling_sex_linked_sites.md`.
