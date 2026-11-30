# Modelling sex-linked sites in pool-seq data (SDpop adapted to pyPSASS)

Materials & Methods. Status: **implemented** (`src/pypsass/sexmodel.py`, `depthmodel.py`, `sexrun.py`, `simulate.py`). Four things differ from the first proposal, each marked **changed from the proposal**: the default likelihood and the over-dispersion estimate (both gave false positives in simulation), the posterior threshold (calibrated by simulation), and the integrated posterior (a design choice). An illustrated version with the simulation results is in `docs/sex_model.html`.

This document adapts the hierarchical probabilistic model of SDpop (Käfer, Lartillot, Marais & Picard 2021, *Genetics* 218: iyab053) to the data pyPSASS works with: **one pool of females and one pool of males**, summarised as per-pool allele read counts.

The summary of SDpop in section 1 is based on the abstract and on Supplementary File S1 ("Full description of the model") and File S2 ("Recommendations for the use of SDpop") from the GSA figshare record 13704310. Equation numbers "S1-Eq. n" refer to File S1.

---

## 0. Rationale

SDpop infers sex-linkage from the genotypes of individuals of known sex sampled in a panmictic population.
- **Signal.** Recombination suppression between X and Y (or Z and W) makes allele frequencies differ between the gametologous copies. The heterogametic sex then carries an excess of heterozygotes, and allele frequencies differ between the sexes.
- **Model.** Each SNP is a mixture of *segregation types*: autosomal, haploid, paralog, X-/Z-hemizygous, and XY/ZW gametologous. The model fits the genome-wide proportions of these types, a genotyping error rate, and the relative amount of X vs Y polymorphism by EM. It compares XY, ZW and no-sex-chromosome models by BIC, and reports site-wise and contig-wise posterior probabilities.

pyPSASS currently detects sex-linkage with fixed frequency bands:
- **Sex-specific SNPs.** A SNP is sex-specific when it is "heterozygous-like" (`freq_het ± range_het`) in one pool and "homozygous-like" (`freq_hom ± range_hom`) in the other (`site_stats`, `src/pypsass/analysis.py`).
- **Other statistics.** Window Fst, depth ratios, and a heuristic `sex_linkage_score` (`add_sex_linkage_score`, `analysis.py`).

These bands do not account for read depth, pool size, sequencing error, or X/Y copies that are polymorphic rather than fixed. Transposing SDpop to pools would give pyPSASS:
1. a likelihood-based posterior probability of sex-linkage for each site and window, in place of hard thresholds;
2. a formal genome-wide test of XY vs ZW vs no sex chromosomes;
3. estimates of allele frequencies on each gametolog, and from them X–Y (Z–W) divergence. Divergence is useful for identifying evolutionary strata.

---

## 1. The original SDpop model (individual genotypes)

### 1.1 Data and segregation types
- **Data.** For each biallelic site $t$ (alleles named $a$ and $b$ at random), the data are the counts $N_{gh}$ of individuals of sex $h\in\{♀,♂\}$ with observed genotype $g\in\{aa,ab,bb\}$.
- **Segregation types.** Seven types $S_j$: 1 autosomal, 2 haploid, 3 paralog, 4 X-hemizygous, 5 XY gametologous, 6 Z-hemizygous, 7 ZW gametologous.
- **Subtypes.** Some types have subtypes $A_l$:
  - Paralog has 2 subtypes, depending on which allele is fixed in one copy.
  - XY and ZW have 4 subtypes each:
    - $l=1$: X (Z) polymorphic, Y (W) fixed for $a$;
    - $l=2$: X (Z) polymorphic, Y (W) fixed for $b$;
    - $l=3$: Y (W) polymorphic, X (Z) fixed for $a$;
    - $l=4$: Y (W) polymorphic, X (Z) fixed for $b$.

### 1.2 Genotype probabilities and error
- **True-genotype probabilities.** Under $(S_j, A_l)$, the true-genotype probabilities $P_{g'hjl}$ follow population-genetic expectations (Hardy–Weinberg, or haploidy, per sex and copy). They are computed from a **plug-in allele frequency** $\hat f_{jl}$.
  - $\hat f_{jl}$ is a closed-form count of alleles on the relevant chromosome copy. Example for X-polymorphic XY sites: $\hat f_{5,1} = (2N_{bb♀}+N_{ab♀}+N_{ab♂}) / (2(N_{aa♀}+N_{ab♀}+N_{bb♀}) + N_{aa♂}+N_{ab♂})$.
  - Counts expected to be 0 under a type are added to the numerator and denominator, which avoids division by zero.
- **Genotyping errors.** A matrix $Q$ with $q_{gg'} = e$ for $g\neq g'$ and $1-2e$ on the diagonal. The expected observed-genotype frequencies are $\tilde P_{ghjl} = \sum_{g'} P_{g'hjl}\, q_{gg'}$.

### 1.3 Site likelihood

$$
M_{jl} = \prod_{g,h} \tilde P_{ghjl}^{\,N_{gh}} \qquad\text{(S1-Eq. 1)},\qquad
B_j = \sum_l \alpha_{jl} M_{jl} \qquad\text{(S1-Eq. 2)}
$$

- The type prior is $S\sim\mathcal M(1,\boldsymbol\pi)$.
- The subtype prior is $A_j\mid S_j\sim \mathcal M(1,\boldsymbol\alpha_j)$:
  - for paralogs, $\boldsymbol\alpha_3=(\tfrac12,\tfrac12)$;
  - for XY and ZW, $\boldsymbol\alpha=(\tfrac\rho2,\tfrac\rho2,\tfrac{1-\rho}2,\tfrac{1-\rho}2)$, where $\rho$ is the share of gametologous sites polymorphic on X (Z).

### 1.4 Fitting by EM
- **E-step.** $\hat S_j^t = \pi_j B_j^t / \sum_{j'} \pi_{j'} B_{j'}^t$ (S1-Eq. 3). $\hat A_{lj}^t = \alpha_{jl} M_{jl}^t / \sum_{l'} \alpha_{jl'} M_{jl'}^t$. The true-genotype posteriors follow from $P_{g'hjl}q_{gg'}$.
- **M-step.**
  - $\hat\pi_j = \sum_t \hat S_j^t / T$.
  - $\hat\rho = \sum_t \hat S_j^t(\hat A_{1j}^t+\hat A_{2j}^t)/\sum_t \hat S_j^t$. S1 writes the index of the gametologous type as 3; this is a typo.
  - $\hat e = \sum_{g\neq g'}\hat U_{gg'} / (2\sum_{gg'}\hat U_{gg'})$, where $\hat U$ is the expected count of each (observed, true) genotype pair.
- **Convergence.** The fit stops when the largest relative change of all parameters except $e$ stays below $10^{-4}$ for 10 iterations.
- **Log-likelihood.** $\log P(\mathbf{OG}) = \sum_t \log \sum_{jl} \pi_j\alpha_{jl}M_{jl}^t$.

### 1.5 Model choice
- Three models are compared: no sex chromosomes, XY and ZW.
- Free parameters: $J-1$ proportions $\pi$, one $\rho$ per gametologous type, and $e$.
- S1 writes $\mathrm{BIC}=\log P(\mathbf{OG};\hat\theta)-\tfrac12\log(T)\,\xi$ and says "lowest BIC is best". These two statements are inconsistent. Here we use the standard $\mathrm{BIC} = -2\log L + \xi\log T$, where lowest is best.

### 1.6 Posteriors used for inference
- **Sites.** Use posteriors *without* the genome-wide prior, $\hat S_j^t = B_j^t/\sum_{j'}B_{j'}^t$ (S1-Eq. 4). A rare type such as $\pi_{XY}\approx 10^{-3}$ would otherwise need a likelihood 1000× higher to reach a comparable posterior.
- **Contigs or windows.** Use the normalised **geometric mean** of the site likelihoods:

$$
\hat S_{Nj}^{k} = \frac{\exp\big(\tfrac{1}{T_k}\sum_t \log B_j^{kt}\big)}{\sum_{j'} \exp\big(\tfrac{1}{T_k}\sum_t \log B_{j'}^{kt}\big)} \qquad\text{(S1-Eq. 5)}
$$

  - The geometric mean avoids treating linked sites as independent, which would inflate contrasts. It also gives more weight to informative sites.
  - S1 also defines a prior-weighted variant (S1-Eq. 6) and an arithmetic mean of the site posteriors (S1-Eq. 7). The authors recommend Eq. 4 for sites and Eq. 5 for contigs.

### 1.7 Population-genetic predictions
- **Per-copy allele frequencies.** From the subtype posteriors, the allele frequency on each copy is $\hat f_X,\hat f_Y$ (or $\hat f_Z,\hat f_W$).
- **Diversity.** $d_v = \tau^{-1}\sum_t 2\hat f_v(1-\hat f_v)$.
- **Divergence.** $D_{XY} = \tau^{-1}\sum_t [\hat f_X(1-\hat f_Y)+\hat f_Y(1-\hat f_X)]$, where $\tau$ is the total contig length, monomorphic sites included.

### 1.8 Recommendations (File S2), retained here
- Samples come from a single panmictic population. Check this with a PCA or clustering.
- When the sex-chromosome system is known, map to the homogametic-sex reference.
- Do **not** pre-filter paralogs.
- Aggregate over contigs or windows rather than relying on single sites.
- Cross-check against independent signals: heterozygosity, and lower coverage of hemizygous regions in the heterogametic sex.
- A high share of "haploid" or "paralog" sites points to population structure, mapping bias, or polyploidy.

---

## 2. Data and notation in pyPSASS

| Symbol | Meaning | pyPSASS source |
|---|---|---|
| $h\in\{F,M\}$ | female, male pool | `--female-sample`, `--male-sample` |
| $n_h^t$ | read depth of pool $h$ at site $t$ (sum of the two modelled alleles) | VCF `AD` → `ContigCounts.female/male` (`src/pypsass/counts.py`) |
| $k_h^t$ | reads carrying allele $b$ in pool $h$ | idem |
| $\hat p_h^t = k_h^t/n_h^t$ | observed pool frequency of $b$ | `pf`, `pm` in `site_stats` |
| $N_h$ | number of diploid individuals in pool $h$ (optional) | `--pool-size-female`, `--pool-size-male` |
| $e$ | per-read allele error rate | `--sequencing-error` |
| $r_h^w$ | relative depth of window $w$ | `rel_depth_female`, `rel_depth_male` (`add_relative_depth`, `analysis.py`) |

### 2.1 Sites entering the model
1. **SNP records only.** Use the records `read_vcf_counts` keeps (SNPs only; `src/pypsass/vcf.py`) with `AD` depth $\ge$ `min_depth` in both pools (`model_sites`, `src/pypsass/sexmodel.py`).
2. **Biallelic reduction.** At multiallelic sites, keep the two alleles with the most reads summed over both pools and discard reads of the other alleles. Allele $a$ is the more frequent allele over both pools combined. This orientation is arbitrary, as in SDpop, and is absorbed by the symmetric subtypes.
3. **Minimum minor-allele support.** Require $\min(k_F+k_M,\; n_F+n_M-k_F-k_M)\ge m$, with $m=2$ by default. This removes sites that look polymorphic only because of a single error read. Monomorphic sites carry no information on the type, but they enter the denominators $\tau$ of section 6.3.
4. **Optional masking.** Apply `--mask` and `--region` exactly as for the other statistics.

### 2.2 Pool sizes
- The model is defined for known $N_h$. When pool sizes are unknown, an **effective** pool size is estimated from the data (section 3.3).
- Known pool sizes are strongly recommended. They control how much female and male frequencies are expected to differ by chance at autosomal sites.

---

## 3. A segregation model for two pools

### 3.1 What pools can and cannot identify
- A pool records the *allele* composition of its chromosomes, not *genotypes*. SDpop types that differ only in genotype structure therefore have the same expected pool frequencies as autosomal sites:
  - **Haploid** (type 2): $p_F=p_M=f$.
  - **Paralog** (type 3): both sexes have expected frequency $f/2$ of the non-fixed allele. This looks like an autosomal site with $f\le 0.5$.
  - **X-hemizygous** (type 4): females carry 2 X and males 1 X, so $p_F=p_M=f_X$. **Z-hemizygous** (type 6) is the same with the sexes swapped. Only the sampling variance differs, because the hemizygous pool holds $N_h$ chromosomes instead of $2N_h$. This is too weak a signal to be identifiable in practice.
- These types are therefore **not** included in the frequency model.
- Hemizygous, sex-limited (Y- or W-specific) and duplicated regions are detected from **coverage** (section 7), which is the independent signal S2 recommends for cross-validation.
- The frequency model keeps three types: $S\in\{\text{A (autosomal)},\ \text{XY},\ \text{ZW}\}$, with the four SDpop subtypes for each of XY and ZW.

### 3.2 Expected pool composition for each (sub)type
- **Notation.** $c_h$ is the number of chromosomes carrying $b$ among the $C_h=2N_h$ chromosomes of pool $h$, and $\mu_h = E[c_h/C_h]$. The parameter $f$ is defined as in S1.
  - **Chromosome counts.** In an XY system, the female pool holds $2N_F$ X; the male pool holds $N_M$ X and $N_M$ Y. In a ZW system, the male pool holds $2N_M$ Z; the female pool holds $N_F$ Z and $N_F$ W.

**Autosomal**, $j=\mathrm A$:
$c_F\sim\mathrm{Bin}(2N_F,f)$, $c_M\sim\mathrm{Bin}(2N_M,f)$, so $\mu_F=\mu_M=f$.

**XY gametologous**, $j=\mathrm{XY}$:

| $l$ | Definition (S1) | $c_F$ | $c_M$ | $\mu_F$ | $\mu_M$ |
|---|---|---|---|---|---|
| 1 | X polymorphic, $f$ = freq. of $b$ on X; Y fixed $a$ | $\mathrm{Bin}(2N_F,f)$ | $\mathrm{Bin}(N_M,f)$ | $f$ | $f/2$ |
| 2 | X polymorphic, $f$ = freq. of $a$ on X; Y fixed $b$ | $\mathrm{Bin}(2N_F,1-f)$ | $N_M+\mathrm{Bin}(N_M,1-f)$ | $1-f$ | $1-f/2$ |
| 3 | Y polymorphic, $f$ = freq. of $b$ on Y; X fixed $a$ | $0$ | $\mathrm{Bin}(N_M,f)$ | $0$ | $f/2$ |
| 4 | Y polymorphic, $f$ = freq. of $a$ on Y; X fixed $b$ | $2N_F$ | $N_M+\mathrm{Bin}(N_M,1-f)$ | $1$ | $1-f/2$ |

**ZW gametologous**, $j=\mathrm{ZW}$: the same table with the sexes swapped (Z for X, W for Y, F↔M).

| $l$ | Definition | $\mu_F$ | $\mu_M$ |
|---|---|---|---|
| 1 | Z polymorphic ($b$), W fixed $a$ | $f/2$ | $f$ |
| 2 | Z polymorphic ($a$), W fixed $b$ | $1-f/2$ | $1-f$ |
| 3 | W polymorphic ($b$), Z fixed $a$ | $f/2$ | $0$ |
| 4 | W polymorphic ($a$), Z fixed $b$ | $1-f/2$ | $1$ |

**Link to the current pyPSASS statistics.**
- A PSASS "male-specific SNP" ($p_F\approx 0$ or $1$, $p_M\approx 0.5$) is XY subtype 3 or 4 with $f\approx 1$. A "female-specific SNP" is ZW subtype 3 or 4.
- The model generalises the `freq_het`/`freq_hom` bands in three ways:
  - it allows Y (W) polymorphism ($0<f<1$) and X (Z) polymorphism (subtypes 1–2);
  - it weighs each site by its depth;
  - it tolerates sequencing errors.

### 3.3 Read-sampling likelihood
Pool-seq has two sampling steps: chromosomes into the pool, then reads from the pool. Errors are modelled as symmetric allele miscalls between $a$ and $b$ at rate $e$. This replaces SDpop's genotype error matrix $Q$. A read from a chromosome carrying $b$ is reported as $b$ with probability $1-e$, and one carrying $a$ with probability $e$, so

$$
\lambda(x) = e + x(1-2e), \qquad x = c_h/C_h .
$$

**(a) Exact compound likelihood (known $N_h$).**

$$
P(k_h\mid n_h, j,l) = \sum_{c=0}^{C_h} P(c_h=c\mid j,l,\hat f_{jl})\ \mathrm{Bin}\big(k_h;\ n_h,\ \lambda(c/C_h)\big).
$$

- $P(c_h\mid j,l)$ is the binomial, the shifted binomial or the point mass given in the table above.
- The cost per site and subtype is $O(N_h)$, which is affordable for typical pools ($N\le 100$).

**Changed from the proposal.** (a) is the default for pools of up to 200 individuals (`--sex-likelihood auto`). The approximation (b) was proposed as the default, but on simulated data **without any sex chromosome** it preferred an XY or ZW model for pools of 5 individuals at depth 50 and 100, and of 10 individuals at depth 100. The exact sum selected no sex chromosome in all these cases.

**(b) Beta-binomial approximation (`--sex-likelihood betabinomial`; the default above 200 individuals).** Match the first two moments of the pool frequency:

$$
k_h \sim \mathrm{BetaBin}\big(n_h;\ \bar\lambda_h,\ \varphi_h\big),\qquad
\bar\lambda_h = \lambda(\mu_h),\qquad
\varphi_h = \min\!\Big(\frac{(1-2e)^2\,V_h}{\bar\lambda_h(1-\bar\lambda_h)} + \varphi_0,\ 1-\epsilon\Big).
$$

- $\varphi$ is the intra-class correlation: $\mathrm{Var}(k)=n\bar\lambda(1-\bar\lambda)[1+(n-1)\varphi]$.
- $V_h = \mathrm{Var}(c_h/C_h)$ is the variance of the pool frequency:

  | Type and subtype | $V_F$ | $V_M$ |
  |---|---|---|
  | Autosomal | $f(1-f)/(2N_F)$ | $f(1-f)/(2N_M)$ |
  | XY, $l=1,2$ | $f(1-f)/(2N_F)$ | $f(1-f)/(4N_M)$ |
  | XY, $l=3,4$ | $0$ | $f(1-f)/(4N_M)$ |
  | ZW | mirror of XY | mirror of XY |

- $\varphi_0\ge 0$ is extra over-dispersion. It absorbs unequal DNA contributions of individuals, PCR duplicates and library effects (Gautier et al. 2013; Spitzer et al. 2020). It is estimated before the EM (below). In (a) it applies to the read sampling given $c$.

**Over-dispersion (changed from the proposal).** The proposal estimated $\varphi_0$ in the EM and, without pool sizes, set $V_h=0$ so that $\varphi_0$ carried all the excess variance. This reported sex-linkage on autosomal data: for $N\le 20$, XY or ZW was selected with $\hat\pi$ up to 18 %. The cause is that $\hat f$ is fitted per site from only two pools, so it absorbs about half of the variance (a Neyman–Scott bias), and the sex-linked types then take up the rest. Instead, the **total** intra-class correlation of a pool is estimated from the frequency differences, assuming autosomal sites:

$$
E\big[(\hat p_F-\hat p_M)^2\big] = H\,\big[c+\varphi\,(2-c)\big],\qquad
c=\frac1{n_F}+\frac1{n_M},\qquad
\hat H=\tfrac12\big[\hat p_F(1-\hat p_M)+\hat p_M(1-\hat p_F)\big].
$$

- $\hat\varphi$ is the median, over blocks of 200 consecutive sites, of $\sum[(\hat p_F-\hat p_M)^2-\hat Hc]/\sum \hat H(2-c)$, divided by $(1-2e)^2$. The median keeps sex-linked regions, a minority of a genome, from inflating it.
- **Unknown $N_h$:** effective size $N=\mathrm{round}[1/(2\hat\varphi)]$ for each pool, then the known-$N$ likelihood with $\varphi_0=0$.
- **Known $N_h$:** $\varphi_0=\max\big(0,\ \hat\varphi-\tfrac12[1/(2N_F)+1/(2N_M)]\big)$.
- `--overdispersion x` fixes $\varphi_0=x$ instead.
- The same value is used by all four models.
- For fixed configurations ($V_h=0$, $\varphi_0=0$) the likelihood reduces to the plain binomial $\mathrm{Bin}(k_h;n_h,\lambda(\mu_h))$.

**Site likelihood.** Given the type, the two pools are independent:

$$
M_{jl}^t = P(k_F^t\mid n_F^t,j,l)\;P(k_M^t\mid n_M^t,j,l),\qquad
B_j^t = \sum_l \alpha_{jl}M_{jl}^t,\qquad B_{\mathrm A}^t = M_{\mathrm A}^t .
$$

$\boldsymbol\alpha_{\mathrm{XY}} = (\rho_{XY}/2,\rho_{XY}/2,(1-\rho_{XY})/2,(1-\rho_{XY})/2)$, and the same holds for ZW, as in SDpop.

### 3.4 Plug-in allele frequencies
Following SDpop, $f$ is not a free parameter. It is set for each site and subtype by a closed-form estimator that pools all copies of the relevant chromosome.

- **Effective number of copies.** Each pool contributes information in proportion to its effective number of independently sampled copies. For a pool holding $C$ copies of the chromosome, sequenced at $n'$ reads from that chromosome:

$$
w(C,n') = \frac{C\,n'}{C+n'-1}\quad(\text{known }C),\qquad w = n'\quad(\text{unknown }C).
$$

  This is the expected number of distinct chromosomes sampled by $n'$ reads (Ferretti et al. 2013).
- **Weights per pool.**
  - In the female pool of an XY system, all reads come from X: $w_F = w(2N_F, n_F)$.
  - In the male pool, half the reads come from X: $w_M^{X} = w(N_M, n_M/2)$.
  - For Y: $w_M^{Y} = w(N_M, n_M/2)$.

**Estimators.** Write $\bar p_h = 1-\hat p_h$.

| Type | $\hat f$ |
|---|---|
| A | $(w(2N_F,n_F)\,\hat p_F + w(2N_M,n_M)\,\hat p_M)\,/\,(w(2N_F,n_F)+w(2N_M,n_M))$ |
| XY, $l=1$ | $(w_F\,\hat p_F + w_M^X\,2\hat p_M)/(w_F+w_M^X)$ |
| XY, $l=2$ | $(w_F\,\bar p_F + w_M^X\,2\bar p_M)/(w_F+w_M^X)$ |
| XY, $l=3$ | $2\hat p_M$ |
| XY, $l=4$ | $2\bar p_M$ |
| ZW | the same with F↔M |

- Before computing $\hat f$, correct the observed frequencies for error: $\hat p_h \leftarrow (\hat p_h - e)/(1-2e)$. Then clip every $\hat f$ to $[0,1]$.
- These estimators are the pool analogues of S1. For example, XY $l=1$ in S1 counts the $b$ alleles on the X of females, plus the heterozygous males, over $2N_♀ + N_♂$ X copies.
- **Variant.** Per-site maximum likelihood of $f$: a 1-D bounded optimisation of $M_{jl}$. It costs more and is not expected to change the classification.
- **Fair comparison.** Each subtype, like the autosomal type, gets exactly one adjusted frequency, so the likelihoods remain comparable across types.

### 3.5 Overview of all cases: expectations and treatment

![Expected pool signal for each segregation case](figures/modelling_sex_linked_cases.svg)

**Figure 1. Theoretical expectations for every segregation case.**

**(A) Expected frequency of allele $b$ in the female pool ($x$) and the male pool ($y$).** Each line traces a case as $f$ goes from 0 to 1; $f$ is defined per subtype as in section 3.2.
- **Autosomal sites** lie on the diagonal. Haploid, paralog (on $[0,0.5]$ or $[0.5,1]$) and X- or Z-hemizygous sites lie on the same diagonal, which is why pools cannot identify them.
- **XY gametologous subtypes** (blue) lie *below or beside* the diagonal, with the male pool pulled towards 0.5. **ZW subtypes** (orange) are their mirror image.
- **Dots** mark fixed X–Y (Z–W) differences ($f = 1$). This is the only part of the plane that the current PSASS bands target (shaded boxes):
  - XY3 and XY4 enter the band when $f \ge 0.7$;
  - XY1 and XY2 enter it only when $f \ge 0.95$.
- **Reading the plane.** In the model, a site's observed $(\hat p_F,\hat p_M)$ is compared with every line. The comparison uses the read-sampling and pool-sampling noise of section 3.3, which is larger at low depth and in small pools.

**(B) Expected relative depth (female, male) of the classes in the depth model** (section 7). This assumes a reference built from the homogametic sex. For sex-limited sequence the depth model uses a region rather than the point drawn (section 7).

The figure is a standalone SVG with light and dark styles, generated by a small dependency-free script; it is not part of pyPSASS.

**Table 1. All cases, their theoretical expectations, and how SDpop and the proposed pyPSASS model treat them.**

**Notation.** $f$ follows section 3.2. "PSASS" is the current threshold rule (`freq_het` 0.5 ± 0.15, `freq_hom` 1 ± 0.05, `min_depth` in both pools). Relative depth assumes a homogametic-sex reference.

| Case | SDpop type | Expected genotypes ♀ / ♂ (SDpop data) | Expected pool freq. of $b$ $(p_F,\ p_M)$ | Expected relative depth $(r_F,\ r_M)$ | SDpop treatment | Proposed pyPSASS model | Current PSASS counts |
|---|---|---|---|---|---|---|---|
| **Autosomal** | 1 | HWE, same $f$ in both sexes | $(f,\ f)$ | $(1,\ 1)$ | Type 1 (null) | Type A (null) | Not counted; false positives only from sampling noise at low depth |
| **Haploid / monoallelic** | 2 | $aa$ or $bb$ only (no $ab$), both sexes | $(f,\ f)$ | $(1,\ 1)$ | Type 2; a high share signals structure, mapping bias or monoallelic expression | **Not identifiable**, absorbed by A | Not counted |
| **Paralog**, $a$ fixed in one copy | 3 ($l=1$) | $aa$ or "$ab$" only, both sexes | $(f/2,\ f/2)$ | $(2,\ 2)$ if the copies collapse | Type 3, kept separate from gametology | Frequencies: absorbed by A. Depth: *duplicated* | Not counted |
| **Paralog**, $b$ fixed in one copy | 3 ($l=2$) | "$ab$" or $bb$ only, both sexes | $(1-f/2,\ 1-f/2)$ | $(2,\ 2)$ | Type 3 | As above | Not counted |
| **X-hemizygous** (Y lost or unmappable) | 4 | ♀ HWE; ♂ $aa$ or $bb$ (no $ab$) | $(f,\ f)$; the ♂ pool holds $N_M$ copies, not $2N_M$ | $(1,\ 0.5)$ | Type 4 | Frequencies: absorbed by A (only the variance differs). Depth: *X-hemizygous* | Not counted |
| **XY1**: X polymorphic, Y fixed $a$ | 5 ($l=1$) | ♀ HWE on X; ♂ $aa$ or $ab$ (no $bb$) | $(f,\ f/2)$ | $(1,\ 1)$ if Y reads map | Type 5, subtype weight $\rho/2$ | XY, subtype 1 | Male-specific only if $f \ge 0.95$ |
| **XY2**: X polymorphic, Y fixed $b$ | 5 ($l=2$) | ♀ HWE on X; ♂ $ab$ or $bb$ (no $aa$) | $(1-f,\ 1-f/2)$ | $(1,\ 1)$ | Type 5, $\rho/2$ | XY, subtype 2 | Male-specific only if $f \ge 0.95$ |
| **XY3**: Y polymorphic, X fixed $a$ | 5 ($l=3$) | ♀ all $aa$; ♂ $aa$ or $ab$ ($ab$ at freq. $f$) | $(0,\ f/2)$ | $(1,\ 1)$ | Type 5, $(1-\rho)/2$; at $f=1$ all males are $ab$, the strongest signal | XY, subtype 3 | Male-specific if $f \ge 0.7$ |
| **XY4**: Y polymorphic, X fixed $b$ | 5 ($l=4$) | ♀ all $bb$; ♂ $ab$ or $bb$ | $(1,\ 1-f/2)$ | $(1,\ 1)$ | Type 5, $(1-\rho)/2$ | XY, subtype 4 | Male-specific if $f \ge 0.7$ |
| **Y-specific** sequence in the reference | – | ♀ not genotyped (no reads); ♂ Y alleles only | $(\text{NA},\ f_Y)$ | $(0,\ 0.5)$ | No female data, so no sex contrast. Fits like haploid or uninformative | Excluded from the frequency model (♀ below `min_depth`). Depth: *Y-specific* | Excluded (`min_depth`) |
| **Z-hemizygous** (W lost or unmappable) | 6 | ♂ HWE; ♀ $aa$ or $bb$ (no $ab$) | $(f,\ f)$; the ♀ pool holds $N_F$ copies | $(0.5,\ 1)$ | Type 6 | Frequencies: absorbed by A. Depth: *Z-hemizygous* | Not counted |
| **ZW1**: Z polymorphic, W fixed $a$ | 7 ($l=1$) | ♂ HWE on Z; ♀ $aa$ or $ab$ | $(f/2,\ f)$ | $(1,\ 1)$ | Type 7, $\rho/2$ | ZW, subtype 1 | Female-specific only if $f \ge 0.95$ |
| **ZW2**: Z polymorphic, W fixed $b$ | 7 ($l=2$) | ♂ HWE on Z; ♀ $ab$ or $bb$ | $(1-f/2,\ 1-f)$ | $(1,\ 1)$ | Type 7, $\rho/2$ | ZW, subtype 2 | Female-specific only if $f \ge 0.95$ |
| **ZW3**: W polymorphic, Z fixed $a$ | 7 ($l=3$) | ♂ all $aa$; ♀ $aa$ or $ab$ | $(f/2,\ 0)$ | $(1,\ 1)$ | Type 7, $(1-\rho)/2$ | ZW, subtype 3 | Female-specific if $f \ge 0.7$ |
| **ZW4**: W polymorphic, Z fixed $b$ | 7 ($l=4$) | ♂ all $bb$; ♀ $ab$ or $bb$ | $(1-f/2,\ 1)$ | $(1,\ 1)$ | Type 7, $(1-\rho)/2$ | ZW, subtype 4 | Female-specific if $f \ge 0.7$ |
| **W-specific** sequence in the reference | – | ♂ not genotyped; ♀ W alleles only | $(f_W,\ \text{NA})$ | $(0.5,\ 0)$ | No sex contrast | Excluded from the frequency model. Depth: *W-specific* | Excluded (`min_depth`) |
| **Partially diverged Y** (some Y reads fail to map) | – | ♂ deficit of $ab$; the Y allele under-called | Between XY3/XY4 and A: e.g. $(0,\ <f/2)$ | $(1,\ 0.5\text{–}1)$ | Often typed 1 or 4 | Poor fit to every subtype. Combined call: *XY, partially diverged* (decision table, section 7) | Mostly missed (♂ frequency below 0.35) |

**Main points from Figure 1 and Table 1.**
1. **What SDpop sees that pools cannot.** SDpop's genotype-level signal is a lack of heterozygotes (haploid, hemizygous) or an excess of heterozygotes (paralog, gametolog). With pools, only the position in the frequency plane remains. Every case on the diagonal collapses into one autosomal class.
2. **Gametologous cases stay identifiable** because they move sites off the diagonal. The proposed model scores the whole off-diagonal lines, including X- or Y-polymorphic sites with $f<1$. The current PSASS rule scores only the corners near the fixed-difference dots.
3. **Coverage separates what frequencies cannot.** Hemizygous, sex-specific and duplicated regions differ in depth (panel B). That is why the pyPSASS proposal adds a depth model, which SDpop does not have.

---

## 4. Parameter estimation

**Parameters.**
- Type proportions $\boldsymbol\pi = (\pi_{\mathrm A},\pi_{XY},\pi_{ZW})$.
- $\rho_{XY}$ and $\rho_{ZW}$.
- The error rate $e$ (fixed unless `--estimate-error`).
- The extra over-dispersion $\varphi_0$ is **not** fitted by the EM (section 3.3).

**Fitting** uses EM over all model sites $t=1..T$ of the genome. Sites with the same $(k_F,n_F,k_M,n_M)$ are computed once and weighted. Plug-in frequencies are recomputed only when $e$ changes.

1. **Initialise.** $\pi_{\mathrm A}=0.98$ and the sex-linked proportions share the remainder. $\rho=0.5$. $e$ = `--sequencing-error` (default $10^{-3}$).
2. **E-step.**

$$
\hat S_j^t = \frac{\pi_j B_j^t}{\sum_{j'}\pi_{j'}B_{j'}^t},\qquad
\hat A_{lj}^t = \frac{\alpha_{jl}M_{jl}^t}{B_j^t}.
$$

3. **M-step, closed form** (as in S1):

$$
\hat\pi_j = \frac1T\sum_t \hat S_j^t,\qquad
\hat\rho_j = \frac{\sum_t \hat S_j^t(\hat A_{1j}^t+\hat A_{2j}^t)}{\sum_t \hat S_j^t}\quad (j\in\{XY,ZW\}).
$$

4. **M-step, numerical**, for $e$ only, with `--estimate-error`: maximise the expected complete-data log-likelihood over $e\in[10^{-5},0.05]$ (bounded search, on at most 50,000 distinct sites; $e$ is frozen once it changes by less than 0.1 %). **Experimental:** in simulations $\hat e\approx0.023$ for a true 0.001, because the plug-in $\hat f$ depends on $e$. Keep $e$ fixed.
5. **Monitor.** $\log L=\sum_t\log\sum_{j,l}\pi_j\alpha_{jl}M_{jl}^t$. Stop when the largest relative change of $\boldsymbol\pi,\boldsymbol\rho$ (and $e$; changes of values below $10^{-3}$ are taken relative to $10^{-3}$) has stayed below $10^{-4}$ for 10 consecutive iterations, as in S1, or after 1000 iterations.

All computations are done on log-likelihoods with `logsumexp`.

**Implementation notes.**
- Chunk workers return compact per-site arrays. The models run once in the main process, so results do not depend on `--threads`.

---

## 5. Model selection: XY, ZW or no sex chromosomes

**Models.** Fit the following four models, constraining $\pi$ accordingly:

| Model | Types | Free parameters $\xi$ (plus $e$ and $\varphi_0$ when estimated) |
|---|---|---|
| $\mathcal M_0$ | A | 0 |
| $\mathcal M_{XY}$ | A, XY | 2 ($\pi_{XY}$, $\rho_{XY}$) |
| $\mathcal M_{ZW}$ | A, ZW | 2 ($\pi_{ZW}$, $\rho_{ZW}$) |
| $\mathcal M_{XY+ZW}$ (diagnostic only) | A, XY, ZW | 4 |

**Criterion.** $\mathrm{BIC}_m = -2\log L_m + \xi_m\log T$; the lowest value is preferred. Report $\Delta\mathrm{BIC}$ relative to $\mathcal M_0$.

**Caveats and calibration.**
- **Linked sites inflate the evidence.** Sites are not independent, especially in sex-linked regions, so BIC differences are anti-conservative. Two mitigations:
  - (i) Also compute the BIC on a thinned set of sites, keeping one site per `window_size`, chosen at random.
  - (ii) Calibrate $\Delta\mathrm{BIC}$ by **parametric bootstrap under $\mathcal M_0$**. Simulate $k_F,k_M$ from the fitted autosomal model at the observed depths, refit, and use the resulting $\Delta\mathrm{BIC}$ distribution as the null.
- **No sex-label permutation.** With one pool per sex, the sex labels cannot be permuted, so the bootstrap replaces the permutation tests possible with individual data.
- **Pool-swap sanity check.** Swapping the female and male pools must exchange $\mathcal M_{XY}$ and $\mathcal M_{ZW}$ exactly.
- **Pools sampled from different populations.** If the two pools come from different places, or are structured, $\mathcal M_0$ fits poorly genome-wide. This shows up as large $\varphi_0$, and as many sites assigned to both XY and ZW under $\mathcal M_{XY+ZW}$. This diagnostic replaces SDpop's "many haploid sites" warning.

---

## 6. Site and window posteriors, per-copy frequencies, divergence

### 6.1 Sites
- With `--sex-model auto`, XY and ZW are both reported, each with the $\rho$ of its own fit, even when BIC selects $\mathcal M_0$; `xy` or `zw` report one system. Report the **prior-free** posteriors $\hat S_j^t = B_j^t/\sum_{j'}B_{j'}^t$ (S1-Eq. 4).
- Also report the prior-weighted posteriors (S1-Eq. 3) and the most probable subtype.

### 6.2 Windows
- **Grid.** Windows follow the existing grid (`window_size`, `output_resolution`; `window_frame`, `analysis.py`).
- **Window posterior.** For window $w$ with $T_w$ model sites, use the geometric-mean posterior (S1-Eq. 5):

$$
\hat S_{Nj}^{w} = \frac{\exp\big(\overline{\log B_j}^{\,w}\big)}{\sum_{j'}\exp\big(\overline{\log B_{j'}}^{\,w}\big)},\qquad
\overline{\log B_j}^{\,w} = \frac{1}{T_w}\sum_{t\in w}\log B_j^t .
$$

- **Bayes factor.** A per-window log Bayes factor on the same scale, $\log_{10}\mathrm{BF}^w_{XY:A} = (\overline{\log B_{XY}}^{\,w}-\overline{\log B_{A}}^{\,w})/\ln 10$. It is signed and suitable for Manhattan plots.
- **Minimum sites.** Windows with $T_w <$ `min_model_sites` (default 5) get NA.
- **Classification threshold.** Classify a window as sex-linked when $\hat S^w_{N,XY}$ (or ZW) reaches `--posterior-threshold`, **0.5** by default.
  - **Changed from the proposal (0.8).** Calibrated on simulated windows without sex-linkage (section 9): with 10 sites or more none reached 0.5, and with 5 sites fewer than 1 % did. At 0.8, most sex-linked windows are missed at low depth or with small pools.
  - **Baseline.** Without any signal the three posteriors are near 1/3, not 0, because there is no prior and a window weighs as one site.

### 6.3 Gametolog allele frequencies, diversity and divergence
- **Per-copy frequencies.** For a site, the frequency of $b$ on each copy, conditional on the gametologous type, averages over the subtypes. In the notation of section 3.2 (frequency of $b$, whereas S1 states frequencies of $a$; the two forms are equivalent):

$$
\hat f_X = \hat A_1 f_1 + \hat A_2(1-f_2) + \hat A_4,\qquad
\hat f_Y = \hat A_2 + \hat A_3 f_3 + \hat A_4(1-f_4).
$$

- **Window diversity and divergence:**

$$
d_X^w = \frac{1}{\tau_w}\sum_{t\in w} 2\hat f_X(1-\hat f_X)\,\frac{C_X}{C_X-1},\qquad
d_Y^w = \frac{1}{\tau_w}\sum_{t\in w} 2\hat f_Y(1-\hat f_Y)\,\frac{N_M}{N_M-1},
$$

$$
D_{XY}^w = \frac{1}{\tau_w}\sum_{t\in w}\big[\hat f_X(1-\hat f_Y)+\hat f_Y(1-\hat f_X)\big].
$$

  - $C_X = 2N_F+N_M$ is the number of sampled X copies. The sample-size corrections apply only when $N$ is known; S1 has none, because it uses genotypes.
  - $\tau_w$ is the number of bases in the window that are callable in **both** pools. `n_callable_sites` counts bases callable in *either* pool; the column `n_callable_both` holds this one.
  - A base is callable from **all** its reads, whatever their mapping quality, because the sites in the numerator come from the VCF's `AD`, which pyPSASS does not filter by mapping quality. `--min-map-quality` applies to the depth only. Applying it to $\tau_w$ too inflated $d_X$ and $D_{XY}$ roughly 8- to 10-fold on a repetitive contig of a real dataset.
- **ZW analogue.** $d_Z$, $d_W$, $D_{ZW}$.
- **Use.** These quantities are meaningful for windows classified as gametologous. Along the sex chromosome, $D_{XY}$ and the net divergence $D_{XY}-(d_X+d_Y)/2$ can be used to delineate evolutionary strata.

---

## 7. Coverage model for hemizygous, sex-limited and duplicated regions

The frequency model only sees regions where both gametologs map to the same reference locus. Older strata, where the Y (W) copy is lost or too diverged to map, show up through **depth** instead.

**Data and expectations.**
- **Data.** For each window, the pair $\mathbf y^w = (\log_2 r_F^w,\ \log_2 r_M^w)$. Here $r_h$ is the window depth divided by the genome median (`rel_depth_*`), floored at a small pseudo-value (0.02) so that zero-depth windows stay finite. Depth counts reads of mapping quality `--min-map-quality` (20) or more: reads of paralogs mapped with low quality would otherwise give depth to sequence that a pool does not have. MAPQ, multimapping and callable-base columns still use all reads. The filter also widens the spread of window depth and leaves more windows as outliers where the sequence maps poorly.
- **Expected relative depths per class**, with the reference built from the homogametic sex (S2):

| Class | Female | Male | Interpretation |
|---|---|---|---|
| normal | 1 | 1 | autosome or undiverged PAR; also young gametologs |
| X-hemizygous | 1 | 0.5 | Y copy lost or unmappable |
| Y-specific (male-limited) | < 0.1 | > 0.2, any | Y or male-limited B sequence present in the reference |
| Z-hemizygous | 0.5 | 1 | W copy lost or unmappable |
| W-specific (female-limited) | > 0.2, any | < 0.1 | W or female-limited sequence present in the reference |
| duplicated | $\kappa$ | $\kappa$ | collapsed paralogs/repeats ($\kappa\ge 2$) |
| outlier | – | – | uniform background component, outside the two sex-limited regions |

**Model.**
- A mixture in $\log_2$ space. For the normal, hemizygous and duplicated classes it is Gaussian, with means fixed at the $\log_2$ of the expected pairs and one shared covariance matrix. The two sex-limited classes are uniform over the region of the table, because the copy number of a Y or B chromosome is not known and a few mismapped reads can remain in the other pool. The outlier class is uniform over the rest. The class proportions are free. EM estimates the proportions, the covariance and, optionally, $\kappa$ (kept between 2, a collapsed duplicate, and 6, so that the duplicated class cannot slide onto the normal one).
- A male-limited window shows that the sequence is male-associated. It does not by itself show an XY pair: a male-limited B chromosome gives the same depth.
- **Fit only on non-overlapping windows.** Windows overlap when `output_resolution` < `window_size`, so fit on the non-overlapping windows and then compute posteriors for every window.
- **Fitting details.** The EM starts from proportions of 0.88 for normal and 0.02 for each other class. Proportions are floored at $10^{-3}$, standard deviations at 0.1 and the correlation is kept within $\pm 0.9$. It stops when the log likelihood no longer increases, after at most 500 iterations. Because of these bounds the likelihood need not rise at every step, so the fit may stop short of the maximum (seen on a real dataset).
- **Why regions, and why the background excludes them.** A point expectation $(0, 0.5)$ did not fit male-limited sequence with a few mismapped female reads or another copy number: such windows were called Z-hemizygous. A background covering the regions as well would out-compete a rare sex-limited class.
- **Alternative.** A negative-binomial model on the summed window read counts, which handles low depth better.

**Combining the depth model with the frequency model (changed from the proposal).**
The proposal crossed the two posteriors in a decision table and did not multiply likelihoods. The integrated posterior instead uses **joint window classes**. It assumes that, given the class, the allele ratios of a window and its total depth are independent.

| Joint class | System | Depth class | Frequency term |
|---|---|---|---|
| autosomal | – | normal | A |
| XY young | XY | normal | XY |
| X-hemizygous | XY | X-hemizygous | mean of A and XY |
| Y-specific | XY | Y-specific | mean of A and XY |
| ZW young, Z-hemizygous, W-specific | ZW | mirror | mirror |
| duplicated | – | duplicated | A |
| outlier | – | outlier (uniform) | mean of all |

$$
P(c\mid w)\propto L^{\mathrm{freq}}_c(w)\;L^{\mathrm{depth}}_c(\mathbf y^w),\qquad
P_{XY}(w)=\sum_{c\in XY}P(c\mid w).
$$

- The prior is uniform over classes. $L^{\mathrm{freq}}$ is the geometric-mean site likelihood, so a window weighs as one site.
- With normal depth, $P_{XY}$ equals the frequency posterior. With too few sites, the "young" classes are dropped and depth decides.
- `sex_call` is the most probable class when its system reaches the threshold; otherwise `autosomal` or `uncertain`. A frequency posterior above the threshold with hemizygous depth gives `xy_partially_diverged` (same system) or `conflict` (other system).
- The depth mixture uses its fitted class proportions (floored at $10^{-3}$) for `post_depth_*`; the joint classes do not use them.

**Sex-linkage score.** `sex_linkage_score` (`analysis.py`) is a rank for candidate windows, not a probability: the mean of the positive robust z-scores of $F_{ST}$, $|\log_2$ depth ratio$|$ and the densities of pool-specific SNPs and indels. Its sign is that of male-specific minus female-specific SNPs. When they are equal, depth decides: towards the pool with the sequence where one pool is nearly without reads (the sex-limited regions) or the depths differ more than 4-fold; otherwise the pool with the lower depth is taken as hemizygous. It is positive when neither says anything.

---

## 8. Outputs and parameters

| Option | Default | Meaning |
|---|---|---|
| `--sex-model` | `auto` | `off`, `auto` (fit all four models, select among $\mathcal M_0$, $\mathcal M_{XY}$, $\mathcal M_{ZW}$), `xy`, `zw`, `both` |
| `--sex-likelihood` | `auto` | `exact`, `betabinomial`, or exact up to 200 individuals |
| `--pool-size-female`, `--pool-size-male` | none | number of diploid individuals per pool |
| `--sequencing-error` | 0.001 | $e$ |
| `--estimate-error` | off | fit $e$ |
| `--overdispersion` | `estimate` | $\varphi_0$ |
| `--min-map-quality` | 20 | minimum mapping quality of the reads counted in depth |
| `--min-minor-reads` | 2 | $m$ in section 2.1 |
| `--min-model-sites` | 5 | minimum $T_w$ for window posteriors |
| `--posterior-threshold` | 0.5 | window classification threshold |
| `--bootstrap` | 0 | parametric bootstrap replicates under $\mathcal M_0$ |

**Outputs.**
- `sex_model_sites.tsv`: `contig pos allele_a allele_b k_female n_female k_male n_male f_auto post_auto post_xy post_zw prior_post_auto prior_post_xy prior_post_zw best_subtype f_x f_y f_z f_w`.
- `windows.tsv`: `n_sites_model post_freq_a post_freq_xy post_freq_zw log10_bf_xy log10_bf_zw d_x d_y dxy d_z d_w dzw post_depth_<class> post_depth_xy post_depth_zw post_joint_xy post_joint_zw depth_class sex_call n_callable_both`.
- `summary.json`, block `sex_model`: parameters, BIC and thinned BIC of each model, selected model, over-dispersion, effective pool size, depth mixture, bootstrap.
- Dashboard tracks `posterior_frequency`, `posterior_depth`, `posterior_integrated`; a model table on the Summary sheet; figures `sex_posteriors` and `sex_divergence`.
- When `auto` selects $\mathcal M_0$, `qc_report.txt` and the dashboard say that the window and site posteriors are weak evidence: they only compare the types with each other.

**Not implemented:** the per-site maximum-likelihood variant of $\hat f$, and the negative-binomial depth model.

---

## 9. Validation

### 9.1 How the simulations are generated
**Independent sites** (`pypsass.simulate.simulate_sites`):
1. Draw the type and subtype of each of $T=20{,}000$ sites from $\boldsymbol\pi$ and $\rho$. Sex-linked sites form one stretch, as on a chromosome.
2. Draw the population frequency $f\sim\mathrm{Beta}(0.1,0.1)$, truncated away from loss in a sample of the pools' size.
3. Draw the chromosomes carrying $b$ in each pool (table of section 3.2).
4. Draw read depths from a negative binomial (shape 10) with the given mean.
5. Draw reads with errors, and over-dispersion $\varphi_0$ if any.
6. Keep sites as pyPSASS would: 10 reads per pool, 2 minor reads.

**A synthetic genome** (`pypsass.simulate.simulate_genome`) is written as a VCF and two BAM files and analysed by the full pipeline: an autosome and a sex chromosome made of a pseudo-autosomal region, a young stratum (both copies map; 90 % of its SNPs gametologous) and an old stratum (sex-limited copy lost, half depth in the heterogametic pool). Read positions are uniform and read sequences are placeholders, so it tests neither mapping nor variant calling. An optional contig, absent from one sex (`limited_length`, `limited_copy`), can receive mismapped reads of the other pool at a given depth and mapping quality (`mismap`, `mismap_mapq`).

**Study** (`scripts/run_sex_model_simulations.py`; tables in `docs/simulation_results/`): pool size 5–50 × depth 10–100 with and without pool sizes given; one-at-a-time sweeps of $\pi_{XY}$, $\rho$, $e$ and $\varphi_0$; window power against the share of gametologous sites; null window quantiles; site ROC, precision–recall and calibration. Two depth studies: `depth_classes.tsv` classifies directly drawn window depths, and `mismapping.tsv` runs the whole pipeline on a male-limited contig with mismapped female reads. Tests are in `tests/test_sexmodel.py`.

**Findings** are summarised with figures in `docs/sex_model.html`. Of the depth studies:
- With mismapped reads of MAPQ 0, a minimum of 20 recovered `y_specific` for male copy numbers of 0.25 and above.
- Mismapped reads of MAPQ 60 pass any filter. At 12 % of autosomal depth the contig became `outlier`; at 30 % some designs gave a **wrong** call, `z_hemizygous` or `w_specific`.
- Windows without sex-linkage where both pools lost depth, one more than the other, were called sex-limited up to about 9 % of the time. Very noisy autosomal windows were called hemizygous up to about 15 % of the time.

### 9.2 Not done yet
- **Coalescent simulations with linkage** (msprime): recovery of $D_{XY}$ and stratum boundaries, effect of linkage on BIC.
- **Real data with a known sex-determining region.**
- **Mapping biases on SNPs** (reads of diverged Y mapping poorly; only the effect of mismapping on depth is simulated), mis-sexed individuals, unequal DNA contributions beyond $\varphi_0$.

---

## 10. Differences from SDpop and limitations

### 10.1 Significant differences from SDpop

| Aspect | SDpop (individual genotypes) | This adaptation (two pools) | Consequence |
|---|---|---|---|
| Data per site | Counts of genotypes $aa/ab/bb$ per sex, from a genotyper (VCF `GT`) | Allele read counts $(k_h, n_h)$ per pool (VCF `AD`), no genotypes | Within-sex genotype structure (heterozygote excess, departures from Hardy–Weinberg) is lost; only *between-sex frequency differences* remain |
| Main signal | Heterogametic individuals all, or mostly, heterozygous while homogametic individuals are homozygous | Male (female) pool frequency near $f/2$ or $1-f/2$, while the other pool is near 0 or 1 | The pool signal can also arise at autosomal sites by sampling. It is rejected only through pool-size and depth variance, so each site carries less information |
| Segregation types | 7 (A, haploid, paralog, X-hemi, XY, Z-hemi, ZW) | 3 in the frequency model (A, XY, ZW), plus a separate depth model | Haploid and paralog sites cannot be detected. Hemizygous regions come from coverage, not from allele frequencies |
| Coverage | Not modelled; suggested only as an independent cross-check (S2) | Explicit window-level depth mixture (section 7) | New model component with its own assumptions (median normalisation, GC and library effects) |
| Sampling model | One level: genotypes ~ multinomial given type | Two levels: chromosomes into the pool, then reads from the pool | Requires pool sizes $N_h$, or an over-dispersion fallback; adds the parameter $\varphi_0$ |
| Error model | $3\times3$ genotype error matrix $Q(e)$, closed-form M-step | Per-read symmetric allele error $e$ inside a binomial or beta-binomial | $\varphi_0$ comes from a moment estimator before the EM; $e$ is fixed by default (numerical M-step if estimated) |
| Plug-in frequencies | Allele counts on each copy from genotype counts | Read frequencies weighted by the effective number of sampled copies | Frequency estimates are noisier, especially for Y (W), which is sampled from only $N_M$ ($N_F$) copies |
| Missing data | Number of genotyped individuals varies per site | Read depth varies per site; individual dropout within a pool is invisible | Under-represented individuals cannot be detected or corrected |
| Sex labels | Known per individual: mis-sexed individuals can be spotted and removed | Fixed by the pool | One mis-sexed or sex-reversed individual cannot be removed (section 10.2) |
| Calibration | Replicate individuals allow resampling and permutation of sex labels | Only one pool per sex: no permutation; parametric bootstrap under $\mathcal M_0$ instead | Calibration depends on the fitted null model being correct |
| QC from the fit | High share of haploid or paralog sites flags structure, mapping or ploidy problems (S2) | Large $\hat\varphi_0$, sites assigned to both XY and ZW under $\mathcal M_{XY+ZW}$, and the pool-swap test | Different, and weaker, diagnostics |
| Unit of aggregation | Genes or contigs (transcriptome data) | Fixed genomic windows from the pyPSASS grid | Window size changes the window posteriors and must be chosen together with SNP density |
| Diversity and divergence | No sample-size correction needed | Corrections $C/(C-1)$ need known $N_h$ | Without pool sizes, $d_X$, $d_Y$ and $D_{XY}$ are biased |
| Multiallelic sites | Biallelic sites from the genotyper | Reduction to the two most frequent alleles | Information carried by third alleles is discarded |

What carries over unchanged:
- the mixture structure (types and subtypes, the $\rho$ parametrisation);
- the EM updates for $\boldsymbol\pi$ and $\boldsymbol\rho$;
- the BIC model comparison;
- prior-free site posteriors and geometric-mean aggregation;
- the per-copy frequency, diversity and divergence predictions.

### 10.2 Limitations specific to pool-seq

1. **Lower per-site power.**
   - **Why.** With genotypes, an autosomal site where all $N_M$ males are heterozygous and all females homozygous has probability of order $2^{-N_M}$. In pools, the comparable evidence comes only from the gap between $\hat p_F$ and $\hat p_M$. That gap is bounded both by the number of sampled chromosomes ($2N_h$) and by depth, roughly through the effective copies $w(C,n)$.
   - **Consequence.** Pools need larger $N$ *and* higher depth than the 5–10 individuals per sex reported for SDpop. Window aggregation is required, not optional. Power must be quantified by the simulations in section 9.
2. **Non-identifiable segregation types.**
   - Haploid and paralogous segregation give the same expected pool frequencies as autosomal segregation. Hemizygous segregation differs only in variance.
   - The frequency model therefore assigns these sites to the autosomal type, or spreads them over the gametologous subtypes. Paralogs can produce the "fixed difference" pattern only when copy-specific mapping differs between the sexes.
   - Coverage recovers hemizygous and duplicated regions only when they span a whole window.
3. **Pool size and unequal contributions.**
   - **Effective pool size is smaller than the census size.** Individuals contribute unequal amounts of DNA, and PCR duplicates and library bottlenecks add variance, so the effective $N$ is smaller than the nominal $N$.
   - **Mis-specified $N$.** If $N_h$ is set too high, the autosomal model becomes too strict: chance frequency differences look sex-linked. This gives false positives, mainly in low-diversity regions with few sites.
   - **Mitigation.** Estimate $\varphi_0$ even when $N_h$ is known. The fallback without $N_h$ is weaker, because sampling variance and true differentiation are then partly confounded.
4. **One pool per sex: no replication.**
   - **Confounding.** Every technical difference between the two libraries is confounded with sex: DNA extraction, library preparation, sequencing lane, insert size, GC bias, contamination.
   - **Effect.** Such differences shift allele frequencies (through allele-specific mapping or contamination) and relative depth (through GC and coverage bias) in a sex-like pattern. The model cannot separate them from biology.
   - **Remedies.** Replicate pools per sex would remove this confounding; the site likelihood extends to them as a product over pools. Otherwise rely on the pool-swap test, on $\hat\varphi_0$, and on the absence of a genome-wide signal.
5. **Mis-sexed or sex-reversed individuals.**
   - **Effect.** One XY individual in the female pool adds Y alleles at frequency about $1/(2N_F)$ to sites that should be fixed in that pool. With small $e$, the model reads this as strong evidence *against* the fixed subtypes.
   - **Detection.** Individual genotypes would expose the outlier; a pool cannot.
   - **Mitigation.** A small floor on $e$ (or $\varphi_0$) adds robustness at the cost of some power. Sex-reversal is common in some taxa (fish, amphibians), so this should be checked in the simulations.
6. **Low-frequency gametolog polymorphism is invisible.**
   - **Why.** A Y-linked allele at frequency $f$ appears at $f/2$ in the male pool. With $N_M$ males and depth $n_M$, frequencies below roughly $\max(1/N_M,\ \text{a few}/n_M,\ e)$ cannot be told apart from errors. The same holds for rare X alleles.
   - **Consequence.** $d_X$ and $d_Y$ are expected to be biased downwards ($d_Y$ especially). $\hat\rho$ is biased **upwards** in simulations (0.72 for a true 0.5 and 0.30 for a true 0.1 at $N=20$, depth 50), up to 1 with little information: Y-polymorphic sites with rare alleles look autosomal. $D_{XY}$ mostly reflects fixed and high-frequency differences. These estimates are therefore comparable between windows of the same dataset, not across studies with different $N$ or depth.
7. **Within-sex structure is unobservable.**
   - S2 recommends checking population structure and per-individual heterozygosity, for example with a PCA of individuals. Pools allow neither.
   - The panmixia assumption must be justified by the sampling design: the same locality and cohort for both sexes, ideally with sexes sampled together.
   - Pools of females and males taken from different places produce sex-linkage-like differentiation all over the genome.
8. **Depth normalisation assumptions.**
   - `rel_depth_*` divides by the genome median, which assumes that most windows are autosomal and that both libraries have uniform coverage.
   - The 0.5 threshold was calibrated on frequency posteriors only. It is not established for depth or integrated posteriors, and in a sex-limited region the depth posterior is near 1 by construction.
   - Sex-limited sequence below 0.2 of the median depth in the pool that has it stays `outlier`. A male-limited B chromosome and a Y give the same depth.
   - The assumption fails in small genomes with large sex chromosomes, in highly repetitive references, or when GC bias differs between libraries. The hemizygous expectations (1, 0.5) then shift, and the depth classes blur.
9. **Mapping bias acts on pooled reads.**
   - In the heterogametic pool, X and Y (Z and W) reads compete for the same locus. Diverged Y reads that fail to map, or map elsewhere, pull $\mu_M$ toward the X allele and lower depth at the same time.
   - The resulting intermediate frequencies (between $f/2$ and the fixed value) fit no subtype well. A genotyper on individual data is affected too, but there the cases at least appear as genotype-level anomalies.
10. **Indels, structural variants and multiallelic sites.**
    - pyPSASS models only SNP records. Sex-linked indels and structural variants are not used, except indirectly through depth.
    - Reduction to two alleles discards some multiallelic signal (e.g. different alleles fixed on X and Y with a third segregating).

### 10.3 Other assumptions shared with SDpop

- **Panmixia.** Females and males are sampled from the same panmictic population (S2). Any structure between the two pools mimics sex-linkage genome-wide. Watch for large $\hat\varphi_0$ and diffuse XY and ZW posteriors.
- **Linkage.** Site likelihoods are treated as independent within the EM. Window aggregation uses the geometric mean, and model choice uses thinning and bootstrap to limit the resulting overconfidence.
- **One copy fixed per site.** As in SDpop, each site has one gametolog fixed. Sites polymorphic on both X and Y are fitted by the nearest subtype.
- **Reference and mapping bias.**
  - Diverged Y (W) reads mapping poorly lower $\mu_M$ ($\mu_F$) for subtypes 2–4 and reduce depth. This produces intermediate cases (decision table, section 7).
  - Mapping to the homogametic-sex reference is recommended.
  - Mapping to a heterogametic assembly that contains both gametologs splits the signal between two loci.
- **The plug-in frequencies ignore their own uncertainty.** With few model sites per window, posteriors can be overconfident. The minimum-site rule and calibration by simulation address this.

---

## References

- Dempster AP, Laird NM, Rubin DB (1977) Maximum likelihood from incomplete data via the EM algorithm. *J R Stat Soc B* 39: 1–38.
- Feron R, Pan Q, Wen M, et al. (2021) RADSex: a computational workflow to study sex determination using restriction site-associated DNA sequencing data. *Mol Ecol Resour*. (PSASS: https://github.com/SexGenomicsToolkit/PSASS)
- Ferretti L, Ramos-Onsins SE, Pérez-Enciso M (2013) Population genomics from pool sequencing. *Mol Ecol* 22: 5561–5576.
- Gautier M, Foucaud J, Gharbi K, et al. (2013) Estimation of population allele frequencies from next-generation sequencing data: pool-versus individual-based genotyping. *Mol Ecol* 22: 3766–3779.
- Hivert V, Leblois R, Petit EJ, Gautier M, Vitalis R (2018) Measuring genetic differentiation from Pool-seq data. *Genetics* 210: 315–330.
- Käfer J, Lartillot N, Marais GAB, Picard F (2021) Detecting sex-linked genes using genotyped individuals sampled in natural populations. *Genetics* 218: iyab053. doi:10.1093/genetics/iyab053. Supplement: https://gsajournals.figshare.com/articles/dataset/Supplemental_Material_for_K_fer_et_al_2021/13704310
- Kofler R, Pandey RV, Schlötterer C (2011) PoPoolation2: identifying differentiation between populations using sequencing of pooled DNA samples (Pool-Seq). *Bioinformatics* 27: 3435–3436.
- Muyle A, Käfer J, Zemp N, et al. (2016) SEX-DETector: a probabilistic approach to study sex chromosomes in non-model organisms. *Genome Biol Evol* 8: 2530–2543.
- Schwarz G (1978) Estimating the dimension of a model. *Ann Stat* 6: 461–464.
- Spitzer K, Pelizzola M, Futschik A (2020) Modifying the chi-square and the CMH test for population genetic inference: adapting to overdispersion. *Ann Appl Stat* 14: 202–220.
