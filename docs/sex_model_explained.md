# The sex-linkage model, explained step by step

This is a guided explanation of how pyPSASS decides, from one pool of females and one pool of males,
which parts of a genome are sex-linked. It says what each step is for, why it is done that way, and
where it can go wrong.

It restates two reference documents, which remain the source for every equation and result:
[`modelling_sex_linked_sites.md`](../modelling_sex_linked_sites.md) (the proposal and the equations) and
[`sex_model.md`](sex_model.md) (the method summary and the simulations). Where they disagree with the
code, this document follows the code.

**Two ways to read it.** Read the plain text from top to bottom for the logic. Open the *Equations and
details* boxes if you want to check the statistics.

- [1. The question and the logic](#1-the-question-and-the-logic)
- [2. Words and symbols](#2-words-and-symbols)
- [3. What a pool can and cannot see](#3-what-a-pool-can-and-cannot-see)
- [4. The steps](#4-the-steps)
- [5. Two worked examples](#5-two-worked-examples)
- [6. What the simulations show](#6-what-the-simulations-show)
- [7. Limits at a glance](#7-limits-at-a-glance)
- [8. How to read a result](#8-how-to-read-a-result)

---

## 1. The question and the logic

**Question.** Does this species have an XY system, a ZW system, or neither that we can detect? Which
regions are sex-linked?

**Why two pools can answer it.** In an XY system, males carry one X and one Y, females two X. Once X and Y
stop recombining, they accumulate different mutations, and the Y may later lose sequence. Both leave a
difference between a female pool and a male pool:

| Stage of the sex chromosome | What happens to the reads | Signal | Which part of the model sees it |
|---|---|---|---|
| Young: X and Y still similar | Y reads map onto the X | **allele frequencies** differ between pools; depth is equal | frequency model |
| Older: Y lost or too diverged to map | male pool has half the reads on the X | **depth** differs; no frequency contrast | depth model |
| Sex-limited sequence in the reference (Y or W) | only one pool has reads | **depth**: one pool is nearly empty | depth model |
| No sex chromosome | nothing differs but chance | none | the "null" both must beat |

No single signal covers all stages. So pyPSASS builds two independent models and then combines them.

```mermaid
flowchart TD
    VCF["VCF: allele reads per pool (AD)"] --> S["Site filter"]
    S --> PHI["Noise between pools (over-dispersion)"]
    PHI --> L["Likelihood of each site: autosomal, XY, ZW"]
    L --> EM["Genome-wide fit (EM) and model choice (BIC)"]
    L --> WF["Window posterior from frequencies"]
    BAM["BAM: read depth per pool"] --> D["Relative depth per window"]
    D --> WD["Window posterior from depth"]
    WF --> J["Joint classes"]
    WD --> J
    J --> C["sex_call: one word per window"]
    C --> V["Verdict for the run: XY, ZW, none, ambiguous"]
    EM --> V
```

The guiding idea throughout is **comparison of explanations**. For each site or window the model asks:
"how probable are these reads if the place is autosomal? if it is XY? if it is ZW?" and reports which
explanation fits best. A threshold on a single statistic cannot do that, because it ignores depth, pool
size and sequencing error.

![Allele counts feed the frequency model and BAM depth the depth model; both feed the integrated posterior.](sex_model_figures/allele-counts-feed-the-frequency-model-and-bam-dep.svg)

---

## 2. Words and symbols

| Word | Meaning here |
|---|---|
| pool | DNA of many individuals of one sex, sequenced together |
| homogametic / heterogametic | the sex with two like (XX, ZZ) or two unlike (XY, ZW) sex chromosomes |
| gametolog | one of the two copies of a sex-linked locus (X and Y, or Z and W) |
| segregation type | the explanation of a site: autosomal, XY or ZW |
| subtype | which gametolog carries the variation, and which allele the other one is fixed for |
| likelihood | probability of the observed reads if an explanation is true |
| prior | how probable an explanation is before looking at this site |
| posterior | probability of an explanation after looking at the data |
| over-dispersion | extra noise in read counts, beyond plain sampling of reads |
| EM | an iterative fit: guess the class of each site, update the genome-wide proportions, repeat |
| BIC | a score that rewards fit and penalises extra parameters; **lower is better** |
| Bayes factor (BF) | how many times better one explanation fits than another |
| window | a stretch of the genome (default 100 kb, starting every 10 kb) |

| Symbol | Meaning |
|---|---|
| $N_F, N_M$ | diploid individuals in the female and male pool |
| $n$, $k$ | reads of a pool at a site, and those carrying allele *b* |
| $\hat p = k/n$ | observed frequency of *b* in a pool |
| $e$ | probability that a read shows the wrong allele (default 0.001) |
| $f$ | frequency of an allele on one chromosome copy (X, Y, Z, W or autosome) |
| $\pi$ | share of sites of each type in the genome |
| $\rho$ | share of gametologous sites that vary on the X (or Z) rather than the Y (or W) |
| $\varphi_0$ | extra over-dispersion |

---

## 3. What a pool can and cannot see

The method adapts **SDpop** (Käfer et al. 2021), which was designed for *individual genotypes*. This
difference drives most of the design choices and most of the weaknesses.

```mermaid
flowchart LR
    subgraph G["Individual genotypes (SDpop)"]
        g1["male 1: Aa"] --- g2["male 2: Aa"] --- g3["male 3: Aa"]
    end
    subgraph P["Pool (pyPSASS)"]
        p1["male pool: 15 reads A, 15 reads a"]
    end
    G -- "pooling loses who carried what" --> P
```

With genotypes, "all males heterozygous, all females homozygous" is overwhelming evidence. A pool only
says "the male pool is at 50 %, the female pool at 0 %", and an autosomal site can produce that by
chance, especially with few individuals or few reads.

| SDpop sees | Why a pool cannot | What pyPSASS does instead |
|---|---|---|
| haploid sites (no heterozygotes) | same pool frequencies as autosomal | counted as autosomal |
| paralogs (excess heterozygotes) | looks like an autosomal site at a lower frequency | depth class *duplicated* |
| X- or Z-hemizygous sites | same frequency in both pools | depth classes *hemizygous* |
| XY / ZW gametologs | **still visible**: they move the pools apart | frequency model |

![Expected pool frequencies and depths of each segregation case](../figures/modelling_sex_linked_cases.svg)

*Panel A: where each case falls when the female frequency is plotted against the male frequency.
Everything on the diagonal is indistinguishable for pools. Panel B: expected depths.*

---

## 4. The steps

Each step has the same headings: **Goal**, **Why this way**, **How**, **Drawbacks**, **Evidence**,
**Code**.

| Step | In one line |
|---|---|
| [4.1](#41-choose-the-sites) | choose the sites |
| [4.2](#42-measure-the-noise-between-pools) | measure the noise between pools |
| [4.3](#43-define-the-explanations) | define the explanations (types and subtypes) |
| [4.4](#44-guess-the-allele-frequency-of-each-explanation) | guess the allele frequency each explanation needs |
| [4.5](#45-score-each-site) | score each site under each explanation |
| [4.6](#46-fit-the-genome-wide-proportions) | fit genome-wide proportions |
| [4.7](#47-choose-the-system) | decide whether XY or ZW is needed at all |
| [4.8](#48-posteriors-of-sites-and-windows) | give each site and window a probability |
| [4.9](#49-diversity-and-divergence-of-the-gametologs) | describe the two copies |
| [4.10](#410-classify-the-depth) | classify the depth of windows |
| [4.11](#411-combine-frequencies-and-depth) | combine both signals |
| [4.12](#412-one-word-per-window-sex_call) | one word per window |
| [4.13](#413-a-ranking-score-sex_linkage_score) | a ranking score |
| [4.14](#414-the-verdict-for-the-run) | one verdict for the run |

### 4.1 Choose the sites

**Goal.** Keep SNPs that can carry information.

**Why this way.** A site seen in too few reads says nothing; a site that is "variable" only because of one
wrong read would look like signal.

**How.**

| Filter | Default | Removes |
|---|---|---|
| SNP records only | | indels, complex variants |
| depth of at least `--min-depth` in **both** pools | 10 | sites one pool barely covers |
| keep the two most-read alleles (*a* the commonest, *b* the second) | | third and fourth alleles |
| each pool has at least 2 reads of *a* or *b* | | sites mostly carrying other alleles |
| the rarer of *a*, *b* has at least `--min-minor-reads` reads over both pools | 2 | single sequencing errors |

**Drawbacks.**
- Sites in Y-specific or W-specific sequence fail the depth filter in one pool. The frequency model can
  never see them: that is why the depth model exists.
- At multiallelic sites, a signal carried by a third allele is lost.
- Which allele is called *a* is arbitrary. The symmetric subtypes absorb this.

**Evidence.** Not studied separately.

**Code.** `model_sites` in `sexmodel.py`.

### 4.2 Measure the noise between pools

**Goal.** Know how different two pools look at an **autosomal** site by chance alone. Everything later is
judged against this.

**Why this way.** A pool read is two samplings away from the population frequency:

![Two sampling steps: chromosomes into the pool, then reads from it.](sex_model_figures/two-sampling-steps-chromosomes-into-the-pool-then.svg)

Unequal DNA amounts per individual, PCR duplicates and library effects add more noise. If the model
underestimates the noise, ordinary autosomal sites look sex-linked.

The first design estimated this noise inside the model fit. On simulated data **without any sex
chromosome**, it reported one anyway:

| Individuals (not given) | Depth | First design found | Current method |
|---|---|---|---|
| 20 | 50 | XY, 6 % of sites | no sex chromosome |
| 10 | 50 | ZW, 19 % of sites | no sex chromosome |
| 10 | 20 | ZW, 10 % of sites | no sex chromosome |

The "first design" values here and in step 4.5 were recorded during development. The replaced code was
not kept, so they cannot be recomputed.

The reason: the model also tunes an allele frequency $f$ for every single site (step 4.4). With only two
pools, that tuned $f$ sits between them and "explains away" about half of their difference. The noise
then comes out too small, and the sex-linked types absorb the rest.

**How.** The noise is measured **before** the fit, directly from the differences between the two pools,
assuming sites are autosomal. The genome is cut into blocks of 200 sites and the **median** block is used,
so a sex chromosome, a minority of blocks, barely moves it.

- Pool sizes given: the noise explained by $2N$ chromosomes is subtracted; the rest is $\varphi_0$.
- Pool sizes not given: all the noise is converted into an **effective pool size**.

<details>
<summary>Equations and details</summary>

$$
h=\tfrac12\left[\hat p_F(1-\hat p_M)+\hat p_M(1-\hat p_F)\right],\qquad c=\frac1{n_F}+\frac1{n_M}
$$

$$
E\left[(\hat p_F-\hat p_M)^2\right]=h\,\left[c+\varphi\,(2-c)\right]
$$

$\hat\varphi_{tot}$ is the median over blocks of 200 consecutive sites of
$\sum[(\hat p_F-\hat p_M)^2-hc]\,/\,\sum h(2-c)$, divided by $(1-2e)^2$ and kept in $[0, 0.5]$. With
fewer than 5 blocks, one ratio over all sites is used.

- Known sizes: $\varphi_0=\max\left(0,\ \hat\varphi_{tot}-\tfrac12\left[\frac1{2N_F}+\frac1{2N_M}\right]\right)$.
- Unknown size: $N=\mathrm{round}\left(1/(2\hat\varphi_{tot})\right)$, kept in $[1, 10000]$, and $\varphi_0=0$.
- `--overdispersion x` sets $\varphi_0=x$.

All four models use the same value, and it counts as one parameter in the BIC.
</details>

**Drawbacks.**
- Assumes most blocks are autosomal. If sex-linked sites are a large share of the genome, or scattered,
  the noise is overestimated and $\pi$ underestimated.
- A wrong pool size given by the user matters: too large makes the model too strict about chance, and
  produces false positives.
- An effective size mixes real pool sampling with every technical artefact. It is not a census size.

**Evidence.** With 30 % of sites XY and scattered, the fitted share was 0.197 (sizes known) or 0.168
(unknown) for a true 0.307. In one stretch it was 0.298. On local runs of two real datasets without pool
sizes, the effective size came out as 9 and 76 individuals; no pool sizes were given to those runs.

**Code.** `pool_overdispersion` and `calibrate` in `sexmodel.py`.

### 4.3 Define the explanations

**Goal.** Write down every situation the frequency model will compare.

**Why this way.** "XY" is not one pattern. The variation can sit on the X or on the Y, and the other copy
can be fixed for either allele. Each gives different pool frequencies.

**How.** One autosomal type, and four subtypes each for XY and ZW. $f$ is the frequency on the variable
copy.

| Subtype | Which copy varies | Other copy fixed for | Female pool | Male pool |
|---|---|---|---|---|
| A | autosome | | $f$ | $f$ |
| XY1 | X | Y fixed *a* | $f$ | $f/2$ |
| XY2 | X ($f$ = frequency of *a*) | Y fixed *b* | $1-f$ | $1-f/2$ |
| XY3 | Y | X fixed *a* | $0$ | $f/2$ |
| XY4 | Y ($f$ = frequency of *a*) | X fixed *b* | $1$ | $1-f/2$ |
| ZW1 to ZW4 | same, with Z for X and W for Y | | male column | female column |

The male pool of an XY system is half X and half Y, hence the divisions by 2.

ZW is computed as XY **with the two pools swapped**. This guarantees that swapping your input pools swaps
the XY and ZW answers exactly.

**Link to the simple PSASS rule.** A "male-specific SNP" is XY3 or XY4 with $f$ near 1. The model also
covers weaker patterns ($f<1$, or variation on the X).

**Drawbacks.**
- One copy must be fixed. Sites varying on both X and Y fit only approximately.
- Haploid, paralog and hemizygous sites cannot be told from autosomal ones (section 3).
- A diverged Y whose reads map poorly gives intermediate frequencies that fit no subtype well.

**Code.** `_pool_configurations`, `SUBTYPES` in `sexmodel.py`.

### 4.4 Guess the allele frequency of each explanation

**Goal.** Each explanation needs a value of $f$ before it can be scored.

**Why this way.** Following SDpop, $f$ is **computed from the reads**, not fitted by the EM. This is fast
and gives every explanation exactly one adjusted number, so the comparison stays fair.

**How.** Pool the reads that come from the same chromosome copy. For XY1, for example, the female reads
give $f$ directly, and the male reads, half of which are X, give $f/2$, so they count as $2\hat p_M$. A
pool with more *distinct chromosomes seen* gets more weight: 100 reads from 5 individuals are not 100
independent observations.

<details>
<summary>Equations and details</summary>

Error correction: $\tilde p=(\hat p-e)/(1-2e)$. Distinct chromosomes expected among $n$ reads of $C$
copies (Ferretti et al. 2013): $w(C,n)=Cn/(C+n-1)$.

| Subtype | Estimator, with $w_F=w(2N_F,n_F)$, $w_M=w(N_M,n_M/2)$ |
|---|---|
| A | $(w_F\tilde p_F+w(2N_M,n_M)\,\tilde p_M)/(w_F+w(2N_M,n_M))$ |
| XY1 | $(w_F\tilde p_F+2w_M\tilde p_M)/(w_F+w_M)$ |
| XY2 | $(w_F(1-\tilde p_F)+2w_M(1-\tilde p_M))/(w_F+w_M)$ |
| XY3 | $2\tilde p_M$ |
| XY4 | $2(1-\tilde p_M)$ |

Every result is kept in $[0,1]$.
</details>

**Drawbacks.**
- $f$ is treated as known although it is estimated from the same few reads. With little data, the model
  is more confident than it should be.
- This "tune $f$ per site" step is what biased the noise estimate (step 4.2).
- Y frequencies rest on only $N_M$ copies, so they are the noisiest.

**Code.** `_autosomal_frequency`, `_xy_frequencies` in `sexmodel.py`.

### 4.5 Score each site

**Goal.** For each site and explanation: how probable are the observed reads?

**Why this way.** The score must include both sampling steps. Chromosomes enter the pool at random, then
reads are drawn from the pool, with errors.

**How.**

```mermaid
flowchart LR
    f["frequency f of the explanation"] --> J["J chromosomes carry b in the pool (random)"]
    J --> k["k of n reads show b (random, with error e)"]
```

The **exact** method adds up every possible $J$. A faster **approximation** (beta-binomial) replaces the
sum by one distribution with the same mean and variance. The two pools are independent, so their scores
multiply. Then the four subtypes of a system are averaged, weighted by $\rho$.

The exact sum is the default up to 200 individuals per pool, because the approximation produced false sex
chromosomes with small pools (for example, XY with 3 % of sites for 5 individuals at depth 100, where the
truth was none).

<details>
<summary>Equations and details</summary>

A read shows *b* with probability $\lambda(x)=e+x(1-2e)$, where $x=J/2N$.

$$
P(k\mid n,\text{subtype})=\sum_{J}P(J\mid\text{subtype},f)\,\mathrm{BetaBin}(k;\,n,\,\lambda(J/2N),\,\varphi_0)
$$

$$
M_{jl}=P(k_F\mid n_F,j,l)\;P(k_M\mid n_M,j,l),\qquad
B_{XY}=\sum_{l=1}^{4}\alpha_l M_{XY,l},\quad \alpha=\left(\tfrac\rho2,\tfrac\rho2,\tfrac{1-\rho}2,\tfrac{1-\rho}2\right)
$$

$B_A=M_A$. $J$ follows the binomial of the table in step 4.3 (for XY2 and XY4, shifted by the $N_M$ Y
chromosomes). Approximation: one beta-binomial per pool with mean $\lambda(E[J]/2N)$ and intra-class
correlation $(1-2e)^2\,\mathrm{Var}(J/2N)/[\lambda(1-\lambda)]+\varphi_0$.
</details>

**Drawbacks.**
- Assumes individuals contribute equal amounts of DNA, beyond what $\varphi_0$ absorbs.
- One mis-sexed or sex-reversed individual in a pool adds a few "impossible" reads, which counts strongly
  against fixed differences. It cannot be detected or removed from pooled data.
- The exact method costs more as pools grow.

**Code.** `log_likelihoods`, `log_types` in `sexmodel.py`.

### 4.6 Fit the genome-wide proportions

**Goal.** Estimate how common each type is ($\pi$) and, for gametologs, how often the X rather than the Y
varies ($\rho$).

**Why this way.** We do not know which sites are sex-linked, and we need the proportions to say. EM breaks
the circle:

```mermaid
flowchart LR
    A["Start: 98 % autosomal, rho = 0.5"] --> E["E step: probability of each type for each site"]
    E --> M["M step: proportions = average of those probabilities"]
    M --> Q{"Stable for 10 rounds?"}
    Q -- no --> E
    Q -- yes --> F["pi, rho, log likelihood"]
```

The sequencing error $e$ is **kept fixed**. Fitting it (`--estimate-error`) is experimental and gave
0.023 for a true value of 0.001.

<details>
<summary>Equations and details</summary>

$$
s_{ij}=\frac{\pi_jB_{ij}}{\sum_{j'}\pi_{j'}B_{ij'}},\qquad
\pi_j=\frac1T\sum_i s_{ij},\qquad
\rho=\frac{\sum_i s_{i,XY}\,(a_{i1}+a_{i2})}{\sum_i s_{i,XY}}
$$

with $a_{il}=\alpha_lM_{il}/B_{i,XY}$ and $T$ sites. It stops when the relative change stays below
$10^{-4}$ for 10 iterations (at most 1000). Identical count combinations are computed once and weighted.
</details>

**Drawbacks.**
- Sites are treated as independent. Linked sites are not (step 4.7).
- $\rho$ is biased upwards, up to 1: Y-polymorphic sites with rare alleles look autosomal. **Do not read
  $\rho$ as a measure of Y diversity.**

**Evidence.** In simulations at 20 individuals and depth 50, a true $\rho$ of 0.1 was estimated as 0.30,
and 0.5 as 0.72. The share $\pi$ was close to the truth when sex-linked sites formed one minority
stretch.

**Code.** `fit_model` in `sexmodel.py`.

### 4.7 Choose the system

**Goal.** Is there evidence for a sex chromosome at all, and is it XY or ZW?

**Why this way.** A model with more types always fits a little better. The **BIC** charges for each extra
parameter, so a sex chromosome is kept only if it explains clearly more.

| Model | Types allowed | Extra parameters | Role |
|---|---|---|---|
| M0 | autosomal | 0 | no sex chromosome |
| XY | autosomal, XY | 2 | candidate |
| ZW | autosomal, ZW | 2 | candidate |
| XY + ZW | all | 4 | diagnostic only |

`auto` picks the lowest BIC among the first three. **ΔBIC** is the difference from M0: negative favours
the sex chromosome.

**The problem of linked sites.** A sex-linked region holds thousands of sites that were inherited
together. Counting each as independent evidence makes BIC far too sure. Two checks:

| Check | What it does | Weakness |
|---|---|---|
| **thinned BIC** | refits on one random site per window | discards most data; weak for small sex-linked regions |
| **bootstrap** (`--bootstrap R`) | simulates data with no sex chromosome and refits R times, to see how extreme the real ΔBIC is | slow; only as good as the simulated null, which has no linkage either |

Sex labels cannot be shuffled, because there is only one pool per sex.

<details>
<summary>Equations and details</summary>

$\mathrm{BIC}=-2\ln L+k\ln T$, with $k$ = 2 per system, plus 1 for an estimated $\varphi_0$, plus 1 for a
fitted $e$. A bootstrap p-value is $(1+\#\text{replicates at least as extreme})/(1+R)$, so with $R$
replicates it cannot go below $1/(1+R)$: below $R=20$ it can never be under 0.05.
</details>

**Drawbacks.** Full-data ΔBIC and thinned ΔBIC can disagree strongly, and then there is no automatic
answer.

**Evidence.**
- Simulated pool size × depth grid, where XY was present in every run: XY selected in 95 of 96 runs. In
  the runs simulated without any sex-linked site, no sex chromosome was selected.
- Synthetic genome: ΔBIC −526 on all sites, but +1.3 thinned (only 50 sites remain).
- Local runs of two real datasets (no known truth): one had ΔBIC −3752 for XY on all sites and +14.7
  thinned; the other selected no sex chromosome.
- Linkage itself has **not** been simulated.

**Code.** `fit_all`, `select_model`, `thin_sites`, `_bootstrap` (`sexmodel.py`, `sexrun.py`).

### 4.8 Posteriors of sites and windows

**Goal.** Say *where* the sex-linked sites are.

**Why this way, sites.** Sex-linked sites may be 0.1 % of the genome. Using that as a prior, a site would
need to be about 1000 times more likely under XY to reach a comparable probability. So the main site
posterior has **no prior**: it only compares the three explanations. The prior-weighted version is also
written (`prior_post_*`).

**Why this way, windows.** Multiplying the likelihoods of linked sites would give absurd certainty. The
window score is the **geometric mean** of the site likelihoods: the window counts as *one typical site*.

**How.**

| Quantity | Meaning |
|---|---|
| `post_freq_a/xy/zw` | window probabilities from frequencies |
| `log10_bf_xy/zw` | signed strength against autosomal, good for Manhattan plots |
| `n_sites_model` | sites in the window |
| `--min-model-sites` (5) | below this, no frequency posterior |
| `--posterior-threshold` (0.5) | a window is called at or above this |

<details>
<summary>Equations and details</summary>

$$
\text{post}(j\mid\text{site})=\frac{B_j}{\sum_{j'}B_{j'}},\qquad
\ell_j=\frac1{T_w}\sum_{t\in w}\ln B_{jt},\qquad
\text{post}(j\mid w)=\frac{e^{\ell_j}}{\sum_{j'}e^{\ell_{j'}}}
$$

$$
\log_{10}BF_{XY}=(\ell_{XY}-\ell_A)/\ln 10
$$

In `auto`, XY and ZW are both reported, each with the $\rho$ of its own fit, and with the error and
$\varphi_0$ of the selected model.
</details>

**Drawbacks.**
- The posteriors are **moderate by design**. More sites do not make the same signal stronger; what matters
  is the *share* of sex-linked sites in the window.
- A window **without any signal is not at 0**. In the null simulations, median posteriors ranged from 0.13
  to 0.30, below 1/3, and fell as windows held more sites and pools got larger.
- If no sex chromosome was selected genome-wide, these posteriors still compare the types and are weak
  evidence.

**Evidence for the threshold.** On simulated windows without sex-linkage, none reached 0.5 with 10 sites
or more; with 5 sites, under 0.8 % did. The first proposal used 0.8, which missed most sex-linked windows
at low depth or small pools. The threshold was calibrated for **this** posterior only.

![Null window posteriors fall as windows hold more sites](sex_model_figures/null-window-posteriors-fall-as-windows-hold-more-s.svg)

**Code.** `site_posteriors`, `window_posteriors` in `sexmodel.py`.

### 4.9 Diversity and divergence of the gametologs

**Goal.** For sex-linked regions, describe the two copies: diversity on each (`d_x`, `d_y`) and
divergence between them (`dxy`), used to find evolutionary strata.

**How.** From the subtype probabilities, estimate the frequency of *b* on each copy at every site, then sum
over the window and divide by the bases callable in **both** pools.

<details>
<summary>Equations and details</summary>

$$
f_X=a_1f_1+a_2(1-f_2)+a_4,\qquad f_Y=a_2+a_3f_3+a_4(1-f_4)
$$

$$
d_X=\frac{\sum 2f_X(1-f_X)\,\frac{C_X}{C_X-1}}{L_{both}},\quad
d_{XY}=\frac{\sum\left[f_X(1-f_Y)+f_Y(1-f_X)\right]}{L_{both}},\quad C_X=2N_F+N_M
$$

$C_Y=N_M$. ZW is the mirror image. The denominator counts a base as callable using reads of any mapping
quality, as the VCF counts do; filtering it by mapping quality inflated the values about 8 to 10 times on
a repetitive contig.
</details>

**Drawbacks.**
- **Every** model site of the window enters, assuming it is gametologous. The values mean something only
  in windows called sex-linked.
- Rare Y alleles are invisible, so $d_Y$ is biased downwards.
- Values are comparable between windows of one run, not between studies.

**Evidence.** Recovery of divergence has not been tested with linkage.

**Code.** `window_posteriors` in `sexmodel.py`.

### 4.10 Classify the depth

**Goal.** Find hemizygous, sex-limited and duplicated regions, which allele frequencies cannot show.

**Why this way.** Depth differs between libraries, so each pool's window depth is first divided by **its
own median window depth**: 1 means "typical", which is assumed to be autosomal.

**How.** Each window is a point (female relative depth, male relative depth). Each class is an expected
place for that point.

| Class | Female | Male | Shape in the model |
|---|---|---|---|
| normal | 1 | 1 | bell-shaped around the point |
| x_hemi | 1 | 0.5 | bell-shaped |
| z_hemi | 0.5 | 1 | bell-shaped |
| duplicated | κ | κ | bell-shaped, κ fitted between 2 and 6 |
| y_specific | below 0.1 | above 0.2, any | flat over a region |
| w_specific | above 0.2, any | below 0.1 | flat over a region |
| outlier | anything else | | flat background |

**Why a region and not a point for sex-limited sequence.** The first version expected (0, 0.5) for
Y-specific sequence (it is still the point drawn in panel B of the figure in section 3). But the copy
number of a Y or B chromosome is unknown, and a few female reads often mismap onto it. Such windows were
then called Z-hemizygous. A region ("one pool nearly empty, the other not") fixes that.

Only reads with mapping quality of at least `--min-map-quality` (20) count. Otherwise reads of repeats and
paralogs give depth to sequence a pool does not have.

<details>
<summary>Equations and details</summary>

$y=(\log_2 r_F,\log_2 r_M)$ with $r$ floored at 0.02. The bell-shaped classes are Gaussians with fixed
means and **one shared** covariance. Class proportions, covariance and κ are fitted by EM on
non-overlapping windows (at least 10 needed). Starting proportions: 0.88 normal, 0.02 each other.
Proportions are floored at 0.001, standard deviations at 0.1, correlation kept within ±0.9, at most 500
iterations. Within a sex-limited region the outlier background is zero, so it does not compete with the
sex-limited class. Because of the bounds, the EM may stop short of the maximum.

`post_depth_xy` = x_hemi + y_specific; `post_depth_zw` = z_hemi + w_specific.
</details>

**Drawbacks.**
- Assumes most of the genome is autosomal and coverage is uniform. It fails with huge sex chromosomes,
  very repetitive references, or GC bias differing between libraries. With `--region` the median is that
  of the region.
- Sex-limited sequence below 0.2 of the median stays *outlier*.
- A male-limited **B chromosome** looks exactly like Y sequence.
- Inside a sex-limited region the posterior is near 1 **by construction**. It says "this window is inside
  the cut-offs", not a calibrated probability.
- In young sex-linked regions the depth posterior is 0, correctly: both copies map.

**Evidence.** See [section 6](#6-what-the-simulations-show).

**Code.** `fit_depth`, `log_densities`, `depth_posteriors` in `depthmodel.py`.

### 4.11 Combine frequencies and depth

**Goal.** One probability that uses both signals.

**Why this way.** The first proposal crossed two yes/no answers in a table. Instead, each **joint class**
now states what it expects from both, and the two scores are multiplied (assumed independent once the
class is known).

| Joint class | Expected depth | Frequency term used | Counts as |
|---|---|---|---|
| autosomal | normal | autosomal | |
| xy_young | normal | XY | XY |
| x_hemizygous | x_hemi | mean of autosomal and XY | XY |
| y_specific | y_specific | mean of autosomal and XY | XY |
| zw_young | normal | ZW | ZW |
| z_hemizygous | z_hemi | mean of autosomal and ZW | ZW |
| w_specific | w_specific | mean of autosomal and ZW | ZW |
| duplicated | duplicated | autosomal | |
| outlier | outlier | mean of all | |

"Mean of" is used where frequencies cannot tell: hemizygous and sex-limited sequence has no X–Y contrast.

<details>
<summary>Equations and details</summary>

$P(c\mid w)\propto L^{freq}_c(w)\,g_{c}(y_w)$ and $P_{XY}=\sum_{c\in XY}P(c\mid w)$. The prior over joint
classes is **uniform**: the depth proportions fitted in step 4.10 are not used here. With fewer than
`--min-model-sites` sites, the two *young* classes are dropped and depth decides alone.
</details>

**Drawbacks.**
- Frequencies weigh as one site, so a clear depth signal outweighs them.
- XY has three joint classes and autosomal one, under a uniform prior: a modelling choice, not an estimate.
- The 0.5 threshold was not calibrated for this posterior.

**Code.** `joint_posteriors` in `depthmodel.py`.

### 4.12 One word per window: `sex_call`

**Goal.** A label that can be filtered and plotted.

**How**, as the code does it:

```mermaid
flowchart TD
    B["Best joint class of the window"] --> T{"Its group reaches the threshold?<br/>(all XY classes, all ZW classes, or the class alone)"}
    T -- yes --> N["call = name of the best class"]
    T -- no --> A{"Best class is autosomal?"}
    A -- yes --> au["autosomal"]
    A -- no --> un["uncertain"]
    N --> O["Overrides"]
    au --> O
    un --> O
    O --> X["If XY frequency posterior reaches the threshold:<br/>XY depth also does: xy_partially_diverged<br/>ZW depth does: conflict"]
    X --> Z["Then the same for ZW, which is applied last"]
```

The overrides look at the frequency and depth posteriors separately and can replace any earlier call.

| `sex_call` | Meaning | Check before concluding |
|---|---|---|
| autosomal | no evidence | not a proof of autosomal inheritance |
| xy_young / zw_young | frequencies favour it, depth normal | selected model, number of sites |
| x_hemizygous / z_hemizygous | heterogametic depth about half | mappability, multimapping |
| y_specific / w_specific | depth in one pool only | B chromosome, contamination, mis-sexing |
| xy_partially_diverged / zw_partially_diverged | both signals, same system | do they come from the same stretches? |
| conflict | the signals point to different systems | the checklist in section 8 |
| duplicated | both pools high | repeats, paralogs |
| outlier | depth fits no class | mappability |
| uncertain | best class below the threshold | neighbouring windows |

**Code.** `sex_calls` in `depthmodel.py`.

### 4.13 A ranking score: `sex_linkage_score`

**Goal.** Rank candidate windows using several signals, without a probabilistic model. It is **not** a
p-value.

**How.** Four signals (Fst, depth difference, density of pool-specific SNPs, density of pool-specific
indels) are each expressed as "how far from the typical window", negative values set to 0, and averaged.
The **sign** says XY-like (positive) or ZW-like (negative):

```mermaid
flowchart TD
    S{"Male-specific SNPs differ in number<br/>from female-specific SNPs?"}
    S -- yes --> s1["more male-specific: + / more female-specific: -"]
    S -- no --> L{"One pool nearly empty?"}
    L -- yes --> l1["sign of the pool that has the sequence"]
    L -- no --> F{"Depths differ more than 4-fold?"}
    F -- yes --> f1["sign of the deeper pool"]
    F -- no --> H["lower male depth: + / lower female depth: - / equal: +"]
```

(+ stands for male, XY-like.)

<details>
<summary>Equations and details</summary>

$z=\max\left(0,\ \dfrac{x-\mathrm{median}}{1.4826\,\mathrm{MAD}}\right)$, score = sign × mean of the defined $z$.
</details>

**Drawbacks.**
- Needs many mostly autosomal windows.
- A signal that is 0 in most windows has no spread (MAD = 0) and is **silently left out**. This happens to
  specific-SNP and specific-indel densities on some datasets.

**Code.** `add_sex_linkage_score` in `analysis.py`.

### 4.14 The verdict for the run

**Goal.** One answer: the system (`XY`, `ZW`, `none`, `ambiguous`) and whether the reference holds the
sex-limited sequence.

**Why this way.** Isolated windows of every class appear by chance, and BIC is over-confident. So the
verdict counts **blocks**: runs of consecutive windows spanning at least `--sex-min-block` bp (default
twice the window size).

Block kinds, per system: sex-limited depth, hemizygous depth, and frequency posterior above the threshold.
**Genome-wide support** means: BIC favours the system on all sites, ΔBIC is also negative on thinned
sites, and, with at least 20 bootstrap replicates, p < 0.05.

```mermaid
flowchart TD
    C["A system is a candidate if it has any block or genome-wide support"] --> Q1{"Both XY and ZW candidates?"}
    Q1 -- yes --> amb["ambiguous"]
    Q1 -- no --> Q2{"Exactly one candidate?"}
    Q2 -- yes --> Q3{"It has a depth block,<br/>or genome-wide support?"}
    Q3 -- yes --> sys["that system"]
    Q3 -- no --> amb2["ambiguous (frequency blocks only)"]
    Q2 -- no --> Q4{"BIC favours a system<br/>on all sites?"}
    Q4 -- yes --> amb3["ambiguous"]
    Q4 -- no --> none["none"]
```

| Reference genome | Rule | XY means | ZW means |
|---|---|---|---|
| heterogametic | a sex-limited block exists | male reference | female reference |
| homogametic | hemizygous blocks, no sex-limited block | female reference | male reference |
| undetermined | neither, or no system called | | |

With `--sex-model off` there is no verdict. With `--region` it is `ambiguous`.

**Drawbacks.**
- The block length and the rules were **not calibrated by simulation**; the default was set on a few local
  datasets, where blocks of a single window let noise support both systems.
- A frequency block alone is enough to block the other system, but not enough to call one.
- A B chromosome limited to one sex is reported as Y or W sequence (a note is added without genome-wide
  support).
- Contigs shorter than a block never count.
- The reference sex describes the assembled sequence, not the sequenced individual.

**Code.** `infer_sex_system` in `sexsystem.py`.

---

## 5. Two worked examples

20 females and 20 males, 30 reads per pool at each site, $e$ = 0.001, $\varphi_0$ = 0, $\rho$ = 0.5. All
numbers come from the package; the script is at the end of this section.

### One site

| Site (reads of *b* out of 30: female, male) | ln B autosomal | ln B XY | ln B ZW | Posterior A / XY / ZW (no prior) |
|---|---|---|---|---|
| 0, 15: female fixed, male half | −10.67 | −2.66 | −8.68 | 0.000 / **0.997** / 0.002 |
| 15, 15: equal | −4.44 | −7.31 | −7.31 | **0.898** / 0.051 / 0.051 |
| 3, 6: weak contrast | −4.08 | −6.52 | −5.11 | **0.693** / 0.060 / 0.247 |

(Less negative is better.) Four things to notice:

1. For the first site, the best subtypes are XY2 and XY3 with $f=1$: both describe the same **fixed X–Y
   difference**, and score the same (ln M = −1.96). This is why such a site says nothing about $\rho$.
2. With a prior of 0.2 % XY sites, the first site drops from 0.997 to **0.856**.
3. An autosomal-looking site still gives XY 0.05, not 0.
4. The weak third site leans to ZW over XY: the female frequency (0.1) is half the male one (0.2), which
   is the ZW1 pattern (female $f/2$, male $f$).

### One window

Mix the first site (XY-like) with the second (autosomal-like) in a window of 10 sites:

| XY-like + autosomal-like sites | Posterior A / XY / ZW | log10 BF (XY) |
|---|---|---|
| 10 + 0 | 0.000 / 0.997 / 0.002 | 3.48 |
| 5 + 5 | 0.068 / 0.888 / 0.044 | 1.12 |
| 2 + 8 | 0.607 / 0.303 / 0.091 | −0.30 |
| 1 + 9 | 0.794 / 0.133 / 0.073 | −0.77 |
| 0 + 10 | 0.898 / 0.051 / 0.051 | −1.25 |

The geometric mean makes the window depend on the **share** of sex-linked sites. Half are enough here; two
in ten are not. Real sites are noisier than these two idealised ones.

<details>
<summary>Script</summary>

```python
import numpy as np
from pypsass.sexmodel import PoolModel, log_likelihoods, log_types, type_posteriors

sites = np.array([[0, 30, 15, 30], [15, 30, 15, 30], [3, 30, 6, 30]])  # k_F n_F k_M n_M
log_m, f = log_likelihoods(sites, 0.001, 0.0, PoolModel(20, 20))
log_b = log_types(log_m, {"xy": 0.5, "zw": 0.5})
print(log_b)
print(type_posteriors(log_b, ("xy", "zw")))
print(type_posteriors(log_b[[0]], ("xy", "zw"), {"a": 0.996, "xy": 0.002, "zw": 0.002}))
for xy in (10, 5, 2, 1, 0):  # windows of 10 sites
    mean = (xy * log_b[0] + (10 - xy) * log_b[1]) / 10
    print(xy, type_posteriors(mean[None], ("xy", "zw")), (mean[1] - mean[0]) / np.log(10))
```
</details>

---

## 6. What the simulations show

The simulated data follow the model's own assumptions. Good results show that **the estimation works, not
that real data behave this way**. There is no linkage, recombination, selection or read mapping. Full
tables are in [`sex_model.md`](sex_model.md#results).

![Synthetic genome: an autosome and a sex chromosome with a pseudo-autosomal region, a young and an old stratum.](sex_model_figures/synthetic-genome-an-autosome-and-a-sex-chromosome.svg)

On this synthetic genome, frequencies find the young stratum, depth the old one, and the integrated
posterior both:

![Frequency posterior along chrS](sex_model_figures/frequency-posterior-along-chrs.svg)
![Depth posterior along chrS](sex_model_figures/depth-posterior-along-chrs.svg)
![Integrated posterior along chrS](sex_model_figures/integrated-posterior-along-chrs.svg)

**How much of a window must be sex-linked?** Share of 50-site windows reaching 0.5 (frequency posterior):

| Share of gametologous sites | 10 individuals, depth 20 | 20 individuals, depth 50 | 50 individuals, depth 100 |
|---|---|---|---|
| 10 % | 0 % | 0 % | 2 % |
| 30 % | 1 % | 24 % | 86 % |
| 50 % | 15 % | 88 % | 100 % |
| 80 % | 69 % | 100 % | 100 % |
| 100 % | 89 % | 100 % | 100 % |

Pools and depth set what can be found. With 5 individuals per pool, only 28 % to 63 % of fully
gametologous windows reached 0.5.

**Single sites** are much weaker than windows: area under the ROC curve 0.66 to 0.94 across the grid (0.5
is chance). Prior-weighted site probabilities tend to be a little **under-confident** at 20 individuals
and depth 50 (for example, predicted 0.54 was correct 75 % of the time).

**Depth.**

| Situation | Result |
|---|---|
| hemizygous windows with little noise | about 99 to 100 % classified correctly |
| sex-limited sequence at 0.25 of the median or more, little leakage | 98 to 100 % found |
| sex-limited sequence at 0.1 | not found (below the cut-off) |
| no sex-linkage, both pools low and one lower | about 9 % **falsely** sex-limited |
| very noisy autosomal windows | about 15 % falsely hemizygous |
| mismapped reads with low mapping quality | removed by the quality filter, from copy number 0.25 |
| mismapped reads with high mapping quality | pass any filter: `outlier`, or a **wrong** call |

**Never tested:** linkage (coalescent simulations), mapping bias on SNPs, mis-sexed individuals, unequal
DNA contributions, and any real dataset with a known sex-determining region.

---

## 7. Limits at a glance

| Limit | Effect | What to check |
|---|---|---|
| one pool per sex, no replicate | every library difference is confounded with sex | depth and GC of both libraries; contamination |
| pools from different populations | false differentiation genome-wide | sampling design; large over-dispersion; XY and ZW sites both common under XY+ZW |
| small pools | little power; overestimated π at low depth | use pools of 10 or more with depth 20 or more |
| wrong pool size | too large gives false positives | give it only if you trust it |
| linked sites | BIC over-confident | thinned ΔBIC, bootstrap |
| ρ biased upwards | Y diversity looks too low | do not interpret ρ |
| sex-linked share large or scattered | π underestimated | look at windows, not π |
| hemizygous, paralog, haploid sites | look autosomal in frequencies | depth tracks |
| depth assumes a mostly autosomal genome | classes shift or blur | avoid `--region` for depth |
| mismapping | wrong depth class, intermediate frequencies | `avg_mapq_*`, `prop_multimap_*`, a mask |
| mis-sexed individual | weakens fixed differences | cannot be detected from pools |
| B chromosome | same depth signal as Y or W | cytology or PCR in individuals |
| choice of reference | mapping to the homogametic sex is recommended; an assembly with both copies splits the signal | which haplotype was used |

---

## 8. How to read a result

```mermaid
flowchart TD
    V["Verdict of the run and its reason"] --> M["Summary sheet: selected model, ΔBIC, thinned ΔBIC"]
    M --> W["Windows with sex_call other than autosomal"]
    W --> B{"Do they form blocks on one or a few contigs?"}
    B -- no --> n["Treat as noise"]
    B -- yes --> D["Look at depth_female, depth_male, MAPQ, multimapping"]
    D --> R["Rerun with another --min-map-quality or a mask"]
    R --> K["Confirm candidates independently, e.g. PCR on sexed individuals"]
```

Checklist when frequencies and depth disagree:

1. Which model was selected genome-wide?
2. How many sites support the window (`n_sites_model`)?
3. Look at `depth_female` and `depth_male` themselves, not only their ratio.
4. Check `prop_multimap_*` and `avg_mapq_*`.
5. Compare runs with different `--min-map-quality`, or with a `--mask`.
6. Judge whole blocks or contigs, never single windows.

To compare Z, W and X references across two haplotype assemblies, see
[Hypothesis-driven sex linkage](../README.md#hypothesis-driven-sex-linkage) in the README.

## References

- Käfer J, Lartillot N, Marais GAB, Picard F (2021) Detecting sex-linked genes using genotyped
  individuals sampled in natural populations. *Genetics* 218: iyab053.
- Futschik A, Schlötterer C (2010) The next generation of molecular markers from massively parallel
  sequencing of pooled DNA samples. *Genetics* 186: 207–218.
- Ferretti L, Ramos-Onsins SE, Pérez-Enciso M (2013) Population genomics from pool sequencing. *Mol Ecol*
  22: 5561–5576.
