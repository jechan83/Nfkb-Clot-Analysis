# Review packet v2: Poisson-vs-ambient clone calling vs Gaussian-mixture callers (lentibc 0.4.1, 9,206-cell run)

## 0. Instructions to the reviewer
Act as an adversarial reviewer. For each ledger row say whether the evidence supports the claim, and flag circularity, claims the evidence
does not reach, straw-man implementations, alternative explanations and missing tests. Do not accept "fewer calls" as evidence. Appendix D is
the full validation report with every number; this packet replaces v1 (archived), whose claim list had grown stale.

## 1. Setting and callers
10x data from in-vivo lung tumours infected with a pooled lentiviral library (17 hairpin tags x random 15-base clone barcodes), six
hashtagged mice in one lane. Unit: UMIs per (cell, clone) pair (9,206 filtered cells, 898,405 observed pairs, 273,570 non-cell barcodes).
**Poisson (default):** expected ambient count = cell total x the clone's share in non-cell droplets; P(X >= k) with Benjamini-Hochberg over every
cell x clone pair (7.27M), q < 1e-3 and k >= 2: 2,062 pairs in the pipeline run (1,988 singlet cells) and 2,067 pairs in the analysis table, which uses the 9,202 cells with data (2,030 cells); the analyses below use the 2,067 table. **GMMs tested (all mine):** G1 pooled 1-D on log2(UMI); G2 + FDR;
G3 on log2(UMI/expected); G4 on log2(UMI/cell total); G5 per clone; G6 Cell Ranger-style (per clone, 2 components, log10(UMI+1) across all cells
including zeros; I could not confirm a minimum-UMI rule in Cell Ranger's default, and tested floors of 3, 5, 10); G7 2-D on (log2 UMI, log2 expected).
**EM mixture** (zero-truncated Poisson noise + lognormal signal, multi-start): exploratory, off by default.

## 2. Evidence ledger (single, current)
| # | Claim | Evidence | Independent of the caller? | Status |
|---|---|---|---|---|
| E1 | The tested GMMs overcall | 90-100% of called cells multi-clone (implied 7-50 infections per cell vs 0.04); G6 with a 3-UMI floor still calls 87% of cells (93% multi-clone) | Uses a low-MOI prior | Strong for these configurations; not all possible mixtures |
| E2 | Mean ambient calibration | observed/expected 1.00 in held-out empties; 0.70-1.00 by depth in cells | Partly (empties vs cells) | Mean only; see E3 |
| E3 | **Tail calibration** | In non-cell droplets observed/expected tail exceedances reach 12x at 1e-5, 99x at 1e-6 and 6,457x at 1e-8 for depth 4-9 (49,400x for depth 10-49); 4,146 of 273,570 empties (1.5%) hold a single-clone burst (median 10 UMIs, max 133) with no cellular RNA | Yes (held-out droplets) | **Not calibrated; nominal 0.1% FDR is invalid for burst noise** |
| E4 | Poisson calls are confined to one mouse | 259/273 clones (94.9%); by clone size 97.9 / 91.8 / 96.8 / 90.6% vs chance 23.5 / 7.1 / 1.8 / 0.08%; 98.5% after excluding 10 low-complexity-barcode clones; weak (<= 30 UMI) calls also confined | Yes (hashtags never used to call) | Strong; singletons untestable |
| E5 | Poisson calls show target knockdown (shRNA level) | pooled -0.128 (clustered CI -0.157, -0.103), 13/13 targets; by mouse -0.117 (leave-one-out -0.131 to -0.108, I^2 3%); permutation p 0.002; placebo -0.011 | Yes | Strong for shRNA identity; not for the clone barcode; no cell-state adjustment |
| E6 | Calls are stable | alpha 1e-2..1e-4 x min UMI 2..5: 98.6-100% overlap; ambient from shallow empties 99.9-100%; 50% thinning keeps 95.4% (2-9 UMI calls 42-50%) | No | Stability, not correctness |
| E7 | Exposure adjustment | removing called clones from the exposure changes 1 of 2,067 calls | No | Does not exclude other recall losses |
| E8 | **Burst susceptibility** | adding real empty-droplet bursts to cells and rerunning the test: 4.0% of calls would be burst-driven at the empties' rate (1.3% at 0.5%, 7.5% at 3%); P(called) 41/11/3% for <= 5 UMI bursts in shallow/middle/deep cells, ~100% above 20 UMIs | Model-based | Burst rate in cells unknown; weak calls most exposed |
| E9 | Stricter nulls drop real clones | calls dropped by NB (phi 0.5-5) or burst-mixture nulls are 82-100% mouse-confined (chance ~10-12%) and carry 41-112% of the retained knockdown effect (ratio of dropped to retained pooled effect) | Yes | Supports keeping Poisson; some false calls remain at the weak end |
| E10 | EM extras | 185 pairs (EM 2,251 = 2,066 shared + 185; Poisson 2,067 = 2,066 + 1); 0 of 9 clones with >= 3 cells confined; knockdown -0.051 vs minimum detectable 0.124 | Yes | **Unresolved but unsupported**; removed from defaults |
| E11 | Recall | 93 cells assigned only by the earlier method show full knockdown (-0.143): Poisson misses carriers whose cassette UMIs sit at ambient level in deep cells; 594 Poisson-only cells show -0.097 | Yes | Recall incomplete; the methods are complementary |
| E12 | The earlier (partly GMM) calls are stricter, not better | at matched numbers of cells the effect is flat for Poisson (-0.128 to -0.145) and the earlier sets (-0.144 to -0.152) lie within its CI | Yes | Supported |

## 3. Position
**Supported:** the tested GMMs overcall; Poisson-selected cells show shRNA-level knockdown and mouse-restricted clones; stricter available nulls discard mostly real clones; EM extras lack support. **Not supported:** a calibrated FDR for Poisson (E3), high recall (E11), clone-barcode-level correctness. **Conditional:** weak (<= 20 UMI) calls are the most exposed to burst contamination (E8) yet are mostly mouse-confined and carry knockdown (E4, E5); a plausible false share of about 4% under the empties' burst rate.

## 4. Tests: completed vs remaining
Completed: BH universe; exposure variants; held-out empties (mean and tail); NB and burst-mixture nulls with adjudication; spike-in; size-stratified confinement; knockdown with clone-clustered SEs, mouse-level and permutation checks; thinning; thresholds; GMM variants incl. CR-style floors; gene-expression check of the empties. Remaining: cell-state adjustment (no labels yet); a Dirichlet-multinomial (EmptyDrops-style) null; UMI-policy audit (needs a reparse); burst prevalence in cells (unidentifiable from existing data); downstream lineage sensitivity.

## Appendix A. Version history
0.2.0 run record, cache check, cell-list guard. 0.3.0 BH over all pairs, exposure and NB options, multi-start EM, 9,206-cell filtered list. 0.4.0 EM tiers opt-in (default calls unchanged). 0.4.1 analysis modules (stratified confinement, knockdown rigor, burst, nulls); calling unchanged.
## Appendix B. Historical 7,114-cell run (superseded)
Pickle cell list (subset of the 9,206): 1,873 called cells, 1,911 pairs before the BH correction; kept only for continuity.
## Appendix D. Full validation report (current)

### Validation report (lentibc 0.3.0): what was checked, what held up, what did not

Data: full run on the 9,206 Cell Ranger filtered cells (`out_final_filt`, 4,258,858 molecules, 898,405 observed cell x clone pairs,
273,570 non-cell barcodes). Everything here uses existing data; there is **no ground truth**, so these are consistency, calibration and
robustness checks, not measurements of precision or recall. Commands: `python -m lentibc.audit {exposure,disagreement,null,sensitivity,empties,benchmark}`,
`python -m lentibc.robustness`; outputs in `<run>/audit/`.

> **Update (0.4.0): the EM medium/low tiers were dropped from the default outputs** (still available with `--em-tiers`). Mouse confinement (18.2% vs 15.4% by chance) and knockdown (no detectable effect) both found no signal in their extras; sections 7 and 10 give the evidence. The high tier is unchanged: identical calls and pairs to 0.3.0.

## 1. Bottom line
| Claim | Status |
|---|---|
| The tested GMM callers badly overcall (1-D, per-clone, Cell Ranger-style, and a covariate-aware 2-D GMM) | **Supported.** 90-100% of their called cells carry >=2 clones (implied 7-50 infections per cell vs 0.04 for Poisson); their extra calls sit at observed ~ expected. I found no GMM configuration that passes. |
| Poisson-vs-ambient (high tier) calls are insensitive to thresholds, the ambient profile and the exposure definition | **Supported** (sections 3, 5, 6). |
| Strong Poisson calls are stable to losing molecules | **Supported for calls with >=50 UMIs** (~2/3 of calls); 2-9 UMI calls are fragile. |
| Poisson is well calibrated in the tail at cell-like depths | **Not established.** Empties cannot reach cell depths and contain clone-dominated droplets (section 4). |
| The EM-based medium/low tiers are reliable | **Not established.** Single-start EM results were not reproducible (six optima); it is now multi-start, but its noise model still ignores clumpy ambient and it has not been validated (section 7). Treat as exploratory. |
| Poisson recall / accuracy | **Unknown.** Needs independent truth (your knockdown / hashing data). |

## 2. Multiple-testing universe (critique #1)
`call_presence` ran Benjamini-Hochberg over the 898,405 observed pairs, but the hypotheses are every cell x clone pair (9,206 cells x 790 clones = 7.27M, 8.1x more; zero-count pairs have p = 1 and only enlarge m).
Corrected (now the default, `--universe all`): 2,097 -> 2,067 pairs (-30, none gained; median 6 UMIs); a zero-truncated variant gives 2,072. Called cells 2,057 -> 2,025; every cell called in both has the same shRNA and clone.

## 3. Exposure bias (critique #5) - the adjustment changes almost nothing
Hypothesis: the expected background uses the cell's total UMIs, which include real-clone UMIs, so deep cells are under-called.
Excluding called clones from each cell's exposure (iterated) changes **1 of 2,067 calls**. Of 24,881 uncalled pairs with >=10 UMIs only 1 becomes significant; their observed/expected is 1.0 (10-90%: 0.4-1.6) with total exposure and 1.2 (0.86-1.77) after correction, i.e. ambient level. `--exposure excl_called` exists but is not the default.
This establishes only that removing already-called clones from the exposure barely changes the current call set; it does not exclude recall losses from other causes (section 10.2: 93 cells your earlier method assigns are missed by Poisson in deep cells). Likewise the threshold stability in section 6 shows the calls are stable, not that they are correct.

## 4. Held-out empty droplets as a null (critique #2)
Empties split 50/50; ambient profile from one half, tests on the other. Mean calibration is good (observed/expected 1.00; most abundant quarter of clones 1.001).

| depth stratum | droplets | tail exceedance / nominal at 1e-3 | at 1e-4 | effective overdispersion phi |
|---|---|---|---|---|
| 1 UMI | 96,820 | 0.06 | 0.08 | 0 |
| 2-3 | 30,779 | 0.10 | 0.41 | 3 |
| 4-9 | 7,466 | 0.21 | 1.5 | 12 |
| 10-49 | 1,630 | 0.60 | 5.6 | 50 |
| 50+ | 90 | 0.58 | 5.4 | 40 |
| pseudo-droplets, depth ~50 / 100 / 200 / 500 (pooled empties) | 1000 / 1000 / 1000 / 488 | 0.52 / 0.90 / 1.4 / 2.5 | 3.3 / 5.7 / 9.5 / 18 | 5.2 / 2.5 / 1.4 / 0.6 |

(ratio < 1 is conservative; discrete counts make Poisson conservative at small means.)
**Limits.** Empties are shallow (median 1 molecule, max 206; cells median 160), so direct validation covers only the shallowest ~20% of cells; deeper depths use pooled pseudo-droplets, which hide droplet heterogeneity (a pass would be necessary, not sufficient).
**The empties are not clean negatives.** The pipeline's own test calls a clone in 4,146 of 273,570 non-cell droplets (1.5%; cross-fitted, `audit/empty_droplet_calls.csv`). Every one is single-clone, the called clone holds a median 83% of the droplet, with a median of only 10 UMIs (cells: 110). Droplets with >=10 molecules (3,450) hold 16.7% of all non-cell molecules and 46% are >=80% one clone. These are either real low-quality cells that the cell list excluded or debris/lysed-cell droplets; this file cannot tell which. **The gene-expression data can:** compare their library size, genes and %mito with cells and with uncalled empties. Pseudo-droplets inherit these clone-dominated droplets, so their ~1 call per droplet is not evidence that cell calls are ambient.

## 5. Sensitivity to a heavier-tailed or cleaner ambient (critiques #4, #7)
- Ambient profile estimated from shallow empties only (<=5/10/20 molecules): **99.9-100% of 2,062 calls kept.**
- Negative-binomial null (variance = e + phi e^2), calls kept:

| phi | 0.5 | 1 | 2 | 5 | 10 | 20 | 36-45 (moment estimate on empties) |
|---|---|---|---|---|---|---|---|
| % of Poisson calls kept | 92 | 85 | 73 | 55 | 43 | 31 | 17-20 |

The phi = 36-45 estimate is dominated by the clone-dominated droplets above and is applied to every cell, including deep ones far beyond any empty: treat it as a worst case, not a measurement. Pooled empties at cell-like depth give phi ~0.6-1.4, which keeps ~73-92% of calls. Calls with 2-9 UMIs are the first to go.

## 6. Robustness (critique #9)
- Thresholds: alpha 1e-2..1e-4 x min UMIs 2..5 gives 2,033-2,091 calls; 98.6-100% overlap with the default.
- Molecule thinning (retention vs the loss expected from counts alone, P(Bin(k, f) >= 2)):

| kept fraction | all calls (observed / count-only) | 2-9 UMIs | 10-49 | 50-199 | 200+ |
|---|---|---|---|---|---|
| 0.9 | 99.5 / 100 | 88-93 | 99 | 100 | 100 |
| 0.75 | 98.3 / 99.9 | 70-82 | 97 | 100 | 100 |
| 0.5 | 95.4 / 99.5 | 42-50 (expected 82) | 90 | 100 | 100 |
Non-replication of a 2-9 UMI call is not proof that it is false (it may simply lose UMIs), but those calls are the weakest.

## 7. The EM mixture and the medium/low tiers (corrected)
The EM likelihood has many local optima on real data. Nine different starts on the 9,206-cell run reached six distinct fixed points (log-likelihood -953,424 to -964,554), and two starts that differed by only five pairs (2,062 vs 2,067 Poisson calls) landed in different ones. Single-start results were therefore not reproducible.

| start | EM calls | median signal UMIs | log-likelihood |
|---|---|---|---|
| Poisson alpha 1e-2 / top 0.3% by observed/expected | 2,251 | 80 | **-953,424 (best)** |
| UMIs >= 50 | 2,596 | 44 | -955,720 |
| UMIs >= 10 / >= 20 | 2,849 | 26 | -957,449 |
| Poisson alpha 1e-3 or 1e-6 (2,067 pairs) | 2,447 | 1.5 (on the lower bound) | -960,809 |
| UMIs >= 100 | 2,823 | 1.5 (on the bound) | -964,554 |

The EM now runs from five data-driven starts and keeps the highest log-likelihood; every start is recorded in `run_info.json` under `em_mixture`, with a warning when the best is reached from only one start or sits on a bound. The best optimum is the same one the 7,114-cell run found (median signal ~80-90 UMIs, sigma ~1.9, pi 0.0027).
**Correction to an earlier statement in this project:** I reported that the 2,849-call optimum (-957,449) was "the best-likelihood solution" and that its extras sit at ambient level (observed/expected 1.2). That optimum is not the global one; the best optimum (2,251 calls) adds 185 pairs beyond the Poisson calls (median 7 UMIs) with observed/expected ~7, i.e. clearly above ambient. The ambient-like extras belong to the lower-likelihood optima. Remaining caveats: the noise model is Poisson, so heavy-tailed ambient can still be absorbed by the signal component, and the earlier "92-95% precise" figure came from simulations whose noise was Poisson by construction. **Keep treating the medium/low tiers as exploratory and use the high tier for assignments.**

## 8. Caller benchmark (critique #7; model-based vs independent metrics kept apart)
`<run>/audit/benchmark_table.csv`. Poisson (0.3.0) 2,067 pairs, 1.8% multi-clone cells, 0.04 infections/cell; negative binomial phi = 1: 1,768; EM (multi-start): 2,251, 4.1%; GMM 1-D: 128,542, 90%; GMM 2-D: 522,808, 99.9%; fixed >=5 UMIs: 89,910, 86%; >=10 UMIs: 26,884, 73%. Independent metrics (held-out-empty call rate, thinning retention) exist for Poisson only.

## 9. Still needed
1. Gene-expression check of the 4,146 called empties (section 4).
2. Per-cell mouse/hashtag identity if available (clones should be mouse-private; ambient crosses mice in a shared lane) - the best independent specificity test.
3. Knockdown of each shRNA's target in your expression data, stratified by call tier.
4. UMI-policy audit (needs `--save-packed` and one more full parse): 48% of cell+UMI groups mix identities, mostly across shRNAs.
5. An overdispersed EM noise model; a simulator with clumpy ambient.

## 10. Gene-expression checks (your own data): called empties and knockdown
Inputs: `raw_feature_bc_matrix.h5` (verified identical to the filtered matrix for all 9,206 cells: same UMIs and detected genes, so same run) and `allmice-noSCT.h5ad` (6,096 QC-passing, hashtag-singlet cells; log-normalised; six mice).
### 10.1 What are the 4,146 clone-dominated non-cell droplets? (optional check, needs the raw matrix)
| group | barcodes | median gene UMIs | % with >= 1000 UMIs | % with zero UMIs |
|---|---|---|---|---|
| filtered cells passing your QC | 7,114 | 10,067 | 99.5 | 0 |
| filtered cells failing your QC | 2,092 | 2,996 | 87.1 | 0 |
| **called empties** | 4,146 (77% are in the raw matrix; absent = 0 UMIs) | **1** | **0.0** | 37.4 |
| uncalled empties, depth-matched on lentiviral reads | 2,496 (short in the 10-49 / 50+ bins: nearly all deep empties are called) | 21 | 7.9 | 8.7 |
| barcodes with no lentiviral reads (sample) | 50,000 | 1 | 0.0 | 37.9 |
**They are not low-quality cells.** They have the gene-expression content of ordinary empties, so a single clone's lentiviral RNA lands in droplets that contain almost no cellular RNA: the ambient lentiviral signal is clumpy at the droplet level, which is why a Poisson null on the pooled profile understates its tail. Clone counts in these droplets: median 10, 90th percentile 30, 99th percentile 69, maximum 133. Of the 2,062 Poisson cell calls, **48% exceed 133 UMIs, 59% exceed 69, 77% exceed 30.** (Absolute counts are not strictly comparable across droplet types, since cells capture more.) Output: `audit/expression/`.
### 10.2 Knockdown of the target gene (independent biological readout; design corrected, see 10.4)
Per hairpin vs control hairpins (shRenilla, shPatch), OLS on log-normalised expression adjusted for mouse, log library size and %mito (HC3 SE), pooled over targets by inverse variance. Negative = knockdown. **Controls are one shared set of 146 high-confidence control cells** (control singlet, top clone > 133 UMIs, same call in your earlier assignment); a placebo (no-call cells labelled by their unique top ambient clone) must come out null.
| evidence set | cells | pooled effect (95% CI) | targets negative | sign-test p |
|---|---|---|---|---|
| Poisson singlets, all | 1,228 | -0.128 (-0.156, -0.100) | 13 / 13 | 0.0002 |
| top clone <= 30 UMIs | 248 | -0.076 (-0.133, -0.019) | 7 / 9 | 0.18 |
| 31-69 UMIs | 215 | -0.124 (-0.173, -0.076) | 10 / 10 | 0.002 |
| 70-133 UMIs | 131 | -0.165 (-0.217, -0.113) | 7 / 7 | 0.016 |
| > 133 UMIs | 634 | -0.132 (-0.164, -0.099) | 12 / 13 | 0.003 |
| your earlier assignment (cLibrary) | 727 | -0.146 (-0.175, -0.116) | 13 / 13 | 0.0002 |
| Poisson singlet AND your assignment | 634 | -0.142 (-0.173, -0.112) | 12 / 13 | 0.003 |
| Poisson singlet only (your assignment negative) | 594 | -0.097 (-0.135, -0.059) | 11 / 11 | 0.001 |
| your assignment only (no Poisson singlet) | 93 | -0.143 (-0.216, -0.069) | 5 / 5 | 0.06 |
| EM-only extras (medium/low tier) | 75 | -0.051 (-0.137, +0.036) | 3 / 5 | 1.0 |
| PLACEBO: no call, unique top ambient clone | 3,388 | -0.011 (-0.052, +0.030) | 5 / 9 | 1.0 |
**Reading.** (1) Poisson singlets carry clear, consistent knockdown (all 13 targets negative), and the effect is **nearly flat across call strength**: even the weakest bin (<= 30 UMIs, 20% of singlets) shows about half the effect, and everything above 30 UMIs is at the full level. The earlier "calls <= 30 UMIs show no knockdown" statement (-0.007) is **withdrawn**: it came from taking the controls from inside that weak bin (see 10.4). (2) The 594 cells only Poisson assigns show -0.097, about 70% of the agreed-set effect, so most of them are real carriers that your earlier method misses (their hairpin tag is seen in the main matrix in only 1% of cases, 88% have zero tag UMIs). (3) The 93 cells only your method assigns show full knockdown: Poisson misses them because, in these deep cells (median 212 lentiviral UMIs), the cassette UMIs for that shRNA are at ambient level (median 14 UMIs vs 12.6 expected). (4) EM-only extras show no detectable knockdown (underpowered, n = 75), consistent with 10.3. Caveats: effects are small in log units; Fhl2, Onecut2 and Lif are detected in only 6-13% of control cells (low power); Atf4 and Cldn4 have < 20 cells; no cell-state adjustment (the h5ad has no cluster labels). Output: `audit/knockdown/`.
### 10.3 One mouse per clone (hashtag mouse labels, 6 mice, 6,096 labelled cells)
A real clone lives in one mouse; ambient RNA is pooled across the mice sharing the lane. Clones called in >= 2 labelled cells, fraction confined to a single mouse, vs a permutation null (labels shuffled across cells):
| set | clones testable | confined | null | enrichment |
|---|---|---|---|---|
| Poisson calls (high tier) | 273 | **94.9%** | 10.0% | 9.5x (p = 0.001) |
| clone UMIs <= 30 / 31-69 / 70-133 / > 133 | 70 / 54 / 26 / 142 | 95.7 / 98.1 / 96.2 / 98.6% | 15.9 / 14.9 / 17.3 / 12.2% | 5.6-8.1x |
| EM-only extras (medium/low) | 22 | **18.2%** | 15.4% | 1.2x (p = 0.45) |
| GMM-only calls | 263 | **2.7%** | 1.8% | 1.5x (p = 0.28) |
| called by nobody, 2-5 UMIs | 402 | 1.5% | 1.3% | 1.2x |
Poisson calls, including the weak ones, are confined to one mouse; the GMM-only calls and the EM extras are spread across mice exactly like ambient. Limit: only clones seen in >= 2 labelled cells are testable (single-cell clones are not), which favours expanded clones.
### 10.4 Why the first knockdown design was wrong, and why your earlier calls do not do better
My first version took the controls from inside each evidence set (within-set controls). Weak sets then have weak, contaminated controls (some are not truly controls), which dilutes the contrast toward zero, and it made the Poisson calls look worse than your earlier assignment (pooled -0.096 vs -0.131; "<= 30 UMIs: -0.007"; "Poisson-only: -0.046"). A shared set of clean controls fixes that; the placebo is null under it (-0.011, vs +0.015 against all Poisson controls and -0.008 against matched controls). The within-set results are kept in `knockdown_pooled.csv` as a sensitivity analysis. **This design change was made after looking at the data**, which is why the placebo and the contamination argument were checked before adopting it.
Comparison at matched numbers of cells (clean controls; `knockdown_frontier.png`): lentibc singlets >= 2 / 30 / 133 / 300 UMIs (1,228 / 991 / 636 / 455 cells): -0.128 / -0.136 / -0.134 / -0.145; your `cLibrary` (727 cells) -0.146, `library_id` (617) -0.144, `Library` (464) -0.152. Your sets sit on the lentibc curve within the confidence intervals: **they are stricter and smaller, not more accurate**, and Poisson reaches 1,228 cells at nearly the same effect.
How your earlier calls work: `library_id` assigns a hairpin when exactly one hairpin-tag gene has >= 2 UMIs in the main matrix (a hard threshold, not a GMM); `Library` comes from the separate enriched barcode library with a per-tag GMM on log10 counts whose boundaries sit at about 50-300 counts per tag; `cLibrary` takes the consensus. The GMM works there because the unit is one tag per cell (17 tags x ~4.8K cells) with a signal one to two orders of magnitude above ambient, so its boundary acts as a high count threshold. The GMMs I tested fail on the lentiviral cassette data because the unit is 900K cell-clone pairs, 99.9% of them 1-3 UMI ambient with per-pair expectations spanning orders of magnitude. The two methods are complementary rather than ranked: each sees carriers the other misses (594 vs 93 cells); the union is more sensitive.
Practical note: no UMI filter is needed for assignment accuracy; `lenti_top_umi <= 30` (20% of singlets) has roughly half the knockdown, so filter on it only if you need the very cleanest set. Do not use the EM tiers.

## 11. Second outside review: additional analyses (lentibc 0.4.1; calling unchanged)
### 11.1 Mouse confinement stratified by clone size
The permutation null shuffles mouse labels across the 6,096 labelled cells, so each clone keeps its size and the six mice keep their unequal sizes (two random cells share a mouse with probability 0.236). Singletons are excluded (193 of 466 clones). Observed vs null, Poisson calls:
| cells per clone | clones | confined | null | z | pairs in the dominant mouse (obs / null) |
|---|---|---|---|---|---|
| 2 | 97 | 97.9% | 23.5% | 17 | 99.0% / 61.8% |
| 3 | 49 | 91.8% | 7.1% | 23 | 97.3% / 54.6% |
| 4-5 | 63 | 96.8% | 1.8% | 59 | 99.3% / 50.6% |
| >= 6 | 64 | 90.6% | 0.08% | 255 | 98.5% / 41.4% |
The headline "94.9% vs 10%" is an aggregate over sizes; stratified, enrichment grows with clone size. Of the 14 Poisson clones not confined, 10 have a low-complexity barcode (can recur across mice by chance); excluding them 259/263 = 98.5% are confined. Weak calls are confined too (clone UMIs <= 30: 97.6 / 93.8 / 88.9 / 100% by size). For clones with >= 3 cells, EM-only extras (0 of 9) and GMM-only calls (1 of 248 clones with >= 3 cells) are not confined. Mouse labels were never used to call or correct clones. Output `audit/confinement/confinement_by_size.csv`.
### 11.2 Knockdown: scale, independence, power
Effect scale: coefficient on ln(1 + normalised counts per 10,000), not log2 fold change (per-target raw percent change in mean normalised expression is also reported, -27% to -87%, unadjusted). Pooled -0.128; clone-clustered CI (-0.157, -0.103) vs HC3 (-0.156, -0.100), so clone sharing barely matters. Mouse level: five mice have estimates, pooled -0.117, leave-one-mouse-out -0.131 to -0.108, heterogeneity I^2 = 3%, every mouse negative (-0.042 to -0.173); pooled within-mouse permutation p = 0.002 (500 permutations, the minimum). Nfkb1's effect rests on one mouse; Cldn4 and Itga2 on four. Finer strength strata: 2-4 UMIs (11 cells) and 5-9 UMIs (17 cells) cannot be tested; 10-30 UMIs (220 cells) shows -0.089 (clustered CI -0.138, -0.046; 7/9 targets negative). Power: minimum detectable pooled effect (80%) is 0.041 for all Poisson singlets and 0.124 for the 75 EM-only cells, so the EM-only result (-0.051) is **unresolved**, not evidence of absence. This validates the **shRNA** assignment, not the 15-base clone identity. Cell-state adjustment is not done (no labels).
### 11.3 Clumpy empties: tail miscalibration and susceptibility of the calls
The 4,146 clone-dominated empties are the pipeline's own Poisson calls on non-cell droplets (cross-fitted profile). Observed / expected tail exceedances in non-cell droplets by lentiviral depth (1 = calibrated):
| depth | droplets | alpha 1e-3 | 1e-5 | 1e-6 | 1e-8 |
|---|---|---|---|---|---|
| 1 | 193,557 | 0.1 | 0.2 | 0 | 0 |
| 2-3 | 61,763 | 0.1 | 1.9 | 8.4 | 199 |
| 4-9 | 14,800 | 0.2 | 12 | 99 | 6,457 |
| 10-49 | 3,256 | 0.6 | 56 | 552 | 49,400 |
The mean is calibrated but the deep tail is not, and the pipeline's effective per-pair threshold sits in that tail: **the nominal q < 1e-3 is not a valid FDR for burst-type noise.** Spike-in: 4,162 real bursts (median 10 UMIs, max 133) were added to cells (clone absent from the cell) and the pipeline's test rerun (20 replicates):
| burst prevalence in cells | bursts added | called | share of all calls |
|---|---|---|---|
| 0.5% | 46 | 27.5 | 1.3% |
| 1.0% | 92 | 55.7 | 2.6% |
| 1.52% (rate in empties) | 140 | 85.7 | 4.0% |
| 3.0% | 276 | 168 | 7.5% |
P(called) falls with burst size and recipient depth: <= 5 UMIs 41% / 11% / 3% (shallow / middle / deep cells), 6-10 UMIs 82 / 61 / 33%, 11-20 UMIs 99 / 98 / 90%, above 20 UMIs about 100%. Calling bursts does not remove baseline calls. If cell droplets received bursts like empties do, about 4% of the 2,067 calls (about 86 pairs, concentrated at <= 20 UMIs) could be burst-driven; the independent bound from clones seen in several mice (7.6% of pairs, 10 of 14 non-confined clones with low-complexity barcodes) is of the same order. The burst rate in cells is **not known**; this is a susceptibility estimate. Output `audit/burst/`.
### 11.4 Do stricter nulls drop real clones? (null adjudication)
| null | calls dropped | dropped calls confined (chance ~10-12%) | knockdown of dropped (retained) |
|---|---|---|---|
| negative binomial phi 0.5 | 155 | 82% (17 clones) | -0.057 (-0.138) |
| phi 1 | 299 | 84% (31) | -0.099 (-0.135) |
| phi 2 | 531 | 89% (44) | -0.097 (-0.135) |
| phi 5 | 906 | 92% (78) | -0.095 (-0.140) |
| burst mixture eps 1e-6 | 227 (all <= 30 UMIs) | 100% (22) | -0.153 (-0.136) |
| eps 1e-5 | 717 | 93% (111) | -0.108 (-0.137) |
| eps >= 1e-3 (step) | 1,075 (all <= 133 UMIs) | 94% (159) | -0.116 (-0.133) |
The dropped calls are mouse-confined far above chance and carry most of the retained knockdown effect, so the stricter nulls mostly discard genuine clones, with some false calls mixed in at the weak end (phi 0.5 drops calls with about 40% of the retained effect). The burst-mixture null is a step function: the empirical burst floor exceeds the BH threshold for any call <= 133 UMIs once eps >= about 0.1%, and even eps = 1e-6 removes only genuine-looking calls. **Poisson is kept as the default because the available stricter nulls remove more real calls than false ones; its false-discovery rate is not the nominal 0.1%** (see 11.3).
### 11.5 Cell Ranger-style GMM and other corrections
The Cell Ranger-style variant (G6) is a per-clone two-component Gaussian mixture on log10(UMI + 1) across all cells, zeros included, as described in the community documentation I could find; I could not confirm a minimum-UMI rule in Cell Ranger's default (crispat offers an optional extra UMI cutoff with no default). Adding a floor does not rescue it: >= 1 UMI 873,098 pairs (100% of cells), >= 3 UMIs 202,228 pairs (87% of cells, 93% multi-clone), >= 5 UMIs 89,746 (74%, 86%), >= 10 UMIs 26,736 (50%, 74%). Overlaps stated explicitly: EM 2,251 = 2,066 shared with Poisson + 185 EM-only; Poisson 2,067 = 2,066 + 1 Poisson-only. The multi-clone self-consistency check (old C7) is circular and is not used as validation.
