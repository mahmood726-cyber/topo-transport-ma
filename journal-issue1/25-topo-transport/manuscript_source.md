# Does the topology of the effect-modifier space add a positivity check for transported meta-analysis? A simulation and a small real-data test of a persistent-homology certificate

**Article type:** Research (methods; simulation study and real-data evaluation; negative result).

**Author:** [OWNER TO CONFIRM: full author list and order; as a journal editor the author should consider not being sole or senior author]

**Affiliations:** [OWNER TO CONFIRM]

**ORCID:** [OWNER TO CONFIRM]

**Correspondence:** [OWNER TO CONFIRM: name and e-mail address to publish]

**Running head:** Topological positivity check for transport

**Keywords:** Meta-Analysis as Topic; Meta-Regression; Transportability; Positivity; Persistent Homology; Simulation Study

## Abstract

**Background:** Transporting a meta-analytic result to a target population by meta-regression is only defensible if the target lies where the included studies lie in the space of effect modifiers (positivity). The usual check is whether the target is inside the convex hull of the study modifier values. A convex hull cannot see a hole: a target can be inside the hull and yet far from every study. The open software `topotransport` proposes a certificate that uses persistent homology (Vietoris-Rips, bootstrap-gated H1 holes) to grade such targets as "GAP". We asked whether the topology adds anything to simpler checks.

**Methods:** A plan was written before any run (`code/PLAN.txt`, 9 December 2026, 16:40; two amendments before any result). (a) Simulation (ADEMP), 10 scenarios (disc, annulus with inner radius 0.3, 0.5, 0.7, and two clusters; 20 or 40 studies), 500 replicates each, two effect surfaces (linear and curved), 92,000 target-by-surface evaluations of the package's REML transport estimate. Targets were safe (fresh draws), outside the hull, or inside the hull in an empty region (hole or between clusters). Four checks were compared: the hull (M1), hull or nearest-neighbour distance beyond the longest minimum-spanning-tree edge, which uses no topology (M2), the package certificate (M3), and its GAP label alone (M4). (b) Real data: all pairs of study-level moderators from the datasets of the R package `metadat` that met a mechanical eligibility rule (three datasets, five pairs), plus the BCG vaccine trials, with leave-one-study-out prediction (463 targets). (c) Validation of the persistence engine against ripser and persim; GUDHI could not be run (blocked on this machine).

**Results:** The package engine agreed with ripser to 1.2e-7 (single-precision limit) on 120 random clouds and on six shapes, but torus Betti numbers were not cleanly recovered by either engine at the sample sizes tried. In simulation, targets in an empty region inside the hull were flagged by the hull in 0.07% (8 of 12,000), by the certificate in 12.2% (1,469) and by the GAP label in 0.9% (108); the nearest-neighbour rule without topology flagged exactly the same 12.2%. In 46,000 target evaluations the certificate never flagged a target that the non-topological rule passed: the persistent homology changes the label (GAP or NONE), not the decision. Targets between two clusters were missed by all checks (2.6%). With a curved effect surface, 95% interval coverage was 12.6% in empty regions and passing the certificate did not restore it (13.5%). Fresh safe targets were flagged by the hull in 36.1% and by the certificate in 22.2%. In real data one of six modifier pairs had a bootstrap-confirmed hole; no leave-one-study-out target was graded GAP; flagged targets did not have detectably worse prediction (pooled mean squared standardised error 1.26 flagged, 1.08 passed; cluster-bootstrap interval for the difference -0.22 to 1.13).

**Conclusions:** In these simulations and data the topological part of the certificate adds nothing to a nearest-neighbour-distance check, and neither check is sensitive to modest holes with 20 to 40 studies. The convex hull alone is much weaker for holes. The BCG meta-regression reproduces metafor, but the claim that persistent homology detects unsafe transport targets that simpler checks miss is not supported. The simulation is two-dimensional with one family of effect surfaces, the real-data set is small, and no human has checked the analysis.

## Introduction

A meta-analysis summarises studies, but a reader usually wants the effect in a particular population that no study enrolled. When study-level effect modifiers explain between-study variation, a meta-regression on those modifiers can be evaluated at the target population's modifier values [12,13]. This is a form of transport or generalisation of trial results to a target population [3,4,5], and the transport of network meta-analyses has been discussed [11]. It rests on positivity: the target's modifier values must be supported by the evidence base [1,2]. When they are not, the estimate is an extrapolation whose validity depends entirely on the assumed form of the regression.

Practical checks of positivity in the generalisability literature compare covariate distributions or propensity-type scores [4,5], and the long-standing simple check for extrapolation is whether the new point lies inside the convex hull of the observed covariate values [6]. Recent work addresses what to do when positivity fails [7,8,9,10]. We know of no work that asks, for meta-analysis, whether the shape of the study cloud beyond its hull should enter the decision. The convex hull has one obvious blind spot: it is blind to holes. If the studies avoid a middle region, a target in that region is inside the hull but is a pure interpolation across empty space.

Topological data analysis offers a language for such shape features [15,16]. Persistent homology records at which spatial scales connected components (H0) and loops (H1) appear and disappear in a Vietoris-Rips filtration of a point cloud [14]; bootstrap bands give a way to call a loop significant [17]. The open Python package `topotransport` (version 0.1.0) combines a REML meta-regression transport estimator with a "support certificate" that grades a target GOLD, SILVER, BRONZE, GAP or NONE, where GAP means that the convex hull accepts the target but it lies in a bootstrap-confirmed H1 hole. Its documentation claims that the certificate catches transport gaps that a convex-hull overlap check misses, and that its homology engine matches GUDHI [20] to machine precision.

**Prior work.** On 9 December 2026 we searched PubMed, arXiv and CrossRef (`results/novelty_search_log.md`). PubMed queries combining persistent homology or topological data analysis with transportability, generalisability, positivity or causal inference returned 67 records; we fetched and screened all 67 titles by keyword and read the one keyword hit, which concerns a dialogue system; none concerned positivity or transport. The same combination with meta-analysis or meta-regression returned one record (a gene co-expression analysis, not a meta-analytic method). On arXiv, persistent homology with transportability, positivity, overlap or causal inference returned 131 records, none with a keyword hit in its title; persistent homology with meta-analysis returned none. Searches for convex hull and positivity or transportability returned no relevant record. We therefore did not find a prior use of persistent homology for positivity or transport in meta-analysis. This is a statement about what these three sources and these queries returned, not a proof of priority: they do not index most software repositories, statistics-journal supplements or Embase. [OWNER TO CONFIRM: overlap with the author's other transportability projects on this machine, which was flagged and not checked here.]

**Aim.** To test, on data with known truth and on real meta-analyses, whether the topological certificate (i) detects targets whose modifier values lack support, better than the hull and than a non-topological distance check, and (ii) changes the bias or coverage of the transported estimate when it passes or fails a target. We also report where it adds nothing.

## Methods

### Design and reporting

This is a simulation study with a real-data evaluation and a software validation. Simulation reporting follows ADEMP [22] (checklist in `CHECKLIST.md`); no published guideline covers the real-data part, which is described in full instead. A written plan (`code/PLAN.txt`) was made on 9 December 2026 at 16:40 (clock of the computer used), before any simulation or real-data analysis was run. It fixed the scenarios, targets, checks, performance measures, the number of replicates and the expectations that would count against the method. Two amendments were written before any result existed (16:42 and 16:48, same file); they are listed under Deviations. The package source (`topo-transport-ma`, commit 56522b7) was treated as read-only and a copy was used.

### Transport estimator

The package fits a random-effects meta-regression of the study effects on q study-level modifiers by REML (Fisher scoring) and returns the Wald 95% interval for the regression prediction at the target's modifier vector [12,21]. It is a point-target estimand: the effect at a single modifier profile.

### Checks compared

Let X be the study modifier cloud and x* the target. Let d_nn be the distance from x* to the nearest study, s the median nearest-neighbour distance within the cloud and r_body the longest edge of the Euclidean minimum spanning tree of the cloud. The package grades x* GOLD if d_nn is at most s; otherwise GAP if x* is in the convex hull, d_nn exceeds r_body and at least one H1 feature is bootstrap-confirmed (100 bootstrap resamples, bottleneck distance, persistence above twice the 95% quantile [17]); otherwise SILVER if x* is in the hull and d_nn is at most r_body; BRONZE if outside the hull with d_nn at most r_body; otherwise NONE. GOLD and SILVER count as supported. Four checks were compared, each producing "pass" or "flag":

- M0, no check;
- M1, the convex hull (flag if x* is outside the hull; Delaunay test);
- M2, hull or distance: flag if x* is outside the hull or d_nn exceeds r_body. This uses no persistent homology;
- M3, the package certificate (flag unless GOLD or SILVER);
- M4, the GAP label alone (flag only if graded GAP).

Reading `support.py` before any run showed that a target with d_nn above r_body is graded GAP or NONE, and both are "not supported", so M3's pass or fail does not depend on the homology. Only the label does. This was noted in the plan (Amendment 2) and was measured, not assumed, in the simulation.

### Simulation (ADEMP)

**Aims.** As above.

**Data-generating mechanisms.** Two effect modifiers. Study modifiers were drawn uniformly (by area) on a disc of radius 1 (scenario "disc"); on an annulus with outer radius 1 and inner radius rho of 0.3, 0.5 or 0.7 ("annulus"); or on two discs of radius 0.3 centred at (-1,0) and (1,0) ("two clusters"). The number of studies k was 20 or 40. Study effects were y_i = tau(x_i) + u_i + e_i with tau(x) = 0.30 + 0.20 x1 - 0.10 x2 + gamma (x1^2 + x2^2), u_i ~ N(0, 0.02), e_i ~ N(0, v_i) and v_i ~ U(0.01, 0.05). The effect surface was linear (gamma = 0; the regression is correctly specified) or curved (gamma = 0.30; it is not). The same clouds and noise were used for both surfaces.

**Targets.** Per replicate: four SAFE targets (fresh draws from the study distribution); two OUT targets outside the hull (disc and annulus: radius 1.5 and 2.0 at random angles; two clusters: (±2.2, 0) and (0, ±1.5)); in the annulus scenarios four HOLE targets uniform in the disc of radius 0.8 rho around the origin; in the two-cluster scenario four GAP0 targets uniform in the box [-0.4, 0.4] x [-0.2, 0.2] between the clusters. OUT, HOLE and GAP0 targets are "unsafe" because the study distribution has zero density there; this label is a definition of the design, not an outcome. The true effect at each target is tau(x*).

**Estimands and methods.** The estimand is tau(x*). The estimator is the package's REML meta-regression linear in the modifiers; the checks are M0 to M4.

**Performance measures.** For each check, the proportion of targets flagged by target type (sensitivity for unsafe types; one minus specificity for safe), with Monte Carlo standard errors computed from replicate-level means; bias, root mean squared error (RMSE) and coverage of the Wald interval among targets that pass and that are flagged; a secondary label "materially biased" (absolute error above 0.10) with the probability of flagging given such an error. There were 10 scenario cells, 500 replicates each (SeedSequence of cell and replicate number), 100 bootstrap resamples per cloud and 92,000 rows (46,000 targets by two surfaces).

### Persistence engine validation

In a scratch virtual environment we installed ripser 0.6.15 [18,19], persim 0.4.3 and gudhi 3.13.0 [20]. GUDHI installed but its compiled module is blocked by Windows Application Control, so GUDHI parity could not be run. Ripser and persim were used as the independent reference. We compared the package's H0 and H1 diagrams with ripser on 120 random Gaussian clouds (n from 8 to 40, dimension 2 or 3), the package bottleneck distance with persim on 100 pairs of diagrams, and recovery of known shapes (unit square, circle, noisy circle, two clusters, annulus, a random torus sample). For speed (the pure-Python engine needs about 35 seconds for one 40-point cloud with 100 resamples) the simulation and real-data runs used ripser and persim inside the same bootstrap algorithm; equivalence of that fast path with the package's `certify_support` was checked on 40 clouds and 160 targets. The package's own unit tests were run on a copy.

### Real-data evaluation

**Source and licence.** The datasets of the R package `metadat` 1.6.0 (licence GPL >= 2; each dataset's original source is cited in its documentation), read with R 4.6.0 and `metafor` 5.0-1 (GPL >= 2). **Eligibility rule** (set in the plan, applied mechanically by `code/01_extract_real.R`): a dataset with columns yi and vi, at least 20 complete studies, and at least two numeric study-level moderators with at least 8 distinct values and at most 10% missing, excluding identifier, sample-size and outcome-summary columns, and datasets with more than 150 rows (compute). The first version of the exclusion list let identifier, size and outcome-derived columns through (for example odds-ratio columns and group means); after reading only column names and help pages we extended the list (Amendment 1, before any hole count or prediction result). Of 114 datasets, 95 had no yi and vi, 4 were not data frames, 4 had fewer than 20 studies, 1 had more than 150 rows, 7 had fewer than two eligible moderators, and 3 were eligible: `dat.bangertdrowns2004` [24] (year, length; 46 complete studies), `dat.kalaian1996` [25] (year, hours of coaching; 65) and `dat.tannersmith2016` [26] (age at first and second assessment, proportion male; 113 effect sizes from 17 studies, so effects are dependent). All pairs of eligible moderators were analysed (1 + 1 + 3 pairs). The BCG vaccine trials [23] (`dat.bcg`, 13 trials, effect log risk ratio computed from the counts with `escalc`) were added as the worked example with the pair absolute latitude and log baseline risk. The BCG data have no yi and vi columns and so do not meet the rule; they are analysed because they are the package's reference example.

**Analysis.** Moderators were standardised to unit standard deviation within each training set. For each pair we counted H1 features and bootstrap-confirmed holes on the full cloud. We then did leave-one-study-out (LOSO) prediction: all rows of one study were left out; the regression was fitted to the rest; each left-out row's modifiers were the target; the certificate was computed on the training cloud; the standardised prediction error was z = (y - prediction) / sqrt(v + tau2 + se_prediction^2). We report, by check, the proportion flagged, the coverage of the 95% prediction interval and the mean z^2 (1 is calibrated) among flagged and passed targets, and a cluster bootstrap over the six pairs (2,000 resamples) for the pooled difference. Real data have no known target effect, so this tests prediction of study results, not the transport estimand itself.

### Software

Python 3.13 with numpy, scipy and pandas for the analysis; the scratch environment (ripser, persim) for the persistence steps. All scripts are in `code/`; see `CHECKS.md` for the command that produced every number. At most two worker processes were used; each run is restartable (per-cell output files).

### Deviations from the plan

(1) The persistence step in the simulation and real-data runs used ripser instead of the package's pure-Python engine, justified by the equivalence checks (Amendment 2). (2) The eligibility exclusion list was extended before any analysis (Amendment 1). (3) The real-data cluster bootstrap is over six modifier pairs, not over datasets (three datasets would give an uninformative bootstrap).

## Results

### Engine validation

Against ripser, the package's diagrams differed by at most 1.2e-7 (H0) and 1.2e-7 (H1) over 120 random clouds, with no cloud above a tolerance of 1e-6 (ripser works in single precision), and the package bottleneck distance equalled persim's in all 100 pairs (maximum difference 0). Both engines gave one long H1 bar for a circle (n = 60) and a noisy circle and for the annulus sample, one long H0 bar for two clusters, and H1 = [1, sqrt 2] for the unit square. For a random torus sample (n = 300, edge cap 1.5) the two engines agreed (77 bars each, maximum difference 5.2e-8), but neither showed two dominant H1 bars (22 bars exceeded a quarter of the longest); recovery of torus Betti numbers was therefore not demonstrated, only agreement between engines. GUDHI parity was not reproduced. The fast path equalled `certify_support` on all 160 target cases (0 grade differences, 0 differences in the number of confirmed holes). In the package's own tests on a copy, the 9 tests of `test_transport.py` passed and `test_homology.py` (which compares with GUDHI) was skipped because GUDHI cannot be imported; `test_support.py` and `test_integration.py` did not finish within the 170 s limit we set for each (pure-Python bootstrap; 2 and 1 tests had passed when stopped), so they are not counted as passed.

For BCG (13 trials), the package's REML fit on absolute latitude gave intercept 0.25147, slope -0.02910 and tau2 0.07635; metafor gave 0.25146, -0.02910 and 0.07635. With latitude and log baseline risk, the package gave -0.63375, -0.01974, -0.13839 and tau2 0.12395, metafor the same to the printed five decimals.

### Detection of unsafe targets

Table 1 gives the proportion flagged by scenario. Pooled over scenarios and numbers of studies (Figure 2 shows k = 40):

- **Outside the hull** (10,000 targets): all checks flagged 100%, as expected.
- **Empty region inside the hull** (12,000 annulus HOLE targets): the hull flagged 0.07% (8); the certificate (M3) 12.2% (1,469); the GAP label (M4) 0.9% (108); the distance rule without topology (M2) also 12.2%, identical to M3. Sensitivity rose with hole size and number of studies: for inner radius 0.3, M3 flagged 0.8% (k = 20) and 3.0% (k = 40); for 0.7, 8.5% and 35.5%; the GAP label reached 5.2% at best (inner radius 0.7, k = 40). A confirmed H1 hole was found in 15.2% of replicates at inner radius 0.7 and k = 40, 1.2% at 0.5 and k = 40, and at most 0.2% in every other cell.
- **Between two clusters** (4,000 GAP0 targets): the hull, M2 and M3 flagged 2.6% (102); M4 flagged none. The gap is an H0 feature; the certificate's GAP label needs H1.
- **Safe targets** (20,000 fresh draws): the hull flagged 36.1%, M2 36.1%, M3 22.2%, M4 0.005%. A fresh draw from the study distribution is frequently outside the hull of 20 to 40 studies, so the hull is conservative about safe targets in small samples (38 to 52% at k = 20; 26 to 34% at k = 40). The certificate's lower rate comes from the GOLD rule (a target within the median nearest-neighbour distance of a study passes even outside the hull), which is also not topological.

**Does the topology change a decision?** Among 46,000 target evaluations, the certificate flagged none that the non-topological rule M2 passed (0 of 46,000); M2 flagged and the certificate passed 6.1% of targets (2,786 of 46,000), all of them graded GOLD and outside the hull, that is, because of the GOLD rule. The GAP label was assigned to 109 targets (0.24%), each already flagged by M2 (as NONE it would have been flagged anyway). The persistent homology contributes a label for the reason, not a different decision.

{{TABLE1}}

### Bias and coverage of the transported estimate

With a linear effect surface (correctly specified regression), the 95% Wald interval covered 93.6 to 94.0% in every target class and was unaffected by whether the certificate passed or flagged (Table 2). Misspecification-free extrapolation is therefore harmless in this design, and flagging does not improve any estimation property; flagged targets had larger RMSE only because they are further from the data (safe targets: 0.096 flagged, 0.072 passed).

With a curved surface (misspecified regression), coverage was 80.0% for safe targets (bias -0.004), 11.4% outside the hull (bias -0.759) and 12.6% in empty regions inside the hull (bias +0.193). Passing the certificate did not restore coverage in empty regions: 13.5% among the 14,429 passed targets against 3.9% among the 1,571 flagged. Where the certificate flagged, the targets were indeed worse off, but it flagged one in ten of the unsafe targets in empty regions. Using absolute error above 0.10 as an alternative label, the probability of being flagged given such an error was 41.9% (hull), 46.4% (M2), 42.6% (M3) and 0.3% (M4) with the curved surface; the probability of passing given a smaller error was 71.8%, 71.6%, 82.8% and 100%.

{{TABLE2}}

### Real data

Of the six modifier pairs, one (age at first assessment against proportion male in `dat.tannersmith2016`, 17 studies, 26 distinct points) had one bootstrap-confirmed H1 hole on the full cloud; the others had none (Table 3). That pair also had 25 "subpopulations" by the minimum-spanning-tree rule, an artefact of a handful of repeated discrete values, so the single confirmed hole is not a trustworthy finding. The BCG cloud (13 trials) had no H1 feature at all. Across 175 leave-one-study-out fits, 15 training clouds contained a confirmed hole, and no left-out target was graded GAP (grades: GOLD 171, SILVER 205, BRONZE 81, NONE 6 over 463 targets).

The hull flagged 91 targets (19.7%) and the certificate 87 (18.8%). Among them, coverage of the 95% prediction interval was 93.1% when flagged by M3 and 95.7% when passed, and the mean squared standardised error was 1.26 when flagged and 1.08 when passed. Percentile cluster-bootstrap intervals over the six pairs for the flagged-minus-passed difference were -0.22 to 1.13 for the mean squared error and -0.13 to 0.004 for coverage: there is no detectable difference, and with six pairs there is little power. Only BCG, the smallest set, showed a visible contrast (mean squared error 5.06 for the 4 flagged against 0.58 for the 9 passed), and there the flags are at the extremes of latitude and are equally produced by the hull (7 flagged by the hull). In none of the real data did the topology produce a decision or a label that differs from a hull and distance check.

{{TABLE3}}

## Discussion

### Principal findings

The topological certificate in `topotransport` 0.1.0 did not add to a distance-based check in these data. Its pass or fail decision is a function of the convex hull, the nearest-neighbour spacing and the longest minimum-spanning-tree edge; the bootstrap-gated H1 holes can only relabel a target that fails anyway. In simulation, its sensitivity for targets inside a hole came entirely from the distance rule (12.2% pooled), and where it applied the explicit GAP label it reached 0.9%. The convex hull alone was almost blind to holes (0.07%), which supports the premise that a hull check is not enough, but a non-topological distance check recovers the gain.

The claim that the certificate catches transport gaps a convex-hull overlap check misses is thus partly true (it flags more empty-region targets than the hull) and not attributable to topology. We therefore do not support the claim that persistent homology is the source of added value.

### Why it is weak

The GAP rule requires the target's nearest-neighbour distance to exceed the longest edge of the minimum spanning tree. With 20 to 40 studies, the longest tree edge is set by the sparsest part of the cloud, and a hole must be larger than that to be seen. A single outlying study makes the rule blind. Bootstrap confirmation of an H1 feature needs its persistence to exceed twice the bootstrap band; with 20 to 40 points the band is wide and small holes are rarely confirmed (a confirmed hole was found in 15% of replicates at best). The certificate cannot see gaps between clusters because those are H0 features. We did not evaluate other ways of using the topology, for instance setting a local scale from the death time of a confirmed hole; nothing here speaks for or against such a rule.

### Where the hull is the problem

In the simulation, the convex hull of 20 to 40 studies excluded 26 to 52% of further draws from the same distribution. A hull check is therefore a conservative positivity filter in small meta-analyses, independently of holes. The BCG trials show the same in real data: the hull flagged 7 of 13 trials when each was left out in turn.

### Relation to earlier work

Positivity diagnostics and the extrapolation hull have a long history [1,2,6], and recent work addresses what to do with positivity violations in transport [7,8,9,10]. Meta-regression transport to a target is described by Thompson and Higgins [12] and Berkey and colleagues [13]. Our search found no earlier use of persistent homology for this purpose. The finding that a topological summary reduces to a distance rule here does not exclude other uses of topology (subgroup structure, multimodality), which we did not test.

### What this study does not show

It does not show that the certificate is useless; it shows that, for the rule as coded and the designs and data tested, the topology adds nothing to a distance check. It does not show that transport is valid when the certificate passes: with a curved surface, safe targets still had 80% coverage. The "unsafe" label is the design's definition (zero study density); in real data there is no such label.

## Limitations

- **Two dimensions, one surface form.** Holes were planted in two modifiers with a quadratic effect surface. Higher-dimensional clouds (where the hull problem grows) and other surfaces were not studied.
- **Fixed hole sizes and targets.** HOLE targets lie within 0.8 times the inner radius; many applications would care about targets near a hole's edge.
- **Few studies and Wald intervals.** k = 20 or 40 and the package's Wald interval (no Hartung-Knapp adjustment); coverage under correct specification was 93.6 to 94.0%.
- **Same threshold rule.** All results concern the longest-minimum-spanning-tree-edge rule as coded; alternatives were not tried.
- **Real data are few.** Three eligible datasets from one package, with discrete moderators, 17 to 65 studies and (for `dat.tannersmith2016`) dependent effects from 17 studies. The eligibility exclusion list was extended before analysis, but after seeing column names. Real data cannot show whether a flagged target would have misled a transport estimate; leave-one-study-out tests prediction of noisy study effects.
- **GUDHI parity not reproduced.** The package's claim of GUDHI parity is untested here; agreement with ripser is shown instead. Torus Betti numbers were not recovered cleanly by either engine at the sizes tried.
- **No external replication.** The author wrote the software; the plan, simulation and analysis were written and run by an AI system. No human has checked them.
- **Not pre-registered** beyond the time-stamped plan file, which is itself an AI-authored document.

## Conclusions

In simulation and in six real modifier clouds, a persistent-homology certificate for transport positivity added no detection or decision beyond a distance-based check, and both checks were insensitive to holes of modest size with 20 to 40 studies. The convex hull alone was far weaker for holes. The package's meta-regression reproduces metafor on the BCG example. The central claim of the certificate, that topology identifies unsafe transport targets that simpler checks miss, is not supported by this evidence.

## Abbreviations

ADEMP, aims, data-generating mechanisms, estimands, methods, performance measures; BCG, Bacillus Calmette-Guerin; CRediT, Contributor Roles Taxonomy; GAP, a target in the hull but in a confirmed hole; H0, H1, zeroth and first persistent homology; LOSO, leave-one-study-out; REML, restricted maximum likelihood; RMSE, root mean squared error.

## Declarations

**Author contributions (CRediT):** [OWNER TO CONFIRM: roles actually performed by each named author; the AI system is not an author]. Suggested for the owner to accept or change: Mahmood Ahmad: conceptualization, software (original `topotransport` package), supervision, writing (review and editing).

**Funding:** [OWNER TO CONFIRM: funding, or "No specific funding was received."]

**Competing interests:** The author developed `topotransport`, the package whose claim is evaluated here [OWNER TO CONFIRM]. The author is an editor of the journal to which this paper is submitted [OWNER TO CONFIRM]; the paper must be handled by an independent editor, with outside peer review, and the author must take no part in editorial decisions about it. [OWNER TO CONFIRM: any other interests.]

**Ethics approval and consent:** The study used simulated data and published aggregate meta-analytic data distributed with R packages. No individual participant data were used and ethics committee approval was not sought [OWNER TO CONFIRM].

**Consent for publication:** Not applicable.

**Data availability:** Simulation output (92,000 rows in 10 files), real-data extracts, summary tables, the validation outputs and the search logs are in `results/`. The real data are the datasets of R package `metadat` 1.6.0 (GPL >= 2) and are not modified except for selection of columns; original sources are cited. [OWNER TO CONFIRM: repository, DOI and licence for the supplementary files.]

**Code availability:** All scripts are in `code/` (`PLAN.txt`, scripts 01 to 13). The package under evaluation is `topo-transport-ma`, commit 56522b7; it carries an MIT licence file [OWNER TO CONFIRM: public repository and archived DOI for both]. A copy of the package source used is in `code/topotransport/`.

**Use of AI:** An AI agent (Claude, through Claude Code) did the drafting and computation for this article under the author's direction: it read the package, wrote the plan, the simulation, the real-data analysis, the validation scripts and the figures, ran the searches and drafted the text. The plan was written by the same AI system before the runs and is not independent of it. The analysis was not checked by a human, and was not independently reviewed at the time of writing. AI is not an author. [OWNER TO CONFIRM wording, and that the author has checked the content and takes responsibility for it.]

**Acknowledgements:** [OWNER TO CONFIRM, or "None."]

## Supplementary material

- CHECKS.md: every number in this article, with the file and command that produced it.
- CHECKLIST.md: ADEMP checklist for the simulation and the honest fit of reporting guidance for the rest.
- code/PLAN.txt: the plan and its two amendments, with times.
- results/: all output files named in CHECKS.md. figures/: figures at 300 dpi and alternative text (`ALT_TEXT.md`).

## Figure legends and figures

![Three scatter plots of 40 simulated studies in two effect modifiers: a filled disc, an annulus with an empty centre, and two separate small clusters. Markers show safe targets inside the cloud, targets outside the convex hull, and targets inside the hull but in the empty centre of the annulus or between the two clusters.](figures/figure1_designs.png)

**Figure 1.** The three simulated study clouds (k = 40; one seeded example each) with example targets.

![Three panels of grouped bars showing the proportion of targets flagged by four checks for k = 40. For targets in the annulus centre, the hull flags almost none, the distance check and the certificate flag the same amount, rising from 3 per cent at inner radius 0.3 to 36 per cent at 0.7, and the GAP label alone at most 5 per cent. For targets between two clusters, all checks flag almost none. For safe targets, the hull and distance check flag 26 to 34 per cent and the certificate 16 to 22 per cent.](figures/figure2_detection.png)

**Figure 2.** Proportion of targets flagged (k = 40; error bars are 1.96 Monte Carlo standard errors) by M1 hull, M2 hull or nearest-neighbour distance, M3 package certificate and M4 GAP label alone. M1 and M2 are identical for targets between clusters and nearly so otherwise; M2 and M3 are identical for unsafe empty-region targets.

![Two panels of bars showing 95 per cent interval coverage for safe, outside-hull and empty-region targets, split into no check, passed by the certificate and flagged by the certificate. With a linear effect surface coverage is about 94 per cent everywhere. With a curved surface coverage is 80 per cent for safe targets and 11 to 14 per cent for outside-hull and empty-region targets, with passed empty-region targets at 13.5 per cent and flagged at 3.9 per cent.](figures/figure3_coverage.png)

**Figure 3.** Coverage of the 95% Wald interval for the transported estimate, pooled over scenarios and k, by target type and certificate decision, for a linear (left) and a curved (right) effect surface. The dotted line is 95%. No outside-hull target passed.

![Left: horizontal bars for six real modifier pairs showing the proportion of leave-one-study-out targets flagged by the hull and by the certificate, from 3 to 54 per cent. Right: mean squared standardised prediction error for targets passing and flagged by the certificate; most points lie near the calibrated value of 1, with BCG flagged targets at 5.1.](figures/figure4_real.png)

**Figure 4.** Real data: proportion of leave-one-study-out targets flagged (left) and mean squared standardised prediction error among passed and flagged targets (right; 1 is calibrated). Pairs with few flagged targets have noisy points (for instance 2 flagged in `dat.kalaian1996`).

## References

{{REFERENCES}}

## Appendix 1. ADEMP and reporting fit

See `CHECKLIST.md`.
