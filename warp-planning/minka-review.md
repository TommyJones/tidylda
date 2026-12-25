# Branch `minka`: review summary

> **Status, 2026-12-25.** Written before the sampler fix (#85, D26). The estimator
> design, behavior and deviations table still hold, except that row 9's redraw now
> uses the Polya urn. Everything about the estimation bias, the cost of an exact
> sampler, and bit-identity with `main` is history: see D26 and §6.9 of
> `warplda-roadmap.md`. Missing from the table: the sampler itself is corrected
> warpLDA, not MALLET's collapsed Gibbs, and topic totals refresh once per pass.

Five commits on `main` (bdf8f70), not pushed: `03dab38` refit eta fix,
`085fe12` the feature, `c1039ae` Newton for eta's magnitude, `a1a4b4f`
parallel eta update, `9b594c4` eta as one multiplier. Full record: roadmap §6.9 and decisions D7, D21-D25.

## What was done

Added Minka/MALLET-style estimation of `alpha` and of `eta`'s magnitude to
`tidylda()` and `refit()`, inside the Rcpp warpLDA engine. Verified by:
- **Bit-identity with `main` at the defaults**, against a fixture of six fits.
- **An independent R reference implementation**, matched to about 1e-15.
- **Identical results at any thread count.**
- **The statistical gate**: 8/8 PASS, unpaired and paired.
- **A 20-seed recovery study.**
- **Overhead measured up to a 100k vocabulary.**

## Where the design changed

| Area | Original spec or first plan | What was built, and why |
|---|---|---|
| When updates run | Every `t` iterations | Every `t` iterations, **stopping at `burnin`**, so the averaged posterior comes from one fixed set of priors (your call) |
| New topics' alpha in `refit()` | A protection window was considered | **No window.** Every topic's alpha is estimated from the first update. New topics start with tokens from initialization, so they don't collapse (0 of 20 seeds did) |
| Eta in `refit()` | Estimate over all topics when `prior_weight = NA` | **Added topics only, under every `prior_weight`**, so estimation never overrides `prior_weight` (your call) |
| Proposals after an alpha update | Not in the spec | Pending doc-proposals were drawn under the old alpha; they are **redrawn**, or one MH round targets the wrong distribution |
| Eta's magnitude solver | Minka's fixed point, 1e-6 tolerance or 20 iterations | **Safeguarded Newton** on the same equation. The fixed point needed 11-17 iterations, and hit the cap on every `refit()` update; Newton takes 3-4. An upper bound on the magnitude was added, with a warning |
| What "eta's magnitude" means | One magnitude shared by all topics; a matrix eta's rows end with equal totals | **One multiplier on the eta you supply.** A matrix keeps each row's shape *and* the rows' relative totals, which encode an expert's per-topic confidence (your call). Identical to before for scalar eta, vector eta and `refit()` |
| Threads | The estimator ran on one thread | **Parallel by word**, with local digamma and trigamma: R's can call its warning system in edge cases, which isn't safe from worker threads |
| `optimize_alpha` | Accepted and ignored (0.1.0) | Mapped to `estimate_alpha = 1`, with a deprecation warning |
| `refit()` eta, existing bug | n/a | With `prior_weight = NA`, the added topics' prior was dropped from `model$eta`. **Fixed** (separate commit) |

## Behavior when you run it

- **Defaults (`0`) change nothing**: output is bit-identical to `main` under the same seed.
- **`estimate_alpha = t`**:
  - re-estimates at iterations t, 2t, ..., up to `burnin` (or `iterations` when there is no burn-in);
  - returns a full asymmetric K-vector, so a scalar `alpha` comes back as a vector;
  - floors each entry at 1e-6.
- **`estimate_eta = t`**:
  - multiplies the eta you supplied by one estimated number, the same for every topic;
  - a scalar or vector eta stays a scalar or vector;
  - a matrix eta keeps each row's shape and the rows' relative totals: a topic seeded at 4x another's weight stays at 4x.
- **`refit()`**:
  - alpha is estimated for all topics, transferred and new;
  - eta is estimated **only for the `additional_k` new topics**: one multiplier on their eta, which starts at `additional_eta_sum` per topic;
  - transferred topics' eta is never touched;
  - `estimate_eta > 0` with `additional_k = 0` warns that it has no effect.
- **Errors**: an invalid rate (negative, NA, Inf, non-whole, wrong type or length) errors before any heavy computation.
- **Warnings**:
  - `t` larger than `iterations` (or `burnin`): no update will run;
  - the eta magnitude stopping at its bound (10,000 x the estimated topics' tokens), meaning the data set no upper limit;
  - `optimize_alpha` deprecated.
- **New output**: `hyperparameter_trace`, a tibble of iteration, alpha sum and eta magnitude at each update. It is present only when estimation is on.
- **Cost**, estimating every 10 iterations:
  - small corpora: about 7%;
  - 100k vocabulary, 30M tokens, K = 200, 8 threads: about 5% for vector eta, 3% for scalar.
- **Known, not fixed**:
  - the fitted eta magnitude runs about 10% above the complete-data estimate, and alpha_0 runs 3-8% below it. The cause is warpLDA's approximate sampler (its stationary distribution is a few percent off the posterior), plus, for flat eta, a mode reached from the informed initialization. It is not the estimators (see "Open: the estimation bias" below);
  - the alpha of a very small topic is poorly identified.

## Deviations from Minka (2000) and MALLET, for the paper

Every place `minka` departs from the published method or the reference
implementation, so none of it gets lost once the paper's simulations start.

- **References:** Minka, T. (2000), *Estimating a Dirichlet distribution*. MALLET's `ParallelTopicModel.java` and `Dirichlet.java`, read at `mimno/Mallet` master 2de54cb on 2026-12-16.
- **Status key:**
  - **measured**: justified by a test or benchmark on this branch;
  - **argued**: justified by reasoning only, and needs a paper-grade check;
  - **choice**: a design decision.

| # | What | Minka / MALLET | tidylda (`minka`) | Why | Status |
|---|---|---|---|---|---|
| 1 | Alpha iterations per update | MALLET: **1** fixed-point iteration per optimization, warm-started | Iterated to convergence (1e-6, at most 20) | Spec. Each update returns the estimate for its sample instead of creeping toward it | choice; interacts with #3 and the bias question (it is a full M-step where MALLET takes a partial one) |
| 2 | Prior on alpha | MALLET: Gamma(shape 1.001, scale 1) on each alpha_k, folded into the update (MAP) | None (ML), plus a floor of 1e-6 | Zero is absorbing under the ML update; a floor keeps a topic recoverable without changing the estimand | choice; argued |
| 3 | Samples per update | MALLET alpha: histograms accumulated every 10 iterations between optimizations (5 samples at its class default interval of 50; 1 at the common CLI setting of 10). MALLET beta: 1 sample | 1 sample, at the update iteration | Spec's cadence. Averaging was the candidate fix for the bias; the diagnostic below rules it out (1 vs 100 samples differ by under 0.5 points) | measured |
| 4 | Schedule | MALLET: no optimization during its burn-in (default 200), then every interval **to the end**; MALLET's output is the final state | From iteration `t`, **stopping at `burnin`**, where tidylda's posterior averaging starts | tidylda's "burnin" is the start of averaging; averaging counts drawn under changing priors mixes posteriors (D22). Early updates see an unconverged chain; MALLET avoids that by waiting | choice; worth an optional start delay for the paper |
| 5 | Eta estimand | MALLET: **symmetric** beta only (`learnSymmetricConcentration`) | One multiplier on the supplied eta: scalar (= MALLET), vector, or matrix with row shapes and relative totals fixed (D25) | Required for tLDA and expert-seeded priors; reduces to MALLET's estimand for scalar eta | measured (bit-identical paths, reference tests); the generalization is ours and needs stating in the paper |
| 6 | Eta solver | MALLET: Minka's fixed point, exactly 200 iterations, no convergence test | Safeguarded Newton in log s on the same stationarity equation (D24) | Same root: a test shows the fixed point run to convergence lands on it. 3-4 iterations instead of 11-20 | measured |
| 7 | Eta bound | None | s at most 10^4 x the estimated topics' tokens; a warning if reached | Newton would otherwise chase a likelihood that keeps increasing (counts no more dispersed than multinomial). Beyond the bound the likelihood is flat to machine precision | choice; the constant is arbitrary within a flat range |
| 8 | Digamma and trigamma | R or Java library | Local series (agree with R's to 1e-13) | Thread safety | measured |
| 9 | Proposal redraw after an alpha update | n/a (MALLET is collapsed Gibbs) | Pending MH doc-proposals are redrawn under the new alpha (D21) | Keeps each MH step targeting the current posterior | argued (exactness follows from the MH acceptance ratio) |
| 10 | `refit()` scope | n/a | Alpha for all topics; eta multiplier for added topics only, under any `prior_weight` (D23) | Transferred eta encodes `prior_weight` | choice (yours) |

## Open: the estimation bias

**Observation.** In the recovery study, the fitted eta magnitude runs 8-11%
above the oracle (the same estimator applied to the simulation's true counts),
and alpha_0 runs 3-8% below it.

**Two candidate causes, with different responses:**
- **The target.** Re-estimating from sampled assignments is EM-like. Exact EM
  converges to the likelihood of the words alone, which need not equal the
  oracle. If so, there is nothing to fix, only something to document.
- **One sample per update (#1, #3).** Fully maximizing a single sample's
  likelihood is biased, because the M-step is nonlinear. That is fixable by
  averaging over samples (as MALLET partly does for alpha), or by
  stochastic-approximation EM.

**Diagnostic** (`benchmarks/minka-bias-diagnostic.R`, results in
`minka-bias-diagnostic.rds`; it needs the snapshot hook in
`minka-bias-snapshot.patch`, which is not shipped):
- Priors fixed at the truth; 20 seeds x 2 shapes, the recovery study's corpora.
- 100 count snapshots per run (every 5 iterations after 300).
- Each estimate is computed from one snapshot, or by maximizing the likelihood
  averaged over M = 5, 20 or 100 snapshots.

Mean (sd) over seeds, percent against the oracle:

| | eta, matrix | eta, flat | alpha_0, matrix | alpha_0, flat |
|---|---|---|---|---|
| The estimation loop (recovery study) | +8.2 (2.5) | +10.9 (2.8) | -2.8 (0.9) | -7.9 (1.1) |
| Priors at truth, single sample | +2.7 (1.4) | +8.6 (2.0) | -1.4 (0.9) | -10.2 (2.8) |
| Priors at truth, averaged over 100 | +2.7 (1.4) | +8.6 (2.0) | -1.4 (0.9) | -10.3 (2.8) |
| (Oracle against the truth) | +7.6 (2.3) | +1.6 (1.6) | -0.2 (1.5) | +0.0 (1.5) |

**What it shows:**
1. **One sample per update is not the cause.** Averaging over 1, 5, 20 or 100
   samples changes nothing (under 0.5 points everywhere). So MALLET-style
   averaging, or stochastic-approximation EM, would not remove the bias. Rows
   1 and 3 of the table are not implicated.
2. **The bias is already present with the priors fixed at the truth.** In the
   flat case almost all of it is: eta +8.6% against +10.9% in the loop, and
   alpha_0 -10.3% against -7.9%. In the matrix case, sampling at the truth
   gives +2.7%, and the loop's feedback adds the rest, up to +8.2%.
3. **That rules out "the target" as stated, too.** By Fisher's identity, exact
   posterior draws at the true priors give a likelihood score with zero mean
   over data sets. The flat oracle is unbiased (+1.6%), so exact draws should
   land near it, not 8.6% above it.
4. **It is not topic recovery.** In the flat case, seeds whose topics were all
   recovered and seeds where one was not show the same bias (+8.8% vs +7.8%).

**Follow-up: start the chain at the truth**
(`benchmarks/minka-bias-trueinit.R`, results in `minka-bias-trueinit.rds`).
- Priors at the truth; 20 seeds x 2 shapes; 1000 iterations.
- Two chains per corpus: one starting at the simulation's true assignments, one
  at tidylda's informed initialization.
- The true assignments are an exact draw from the posterior given the words.
  So under an exact sampler, the estimates' mean over seeds stays at the
  oracle at every iteration (the logic of Geweke's 2004 "getting it right"
  test).

Percent against the oracle, single-sample estimates averaged over a window of
iterations; mean (sd) over 20 seeds:

| | start | 10-50 | 110-300 | 610-1000 |
|---|---|---|---|---|
| eta, matrix | truth | +1.3 (1.2) | +2.6 (0.9) | +3.2 (1.2) |
| | informed | +13.5 (2.2) | +1.9 (1.4) | +2.9 (1.5) |
| eta, flat | truth | +1.8 (1.2) | +3.0 (1.1) | +3.6 (1.1) |
| | informed | +23.7 (3.1) | +8.8 (1.8) | +8.6 (2.0) |
| alpha_0, matrix | truth | -1.2 (0.6) | -1.9 (0.7) | -2.4 (0.7) |
| | informed | +29.2 (3.5) | +1.1 (1.0) | -1.9 (0.7) |
| alpha_0, flat | truth | -2.6 (0.7) | -4.0 (0.8) | -4.3 (0.7) |
| | informed | +106.3 (9.1) | -8.1 (3.0) | -10.4 (2.8) |

**What it shows:**
1. **The sampler's stationary distribution is not the exact posterior.**
   Chains started at the truth drift away from it and settle at eta +3% and
   alpha_0 -2% to -4%. The drift is 10 or more standard errors.
2. **In the matrix case that is the whole story.** Both starting points settle
   at the same values.
3. **In the flat case there is a second, separate gap.** The informed start
   settles at eta +8.6% and alpha_0 -10.4%, the truth start at +3.6% and
   -4.3%, and they don't approach each other in 1000 iterations. That is a
   different mode, or very slow mixing, reached from tidylda's initialization.

**The mechanism, from the code and the design notes.** The MH acceptance ratios
use counts that INCLUDE the token being moved. The design notes' derivation
writes the target that way, which is what makes the "exact cancellation" exact;
the reference warpLDA code (`LDA.hpp`) does the same. The true collapsed
conditional uses counts that exclude it.
- **Doc-proposal acceptance:** the document factor of the target is
  C^d_dk - 1 + alpha_k for the current topic, so it does not cancel exactly
  against q_d.
- **Word-proposal acceptance:** the correction factor is
  (C^v_kv + eta_kv) / (C^v_kv - 1 + eta_kv). That is exactly the per-word
  lookup in the doc pass that the design avoids for speed.
- **Stale counts:** each pass also works from the other pass's counts as of the
  previous pass (warpLDA's delayed update).

These are approximations built into warpLDA, not bugs in the port. The quality
gates did not catch them because they compare model quality with collapsed
Gibbs, not the exactness of the stationary distribution.

**Consequences for the paper:**
- The hyperparameter bias is a property of warpLDA's approximate sampler, plus,
  in the flat case, an initialization-dependent mode. It does not come from the
  Minka estimators or their schedule. None of the 10 deviations in the table
  above is implicated.
- The same approximation biases any posterior summary, not only estimated
  hyperparameters. With fixed priors, the topics' concentration is off by a
  similar few percent. That is worth a sentence wherever the paper describes
  the sampler.
- **Open:**
  - ~~The cost of an exact correction~~: done, see "Exact sampler" below.
  - The flat-case mode gap (see the MALLET random start below: slow mixing from any non-truth start seems general).

**MALLET control** (`benchmarks/minka-mallet-compare.R`, results in
`minka-mallet-compare.rds`; MALLET 2.1.1, OpenJDK 27):
- The same 20 flat corpora. MALLET estimates a symmetric beta only, so the
  matrix case cannot be run.
- Fixed priors (the true asymmetric alpha and beta) and the true assignments
  are loaded through `--input-state`.
- The state is saved every 100 iterations and the same R estimators applied to
  it, so both samplers are measured identically.

Percent against the oracle, mean (sd) over 20 seeds:

| | eta | alpha_0 |
|---|---|---|
| **Estimating, final values:** MALLET (random start; every 10 iterations after 200) | +1.1 (2.1) | -0.3 (0.9) |
| **Estimating, final values:** tidylda (recovery study) | +10.9 (2.8) | -7.9 (1.1) |
| **Priors at truth, iterations 600-1000:** MALLET, truth start | -0.1 (1.3) | +0.0 (0.8) |
| **Priors at truth, iterations 600-1000:** tidylda, truth start | +3.6 (1.1) | -4.3 (0.7) |
| **Priors at truth, iterations 600-1000:** MALLET, random start | +4.4 (2.5) | -3.9 (2.4) |
| **Priors at truth, iterations 600-1000:** tidylda, informed start | +8.6 (2.0) | -10.4 (2.8) |

**What it shows:**
1. **MALLET's exact sampler, started at the truth, stays on the oracle.** That
   also validates the test: the R estimators applied to sampled states are
   unbiased under an exact sampler, so tidylda's drift is its sampler.
2. **Minka's estimators with an exact sampler land on the oracle**, at +1.1% and
   -0.3%, within noise. tidylda's +10.9% and -7.9% are therefore warpLDA's
   approximation, plus slow mixing, not the estimators or the method.
3. **MALLET from a random start is also off at 1000 iterations** (+4.4% and
   -3.9%), shrinking slowly (+5.9% at iteration 100). So the flat-case gap between starting points is
   slow mixing common to LDA samplers on these corpora, not something unique to
   tidylda's initialization. MALLET estimating still lands on the oracle;
   moving priors may speed mixing, but that is not tested.

**For the paper:** with warpLDA, the estimated hyperparameters inherit the
sampler's approximation, about +10% in eta's magnitude and -8% in alpha_0 on
these simulations. An exact collapsed Gibbs sampler with the same estimators
does not show it. Report both; it is a sampler-accuracy-for-speed trade-off,
not an estimation flaw.

**Exact sampler** (scratch build only: `TIDYLDA_EXACT` in
`minka-bias-snapshot.patch`; scripts `minka-bias-trueinit.R --exact` and
`minka-exact-check.R`).

What it changes:
- Each proposal is drawn fresh from the CURRENT counts with the token itself
  left out: copy the topic of a random other token of the same word (doc pass)
  or document (word pass), or draw from the prior part.
- Acceptance uses warpLDA's ratio with the "-1" restored and a current C_k. The
  other view's factors still cancel exactly, so this is exact
  Metropolis-within-Gibbs.
- Single thread only.

Results, percent against the oracle, mean (sd) over 20 seeds:

| | eta | alpha_0 |
|---|---|---|
| **Priors at truth, truth start, iterations 610-1000:** matrix | -0.4 (1.2) | +0.1 (0.5) |
| **Priors at truth, truth start, iterations 610-1000:** flat | -0.4 (1.1) | -0.1 (0.7) |
| **Priors at truth, informed start, iterations 610-1000:** matrix | -0.5 (1.3) | +0.4 (0.8) |
| **Priors at truth, informed start, iterations 610-1000:** flat | +4.6 (2.6) | -4.3 (3.3) |
| **Estimating (recovery fit), shipped sampler:** matrix | +8.2 (2.5) | -2.8 (0.9) |
| **Estimating (recovery fit), exact sampler:** matrix | +2.9 (2.4) | +0.0 (0.8) |
| **Estimating (recovery fit), shipped sampler:** flat | +10.9 (2.8) | -7.9 (1.1) |
| **Estimating (recovery fit), exact sampler:** flat | +1.6 (3.7) | -0.3 (1.4) |

- **The exact sampler passes the truth-start test.** It confirms the mechanism:
  the missing "-1" and the stale proposals account for the whole stationary
  bias.
- **From the informed start**, the flat case mixes as slowly as MALLET's random
  start (+4.4%, -3.9%). That part is LDA on these corpora, not warpLDA.
- **With estimation on, the exact sampler removes almost all of the bias.**
  - The flat case matches MALLET (+1.1%, -0.3%).
  - It recovers more flat-case topics: 19 of 20 seeds, against 15 for the
    shipped sampler.
  - A residual of +2.9% in the matrix eta remains, about 5 standard errors.
    Not investigated; candidates are the update loop's feedback and the
    single-sample estimate at burnin.
- **Control:** the shipped-sampler rows reproduce `minka-recovery.rds` exactly,
  so the scratch hooks are inert when off.

**Cost** (`minka-exact-timing.rds`): seconds per iteration, one thread, scalar
eta, min of 3, differenced 40 - 20, interleaved. Run on battery power; the
ratios are what matter.

| Corpus | Tokens | K | Shipped | Exact | Ratio |
|---|---|---|---|---|---|
| Recovery-size | 0.30M | 8 | 0.0070 s | 0.0117 s | 1.7x |
| D = V = 20000 | 3.0M | 50 | 0.071 s | 0.198 s | 2.8x |

- **The cost grows with corpus size.** The extra work is a scattered read into
  the other view's tokens on every proposal, which misses cache once the token
  array outgrows it.
- **The larger cost is parallelism, and it is not measured.** The exact sampler
  needs current global counts. Threads would have to share them (atomics or
  locks), or work from per-thread stale copies, which brings an approximation
  back. The shipped sampler is lock-free and scales with threads.

**For the paper:**
- **The trade-off is explicit.** warpLDA's approximation costs about +10% in
  estimated eta and -8% in alpha_0 on these simulations, and a few percent in
  any posterior summary.
- **Exactness costs** at least 2-3x per iteration on one thread at modest
  scale, plus the loss of lock-free parallelism.
- **Options to weigh, not decided:**
  - an exact mode as an option (it would be a decision-log entry);
  - a short exact phase around the estimation updates;
  - documenting the approximation and leaving the sampler as it is.

## Functions touched

**New**
- R (`R/utils.R`): `validate_estimate_rate()`, `warn_estimate_rate()`, `map_optimize_alpha()`.
- C++ (`src/warp_hyper.h`, new file):
  - functions: `digamma_pos()`, `trigamma_pos()`, `digamma_trigamma_diff()`, `build_alpha_histograms()`, `hist_digamma_sum()`, `minka_alpha()`, `minka_eta_magnitude()`;
  - helper types: `AlphaHistograms`, `EtaMagnitudeResult`, `SerialWords`.
- C++ (`src/warp_eta.h`): `Eta::rescale_rows()`, `Eta::set_scalar()`.
- Test-only exports (`src/warp_hyper_shim.cpp`): `minka_estimators_cpp()`, `warp_polygamma_cpp()`.

**Existing, modified**
- `tidylda()`, `tidylda_bridge()`: new arguments, up-front validation, the `optimize_alpha` mapping, docs.
- `refit.tidylda()`: the same, plus the moot-eta warning, the added-topics mask, and the eta class fix.
- `new_tidylda()`: estimated alpha and eta, `hyperparameter_trace`, the bound warning.
- `fit_lda_warp()` (C++ engine):
  - new arguments and return values;
  - the update block between the doc and word passes;
  - the parallel count rebuild.
- `Pass` enum (`src/warp_rng.h`): adds `hyper`, the random-number stream for the redrawn proposals.
- `RcppExports` regenerated.

**Tests**
- New: `test-hyperparameter-estimation.R`, `helper-simulate-lda.R`, `fixtures/`.
- Modified: `test-warp-engine.R`, `test-refit.tidylda.R`.
