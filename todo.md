---
geometry: "top=0.5in, bottom=0.5in, left=0.25in, right=0.25in"
header-includes:
  - |
    \makeatletter
    \DeclareRobustCommand{\_}{\ifmmode\nfss@text{\textunderscore}\else\textunderscore\allowbreak\fi}
    \makeatother
    \setlength{\emergencystretch}{1.5em}
---

# Todo Notes for `dist_m4ri` Program

## 1. High-Priority Roadmap: High-Performance RW Overhaul

This work optimizes the Random Information-Set Decoding (RW, `method=1`) algorithm to achieve linear multicore scaling
(32–128 cores), minimal per-core memory footprint, and enhanced hit rates for quantum CSS codes and Detector Error
Models (DEMs).

Inspired by `sqetch` (arXiv:2607.28795, Appendix H) and the empirical convergence criteria in `QDistRnd`
(http://github.com/QEC-pages/QDistRnd).

### Implementation Strategy

- **Stage 1 (Immediate / Functional Baseline)**:
  - Implement Tasks 1–4 using `libm4ri` matrix primitives (`mzd_kernel_left_pluq`, `mzd_copy_row`, `mzd_echelonize`).
  - Validate mathematical correctness, hit-rate scaling, and backward compatibility (`ksub=0` retains original RW).
- **Stage 2 (Hardware-Optimized SIMD Engine)**:
  - For worker thread hot loops ($k_{\text{sub}} \le 64$), replace `libm4ri` with a zero-allocation, thread-safe,
    header-only AVX2 / AVX-512 bit-matrix kernel.
  - Utilize bit-sliced column representations (`uint64_t cols[n]`) to eliminate column transposition passes and
    completely remove the global `m4ri_mem_mutex`.

---

### Task 1: Subspace Sketching (`ksub`, experimental) for In-Cache Multicore Scaling
- [x] Add CLI parameter `ksub=[int]` (default `0` retains original full-matrix RW).
- [x] **Main Thread Precomputation**:
  - Compute a basis of the null space $N = \ker(H)$ (dimension $\nu \times n$, where $\nu = n - \mathrm{rank}(H)$) once
    using `mzd_kernel_left_pluq`.
  - Store $N$ as a global read-only matrix shared across worker threads.
- [x] **Worker Thread In-Cache Working Set**:
  - For $k_{\text{sub}} > 0$, allocate a compact $k_{\text{sub}} \times n$ matrix instead of the full $m \times n$
    check matrix.
  - For $k_{\text{sub}} = 64$ and $n = 5000$, working memory per thread is $\approx 40\text{--}80 \text{ KB}$, fitting
    entirely within private L1/L2 cache and eliminating L3 cache and DRAM bandwidth contention.
- [x] **Per-Trial Hot Loop**:
  1. Sample $k_{\text{sub}}$ distinct rows of $N$ (partial Fisher–Yates shuffle of the row indices; rows drawn with
     replacement would repeat and reduce the rank) into the thread-local working matrix `M_sub`.
  2. Perform in-place RREF via `gauss_one(M_sub, perm->values[i], rank)` in permuted column order (stopping as soon as
     `rank == ksub`, avoiding matrix transpositions and non-thread-safe `m4ri_mmc` allocations).
  3. Directly extract candidate codewords from the reduced non-zero rows (already in sorted original column
     coordinates; no dual transposition, coordinate unpermutation, or `qsort` needed).
  4. Test logical non-triviality against $L$ (column masks of $L$, see **Faster Logical Check**), and atomically
     update `dmax`.
- Findings (Oct 2026, `ksub` forced also for $m < \nu$, 8 threads): `ksub` explores only the span of $k_{\text{sub}}$
  rows of the fixed basis $N$ in each step, so a codeword is found only if all basis rows in its expansion are
  sampled. The hit counts are then concentrated on a few codewords, and `min_hits` stops RW early: e.g., for
  `bb72_si1000_X.dem`, after $\sim 2500$ steps with only 4–7 distinct codewords of weight 6 (full RW: 100 distinct
  codewords after $\sim 40000$ steps); for `torus60_d14_X.dem`, a codeword of weight 6 took 3–14 s instead of 3–15 ms.
  For `c1920H.mmx` (where `ksub` is allowed), the lightest codewords found in 20 s were similar to full RW. The
  fallback rule $m < \nu \Rightarrow$ `ksub=0` thus stays (it disables `ksub` for DEMs and most quantum codes).
- [x] `ksub` is kept for now, but marked experimental (should not be used) in the documentation, `--help`, and
  `--morehelp`; a warning is printed whenever `ksub>0` is given for RW (with or without `min_hits`, regardless of
  `debug`; in Python, once per `compute_*_distance()` call, and again in the binary's stderr, which Python prints if
  `verbose` or a debug bit of the binary is set), as a reminder that the option does not do what it is supposed to.
  The fallback to `ksub=0` for $m < \nu$ is reported only with `debug&1` (the binary's default, not Python's).
- [ ] Find a subspace sampling for which the hit counts are uniform (or drop `ksub`). See also
  `../qec-cert/doc/algorithms-ub.tex`, Sec. "Why Row-Sum Premultiplication (`ksub`) Fails at Large Weight" (Theorem
  `thm:ub-ksub`): a sum of $k_{\text{sub}}$ systematic rows needs $d - k_{\text{sub}}$ columns of the codeword among
  the pivots, and pre-mixed rows bias the hits toward codewords aligned with the basis; `qec_cert`'s Stern ISD has no
  such option. This supports dropping `ksub` (with the `refresh` of Task 3 and the RCU item).

---

### Task 2: Localized & Windowed Column Permutations for DEMs
- [x] Add parameters `kwin=[int]` (window size $W$ in every step; default `0`: uniform random permutations, and for
  $n \ge 500$ an index window of `win_hyb` columns on every other step, since 0.17.0 for matrices only with `rw_opt=0`
  or `win_hyb > 0`, see **RW windows for big DEMs** in section 2; alias `win=[int]`) and `win_mode=[0|1]` (default
  `0`). A negative `kwin` (e.g., `-1`) turns the windows off (uniform random permutations in every step; documented,
  and passed by the Python wrapper, since 2026-11-07).
- [x] **Window Construction**:
  - Pick a seed column $j_0 \in [0, n-1]$ uniformly at random per trial.
  - **Mode 0 (Tanner Graph BFS Neighbors)**: Perform BFS on the bipartite graph between columns and check rows starting
    from $j_0$ to gather $W$ geometrically/physically connected error mechanisms. Use a monotonic visit marker to avoid
    clearing arrays across trials.
  - **Mode 1 (Spacetime / Index Proximity)**: Define a contiguous coordinate window $[j_0, j_0 + W) \pmod n$ around
    $j_0$.
- [x] **Permutation Layout**:
  - Place the internally shuffled $W$ window columns in the first $W$ positions ($0 \dots W-1$).
  - Place the remaining $n - W$ columns at the tail ($W \dots n-1$).
- [x] **Support Overlap Filter & Windowed Echelonization**:
  - Optionally restrict row sampling to basis vectors of $N$ whose support intersects window $W$. Done as a
    preference, with the experimental `ksub` only: in a window step, up to 4 redraws per sampled row for a row of $N$
    meeting the window (always on, no option).
  - Exploit left-to-right echelonization: Gaussian elimination pivots first on the window columns, producing localized
    candidate codewords with support concentrated around the seed column $j_0$.

---

### Task 3: Adaptive Basis Evolution & Periodic Refresh of $N$
- [x] **Density Degradation Prevention**:
  - Avoid unconstrained random row mixing ($N_i \leftarrow N_i \oplus N_j$), which quickly drives basis row weights to
    $\approx n/2$ and degrades ISD hit rates.
- [x] **Steinitz Exchange with Discovered Codewords**:
  - Maintain an atomic pool of the lowest-weight non-trivial logical codewords found by worker threads.
  - Periodically substitute these lighter codewords into the basis $N$ using Gaussian elimination to maintain linear
    independence while systematically reducing the average row weight of the basis.
  - Done differently (experimental `ksub` only, at each refresh below): one codeword of the minimum weight from the
    codeword hash (no separate pool) replaces the heaviest row of the re-echelonized basis $N$ whose pivot column is in
    its support, if that row is heavier, so that $N$ stays a basis of $\ker H$; the next refresh re-echelonizes $N$
    again, so that the row weights are not reduced systematically.
- [x] **Periodic Re-Echelonization (`refresh=[int]`)**:
  - Every `refresh` trials, generate a fresh canonical basis of $\ker(H)$ by re-echelonizing under a new global column
    permutation $\Pi$ (protected by a per-batch `pthread_rwlock_t`). This breaks sampling blind spots without
    accumulating row density.
- [ ] **Lock-Free Double Buffering (RCU Pattern)** (only for the `refresh` of the experimental `ksub`; moot if `ksub`
  is dropped, see Task 1):
  - Maintain `_Atomic(mzd_t *) N_active` and background buffer `N_staging`.
  - Worker threads acquire a local snapshot of `N_active` per batch without locking.
  - The coordinator prepares `N_staging` and atomically swaps `N_active` with release semantics.

---

### Task 4: Hit-Count Stopping Criterion (`QDistRnd` Convergence Style)
- [x] Add parameters `min_hits=[int]` (default `5`; `0` turns off both the stop and the hit counting: without `outC`
  or `maxC`, RW then records only the codewords lighter than the upper bound, each with a single hit) and
  `cov_cws=[int]` (size of the representative set of lowest-weight codewords, default `100`).
- [x] **Codeword Multiplicity Tracking**:
  - Leverage the existing `cw_vec_t->cnt` field in `p->codewords` (which increments every time a duplicate codeword is
    found), with per-weight histograms of the numbers of codewords and of hits (`cw_cnt_w`, `cw_hits_w`).
- [x] **Representative Set**: keep up to `cov_cws` lowest-weight codewords (whole weight classes); heavier codewords
  are gradually replaced as lighter ones are found, regardless of `dW`; a new minimum weight is always recorded.
- [x] **Empirical Convergence Condition**:
  - In RW (`method=1` or `method=3`), stop when the average number of hits per codeword $\langle n\rangle$ reaches
    `min_hits`, both for the minimum-weight codewords and for the representative set (a single codeword suffices,
    e.g., for a classical code with $k=1$). As in QDistRnd, a lighter codeword is missed with probability
    $\approx e^{-\langle n\rangle}$, assuming that lighter codewords are found at least as often. Since 0.17.0, the
    canonical rule of Stage 5 of Task 7 (`rw_opt` bit `0x10`, automatic for quantum codes) replaces this rule.
  - Until the row-slab defaults of 2026-11-18, the hits of all RW steps counted, including the window steps
    (`kwin > 0`, and the hybrid windows on every other step for $n \ge 500$, on by default, since 0.17.0 for a DEM, or
    for matrices with `rw_opt=0` or `win_hyb > 0`) and the row slabs, as well as the CC and `finC` hits; the window
    steps find local codewords much more often, so that $e^{-\langle n\rangle}$ can be optimistic for codewords which
    are not local (found by the uniform steps only). Since then, with a nonzero resolved `rw_opt`, only the hits of the
    uniform steps, of CC, and of `finC` count (and those of the windows of `kwin > 0`, where no step is uniform), not
    those of the row slabs and of the hybrid index windows, and $\langle n\rangle$ is the average over the codewords
    with such a hit (the stop is inactive while no codeword of the minimum weight has one); with a resolved `rw_opt` of
    0, all hits count, as in 0.16.1 (see **A rule for the row slabs** in Task 7).
- [x] **Hit Uniformity Check**: at the end (`debug&1`, result not certified), a dispersion test of the hit counts in
  each weight class of the representative set (zero-truncated Poisson; since 2026-11-18, of the hits counted for
  $\langle n\rangle$); a warning if they are strongly non-uniform.
- [x] **Information-Set Estimate** (Python `--verbose`, and in the binary with the hit uniformity warning): with
  uniform random information sets, a codeword of weight $w$ is found per RW step with probability
  $P_1(w) = w\binom{n-w}{s-1}/\binom{n}{s}$, $s = n - \mathrm{rank}\,H$, plus, with the RW pairs (0.14.4, $l$ pivot
  rows of the buckets), $P_2(w) = \binom{w}{2}\binom{n-w}{s-2}/\binom{n}{s} \cdot \binom{r-w+2}{l}/\binom{r}{l}$
  ($r = \mathrm{rank}\,H$); also the RW steps / time for a 1% miss probability (and the extrapolation of
  $e^{-\langle n\rangle}$ to 1%).
- [x] **Proper estimate for matrices with many small-weight dual vectors**: studied in Nov 2026, see Task 6; the
  implementation is Stage 5 of Task 7.

---

### Task 5: Native SIMD Bit-Matrix Engine (Stage 2)
- [ ] Implement a header-only, self-contained SIMD kernel (`src/simd_matrix.h`) for $k_{\text{sub}} \le 64$ (only for
  the experimental `ksub`; moot if `ksub` is dropped, see Task 1):
  - Flat bit-sliced column layout: `uint64_t cols[n]`.
  - Contiguous row layout: `uint64_t rows[64][(n + 63) / 64]`.
  - Permutation via single-instruction array indexing: `cols_perm[j] = cols[perm[j]]`.
  - Gaussian elimination via AVX2 (`_mm256_xor_si256`) and AVX-512 (`_mm512_xor_si512`) vector XOR loops.
  - Zero dynamic heap allocation per trial (`malloc`/`free` free inner loop).
  - 100% thread-safe; completely eliminate `m4ri_mem_mutex` contention in worker threads.

---

### Task 6: Miss-Probability Estimate for Matrices with Many Small-Weight Dual Vectors
- [x] Find a proper estimate of the probability that RW misses a lighter codeword when the check matrix has many
  small-weight dual vectors (small-weight trivial vectors in $\ker H$). This is particularly bad for circuit DEMs,
  whose matrices have a huge number of column triplets summing to zero, as a consequence of the circuit structure: a
  weight-one error after a CX gate may give a weight-two error, and the net action of the three single-qubit errors
  is trivial. Both current estimates (Task 4) stay in place until then.
  - **Done as a study** (Nov 2026, `doc/rw_triplet_degeneracies.tex`; the triplets are the set $\mathcal{T}_3$ of
    Task 7): the exact law $\Pr(J)$ of the RW information sets under uniform permutations (Theorem 4, Sec. 6.1:
    integral, Laplace, and flat-closure formulas, checked against an exact subset DP in Sec. 6.3, which also resolves
    the "node-marginal paradox"), zero-cost Jensen and Harris–FKG lower bounds on $\ln \Pr(J)$ (Corollary 1,
    Sec. 6.2), and the Kullback–Leibler form of the concentration (Corollary 2, Sec. 8.5): for no binary matrix with
    $2 \le \mathrm{rank}\,H \le n - 2$ is the uniform-subset model behind `rw_infoset_find_prob` (the $P_1$, $P_2$ of
    Task 4) the RW law, so it can only be a diagnostic. The calibrated alternative counts the hits of the uniform steps
    per $\mathcal{T}_3$-canonical class (weight-preserving $2 \leftrightarrow 2$ plaquette swaps, Proposition 4,
    Sec. 7.1) with Good–Turing / Chao1–Chao2 estimates of the unseen classes (Sec. 7.3; the failures of vector-level
    rules on circuit DEMs in Sec. 7.2). Implementation: Stage 5 of Task 7.
- Observations (Oct 2026, `method=1`, `min_hits=5`, `cov_cws=100`):
  - The uniform information-set estimate is accurate for some codes (c204: 166 expected vs 173 observed hits of the
    weight-8 codeword), but extremely pessimistic for DEMs: for `gross_uniform_X.dem` ($n=8784$, $\mathrm{rank}\,H =
    930$), $P_1 \approx 1.5\cdot 10^{-8}$ per step for $w=10$, i.e., $\sim 6\cdot 10^{8}$ steps for 1%, while the
    hit-based extrapolation needs $\sim 5\cdot 10^{3}$ steps. Steps with localized windows, which find local
    codewords much more often, are not counted in the uniform model.
  - The hit-based estimate with the representative set is conservative for codes with few minimum-weight codewords
    (c204: RW stops after $\sim 6000$ steps; the information-set estimate gives 1% after $\sim 90$ steps).
  - Hit counts can be strongly non-uniform within a weight class (`surf_d5`: some weight-5 logicals are hit 50–70
    times, others once), so that $e^{-\langle n\rangle}$ is optimistic there.
- Possible directions:
  - [x] Separate hit statistics for the uniform and the windowed RW steps (0.14.3): with `debug&1`, the binary prints
    the distinct codewords and hits of the three lowest weights found by each kind of step (`# RW step types, ...`;
    since 2026-11-18 also the row slabs apart; the codewords in the hash table, i.e., without `outC` and `maxC` at most
    `cov_cws` of the minimum weight), and the Python model check of the information-set estimate uses the hits of the
    uniform steps only. Codewords which violate the window model (e.g., time-like codewords with one error per round)
    are still found only by the uniform steps, which are kept for this. The vector rule of `min_hits` and the hit
    uniformity check used the hits of all kinds of steps (`cnt`) until 2026-11-18; since then, with a nonzero resolved
    `rw_opt`, they leave out the hits of the row slabs and of the hybrid index windows (`cnt_s`, `cnt_w`; see Task 4
    and **A rule for the row slabs** in Task 7); the canonical rule of Stage 5 of Task 7 (0.17.0) counts only the
    uniform steps (`cnt_u`), and its stop is inactive while no uniform step has found a codeword of the minimum weight
    (the window steps are informational; the status line and the summary say so since 0.17.2).
  - Empirical per-weight hit rates from the representative set, extrapolated to weights below the minimum found.
  - Account for the small-weight trivial vectors explicitly (see **Trivial Codeword Statistics** below); this may
    also give a more accurate round estimate (degenerate multiplicity). Studied for the weight-3 ones: the
    $\mathcal{T}_3$-canonical classes of Sec. 7 of the Nov 2026 notes (Stage 5 of Task 7).
  - To check: the `ksub` basis refresh (Task 3) puts found low-weight codewords into the basis $N$, which may inflate
    their hit counts and $\langle n\rangle$.

---

### Task 7: Weight-3 Degeneracies ($\mathcal{T}_3$) in RW: Implementation of the Nov 2026 Study
- [x] **Study** (Nov 2026): `doc/rw_triplet_degeneracies.tex` (with `doc/rw_triplet_degeneracies.bib`; prototypes and
  benchmarks in `scratch/triplet_rw/`, whose raw logs are only in `/tmp/exp5/` and `/tmp/exp2_out.txt`, to be copied
  to `scratch/triplet_rw/logs/`; summary in `scratch/reports/triplet_rw_analysis.md`). Weight-3 degeneracies
  (column triplets with zero sum in $H$ and $L$) come from the CNOT hook triangles of the circuit (Prop. 1, Sec. 3.1),
  are found exactly with $\sum_i \binom{|G_i|}{2}$ hash probes (Lemma 1, Sec. 3.2), and span the whole degeneracy
  space $\ker H \cap \ker L$ on 12 of 14 circuit DEMs (Sec. 3.3). Their effects on RW (ambushed pivot pairs,
  contraction, Stern buckets; Secs. 4–5), the exact information-set law and the miss estimate (Secs. 6 and 8.5; Task 6),
  the canonical stopping rule (Sec. 7), and the answers for the three non-multi-round regimes (Sec. 8) lead to the
  roadmap of Sec. 9 (Stages 1–5 and dispatch rules D1–D5; stage matrix in Sec. 8.6):
  - **Q1 — Extended CSS matrices and code-sized models** (Sec. 8.2, Prop. 5, Table 9): CNOT-order prefix hooks split
    every check of weight $w_g \ge 3$ into $w_g - 2$ triangles summing to $1_g$ ($\dim \mathcal{D}_{\rm ext} =
    \dim \mathcal{D} + n_{\rm h}$, generically $n_{\rm h} = \sum_g (w_g - 3)$ and $|\mathcal{T}_3^{\rm ext}| \ge
    \sum_g (w_g - 2)$), proving $\mathrm{GAP}_{\rm ext} = 0$ even when $\mathcal{T}_3 = \emptyset$ on the bare code;
    the measured-basis model of `compute_model_lower_bound()` equals the hook-extended CSS matrix up to column order
    ($m \times 5m$ on all six BB circuits). Stages 1, 2, and 5 work in full ($2.6\times$–$5.9\times$ hits/step for
    `V4_cnt_uni`, up to $12.5\times$ for `V6_cnt_win` on DEM-ordered models) once Stage 1 runs on matrix inputs too;
    Stages 3 and 4 (no time axis, $\le 12.7$ KiB in L1/L2) and `win=256` on data-then-hooks matrices stay off.
  - **Q2 — Static degenerate CSS and 2BGA codes $(H_X, H_Z)$** (Sec. 8.3, Thm. 5, Prop. 6, Table 10): when $w_{\rm deg}
    = 3$ (e.g., SHYPS gauge sector, $|\mathcal{T}_3| = 525$, $\mathrm{GAP} = 0$), Stages 1, 2, and 5 apply verbatim
    ($266\times$–$366\times$ hits/s). On the 7 Bicycle Race `2bga_*` codes ($w = 5$–$9$), meet-in-the-middle ($w \le 6$)
    plus ISD finds $w_{\rm deg} = w_{\max}$ ($\mathcal{T}_3 = \emptyset$); in general 2BGA codes (Lin–Pryadko 2024),
    subgroup/coset combinations can give extra light generators $w < w_{\max}$ (weight-3 ones caught by Lemma 1,
    $w \ge 4$ via low-weight search of $\mathrm{rowspan}(G)$ or extra `finG` rows). With explicit generators
    $\mathcal{G}$ (`finG`), steepest-descent $\mathcal{G}$-shortening up to $d_{\max} + w_{\mathcal{G}} - 2$ lowers
    $5.7\%$–$88\%$ of $p = 1$ candidates in the 24 sectors (supplying $92\%$–$100\%$ of the weight-$d$ hits on
    `2bga_288_4` and `2bga_292` in the $X$ sectors of Table 10, and 4 of 5 in the $Z$ sector of `2bga_292`), and
    omitting realized generators $C_P(x) \in \mathcal{G}$ from Stern Bucket 0 is loss-free ($0$ lost in $24$ sectors;
    unlisted $w_x \ge 3$ trivial columns must not be filtered). Even-weight generators give $(w/2)
    \leftrightarrow (w/2)$ sibling swaps ($\mathrm{canon}_{\mathcal{E}}$); odd-weight generators alone give none.
  - **Q3 — Single-round ($T = 1$) circuit DEMs, reduced vs. unreduced** (Sec. 8.4, Lemma 2, Table 11): in a CSS memory
    circuit with $T = 1$ cycle (`rounds=0` when cycle 1 precedes `REPEAT`), minority checks are measured once, so zero
    minority detectors exist (`drop=auto` deletes $0$ detectors, full merged DEM $=$ CSS-reduced DEM, and each
    `DEPOLARIZE2` yields $\le 3$ distinct nonzero columns; $n/m \le 9.4$, whereas two-sector reduction begins at
    $T = 2$, and non-CSS `color_xyz` stays irreducible). Within-cycle CNOT triangles keep $\mathrm{GAP} = 0$, so
    Stages 1, 2, and 5 stay on ($3.7\times$–$45\times$ hits/s for `V4_cnt_uni`, up to $1075\times$ for `V6_cnt_win`),
    Stages 3 and 4 stay off, and `win=256` still yields $6.5\times$–$33\times$ hits/step ($6.0\times$–$31\times$ hits/s)
    at $T = 1$ for $n \gtrsim 10^3$ on mitten and SHYPS from Stim's spatial column order (vanishing under random column
    permutation; on `dgross_288`, $n = 1728$, only the window variants found weight-18 hits: 47 and 115 against 0).
  - **Cross-regime $\Pr(J)$ concentration and termination** (Secs. 8.5–8.6, Cor. 2, Tables 12–13): $\kappa(H) =
    \mathbb{E}_{\Pr}[\ln \Pr(J)] + \ln\binom{n}{r} = D_{\rm KL}(\Pr \| U_r) > 0$ for every binary matrix with
    $2 \le \mathrm{rank}\,H \le n - 2$ (exclusion of dependent $r$-subsets plus basis non-uniformity), so
    `rw_infoset_find_prob` is never exact and must stay a diagnostic. Canonical `cnt_u` Good–Turing / Chao1–Chao2
    stopping halts $5\times$–$13\times$ earlier with $0$ missed logical classes when $M_{\rm eff} \gg 1$ (16–111),
    $1.9\times$–$2.2\times$ earlier on the `bb_72` extended matrix and model with $M_{\rm eff} = 3.5$ (1.3–2.0% of the
    swap clusters missed), and matches vector-level behavior when $M_{\rm eff} = 1$ (the prototype counted the Chao1
    abundances of the hits, not the Chao2 step incidences of the implementation).
- [x] **Implementation in `dist_m4ri`** (0.17.0; RW, `method=1` and `method=3`; stage-by-stage plan `M1`–`M6` in
  `scratch/triplet_rw/IMPLEMENTATION_PLAN.md`, logs in `scratch/m1_m4/{c_work,py_work}/SUMMARY.md`, benchmark in
  `scratch/bench_0.17/REPORT.md` and Section 11 of `benchmark/BENCHMARK.md`; these Stages 1–5 are those of Sec. 9 of
  the notes, not the Stage 1/2 of the Implementation Strategy at the top). Minimal interface changes: smart automatic
  defaults (D1–D5) with one expert C/Python bitmask switch (`rw_opt=-1` auto default, `0` legacy 0.16.1 off, bits
  `1..63` per-stage ablation: `0x01` T3 + contraction + filter, `0x02` G-shortening, `0x04` row slabs, `0x08` sparse
  dual, `0x10` canonical classes and stopping, `0x20` `outC` expansion; new `src/rw_triplet.{h,c}`). The automatic
  mode is `0x11` (+ `0x08` on wide DEMs, + `0x20` when collecting, and, since 2026-11-18, + `0x04` for a DEM with a
  single round or without round structure and $m \le 640$, see **A rule for the row slabs**); classical codes get no
  stage (and, as all matrices with `rw_opt != 0`, no hybrid windows: D3). Idle-machine ablation (16 threads, 22 inputs
  of the four regimes): 1.13–7.45x the minimum-weight hits per second (of the at most 100 codewords kept) on 14 of 15
  DEMs and models with `0x01`, inert on static codes; `bb_360` to the weight 24 in 2.9 s instead of 10.1 s,
  double-gross DEM to 18 in 0.54 s instead of 1.15 s (medians of 2 and 3 seeds; the lightest known weights are 23 and
  16); `rw_opt=0` within 5% of the 0.16.1 binary.
  - [x] Stage 1 (bit `0x01`, automatic for quantum inputs with `steps > 2`; 0.04–8.8 ms after merge and drop, e.g.,
    47520 triplets of `bb_360` in 8.75 ms): exact $\mathcal{T}_3$ enumeration (Lemma 1: minimum-detector buckets and a
    Zobrist hash of the columns of $(H, L)$) on the matrix that RW searches, i.e., after merging and `drop=auto` (never
    on a raw full DEM, see the costs below), building the ordered-pair table $(u < v) \mapsto w$ and the CSR adjacency
    of the triplet graph $G_3$; a pure-logical column gives $d = 1$ at once. Built before the run, since 0.17.2 within
    the timeout (not for `method=2`, nor for very short screening runs, `steps <= 2`); D1: if
    $\mathcal{T}_3 = \emptyset$ (static codes with checks of weight $\ge 4$), nothing is kept.
  - [x] Stage 2 (bit `0x01`; with `finG` bit `0x02`, explicit only: on top of the automatic mask, `0x13` against
    `0x11` gives 0.84–1.00x hits/s on four static codes and 1.37x on `2bga_288_4`, so Rule D2 keeps it off): test
    $\mathrm{sig}(y) \ne 0$ with the 64-bit reduced-logical syndromes before the support of a $p = 1$
    candidate is formed; greedy $2 \to 1$ / $3 \to 0$ contraction of the $p = 1$ candidates of weight at most
    $\min(d_{\max} + 8, 64)$ and of the pair candidates up to $\min(d_{\max} + 1, 64)$ (0.17.1 caps shortening at
    `RW_SHORTEN_WMAX = 64` so heavy initial candidates do not incur $O(w^3)$ scans); and skip the columns with
    $\mathrm{sig}(x) = 0$, $w_x \le 2$ in the buckets of `rw_pairs_step()` (Stern Bucket-0 filter, loss-free for the
    distance only together with the contraction: Thms. 1–3, Secs. 4.1–4.3; since 0.17.2 only while
    $d_{\max} + 8 \le 64$, plus $\mathrm{dW}$ when collecting, below the cap; when collecting codewords, active only
    with bit `0x20`, which restores the codewords removed through $2 \leftrightarrow 2$ exchanges, $1 \to 2$ splits,
    and, since 0.17.2, $1 \leftrightarrow 1$ swaps of identical columns, C1-14 resolved). Prototypes:
    $2.8\times$–$20.2\times$ the minimum-weight hits per second of windowed RW (Sec. 5). With `finG`
    (D2): steepest-descent shortening by the rows of $G$ up to weight $\min(d_{\max} + w_G - 2, 64)$, since 0.17.2
    before the $\mathcal{T}_3$ contraction (with `0x03`, contracting first lost about 5% of the minimum-weight hits on a
    constructed $[[8,1,3]]$ code, against the loss-free $G$ filter: TEX2-11 of the 0.17.1 review), and filtering of
    realized generators only (Thm. 5, Sec. 8.3; e.g., 272 of the 296 weight-$d$ hits of `2bga_288_4` came from
    shortening; also only below the cap, and not when collecting). Never filter columns with $\mathrm{sig}(x) = 0$,
    $w_x \ge 3$ whose circuits are not listed.
  - [x] Stage 3 (bit `0x04`, explicit only until 2026-11-18: the slabs never reach the weight 18 of the double-gross
    DEM in 25 s and slow the gross DEM to d 3.4x against `rw_opt=0` (4.4x against `0x01`); but on the $T = 1$
    double-gross DEM they found the weight 16 in 0.2–0.7 s, where the other masks found 17–18 in 12 s, although they
    often find the same few codewords again, which raised $\langle n\rangle$ of the vector rule; since the row-slab
    study, automatic for a DEM with a single round or without round structure and $m \le 640$, and their hits are not
    counted for $\langle n\rangle$, see **A rule for the row slabs**): row-slab windows (a contiguous range of
    $m_{\rm sub}$ detectors of a DEM in time order, $\min(320, m/2)$ with 15% on each boundary slab until 2026-11-18,
    now $m/2$ and only the two boundary slabs; the columns inside it, MIS push-back order, Stage 2) for any DEM with
    $m \ge 4$, `kwin=0`, and the rows in time order (`sort_rows=0`; the gate $m \ge 600$, $T \ge 2$ of D4 in the notes
    is not implemented), with positive weight on the two boundary slabs: $49\times$–$493\times$ the window hits per
    second on `shyps_225` and `bidir`, $0.33\times$–$2.13\times$ for $m$ from 420 to 561, and no hits on `dgross_288`
    with uniform slab starts (Sec. 4.4, Sec. 5). This is the item **RW window steps restricted to the window** of
    section 4.
  - [x] Stage 4 (bit `0x08`, automatic behind the gate below, for quantum codes with at most 64 rows of $L$;
    bit-identical to the dense elimination; gated inputs: 1.51x steps/s on the double-gross DEM and 2.65x on `bb_360`
    against `rw_opt=0`, 1.55x and 2.60x against `0x11`; forced elsewhere 0.60–0.98x against `0x11` on the other DEMs
    and models, 0.49–1.15x on static codes; no `# RW FKG score`): sparse-dual $m \times m$ inverse RREF with lazy
    reduced columns (Prop. 3, Sec. 4.4: the same pivots, circuits, and signatures) behind a heuristic gate (D4: the
    dense $m \times n$ matrix above 512 KiB, i.e., spilling L2, and $n/m \ge 20$ or $m \ge 1400$):
    $1.16\times$–$2.66\times$ RW steps per second on `bidir`, `bb_72_full`, and `dgross_288`, $0.83\times$–$0.96\times$
    below the gate (Sec. 5).
  - [x] Stage 5 (bit `0x10`, automatic for quantum inputs with `min_hits > 0` and `kwin <= 0`; line `# RW canonical`
    with `debug&1`, parsed by `dist_m4ri.py`; with `min_hits=5`, `0x11` stops 2.3–9x sooner than `rw_opt=0` on the
    degenerate models and surface/color DEMs, and 1.3–7x later where many classes exist, i.e., 1.5–3.2x sooner on the
    models, and 2–57x later, than `0x01`): maintain a separate canonical-class table (up to $2^{24}$ classes and
    codewords, then the vector rule; canonical forms up to the weight 64) keyed by $\mathrm{canon}_{\mathcal{T}_3}(c)$
    (by $\mathrm{canon}_{\mathcal{E}}(c)$ of Prop. 6 if $\mathcal{T}_3 = \emptyset$ and $G$ is given; raw vectors
    otherwise, D5) so `p->codewords` continues to store raw irreducible supports for `outC` / `maxC` without
    interference; count the step-incidences of the uniform steps only (`cnt_u`), and stop by the Good–Turing /
    Chao1–Chao2 rule of Sec. 7.3 instead of the vector-level `min_hits` (inactive while no uniform step has found a
    codeword of the minimum weight; the status line and the summary say so since 0.17.2); report
    `rw_infoset_find_prob` only as a diagnostic (Cor. 2, Sec. 8.5), optionally with the zero-cost Harris–FKG score
    (Cor. 1; the line `# RW FKG score` comes with any stage, for the dense full-matrix steps with pairs, not with
    `0x08` and not for the slab steps). The Python wrapper parses the new statistics (and its model check of the
    information-set estimate is updated); `min_hits` and `cov_cws` keep their meaning for raw vectors.
  - Windows (D3): keep the hybrid `win=256` steps for DEMs in circuit column order ($T \ge 2$; $T = 1$ with
    $n \gtrsim 10^3$, where the spatial order alone gives $6.5\times$–$33\times$ on mitten and SHYPS, Lemma 2 and
    Sec. 8.4); uniform steps only for extended matrices (data columns, then hooks) and static codes. MIS Drop is never
    used (Prop. 2). Implemented as: hybrid windows for every DEM with $n \ge 500$, and for matrices only with
    `rw_opt=0` or `win_hyb > 0` (also when no stage applies, e.g., for classical codes); since 2026-11-18, a DEM with
    the row slabs of `0x04` (automatic for a single round) gets a slab instead on every other step, also for
    $n < 500$.
  - Tests: the same distances with each stage on and off, and verified codeword-output behavior with `outC` / `dW`
    (codes, models, $T = 1$ and multi-round DEMs, `method=1` and `method=3`, one and many threads); hits per second and
    time to the distance in `benchmark/BENCHMARK.md`; README, `--help`/`--morehelp`, `introduction.md`, and the Python
    docstrings.
- [x] **Non-interfering codeword output (`outC` / `maxC`, weights $w \le d + \mathrm{dW}$) and $\mathcal{T}_3$-based
  enumeration from recorded representatives** (0.17.0: the Stern Bucket-0 filter only with bit `0x20` when collecting,
  the raw candidate kept besides its contracted form when collecting with `dW >= 1`, and the $\mathcal{T}_3$ BFS of bit
  `0x20`, automatic with `outC`/`maxC` for quantum codes; RW exports the complete or nearly complete CC sets, e.g.,
  `surf_rot_d5` 8172/8172 in 10 steps and `color_xyz_d5` 5021/5030 (no log was saved), and in the benchmark
  `mitten_150` at $T = 1$ 100/100 codewords of weight 7 in 4000 steps against 74 with `rw_opt=0`; still open: the
  optional export of compact canonical representatives):
  - Separate the two targets cleanly (`collecting = (outC != NULL || maxC > 0)`):
    1. *Distance-bound mode* (`!collecting`): full Stage 2 contraction ($2 \to 1$ / $3 \to 0$), Stern Bucket-0 pruning
       ($\mathrm{sig}(x) = 0, w_x \le 2$), and Stage 5 canonical stopping run at maximum speed with zero export work.
    2. *Codeword-collection mode* (`collecting` with $\mathrm{dW} \ge 0$): Stage 1 and Stage 4 (Prop. 3) leave
       candidates bit-for-bit unchanged; when $\mathrm{dW} \ge 1$ and a raw $p = 1$ circuit $C_P(y)$ already satisfies
       $|C_P(y)| \le d_{\max} + \mathrm{dW}$, record the raw irreducible codeword *in addition* to its contracted
       descendant so contraction never hides non-contraction-minimal irreducible codewords of weight $d + 1 \dots d +
       \mathrm{dW}$; keep raw vectors in `p->codewords` while tracking convergence on `p->canon_table`.
  - **Efficient post-RW DEM codeword enumeration from representatives and $\mathcal{T}_3$**: allow RW to run at full
    distance-bound speed (with Stern Bucket-0 pruning and early canonical stopping) to collect class representatives in
    $[d, d + \mathrm{dW}]$, then expand `p->codewords` in RAM before `nzlist_write()` (respecting `maxC` and `irred=1`):
    1. *Equal-weight sibling BFS ($w \to w$)*: apply shared-hub $2 \leftrightarrow 2$ plaquette swaps $c \mapsto c
       \triangle (T_1 \triangle T_2)$ (Prop. 4, using Stage 1's `pair_hash` and $G_3$ CSR adjacency) to enumerate full
       plaquette equivalence components at weight $w$ in milliseconds (e.g., 1 representative $\to$ all 128 weight-3
       codewords on `surf_d3` in $< 0.1$ ms, or $4734+$ weight-5 siblings on `surf_d5`).
    2. *Upward triplet-split BFS ($w \to w + 1 \le d + \mathrm{dW}$)*: for each $z \in c$ and each triplet $T =
       \{u, v, z\} \in \mathcal{T}_3$ with $\{u, v\} \cap c = \emptyset$, form the weight-$(|c| + 1)$ codeword $c' =
       (c \setminus \{z\}) \cup \{u, v\}$ (the inverse of $2 \to 1$ contraction, splitting e.g. a hook fault into two
       data faults), verify irreducibility via `csr_cols_rank(H, c') == |c'| - 1` when `irred=1`, and continue BFS up
       to $d + \mathrm{dW}$ (recovers all $1 \to 2$ triplet expansions omitted by Stern Bucket-0 pruning).
    3. *Caveat and scope*: $\mathcal{T}_3$-BFS enumerates the entire $\mathcal{T}_3$-connected equivalence neighborhood
       of the recorded representatives up to $d + \mathrm{dW}$; logical cosets (or weight-bounded components) not yet
       seeded by RW still require RW steps (or CC in `method=3`) to hit at least one representative. Moreover, while
       $2 \leftrightarrow 2$ exchanges and $1 \to 2$ splits restore the $\mathcal{T}_3$ moves removed by the Stern
       filter, the codewords that use a column identical to a pivot column ($w_x = 1$, in matrices with identical
       columns, e.g., `finH`/`finL` exported from a DEM without merging, or `merge=0`) need the $1 \leftrightarrow 1$
       swaps of identical columns, which bit `0x20` applies since 0.17.2 (C1-14 resolved).
       Optionally also support exporting compact canonical representatives (`outC` option or companion `.nz`) for
       downstream decoders (`vecdec`).
- [ ] **Efficient generation of full codeword lists from a compressed one** (for `outC` / `maxC`, refs: C1-14,
  `rw_opt` `32`, the canonical classes of Stage 5): keep one representative per class during the search and expand on
  export using the symmetries of the code (e.g., the translations of BB codes), the $2 \leftrightarrow 2$ swaps (and
  $1 \to 2$ splits) of $\mathcal{T}_3$, identical (merged) columns, the rows of $G$, etc., so that `outC` / `maxC` with
  RW are complete without the "only with `32`" restriction (the identical columns of C1-14 are handled by `32` since
  0.17.2; the symmetries, the $\mathcal{T}_3$ swaps, and the rows of $G$ remain), while also allowing optional
  export of the compressed representative list itself (e.g., for `vecdec`).
- [x] **A rule for the row slabs (`rw_opt` `4`, explicit only until 2026-11-18)**: they found the weight 16 of the
  single-round double-gross DEM much sooner but often repeat the same few codewords; options: an explicit fast-first
  upper-bound pass with slabs, a small fraction of slab steps, more randomization of the slab ranges, or the slab hits
  excluded from the `min_hits` statistics.  The row-slab study (Task 7, `scratch/slab_study/findings.md`) proposes:
  (1) the boundary slabs as the default positions (`slab_bnd=50`, i.e., the two detector layers of a $T = 1$ DEM at the
  default height $m/2$; no random heights, which were worse); (2) never slabs only (the uniform steps find the codewords
  across the layers); (3) automatic slabs only where $T = 1$ is known (e.g., `dist_m4ri.py` for DEMs generated with one
  round), or for a DEM without round structure and $m \le 640$; (4) the slab and index-window hits counted apart and
  excluded from $\langle n\rangle$ of the vector `min_hits` rule, Stage 5 kept on the uniform incidences.
  - **Done (2026-11-18)**: (1) slabs of height $m/2$ (`slab_rows=0`; was $\min(320, m/2)$), only the two boundary
    slabs (`slab_bnd=50`; was 15% each), on every other step, the others uniform (`slab_every=2`; `slab_every=1`, slabs
    only, is an error). (2) Rule D4: the automatic `rw_opt` has bit 4 for a DEM (`kwin=0`, rows in time order) with
    `dem_rounds=1` (new binary option, the rounds $T$ if known: 0 unknown, $\ge 2$ no automatic slabs; `dist_m4ri.py`
    passes the rounds of a Stim circuit, `circuit_measurement_rounds()`: the largest number of measurements of a qubit,
    so that shallow multi-round circuits such as the surface code with 3 rounds get no slabs), or
    with `dem_rounds=0` for a DEM without round structure (no time translation by $2 \le D \le m/3$ detectors with a
    score of at least 1/2, `dem_round_estimate()`, now also without `debug&1`) and $m \le 640$; the run plan and the
    input summary say why. (3) With a nonzero resolved `rw_opt`, $\langle n\rangle$ counts the hits of the uniform
    steps, of CC, and of `finC` (and of the windows of `kwin > 0`), not those of the row slabs and of the hybrid index
    windows (counted apart: `cnt_s`, `cnt_w`, `row slabs: cws=..., hits=...` in `# RW step types`), over the codewords
    with a counted hit; while no codeword of the minimum weight has one, the stop is inactive (status line, summary
    note); a resolved `rw_opt` of 0 counts all hits, as in 0.16.1. Stage 5 unchanged. The slab fraction and D4 are
    re-checked in the final benchmark (below).
- [ ] **Double-gross schemes**: re-run the author's 76 double-gross schemes that reached the weight 18 with at least
  $10^5$ steps and several seeds each.
- [ ] **Hook-aware screening of addressing orders** (the schedules of the syndrome-extraction circuits).
- [ ] **Efficient generation of low-weight full-DEM codewords from a simplified-DEM or $T = 1$ (folded-circuit)
  sample** (up to $d + \mathrm{dW}$, for `outC` / `vecdec`):
  - **1. Multi-round simplified (`drop=auto`) DEM $\to$ full multi-round DEM**: currently `drop=auto` maps each kept
    column to its single *clean* twin ($H_{\rm drop} e = 0$), so `outC` omits (i) same-weight correlated $Y$-twin lifts
    whose minority syndromes cancel and (ii) heavier mixed-sector splits ($Z \to Y + X$). Retain the pre-drop merged
    full DEM and fiber map $\mathrm{Fiber}(u)$ ($|\mathrm{Fiber}(u)| \le 4$ per `DEPOLARIZE2` $Z$-part) when `outC` is
    requested, and expand each simplified codeword $c = \{u_1, \dots, u_w\}$ in two fast steps:
    1. *Zero-slack fiber cancellation ($w \to w$)*: split $c$ into connected components on the minority-detector overlap
       graph of $\bigcup_{u \in c} \mathrm{Fiber}(u)$ (isolated positions take their unique clean preimage; small
       clusters solve $\bigoplus_{u \in C} H_{\rm drop} f_u = 0$, $f_u \in \mathrm{Fiber}(u)$, by tiny GF(2) /
       meet-in-the-middle search in microseconds).
    2. *Positive-slack $\mathcal{T}_3(\text{full})$ splits ($w \to w + 1 \le d + \mathrm{dW}$)*: every pure-minority
       completion of a $Y$-twin is a full-DEM triangle $\mathrm{col}(e_Z) \oplus \mathrm{col}(e_X e_Z) \oplus
       \mathrm{col}(e_X) = 0 \in \mathcal{T}_3(\text{full})$; run local $2 \leftrightarrow 2$ + $1 \to 2$
       $\mathcal{T}_3$-BFS on the full columns touching $c$'s neighborhood (with `irred=1` rank check and `maxC`).
  - **2. $T = 1$ DEM sample $\to$ full $T$-round DEM for folded (mirror-switched) circuits** (arXiv:2604.09797):
    1. Partition each $T = 1$ codeword into pre-cycle data faults, intra-cycle gate/ancilla faults, and post-cycle /
       readout faults; for each round $t \in \{1, \dots, T\}$, embed intra-cycle mechanisms into round $t$ using forward
       addressing for odd $t$ and mirror-reversed addressing for even $t$ (matching boundary data faults to inter-round
       mechanisms on $(D^{(t-1)}, D^{(t)}, D^{(t+1)})$ by detector/observable signature, verified on $(H_{\rm simp},
       L_{\rm simp})$).
    2. Run in-RAM $\mathcal{T}_3$-BFS ($2 \leftrightarrow 2$ inter-round time-like plaquettes + $1 \to 2$ splits up to
       $d + \mathrm{dW}$) on the $T$-round simplified DEM to generate multi-round deformations, then lift to the full
       $T$-round DEM via step 1 above.
- [ ] **Simplify `d_ext` construction via the $T = 1$ DEM and its 2-to-1 detector collapse**:
  - *Exact relation ($d_{\rm ext}$ vs. $T = 1$ DEM)*: the extended CSS matrix (`tmp/distance.py`) does **not** coincide
    directly with the $T = 1$ DEM (`rounds=0`): the $T = 1$ DEM has **two** detector rows per measured check ($m_{T=1} =
    2 m_{\rm meas}$: initial check $D_h^{(1)}$ and check-plus-readout $D_h^{(2)}$) plus readout errors, preserving
    intra-cycle hook timing (`bb_72`: $T = 1$ DEM is $72 \times 432$ with $d_{T=1} = 6$, whereas the extended matrix is
    $36 \times 180$ with $d_{\rm ext} = 5$; Secs. 8.2 vs. 8.4 of `doc/rw_triplet_degeneracies.tex`).
  - *Replace `tmp/distance.py` hook extraction by `rounds=0` chain folding*: summing $D_h^{(1)} \oplus D_h^{(2)}$ for
    each check $h$ in the $T = 1$ DEM (`compute_model_lower_bound(circuit, rounds=0)`, `minority=False`) drops readout
    errors and yields the **exact** $m_{\rm meas} \times n_{\rm ext}$ extended CSS matrix whenever all cycles share the
    same (or mirror-reversed) CNOT order and post-CNOT ancilla noise (Sec. 8.2)—bypassing `extract_matrices_and_hooks()`
    and `modify_matrices()` completely and fixing their ancilla-classification failures on `hef` and `2bga_102`.
  - *When to skip the extended matrix and use the $T = 1$ DEM directly*: for **folded circuits**, $d(T = 1) =
    d_{\rm circ}$ is exact, keeps intra-cycle hook timing, and is still tiny ($2 m_{\rm meas} \times n_{T=1}$, with
    `drop=auto` trivial by Lemma 2), so skip $d_{\rm ext}$ and run `compute_dem_distance(circuit, rounds=0)` directly
    (note: for general non-folded periodic circuits, boundary pinning at $T = 1$ can make $d(T = 1) > d(T \ge 2)$, so
    `compute_model_lower_bound(..., rounds=0)` remains the unconditional lower bound while $d(T = 1)$ requires folded or
    $\mathcal{P}_1$-sandwich verification).
- [x] **Placement: `dist_m4ri`, `qec_cert`, or both** (Nov 2026 analysis of the author's question; measurements in
  `scratch/todo_arch/startup_bench/summary.md`):
  - `dist_m4ri`: all five stages. They change the RW steps, the candidate stream, the codeword hash, and the hit
    statistics, which exist only here: with `engine="auto"`, codeword lists (`outC`, `maxC`, `dW`, e.g., for vecdec),
    `method=1`, `finC`, `smax > 0`, `pmin > 0`, and `start` lists always run the native binary
    (`_can_delegate_to_cert()` in `dist_m4ri.py`; `engine="cert"` refuses codeword lists and hands the rest to
    `qec_cert`), and `qec_cert` returns a single verified witness. RW is also the fastest source of the upper
    bounds that `qec_cert` needs: 0.13–2.38 s to a minimum-weight witness on the 13 CSS codes of its benchmark that CC
    does not certify in 60 s, e.g., 0.18 s against 2.37 s for its own Stern ISD on `yarn_smitten_1200`
    (`../qec-cert/doc/benchmarks_3way.md`, Sec. 7.2.2).
  - Startup (a prototype measurement before 0.17.0: a harness for Stage 1, and the binary of 0.16.1 on one thread; the
    implementation of 0.17.0 took 0.04–8.8 ms, see Stage 1 above): on the `drop=auto`-reduced DEM, Stage 1 takes
    0.1–66 ms up to $n \approx 3 \cdot 10^4$ (on the simplified DEM of dgross_288: 20 ms and 3.9 MiB, 6.75 MiB at the
    peak, 11% of its 0.19 s before the search, and 0.95 s per RW step), 34 ms for bb_360, and 0.11 s and 16 MiB (29.5
    MiB at the peak) for bb_756 ($n = 1.3 \cdot 10^5$): about 1% of the 2.3 s, 3.3 s, and 10.9 s that the binary
    spends before the search on the full DEMs of dgross_288, bb_360, and bb_756 (reading, merging, `drop=auto`), and up
    to 27% only where that time is below 0.25 s. About 1 µs and 130 bytes per triplet. On a raw full DEM (merged only)
    it would take 0.05–4.2 s and up to 475 MiB (642 MiB at the peak; bb_756: $3.6 \cdot 10^6$ triplets), hence after
    `drop=auto` only. Codes with checks of weight $\ge 4$: no triplet, found in at most 0.1 ms; the hash of the rows of
    $G$ with the incidence lists takes 1.5–14 µs. The fixed costs per call are larger: 10 ms to start the binary,
    0.11 s to start Python and import `dist_m4ri.py` (0.045 s for the import alone), and 0.2–0.6 s to import
    `qec_cert` (0.215 s in the fresh processes of the benchmark of Section 11.3, 0.64 s in this earlier, colder
    measurement). So the added analysis does not slow the startup noticeably and gives no reason to move the stages.
  - `qec_cert` (optional, its upper-bound stage only): Stage 2 fits `ts_enumerate()` in `../qec-cert/src/ub/stern.c`,
    which has the same $p = 1$ / $p = 2$ structure; Stage 3 exists there in another form (elimination restricted to
    the rows touching a time slab of 1–3 rounds or a Tanner-graph ball, see **RW window steps restricted to the
    window**); Stages 4–5 do not apply (short runs, no hit statistics). Its exact search could use $\mathcal{T}_3$ as
    dominance sets: with `use_dom`, a weight-3 set excludes its two other columns once one is chosen
    (`../qec-cert/doc/soundness_search.md`, Sec. 8), whereas `dual_stabilizers()` now gives only a basis of low-weight
    trivial vectors, and only for $n \le 2000$ (at most 16384 sets).
  - Both: the same pruning in the CC of `dist_m4ri` (beyond the notes, untested): put the two partners of every
    triplet through a chosen column into the forbidden set of `cc_bnb()`. It is sound in the CC rounds that certify
    the distance (no lighter logical exists, so every logical of the current weight has at most one column of each
    triplet) and for the minimum-weight codewords, but not for the heavier codewords collected with `dW > 0`. Keep one
    specification of Lemma 1 for the two code bases (a small C routine in each; no library dependency between them),
    and change `engine="auto"` (item at the end of section 4).
- [x] **Multiprocessor scaling benchmark (`p = 1 .. 128` threads)** (done 2026-11-13 on the idle server:
  `scratch/bench_0.17/` with `REPORT.md`, `benchmark/BENCHMARK.md` Sections 4 and 11.2, figures `scaling_*.png` with the
  0.17.0 curve and `scaling_rw_017.png`). Results: double-gross DEM RW 34x at 64 threads (0.15.2: 11x), 0.63 s instead
  of 2.36 s; `bb_72` full DEM with hits recorded 63x at 128 threads against 34x for `rw_opt=0` (1.9x the hits per
  second: the per-step coalescing removes the `cw_mutex` bottleneck); `bb_72` model at 16 threads 1.36x the hit rate
  of 0.16.1 at 16 threads, 1.12x its best (at 8 threads), and 1.32–1.69x at 64–128 threads; `bb_360` with
  `nothrottle=1`: 120–132 steps/s at 32 and 128 threads (63 at 64) against 33–35 for `rw_opt=0`; the default throttle
  of these short runs is set by the steps throttle ($\lceil \texttt{steps}/10 \rceil$), and on the 236-GiB server the
  memory throttle allows the cap of 32 RW threads to both modes (the Stage 4 footprint matters on smaller machines:
  16 GiB, 10 against 32 threads for `bb_756`). Open: `-1` on the `2bga_102` DEM at 64–128 threads (0.62–0.88x the
  steps per second of `rw_opt=0` in two series, 0.93x at 16 threads; not from `0x10`); the CC of the double-gross DEM
  0.05–0.07 s slower than with the 0.16.1 binary (note: the cap `RW_SHORTEN_WMAX = 64` of 0.17.1 is expected to remove
  the 1.45x longer first RW steps of `-1` on `bb_756`, from the $O(w^3)$ contraction of heavy initial candidates; not
  re-measured). Plan (done as above; `M5` of
  `scratch/triplet_rw/IMPLEMENTATION_PLAN.md`, updating `benchmark/BENCHMARK.md` Section 4):
  - Sweep `threads = 1, 2, 4, 8, 16, 32, 64, 96, 128` (default throttling vs. `nothrottle=1`, NUMA/socket-aware,
    medians of $\ge 5$ runs for short cases) comparing `0.16.1` (`rw_opt=0`) against the Stage 1–5 pipeline (`rw_opt=-1`
    and per-stage ablations) across all four input regimes:
    1. small and medium CSS / 2BGA codes (`bb_72`, `2bga_102`, `gross_144`, `double_gross_288`) and extended/model
       matrices, checking that thread-local canonicalization and intra-step hit coalescing eliminate `cw_mutex`
       contention despite $3\times$–$20\times$ higher hit rates;
    2. medium full and $T = 1$ DEMs (`bb_72`, `mitten_150`, `2bga_102`), measuring `steps/s`, `hits/s`, and `method=1,
       2, 3` wall times;
    3. memory-bandwidth-limited deep/wide DEMs (`double_gross_288`, `shyps_225`, `bb_360`, `bb_756`), testing how
       in-L2 Stage 3 row-slab windows (`< 128` KiB working set) and Stage 4 sparse-dual RREF ($m \times m$ without
       `mHT` transpose, relaxing the 15 MB/thread dense throttle) lift the 16–32-thread DRAM bandwidth ceiling.
- [x] **Two-stage certification benchmark (`dist_m4ri` $\to$ `qec_cert` portfolio)** (done 2026-11-13: 35 instances,
  `timeout=45`, 64 threads, fresh processes, `scratch/bench_0.17/REPORT.md`, `benchmark/BENCHMARK.md` Section 11.3,
  `figures/portfolio_ecdf.png`). Certified exact: native 26, `qec_cert` 32, the delegation of 0.16.1 32, the two-stage
  `"auto"` 31; median time on the 20 easy instances 0.087 s for `"auto"` against 0.443 s for 0.16.1 (`import qec_cert`:
  0.215 s); the 0.17.0 default $\tau_1 = 22.5$ s (at `timeout=45`) costs time where `qec_cert` is the faster certifier
  (`bb_360` 20.1 s against 2.45 s), and $\tau_1 = 2$ s is the best, or within the run-to-run noise, on all 8 instances
  of the sweep (31 exact in 266 s against 294 s). Follow-ups (done in 0.17.1): see the item **`engine="auto"` as a
  two-stage portfolio** in section 4. Plan (done as above, with $\tau_1 \in \{2, 5, 15, 22.5\}$ s; `M5` of
  `scratch/triplet_rw/IMPLEMENTATION_PLAN.md`, paired with **`engine="auto"` as a two-stage portfolio** in section 4):
  - Systematic 4-way benchmark across Track A (static CSS, BB, Mitten, and 2BGA codes), Track B ($T = 1$ and
    multi-round circuits/DEMs, including `gross`, `mitten_270`, `2bga_102/120`, `shyps_225`, `dgross_288`, `bb_360`),
    and classical LDPC codes (`c204H`, `c1920H`): (1) standalone upgraded `dist_m4ri`, (2) standalone `qec_cert`
    (`engine="cert"`), (3) `0.16.1` unconditional `engine="auto"`, and (4) two-stage `engine="auto"` (`dist_m4ri` first
    for budget $\tau_1$, escalating open brackets `dmin < dmax` to `qec_cert` seeded with `wmin=dmin` and the verified
    RW upper-bound witness `wmax=dmax-1`).
  - Sweep Stage-1 budget $\tau_1 \in \{2, 5, 15, 30\}$ s and DEM raw-mechanism fast-path thresholds at $p = 16$ and
    $p = 64 / 128$ threads (60 s total cap per instance), reporting exact certifications, bracket widths, startup
    savings on small/classical inputs, and cumulative ECDF (instances certified vs. wall time).
- [x] **Review of 0.17.1 and the fixes of 0.17.2** (2026-11-15; 243 verified findings in
  `scratch/review_0.17.1/VERIFIED.md`, the fixes and their checks in `scratch/fix_0.17.2/`):
  - Binary: repeated Matrix Market entries summed mod 2, with a warning (the dense and the sparse readers disagreed,
    and CC could certify a wrong lower bound; `examples/surf_d3_L.mmx` and `surf_d5_L.mmx` deduplicated), and index
    range errors; a `finC` index 0 is an error (it was read as the column $-1$: a wrong exact $d = 1$); integer values
    such as `1e5` or `100000.0` (`1e5` was read as 1), other trailing text ignored with a warning, `timeout=inf`, NaN
    rejected; `dW < 0` read as 0; DEM instruction tags; the $G$ descent before the $\mathcal{T}_3$ contraction, and the
    Stern filters only below the cap 64; the $\mathcal{T}_3$ build counted in the timeout; the inactive canonical
    `min_hits` stop reported (status line, summary, `# RW canonical` with `n/a`, a note); `drop=auto` says when its
    search was not exhaustive and prefers twins with the same observables; the `ksub` fallback before the stages; an
    input without columns is an error, one without rows runs CC only; help texts and comments; Tests 123–132 (the
    stop polls of the sparse dual, Stage 4 together with Stage 5, and the changes above).
  - Python: `engine="cert"` applies `pmin` (the old `dem:...:pmin=` cache records are dropped), warns on the options it
    ignores, and does not pass the caller's `dmin`; no cache-key collisions for lists of NumPy rows; `method=2` with
    `dmax` keeps the `dW` rounds; the binary's warnings also with `debug=0`; one `ImportError` for an unusable
    `qec_cert`, one warning per process with `engine="auto"`; CLI exit code 2 for import, binary, and file errors;
    `timeout=None` = 60 s for every engine; `[1, 1, 0]` for $d = 1$; the DEM and circuit helpers (tags, `MPP`
    records, idle noise across `REPEAT`, ...); the CLI parser (numbers, `finH= FILE`, flags as `key=value`, negative
    values); help texts and docstrings; tests.
  - Docs: README, `introduction.md`, the notes `doc/*.tex`, and `benchmark/BENCHMARK.md` (e.g., the lightest known
    codewords of the double-gross and `bb_360` DEMs have the weights 16 and 23).
  - [ ] Timings to re-measure on the idle server (`scratch/fix_0.17.2/cfix/postponed_timing.sh`): the stop time of
    `bb_756` with `timeout=20` and the sparse dual (37–43 s in 0.17.0, before the stop polls of 0.17.1); short
    timeouts with the $\mathcal{T}_3$ build counted; steps/s and hits/s while $d_{\max} + 8 > 64$ (filters off);
    `rw_opt=3` with `finG` and triplets; `drop=FILE` with $A \ne 0$ on a large DEM; the `ksub` fallback on a DEM; the
    README numbers of the double-gross CC (0.15.x, with the odd rounds) and the hit rates with `cov_cws=0`.
  - [ ] Open: a fallback of the canonical rule where only the window steps find the minimum weight (deep DEMs; since
    0.17.2 reported, not changed).
  - [x] C1-14: the Stern filter with identical columns when collecting: bit `0x20` also applies the
    $1 \leftrightarrow 1$ swaps of identical columns (0.17.2).
  - [x] k = 0 (no logical codeword): `0 0 0` / `[0, 0, 0]` with every engine and solver (binary, `qec_cert` status
    `infeasible`, `codedistance`, `engine="auto"`, both CSS sectors), one note on `stderr` (not with `--silent`), not
    cached (0.17.2; before, the binary printed a vacuous lower bound above $n$ and `'cert'` gave `[0, 0, 0]`); Python
    `solver="codedistance"` rank check uses bit-packed GF(2) elimination on reduced matrices (and `m < n` shortcut).
  - [x] Python CLI: disabled-option warnings (`--simple`, `--full`, `noscan`, `cbeg`, `cend`, `irred=0`, `css=`)
    printed to `stderr` even with `--silent` (PY-C17); integer options keep their numeric prefix with a warning (as in
    the binary, e.g., `steps=1.5` $\to 1$, `threads=4x` $\to 4$).
- [x] **Row-slab correlation and coverage study (`rw_opt` `4`)**: examine not only benchmark speedups and hit rates of
  Stage 3 row slabs (`rw_slab_step()`, at the time of the study a contiguous block of $m_{\rm sub} = \min(320, m/2)$
  detectors on every other RW step when `kwin=0` and `sort_rows=0`, with 15% weight on each boundary slab
  $r_0 \in \{0, m - m_{\rm sub}\}$ and 70% uniform; the new defaults: **A rule for the row slabs**), but the
  correlations among the codewords found:
  - **Starting points and data**: in the 2026-11-16 re-measurement (`scratch/fix_0.17.2/bench_post/REPORT.md`, B6),
    `0x05` on `dgross_288_T1` ($T = 1$, $m = 288$, $m_{\rm sub} = 144$) found weight 16 in 11 of 11 seeds (median
    0.081 s, range 0.024–0.553 s), against 0 of 5 seeds each in 12 s for `0`, `0x01`, and `-1` (weights 17–18; cf.
    C1-17 in `scratch/review_0.17.1/c1_dist_m4ri_c.md`, where `0x15` and `-1` tied on the folded `dem_T1_X.dem`). At
    the same time, the hit counts show that slabs find the same few codewords over and over (e.g., `mitten_150_T1`:
    942 slab hits on 4 codewords vs. 17,443 index-window hits on 99; `shyps_225_T1`: 716,121 on 96 vs. 77,363 on 100;
    fewer distinct codewords on `2bga_102_X`, `mitten_150_simp`, and `gross_144_full`; see **A rule for the row slabs**
    above).
  - **Questions to measure**:
    1. *Repeat structure*: distributions of hits per distinct codeword and per $\mathcal{T}_3$-canonical class, split
       by step type (uniform, window, slab).
    2. *Discovery curves*: cumulative new distinct codewords and new canonical classes per step (and per second) by
       step type and step mixture.
    3. *Within-step and nearby-step correlations*: pairwise support overlap, shared columns, and detector-time position
       along the DEM for codewords found in the same step ($p = 1$ circuits and $p = 2$ pairs of one elimination) and
       in consecutive or nearby steps.
    4. *Slab parameters and number of rounds $T$*: dependence on the slab height $m_{\rm sub}$ (rows), slab position
       $r_0$ (boundary weights vs. uniform vs. jittered ranges), randomization, and the circuit round count $T$
       ($T = 1$ vs. shallow and deep multi-round DEMs).
    5. *Coverage*: which logical cosets and $\mathcal{T}_3$-canonical classes are reached by slabs, by `kwin` index/BFS
       windows, and only by full-matrix uniform steps (e.g., time-like or multi-round codewords).
    6. *Effective sample size and stopping estimators*: effective sample size $N_{\rm eff}$ of correlated slab and
       window hits, and its implications for the `min_hits` vector rule ($\langle n\rangle$ over `cnt`, inflated by
       repeats) and for the Stage-5 canonical Good–Turing / Chao1–Chao2 estimators (currently `cnt_u` uniform-only,
       C1-01): whether to exclude, down-weight by $N_{\rm eff}$, or explicitly model slab and window hits.
    7. *Consequences for defaults*: whether to enable slabs automatically on single-round ($T = 1$) DEMs, what fraction
       of RW steps should be slabs (or a short initial slab pass), and how slab positions and sizes should be
       randomized.
  - **Method**: add a `debug` option in `src/dist_m4ri.c` that logs for each RW step its step type (uniform, window,
    slab, and slab row range) and the codeword and canonical-class keys hit in that step; run multi-seed sweeps on the
    benchmark DEMs; compute the repeat, correlation, coverage, and $N_{\rm eff}$ statistics in Python.
  - **Done (2026-11-18, `scratch/slab_study/`: `findings.md`, `REPORT.md`)**: the study option `steplog=FILE` (one line
    per RW step and per codeword recorded in it) and the slab study options `slab_rows`, `slab_bnd`, `slab_var`,
    `slab_every`; 1482 runs on 4 single-round DEMs, 5 deep DEMs ($T = 7$-$13$), and `hyp_3_7_546`.  On a $T = 1$ DEM the
    slabs reach exactly the codewords confined to one of the two detector layers (rows $0..m/2-1$ or $m/2..m-1$): all 36
    codewords of weight 16 of `dgross_288_T1` lie in rows 0..143, so uniform steps and index windows practically never
    find them (1 and 0 of 30 runs) while the boundary slab at $r_0 = 0$ does (`slab_bnd=50`: 3373 steps to weight 16
    with slabs on every other step, 1122 with slabs only, against 9092 and 4761 with the former default 15%; idle
    machine, 8 threads: 0.24 s and 0.036 s against 0.31 s for `0x05`).  Elsewhere the slabs find only the one-layer
    codewords (57% of `shyps_225_T1`, none of the 100 of weight 7 of `mitten_150_T1`, where slabs only end at weight 8),
    repeat them hundreds of times (a slab hit is worth 0.16-0.31 uniform draws, 0 once the layer is exhausted), and
    make the vector `min_hits` rule stop with 41-86% of the codewords; Stage 5 on the uniform incidences stays accurate
    (96-100% of the classes).  No correlation between consecutive steps.  On deep DEMs slabs are slower than windows
    (D4 confirmed). Recommendations: see **A rule for the row slabs** (implemented the same day).
- [ ] **$\mathcal{T}_3$ static CSS benchmark codes ($\{3, 7\}$ / $\{3, 8\}$ hyperbolic surface codes and $(3, 6)$
  triangular-lattice toric codes)**: qubits on edges, weight-3 face checks ($H_Z$), and weight-$q$ vertex checks
  ($H_X$, $q \in \{6, 7, 8\}$) make $\mathcal{T}_3$ non-empty ($|\mathcal{T}_3| = 2n/3$) on the $Z$-logical sector
  (`finH=Hx`, `finG=Hz`, $w_G = 3$; being added to the benchmark suite from `scratch/fix_0.17.2/suite/PROPOSAL.md`, C3,
  where all 35 existing static CSS codes had check weights $w \ge 5$ and $\mathcal{T}_3 = \emptyset$): use them to tune
  Stage 1 (`0x01`, contraction and Stern pair filter), `rw_opt` `2` (`0x02` and `0x03`, $G$-shortening and
  realized-generator filter with $w_G = 3$), and bit `32` (`0x20`, $2 \leftrightarrow 2$ and $1 \to 2$ codeword
  expansion).
- [ ] **Long final benchmark, default optimization, and `BENCHMARK.md` update**: run a long idle-server benchmark after
  all planned changes are in place (the `k = 0` rank-check thread removing the single-threaded pre-search
  `var_k_zero()` delay on large inputs such as `bb_756` and `double_gross` in `3f189b3`, the benchmark-suite additions
  chosen from `scratch/fix_0.17.2/suite/PROPOSAL.md`, and the row-slab study above), use it to jointly optimize the
  defaults (the automatic `rw_opt` dispatch rules D1–D5, the Stage-A budget $\tau_1$, the Stage-B `use_ub` bracket-gap
  threshold, `min_hits`, and the slab step fraction), and only then update the numbers in `benchmark/BENCHMARK.md`
  currently marked "not re-measured" (using the 2026-11-16 run in `scratch/fix_0.17.2/bench_post/REPORT.md` and
  `results.jsonl` as the reference).
- [ ] **For `vecdec` (DEM Matrix Market export and `^` components)**: `vecdec`'s DEM export does not cancel decomposed
  `^` components mod 2, so a logical observable listed in two components of one `error(...)` line appears twice in $L$
  (`examples/surf_d3_L.mmx` and `examples/surf_d5_L.mmx` were cleaned in 0.17.2, and `dist_m4ri` now sums duplicate
  Matrix Market entries mod 2 with a warning, C2-01).
- [x] **For `qec-cert` (ship `libqeccert.so` in the wheel)**: resolved in `qec-cert` P0 (`pyproject.toml` / build
  packaging; `dist_m4ri` also reports missing or unloadable `libqeccert.so` with one clear error or warning since
  0.17.2, PY-14 / PY-C01).
- [x] **For `qec-cert` (`force_dom` default with a certified `wmin > 1` & M1 coarse-floor leak & P0 handoff)**:
  resolved on both sides (2026-11-27):
  - In `qec-cert` P0 (merged to `qec-cert` `main`): `force_dom=1` unconditionally (P0.1), per-level `wmin=1` floors on
    inexact DEM relaxations (M1), F1 Option B early exit in `certify_dem()` when `lb == best_ub` with a verified
    witness even for `wmin > 1` (`status="bounds"`), and `from_dm4ri` / `ub_witness` / `dmax_init` handoff parameters.
  - In `dist_m4ri.py` 0.17.4–0.17.5: passes `search_opts={"force_dom": 1}` when `wmin > 1` (0.17.4), rejects
    conditional coarse DEM relaxation bounds (0.17.4), and passes `dmax_init` + Stage-A `json=1` `from_dm4ri` /
    `ub_witness` handoff with `wmin=w_lo` (0.17.5). Note: `dist_m4ri` currently emits `stop.code == "rw_converged"`
    only in `method=1` (not `method=3`), so `qec_cert`'s `skip_stage1_stern` optimization does not fire on Stage A yet
    (small optional follow-up if needed).
  - [x] **Internal `qec_cert` benchmark re-run (post-P0)** (done 2026-12-01 with `qec_cert` 0.3.0 and `dist_m4ri`
    0.17.5, kept out of the public `BENCHMARK.md`: `scratch/internal_qec_cert/bench_2026-12-01/`, `SUMMARY.md` and
    `REPORT.md`; 934 runs, one at a time, fresh processes, no distance caches): the 35-instance portfolio (45 s, 64
    threads, 3 seeds: `engine="off"` 26/35 in 344 s, `"cert"` 32/35 in 194 s, `"auto"` 32/35 in 199 s; the 20 easy
    instances 0.09 s with `"auto"` against 0.43 s with `"cert"`), the $\tau_1 \times$ `use_ub`-gap grid of `"auto"` on
    14 Stage-B instances at 15 / 45 / 180 s (13/14 at every timeout against 12/14 for `"cert"`; the smallest $\tau_1$
    tested, 1 s, is the best at every timeout; the gap has no measurable effect), and N3 (11 hard instances, 600 s, 128
    threads: `qec_cert` 10–500x faster than the binary alone; new brackets: $d = 16$ for the $T = 1$ double-gross DEM,
    $[17, 21]$ for the `bb_360` circuit, $[22, 23]$ for `2bga_270_38_23`). Follow-ups: the next two items.
- [ ] **`engine="auto"` after the internal benchmark of 2026-12-01** (`qec_cert` 0.3.0, item above):
  - [ ] **Stage-A budget $\tau_1$**: lower the default from $\min(\max(2, T/10), 10)$ s to 1 s
    (`_AUTO_STAGE1_MIN = _AUTO_STAGE1_MAX = 1.0`): on the 13 grid instances that `"auto"` certifies, 37.5 → 27.9 s at
    15 s, 50.0 → 26.0 s at 45 s, and 69.9 → 26.1 s at 180 s (within 1–2 s of `"cert"`), while the inputs that the
    binary certifies within 1 s still finish in Stage A (README, `--help`, and docstrings to update).
  - [ ] **DEM fast path** (more than 25,000 raw error mechanisms: `qec_cert` first): re-tune the threshold, or replace
    it by the two-stage path with $\tau_1 = 1$ s. It wins where the binary is slow (gross SI1000 circuit 5.1 s; the
    binary $[9, 10]$ at 45 s) but loses where the binary certifies in 1–3 s (`mitten_270` hef 6.9 s against 2.9 s,
    `mitten_150` custom 2.2 against 1.0 s, `bb_90` 1.8 against 1.1 s): a sweep of 10k / 25k / 50k / 100k on about 10
    DEMs (20–40 min).
  - [ ] **Stage-B handoff overhead on large symmetric codes**: from the Stage-A floor (`wmin = dmin_A`, `force_dom=1`,
    and the codeword of Stage A), `qec_cert` took 10.2 s on `yarn_mitten_630` and 30.6 s on `yarn_mitten_780` (128
    threads), against 4.0 s and 11.5 s from scratch (no slowdown on `bb_360` and `2bga_292`): find the parameter
    responsible with direct `qec_cert.certify()` calls (e.g., symmetry handling with a floor or with `force_dom=1`).
  - [ ] **Default engine**: `engine="auto"` as the default when `qec_cert` is importable (now `"dist_m4ri"`, the binary
    alone), after the three items above. `"cert"` alone is not a good default: 0.3–0.4 s more per call on easy inputs
    (the import of `qec_cert`), 1–4.5 s on small DEMs (`surf_d5` 4.5 s against 0.12 s), no codeword lists, and
    $d > 64$ left open (`rep_d71_r6`: $[41, 71]$; `"auto"` certifies 71 in 1.7 s).
  - [ ] **Public reference values**: the new brackets above (`qec_cert`: verified witnesses, unconditional lower bounds)
    as external reference values in `benchmark/BENCHMARK.md` (Section 2.6 and the T3 table), once it is decided how
    `qec_cert` results are cited publicly.
- [ ] **For `qec-cert` (findings of the internal benchmark of 2026-12-01, to report)**: `import qec_cert` takes 0.43 s
  (0.18 s on 2026-11-24), as `qec_cert.cache` imports `qec_cert.io`, which imports `scipy.io` (0.23 s); slower than
  0.1.x on some small DEMs (`surf_d5` 4.5 s against 1.5 s, `mitten_270` hef 7.0 s against 4.1 s); `rep_d71_r6`
  ($d = 71$) stops at $[41, 71]$ at every timeout; and the handoff overhead of the item above.
- [ ] **Stage-5 canonicalization latency on inputs with many twin columns** (found with fix A3, 2026-11-24,
  `scratch/fixes_a3a4/A3_REPORT.md` §6 and `a3/verify/VERIFY.md`, check 5; no soundness issue): on
  `bb_72_r3_X_unmerged` ($180 \times 9180$, 6x unmerged twin columns, $|\mathcal{T}_3| = 653{,}688$), an RW step takes
  817 ms with the default `0x11` against 12 ms with `rw_opt=1`, almost all in the `rw_canon_key()` loop of
  `rw_rec_flush()`, which does not poll the stop flags (a run with `timeout=5` stopped after 17.5 s). Causes: the loop
  is unpolled (it also runs after the stop and when the canonical table is full); a CLI `dmax > 0` leaves
  `canon_w = INT_MAX`, so all buffered weights up to 64 are canonicalized before the ones above `min_w` are dropped;
  `canon_t3()` does not merge identical columns. Fix: poll the stop flags in the loop, canonicalize only weights up to
  the current `min_w`, and collapse twin columns in the canonical form.
- [ ] **RW micro-overhead studies on fast static codes (post-0.17.5)**:
  - **(a) Skip `rw_opt=0x01` per-step overhead when $\mathcal{T}_3 = \emptyset$ and `min_hits == 0`:** on static CSS
    codes with $\mathcal{T}_3 = \emptyset$ (`gross`, `double_gross`), `rw_opt=-1` still resolves to `0x01`, so
    `run_rw_steps()` computes the Stage-2a reduced-$L$ syndrome table (`rw_srows()`), flushes per-step candidate
    buffers (`rw_rec_flush()`), and accumulates the FKG score on every step (~5–8% per step vs `rw_opt=0`: `82.2 s` vs
    `76.1 s` on `gross` 3M steps at $p = 1$, `4.36e-5` vs `4.05e-5 s/step`). Study disabling `0x01` when
    $\mathcal{T}_3 = \emptyset$ and `min_hits == 0` (checking whether `rw_pairs_step()` still benefits from `rw_srows`,
    and keeping Stage 5 `0x10` unchanged when `min_hits > 0`).
  - **(b) Batch `rw_steps_completed` and `rw_time_step()` updates at high thread counts ($p = 64..128$):**
    `run_rw_steps()` currently runs `atomic_fetch_add(&ctx->rw_steps_completed, 1)` (`seq_cst`, sharing a 64-byte cache
    line with `rw_steps_started`) and `rw_time_step()` (`clock_gettime`) on every step. On very short steps (20–40 µs
    on `gross` / `double_gross`), 128 threads contend on that cache line; study accumulating completed steps locally
    and flushing per batch or every 1–2 ms (`memory_order_relaxed`, plus cache-line separation), verifying 64–128
    thread scaling, `method=3` coordinator responsiveness, and `timeout` accuracy.

---

## 2. Additional Algorithmic Explorations & Enhancements

- [x] **RW with pairs of non-pivot columns (Lee–Brickell / Stern, $p=2$)** (0.14.4, option `pairs`, on by default;
  `scratch/speedup/RESULTS.md`, experiment (h)): a codeword with exactly two non-pivot columns is the sum of their two
  circuits. With uniform information sets, a given codeword of weight $w$ is found
  $P_2/P_1 = (w-1)(n-r-1)/(2(r-w+2))$ times more often per step ($r = \mathrm{rank}\,H$, all pairs): about 10 for the
  dgross CSS code ($w = 18$), 20–100 for the reduced DEMs.
  - Prototype (numba, `scratch/speedup/p2_proto.py`, `p2_stern.py`): 10–35x more minimum-weight hits per step on
    bb_72, bb_90, and gross; all pairs take about 3x the time of the elimination, and the circuits are sparse, so that
    the buckets of a Stern collision search ($l$ random pivot rows) are very uneven.
  - In C: the non-pivot columns are sorted (radix sort) by a hash of their bits in $l$ random pivot rows, then by
    "zero L syndrome" and by weight. In a bucket, only the pairs whose weights differ by less than the weight limit are
    checked (word-wise popcount with early exit); the pairs of two columns with zero L syndromes (light trivial
    codewords, most columns of a circuit DEM) or with equal L syndromes are skipped (the rows of L reduced with the
    pivot rows, for at most 64 rows of L). The codewords of the pairs are recorded up to the weight of the upper bound
    (plus dW when collecting). Auto: $l = \lceil\log_2(n-r)\rceil$, reduced while a codeword of the weight of the upper
    bound is kept with the probability $\binom{r-l}{w-2}/\binom{r}{w-2} < 0.8$. The information-set estimate
    includes the $P_2$ term, and `debug&1` prints the pairs checked per step and the codewords from pairs and single
    columns.
  - Results (fixed RW steps): the minimum-weight codewords of circuit DEMs are found 7–26x more often per second
    (bb_72 7x, gross 22x, surf_d7 and mitten_150 26x); dgross: weight 18 in 3000 steps on 32 threads (20 without
    pairs; 2% more time per step); bb_360: 24 in 600 steps (26); classical LDPC codes with large distances: c1920H 210
    instead of 320 in 1000 steps (auto $l = 1$). Small codes: 2–5x longer steps (more hits recorded under the codeword
    mutex), but `min_hits` is reached in 2–34x fewer steps, in about the same time or less.
  - Possible follow-ups: thread-local batches of the recorded hits (the codeword mutex limits small codes with many
    threads, also without pairs); a cost model for $l$ (time of the pairs vs the elimination) instead of the fixed
    keep probability 0.8; triples ($p=3$) for small ranks (as in the Stern ISD of `qec_cert`, which has $p \le 3$:
    `ts_enumerate()` in `../qec-cert/src/ub/stern.c`).
  - [x] 0.14.6: a work bound for the auto $l$ (`benchmark/BENCHMARK.md`, Section 8; `scratch/bench_0.14.5/`): $l$ is
    at least the $l$ at which the about $(n-r)^2/2^{l+1}$ pairs of a step are within about the work of its
    elimination, $rn/16$ pairs (or $2^{20}$ pairs for small matrices), and the stop flags and the upper bound are also
    polled within the buckets (every 65536 pairs). Early in a run, while the upper bound is far above the distance,
    the keep probability alone gave $l = 1$ (all pairs in two buckets): 0.14.5 on `bb_756` completed no RW step in
    the first 32 s and did not stop at its timeout, and on `mitten_270` took 0.6 s of RW to the distance instead of
    0.16 s (0.14.3). The bound gives $l \ge 6$ for these DEMs (0.14.6: 0.12 s of RW to the distance of `mitten_270`,
    and `bb_756` stops at its timeout), and no change for codes with $n - r < r$ (`c1920H`).
- [x] **RW thread throttle for huge matrices** (0.14.3; `scratch/speedup/RESULTS.md`, experiments (a) and (e)): above
  15 MB of dense RW memory per thread, at most 32 RW threads, within a quarter of the physical memory (at least 2;
  1.5 GB if the physical memory is not known), instead of about 1.5 GB in total. The memory bus saturates at 32-64 RW
  threads whatever the matrix size.
  - bb_756 (reduced, 0.43 GB per thread): 32 RW threads and 1.49 steps/s by default, against 3 threads and 0.23
    steps/s before (6.5x).
  - bb_360 (49 MB per thread): 32 RW threads as before (45 steps/s).
- [x] **RW windows for big DEMs** (0.14.3; `scratch/speedup/RESULTS.md`, experiments (b), (e), (f)): the hybrid
  windows (every other RW step) have 256 columns for a DEM, 512 for matrices (`win_hyb`).
  - Windows of one and two rounds of columns (round estimate from the DEM) were slower than 512: a window of W
    consecutive DEM columns touches only so many detectors, e.g., one round ($L \approx 10D$ columns) about $2D$, so
    that most of its columns cannot be pivots.
  - A scan of single window sizes on six reduced DEMs (gross, dgross, bb_360, three mitten circuits): the best size
    is 192-256 columns for all of them (1.3-3.6 D), 2-10x better than 512; on dgross, about 10 distinct weight-18
    codewords per $2 \cdot 10^4$ steps with 256 columns, 0-2 with 512 or with one round. Cycling several sizes is
    worse than the best single size (the optimum is sharp). Matrices of codes gain nothing from 256.
  - The round estimate (D detectors and L columns per round) is printed with `debug&1`; since 2026-11-18 it also
    decides the automatic row slabs of `rw_opt` 4 (a DEM without round structure and with $m \le 640$ gets them, see
    **A rule for the row slabs**), and it is then also computed without `debug&1`.
  - Next:
    - the window size for much larger codes (bb_756: not measured; the optimum did not grow with D from 60 to 180);
    - an adaptive window size (e.g., from the light codewords found by each size), or a model of the optimum from
      the span of the minimum-weight codewords in the column order;
    - fewer uniform steps for big DEMs (keeping some for the statistics and for codewords which are not local);
    - window-restricted elimination (section 4).
- [x] **Upper bounds from code logicals**: in a memory circuit, a minimum-weight logical of the code applied as
  single-qubit data errors at one time step flips no detector, so it is a DEM codeword of weight $d_{\rm code}$ (with
  si1000-type noise these errors are error mechanisms).
  - Python could map the data errors to DEM columns by their detector signatures and pass the codeword as `finC`.
  - This gives at once dgross $\le 18$, bb_360 $\le 24$, bb_756 $\le 34$ (RW: 18, 23, 58).
  - **Done differently in `qec_cert`** (used by `dist_m4ri.py` with `engine="cert"`, and with `engine="auto"` for the
    open Stage-A brackets and raw DEMs above 25,000 mechanisms): its first Stern ISD stage runs on time slabs of 1–3
    rounds, including the two
    boundary slabs (`build_time_slab_column_windows()` in `../qec-cert/qec_cert/circuits/sandwich.py`, with the rounds
    of the coordinate-free detector chains of `chains.py`). A slab is a window sub-DEM, whose codewords are DEM
    codewords (`../qec-cert/doc/soundness_circuits.md`, Sec. 4.2), and a one-round slab contains the code logicals
    applied at one time step. Every witness is lifted to the raw DEM, verified, and replayed in Stim (`replay.py`).
    Verified upper bounds (`../qec-cert/doc/benchmarks.md`, Track B): double gross 16, bb_360 23 (bounds $[13, 16]$
    and $[16, 23]$ in 300 s); the bb_756 circuit was not run.
  - [ ] Optional, for the native runs (codeword lists, `method=1`): the `finC` seed above in `dist_m4ri.py`.
  - [x] **Code distance of a circuit as a fast upper bound** (for DEMs and Stim circuits, especially large ones):
    extract the code from the circuit with the functions of `tmp/distance.py` (`extract_matrices_and_hooks()`: `Hx`,
    `Hz`, `Lx`, `Lz` from the ancilla interactions and the observables; `compute_css_distance()` for the code), and
    compute the distance of the sector of the memory basis (Z-type logicals for an X-basis memory: `H = Hx`,
    `L = Lx`). It is code-sized (seconds where the DEM takes hours) and an upper bound on the circuit distance whenever
    the logical can be applied by single faults (data errors, or flips of the final data measurements, as with the
    uniform noise).
    - Certify it: lift the logical to a DEM codeword (the error mechanisms of the flips of the final data measurements
      on its support, found by their detector signatures), check $Hx = 0$, $Lx \ne 0$, and pass it to the DEM run as
      `finC` (an upper bound `dmax` for CC and RW); report a note if no lift exists.
    - A DEM-only variant without the qubit classification of `distance.py` (which fails, e.g., for the hef circuits,
      with no X-check ancillas found, and for routing circuits): the error mechanisms which touch only the final
      detectors (the flips of the final data measurements) form a sub-DEM which is the code itself (rows: the checks
      of the measured basis, as in the code-sized model); its distance is an upper bound, and its codewords are DEM
      codewords.
    - Python: a function (e.g., `compute_code_upper_bound(circuit)`) and a CLI option, the bound stored as `dmax` in
      the cache record of the DEM (with its codewords); together with `compute_model_lower_bound()`, the bracket
      $[d_{\rm model}, d_{\rm code}]$ for the circuit without CC or RW on the DEM.
    - **Done differently in `qec_cert`** (see above), from the DEM alone: one `certify_circuit()` / `certify_dem()`
      call gives the bracket, with the lower bound from the $\mathcal{P}_1$ time collapse (the sums of the detector
      chains, i.e., the code-sized model; `p1_projection_lb`), the verified upper bound from the time-slab Stern ISD,
      and $d = d(\mathcal{P}_1)$ when a single-round window sub-DEM equals $\mathcal{P}_1$ (the sandwich test,
      Theorem 3.2 of `../qec-cert/doc/soundness_circuits.md`); with `engine="cert"` or `"auto"`, `dist_m4ri.py` stores
      the unconditional bounds in its cache. There is no `compute_code_upper_bound()` in `dist_m4ri.py`.
- [x] **Incremental information sets (Canteaut–Chabaud)**, for huge DEMs: swap one column in or out of the
  information set per step (a single pivot change, about $r n/64$ word operations) instead of a full elimination.
  - This gives many more information sets per second (bb_756: 12–50 s per full elimination).
  - Consecutive sets are correlated: a separate upper-bound mode without `min_hits` and the miss estimate.
  - **Done in `qec_cert`** (its upper-bound stage): `ts_swap()` in `../qec-cert/src/ub/stern.c` (Proposition
    `prop:ub-swap` of `../qec-cert/doc/algorithms-ub.tex`), 32 single-pivot swaps after each fresh elimination of a
    window of at least 512 columns, adaptive trial escalation, and no hit statistics (`mode="ub"`, i.e.,
    `engine="cert"` with `method=1`). Not in the RW of `dist_m4ri`, whose `min_hits` statistics assume independent
    information sets.
- [ ] **Trivial Codeword Statistics**:
  - Maintain counters of trivial codewords (stabilizers in quantum codes) of weights below $w_{\max}$ to monitor code
    degeneracy profile and ISD efficiency.
  - [x] Study (Nov 2026, `doc/rw_triplet_degeneracies.tex`): $|\mathcal{T}_3|$, its rank, and the gap to
    $\dim(\ker H \cap \ker L)$ for 14 circuit DEMs (Sec. 3.3: no gap on 12 of them), and for extended matrices,
    models, static codes, and $T = 1$ DEMs (Sec. 8); for static codes, the weight of the lightest trivial codewords
    (exact up to weight 6) and the trivial fundamental circuits per RW step that are rows of $G$ ("realized
    generators", Sec. 8.3).
  - [x] In the binary: report $|\mathcal{T}_3|$ (Stage 1 of Task 7; since 0.17.0 with `debug&1`,
    `# RW triplets: T3=...`).
  - [ ] In the binary: report the realized triplets or generators per RW step (Stage 2).
- [x] **Sorting Optimization**:
  - The codeword supports `ee` are sorted with the type-specific `rci_quick_sort` from `sort.h` (bitonic sort for up
    to 16 elements) instead of the generic `qsort`; with `ksub > 0`, the supports are extracted already sorted.
- [x] **Sparse Gaussian Elimination**:
  - Evaluate whether sparse elimination (e.g. CSR row combining) can outperform dense bit-matrices for very large,
    highly sparse DEMs where $k_{\text{sub}}$ is small.
  - Evaluated (Nov 2026, `doc/rw_triplet_degeneracies.tex`): the sparse-dual $m \times m$ inverse RREF with lazy
    $O(|h_c|)$ reduced columns gives the same pivots, circuits, and signatures as the dense elimination (Proposition 3,
    Sec. 4.4); RW steps per second $0.83\times$–$2.66\times$ those of the dense elimination for $m \ge 420$ (Sec. 5),
    a gain only for wide DEMs whose dense matrix spills L2. Implementation: Stage 4 of Task 7.
- [x] **Faster Logical Check**:
  - `sparse_syndrome_non_zero(L, ...)` cost $O(\mathrm{nnz}(L))$ per candidate, and it was the largest part of a RW
    step for DEMs, where most candidates below the weight limit are trivial (e.g., 248 candidates per step for
    `bb72_si1000_X.dem`, 1.5 ms of a 1.9 ms step), and also of CC rounds on DEMs (trivial zero-syndrome clusters).
  - Now the column bit masks of $L$ (`colmask_t`, `p->maskL`, $\lceil k/64\rceil$ words per column) give the check
    in $O(w)$ operations, for RW (also before sorting the support), `ksub` RW, and CC. Same results, one thread, the
    same RW steps (times include reading the input): `bb72_si1000_X.dem` RW 3.6 s $\to$ 0.63 s, CC (`wmax=6`)
    2.4 s $\to$ 1.1 s, `method=3` 3.2 s $\to$ 1.2 s; `gross_uniform_X.dem` 3.3 s $\to$ 1.5 s; `QX900` 0.68 s $\to$
    0.23 s; `surf_d5` 0.77 s $\to$ 0.51 s.
- [x] **CC row order** (`sort_rows`, 0.14.1): CC extends a cluster by the columns of the first unsatisfied row (in
  row order), so the binary sorts the rows of $H$ by increasing weight (stable) for matrices (`sort_rows=1`, the
  default; `sort_rows=0` for a DEM, whose detectors are in time order). Since 0.15.0, this is the walk of
  `cc_prune=0`; with `cc_prune=1` (the default) or 2, CC branches on the unsatisfied row with the fewest available
  columns, so that the row order only breaks ties. The numbers below are for the walk.
  - Extended CSS matrices with hook columns (`tmp/distance.py`; rows of weight 5–103): 1.2–2.3x to certify the
    distance, 1.7–4.2x to enumerate all codewords of a weight.
  - DEMs, and matrices exported from DEMs: 1.3–4x slower when sorted, since the first detector in time order has most
    of its columns before the start column of the cluster.
  - RW is unchanged (the same codewords with the same seed).
  - Choosing the row with the fewest admissible columns dynamically gave 2–23% fewer CC loop iterations on DEMs in a
    model, about as much as its per-node cost (`scratch/rowsort/`). Done in 0.15.0 as part of the branch and bound
    (`cc_prune=1`, see **Branch-and-bound CC** below).
- [x] **RW Step Profile** (Oct 2026, one thread, after the faster logical check): the Gaussian elimination takes
  70–95% of a RW step for DEMs (`bb72_si1000_X.dem`: 215 of $\sim 310$ µs; `gross_uniform_X.dem`: 6.8 of 7.8 ms), the
  transposition 7–15%, the extraction of the candidates the rest. Faster elimination (Task 5, or M4RI on a
  column-permuted copy, which needs thread-safe allocations) is the next step. Done: the blocked elimination
  `rw_eliminate()` for at least 128 rows (the Method of the Four Russians on the scattered columns of the permutation,
  with tables allocated once per thread): 1.4–2.3x for 378 to 2736 rows (README Section 1); Task 5 is still open.
  - The weight of each candidate is now counted first (word-wise popcount, ending at the weight limit), and only the
    candidates below the limit are formed: `surf_d5` $-11\%$, `c1920H.mmx` $-9\%$ of the RW time.
  - With redundant rows of $H$, the RW matrices keep only the $\mathrm{rank}\,H$ non-zero rows after the first step,
    so that the transposition skips the zero rows.
  - Contention on `cw_mutex` is negligible: only the candidates below the weight limit and with $Lc \neq 0$ are
    recorded, and with `min_hits` about `min_hits` $\times$ `cov_cws` hits are recorded until convergence (e.g., 1.4 µs
    of lock wait per step of $\sim 260$ µs for `surf_d5` with 32 threads); it only shows in runs of a few
    milliseconds. With the RW pairs (0.14.4), many more hits are recorded per step (small codes: 2–5x longer steps,
    see the pairs item above).
- [x] **Distance Benchmark Update**: the overnight run of 0.14.0 (Oct 2026, `benchmark/BENCHMARK.md`) certified the
  distances of all its circuits up to gross (Section 5.1). Still open: double gross, bb_360, and bb_756; see **Bounds
  for the largest circuits** in section 4. Also open (Section 2.6): the uniform-noise double gross, the $Z$ basis of
  most BB and torus circuits, and the circuits added later: the other `yarn_mitten_*` and `yarn_smitten_*` circuits,
  `shyps_961`, and the 2BGA circuits (RW upper bounds only).
- [ ] **2BGA codes and circuits in the benchmark** (Oct 2026): add a few abelian and non-abelian two-block
  group-algebra codes up to distance 20, with the circuits constructed for them, to `benchmark/BENCHMARK.md`, and
  verify that the default parameters work well for the code distances, the circuit distances of the T = 1 circuits
  (folded, so the same as for any T; simplified and full DEMs), and the extended CSS distances with hook errors
  (`compute_extended_css_distance()`).  Sources: `~/text/hr-2bga/hr2bga_search` (code tables `tab*/`, `tna*/`,
  `codes3_*.txt`; `circuit_2bga.py build` for sequential and concurrent schemes, `campaign_2bga.py circuits` for the
  best circuits of a tuple (n, k, g6, d)), e.g., [[126,20,9]] and [[126,18,11]] over C63 and [[162,22,9]] over
  SmallGroup(81,13) of `../scratch/circ_stats/` there (`use_cases.md`), then larger ones up to d = 20.
  - [x] 2026-11-05: seven 2BGA codes of the Bicycle Race database (G. Lee, arXiv:2610.13880; three over abelian and
    four over non-abelian groups, $d = 10$–23) in Section 1 of `benchmark/BENCHMARK.md`, and the circuits of the paper
    for two of them (10 rounds, $X$ and $Z$ basis) in Sections 2.5–2.6; only checked with short RW runs of 0.15.2
    (the upper bounds equal the distances of the database, and 8 for the circuits, as in their headers). Still open:
    CC certificates with the default parameters, the T = 1 circuits, and the extended CSS distances
    (`compute_extended_css_distance()` is in `tmp/distance.py`, not in `dist_m4ri.py`).
  - The 50-instance benchmark of `qec_cert` (`../qec-cert/doc/benchmarks.md`, `doc/benchmarks_3way.md`) has runs of
    dist-m4ri 0.16.1 on three of these codes (A05–A07: `2bga_288_8` certified in 7.96 s, `2bga_292` and `2bga_294` not
    within 60 s) and on HR-2BGA codes and circuits with check weights 11–12 from `hr2bga_search` (A08–A09, B11–B12).
- [ ] **References for the acceleration techniques** (search online): find the prior work and the right citations for
  each technique used by `dist_m4ri` (for the README, `introduction.md`, and a paper), and whether better variants
  exist. Starting points to verify:
  - RW and information sets: Prange (1962); Lee–Brickell (1988) and Stern (1989) for the pairs ($p = 2$) and the
    collision buckets; Canteaut–Chabaud (incremental information sets); later information-set decoding (Dumer;
    May–Meurer–Thomae; Becker–Joux–May–Meurer) for further gains; QDistRnd (random information sets for quantum
    codes, the hit-count convergence criterion); prior use of localized windows or time slabs for circuit-level
    distances.
  - Elimination: the Method of the Four Russians (Arlazarov, Dinic, Kronrod, Faradzev) and M4RI (Albrecht, Bard;
    Gray-code tables), for the scattered column orders of RW.
  - CC: connected-cluster enumeration (Dumer, Kovalev, Pryadko 2017), the meet-in-the-middle hash for the last two
    levels, work units and thread scheduling; the branch-and-bound pruning (forbidden set, fewest-available row,
    packing bound) of J. Y. Lee, Okada, Maskara, Kasai, Zhou, arXiv:2609.30069, App. B, used by G. Lee,
    arXiv:2610.13880, App. C.4 (see **Branch-and-bound CC** below).
    - [x] The branch-and-bound papers are cited as [LOMKZ26] and [Lee26] in `introduction.md` (text and references),
      and in the CC section and the references of the README.
  - Statistics: index-of-dispersion tests and zero-truncated Poisson fits of the hit counts.
  - Circuit-level distance: stim's search for undetectable logical errors, SAT/MaxSAT and ILP approaches (e.g., for
    the BB codes), spacetime codes (Delfosse, Paetznick), hook errors and distance-preserving schedules, extended CSS
    distances with hooks, exact reductions of DEMs (dropped detectors), and code-sized or folded models as certified
    lower bounds.
  - Memory-bandwidth-aware thread throttling for dense GF(2) linear algebra.
  - [x] Collected and verified (Nov 2026) for the notes on weight-3 degeneracies: `doc/rw_triplet_degeneracies.bib`
    (71 entries, checked against the DOI and arXiv records) has Prange, Lee–Brickell, Leon, Stern, Canteaut–Chabaud,
    Bernstein–Lange–Peters, QDistRnd, the Four Russians (Arlazarov et al.), M4RI (Bard; Albrecht–Bard–Hart), CC
    (Dumer–Kovalev–Pryadko 2017), Good–Turing and Chao1/Chao2, stim, spacetime codes (Delfosse–Paetznick), hook
    errors and extended CSS distances (Manes–Claes; Bravyi et al.), the survey of distance-finding algorithms of
    Webster, Jacob, Higgott, and tropidist; see also `../qec-cert/doc/qec-cert.bib`. Still missing: Dumer,
    May–Meurer–Thomae, Becker–Joux–May–Meurer; index-of-dispersion and zero-truncated Poisson tests; SAT/MaxSAT/ILP
    papers on circuit distances; prior uses of time-slab windows; bandwidth-aware throttling; arXiv:2609.30069
    [LOMKZ26] in a .bib file. The references of the README and `introduction.md` are not updated yet.

---

## 3. Operational Modes Reference

### Mode: Distance Verification
- Given a suspected distance $d$ (e.g., $d = 10$), run `method=1 dmax=10 wmin=9 min_hits=0`.
- RW ignores codewords of weight $\ge 10$ and ends as soon as it finds a non-trivial codeword of weight $w \le 9$
  (output `1 w S`; with `debug&1`, the stop line `found a codeword of weight w <= wmin=9`).
- If no lighter codeword is found in the `steps` RW steps, the output is `1 10 S` (the supplied upper bound).
  (The legacy `dist_m4ri_old method=1 wmax=10 wmin=9` outputs `-w` or `0`.)

### Mode: Upper Bound Search with Hit-Count Saturation
- Run RW with `method=1 steps=N min_hits=M cov_cws=K`.
- Collects the lowest-weight codewords into the hash table, terminating when the average number of hits per codeword
  reaches $M$, both for the minimum-weight codewords and for the representative set of $K$ lowest-weight codewords
  (for quantum codes, the canonical classes of `rw_opt` 16 decide instead: see the `min_hits` help).

### More debug bits
- [x] Debug bits reorganized by usability (see README "Debug Output" and `--morehelp`): 1 summary (input summary,
  stop reason), 2 progress (run plan with the seed), 4 periodic status (1, 2, 4, ... s, then every 60 s), 8 thread
  allocation and timing, 16 code parameters, 32 codeword supports, 64 arguments, 128 matrices, 256 codeword dump,
  2048 no size cutoff, 4096 legacy traces; bits from 65536 for the Python wrapper (command lines, cache, circuits,
  keep temporary files). Repeated `debug=` arguments are OR-combined (hexadecimal values accepted).
- [x] Detailed timing information (measured / predicted values, reasons for termination): debug bits 8 and 1.
- [x] ranks of the matrices and their sizes and code dimensions (to avoid doing rank in python)
  - [x] After RW, with `debug&1`, the binary prints `# RW information sets: n=..., rank(H)=...,
    steps=... (uniform permutations: ...), ksub=..., pairs=..., ... s/step per thread, ... RW threads` (parsed by
    Python).
  - [x] With `debug&16`, the binary prints rank(H), rank(L) or rank(G), and k (dense elimination at startup); sizes,
    numbers of nonzeros, and maximum row and column weights are in the input summary (`debug&1`).
  - [ ] Python could parse the `# code parameters:` line instead of computing ranks itself. Needed for
    `tmp/distance.py`, e.g., an option of the binary to report the ranks, $k$, and other parameters to Python.
- [x] in addition, print estimated prob to find (miss) a single codeword of given
  weight based on the number of information sets and the n and distance found with RW.
  - Done: Python `--verbose`, and the binary with the hit uniformity warning (Task 4); a proper estimate for DEMs
    was studied in Nov 2026 (Task 6) and implemented as Stage 5 of Task 7 (0.17.0).
- [ ] The periodic status shows that in `method=3` a CC round can wait for a whole RW batch before any CC thread
  starts (e.g., `c1920H.mmx`: 100 RW steps of 6.6 ms per batch, i.e., 0.66 s): smaller RW batches while CC rounds
  are short, or an RW batch interruption when a CC round starts.
  - The batch size is set in steps (25–50 for $n \ge 5000$), not in time. At 0.7 s per step (bb_360) a batch takes
    20–35 s, and at 12–50 s per step (bb_756) several minutes.
  - Threads which cannot run RW (beyond the RW throttle) join a CC round at once, so the wait matters mainly when
    all threads run RW.
  - Proposal: batches of at most about 0.25 s by the measured step time, or leave the batch when a CC round needs the
    thread.

### More improvements
- [x] try verifying (using cluster decomposition from vecdec (?)) if the
      constructed / imported non-trivial CW can be decomposed into disconnected
      components.  Keep only non-trivial part (does it ever happen? how
      expensive is this?)
  - Answer (Oct 2026): it never happens for RW. A RW candidate is the fundamental circuit of a non-pivot column (the
    unique kernel vector on the pivots plus that column), i.e., a minimal codeword, and a disconnected codeword is never
    minimal (each component is itself in $\ker H$). Instrumented test: 0 disconnected among $\sim 7\cdot 10^6$ kernel
    vectors (surf_d5, bb72 and dgross DEMs, mitten_90 and mitten_270 full DEMs, dgross CSS, c1920, a random LDPC code).
    Only the experimental `ksub` rows are not circuits; CC clusters are connected by construction. Since 0.14.4, the
    RW pairs give sums of two circuits, which are reducible (and possibly disconnected) iff the two circuits are
    disjoint; since 0.14.8 (`irred=1`), such sums and the reducible `ksub` rows are not recorded (see **Irreducible
    codewords only** below).
- [ ] See that matrices constructed when generating L from H (e.g.) are reused when codeword searching.
- [x] For a very large circuit, when RW is very slow, should we try constructing
      codewords from the underlying code (can this even be done from a DEM —
      or should it be done in python?)
  - See **Full DEM from the simplified DEM** below (done by hand for mitten_270 in Oct 2026).
  - Answered by `qec_cert` (Python orchestration of C kernels; with `engine="cert"`, or `"auto"` for the open Stage-A
    brackets and raw DEMs above 25,000 mechanisms): from the DEM alone, it finds detector chains (coordinates, DEM
    structure, or measurement records), searches the code-sized $\mathcal{P}_1$ projection and time slabs, and lifts
    and verifies the witnesses
    (`../qec-cert/qec_cert/circuits/`: `chains.py`, `sandwich.py`, `fold.py` with an exact MILP fiber lift,
    `replay.py`; proofs in `../qec-cert/doc/soundness_circuits.md`, Secs. 3–5 and 7); see **Upper bounds from code
    logicals** in section 2.

---

## 4. Large DEMs, Simplified DEMs, and Symmetry (discussion, Oct 2026)

- [x] **No equal columns in DEMs**: stim's DEM of a circuit with a REPEAT block has duplicate error mechanisms even
  after flattening the DEM (loop folding), e.g., mitten_90 custom: 23394 errors, 22170 distinct (the DEM of the
  flattened circuit has none); about 16% of the columns of the BB DEMs. CC treats each duplicate separately: merging
  them gave 1.6–1.7x for CC (dem150 and dgross DEMs, `wmax=6`, 128 threads), and RW eliminates fewer columns.
  - Python: merge equal columns (XOR-reduced detector and observable sets, combined probability $p_1 + p_2 - 2p_1p_2$)
    when writing the DEM (or flatten the circuit before generating the DEM; this loses stim's loop folding for very
    long circuits). Not needed now that the binary merges (and it would change the DEM cache keys).
  - C: done, the binary merges the equal columns on reading a DEM (`merge=1`, the default), with a map back to the
    original columns (`outC`, `finC`, `start`, `cbeg`, `cend`); bb72 DEM: 2664 -> 2232 columns, CC `wmax=6` in 0.06 s
    instead of 0.21 s.
- [x] **Full DEM from the simplified DEM** (the former `--full` mode): the simplified DEM is the full DEM with the
  minority-basis detector rows deleted (equal columns merged, empty columns dropped; they never flip an observable), so
  $d_{\rm simp} \le d_{\rm full}$, and $d_{\rm full} = d_{\rm simp}$ iff some minimum-weight simplified codeword lifts
  (one full error per column, with the deleted detectors cancelling too). Sufficient and checked column by column:
  every simplified error has a "clean" preimage (no deleted detector), which holds for CSS circuits with depolarizing
  noise. Checked for mitten_90 and mitten_270 (custom, hef): all simplified errors have clean preimages (6.4–6.7
  preimages each); RW on the simplified DEMs found weight-7 (hef) and weight-9 (custom) codewords in about 2 s, which
  lift to the full DEMs, so mitten_270 full: hef $d = 7$, custom $d = 9$ (RW on the full DEMs had not found them in
  2.8 h: the per-step probability scales like $(\mathrm{rank}/n)^{w-1}$).
  - Python: build both DEMs with a detector map (`strip_minority_detectors(..., mask_out)`: True if stripped),
    check the clean preimages, run (or take from the cache) the simplified result, lift its codewords to the full DEM
    (`finC`, upper bound), and use $d_{\rm simp}$ as `dmin` for the full run; run the full binary only if a gap remains.
  - Default on for `--full`, but only for circuits verified as CSS: the circuit classification, plus the DEM-level
    checks (no full error projects to an observable-only column; every simplified error used has a clean preimage),
    and every lifted codeword re-verified in the full DEM (`finC` validation). The lower bound
    $d_{\rm simp} \le d_{\rm full}$ alone holds for any set of deleted detectors. An option disables it (for tests).
  - Done differently (exact reduction in the binary, `drop=FILE`): every full column touching a deleted detector needs
    a twin (same kept detectors, no deleted one, observables $L + A H$, $A$ by elimination); then the binary runs on
    the kept detectors and the columns touching no deleted detector, and its codewords are full codewords (no lifting).
    Python passed the minority-basis detectors with `--full` (`drop=1`, the default; since 0.14.0, `drop=1` means
    `drop=auto`, and they are passed with `drop=css`). mitten_270 full: 70254 -> 8910 columns, RW finds weight 9
    (custom) and 7 (hef) in 3.5 s; mitten_90 full: exact $d = 5, 4$ by CC in 0.1 s.
  - Since 0.13.0, the Python options `--simple` and `--full` (`simple=`, `full=`) are disabled (ignored with a
    warning): the DEM of a Stim circuit always has all detectors.
  - Done in 0.14.0: `drop=auto` in the binary (the default, also `drop=1`; `drop=0` keeps all detectors) finds the
    largest set of detectors which can be dropped with $A = 0$ from the DEM alone (sub-columns with the same
    observables, groups of the O-minimal columns, seeds with propagation, see the README), and verifies it as for
    `drop=FILE`; it finds exactly the minority-basis detectors for all CSS circuits tested (bb_756: 12474 of 25704
    detectors in 1.3 s). `outD=FILE` writes the detectors dropped; Python: `drop=css` (the classification of the
    circuit; for a DEM, `drop=auto` with a warning) and `--out-reduced [PREFIX]` (the reduced DEM `PREFIX_red.dem` and
    its maps `PREFIX_red.json`).
  - Open: a second pass allowing $A \neq 0$ (observables which include detectors of the dropped set). Done in
    `qec_cert`: `find_clean_twin_partition()` finds the dropped set with a GF(2) frame map ($L + F_M H_{M_D}$,
    `_solve_gf2_frame_map()`), plus pivot-twin retraction with a frame correction
    (`../qec-cert/qec_cert/circuits/twin.py`; Proposition 2.1 and Theorem 2.2 of
    `../qec-cert/doc/soundness_circuits.md`); still $A = 0$ in `drop=auto` of the binary.
- [x] **Uniform noise model** (0.14.0): `add_noise()` classifies the gates with `stim.gate_data()` (all one- and
  two-qubit gates get depolarizing noise, a classically controlled gate `DEPOLARIZE1(p/10)` on its qubit; no noise for
  `MPP`, `MXX`, `MYY`, `MZZ`, `SPP`); `strip_noise()` (stim's `without_noise()`); `has_noise()` also detects noisy
  measurements such as `M(0.001)`; CLI `--p-noise P` (as in `tmp/distance.py`; 0: none added) and `--force-noise`
  (replace the noise of a circuit, e.g., to compare circuits with the same noise model; with `--p-noise 0`, remove it).
- [x] **Extended CSS distance as a seed** (`tmp/distance.py`, code-capacity matrices with one column per hook error):
  not guaranteed to relate to the DEM distances for every CSS circuit. Its lower-bound direction
  ($d_{\rm ext} \le d_{\rm simp}$, via the telescoping sum of the detectors of each check) needs every single fault's
  net data effect to be a data qubit, an included hook, or nothing, and its codewords lift only if the hook errors fit
  the timing of the other checks. Observed: custom $d_{\rm ext} = 4, 8 < d = 5, 9$ (mitten_90, mitten_270; the
  extended codewords cannot lift); hef $d_{\rm ext} = 6, 10 > d = 4, 7$ (the hook extraction finds no X-check
  ancillas in the hef circuits, `Hx` with 0 rows, so no hooks are added). A rigorous variant: build the model from
  the DEM itself (net data effect of each fault, e.g., with one extra observable per final data measurement), and
  check rank($[H_K; H_z N]$) = rank($H_K$) and $L = L_z N$; its distance is then a certified lower bound on
  $d_{\rm simp}$, and it is code-sized (and keeps the symmetry of a symmetric schedule).
  - Done: the rigorous variant is `compute_model_lower_bound()` (0.14.5, below), and `qec_cert` computes the same
    projection from the DEM alone ($\mathcal{P}_1$, `p1_projection_lb`). Relation to the extended matrix (Nov 2026,
    `doc/rw_triplet_degeneracies.tex`, Sec. 8.2, after Proposition 5): when every check keeps its CNOT order in every
    cycle and the noise has the post-CNOT ancilla faults (si1000, uniform, idle-free), the measured-basis model is the
    extended matrix of the other sector up to column order ($m \times 5m$ for the BB circuits); the hef mismatch above
    is an extraction failure of `tmp/distance.py`, not of the model.
  - Prototype of the rigorous variant (Oct 2026, `scratch/speedup/model_lb.py`).
    - Single data measurements are not deterministic, so the circuit gets one deterministic observable $O_h$ per
      check $h$ of the measured basis: the parity of the final data measurements on its support, read from the
      detectors after the final measurement.
    - Verify rank($[H; O]$) = rank($H$), i.e., the rows $O$ lie in the row space of $H$.
    - The model is $(O, L)$ with equal columns merged: a row reduction with $L$ unchanged, so its distance is a
      certified lower bound on the circuit distance.
    - Model sizes and distances (the verification held for all of them):
      - bb_72: 36 x 180, distance 5 ($d = 6$);
      - bb_90: 45 x 225, 7 ($d = 8$);
      - bb_108: 54 x 270, 6 ($d = 8$);
      - gross: 72 x 360, 8 ($d = 10$);
      - dgross: 144 x 720, distance 12 (no model codeword of weight $\le 11$, 550 s on 32 threads; one of weight 12
        found in 467 s on 96 threads), so $d \ge 12$ (the circuit DEM took 2.8 h on 128 threads to certify 11);
      - bb_360: 180 x 900, $\ge 12$ (no model codeword of weight $\le 11$, 966 s on 32 threads).
    - Not tight for these schedules (1–2 below $d$), but code-sized; the lifting and refinement below could close the
      gap.
  - [x] Implemented as `compute_model_lower_bound()` (0.14.5; CLI `--model-lb`, `--out-model PREFIX`): the rows
    are the sums of the chains of detectors linked by a shared measurement record other than a final data
    measurement, found from the circuit (one chain per check of a memory circuit), so that the rows lie in the row
    space of $H$ by construction (no rank check); the chains of the minority-basis checks are extra rows
    (`minority=True`). The binary runs on the measured-basis rows first, then RW and, if needed, CC on all rows from
    that bound; the bound is stored as `dmin` (and `"dmin_model"`) in the cache record of the DEM. Since 0.16.1, the
    chains also come from the DEM alone (`_dem_detector_groups()`: detector coordinates, or the weight-2
    observable-free measurement-error columns), for DEM inputs and when the circuit gives no chains.
    - Results (16 threads, 120 s per run): tight for the stim surface-code circuits ($d = 3, 5$, X and Z), mitten_90
      hef (4), mitten_270 hef (7), and the torus n120 circuit (6); below $d$ for mitten_90 custom 4 ($d = 5$) and
      mitten_270 custom 8 ($d = 9$; the same as $d_{\rm ext}$), mitten_150 custom 6 ($d = 7$), the torus n60
      circuit 4 ($d = 6$), and bb_72 5 (X and Z), bb_90 7, bb_108 6, gross 8, as in the prototype. In the torus circuits
      all qubits are measured in each round (the final data measurements are then all those of the final block).
    - The minority-basis rows raised none of these bounds within the time. CC on the model with all rows alone is
      much slower (bb_90: 53 s instead of 0.1 s; gross: only 7 certified in 75 s), which the RW stage avoids (gross:
      1.8 s in total). For mitten_270 custom, RW on all rows found no codeword of weight 8 (lightest 9, the circuit
      distance) and CC did not finish $w = 8$ in 120 s: a longer run may show whether the minority rows raise the
      bound to 9 there.
    - [x] 0.14.7: the minority-basis rows are off by default (`minority=True`, CLI `--model-minority`, to use them).
      They raised none of the bounds of the 16 circuits of `benchmark/BENCHMARK.md` Section 8.5 (`mitten_270` custom
      stays 8, with CC on all rows in 7.8 s) and of the stim surface codes ($d = 5, 7$), and cost up to 9 s: with
      depolarizing-type noise, every net data error which flips the observable of the measured basis also occurs
      without a component of the other basis, so that a lightest model codeword has a version which these rows do not
      detect. They may raise the bound for other noise models (e.g., biased noise).
- [x] **Row reductions of a DEM, with lifting and verification in C** (generalizes the two items above): replacing $H$
  by $RH$ with rows in the row space of $H$ (deleting or summing detector rows), with the observables $L$ unchanged,
  can only lower the distance, $d_R \le d_{\rm full}$; deleting or merging observables could raise it. Columns equal
  on $(RH, L)$ merge into classes, and $d_R = d_{\rm full}$ iff some minimum-weight reduced codeword lifts (one full
  column per class, with $Hx = 0$).
  - **Partly done:** the exact reductions in the binary, i.e., the first step of the order below (equal columns
    merged, `merge=1`, 0.12.4; a given detector set dropped if each column touching it has a twin, `drop=FILE`, and
    the largest set with $A = 0$ found from the DEM alone, `drop=auto`, 0.14.0; see the items above), and the
    code-sized model as a lower bound in Python (`compute_model_lower_bound()`, 0.14.5), not in C. Still open: the
    lossy reductions in C, with lifting, verification, and refinement.
  - **Done in `qec_cert`** (Python orchestration of its C kernels; used with `engine="cert"`, or `"auto"` for the open
    Stage-A brackets and raw DEMs above 25,000 mechanisms; `../qec-cert/qec_cert/circuits/`, proofs in
    `../qec-cert/doc/soundness_circuits.md`): exact reductions (parallel merge, clean and pivot twins with frame
    maps), the $\mathcal{P}_1$ time collapse = the code-sized model (`sandwich.project_p1`), capped and uncapped mod-$p$
    folds (`fold.py`, see **Folded models** below), witness lifting with verification and Stim replay (`replay.py`,
    an exact MILP fiber lift for folds), the sandwich test ($d = d(\mathcal{P}_1)$ when a single-round window sub-DEM
    equals $\mathcal{P}_1$, Theorem 3.2), and the zero-slack fiber lift `R4` (Lemma 4.1: if no weight-$d_1$ codeword
    of $\mathcal{P}_1$, closed under its verified automorphisms, lifts without slack, then $d \ge d_1 + 1$; double
    gross: 12 to 13 in 8–10 s).
  - [ ] Still open (research): adaptive refinement (row generation, see the lossy reductions below) and fiber lifts
    with positive slack (also open in `qec_cert`, `../qec-cert/doc/algorithms-limitations.tex`).
  - Exact reductions ("clean twins"): a detector set $M$ can be deleted together with all columns touching it if each
    such column has a twin with the same pattern on the other detectors and on $L$ that does not touch $M$ (columns
    with no other detector and no observable are dropped). The reduced DEM is a submatrix of the full one with the
    same distance, and its codewords are full codewords (no lifting). The simplified DEM is the CSS case ($M$ = the
    minority detectors). The condition must hold for $M$ as a whole (single minority detectors usually fail it), so
    candidate sets (sectors, coordinate classes) are tested as groups.
  - Lossy reductions: summing the detectors of each check over all rounds gives the code-sized model of the net data
    effects (see above), a cheap certified lower bound, tight or not depending on the schedule. Sums over blocks of
    at least 2 rounds give exactly the same bound: a model codeword realized within one block (its partial syndromes
    at rounds $t$ and $t+1$ in the same row) is invisible again; see the folded models below.
    Lifting: one member per class with the deleted or summed rows cancelling (meet-in-the-middle over the members,
    within a time window), else a repair with extra columns (a heavier upper bound); refinement: split the summed rows
    of the checks where a lift failed back into per-round detectors and solve again (row generation), until a lift
    matches the lower bound. Merge the equal columns first: summed rows otherwise get huge row weights for CC.
  - In C: the full DEM and a reduction spec (a delete list or an aggregation map from Python, or rules on detector
    coordinates); build $RH$, merge equal columns (map from each class to its full columns), run RW or CC on the
    reduced matrix, lift and verify each candidate ($Hx = 0$, $Lx \ne 0$ for the full DEM), and write the full
    codewords to `outC`. Report $d_R$ (certified once CC is done) as `dmin` and the verified lifts as `dmax` for the
    full DEM; `min_hits` then refers to $d_R$, so exactness only when the bounds meet.
  - Order: clean-twin deletion together with equal-column merging (replaces the Python simplified/full detector map,
    verified automatically); then the code-sized model as a lower bound for large distances; adaptive lifting and
    refinement as research.
- [x] **Folded models (research)**: a refinement of the code-sized model which keeps the timing within the rounds.
  - Rows $R_{h,c} = \sum_{t \equiv c \pmod p} D_h^t$ for each check $h$ and residue $c$, with $p \ge 2$ (the boundary
    detectors in their residue classes): sums of detector rows, so that the bound is valid (any row reduction is).
  - Consecutive rounds are in different rows: the partial syndrome $P$ which the faults of one round leave (detectors
    $P$ at rounds $t$ and $t+1$, which cancel in the code-sized model) is seen as in the DEM, which is why the lightest
    codewords of the code-sized model do not lift.
  - Bounds: $d_{\rm model} \le d_{\rm fold}(p) \le d$, and $d_{\rm fold}(p) \le d_{\rm fold}(p')$ if $p$ divides
    $p'$ (each mod-$p$ row is a sum of mod-$p'$ rows).
  - Size: like a DEM with $p$ rounds and periodic time, e.g., about $300 \times 3000$ for double gross with $p = 2$
    (reduced DEM: $2736 \times 26208$). Spurious codewords remain (equal partial syndromes $p$ rounds apart cancel),
    and the row weights are those of the DEM, so that CC costs more than on the code-sized model.
  - Plan: the round of each detector from its position in its chain (`_model_detector_groups()`); test $p = 2, 3, 4$
    on bb_72 and gross (code-sized bounds 5 and 8, $d = 6$ and 10), then double gross and bb_360 if CC reaches the
    needed weights.
  - **Done in `qec_cert`**: `fold_dem()` in `../qec-cert/qec_cert/circuits/fold.py` builds both the uncapped folds
    above ($(c, t) \mapsto (c, t \bmod p)$, with the boundary wrap-around) and capped folds that keep the first and
    last rounds as separate rows ($d(\mathcal{P}_1) \le d(\mathcal{P}_p) \le d(\mathcal{P}_p^{\rm cap}) \le d$,
    Theorem 3.3 of `../qec-cert/doc/soundness_circuits.md`), with the rounds from its detector chains and an exact
    MILP lift of the folded witnesses (`lift_folded_witness_milp()`); off by default (`certify_dem(use_folding=True,
    fold_period=p)`, CLI `--fold --fold-period P`; not used by the `engine="cert"` calls of `dist_m4ri.py`).
  - [ ] Still open: the measurements of the plan ($p = 2, 3, 4$ on bb_72 and gross, then double gross and bb_360); no
    fold results are reported in the benchmarks of `qec_cert`.
- [ ] **Bounds for the largest circuits** (X sector, Oct 2026, `scratch/speedup/RESULTS.md`):
  - double gross: $[12, 18]$, before $[11, 19]$. The lower bound comes from the code-sized model above. The upper bound
    comes from RW with index windows of 1 round (3 weight-18 codewords in 180 s, in `scratch/speedup/cws/`); they are
    errors of the final data measurements, i.e., a code logical at the time boundary.
  - bb_360: $[12, 23]$, before $[4, 25]$. The lower bound comes from the model; the upper bound from RW, the default
    hybrid on 16 threads, found twice and saved in `scratch/speedup/cws/`.
  - bb_756: only RW, lightest 58 (the code has distance at most 34).
  - With the model 1–2 below $d$ for the smaller BB circuits, the true distances may be well below the upper bounds
    (e.g., 13–14 for double gross if the gap is the same). Lifting and refinement of the model codewords, or RW with
    $p=2$ and better windows, could close the gap.
  - Nov 2026, `qec_cert` v2 (`../qec-cert/doc/benchmarks.md`, Track B, 64 threads, verified witnesses): double gross
    $[13, 16]$ in 60 s and 300 s (B03: the lower bound from the zero-slack fiber lift of $\mathcal{P}_1$, see **Row
    reductions** above), bb_360 $[15, 23]$ in 60 s and $[16, 23]$ in 300 s (B04), and the bb288 circuit in the $Z$
    basis $[15, 16]$ (B02); the bb_756 circuit was not run (bb_756 code: $[28, 34]$ in 120 s, A04).
- [x] **Symmetry in code mode** (not for DEMs: their observables break the symmetry, |Aut| = 1 for the BB DEMs once
  duplicates are merged). Automorphism groups with BLISS (python-igraph) take milliseconds (gross, double gross, a
  generalized bicycle code with $n = 3000$, QX900) to 0.26 s (the affine-plane incidence code AG(2,64), $n = 4096$,
  $|\mathrm{Aut}| = 4\cdot 10^{11}$), so they could be computed by default.
  - Use: one start column per column orbit (`start` list, unlimited clusters), when the orbit size is large compared
    with $w$ (gain about orbit size / $w$; measured 7.2x for double gross with `start=0,144`, one column per orbit of
    the translations; the full group, $|\mathrm{Aut}| = 864$, has a single column orbit). Orbit exclusion: the k-th
    start column only needs clusters avoiding the orbits of the previous ones (about 2x more for two orbits; details
    in **Orbit exclusion** below).
  - Correctness: the graph must contain all defining matrices ((Hx, Hz) or (H, G): an automorphism then preserves both
    row spaces); with `finL`, verify each generator by rank checks of $[H; L]$. Certify `dmin` without `trust_start`
    (e.g., the binary verifies the given generators and computes the orbits).
  - Codeword lists (`outC`, `maxC`, the Python cache): by default the shorter list of canonical orbit representatives
    (e.g., the lexicographically smallest image; the group recorded with the list, so that full lists from runs
    without symmetry can be canonicalized when merged); the expanded list only on request (it can be huge: e.g.,
    $|\mathrm{Aut}| = 4\cdot 10^{11}$ for AG(2,64)).
  - Dependency: python-igraph is optional (networkx is too slow for large graphs); or nauty/Traces in C.
  - **Done in `qec_cert`** for the distance (with `engine="cert"`, or `"auto"` for the open Stage-A brackets):
    Tanner-graph automorphisms from `dreadnaut` (nauty/Traces, optional; plain prefix anchoring without it), filtered
    to $\mathrm{rank}[H; L; L\pi] = \mathrm{rank}[H; L]$ with every generator and element verified, Schreier–Sims
    (`../qec-cert/qec_cert/symmetry/automorphism.py`, `orbits.py`); `.sym` files with one anchor per column orbit,
    exclusion of the earlier orbits, and depth-1 Schreier stabilizer classes, and `.quot` Cayley-BFS quotient banks
    (`sym_io.py`, `quotient.py`; formats in `../qec-cert/doc/formats_sym_quot.md`, read by `src/search/sym.c` and
    `quot.c`; proofs in `doc/soundness_algebra.md` and `doc/soundness_search.md`). For DEMs, polymer pinning uses the
    verified time shifts instead (boundary-before-bulk anchors, Theorem 3.4 of `doc/soundness_circuits.md`).
  - [ ] Still open in `dist_m4ri`: automorphisms in the binary or in `dist_m4ri.py` (only `start` and `start_scan`
    now, see **Orbit exclusion**), and the canonical orbit representatives in the codeword lists (`qec_cert` keeps no
    codeword lists).
- [x] **Orbit exclusion** (for the programs which construct codes with known symmetries; needs the forbidden set of
  the **Branch-and-bound CC** below): the CC search from the $j$-th start column forbids all columns of the orbits of
  the earlier start columns.
  - **Done in `qec_cert`**: the anchors of a `.sym` file of kind `orbit` carry the exclusion sets
    $E_i = O_0 \cup \dots \cup O_{i-1}$ (`../qec-cert/doc/formats_sym_quot.md`, Sec. 1.1), produced from verified
    generators by `qec_cert/symmetry/` (see above).
  - [ ] Still open in `dist_m4ri` (codeword lists, native runs): the inputs `orbits=` / `aut=` and the Python options
    below; only the partial version `start_scan=1` exists.
  - **Partly done in 0.15.1:** `start_scan=1` (expert, with `start`): a cluster grown from a listed column $c$ only
    uses the columns $> c$, which is valid if the listed columns are the smallest columns of the orbits (one per orbit:
    every column below a listed one is in an earlier orbit), and it is exactly the orbit exclusion if each orbit is a
    range of consecutive columns, e.g., `start=0,l start_scan=1` for the two blocks of a 2BGA code over an abelian
    group (2x less CC work than `start=0,l`), or after renumbering the columns by orbits (largest first) in the program
    which builds the code (`scratch/bench_0.15.1_scan/`). Still open: the inputs below (orbits in any column order,
    verified generators), and the work-unit split for few start columns (`scratch/symmetry/REPORT.md`).
  - Input, one of:
    - `orbits=FILE`: an orbit label for each column ($n$ integers, in the original 0-based column order), and one start
      column per orbit (from `start=`, by default the smallest column of each orbit). Trusted, as `start`: a
      `# WARNING:`, and `dmin` is valid only if the labels are the orbits of a group of code automorphisms;
    - `aut=FILE`: generators of the group, each a permutation of the columns (a line of $n$ 0-based images). The binary
      verifies each generator $\pi$ by rank tests ($\mathrm{rank}\,[H; H\pi] = \mathrm{rank}\,H$, the same for $G$, or
      for $[H; L]$ with `finL`), computes the orbits (union-find over the cycles of the generators) and the start
      columns, and the result is certified without `trust_start`.
  - Search: start columns $r_1, \dots, r_k$ of the orbits $O_1, \dots, O_k$; from $r_j$, unlimited clusters (as with
    `start`) with $F = O_1 \cup \dots \cup O_{j-1}$ at the root. A codeword $C$ is found at most once: from the first
    orbit $O_j$ it meets, if $r_j \in C$. Every codeword is the image of a found one: $g(C) \ni r_j$ for some $g$ in
    the group, and $g(C)$ meets no earlier orbit (the orbits are invariant).
  - Prototype (`scratch/cc_bnb/`, `bb_blocks=2 bb_orbit=2`, the two orbits of the translations): double gross,
    $w = 15$: 9.76M nodes without symmetry, 1.15M with `start=0,144`, 0.58M with orbit exclusion; gross, $w = 12$:
    694K, 136K, 69K.
  - Not with `cbeg`/`cend`; codes only (see above for DEMs). `outC` holds the codewords found, not whole orbits (see
    the canonical representatives above); CC hits: one per codeword found.
  - Python: `orbits=` and `aut=` next to `start=`; the cache key `<key>:start=...` extended by a hash of the labels or
    of the generators; with verified generators, the result can be merged into the main record without `trust_start`.
- [ ] **Orbit-canonical RW hit counts** (with a known group): with uniform permutations, all codewords of an orbit have
  the same hit rate, and a lighter orbit $O'$ is missed with probability $\approx e^{-|O'| p N}$, with $|O'| \ge |G|/w$
  for a group acting freely on the columns. Count hits per orbit (uniform steps only), canonical form: cheap for
  translation groups (QC, BB, GB codes), group enumeration for $|G| \lesssim 10^5$, canonical labeling otherwise.
  Not in `qec_cert` (no hit counts there); the same structure as the class-preserving keys of Stage 5 of Task 7 (an
  orbit key can be combined with $\mathrm{canon}_{\mathcal{T}_3}$).
- [ ] **Time-translation classes of DEM codewords** (many rounds): group the translates of a codeword (detector
  coordinates or the round of each detector, kept when unrolling) for `outC` and the reported hit counts. Not for the
  miss probability: the symmetry is approximate, and a lighter codeword may sit at a time boundary (no translates).
  For the exact search, `qec_cert` handles the boundary with verified backward shifts (polymer pinning, Theorem 3.4
  of `../qec-cert/doc/soundness_circuits.md`), not for codeword classes or hit counts.
- [x] **RW window steps restricted to the window**: the circuits of the non-pivot window columns are those of the window
  submatrix (all rows touched by the window), at a fraction of the cost of the full elimination; window shapes: time
  slabs (space-like logicals), tubes of a few stabilizers over all rounds (time-like logicals), Tanner-graph balls, and
  the full matrix (uniform steps, which keep every codeword reachable). Separate hit statistics for the window steps:
  done in 0.14.3 (`# RW step types` with `debug&1`, see Task 6), and the dump of `debug&256` shows the hits `u` and `w`
  of each codeword (since 2026-11-18 also `s`, the row slabs of Stage 3, counted apart).
  - **Done in `qec_cert`** (its upper-bound Stern ISD, no hit statistics): `ts_setup()` in
    `../qec-cert/src/ub/stern.c` eliminates only the rows touching the window, for time slabs of 1–3 rounds
    (boundary, middle, and quarter slabs, from its detector chains), Tanner-BFS balls (default window of 3000 columns
    for $n > 6000$), or alternating causal balls of 1280/1920/2560 columns (`../qec-cert/doc/algorithms-ub.tex`,
    Lemma `lem:ub-stern`). Prototyped for `dist_m4ri` RW as row-slab windows in the Nov 2026 notes (Sec. 4.4,
    variant `V8_subwin` in Sec. 5); implementation: Stage 3 of Task 7. Tubes for time-like logicals: not tried.
- [x] **Exact distance from extended CSS distance**: Formulate explicit criteria
      on the exactness of the extended CSS distance, and learn to recognize such
      DEMs / circuits, as an alternative to code-sized model bounds.
  - Done: the extended matrix is the code-sized model under the conditions of Sec. 8.2 of the Nov 2026 notes (see
    **Extended CSS distance as a seed**), and `qec_cert` recognizes exactness automatically: the sandwich test
    `check_sandwich_theorem()` proves $d = d(\mathcal{P}_1)$ when a single-round window sub-DEM has the columns of
    $\mathcal{P}_1$ (Theorem 3.2 of `../qec-cert/doc/soundness_circuits.md`; the minimum-weight $\mathcal{P}_1$
    codewords then lift at once; it holds for the yarn_mitten and HR-2BGA circuits B06–B08, B11–B12 of its
    benchmark), and otherwise the zero-slack fiber lift (Lemma 4.1) gives $d \ge d(\mathcal{P}_1) + 1$ when no
    minimum-weight $\mathcal{P}_1$ codeword lifts.
- [x] **Optimize pair $p=2$ construction**: only start $i+j$ pairs with $i$ a verified codeword (non-trivial). Done in
  0.14.4 (`rw_pairs_step()`): the pairs of two columns with zero L syndromes, or with equal L syndromes (trivial sums),
  are skipped (see **RW with pairs of non-pivot columns** above).
- [x] **examine symmetry** of `model` check matrices to get guaranteed lower bounds faster (`--model-lb` option)
  - Done in `qec_cert` for its version of the model ($\mathcal{P}_1$): `p1_projection_lb` runs the full `certify()`
    on $\mathcal{P}_1$, with its automorphisms, `.sym` anchors, and `.quot` banks (when $\mathcal{P}_1$ has at most
    1200 columns and at most a third of the columns of the DEM), and the zero-slack fiber lift closes the
    $\mathcal{P}_1$ witnesses under the verified automorphisms of $\mathcal{P}_1$ (`close_p1_witness_orbits()`, up to
    5000 columns). Not in `--model-lb` of `dist_m4ri.py`, which runs the native binary.
- [x] **Branch-and-bound CC** (`cc_prune`), from G. Lee, "Bicycle Race: small two-block codes on the Pareto
  frontier," arXiv:2610.13880 (2026), App. C.4, whose exact engine uses the pruning of J. Y. Lee, K. Okada,
  N. Maskara, K. Kasai, H. Zhou, "Design principles for ultra-high-rate quantum codes," arXiv:2609.30069 (2026),
  App. B. Goal: `method=2` certification of distances up to $d = 20$ for matrices with row weights up to 12.
  - **Implemented in 0.15.0** (M2 of `scratch/cc_bnb/PLAN.md`): `cc_bnb()` in `dist_m4ri.c` as described below,
    `cc_prune=0|1|2` (default 1), the start-list exclusion, nodes per round with `debug&8` (exact: independent of the
    threads and work units; Python: `_last_run_stats["cc_rounds"]`), the Python pass-through (also
    `compute_model_lower_bound()`), Tests 110 and 111. M3 benchmark (2026-10-25): `benchmark/BENCHMARK.md` Section 9
    (4–35x for $d = 14$–18; the distances of the `yarn_*` codes with $d \ge 16$ and of `bb_360` certified, up to
    $d = 24$). M4 and the checks of 0.15.1 in 0.15.2 (below); later runs: see the open item below.
  - [ ] Later runs: $d_X$ of `yarn_mitten_975` (the round $w = 23$, about 46 min on 128 threads) and the row-weight-12
    GB code $[[254, 16, \le 24]]$.
  - **Checks of 0.15.1** (2026-10-28, `scratch/bench_0.15.1_p0/`: 413 runs, 33 checks, mostly 128 threads): the same
    codewords with `cc_prune=0`, 1, 2 (codes and DEMs, one to 128 threads, `method=2` and 3; `cc_prune=0` did not
    finish the codewords of the gross DEM in 40 min), and node counts which do not depend on the threads;
    `cc_prune=0` confirms the distances of BENCHMARK.md Section 9.3 up to $d = 18$ (`yarn_mitten_500` and
    `yarn_smitten_600_120_16`: 16, 16; `yarn_smitten_840`: 17, 18; `yarn_mitten_540`: 18, 18), in 92–2319 s instead
    of 1.3–10.6 s (55–220x; 228–1063x the nodes in the last round); the start-list exclusion saves 4–5% of the nodes
    with two listed columns and 22–31% with eight (against the separate runs); `method=3` on the full DEMs:
    `cc_prune=0` as fast as 0.14.7 (0.94–1.08x), the branch and bound 1.4–2.5x faster on the DEMs which take more than
    1 s.
  - **M4: per-node cost** (0.15.2, 2026-10-28; `scratch/reports/m4_per_node_0.15.2.md`): with callgrind (one thread),
    the packing bound took about half of the instructions on codes, and the hash lookups of the last two levels about
    40% on DEMs.
    - `kfirst[r]`: the position of the first column after the start column in each row (updated with `acnt`), so that
      the loops over the available columns of a row skip the columns before it; the packing sorts the rows only over
      the range of their numbers of available columns, which the scan of the syndrome copies; at the last two levels,
      the scan only looks for the branching row; local pointers in the inner loops. The same nodes and codewords;
      speedups against 0.15.1 (both built with the makefile, idle server) on one thread: 1.05–1.06x on codes,
      1.04–1.11x on DEMs; of the CC work on 128 threads: 1.00–1.05x on codes (the large rounds of `yarn_smitten_840`,
      `yarn_mitten_540`, double gross), 1.11–1.26x on DEMs (gross, `mitten_150` custom, `mitten_270`).
    - `cc_prune=2`: the cover bounds only with $R \ge 4$ (with $R = 3$, after the packing, they pruned few nodes of
      the DEMs, e.g., 4% of the calls for `mitten_150` custom, and cost more than they saved), and the fractional sum
      stops once the decision is known. Other node counts, the same codewords; speedups on one thread: 1.04–1.09x on
      codes, 1.25–1.39x on DEMs; of the CC work on 128 threads: 1.03–1.06x on codes, 1.07–1.55x on DEMs (1.07x for
      the gross DEM at $w \le 9$, where the cover bounds with $R = 3$ still paid off).
    - Tested and dropped: the packing only with $R \ge 4$ (codes 1.2–1.3x slower), sorted lists of the unsatisfied
      rows updated incrementally (slower), a weight filter before the hash lookups (DEMs 1.3–1.6x slower). Not
      tried: `acnt` as `uint16_t`, $b_2$ repaired from the packing of the parent (would change the pruning).
    - `cc_prune=2` against 1 after M4 (CC work, 128 threads): 0.89–0.99x for the largest rounds of the `yarn_*` codes
      (`yarn_mitten_630`, $w \le 19$: 0.89x; `yarn_mitten_780`, $w \le 19$: 0.97x; `yarn_smitten_840` and
      `yarn_mitten_540`, $w \le 16$, 17), 0.96–1.04x on the DEMs (gross, also two slices of its round $w = 10$;
      `mitten_150` custom, `mitten_270`), 1.23–1.26x on the BB codes (double gross, $w \le 17$; `bb_360` and `bb_756`,
      $w \le 22$); 15–35% fewer nodes on codes, about as many on DEMs. `cc_prune=1` stays the default (the cover bounds
      likely help the `yarn_*` codes as their columns have the weights 3 and 6, while those of the BB codes all have 3).
  - First measurements (2026-10-25, 128 threads, idle server, one run each; `scratch/cc_bnb/m2/`; the node counts
    again with the exact counter, `nodes_count_w.sh`, as the nodes at the fixed levels of the work units were counted
    once per unit before): the same codewords as 0.14.8 in all 16 runs of `scratch/cc_bnb/m0/` (each codeword once);
    `method=2` up to the distance:
    - $X$ sectors: yarn_mitten_300 ($d = 14$) 1.69 s -> 0.23 s (round $w = 13$: 1.59G -> 49.8M nodes, 32x),
      yarn_ablp_560 ($d = 14$) 3.66 s -> 0.20 s (3.54G -> 47.5M nodes, 74x), double gross ($d = 18$) 1.36 s ->
      0.33 s (round $w = 17$: 15x fewer nodes), yarn_mitten_630 round $w = 11$: 151M -> 1.37M nodes (110x), 16.2 ->
      0.73 thread-s;
    - full DEMs: bb_90 ($d = 8$) 0.50 s -> 0.46 s; mitten_270 hef ($d = 7$) 5.5 s -> 2.6 s; mitten_150 custom
      ($d = 7$) 0.56 s -> 0.57 s (round $w = 6$: 1.5x fewer nodes, but 1.4x the CC work); `method=3`: gross circuit
      ($d = 10$) 189 s -> 79 s, mitten_270 custom ($d = 9$) 197 s -> 141 s;
    - `cc_prune=2`: 13–43% fewer nodes than 1, but 0.9–1.3x the time.
    - A node costs about 3x a node of `cc_walk()` (gross: 0.22 µs against 0.074 µs).
  - Prototype (Oct 2026, `scratch/cc_bnb/`: `bbcc.c`, one thread, with the objects of 0.14.7; plan in `PLAN.md`):
    `bb_F=0 bb_mrv=0 bb_b2=0` reproduces `cc_walk()` (gross, $w = 12$: 1884 codewords, 2084 hits). Lee's 133x and
    5000x were measured against an older dist-m4ri; the gains over 0.14.7 in the last round (node counts exact, times
    noisy on a loaded machine):
    - gross $w = 12$: 4x; double gross $w = 14$: 7–14x (45.4M -> 3.66M nodes); yarn_mitten_300 $w = 11$: 11–20x;
      yarn_smitten_330 $w = 11$: 17x; yarn_mitten_630_126_20, $w = 8, \dots, 11$: 8x, 15x, 28x, 64x (151M -> 1.1M
      nodes at $w = 11$); c204H: 2x.
    - Row weight 12 (`gen_gb.py`: generalized bicycle codes from weight-6 multiples of a primitive polynomial):
      $[[126,14,\le 14]]$, $w = 10$: 3.2x; $[[254,16,\le 24]]$, $w = 9$: 8x.
    - The growth per round drops from 5–7x to 3–4x, so that the gain grows with $w$; extrapolated to $w = 19$ for
      yarn_mitten_630: about $5\cdot 10^3$ s on one thread, against about $6\cdot 10^7$ s now.
    - Reduced DEMs (bb_72, bb_90, double gross): 0.86–1.2x for $w \le 6$, 1.6x at $w = 7$ (bb_90).
    - The relabeling of the columns and the order of the branches change the work by ±20%.
    - Contributions (single rounds, `scratch/cc_bnb/run_mrv.sh`, `mrv.log`; gross, double gross, yarn_mitten_300 and
      630, the GB code $[[254,16,\le 24]]$, the bb_72 and bb_90 DEMs): the fewest-available row alone (no $F$, no
      $b_2$) visits 1.05–1.7x fewer nodes, but takes 0.7–1.5x the time (as in `scratch/rowsort/`); adding $F$ gives
      1.1–1.5x fewer nodes again; $b_2$ alone (first row) 1.1–45x fewer nodes, 1.0–32x less time; all three 1.7–66x
      fewer nodes, 1.1–38x less time (the largest gains for the large $w$ of the mitten codes).
  - Kernel `cc_bnb()` for `cc_prune=1, 2` (`smax=0`; `cc_walk()` stays for `cc_prune=0`, and `start_CC_recurs_mt()`
    for `smax>0`):
    - forbidden set $F$: branch $i$ adds the column $v_i$ and forbids $v_1, \dots, v_{i-1}$ in its subtree (also the
      columns whose branch was pruned or reached zero syndrome), so that every support is reached once;
    - branching row: the unsatisfied row with the fewest available columns (larger than the start column, not in
      $S \cup F$; `acnt[r]` updated in $O(\Delta)$ per column added or forbidden), a dead end if one has none;
      `sort_rows` then only breaks ties;
    - bounds with $R = w - |S|$ columns left: $b_1 = \lceil |s|/\Delta \rceil$ as now, and the packing bound $b_2$
      (unsatisfied rows with pairwise disjoint available sets, greedy with the smallest sets first, need distinct new
      columns): prune if $b_2 > R$; computed only for $|s| > R$ (otherwise it cannot prune) and $R \ge 3$ (the hash is
      cheaper for the last two levels);
    - the last two levels with the column-syndrome hash as now (with $F$: the second column never lies in the
      branching row), and the last column by a single lookup;
    - work units: at a fixed level, the branch `fix[l]` among the available columns of the row, with the earlier ones
      forbidden, so that the units still partition the tree;
    - `acnt` per worker, updated incrementally as the start column grows (a recount of $O(\mathrm{nnz})$ per start
      column made small rounds on the double-gross DEM 15x slower in the prototype).
  - `cc_prune=[0|1|2]`, default 1 for all inputs:
    - 0: the walk of 0.14.7 (first unsatisfied row in row order, $b_1$ only);
    - 1: $F$, the fewest-available row with the dead-end test, $b_1$ and $b_2$;
    - 2: also the coverage bound $b_3$ (the least $t$ such that the $t$ largest $c_v$ sum to at least $|s|$, with
      $c_v$ the number of unsatisfied rows of the available column $v$) and the fractional cover bound
      $\sum_r 1/\max_{v \in A_r} c_v$ over the unsatisfied rows $r$ (a dual solution of the covering LP): 13–43% fewer
      nodes than 1 at 0.9–1.3x the time (M2); after M4, 15–35% fewer nodes on codes and about as many on DEMs, at
      0.89–1.26x the CC work; since 0.15.2 only with $R \ge 4$, and not the default (M4 above);
    - Python: `cc_prune` passed like `sort_rows`, CLI `--cc-prune`.
  - `start` list: the search from a listed column forbids the columns listed before it (valid without further
    assumptions; the prototype shows a small gain, gross 136K -> 129K nodes, double gross 1.15M -> 1.11M; keep it if
    there is no slowdown), so that each codeword is found once. Kept: 4–31% fewer nodes in the checks of 0.15.1.
  - CC hits: exactly one per codeword (needed for the RW miss estimate), as in all prototype runs with $F$; they enter
    `cnt` and `cw_hits_w` (the `min_hits` statistic, which always counts them, also since 2026-11-18, when it leaves
    out the hits of the row slabs and of the hybrid windows) like `finC` codewords, not `cnt_u`/`cnt_w`. With
    `cc_prune=0`, codewords reached by several paths get more hits (gross: 2084 for 1884).
  - Per-node cost (a node costs about 2x a node of 0.14.7): one pass over the syndrome for the branching row and $b_2$,
    `acnt` as `uint16_t`, a tuned threshold for $b_2$, maybe $b_2$ updated from the packing of the parent. Done in
    0.15.2 (M4 above): the scan copies `acnt` for $b_2$, and $R \ge 3$ stays the threshold of $b_2$.
  - `noscan=1` (the single round at `wmax`, certified with `dmin=wmax`) gets the same speed-up.
  - Tests: `cc_prune=0` and `1` give the same distances and the same irreducible codewords (`outC`) for the codes and
    DEMs of the benchmark, with `start`, `cbeg`/`cend`, `noscan`, `dmin`, `dW`, `maxC`, `method=3`, 1 or many threads;
    benchmark (1 and 128 threads): certify yarn_mitten_300, yarn_smitten_600_120_14, yarn_ablp_560, and try
    yarn_mitten_500, 540, 630.
  - Docs: README (CC section, `start`, help texts in `util_io.h`), `introduction.md`, Python docstrings; version 0.15.0
    in the four files.
- [x] **Irreducible codewords only** (codes and DEMs; 0.14.8, `irred=1` by default): a codeword which splits into a
  codeword and a zero-syndrome vector with disjoint supports is not recorded. The expert option `irred=0` of the binary
  records all codewords, as before (the Python CLI ignores it with a warning).
  - CC (`cc_record()`, both kernels): the columns of $H$ on the support $C$ have rank $|C| - 1$ (otherwise a proper
    subset of $C$ has zero syndrome); a small dense elimination on the at most $|C|\Delta$ rows touched
    (`csr_cols_rank()` in `util_m4ri.c`, with a per-thread workspace `cols_ws_t`), only for the codewords found.
  - RW pairs (`rw_pairs_step()`): the sum of two circuits is reducible iff their supports are disjoint, i.e., iff the
    weight of the sum is the sum of the weights (free); single RW columns give circuits, which are irreducible; the
    rows of the experimental `ksub` get the rank test.
  - `finC` (`nzlist_read()`, also in `dist_m4ri_old`): a reducible codeword is replaced by a nontrivial part (the
    lighter one if both parts are; `csr_cols_dependency()`, repeated until irreducible), which may lower `dmax`.
  - `debug&1`: the counts of the reducible codewords skipped by CC and RW, and of the `finC` codewords replaced.
  - Regression data (`scratch/cc_bnb/m0/`: `m0.sh`, the outputs of 0.14.7 for 16 deterministic runs of CC, RW, and
    `method=3` on codes and DEMs, and `verify_m1.sh`): the same results in all 16 runs; with `irred=0`, the same
    codeword sets as 0.14.7; with `irred=1`, exactly the reducible codewords removed (checked with `cwcheck`, which
    tests each codeword): surf_d3 DEM with `dW=3`: 102 of 1777 (CC), 848 of 2523 (RW with pairs, 3000 steps; none
    without pairs), 255 of 1930 (`method=3`), so that all three now give the same 1675 codewords; bb_72 DEM, RW with
    `dW=3`, 1000 steps: 15024 of 142284. None for the codes (CC at $w \le d + 2$) or at $w \le d + 2$ for the DEMs.
  - Before 0.14.8, there was no such filter: `nzlist_read()` checked the column range, the merged twins of a DEM,
    $Hc = 0$, and $Lc \neq 0$.
  - vecdec (`~/prog/vecdec/src/vecdec.c`) has two filters: `do_hash_decomp()` (after reading `finC`) splits each
    codeword into its connected components in the Tanner graph (`ufl_decompose()` in `dec_pre.c`), and replaces a
    reducible one (several components, or a trivial one) by its components with a nonzero syndrome of $L$;
    `do_hash_remove_reduc()` (after the RIS search) removes the codewords which contain a lighter stored codeword
    (at least `dx` = 1, or 3 for a DEM, lighter). CC codewords are connected by construction, so that the component
    test never fires on them: in the surf_d3 DEM, all the reducible codewords found by CC are connected (204, 2102,
    11552 hits at $w = 6, 7, 8$). The subset test finds them only if their lighter part is stored. Hence the rank
    test for CC and the RW pairs, and vecdec's replacement by the nontrivial parts for `finC`.
  - Minimum-weight codewords are irreducible; both kernels find every irreducible codeword (each proper prefix of its
    path has nonzero syndrome), but only some reducible ones, depending on the path: from $w = d + w_0$ on, with $w_0$
    the weight of the lightest zero-syndrome vector (3 for circuit DEMs).
  - Prototype (`bb_irr=1`): with the filter, both kernels give the same codewords at every weight (surf_d3 DEM,
    $w = 3, \dots, 8$), each hit once; without it, the sets differ from $w = 6$ on by reducible ones only (e.g., 204
    reducible hits at $w = 6$ for 0.14.7, 66 for the branch and bound).
- [x] **Fast orthogonality check and `ortho=0`** (0.15.2, 2026-10-28): the check $H G^T = 0$ of `finG`
  (`csr_csr_mul_non_zero()` in `util_m4ri.c`) uses the columns of $H$ (its transpose): $O(\mathrm{nnz}(H) +
  \mathrm{nnz}(G)\, w)$ operations, with $w$ the column weight of $H$, instead of $O(\mathrm{rows}(G)\,
  \mathrm{nnz}(H))$; a column repeated in a row counts once, as in `mzd_from_csr()` (and the test of the compressed
  form of $G$ no longer tests $H$). The same decisions as 0.15.1 and numpy for 120 random circulant pairs, orthogonal
  or not (`scratch/m4_0.15.2/ortho_check.py`). A short run (`method=1 steps=1`, one thread, the minimum of 30 runs,
  `ortho_time.py`) of a pair of $499 \times 998$ matrices of row weight 12: 23.3 ms -> 16.1 ms (15.1 ms with
  `ortho=0`); $997 \times 1994$: 69.5 ms -> 41.0 ms (40.0 ms), i.e., the check takes about 1 ms instead of 29 ms. The
  expert option `ortho=0` (binary, Python API and CLI) skips it, with a warning, e.g., to screen many codes which are
  orthogonal by construction (Test 113, `test_ortho_option`).
  - Not added: a switch for subsystem codes. For $H G^T \neq 0$, $L$ from `Lx_for_CSS_code()` spans a complement of
    $\mathrm{rowspace}\, H$ in $\mathrm{rowspace}\, H + \ker G$, so that the codewords ($Hc = 0$, $Lc \neq 0$) are
    $\ker H \setminus \mathrm{rowspace}\, G$: with `ortho=0`, the binary gives the bare distance of the subsystem code
    with the gauge generators $H$ and $G$ (in a build with `-DNDEBUG`, the default; otherwise `Lx_for_CSS_code()`
    verifies the orthogonality again); the code parameters of `debug=16` assume $H G^T = 0$.
- [x] **Faster temporary matrix files in the Python wrapper** (0.15.2, 2026-10-28): `_matrix_to_file()` wrote each
  matrix with `scipy.io.mmwrite`, which costs about 10 ms per call on the 128-core server also for small matrices (the
  thread pool of its parallel writer), and for dense input, the conversion to CSR added up to 70 ms ($2999 \times
  5998$). Now `_write_mtx_gf2()`: the nonzero entries over GF(2) (odd values; floats truncated; the duplicate entries of
  a sparse matrix summed, as `mmwrite` did) from `np.flatnonzero` of a bool mask (about 10x faster than `np.nonzero` of
  a uint8 array), formatted with one `%` operation in the coordinate pattern format; `scipy.io.mmwrite` (pattern) only
  above 65536 entries, where it is faster. Per matrix (outside the sandbox, median of 30, `l x 2l` with row weight 12,
  `scratch/matrix_writer/timing_writer.py`): $\ell = 36$: 10.4 -> 0.33 ms; $\ell = 499$: 13.1 -> 1.1 ms (CSR input:
  11.7 -> 0.96 ms); $\ell = 997$: 19.5 -> 2.2 ms; $\ell = 2999$: 78.9 -> 9.1 ms (CSR: 11.7 -> 5.3 ms). End to end, a
  short screening call `compute_quantum_distance(HX, G=HZ, method=1, num_steps=1, threads=1)` with numpy matrices and
  the cache disabled (`e2e_screen.py`): $\ell = 72$: 29.0 -> 8.1 ms; $\ell = 499$: 44.5 -> 18.6 ms; $\ell = 997$:
  81.4 -> 45.2 ms. The binary gives identical outputs on the files of both writers (13 cases: dense, list, CSR / CSC /
  COO, a quantum pair, and a matrix above 65536 entries; `verify_writer.py`); `test_matrix_writer`.

- [x] see if linear algebra can be used to eliminate the possibility of
      non-trivial DEM codewords stretching over multiple REPEAT rounds.
  - Done in `qec_cert` (sufficient conditions, verified at run time; `../qec-cert/doc/soundness_circuits.md`): the
    sandwich test (Theorem 3.2: if a single-round window sub-DEM has the columns of the time collapse
    $\mathcal{P}_1$, then $d = d(\mathcal{P}_1)$, realized by a codeword within one round), the zero-slack fiber lift
    (Lemma 4.1: a codeword of weight $d(\mathcal{P}_1)$ lies in the fiber of a minimum-weight $\mathcal{P}_1$
    codeword), and polymer pinning (Theorem 3.4: some minimum-weight codeword contains a boundary column or a column
    starting in one chosen bulk round).
- [ ] native python interface (as opposed to calling external program) to speed
      up multiple repeated calls?  Or, perhaps a simplified version only for
      small time-out?
  - Partly done through `qec_cert`: with `engine="cert"`, `dist_m4ri.py` calls `qec_cert` in its own process, and
    `qec_cert` loads `libqeccert.so` with `ctypes` (`../qec-cert/qec_cert/_lib.py`); `import qec_cert` costs 0.2–0.6 s
    once. Since 0.17.0, `"auto"` runs the native binary first on all such small calls (classical codes, and quantum
    codes and DEMs up to 25,000 raw mechanisms), and imports `qec_cert` only for open Stage-A brackets or larger raw
    DEMs, so that it costs a process per call like the native runs (codeword lists, `method=1` and `2`,
    `--model-lb`): about 10 ms to start, 12–31 ms in total with one RW step for small codes and DEMs ($n \le 2232$),
    and only 1–2 ms more through `dist_m4ri.py` (Nov 2026, Task 7).
- [ ] Recognize folded circuits (see https://arxiv.org/abs/2604.09797): an option to detect a memory circuit with a
  folded structure, i.e., in which each measurement round $i > 1$ is done in the reverse addressing order of the first
  one. For such a circuit, it is sufficient to compute the circuit distance at $T = 1$ (a single round). Open: the
  test of the structure (e.g., the order of the two-qubit gates of each round) and the option. (This item was checked
  by mistake until 2026-11-07; nothing is implemented yet.)
  - Related (Nov 2026 notes, Sec. 8.4, Lemma 2): a $T = 1$ CSS DEM has no minority-basis detector (`drop=auto` drops
    nothing), and RW windows help there only through the spatial order of the columns (D3 of Task 7).
- [ ] an option to keep reading commands from stdin (reduced startup cost)
  - Measured (Nov 2026, Task 7): starting the binary costs about 10 ms, a whole run with one RW step 23–31 ms for
    small codes and 12–90 ms for small DEMs, and reading and reducing a large full DEM 2–11 s (bb_756: 10.9 s); a
    command loop would save the 10 ms per call, and only a server that keeps the reduced DEM would save the rest.
- [x] documentation: model code = a variant of extended CSS (specify exact relation)
  - Done in `doc/rw_triplet_degeneracies.tex`, Sec. 8.2 (the paragraph "Relation to the code-sized model" after
    Proposition 5, and the table of extended matrices and models): when every check keeps its CNOT order in every
    cycle and the noise has the post-CNOT ancilla faults (si1000, uniform, idle-free), the measured-basis model is the
    hook-extended matrix of the other sector up to column order, so that Proposition 5 (each check of weight $w$ is
    split into $w - 2$ weight-3 relations, which span the degeneracy space) applies to both. Not yet in the README or
    `introduction.md`.
- [x] optional analysis of check matrices and/or model code using sparse
      `dreadnaut` (if available),
  - [x] to speed CC (top of each orbit): done in `qec_cert` (see **Symmetry in code mode** and **Orbit exclusion**).
  - [ ] symmetry-based accumulation of canonical CWs (RW) - hit counts (see **Orbit-canonical RW hit counts**).
- [x] Does RW blocking make sense for T=1 DEMs? Answered in the Nov 2026 notes (Sec. 8.4, Lemma 2 and the table
  of $T = 1$ DEMs; D3 of Task 7): with one cycle, the windows help only through the within-cycle (spatial) column
  order of Stim, $6.5\times$–$33\times$ on the mitten and SHYPS $T = 1$ DEMs ($n \gtrsim 10^3$); they are harmless
  for $n \le 256$, where a window step has the uniform law, and useless for extended matrices and static codes.
- [ ] For circuit distance calculation, if d_code has not been reached, continue
  with RW beyond steps (within timeout).
- [ ] even smarter termination logic for CC?
  - Since then: the bounds of the branch and bound (0.15.0), and the even-weight rounds of 0.16.1 (with $1_n$ in the
    row space of $H$, only even weights are searched and the certified bound moves by 2). Candidates from the search
    kernel of `qec_cert` (`../qec-cert/doc/soundness_search.md`): the early-exit covering bound $B_4$, the two-stage
    parity-dual LP bound with reduced-cost fixing, and meet-in-the-middle completion tables of depth 2–3; and the
    $\mathcal{T}_3$ pruning of Task 7 (placement note).
- [x] **`engine="auto"` as a two-stage portfolio** (0.17.0, `_auto_two_stage()` and `_auto_cert_first()` in
  `dist_m4ri.py`, `scratch/m1_m4/py_work/SUMMARY.md`; benchmark in Section 11.3 of `benchmark/BENCHMARK.md`: 31 of 35
  certified, native start-up on easy instances). Follow-ups from the benchmark (done in 0.17.1): a smaller default
  Stage-A budget ($\tau_1 = \min(\max(2, \texttt{timeout}/10), 10)$ s, `_AUTO_STAGE1_FRAC = 0.1`,
  `_AUTO_STAGE1_MAX = 10.0`: $\tau_1 = 2$ s was the best, or within the run-to-run noise, on all 8 instances of the
  sweep), and keeping the upper-bound stage of `qec_cert` in Stage B when the bracket is wide
  (`dmax_A - max(1, dmin_A) >= 3`: `use_ub=False` had lost the weight 16 of the $T = 1$ double-gross DEM, $[13, 18]$
  against $[14, 16]$ for `qec_cert` alone). Before 0.17.0, `"auto"` handed every distance-only `method=3` call (also
  classical codes) to `qec_cert` whenever it is importable, although `qec_cert` costs 0.2–0.6 s to import and 1.6–2.0 s
  per fresh call of its CLI (`qec-cert-search`: 0.14–0.16 s; two of the three runs of this measurement hit their 1-s
  time limit, and one was the `gross_144` full DEM), against 0.01–0.1 s for `dist_m4ri`. The policy of `qec_cert`
  itself is the reverse
  (`../qec-cert/doc/benchmarks_3way.md`, Sec. 7.2; `../qec-cert/doc/todo.md`, "Combined strategy"): `dist_m4ri`
  first, for up to about 30 s (RW for a verified upper bound, then CC), and only the open instances go to `qec_cert`,
  with the RW witness as the upper bound (`--wmax UB-1 --isd-trials 0`, or the planned `--ub-witness`); this
  certified 37 of its 50 benchmark instances in 60 s. Raw DEMs with more than 25,000 mechanisms go to `qec_cert`
  first (its exact reductions). Keep the verified-only cache rules of the hand-off; this also changes the order of
  the `tropidist` item below.
- [x] **Optional `engine="tropidist"` delegation fallback** (implemented in 0.17.5, 2026-11-27): an external
  subprocess option and `engine="auto"` fallback for quantum codes, CSS codes, classical codes, DEMs, and Stim
  circuits when `qec_cert` is not installed (note: `scratch/ext_bench/` 2026-11-26 4-way benchmark confirmed
  `qec-cert` beats `tropidist` across the board when available, while `tropidist` is a useful MIT-licensed fallback
  before `qec-cert` is publicly available on GitHub):
  - **Auto resolution order**: in `engine="auto"`, the native `dist_m4ri` binary runs first (Stage A; when `qec_cert`
    is available, raw DEMs above 25,000 mechanisms go to `qec_cert` first), then Stage B runs `qec_cert` if available,
    or `tropidist` if `qec_cert` is unavailable and `TROPIDIST_ROOT` (or `cdist` on `PYTHONPATH`) is configured, and
    Stage C returns to the native binary with any remaining time. Because Stage A runs the native binary for
    $\tau_1 = \min(\max(2, \text{timeout}/10), 10)$ s first, fast/small instances finish in milliseconds without
    spawning `tropidist`.
  - **Delegation gate & cache safety**: applies the same distance-only gate as `engine="auto"` and the same
    verified-only cache write rules (only certified lower bounds and independently verified upper-bound witnesses are
    written to `_distance_cache`; `value_only` DP bounds without a witness are never accepted as upper bounds;
    `kmin..kmax` clamped to `1..40`, starting only from a certified cached or Stage-A floor).
  - **Subprocess invocation**: invokes `python -m cdist --matrices H.mtx L.mtx --threads N --time-limit S --config ...
    --out rec.json` for classical codes ($L = I_n$), quantum/CSS codes (constructing `L` from `(H, G)` over
    $\mathrm{GF}(2)$ via `_gf2_logicals_from_hg()` when `G` is given), and standalone DEMs (or DEMs with `pmin > 0`,
    exported via `_dem_to_hl_csr()`), or `python -m cdist circuit.stim ...` directly for Stim circuits (`pmin = 0`) so
    `tropidist` retains its native circuit relaxations and noiseless Stim witness replay.
  - **Location, memory & verification**: `find_tropidist_root()` locates the checkout via `TROPIDIST_ROOT` or `cdist`
    on `sys.path`; `table_gb` (`--table-gb N`) configures Rank-DP / lookup-table memory budget in GiB; every returned
    matrix/DEM witness is independently verified ($H x = 0$, $L x \neq 0$) in `_verify_matrix_witness()`, and circuit
    witnesses require `replay.result == "pass"`.
  - **Licensing & testing**: `tropidist` is MIT-licensed and invoked as a separate process; covered by both mocked
    unit tests and real end-to-end integration tests in `tests/test_dist_m4ri.py`.
