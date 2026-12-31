# Smale's mean value conjecture, degrees 6 and 7: computation and certificates

Status: **computational certificates, not peer reviewed.** First published 2026-09-30. **Produced by AI models** under
the direction of the repository owner; see [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md).

> [!IMPORTANT]
> This repository is a public, timestamped, AI-produced **warrant** for Smale's mean value conjecture in degrees 6
> and 7, that is, for the sharp constants $`5/6`$ and $`6/7`$ (S. Smale, Bull. Amer. Math. Soc. 4 (1981) 1–36): computer-checked
> certificates together with a written reduction, which no human has yet digested. We do not regard the question as
> settled by it. Independent verification and human-readable expositions are welcome, and credit for a
> human-readable proof belongs to whoever writes one. To refer to the computational result, please cite the archived
> repository ([doi:10.5281/zenodo.23068019](https://doi.org/10.5281/zenodo.23068019)). Questions, checks and
> corrections: [GitHub issues](https://github.com/alejandrozarco/smale-mean-value-degree6/issues).

Archived on Zenodo: [doi:10.5281/zenodo.23068019](https://doi.org/10.5281/zenodo.23068019) (all versions; release v1.6 is
[doi:10.5281/zenodo.25817672](https://doi.org/10.5281/zenodo.25817672), v1.5 is
[doi:10.5281/zenodo.24467640](https://doi.org/10.5281/zenodo.24467640), v1.4 is
[doi:10.5281/zenodo.24015057](https://doi.org/10.5281/zenodo.24015057), v1.3 is
[doi:10.5281/zenodo.23733791](https://doi.org/10.5281/zenodo.23733791), v1.2 is
[doi:10.5281/zenodo.23068020](https://doi.org/10.5281/zenodo.23068020)). The Zenodo archive contains the repository
only. The $`d = 6`$ subdivision tree (`d6.canonical.tree.zst`, 381 MB) is attached to the GitHub releases v1.1 and v1.2,
and the $`d = 7`$ subdivision trees (nine files, about 13 GB) to release v1.4. The $`d = 7`$ trees are not archived on
Zenodo; they can be regenerated from the repository (see Degree 7, Regenerating the trees).

For a complex polynomial $`P`$ of degree $`d`$ and a point $`z`$ with $`P'(z) \neq 0`$, Smale's mean value conjecture
concerns the smallest constant $`K`$ such that some critical point $`c`$ of $`P`$ satisfies

```math
\lvert P(z) - P(c)\rvert \le K\,\lvert z - c\rvert\,\lvert P'(z)\rvert .
```

The conjectured sharp value is $`K = (d-1)/d`$, attained by $`z - z^d/d`$ at $`z = 0`$.

This repository contains a computation for $`d = 6`$ (constant $`5/6`$), intended to show that the sharp value holds in
degree 6. It has three parts:
1. an equal-modulus reduction (`REDUCTION.md`);
2. a branch-and-bound cover of a compact 8-dimensional chart in rigorous floating-point ball arithmetic (`c/`,
   `runs/d6_v2/`);
3. an interval-arithmetic second-order certificate near the extremal configuration (`local/`).

The same code applied to $`d = 5`$ is included (`runs/d5_v2/`). A computation for $`d = 7`$ (constant $`6/7`$) with the same
three parts is described under [Degree 7](#degree-7).

## Normalisation

Take $`z = 0`$, $`P(0) = 0`$ and $`P'(0) = 1`$, with critical points $`b_1, \dots, b_n`$ ($`n = d - 1`$). The quantity to bound is

```math
F(B) = \min_i \lvert S_i\rvert, \qquad S_i = \frac{P(b_i)}{b_i} = \int_0^1 \prod_j \Bigl(1 - t\,\frac{b_i}{b_j}\Bigr)\,dt .
```

The chart: $`b_1 = 1`$ is a critical point of minimal modulus, $`u_j = 1/b_j`$ and $`\lvert u_j\rvert \le 1`$, reduced by
symmetry to $`\lvert u_2\rvert \ge \dots \ge \lvert u_n\rvert`$ and $`\mathrm{Im} u_2 \ge 0`$. The chart has real
dimension $`2(d-2) = 8`$. For $`i \ge 2`$,

```math
S_i = \frac{T_i}{u_i^{\,n-1}}, \qquad T_i = \int_0^1 (1-t)(u_i - t) \prod_{j \ne 1, i} (u_i - t\,u_j)\,dt ,
```

where $`T_i`$ is a polynomial. The configurations at which the bound is attained, and around which the local certificate is placed, are $`u = (\bar\omega^{a_2}, \dots, \bar\omega^{a_n})`$ with
$`\omega = e^{2\pi i/n}`$ and $`(a_j)`$ a permutation of $`1, \dots, n-1`$; there are 24 for $`d = 6`$. (The argument does not characterise maximisers whose moduli are not all equal.)

## Method (outline)

- **Reduction** (`REDUCTION.md`). Some point of the closure of the image of $`(S_1, \dots, S_n)`$ attains $`\sup F`$ with
  all $`\lvert S_i\rvert`$ equal. The argument follows Crane and Ng and uses convexity of amoeba complements; it does not
  assume that a maximiser exists. A finite cover of the closed chart by closed boxes then suffices, provided every
  box either lies in a small ball around an equality point, where the local certificate applies, or passes one of the
  following tests uniformly on the box. Here $`c = (d-1)/d`$.
  - **F:** some $`\lvert S_i\rvert \lt  c`$.
  - **E:** some $`\lvert S_i\rvert \ne \lvert S_j\rvert`$, so the box misses $`E = \{\lvert S_1\rvert = \dots = \lvert S_n\rvert\}`$.
  - **L:** $`\frac1n \sum_i \log\lvert S_i\rvert \lt  \log c`$.
- **Branch and bound** (`c/smale_bb_v2.c`).
  - Each $`T_i`$ is expanded exactly at the box centre, with coefficients as complex balls. This gives interval bounds
    and first-order affine models of $`\log\lvert S_i\rvert`$, from which the F, E and L tests are evaluated.
  - The start grid is $`4^8`$ boxes of half-width $`1/4`$. Boxes that pass no test are bisected.
  - A box is set aside only if it lies inside the closed Euclidean $`u`$-ball of radius $`0.05`$ around an equality point.
  - The arithmetic is binary64 round-to-nearest ball arithmetic with an explicit error term for every operation, and
    the correctly rounded logarithm of CORE-MATH (`third_party/core-math-log/`). The error analysis is
    `c/ERROR_ANALYSIS_v2.md`.
  - Each finished top-level task is written as one checksummed record, bound to a hash of the source and the
    configuration. `c/check_done.py` checks the records and the grid coverage independently.
- **Local certificate** (`local/LOCAL_CERT.md`). On $`E`$, within $`\lVert\varepsilon\rVert_2 \le 0.0527`$ of the
  equality point in the chart $`b_j = \omega^{j-1} e^{\varepsilon_j}`$, it shows
  $`\log F \le \log\frac56 - 0.00757\,\lVert\varepsilon\rVert_2^2`$. It uses Taylor models of degree 6 in arb ball
  arithmetic, and exact arithmetic in $`\mathbb{Q}(\omega)`$ for the zeroth- and first-order terms. The $`u`$-balls of
  radius $`0.05`$ map into $`\lVert\varepsilon\rVert_2 \le 0.05/0.95 = 1/19 \lt  0.0527`$.
- **Second local certificate** (`local2/`). A separate implementation, written from the specification
  `local2/SPEC.md` only, certifies $`L \le \log\frac56 - 0.0151\,\lVert x\rVert_2^2`$ on $`E`$ for $`\lVert x\rVert_2 \le 1/19`$.
  It uses no logarithms: it bounds $`\Phi = \lvert S_1/c\rvert^2 - 1`$ through $`F = \Phi + \sum_a \mu_a D_a`$, where
  $`D_a = \lvert S_{a+1}/c\rvert^2 - \lvert S_1/c\rvert^2`$ vanishes on $`E`$. Its hand-over radius is $`\log(20/19) \lt  1/19`$.

## Results

| | $`d = 5`$ | $`d = 6`$ |
|---|---|---|
| top-level tasks | 3 072 | 49 152 |
| boxes processed | 2 490 060 | 1 874 817 938 |
| leaves closed by F / E / L | 757 590 / 143 562 / 100 008 | 561 202 241 / 145 383 090 / 37 946 415 |
| leaves outside chart / symmetry / excluded ball | 37 156 / 205 334 / 2 916 | 18 661 249 / 173 649 477 / 591 073 |
| unresolved boxes | 0 | 0 |
| maximum subdivision depth | 47 | 71 |
| task CPU time | 7 s | 23 735 s |
| `c/check_done.py` | CERTIFICATE COMPLETE (`runs/d5_v2/CHECK.txt`) | CERTIFICATE COMPLETE (`runs/d6_v2/CHECK.txt`) |
| local certificate bound $`g(T)`$, $`T = 0.0527`$ | $`\le -0.02284`$ | $`\le -0.0075740986`$ |
| independent local certificate (`local2/`): $`\kappa`$ at radius $`T`$ | $`\kappa \gt  7/250`$ at $`T = 1/19`$ | $`\kappa \gt  0.0151`$ at $`T = 1/19`$; $`\kappa \gt  0.0013`$ at $`T = 1/8`$ |

Source sha256 `8ddcec1767e0b64b404843cc0e0d99684b6526ef9c6d34288129a89fe0b9487f` (`c/smale_bb_v2.c`). Binary
sha256 `e99fdb885004db53961c411065372595540137ca3f78b654b0da96019aa08723` (Apple clang 21.0.0, arm64; see
`runs/d6_v2/BUILD.txt`). `runs/d6_v2/d6.done` sha256
`0f8199fb3b360623e1ee7e493bfb530da7868483340f85222caaa96a2db0506b`.

## Independent check in arb

A second program, `c/arbcheck/arbcheck.c`, checks the $`d = 6`$ result in FLINT/arb ball arithmetic. It was written
from the specification `c/arbcheck/SPEC.md` and the mathematics only, independently of `c/smale_bb_v2.c` and of its
error analysis.

1. `c/export_tree.c` reruns the subdivision of every task with `c/smale_bb_v2.c` and writes the tree, one byte per
   node. Its per-task counts are identical to `runs/d6_v2/d6.done` on all 49 152 tasks
   (`runs/d6_arbcheck/export_vs_done.txt`).
2. `arbcheck` reads the same tasks file and the tree. For every leaf it verifies the leaf's claim in arb, by its own
   bounds: F, E, L, outside the chart, symmetry, or inside a closed Euclidean ball of radius $`1/20`$ around an
   equality point. It checks that each record is exactly one complete tree and that every task id occurs exactly
   once. A leaf that is not verified directly may be bisected further by the checker, and then every piece must be verified.

| | $`d = 5`$ | $`d = 6`$ |
|---|---|---|
| leaves | 1 246 566 | 937 433 545 |
| verified directly | 1 246 566 | 937 433 427 |
| verified after further bisection by the checker | 0 | 118 (240 sub-boxes in total) |
| failures / missing tasks | 0 / 0 | 0 / 0 |
| CPU time | 10 s | 12 151 s |

Logs: `runs/d5_arbcheck/arbcheck.log`, `runs/d6_arbcheck/arbcheck.log`; versions and hashes:
`runs/d6_arbcheck/BUILD.txt`. The $`d = 6`$ tree is attached to release v1.1 as `d6.canonical.tree.zst`: the records are
in increasing id order, and the file's sha256 equals the canonical digest printed by `c/tree_digest.py`,
`db22fef3393a3d208b0f20dc94e3ddedd92d9d4d724af602081a0e55bccfc823`. The compressed file is 381 024 434 bytes, with sha256
`b53da6959b7ce068722db2159e966b21792abdf81e30c1a957b188d82f494690`.

## Independent check of the formulas from first principles

The evaluator and the arb checker both take their formulas for $`S_i`$ from the same specification. `firstprinciples/`
checks those formulas, and the tree, against the original quantity. It computes $`V_i = P(b_i)/b_i`$ by building $`P`$
from its critical points, multiplying out $`P'`$ and integrating its coefficients. It was written without reading the
evaluator, the arb checker, its specification or `REDUCTION.md`. Details are in `firstprinciples/REPORT.md`.

- **Exact checks** (`derive.py`, sympy, $`d = 4, \dots, 7`$):
  - the formulas for $`S_i`$ equal $`V_i`$;
  - the scaling, permutation and conjugation symmetries used for the chart;
  - $`V_i = (d-1)/d`$ at every equality point;
  - the hand-over bound $`\lVert\varepsilon\rVert_2 \le -\log(1-r)`$ for the local certificates.
- **Trees:** every $`d = 5`$ and $`d = 6`$ record parses as exactly one complete tree. Every outside, symmetry and
  excluded leaf satisfies its claim, checked exactly, with 0 violations. Excluded leaves were checked against the
  exact ball of radius $`1/20`$.
- **Sampling of F, E and L leaves:** the true $`V_i`$ were evaluated at corners, centres and random points.
  - $`d = 5`$: all leaves.
  - $`d = 6`$: 2.19 M leaves (423 M points), including every leaf at depth $`\ge 66`$.
  - Result: 0 violations. The smallest margins (F/E/L) are $`1.3 \cdot 10^{-6}`$, $`1.1 \cdot 10^{-5}`$ and $`6.5 \cdot 10^{-5}`$.

This is a falsification test, not a proof: the sampling uses floating point, with a 50-digit recheck near thresholds.

## Version 3 of the evaluator

`c/smale_bb_v3.c` is `c/smale_bb_v2.c` with one change to the mathematics, A9. For $`i \ge 2`$ it adds a second
enclosure and affine model of $`S_i`$, written in $`w = 1/u_i`$:

```math
S_i = \int_0^1 (1-t)\,(1 - t w) \prod_{j \ne 1,i} (1 - t\,u_j\,w)\,dt .
```

This avoids the factor $`u_i^{\,n-1}`$ of $`S_i = T_i/u_i^{\,n-1}`$, whose relative variation over a box made v2's models invalid on large
parts of the domain. For each $`i`$ the evaluator takes whichever valid bound is better. It also adds A10, an option
that splits one run over several machines; `c/merge_done.py` merges the parts.
- **Error analysis:** `c/ERROR_ANALYSIS_v3.md`, an addendum to `c/ERROR_ANALYSIS_v2.md`.
- **Independent arb check:** `c/arbcheck/arbcheck2.c` adds the same form, written from `c/arbcheck/SPEC.md` and
  `c/arbcheck/SPEC_W.md` only.

| | $`d = 5`$ | $`d = 6`$ |
|---|---|---|
| boxes, v2 | 2 490 060 | 1 874 817 938 |
| boxes, v3 | 489 000 | 126 610 620 |
| `c/check_done.py` (v3 run) | CERTIFICATE COMPLETE | CERTIFICATE COMPLETE |
| `arbcheck2` on the v3 tree: leaves / refined / failures | 246 036 / 0 / 0 | 63 329 886 / 22 / 0 |

Records: `runs/d5_v3/`, `runs/d6_v3/`, `runs/d5_v3_arbcheck2/`, `runs/d6_v3_arbcheck2/`.

Further checks:
- `c/regress/models_v3_check.py` compares every bound and model printed by v3's `models` mode with values computed
  from first principles, at random points of random boxes for $`d = 5, 6, 7`$. There were 0 violations.
- On the earlier tree, `arbcheck2` gives the same result as `arbcheck`.
- `firstprinciples/sample_tree.py` on the v3 trees: every F/E/L leaf for $`d = 5`$, and 1 337 738 leaves (356 M points) for
  $`d = 6`$, including every leaf at depth $`\ge 67`$. There were 0 violations (`firstprinciples/v3/`).
- v3 is intended for $`d = 7`$ and is not needed for the $`d = 6`$ result above. The $`d = 6`$ and $`d = 5`$ runs with v3 are
  a second cover with a different model; v3 shares most of its code with v2.

## Degree 6: a sum-of-squares certificate by Fischetti

M. Fischetti (doi:10.5281/zenodo.24988335, December 2026) gives a different and much shorter certificate for $`5/6`$ in degree 6.
It is one exact identity: a positively weighted sum of the $`25/36 - \lvert S_j\rvert^2`$ equals a sum of squares with integer
coefficients. It also gives uniqueness, which this repository does not claim: equality holds only for $`z + a_6 z^6`$. Its author labels it an
unverified AI-generated preprint.

We checked the certificate with separate code, `related/fischetti_d6/check_d6_sos.py`, in exact arithmetic. The code uses the
data of the published verifier, but does not run it. It derives $`S_j`$ from $`P`$ and finds:
- all 30 Gram matrices are positive definite (exact leading minors);
- the identity holds in all 44 100 coefficients;
- the forms needed for uniqueness lie in the span of the squares;
- five deliberately altered inputs are all rejected.

With the short deduction in that preprint, this gives the sharp bound and uniqueness in degree 6 without the
branch-and-bound computation described here. The checker was written by an AI model and has not been reviewed. We did not check
the preprint's Lean files.

```sh
# verify_smale_d6_sos.py: from the Zenodo record above (sha256 b277bd95a1edbfea67315abf0f18c6dd0acd7f07ba2adb55697fe17805ec3648)
python3 related/fischetti_d6/extract.py verify_smale_d6_sos.py      # writes cert.json; does not execute the script
for part in A B C; do python3 related/fischetti_d6/check_d6_sos.py cert.json $part; done    # a few minutes; python-flint
```

## Degree 7

Status: a computer-checked warrant for the sharp constant $`6/7`$, of the same kind as for $`d = 6`$; the note at the top
applies. The branch-and-bound computation is complete, and so is its independent re-check in arb: the subdivision tree
of every one of the 786 432 tasks passed, with each result bound to its inputs. No human has checked the reduction or
the checker.

Context (results of others, not verified here). Let $`K(d)`$ be the supremum of $`F`$ in degree $`d`$. Jatar and Ng
(arXiv:2610.21472) give polynomials of arbitrarily large degree with $`F \gt  1.1018`$, and Adamczewski and Colbrook
(arXiv:2610.36158) give polynomials with $`F \gt  1`$ in every sufficiently large degree. Goel (arXiv:2611.17373) states that
$`K(d) \to 4`$. Charalambides (doi:10.5281/zenodo.24583653) states that $`K(d) \gt  1`$ for every $`d \ge 1231`$, and gives the upper
bounds $`K(6) \le 17/20`$, $`K(7) \le 19/20`$ and $`K(8), K(9) \le 1`$, which are weaker than the sharp values in degrees 6 and 7 and
consistent with them. If these results hold, the sharp value $`(d-1)/d`$ fails in every degree $`d \ge 1231`$. In which degree it
first fails is open; exact values in small degrees bound it from below.

The run used `c/smale_bb_v3.c` with exclusion radius $`1/20`$ on a grid with $`s = 4`$ (configuration hash
`99d28276d6254bda`). It was split by task id over three machines, labelled A, B and C. `c/run_tree_v3.c` writes the
subdivision tree during the run, with the same configuration and records.
The run used `c/run_tree_v3.c` with sha256 `58b62e6c…46c0`, as recorded in the build records. The file published
here adds two input checks found in review: the task half-width must be $`1/s`$, and the exit status is non-zero if any
box is unresolved. The per-box logic is unchanged, and the run's tasks file is the canonical grid (`check_done.py`).

| | $`d = 7`$ |
|---|---|
| tasks (top boxes) | 786 432 (plus 262 144 discarded exactly: $`\mathrm{Im}\, u_2 \lt  0`$) |
| boxes | 40 849 156 240 (F 8 566 172 688, E 4 931 592 776, L 2 645 334 670, outside 466 865 793, symmetry 3 785 040 747, excluded 29 964 662) |
| unresolved boxes | 0 |
| maximum depth | 94 |
| CPU time | about 1 574 CPU-hours |
| `c/check_done.py` on the merged records | CERTIFICATE COMPLETE (bookkeeping: every task once, configuration and source bound, exact grid, 0 unresolved) |
| independent re-check in arb (`arbcheck2`) | PASS: 786 432 of 786 432 tasks, 40 849 156 240 nodes, 0 failures, 0 unresolved; 4 449 leaves proved only after refinement |
| `c/cover_check2.py` | COVER COMPLETE (`runs/d7/verify/COVER.txt`) |

Records: `runs/d7/` holds the merged checkpoint `d7.done.zst`, the tasks `d7.tasks.zst`, their hashes `SHA256.txt`, and
the check output `CHECK.txt`. Per machine, `runs/d7/{A,B,C}/` holds the build records of the run binaries and of the
checker, and a floating-point environment probe (`c/fpenv_probe.c`: round to nearest, no flush to zero, gradual
underflow).

The local certificate for $`d = 7`$ is `local2/run_d7_T1_19.log`. It certifies $`L(x) \le \log(6/7) - \tfrac{33}{2500}\lVert x\rVert_2^2`$ on
$`E`$ for $`\lVert x\rVert_2 \le 1/19`$, and $`\log(20/19) \le 1/19`$ covers the hand-over for $`r = 1/20`$. The Jacobian rank check
gives 5 for $`d = 7`$.

**Independent check.** A first pass of `arbcheck2` over every leaf reported no failures. A review then found that its
saved results were not bound to the exact bytes and task boxes checked: an earlier result could be reused for another
tree. It is therefore not used. The re-check (completed 2026-11-06) used `c/verify_chunks.py` on 22 chunks. Each chunk's result is a receipt
bound to the sha256 of the chunk, the canonical tasks file, the checker binary and the arguments, and nothing is
reused unless all of these match. `c/cover_check2.py` then runs `c/check_done.py` on the same tasks file and requires
receipts that are disjoint and cover all 786 432 tasks, with node counts equal to the run records and each stream
equal to its expected sha256. `c/regress/nc_verify_chain.sh` tests that this chain rejects damaged or wrong input
(31 controls, all behaving as expected: `runs/regress_v3/`). The canonical record digest of the verified trees is
`fd7e760053b5a1fb7141025f04fd16473412e4a9115934a34a18b8e23685c285`.

**First-principles sampling (sanity check, not part of the certificate).** `firstprinciples/sample_tree.py` on the
verified $`d = 7`$ trees: every record parses as one complete tree, every outside, symmetry and excluded leaf satisfies
its claim, and 4 345 378 F/E/L leaves (1.12 G points, including every leaf at depth $`\ge 93`$) show 0 violations of
their claims, with $`V_i`$ computed from $`P`$ itself. Details in `firstprinciples/REPORT.md`.

Records of the re-check: `runs/d7/verify/` holds, per stream, the chunk receipts, the stream receipt and the ids files
(`LABEL.NNNN.ids.zst`, one line `id nodes record_sha256` per tree record), and `streams.txt` with the expected stream
hashes. The labels name the run parts: `mac` is machine A; `erun`, `erun3` are machine B; `orun1`, `orun2a`, `orun2b`
are machine C, and `runmode` holds the trees of tasks finished before the tree output existed, exported afterwards
with `c/export_tree_v3.c`. To check the published receipts (minutes):

```sh
zstd -d runs/d7/d7.done.zst runs/d7/d7.tasks.zst
python3 c/cover_check2.py runs/d7/d7 97b6e0fd33985264cee880acfdb589c1a383676e6719cd7d3d002b2dc985c339 \
  99d28276d6254bda runs/d7/verify/streams.txt runs/d7/verify
```

**Trees.** The trees are attached to release v1.4 (zstd; sha256 in `runs/d7/TREES.txt`). A stream is the
decompressed concatenation of its files, in this order:

| label | files |
|---|---|
| `mac` | `A_tree.zst` |
| `erun` | `B_part1_tree.zst` |
| `erun3` | `B_part2_tree.zst` |
| `runmode` | `runmode_export_tree.zst` |
| `orun2b` | `C_part2_tree_seg2.zst` |
| `orun2a` | `C_part2_tree_seg1.part1.zst`, `C_part2_tree_seg1.part2.zst` |
| `orun1` | `C_part1_tree.part1.zst`, `C_part1_tree.part2.zst` |

To re-check one stream with your own build of `arbcheck2` (about 40 GB decompressed in all; roughly 2 000 CPU-hours
for all seven):

```sh
cat B_part1_tree.zst | zstd -dc | python3 c/verify_chunks.py erun runs/d7/d7.tasks \
  a756c56ae95b802f9d5a3374ac82261a3514deb94fc74d29a506d114f6fa2d41 99d28276d6254bda c/arbcheck/arbcheck2 \
  "$(sha256sum c/arbcheck/arbcheck2 | cut -d' ' -f1)" 8 2000000000 \
  596952e3d457559457d5b02ecb19bc8c90c8b8e159295bc42578c5704939ba27 work/erun 7
python3 c/cover_check2.py runs/d7/d7 "$(sha256sum c/arbcheck/arbcheck2 | cut -d' ' -f1)" 99d28276d6254bda \
  runs/d7/verify/streams.txt work
```

The second command reports COVER COMPLETE only once all seven streams are in `work/`.

**Regenerating the trees.** The trees are not archived on Zenodo; the release v1.4 assets are the only published copy.
They can be regenerated from the repository, in about 1 600 CPU-hours and with about 41 GB of disk for the output:

```sh
cc -O2 -ffp-contract=off -fno-fast-math -std=gnu11 -DSRC_SHA256_RAW=$(shasum -a 256 c/smale_bb_v3.c | cut -d' ' -f1) -Ic -Ithird_party/core-math-log -o OUT3/export_tree_v3 c/export_tree_v3.c third_party/core-math-log/log.c -lpthread -lm
OUT3/export_tree_v3 7 0.05 runs/d7/d7.tasks OUT3/d7 NTHREADS
python3 c/regress/cmp_export_counts.py OUT3/d7.counts runs/d7/d7.done
python3 c/tree_digest.py --records OUT3/d7.tree
```

The exporter writes one record per task, in the order the tasks finish, into a single file. Its sha256 is therefore
not comparable with the file and stream sha256 values in `runs/d7/TREES.txt`, which identify the published files. A
regenerated tree is compared instead in two ways:
- the per-task counts with the run record (third command, exit status 0 iff they agree for every task);
- the canonical record digest printed by the last command with
  `fd7e760053b5a1fb7141025f04fd16473412e4a9115934a34a18b8e23685c285`, the digest of the verified trees. It does not
  depend on the order of the records or on how they are split into files; for the nine published files, concatenated
  in the order of `runs/d7/TREES.txt` (`cat A_tree.zst B_part1_tree.zst … | zstd -dc | python3 c/tree_digest.py
  --records -`), it prints that digest. Checked on the `runmode` stream: the digest of its 17 991 records equals the one computed
  from `runs/d7/verify/runmode/runmode.0000.ids.zst`.

Equal records are expected because the evaluator is deterministic (correctly rounded `log`, no floating-point
contraction), but a full regeneration of the $`d = 7`$ trees has not been done.

## Figures

Regenerate with `python3 figures/make_figures.py` (matplotlib).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/outcomes_dark.svg">
  <img alt="d = 6: leaf boxes by outcome (F, E, L tests, symmetry, outside chart, excluded ball, unresolved)" src="figures/outcomes_light.svg">
</picture>

Leaf boxes of the $`d = 6`$ subdivision by the test or rule that closed them (`runs/d6_v2/d6.done`).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/tasks_dark.svg">
  <img alt="Histograms of the number of boxes processed per top-level task, d = 5 and d = 6" src="figures/tasks_light.svg">
</picture>

Boxes processed per top-level task, for $`d = 5`$ and $`d = 6`$.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/distance_dark.svg">
  <img alt="d = 6: boxes processed per task against the distance of the task centre to the nearest equality point" src="figures/distance_light.svg">
</picture>

$`d = 6`$: boxes processed per task, against the distance from the task centre to the nearest equality point
(`runs/d6_v2/d6.done`, `runs/d6_v2/d6.tasks`).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/local_dark.svg">
  <img alt="Deficit (log c − log F)/|x|^2 on E near the equality point: numerical samples and certified lower bounds" src="figures/local_light.svg">
</picture>

$`(\log c - \log F)/\lVert x\rVert^2`$ on $`E`$ near the equality point ($`d = 6`$). The dots are float64 samples (`runs/e_profile_d6.tsv`),
and the line is their minimum at each radius.
Each segment is a certified lower bound, valid for $`\lVert x\rVert \le T`$ (`runs/local_cert_v3_d6_T*.log`). The dashed line marks
the radius that the excluded balls map into.

## Contents

| path | content |
|---|---|
| `REDUCTION.md` | equal-modulus reduction (Proposition R) and the form in which the computation uses it |
| `c/smale_bb_v2.c` | branch-and-bound evaluator (its sha256 is bound into every run record) |
| `c/build_v2.sh` | build command; writes `BUILD.txt` (compiler, hashes, fused-multiply-add scan) |
| `c/ERROR_ANALYSIS_v2.md` | per-operation floating-point error analysis of the evaluator |
| `c/check_done.py` | independent completion checker (exact-rational grid, records, configuration) |
| `c/progress.py` | progress of a running job |
| `c/regress/` | task replay, equality-point certification (arb), primitive checks, targeted regression |
| `third_party/core-math-log/` | CORE-MATH correctly rounded log (MIT licence, upstream commit in `UPSTREAM_COMMIT`) |
| `runs/d6_v2/`, `runs/d5_v2/` | build records, task lists, per-task records (`*.done`), unresolved lists (empty), checker output |
| `c/arbcheck/` | independent FLINT/arb checker of the subdivision tree (`SPEC.md`, `arbcheck.c`, `Makefile`, `README.md`) |
| `c/export_tree.c`, `c/tree_digest.py` | writes the subdivision tree of a run; canonical digest of a tree file |
| `runs/d6_arbcheck/`, `runs/d5_arbcheck/` | arb check logs, versions and hashes; export versus run records |
| `c/smale_bb_v3.c`, `c/build_v3.sh`, `c/export_tree_v3.c`, `c/ERROR_ANALYSIS_v3.md`, `c/merge_done.py` | version 3 of the evaluator (w-form models), build, tree export, error-analysis addendum, merging of partial runs |
| `c/arbcheck/arbcheck2.c`, `SPEC_W.md`, `README2.md` | the arb checker with the w-form |
| `runs/d5_v3/`, `runs/d6_v3/`, `runs/d*_v3_arbcheck2/` | v3 run records and their arb checks |
| `firstprinciples/` | independent first-principles check of the formulas, symmetries, equality points and hand-over (exact), and of the trees against $`V_i`$ computed from $`P`$ (sampling) |
| `related/fischetti_d6/` | exact check of Fischetti's degree 6 sum-of-squares certificate: data extraction, checker, log |
| `c/run_tree_v3.c`, `c/verify_chunks.py`, `c/cover_check2.py`, `c/fpenv_probe.c`, `runs/d7/` | $`d = 7`$: run driver writing the tree, input-bound chunk verification, cover check, floating-point probe, merged run records, receipts of the re-check (`runs/d7/verify/`) |
| `c/regress/nc_verify_chain.sh`, `c/regress/nc_tools.py`, `runs/regress_v3/` | negative controls of the verification chain and their log |
| `local2/` | a second local certificate, implemented from its specification (`SPEC.md`) only: statement, method, code, run logs. The code also runs for $`d = 5`$ and $`d = 7`$ (`run_d5_T1_19.log`, `run_d7.sh`); for $`d = 7`$ it is a component of a possible later computation, not a result for $`d = 7`$ |
| `local/` | local certificate (`local_cert.py`, `exact_facts.py`, `LOCAL_CERT.md`), Jacobian rank check, numerical checks |
| `runs/local_cert_v3_*.log` | local certificate outputs |
| `runs/e_profile_d6.tsv` | numerical samples on $`E`$ (figure data) |
| `runs/regress_v2/` | outputs of the regression scripts |
| `src/smale.py` | float64 evaluation of $`S_i`$ (used by the numerical checks) |
| `figures/` | figures and the script that makes them |
| `MANIFEST.sha256` | sha256 of every file |

## Reproduce

Requirements: a C compiler; Python 3 with `mpmath`, `numpy`, `sympy`, `python-flint` (arb) and `matplotlib`.
Versions used: Apple clang 21.0.0 on macOS arm64 (Apple M5), Python 3.9.6, python-flint 0.6.0, mpmath 1.3.0,
numpy 1.26.4, sympy 1.14.0, matplotlib 3.9.4.
Also run on Linux (Ubuntu 24.04, aarch64): GCC 13.3, FLINT 3.0.1 from the distribution, Python 3.12.3, python-flint
0.9.0, mpmath 1.3.0, numpy 2.5.3, sympy 1.14.0. Every step below passed except the ones not run there (the full
$`d = 6`$ rerun, and the $`d = 6`$ tree export and arb check); instead the $`d = 5`$ tree was exported, compared and checked in
arb (PASS). With python-flint 0.9.0, `local/local_cert.py` certifies both radii; its printed bounds differ from the logs
of 0.6.0 from the 9th significant digit on (different ball radii).
On Linux build the arb checker with `make FLINT_PREFIX=/usr`.

```sh
# build (writes OUT/smale_bb_v2.bin and OUT/BUILD.txt)
c/build_v2.sh OUT

# check the published run: records, configuration, source hash, exact grid coverage
python3 c/check_done.py runs/d6_v2/d6 --build runs/d6_v2/BUILD.txt
python3 c/check_done.py runs/d5_v2/d5 --build runs/d5_v2/BUILD.txt
# with an identical toolchain the binary hash also matches: add --bin OUT/smale_bb_v2.bin

# recompute a random sample of d=6 tasks and compare with the records (add task ids to include specific ones)
python3 c/regress/replay_tasks.py OUT/smale_bb_v2.bin runs/d6_v2/d6 50

# full rerun (about 24 000 CPU-seconds for d = 6; resumable), then check
OUT/smale_bb_v2.bin run 6 0.05 4 3 OUT/d6 2 1
python3 c/check_done.py OUT/d6 --build OUT/BUILD.txt --bin OUT/smale_bb_v2.bin

# equality points (certified in arb), primitives, targeted regression
python3 c/regress/eqpoints_v2.py OUT/smale_bb_v2.bin
cc -O2 -ffp-contract=off -DSRC_SHA256_RAW=0 -Ithird_party/core-math-log -o OUT/prim_test c/regress/prim_test_v2.c third_party/core-math-log/log.c -lpthread -lm
OUT/prim_test | python3 c/regress/prim_check_v2.py
python3 c/regress/regress_v2.py OUT/smale_bb_v2.bin runs/d5_v2/d5 OUT/regress

# independent arb check (needs FLINT >= 3.0; on Linux: make FLINT_PREFIX=/usr): export the tree (about 7 CPU-hours for d = 6), check it (about 3.4 CPU-hours)
(cd c/arbcheck && make)
cc -O2 -ffp-contract=off -fno-fast-math -std=gnu11 -DSRC_SHA256_RAW=$(shasum -a 256 c/smale_bb_v2.c | cut -d' ' -f1) -Ic -Ithird_party/core-math-log -o OUT/export_tree c/export_tree.c third_party/core-math-log/log.c -lpthread -lm
OUT/export_tree 6 0.05 runs/d6_v2/d6.tasks OUT/d6 3
python3 c/regress/cmp_export_counts.py OUT/d6.counts runs/d6_v2/d6.done   # runs/d6_arbcheck/export_vs_done.txt
python3 c/tree_digest.py OUT/d6.tree                     # compare with runs/d6_arbcheck/BUILD.txt
c/arbcheck/arbcheck -t 3 --quiet 6 runs/d6_v2/d6.tasks OUT/d6.tree
# or check the released tree directly: zstd -d d6.canonical.tree.zst, then run arbcheck on d6.canonical.tree

# version 3: build, run d = 6 (about 4300 CPU-seconds), check; export the tree and check it with arbcheck2
c/build_v3.sh OUT3
OUT3/smale_bb_v3.bin run 6 0.05 4 3 OUT3/d6 2 1
python3 c/check_done.py OUT3/d6 --build OUT3/BUILD.txt --bin OUT3/smale_bb_v3.bin
python3 c/regress/models_v3_check.py OUT3/smale_bb_v3.bin 7 4000
cc -O2 -ffp-contract=off -fno-fast-math -std=gnu11 -DSRC_SHA256_RAW=$(shasum -a 256 c/smale_bb_v3.c | cut -d' ' -f1) -Ic -Ithird_party/core-math-log -o OUT3/export_tree_v3 c/export_tree_v3.c third_party/core-math-log/log.c -lpthread -lm
OUT3/export_tree_v3 6 0.05 runs/d6_v3/d6.tasks OUT3/d6tree 3
(cd c/arbcheck && make arbcheck2) && c/arbcheck/arbcheck2 -t 3 --quiet 6 runs/d6_v3/d6.tasks OUT3/d6tree.tree

# local certificate (about 1 minute each), exact facts, Jacobian rank
python3 local/local_cert.py 6 0.0527
python3 local/local_cert.py 5 0.0527
bash local2/run_all.sh                                  # second local certificate, about 15 s; writes local2/run_T1_19.log
python3 local/exact_facts.py 4 5 6 7
python3 local/rank_check.py 6

# figures
python3 figures/make_figures.py
```

## Assumptions

The arithmetic argument (`c/ERROR_ANALYSIS_v2.md` §A.1) assumes:
- IEEE-754 binary64 operations, correctly rounded to nearest with gradual underflow;
- a compiler that neither contracts nor reassociates floating-point expressions;
- correct rounding of the compiled CORE-MATH `cr_log`.

The local certificate assumes the correctness of arb (python-flint).

## References

- S. Smale, The fundamental theorem of algebra and complexity theory, Bull. Amer. Math. Soc. 4 (1981) 1–36.
- D. Tischler, Critical points and values of complex polynomials, J. Complexity 5 (1989) 438–456.
- E. Crane, Topics in conformal geometry and dynamics, PhD thesis, Cambridge, 2003 (degree 2004).
- E. Crane, Extremal polynomials in Smale's mean value conjecture, Comput. Methods Funct. Theory 6 (2006) 145–163.
- E. Crane, A bound for Smale's mean value conjecture for complex polynomials, Bull. London Math. Soc. 39 (2007)
  781–791.
- A. Conte, E. Fujikawa, N. Lakic, Smale's mean value conjecture and the coefficients of univalent functions,
  Proc. Amer. Math. Soc. 135 (2007) 3295–3300.
- T. W. Ng, Smale's mean value conjecture and related problems, slides, workshop "Hausdorff Geometry of Polynomials and
  Polynomial Sequences", Institut Mittag-Leffler, 2018, https://staff.math.su.se/shapiro/IMLConference/Ng.pdf.
- B. Sendov, P. Marinov, On the mean value conjectures of Smale and Tischler, East J. Approx. 12 (2006) 353–366.
- B. Sendov, P. Marinov, Verification of Smale's mean value conjecture for $`n \le 10`$, C. R. Acad. Bulgare Sci. 60
  (2007) 1151–1156 (numerical).
- Z. Liu, Smale's mean value conjecture in degree six: certified enclosures and a cancellation obstruction,
  preprint, Zenodo, 2026, doi:10.5281/zenodo.22390113 (record created 2026-09-05; the record's publication-date field
  reads 2023-02-05).
- A. Jatar, T. W. Ng, Smale's mean value conjecture and its dual conjecture for complex polynomials,
  arXiv:2608.27047 (2026).
- T. Adamczewski, https://github.com/tadamcz/mean-value-problem (2026): Lean formalisation of a claimed disproof of the
  conjecture with $`K = 1`$ in very large degree; machine-checked, not human-reviewed; not examined here.
- A. Jatar, T. W. Ng, Smale's mean value constant and admissible univalent Blaschke pairs, arXiv:2610.21472 (2026).
- T. Adamczewski, M. J. Colbrook, From boundary geometry to counterexamples in Smale's mean value problem,
  arXiv:2610.36158 (2026).
- D. Goel, Smale's mean value constant (1981) equals 4, arXiv:2611.17373 (2026).
- S. Charalambides, Sharp two-sided bounds on the first counterexample degree to Smale's mean value conjecture: proof for
  degrees up to 9 and explicit constructions for all degrees ≥ 1,231, Zenodo, 2026, doi:10.5281/zenodo.24583653.
- M. Fischetti, A proof of Smale's mean value conjecture and extremal uniqueness for degree-six polynomials, Zenodo, 2026,
  doi:10.5281/zenodo.24988335.
- I. M. Gelfand, M. M. Kapranov, A. V. Zelevinsky, Discriminants, resultants, and multidimensional determinants,
  Birkhäuser, 1994.
- M. Forsberg, M. Passare, A. Tsikh, Laurent determinants and arrangements of hyperplane amoebas, Adv. Math. 151
  (2000) 45–70.
- A. Sibidanov, P. Zimmermann, S. Glondu, The CORE-MATH project, ARITH 2022.

## Licence

Apache License 2.0 (`LICENSE`) for the whole repository: code, certificates, data and text. Not covered:
`third_party/core-math-log/`, which is the CORE-MATH correctly rounded logarithm under its own MIT licence
(`third_party/core-math-log/LICENSE`).
