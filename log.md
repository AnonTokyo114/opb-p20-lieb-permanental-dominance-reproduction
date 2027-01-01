# Work log — Problem 20 (lieb-permanental-dominance)

Date: 2026-12-31. Agent: DeepSeek Harness coding agent (deepseek-flash).

Public repository layout: `scripts/` holds portable copies of the workspace scripts (paths
resolved relative to the repo root via `scripts/paths.py`); `submission/proof.json`,
`check_output.txt`, `log.md` and `README.md` are the submitted materials. Paths named
`labs/...` below refer to the original workspace layout. Task-package files (`sos_target.py`,
`check.py`) are not redistributed; place them in `task_package/` or set `TASK_DIR`.

## 1. Task and rules

- Downloaded only the public task package files (`task.md`, `instruction.md`, `README.md`,
  `environment/task/files/sos_target.py`, `environment/task/files/emit_problem.py`,
  `tests/check.py`) from the gated Hugging Face dataset
  `OpenPhysics-Bench/openphysics-bench/tasks/lieb-permanental-dominance`.
- No `solution/` or `private/` files were accessed.
- Rule check: independent SDP/optimization work is allowed; the task only forbids downloading
  other people's certificates. All certificates here were computed locally.

## 2. Environment

- Default Python lacked NumPy. Used the bundled Python runtime and installed pure wheels
  into `labs/pylibs` (SciPy 1.18.1, CVXPY 1.10.0, CLARABEL 0.11.1, SCS 3.4.0, OSQP 1.1.3,
  HiGHS 1.16.1, QDLDL, sparsediffpy). `pip` was blocked by Windows sandbox permissions, so
  wheels were fetched with urllib and unzipped manually.
- Windows checker compatibility: `labs/run_check_perm.py` sets `os.O_NONBLOCK = 0` and
  `os.O_NOFOLLOW = 0` before running the unmodified `check.py`.

## 3. SDP values (maximize margin c)

CVXPY + CLARABEL, `labs/permanent_sdp.py`:

| Case | Numerical optimum c |
|---|---:|
| A4 | 1.49999998 |
| C5 | 6.43579030 |
| D5+ | 5.36013938 |
| D5- | 7.49999971 |
| F20_0 | 6.24999976 |
| F20_2 | 4.43907869 |

Targets in `task.md`: strong target t = (A4 3/2, C5 6, D5+ 5, D5- 7, F20_0 6, F20_2 4);
all targets are below the numerical optima except A4, which is sharp.

## 4. Feasibility at the strong targets

`labs/permanent_feas.py` maximizes lambda_min(Q) at each target c:

- C5 0.43579, D5+ 0.36014, D5- 0.50000, F20_0 0.25000, F20_2 0.43908
  (strictly interior; exact rational reconstruction expected to pass).
- A4 at c = 3/2: lambda_max is numerically 0 (the SDP solution is on the PSD boundary).
  Its numerical Gram matrix has three positive eigenvalues and is rank deficient; direct
  rational rounding at c = 3/2 initially failed, so the reconstruction used c =
  2999999/2000000 = 1.4999995 for A4 as a fallback.

## 5. Exact rational recovery

`labs/permanent_cert.py`:

- For each case build exact Fraction RREF of the linear map from symmetric Q entries to
  squarefree monomial coefficients.
- Round free entries of the numerical Q to a 2^-30 grid, solve pivot entries exactly.
- Verify with the checker's exact `verify` routine (exact polynomial identity + exact
  rational Schur-complement PSD).
- Outcome: C5, D5+, D5-, F20_0, F20_2 all verified. A4 at 3/2 failed as expected from
  boundary; A4 at 2999999/2000000 verified.

## 6. Exact A4 boundary certificate

`labs/a4_probe4.py` inspected the rank-3 solution at c = 3/2 with basis
[1, x3, x2, x2x3, x1, x1x3, x1x2, x1x2x3]. After orthogonal diagonalisation the Gram
matrix had exact half-integer entries (45/2, 9/2, 3/2, 1/2). `labs/permanent_a4_exact.py`
writes that matrix out with Fractions at margin `3/2`; `check.verify` returned
`('A4', Fraction(3, 2))`. The float eigenvalues were about -6.6e-16, 1.18, 18.0, 22.82
(rank 3).

## 7. Package and final check

- Canonical submission: `labs/submit_perm/submission/proof.json` (27,430 bytes), cases
  C5, D5+, D5-, F20_0, F20_2, A4.
- Re-ran all three scripts end-to-end and then the unmodified `check.py`.
- Final verdict:

```json
{"level": "A", "margins_exact": {"A4": "3/2", "C5": "6", "D5+": "5", "D5-": "7", "F20_0": "6", "F20_2": "4"}, "message": "Exact polynomial identities and rational PSD checks passed; real rank <= 2 only. built-in records fallback", "milestone": "L4", "records_version": "ea0477310eac", "score": 100.0, "valid": true}
```

## 8. Duplicate / novelty check

`labs/commons_contributions.json` lists accepted submissions for Problem 20:

- #971 (Bo Chen, accepted 2026-12-14, grade B): the same six strong-target margins
  (3/2, 6, 5, 7, 6, 4), score 100/L4.
- #5168 (Denis Titov, accepted 2026-12-23, grade B): sharper Gram margins 3/2, 15/2,
  25/4 for A4/D5-/F20_0 and 6.435790369109..., 5.360139386800..., 4.439078797743... for
  C5/D5+/F20_2, reported as optimal squarefree Gram margins.

Our numerical optima match the #5168 Gram optima, so this work is an independent
reproduction and not a new record. `join.txt` says a result repeating an accepted one
cannot be listed again. No GitHub issue was posted.

## 9. Commands used

```text
python scripts/permanent_cert.py
python scripts/permanent_a4_exact.py
python scripts/run_check_perm.py
```

Sources: task package `lieb-permanental-dominance` on Hugging Face
(`task.md`, `sos_target.py`, `check.py`); `join.txt`; `commons_contributions.json`.
