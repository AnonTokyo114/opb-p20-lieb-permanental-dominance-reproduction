# Problem 20 — exact rational SOS certificates for real rank-two permanental dominance

OpenPhysics-Bench / Physics Commons Problem 20 (`lieb-permanental-dominance`).

## Result

The file `submission/proof.json` contains exact rational symmetric positive-semidefinite Gram
matrices proving, for the six fixed subgroup/character cases and every real symmetric
positive-semidefinite matrix $A$ of rank at most 2,

$$\operatorname{per}(A) - d^H_\chi(A) \ge c \prod_i A_{ii}$$

with the exact margins

| Case | Exact margin $c$ | Gram size | Float min eigenvalue |
|---|---:|---:|---:|
| A4 | 3/2 | 8x8 | 0 (exact rank 3, rational PSD) |
| C5 | 6 | 16x16 | 0.4358 |
| D5+ | 5 | 16x16 | 0.3601 |
| D5- | 7 | 16x16 | 0.5000 |
| F20_0 | 6 | 16x16 | 0.2500 |
| F20_2 | 4 | 16x16 | 0.4391 |

Official checker verdict (task-provided `tests/check.py`, `records_version`
`ea0477310eac`, Windows local run used the built-in records fallback):

```json
{"level": "A", "margins_exact": {"A4": "3/2", "C5": "6", "D5+": "5", "D5-": "7", "F20_0": "6", "F20_2": "4"}, "message": "Exact polynomial identities and rational PSD checks passed; real rank <= 2 only. built-in records fallback", "milestone": "L4", "records_version": "ea0477310eac", "score": 100.0, "valid": true}
```

Scope: only the six-case real rank-at-most-two problem; no claim about the unrestricted
permanental-dominance conjecture. This package is an independent computation from the
public task statement only; no `solution/` or `private/` files were downloaded.

## Relation to already accepted results (read before submitting)

As of 2026-12-31 the Physics Commons accepted-results data lists:

- issue #971 (Bo Chen, accepted 2026-12-14, grade B): all six strong-target margins,
  exactly the same margins as this package;
- issue #5168 (Denis Titov, accepted 2026-12-23, grade B): sharper Gram margins
  (3/2 for A4, 15/2 for D5-, 25/4 for F20_0, and about 6.435790369109, 5.360139386800,
  4.439078797743 for C5, D5+, F20_2), reported as the optimal squarefree Gram margins.

Our numerical SDP optima for C5, D5+, F20_2 are 6.4357903, 5.36013938, 4.43907869, which
match the latter Gram optima. Therefore this package is an independent reproduction of
known/saturated results, not a new record. `join.txt` says a result that repeats an accepted
one cannot be listed again. Do not post it as a new solution without checking with the
maintainers or unless you have a reason to submit a reproduction.

## Method

1. Use the task's `sos_target.target(case, margin)` polynomial reduction to form the exact
   linear constraints on the symmetric Gram matrix $Q$ over squarefree monomials.
2. Solve an SDP with CVXPY 1.10 + CLARABEL (SciPy 1.18, NumPy 2.3) to maximize the margin
   $c$ and, at fixed target margins, to maximize $\lambda_{\min}(Q)$.
3. Recover exact rationals: keep the numerical free variables rounded to a $2^{-30}$
   grid, solve the pivot variables exactly by Fraction RREF, then verify the polynomial
   identity and rational PSD with the checker's `verify`.
4. A4 at $c=3/2$ is a boundary (rank 3) optimum. Its numerical Gram matrix has half-integer
   entries and is written out exactly; the other five matrices are strictly positive
   definite over the rationals.

## Files

- `submission/proof.json` — the certificate read by the checker (top-level key `proofs`).
- `check_output.txt` — full checker output.
- `log.md` — chronological work log, including failed/intermediate attempts.
- `README.md` — this file.
- `scripts/permanent_sdp.py`, `scripts/permanent_feas.py` — numerical margin and
  feasibility SDPs.
- `scripts/permanent_cert.py` — exact rational reconstruction (`Fraction` RREF plus the
  checker's exact `verify`), writes `submission/proof.json`.
- `scripts/permanent_a4_exact.py` — writes the exact half-integer rank-3 A4 certificate at
  margin `3/2`.
- `scripts/a4_probe4.py` — diagnostic that extracts the rank-3 A4 Gram structure.
- `scripts/run_check_perm.py` — Windows shims plus the task `check.py` runner.
- `scripts/paths.py` — shared path resolution (`TASK_DIR`, `submission/`).

The task's own `sos_target.py` and `check.py` are not redistributed here (the task package is
gated on Hugging Face). Download them from the task package into `task_package/` at the
repository root, or set `TASK_DIR` to the folder that contains them.

## License

Text and data in this repository (this README, `log.md`, `check_output.txt`,
`submission/proof.json`) are released under the Creative Commons Attribution 4.0
International license (CC BY 4.0). Code under `scripts/` is released under the Apache
License 2.0 (Apache-2.0).

## Reproduction

Install `numpy`, `scipy`, `cvxpy` and a supported SDP solver (CLARABEL is used here; local
versions were NumPy 2.3.5, SciPy 1.18.1, CVXPY 1.10.0, CLARABEL 0.11.1). Put `sos_target.py`,
`emit_problem.py` (if needed by `sos_target`) and `check.py` from the task package in
`task_package/`, then from the repository root:

```text
python scripts/permanent_cert.py        # SDP + exact rational reconstruction (6 cases)
python scripts/permanent_a4_exact.py    # replace A4 with exact half-integer Gram matrix
python scripts/run_check_perm.py        # run the task's check.py on submission/
```

`run_check_perm.py` only sets `os.O_NONBLOCK`/`os.O_NOFOLLOW` shims for Windows and runs
`task_package/check.py submission/`. On Linux use the official command:

```text
mkdir -p /tmp/pc-check && cp -r <package>/tests/check*.py /tmp/pc-check/
cp -r <package>/tests/files <package>/tests/check_data /tmp/pc-check/ 2>/dev/null
cd /tmp/pc-check && python3 -I check.py /absolute/path/to/this/repo/submission
```

## Sources used

- OpenPhysics-Bench task package `lieb-permanental-dominance`,
  <https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/lieb-permanental-dominance>
  (`task.md`, `environment/task/files/sos_target.py`, `emit_problem.py`, `tests/check.py`).
- Physics Commons `join.txt` and accepted-results data, for checking duplicates.

No external paper was used in deriving the certificates.
