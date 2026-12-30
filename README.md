# sensitivity-uq

Sobol + Morris global sensitivity analysis with bootstrap CIs (SALib/Dakota capability in Rust).

Zero dependencies, MIT, deterministic seeded numerics (identical results
on x86_64 and aarch64 — see `docs/PROVING-GROUND.md`). Install: `cargo add sensitivity-uq`.

Docs: <https://docs.rs/sensitivity-uq> · Changelog: [`CHANGELOG.md`](CHANGELOG.md) ·
Source: <https://github.com/SuperInstance/sensitivity-uq>

## What it does

Sobol variance decomposition (Saltelli sampling; first-order and total-order
indices), Morris elementary-effects screening, and bootstrap confidence
intervals for both index orders — plus diagnostics that report violations of
the Sobol order bounds (`S_i <= ST_i`, `sum(S_i) <= 1`, `S_i >= 0`) instead of
returning them silently.

The crate-level documentation in `src/lib.rs` states the mathematics, what is
proved, what is merely measured, and what is refused. The short version: every
claim this crate makes is either checked by an independent path in its own test
suite or labelled as someone else's theorem.

## Quick start

```sh
cargo add sensitivity-uq
```

```rust
use sensitivity_uq::{ishigami, sobol_with_ci};

let pi = std::f64::consts::PI;
let est = sobol_with_ci(ishigami, &[(-pi, pi); 3], 16384, 42).unwrap();
for i in 0..3 {
    println!(
        "S1={:.4} +/- {:.4}   ST={:.4} +/- {:.4}",
        est.result.first_order[i],
        est.first_ci[i].half_width,
        est.result.total_order[i],
        est.total_ci[i].half_width,
    );
}
let diag = est.diagnostics();
if !diag.is_clean() {
    println!("order-bound violations: {:?}", diag);
}
```

Run the crate's own checks:

```sh
cargo test
cargo run --example demo
```

## Reading the numbers

- **Diagnostics.** `SobolResult::diagnostics()` names the inputs whose
  first-order estimate is negative, whose total-order estimate falls below
  their first-order estimate, whose estimate exceeds one, or that is
  non-finite, and flags `sum(S_i) > 1`. `diagnostics_with_tolerance(tol)`
  applies the same checks at a tolerance you choose — sampling noise alone
  can trip a strict check at finite `n`, because an input whose true share is
  zero is estimated as a small negative number.
- **Intervals.** Every interval is a bootstrap percentile interval over
  `BOOTSTRAP_RESAMPLES` (100) resamples, so half-widths are coarse: a
  half-width comparable to the gaps you are ranking means the data does not
  resolve the ranking.
- **Both orders.** `sobol()` keeps its 0.1.0 behaviour (first-order
  half-widths only). `sobol_with_ci()` adds the total-order intervals and the
  percentile bounds; `morris_with_ci()` does the same for Morris.

## Honest limits

Stated in `CONTRACT.md`, including refusal conditions. If a claim does
not reproduce, the test suite is where that shows up first.

## Synergy

bayesopt-core: sensitivity screening before expensive BO; manski-bounds: which assumption drives the bound.

## Provenance

Built 2026-12-27 in the SuperInstance scouting/paper-queue lane
(PAPER-SCOUT.md / TRENDING-SCOUT.md). Process record in the
synergy-brainstorming repo notes.