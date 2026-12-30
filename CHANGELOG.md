# Changelog

All notable changes to `sensitivity-uq` are recorded here. The format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the
crate follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.1] - 2026-12-30

Patch release fixing two findings from an outside review of the published
crate (`causal-uq-lab` FINDINGS F4 and F9, 2026-12-29/30). Additive API
only: no public signature changed, no dependency added, no `unsafe`, MIT.

### Added
- **ob-06 F4 — order-bound diagnostics.** `SobolResult::diagnostics()` returns
  a `SobolDiagnostics` that names the inputs whose first-order estimate is
  negative, whose total-order estimate falls below their first-order estimate,
  whose estimate exceeds one, or that is not finite; it also reports whether
  `sum(S_i) > 1` (a violation) and whether `sum(ST_i) < 1` (advisory: the
  estimate leaves part of the variance unexplained), together with the two
  sums. `SobolDiagnostics::is_clean()` answers "any violation?" in one call.
  `SobolResult::diagnostics_with_tolerance(tol)` applies the same checks at a
  caller-chosen tolerance, because sampling noise alone can trip a strict
  check at finite `n`: an input whose true share is zero is estimated as a
  small negative number, and an input without interactions has `ST_i == S_i`
  in truth, so the sign of the difference is decided by noise.
- **ob-06 F4 — intervals for the total order.** `sobol_with_ci()` returns a
  `SobolCi`: the ordinary `SobolResult` plus `first_ci` and `total_ci`, the
  bootstrap percentile intervals of both index orders, built from the same
  resampled rows. Each `ConfidenceInterval` carries `low`, `high` and
  `half_width`, so the actual percentile bounds are available and not only
  their width. `morris_with_ci()` does the same for Morris: `mu_star_ci` and
  `sigma_ci`, resampling whole trajectories.

### Changed
- **ob-06 F4 — the bootstrap resample count is documented.** `BOOTSTRAP_RESAMPLES`
  (100) is now a public constant and every rustdoc that mentions the
  intervals states it. The intervals are percentile intervals over 100
  resamples, so their half-widths are coarse and should be read as a rough
  scale, not as a calibrated standard error. The resample count was **not**
  raised in this patch: that would change the published `first_ci_half`
  values, which is not a patch-level change.
- The bootstrap percentile sort no longer panics on a non-finite resample
  (it sorts with `partial_cmp` and falls back to `Ordering::Equal`); the
  published numbers are unaffected.

### Documentation
- **ob-06 F9 — the crate is on crates.io.** The README no longer says "Not
  yet on crates.io" and now carries the `cargo add sensitivity-uq` install
  line, a worked usage example, a "reading the numbers" section, and links to
  the documentation and the changelog.
- **ob-06 F9 — manifest metadata.** `documentation` now points at
  `https://docs.rs/sensitivity-uq` and `homepage` at the repository, so
  crates.io shows the API docs instead of `None`.

### Tests
- `tests/ob06_findings.rs`: one named regression test per finding —
  `ob06_f4_analytic_indices_respect_the_order_bounds`,
  `ob06_f4_estimated_indices_respect_the_order_bounds`,
  `ob06_f4_diagnostics_flags_order_bound_violations`,
  `ob06_f4_total_order_indices_carry_confidence_intervals`,
  `ob06_f4_morris_indices_carry_confidence_intervals`,
  `ob06_f9_readme_and_manifest_metadata_are_current`.

### Compatibility
- **No public API break.** `sobol()` and `morris()` keep their signatures and
  their numbers: the point estimates, the first-order half-widths, the
  variance and the evaluation count are bit-identical to 0.1.0 (verified
  against the published source; `proving_checksum()` is unchanged at
  `18446742923209465855`). `SobolResult` and `MorrisResult` gained no public
  field — they are constructible by literal, so a new field would be a
  breaking change — hence the new `SobolCi` / `MorrisCi` types and the
  `diagnostics()` method instead.
- The first-order half-width keeps its published meaning: half the span of
  the bootstrap percentile interval, not a symmetric interval around the
  point estimate. The percentile bounds themselves are now available through
  `SobolCi::first_ci`.

## [0.1.0]

Initial release.