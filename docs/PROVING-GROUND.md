# Proving ground — sensitivity-uq

Ishigami S=[0.314,0.442,0] ST3=0.244 recovered within 0.03 at n=16384; linear shares 0.2/0.8.

Sobol order bounds (`S_i <= ST_i`, `sum(S_i) <= 1`, `S_i >= 0`) checked against the
analytic Ishigami indices and against the sampled estimate in `tests/ob06_findings.rs`;
the diagnostics report no violation there.

Cross-architecture: `cargo test` + `cargo run --example demo` run on
ProArt (x86_64) and Thor (aarch64); demo prints `proving_checksum()`
which must match bit-for-bit. Recorded in lane-E report 2026-12-27.