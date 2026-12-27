# sensitivity-uq

Sobol + Morris global sensitivity analysis with bootstrap CIs (SALib/Dakota capability in Rust).

Zero dependencies, MIT, deterministic seeded numerics (identical results
on x86_64 and aarch64 — see `docs/PROVING-GROUND.md`). Not yet on
crates.io at first push; the publish sequencer owns registry release and
the manifest version will match the registry when it lands.

## What it does

See the crate-level documentation in `src/lib.rs` — it states the
mathematics, what is proved, what is merely measured, and what is
refused. The short version: every claim this crate makes is either
checked by an independent path in its own test suite or labelled as
someone else's theorem.

## Quick start

```sh
cargo test
cargo run --example demo
```

## Honest limits

Stated in `CONTRACT.md`, including refusal conditions. If a claim does
not reproduce, the test suite is where that shows up first.

## Synergy

bayesopt-core: sensitivity screening before expensive BO; manski-bounds: which assumption drives the bound.

## Provenance

Built 2026-12-27 in the SuperInstance scouting/paper-queue lane
(PAPER-SCOUT.md / TRENDING-SCOUT.md). Process record in the
synergy-brainstorming repo notes.
