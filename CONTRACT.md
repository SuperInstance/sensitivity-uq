# CONTRACT — sensitivity-uq

- Zero dependencies; edition 2021; rust-version 1.70; MIT.
- Deterministic: seeded RNG only, no wall clock, no HashMap iteration
  order in any output path. Same inputs -> same outputs, any arch.
- Refusal over fabrication: invalid inputs and un-certifiable claims
  return errors / explicit cannot-certify states, never silent numbers.
- Claims discipline: measured != proved. Asymptotic or paper claims are
  attributed; finite-size measurements are labelled with their size.
- Diagnostics are advisory, never a refusal: `diagnostics()` reports
  violations of the Sobol order bounds next to the estimate, and the
  estimate is still returned. A violation is a statement about the
  sample size, not about the model.
- Confidence intervals are bootstrap percentile intervals over 100
  resamples. They are coarse by construction; the crate does not claim
  they are calibrated.
- API stability: 0.1.x may break; certificates' semantics (what a
  returned value guarantees) will not silently weaken.