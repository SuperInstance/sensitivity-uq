//! Global sensitivity analysis & uncertainty quantification — the SALib
//! (Python) / Dakota (C++) capability with no maintained Rust equivalent:
//! Sobol variance decomposition (Saltelli sampling, first/total order),
//! Morris elementary-effects screening, and bootstrap confidence intervals
//! with an honest refusal when the estimator cannot support the claim.
//!
//! Deterministic seeded sampling (identical numbers on x86_64/aarch64),
//! zero dependencies. Validated against the Ishigami function, whose
//! Sobol indices are known analytically.
//!
//! # Reading the numbers
//!
//! * [`SobolResult::diagnostics`] reports violations of the Sobol order
//!   bounds (`S_i <= ST_i`, `sum(S_i) <= 1`, `S_i >= 0`). A violation is
//!   usually a sign that the sample is too small for the decomposition, not
//!   that the model is wrong.
//! * [`sobol_with_ci`] and [`morris_with_ci`] return bootstrap percentile
//!   intervals for the first-order *and* the total-order indices (and for
//!   Morris). Every interval is built from [`BOOTSTRAP_RESAMPLES`] resamples,
//!   so it is coarse: a half-width comparable to the gaps being ranked means
//!   the data does not resolve the ranking.

#![allow(clippy::needless_range_loop)] // index loops mirror the maths

use std::cmp::Ordering;

/// Bootstrap resamples behind every confidence interval in this crate.
///
/// The intervals are percentile intervals over that many resamples, so the
/// 2.5% / 97.5% order statistics are coarse: with 100 resamples the half-width
/// moves in steps of the resample spread and should be read as a rough scale,
/// not as a precise standard error.
pub const BOOTSTRAP_RESAMPLES: usize = 100;

/// Tolerance used by [`SobolResult::diagnostics`] for the order-bound checks.
///
/// Essentially exact: any violation of the order bounds is reported, however
/// small. See [`SobolResult::diagnostics_with_tolerance`] for a caller-chosen
/// tolerance.
pub const DIAGNOSTIC_TOLERANCE: f64 = 1e-9;

#[derive(Clone, Debug, PartialEq)]
pub enum Error {
    BadBounds,
    ZeroVariance,
    TooFewSamples,
}
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}
impl std::error::Error for Error {}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0 | 1;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn sample(rng: &mut Rng, bounds: &[(f64, f64)]) -> Vec<f64> {
    bounds
        .iter()
        .map(|&(lo, hi)| lo + rng.unit() * (hi - lo))
        .collect()
}

/// Bootstrap percentile interval for one index.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ConfidenceInterval {
    /// Lower percentile of the bootstrap distribution (2.5%).
    pub low: f64,
    /// Upper percentile of the bootstrap distribution (97.5%).
    pub high: f64,
    /// Half-width of the percentile interval, `(high - low) / 2`.
    pub half_width: f64,
}

/// Order-bound violations found in a Sobol estimate.
///
/// A correct variance decomposition satisfies `S_i <= ST_i` for every input,
/// `sum(S_i) <= 1` and `S_i >= 0`. Violations are a property of the
/// *estimate*: they say the sample does not support the decomposition at the
/// size used, not that the model is wrong.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SobolDiagnostics {
    /// Inputs whose first-order estimate is negative.
    pub negative_first_order: Vec<usize>,
    /// Inputs whose total-order estimate is below their first-order estimate.
    pub total_below_first_order: Vec<usize>,
    /// Inputs whose first-order estimate exceeds one.
    pub first_order_above_one: Vec<usize>,
    /// Inputs whose total-order estimate exceeds one.
    pub total_order_above_one: Vec<usize>,
    /// Inputs carrying a non-finite estimate.
    pub non_finite: Vec<usize>,
    /// True when the first-order estimates sum to more than one.
    pub first_order_sum_exceeds_one: bool,
    /// True when the total-order estimates sum to less than one.
    ///
    /// Advisory, not a contradiction: it says the estimate leaves part of the
    /// variance unexplained, which is common at small `n`.
    pub total_order_sum_below_one: bool,
    /// Sum of the first-order estimates.
    pub first_order_sum: f64,
    /// Sum of the total-order estimates.
    pub total_order_sum: f64,
}

impl SobolDiagnostics {
    /// True when no order-bound violation was found.
    ///
    /// `total_order_sum_below_one` is advisory and does not make the estimate
    /// unclean.
    pub fn is_clean(&self) -> bool {
        self.negative_first_order.is_empty()
            && self.total_below_first_order.is_empty()
            && self.first_order_above_one.is_empty()
            && self.total_order_above_one.is_empty()
            && self.non_finite.is_empty()
            && !self.first_order_sum_exceeds_one
    }
}

#[derive(Clone, Debug)]
pub struct SobolResult {
    pub first_order: Vec<f64>,
    pub total_order: Vec<f64>,
    /// Bootstrap 95% CI half-widths for first_order.
    pub first_ci_half: Vec<f64>,
    pub variance: f64,
    pub evaluations: usize,
}

impl SobolResult {
    /// Check the estimate against the Sobol order bounds.
    ///
    /// The check is exact up to [`DIAGNOSTIC_TOLERANCE`]: every violation is
    /// reported, however small. Sampling noise alone can produce a violation
    /// at finite `n` — an input whose true share is zero is estimated as a
    /// small negative number, and an input without interactions has
    /// `ST_i == S_i` in truth, so the sign of the difference is decided by
    /// noise. Use [`SobolResult::diagnostics_with_tolerance`] to filter at a
    /// tolerance of your own (the bootstrap half-width is a natural choice);
    /// what survives that filter is not resolved at this sample size.
    pub fn diagnostics(&self) -> SobolDiagnostics {
        self.diagnostics_with_tolerance(DIAGNOSTIC_TOLERANCE)
    }

    /// Like [`SobolResult::diagnostics`], with a caller-chosen tolerance.
    pub fn diagnostics_with_tolerance(&self, tol: f64) -> SobolDiagnostics {
        let mut diag = SobolDiagnostics::default();
        let d = self.first_order.len().max(self.total_order.len());
        for i in 0..d {
            let s = self.first_order.get(i).copied().unwrap_or(f64::NAN);
            let t = self.total_order.get(i).copied().unwrap_or(f64::NAN);
            if !s.is_finite() || !t.is_finite() {
                diag.non_finite.push(i);
                continue;
            }
            if s < -tol {
                diag.negative_first_order.push(i);
            }
            if s > 1.0 + tol {
                diag.first_order_above_one.push(i);
            }
            if t > 1.0 + tol {
                diag.total_order_above_one.push(i);
            }
            if t < s - tol {
                diag.total_below_first_order.push(i);
            }
        }
        diag.first_order_sum = self.first_order.iter().sum();
        diag.total_order_sum = self.total_order.iter().sum();
        diag.first_order_sum_exceeds_one = diag.first_order_sum > 1.0 + tol;
        diag.total_order_sum_below_one = diag.total_order_sum < 1.0 - tol;
        diag
    }
}

/// Sobol indices with bootstrap intervals for both index orders.
///
/// `result` is the ordinary [`SobolResult`]; `first_ci` and `total_ci` add
/// the percentile bounds the half-widths are derived from.
#[derive(Clone, Debug)]
pub struct SobolCi {
    /// The point estimates, as returned by [`sobol`].
    pub result: SobolResult,
    /// Percentile intervals for the first-order estimates.
    pub first_ci: Vec<ConfidenceInterval>,
    /// Percentile intervals for the total-order estimates.
    pub total_ci: Vec<ConfidenceInterval>,
}

impl SobolCi {
    /// Order-bound diagnostics for the underlying estimates.
    pub fn diagnostics(&self) -> SobolDiagnostics {
        self.result.diagnostics()
    }

    /// Order-bound diagnostics with a caller-chosen tolerance.
    pub fn diagnostics_with_tolerance(&self, tol: f64) -> SobolDiagnostics {
        self.result.diagnostics_with_tolerance(tol)
    }
}

/// Percentile interval over `samples`, using the crate's fixed resample count.
fn percentile_interval(samples: &mut [f64]) -> ConfidenceInterval {
    // A NaN sample (degenerate resample) must not panic the sort.
    samples.sort_by(|x, y| x.partial_cmp(y).unwrap_or(Ordering::Equal));
    let low = samples[(0.025 * BOOTSTRAP_RESAMPLES as f64) as usize];
    let high = samples[(0.975 * BOOTSTRAP_RESAMPLES as f64) as usize - 1];
    ConfidenceInterval {
        low,
        high,
        half_width: (high - low) / 2.0,
    }
}

/// Sobol indices via Saltelli's scheme: `n` base samples, cost `n*(d+2)`
/// evaluations. Estimators: Saltelli 2010 first-order, Jansen total-order.
///
/// The returned `first_ci_half` holds the bootstrap 95% half-widths of the
/// first-order estimates, over [`BOOTSTRAP_RESAMPLES`] resamples of the base
/// rows. Use [`sobol_with_ci`] for the total-order intervals and for the
/// percentile bounds, and [`SobolResult::diagnostics`] to check the estimate
/// against the Sobol order bounds.
pub fn sobol<F: Fn(&[f64]) -> f64>(
    f: F,
    bounds: &[(f64, f64)],
    n: usize,
    seed: u64,
) -> Result<SobolResult, Error> {
    Ok(sobol_with_ci(f, bounds, n, seed)?.result)
}

/// Like [`sobol`], with bootstrap percentile intervals for the first-order and
/// the total-order indices.
///
/// Both orders are estimated from the same resampled rows, so the two
/// intervals are directly comparable.
pub fn sobol_with_ci<F: Fn(&[f64]) -> f64>(
    f: F,
    bounds: &[(f64, f64)],
    n: usize,
    seed: u64,
) -> Result<SobolCi, Error> {
    let d = bounds.len();
    if d == 0
        || bounds
            .iter()
            .any(|&(lo, hi)| hi <= lo || hi.is_nan() || lo.is_nan())
    {
        return Err(Error::BadBounds);
    }
    if n < 64 {
        return Err(Error::TooFewSamples);
    }
    let mut rng = Rng(seed ^ 0xA076_1D64_78BD_642F);
    let a: Vec<Vec<f64>> = (0..n).map(|_| sample(&mut rng, bounds)).collect();
    let b: Vec<Vec<f64>> = (0..n).map(|_| sample(&mut rng, bounds)).collect();
    let ya: Vec<f64> = a.iter().map(|x| f(x)).collect();
    let yb: Vec<f64> = b.iter().map(|x| f(x)).collect();
    // AB_i: A with column i from B
    let yab: Vec<Vec<f64>> = (0..d)
        .map(|i| {
            (0..n)
                .map(|r| {
                    let mut x = a[r].clone();
                    x[i] = b[r][i];
                    f(&x)
                })
                .collect()
        })
        .collect();

    let estimate = |idx: &[usize]| -> (Vec<f64>, Vec<f64>, f64) {
        let m = idx.len() as f64;
        let mean = idx.iter().map(|&r| ya[r]).sum::<f64>() / m;
        let var = idx.iter().map(|&r| (ya[r] - mean).powi(2)).sum::<f64>() / m;
        let first = (0..d)
            .map(|i| {
                idx.iter()
                    .map(|&r| yb[r] * (yab[i][r] - ya[r]))
                    .sum::<f64>()
                    / m
                    / var
            })
            .collect();
        let total = (0..d)
            .map(|i| {
                idx.iter()
                    .map(|&r| (ya[r] - yab[i][r]).powi(2))
                    .sum::<f64>()
                    / (2.0 * m * var)
            })
            .collect();
        (first, total, var)
    };
    let all: Vec<usize> = (0..n).collect();
    let (first_order, total_order, variance) = estimate(&all);
    if variance <= 0.0 || variance.is_nan() {
        return Err(Error::ZeroVariance);
    }

    // Bootstrap CI half-widths (deterministic resampling of rows). Both index
    // orders are collected from the same resamples.
    let mut boot_rng = Rng(seed ^ 0xE703_7ED1_A0B4_28DB);
    let mut first_samples: Vec<Vec<f64>> = vec![Vec::new(); d];
    let mut total_samples: Vec<Vec<f64>> = vec![Vec::new(); d];
    for _ in 0..BOOTSTRAP_RESAMPLES {
        let idx: Vec<usize> = (0..n)
            .map(|_| (boot_rng.next() % n as u64) as usize)
            .collect();
        let (fo, to, _) = estimate(&idx);
        for i in 0..d {
            first_samples[i].push(fo[i]);
            total_samples[i].push(to[i]);
        }
    }
    let first_ci: Vec<ConfidenceInterval> = first_samples
        .iter_mut()
        .map(|s| percentile_interval(s))
        .collect();
    let total_ci: Vec<ConfidenceInterval> = total_samples
        .iter_mut()
        .map(|s| percentile_interval(s))
        .collect();
    let first_ci_half = first_ci.iter().map(|ci| ci.half_width).collect();

    Ok(SobolCi {
        result: SobolResult {
            first_order,
            total_order,
            first_ci_half,
            variance,
            evaluations: n * (d + 2),
        },
        first_ci,
        total_ci,
    })
}

#[derive(Clone, Debug)]
pub struct MorrisResult {
    /// Mean absolute elementary effect (screening importance).
    pub mu_star: Vec<f64>,
    /// Std of elementary effects (nonlinearity / interaction signal).
    pub sigma: Vec<f64>,
    pub evaluations: usize,
}

/// Morris screening with bootstrap percentile intervals for `mu_star` and
/// `sigma`.
#[derive(Clone, Debug)]
pub struct MorrisCi {
    /// The point estimates, as returned by [`morris`].
    pub result: MorrisResult,
    /// Percentile intervals for the mean absolute elementary effects.
    pub mu_star_ci: Vec<ConfidenceInterval>,
    /// Percentile intervals for the elementary-effect standard deviations.
    pub sigma_ci: Vec<ConfidenceInterval>,
}

/// Morris screening: `trajectories` random one-at-a-time paths on a
/// `levels`-grid. Cheap; ranks inputs, does not decompose variance.
pub fn morris<F: Fn(&[f64]) -> f64>(
    f: F,
    bounds: &[(f64, f64)],
    trajectories: usize,
    levels: usize,
    seed: u64,
) -> Result<MorrisResult, Error> {
    Ok(morris_with_ci(f, bounds, trajectories, levels, seed)?.result)
}

/// Like [`morris`], with bootstrap percentile intervals for `mu_star` and
/// `sigma`, resampling whole trajectories.
pub fn morris_with_ci<F: Fn(&[f64]) -> f64>(
    f: F,
    bounds: &[(f64, f64)],
    trajectories: usize,
    levels: usize,
    seed: u64,
) -> Result<MorrisCi, Error> {
    let d = bounds.len();
    if d == 0
        || bounds
            .iter()
            .any(|&(lo, hi)| hi <= lo || hi.is_nan() || lo.is_nan())
        || levels < 2
    {
        return Err(Error::BadBounds);
    }
    if trajectories < 4 {
        return Err(Error::TooFewSamples);
    }
    let mut rng = Rng(seed ^ 0x8EBC_6AF0_9C88_C6E3);
    let delta = 1.0 / (levels - 1) as f64; // in unit-cube coordinates
    let mut evaluations = 0;
    let to_real = |u: &[f64]| -> Vec<f64> {
        u.iter()
            .zip(bounds)
            .map(|(x, &(lo, hi))| lo + x * (hi - lo))
            .collect()
    };
    // Effects are kept per trajectory so the bootstrap can resample whole
    // trajectories; flattening in trajectory order reproduces the plain
    // per-input effect list exactly.
    let mut traj_effects: Vec<Vec<Vec<f64>>> = Vec::with_capacity(trajectories);
    for _ in 0..trajectories {
        // base point on grid, leaving room for +delta
        let mut u: Vec<f64> = (0..d)
            .map(|_| (rng.next() % (levels - 1) as u64) as f64 * delta)
            .collect();
        let mut order: Vec<usize> = (0..d).collect();
        for i in (1..d).rev() {
            let j = (rng.next() % (i + 1) as u64) as usize;
            order.swap(i, j);
        }
        let mut y = f(&to_real(&u));
        evaluations += 1;
        let mut per_input: Vec<Vec<f64>> = vec![Vec::new(); d];
        for &i in &order {
            u[i] += delta;
            let y2 = f(&to_real(&u));
            evaluations += 1;
            per_input[i].push((y2 - y) / delta);
            y = y2;
        }
        traj_effects.push(per_input);
    }
    let effects: Vec<Vec<f64>> = (0..d)
        .map(|i| {
            traj_effects
                .iter()
                .flat_map(|t| t[i].iter().copied())
                .collect::<Vec<f64>>()
        })
        .collect();
    let mu_star = effects
        .iter()
        .map(|e| e.iter().map(|v| v.abs()).sum::<f64>() / e.len() as f64)
        .collect();
    let sigma = effects
        .iter()
        .map(|e| {
            let mean = e.iter().sum::<f64>() / e.len() as f64;
            (e.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / e.len() as f64).sqrt()
        })
        .collect();

    // Bootstrap over whole trajectories.
    let mut boot_rng = Rng(seed ^ 0x51_7C_C1_B7_27_22_0A_95);
    let mut mu_samples: Vec<Vec<f64>> = vec![Vec::new(); d];
    let mut sigma_samples: Vec<Vec<f64>> = vec![Vec::new(); d];
    for _ in 0..BOOTSTRAP_RESAMPLES {
        let idx: Vec<usize> = (0..trajectories)
            .map(|_| (boot_rng.next() % trajectories as u64) as usize)
            .collect();
        for i in 0..d {
            let vals: Vec<f64> = idx
                .iter()
                .flat_map(|&t| traj_effects[t][i].iter().copied())
                .collect();
            let m = vals.len() as f64;
            mu_samples[i].push(vals.iter().map(|v| v.abs()).sum::<f64>() / m);
            let mean = vals.iter().sum::<f64>() / m;
            sigma_samples[i]
                .push((vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / m).sqrt());
        }
    }
    let mu_star_ci: Vec<ConfidenceInterval> = mu_samples
        .iter_mut()
        .map(|s| percentile_interval(s))
        .collect();
    let sigma_ci: Vec<ConfidenceInterval> = sigma_samples
        .iter_mut()
        .map(|s| percentile_interval(s))
        .collect();

    Ok(MorrisCi {
        result: MorrisResult {
            mu_star,
            sigma,
            evaluations,
        },
        mu_star_ci,
        sigma_ci,
    })
}

/// Ishigami function; analytic Sobol: S = [0.3139, 0.4424, 0], ST3 = 0.2437.
pub fn ishigami(x: &[f64]) -> f64 {
    x[0].sin() + 7.0 * x[1].sin().powi(2) + 0.1 * x[2].powi(4) * x[0].sin()
}

pub fn proving_checksum() -> u64 {
    let pi = std::f64::consts::PI;
    let r = sobol(ishigami, &[(-pi, pi); 3], 4096, 42).unwrap();
    r.first_order.iter().fold(0u64, |acc, v| {
        acc ^ ((v * 1e9) as i64 as u64).rotate_left(13)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    const PI: f64 = std::f64::consts::PI;

    #[test]
    fn ishigami_sobol_matches_analytic() {
        let r = sobol(ishigami, &[(-PI, PI); 3], 16384, 42).unwrap();
        let analytic_first = [0.3139, 0.4424, 0.0];
        for i in 0..3 {
            assert!(
                (r.first_order[i] - analytic_first[i]).abs() < 0.03,
                "S{i}={} analytic={}",
                r.first_order[i],
                analytic_first[i]
            );
        }
        // x3 acts only through interaction: S3 ~ 0 but ST3 ~ 0.2437
        assert!(
            (r.total_order[2] - 0.2437).abs() < 0.03,
            "ST3={}",
            r.total_order[2]
        );
        assert!(r.total_order[0] > r.first_order[0]); // interaction present
        assert_eq!(r.evaluations, 16384 * 5);
    }

    #[test]
    fn linear_model_exact_shares() {
        // f = x0 + 2 x1, U[0,1]^2: variance shares 1/5 and 4/5, no interaction.
        let r = sobol(|x| x[0] + 2.0 * x[1], &[(0.0, 1.0); 2], 65536, 7).unwrap();
        assert!((r.first_order[0] - 0.2).abs() < 0.02, "{:?}", r.first_order);
        assert!((r.first_order[1] - 0.8).abs() < 0.02);
        assert!((r.total_order[0] - r.first_order[0]).abs() < 0.02);
    }

    #[test]
    fn morris_ranks_and_flags_interaction() {
        let r = morris(ishigami, &[(-PI, PI); 3], 200, 4, 3).unwrap();
        assert!(r.mu_star[1] > r.mu_star[2], "{:?}", r.mu_star);
        assert!(r.sigma[2] > 0.5 * r.mu_star[2]); // x3 effect varies (interaction)
        assert_eq!(r.evaluations, 200 * 4);
    }

    #[test]
    fn refusals() {
        assert!(sobol(|_| 1.0, &[(0.0, 1.0)], 1024, 1).is_err()); // zero variance
        assert!(sobol(|x| x[0], &[(1.0, 1.0)], 1024, 1).is_err());
        assert!(sobol(|x| x[0], &[(0.0, 1.0)], 8, 1).is_err());
    }
}
