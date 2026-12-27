//! Global sensitivity analysis & uncertainty quantification — the SALib
//! (Python) / Dakota (C++) capability with no maintained Rust equivalent:
//! Sobol variance decomposition (Saltelli sampling, first/total order),
//! Morris elementary-effects screening, and bootstrap confidence intervals
//! with an honest refusal when the estimator cannot support the claim.
//!
//! Deterministic seeded sampling (identical numbers on x86_64/aarch64),
//! zero dependencies. Validated against the Ishigami function, whose
//! Sobol indices are known analytically.
#![allow(clippy::needless_range_loop)] // index loops mirror the maths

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

#[derive(Clone, Debug)]
pub struct SobolResult {
    pub first_order: Vec<f64>,
    pub total_order: Vec<f64>,
    /// Bootstrap 95% CI half-widths for first_order.
    pub first_ci_half: Vec<f64>,
    pub variance: f64,
    pub evaluations: usize,
}

/// Sobol indices via Saltelli's scheme: `n` base samples, cost `n*(d+2)`
/// evaluations. Estimators: Saltelli 2010 first-order, Jansen total-order.
pub fn sobol<F: Fn(&[f64]) -> f64>(
    f: F,
    bounds: &[(f64, f64)],
    n: usize,
    seed: u64,
) -> Result<SobolResult, Error> {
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

    // Bootstrap CI half-widths (deterministic resampling of rows).
    let mut boot_rng = Rng(seed ^ 0xE703_7ED1_A0B4_28DB);
    let boots = 100;
    let mut samples: Vec<Vec<f64>> = vec![Vec::new(); d];
    for _ in 0..boots {
        let idx: Vec<usize> = (0..n)
            .map(|_| (boot_rng.next() % n as u64) as usize)
            .collect();
        let (fo, _, _) = estimate(&idx);
        for i in 0..d {
            samples[i].push(fo[i]);
        }
    }
    let first_ci_half = samples
        .iter()
        .map(|s| {
            let mut s = s.clone();
            s.sort_by(|x, y| x.partial_cmp(y).unwrap());
            (s[(0.975 * boots as f64) as usize - 1] - s[(0.025 * boots as f64) as usize]) / 2.0
        })
        .collect();

    Ok(SobolResult {
        first_order,
        total_order,
        first_ci_half,
        variance,
        evaluations: n * (d + 2),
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

/// Morris screening: `trajectories` random one-at-a-time paths on a
/// `levels`-grid. Cheap; ranks inputs, does not decompose variance.
pub fn morris<F: Fn(&[f64]) -> f64>(
    f: F,
    bounds: &[(f64, f64)],
    trajectories: usize,
    levels: usize,
    seed: u64,
) -> Result<MorrisResult, Error> {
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
    let mut effects: Vec<Vec<f64>> = vec![Vec::new(); d];
    let mut evaluations = 0;
    let to_real = |u: &[f64]| -> Vec<f64> {
        u.iter()
            .zip(bounds)
            .map(|(x, &(lo, hi))| lo + x * (hi - lo))
            .collect()
    };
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
        for &i in &order {
            u[i] += delta;
            let y2 = f(&to_real(&u));
            evaluations += 1;
            effects[i].push((y2 - y) / delta);
            y = y2;
        }
    }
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
    Ok(MorrisResult {
        mu_star,
        sigma,
        evaluations,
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
