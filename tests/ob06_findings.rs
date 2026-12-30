//! Regression tests for the findings filed against the published crate
//! (`causal-uq-lab` FINDINGS F4 and F9, 2026-12-29/30).
//!
//! Every test is deterministic: fixed seeds, fixed sample sizes, no clock.

use sensitivity_uq::{ishigami, morris_with_ci, sobol_with_ci, ConfidenceInterval, SobolResult};

const PI: f64 = std::f64::consts::PI;

/// Analytic Sobol indices of the Ishigami function
/// `f = sin(x1) + 7 sin^2(x2) + 0.1 x3^4 sin(x1)` on `[-pi, pi]^3`:
/// `S = [0.3139, 0.4424, 0]`, `ST = [0.5576, 0.4424, 0.2437]`.
const ANALYTIC_FIRST: [f64; 3] = [0.3139, 0.4424, 0.0];
const ANALYTIC_TOTAL: [f64; 3] = [0.5576, 0.4424, 0.2437];

/// ob-06 F4a: the analytic indices satisfy the Sobol order bounds, and the
/// crate now reports violations instead of returning them silently.
#[test]
fn ob06_f4_analytic_indices_respect_the_order_bounds() {
    // The order bounds hold in the analytic limit ...
    for i in 0..3 {
        assert!(
            ANALYTIC_TOTAL[i] >= ANALYTIC_FIRST[i],
            "analytic ST{i}={} < S{i}={}",
            ANALYTIC_TOTAL[i],
            ANALYTIC_FIRST[i]
        );
    }
    let analytic_sum: f64 = ANALYTIC_FIRST.iter().sum();
    assert!(
        analytic_sum <= 1.0,
        "analytic sum(S1)={analytic_sum} exceeds one"
    );

    // ... and the crate's diagnostics see no violation in them.
    let analytic = SobolResult {
        first_order: ANALYTIC_FIRST.to_vec(),
        total_order: ANALYTIC_TOTAL.to_vec(),
        first_ci_half: vec![0.0; 3],
        variance: 1.0,
        evaluations: 0,
    };
    let diag = analytic.diagnostics();
    assert!(diag.is_clean(), "unexpected violations: {diag:?}");
    assert_eq!(diag.negative_first_order, Vec::<usize>::new());
    assert_eq!(diag.total_below_first_order, Vec::<usize>::new());
    assert!(!diag.first_order_sum_exceeds_one);
    assert!(!diag.total_order_sum_below_one);
}

/// ob-06 F4a: on the estimate itself the order bounds hold up to sampling
/// noise, and every strict violation is inside the bootstrap interval.
#[test]
fn ob06_f4_estimated_indices_respect_the_order_bounds() {
    let est = sobol_with_ci(ishigami, &[(-PI, PI); 3], 16384, 42).unwrap();

    // The estimator recovers the analytic indices.
    for i in 0..3 {
        assert!(
            (est.result.first_order[i] - ANALYTIC_FIRST[i]).abs() < 0.03,
            "S{i}={} analytic={}",
            est.result.first_order[i],
            ANALYTIC_FIRST[i]
        );
        assert!(
            (est.result.total_order[i] - ANALYTIC_TOTAL[i]).abs() < 0.03,
            "ST{i}={} analytic={}",
            est.result.total_order[i],
            ANALYTIC_TOTAL[i]
        );
    }

    // The sampled estimate honours the order bounds up to the estimation
    // noise: at a 0.05 tolerance nothing is violated.
    let noisy = est.result.diagnostics_with_tolerance(0.05);
    assert!(noisy.is_clean(), "unexpected violations: {noisy:?}");
    assert!(est.result.first_order.iter().sum::<f64>() <= 1.0);

    // What the strict check does flag is noise, not a contradiction: each
    // violation is smaller than the bootstrap half-width of that index.
    let strict = est.diagnostics();
    for &i in &strict.negative_first_order {
        assert!(
            est.result.first_order[i].abs() <= est.first_ci[i].half_width,
            "S{i}={} is negative by more than its half-width {}",
            est.result.first_order[i],
            est.first_ci[i].half_width
        );
    }
    for &i in &strict.total_below_first_order {
        let gap = (est.result.total_order[i] - est.result.first_order[i]).abs();
        let noise = est.total_ci[i].half_width + est.first_ci[i].half_width;
        assert!(
            gap <= noise,
            "ST{i}={} below S{i}={} by more than the noise {noise}",
            est.result.total_order[i],
            est.result.first_order[i]
        );
    }
}

/// ob-06 F4b: a deliberately broken estimate is reported, input by input.
#[test]
fn ob06_f4_diagnostics_flags_order_bound_violations() {
    let broken = SobolResult {
        // input 0: ST < S1. input 1: fine. input 2: S1 < 0.
        first_order: vec![0.52, 0.60, -0.05],
        total_order: vec![0.49, 0.70, 0.01],
        first_ci_half: vec![0.1; 3],
        variance: 1.0,
        evaluations: 100,
    };
    let diag = broken.diagnostics();
    assert_eq!(diag.total_below_first_order, vec![0]);
    assert_eq!(diag.negative_first_order, vec![2]);
    assert!(diag.first_order_above_one.is_empty());
    assert!(diag.total_order_above_one.is_empty());
    assert!(diag.non_finite.is_empty());
    assert!(diag.first_order_sum_exceeds_one);
    assert!(!diag.total_order_sum_below_one);
    assert!(!diag.is_clean());
    assert!((diag.first_order_sum - 1.07).abs() < 1e-12);
    assert!((diag.total_order_sum - 1.20).abs() < 1e-12);

    // A non-finite estimate is reported instead of being compared.
    let nan_estimate = SobolResult {
        first_order: vec![0.5, f64::NAN],
        total_order: vec![0.5, 0.5],
        first_ci_half: vec![0.1; 2],
        variance: 1.0,
        evaluations: 100,
    };
    assert_eq!(nan_estimate.diagnostics().non_finite, vec![1]);

    // A caller-chosen tolerance suppresses the small violations only.
    assert!(broken
        .diagnostics_with_tolerance(0.5)
        .total_below_first_order
        .is_empty());
}

/// ob-06 F4c: the total order carries its own confidence interval, built from
/// the same bootstrap resamples as the first order.
#[test]
fn ob06_f4_total_order_indices_carry_confidence_intervals() {
    let est = sobol_with_ci(ishigami, &[(-PI, PI); 3], 16384, 42).unwrap();

    assert_eq!(est.total_ci.len(), 3);
    assert_eq!(est.first_ci.len(), 3);
    for i in 0..3 {
        let ci: &ConfidenceInterval = &est.total_ci[i];
        assert!(ci.half_width > 0.0, "total_ci[{i}] has no width");
        assert!(ci.low <= ci.high, "total_ci[{i}] is inverted");
        assert!(ci.half_width == (ci.high - ci.low) / 2.0);
        // The published first-order half-width is unchanged by this patch.
        assert_eq!(
            est.result.first_ci_half[i], est.first_ci[i].half_width,
            "first-order half-width changed"
        );
        // The percentile interval brackets the point estimate.
        assert!(
            ci.low <= est.result.total_order[i] && est.result.total_order[i] <= ci.high,
            "total_order[{i}]={} outside its interval [{}, {}]",
            est.result.total_order[i],
            ci.low,
            ci.high
        );
    }

    // More samples, narrower intervals.
    let coarse = sobol_with_ci(ishigami, &[(-PI, PI); 3], 4096, 42).unwrap();
    for i in 0..3 {
        assert!(
            est.total_ci[i].half_width < coarse.total_ci[i].half_width,
            "total_ci[{i}] did not shrink from n=4096 to n=16384"
        );
    }
}

/// ob-06 F4: Morris carries intervals too.
#[test]
fn ob06_f4_morris_indices_carry_confidence_intervals() {
    let est = morris_with_ci(ishigami, &[(-PI, PI); 3], 200, 4, 3).unwrap();
    assert_eq!(est.mu_star_ci.len(), 3);
    assert_eq!(est.sigma_ci.len(), 3);
    for i in 0..3 {
        let mu = est.mu_star_ci[i];
        let sigma = est.sigma_ci[i];
        assert!(mu.half_width > 0.0, "mu_star_ci[{i}] has no width");
        assert!(sigma.half_width > 0.0, "sigma_ci[{i}] has no width");
        assert!(
            mu.low <= est.result.mu_star[i] && est.result.mu_star[i] <= mu.high,
            "mu_star[{i}]={} outside its interval [{}, {}]",
            est.result.mu_star[i],
            mu.low,
            mu.high
        );
        assert!(
            sigma.low <= est.result.sigma[i] && est.result.sigma[i] <= sigma.high,
            "sigma[{i}]={} outside its interval [{}, {}]",
            est.result.sigma[i],
            sigma.low,
            sigma.high
        );
    }
    // The screening ranking is unchanged by the interval machinery.
    assert!(est.result.mu_star[1] > est.result.mu_star[2]);
}

/// ob-06 F9: the crate is published, so the README must not tell readers it
/// is not on crates.io, and the manifest must point at its documentation.
#[test]
fn ob06_f9_readme_and_manifest_metadata_are_current() {
    let manifest = include_str!("../Cargo.toml");
    assert!(
        manifest.contains("documentation = \"https://docs.rs/sensitivity-uq\""),
        "manifest has no documentation link"
    );
    assert!(
        manifest.contains("version = \"0.1.2\""),
        "manifest version is not 0.1.2"
    );

    let readme = include_str!("../README.md");
    assert!(
        !readme.contains("Not yet on crates.io"),
        "README still says the crate is not on crates.io"
    );
    assert!(
        readme.contains("cargo add sensitivity-uq"),
        "README has no install line"
    );
    assert!(
        readme.contains("https://docs.rs/sensitivity-uq"),
        "README does not link the documentation"
    );
}
