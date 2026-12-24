//! Connectedness and BERI of one focal cell for one lambda, from the destination stream.
//!
//! Destinations are visited in adjusted settlement order; attributes come from each destination
//! node. Kernel weights are evaluated in f32 and summed in f64. When every weight of the
//! denominator is so small that f32 weights lose their precision or vanish (`TINY`), both sums are
//! computed again in f64 with the nearest destination's exponent taken out of every weight
//! (`rescaled_connectedness`, `rescaled_beri`), which cancels in the ratio. A focal cell then scores
//! 0 only when it has no destination with habitat area (and, for BERI, current climate).
use crate::graph::Nodes;
use crate::routing::Paths;

/// Denominators below this are computed again with rescaled weights. f32 weights keep their full
/// precision down to 1.2e-38, so those that matter to a larger denominator are not affected.
pub const TINY: f64 = 1.0e-20;

/// BERI's Gaussian kernel is `exp(-(x / lambda)^2 / DENOM_VAL)`: 5.785 * (50 - 1)
const DENOM_VAL: f32 = 283.465;

/// Error of a BERI score beyond f32: it is a ratio to the current climate's sum, so it has no upper
/// bound where near cells have future but no current climate.
pub const OVERFLOW: &str = "BERI score too large to represent: the destinations with a current climate are \
                            far beyond the lambdas, while nearer ones have only future climates";

/// Connectedness kernel of a path of `distance` km.
#[inline(always)]
pub fn decay(distance: f32, lambda: f32) -> f32 {
    (-(distance / lambda)).exp()
}

/// BERI kernel of a path of `distance` km.
#[inline(always)]
pub fn gaussian(distance: f32, inv_lambda: f32) -> f32 {
    let t = distance * inv_lambda;
    (-((t * t) / DENOM_VAL)).exp()
}

/// Connectedness for one lambda, 0 without destinations that have habitat area.
pub fn connectedness(paths: &Paths, nodes: &Nodes, lambda: f32) -> f64 {
    let (mut numerator, mut denominator) = (0.0f64, 0.0f64);
    for k in 0..paths.len() {
        let v = paths.node[k] as usize;
        let area = nodes.count[v];
        // `pa` is the destination's protected fraction (1.0 when pa_to_pa is off), applied to
        // the numerator only so the denominator keeps the full reachable area in both cases.
        numerator += (decay(paths.adj[k], lambda) * nodes.cond[v] * nodes.pa[v] * area) as f64;
        denominator += (decay(paths.geo[k], lambda) * area) as f64;
    }
    if denominator < TINY {
        return rescaled_connectedness(paths, nodes, lambda as f64);
    }
    numerator / denominator
}

/// `connectedness` with the weights of both sums divided by the nearest destination's.
#[cold]
#[inline(never)]
fn rescaled_connectedness(paths: &Paths, nodes: &Nodes, lambda: f64) -> f64 {
    let habitat = || (0..paths.len()).map(|k| (k, paths.node[k] as usize)).filter(|&(_, v)| nodes.count[v] > 0.0);
    let Some(nearest) = habitat().map(|(k, _)| paths.geo[k] as f64).reduce(f64::min) else { return 0.0 };
    let (mut numerator, mut denominator) = (0.0, 0.0);
    for (k, v) in habitat() {
        let area = nodes.count[v] as f64;
        let value = nodes.cond[v] as f64 * nodes.pa[v] as f64 * area;
        numerator += (-(paths.adj[k] as f64 - nearest) / lambda).exp() * value;
        denominator += (-(paths.geo[k] as f64 - nearest) / lambda).exp() * area;
    }
    numerator / denominator
}

/// Aggregate the scenarios: halfway between their mean and their minimum.
#[inline]
pub fn minimax(x: &[f64]) -> f64 {
    let mean = x.iter().sum::<f64>() / x.len() as f64;
    let min = x.iter().fold(f64::INFINITY, |acc, &val| acc.min(val));
    0.5 * (mean + min)
}

/// A missing similarity (NO_SIM) counts as 0.
#[inline]
pub fn known(sim: f32) -> f32 {
    if sim.is_nan() {
        0.0
    } else {
        sim
    }
}

/// BERI for one lambda, 0 without destinations that have habitat area and a current climate.
/// `n_scenario` is the number of scenarios (current first) and `numerator` a reusable per-scenario
/// accumulator.
pub fn beri_score(paths: &Paths, nodes: &Nodes, n_scenario: usize, lambda: f32, numerator: &mut Vec<f64>) -> f64 {
    if paths.is_empty() || n_scenario == 0 {
        return 0.0;
    }
    numerator.clear();
    numerator.resize(n_scenario, 0.0);
    let mut denominator = 0.0f64;
    let inv_lambda: f32 = 1.0 / lambda;

    for k in 0..paths.len() {
        let v = paths.node[k] as usize;
        let area = nodes.count[v];
        let weight_num = gaussian(paths.adj[k], inv_lambda) * nodes.cond[v] * area;
        let weight_denom = gaussian(paths.geo[k], inv_lambda) * area;

        let sims = &nodes.sims[v * n_scenario..(v + 1) * n_scenario];
        for (sum, &sim) in numerator.iter_mut().zip(sims) {
            *sum += (weight_num * known(sim)) as f64;
        }
        // The first similarity is the current climate's
        denominator += (weight_denom * known(sims[0])) as f64;
    }

    if denominator < TINY {
        return rescaled_beri(paths, nodes, n_scenario, lambda as f64, numerator);
    }
    minimax(numerator) / denominator
}

/// `beri_score` with the weights of all sums divided by that of the nearest destination of the
/// denominator. A nearer destination without a current climate can make the ratio infinite.
#[cold]
#[inline(never)]
fn rescaled_beri(paths: &Paths, nodes: &Nodes, n_scenario: usize, lambda: f64, numerator: &mut [f64]) -> f64 {
    let exponent = |distance: f32| (distance as f64 / lambda).powi(2) / DENOM_VAL as f64;
    let current = |v: usize| nodes.count[v] as f64 * known(nodes.sims[v * n_scenario]) as f64;
    let nearest = (0..paths.len())
        .filter(|&k| current(paths.node[k] as usize) > 0.0)
        .map(|k| exponent(paths.geo[k]))
        .reduce(f64::min);
    let Some(nearest) = nearest else { return 0.0 };
    numerator.fill(0.0);
    let mut denominator = 0.0;
    for k in 0..paths.len() {
        let v = paths.node[k] as usize;
        let habitat = nodes.cond[v] as f64 * nodes.count[v] as f64;
        for (sum, &sim) in numerator.iter_mut().zip(&nodes.sims[v * n_scenario..(v + 1) * n_scenario]) {
            // Skipped at 0, which an infinite weight would turn into NaN
            let value = habitat * known(sim) as f64;
            if value > 0.0 {
                *sum += (nearest - exponent(paths.adj[k])).exp() * value;
            }
        }
        if current(v) > 0.0 {
            denominator += (nearest - exponent(paths.geo[k])).exp() * current(v);
        }
    }
    minimax(numerator) / denominator
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Destinations as (adjusted km, intact km, condition, area, similarities).
    fn stream(items: &[(f32, f32, f32, f32, &[f32])]) -> (Paths, Nodes) {
        let (mut paths, mut nodes) = (Paths::default(), Nodes::default());
        for (v, &(adj, geo, cond, area, sims)) in items.iter().enumerate() {
            paths.node.push(v as u32);
            paths.adj.push(adj);
            paths.geo.push(geo);
            nodes.cond.push(cond);
            nodes.count.push(area);
            nodes.pa.push(1.0);
            nodes.sims.extend_from_slice(sims);
        }
        (paths, nodes)
    }

    // Weights that underflow in f32 (exponents above 103) still give the ratio of the two sums, equal to
    // the same distances and lambda scaled alike, which do not underflow
    #[test]
    fn far_connectedness() {
        let items = |km: f32| -> Vec<(f32, f32, f32, f32, &'static [f32])> {
            vec![(7.0 * km, 6.0 * km, 0.8, 1.0, &[]), (6.5 * km, 6.5 * km, 1.0, 3.5, &[]), (9.0 * km, 7.0 * km, 0.4, 2.0, &[])]
        };
        let (paths, nodes) = stream(&items(1.0));
        // exp(-120) and beyond against exp(-6): a shift of every distance by a constant cancels
        let near = |lambda: f64| {
            let e = |d: f64| (-(d - 6.0) / lambda).exp();
            (e(7.0) * 0.8 + e(6.5) * 3.5 + e(9.0) * 0.4 * 2.0) / (e(6.0) + e(6.5) * 3.5 + e(7.0) * 2.0)
        };
        for lambda in [0.05f32, 0.01, 1.0e-3, 1.0e-30] {
            let (got, want) = (connectedness(&paths, &nodes, lambda), near(lambda as f64));
            assert!((got - want).abs() <= 1.0e-9 && got > 0.0 || want < 1.0e-12, "lambda {lambda}: {got} vs {want}");
        }
        // Either side of the switch to rescaled weights the values agree
        for lambda in [0.12f32, 0.125, 0.13, 0.135, 0.14, 0.15] {
            let (got, want) = (connectedness(&paths, &nodes, lambda), near(lambda as f64));
            assert!((got - want).abs() <= 2.0e-6 * want, "lambda {lambda}: {got} vs {want}");
        }
        // Intact land scores exactly 1 at any lambda
        let (paths, nodes) = stream(&[(6.0, 6.0, 1.0, 1.0, &[]), (6.7, 6.7, 1.0, 0.3, &[]), (9.1, 9.1, 0.0, 0.0, &[])]);
        for lambda in [1.0e-30f32, 0.01, 0.05, 0.13, 2.0, 1.0e30] {
            assert_eq!(connectedness(&paths, &nodes, lambda), 1.0, "lambda {lambda}");
        }
    }

    // No destinations, or none with habitat area, score 0; crossed NoData nearer than the habitat does
    // not disturb the rescaled sums
    #[test]
    fn absent_destinations() {
        let (paths, nodes) = stream(&[]);
        assert_eq!(connectedness(&paths, &nodes, 2.0), 0.0);
        let (paths, nodes) = stream(&[(1.0, 1.0, 0.0, 0.0, &[f32::NAN])]);
        assert_eq!(connectedness(&paths, &nodes, 2.0), 0.0);
        assert_eq!(beri_score(&paths, &nodes, 1, 2.0, &mut Vec::new()), 0.0);
        let (paths, nodes) = stream(&[(1.0, 1.0, 0.0, 0.0, &[f32::NAN]), (900.0, 900.0, 1.0, 1.0, &[1.0])]);
        assert_eq!(connectedness(&paths, &nodes, 0.01), 1.0);
        assert_eq!(beri_score(&paths, &nodes, 1, 0.01, &mut Vec::new()), 1.0);
    }

    // BERI: underflow, a missing current climate and unrepresentable ratios are told apart
    #[test]
    fn far_beri() {
        let mut sums = Vec::new();
        // Two scenarios: the ratio of the sums, exponents of about 1000 lambda^-2 / 283.465
        let (paths, nodes) = stream(&[(40.0, 30.0, 0.5, 2.0, &[0.9, 0.6]), (45.0, 45.0, 1.0, 1.0, &[0.8, f32::NAN])]);
        for lambda in [0.1f64, 0.17, 0.2, 1.0] {
            let x = |d: f64| (d * d - 900.0) / (lambda * lambda * DENOM_VAL as f64);
            let (a, b, d) = ((-x(40.0)).exp(), (-x(45.0)).exp(), 1.8 + (-x(45.0)).exp() * 0.8);
            let (now, then) = (a * 0.9 + b * 0.8, a * 0.6);
            let want = 0.5 * (0.5 * (now + then) + now.min(then)) / d;
            let got = beri_score(&paths, &nodes, 2, lambda as f32, &mut sums);
            assert!((got - want).abs() <= 1.0e-6, "lambda {lambda}: {got} vs {want}");
        }
        // No current climate anywhere: 0, not a ratio
        let (paths, nodes) = stream(&[(1.0, 1.0, 1.0, 1.0, &[f32::NAN, 0.9])]);
        assert_eq!(beri_score(&paths, &nodes, 2, 2.0, &mut sums), 0.0);
        // Future similarity above the current one gives a score above 1
        let (paths, nodes) = stream(&[(1.0, 1.0, 1.0, 1.0, &[0.25, 0.75])]);
        assert!((beri_score(&paths, &nodes, 2, 2.0, &mut sums) - 1.5).abs() < 1.0e-6);
        // A near cell with future climates only, and the current climate hundreds of lambdas away: the
        // current scenario still bounds the minimum, but the mean is beyond any float
        let (paths, nodes) = stream(&[(1.0, 1.0, 1.0, 1.0, &[f32::NAN, 0.9]), (900.0, 900.0, 1.0, 1.0, &[1.0, 1.0])]);
        assert!(beri_score(&paths, &nodes, 2, 0.5, &mut sums).is_infinite());
        assert!(beri_score(&paths, &nodes, 2, 20.0, &mut sums).is_finite());
    }

    // The aggregate over scenarios is half their mean and half their minimum
    #[test]
    fn scenario_minimax() {
        assert_eq!(minimax(&[0.5]), 0.5);
        assert_eq!(minimax(&[1.0, 0.25, 0.75, 0.0]), 0.25);
    }
}
