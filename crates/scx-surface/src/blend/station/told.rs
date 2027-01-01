// Written for solidcorex. Apache-2.0.
//! Whether a section's speeds at the nodes of a part and of its two halves tell the part's length
//! ([`told`]). They are samples: a section that waves between all of them is not seen, so no answer here
//! is a bound (`Owed::ChamferAlong`).

/// How far, as a part of the chord, two readings of one part's length may be apart ([`told`]).
const AGREE: f64 = 1e-9;

/// How far, as a part of the part's mean speed, a speed at a half's node may be from the one the whole's
/// nodes lead to ([`told`]). The error of a length that agrees goes with the square of it for a wave the
/// nodes see, so it is far wider than [`AGREE`].
const FOLLOWS: f64 = 1e-4;

/// The weights of the one rule on all the nodes of a part, its own and its halves', that is exact for
/// every polynomial through them: at each node of [`super::GAUSS8`] of the part itself, and at each of its
/// nearer half. Its farther half's are the nearer's, back to front.
const ALL8: [(f64, f64); 8] = [
    (-0.001_261_195_885_261_580_1, 0.025_848_274_729_896_878),
    (-0.015_515_010_136_836_188, 0.057_957_361_486_451_84),
    (0.090_742_607_212_363_797, 0.098_109_213_886_712_105),
    (-1.752_100_635_118_867_2, 0.042_181_165_139_515_933),
    (-1.752_100_635_118_867_2, -0.031_928_577_774_940_269),
    (0.090_742_607_212_363_797, 0.977_320_829_401_479_59),
    (-0.015_515_010_136_836_188, 1.814_300_247_279_616_3),
    (-0.001_261_195_885_261_580_1, -0.805_654_280_220_131_24),
];

/// [`ALL8`] for [`super::GAUSS4`].
const ALL4: [(f64, f64); 4] = [
    (-0.010_952_030_277_087_269, 0.091_602_985_069_533_159),
    (-0.942_937_337_008_761_75, 0.181_436_912_071_104_78),
    (-0.942_937_337_008_761_75, 1.127_131_455_392_567_9),
    (-0.010_952_030_277_087_269, 0.053_718_014_752_643_227),
];

/// [`ALL8`] for [`super::GAUSS3`].
const ALL3: [(f64, f64); 3] = [
    (-0.049_302_549_302_549_303, 0.157_991_264_052_846_87),
    (1.375_661_375_661_375_7, 0.318_705_259_881_730_47),
    (-0.049_302_549_302_549_303, -0.615_224_662_462_715_86),
];

/// Whether the speeds at the `nodes` of a part, `whole`, and of its two halves, `near` and `far`, tell its
/// length, which is `part` times their mean, each list by growing node. Three things have to hold, for two
/// sums can agree by chance and both be wrong (a quartic made for it was 0.021 mm off):
///
/// - the whole's nodes and the halves' give one length;
/// - so does the rule on all of them together;
/// - the speed at each of the halves' nodes is where the whole's lead to, as one polynomial.
pub(super) fn told(
    nodes: &[(f64, f64)],
    [whole, near, far]: [&[f64]; 3],
    part: f64,
    chord: f64,
) -> bool {
    let sum = |v: &[f64]| -> f64 { nodes.iter().zip(v).map(|((_, w), v)| w * v).sum() };
    let (one, two) = (sum(whole), 0.5 * (sum(near) + sum(far)));
    let off = |other: f64| part * (other - two).abs();
    let least = AGREE * chord;
    if off(one) > least {
        return false;
    }
    let all: &[(f64, f64)] = match nodes.len() {
        8 => &ALL8,
        4 => &ALL4,
        3 => &ALL3,
        _ => return false,
    };
    let own: f64 = all.iter().zip(whole).map(|((w, _), v)| w * v).sum();
    let nearer: f64 = all.iter().zip(near).map(|((_, w), v)| w * v).sum();
    let farther: f64 = all.iter().rev().zip(far).map(|((_, w), v)| w * v).sum();
    if off(own + nearer + farther) > least {
        return false;
    }
    let led = |x: f64| -> f64 {
        let term = |(i, (&(xi, _), v)): (usize, (&(f64, f64), &f64))| {
            let others = nodes.iter().enumerate().filter(|(j, _)| *j != i);
            others.fold(*v, |p, (_, &(xj, _))| p * (x - xj) / (xi - xj))
        };
        nodes.iter().zip(whole).enumerate().map(term).sum()
    };
    let follows = |from: f64, half: &[f64]| {
        let mut read = nodes.iter().zip(half);
        read.all(|(&(x, _), v)| (led(from + 0.5 * x) - v).abs() <= FOLLOWS * one)
    };
    follows(0.0, near) && follows(0.5, far)
}

#[cfg(test)]
mod tests {
    use super::super::{GAUSS3, GAUSS4, GAUSS8};
    use super::*;

    /// `told` of a part one long, on a chord of one, for the speed `f`.
    fn asked(nodes: &[(f64, f64)], f: impl Fn(f64) -> f64) -> bool {
        let read = |from: f64, part: f64| -> Vec<f64> {
            nodes.iter().map(|(x, _)| f(from + part * x)).collect()
        };
        let lists = [read(0.0, 1.0), read(0.0, 0.5), read(0.5, 0.5)];
        told(nodes, [&lists[0], &lists[1], &lists[2]], 1.0, 1.0)
    }

    /// The rule on all the nodes is exact up to the degree it is made for, and a polynomial the whole's
    /// nodes carry is told by them; one a degree above it is not, though the sums agree.
    #[test]
    fn what_the_nodes_carry_is_told_and_no_more() {
        for (nodes, all) in [
            (&GAUSS3[..], &ALL3[..]),
            (&GAUSS4[..], &ALL4[..]),
            (&GAUSS8[..], &ALL8[..]),
        ] {
            let n = nodes.len();
            for (k, over) in (0..3 * n).zip(1_u32..) {
                let power = |x: f64| (0..k).fold(1.0, |p, _| p * (2.0 * x - 1.0));
                let both = all.iter().zip(nodes).zip(all.iter().rev());
                let sum: f64 = both
                    .map(|(((own, near), (x, _)), (_, far))| {
                        own * power(*x) + near * power(0.5 * x) + far * power(0.5 + 0.5 * x)
                    })
                    .sum();
                let truth = if k % 2 == 0 {
                    1.0 / f64::from(over)
                } else {
                    0.0
                };
                assert!((sum - truth).abs() < 1e-13, "{n}, {k}: {sum} for {truth}");
                let slight = asked(nodes, |x| 1.0 + 0.1 * power(x));
                assert!(slight == (k < n) || k > n, "{n}, {k}");
            }
        }
    }
}
