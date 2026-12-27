// Written for solidcorex. Apache-2.0.
//! `hash.rs`: `Rng` and `mix`, judged by the truth alone (80 QK12b): `Rng` is `SplitMix64`
//! (Steele, Lea and Flood, "Fast splittable pseudorandom number generators", OOPSLA 2014),
//! so every draw is held to a reference written here from the paper's definition, and that
//! reference to the published first outputs of seed 0. `mix` of one word is the first draw
//! of `Rng::new` on it (its documented identity).

use crate::harness::Law;
use crate::holds;

/// `SplitMix64` from the paper: add the golden-ratio increment, then the output mix.
struct Reference(u64);

impl Reference {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// The top 53 bits as a fraction in `[0, 1)`: exact.
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / 9_007_199_254_740_992.0
    }
}

/// The first outputs of `SplitMix64` from seed 0, as published with the reference code
/// (Vigna's `splitmix64.c`).
const SEED0: [u64; 3] = [
    0xE220_A839_7B1D_CDAF,
    0x6E78_9E6A_A1B9_65F4,
    0x06C4_5D18_8009_454F,
];

type Draws = (Vec<u64>, Vec<f64>, Vec<f64>);

/// The reference's draws: `k` of each kind, in the order the test takes them.
fn reference(seed: u64, k: usize) -> Draws {
    let mut r = Reference(seed);
    let u = (0..k).map(|_| r.next_u64()).collect();
    let f = (0..k).map(|_| r.next_f64()).collect();
    let s = (0..k).map(|_| 2.0 * r.next_f64() - 1.0).collect();
    (u, f, s)
}

fn same_bits(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

fn splitmix64() -> Law<(u64, usize), Draws> {
    Law::new("SplitMix64 as published", |&(seed, n), got| {
        let mut r = Reference(0);
        let first: Vec<u64> = (0..3).map(|_| r.next_u64()).collect();
        if first != SEED0 {
            return Err(format!("the reference is not SplitMix64: {first:x?}"));
        }
        let want = reference(seed, n.min(12));
        if got.0 == want.0 && same_bits(&got.1, &want.1) && same_bits(&got.2, &want.2) {
            Ok(())
        } else {
            Err(format!("the reference draws {want:?}"))
        }
    })
}

// The first draws of each kind from `seed`, `n` of them (at most 12).
holds!(rng_sequence, splitmix64, |seed: u64, n: usize| {
    let mut r = scx_base::hash::Rng::new(seed);
    let k = n.min(12);
    (
        (0..k).map(|_| r.next_u64()).collect::<Vec<_>>(),
        (0..k).map(|_| r.next_f64()).collect::<Vec<_>>(),
        (0..k).map(|_| r.next_signed_unit()).collect::<Vec<_>>(),
    )
});

fn default_seed() -> Law<(), u64> {
    Law::new("the documented default seed", |_, &s| {
        if s == 0x5EED_5EED_5EED_5EED {
            Ok(())
        } else {
            Err(format!("{s:#x}"))
        }
    })
}

holds!(rng_default_seed, default_seed, || {
    scx_base::hash::Rng::DEFAULT_SEED
});

fn first_draw() -> Law<(u64,), u64> {
    Law::new(
        "mix(&[s]) is SplitMix64's first draw from s",
        |&(seed,), &h| {
            let want = Reference(seed).next_u64();
            if h == want {
                Ok(())
            } else {
                Err(format!("the first draw is {want:#x}"))
            }
        },
    )
}

holds!(mix_one_word, first_draw, |seed: u64| scx_base::hash::mix(
    &[seed]
));
