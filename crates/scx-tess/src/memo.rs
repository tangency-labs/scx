// Written for solidcorex. Apache-2.0.
//! [`Words`]: the hasher of the mesher's memo tables, keyed by the bits of the parameters and
//! points a reading was made at (PF4162).
//!
//! A memo is looked up and filled, never walked, so its order never reaches a result and its
//! hash need only spread its keys: each word is folded in with one wide multiply (the
//! product's two halves xored, as `foldhash` and `aHash` fold), and the `SplitMix64` output
//! function ([`finalize`]) mixes the state once at the end. [`FixedState`]'s
//! hasher takes a `SplitMix64` step per word and two more for an array's lengths, which a
//! memo keyed by ten words paid on every lookup.
//!
//! [`FixedState`]: scx_base::hash::FixedState

use core::hash::{BuildHasherDefault, Hasher};

use scx_base::hash::finalize;

/// The golden ratio in 64 bits, odd: the multiplier.
const GAMMA: u64 = 0x9E37_79B9_7F4A_7C15;

/// Xored in with each word, so a zero state and a zero word do not fold to zero.
const PAD: u64 = 0x2D35_8DCC_AA6C_78A5;

/// A [`Hasher`] for keys of whole words: each xored into the state, which is multiplied out
/// to 128 bits by a constant and folded back by xoring the halves; [`finalize`] at the end.
/// A plain 64-bit multiply would not do: it carries a difference in the top bit no further,
/// so a flip there and one in the next word could cancel.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Words(u64);

/// The [`Words`] hasher's builder, for a memo table.
pub(crate) type WordState = BuildHasherDefault<Words>;

impl Hasher for Words {
    fn finish(&self) -> u64 {
        finalize(self.0)
    }

    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks::<8>();
        for w in words {
            self.write_u64(u64::from_le_bytes(*w));
        }
        for &b in rest {
            self.write_u64(u64::from(b));
        }
    }

    fn write_u64(&mut self, w: u64) {
        let p = u128::from(self.0 ^ w ^ PAD) * u128::from(GAMMA);
        // Truncations meant: the product's low and high halves.
        #[allow(clippy::cast_possible_truncation)]
        let (lo, hi) = (p as u64, (p >> 64) as u64);
        self.0 = lo ^ hi;
    }

    fn write_u32(&mut self, w: u32) {
        self.write_u64(u64::from(w));
    }

    fn write_u8(&mut self, w: u8) {
        self.write_u64(u64::from(w));
    }

    fn write_usize(&mut self, w: usize) {
        self.write_u64(w as u64);
    }
}

#[cfg(test)]
mod tests {
    use core::hash::BuildHasher;

    use super::WordState;

    /// Keys that differ in one word, or in one bit of one, hash apart; the same key hashes
    /// the same.
    #[test]
    fn keys_one_bit_apart_hash_apart() {
        let s = WordState::default();
        let base = [1.5_f64.to_bits(), 2.25_f64.to_bits(), 0, 7];
        let h = s.hash_one(base);
        assert_eq!(h, s.hash_one(base));
        let mut seen = std::collections::HashSet::new();
        seen.insert(h);
        for i in 0..base.len() {
            for bit in 0..64 {
                let mut k = base;
                k[i] ^= 1 << bit;
                assert!(seen.insert(s.hash_one(k)), "word {i} bit {bit}");
            }
        }
    }
}
