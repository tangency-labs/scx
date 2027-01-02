// Written for solidcorex (docs/01-architecture.md §8.1, docs/07-conventions.md §7). `Rng` is
// solidcore's `kernel::Rng` at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8, the same
// sequence for the same seed (checked by the difftest).
//! The one fixed hash, and the random-number generator built on it.
//!
//! Every hash whose value can reach a result is [`mix`] (`SplitMix64` mixing, Steele, Lea and
//! Flood, "Fast splittable pseudorandom number generators", OOPSLA 2014). [`FixedState`]
//! puts it under a `HashMap` or `HashSet` for lookups. `DefaultHasher` and `RandomState`
//! are for tests only.
//!
//! [`Rng`] is `SplitMix64`. An operation never shares a stream: it starts its own generator
//! as `Rng::new(mix(&[seed, op, entity]))`, so its draws do not depend on what ran before
//! or on how work was scheduled.
//!
//! The same bits come out on every target: only wrapping integer arithmetic is used. The
//! one limit, for keys that hold slices of integers, is at [`FixedHasher`].

use core::hash::{BuildHasher, Hasher};

/// `SplitMix64`'s increment (the golden ratio in 64 bits).
const GAMMA: u64 = 0x9E37_79B9_7F4A_7C15;

/// `SplitMix64`'s output function: a bijection of `u64` with full avalanche.
#[must_use]
pub const fn finalize(z: u64) -> u64 {
    let z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    let z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// The fixed hash of a sequence of words: starting from 0, each word is xored in, then
/// the state takes one `SplitMix64` step (`finalize(h ^ w + GAMMA)`). Order matters, and
/// `mix(&[s])` is the first draw of `Rng::new(s)`.
#[must_use]
pub fn mix(words: &[u64]) -> u64 {
    words
        .iter()
        .fold(0, |h, &w| finalize((h ^ w).wrapping_add(GAMMA)))
}

/// A [`Hasher`] over [`mix`]: each `u64` written is one word. Bytes are taken eight at a
/// time, little-endian, the last chunk zero-padded and followed by the byte count. Every
/// integer goes in by its value, so the same calls give the same value on every target.
///
/// The calls are up to the key's `Hash`. For the integers of a slice, an array or a `Vec`
/// the standard library writes their bytes in memory: `[u64; 3]` has another hash on a
/// big-endian target, and `[usize; 3]` on a 32-bit one too. That changes nothing for a map
/// that is only looked up. A hash that is kept, or compared between targets, has to take such
/// integers one by one, or as the words of [`mix`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FixedHasher {
    state: u64,
}

impl Hasher for FixedHasher {
    fn finish(&self) -> u64 {
        self.state
    }

    fn write(&mut self, bytes: &[u8]) {
        let (chunks, rest) = bytes.as_chunks::<8>();
        for c in chunks {
            self.write_u64(u64::from_le_bytes(*c));
        }
        if !rest.is_empty() {
            let mut w = [0u8; 8];
            for (d, s) in w.iter_mut().zip(rest) {
                *d = *s;
            }
            self.write_u64(u64::from_le_bytes(w));
        }
        self.write_u64(bytes.len() as u64);
    }

    fn write_u64(&mut self, w: u64) {
        self.state = finalize((self.state ^ w).wrapping_add(GAMMA));
    }

    fn write_usize(&mut self, w: usize) {
        self.write_u64(w as u64);
    }

    fn write_isize(&mut self, w: isize) {
        self.write_i64(w as i64);
    }

    fn write_u32(&mut self, w: u32) {
        self.write_u64(u64::from(w));
    }

    fn write_u16(&mut self, w: u16) {
        self.write(&w.to_le_bytes());
    }

    fn write_u128(&mut self, w: u128) {
        self.write(&w.to_le_bytes());
    }
}

/// The [`BuildHasher`] of [`FixedHasher`], for `HashMap::with_hasher(FixedState)`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FixedState;

impl BuildHasher for FixedState {
    type Hasher = FixedHasher;
    fn build_hasher(&self) -> FixedHasher {
        FixedHasher::default()
    }
}

/// Deterministic pseudo-random generator: `SplitMix64`. Tiny, no dependencies, passes
/// `BigCrush`, the same on every target, and `Send`. Not cryptographic.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Rng {
    state: u64,
}

impl Rng {
    /// The default seed (solidcore's `Rng::DEFAULT_SEED`).
    pub const DEFAULT_SEED: u64 = 0x5EED_5EED_5EED_5EED;

    /// A generator from `seed`. Equal seeds give equal sequences.
    #[must_use]
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    /// The next 64 random bits.
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(GAMMA);
        finalize(self.state)
    }

    /// A uniform `f64` in `[0, 1)`, from the top 53 bits.
    #[allow(clippy::cast_precision_loss)] // 53 bits: exact
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// A uniform `f64` in `[-1, 1)`: `2 * next_f64() - 1`.
    pub fn next_signed_unit(&mut self) -> f64 {
        2.0 * self.next_f64() - 1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn rng_matches_the_reference_sequence() {
        // SplitMix64 from seed 0 (the reference implementation's first three outputs).
        let mut r = Rng::new(0);
        assert_eq!(r.next_u64(), 0xE220_A839_7B1D_CDAF);
        assert_eq!(r.next_u64(), 0x6E78_9E6A_A1B9_65F4);
        assert_eq!(r.next_u64(), 0x06C4_5D18_8009_454F);
    }

    #[test]
    fn mix_of_one_word_is_the_first_draw() {
        for s in [0, 1, Rng::DEFAULT_SEED, u64::MAX] {
            assert_eq!(mix(&[s]), Rng::new(s).next_u64());
        }
        assert_eq!(mix(&[]), 0);
        assert_ne!(mix(&[1, 2]), mix(&[2, 1]));
    }

    #[test]
    fn unit_draws_are_in_range() {
        let mut r = Rng::new(Rng::DEFAULT_SEED);
        for _ in 0..1000 {
            let u = r.next_f64();
            assert!((0.0..1.0).contains(&u));
            let s = r.next_signed_unit();
            assert!((-1.0..1.0).contains(&s));
        }
    }

    #[test]
    fn hasher_words_are_mix() {
        let mut h = FixedState.build_hasher();
        h.write_u64(7);
        h.write_u64(9);
        assert_eq!(h.finish(), mix(&[7, 9]));
        let mut b = FixedState.build_hasher();
        b.write(&[1, 2, 3]);
        assert_eq!(b.finish(), mix(&[0x03_02_01, 3]));
        let mut m: HashMap<u64, u32, FixedState> = HashMap::with_hasher(FixedState);
        m.insert(5, 1);
        assert_eq!(m.get(&5), Some(&1));
    }

    #[test]
    fn finalize_is_deterministic_and_separates_single_bit_flips() {
        use std::collections::HashSet;

        assert_eq!(finalize(0), 0);
        let mut seen = HashSet::with_hasher(FixedState);
        assert!(seen.insert(finalize(0)));
        for bit in 0..64 {
            let v = finalize(1u64 << bit);
            assert!(seen.insert(v), "collision on bit {bit}");
        }
        assert_eq!(seen.len(), 65);
    }

    #[test]
    fn fixed_hasher_handles_empty_partial_and_multichunk_bytes() {
        let hash_bytes = |bytes: &[u8]| {
            let mut h = FixedHasher::default();
            h.write(bytes);
            h.finish()
        };

        // Empty slice hashes only its length (0).
        assert_eq!(hash_bytes(&[]), mix(&[0]));
        // Exact 8-byte chunk: one little-endian word + byte count.
        let eight = [1u8, 2, 3, 4, 5, 6, 7, 8];
        assert_eq!(hash_bytes(&eight), mix(&[u64::from_le_bytes(eight), 8]));
        // Multi-chunk with trailing partial bytes (11 bytes = 8 + 3).
        let eleven = [1u8, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11];
        let tail = u64::from_le_bytes([9, 10, 11, 0, 0, 0, 0, 0]);
        assert_eq!(
            hash_bytes(&eleven),
            mix(&[u64::from_le_bytes(eight), tail, 11])
        );
        // Trailing zero bytes do not collide because the byte length is mixed in.
        assert_ne!(hash_bytes(&[1, 2]), hash_bytes(&[1, 2, 0]));
        assert_ne!(hash_bytes(&[1, 2, 0]), hash_bytes(&[1, 2, 0, 0]));

        // Typed integer writes match `mix`.
        let mut hu32 = FixedHasher::default();
        hu32.write_u32(0x1234_5678);
        assert_eq!(hu32.finish(), mix(&[0x1234_5678]));

        let mut husize = FixedHasher::default();
        husize.write_usize(42);
        assert_eq!(husize.finish(), mix(&[42]));
    }

    /// The hash of every kind of key in use stays as it is, to the bit. An array's or `Vec`'s
    /// integers come in the target's byte order, so the values are those of little-endian.
    #[cfg(target_endian = "little")]
    #[test]
    fn hashes_of_the_keys_in_use_are_pinned() {
        fn pin(key: impl core::hash::Hash, hash: u64) {
            assert_eq!(FixedState.hash_one(&key), hash);
        }
        pin(7u32, 0x63CB_E1E4_5932_0DD7);
        pin(7u64, 0x63CB_E1E4_5932_0DD7);
        pin(7usize, 0x63CB_E1E4_5932_0DD7);
        pin((7u64, true), 0xCA44_7004_3A5E_3686);
        pin((false, 1u64, 2u64, 3u64), 0x3C79_5F6E_51E6_FE9B);
        pin((1u32, 2u32, 3u64, 4u64), 0xD55C_CD4A_EB3C_CAFB);
        pin((1u64, 2u32, 3usize), 0xD073_4750_FDE3_62B3);
        pin((-1i64, 2i64, i64::MIN), 0x733E_A838_BDF3_01A6);
        pin([1u32, 2], 0x4AAA_91AA_C091_960D);
        pin([1u32, 2, 3], 0x1FAC_5B43_8A57_8117);
        pin([1u64, 2, 3], 0x076C_4692_0CBF_965D);
        pin([-1i64, 2, 3], 0x9EB4_9D52_D107_3A8D);
        pin((1u32, [1u64, 2, 3]), 0xEEE2_1541_8EB4_A870);
        pin(vec![(1u32, 2u32), (3, 4)], 0x38BA_63BC_0E99_A11E);
        pin(vec![[1u32, 2, 3], [4, 5, 6]], 0x803D_F075_22F1_2851);
        pin("edge", 0x8248_1D7A_A047_C13B);
        pin(String::from("a longer name"), 0xFFF5_193A_A7DC_9701);
        pin(None::<u32>, 0xE220_A839_7B1D_CDAF);
        pin(Some(7u32), 0x7716_DA39_CBA2_75B2);
        pin([1u8, 2, 3].as_slice(), 0xC650_C221_2B5A_85D5);
    }

    /// Every integer goes in by its value: a 32-bit `isize` as a 64-bit one, and the other
    /// widths as their little-endian bytes.
    #[test]
    fn integers_hash_by_value_on_every_target() {
        fn hash(key: impl core::hash::Hash) -> u64 {
            FixedState.hash_one(key)
        }
        for w in [0, 1, -1, -7, 0x1234_5678] {
            assert_eq!(hash(w as isize), hash(i64::from(w)), "{w}");
        }
        assert_eq!(hash(-1isize), mix(&[u64::MAX]));
        assert_eq!(hash(0x1234u16), mix(&[0x1234, 2]));
        assert_eq!(hash(-2i16), mix(&[0xFFFE, 2]));
        assert_eq!(hash((3u128 << 64) | 5), mix(&[5, 3, 16]));
        assert_eq!(hash(-2i128), mix(&[u64::MAX - 1, u64::MAX, 16]));
        // One byte, whatever the target: `bool`, and the end that `str` puts after its text.
        assert_eq!(hash(true), mix(&[1, 1]));
        assert_eq!(hash(-1i8), mix(&[0xFF, 1]));
        assert_eq!(hash('x'), mix(&[0x78]));
        assert_eq!(hash("x"), mix(&[0x78, 1, 0xFF, 1]));
    }

    /// The limit [`FixedHasher`] states: an array's integers come as the bytes the target has
    /// them in, and these are the hashes of `[1usize, 2]` for each width and byte order.
    #[test]
    fn an_array_of_integers_hashes_as_its_bytes_in_memory() {
        let hash = |bytes: &[u8]| {
            let mut h = FixedHasher::default();
            h.write_usize(2);
            h.write(bytes);
            h.finish()
        };
        let little64 = hash([1u64, 2].map(u64::to_le_bytes).as_flattened());
        let big64 = hash([1u64, 2].map(u64::to_be_bytes).as_flattened());
        let little32 = hash([1u32, 2].map(u32::to_le_bytes).as_flattened());
        let big32 = hash([1u32, 2].map(u32::to_be_bytes).as_flattened());
        assert_eq!(little64, mix(&[2, 1, 2, 16]));
        assert_eq!(big64, mix(&[2, 1 << 56, 2 << 56, 16]));
        assert_eq!(little32, mix(&[2, 1 | 2 << 32, 8]));
        assert_eq!(big32, mix(&[2, 1 << 24 | 2 << 56, 8]));
        // and the target's own is the one of its width and byte order
        let here = hash([1usize, 2].map(usize::to_ne_bytes).as_flattened());
        assert_eq!(FixedState.hash_one([1usize, 2]), here);
        assert!([little64, big64, little32, big32].contains(&here));
    }

    #[test]
    fn rng_is_deterministic_cloneable_and_well_distributed() {
        let mut a = Rng::new(Rng::DEFAULT_SEED);
        let mut b = Rng::new(Rng::DEFAULT_SEED);
        let mut c = Rng::new(Rng::DEFAULT_SEED ^ 1);
        assert_ne!(a.next_u64(), c.next_u64());
        // Advance `b` once to stay aligned with `a`, then clone.
        let _ = b.next_u64();
        let mut cloned = a.clone();

        let mut low_half = 0usize;
        let mut high_half = 0usize;
        for _ in 0..4096 {
            let u = a.next_f64();
            let s = b.next_signed_unit();
            assert_eq!(s.to_bits(), (2.0 * u - 1.0).to_bits());
            assert!((0.0..1.0).contains(&u));
            assert!((-1.0..1.0).contains(&s));
            assert_eq!(cloned.next_f64().to_bits(), u.to_bits());
            if u < 0.5 {
                low_half += 1;
            } else {
                high_half += 1;
            }
        }
        assert!(low_half > 1800 && high_half > 1800);
    }

    #[test]
    fn fixed_state_supports_map_and_set_operations() {
        use std::collections::HashSet;

        let mut map: HashMap<u64, u64, FixedState> = HashMap::with_hasher(FixedState);
        let mut set: HashSet<u64, FixedState> = HashSet::with_hasher(FixedState);
        for k in 0..64u64 {
            assert_eq!(map.insert(k, k * 3), None);
            assert!(set.insert(k));
        }
        for k in 0..64u64 {
            assert_eq!(map.get(&k), Some(&(k * 3)));
            assert!(set.contains(&k));
        }
        assert_eq!(map.insert(7, 99), Some(21));
        assert_eq!(map.remove(&7), Some(99));
        assert_eq!(map.get(&7), None);
        assert!(set.remove(&7));
        assert!(!set.contains(&7));
    }
}
