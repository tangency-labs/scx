// Written for solidcorex. Apache-2.0.
// The options are the pin's at commit 42939542c5 (`longest` of `sweep/loft_sections/runs.rs`), gathered in one
// value. Upstream record: Upstream: none (not in SMLib).

//! The rules a loft can be made by ([`LoftRules`]).

/// How far below the longest length, against its size, a piece still counts as longest (the pin's
/// `SAME_LENGTH`): well above the rounding of two halves of one curve.
const SAME_LENGTH: f64 = 1e-9;

/// The rules a loft is made by where more than one gives a sound body: each is a choice of its
/// caller and says nothing of the sections. With none asked for a loft is as it was before this
/// kernel had the choice, bit for bit.
///
/// A caller that makes a loft again as it was made stores the ones it was made with.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
#[allow(clippy::struct_excessive_bools)] // each a rule of its own, asked for alone
pub struct LoftRules {
    /// Where an open section has fewer curves than another its longest one is cut in half. With this
    /// rule, at each split that is the last piece whose measured length is at least `(1 - 1e-9)` times
    /// the longest in that section.
    ///
    /// **A new loft should ask for it.** Without it (the default, which keeps the lofts made before)
    /// the last bit of the two lengths says which is cut. The two halves of a line are such a pair,
    /// so a line met by three curves is cut into quarter, quarter, half or half, quarter, quarter as
    /// its ends round, and a sketch moved by a millionth of the resolution can come out as the other
    /// surface. With it the last half is cut however the two round. Pieces whose lengths differ by
    /// about one part in 1e9 still change places where they cross that share.
    ///
    /// Closed sections are never cut in half: it changes nothing there.
    pub steady_halves: bool,
    /// Whether the sections are spaced along the loft by the distances between their weighted
    /// control points, `(w x, w y, w z, w)`, in place of the points themselves.
    ///
    /// **The loft then depends on where the origin is**: the same sections moved together can give
    /// another surface between them. A new loft has no use for it.
    ///
    /// The two differ where the control points' weights change from one section to the next, as those
    /// of an arc do that turns by another angle there; sections all of lines, or all of whole circles,
    /// are spaced the same either way. Along rails every wire of the loft is spaced so, in place of
    /// by its way along the rails; where that leaves a station no way past the wire before it the
    /// loft is refused ([`LoftRefusal::StationsTogether`](super::LoftRefusal::StationsTogether)).
    ///
    /// Along one rail that turns between two sections the loft stays the one it was too: no section is laid
    /// in at the turn, and its size there is off as it was. A new loft keeps the turns.
    ///
    /// A loft whose sections move as [`Loft::with_motions`](super::Loft::with_motions) says is at the
    /// parameters given there, and not spaced at all.
    ///
    /// It is an earlier way to space a loft, for one made so to be made again.
    pub weighted_spacing: bool,
    /// Whether each control point of a square end ([`LoftEnd::Square`](super::LoftEnd::Square))
    /// leaves by its own distance to the next section, in place of all by their mean.
    ///
    /// A circle's control points lie off it by different amounts, so between two circles that are not
    /// alike the walls then bulge unevenly round them. It is an earlier
    /// way to leave a section, for a loft made so to be made again. It
    /// changes nothing at a free end, a leave, or an end with a draft.
    pub own_end_speeds: bool,
    /// Whether a station of a loft along three rails or more may lean: moved to its rails it
    /// keeps what their points stand off its plane, in place of being fitted within its plane and
    /// carried to them.
    ///
    /// It is an earlier fit, for a loft made so to be made again. It changes nothing along one or two rails.
    pub leaning_stations: bool,
}

impl LoftRules {
    /// None asked for.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            steady_halves: false,
            weighted_spacing: false,
            own_end_speeds: false,
            leaning_stations: false,
        }
    }

    /// With [`Self::steady_halves`] as given.
    #[must_use]
    pub const fn with_steady_halves(self, steady_halves: bool) -> Self {
        Self {
            steady_halves,
            ..self
        }
    }

    /// With [`Self::weighted_spacing`] as given.
    #[must_use]
    pub const fn with_weighted_spacing(self, weighted_spacing: bool) -> Self {
        Self {
            weighted_spacing,
            ..self
        }
    }

    /// With [`Self::own_end_speeds`] as given.
    #[must_use]
    pub const fn with_own_end_speeds(self, own_end_speeds: bool) -> Self {
        Self {
            own_end_speeds,
            ..self
        }
    }

    /// With [`Self::leaning_stations`] as given.
    #[must_use]
    pub const fn with_leaning_stations(self, leaning_stations: bool) -> Self {
        Self {
            leaning_stations,
            ..self
        }
    }

    /// Which of `lengths` is the longest one, the last of equal ones, equal as
    /// [`Self::steady_halves`] says: `None` for no lengths.
    pub(super) fn longest(self, lengths: impl Iterator<Item = f64> + Clone) -> Option<usize> {
        let most = lengths.clone().max_by(f64::total_cmp)?;
        let least = if self.steady_halves {
            most * (1.0 - SAME_LENGTH)
        } else {
            most
        };
        lengths
            .enumerate()
            .filter(|(_, l)| l.total_cmp(&least).is_ge())
            .last()
            .map(|(i, _)| i)
    }
}

#[cfg(test)]
mod tests {
    use super::LoftRules;

    /// The last piece at least `1 - 1e-9` of the longest, and without the rule the last of the
    /// longest: a difference of 2e-10 across that share still changes the piece.
    #[test]
    fn the_last_piece_within_a_billionth_of_the_longest_is_cut() {
        let asked = |steady, lengths: &[f64]| {
            LoftRules::new()
                .with_steady_halves(steady)
                .longest(lengths.iter().copied())
        };
        for (lengths, steady, plain) in [
            ([1.0, 1.0], 1, 1),
            ([1.0, 1.0 - 5e-10], 1, 0),
            ([1.0 - 5e-10, 1.0], 1, 1),
            ([1.0, 0.999_999_999_1], 1, 0),
            ([1.0, 0.999_999_998_9], 0, 0),
        ] {
            assert_eq!(asked(true, &lengths), Some(steady), "{lengths:?}");
            assert_eq!(asked(false, &lengths), Some(plain), "{lengths:?}");
        }
        assert_eq!(asked(true, &[]), None);
    }
}
