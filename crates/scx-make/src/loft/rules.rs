// Written for solidcorex. Apache-2.0.
// The options are the pin's at commit 42939542c5 (`longest` of `sweep/loft_sections/runs.rs`), gathered in one
// value. Upstream record: Upstream: none (not in SMLib).

//! The rules a loft can be made by ([`LoftRules`]).
//!
//! Read `docs/17-loft-decisions.md` before you change how a loft is spaced.

use super::error::{LoftError, LoftRefusal};

/// How far below the longest length, against its size, a piece still counts as longest (the pin's
/// `SAME_LENGTH`): well above the rounding of two halves of one curve.
const SAME_LENGTH: f64 = 1e-9;

/// The rules a loft is made by where more than one gives a sound body: each is a choice of its
/// caller and says nothing of the sections.
///
/// There is no default: a caller says whether the loft is a new one ([`LoftRules::for_new_loft`]) or
/// one made before ([`LoftRules::as_saved`], none asked for, and then the rules stored with it). It
/// stores with every loft the rules it was made by, each by itself, and makes it again by those.
///
/// The wall alone between two whole circles ([`loft_uncapped`](super::loft_uncapped)) is the one
/// place where a rule changes how a wall is written and not its shape: with [`Self::curve_spacing`],
/// [`Self::cubic_ends`] or [`Self::whole_curves`], or with no rule at all, it is a cone, and with
/// [`Self::steady_halves`] or another older rule alone a spline, as those lofts were written before.
/// [`Self::mitre_chords`], [`Self::curve_spacing_at_ends`] and [`Self::leave_from_free`] have no bearing
/// on this choice.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
#[allow(clippy::struct_excessive_bools)] // each a rule of its own, asked for alone
pub struct LoftRules {
    /// Where an open section has fewer curves than another its longest one is cut in half. With this
    /// rule, at each split that is the last piece whose measured length is at least `(1 - 1e-9)` times
    /// the longest in that section.
    ///
    /// **A new loft should ask for it.** Without it (which keeps the lofts made before)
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
    /// Whether three or more curved sections are spaced along the loft by the distances between
    /// points on their curves, in place of their control points. **A new loft should ask for it.**
    ///
    /// The control points of an arc lie off it, by more the wider it turns, so without this rule the
    /// spacing depends on how a circle was drawn: whole, or in three arcs. With it
    /// it doesn't for circles on one axis. Off one axis it still goes by where the circles start and
    /// into how many arcs they are cut, as without the rule and as in solidcore. (And where
    /// the wall so spaced would leave the space between the end planes, which wall is taken instead
    /// can depend on where a circle starts, on one axis too.)
    ///
    /// It is for a loft of closed sections on parallel planes, solid or walls alone, whose ends are free.
    /// One with an end that leaves at an angle or with a strength, or is square or drafted, is spaced so
    /// only with [`Self::curve_spacing_at_ends`] too. Two sections are at 0 and 1 either way, sections of straight lines and splines
    /// without weights are spaced by their control points either way, and it changes nothing along
    /// rails (but for which walls [`Self::own_walls`] finds them on), with motions, corners or folds, to a
    /// point, on planes that lean to each other, or on a surface loft
    /// ([`loft_sheet`](super::loft_sheet)).
    ///
    /// **A section's weights count by their ratios alone**: all of one section multiplied by one number
    /// draw the same curve and give the same loft, up to rounding. Without this rule they can give another one or none.
    ///
    /// A section whose least and greatest weights are alike to a part in 1e12 is one without weights. The spacing
    /// jumps there: control points that lie far off a curve space it themselves where the weights are
    /// alike, and by the curve where one differs by 2e-12. The poles of quarter circles with weights of 1
    /// throughout, widths 20, 10 and 20 at 0, 5 and 40, give 18,967.7 mm³, and with a middle weight
    /// of `1 + 2e-12` 17,891.0. So an edit of a weight that is too small to see can change the wall.
    ///
    /// Not together with [`Self::weighted_spacing`], which spaces them another way: every operation that
    /// takes rules refuses the two before it reads its sections
    /// ([`LoftRefusal::TwoSpacings`](super::LoftRefusal::TwoSpacings)).
    pub curve_spacing: bool,
    /// Whether an end of a capped loft ([`loft_capped`](super::loft_capped)) that leaves toward its
    /// neighbour, as the wall would else dip behind it, leaves by a cubic however few sections there
    /// are, in place of a quadratic through three. **A new loft should ask for it.**
    ///
    /// Changes nothing where a lower degree than 3 is asked for, and nothing in
    /// [`loft`](super::loft), whose ends always leave so.
    pub cubic_ends: bool,
    /// Whether the sections are read as the curves they are drawn along: a vertex between two parts of
    /// one line, one circle or one ellipse does not count, though it still ends a face. **A new loft
    /// should ask for it.**
    ///
    /// Without it a circle in two halves is another section than the circle, and the skin that is
    /// taken where one would leave the space between the end planes goes by where a circle starts.
    /// With it that choice does not, but the spacing of circles off one axis still does
    /// ([`Self::curve_spacing`]).
    ///
    /// What should run to a point inside a side is held there by a connector
    /// ([`loft_connectors`](super::loft_connectors)).
    pub whole_curves: bool,
    /// Whether a loft along two rails or more that all run along the walls its sections have without
    /// rails is that loft, however far round the sections the rails go. **A new loft should ask for
    /// it.**
    /// Whether a loft along two rails or more that all run on the walls of the loft without rails is
    /// that loft, however far round the sections the rails go. That loft is the one made of the same
    /// sections by the same rules, spaced and ended as they say. **A new loft should ask for it.**
    ///
    /// Without it each rail guides one point of the sections, which goes evenly from where the rail
    /// meets one to where it meets the next, the shorter way unless the rails would pass, and smooth
    /// sections begin where the first rail meets them. A rail that goes round the sections by another
    /// way or at another pace then pulls the loft off the walls it lies on: a tube of radius 8 along
    /// two rails that go a quarter round it is 2.3 too narrow half way up by the stretch fit.
    ///
    /// Off those walls the rails still guide the loft. Each is then asked which way round it goes, also
    /// where the shorter way keeps the rails apart, and a loft whose rails don't tell is refused
    /// ([`LoftRefusal::TurnUndecided`](super::LoftRefusal::TurnUndecided)).
    ///
    /// It changes nothing where the loft follows its rails with no station between its sections;
    /// nothing along one rail, and nothing on a surface loft or one through curves in space. Two rails
    /// that would be refused without it are asked whether they run on the walls either way.
    pub own_walls: bool,
    /// Whether a station takes the same share of a rail's chord and of the
    /// slope of a pipe's mitre. **A new loft should ask for it.**
    ///
    /// For two equal circles and one scaling rail winding along two straight
    /// legs. The mitre bisects the legs of the pipe. An [outline](super::loft_rails)
    /// already follows the chords between matched points. With [curves](super::loft_rails_space_by)
    /// the intermediate stations follow them too. Otherwise the plane of a
    /// station can meet the rail too far along it and shift the whole section.
    ///
    /// It doesn't matter where the two circles start, which way they run or what weights they have:
    /// curves are paired by how far round from the rail they are. An outline keeps the pairs it has,
    /// and where those don't wind with the rail this changes nothing.
    ///
    /// A rail that winds by more than 135 degrees in all is refused
    /// ([`LoftRefusal::TurnUndecided`](super::LoftRefusal::TurnUndecided)). That is a careful choice, the
    /// one made for other lofts that turn with a rail, and doesn't say that a wider one can't be built.
    ///
    /// A leg too short for its winding, whose wall would cross itself halfway, is refused
    /// ([`LoftRefusal::TurnsWithin`](super::LoftRefusal::TurnsWithin)). So is one that comes near to that.
    /// How near is measured, not proved, on pipes of radius 5 at tolerances from 0.0003 to 0.1. At the
    /// coarse ones it turns away a few that would be right.
    ///
    /// This changes nothing about finding a corner. It leaves open sections,
    /// other rails, lofts without a mitre and [the earlier spacing](Self::weighted_spacing)
    /// alone. A saved loft without this rule keeps its former mitre and stations.
    pub mitre_chords: bool,
    /// Whether [`Self::curve_spacing`] is also for a loft with an end that leaves at an angle or with a
    /// strength, or is square or drafted. **A new loft should ask for both.**
    ///
    /// Without it such a loft is spaced by its control points, whatever `curve_spacing` says. Version
    /// 0.11.0 made them so: a loft stored by it has `curve_spacing` and not this rule, and must not be given
    /// it when it is made again. Without `curve_spacing` it changes nothing.
    ///
    /// A wall that folds, crosses itself or turns too sharply for an edge with what its ends ask, so spaced,
    /// is refused and not spaced by the control points instead
    /// ([`LoftRefusal::LeaveFolds`](super::LoftRefusal::LeaveFolds),
    /// [`LoftRefusal::BackThroughEnd`](super::LoftRefusal::BackThroughEnd),
    /// [`LoftRefusal::WallsCross`](super::LoftRefusal::WallsCross),
    /// [`LoftRefusal::HeldTooSharp`](super::LoftRefusal::HeldTooSharp)). Where it would leave the space
    /// between the end planes it is taken by the planes' heights first, as without the rule.
    ///
    /// Between ends that are free, square or drafted of order 1, one that runs through itself or back
    /// through an end section is made again as one between free ends is, of cubics from section to
    /// section at the planes' heights, its ends held as asked. It is refused, for what it was, where that wall is not
    /// proved to rise all the way or is wrong too: a held end that goes more than some three times as
    /// far as the gap beside it runs past the next section and back.
    pub curve_spacing_at_ends: bool,
    /// Whether an end that leaves at an angle or with a strength ([`LoftEnd::Leave`](super::LoftEnd::Leave))
    /// turns the wall the loft has with free ends, as that one is built. **A new loft should ask for it.**
    ///
    /// A free wall that would dip behind an end section leaves toward its neighbour instead, and one that
    /// still runs through itself is made again by the planes' heights. Without this rule the angle and the
    /// strength are measured from the wall before any of that, which nobody sees: an angle of almost 0
    /// then jumps to another loft, and [`loft_end_frames`](super::loft_end_frames) shows an arrow
    /// that the body doesn't follow. With it an angle near 0 and a strength near 1 give a wall near the free
    /// one, and a loft whose free wall is refused is refused for the same reason.
    ///
    /// Where the two walls are the same, as where the sections widen or narrow gently, it changes nothing.
    /// Such a loft is spaced as the free one is, by [`Self::curve_spacing`], whether or not
    /// [`Self::curve_spacing_at_ends`] is asked for too. Where the free wall is one made again, only the
    /// pieces beside the end sections are turned, and it is refused
    /// ([`LoftRefusal::LeaveFolds`](super::LoftRefusal::LeaveFolds)) where it is not proved to rise all
    /// the way then. Nothing changes for square or drafted ends, on a surface loft
    /// ([`loft_sheet`](super::loft_sheet)), whose free wall is never made again, or to a point.
    pub leave_from_free: bool,
}

impl LoftRules {
    /// The rules for a loft that is made for the first time: [`Self::steady_halves`],
    /// [`Self::curve_spacing`], [`Self::cubic_ends`], [`Self::whole_curves`], [`Self::own_walls`],
    /// [`Self::mitre_chords`], [`Self::curve_spacing_at_ends`] and [`Self::leave_from_free`].
    #[must_use]
    pub const fn for_new_loft() -> Self {
        Self::as_saved()
            .with_steady_halves(true)
            .with_curve_spacing(true)
            .with_cubic_ends(true)
            .with_whole_curves(true)
            .with_own_walls(true)
            .with_mitre_chords(true)
            .with_curve_spacing_at_ends(true)
            .with_leave_from_free(true)
    }

    /// None asked for: the rules of a loft that was made before and has none stored with it.
    ///
    /// A loft that is made again starts here, and each rule stored with it is asked for on top, by
    /// itself. A rule that isn't stored stays off: that another one is stored says nothing of it.
    #[must_use]
    pub const fn as_saved() -> Self {
        Self {
            steady_halves: false,
            weighted_spacing: false,
            own_end_speeds: false,
            leaning_stations: false,
            curve_spacing: false,
            cubic_ends: false,
            whole_curves: false,
            own_walls: false,
            mitre_chords: false,
            curve_spacing_at_ends: false,
            leave_from_free: false,
        }
    }

    /// Refused where two of them contradict each other.
    pub(super) const fn check(self) -> Result<(), LoftError> {
        if self.weighted_spacing && self.curve_spacing {
            return Err(LoftError::Refused(LoftRefusal::TwoSpacings));
        }
        Ok(())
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

    /// With [`Self::curve_spacing`] as given.
    #[must_use]
    pub const fn with_curve_spacing(self, curve_spacing: bool) -> Self {
        Self {
            curve_spacing,
            ..self
        }
    }

    /// With [`Self::cubic_ends`] as given.
    #[must_use]
    pub const fn with_cubic_ends(self, cubic_ends: bool) -> Self {
        Self { cubic_ends, ..self }
    }

    /// With [`Self::whole_curves`] as given.
    #[must_use]
    pub const fn with_whole_curves(self, whole_curves: bool) -> Self {
        Self {
            whole_curves,
            ..self
        }
    }

    /// With [`Self::own_walls`] as given.
    #[must_use]
    pub const fn with_own_walls(self, own_walls: bool) -> Self {
        Self { own_walls, ..self }
    }

    /// With [`Self::mitre_chords`] as given.
    #[must_use]
    pub const fn with_mitre_chords(self, mitre_chords: bool) -> Self {
        Self {
            mitre_chords,
            ..self
        }
    }

    /// With [`Self::curve_spacing_at_ends`] as given.
    #[must_use]
    pub const fn with_curve_spacing_at_ends(self, curve_spacing_at_ends: bool) -> Self {
        Self {
            curve_spacing_at_ends,
            ..self
        }
    }

    /// With [`Self::leave_from_free`] as given.
    #[must_use]
    pub const fn with_leave_from_free(self, leave_from_free: bool) -> Self {
        Self {
            leave_from_free,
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
            LoftRules::as_saved()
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
