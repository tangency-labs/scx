// Written for solidcorex. Apache-2.0.
//! An edge's section that keeps branches not certified to the bar (row `PF2487`).
//!
//! The replacement's own section of two new surfaces may have branches it never takes: where
//! two walls' extended offsets touch beyond a corner, branches run from the touch across the
//! work box away from the edge, and one may be off the surfaces by more than the bar. Such a
//! branch is kept, so that no other piece is taken in its place, and refused where it is
//! taken. The pieces are reached only through [`Picks::pick`], which refuses a loose one, and
//! [`Picks::certified`], which holds the certified ones alone, so no pick site can take a loose
//! branch without the refusal.

use scx_curve::Curve;
use scx_num::vector3d::Point3;
use scx_ssi::SsiError;
use scx_ssi::analytic::IntersectionCurve;

use crate::error::LocalError;
use crate::replace::ReplaceUnsupported;
use scx_brep::EdgeId;

/// A section with at least one loose branch ([`super::NewCurve::Kept`]).
#[derive(Clone, Debug)]
pub(crate) struct Kept {
    /// The certified pieces first, then the loose ones.
    pieces: Vec<IntersectionCurve>,
    /// How many of `pieces` are certified.
    sure: usize,
    /// For each loose piece, in order, the point its trace named.
    at: Vec<Point3>,
    /// Whether the section gave points only.
    only_points: bool,
}

impl Kept {
    /// The section of `certified` and `loose` pieces (each with the point its trace named).
    pub(super) fn new(
        certified: Vec<IntersectionCurve>,
        loose: Vec<(IntersectionCurve, Point3)>,
        only_points: bool,
    ) -> Self {
        let sure = certified.len();
        let (rest, at): (Vec<_>, Vec<_>) = loose.into_iter().unzip();
        let mut pieces = certified;
        pieces.extend(rest);
        Self {
            pieces,
            sure,
            at,
            only_points,
        }
    }

    /// Whether the section gave points only.
    pub(crate) fn only_points(&self) -> bool {
        self.only_points
    }

    /// The pieces, to pick from.
    pub(crate) fn picks(&self) -> Picks<'_> {
        Picks {
            pieces: &self.pieces,
            sure: self.sure,
            at: &self.at,
        }
    }
}

/// An edge's section's pieces as a pick site sees them ([`super::NewCurve::picks`]).
#[derive(Clone, Copy)]
pub(crate) struct Picks<'a> {
    pieces: &'a [IntersectionCurve],
    sure: usize,
    at: &'a [Point3],
}

impl<'a> Picks<'a> {
    /// Whether no piece is on a curve with a period.
    pub(super) fn all_open(self) -> bool {
        (self.pieces.iter()).all(|p| p.curve.domain().period().is_none())
    }

    /// Pieces all certified.
    pub(super) fn sure(pieces: &'a [IntersectionCurve]) -> Self {
        Self {
            pieces,
            sure: pieces.len(),
            at: &[],
        }
    }

    /// The piece `choose` picks out of all of them (the certified ones first), refused where
    /// it is a loose branch: [`ReplaceUnsupported::Section`] of edge `e`, cause
    /// [`SsiError::Uncertified`] at the point its trace named. `None` where `choose` picks none.
    pub(crate) fn pick(
        self,
        e: EdgeId,
        choose: impl FnOnce(&[IntersectionCurve]) -> Option<Curve>,
    ) -> Result<Option<&'a IntersectionCurve>, LocalError> {
        self.try_pick(e, |all| Ok(choose(all)))
    }

    /// [`Self::pick`] with a `choose` that may fail: its error is passed on.
    pub(crate) fn try_pick(
        self,
        e: EdgeId,
        choose: impl FnOnce(&[IntersectionCurve]) -> Result<Option<Curve>, LocalError>,
    ) -> Result<Option<&'a IntersectionCurve>, LocalError> {
        let Some(c) = choose(self.pieces)? else {
            return Ok(None);
        };
        let Some(i) = self.pieces.iter().position(|p| p.curve == c) else {
            return Ok(None);
        };
        match i.checked_sub(self.sure).and_then(|k| self.at.get(k)) {
            Some(&at) => Err(ReplaceUnsupported::Section {
                edge: e,
                cause: SsiError::Uncertified { at },
            }
            .into()),
            None => Ok(self.pieces.get(i)),
        }
    }

    /// The certified pieces alone.
    pub(crate) fn certified(self) -> &'a [IntersectionCurve] {
        self.pieces.get(..self.sure).unwrap_or(&[])
    }

    /// Whether any piece, certified or not, is a NURBS curve (a traced section).
    pub(crate) fn any_nurbs(self) -> bool {
        self.pieces
            .iter()
            .any(|p| matches!(p.curve, Curve::Nurbs(_)))
    }

    /// Where a loose branch is left over: the refusal it carries, as [`Self::pick`] gives.
    pub(crate) fn loose(self, e: EdgeId) -> Option<LocalError> {
        self.at.first().map(|&at| {
            ReplaceUnsupported::Section {
                edge: e,
                cause: SsiError::Uncertified { at },
            }
            .into()
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_ssi::analytic::Contact;

    use super::*;
    use crate::error::LocalCause;

    fn piece(y: f64) -> IntersectionCurve {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsCurve::new(knots, vec![[0.0, y, 0.0], [1.0, y, 0.0]], None).unwrap();
        let n = Arc::new(n);
        let span = n.domain();
        IntersectionCurve::new(Curve::Nurbs(n), span, Contact::Transversal)
    }

    /// A pick of the loose piece is refused at the point its trace named, and passes over
    /// no other piece; a pick of a certified one is taken; the certified pieces alone are
    /// open to a joint (row PF2487).
    #[test]
    fn a_loose_piece_is_refused_where_it_is_picked() {
        let named = Point3::new(0.0, 2.0, 0.0);
        let k = Kept::new(vec![piece(0.0)], vec![(piece(2.0), named)], false);
        let e = EdgeId::from_raw(2);
        let nearest = |y: f64| {
            move |ps: &[IntersectionCurve]| {
                ps.iter()
                    .min_by(|a, b| {
                        let d = |p: &IntersectionCurve| (p.curve.point(0.5).y - y).abs();
                        d(a).total_cmp(&d(b))
                    })
                    .map(|p| p.curve.clone())
            }
        };
        let refused = k.picks().pick(e, nearest(1.9)).unwrap_err();
        assert!(
            matches!(
                refused,
                LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Section {
                    edge,
                    cause: SsiError::Uncertified { at },
                })) if edge == e && at == named
            ),
            "{refused:?}"
        );
        let taken = k.picks().pick(e, nearest(0.1)).unwrap().unwrap();
        assert!(taken.curve.point(0.5).y.abs() < 1e-15);
        assert_eq!(k.picks().certified().len(), 1);
        assert!(k.picks().loose(e).is_some());
        assert!(Picks::sure(&[piece(0.0)]).loose(e).is_none());
    }
}
