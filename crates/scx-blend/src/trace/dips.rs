// Written for solidcorex. Apache-2.0.
//! Where a rail on a plane face runs over the face's edges and back between two of its knots (row
//! `PF12016`): the stored rail read against the edges themselves, so that neither the length it is
//! off the face for nor the way a circle is divided into edges matters.
//!
//! Where the meetings with an edge are proved to be all of them ([`scx_curve::Meetings::proved`]), they
//! bound the stretches. Where they are not (the two run together, or touch at a small angle), they are
//! put aside and the rail is halved against the edge until every piece is proved apart from it or
//! proved within the tolerance of it all along ([`beside`]): nothing is searched for there, so nothing
//! is missed. An edge that [`MOST`] pieces do not tell is a doubt, and the round is refused.

use std::collections::VecDeque;
use std::sync::Arc;

use scx_brep::{EdgeId, EdgeShape, Face, UvSide};
use scx_curve::{Curve, CurveError, Line, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::side_told_within;
use crate::TraceError;

/// The most pieces of a rail read against one edge. A crossing takes two for each halving down to the
/// tolerance, about fifty; a touch or a run beside the edge some hundreds.
pub(super) const MOST: usize = 4096;

/// The places of a passage that are looked at, as shares of it: the middle first. A passage's depth is
/// nought at its ends, and a corner of the face may lie anywhere between.
pub(super) const PLACES: [f64; 7] = [0.5, 0.25, 0.75, 0.125, 0.375, 0.625, 0.875];

/// The most pieces of one stretch that are bounded against the face's edges, each looked at in its
/// middle where it is not ([`bounded`]).
pub(super) const PIECES: usize = 256;

/// The stretches of the rail's span, in its order, that run past no edge of the plane face `face` and
/// are not read on the face at their middle: off it, or not told, however short they are. The rail is
/// the cubic with the control points `controls` in the face's parameters, `own` tells the edge it is
/// the rail of. The span's two ends bound stretches as the edges do. None where the rail comes to no
/// edge: it is then on one side all along, which its ends tell; nor where it is one point, its end.
/// perf: a unit an edge of the face before its box is read; the meetings of each edge whose box the
/// rail comes to, and where they are not proved a unit a piece and what the proofs ask; the region and
/// the look at the middle of each stretch, on the face or off it
///
/// # Errors
///
/// [`TraceError::RegionUnproved`] where an edge is not told in `most` pieces, or the rail has no curve;
/// the budget's and the stop's.
pub(super) fn passages(
    face: Face<'_>,
    own: impl Fn(EdgeId) -> bool,
    controls: [Point2; 4],
    (tol, most): (f64, usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[f64; 2]>, TraceError> {
    let untold = || TraceError::RegionUnproved { face: face.id() };
    let mut out = Vec::new();
    // a plane's points are affine in its parameters: these are the stored rail's own
    let points = controls.map(|c| face.surface().point(c));
    let hull = Extent3d::hull(points).ok_or_else(untold)?;
    // one point, to the bit: the rail's end is all of it, and the search asks that
    if hull.min() == hull.max() {
        return Ok(out);
    }
    let near = hull.expanded(tol).ok_or_else(untold)?;
    let rail = stored_rail(points, STRAIGHT * tol).ok_or_else(untold)?;
    let whole = Extent1d::new(0.0, 1.0).ok_or_else(untold)?;
    let mut held: Vec<[f64; 2]> = Vec::new();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        #[cfg(test)]
        super::sets_the_stop(stop, budget.used());
        stop.check()?;
        budget.charge(1)?;
        let e = u.edge();
        if own(e.id()) || e.bounding_box().is_some_and(|b| b.are_disjoint(&near, 0.0)) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let found = match rail.meetings(whole, curve, *interval, tol, budget, stop) {
            Ok(got) if got.proved && got.owed.is_none() => {
                held.extend(got.meets.iter().map(|m| match m {
                    Meeting::Point { t, .. } => [t[0], t[0]],
                    Meeting::Overlap { over, .. } => [over[0].min(), over[0].max()],
                }));
                continue;
            }
            Err(e @ (CurveError::Exhausted(_) | CurveError::Stopped)) => Err(e),
            _ => beside(&rail, curve, *interval, (tol, most), budget, stop),
        };
        match found {
            Ok(got) => held.extend(got.ok_or_else(untold)?),
            Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => return Err(untold()),
        }
    }
    if held.is_empty() {
        return Ok(out);
    }
    held.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut from = 0.0_f64;
    for [lo, hi] in held.into_iter().chain([[1.0, 1.0]]) {
        budget.charge(1)?;
        let mid = 0.5 * (from + lo);
        if from < lo {
            let side = side_told_within(face, cubic_at(controls, mid), budget, stop)?;
            if side != Some(UvSide::Inside) {
                out.push([from, lo]);
            }
        }
        from = from.max(hi);
    }
    Ok(out)
}

/// The stretches of `rail`, over 0 to 1, that are not proved apart from `edge` over `on`: each is proved
/// within `tol` of it all along. `None` where more than `most` pieces are read before all are told.
fn beside(
    rail: &Curve,
    edge: &Curve,
    on: Extent1d,
    (tol, most): (f64, usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<[f64; 2]>>, CurveError> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    let mut left = vec![[0.0, 1.0]];
    let mut read = 0;
    while let Some([a, b]) = left.pop() {
        #[cfg(test)]
        super::sets_the_stop(stop, budget.used());
        stop.check()?;
        budget.charge(1)?;
        read += 1;
        let mid = 0.5 * (a + b);
        let Some(piece) = Extent1d::new(a, b).filter(|_| read <= most && a < mid && mid < b) else {
            return Ok(None);
        };
        if rail.proved_apart_within(piece, edge, on, Length::ZERO, budget, stop)? {
            continue;
        }
        if rail.proved_near(&piece, edge, &on, tol, &[], budget, stop)? {
            match out.last_mut() {
                Some(last) if last[1] >= a => last[1] = b,
                _ => out.push([a, b]),
            }
            continue;
        }
        left.extend([[mid, b], [a, mid]]);
    }
    Ok(Some(out))
}

/// How near its line a rail's control points stand, as a share of the tolerance, to be read as the
/// line ([`stored_rail`]).
const STRAIGHT: f64 = 1e-3;

/// An edge of the face, and how far from it a rail's foot is held at it.
pub(super) struct Rim<'a> {
    pub(super) curve: &'a Curve,
    pub(super) over: Extent1d,
    /// A box that holds it, where it has one.
    pub(super) boxed: Option<Extent3d>,
    /// The tolerance and the edge's accuracy.
    pub(super) allowed: f64,
}

/// The stored rail as a whole, to be bounded against the face's edges.
pub(super) struct Whole {
    rail: Curve,
    /// What is taken off an edge's allowance: how far the exact foot may stand from the stored rail
    /// ([`scx_surface::blend::RailSpan::bound`]), and that rail from its line.
    off: f64,
}

impl Whole {
    /// The rail with the control points `points`, whose exact feet are within `bound` of it. `None`
    /// where it has no curve.
    pub(super) fn new(points: [Point3; 4], bound: f64, tol: f64) -> Option<Self> {
        let rail = stored_rail(points, STRAIGHT * tol)?;
        let off = bound + STRAIGHT * tol;
        off.is_finite().then_some(Self { rail, off })
    }

    /// Whether every exact foot stands less from the stored rail than it is held at any of `rims`.
    pub(super) fn is_near(&self, rims: &[Rim<'_>]) -> bool {
        rims.iter().all(|r| self.off < r.allowed)
    }

    /// Whether the rail over `piece` is proved within `reach` of its middle.
    pub(super) fn is_place(&self, [a, b]: [f64; 2], reach: f64) -> bool {
        self.rail
            .stays_within(a, b, self.rail.point(0.5 * (a + b)), reach)
    }

    /// The first of `rims` that every exact foot over `piece` is proved held at: the whole piece of the
    /// stored rail is within what is left of that edge's allowance. `None` where none is.
    /// perf: a unit an edge and one for the piece's box, and the proof for those whose box is near
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    pub(super) fn held_at(
        &self,
        [a, b]: [f64; 2],
        rims: &[Rim<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, TraceError> {
        stop.check()?;
        budget.charge(1)?;
        let (Some(piece), Some((points, rounding))) =
            (Extent1d::new(a, b), self.rail.hull_points(a, b))
        else {
            return Ok(None);
        };
        let Some(hull) = Extent3d::hull(points).and_then(|h| h.expanded(rounding)) else {
            return Ok(None);
        };
        for (k, rim) in rims.iter().enumerate() {
            #[cfg(test)]
            super::sets_the_stop(stop, budget.used());
            stop.check()?;
            budget.charge(1)?;
            let left = rim.allowed - self.off;
            let far = rim.boxed.is_some_and(|b| b.are_disjoint(&hull, left));
            if left <= 0.0 || far {
                continue;
            }
            match (self.rail).proved_near(&piece, rim.curve, &rim.over, left, &[], budget, stop) {
                Ok(true) => return Ok(Some(k)),
                Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(TraceError::Stopped),
                Ok(false) | Err(_) => {}
            }
        }
        Ok(None)
    }
}

/// What a stretch none of whose places says ([`first_off`]) is, all of it: pieces that `held` proves at
/// the face's edges are let be, and any other is halved, `look`ed at in its middle, the longest first.
/// A middle read [`Place::On`] speaks for the stretch, and one off it is its station. Not told in
/// `most` pieces, it is a doubt.
///
/// # Errors
///
/// Those `held` and `look` give, each paid from `work`.
pub(super) fn bounded<T, E, W>(
    stretch: [f64; 2],
    most: usize,
    work: &mut W,
    held: impl Fn([f64; 2], &mut W) -> Result<bool, E>,
    look: impl Fn(f64, &mut W) -> Result<(T, Place), E>,
) -> Result<Stretch<T>, E> {
    let mut left = VecDeque::from([stretch]);
    let mut read = 0;
    while let Some([a, b]) = left.pop_front() {
        read += 1;
        if read > most {
            return Ok(Stretch::Untold);
        }
        if held([a, b], work)? {
            continue;
        }
        let mid = 0.5 * (a + b);
        if !(a < mid && mid < b) {
            return Ok(Stretch::Untold);
        }
        match look(mid, work)? {
            (_, Place::On) => return Ok(Stretch::On),
            (read, Place::Off) => return Ok(Stretch::Off(read)),
            (_, Place::Held | Place::Untold) => left.extend([[a, mid], [mid, b]]),
        }
    }
    Ok(Stretch::Held)
}

/// Where a rail's foot is against its face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Place {
    /// Inside its region, and the stored rail there too ([`spoken`]).
    On,
    /// Not off it: at an edge of it, within the tolerance, or inside its region where the stored rail is
    /// not told to be.
    Held,
    /// Off it by more than that.
    Off,
    /// The region does not tell, and no edge is near.
    Untold,
}

/// What the places of a stretch say of it ([`first_off`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Stretch<T> {
    /// It is on the face.
    On,
    /// It is off the face, with what was read at the first place that is.
    Off(T),
    /// Every place is held at the face's edges: of [`first_off`], those looked at and no more; of
    /// [`bounded`], all of it.
    Held,
    /// A place is not told, or none was looked at, and no other speaks for it.
    Untold,
}

/// `place`, where an exact foot is, as it speaks for a stretch of [`passages`]. That the foot is inside
/// the face's region says nothing of the feet beside it: what passes no edge over a stretch is the stored
/// rail, and that may be outside there. Where `stored`, the side of the stored rail's own point, is
/// inside too, the stored rail is so all along the stretch, and each exact foot is on the face or, as
/// `near` tells, no farther from an edge than one is held at it. Elsewhere such a foot is one held.
///
/// # Errors
///
/// Those `stored` gives.
pub(super) fn spoken<E>(
    place: Place,
    near: bool,
    stored: impl FnOnce() -> Result<Option<UvSide>, E>,
) -> Result<Place, E> {
    Ok(match place {
        Place::On if !near || stored()? != Some(UvSide::Inside) => Place::Held,
        told => told,
    })
}

/// The first of the places `at` of one stretch of [`passages`] that `look` reads as off the face, with
/// what it read there. One read [`Place::On`] speaks for all of the stretch ([`spoken`]); places held say
/// nothing of those between them.
///
/// # Errors
///
/// The one `look` gives.
pub(super) fn first_off<T, E>(
    at: impl Iterator<Item = f64>,
    mut look: impl FnMut(f64) -> Result<(T, Place), E>,
) -> Result<Stretch<T>, E> {
    let (mut any, mut told) = (false, true);
    for t in at {
        any = true;
        match look(t)? {
            (_, Place::On) => return Ok(Stretch::On),
            (read, Place::Off) => return Ok(Stretch::Off(read)),
            (_, Place::Held) => {}
            (_, Place::Untold) => told = false,
        }
    }
    Ok(if any && told {
        Stretch::Held
    } else {
        Stretch::Untold
    })
}

/// The cubic with the control points `c` at `s` of its range.
pub(super) fn cubic_at(c: [Point2; 4], s: f64) -> Point2 {
    let [a, b, c, d] = c;
    let mix = |p: Point2, q: Point2| p + (q - p) * s;
    let [p, q, r] = [mix(a, b), mix(b, c), mix(c, d)];
    mix(mix(p, q), mix(q, r))
}

/// The cubic with the control points `points`, over 0 to 1: a line where they stand on one, evenly,
/// within `tol`. One whose ends are near each other is a cubic all the same. `None` where it has no
/// knots or is not finite.
fn stored_rail(points: [Point3; 4], tol: f64) -> Option<Curve> {
    let [p, q, r, s] = points;
    let along = s - p;
    let third = |k: f64| p + along * (k / 3.0);
    if along.length() > tol && q.distance(third(1.0)) <= tol && r.distance(third(2.0)) <= tol {
        return Line::through(p, s).ok().map(Curve::Line);
    }
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).ok()?;
    let held = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let cubic = NurbsCurve::new(knots, held, None).ok()?;
    Some(Curve::Nurbs(Arc::new(cubic)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use scx_brep::{Brep, Document};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::super::stops_after;
    use super::*;

    const TOL: f64 = 1e-5;

    fn q(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The circle of radius `r` round `o` as the edges between the angles `at` (in turns).
    fn round(o: Point2, r: f64, at: &[f64]) -> Vec<Segment> {
        let place = |k: usize| {
            let (sin, cos) = fmath::sin_cos(-at[k % at.len()] * core::f64::consts::TAU);
            q(o.x + r * cos, o.y + r * sin)
        };
        (0..at.len())
            .map(|k| Segment::arc(o, place(k), place(k + 1), Sense::Reversed))
            .collect()
    }

    /// A plate of 100 by 60 by 10 with the openings `inner`.
    fn plate(inner: Vec<Vec<Segment>>) -> Brep {
        let outer = around(&[q(0.0, 0.0), q(100.0, 0.0), q(100.0, 60.0), q(0.0, 60.0)]);
        prism(outer, inner)
    }

    /// The lines from each of `corners` to the next.
    fn around(corners: &[Point2]) -> Vec<Segment> {
        let next = corners.iter().cycle().skip(1);
        (corners.iter().zip(next))
            .map(|(&a, &b)| Segment::line(a, b))
            .collect()
    }

    fn prism(outer: Vec<Segment>, inner: Vec<Vec<Segment>>) -> Brep {
        let doc = Document::default();
        let region = Region::new(outer, inner, doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    fn top(b: &Brep) -> Face<'_> {
        b.faces()
            .find(|f| {
                let b = f.bounding_box().unwrap();
                b.min().z > 9.0
            })
            .unwrap()
    }

    /// The control points of a rail along x at `y`, from x = 40 to x = 60, in the parameters of `f`.
    fn rail_at(f: Face<'_>, y: f64) -> [Point2; 4] {
        [0.0, 1.0, 2.0, 3.0].map(|k| {
            let p = Point3::new(40.0 + 20.0 * k / 3.0, y, 10.0);
            let scx_surface::Surface::Plane(s) = f.surface() else {
                panic!("a plane")
            };
            let d = p - s.frame().origin();
            q(d.dot(*s.frame().x()), d.dot(*s.frame().y()))
        })
    }

    /// The middles of the passages of a rail along x at `y`, from x = 40 to x = 60, on the plate's top.
    fn along(b: &Brep, y: f64, budget: &mut Budget, stop: &Stop) -> Result<Vec<f64>, TraceError> {
        let f = top(b);
        let at = rail_at(f, y);
        let got = passages(f, |_| false, at, (TOL, MOST), budget, stop)?;
        Ok(got.iter().map(|[a, b]| 0.5 * (a + b)).collect())
    }

    fn free(b: &Brep, y: f64) -> Vec<f64> {
        along(b, y, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// A rail that runs two resolutions into a round opening is off the face there for a five
    /// hundredth of its span: found however the circle is divided, an edge's end in the passage or
    /// beside it.
    #[test]
    fn how_a_circle_is_divided_changes_nothing() {
        for at in [
            &[0.0, 0.5][..],
            &[0.25, 0.75],
            &[0.2, 0.25, 0.3],
            &[0.249, 0.2505, 0.6],
        ] {
            let b = plate(vec![round(q(50.0, 9.0), 8.0, at)]);
            for (y, off) in [(0.9, false), (1.000_02, true), (1.002, true), (4.0, true)] {
                let got = free(&b, y);
                assert_eq!(got.len(), usize::from(off), "{at:?} at {y}: {got:?}");
                assert!(got.iter().all(|s| (s - 0.5).abs() < 1e-3), "{got:?}");
            }
            // a touch is no passage; a place there may be given, for the station to be held
            let got = free(&b, 1.0);
            assert!(
                got.len() <= 1 && got.iter().all(|s| (s - 0.5).abs() < 1e-3),
                "{got:?}"
            );
        }
    }

    /// The corner of a straight opening, and two openings one after the other.
    #[test]
    fn a_corner_and_two_openings() {
        let ring = |c: &[Point2]| {
            (0..c.len())
                .map(|k| Segment::line(c[k], c[(k + 1) % c.len()]))
                .collect::<Vec<_>>()
        };
        let b = plate(vec![ring(&[q(50.0, 1.0), q(47.0, 8.0), q(53.0, 8.0)])]);
        assert!(free(&b, 0.999).is_empty());
        assert_eq!(free(&b, 1.000_1).len(), 1);
        let two = [44.0, 55.0].map(|x| round(q(x, 5.0), 4.0, &[0.25, 0.75]));
        let got = free(&plate(two.into()), 1.001);
        assert_eq!(got.len(), 2);
        assert!(got[0] < 0.25 && got[1] > 0.7, "{got:?}");
    }

    /// A rail along one edge of an opening, then through the opening past the edge's end. The meetings
    /// with the edge it runs along are not proved to be all of them: the pieces tell it. Fewer pieces
    /// than that takes are a doubt, by name, never a face without a passage.
    #[test]
    fn an_edge_that_is_not_told_is_a_doubt() {
        let c = [
            [44.0, 5.0],
            [48.0, 5.0],
            [48.0, 4.0],
            [56.0, 4.0],
            [56.0, 8.0],
            [44.0, 8.0],
        ]
        .map(|[x, y]| q(x, y));
        let b = plate(vec![
            (0..c.len())
                .map(|k| Segment::line(c[k], c[(k + 1) % c.len()]))
                .collect(),
        ]);
        let line = [40.0, 60.0].map(|x| Point3::new(x, 5.0, 10.0));
        let rail = Curve::Line(Line::through(line[0], line[1]).unwrap());
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let mut doubts = 0;
        for e in top(&b)
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
        {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a curve")
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = (rail.meetings(whole, curve, *interval, TOL, &mut budget, &stop)).unwrap();
            if !got.proved || got.owed.is_some() {
                doubts += 1;
                let runs = beside(&rail, curve, *interval, (TOL, MOST), &mut budget, &stop);
                let [[lo, hi]] = runs.unwrap().unwrap()[..] else {
                    panic!("one run")
                };
                assert!(
                    (lo - 0.2).abs() < 1e-5 && (hi - 0.4).abs() < 1e-5,
                    "{lo} {hi}"
                );
            }
        }
        assert_eq!(doubts, 1);
        let ask = |most: usize| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let at = rail_at(top(&b), 5.0);
            passages(top(&b), |_| false, at, (TOL, most), &mut budget, &stop)
        };
        for most in [0, 1, 8] {
            let got = ask(most);
            assert!(
                matches!(got, Err(TraceError::RegionUnproved { .. })),
                "{most}: {got:?}"
            );
        }
        let got = ask(MOST).unwrap();
        let [.., [lo, hi]] = got[..] else {
            panic!("the passage")
        };
        assert!(
            (lo - 0.4).abs() < 1e-5 && (hi - 0.8).abs() < 1e-5,
            "{got:?}"
        );
    }

    /// The pieces find what the meetings do, at a touch, two resolutions past it and well over it.
    #[test]
    fn the_pieces_and_the_meetings_agree() {
        let o = Point3::new(50.0, 9.0, 10.0);
        let frame = Frame::new(o, scx_num::vector3d::Vec3::Z, scx_num::vector3d::Vec3::X).unwrap();
        let circle = scx_curve::Circle::new(frame, Length::from_mm(8.0), Sense::Forward).unwrap();
        let circle = Curve::Circle(circle);
        let on = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        for (y, off) in [
            (0.9, None),
            (1.0, Some(0.0)),
            (1.000_02, Some(1.0)),
            (3.0, Some(1.0)),
        ] {
            let line = [40.0, 60.0].map(|x| Point3::new(x, y, 10.0));
            let rail = Curve::Line(Line::through(line[0], line[1]).unwrap());
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = beside(&rail, &circle, on, (TOL, MOST), &mut budget, &stop);
            let got = got.unwrap().unwrap();
            let runs = off.map_or(0, |off: f64| if off > 0.0 { 2 } else { 1 });
            assert_eq!(got.len(), runs, "{y}: {got:?}");
            if let [a, b] = got[..] {
                let half = (64.0_f64 - (9.0 - y) * (9.0 - y)).sqrt() / 20.0;
                for (run, x) in [(a, 0.5 - half), (b, 0.5 + half)] {
                    assert!(run[0] <= x && x <= run[1], "{y}: {got:?} at {x}");
                }
            }
        }
    }

    /// One place on the face speaks for a stretch and one off it is its station; places held at an
    /// edge leave it, and one not told is a doubt unless another speaks.
    #[test]
    fn a_side_that_is_not_told_is_a_doubt() {
        use Place::{Held, Off, On, Untold};
        let read = |places: &[Place]| {
            let mut left = places.iter();
            first_off(PLACES.into_iter().take(places.len()), |t| {
                Ok::<_, ()>((t, *left.next().unwrap()))
            })
            .unwrap()
        };
        assert_eq!(read(&[On]), Stretch::On);
        assert_eq!(read(&[Off]), Stretch::Off(0.5));
        assert_eq!(read(&[Held, Held, Off]), Stretch::Off(0.75));
        assert_eq!(read(&[Held; 7]), Stretch::Held);
        assert_eq!(read(&[]), Stretch::Untold);
        assert_eq!(read(&[Untold, Off]), Stretch::Off(0.25));
        assert_eq!(read(&[Untold, Held, On]), Stretch::On);
        assert_eq!(read(&[Untold; 7]), Stretch::Untold);
        assert_eq!(read(&[Held, Untold, Held]), Stretch::Untold);
    }

    /// A stretch is held only where every piece of it is proved so. One deeper than the places show is
    /// found by its halves, on the side it is on; a depth no piece tells is a doubt, not a pass.
    #[test]
    fn places_held_are_no_bound_on_what_is_between() {
        use Place::{Held, Off, On};
        // a wedge of depth 1.05 at `x`, held up to 1
        let ask = |x: f64, top: f64, most: usize| {
            let depth = |t: f64| top * (t / x).min((1.0 - t) / (1.0 - x));
            let held = |[a, b]: [f64; 2], (): &mut ()| {
                let peak = if a <= x && x <= b {
                    top
                } else {
                    depth(a).max(depth(b))
                };
                Ok::<_, ()>(peak <= 1.0)
            };
            let look = |t: f64| Ok::<_, ()>((t, if depth(t) <= 1.0 { Held } else { Off }));
            let places = first_off(PLACES.into_iter(), look).unwrap();
            (
                places,
                bounded([0.0, 1.0], most, &mut (), held, |t, ()| look(t)).unwrap(),
            )
        };
        for x in [0.5625, 0.4375, 0.6875] {
            let (places, all) = ask(x, 1.05, PIECES);
            assert_eq!(places, Stretch::Held, "{x}");
            assert!(
                matches!(all, Stretch::Off(t) if (t - x).abs() < 0.03),
                "{x}: {all:?}"
            );
            assert_eq!(ask(x, 0.99, PIECES).1, Stretch::Held);
            assert_eq!(ask(x, 1.05, 3).1, Stretch::Untold);
        }
        let never = |_: [f64; 2], (): &mut ()| Ok::<_, ()>(false);
        let got = bounded([0.0, 1.0], 9, &mut (), never, |t, ()| Ok((t, Held))).unwrap();
        assert_eq!(got, Stretch::Untold);
        let got = bounded([0.0, 1.0], 9, &mut (), never, |t, ()| Ok((t, On))).unwrap();
        assert_eq!(got, Stretch::On);
    }

    /// An exact foot inside the face speaks for its stretch only where the stored rail is told to be
    /// inside there too, and near enough to its feet. Else a stretch with such a foot in its middle, and
    /// one farther off than an edge holds elsewhere, was taken for one on the face.
    #[test]
    fn a_foot_on_the_face_speaks_only_with_the_stored_rail() {
        use Place::{Held, Off, On};
        for (near, stored, says) in [
            (true, Some(UvSide::Inside), On),
            (false, Some(UvSide::Inside), Held),
            (true, Some(UvSide::Outside), Held),
            (true, Some(UvSide::Near), Held),
            (true, None, Held),
        ] {
            let got = spoken(On, near, || Ok::<_, ()>(stored));
            assert_eq!(got, Ok(says), "{near} {stored:?}");
            // nor is the stored rail asked of any other place
            for place in [Held, Off, Place::Untold] {
                assert_eq!(spoken(place, near, || Err(())), Ok(place));
            }
        }
        // the exact feet are off the face near a sixteenth past the middle, where they are inside it
        let stretch = |stored: UvSide| {
            let look = |t: f64| {
                let far = (t - 0.5625).abs() < 0.03;
                let foot = if far { Off } else { On };
                Ok::<_, ()>((t, spoken(foot, true, || Ok(Some(stored)))?))
            };
            let held = |[a, b]: [f64; 2], (): &mut ()| Ok(b < 0.53 || a > 0.6);
            let places = first_off(PLACES.into_iter(), look).unwrap();
            let all = bounded([0.0, 1.0], PIECES, &mut (), held, |t, ()| look(t));
            (places, all.unwrap())
        };
        let (places, all) = stretch(UvSide::Outside);
        assert_eq!(places, Stretch::Held);
        assert!(matches!(all, Stretch::Off(t) if (t - 0.5625).abs() < 0.03));
        assert_eq!(stretch(UvSide::Inside).0, Stretch::On);
    }

    /// What the stored rail may stand from its exact feet is taken off an edge's allowance, and a
    /// bracket at the allowance's end leaves none.
    #[test]
    fn a_piece_is_bounded_by_the_allowance_that_is_left() {
        let line = |y: f64| [0.0, 1.0, 2.0, 3.0].map(|x| Point3::new(x, y, 0.0));
        let edge = Curve::Line(Line::through(line(0.0)[0], line(0.0)[3]).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let rims = [Rim {
            curve: &edge,
            over,
            boxed: None,
            allowed: 2.0 * TOL,
        }];
        for (y, bound, held) in [
            (1.9 * TOL, 0.0, true),
            (1.9 * TOL, 0.2 * TOL, false),
            (1.2 * TOL, 0.7 * TOL, true),
            (1.2 * TOL, 0.9 * TOL, false),
            (2.1 * TOL, 0.0, false),
            (0.0, 2.0 * TOL, false),
        ] {
            let whole = Whole::new(line(y), bound, TOL).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = whole
                .held_at([0.0, 1.0], &rims, &mut budget, &stop)
                .unwrap();
            assert_eq!(got.is_some(), held, "{y} {bound}");
            let used = budget.used();
            for grant in 0..used {
                let got = whole.held_at([0.0, 1.0], &rims, &mut Budget::new(grant), &stop);
                assert!(matches!(got, Err(TraceError::Exhausted(_))), "{grant}");
            }
        }
    }

    /// A plate whose top has a sharp corner, of a hole or else of its back, `h` before the line `y = 5`
    /// at `x`, its sides `half` along that line from there; and its front top edge.
    fn notched(x: f64, h: f64, half: [f64; 2], hole: bool) -> (Brep, EdgeId) {
        let side = |d: f64, half: f64| q(x + d, 5.0 - h + d.abs() * h / half);
        let tip = q(x, 5.0 - h);
        let b = if hole {
            let [l, r] = [side(-1e3 * half[0], half[0]), side(1e3 * half[1], half[1])];
            plate(vec![around(&[tip, l, r])])
        } else {
            let [l, r] = [side(-x, half[0]), side(100.0 - x, half[1])];
            prism(around(&[q(0.0, 0.0), q(100.0, 0.0), r, tip, l]), Vec::new())
        };
        let edge = (b.edges())
            .find(|e| {
                let on = |p: Point3| p.y == 0.0 && p.z == 10.0;
                on(e.start().point()) && on(e.end().point())
            })
            .unwrap()
            .id();
        (b, edge)
    }

    /// What a plan's runs owe is read in one paid pass: a chain of a thousand runs that owe nothing costs
    /// a unit each and leaves nothing to look a face up in; the runs that owe pay for their edges
    /// too. A short grant ends it, and a stop set at any unit before the next one is paid.
    #[test]
    fn a_long_chain_is_read_once_for_what_it_owes() {
        use crate::insert::places_index;
        use scx_num::cert::{Owed, Proofs};
        let (b, edge) = notched(49.2, 2.16e-5, [5.625e-4, 4.375e-4], true);
        let runs = |proofs: Proofs| {
            let ask = crate::BlendAsk {
                edges: vec![edge],
                size: crate::Size::Radius(Length::from_mm(5.0)),
                section: scx_surface::blend::Section::Circle,
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let reads = crate::plan::Reads::from(proofs);
            let tol = Length::from_mm(TOL);
            let p = crate::plan::plan_under(&b, &[ask], tol, &mut budget, &stop, reads).unwrap();
            vec![p.chains()[0].trace().unwrap().runs()[0].clone(); 1024]
        };
        for (proofs, units) in [(Proofs::Prove, 1024), (Proofs::Sample, 2048)] {
            let runs = runs(proofs);
            let read = |budget: &mut Budget, stop: &Stop| {
                places_index(runs.iter().map(|r| (0, r)), budget, stop)
            };
            let mut budget = Budget::unlimited();
            let got = read(&mut budget, &Stop::new()).unwrap();
            assert_eq!(budget.used(), units);
            let want = (proofs == Proofs::Sample).then_some(((0, edge), Owed::ExitSamples));
            assert!(got.into_iter().eq(want));
            for at in [0, 1, units / 2, units - 1] {
                let short = read(&mut Budget::new(at), &Stop::new());
                assert!(
                    matches!(short, Err(crate::InsertError::Exhausted(_))),
                    "{at}"
                );
                let mut budget = Budget::unlimited();
                let stopped = stops_after(at, |stop| read(&mut budget, stop));
                assert!(matches!(stopped, Err(crate::InsertError::Stopped)), "{at}");
                assert_eq!(budget.used(), at);
            }
        }
    }

    /// The places along x where a rail of `t`'s one run ends at a boundary.
    fn boundaries(t: &crate::Trace, b: &Brep, edge: EdgeId) -> Vec<f64> {
        let EdgeShape::Curve { curve, .. } = b.edge(edge).unwrap().shape() else {
            panic!("a curve")
        };
        let [run] = t.runs() else { panic!("one run") };
        (run.ends().iter().flatten())
            .filter_map(|e| match e {
                crate::TraceEnd::Boundary { bracket } => Some(curve.point(bracket[1]).x),
                _ => None,
            })
            .collect()
    }

    /// A round of 5 along the plate's edge, its rail over a corner of the top by a little more than an
    /// edge holds, a sixteenth of the passage off its middle: no place that is looked at shows it, and
    /// the certified trace stops there all the same, from either side. A little less, and it is held
    /// all along. Under Sample the places are taken for the stretch, and the run and its faces owe that.
    #[test]
    fn a_corner_between_the_places_ends_the_certified_trace() {
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings, decided};
        use scx_num::cert::{Owed, Proofs};
        let section = scx_surface::blend::Section::Circle;
        let cases = [
            ([0.5625, 0.4375], 2.16e-5, true, true),
            ([0.4375, 0.5625], 2.16e-5, true, true),
            ([0.5, 0.5], 2.16e-5, true, false),
            ([0.625, 0.375], 2.16e-5, true, false),
            ([0.5625, 0.4375], 1.8e-5, false, true),
        ];
        for (x, hole) in [(49.2, true), (50.8, true), (49.2, false), (50.8, false)] {
            for (half, h, stops, places) in cases {
                let what = format!("{x} {hole} {half:?} {h}");
                let (b, edge) = notched(x, h, half.map(|w: f64| w * 1e-3), hole);
                let ask = crate::BlendAsk {
                    edges: vec![edge],
                    size: crate::Size::Radius(Length::from_mm(5.0)),
                    section,
                };
                let chain = crate::Chain::new(&b, &[edge]).unwrap();
                let (tol, stop) = (Length::from_mm(TOL), Stop::new());
                let mut budget = Budget::unlimited();
                let t = crate::trace(&b, &chain, &ask.size, section, tol, &mut budget, &stop)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let run = &t.runs()[0];
                let owes = (run.exits(), run.sampled(), run.places());
                assert_eq!(owes, (None, None, None), "{what}");
                let at = boundaries(&t, &b, edge);
                let near = at.iter().any(|p| (p - x).abs() < 1e-3);
                assert_eq!(near, stops, "{what}: {at:?}");
                // the middle and the eighths are among the places: they see those corners
                let reads = crate::plan::Reads::from(Proofs::Sample);
                let asks = [ask];
                let p = crate::plan::plan_under(&b, &asks, tol, &mut budget, &stop, reads).unwrap();
                let run = &p.chains()[0].trace().unwrap().runs()[0];
                assert_eq!(run.places(), places.then_some(Owed::ExitSamples), "{what}");
                // whatever builds the face from that run, a closed form's has it noted
                let (doc, mut scratch) = (Document::default(), Scratch::new());
                let settings = Settings::new().with_proofs(Proofs::Sample);
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = crate::blend(&b, &asks, &mut cx).unwrap();
                let mut body = made.done.body;
                assert!(decided(&body).iter().all(|(_, o)| *o != Owed::ExitSamples));
                let mut paid = Budget::unlimited();
                crate::insert::places_owed(&mut body, &p, &made.made, &mut paid, &mut cx).unwrap();
                // the plan's one run, and only where that owes its edge and the one face
                assert_eq!(paid.used(), if places { 3 } else { 1 }, "{what}");
                let owed = decided(&body).iter().any(|(_, o)| *o == Owed::ExitSamples);
                assert_eq!(owed, places, "{what}");
            }
        }
    }

    /// A rail that starts at an edge, within the tolerance, and one that ends there: the span's end
    /// bounds the passage. And a bent one whose ends are one point, off the face between.
    #[test]
    fn a_passage_from_the_spans_end() {
        let ring = |c: &[Point2]| {
            (0..c.len())
                .map(|k| Segment::line(c[k], c[(k + 1) % c.len()]))
                .collect::<Vec<_>>()
        };
        let b = plate(vec![ring(&[
            q(40.0, 5.0),
            q(40.0, 15.0),
            q(70.0, 15.0),
            q(70.0, 5.0),
        ])]);
        let f = top(&b);
        let ask = |c: [Point2; 4]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            passages(f, |_| false, c, (TOL, MOST), &mut budget, &stop).unwrap()
        };
        let o = rail_at(f, 0.0)[0] - q(40.0, 0.0);
        let at = |c: [[f64; 2]; 4]| c.map(|[x, y]| q(x, y) + o);
        // from the edge over the corner of the opening and out again below it
        let first = ask(at([
            [45.0, 5.000_005],
            [46.0, 5.1],
            [47.0, 5.1],
            [48.0, 4.8],
        ]));
        assert_eq!(first.len(), 1, "{first:?}");
        assert!(first[0][0] < 1e-3 && first[0][1] < 1.0, "{first:?}");
        let last = ask(at([
            [48.0, 4.8],
            [47.0, 5.1],
            [46.0, 5.1],
            [45.0, 5.000_005],
        ]));
        assert_eq!(last.len(), 1, "{last:?}");
        assert!(last[0][1] > 0.999 && last[0][0] > 0.0, "{last:?}");
        // the two ends of this one are one place, and it is off the face between them
        let loop_ = ask(at([[45.0, 4.9], [44.0, 6.0], [46.0, 6.0], [45.0, 4.9]]));
        assert_eq!(loop_.len(), 1, "{loop_:?}");
        assert!(ask(at([[45.0, 4.9]; 4])).is_empty());
    }

    /// Every edge of the face is paid for before its box is read, on a miss too: twice the
    /// openings take about twice the work, no smaller grant gets through, and a stop ends it at the
    /// next edge.
    #[test]
    fn a_perforated_face_is_paid_for() {
        let cost = [24, 48].map(|n: u32| {
            let far = (0..n).map(|k| {
                let (i, j) = (f64::from(k % 24), f64::from(k / 24));
                round(q(4.0 + 4.0 * i, 30.0 + 4.0 * j), 1.0, &[0.0, 0.5])
            });
            let near = round(q(50.0, 9.0), 8.0, &[0.0, 0.5]);
            let b = plate(core::iter::once(near).chain(far).collect());
            let spent = |y: f64| {
                let mut all = Budget::unlimited();
                let got = along(&b, y, &mut all, &Stop::new()).unwrap();
                (got.len(), all.used())
            };
            // the rail comes to no edge: the uses alone
            let (none, miss) = spent(0.5);
            assert_eq!((none, miss), (0, u64::from(2 * n) + 6));
            let (one, hit) = spent(1.001);
            assert_eq!(one, 1);
            // the meetings, the region and the look at the place between them
            assert!(hit > 2 * miss, "{hit} for {miss}");
            for (y, whole) in [(0.5, miss), (1.001, hit)] {
                for grant in (0..12).map(|k| whole * k / 12).chain([whole - 1]) {
                    let got = along(&b, y, &mut Budget::new(grant), &Stop::new());
                    assert!(matches!(got, Err(TraceError::Exhausted(_))), "{y}: {grant}");
                }
                assert!(along(&b, y, &mut Budget::new(whole), &Stop::new()).is_ok());
                for at in [0, whole / 2, whole - 1] {
                    let mut budget = Budget::unlimited();
                    let got = stops_after(at, |stop| along(&b, y, &mut budget, stop));
                    assert!(matches!(got, Err(TraceError::Stopped)), "{y}: {at}");
                    assert!(budget.used() <= whole, "{y}: {at}");
                }
            }
            [miss, hit]
        });
        for k in 0..2 {
            assert!(2 * cost[1][k] > 3 * cost[0][k], "{cost:?}");
        }
    }
}
