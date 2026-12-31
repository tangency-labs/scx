// Written for solidcorex. Apache-2.0.
//! A bar that stands out of a plane it runs along by less than the resolution (PF12536).
//!
//! An elliptic bar laid into a block with its top 5e-6 over the block's top crosses that plane in two
//! straight lines, 9.4e-3 apart. The bar's section with the plane is those two lines
//! (`scx_ssi::analytic::extruded::parallel`), but between them the bar is nowhere farther from the
//! plane than the resolution, and two things there were read as lying on it:
//! - the bar's end rim, one touch at its top, so that both lines ended in one point 4.7e-3 from
//!   either, and the walk round the bar's wall had no way on from there;
//! - a seam of the bar's wall, or a line that parts it, up there: a third contact between the two.
//!
//! The bar meets the plane where its surface does: the rim at the ends of the two lines
//! ([`Rim::crossings`]), the seam nowhere ([`seams`]).
//!
//! Only where no edge of the plane's face ends or runs between the two lines ([`spanned`]), and only
//! for a wall that is a net proved to be an extrusion along the plane and read as nothing simpler. A
//! round bar is one touch over so thin a lens ([`crate::mouth`]), and its rims with it.

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::{Curve, Property, PropertyError, Zero, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_ssi::analytic::{self, Contact, Intersection, Places, Rims, ThinLens};
use scx_surface::{Closed, Plane, Surface};

use crate::contact::{Touched, size_of};
use crate::error::BooleanError;
use crate::faceface::Section;
use crate::geom::{Operands, Side};
use crate::reading::Readings;

/// The rulings' direction of the face `wall` of `side`, where it is a net that is an extrusion along `plane` and
/// is read as no cylinder or other plain kind.
///
/// # Errors
///
/// [`Readings::of`]'s.
fn runs_along(
    ops: Operands<'_>,
    (side, wall): (Side, Face<'_>),
    plane: &Plane,
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BooleanError> {
    let (Surface::Nurbs(_), Some(over)) = (wall.surface(), wall.uv_box()) else {
        return Ok(None);
    };
    let tol = ops.a.resolution().zone().mm();
    pay(budget, stop, net_size(wall))?;
    let Some(along) = analytic::ruling_along(wall.surface(), &over, plane, tol) else {
        return Ok(None);
    };
    let plain = readings.of(ops, side, wall, budget, stop)?.is_some();
    Ok((!plain).then_some(along))
}

/// `units` of work, and a look at the stop.
fn pay(budget: &mut Budget, stop: &Stop, units: usize) -> Result<(), BooleanError> {
    budget.charge(units as u64)?;
    Ok(stop.check()?)
}

/// The points of the face's net, 1 for any other surface: what a reading of it walks.
fn net_size(f: Face<'_>) -> usize {
    match f.surface() {
        Surface::Nurbs(n) => [ParamAxis::U, ParamAxis::V]
            .map(|a| n.knots(a).len())
            .iter()
            .product(),
        _ => 1,
    }
}

/// What a box of `curve` over `(from, to)` costs: its spans there, each at its degree's cost.
fn box_units(curve: &Curve, (from, to): (f64, f64)) -> usize {
    let spans = match curve {
        Curve::Nurbs(n) => {
            let k = n.knots();
            k.partition_point(|&x| x < to)
                .saturating_sub(k.partition_point(|&x| x <= from))
        }
        _ => 0,
    };
    usize::try_from(enclosure_units(curve))
        .unwrap_or(usize::MAX)
        .saturating_mul(spans + 1)
}

/// What a rim's height over the plane is read to, in mm: past the rounding of coordinates 1e5 from the origin and
/// far under the least dip that is told apart; farther out the search may fail, and no crossing is then told. A rim in the plane is one stretch to it, where 1e-12 is less than
/// the rounding 5000 out and the search halved such a rim without end.
const READ: f64 = 1e-9;

/// The pieces a curved edge is boxed in ([`spanned`]).
const PIECES: u32 = 32;

/// Whether every edge of the plane face `flat` that comes between the lines through `p` and `q` along `along`, or
/// within `reach` of them, is straight and goes from one side of the two to the other. An edge that ends or runs
/// between them is within the reach of the wall there, and touches it or lies on it: where it is met on neither
/// line, the rim and the joints are read as before, or the two readings would not agree (a window's side in the
/// dip of a wall, `scx-make` `shallow_dip`).
///
/// A curved edge that comes there is read as before whatever its way: it may turn back between the lines, and one
/// that goes straight through (the side of an arc-shaped groove, a round hole's rim) is not itself met on the two
/// lines, so bodies built before would be refused.
// perf: two points per edge of the plane face, and up to `PIECES` boxes per curved one, paid by the spans, for a
// rim or a joint in a dip.
fn spanned(
    flat: Face<'_>,
    [p, q]: [Point3; 2],
    along: Vec3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let to = q - p;
    let square = to - along * (to.dot(along) / along.dot(along));
    let wide = square.length();
    if wide <= reach {
        return Ok(false);
    }
    let across = square / wide;
    let at = |x: Point3| (x - p).dot(across);
    let there = |lo: f64, hi: f64| hi >= -reach && lo <= wide + reach;
    for ed in flat.uses().map(scx_brep::Use::edge) {
        pay(budget, stop, 1)?;
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            continue;
        };
        if matches!(curve, Curve::Line(_)) {
            let [a, b] = [interval.min(), interval.max()].map(|t| at(curve.point(t)));
            if there(a.min(b), a.max(b)) && (there(a, a) || there(b, b)) {
                return Ok(false);
            }
        } else if (Strip {
            p,
            across,
            wide,
            reach,
        })
        .holds_some(curve, *interval, budget, stop)?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The strip between two lines `wide` apart, the first through `p` and the way to the other `across`, with
/// `reach` more on either side.
#[derive(Clone, Copy, Debug)]
struct Strip {
    p: Point3,
    across: Vec3,
    wide: f64,
    reach: f64,
}

impl Strip {
    /// Whether `curve` over `interval` may come into the strip: by the boxes of [`PIECES`] pieces of it, which
    /// share the numbers they meet at.
    fn holds_some(
        &self,
        curve: &Curve,
        interval: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let step = interval.length() / f64::from(PIECES);
        let mut from = interval.min();
        for i in 1..=PIECES {
            let to = if i == PIECES {
                interval.max()
            } else {
                (interval.min() + step * f64::from(i)).min(interval.max())
            };
            if from >= to {
                continue;
            }
            pay(budget, stop, box_units(curve, (from, to)))?;
            let over = curve.enclose_over(from, to);
            let way = [
                (over.x, self.p.x, self.across.x),
                (over.y, self.p.y, self.across.y),
                (over.z, self.p.z, self.across.z),
            ]
            .map(|(x, o, n)| (x - Ivl::from(o)) * Ivl::from(n));
            let [x, y, z] = way;
            let over = x + y + z;
            if over.hi >= -self.reach && over.lo <= self.wide + self.reach {
                return Ok(true);
            }
            from = to;
        }
        Ok(false)
    }
}

/// A straight edge of a side, its ends, and the pair of faces whose plane the three are held apart from.
pub(crate) type HeldApart = ((Side, EdgeId, [VertexId; 2]), [FaceId; 2]);

/// The straight edges of such walls within the reach of a plane of `pairs`, where the walls beside them cross
/// that plane on either side farther than the reach away: neither they nor their ends are on it
/// ([`crate::own_crossing::OwnCrossings::hold`]).
///
/// # Errors
///
/// [`Operands::closed_form`]'s; the budget spent or a stop asked.
// perf: two heights per straight edge of a net against a plane; the closed form of a pair is asked for only
// where such an edge runs within the reach of the plane.
pub(crate) fn seams(
    ops: Operands<'_>,
    touched: &Touched,
    pairs: &[(FaceId, FaceId)],
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<HeldApart>, BooleanError> {
    let mut found = Vec::new();
    for &(fa, fb) in pairs {
        // a net against a plane is paid by its edges; any other pair is looked up and passed
        stop.check()?;
        let (Some(a), Some(b)) = (ops.a.face(fa), ops.b.face(fb)) else {
            continue;
        };
        for (side, wall, flat) in [(Side::A, a, b), (Side::B, b, a)] {
            let (Surface::Nurbs(_), Surface::Plane(plane)) = (wall.surface(), flat.surface())
            else {
                continue;
            };
            let reach = ops.coincidence(wall.accuracy(), flat.accuracy());
            let (mut held, mut asked) = (Vec::new(), BTreeSet::new());
            for ed in wall.uses().map(scx_brep::Use::edge) {
                pay(budget, stop, 1)?;
                let Some(ends) = level_with(ed, plane, reach) else {
                    continue;
                };
                if !asked.insert(ed.id()) {
                    continue;
                }
                // How often a wall beside the edge comes nearest the plane at it. Where both do the
                // edge is a ridge towards the plane, a contact of its own; where one does the wall
                // goes on nearer over it.
                let (mut clear, mut all) = (true, Lines::default());
                let own = beside(ed, budget, stop)?;
                for f in own {
                    let Some(own) = ops.of(side).face(f) else {
                        clear = false;
                        break;
                    };
                    let at = if runs_along(ops, (side, own), plane, readings, budget, stop)?
                        .is_some()
                    {
                        crosses_beside(ops, touched, (side, own), flat, ends, reach, budget, stop)?
                    } else {
                        None
                    };
                    let Some(at) = at.filter(|at| all.own + at.own <= 1) else {
                        clear = false;
                        break;
                    };
                    all.own += at.own;
                    all.left = nearer(all.left, at.left);
                    all.right = nearer(all.right, at.right);
                }
                let [p, q] = ends;
                if clear
                    && let (Some(l), Some(r)) = (all.left, all.right)
                    && spanned(flat, [p + l, p + r], q - p, reach, budget, stop)?
                {
                    held.push((ed.id(), ed.ends()));
                }
            }
            found.extend(
                held.into_iter()
                    .map(|(e, ends)| ((side, e, ends), [fa, fb])),
            );
        }
    }
    Ok(found)
}

/// The faces beside the edge `ed`, each once, paid by its fins.
fn beside(
    ed: Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, BooleanError> {
    let mut out = BTreeSet::new();
    for fin in ed.fins() {
        pay(budget, stop, 1)?;
        out.insert(fin.face);
    }
    Ok(out)
}

/// The ends of the straight edge `ed` where both stand off `plane` on one side of it, by no more than `reach`
/// and by more than the rounding of copies.
fn level_with(ed: Edge<'_>, plane: &Plane, reach: f64) -> Option<[Point3; 2]> {
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = ed.shape()
    else {
        return None;
    };
    let ends = [interval.min(), interval.max()].map(|t| l.point(t));
    let [p, q] = ends.map(|p| height(plane, p));
    let rounding = rounding_of_copies(size_of(&ends)).mm();
    let off = |h: f64| rounding < h.abs() && h.abs() <= reach + rounding;
    (off(p) && off(q) && (p > 0.0) == (q > 0.0)).then_some(ends)
}

fn height(plane: &Plane, p: Point3) -> f64 {
    (p - plane.frame().origin()).dot(plane.frame().z().as_vec())
}

/// The lines a wall meets a plane in, about a straight edge: how many are the edge itself, and the way from its
/// first end to the nearest other on its left and on its right.
#[derive(Clone, Copy, Debug, Default)]
struct Lines {
    own: usize,
    left: Option<Vec3>,
    right: Option<Vec3>,
}

fn nearer(a: Option<Vec3>, b: Option<Vec3>) -> Option<Vec3> {
    match (a, b) {
        (Some(a), Some(b)) => Some(if b.length() < a.length() { b } else { a }),
        (a, b) => a.or(b),
    }
}

/// Whether `wall` meets the plane of `flat` along lines and nothing else, one at least and every one farther than
/// `reach` from the line through `ends`, but for those that are that line itself.
/// `None` where it does not.
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, the edge and what pays for it"
)]
fn crosses_beside(
    ops: Operands<'_>,
    touched: &Touched,
    (side, wall): (Side, Face<'_>),
    flat: Face<'_>,
    ends: [Point3; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Lines>, BooleanError> {
    let (Some(we), Some(fe)) = (wall.uv_box(), flat.uv_box()) else {
        return Ok(None);
    };
    pay(budget, stop, net_size(wall))?;
    // as stage 4 asks it, going on over the wall's own seams
    let ([fa, fb], [ea, eb]) = match side {
        Side::A => ([wall, flat], [&we, &fe]),
        Side::B => ([flat, wall], [&fe, &we]),
    };
    let over = touched.over_seams(ops, [fa, fb], reach);
    let met = ops.closed_form_lens(
        [fa.surface(), fb.surface()],
        [ea, eb],
        fa.accuracy(),
        fb.accuracy(),
        Rims::default(),
        (ThinLens::Touch, Places::AsStored),
        over.beyond(),
    )?;
    let Closed::Solved(Intersection::Pieces { curves, points }) = met else {
        return Ok(None);
    };
    if !points.is_empty() {
        return Ok(None);
    }
    let Surface::Plane(plane) = flat.surface() else {
        return Ok(None);
    };
    let [p, q] = ends;
    let left = plane.frame().z().as_vec().cross(q - p);
    let mut lines = Lines::default();
    pay(budget, stop, curves.len())?;
    for c in &curves {
        let Curve::Line(l) = &c.curve else {
            return Ok(None);
        };
        if is_line(&c.curve, ends) {
            lines.own += 1;
            continue;
        }
        // from the line through `ends` to the other, across both
        let d = l.direction();
        let across = ends.map(|p| {
            let to = l.origin() - p;
            to - d * (to.dot(d) / d.dot(d))
        });
        if across.iter().any(|v| v.length() <= reach) {
            return Ok(None);
        }
        let on_left = across.map(|v| v.dot(left) > 0.0);
        let [first, _] = across;
        if on_left == [true; 2] {
            lines.left = nearer(lines.left, Some(first));
        } else if on_left == [false; 2] {
            lines.right = nearer(lines.right, Some(first));
        }
    }
    Ok(Some(lines))
}

/// Whether `c` is the line through `ends`, to the rounding of copies.
fn is_line(c: &Curve, ends: [Point3; 2]) -> bool {
    let Curve::Line(l) = c else { return false };
    let d = l.direction();
    let copies = rounding_of_copies(size_of(&ends)).mm();
    ends.iter()
        .all(|&p| (p - l.origin()).cross(d).length() <= copies * d.length())
}

/// `met`, the section of `faces`, without the lines that are an edge held apart from the pair ([`seams`]): the
/// closed form of one net sees the wall come nearest the plane at its range's end, and not that it goes on over
/// the edge to cross the plane beside it.
///
/// # Errors
///
/// The budget spent or a stop asked.
// perf: a look at the pair's own list, and each line of the section against each edge on it.
pub(crate) fn off_the_seams(
    ops: Operands<'_>,
    touched: &Touched,
    [a, b]: [Face<'_>; 2],
    met: Closed<Intersection>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Closed<Intersection>, BooleanError> {
    let held = touched.apart().held([a.id(), b.id()]);
    let Closed::Solved(Intersection::Pieces { mut curves, points }) = met else {
        return Ok(met);
    };
    for &(side, e) in held {
        pay(budget, stop, curves.len())?;
        let Some(EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        }) = ops.of(side).edge(e).map(Edge::shape)
        else {
            continue;
        };
        let ends = [interval.min(), interval.max()].map(|t| l.point(t));
        curves.retain(|c| c.contact != Contact::Tangent || !is_line(&c.curve, ends));
    }
    Ok(Closed::Solved(Intersection::Pieces { curves, points }))
}

/// A place either side of a rim's touch: its parameter, and whether the rim crosses the plane there or ends.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Place {
    pub(crate) t: f64,
    pub(crate) crosses: bool,
}

/// A curved edge beside a wall that runs along a plane, and where it crosses that plane: read once for all the
/// touches of the two.
#[derive(Debug)]
pub(crate) struct Rim<'a> {
    ops: Operands<'a>,
    side: Side,
    ed: Edge<'a>,
    curve: &'a Curve,
    interval: Extent1d,
    flat: Face<'a>,
    plane: &'a Plane,
    along: Vec3,
    zeros: Vec<Zero>,
}

/// The zeros of `curve`'s height over `plane`, `off` past it, over `over`; `None` where they were not searched,
/// which says nothing of there being any.
fn heights(
    curve: &Curve,
    over: Extent1d,
    plane: &Plane,
    off: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Zero>>, BooleanError> {
    let normal = plane.frame().z();
    let origin = plane.frame().origin() + normal.as_vec() * off;
    match curve.property_zeros(over, Property::Plane { origin, normal }, READ, budget, stop) {
        Ok(found) => Ok(Some(found)),
        Err(PropertyError::Exhausted(x)) => Err(BooleanError::of_budget(x)),
        Err(PropertyError::Stopped) => Err(BooleanError::Cancelled),
        Err(_) => Ok(None),
    }
}

impl<'a> Rim<'a> {
    /// The edge `ed` of `side` against `flat`: `None` where it is a line, `flat` no plane, no wall beside it a
    /// net along the plane, or its heights are not read.
    ///
    /// # Errors
    ///
    /// The budget spent or a stop asked.
    // perf: the reading of the walls beside it, and the certified zeros of its height.
    pub(crate) fn of(
        ops: Operands<'a>,
        (side, ed): (Side, Edge<'a>),
        flat: Face<'a>,
        readings: &mut Readings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BooleanError> {
        let (Surface::Plane(plane), EdgeShape::Curve { curve, interval }) =
            (flat.surface(), ed.shape())
        else {
            return Ok(None);
        };
        if matches!(curve, Curve::Line(_)) {
            return Ok(None);
        }
        let mut beside = None;
        for fin in ed.fins() {
            // a net is paid for as it is read; no other wall is read
            stop.check()?;
            if let Some(own) = ops.of(side).face(fin.face) {
                beside = runs_along(ops, (side, own), plane, readings, budget, stop)?;
            }
            if beside.is_some() {
                break;
            }
        }
        let Some(along) = beside else {
            return Ok(None);
        };
        let zeros = heights(curve, *interval, plane, 0.0, budget, stop)?;
        Ok(zeros.map(|zeros| Self {
            ops,
            side,
            ed,
            curve,
            interval: *interval,
            flat,
            plane,
            along,
            zeros,
        }))
    }

    /// Where the rim crosses the plane either side of its touch at `at`: the crossings it keeps within `reach` of
    /// the plane on the way to. An open rim that ends at the touch, as where a joint of the wall stands up
    /// there, has one, the other place its end. `None` where the touch stands: no crossing on one side, or the
    /// two places no farther apart than `reach`, or any of it not shown.
    ///
    /// # Errors
    ///
    /// The budget spent or a stop asked.
    // perf: per touch the zeros passed, and the certified zeros of the height off the reach on either side; at a
    // joint the edges there, and the rim that goes on from it read as this one is.
    pub(crate) fn crossings(
        &self,
        at: f64,
        reach: f64,
        readings: &mut Readings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Place; 2]>, BooleanError> {
        pay(budget, stop, self.zeros.len())?;
        let (curve, interval) = (self.curve, self.interval);
        let round = (self.ed.ends()[0] == self.ed.ends()[1]).then_some(interval.length());
        let roots: Vec<f64> = self.zeros.iter().filter_map(crossed).collect();
        if roots.is_empty() || (round.is_some() && roots.len() < 2) {
            return Ok(None);
        }
        // How far on from `at` a place is, forward or back: round a closed rim, else none past its end.
        let on = |t: f64, back: bool| {
            let by = if back { at - t } else { t - at };
            match round {
                Some(period) => Some(by.rem_euclid(period)),
                None => (by >= 0.0).then_some(by),
            }
        };
        let next = |back: bool| {
            let found = roots
                .iter()
                .filter_map(|&t| Some((on(t, back)?, t)))
                .min_by(|x, y| x.0.total_cmp(&y.0));
            let end = if back { interval.min() } else { interval.max() };
            found.map(|(_, t)| Place { t, crosses: true }).or_else(|| {
                on(end, back).map(|_| Place {
                    t: end,
                    crosses: false,
                })
            })
        };
        let (Some(p), Some(q)) = (next(true), next(false)) else {
            return Ok(None);
        };
        let copies = rounding_of_copies(size_of(&[curve.point(p.t)])).mm();
        // An end is a joint in the dip only where it stands off the plane, and within the reach of it. One on the
        // plane is where the wall itself starts there, a contact of its own.
        let held = |x: Place| {
            let off = height(self.plane, curve.point(x.t)).abs();
            x.crosses || (copies < off && off <= reach + copies)
        };
        if !(p.crosses || q.crosses) || !held(p) || !held(q) {
            return Ok(None);
        }
        let way = if p.t <= q.t {
            [Extent1d::new(p.t, q.t), None]
        } else {
            [
                Extent1d::new(p.t, interval.max()),
                Extent1d::new(interval.min(), q.t),
            ]
        };
        if !self.stays(way, reach, budget, stop)? {
            return Ok(None);
        }
        let [a, b] = [p, q].map(|x| curve.point(x.t));
        if a.distance(b) <= reach + copies {
            return Ok(None);
        }
        // past a joint the wall goes on to its other line, which the rim that goes on from there crosses at
        let [start, end] = self.ed.ends();
        let past = match [p.crosses, q.crosses] {
            [true, false] => Some((end, a)),
            [false, true] => Some((start, b)),
            _ => None,
        };
        let lines = match past {
            None => [a, b],
            Some((joint, own)) => match self.past(joint, reach, readings, budget, stop)? {
                Some(other) => [own, other],
                None => return Ok(None),
            },
        };
        let spans = spanned(self.flat, lines, self.along, reach, budget, stop)?;
        Ok(spans.then_some([p, q]))
    }

    /// Whether over `way` the rim is shown to come nowhere past `reach` off the plane, by more than what a height
    /// is read to, and nowhere to touch the plane inside it.
    fn stays(
        &self,
        way: [Option<Extent1d>; 2],
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        for over in way.into_iter().flatten() {
            pay(budget, stop, self.zeros.len())?;
            let touches = |z: &Zero| {
                let at = match z {
                    Zero::At(_) => return false,
                    Zero::Near(t) => [*t; 2],
                    Zero::Along(e) => [e.min(), e.max()],
                };
                at[0] <= over.max() && at[1] >= over.min()
            };
            if self.zeros.iter().any(touches) {
                return Ok(false);
            }
            for off in [reach + 2.0 * READ, -reach - 2.0 * READ] {
                let past = heights(self.curve, over, self.plane, off, budget, stop)?;
                if past.is_none_or(|z| !z.is_empty()) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Where the rim that goes on from this one past the joint `v`, along the same end of the body, crosses the
    /// plane first, within `reach` of it on the way there; `None` where there is not one such rim, or it does
    /// not.
    fn past(
        &self,
        v: VertexId,
        reach: f64,
        readings: &mut Readings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point3>, BooleanError> {
        let Some(joint) = self.ops.of(self.side).vertex(v) else {
            return Ok(None);
        };
        let faces: BTreeSet<FaceId> = self.ed.fins().map(|fin| fin.face).collect();
        let mut on = None;
        for e in joint.edges() {
            pay(budget, stop, 1)?;
            if e.id() == self.ed.id() || !e.fins().any(|fin| faces.contains(&fin.face)) {
                continue;
            }
            let its = (self.side, e);
            if let Some(next) = Self::of(self.ops, its, self.flat, readings, budget, stop)? {
                if on.is_some() {
                    return Ok(None);
                }
                on = Some(next);
            }
        }
        let Some(on) = on else { return Ok(None) };
        let [first, last] = on.ed.ends();
        // a rim closed at the joint goes on both ways
        if first == last {
            return Ok(None);
        }
        let mut roots = on.zeros.iter().filter_map(crossed);
        let (t, way) = if first == v {
            let Some(t) = roots.next() else {
                return Ok(None);
            };
            (t, Extent1d::new(on.interval.min(), t))
        } else {
            let Some(t) = roots.next_back() else {
                return Ok(None);
            };
            (t, Extent1d::new(t, on.interval.max()))
        };
        let stays = on.stays([way, None], reach, budget, stop)?;
        Ok(stays.then(|| on.curve.point(t)))
    }
}

/// The parameter of a proved crossing.
fn crossed(z: &Zero) -> Option<f64> {
    match z {
        Zero::At(t) => Some(*t),
        Zero::Near(_) | Zero::Along(_) => None,
    }
}

/// Whether [`between_crossings`] may be so of the edge `ed` of `side`: curved, and beside a net.
pub(crate) fn may_dip(ops: Operands<'_>, (side, ed): (Side, Edge<'_>)) -> bool {
    let net = |f: FaceId| {
        let own = ops.of(side).face(f);
        own.is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    matches!(ed.shape(), EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)))
        && ed.fins().any(|fin| net(fin.face))
}

/// Whether the stretch `t` of the rim `ed` of `side`, `curve` over its interval, lies between the two crossings
/// either side of its middle ([`Rim::crossings`]), each end of `t` between them or within `reach` of one: the rim
/// stands past the plane there, though within the reach of it, and does not lie on it.
///
/// # Errors
///
/// As [`Rim::crossings`].
// perf: as [`Rim::of`] and [`Rim::crossings`], per stretch of a curved edge within the reach of a plane.
pub(crate) fn between_crossings(
    ops: Operands<'_>,
    (side, ed): (Side, Edge<'_>),
    t: Extent1d,
    flat: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(false);
    };
    let own = &mut Readings::default();
    let Some(rim) = Rim::of(ops, (side, ed), flat, own, budget, stop)? else {
        return Ok(false);
    };
    let found = rim.crossings(t.mid(), reach, own, budget, stop)?;
    let Some(
        [
            Place {
                t: p,
                crosses: true,
            },
            Place {
                t: q,
                crosses: true,
            },
        ],
    ) = found
    else {
        return Ok(false);
    };
    // the dip may run on past a closed rim's vertex
    let from = |x: f64| (x - p).rem_euclid(interval.length());
    Ok([t.min(), t.max()].iter().all(|&x| {
        let by = |c: f64| curve.point(c).distance(curve.point(x)) <= reach;
        by(p) || by(q) || from(x) <= from(q)
    }))
}

/// How near the section `s` of the faces `mine` of `side` and `theirs` is known to be to both, in mm, where it is
/// a line of a wall that runs along a plane, labelled a tangent for the small angle the two meet at.
///
/// # Errors
///
/// The budget spent or a stop asked.
pub(crate) fn is_ruling(
    ops: Operands<'_>,
    (side, mine, theirs): (Side, Face<'_>, Face<'_>),
    s: &Section,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    if s.contact != Contact::Tangent || !matches!(s.curve, Curve::Line(_)) {
        return Ok(None);
    }
    let (plane, wall) = match (mine.surface(), theirs.surface()) {
        (Surface::Plane(p), Surface::Nurbs(_)) => (p, (side.other(), theirs)),
        (Surface::Nurbs(_), Surface::Plane(p)) => (p, (side, mine)),
        _ => return Ok(None),
    };
    let own = &mut Readings::default();
    let ends = [s.t.min(), s.t.max()].map(|t| s.curve.point(t));
    let near = s.near.mm().max(rounding_of_copies(size_of(&ends)).mm());
    let Some(along) = runs_along(ops, wall, plane, own, budget, stop)? else {
        return Ok(None);
    };
    let flat = if wall.0 == side { theirs } else { mine };
    let reach = ops.coincidence(wall.1.accuracy(), flat.accuracy());
    let Some(other) = across_the_dip(ops, wall, flat, ends, along, reach, own, budget, stop)?
    else {
        return Ok(None);
    };
    let [at, _] = ends;
    Ok(spanned(flat, [at, other], along, reach, budget, stop)?.then_some(near))
}

/// A point of the line on the other side of the dip that `wall` of its side crosses the plane of `flat` in along
/// the line through `ends`: the nearest other line of the two, or, where a joint of the wall `reach` or less off
/// the plane comes before it, the nearest line past the joint of the walls beside that. `None` where there is
/// neither.
// perf: the closed form of a wall and a plane once more, per line of theirs that is labelled a touch, and that of
// the walls beside a joint in the dip; each line against each such joint.
#[expect(
    clippy::too_many_arguments,
    reason = "the pair, the line and what pays for it"
)]
fn across_the_dip(
    ops: Operands<'_>,
    (side, wall): (Side, Face<'_>),
    flat: Face<'_>,
    ends: [Point3; 2],
    along: Vec3,
    reach: f64,
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BooleanError> {
    let Surface::Plane(plane) = flat.surface() else {
        return Ok(None);
    };
    let [at, _] = ends;
    // the way from `at` to the line through `x`
    let way = |x: Point3| {
        let to = x - at;
        to - along * (to.dot(along) / along.dot(along))
    };
    let nearest = |found: Option<Vec3>, x: Vec3| {
        let closer = x.length() > reach && found.is_none_or(|f| x.length() < f.length());
        if closer { Some(x) } else { found }
    };
    let own = lines_of(ops, wall, flat, reach, budget, stop)?;
    let line = own.iter().map(|&l| way(l)).fold(None, nearest);
    let mut joint: Option<(Vec3, Edge<'_>)> = None;
    for ed in wall.uses().map(scx_brep::Use::edge) {
        pay(budget, stop, 1)?;
        if let Some([j, _]) = level_with(ed, plane, reach) {
            let to = way(j);
            if joint.is_none_or(|(x, _)| to.length() < x.length()) {
                joint = Some((to, ed));
            }
        }
    }
    let Some((to, ed)) = joint.filter(|(j, _)| line.is_none_or(|l| j.length() < l.length())) else {
        return Ok(line.map(|x| at + x));
    };
    let mut beyond = None;
    let beside = beside(ed, budget, stop)?;
    for f in beside {
        let Some(f) = ops.of(side).face(f) else {
            continue;
        };
        if runs_along(ops, (side, f), plane, readings, budget, stop)?.is_none() {
            return Ok(None);
        }
        beyond = lines_of(ops, f, flat, reach, budget, stop)?
            .into_iter()
            .map(way)
            .filter(|x| x.dot(to) > to.dot(to))
            .fold(beyond, nearest);
    }
    Ok(beyond.map(|x| at + x))
}

/// A point of each line the wall crosses the plane of `flat` in, but for the joints of the wall themselves
/// that stand `reach` or less off it.
fn lines_of(
    ops: Operands<'_>,
    wall: Face<'_>,
    flat: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, BooleanError> {
    let (Some(we), Some(fe), Surface::Plane(plane)) =
        (wall.uv_box(), flat.uv_box(), flat.surface())
    else {
        return Ok(Vec::new());
    };
    pay(budget, stop, net_size(wall))?;
    let met = ops.closed_form(
        [wall.surface(), flat.surface()],
        [&we, &fe],
        wall.accuracy(),
        flat.accuracy(),
        Rims::default(),
    )?;
    let Closed::Solved(Intersection::Pieces { curves, .. }) = met else {
        return Ok(Vec::new());
    };
    let mut joints = Vec::new();
    for u in wall.uses() {
        pay(budget, stop, 1)?;
        joints.extend(level_with(u.edge(), plane, reach));
    }
    let mut lines = Vec::new();
    for c in &curves {
        pay(budget, stop, joints.len() + 1)?;
        if let Curve::Line(l) = &c.curve
            && !joints.iter().any(|&j| is_line(&c.curve, j))
        {
            lines.push(l.origin());
        }
    }
    Ok(lines)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// A cubic whose way across the strip `[0, 1]` has the Bézier heights `across`, its way along it `t`.
    fn cubic(across: [f64; 4]) -> Curve {
        let points = across.iter().zip([0.0, 1.0, 2.0, 3.0]);
        let points = points.map(|(&x, y)| [x, y / 3.0, 0.0]).collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    const STRIP: Strip = Strip {
        p: Point3::ORIGIN,
        across: Vec3::new(1.0, 0.0, 0.0),
        wide: 1.0,
        reach: 1e-5,
    };

    fn there(c: &Curve, budget: &mut Budget, stop: &Stop) -> Result<bool, BooleanError> {
        STRIP.holds_some(c, Extent1d::new(0.0, 1.0).unwrap(), budget, stop)
    }

    /// A curved edge is seen wherever it comes into the strip: through it, turning back in it though its ends
    /// stand on either side, or in and out by one side.
    #[test]
    fn a_curved_edge_between_the_lines_is_seen() {
        let told = |across| there(&cubic(across), &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(told([-2.0, -0.5, 1.5, 3.0]));
        // to 0.59 and back through 0, then on over 1
        assert!(told([-2.0, 5.0, -5.0, 2.0]));
        assert!(told([-2.0, 1.5, 1.5, -2.0]));
        assert!(!told([-2.0, -1.0, -1.0, -2.0]));
        assert!(!told([4.0, 1.5, 1.5, 4.0]));
    }

    #[test]
    fn a_walk_over_an_edge_is_paid_for_and_heeds_the_stop() {
        let c = cubic([-2.0, -1.0, -1.0, -2.0]);
        let stop = Stop::new();
        let few = &mut Budget::new(3);
        let told = there(&c, few, &stop);
        assert!(
            matches!(told, Err(BooleanError::Exhausted { .. })),
            "{told:?}"
        );
        stop.set();
        let told = there(&c, &mut Budget::unlimited(), &stop);
        assert!(matches!(told, Err(BooleanError::Cancelled)), "{told:?}");
    }
}
