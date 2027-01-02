// Written for solidcorex. Apache-2.0.
//! A corner that has gone past the end of its edge's meeting with the face across it (row `PF13422`).
//!
//! A turned wall rises from the rim of a flat end into a shallow groove, comes down again to a crest that
//! stands out past the flat, and goes on up. As the wall moves out, its meeting with the flat runs up the
//! groove and ends at the groove's top, where it comes together with the one on the way down. The third,
//! past the crest, is still there, far off, and the wall passes the flat there the way it did at the rim, so
//! nothing in [`super::same_sense`] tells it for another. A body closed there has lost the crest.
//!
//! **Where the way ends** ([`Leg`]). The faces go along their normals, or by one translation, and the
//! face across, a plane, stays parallel to itself. Then the edge's curve keeps its direction at each of its
//! points, and the new corner stands over the point of the old edge that has just come to the plane. The
//! corner goes along the old edge as long as the edge goes on up from the plane, or on down. At the first
//! place where the edge turns back the plane touches the moved wall, and the meeting is gone. No place past
//! that is the corner moved, whether the edge comes down through the plane or stays short of it: moved
//! farther, that part stands out past the plane too. A turn that comes back by less than the zone is none
//! ([`turn`]).
//!
//! That holds for a seam, for an edge none of whose faces goes along its normals, and where one face of the edge
//! is a plane square to the other. Where a plane beside it leans, the moved edge turns at another place than
//! the old one, a little off. There the way is taken to end only where the edge has come back through the
//! plane it left ([`Ends::Through`]). Of an edge between two bent faces nothing is told: it can turn as they
//! move, however it ran.
//!
//! **Where the face across itself goes past the turn**, the way the edge goes, the body is cut off flat there,
//! or filled up to there: all that stands out past the plane goes, a crest too, and the next place the edge
//! passes it is right (issue #3743). Where the edge's faces stay, nothing is told of such an edge. Where they
//! move as well, the two are taken one after the other, the face across first ([`next_stretch`]): past each
//! turn it goes beyond it meets the edge on a later stretch, between two turns, and from there the edge's
//! own faces take the corner along, as far as that stretch goes and no farther. So a second crest is not
//! lost behind the first. A place before the first turn stays one too: a wall moved in can keep that
//! meeting, and then nothing was cut off.
//!
//! A cylinder or a cone about the axis of a turned wall is to its seam what a plane is: in the half plane of
//! the seam it is one straight line. Beside any other face, or one that turns, nothing is told.
//!
//! Every edge on a net's curve at a corner of three faces, or of two and a seam, is read, whichever curve
//! gives the place: a drawn wall's corner is met first on the straight edge beside it, which tells nothing.
//!
//! **Which point of the edge the new corner stands over** is taken as the nearest. On a thread that may be
//! a point of another turn, so it counts only where the moves lead from there to the new corner
//! ([`Work::led`]): along each face's normal at that point it is as far as the face goes. That is a
//! reading, not a proof: it can turn away a place, and never makes one, and where it fails the choice is
//! as it was. A closed edge, round which there are two ways, is not read.
//!
//! solidcore refuses the same moves a little past the groove's depth (`ReachUncertified`) and builds without
//! the crest where the move is longer.

use std::collections::BTreeSet;

use scx_brep::{EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::math::{Affine, UnitVec3};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::shared_corner::pay;
use super::{Crossing, GapCause, SIDES, Work, absent, same_direction};
use crate::error::LocalError;

/// The most pieces of an edge that are read for its turn: past them nothing is told.
const PIECES: u32 = 1024;

/// Where the way along an edge ends (module docs).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Ends {
    /// Where the edge turns back.
    Turn,
    /// As [`Ends::Turn`], for an edge whose two faces have to be square to each other.
    SquareTurn,
    /// Where it has come back through the plane.
    Through,
}

/// The cosine within which two faces are square to each other.
const UPRIGHT: f64 = 1.0e-9;

/// A curved edge at the corner being placed and the parts of it over which the corner moved can lie.
#[derive(Clone, Copy)]
pub(crate) struct Leg<'a> {
    edge: EdgeId,
    /// The face across the edge's end.
    face: FaceId,
    curve: &'a Curve,
    run: Extent1d,
    /// The part of the run up to the first place where the way ends.
    before: Extent1d,
    /// The later part where the face across meets the edge once it has itself gone past that place
    /// ([`next_stretch`]).
    later: Option<Extent1d>,
    ends: Ends,
}

impl Leg<'_> {
    /// Whether the corner moved can stand over `foot` (its parameter and point): on one of the parts, or
    /// within `tol` of an end of one.
    fn reaches(&self, (at, p): (f64, Point3), tol: f64) -> bool {
        let near = |t: f64| self.curve.point(t).distance(p) <= tol;
        [Some(self.before), self.later]
            .into_iter()
            .flatten()
            .any(|part| part.contains_value(at, 0.0) || near(part.min()) || near(part.max()))
    }
}

/// The least part of the moves' length by which a place may miss where they lead: the edge of two faces
/// that bend, not square to each other, does not go along their normals exactly.
const OFF: f64 = 0.1;

fn along(v: Vec3<Ivl>, n: Vec3) -> Ivl {
    v.x * Ivl::from(n.x) + v.y * Ivl::from(n.y) + v.z * Ivl::from(n.z)
}

/// What [`Reading::next`] comes to.
enum Read {
    /// The next place, and its height.
    At(f64, f64),
    /// The end of the edge, read before.
    End,
    /// More than [`PIECES`] pieces since the last turn.
    Unread,
}

/// A curve read from one end of a run to the other for its height along `n` over its start.
///
/// Over a piece between two places the slope against `n` has one sign, or the piece lies within a quarter of
/// the zone; what is neither is halved. So between the places read the curve is nowhere farther out than
/// at them by more than that quarter.
struct Reading<'c> {
    curve: &'c Curve,
    n: Vec3,
    start: Point3,
    zone: f64,
    here: f64,
    /// The ends of the pieces still to read, the next one last.
    ends: Vec<f64>,
    read: u32,
}

impl<'c> Reading<'c> {
    fn new(curve: &'c Curve, [from, to]: [f64; 2], n: Vec3, zone: f64) -> Self {
        Self {
            curve,
            n,
            start: curve.point(from),
            zone,
            here: from,
            ends: vec![to],
            read: 0,
        }
    }

    /// The next place. Each piece is paid for before it is read, by the spans of the curve it meets.
    ///
    /// # Errors
    ///
    /// Where the budget runs out or the stop is set.
    fn next(&mut self, budget: &mut Budget, stop: &Stop) -> Result<Read, LocalError> {
        while let Some(&end) = self.ends.last() {
            stop.check().map_err(|_| LocalError::Stopped)?;
            let (a, b) = (self.here.min(end), self.here.max(end));
            let spans = u64::try_from(self.curve.spans_over(a, b)).unwrap_or(u64::MAX);
            budget.charge(spans).map_err(CurveError::Exhausted)?;
            self.read += 1;
            if self.read > PIECES {
                return Ok(Read::Unread);
            }
            let over = self.curve.enclose_jet_over(a, b);
            let [d] = over.d;
            let slope = along(d, self.n);
            let p = over.point;
            let lies = along(Vec3::new(p.x, p.y, p.z), self.n);
            let middle = 0.5 * (self.here + end);
            let sure = slope.lo >= 0.0 || slope.hi <= 0.0 || lies.hi - lies.lo <= 0.25 * self.zone;
            if !sure && middle > a && middle < b {
                self.ends.push(middle);
                continue;
            }
            self.ends.pop();
            self.here = end;
            return Ok(Read::At(
                end,
                (self.curve.point(end) - self.start).dot(self.n),
            ));
        }
        Ok(Read::End)
    }
}

/// The last place before the curve of `reading` turns back by the zone or more, or with `through` the first
/// place read where it is as far behind its start; `None` where it does not, or where that is not told in
/// [`PIECES`] pieces.
///
/// The place given is the last that is within half the zone of the farthest. With it comes how far along
/// the normal the farthest place read lies from the start.
///
/// # Errors
///
/// Where the budget runs out or the stop is set.
fn turn(
    reading: &mut Reading<'_>,
    through: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, LocalError> {
    let zone = reading.zone;
    let mut way = 0.0;
    let (mut most, mut at) = (0.0, reading.here);
    while let Read::At(t, h) = reading.next(budget, stop)? {
        if way == 0.0 {
            if h.abs() < zone {
                continue;
            }
            way = h.signum();
        }
        let h = way * h;
        if h > most - 0.5 * zone {
            at = t;
        }
        most = h.max(most);
        if through && h <= -zone {
            return Ok(Some((t, way * most)));
        }
        if !through && most - h >= zone {
            return Ok(Some((at, way * most)));
        }
    }
    Ok(None)
}

/// Where the corner can lie once the face across has gone `by` along its normal, past the turn that `reading`
/// has just come to ([`turn`]).
#[derive(Clone, Copy, PartialEq, Debug)]
enum Later {
    /// Between these places.
    Between(f64, f64),
    /// Anywhere up to this place.
    UpTo(f64),
    /// Nowhere that is told: the edge ends on its way back, or takes too many pieces.
    Nowhere,
}

/// The stretch between two turns on which the edge first comes past the height `by` the way it set out. A turn
/// no higher than `by` is one the face has gone past too; the last stretch is taken where none comes so far, as
/// the edge runs on there.
///
/// With `through` turns are not told. There it is all up to the first place where the edge has come back
/// through the height `by`, having been past it.
///
/// # Errors
///
/// Where the budget runs out or the stop is set.
fn next_stretch(
    reading: &mut Reading<'_>,
    (by, through): (f64, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Later, LocalError> {
    let zone = reading.zone;
    let (way, by) = (by.signum(), by.abs());
    reading.read = 0;
    // the turn last come to, its height, and whether the edge is on its way out from it
    let place = reading.here;
    let mut height = way * (reading.curve.point(place) - reading.start).dot(reading.n);
    let (mut at, mut out, mut low) = (place, false, place);
    let mut past = false;
    loop {
        let (t, h) = match reading.next(budget, stop)? {
            Read::At(t, h) => (t, way * h),
            Read::End if through => return Ok(Later::UpTo(reading.here)),
            Read::End if out => return Ok(Later::Between(low, reading.here)),
            Read::End | Read::Unread => return Ok(Later::Nowhere),
        };
        if through {
            past |= h > by;
            if past && h <= by - zone {
                return Ok(Later::UpTo(t));
            }
            continue;
        }
        // how far the edge has come on since the turn, the way it goes now
        let sign = if out { 1.0 } else { -1.0 };
        let on = sign * (h - height);
        if on > -0.5 * zone {
            at = t;
        }
        if on > 0.0 {
            height = h;
        }
        if on <= -zone {
            if out && height > by {
                return Ok(Later::Between(low, at));
            }
            if !out {
                low = at;
            }
            out = !out;
            (at, height) = (t, h);
            reading.read = 0;
        }
    }
}

/// Whether a face that goes `by` along its normal goes the way of an edge that turns `top` along it from its
/// start, and past the turn; one whose faces are `still` has no other end.
fn past_the_turn(by: f64, top: f64, still: bool) -> bool {
    by * top > 0.0 && (still || by.abs() >= top.abs())
}

/// Whether `points` are all within `zone` of the half plane from the axis (a point and a unit direction)
/// through `at`, and beyond the axis by more than that: so is the net's curve, which lies in their hull.
fn half_plane(points: &[[f64; 3]], (o, z): (Point3, Vec3), at: Point3, zone: f64) -> bool {
    let from = at - o;
    let out = from - z * from.dot(z);
    let far = out.length();
    if far <= zone {
        return false;
    }
    let out = out * (1.0 / far);
    let aside = z.cross(out);
    points.iter().all(|&[x, y, w]| {
        let p = Point3::new(x, y, w) - o;
        p.dot(aside).abs() < zone && p.dot(out) > zone
    })
}

impl<'a> Work<'a, '_> {
    /// The [`Leg`]s of the corner `v` among `faces`, for [`Self::keep_before_the_end`].
    ///
    /// perf: for each corner on a net's curve beside a plane that edge is read once along its length, in a
    /// few pieces; nothing for other corners.
    ///
    /// # Errors
    ///
    /// Where the budget runs out or the stop is set.
    pub(super) fn legs(
        &mut self,
        v: VertexId,
        faces: &BTreeSet<FaceId>,
    ) -> Result<Vec<Leg<'a>>, LocalError> {
        let mut legs = Vec::new();
        if faces.len() > 3 {
            return Ok(legs);
        }
        let body = self.body;
        let vertex = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        for edge in vertex.edges() {
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                continue;
            };
            let fins = self.around(edge.id())?;
            let mut across = faces.iter().copied().filter(|f| !fins.contains(f));
            let (Some(face), None) = (across.next(), across.next()) else {
                continue;
            };
            let old = body.face(face).ok_or_else(|| absent(face.into()))?;
            let [start, end] = edge.ends();
            if start == end || !matches!(curve, Curve::Nurbs(_)) || curve.as_line().is_some() {
                continue;
            }
            let way = if start == v {
                [interval.min(), interval.max()]
            } else {
                [interval.max(), interval.min()]
            };
            // perf: a circle meets a plane twice at most, the second time the other way round, which
            // `same_sense` tells
            let Some(n) = self.flat_along(old, &fins, (curve, vertex.point()))? else {
                continue;
            };
            let zone = self.res.zone().mm();
            let Some(ends) = self.told_by(&fins, vertex.point())? else {
                continue;
            };
            let through = ends == Ends::Through;
            let mut reading = Reading::new(curve, way, n, zone);
            let Some((last, top)) = turn(&mut reading, through, self.budget, self.stop)? else {
                continue;
            };
            let part = |a: f64, b: f64| Extent1d::new(a.min(b), a.max(b));
            let Some(before) = part(way[0], last) else {
                continue;
            };
            let by = self.goes(old, n)?;
            let still = !fins.iter().any(|f| self.new.contains_key(f));
            let later = if !past_the_turn(by, top, still) {
                None
            } else if still {
                continue;
            } else {
                match next_stretch(&mut reading, (by, through), self.budget, self.stop)? {
                    Later::Between(a, b) => part(a, b),
                    Later::UpTo(b) => part(way[0], b),
                    Later::Nowhere => None,
                }
            };
            legs.push(Leg {
                edge: edge.id(),
                face,
                curve,
                run: *interval,
                before,
                later,
                ends,
            });
        }
        Ok(legs)
    }

    /// The normal of the old surface of `across` along the edge `curve` from its end `at`, where that is one and
    /// the same all along and stays so: `across` is a plane that stays parallel to itself, or a cylinder or cone
    /// that keeps its axis and slope and has the edge in a half plane from that axis ([`half_plane`]). Each of
    /// the faces `fins` goes along its normals, by a translation (beside a plane), or not at all.
    fn flat_along(
        &mut self,
        across: Face<'_>,
        fins: &[FaceId],
        (curve, at): (&Curve, Point3),
    ) -> Result<Option<Vec3>, LocalError> {
        let flat = |p: &Plane| p.normal(Point2::new(0.0, 0.0)).as_vec();
        let slides = self.slides();
        let slid = |f: &FaceId| slides.is_some_and(|(faces, _)| faces.contains(f));
        let along = |f: &FaceId| !self.new.contains_key(f) || self.moves.along.contains_key(f);
        let was = across.surface();
        let (was_on, on) = match (was, self.surface_of(across.id())?) {
            (Surface::Plane(was), Surface::Plane(now)) => {
                let n = flat(was);
                let steady = fins.iter().all(|f| along(f) || slid(f));
                return Ok((steady && same_direction(n, flat(now))).then_some(n));
            }
            (Surface::Cylinder(was), Surface::Cylinder(now)) => (was.frame(), now.frame()),
            (Surface::Cone(was), Surface::Cone(now)) if was.half_angle() == now.half_angle() => {
                (was.frame(), now.frame())
            }
            _ => return Ok(None),
        };
        let Curve::Nurbs(net) = curve else {
            return Ok(None);
        };
        if was_on != on || !fins.iter().all(along) {
            return Ok(None);
        }
        let axis = (was_on.origin(), was_on.z().as_vec());
        let count = net.points().len();
        self.budget
            .charge(u64::try_from(count).unwrap_or(u64::MAX))
            .map_err(CurveError::Exhausted)?;
        if !half_plane(net.points(), axis, at, self.res.zone().mm()) {
            return Ok(None);
        }
        let was = was.clone();
        let (uv, _) = self.foot(&was, at)?;
        Ok(was.normal(uv, SIDES).map(UnitVec3::as_vec))
    }

    /// How far the plane, cylinder or cone `across` goes along its normal `n`.
    fn goes(&self, across: Face<'_>, n: Vec3) -> Result<f64, LocalError> {
        if let Surface::Plane(was) = across.surface()
            && let Surface::Plane(now) = self.surface_of(across.id())?
        {
            return Ok((now.frame().origin() - was.frame().origin()).dot(n));
        }
        Ok(self.moves.along.get(&across.id()).copied().unwrap_or(0.0))
    }

    /// The faces moved by one translation, and the translation.
    fn slides(&self) -> Option<(&BTreeSet<FaceId>, Vec3)> {
        let carry = self.carry.as_ref()?;
        let by = carry.map.translation_part();
        (carry.map == Affine::translation(by)).then_some((&carry.faces, by))
    }

    /// How the way along an edge of the faces `fins` from its end `at` is told to end; `None` where nothing
    /// is told (module docs).
    fn told_by(&mut self, fins: &[FaceId], at: Point3) -> Result<Option<Ends>, LocalError> {
        let (&[a, b], true) = (fins, fins.iter().any(|f| self.offset(*f))) else {
            return Ok(Some(Ends::Turn));
        };
        if a == b {
            return Ok(Some(Ends::Turn));
        }
        let mut normals = Vec::with_capacity(2);
        let mut flat = false;
        for f in [a, b] {
            pay(self.budget, self.stop)?;
            let own = self.body.face(f).ok_or_else(|| absent(f.into()))?;
            let own = own.surface().clone();
            flat |= matches!(own, Surface::Plane(_));
            let (uv, _) = self.foot(&own, at)?;
            normals.extend(own.normal(uv, SIDES).map(UnitVec3::as_vec));
        }
        Ok(match *normals {
            [n, m] if flat && n.dot(m).abs() <= UPRIGHT => Some(Ends::SquareTurn),
            [_, _] if flat => Some(Ends::Through),
            _ => None,
        })
    }

    /// Whether `f` goes along its normals.
    fn offset(&self, f: FaceId) -> bool {
        self.new.contains_key(&f) && self.moves.along.contains_key(&f)
    }

    /// The translation that takes both faces of the edge of `leg` along.
    fn slid_whole(&self, leg: &Leg<'_>) -> Result<Option<Vec3>, LocalError> {
        let fins = self.around(leg.edge)?;
        let slides = self.slides();
        Ok(slides.and_then(|(faces, by)| fins.iter().all(|f| faces.contains(f)).then_some(by)))
    }

    /// Whether the moves lead from `at`, on the old edge of `leg`, to `p`: along the normal there of each face
    /// of the edge `p` is as far from `at` as the face goes, within the tolerance and [`OFF`] of the longest
    /// way.
    /// With `whole`, the edge's faces are slid and `p` is taken back by it: it has to be `at`.
    fn led(
        &mut self,
        leg: &Leg<'_>,
        (at, p): (Point3, Point3),
        whole: bool,
    ) -> Result<bool, LocalError> {
        let fins = self.around(leg.edge)?;
        let mut ways = Vec::with_capacity(fins.len());
        let mut normals: Vec<Vec3> = Vec::with_capacity(fins.len());
        for f in fins {
            pay(self.budget, self.stop)?;
            let own = self.body.face(f).ok_or_else(|| absent(f.into()))?;
            let own = own.surface().clone();
            let (uv, _) = self.foot(&own, at)?;
            let Some(n) = own.normal(uv, SIDES) else {
                return Ok(false);
            };
            let n = n.as_vec();
            let goes = match self.slides() {
                Some(_) if whole => 0.0,
                Some((faces, by)) if faces.contains(&f) => by.dot(n),
                _ => self.moves.along.get(&f).copied().unwrap_or(0.0),
            };
            ways.push(((p - at).dot(n), goes));
            normals.push(n);
        }
        if leg.ends == Ends::SquareTurn
            && let [n, m] = *normals
            && n.dot(m).abs() > UPRIGHT
        {
            return Ok(false);
        }
        let longest = ways.iter().fold(0.0_f64, |l, w| l.max(w.1.abs()));
        let off = self.tol + OFF * longest;
        let still = longest == 0.0;
        Ok(ways.iter().all(|(is, goes)| (is - goes).abs() <= off)
            && (!still || p.distance(at) <= off))
    }

    /// Takes from `hits` those off the parts of a leg ([module](self)). Where that leaves none, the
    /// vertex being placed says so ([`GapCause::MeetingEnded`]).
    ///
    /// # Errors
    ///
    /// Those of the feet, or where the budget runs out or the stop is set.
    pub(super) fn keep_before_the_end(
        &mut self,
        hits: &mut Vec<Crossing>,
    ) -> Result<(), LocalError> {
        for k in 0..self.legs.len() {
            let Some(&leg) = self.legs.get(k) else {
                break;
            };
            if hits.is_empty() {
                break;
            }
            // an edge carried whole is read where it was
            let back = self.slid_whole(&leg)?;
            let mut kept = Vec::with_capacity(hits.len());
            for hit in hits.iter() {
                pay(self.budget, self.stop)?;
                let (run, p) = (&leg.run, hit.1 - back.unwrap_or(Vec3::ZERO));
                let found = self
                    .feet
                    .invert(leg.curve, p, Some(run), self.budget, self.stop)?;
                let foot = leg.curve.foot_within(run, p, found);
                let past = !leg.reaches((foot.at, foot.point), self.tol)
                    && self.led(&leg, (foot.point, p), back.is_some())?;
                if !past {
                    kept.push(*hit);
                }
            }
            if kept.is_empty() {
                self.ended.get_or_insert(GapCause::MeetingEnded {
                    edge: leg.edge,
                    face: leg.face,
                });
            }
            *hits = kept;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{Later, Reading, next_stretch, past_the_turn, turn};
    use crate::error::LocalError;

    /// The cubic with these heights at its four points, 1 apart along x.
    fn cubic(heights: [f64; 4]) -> Curve {
        let points = heights
            .into_iter()
            .zip([0.0, 1.0, 2.0, 3.0])
            .map(|(z, x)| [x, 0.0, z])
            .collect();
        let ends = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(3, ends.to_vec()).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn turned(heights: [f64; 4], way: [f64; 2], zone: f64) -> Option<f64> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let c = cubic(heights);
        turn(
            &mut Reading::new(&c, way, Vec3::Z, zone),
            false,
            &mut budget,
            &stop,
        )
        .unwrap()
        .map(|(at, _)| at)
    }

    /// `3 t (1 - t) (1 - 2 t)`: up to 0.28868 at `(1 - 1/sqrt 3) / 2`, down as far under 0, and back.
    #[test]
    fn an_edge_turns_at_its_top() {
        let top = 0.5 * (1.0 - 1.0 / 3.0_f64.sqrt());
        let wave = [0.0, 1.0, -1.0, 0.0];
        for (heights, way, at) in [
            (wave, [0.0, 1.0], top),
            (wave, [1.0, 0.0], 1.0 - top),
            (wave.map(|h: f64| -h), [0.0, 1.0], top),
        ] {
            let found = turned(heights, way, 1e-5).unwrap();
            // within the zone of the top in height, so within its root along the edge
            assert!((found - at).abs() < 3e-3, "{found} for {at}");
        }
        assert_eq!(turned([0.0, 1.0, 2.0, 3.0], [0.0, 1.0], 1e-5), None);
        // the way back is 0.57735: a longer one is none, that one is
        assert_eq!(turned(wave, [0.0, 1.0], 0.578), None);
        assert!(turned([0.0, 2.0, -1.0, 0.0], [0.0, 1.0], 0.5).is_some());
    }

    /// The cubic of [`an_edge_turns_at_its_top`], and that of the other sign.
    #[test]
    fn a_face_past_the_top_goes_past_the_turn() {
        for sign in [1.0, -1.0] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let c = cubic([0.0, sign, -sign, 0.0]);
            let mut reading = Reading::new(&c, [0.0, 1.0], Vec3::Z, 1e-5);
            let found = turn(&mut reading, false, &mut budget, &stop).unwrap();
            let (_, top) = found.unwrap();
            assert!((top - sign * 3.0_f64.sqrt() / 6.0).abs() < 1e-5, "{top}");
            assert!(past_the_turn(sign * 0.3, top, false));
            assert!(!past_the_turn(sign * 0.28, top, false));
            assert!(past_the_turn(sign * 0.28, top, true));
            assert!(!past_the_turn(-sign * 0.3, top, true));
            assert!(!past_the_turn(0.0, top, true));
        }
    }

    #[test]
    fn an_edge_that_comes_back_short_of_its_start_is_not_through() {
        let through = |heights| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let c = cubic(heights);
            let mut reading = Reading::new(&c, [0.0, 1.0], Vec3::Z, 1e-5);
            turn(&mut reading, true, &mut budget, &stop)
                .unwrap()
                .map(|(at, _)| at)
        };
        // 3 t (1 - t) (1 - 2 t) is under 0 from the middle on; with t^3 more it never is
        assert!(through([0.0, 1.0, -1.0, 0.0]).is_some_and(|t| t > 0.5));
        assert_eq!(through([0.0, 1.0, -1.0, 1.0]), None);
    }

    #[test]
    fn a_turn_is_paid_for_and_stops() {
        let (c, way) = (cubic([0.0, 1.0, -1.0, 0.0]), [0.0, 1.0]);
        let read = |grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let mut reading = Reading::new(&c, way, Vec3::Z, 1e-5);
            let found = turn(&mut reading, false, &mut budget, stop);
            (found, budget.used())
        };
        let (whole, used) = read(u64::MAX, &Stop::new());
        assert!(whole.unwrap().is_some());
        assert!(read(used, &Stop::new()).0.unwrap().is_some());
        for grant in 0..used {
            assert!(read(grant, &Stop::new()).0.is_err(), "{grant} of {used}");
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(read(used, &stop).0, Err(LocalError::Stopped)));
    }

    /// Heights at the whole numbers 0, 1, 2, ..., straight between them: every one inside is a turn.
    fn zigzag(heights: &[f64]) -> Curve {
        let points = heights.iter().zip(0_u32..);
        let points = points.map(|(z, x)| [f64::from(x), 0.0, *z]).collect();
        let last = heights.len() - 1;
        let inner = (0_u32..).take(heights.len()).map(f64::from);
        let knots = core::iter::once(0.0)
            .chain(inner)
            .chain(core::iter::once(f64::from(u32::try_from(last).unwrap())))
            .collect();
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn later(c: &Curve, way: [f64; 2], by: f64, through: bool) -> Later {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut reading = Reading::new(c, way, Vec3::Z, 1e-5);
        let first = turn(&mut reading, through, &mut budget, &stop).unwrap();
        assert!(first.is_some_and(|(_, top)| past_the_turn(by, top, false)));
        next_stretch(&mut reading, (by, through), &mut budget, &stop).unwrap()
    }

    /// Whether the two are the same within a thousandth along the edge.
    fn alike(found: Later, want: Later) -> bool {
        let near = |a: f64, b: f64| (a - b).abs() < 1e-3;
        match (found, want) {
            (Later::Between(a, b), Later::Between(c, d)) => near(a, c) && near(b, d),
            (Later::UpTo(a), Later::UpTo(b)) => near(a, b),
            (found, want) => found == want,
        }
    }

    #[test]
    fn a_face_past_some_turns_meets_the_edge_before_the_next() {
        // tops of 1, 3, 2 and 5 at 1, 3, 5 and 7, with dips between them
        let heights = [0.0, 1.0, -1.0, 3.0, 0.5, 2.0, -2.0, 5.0, 4.0, 9.0];
        for sign in [1.0, -1.0] {
            let c = zigzag(&heights.map(|h| sign * h));
            for (by, want) in [
                (1.0, Later::Between(2.0, 3.0)),
                (2.9, Later::Between(2.0, 3.0)),
                // past the second top the third, lower, is passed too
                (3.0, Later::Between(6.0, 7.0)),
                (4.9, Later::Between(6.0, 7.0)),
                (5.5, Later::Between(8.0, 9.0)),
                // none comes so far: the last stretch, which runs on
                (12.0, Later::Between(8.0, 9.0)),
            ] {
                let found = later(&c, [0.0, 9.0], sign * by, false);
                assert!(alike(found, want), "{sign} {by}: {found:?}");
            }
        }
        // from the other end, the heights from there on
        let c = zigzag(&heights.map(|h| h - 9.0));
        let back: Vec<f64> = heights.iter().rev().map(|h| h - 9.0).collect();
        let found = later(&zigzag(&back), [9.0, 0.0], 2.0, false);
        assert!(alike(found, Later::Between(7.0, 6.0)), "{found:?}");
        let found = later(&c, [9.0, 0.0], -6.0, false);
        assert!(alike(found, Later::Between(7.0, 6.0)), "{found:?}");
    }

    #[test]
    fn an_edge_that_ends_on_its_way_back_has_no_later_stretch() {
        let c = zigzag(&[0.0, 1.0, -1.0, 3.0, 0.0]);
        let whole = [0.0, 4.0];
        assert!(alike(
            later(&c, whole, 2.0, false),
            Later::Between(2.0, 3.0)
        ));
        assert_eq!(later(&c, whole, 3.5, false), Later::Nowhere);
    }

    #[test]
    fn beside_a_leaning_side_the_way_ends_where_the_edge_comes_back_through_the_moved_face() {
        let c = zigzag(&[0.0, 1.0, -1.0, 3.0, 2.5, 4.0, 1.0, 9.0]);
        let found = |by| later(&c, [0.0, 7.0], by, true);
        // at 2 the dip to 2.5 stays short of the face; the edge is back at it at 5 + 2/3
        let Later::UpTo(end) = found(2.0) else {
            panic!("{:?}", found(2.0));
        };
        assert!(end > 5.666 && end <= 6.0, "{end}");
        assert!(alike(found(5.0), Later::UpTo(7.0)), "{:?}", found(5.0));
    }

    #[test]
    fn a_later_stretch_is_paid_for_and_stops() {
        let c = zigzag(&[0.0, 1.0, -1.0, 3.0, 0.5, 5.0, 2.0, 9.0]);
        let read = |grant: u64, stop: &Stop| {
            let mut reading = Reading::new(&c, [0.0, 7.0], Vec3::Z, 1e-5);
            turn(&mut reading, false, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let mut budget = Budget::new(grant);
            let found = next_stretch(&mut reading, (4.0, false), &mut budget, stop);
            (found, budget.used())
        };
        let (whole, used) = read(u64::MAX, &Stop::new());
        assert!(alike(whole.unwrap(), Later::Between(4.0, 5.0)));
        assert!(read(used, &Stop::new()).0.is_ok());
        for grant in 0..used {
            assert!(read(grant, &Stop::new()).0.is_err(), "{grant} of {used}");
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(read(used, &stop).0, Err(LocalError::Stopped)));
    }
}
