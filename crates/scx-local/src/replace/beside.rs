// Written for solidcorex. Apache-2.0.
//! The side of a round's edge on which a tangent wall, moved in, meets the round (row `PF7800`,
//! solidcore #37586).
//!
//! A plane tangent to a cylinder or a cone along a ruling, moved in parallel to itself, meets it
//! again on both sides of that ruling: in two rulings of a cylinder, in the two arms of a
//! parabola on a cone (a rolling ball round whose radius grows evenly along its edge). The round
//! stands on one side only, so its wall runs on to that one, whichever crossing is nearer the
//! old corner. On a cylinder cut square the two are as near as each other. On a cone they are
//! not: the section across it is an ellipse, and the wall's end moves along the ruling too.
//!
//! It is the same where the wall leans, and where the round moves, alone or with its wall (row
//! `PF9428`): the two crossings lie either side of the round's axis as it stands now, not of
//! the old ruling, which a round moved along its wall leaves behind.
//!
//! Nor need the round's axis keep its direction. Going round the cylinder square to its axis, the
//! height over the wall changes by the wall's normal along the way, which has one sign on one side of
//! the plane through the axis and that normal and the other sign beyond it: the round goes out through
//! the wall on the one side and would come back in on the other, along an oblique cut (one ellipse) as
//! along two rulings (row `PF11219`: a round turned about its lid's normal and lifted took the crossing
//! where it comes back in, and stood out of the wall as a bulge).
//!
//! A plane that crosses the round there meets it in a second ruling already, and runs on from its
//! own: such a cut keeps the ordinary order. The two are told apart by how deep the plane stands in
//! the round between those rulings ([`touches`]), never by how long they are.
//!
//! The wall need not be a plane, nor known as one: a wall that stands still beside a moved round
//! may be held as a net (row `PF9483`). Its side is then read crossing by crossing, from the wall's
//! own normal there ([`Side::past`]). Two crossings or more are all asked; where some lie on the round's
//! side or at the touch, only those are chosen among. Where none does, the
//! vertex is refused ([`keep`]). One crossing alone
//! is taken without asking beside a plane, if the round is no net. Else it is asked too, at a standing round's rim
//! and at a ruling: the wall's net may end short of the crossing on the round's side, and the one it still
//! reaches is then the wrong one, however shallow the wall stands in the round (issue 3968). A round and
//! a wall that moved together and still touch may read a hair off that side: the touch is kept where the wall is
//! proved to leave the round again within the zone ([`Side::leaves`]), and refused where that is not told. Of
//! sections joined through a crossing node the one that runs along the old edge is chosen among all of them (`Work::along`).
//!
//! The old edge may stand beside the line the plane touches the round along (row `PF8594`: a
//! conic corner a hair off a circle, held as the cylinder that touches both its sides 2.4e-5 past
//! its ends). By the tolerance the plane is tangent all the same, and of its two crossings once
//! moved in the one off the round can be the nearer.
//!
//! A round about a rim that stands as a net is met by its moved wall in two rings, one either side of
//! the old rim (row `PF9882`). They are told apart by the side of the old rim they lie on, read from the
//! rim's own line in the round's parameters ([`Rim::past`]): how the round bends at the rim says nothing
//! of where it turns back further on.

use scx_brep::{EdgeId, EdgeShape, Face, FaceId, Use, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::patch::Patch;
use scx_surface::{Surface, SurfaceError};

use super::flip::plane;
use super::{GapCause, ReplaceUnsupported, SAME_DIRECTION, SIDES, Work, gap};
use crate::error::LocalError;

/// The way into a round's face from its ruling with a tangent wall that moves in.
#[derive(Debug, Clone)]
pub(super) struct Into {
    /// The ruling.
    pub(super) edge: EdgeId,
    /// The wall that moves.
    pub(super) wall: FaceId,
    /// The side of the round's new axis its face lies on.
    pub(super) side: Side,
}

/// How many steps along a wall [`Side::leaves`] takes, and their length in zones: all of them, with the lean,
/// just under one.
const STEPS: usize = 8;
const STEP: f64 = 0.12;

/// The side of a round's axis that its face lies on, along a wall tangent to it.
#[derive(Debug, Clone)]
pub(super) struct Side {
    /// The vertex whose crossings are told apart.
    vertex: VertexId,
    /// A point of the round's new axis.
    at: Point3,
    /// Which way that side lies.
    way: Way,
    /// The round and the wall where it is told at a rim: a crossing on the other side is then
    /// never the vertex's, not even the only one found (row `PF9882`).
    rim: Option<([FaceId; 2], Option<Rim>)>,
}

/// A closed rim as it runs once round a net: the band its use keeps to in the parameter across it,
/// and the side of that band the face lies on. A place of the net beyond the band, on whichever
/// side, is on that side of the rim itself, however the rim runs within it.
#[derive(Debug, Clone, Copy)]
struct Rim {
    /// The parameter across the rim: 0 for `u`, 1 for `v`.
    across: usize,
    /// The band.
    band: Ivl,
    /// 1 where the face lies above the band, -1 below.
    up: f64,
    /// Where the net's two ends across the rim meet, so that a place may lie beyond either border.
    round: Option<Round>,
}

/// The far border of a face on a net that closes across its rim.
#[derive(Debug, Clone, Copy)]
struct Round {
    /// The net's length across the rim.
    long: f64,
    /// How far above the middle of the rim's band the far border is at the least: between the two
    /// bands is the face's side of both. Further up a place may lie past the far border.
    least: f64,
}

/// How far from a whole turn, or from none, the ends of a closed use may stand in its net's
/// parameters, as a part of the net's length: their rounding.
const TURN: f64 = 1e-9;

/// The knots of a curve enclosed between two polls of the stop flag.
const BLOCK: usize = 64;

/// A use on a net: its curve, the range of it and the sense it is run in with the face on its left.
type Run<'a> = (&'a Curve2, Extent1d, f64);

/// Charges `work` units before they are done, and polls the stop flag.
///
/// # Errors
///
/// A set `stop`; a spent `budget`.
fn meter(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    budget
        .charge(work)
        .map_err(|e| SurfaceError::Exhausted(e).into())
}

/// The parameter `across` (0 for `u`, 1 for `v`) that `c` keeps to over `t`: its enclosures over
/// [`BLOCK`]s of knots, one unit a knot. `None` where one is not finite, or
/// a shift leaves more than four blocks' knots at one place.
///
/// # Errors
///
/// Those of [`meter`].
fn band_of(
    (c, t): (&Curve2, Extent1d),
    across: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ivl>, LocalError> {
    // The knots are read a block's end at a time, moved onto the pcurve's own parameter.
    let (knots, shift): (&[f64], _) = match c {
        Curve2::Nurbs(n) => (n.knots(), ParamShift::NONE),
        Curve2::OnChart(on) => match on.curve() {
            Curve::Nurbs(n) => (n.knots(), on.shift()),
            _ => (&[], ParamShift::NONE),
        },
        _ => (&[], ParamShift::NONE),
    };
    let mut all: Option<Ivl> = None;
    let mut from = t.min();
    let ends = knots.chunks(BLOCK).filter_map(|block| block.last());
    for to in ends.map(|&k| shift.apply(k)).chain([t.max()]) {
        meter(BLOCK as u64, budget, stop)?;
        let to = to.min(t.max());
        if to <= from {
            continue;
        }
        // Knots the shift moves onto one number cannot be parted: too many of them are not read.
        if let Curve2::OnChart(on) = c
            && on.spans_over(from, to) > 4 * BLOCK
        {
            return Ok(None);
        }
        let over = c.enclose_over(from, to);
        let x = if across == 0 { over.x } else { over.y };
        if !x.is_finite() {
            return Ok(None);
        }
        all = Some(all.map_or(x, |all| all.hull(x)));
        from = to;
    }
    Ok(all)
}

impl Rim {
    /// The rim on the net `s` whose use is `rim`; `others` are the face's other uses, `None` for one
    /// that has no curve on the net. They are asked for only where the net's two ends across the rim
    /// meet: there the far border is the one other use that runs once round, the other way, in a band
    /// that lies whole between the rim's and its next copy.
    ///
    /// `None` where the use does not run once round the net, or where the ends meet and there is no
    /// such far border: a border of several edges is not read.
    ///
    /// # Errors
    ///
    /// Those of [`meter`].
    fn of<'a>(
        s: &Surface,
        rim: Run<'_>,
        others: impl Iterator<Item = Option<Run<'a>>>,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LocalError> {
        let Surface::Nurbs(n) = s else {
            return Ok(None);
        };
        let [du, dv] = [ParamAxis::U, ParamAxis::V].map(|a| n.knot_vector(a).domain());
        let long = [
            n.period(ParamAxis::U)
                .unwrap_or_else(|| du.max() - du.min()),
            n.period(ParamAxis::V)
                .unwrap_or_else(|| dv.max() - dv.min()),
        ];
        // The parameter across a use that runs once round, and the side of it the face lies on: the
        // left of the way, above it in v where it runs up in u, below it in u where up in v.
        let winds = |(c, t, sense): Run<'_>| {
            let way = (c.point(t.max()) - c.point(t.min())) * sense;
            let [u, v] = [way.x / long[0], way.y / long[1]];
            let whole = |x: f64| (x.abs() - 1.0).abs() <= TURN;
            if whole(u) && v.abs() <= TURN {
                Some((1, u.signum()))
            } else if whole(v) && u.abs() <= TURN {
                Some((0, -v.signum()))
            } else {
                None
            }
        };
        let Some((across, up)) = winds(rim) else {
            return Ok(None);
        };
        let Some(band) = band_of((rim.0, rim.1), across, budget, stop)? else {
            return Ok(None);
        };
        let start = rim.0.point(rim.1.min());
        let (axis, long, ends) = if across == 0 {
            let ends = [du.min(), du.max()].map(|x| Point2::new(x, start.y));
            (ParamAxis::U, long[0], ends)
        } else {
            let ends = [dv.min(), dv.max()].map(|x| Point2::new(start.x, x));
            (ParamAxis::V, long[1], ends)
        };
        // Two ends apart at one place are not one border: the net is open there. Two that meet at
        // that place are taken to close, which asks for more and never tells a side wrong.
        let [a, b] = ends.map(|at| s.point(at));
        if n.period(axis).is_none() && a.distance(b) > 2.0 * tol {
            return Ok(Some(Self {
                across,
                band,
                up,
                round: None,
            }));
        }
        // A net with no period has no place past its ends: a band that strays there by its own rounding
        // stands on the end, on that end's side of the cut.
        let mut band = band;
        if n.period(axis).is_none() {
            let d = n.knot_vector(axis).domain();
            let slack = 4.0 * f64::EPSILON * (d.min().abs() + d.max().abs());
            if band.lo < d.min() && band.lo >= d.min() - slack && band.hi >= d.min() {
                band.lo = d.min();
            }
            if band.hi > d.max() && band.hi <= d.max() + slack && band.lo <= d.max() {
                band.hi = d.max();
            }
        }
        let half = 0.5 * (band.hi - band.lo);
        let mut least = None;
        for other in others {
            meter(1, budget, stop)?;
            let Some(other) = other else {
                return Ok(None);
            };
            let Some(way) = winds(other) else {
                continue;
            };
            if way != (across, -up) || least.is_some() {
                return Ok(None);
            }
            let Some(far) = band_of((other.0, other.1), across, budget, stop)? else {
                return Ok(None);
            };
            // its near side on the copy next above the rim, the rest of it from there
            let near = if up > 0.0 { far.lo } else { far.hi };
            let off = ((near - band.mid()) * up).rem_euclid(long);
            if !(off > half && off + (far.hi - far.lo) < long - half) {
                return Ok(None);
            }
            // Rounded down: a place on one end of the net is not short of a far border on the other.
            least = Some(off - 4.0 * f64::EPSILON * (near.abs() + band.mid().abs() + long));
        }
        Ok(least.map(|least| Self {
            across,
            band,
            up,
            round: Some(Round { long, least }),
        }))
    }

    /// Which side of the rim the foot `at` of `p` on the net `s` lies on, the face's where positive:
    /// how far `p` is from the band's edge on the net's line across the rim through that foot, none at
    /// all in the band. That is no distance from the rim, which may be nearer elsewhere, and how far
    /// `p` is off its foot is the caller's to ask.
    ///
    /// `None` where the side is open: in a band that the net is not proved to cross within `tol`
    /// ([`Self::beside`]); within `tol` of the band's edge in space but not along that line; and where the net closes across the rim, from the least the far border may be
    /// at round to the rim again, but right beside the rim.
    ///
    /// # Errors
    ///
    /// Those of [`Self::beside`].
    fn past(
        &self,
        s: &Surface,
        at: Point2,
        p: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, LocalError> {
        let half = 0.5 * (self.band.hi - self.band.lo);
        let x = if self.across == 0 { at.x } else { at.y };
        let mut off = (x - self.band.mid()) * self.up;
        // How many whole turns that copy is from the foot itself, which may stand on either end of
        // the net: the copy's own parameter no longer tells which.
        let mut turns = 0.0;
        if let Some(Round { long, least }) = self.round {
            // the copy of the place next above the rim; from the far border on, the one below it
            off = off.rem_euclid(long);
            if off >= least {
                off -= long;
            }
            turns = ((self.band.mid() + off * self.up - x) / long).round();
        }
        if off.abs() <= half {
            let beside = self.beside(s, at, turns, tol, budget, stop)?;
            return Ok(beside.then_some(0.0));
        }
        let edge = if (off > 0.0) == (self.up > 0.0) {
            self.band.hi
        } else {
            self.band.lo
        };
        let far = s.point(self.across_at(at, edge)).distance(p);
        // Below the rim on a net that closes, a place may be on the far border's side of it.
        let open = self.round.is_some() && off < 0.0;
        if (far <= tol && !self.beside(s, at, turns, tol, budget, stop)?) || (far > tol && open) {
            return Ok(None);
        }
        Ok(Some(far * off.signum()))
    }

    /// `at` with `x` for the parameter across the rim.
    fn across_at(&self, at: Point2, x: f64) -> Point2 {
        if self.across == 0 {
            Point2::new(x, at.y)
        } else {
            Point2::new(at.x, x)
        }
    }

    /// Whether the net's line across the rim through `at` is proved no longer than `tol` over the
    /// rim's band and on to the copy of `at` that is `turns` whole turns on: over each knot span of it
    /// the length of its partial, enclosed over the span, times the width, and the step at the net's
    /// cut where it goes over that, enclosed too.
    /// They are added as intervals, so the sum of many is still a bound. The walk ends at the span that
    /// makes it too long.
    ///
    /// An end of the net is a place on its own side of the cut ([`seat`]): a line from one end to the
    /// other goes over the step, one that stays on a side does not.
    ///
    /// # Errors
    ///
    /// Those of [`meter`], a unit for each span before it is read.
    // perf: one jet a knot span, for a crossing within the tolerance of a closed rim alone.
    fn beside(
        &self,
        s: &Surface,
        at: Point2,
        turns: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LocalError> {
        let Surface::Nurbs(n) = s else {
            return Ok(false);
        };
        let axis = if self.across == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let d = n.knot_vector(axis).domain();
        let x = if self.across == 0 { at.x } else { at.y };
        let (mut lo, mut hi) = ((0.0, self.band.lo.min(x)), (0.0, self.band.hi.max(x)));
        if self.round.is_some() {
            let foot = [true, false].map(|low| {
                let (copy, x) = seat(x, d, low);
                (copy + turns, x)
            });
            let band = [seat(self.band.lo, d, true), seat(self.band.hi, d, false)];
            lo = if foot[0] < band[0] { foot[0] } else { band[0] };
            hi = if foot[1] > band[1] { foot[1] } else { band[1] };
        }
        let mut wide = Ivl::from(0.0);
        let mut walk = [Some([lo.1, hi.1]), None];
        if lo.0 != hi.0 {
            // over the cut once, and not a whole turn round
            if hi.0 - lo.0 != 1.0 || hi.1 >= lo.1 {
                return Ok(false);
            }
            walk = [Some([lo.1, d.max()]), Some([d.min(), hi.1])];
            let end = |x: f64, side: Approach| {
                let at = self.across_at(at, x);
                let mut sides = SIDES;
                if let Some(across) = sides.get_mut(self.across) {
                    *across = side;
                }
                let [x, y, z] = n.point_over([at.x, at.y].map(Ivl::from), sides);
                Vec3::new(x, y, z)
            };
            wide = (end(d.min(), Approach::Above) - end(d.max(), Approach::Below)).norm();
        }
        // Read from the net's own knots, not through the pieces a whole box meets: those are listed,
        // and on a net with a period looked for among all its knots, before any is charged.
        let knots = n.knot_vector(axis).knots();
        for [mut from, hi] in walk.into_iter().flatten() {
            let first = knots.partition_point(|&k| k <= from);
            let inner = knots.iter().skip(first).copied();
            for to in inner.take_while(|&k| k < hi).chain([hi]) {
                if to <= from {
                    continue;
                }
                meter(1, budget, stop)?;
                let over = Ivl::new(from, to);
                let [u, v] = if self.across == 0 {
                    [over, Ivl::from(at.y)]
                } else {
                    [Ivl::from(at.x), over]
                };
                // the span above its own lower end
                let patch = Patch::at_from(s, self.across_at(at, from), SIDES);
                let Some(jet) = patch.and_then(|p| p.jet1(u, v)) else {
                    return Ok(false);
                };
                let way = if self.across == 0 { jet.su } else { jet.sv };
                wide = wide + way.norm() * Ivl::difference(to, from);
                if !within(wide, tol) {
                    return Ok(false);
                }
                from = to;
            }
        }
        Ok(within(wide, tol))
    }
}

/// The copy of the net's domain `d` that the parameter `x` across a closed net lies in, counted from
/// the net's own, and its place there. An end of the domain is in the net's own copy, on that end's
/// side of the cut. A parameter past the ends is taken outward by its rounding, down where `low`:
/// where that leaves open which side of a cut it is on, the cut is counted in.
fn seat(x: f64, d: Extent1d, low: bool) -> (f64, f64) {
    if (d.min()..=d.max()).contains(&x) {
        return (0.0, x);
    }
    let long = Ivl::difference(d.max(), d.min());
    let turns = (x - d.min()) / long.lo;
    let slack = 4.0 * f64::EPSILON * (1.0 + (x.abs() + d.min().abs()) / long.lo);
    let copy = if low {
        (turns - slack).ceil() - 1.0
    } else {
        (turns + slack).floor()
    };
    let place = Ivl::from(x) - Ivl::from(copy) * long;
    let place = if low { place.lo } else { place.hi };
    (copy, place.clamp(d.min(), d.max()))
}

/// Whether a length enclosed by `wide` is proved no more than `tol`.
fn within(wide: Ivl, tol: f64) -> bool {
    wide.hi <= tol
}

#[derive(Debug, Clone)]
enum Way {
    /// Along a plane: one way for all of it, square to the axis.
    Flat(Vec3),
    /// Along any other wall: `axis` crossed with the wall's normal, read at each point.
    Bent { axis: Vec3, wall: Surface },
    /// Of a round that stands as a net and has no axis on record: `axis` runs along the ruling,
    /// signed so that the round's own normal turns about it from the wall's the way its face lies,
    /// `bend` its radius at the ruling.
    Net {
        axis: Vec3,
        round: Surface,
        wall: Front,
        bend: f64,
    },
}

/// Where a standing net's edge is read: a point of it, its middle (that point again on a curved edge),
/// the way it runs there, and its parameters on the two faces, the round's with the way they run.
#[derive(Debug, Clone, Copy)]
struct Spot {
    at: Point3,
    mid: Point3,
    run: Vec3,
    round: (Point2, Vec2),
    wall: Point2,
}

/// A wall's normal on the side of the round's at the ruling.
#[derive(Debug, Clone)]
enum Front {
    /// A plane's.
    Flat(Vec3),
    /// Any other wall's, its own normal times the sign.
    Of(Surface, f64),
}

/// The normal of `wall` nearest `p`; `None` where the wall has none there, or `p` lies further than
/// twice the zone `tol` off the tangent plane there.
///
/// # Errors
///
/// Those of [`Surface::invert`]: a set `stop`, a spent `budget`, a defect.
fn normal_at(
    wall: &Surface,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, LocalError> {
    let inv = wall.invert(p, None, None, budget, stop)?;
    let foot = inv.foot();
    // Past a net's end the foot stops at its border. The wall runs on from there in its tangent
    // plane: its normal holds as far as the point lies in that plane.
    let normal = wall.normal(foot.at, SIDES).map(|n| *n);
    Ok(normal.filter(|&n| (p - foot.point).dot(n).abs() <= 2.0 * tol))
}

impl Side {
    /// How far `p`, a point of the wall and the round, lies on this side, at a rim read from its foot's
    /// place beside the rim ([`Rim::past`], `None` where that is); `None` where the wall
    /// tells no normal there ([`normal_at`]) or, where the round is read too, `p` lies further than
    /// twice the zone `tol` off it or it has no normal.
    ///
    /// # Errors
    ///
    /// Those of [`Surface::invert`]: a set `stop`, a spent `budget`, a defect.
    fn past(
        &self,
        p: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, LocalError> {
        let way = match &self.way {
            Way::Flat(way) => *way,
            Way::Bent { axis, wall } => {
                let normal = normal_at(wall, p, tol, budget, stop)?;
                let Some(way) = normal.and_then(|n| axis.cross(n).normalized()) else {
                    return Ok(None);
                };
                *way
            }
            // The round's normal turns from the wall's one way toward its face and the other way
            // off it, whatever curve its section is. On a circle this is the distance above.
            Way::Net {
                axis,
                round,
                wall,
                bend,
            } => {
                let inv = round.invert(p, None, None, budget, stop)?;
                let foot = inv.foot();
                if foot.distance > 2.0 * tol {
                    return Ok(None);
                }
                let front = match wall {
                    Front::Flat(n) => Some(*n),
                    Front::Of(s, sign) => normal_at(s, p, tol, budget, stop)?.map(|n| n * *sign),
                };
                if let Some((_, rim)) = &self.rim {
                    let Some(rim) = rim.filter(|_| front.is_some()) else {
                        return Ok(None);
                    };
                    return rim.past(round, foot.at, p, tol, budget, stop);
                }
                let own = round.normal(foot.at, SIDES);
                return Ok(front
                    .zip(own)
                    .map(|(front, own)| bend * front.cross(*own).dot(*axis)));
            }
        };
        Ok(Some((p - self.at).dot(way)))
    }

    /// Whether `p`, a crossing with no other beside it, may be taken as the one on this side: where it is on it
    /// ([`Self::on`]), and not where it is off one of the two nets ([`Self::off_either`]). `None` where the side is
    /// not told. Beside a plane, a round that is no net is not asked, for neither ends short of a crossing; nor is
    /// a round's net where its side is not told.
    ///
    /// # Errors
    ///
    /// Those of [`Self::past`] and [`Self::off_either`].
    fn takes(
        &self,
        p: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, LocalError> {
        if let Way::Flat(_) = self.way {
            return Ok(Some(true));
        }
        if let Some(d) = self.past(p, tol, budget, stop)? {
            return self.on(p, d, tol, budget, stop);
        }
        if let Way::Net {
            wall: Front::Flat(_),
            ..
        } = self.way
        {
            return Ok(Some(true));
        }
        // off one of the two nets it is no crossing of them
        Ok(self.off_either(p, tol, budget, stop)?.then_some(false))
    }

    /// Whether `p`, read `d` past the axis ([`Self::past`]), is the crossing on this side: `d` is not negative, or the
    /// two crossings are one place, `tol` apart at most.
    ///
    /// The size of a negative `d` doesn't tell how far apart they are. It is read from the wall's normal, and a wall
    /// that bends almost like the round turns with it: at 0.01 off the axis `d` can be 0.0000025. They mirror each
    /// other about the plane through the axes of two parallel cylinders, and about the round's own ruling beside a
    /// plane. Beside any other wall a cylinder crosses, how far the wall turns from `p` on bounds it
    /// ([`Self::leaves`]). `None` where `d` is less than `tol` and no bound holds.
    ///
    /// # Errors
    ///
    /// Those of [`Self::leaves`].
    fn on(
        &self,
        p: Point3,
        d: f64,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, LocalError> {
        if d >= 0.0 {
            return Ok(Some(true));
        }
        if self.rim.is_some() {
            return Ok(Some(d > -tol));
        }
        match &self.way {
            Way::Flat(_)
            | Way::Net {
                wall: Front::Flat(_),
                ..
            } => return Ok(Some(2.0 * -d <= tol)),
            Way::Bent {
                axis,
                wall: Surface::Cylinder(c),
            } if axis.cross(*c.frame().z()).length() <= SAME_DIRECTION => {
                let across = |v: Vec3| v - *axis * v.dot(*axis);
                if let Some(line) = across(c.frame().origin() - self.at).normalized() {
                    let off = across(p - self.at).cross(*line).length();
                    return Ok(Some(2.0 * off <= tol));
                }
            }
            Way::Bent { axis, wall } if d > -tol => {
                let leaves = self.leaves((*axis, wall), p, tol, budget, stop)?;
                return Ok(leaves.then_some(true));
            }
            Way::Bent { .. } | Way::Net { .. } => {}
        }
        Ok((d <= -tol).then_some(false))
    }

    /// Whether the `wall` is proved to leave the round about `axis` on this side within `tol` of `p`, where the two
    /// cross, square to the axis.
    ///
    /// Square to the axis the round is a circle, taken through `p`, and the wall a curve. From `p`'s foot on the wall,
    /// enclosed as the wall's own point at the foot's parameters, the curve goes this
    /// way, and leans off the way it starts by no more than its normals allow. They are enclosed over a box of the
    /// wall's parameters for each of [`STEPS`], so how far the curve can have sunk into the round by then is a sum,
    /// and where even that depth is outside the circle the wall has left it. Each box holds the curve that
    /// far: along the box's sides the wall is proved farther from the foot than the curve is long (the mean
    /// value form of its partials). Past a net's border the box reads the net run on.
    ///
    /// # Errors
    ///
    /// Those of [`Surface::invert`] and [`meter`], a unit for each piece of the net each box meets.
    // perf: a foot and at most eight boxes of partials, for a crossing read less than `tol` off its side
    fn leaves(
        &self,
        (axis, wall): (Vec3, &Surface),
        p: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LocalError> {
        let inv = wall.invert(p, None, None, budget, stop)?;
        let foot = inv.foot();
        let jet = wall.jet::<1>(foot.at, SIDES);
        let (Some(su), Some(sv), Some(normal)) =
            (jet.get(1, 0), jet.get(0, 1), wall.normal(foot.at, SIDES))
        else {
            return Ok(false);
        };
        let Some(way) = axis.cross(*normal).normalized() else {
            return Ok(false);
        };
        let exact = |v: Vec3| v.map(Ivl::from);
        let between = |a: Point3, b: Point3| {
            Vec3::new(
                Ivl::difference(a.x, b.x),
                Ivl::difference(a.y, b.y),
                Ivl::difference(a.z, b.z),
            )
        };
        // square to the axis and to each other, whatever `axis` and `way` are rounded by
        let up = exact(*way).cross(exact(axis)).unit();
        let Some((up, along)) = up.and_then(|up| Some((up, exact(axis).cross(up).unit()?))) else {
            return Ok(false);
        };
        // From `p` to the wall's own point at the foot, enclosed: the point the foot states is rounded, far from the
        // origin by more than the squares below may be out.
        let off = if let Surface::Nurbs(n) = wall {
            let [x, y, z] = n.point_less(
                [foot.at.x, foot.at.y].map(Ivl::from),
                SIDES,
                [p.x, p.y, p.z],
            );
            Vec3::new(x, y, z)
        } else {
            let here = Patch::at_from(wall, foot.at, SIDES)
                .and_then(|patch| patch.jet1(foot.at.x.into(), foot.at.y.into()));
            let Some(here) = here else {
                return Ok(false);
            };
            here.p - p.to_vec().map(Ivl::from)
        };
        if ![off.x, off.y, off.z].iter().all(|c| c.is_finite()) {
            return Ok(false);
        }
        let q = between(p, self.at);
        let f = q + off;
        let (x, y) = (f.dot(along), f.dot(up));
        // the foot's square less the circle's, which goes through `p`
        let out = off.dot(along) * (x + q.dot(along)) + off.dot(up) * (y + q.dot(up));
        // each reads one parameter of a step on the wall, to first order
        let (cu, cv) = (sv.cross(*normal), su.cross(*normal));
        let (cu, cv) = (cu * (1.0 / su.dot(cu)), cv * (1.0 / sv.dot(cv)));
        let here = Patch::at_from(wall, foot.at, SIDES)
            .and_then(|patch| patch.jet1(foot.at.x.into(), foot.at.y.into()))
            .map(|j| j.su.cross(j.sv));
        let (mut s, mut sunk) = (Ivl::from(0.0), Ivl::from(0.0));
        for _ in 0..STEPS {
            let to = s + Ivl::from(STEP * tol);
            // the curve's length to there, as it leans by a tenth at most
            let long = (to * Ivl::from(1.005)).hi;
            if (off.norm() + Ivl::from(long)).hi > tol {
                return Ok(false);
            }
            let (h, k) = (1.05 * long * cu.length(), 1.05 * long * cv.length());
            let u = Ivl::from(foot.at.x) + Ivl::new(-h, h);
            let v = Ivl::from(foot.at.y) + Ivl::new(-k, k);
            if !(u.is_finite() && v.is_finite()) {
                return Ok(false);
            }
            // how far the box goes from the foot, its ends rounded outward
            let (du, dv) = (u - Ivl::from(foot.at.x), v - Ivl::from(foot.at.y));
            meter(1, budget, stop)?;
            let spent = |e| LocalError::from(SurfaceError::Exhausted(e));
            // Square to both partials over the box: where they are continuous, what it is at the foot and how far
            // the second partials turn it, which stays as narrow far from the origin; across a crease as it is.
            let bends = Patch::jet_over_pieces(wall, u, v, budget).map_err(spent)?;
            let (partials, square) = if let Some((j, n)) = bends.zip(here) {
                let over_u = j.suu.cross(j.sv) + j.su.cross(j.suv);
                let over_v = j.suv.cross(j.sv) + j.su.cross(j.svv);
                let turned = over_u * du + over_v * dv;
                ([j.su, j.sv], n + turned)
            } else {
                meter(1, budget, stop)?;
                let jet = Patch::jet1_tight_over_pieces(wall, u, v, budget).map_err(spent)?;
                let Some(j) = jet else {
                    return Ok(false);
                };
                ([j.su, j.sv], j.su.cross(j.sv))
            };
            let holds = |c: Vec3, [own, other]: [Vec3<Ivl>; 2], h: f64, beside: Ivl| {
                let c = exact(c);
                let least = Ivl::from(h) * Ivl::from(c.dot(own).lo);
                let less = Ivl::from(beside.mag()) * Ivl::from(c.dot(other).mag());
                (least - less - c.norm() * Ivl::from(long)).lo > 0.0
            };
            let [su, sv] = partials;
            if !(holds(cu, [su, sv], h, dv) && holds(cv, [sv, su], k, du)) {
                return Ok(false);
            }
            let run = exact(axis).cross(square);
            let (on, rise) = (run.dot(along).mig(), run.dot(up).mag());
            let lean = Ivl::from(rise) / Ivl::from(on);
            if !(on > 0.0 && lean.hi <= 0.1) {
                return Ok(false);
            }
            sunk = sunk + (to - s) * Ivl::from(lean.hi);
            s = to;
            let deepest = Ivl::from(2.0) * Ivl::from(y.mag()) * sunk;
            if (s.square() + Ivl::from(2.0) * x * s + out - deepest).lo >= 0.0 {
                // a net that closes steps at its cut by what its ends are apart
                let uv = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi);
                return Ok(uv.and_then(|uv| wall.step_over(uv)) == Some(0.0));
            }
        }
        Ok(false)
    }

    /// Whether `p` lies further than twice the zone `tol` off the round's net or off a wall that is no
    /// plane: no meeting of the two nets, so on neither side of the rim. A plane is not asked, and a
    /// wall's goings on past its net's border are off it here. `false` for a round that is no net.
    ///
    /// # Errors
    ///
    /// Those of [`Surface::invert`]: a set `stop`, a spent `budget`, a defect.
    fn off_either(
        &self,
        p: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LocalError> {
        let Way::Net { round, wall, .. } = &self.way else {
            return Ok(false);
        };
        let wall = match wall {
            Front::Of(wall, _) => Some(wall),
            Front::Flat(_) => None,
        };
        for s in [Some(round), wall].into_iter().flatten() {
            if s.invert(p, None, None, budget, stop)?.foot().distance > 2.0 * tol {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Which of the crossings `ps` to choose among: those on every one of `sides`, if there are any,
/// and beside a wall that is not a plane those where it touches the round too ([`Side::on`]).
/// Else all of them where every wall is a plane. One crossing alone is kept without its side being read only beside a
/// plane and a round that is no net: a net may end short of the crossing on the round's side, and the one
/// found is the other. That one is dropped, unless the two are one place ([`Side::takes`]).
///
/// # Errors
///
/// [`ReplaceUnsupported::Undecided`] where the side is not told beside a wall that is not a plane;
/// [`GapCause::NoPoint`] where every crossing at a rim is on the other side or no meeting of the two;
/// those of [`Side::past`], so that a side left unread is never taken for one the crossing is off.
pub(super) fn keep(
    ps: &[Point3],
    sides: &[&Side],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<bool>, LocalError> {
    let all = vec![true; ps.len()];
    let rim = sides.iter().find_map(|s| s.rim.map(|(faces, _)| faces));
    let few = usize::from(rim.is_none());
    let Some(&Side { vertex, .. }) = sides.first().copied().filter(|_| ps.len() > few) else {
        // perf: beside a wall that is no plane, the feet of the one crossing there is
        for (&p, s) in ps.iter().flat_map(|p| sides.iter().map(move |s| (p, s))) {
            match s.takes(p, tol, budget, stop)? {
                Some(true) => {}
                Some(false) => return Ok(vec![false]),
                None => return Err(ReplaceUnsupported::Undecided { vertex: s.vertex }.into()),
            }
        }
        return Ok(all);
    };
    let mut on = Vec::with_capacity(ps.len());
    let mut told = true;
    // near a wall that bends and a little off its side, by a reading that doesn't bound how far
    let mut unclear: Vec<Point3> = Vec::new();
    for &p in ps {
        let mut every = true;
        for s in sides {
            let past = s.past(p, tol, budget, stop)?;
            let is = match s.way {
                Way::Flat(_)
                | Way::Net {
                    wall: Front::Flat(_),
                    ..
                } => Some(past.is_some_and(|d| d > tol)),
                // The round and a wall that bends moved together still touch, on neither side:
                // that crossing stands beside one further on, and the nearer is taken.
                Way::Bent { .. } | Way::Net { .. } => match past {
                    Some(d) => s.on(p, d, tol, budget, stop)?,
                    None => Some(false),
                },
            };
            if is != Some(true) {
                told &= past.is_some() || s.off_either(p, tol, budget, stop)?;
                if is.is_none() {
                    unclear.push(p);
                }
                every = false;
                break;
            }
        }
        on.push(every);
    }
    // perf: as many looks as there are crossings on the side, for each that is not told
    for &p in &unclear {
        let mut same = false;
        for (q, _) in ps.iter().zip(&on).filter(|(_, on)| **on) {
            crate::crossing::pay(budget, stop, 1)?;
            same |= p.distance(*q) <= tol;
        }
        if !same {
            return Err(ReplaceUnsupported::Undecided { vertex }.into());
        }
    }
    if on.contains(&true) {
        return Ok(on);
    }
    let flat = sides.iter().all(|s| matches!(s.way, Way::Flat(_)));
    match rim {
        Some(faces) if told => Err(gap(faces.to_vec(), GapCause::NoPoint { vertex }).into()),
        None if flat => Ok(all),
        _ => Err(ReplaceUnsupported::Undecided { vertex }.into()),
    }
}

/// Whether a plane along the rulings of a round of radius `bend`, at the angle of sine `turn` to its
/// tangent plane at one of them, touches the round there by the tolerance: between that ruling and
/// its other one it stands no deeper than `tol` in the round, `bend (1 - cos)`.
pub(super) fn touches(bend: f64, turn: f64, tol: f64) -> bool {
    let sin2 = turn * turn;
    sin2 <= 1.0 && bend * sin2 / (1.0 + sqrt(1.0 - sin2)) <= tol
}

impl Work<'_, '_> {
    /// For each ruling at the vertex `v` between a cylinder or cone and a plane tangent to it
    /// there, where either has moved (a cone's axis kept in direction): the side of the axis
    /// the round's face lies on, along the wall. So too beside any other wall tangent to a
    /// cylinder along a ruling, where one of the two has moved.
    ///
    /// # Errors
    ///
    /// Those of [`Self::foot`] on a moved wall.
    pub(super) fn round_sides(&mut self, v: VertexId) -> Result<Vec<Into>, LocalError> {
        let body = self.body;
        let Some(vx) = body.vertex(v) else {
            return Ok(Vec::new());
        };
        vx.edges()
            .filter_map(|e| {
                let fins: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
                let &[a, b] = fins.as_slice() else {
                    return None;
                };
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let Some(line) = curve.as_line() else {
                    let side = self.rim_side((v, vx.point()), (e.id(), [a, b]))?;
                    return Some(side.map(|(wall, side)| Into {
                        edge: e.id(),
                        wall,
                        side,
                    }));
                };
                let ends = [interval.min(), interval.max()].map(|t| line.point(t));
                [(a, b), (b, a)].into_iter().find_map(|(round, wall)| {
                    let side = self.round_side((v, round, wall), (e.id(), ends))?;
                    Some(side.map(|side| Into {
                        edge: e.id(),
                        wall,
                        side,
                    }))
                })
            })
            .collect()
    }

    /// [`Self::round_sides`] for one ruling between its `ends`; `None` where it is not such a one.
    fn round_side(
        &mut self,
        (vertex, round, wall): (VertexId, FaceId, FaceId),
        (edge, ends): (EdgeId, [Point3; 2]),
    ) -> Option<Result<Side, LocalError>> {
        let (body, new) = (self.body, &self.new);
        let (face, wall_was) = (body.face(round)?, body.face(wall)?);
        let to = |f: Face<'_>, id| new.get(&id).unwrap_or_else(|| f.surface()).clone();
        let flat = match plane(&to(wall_was, wall)) {
            Some((_, n)) => Some(n.normalized()?),
            None if self.new.contains_key(&round) || self.new.contains_key(&wall) => None,
            None => return None,
        };
        let run = ends[1] - ends[0];
        // The radius of the section across the ruling, a cone's at its wide end, and the round's
        // axis as it stands now.
        let (bend, frame) = match (face.surface(), to(face, round)) {
            // A net's radius is its new surface's; the axis still runs along the ruling.
            // A cylinder may have turned since: the edge is a ruling of the one it was.
            (was, Surface::Cylinder(c)) => {
                let was = match was {
                    Surface::Cylinder(was) => was,
                    _ => &c,
                };
                if was.frame().z().as_vec().cross(run).length() > self.tol {
                    return None;
                }
                (was.radius().mm(), *c.frame())
            }
            (Surface::Cone(was), Surface::Cone(c)) => {
                let (o, axis) = (was.frame().origin(), was.frame().z().as_vec());
                if axis.cross(c.frame().z().as_vec()).length() > SAME_DIRECTION {
                    return None;
                }
                let off = ends.map(|p| (p - o).cross(axis).length());
                let bend = off[0].max(off[1]) / fmath::cos(was.half_angle());
                (bend, *c.frame())
            }
            (_, Surface::Nurbs(_)) if !new.contains_key(&round) && new.contains_key(&wall) => {
                let flat = flat.map(|n| *n);
                let spot = Spot {
                    at: ends[0],
                    mid: ends[0] + (ends[1] - ends[0]) * 0.5,
                    run: *run.normalized()?,
                    round: beside(face, edge)?,
                    wall: beside(wall_was, edge)?.0,
                };
                return self.net_side((vertex, round, wall), (edge, spot), flat, None);
            }
            _ => return None,
        };
        // Both read at the ruling, whatever kind of surface the faces had (a net is as tangent).
        let (uv, along) = beside(face, edge)?;
        let j = face.surface().jet::<1>(uv, SIDES);
        let into = j.get(1, 0)? * -along.y + j.get(0, 1)? * along.x;
        let run = run.normalized()?;
        let into = (into - *run * into.dot(*run)).normalized()?;
        let (uv, _) = beside(wall_was, edge)?;
        let before = wall_was.surface().normal(uv, SIDES)?;
        // Where the edge has the two rulings of a wall that touches now ([`Work::turned_touch`]),
        // the round goes on from it past the wall and may not cross it again, however the wall
        // met it before.
        if !(self.has_rulings(edge) || touches(bend, into.dot(*before), self.tol)) {
            return None;
        }
        let (at, axis) = (frame.origin(), frame.z().as_vec());
        // The wall's two crossings lie either side of the axis along this line, however far the
        // round and the wall have moved and however the wall leans now.
        if let Some(after) = flat {
            let way = *axis.cross(*after).normalized()?;
            let side = way.dot(*into);
            return (side.abs() > SAME_DIRECTION).then_some(Ok(Side {
                vertex,
                at,
                rim: None,
                way: Way::Flat(way * side.signum()),
            }));
        }
        // A cone's two crossings beside a wall that bends are not told so.
        if matches!(face.surface(), Surface::Cone(_)) {
            return None;
        }
        // Along the round, square to its axis, a wall's height changes by its normal there: it is
        // crossed one way on one side and the other way on the other, so the sign its normal has
        // at the ruling tells the crossings apart wherever they are and however it bends.
        // A moved wall keeps its old one's parameters or its front (either way the sign is read
        // against its own normal nearest the ruling).
        let after = self.surface(wall)?.clone();
        // Two pieces of one cylinder, or its two sides at the seam, never cross: no crossing to tell.
        if let (Surface::Cylinder(r), Surface::Cylinder(w)) = (self.surface(round)?, &after)
            && self.coaxial(r, w)
        {
            return None;
        }
        let normal = if self.new.contains_key(&wall) {
            let mid = ends[0] + (ends[1] - ends[0]) * 0.5;
            match self.foot(&after, mid) {
                Ok((at, _)) => after.normal(at, SIDES)?,
                Err(e) => return Some(Err(e)),
            }
        } else {
            before
        };
        let side = axis.cross(*normal).normalized()?.dot(*into);
        (side.abs() > SAME_DIRECTION).then_some(Ok(Side {
            vertex,
            at,
            rim: None,
            way: Way::Bent {
                axis: axis * side.signum(),
                wall: after,
            },
        }))
    }

    /// [`Self::round_sides`] for a closed curved edge, the rim a round stands on held as a net, whose
    /// wall has moved (row `PF9882`). Whether the two were tangent, and the round bends there at all, is
    /// read at the vertex; which side of the rim a meeting of the two lies on, from the rim itself
    /// ([`Rim`]).
    fn rim_side(
        &mut self,
        (vertex, at): (VertexId, Point3),
        (edge, fins): (EdgeId, [FaceId; 2]),
    ) -> Option<Result<(FaceId, Side), LocalError>> {
        // An open rim's vertex may slide along it, to where the round goes on past the rim's line.
        let [from, to] = self.body.edge(edge)?.ends();
        if from != to {
            return None;
        }
        let [a, b] = fins;
        [(a, b), (b, a)].into_iter().find_map(|(round, wall)| {
            if self.new.contains_key(&round) || !self.new.contains_key(&wall) {
                return None;
            }
            let (face, wall_was) = (self.body.face(round)?, self.body.face(wall)?);
            if !matches!(self.surface(round)?, Surface::Nurbs(_)) {
                return None;
            }
            let (uv, along) = beside_at(face, edge, at)?;
            let j = face.surface().jet::<1>(uv, kept_side(along));
            let run = j.get(1, 0)? * along.x + j.get(0, 1)? * along.y;
            let wall_at = beside_at(wall_was, edge, at)?;
            let spot = Spot {
                at,
                mid: at,
                // a use that stands still at its end tells no way: its bend is not told either
                run: run.normalized().map_or(Vec3::ZERO, |run| *run),
                round: (uv, along),
                wall: wall_at.0,
            };
            let flat = plane(self.surface(wall)?).and_then(|(_, n)| n.normalized());
            let rim = Some(kept_side(wall_at.1));
            let side = self.net_side((vertex, round, wall), (edge, spot), flat.map(|n| *n), rim)?;
            let line = |side| {
                let line = rim_of(face, edge, self.tol, self.budget, self.stop)?;
                let rim = Some(([round, wall], line));
                Ok((wall, Side { rim, ..side }))
            };
            Some(side.and_then(line))
        })
    }

    /// [`Self::round_side`] for a round that stands and is held as a net: read from the net's own
    /// normal and its bend at the `spot`, proved with their rounding ([`net_bend`]). `flat` is the
    /// wall's new normal where it is a plane.
    ///
    /// A bend too small for the tolerance to tell over the face's size, were it the same all over
    /// it, gives no side, nor does one that is not read at a ruling: the ordinary choice stands. At
    /// a `rim`, given with the side of its knots the wall's face lies on, the bend is read all round
    /// the spot ([`rim_bend`]), and one that is not told there is [`ReplaceUnsupported::Undecided`],
    /// but where the wall is not tangent to the round whatever the bend. This is the bend at the
    /// spot: how far the face stands off its tangent plane further in is not asked.
    fn net_side(
        &mut self,
        (vertex, round, wall): (VertexId, FaceId, FaceId),
        (edge, spot): (EdgeId, Spot),
        flat: Option<Vec3>,
        rim: Option<[Approach; 2]>,
    ) -> Option<Result<Side, LocalError>> {
        let face = self.body.face(round)?;
        let wall_was = self.body.face(wall)?;
        let (uv, along) = spot.round;
        let sides = rim.map_or(SIDES, |_| kept_side(along));
        let own = face.surface().normal(uv, sides).map(|n| *n);
        let before = wall_was.surface().normal(spot.wall, rim.unwrap_or(SIDES));
        let before = before.map(|n| *n);
        let size = face.bounding_box()?;
        let size = (size.max() - size.min()).length();
        let small = 2.0 * self.tol / (size * size);
        let bend = if rim.is_some() {
            rim_bend(face.surface(), uv, along, small, self.tol)
        } else {
            net_bend(face.surface(), uv, along, small, SIDES)
        };
        // The most it bends, and the way into the face.
        let (most, into) = match bend {
            Bend::Small => return None,
            Bend::Unread { .. } if rim.is_none() => return None,
            Bend::Unread { most, into } => (most, into),
            Bend::Told(told) => (told.by.abs(), Some(told.into)),
        };
        // Along the rim both normals are square to it: with no way into the face, the sine between
        // them is that of the wall to the round.
        let turn = before.and_then(|before| match (into, own) {
            (Some(into), _) => Some(into.dot(before)),
            (None, Some(own)) => Some(own.cross(before).length()),
            (None, None) => None,
        });
        if rim.is_none() && turn.is_none() {
            return None;
        }
        if let Some(turn) = turn
            && !(self.has_rulings(edge) || touches(1.0 / most, turn, self.tol))
        {
            return None;
        }
        let after = self.surface(wall)?.clone();
        let front = if let Some(n) = flat {
            Ok(own.map(|own| Front::Flat(n * n.dot(own).signum())))
        } else {
            self.foot(&after, spot.mid).map(|(at, _)| {
                let sign = after.normal(at, SIDES)?.dot(own?).signum();
                Some(Front::Of(after, sign))
            })
        };
        if rim.is_none() && matches!(front, Ok(None)) {
            return None;
        }
        let round = self.surface(round)?.clone();
        Some(settled(front, bend, vertex).map(|(wall, told)| Side {
            vertex,
            at: spot.at,
            rim: None,
            way: told.way(spot.run, round, wall),
        }))
    }
}

/// The side of the knot lines through a place of a face's border its face lies on, in each
/// direction: on the left of the way `along`.
fn kept_side(along: Vec2) -> [Approach; 2] {
    [-along.y, along.x].map(|x| {
        if x < 0.0 {
            Approach::Below
        } else {
            Approach::Above
        }
    })
}

/// A bend that is told: `by` the curvature, toward the net's own normal `up` where positive, `run`
/// the way along the border and `into` the way into the face on its left.
#[derive(Debug, Clone, Copy)]
struct Told {
    by: f64,
    run: Vec3,
    into: Vec3,
    up: Vec3,
}

impl Told {
    /// The way of a side read from this bend of `round` beside `wall`, about the line along `run`.
    fn way(self, run: Vec3, round: Surface, wall: Front) -> Way {
        Way::Net {
            // Going into the face, on the left of `run`, the normal turns by `-by into`.
            axis: run * (run.dot(self.run) * self.by).signum(),
            round,
            wall,
            bend: 1.0 / self.by.abs(),
        }
    }
}

/// How a net bends at a place of its border, square to the way the border runs ([`net_bend`]).
#[derive(Debug, Clone, Copy)]
enum Bend {
    /// Proved no more than asked for.
    Small,
    /// Proved to be more, and which way.
    Told(Told),
    /// Not told: `most` bounds its size, and `into` is the way into the face where there is one.
    Unread { most: f64, into: Option<Vec3> },
}

/// [`net_bend`] at a rim, on every piece of the net that meets at `uv`: the bend on the side the
/// face lies ([`kept_side`]), told only where each other piece is told to bend the same way, with the
/// same normal but for what `tol` hides over the bend's radius.
///
/// Where the net goes on past the rim bending the other way, or flat, no one bend is the rim's (an
/// S of two arcs that join there). It says nothing of the net further on: [`Rim`] tells the sides.
// perf: four jets at a place, for a closed rim of a net alone.
fn rim_bend(s: &Surface, uv: Point2, along: Vec2, small: f64, tol: f64) -> Bend {
    let own = net_bend(s, uv, along, small, kept_side(along));
    let ways = [Approach::Below, Approach::Above];
    let all = ways
        .into_iter()
        .flat_map(|u| ways.map(|v| net_bend(s, uv, along, small, [u, v])));
    let (mut most, mut same) = (0.0_f64, true);
    for bend in all {
        most = most.max(match bend {
            Bend::Small => small,
            Bend::Told(told) => told.by.abs(),
            Bend::Unread { most, .. } => most,
        });
        same &= match (own, bend) {
            (Bend::Small, Bend::Small) => true,
            (Bend::Told(a), Bend::Told(b)) => {
                let off = a.up.cross(b.up).length();
                a.by * b.by > 0.0 && a.up.dot(b.up) > 0.0 && off <= tol * a.by.abs()
            }
            _ => false,
        };
    }
    let into = match own {
        _ if same => return own,
        Bend::Told(told) => Some(told.into),
        Bend::Unread { into, .. } => into,
        Bend::Small => None,
    };
    Bend::Unread { most, into }
}

/// The curvature of the net `s` at `uv` square to the way `along`, enclosed with the rounding of
/// its partials: the second form over the step `(Sv . R, -Su . R)`, square to the way `R` the border
/// runs, over the normal's length and the step's own squared. The sign and the size are of that one
/// enclosure. [`Bend::Small`] where the size is at most `small`; [`Bend::Unread`] where the partials
/// are not finite, the net has no normal or `along` no way there, or the sign or the size to a
/// thousandth is open. `sides` picks the piece where `uv` lies on a knot line.
fn net_bend(s: &Surface, uv: Point2, along: Vec2, small: f64, sides: [Approach; 2]) -> Bend {
    let unread = Bend::Unread {
        most: f64::INFINITY,
        into: None,
    };
    let jet = Patch::at_from(s, uv, sides).and_then(|p| p.jet(Ivl::from(uv.x), Ivl::from(uv.y)));
    let Some(j) = jet else {
        return unread;
    };
    let run = j.su * Ivl::from(along.x) + j.sv * Ivl::from(along.y);
    let normal = j.su.cross(j.sv);
    // Square to the run: the way into the face is `normal x run`.
    let into = normal.cross(run);
    let long = [normal, run, into].map(Vec3::<Ivl>::norm_squared);
    if long.iter().any(|l| !(l.lo > 0.0 && l.hi.is_finite())) {
        // Any way at all it bends no more than the size of the second form over the least of the
        // first, which is at least `|N|^2 / (|Su|^2 + |Sv|^2)`.
        let size = |v: Vec3<Ivl>| Ivl::from(v.dot(normal).mag());
        let form = size(j.suu) + size(j.suv) * Ivl::from(2.0) + size(j.svv);
        let first = j.su.norm_squared() + j.sv.norm_squared();
        let most = (form * first / (normal.norm() * normal.norm_squared())).hi;
        return if most.is_finite() {
            Bend::Unread { most, into: None }
        } else {
            unread
        };
    }
    let mid = |v: Vec3<Ivl>| v.map(Ivl::mid).normalized().map(|v| *v);
    let units = mid(run).zip(mid(into)).zip(mid(normal));
    let Some(((way, inward), up)) = units else {
        return unread;
    };
    let (a, b) = (j.sv.dot(run), -j.su.dot(run));
    let form = [
        j.suu.dot(normal) * a.square(),
        j.suv.dot(normal) * (Ivl::from(2.0) * a * b),
        j.svv.dot(normal) * b.square(),
    ];
    let [x, y, z] = form;
    let [n, r, _] = long;
    // The step is `R x N` in space, `|R| |N|` long.
    let by = (x + y + z) / (normal.norm() * n * r);
    let (least, most) = if by.lo > 0.0 {
        (by.lo, by.hi)
    } else if by.hi < 0.0 {
        (-by.hi, -by.lo)
    } else {
        (0.0, by.hi.max(-by.lo))
    };
    if most <= small {
        return Bend::Small;
    }
    if least > small && most - least <= 1e-3 * least {
        return Bend::Told(Told {
            by: by.mid(),
            run: way,
            into: inward,
            up,
        });
    }
    Bend::Unread {
        most: if most.is_nan() { f64::INFINITY } else { most },
        into: Some(inward),
    }
}

/// The wall's `front` with the bend that is told beside it.
///
/// # Errors
///
/// The front's own first, then [`ReplaceUnsupported::Undecided`] at `vertex` where there is none or
/// the bend is not told: a budget spent, a stop or a defect is never given as undecided.
fn settled(
    front: Result<Option<Front>, LocalError>,
    bend: Bend,
    vertex: VertexId,
) -> Result<(Front, Told), LocalError> {
    match (front?, bend) {
        (Some(front), Bend::Told(told)) => Ok((front, told)),
        _ => Err(ReplaceUnsupported::Undecided { vertex }.into()),
    }
}

/// The middle of `edge`'s use on `face`, and the way it runs there with the face on its left, seen
/// from the surface's front.
pub(super) fn beside(face: Face<'_>, edge: EdgeId) -> Option<(Point2, Vec2)> {
    let u = face.uses().find(|u| u.edge().id() == edge)?;
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let along = curve.jet::<1>(interval.mid(), Approach::Above).d[0];
    Some((curve.point(interval.mid()), along * u.sense().sign()))
}

/// The run of a use along its curve; `None` for a use that is a point.
fn run_of(u: Use<'_>) -> Option<Run<'_>> {
    match u.geom() {
        UseGeom::Pcurve { curve, interval } => Some((curve, *interval, u.sense().sign())),
        UseGeom::Point(_) => None,
    }
}

/// The closed rim `edge` of `face`, whose one use of it runs once round the face's net ([`Rim::of`]).
///
/// # Errors
///
/// Those of [`meter`]: a unit for each use looked at, and for each knot enclosed.
fn rim_of(
    face: Face<'_>,
    edge: EdgeId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rim>, LocalError> {
    let mut found = None;
    for u in face.uses() {
        meter(1, budget, stop)?;
        if u.edge().id() == edge {
            found = Some(u);
            break;
        }
    }
    let Some(rim) = found.and_then(run_of) else {
        return Ok(None);
    };
    let others = face.uses().filter(|u| u.edge().id() != edge).map(run_of);
    Rim::of(face.surface(), rim, others, tol, budget, stop)
}

/// As [`beside`], at the end of the use that stands at `at`.
fn beside_at(face: Face<'_>, edge: EdgeId, at: Point3) -> Option<(Point2, Vec2)> {
    let u = face.uses().find(|u| u.edge().id() == edge)?;
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    let off = |t: f64| face.surface().point(curve.point(t)).distance(at);
    let (lo, hi) = (interval.min(), interval.max());
    let (t, way) = if off(lo) <= off(hi) {
        (lo, Approach::Above)
    } else {
        (hi, Approach::Below)
    };
    Some((
        curve.point(t),
        curve.jet::<1>(t, way).d[0] * u.sense().sign(),
    ))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_num::error::ErrorKind;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Cylinder;

    use super::*;

    const ZONE: f64 = 1e-5;

    /// A net wall over x from -10 to 6 and y from 0 to 20: the plane z = 10 up to x = 5.9, then
    /// rising by `rise` to its border.
    fn wall(rise: f64) -> Surface {
        let along = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let across = KnotVector::new(1, vec![0., 0., 0.99, 1., 1.]).unwrap();
        let points = [(-10., 10.), (5.9, 10.), (6., 10. + rise)]
            .into_iter()
            .flat_map(|(x, z)| [[x, 0., z], [x, 20., z]])
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(across, along, net, None).unwrap(),
        ))
    }

    /// The sides a wall gives two crossings, on a round of 4 about the y axis' parallel through
    /// (6.1, 6.1) whose face lies toward x.
    fn kept(rise: f64, crossings: [Point3; 2]) -> Result<Vec<bool>, LocalError> {
        kept_within(&mut Budget::unlimited(), &Stop::new(), rise, crossings)
    }

    fn kept_within(
        budget: &mut Budget,
        stop: &Stop,
        rise: f64,
        crossings: [Point3; 2],
    ) -> Result<Vec<bool>, LocalError> {
        keep(&crossings, &[&beside_net(rise)], ZONE, budget, stop)
    }

    fn beside_net(rise: f64) -> Side {
        Side {
            vertex: VertexId::from_raw(0),
            at: Point3::new(6.1, 0., 6.1),
            rim: None,
            way: Way::Bent {
                axis: Vec3::Y * wall_sign(rise),
                wall: wall(rise),
            },
        }
    }

    /// A side that could not be read is not one the crossing is off: a set stop and a spent budget
    /// end the choice, also where a crossing before is on the round's side already.
    #[test]
    fn a_side_left_unread_ends_the_choice() {
        let off = sqrt(16. - 3.9 * 3.9);
        let [near, far] = [6.1 - off, 6.1 + off].map(|x| Point3::new(x, 10., 10.));
        let stop = Stop::new();
        let mut one = Budget::unlimited();
        let past = beside_net(0.).past(far, ZONE, &mut one, &stop).unwrap();
        assert!(past.unwrap() > ZONE && one.used() > 0);
        for limit in [0, one.used()] {
            let mut budget = Budget::new(limit);
            let e = kept_within(&mut budget, &stop, 0., [far, near]).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
        }
        stop.set();
        let mut budget = Budget::unlimited();
        let e = kept_within(&mut budget, &stop, 0., [far, near]).unwrap_err();
        assert!(matches!(e, LocalError::Stopped), "{e:?}");
    }

    /// So too beside a round held as a net: z = 10.5 - x^2 / 8, radius 4 at its top, cut by the wall
    /// z = 10 at x = -2 and 2, its face toward x. The round is read first, then a wall that is a net.
    #[test]
    fn a_net_round_left_unread_ends_the_choice() {
        let across = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let along = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let points = [(-4., 8.5), (0., 12.5), (4., 8.5)]
            .into_iter()
            .flat_map(|(x, z)| [[x, 0., z], [x, 20., z]])
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        let round = Surface::Nurbs(Arc::new(
            NurbsSurface::new(across, along, net, None).unwrap(),
        ));
        let mid = Point2::new(0.5, 0.5);
        let up = |s: &Surface| s.normal(mid, SIDES).unwrap().z.signum();
        let (flat, sign) = (wall(0.), up(&round));
        let fronts = [Front::Flat(Vec3::Z), Front::Of(flat.clone(), up(&flat))];
        let [far, near] = [-2., 2.].map(|x| Point3::new(x, 10., 10.));

        let mut read = Budget::unlimited();
        round
            .invert(near, None, None, &mut read, &Stop::new())
            .unwrap();
        assert!(read.used() > 0);
        for (front, limits) in fronts.into_iter().zip([vec![0], vec![0, read.used()]]) {
            let side = Side {
                vertex: VertexId::from_raw(0),
                at: Point3::new(0., 0., 10.5),
                rim: None,
                way: Way::Net {
                    axis: Vec3::Y * sign,
                    round: round.clone(),
                    wall: front,
                    bend: 4.,
                },
            };
            let choose =
                |budget: &mut Budget, stop: &Stop| keep(&[near, far], &[&side], ZONE, budget, stop);
            let on = choose(&mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(on, [true, false]);
            // one alone, where the round's net ends short of the other: also beside a plane
            for (p, on) in [(near, true), (far, false)] {
                let mut budget = Budget::unlimited();
                let got = keep(&[p], &[&side], ZONE, &mut budget, &Stop::new()).unwrap();
                assert_eq!(got, [on], "{p:?}");
            }
            for limit in limits {
                let e = choose(&mut Budget::new(limit), &Stop::new()).unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
            }
            let stop = Stop::new();
            stop.set();
            let e = choose(&mut Budget::unlimited(), &stop).unwrap_err();
            assert!(matches!(e, LocalError::Stopped), "{e:?}");
        }
    }

    /// S(u, v) = (u - v, d v, (u^2 - c v^2) / 2) over the unit square.
    fn saddle(d: f64, c: f64) -> Surface {
        let square = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let two = |i: u32| f64::from(u8::from(i == 2));
        let points = (0..3_u32)
            .flat_map(|i| (0..3_u32).map(move |j| (i, j)))
            .map(|(i, j)| {
                let (x, y) = (f64::from(i), f64::from(j));
                [(x - y) / 2., d * y / 2., (two(i) - c * two(j)) / 2.]
            })
            .collect();
        let net = Net::new(3, 3, points).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(square.clone(), square, net, None).unwrap(),
        ))
    }

    /// A net whose partials are 1.2e-5 from one line. With the first `c` the bend square to the run
    /// is +0.0839, and solved in doubles it reads -0.0018: it is left unread, either way along the
    /// run. With a `c` that does not cancel the same net bends the way and as far as it says.
    #[test]
    fn a_bend_the_rounding_could_turn_is_not_told() {
        let d = 1.2e-5;
        let own = |c: f64| {
            let net = saddle(d, c);
            [1., -1.].map(|way| {
                let along = Vec2::new(way, way * (1. + d));
                net_bend(&net, Point2::new(0., 0.), along, 1e-5, SIDES)
            })
        };
        for bend in own(1.000_024_000_407_837) {
            assert!(matches!(bend, Bend::Unread { .. }), "{bend:?}");
        }
        for c in [0.5, 2.] {
            // the step's parameters over d, and the lengths of the normal and of the run
            let (a, b, run) = (1. + d * (1. + d), 1., d * sqrt(1. + (1. + d) * (1. + d)));
            let want = (a * a - c * b * b) * d * d * d / (d * d * d * run * run);
            for bend in own(c) {
                let Bend::Told(Told { by, .. }) = bend else {
                    unreachable!("{c}: {bend:?}")
                };
                assert!((by / want - 1.).abs() < 1e-6, "{c}: {by} for {want}");
            }
        }
        // a net as good as flat there is small, not unread
        let flat = net_bend(
            &wall(0.),
            Point2::new(0.5, 0.5),
            Vec2::new(0., 1.),
            1e-5,
            SIDES,
        );
        assert!(matches!(flat, Bend::Small), "{flat:?}");
    }

    /// A net turned about the z axis, its rim the circle of radius 3 at z = 0, on its inner knot
    /// v = 0: an arc of radius 1 from (2, 1) to the rim, then one on to (4, `end`): with -1 an S,
    /// with 1 a U. `back` runs v the other way, `swapped` holds v as u. With the way along the rim
    /// that has the first arc on its left, and the point at v = `x` as first told, for +-0.1.
    fn turned(end: f64, back: bool, swapped: bool) -> (Surface, Vec2, [Point3; 2]) {
        let half = sqrt(0.5);
        let round = [
            [1., 0.],
            [1., 1.],
            [0., 1.],
            [-1., 1.],
            [-1., 0.],
            [-1., -1.],
            [0., -1.],
            [1., -1.],
            [1., 0.],
        ];
        let mut up = [[2., 1.], [2., 0.], [3., 0.], [4., 0.], [4., end]];
        if back {
            up.reverse();
        }
        let weight = |i: usize| if i % 2 == 1 { half } else { 1. };
        let (nu, nv) = (round.len(), up.len());
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        let mut put = |i: usize, j: usize| {
            let ([x, y], [r, z]) = (round[i], up[j]);
            points.push([r * x, r * y, z]);
            weights.push(weight(i) * weight(j));
        };
        let around = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
        let around = KnotVector::new(2, around).unwrap();
        let along = KnotVector::new(2, vec![-1., -1., -1., 0., 0., 1., 1., 1.]).unwrap();
        let (knots, size) = if swapped {
            (0..nv).for_each(|j| (0..nu).for_each(|i| put(i, j)));
            ([along, around], [nv, nu])
        } else {
            (0..nu).for_each(|i| (0..nv).for_each(|j| put(i, j)));
            ([around, along], [nu, nv])
        };
        let [u, v] = knots;
        let points = Net::new(size[0], size[1], points).unwrap();
        let weights = Net::new(size[0], size[1], weights).unwrap();
        let net = NurbsSurface::new(u, v, points, Some(weights)).unwrap();
        let net = Surface::Nurbs(Arc::new(net));
        let sign = if back { 1. } else { -1. };
        let at = |x: f64| {
            let (u, v) = if swapped { (x, 0.) } else { (0., x) };
            net.point(Point2::new(u, v))
        };
        let ends = [at(0.1 * sign), at(-0.1 * sign)];
        let way = if swapped {
            Vec2::new(0., -sign)
        } else {
            Vec2::new(sign, 0.)
        };
        (net, way, ends)
    }

    /// Row PF9882, a rim on a knot line the net goes on past. Read on the face's side the bend is the
    /// same whichever way the net's parameters run. On an S the point past the rim has turned the
    /// normal as the one on the face has, so that bend alone passes both: the rim's is not told. On
    /// a U each point is told.
    #[test]
    fn a_rim_where_the_net_bends_back_is_not_told() {
        let origin = Point2::new(0., 0.);
        for (back, swapped) in [(false, false), (true, false), (false, true), (true, true)] {
            for (end, passes) in [(-1., true), (1., false)] {
                let (net, along, points) = turned(end, back, swapped);
                let what = format!("back {back}, swapped {swapped}, {end}");
                let Bend::Told(own) = net_bend(&net, origin, along, 1e-6, kept_side(along)) else {
                    unreachable!("{what}")
                };
                // up into the first arc's middle, (3, 1)
                assert!((own.by * own.up.z - 1.).abs() < 1e-9, "{what}: {own:?}");
                assert!((own.into.x + 1.).abs() < 1e-9, "{what}: {own:?}");
                let past = |p: Point3| {
                    let wall = Front::Flat(Vec3::Z * own.up.z.signum());
                    let side = Side {
                        vertex: VertexId::from_raw(0),
                        at: Point3::new(3., 0., 0.),
                        rim: None,
                        way: own.way(own.run, net.clone(), wall),
                    };
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    side.past(p, ZONE, &mut budget, &stop).unwrap().unwrap()
                };
                let [on, off] = points.map(past);
                assert!((on - 0.144_919_489).abs() < 1e-6, "{what}: {on}");
                assert_eq!(off > ZONE, passes, "{what}: {off}");
                let line = rim_at(&net, along).unwrap();
                for (p, on) in points.iter().zip([true, false]) {
                    let foot = net.invert(*p, None, None, &mut Budget::unlimited(), &Stop::new());
                    let foot = foot.unwrap().foot().at;
                    let far =
                        line.past(&net, foot, *p, ZONE, &mut Budget::unlimited(), &Stop::new());
                    let far = far.unwrap().unwrap();
                    assert_eq!(far > ZONE, on, "{what}: {far}");
                }
                let rim = rim_bend(&net, origin, along, 1e-6, ZONE);
                assert_eq!(
                    matches!(rim, Bend::Unread { .. }),
                    passes,
                    "{what}: {rim:?}"
                );
                assert_eq!(matches!(rim, Bend::Told(_)), !passes, "{what}: {rim:?}");
            }
        }
    }

    /// The rim of [`turned`] or [`back_again`], once round at 0 the way `along`.
    fn rim_at(net: &Surface, along: Vec2) -> Option<Rim> {
        let swapped = along.x == 0.;
        let line = [Point2::new(0., 0.), Point2::new(4., 0.)];
        let line = Curve2::from(trim(&line, 1, swapped, false));
        let run = Extent1d::new(0., 1.).unwrap();
        let rim = (&line, run, along.x + along.y);
        let (mut budget, stop) = (Budget::new(1_000), Stop::new());
        Rim::of(net, rim, std::iter::empty(), ZONE, &mut budget, &stop).unwrap()
    }

    /// A curve in a net's parameters over [0, 1], one Bezier piece of `degree` after the other;
    /// `swapped` with u for v, `back` run from its other end.
    fn trim(
        poles: &[Point2],
        degree: usize,
        swapped: bool,
        back: bool,
    ) -> scx_nurbs::NurbsCurve<2> {
        let mut poles: Vec<_> = poles
            .iter()
            .map(|p| if swapped { [p.y, p.x] } else { [p.x, p.y] })
            .collect();
        if back {
            poles.reverse();
        }
        let pieces = u32::try_from((poles.len() - 1) / degree).unwrap();
        let mut knots = vec![0.; degree + 1];
        for k in 1..pieces {
            knots.extend(vec![f64::from(k) / f64::from(pieces); degree]);
        }
        knots.extend(vec![1.; degree + 1]);
        scx_nurbs::NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), poles, None).unwrap()
    }

    /// A net turned as [`turned`], of radius 3 + v, its height v^2 / 16 up to the rim at v = 0 and
    /// v^2 (1 - 8 v) from there on: it bends the same way on both sides of the rim, and turns back down
    /// within the next span. With the way along the rim that has v < 0 on its left, and the three
    /// points at the height 9/4096: at v = -3/16 on the face, and at (1 + sqrt 13) / 64 and 3/32 off it.
    fn back_again(back: bool, swapped: bool) -> (Surface, Vec2, [Point3; 3]) {
        let half = sqrt(0.5);
        let round = [
            [1., 0.],
            [1., 1.],
            [0., 1.],
            [-1., 1.],
            [-1., 0.],
            [-1., -1.],
            [0., -1.],
            [1., -1.],
            [1., 0.],
        ];
        let mut up = [
            [2.625, 9. / 1024.],
            [2.75, 3. / 1024.],
            [2.875, 0.],
            [3., 0.],
            [3. + 1. / 24., 0.],
            [3. + 1. / 12., 1. / 192.],
            [3.125, 0.],
        ];
        let mut knots = vec![-0.375; 4];
        knots.extend([0.; 3]);
        knots.extend([0.125; 4]);
        if back {
            up.reverse();
            knots.reverse();
            for k in &mut knots {
                *k = -*k;
            }
        }
        let (nu, nv) = (round.len(), up.len());
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        let mut put = |i: usize, j: usize| {
            let ([x, y], [r, z]) = (round[i], up[j]);
            points.push([r * x, r * y, z]);
            weights.push(if i % 2 == 1 { half } else { 1. });
        };
        let around = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
        let around = KnotVector::new(2, around).unwrap();
        let along = KnotVector::new(3, knots).unwrap();
        let (knots, size) = if swapped {
            (0..nv).for_each(|j| (0..nu).for_each(|i| put(i, j)));
            ([along, around], [nv, nu])
        } else {
            (0..nu).for_each(|i| (0..nv).for_each(|j| put(i, j)));
            ([around, along], [nu, nv])
        };
        let [u, v] = knots;
        let points = Net::new(size[0], size[1], points).unwrap();
        let weights = Net::new(size[0], size[1], weights).unwrap();
        let net = NurbsSurface::new(u, v, points, Some(weights)).unwrap();
        let sign = if back { 1. } else { -1. };
        let way = if swapped {
            Vec2::new(0., -sign)
        } else {
            Vec2::new(sign, 0.)
        };
        let high = 9. / 4096.;
        let at = [-0.1875, (1. + sqrt(13.)) / 64., 0.09375];
        let points = at.map(|v| Point3::new(3. + v, 0., high));
        (Surface::Nurbs(Arc::new(net)), way, points)
    }

    /// Row PF9882: past the rim the net bends on the same way at first and then turns back, so the
    /// round's normal at the far crossing has turned as it has on the face. The rim's own line tells
    /// the three crossings apart, and refuses each of the two off the face where it is the only one.
    #[test]
    fn a_crossing_past_the_rim_is_off_however_the_net_turns_back() {
        let origin = Point2::new(0., 0.);
        for (back, swapped) in [(false, false), (true, false), (false, true), (true, true)] {
            let what = format!("back {back}, swapped {swapped}");
            let (net, along, points) = back_again(back, swapped);
            let Bend::Told(own) = rim_bend(&net, origin, along, 1e-6, ZONE) else {
                unreachable!("{what}")
            };
            let faces = [FaceId::from_raw(0), FaceId::from_raw(1)];
            let side = |rim| Side {
                vertex: VertexId::from_raw(0),
                at: Point3::new(3., 0., 0.),
                rim,
                way: own.way(
                    own.run,
                    net.clone(),
                    Front::Flat(Vec3::Z * own.up.z.signum()),
                ),
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            // by the turn of the normal alone the first and the last are one
            for p in [points[0], points[2]] {
                let turn = side(None).past(p, ZONE, &mut budget, &stop).unwrap();
                assert!((turn.unwrap() - 0.187_448_523).abs() < 1e-6, "{what}");
            }
            let line = rim_at(&net, along);
            let told = side(Some((faces, line)));
            let mut kept = |ps: &[Point3]| keep(ps, &[&told], ZONE, &mut budget, &stop);
            assert_eq!(kept(&points).unwrap(), [true, false, false], "{what}");
            assert_eq!(kept(&points[..1]).unwrap(), [true], "{what}");
            for off in [&points[1..2], &points[2..], &points[1..]] {
                let e = format!("{:?}", kept(off).unwrap_err());
                assert!(e.contains("NoPoint"), "{what}: {e}");
            }
            // a rim whose line is not read tells no side
            let blind = side(Some((faces, None)));
            let e = keep(&points, &[&blind], ZONE, &mut budget, &stop).unwrap_err();
            assert!(format!("{e:?}").contains("Undecided"), "{what}: {e:?}");
        }
    }

    /// A tube of radius 1 about the circle of radius 3, closed both ways: u round the axis, v round
    /// the tube from its outmost circle, each over [0, 1]; `swapped` the other way about.
    fn tube(swapped: bool) -> Surface {
        let ring = scx_surface::Torus::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(3.),
            Length::from_mm(1.),
            Sense::Forward,
        );
        let whole = Extent2d::from_bounds(0., 0., 1., 1.).unwrap();
        let net = Surface::from(ring.unwrap()).to_nurbs(&whole).unwrap();
        for axis in [ParamAxis::U, ParamAxis::V] {
            let d = net.knot_vector(axis).domain();
            assert_eq!([d.min(), d.max()], [0., 1.]);
        }
        Surface::Nurbs(Arc::new(if swapped { net.swapped() } else { net }))
    }

    /// Every way to hold one trim of the [`tube`]: the net's axes, and each use's sense.
    const HELD: [(bool, bool); 4] = [(false, false), (true, false), (false, true), (true, true)];

    /// The rim on the [`tube`] whose face lies above `rim` in v, with its far border `far`, each the
    /// poles of one Bezier piece from u = 0 to 1, held as [`HELD`] says.
    fn tube_rim(rim: &[f64], far: &[f64], held: (bool, bool)) -> Option<Rim> {
        rim_on(&tube(held.0), rim, far, held)
    }

    /// [`tube_rim`] on a `net` of the tube's parameters.
    fn rim_on(
        net: &Surface,
        rim: &[f64],
        far: &[f64],
        (swapped, back): (bool, bool),
    ) -> Option<Rim> {
        let poles = |v: &[f64]| -> Vec<_> {
            let last = f64::from(u32::try_from(v.len() - 1).unwrap());
            let u = (0_u32..).map(|i| f64::from(i) / last);
            u.zip(v).map(|(u, &v)| Point2::new(u, v)).collect()
        };
        let line = |v: &[f64]| Curve2::from(trim(&poles(v), v.len() - 1, swapped, back));
        let run = Extent1d::new(0., 1.).unwrap();
        let sense = if swapped == back { 1. } else { -1. };
        let (rim, far) = (line(rim), line(far));
        let others = [Some((&far, run, -sense))].into_iter();
        let (mut budget, stop) = (Budget::new(1_000), Stop::new());
        Rim::of(net, (&rim, run, sense), others, ZONE, &mut budget, &stop).unwrap()
    }

    /// Where the net closes across the rim, a place is on the face's side up to the least the far
    /// border may be at, on whatever copy that is held. From there round to the rim it is told only
    /// right beside the rim. A border that no use runs once along is not read.
    #[test]
    fn a_rim_on_a_net_that_closes_across_it_reads_the_far_border() {
        for held in HELD {
            let net = tube(held.0);
            let place = |v: f64| {
                if held.0 {
                    Point2::new(v, 0.)
                } else {
                    Point2::new(0., v)
                }
            };
            for far in [1.125, 0.125] {
                let rim = tube_rim(&[0.875, 0.875], &[far, far], held).unwrap();
                let past = |v: f64| {
                    let (foot, mut budget) = (place(v), Budget::new(1_000));
                    rim.past(&net, foot, net.point(foot), ZONE, &mut budget, &Stop::new())
                        .unwrap()
                };
                assert!(past(0.95).unwrap() > 0.1, "{held:?}");
                assert!(past(0.05).unwrap() > 0.1, "{held:?}");
                assert_eq!(past(0.875), Some(0.), "{held:?}");
                let short = past(0.875 - 1e-7).unwrap();
                assert!((-ZONE..0.).contains(&short), "{held:?}: {short}");
                assert_eq!(past(0.5), None, "{held:?}");
                assert_eq!(past(0.8), None, "{held:?}");
            }
            // on the net's own cut, a place a hair past it either way
            let rim = tube_rim(&[0., 0.], &[0.25, 0.25], held).unwrap();
            for (v, on) in [(1e-7, true), (1. - 1e-7, false)] {
                let foot = place(v);
                let (p, mut budget) = (net.point(foot), Budget::new(1_000));
                let far = rim.past(&net, foot, p, ZONE, &mut budget, &Stop::new());
                let far = far.unwrap().unwrap();
                assert!(far.abs() < ZONE && (far > 0.) == on, "{held:?}: {far}");
            }
            assert!(tube_rim(&[0.875, 0.875], &[0.125, 0.5], held).is_none());
        }
    }

    /// What `keep` makes of the one crossing at `v` on the [`tube`], with a wall that is flat there.
    fn kept_at(rim: Option<Rim>, v: f64, (swapped, _): (bool, bool)) -> String {
        let net = tube(swapped);
        let at = if swapped {
            Point2::new(v, 0.)
        } else {
            Point2::new(0., v)
        };
        let side = Side {
            vertex: VertexId::from_raw(0),
            at: Point3::ORIGIN,
            rim: Some(([FaceId::from_raw(0), FaceId::from_raw(1)], rim)),
            way: Way::Net {
                axis: Vec3::Y,
                round: net.clone(),
                wall: Front::Flat(Vec3::X),
                bend: 1.,
            },
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = keep(&[net.point(at)], &[&side], ZONE, &mut budget, &stop);
        format!("{got:?}")
    }

    /// The far border's box is wider than the border: a quadratic up to 0.6 with a pole at 0.95. A
    /// place at 0.875, an eighth of a turn behind the rim, is under the box and off the face.
    #[test]
    fn a_place_under_the_far_borders_box_alone_is_not_told() {
        for held in HELD {
            let rim = tube_rim(&[0., 0.], &[0.25, 0.95, 0.25], held);
            assert!(rim.is_some(), "{held:?}");
            assert_eq!(kept_at(rim, 0.2, held), "Ok([true])", "{held:?}");
            for v in [0.4, 0.875] {
                let got = kept_at(rim, v, held);
                assert!(got.contains("Undecided"), "{held:?} {v}: {got}");
            }
        }
    }

    /// A rim that climbs 6 u^2 (1 - u)^2 of the tube has a box all round it: the two ends of that are
    /// one place, and still no place is in reach of the rim for that.
    #[test]
    fn a_band_all_round_the_net_is_no_rim() {
        for held in HELD {
            let rim = tube_rim(&[0., 0., 1., 0., 0.], &[0.75, 0.75], held);
            for v in [0.5, 0.875] {
                let got = kept_at(rim, v, held);
                assert!(got.contains("Undecided"), "{held:?} {v}: {got}");
            }
            // nor is one whose band is most of the way round, whatever its ends are apart
            let rim = Rim {
                across: usize::from(!held.0),
                band: Ivl::new(0., 0.999_999_9),
                up: 1.,
                round: None,
            };
            let got = kept_at(Some(rim), 0.5, held);
            assert!(got.contains("Undecided"), "{held:?}: {got}");
        }
    }

    /// The read is charged before it is done and stops when told to: along a rim of many knots, and
    /// among the many edges of a split border.
    #[test]
    fn a_rims_read_is_charged_and_stops() {
        let (net, run) = (tube(false), Extent1d::new(0., 1.).unwrap());
        let many = 20_000_u32;
        let line = |v: f64, n: u32| {
            let poles: Vec<_> = (0..=n)
                .map(|i| Point2::new(f64::from(i) / f64::from(n), v))
                .collect();
            Curve2::from(trim(&poles, 1, false, false))
        };
        let (short, dense) = (line(0., 1), line(0., many));
        let far = line(0.25, 1);
        let bit = Extent1d::new(0.25, 0.5).unwrap();
        let read = |rim: &Curve2, bits: u32, grant: u64, stop: &Stop, stop_at: Option<u32>| {
            let mut asked = 0;
            let others = (0..=bits).map(|k| {
                asked += 1;
                if stop_at == Some(k) {
                    stop.set();
                }
                Some(if k == bits {
                    (&far, run, -1.)
                } else {
                    (&far, bit, -1.)
                })
            });
            let mut budget = Budget::new(grant);
            let got = Rim::of(&net, (rim, run, 1.), others, ZONE, &mut budget, stop);
            (got, asked, budget.used())
        };
        let kind = |got: &Result<Option<Rim>, LocalError>| got.as_ref().unwrap_err().kind();
        let on = Stop::new();
        for (rim, bits) in [(&short, many), (&dense, 0)] {
            let (got, _, used) = read(rim, bits, u64::MAX, &on, None);
            assert!(got.unwrap().is_some());
            assert!(used >= u64::from(many), "{used}");
            let (got, asked, used) = read(rim, bits, 1_000, &on, None);
            assert_eq!(kind(&got), ErrorKind::Exhausted);
            assert!(asked <= 1_001 && used <= 1_100, "{asked} {used}");
            let set = Stop::new();
            set.set();
            let (got, asked, used) = read(rim, bits, u64::MAX, &set, None);
            assert_eq!(kind(&got), ErrorKind::Cancelled);
            assert_eq!((asked, used), (0, 0));
        }
        // told to stop among the border's edges
        let (got, asked, _) = read(&short, many, u64::MAX, &Stop::new(), Some(500));
        assert_eq!(kind(&got), ErrorKind::Cancelled);
        assert_eq!(asked, 501);
        // a net whose ends across the rim are apart asks for no other use
        let (open, _, _) = turned(1., false, false);
        let four = trim(&[Point2::new(0., 0.), Point2::new(4., 0.)], 1, false, false);
        let four = Curve2::from(four);
        let none = std::iter::from_fn(|| -> Option<Option<Run<'_>>> { unreachable!() });
        let mut budget = Budget::new(1_000);
        let rim = Rim::of(&open, (&four, run, 1.), none, ZONE, &mut budget, &on);
        assert!(rim.unwrap().is_some());
    }

    /// The [`tube`] with straight pieces across it, `many` of them in the first quarter. With a `gap`
    /// its last ring stands that far up from its first, and it has no period.
    fn dense_tube(many: u32, gap: f64, swapped: bool) -> Surface {
        let half = sqrt(0.5);
        let mut across: Vec<_> = (0..=many)
            .map(|i| 0.25 * f64::from(i) / f64::from(many))
            .collect();
        across.extend([0.5, 0.75, 1.]);
        let round = [
            [1., 0.],
            [1., 1.],
            [0., 1.],
            [-1., 1.],
            [-1., 0.],
            [-1., -1.],
            [0., -1.],
            [1., -1.],
            [1., 0.],
        ];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (i, [x, y]) in round.into_iter().enumerate() {
            for &v in &across {
                // the last is the first, to the bit
                let turn = std::f64::consts::TAU * if v == 1. { 0. } else { v };
                let (r, z) = (3. + fmath::cos(turn), fmath::sin(turn));
                let z = if v == 1. { z + gap } else { z };
                points.push([r * x, r * y, z]);
                weights.push(if i % 2 == 1 { half } else { 1. });
            }
        }
        let size = [round.len(), across.len()];
        let mut knots = vec![0.];
        knots.extend(across);
        knots.push(1.);
        let u = vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.];
        let u = KnotVector::new(2, u).unwrap();
        let v = KnotVector::new(1, knots).unwrap();
        let points = Net::new(size[0], size[1], points).unwrap();
        let weights = Net::new(size[0], size[1], weights).unwrap();
        let net = NurbsSurface::new(u, v, points, Some(weights)).unwrap();
        let net = if gap == 0. {
            net.with_period(ParamAxis::V).unwrap()
        } else {
            net
        };
        Surface::Nurbs(Arc::new(if swapped { net.swapped() } else { net }))
    }

    /// One short trim may stand over any number of the net's own spans. A foot in its band is told
    /// not to be beside the rim as soon as the line is too long. Where the line is walked to its end
    /// each span is charged before it is read, and the walk stops when told to.
    #[test]
    fn a_band_over_many_spans_is_walked_on_the_budget() {
        let many = 20_000_u32;
        for held in [(false, false), (true, false)] {
            let net = dense_tube(many, 0., held.0);
            // a bow up to an eighth, in a box up to a quarter
            let rim = tube_rim(&[0., 0.25, 0.], &[0.75, 0.75], held).unwrap();
            let foot = if held.0 {
                Point2::new(0.05, 0.)
            } else {
                Point2::new(0., 0.05)
            };
            let read = |tol: f64, grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let got = rim.past(&net, foot, net.point(foot), tol, &mut budget, stop);
                (got, budget.used())
            };
            let on = Stop::new();
            let (got, used) = read(ZONE, 1_000, &on);
            assert_eq!(got.unwrap(), None, "{held:?}");
            assert!(used <= 2, "{held:?}: {used}");
            // a quarter of the tube is 1.6 long: with a tolerance over that the whole band is walked
            let (got, used) = read(2., u64::MAX, &on);
            assert_eq!(got.unwrap(), Some(0.), "{held:?}");
            // the band is rounded outward, by a sliver of a span at either end
            let spans = u64::from(many);
            assert!((spans..=spans + 2).contains(&used), "{held:?}: {used}");
            let (got, _) = read(1.5, u64::MAX, &on);
            assert_eq!(got.unwrap(), None, "{held:?}");
            let (got, used) = read(2., 1_000, &on);
            assert_eq!(got.unwrap_err().kind(), ErrorKind::Exhausted);
            assert_eq!(used, 1_001, "{held:?}");
            let (got, used) = read(2., 0, &on);
            assert_eq!(got.unwrap_err().kind(), ErrorKind::Exhausted);
            assert_eq!(used, 1, "{held:?}");
            let set = Stop::new();
            set.set();
            let (got, used) = read(2., u64::MAX, &set);
            assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled);
            assert_eq!(used, 0, "{held:?}");
        }
    }

    /// The length of a line of many spans is bounded from above by the sum of theirs. Twenty thousand
    /// lengths that come to just over 1e-5 come to just under it when added up as they are.
    #[test]
    fn the_sum_of_many_spans_is_still_a_bound() {
        let sum = |x: f64| (0..20_000).fold(Ivl::from(0.), |sum, _| sum + Ivl::from(x));
        let just_over = 5.000_000_000_000_118e-10;
        assert!((0..20_000).fold(0., |sum, _| sum + just_over) < ZONE);
        assert!(!within(sum(just_over), ZONE));
        assert!(!within(sum(5.000_000_000_000_085e-10), ZONE));
        assert!(within(sum(4.999_999e-10), ZONE));
        assert!(!within(Ivl::new(0., f64::NAN), ZONE));
        // and walked along a net: a quarter of the tube in straight pieces, of a known length
        let many = 20_000_u32;
        let one = 2. * fmath::sin(std::f64::consts::PI * 0.25 / f64::from(many));
        let long = one * f64::from(many);
        for held in [(false, false), (true, false)] {
            let net = dense_tube(many, 0., held.0);
            let rim = tube_rim(&[0., 0.25, 0.], &[0.75, 0.75], held).unwrap();
            let foot = if held.0 {
                Point2::new(0.05, 0.)
            } else {
                Point2::new(0., 0.05)
            };
            for (tol, told) in [(long * (1. - 1e-9), None), (long * (1. + 1e-9), Some(0.))] {
                let (p, mut budget) = (net.point(foot), Budget::unlimited());
                let got = rim.past(&net, foot, p, tol, &mut budget, &Stop::new());
                assert_eq!(got.unwrap(), told, "{held:?}: {tol} of {long}");
            }
        }
    }

    /// The step at the cut of a net whose ends stand a little apart is part of the line over it: 1e-6
    /// of step and 5.66e-7 of the last piece.
    #[test]
    fn the_step_at_the_cut_is_in_the_length() {
        for held in [(false, false), (true, false)] {
            let net = dense_tube(4, 1e-6, held.0);
            let rim = rim_on(&net, &[0., 0.], &[0.25, 0.25], held).unwrap();
            assert!(rim.round.is_some(), "{held:?}");
            let v = 1. - 1e-7;
            let foot = if held.0 {
                Point2::new(v, 0.)
            } else {
                Point2::new(0., v)
            };
            for (tol, told) in [(1.5e-6, false), (1.6e-6, true)] {
                let (p, mut budget) = (net.point(foot), Budget::new(1_000));
                let got = rim.past(&net, foot, p, tol, &mut budget, &Stop::new());
                let got = got.unwrap();
                assert_eq!(got.is_some(), told, "{held:?} {tol}: {got:?}");
                assert!(got.is_none_or(|far| far < 0. && far >= -tol), "{got:?}");
            }
        }
    }

    /// A foot on an end of a net whose ends stand a little apart is on that end's side of the cut,
    /// though the other end is the same parameter: the step is in the line from there to a rim on the
    /// other side, and not in the line to one on its own.
    #[test]
    fn a_foot_on_an_end_of_the_net_is_on_that_side_of_the_cut() {
        let gap = 8e-6;
        let near = 1. / f64::from(1 << 20);
        // straight pieces: a sixteenth of the turn long next above the cut, a quarter next below
        let above = 16. * near * 2. * fmath::sin(std::f64::consts::PI / 16.);
        let below = 4. * near * sqrt(2.);
        for swapped in [false, true] {
            let net = dense_tube(4, gap, swapped);
            for (rim, foot, long) in [
                (near, 1., gap + above),
                (near, 1_f64.next_down(), gap + above),
                (near, 0., above),
                (1. - near, 0., gap + below),
                (1. - near, 1., below),
                (0., 1., gap),
                (1., 0., gap),
            ] {
                for back in [false, true] {
                    let what = format!("{swapped} {back}: rim {rim}, foot {foot}");
                    let far = if rim < 0.5 { 0.25 } else { 0.75 };
                    // the face is above the rim, whichever way that is run
                    let held = (swapped, back);
                    let above = rim > 0.5 && foot == 1.;
                    let Some(rim) = rim_on(&net, &[rim, rim], &[far, far], held) else {
                        panic!("{what}: no rim");
                    };
                    let foot = if swapped {
                        Point2::new(foot, 0.)
                    } else {
                        Point2::new(0., foot)
                    };
                    let past = |tol: f64| {
                        let (p, mut budget) = (net.point(foot), Budget::new(1_000));
                        rim.past(&net, foot, p, tol, &mut budget, &Stop::new())
                            .unwrap()
                    };
                    // a place on the face's side needs no such line: it is told by its distance
                    let short = past(long * 0.999);
                    assert_eq!(short.is_some_and(|far| far > 0.), above, "{what}");
                    assert!(above || short.is_none(), "{what}: {short:?}");
                    assert!(past(long * 1.001).is_some(), "{what}");
                }
            }
            // a rim on an end and a foot on the same one: no line between them, so no step
            for end in [0., 1.] {
                let rim = rim_on(&net, &[end, end], &[0.5, 0.5], (swapped, false)).unwrap();
                let foot = if swapped {
                    Point2::new(end, 0.)
                } else {
                    Point2::new(0., end)
                };
                let (p, mut budget) = (net.point(foot), Budget::new(1_000));
                let got = rim.past(&net, foot, p, 1e-9, &mut budget, &Stop::new());
                assert_eq!(got.unwrap(), Some(0.), "{swapped}: {end}");
            }
        }
    }

    /// A foot on either end of the net is not short of a far border that lies on the cut, whichever
    /// end that is held at and however the turn from the rim to it rounds.
    #[test]
    fn a_far_border_on_the_cut_is_reached_from_either_end() {
        for swapped in [false, true] {
            let net = dense_tube(4, 8e-6, swapped);
            for i in 1..40 {
                let v = f64::from(i) / 40.;
                for (far, end) in [(0., 0.), (0., 1.), (1., 0.), (1., 1.)] {
                    let rim = rim_on(&net, &[v, v], &[far, far], (swapped, false)).unwrap();
                    let foot = if swapped {
                        Point2::new(end, 0.)
                    } else {
                        Point2::new(0., end)
                    };
                    let (p, mut budget) = (net.point(foot), Budget::new(1_000));
                    let got = rim.past(&net, foot, p, ZONE, &mut budget, &Stop::new());
                    assert_eq!(got.unwrap(), None, "{swapped}: {v}, {far}, {end}");
                }
            }
        }
    }

    /// A parameter past the ends of a net is seated on its copy; at a cut it may be of either side
    /// of, it is taken to the far one, so that the cut is counted.
    #[test]
    fn a_place_at_a_cut_past_the_net_is_seated_outward() {
        let d = Extent1d::new(0., 1.).unwrap();
        for low in [false, true] {
            assert_eq!(seat(0., d, low), (0., 0.));
            assert_eq!(seat(1., d, low), (0., 1.));
            let (copy, place) = seat(1.25, d, low);
            assert!(copy == 1. && (place - 0.25).abs() < 1e-15, "{place}");
            let (copy, place) = seat(-0.25, d, low);
            assert!(copy == -1. && (place - 0.75).abs() < 1e-15, "{place}");
        }
        for (x, low, copy, place) in [
            (2., true, 1., 1.),
            (2., false, 2., 0.),
            (1_f64.next_up(), true, 0., 1.),
            (1_f64.next_up(), false, 1., 0.),
            (-1e-300, true, -1., 1.),
            (-1e-300, false, 0., 0.),
        ] {
            let got = seat(x, d, low);
            assert!(
                got.0 == copy && (got.1 - place).abs() < 2e-15,
                "{x} {low}: {got:?}"
            );
        }
    }

    /// A trim on a chart at a moved parameter is read a block at a time on the curve's own knots. A
    /// move that leaves too many of them at one number is not read.
    #[test]
    fn a_moved_trim_is_read_on_the_curves_own_knots() {
        let many = 20_000_u32;
        let mut knots = vec![0., 0.];
        knots.extend((1..many).map(|i| f64::from(i) / f64::from(many)));
        knots.extend([1., 1.]);
        let poles = (0..=many)
            .map(|i| {
                let t = f64::from(i) / f64::from(many);
                [t, 0.1 * t * (1. - t), 0.]
            })
            .collect();
        let line = scx_nurbs::NurbsCurve::new(KnotVector::new(1, knots).unwrap(), poles, None);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let chart = scx_curve::Chart::new(frame, Sense::Forward, scx_curve::ChartKind::Plane);
        let ends = [Point2::new(0., 0.), Point2::new(1., 0.)];
        let over = Extent1d::new(0., 1.).unwrap();
        let trim = scx_curve::OnChart::new(line.unwrap().into(), chart.unwrap(), over, ends);
        let trim = trim.unwrap();
        let read = |by: f64, stretch: f64, grant: u64, stop: &Stop| {
            let shift = ParamShift::try_affine(by, stretch).unwrap();
            let run = shift.extent(over).unwrap();
            let moved = Curve2::from(trim.reparametrized(shift).unwrap());
            let mut budget = Budget::new(grant);
            let got = band_of((&moved, run), 1, &mut budget, stop);
            (got, budget.used())
        };
        let on = Stop::new();
        for (by, stretch) in [(0., 1.), (3., 1.), (3., 0.5)] {
            let (got, used) = read(by, stretch, u64::MAX, &on);
            let band = got.unwrap().unwrap();
            assert!((-1e-9..=0.).contains(&band.lo), "{by}: {band:?}");
            assert!((0.025..0.025_01).contains(&band.hi), "{by}: {band:?}");
            assert!((20_000..20_300).contains(&used), "{by}: {used}");
            let (got, used) = read(by, stretch, 1_000, &on);
            assert_eq!(got.unwrap_err().kind(), ErrorKind::Exhausted);
            assert!(used <= 1_064, "{by}: {used}");
            let set = Stop::new();
            set.set();
            let (got, used) = read(by, stretch, u64::MAX, &set);
            assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled);
            assert_eq!(used, 0, "{by}");
        }
        // the numbers next to 1e14 are 1/64 apart: more than 300 knots to each
        let (got, _) = read(1e14, 1., u64::MAX, &on);
        assert!(got.unwrap().is_none());
    }

    /// A rim whose use stands still at its end, or whose round or wall has no normal there, is a rim
    /// that is not read: undecided, never as no rim.
    #[test]
    fn a_rim_with_no_way_or_no_front_is_not_read() {
        let (net, along, _) = turned(1., false, false);
        let origin = Point2::new(0., 0.);
        let still = rim_bend(&net, origin, Vec2::new(0., 0.), 1e-6, ZONE);
        let Bend::Unread { most, into: None } = still else {
            unreachable!("{still:?}")
        };
        // the bound holds the net's own bends there, 1 and 0
        assert!((1. ..100.).contains(&most), "{most}");
        let v = VertexId::from_raw(0);
        let e = settled(Ok(Some(Front::Flat(Vec3::Z))), still, v).unwrap_err();
        assert!(format!("{e:?}").contains("Undecided"), "{e:?}");
        let told = rim_bend(&net, origin, along, 1e-6, ZONE);
        let e = settled(Ok(None), told, v).unwrap_err();
        assert!(format!("{e:?}").contains("Undecided"), "{e:?}");
        settled(Ok(Some(Front::Flat(Vec3::Z))), told, v).unwrap();
    }

    /// The wall's foot that failed is the answer, not the bend that was not told beside it.
    #[test]
    fn a_failed_foot_goes_before_an_untold_bend() {
        let unread = Bend::Unread {
            most: 1.,
            into: None,
        };
        let v = VertexId::from_raw(0);
        let foot = |budget: &mut Budget, stop: &Stop| {
            let at = Point3::new(0., 10., 10.);
            let foot = wall(0.).invert(at, None, None, budget, stop);
            foot.map(|_| Some(Front::Flat(Vec3::Z)))
                .map_err(LocalError::from)
        };
        let e = settled(foot(&mut Budget::new(0), &Stop::new()), unread, v).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
        let stop = Stop::new();
        stop.set();
        let e = settled(foot(&mut Budget::unlimited(), &stop), unread, v).unwrap_err();
        assert!(matches!(e, LocalError::Stopped), "{e:?}");
        let e = settled(foot(&mut Budget::unlimited(), &Stop::new()), unread, v).unwrap_err();
        assert!(format!("{e:?}").contains("Undecided"), "{e:?}");
    }

    /// The sign that turns the axis crossed with the net's normal toward x.
    fn wall_sign(rise: f64) -> f64 {
        let n = wall(rise).normal(Point2::new(0.5, 0.5), SIDES).unwrap();
        Vec3::Y.cross(*n).x.signum()
    }

    /// A wall of radius 10 about the axis through (6.1, 0.1), touching the round of 4 at x = 6.1, as
    /// after both were offset. The touch lies on neither side; a crossing on the wrong side gives way
    /// to it, and one on the right side does not take its place.
    #[test]
    fn a_bent_wall_that_still_touches_the_round_is_told() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let frame = Frame::new(Point3::new(6.1, 0., 0.1), Vec3::Y, Vec3::X).unwrap();
        let ten = Length::from_mm(10.);
        let wall = Surface::Cylinder(Cylinder::new(frame, ten, Sense::Forward).unwrap());
        let touch = Point3::new(6.1, 10., 10.1);
        let foot = wall.invert(touch, None, None, &mut budget, &stop).unwrap();
        let normal = wall.normal(foot.foot().at, SIDES).unwrap();
        let side = Side {
            vertex: VertexId::from_raw(0),
            at: Point3::new(6.1, 0., 6.1),
            rim: None,
            way: Way::Bent {
                axis: Vec3::Y * Vec3::Y.cross(*normal).x.signum(),
                wall,
            },
        };
        for (x, on) in [(-3.9, false), (16.1, true)] {
            let ps = [touch, Point3::new(x, 10., 0.1)];
            let got = keep(&ps, &[&side], ZONE, &mut budget, &stop).unwrap();
            assert_eq!(got, [true, on], "{x}");
        }
    }

    /// Row PF9483: the round's crossing past a flat net's border is on its side; past a net that
    /// bends just before its border the flat's height says nothing, and the vertex is refused.
    #[test]
    fn a_nets_border_holds_past_it_only_in_its_own_tangent_plane() {
        let off = sqrt(16. - 3.9 * 3.9);
        let (near, far) = (
            Point3::new(6.1 - off, 10., 10.),
            Point3::new(6.1 + off, 10., 10.),
        );
        assert_eq!(kept(0., [near, far]).unwrap(), [false, true]);
        assert_eq!(kept(0., [far, near]).unwrap(), [true, false]);
        for rise in [0.01, -0.01] {
            let got = kept(rise, [near, far]);
            assert!(got.is_err(), "{rise}: {got:?}");
        }
    }

    /// Issue 3968: a crossing with no other beside it is taken on the round's side alone, however shallow the wall
    /// stands in the round, or where the two are one place; and it is refused where its side isn't told.
    #[test]
    fn one_crossing_alone_is_asked_for_its_side() {
        let on = |off: f64| Point3::new(6.1 + off, 10., 10.);
        // a wall 0.00003 deep in a round of 4 meets it that far from its axis on either side
        let shallow = sqrt(3e-5 * (8. - 3e-5));
        for (off, taken) in [
            (shallow, true),
            (-shallow, false),
            (0.8, true),
            (-0.8, false),
            (0., true),
        ] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = keep(&[on(off)], &[&beside_net(0.)], ZONE, &mut budget, &stop).unwrap();
            assert_eq!(got, [taken], "{off}");
        }
        // two on the wrong side are refused, near each other or not
        for more in [0.5 * ZONE, 0.01] {
            let ps = [on(-shallow), on(-shallow - more)];
            assert!(kept(0., ps).is_err(), "{more}");
        }
        // past the border of a net that bends just before it
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let e = keep(&[on(0.8)], &[&beside_net(0.01)], ZONE, &mut budget, &stop).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
        assert!(format!("{e:?}").contains("Undecided"), "{e:?}");
        // a short grant and a stop come out as themselves
        let e = keep(
            &[on(0.8)],
            &[&beside_net(0.)],
            ZONE,
            &mut Budget::new(0),
            &stop,
        );
        assert_eq!(e.unwrap_err().kind(), ErrorKind::Exhausted);
        stop.set();
        let e = keep(&[on(0.8)], &[&beside_net(0.)], ZONE, &mut budget, &stop);
        assert!(matches!(e, Err(LocalError::Stopped)), "{e:?}");
    }

    /// Issue 3968: a wall that bends almost like the round has almost its normal at both crossings, so how far off the
    /// side the wrong one reads says nothing of how far apart they are. A round of 4 and a parallel cylinder whose
    /// axis lies `a` under its own meet at `x` and `-x`: `-x` is taken only where the two are one place. The wall
    /// faces out or in, and its axis runs either way.
    #[test]
    fn a_wall_that_bends_like_the_round_does_not_hide_the_wrong_crossing() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let cases = [
            (0.001, 0.01, false),
            (6., 8e-6, false),
            (6., 0.01, false),
            (6., 4e-6, true),
        ];
        for (a, x, one) in cases {
            for (sense, run) in [Sense::Forward, Sense::Reversed]
                .into_iter()
                .flat_map(|s| [(s, Vec3::Y), (s, -Vec3::Y)])
            {
                let z = sqrt(16. - x * x);
                let frame = Frame::new(Point3::new(0., 0., -a), run, Vec3::X).unwrap();
                let radius = Length::from_mm(sqrt(x * x + (z + a) * (z + a)));
                let wall = Surface::Cylinder(Cylinder::new(frame, radius, sense).unwrap());
                let [off, on] = [-x, x].map(|x| Point3::new(x, 0., z));
                let foot = wall.invert(on, None, None, &mut budget, &stop).unwrap();
                let normal = wall.normal(foot.foot().at, SIDES).unwrap();
                let side = Side {
                    vertex: VertexId::from_raw(0),
                    at: Point3::ORIGIN,
                    rim: None,
                    way: Way::Bent {
                        axis: Vec3::Y * Vec3::Y.cross(*normal).x.signum(),
                        wall,
                    },
                };
                let mut kept = |ps: &[Point3]| keep(ps, &[&side], ZONE, &mut budget, &stop);
                let case = format!("{a} {x} {sense:?} {run:?}");
                assert_eq!(kept(&[off]).unwrap(), [one], "{case}");
                assert_eq!(kept(&[on]).unwrap(), [true], "{case}");
                assert_eq!(kept(&[off, on]).unwrap(), [one, true], "{case}");
                assert_eq!(kept(&[on, off]).unwrap(), [true, one], "{case}");
            }
        }
    }

    /// A wall through `line`, points across a round of 4 about Y, run 10 along it, as a net straight between them;
    /// and the side on which x grows.
    fn beside_line(line: &[(f64, f64)], flip: bool) -> Side {
        let n = line.len();
        let mut knots = vec![line[0].0];
        knots.extend(line.iter().map(|p| p.0));
        knots.push(line[n - 1].0);
        let points = line
            .iter()
            .flat_map(|&(x, z)| [-5., 5.].map(|y| [x, if flip { -y } else { y }, z]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![-5., -5., 5., 5.]).unwrap(),
            Net::new(n, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let wall = Surface::Nurbs(Arc::new(net));
        Side {
            vertex: VertexId::from_raw(0),
            at: Point3::ORIGIN,
            rim: None,
            way: Way::Bent {
                axis: if flip { -Vec3::Y } else { Vec3::Y },
                wall,
            },
        }
    }

    /// Issue 3968: a round and a flat wall on a net that moved together still touch, and the touch may be read a hair
    /// off the side. It is taken, alone and beside a crossing further on, where the net is proved to leave the round
    /// again within the zone: not where that is farther, nor where the net bends into the round past it.
    #[test]
    fn a_touch_of_a_round_and_a_flat_net_read_a_hair_off_its_side_is_taken() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let far = Point3::new(3., 0., sqrt(7.));
        for (off, taken) in [(1e-7, true), (1e-6, true), (4e-6, true), (6e-6, false)] {
            let p = Point3::new(-off, 0., sqrt(16. - off * off));
            // flat on past the touch, with a line of knots at it or none, its end at it, and down to the far crossing
            let walls = [
                vec![(-5., p.z), (5., p.z)],
                vec![(-5., p.z), (0., p.z), (5., p.z)],
                vec![(-5., p.z), (-off, p.z)],
                vec![(-5., p.z), (1., p.z), (3., far.z), (4., 1.5 * far.z - 2.)],
            ];
            for (i, line) in walls.iter().enumerate() {
                for flip in [false, true] {
                    let side = beside_line(line, flip);
                    let case = format!("{off} {i} {flip}");
                    let mut kept = |ps: &[Point3]| keep(ps, &[&side], ZONE, &mut budget, &stop);
                    let one = kept(&[p]);
                    if taken {
                        assert_eq!(one.unwrap(), [true], "{case}");
                    } else {
                        let e = one.unwrap_err();
                        assert!(format!("{e:?}").contains("Undecided"), "{case}: {e:?}");
                    }
                    if i < 3 {
                        continue;
                    }
                    for ps in [[p, far], [far, p]] {
                        let both = kept(&ps);
                        assert_eq!(both.ok(), taken.then(|| vec![true; 2]), "{case}");
                    }
                }
            }
            // a thousandth down from the touch on, the net meets the round again 0.008 further
            let side = beside_line(&[(-5., p.z), (0., p.z), (5., p.z - 0.005)], false);
            let e = keep(&[p], &[&side], ZONE, &mut budget, &stop).unwrap_err();
            assert!(format!("{e:?}").contains("Undecided"), "{off}: {e:?}");
        }
    }

    /// Issue 3968: a wall lying flat 2^-37 deep in a round of 4 meets it in two rulings 1.5e-5 apart, more than the zone.
    /// 60 m out, on a net with weights, the point of the wrong one's foot is rounded by as much as the wall is deep,
    /// which may not be taken for the wall leaving the round. Nor is it taken near the origin, without weights,
    /// with a line of knots at it or with the net's end there.
    #[test]
    fn a_rounded_foot_far_out_does_not_make_two_crossings_one() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let deep = 1. / (131_072. * 1_048_576.);
        let x = sqrt(deep * (8. - deep));
        // the net's lines along the rulings: where each is, and its weight
        let nets: [&[(f64, f64)]; 5] = [
            &[(-2., 1.), (5., 4.)],
            &[(-2., 1.), (0., 4.), (5., 4.)],
            &[(-2., 1.), (5., 1.)],
            &[(-2., 1.), (-x, 4.), (5., 4.)],
            &[(-2., 1.), (-x, 4.)],
        ];
        for (b, (i, lines)) in [60000., -60000., 0.]
            .into_iter()
            .flat_map(|b| nets.into_iter().enumerate().map(move |n| (b, n)))
        {
            let z = b + 4. - deep;
            let first = lines[0].0;
            let mut knots = vec![first];
            knots.extend(lines.iter().map(|l| l.0));
            knots.push(lines[lines.len() - 1].0);
            let points = lines
                .iter()
                .flat_map(|&(u, _)| [[u, -5., z], [u, 5., z]])
                .collect();
            let weights = lines.iter().flat_map(|&(_, w)| [w, w]).collect();
            let net = NurbsSurface::new(
                KnotVector::new(1, knots).unwrap(),
                KnotVector::new(1, vec![-5., -5., 5., 5.]).unwrap(),
                Net::new(lines.len(), 2, points).unwrap(),
                (i != 2).then(|| Net::new(lines.len(), 2, weights).unwrap()),
            )
            .unwrap();
            let side = Side {
                vertex: VertexId::from_raw(0),
                at: Point3::new(0., 0., b),
                rim: None,
                way: Way::Bent {
                    axis: Vec3::Y,
                    wall: Surface::Nurbs(Arc::new(net)),
                },
            };
            let [off, on] = [-x, x].map(|x| Point3::new(x, 0., z));
            for ps in [&[off][..], &[off, on], &[on, off]] {
                let got = keep(ps, &[&side], ZONE, &mut budget, &stop);
                let case = format!("{b} {i} {ps:?}");
                let Err(e) = got else {
                    panic!("{case}: {got:?}")
                };
                assert!(format!("{e:?}").contains("Undecided"), "{case}: {e:?}");
            }
        }
    }

    /// A touch that far out, a hair off its side, is still one place.
    #[test]
    fn a_touch_far_out_on_a_net_with_weights_is_taken() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for b in [0., 300., 60000.] {
            let net = NurbsSurface::new(
                KnotVector::new(1, vec![-2., -2., 5., 5.]).unwrap(),
                KnotVector::new(1, vec![-5., -5., 5., 5.]).unwrap(),
                Net::new(
                    2,
                    2,
                    [-2., 5.]
                        .into_iter()
                        .flat_map(|u| [[u, -5., b + 4.], [u, 5., b + 4.]])
                        .collect(),
                )
                .unwrap(),
                Some(Net::new(2, 2, vec![1., 1., 4., 4.]).unwrap()),
            )
            .unwrap();
            let side = Side {
                vertex: VertexId::from_raw(0),
                at: Point3::new(0., 0., b),
                rim: None,
                way: Way::Bent {
                    axis: Vec3::Y,
                    wall: Surface::Nurbs(Arc::new(net)),
                },
            };
            let p = Point3::new(-1e-14, 0., b + 4.);
            let got = keep(&[p], &[&side], ZONE, &mut budget, &stop);
            assert_eq!(got.unwrap(), [true], "{b}");
        }
    }

    /// The same touch on every budget up to the least it is told on, and with the stop set.
    #[test]
    fn a_touch_read_a_hair_off_its_side_short_of_budget_says_so() {
        let p = Point3::new(-1e-6, 0., sqrt(16. - 1e-12));
        let side = beside_line(&[(-5., p.z), (0., p.z), (5., p.z)], false);
        let least = (0..10_000)
            .find(|&limit| {
                match keep(&[p], &[&side], ZONE, &mut Budget::new(limit), &Stop::new()) {
                    Ok(on) => {
                        assert_eq!(on, [true]);
                        true
                    }
                    Err(e) => {
                        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                        false
                    }
                }
            })
            .unwrap();
        // the boxes meet two pieces each, and are paid
        assert!(least >= 4, "{least}");
        let stop = Stop::new();
        stop.set();
        let e = keep(&[p], &[&side], ZONE, &mut Budget::unlimited(), &stop);
        assert!(matches!(e, Err(LocalError::Stopped)), "{e:?}");
    }

    /// A cylinder that touches the round from either side is told where it stands as a net too, if it is read a
    /// little less off the side: the bound counts its bend against it on both sides of the foot. At 4e-6 the
    /// cylinder is taken, its crossings 8e-6 apart, and the net refused.
    #[test]
    fn a_touch_with_a_bent_wall_is_told_on_its_net_or_refused() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let cases = [
            (10., 1e-6, 1., true),
            (10., 3e-6, 1., true),
            (6., 1e-7, 1., true),
            (10., 1e-6, -1., true),
            (10., 4e-6, -1., false),
        ];
        let places = cases.into_iter().flat_map(|c| [0., 300.].map(|x| (c, x)));
        for ((r, off, sense, told), x) in places {
            // within the round's bend or on the other side of the touch
            let z = sqrt(16. - off * off);
            let mid = z - sense * sqrt(r * r - off * off);
            let frame = Frame::new(Point3::new(x, 0., mid), Vec3::Y, Vec3::X).unwrap();
            let wall = Surface::Cylinder(
                Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap(),
            );
            let p = Point3::new(x - off, 0., z);
            let at = wall.invert(p, None, None, &mut budget, &stop).unwrap();
            let at = at.foot().at;
            let over = Extent2d::spanning(
                Point2::new(at.x - 0.1, at.y - 1.),
                Point2::new(at.x + 0.1, at.y + 1.),
            );
            let net = Surface::Nurbs(Arc::new(wall.to_nurbs(&over.unwrap()).unwrap()));
            for (wall, told) in [(wall, true), (net, told)] {
                let normal = wall.invert(p, None, None, &mut budget, &stop).unwrap();
                let normal = wall.normal(normal.foot().at, SIDES).unwrap();
                let side = Side {
                    vertex: VertexId::from_raw(0),
                    at: Point3::new(x, 0., 0.),
                    rim: None,
                    way: Way::Bent {
                        axis: Vec3::Y * Vec3::Y.cross(*normal).x.signum(),
                        wall,
                    },
                };
                let got = keep(&[p], &[&side], ZONE, &mut budget, &stop);
                let case = format!("{r} {off} {sense} {x} {:?}", side.way);
                if told {
                    assert_eq!(got.unwrap(), [true], "{case}");
                } else {
                    let e = got.unwrap_err();
                    assert!(format!("{e:?}").contains("Undecided"), "{case}: {e:?}");
                }
            }
        }
    }

    /// The wall of the test above that bends almost like the round, as a net: a crossing a little off
    /// the side is not told, alone or beside the right one.
    #[test]
    fn a_net_that_bends_like_the_round_leaves_the_wrong_crossing_untold() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (a, x) = (0.001, 0.01);
        let z = sqrt(16. - x * x);
        let frame = Frame::new(Point3::new(0., 0., -a), Vec3::Y, Vec3::X).unwrap();
        let radius = Length::from_mm(sqrt(x * x + (z + a) * (z + a)));
        let wall = Surface::Cylinder(Cylinder::new(frame, radius, Sense::Forward).unwrap());
        let at = |x: f64, y: f64| {
            let foot = wall.invert(
                Point3::new(x, y, z),
                None,
                None,
                &mut Budget::unlimited(),
                &stop,
            );
            foot.unwrap().foot().at
        };
        let (p, q) = (at(-1., -1.), at(1., 1.));
        let over = Extent2d::spanning(p, q).unwrap();
        let net = Surface::Nurbs(Arc::new(wall.to_nurbs(&over).unwrap()));
        let [off, on] = [-x, x].map(|x| Point3::new(x, 0., z));
        let foot = net.invert(on, None, None, &mut budget, &stop).unwrap();
        let normal = net.normal(foot.foot().at, SIDES).unwrap();
        let side = Side {
            vertex: VertexId::from_raw(0),
            at: Point3::ORIGIN,
            rim: None,
            way: Way::Bent {
                axis: Vec3::Y * Vec3::Y.cross(*normal).x.signum(),
                wall: net,
            },
        };
        let mut kept = |ps: &[Point3]| keep(ps, &[&side], ZONE, &mut budget, &stop);
        assert_eq!(kept(&[on]).unwrap(), [true]);
        for ps in [&[off][..], &[off, on], &[on, off]] {
            let e = kept(ps).unwrap_err();
            assert!(format!("{e:?}").contains("Undecided"), "{ps:?}: {e:?}");
        }
    }

    /// Row PF9517: a round that stands as a net tells its two crossings with a plane apart by its
    /// own normal, on a section that is no circle: a cubic with its top at x = 0, falling faster
    /// on the side of its face. Two crossings off that side are not told apart, and are refused.
    #[test]
    fn a_nets_own_normal_tells_its_crossings_apart() {
        // z = -x^2 (3 + x) / 30 over x from -1 to 1, as a Bezier net.
        let z = |x: f64| -x * x * (3. + x) / 30.;
        let along = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let across = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        // The ends, and the thirds from the slopes there: 0.1 at -1 and -0.3 at 1.
        let points = [
            (-1., z(-1.)),
            (-1. / 3., z(-1.) + 0.1 * 2. / 3.),
            (1. / 3., z(1.) + 0.3 * 2. / 3.),
            (1., z(1.)),
        ];
        let points = points
            .into_iter()
            .flat_map(|(x, z)| [[x, 0., z], [x, 20., z]])
            .collect();
        let net = Net::new(4, 2, points).unwrap();
        let round = NurbsSurface::new(across, along, net, None).unwrap();
        let round = Surface::Nurbs(Arc::new(round));
        let up = *round.normal(Point2::new(0.5, 0.5), SIDES).unwrap();
        let axis = Vec3::Y * up.cross(Vec3::X).y.signum();
        let side = Side {
            vertex: VertexId::from_raw(0),
            at: Point3::ORIGIN,
            rim: None,
            way: Way::Net {
                axis,
                round,
                wall: Front::Flat(up),
                bend: 5.,
            },
        };
        let on = |x: f64| Point3::new(x, 10., z(x));
        let told = |ps: [Point3; 2]| {
            let mut budget = Budget::unlimited();
            keep(&ps, &[&side], ZONE, &mut budget, &Stop::new())
        };
        assert_eq!(told([on(-0.5), on(0.4)]).unwrap(), [false, true]);
        assert_eq!(told([on(0.01), on(-0.01)]).unwrap(), [true, false]);
        assert!(told([on(-0.5), on(-0.2)]).is_err());
    }
}
