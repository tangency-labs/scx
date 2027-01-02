// Written for solidcorex. Apache-2.0.
//! A crease's meet solved station by station on the exact offsets of its two faces (rows
//! `PF1465`, `PF1511`).
//!
//! Where two faces meet at a crease that turns tangent at an end, their offsets touch there
//! and cross at a vanishing angle near it, so a meet of their certified nets moves by the
//! nets' gap over that angle: far past the tolerance. The meet is solved instead on the exact
//! offsets the nets stand in for, in the plane across the source crease at each station
//! ([`station`]), and a cubic is interpolated through the stations ([`station_meet`]). Between
//! stations the cubic is sampled, not proved: it is recorded `Owed::CreaseStations`.
//!
//! The route is chosen up front from the geometry: thicken asks it for a crease between two
//! spline faces whose up sides agree at both ends ([`crate::thicken`]); the extended join
//! ([`crate::join`]) for a crease between two moved spline faces whose moves agree at one end
//! or both ([`creases`]). Beyond the pin, which marches the nets' (or the extended offsets')
//! intersection by its surface intersector; ruled 12-06 ("PF1465 ROUTE, follow-up" and
//! "PF1511 16806 SHELL: TANGENT-ENDED CREASE ROUTE"), since the exact offsets are the truth the
//! nets approximate.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, INNER_POLE_ZONE, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface};

use crate::error::{OffsetDefect, OffsetError};

mod mitre;

/// The far end of a station meet ([`station_meet`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Far {
    /// The meet ends at this point, exact (the faces' ups or moves agree there too).
    At(Point3),
    /// The meet crosses the faces transversely there: its far end is not known here (the
    /// replacement meets it with the faces round the vertex), so the stations run on past
    /// the source crease's end by this length, along its end tangent, over which both
    /// offsets are extended, or as far as the meet goes on along that tangent ([`Walk`]).
    Past(f64),
    /// The source crease is a closed ring and the meet goes round it once (row `PF11901`): its
    /// first station and its last stand in one plane across the crease, and are one point.
    Round,
    /// Both ways from a start inside the crease (row `PF11901`): to the image of its start and of its
    /// end, each where that end has one, else on past it by this length.
    Inside([Option<Point3>; 2], f64),
}

/// A crease's meet solved at stations: the cubic, over the source crease's parameters (run on
/// past its end where [`Far::Past`]), and its record.
pub(crate) struct Stations {
    pub(crate) curve: Curve,
    pub(crate) record: Arc<Recorded>,
}

/// Which of [`creases`]' edges a pass reads (row PF5792): the join meets the creases on the
/// faces' implicit offsets before any net is fitted, the pin's order, and the rest after the
/// fits, as before.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Pass<'a> {
    /// Before the fits, on the exact offsets alone: the creases whose faces' moves agree at
    /// one end or neither, but for an edge `later` holds (one the steps after the fits may
    /// give, `crate::smooth::carried_candidates`) and a crease touching at an end of one
    /// (`later_ends`: that end may go to its image, `crate::smooth::carried_end_images`).
    Early {
        /// The edges left to the steps after the fits.
        later: &'a BTreeSet<EdgeId>,
        /// Their ends.
        later_ends: &'a BTreeSet<VertexId>,
    },
    /// After the fits, on the nets: every edge not given (the creases met before are given).
    After,
}

/// A crease met at stations ([`creases`]), with the vertex at its touch end where it has one:
/// the meet is dropped where that vertex later goes to its image (row PF5792, the join's
/// `smooth::carried_end_images`, as [`creases`] passes over such a crease).
pub(crate) struct Met {
    pub(crate) stations: Stations,
    pub(crate) touch: Option<VertexId>,
}

impl Met {
    /// A meet with no touch end.
    const fn whole(stations: Stations) -> Self {
        Self {
            stations,
            touch: None,
        }
    }
}

/// One station of a tangent-ended crease's meet: the point on both offsets `[sa, sb]` in the
/// plane through `at` across `along`, by Newton's method on the four parameters from `near`
/// (the last station's). Newton runs while its step shrinks (to rounding, which the bend's
/// small angle magnifies), or, where it goes on shrinking below the rounding of the points
/// themselves ([`at_rounding`], row `PF12506`), to the last pass; the station is its last point,
/// taken where both offsets lie within `within` of it. `None` where it does not settle there.
fn station(
    [sa, sb]: [&Surface; 2],
    at: Point3,
    along: Vec3,
    near: [f64; 4],
    within: f64,
) -> Option<([f64; 4], Point3)> {
    use scx_num::vector2d::Point2;
    let side = [Approach::Above; 2];
    let mut x = near;
    let mut last = f64::INFINITY;
    let mut settled = None;
    // each pass shrinks the step or ends the solve; a double has no more bits to settle
    for _ in 0..f64::MANTISSA_DIGITS {
        // read to second order though only the first is used: an offset's first partials alone come from its
        // base's second ones ([`scx_surface::Offset`], row PF12031), rounded another way, and the bodies
        // made before keep their last digits
        let ja = sa.jet::<2>(Point2::new(x[0], x[1]), side);
        let jb = sb.jet::<2>(Point2::new(x[2], x[3]), side);
        let (pa, pb) = (ja.point(), jb.point());
        let (au, av) = (ja.get(1, 0)?, ja.get(0, 1)?);
        let (bu, bv) = (jb.get(1, 0)?, jb.get(0, 1)?);
        let gap = pa - pb;
        let off = (Point3::new(pa.x, pa.y, pa.z) - at).dot(along);
        let m = [
            [au.x, av.x, -bu.x, -bv.x],
            [au.y, av.y, -bu.y, -bv.y],
            [au.z, av.z, -bu.z, -bv.z],
            [au.dot(along), av.dot(along), 0.0, 0.0],
        ];
        let Ok(inv) = scx_num::small_matrix::inverse_4x4(&m) else {
            return None;
        };
        let r = [gap.x, gap.y, gap.z, off];
        let dx = inv.map(|row| row.iter().zip(r).map(|(m, ri)| m * ri).sum::<f64>());
        let step = dx.iter().fold(0.0_f64, |m, d| m.max(d.abs()));
        if step >= last {
            return (gap.length() <= within && off.abs() <= within)
                .then(|| (x, Point3::new(pa.x, pa.y, pa.z)));
        }
        last = step;
        settled = (gap.length() <= within
            && off.abs() <= within
            && at_rounding([pa, pb], [au, av, bu, bv], x, dx))
        .then(|| (x, Point3::new(pa.x, pa.y, pa.z)));
        for (xi, d) in x.iter_mut().zip(dx) {
            *xi -= d;
        }
    }
    settled
}

/// Whether a Newton step on two surfaces' `points` is no more than rounding (row `PF12506`):
/// `partials`, `values` and `steps` are the parameters' own, in one order. A point is a sum of
/// terms as large as its coordinates and as each parameter times its partial, so it is known no
/// better than to the last digit of the largest of those; a step that moves it by less leaves
/// the solve where it stands. A step that is not a number is no rounding. This is a rule for when to
/// stop, no statement of how near the point is.
///
/// Such steps can go on shrinking: a parameter that can take no step so small (a plane's `u`
/// at 10) holds the gap at its last digit, while one near zero (a loft's `v` at `1e-5`) still
/// follows, by ever less.
fn at_rounding<const N: usize>(
    points: [Vec3; 2],
    partials: [Vec3; N],
    values: [f64; N],
    steps: [f64; N],
) -> bool {
    let speeds = partials.map(Vec3::length);
    let terms = speeds.iter().zip(values).map(|(s, x)| s * x.abs());
    let size = points
        .iter()
        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
        .chain(terms)
        .fold(0.0_f64, f64::max);
    speeds
        .iter()
        .zip(steps)
        .all(|(s, d)| s * d.abs() <= f64::EPSILON * size)
}

/// The least cosine between a crease's run-on and the meet laid along it, at a station reached
/// by halved steps ([`Walk::to`]). The stations lie in planes across the run-on: where the meet
/// turns into its plane there is no next station, and the run ends before it.
const LEAST_ALONG: f64 = 0.25;

/// The most halvings of a step between two stations of a run-on ([`Walk::to`]).
const RUN_HALVINGS: u32 = 8;

/// The most times a run-on's end is brought in at one number of stations ([`station_meet_from`]).
const RUN_ENDS: u32 = 4;

/// The most stations a piece, checks aside, whose steps on a run-on are asked twice
/// ([`Walk::twice`]): the first two counts, where a step is an eighth of the piece or more. Asked of
/// every step, the check added half and more to the cost of shells that never need it. Of closer
/// stations the fit alone is asked, whose error has to fall as they double.
const ASKED_UP_TO: usize = 4;

/// Whether the meet of `[sa, sb]` at the parameters `x` runs along the unit `along` to
/// [`LEAST_ALONG`]; false where the offsets are tangent there.
fn runs_along([sa, sb]: [&Surface; 2], x: [f64; 4], along: Vec3) -> bool {
    use scx_num::vector2d::Point2;
    let normal = |s: &Surface, u: f64, v: f64| {
        s.normal(Point2::new(u, v), [Approach::Above; 2])
            .map(UnitVec3::as_vec)
    };
    let (Some(na), Some(nb)) = (normal(sa, x[0], x[1]), normal(sb, x[2], x[3])) else {
        return false;
    };
    na.cross(nb)
        .normalized()
        .is_some_and(|t| t.as_vec().dot(along).abs() >= LEAST_ALONG)
}

/// How many times a fit's deviation at its odd stations it may miss the offsets by elsewhere and
/// still be brought onto them by closer stations ([`station_meet_from`]): the square lofted to a
/// circle, 2.5 in, reads 1.10 times; the form box, its stations .49 off its faces, over 1e5.
const FIT_MISS: f64 = 10.0;

/// Whether a meet's fit comes, within a distance, to the faces round the ends of its crease
/// ([`meets_flats`]).
type Reach<'a> = dyn FnMut(&Curve, f64, &mut Budget) -> Result<bool, OffsetError> + 'a;

/// A place on a walk along a crease's run-on: the parameter on the source crease, the meet's
/// parameters on both offsets there and the crease's own, and whether a step on the way was
/// halved.
#[derive(Clone, Copy)]
struct Walked {
    t: f64,
    near: [f64; 4],
    crease: [f64; 4],
    halved: bool,
}

/// The parameters on both offsets of the source crease at a parameter and its point, from those
/// nearby.
type CreaseFeet<'a> =
    dyn Fn(f64, Point3, [f64; 4], &mut Budget) -> Result<Option<[f64; 4]>, OffsetError> + 'a;

/// The walk along a crease's run-on past its ends ([`station_meet_from`]). Near a touch end the
/// offsets are almost tangent and their meet slides along them much faster than the crease
/// runs: a step that is short on the crease starts the solve too far from the next station (a
/// square lofted to a circle, shelled inward: 1.6 on a circle of radius 5). Such a step is
/// halved, as the intersection march halves a step its corrector rejects (`scx_ssi`'s
/// `general::march`, the pin's `trace_curve_with`).
struct Walk<'a> {
    offsets: [&'a Surface; 2],
    /// The run-on's point and direction at a parameter.
    path: &'a dyn Fn(f64) -> Option<(Point3, Vec3)>,
    /// The source crease's own parameters, where the steps past them, on its run-on, are asked
    /// twice ([`Walk::twice`]).
    asked_past: Option<Extent1d>,
    /// The crease's own parameters on both offsets, from those nearby.
    here: &'a CreaseFeet<'a>,
    within: f64,
    stop: &'a Stop,
}

impl Walk<'_> {
    /// The station at `t` from the place `w`, in one step.
    fn step(
        &self,
        w: Walked,
        t: f64,
        budget: &mut Budget,
    ) -> Result<Option<(Walked, Point3)>, OffsetError> {
        let Some((at, along)) = (self.path)(t) else {
            return Ok(None);
        };
        let Some(dir) = along.normalized() else {
            return Ok(None);
        };
        // Newton starts from the source crease's feet here moved as far, in each face's
        // parameters, as the last station lay from the crease's feet there. Not from the last
        // station alone: next to a tangent end the offsets touch and the solve is singular.
        // Not from the last station's lift in space either: where the faces' normals turn
        // along the crease a stale lift lands between two nearby meets (a lens of the
        // offsets), where the solve is singular again (row `PF1951`, the hood corner).
        let Some(crease) = (self.here)(t, at, w.crease, budget)? else {
            return Ok(None);
        };
        let mut guessed = crease;
        for ((g, n), c) in guessed.iter_mut().zip(w.near).zip(w.crease) {
            *g += n - c;
        }
        let found = station(self.offsets, at, dir.as_vec(), guessed, self.within);
        Ok(found.map(|(near, p)| {
            let next = Walked {
                t,
                near,
                crease,
                ..w
            };
            (next, p)
        }))
    }

    /// Whether two half steps from `w` come to the same station `p` at `t` as the one step did.
    /// The offsets may meet more than once in the plane there, and past a touch end one step can
    /// land on another meet: which one it finds turns on the rounding, so on where the body lies.
    /// Two samples that agree are no proof that it is the same meet.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a half step, and the
    /// inversions' own.
    fn twice(
        &self,
        w: Walked,
        (t, p): (f64, Point3),
        budget: &mut Budget,
    ) -> Result<bool, OffsetError> {
        let mut at = w;
        for next in [f64::midpoint(w.t, t), t] {
            pay(budget, self.stop)?;
            let Some((reached, q)) = self.step(at, next, budget)? else {
                return Ok(false);
            };
            if next == t {
                return Ok(p.distance(q) <= self.within);
            }
            at = reached;
        }
        Ok(true)
    }

    /// The station at `t` from the place `w`: in one step, else in halved ones, which are kept
    /// only where the meet runs along ([`runs_along`]). A step that is asked twice is taken in
    /// one only where two half steps come to the same station. A halved step is finite and goes strictly
    /// towards `t`, and one that rounds to `t` is the last: between two neighbouring numbers
    /// there is no step to halve. `Err` with the last place reached.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Stopped`], asked after the step in one too, and [`OffsetError::Exhausted`]:
    /// one unit a halved step, and the inversions' own.
    fn to(
        &self,
        w: Walked,
        t: f64,
        budget: &mut Budget,
    ) -> Result<Result<(Walked, Point3), Walked>, OffsetError> {
        let asked = self
            .asked_past
            .is_some_and(|own| !(own.min() <= t && t <= own.max()));
        if let Some(found) = self.step(w, t, budget)?
            && (!asked || self.twice(w, (t, found.1), budget)?)
        {
            return Ok(Ok(found));
        }
        let least = (t - w.t).abs() / f64::from(1_u32 << RUN_HALVINGS);
        let (mut w, mut by) = (Walked { halved: true, ..w }, 0.5 * (t - w.t));
        loop {
            self.stop.check().map_err(|_| OffsetError::Stopped)?;
            let next = w.t + by;
            let before = |a: f64, b: f64| if by > 0.0 { a < b } else { b < a };
            // the way left may round to the step, or the step's end to `t` or past it
            let last = (t - w.t).abs() <= by.abs() || !before(next, t);
            let next = if last { t } else { next };
            if !(by.is_finite() && by.abs() >= least && before(w.t, next)) {
                return Ok(Err(w));
            }
            budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
            let along = (self.path)(next).and_then(|(_, d)| d.normalized());
            match self.step(w, next, budget)?.filter(|(n, _)| {
                along.is_some_and(|d| runs_along(self.offsets, n.near, d.as_vec()))
            }) {
                Some(found) if last => return Ok(Ok(found)),
                Some((n, _)) => w = n,
                None => by *= 0.5,
            }
        }
    }
}

/// Where the exact offsets `[sa, sb]` of two faces meet along their crease `(curve, interval)`
/// from the end at its start, `from` (exact: the faces' ups or moves agree there), to `to`:
/// the meet solved at stations along the source crease, each in the plane across it
/// ([`station`]), and a cubic interpolated through them. Past the source crease's end
/// ([`Far::Past`]) the stations run along its end tangent. The stations double until the
/// meet solved at each span's middle lies within the approximation tolerance of the cubic (a
/// refinement by that stated bound, not a retry; it stops, refused, where a doubling no
/// longer lowers the deviation). The cubic is sampled between stations: recorded
/// `Owed::CreaseStations` with the larger of its deviation at the stations and its distance
/// from the offsets read densely between them ([`off_offsets`]), plus `bound`.
///
/// `bound` is the gap of the certified nets that carry the faces: the exact offsets cross at
/// a vanishing angle towards a tangent end, so a meet of the nets moves by their gap over that
/// angle, while a point of the exact meet is within `bound` of each net. So the cubic is
/// within its deviation plus `bound` of the faces that carry it.
///
/// `None` (the crease refused) where a station does not settle or the fit is refused.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a station.
/// [`OffsetDefect::NotFinite`] where the cubic deviates by no finite distance (PF1549).
#[allow(clippy::too_many_arguments)]
pub(crate) fn station_meet(
    [sa, sb]: [&Surface; 2],
    bound: f64,
    (curve, interval): (&Curve, Extent1d),
    (from, back): (Point3, f64),
    to: Far,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Stations>, OffsetError> {
    let start = interval.min();
    station_meet_from(
        [sa, sb],
        bound,
        (curve, interval),
        (from, start, back),
        to,
        &[],
        (None, None),
        None,
        res,
        budget,
        stop,
    )
}

/// A source edge's faces `[(surface, pcurve); 2]` moved `h` along their natural normals at the
/// edge's parameter `t`: each face's move there.
pub(crate) fn faces_moved(
    faces: [(&Surface, &scx_curve::Curve2); 2],
    h: f64,
    t: f64,
) -> Option<(Vec3, Vec3)> {
    let [(sa, pa), (sb, pb)] = faces;
    let side = [Approach::Above; 2];
    let na = sa.normal(pa.point(t), side)?.as_vec() * h;
    let nb = sb.normal(pb.point(t), side)?.as_vec() * h;
    Some((na, nb))
}

/// The most halvings a piece of an edge takes in [`parting`]: a centred form's slack falls
/// with the square of the piece's width, so 26 halvings take it `4^-26 = 2^-52` below the
/// first enclosure's, to the rounding of the normals it is read from.
const PARTING_SPLITS: u32 = 26;

/// How the two faces of an edge part across it once moved ([`parting`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Parting {
    /// The moves are proved within the zone of each other at every point of the edge.
    pub(crate) smooth: bool,
    /// An upper bound of how far they part over the edge.
    pub(crate) widest: f64,
    /// Where they part most of the points read.
    pub(crate) at: f64,
    /// Every point's moves are proved within the pin's tangent sector
    /// ([`crate::smooth::near_tangent`]).
    pub(crate) sector: bool,
}

/// How far the two faces of an edge `(curve, interval)`, each moved `reach` along its natural
/// normal, part across it (rows `PF4144`, `PF4188`), proved over the whole edge: the
/// difference of the moves `reach (n_a - n_b)` enclosed on pieces of the edge's interval cut at
/// its breaks ([`moved_breaks`]: its knots, its pcurves' and the faces' knot lines crossed),
/// each by its centred form about its middle ([`moves_apart`]), halved while it straddles the
/// limit asked. The edge is smooth only where every piece's enclosure is within the zone `tol`;
/// a piece whose middle is proved past it, or still straddling it after [`PARTING_SPLITS`]
/// halvings, makes the edge a crease. A crease's pieces are then read against the pin's tangent
/// sector the same way: every point within it proved, or not. Two patches joined near G1 only
/// (SolidCraft's Forms box: normals up to 1.9e-3 rad apart beside the ends, agreeing at the
/// ends and middle) part between those points, where no sample need fall.
/// `None` where a normal is not enclosed at a point of the edge (a pole, or a surface with no
/// enclosure of its partials); a piece whose normals are not enclosed over it is halved like
/// one that straddles the limit, and one still not enclosed after [`PARTING_SPLITS`] halvings
/// makes the edge a crease outside the sector (its widest unbounded).
///
/// # Errors
///
/// [`OffsetError::Exhausted`] (one unit a piece) and [`OffsetError::Stopped`].
pub(crate) fn parting(
    (curve, interval): (&Curve, Extent1d),
    faces: [(&Surface, &scx_curve::Curve2); 2],
    reach: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Parting>, OffsetError> {
    let (lo, hi) = (interval.min(), interval.max());
    let breaks = moved_breaks(curve, faces, interval, budget, stop)?;
    let cuts: Vec<f64> = core::iter::once(lo).chain(breaks).chain([hi]).collect();
    // Both moves are `reach` long, so the sector test is their difference against the chord
    // of the sector's angle, or the zone.
    let chord = 2.0 * scx_num::fmath::sin(0.5 * crate::smooth::TANGENT_SECTOR) * reach;
    let sector_limit = tol.max(chord);
    let mut out = Parting {
        smooth: true,
        widest: 0.0,
        at: lo,
        sector: true,
    };
    let mut most = 0.0;
    // Breadth first, so a crease is met at the coarsest pieces before any is refined deep.
    let mut queue: VecDeque<(f64, f64, u32)> = cuts
        .windows(2)
        .filter_map(|w| match *w {
            [a, b] if a < b => Some((a, b, 0)),
            _ => None,
        })
        .collect();
    while let Some((a, b, depth)) = queue.pop_front() {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        // Once the edge is a crease only the sector is asked.
        let limit = if out.smooth { tol } else { sector_limit };
        let m = a + 0.5 * (b - a);
        // A point whose normal is not enclosed (a pole) leaves the edge unread, as before.
        let Some(mid) = moves_apart(faces, [reach; 2], (m, m)) else {
            return Ok(None);
        };
        let halved = depth < PARTING_SPLITS && a < m && m < b;
        // A piece whose normals are not enclosed over it (`|N|`'s enclosure reaching zero
        // over a wide piece) is undecided: halved while it may be, else a crease not proved
        // within the sector.
        let Some(over) = moves_apart(faces, [reach; 2], (a, b)) else {
            if halved {
                queue.push_back((a, m, depth + 1));
                queue.push_back((m, b, depth + 1));
            } else {
                out.smooth = false;
                out.sector = false;
                out.widest = f64::INFINITY;
            }
            continue;
        };
        let (top, past) = (over.norm().hi, mid.norm().lo);
        if past > most {
            (most, out.at) = (past, m);
        }
        if top <= limit {
            out.widest = out.widest.max(top);
            continue;
        }
        if past > limit || !halved {
            // past the zone (or not proved within it): a crease; past the sector, or not
            // proved within it: not in the sector
            if out.smooth {
                out.smooth = false;
                if top <= sector_limit {
                    out.widest = out.widest.max(top);
                    continue;
                }
                if past <= sector_limit && halved {
                    queue.push_back((a, b, depth));
                    continue;
                }
            }
            out.sector = false;
            out.widest = out.widest.max(top);
            continue;
        }
        queue.push_back((a, m, depth + 1));
        queue.push_back((m, b, depth + 1));
    }
    Ok(Some(out))
}

/// The difference of an edge's faces' moves `h_a n_a - h_b n_b` (`faces` as [`parting`]'s),
/// enclosed over the edge's parameters `[a, b]` (`a == b`: at that point): each face's unit
/// normal over its pcurve's box there ([`normal_along`]), and where `a < b` also the centred
/// form `g(m) + g'([a, b]) ([a, b] - m)` about the middle `m`, the two met.
fn moves_apart(
    faces: [(&Surface, &scx_curve::Curve2); 2],
    by: [f64; 2],
    (a, b): (f64, f64),
) -> Option<Vec3<Ivl>> {
    let [(sa, pa), (sb, pb)] = faces;
    let [ha, hb] = by.map(Ivl::from);
    let ((na, da), (nb, db)) = (normal_along(sa, pa, (a, b))?, normal_along(sb, pb, (a, b))?);
    let natural = na * ha - nb * hb;
    if a >= b {
        return Some(natural);
    }
    let m = a + 0.5 * (b - a);
    let ((ma, _), (mb, _)) = (normal_along(sa, pa, (m, m))?, normal_along(sb, pb, (m, m))?);
    let run = Ivl::new(a - m, b - m);
    let centred = (ma * ha - mb * hb) + (da * ha - db * hb) * run;
    let meet = |x: Ivl, y: Ivl| Ivl::new(x.lo.max(y.lo), x.hi.min(y.hi));
    Some(Vec3::new(
        meet(natural.x, centred.x),
        meet(natural.y, centred.y),
        meet(natural.z, centred.z),
    ))
}

/// A face's unit normal `n = N / |N|` (`N = S_u x S_v`, the natural normal) and its derivative
/// along the edge `n' = (N' - n (n . N')) / |N|`, enclosed over the edge's parameters `[a, b]`
/// (`a == b`: at that point), through the face's pcurve `p`:
/// `N' = (S_uu u' + S_uv v') x S_v + S_u x (S_uv u' + S_vv v')`, the surface's partials over the
/// pcurve's box there ([`Surface::swept_jet_over`]). `None` where they are not enclosed or
/// `|N|` is not proved positive.
fn normal_along(
    s: &Surface,
    p: &scx_curve::Curve2,
    (a, b): (f64, f64),
) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
    let j = if a < b {
        p.enclose_jet_over(a, b)
    } else {
        p.jet_over::<Ivl, 1>(Ivl::from(a), Approach::Above)
    };
    let (u, v) = (j.point.x, j.point.y);
    let [d] = j.d;
    let uv = scx_num::extent2d::Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
    let s = s.swept_jet_over(uv)?;
    let big = s.su.cross(s.sv);
    let len = big.norm();
    if !(len.is_finite() && len.lo > 0.0) {
        return None;
    }
    let n = big / len;
    let su_t = s.suu * d.x + s.suv * d.y;
    let sv_t = s.suv * d.x + s.svv * d.y;
    let big_t = su_t.cross(s.sv) + s.su.cross(sv_t);
    let n_t = (big_t - n * n.dot(big_t)) / len;
    Some((n, n_t))
}

/// The meet of the exact offsets `[sa, sb]` of two faces along an edge `(curve, interval)`
/// whose faces `faces` (`[(surface, pcurve); 2]`, the source's) are tangent at its ends and
/// part between them by more than the zone ([`parting`], row `PF4144`), the faces moved `h`:
/// a near-G1 join of two patches. The meet runs from `from` (the start moved) to `to` (the end
/// moved), solved at stations as [`station_meet`]'s, and fitted one cubic a span between the
/// edge's breaks ([`moved_breaks`]) joined C0, as a tangent stretch of a crease (`PF3961`).
/// Where the faces' moves agree to the zone the offsets touch and the solve across the crease
/// is singular: such a station is carried, the edge moved ([`carried_station`]), as
/// [`creases`] carries a stretch's.
///
/// Just past the zone the solve is no better. At so small an angle `a` two faces a hair `g` apart on
/// their edge, as a fitted side may be, have offsets that cross `g / a` beside it: 0.36 mm for 4.9e-6
/// at 1.35e-5. The point on both moved tangent planes stands over the edge instead, off the offsets only
/// by their bend over `h a / 2` and that hair. Where it is read on both offsets to the approximation
/// tolerance, at every break of the edge, at every middle between two and at `widest_at`, where the
/// faces were read to part most ([`Parting::at`]), all stations are laid so.
/// Decided for the edge as one, before anything is solved: the two ways of laying a station may stand
/// apart along it. Read at those points only, not bounded between them (`Owed::CreaseStations`).
///
/// The meet lies past one offset's side or both by up to half their parting: the exact
/// offsets are read there on their bases' end pieces run on, and the faces' nets `nets`
/// continued past their sides. The record is the meet's own (its stations' fit and the nets'
/// gap `bound`) or, where larger, its distance from `nets` read at the edge's breaks and their
/// spans' middles (sampled, as the fit is: `Owed::CreaseStations`), as [`smooth_image`]
/// measures its stations off the faces' new surfaces (row PF3232).
#[allow(clippy::too_many_arguments)]
pub(crate) fn near_tangent_meet(
    [sa, sb]: [&Surface; 2],
    [na, nb]: [&Surface; 2],
    bound: f64,
    (curve, interval): (&Curve, Extent1d),
    faces: [(&Surface, &scx_curve::Curve2); 2],
    (h, widest_at): (f64, f64),
    (from, to): (Point3, Point3),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Stations>, OffsetError> {
    let tol = res.zone().mm();
    let breaks = moved_breaks(curve, faces, interval, budget, stop)?;
    let (lo, hi) = (interval.min(), interval.max());
    let reads = || breaks_and_middles(&breaks, (lo, hi));
    // the edge as the two faces have it, halfway between their own curves
    let between = |t: f64| {
        let [p, q] = faces.map(|(s, on)| s.point(on.point(t)));
        p.lerp(q, 0.5)
    };
    // perf: two inversions at each break and span middle, onto the exact offsets
    let mut on_both = true;
    for t in reads().chain([widest_at]) {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        let Some(moves) = faces_moved(faces, h, t) else {
            on_both = false;
            break;
        };
        let Some((p, _)) = carried_station(between(t), moves, [h; 2], tol) else {
            on_both = false;
            break;
        };
        for s in [sa, sb] {
            // a foot not found shows nothing either
            let foot = inverted(s.invert(p, None, None, budget, stop))?;
            on_both &= foot.is_some_and(|i| i.foot().distance <= res.approx().mm());
        }
        if !on_both {
            break;
        }
    }
    let carry = |t: f64| {
        let moves = faces_moved(faces, h, t)?;
        if on_both {
            return carried_station(between(t), moves, [h; 2], tol).map(|(p, _)| p);
        }
        if (moves.0 - moves.1).length() > tol {
            return None;
        }
        carried_station(curve.point(t), moves, [h; 2], tol).map(|(p, _)| p)
    };
    let Some(made) = station_meet_from(
        [sa, sb],
        bound,
        (curve, interval),
        (from, interval.min(), 0.0),
        Far::At(to),
        &breaks,
        (None, Some(&carry)),
        None,
        res,
        budget,
        stop,
    )?
    else {
        return Ok(None);
    };
    // perf: two inversions at each break and span middle, onto the faces' nets
    let mut off = made.record.acc.length().mm();
    for t in reads() {
        let p = made.curve.point(t);
        for s in [na, nb] {
            let Some(i) = inverted(s.invert(p, None, None, budget, stop))? else {
                return Ok(None);
            };
            off = off.max(i.foot().distance);
        }
    }
    Ok(Some(Stations {
        curve: made.curve,
        record: sampled_record(off, Owed::CreaseStations)?,
    }))
}

/// Where a crease's faces are tangent at its parameter `t` ([`station_meet_from`], row
/// `PF3961`): the crease moved there, the mean of the faces' moves; `None` where they part by
/// more than the zone. Only moves that agree to the zone are carried, so a carried station
/// has no half-difference to record ([`carried_station`] gives 0 within the zone).
type Carry<'a> = dyn Fn(f64) -> Option<Point3> + 'a;

/// A station of a meet ([`station_meet_from`]): its parameter on the source crease, its
/// point, and its parameters on both offsets, `[u_a, v_a, u_b, v_b]` (none for an exact far
/// end).
type Laid = (f64, Point3, Option<[f64; 4]>);

/// The crease's own parameters on both offsets at its parameter `t`, `[u_a, v_a, u_b, v_b]`
/// ([`station_meet_from`], row `PF3961`).
type Own<'a> = dyn Fn(f64) -> Option<[f64; 4]> + 'a;

/// [`station_meet`] from `from`, the meet at the parameter `start` of the source crease (its
/// start or a point inside it, row `PF2468`): the stations run from there both ways, back
/// past the crease's start by `back` and on to `to`.
///
/// `own` (row `PF3961`): the crease's own parameters on both offsets at its parameter `t`,
/// read off its pcurves where both offsets stand on the faces' own surfaces (a continued
/// surface keeps its parameters on its own domain); past the crease's ends, where both
/// pcurves are lines, the lines run on (the seed of the station's solve there, as the feet
/// are). Without it they are the crease's feet on the offsets, the global nearest points,
/// which near a corner may lie on a far part of a continued surface that bends back.
///
/// `joints` (row `PF3961`): parameters where the meet is fitted as separate cubics joined C0
/// (as [`smooth_image`]'s pieces, row `PF2950`): where the faces' surfaces change polynomial
/// the meet's curvature jumps, and where it runs on past the crease's ends along their
/// tangents its slope does; one cubic through uniform stations across such a junction
/// converges slowly or not at all. A station lies on each joint. None: one cubic, as before.
///
/// `carry` (row `PF3961`): where the faces are tangent along a stretch of the crease, their
/// offsets touch along it and the solve across the crease is singular there (the two offsets'
/// tangents span one plane). A station inside the crease where `carry` gives a point takes
/// it, the crease moved, as [`smooth_image`] carries a smooth edge (the pin's tangent sector,
/// `EdgeuseOffset`). The moves agree to the zone there, so the station adds nothing to the
/// record: it lies on both offsets as a solved one does, and the fit is measured against them
/// ([`off_offsets`]). Elsewhere the station is solved as before.
#[allow(clippy::too_many_arguments)]
fn station_meet_from(
    [sa, sb]: [&Surface; 2],
    bound: f64,
    (curve, interval): (&Curve, Extent1d),
    (from, start_t, back): (Point3, f64, f64),
    to: Far,
    joints: &[f64],
    (own, carry): (Option<&Own<'_>>, Option<&Carry<'_>>),
    mut reach: Option<&mut Reach<'_>>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Stations>, OffsetError> {
    let within = res.approx().mm();
    let foot = |s: &Surface, p: Point3, budget: &mut Budget| {
        inverted(s.invert(p, None, None, budget, stop)).map(|i| i.map(|i| i.foot().at))
    };
    let (Some(fa), Some(fb)) = (foot(sa, from, budget)?, foot(sb, from, budget)?) else {
        return Ok(None);
    };
    // The source crease run on past its ends along its end tangents.
    let (lo, hi) = (interval.min(), interval.max());
    let (Some(&lo_d), Some(&hi_d)) = (
        curve.jet::<1>(lo, Approach::Above).d.first(),
        curve.jet::<1>(hi, Approach::Below).d.first(),
    ) else {
        return Ok(None);
    };
    let (lo_speed, hi_speed) = (lo_d.length(), hi_d.length());
    if !(lo_speed > 0.0 && hi_speed > 0.0) {
        return Ok(None);
    }
    let (mut last_t, to_point) = match to {
        Far::At(p) => (hi, Some(p)),
        Far::Past(len) => (hi + len / hi_speed, None),
        Far::Round => (hi, None),
        Far::Inside([_, end], past) => (end.map_or(hi + past / hi_speed, |_| hi), end),
    };
    let back_point = match to {
        Far::Inside([start, _], _) => start,
        Far::At(_) | Far::Past(_) | Far::Round => None,
    };
    let mut first_t = lo - back / lo_speed;
    let path = |t: f64| -> Option<(Point3, Vec3)> {
        // the end itself too: just past it the curve may turn a corner (row PF12506)
        if t >= hi {
            return Some((curve.point(hi) + hi_d * (t - hi), hi_d));
        }
        if t < lo {
            return Some((curve.point(lo) + lo_d * (t - lo), lo_d));
        }
        let jet = curve.jet::<1>(t, Approach::Above);
        Some((curve.point(t), *jet.d.first()?))
    };
    let start = [fa.x, fa.y, fb.x, fb.y];
    // The source crease's own parameters on both offsets at a point of it (its feet there:
    // an offset stands over its base along the normal, so the foot of a point of the base
    // on the offset has that point's parameters), warm from `near`.
    let feet = |at: Point3, near: [f64; 4], budget: &mut Budget| {
        let warm = |s: &Surface, uv: [f64; 2], budget: &mut Budget| {
            let near = scx_num::vector2d::Point2::new(uv[0], uv[1]);
            inverted(s.invert(at, Some(near), None, budget, stop)).map(|i| i.map(|i| i.foot().at))
        };
        let Some(ga) = warm(sa, [near[0], near[1]], budget)? else {
            return Ok(None);
        };
        let gb = warm(sb, [near[2], near[3]], budget)?;
        Ok(gb.map(|gb| [ga.x, ga.y, gb.x, gb.y]))
    };
    let inside = |t: f64| interval.min() <= t && t <= interval.max();
    let own_at = |t: f64| own.and_then(|o| o(t));
    let here = |t: f64, at: Point3, near: [f64; 4], budget: &mut Budget| match own_at(t) {
        Some(own) => Ok(Some(own)),
        None => feet(at, near, budget),
    };
    let Some(crease0) = here(start_t, curve.point(start_t), start, budget)? else {
        return Ok(None);
    };
    let mut n: usize = 2;
    let mut last = f64::INFINITY;
    // how often a run-on's end was brought in at this `n`, back past the start and on past the
    // end: closer stations may stop short of where wider ones did, and so may the same number
    // laid to the nearer end, by up to a last halved step
    let mut brought = [0; 2];
    let mut halved = false;
    'laid: loop {
        let walk = Walk {
            offsets: [sa, sb],
            path: &path,
            asked_past: (n <= ASKED_UP_TO).then_some(interval),
            here: &here,
            within,
            stop,
        };
        stop.check().map_err(|_| OffsetError::Stopped)?;
        // The pieces the stations are laid in, `2 n` spans each: from the start both ways, cut at
        // the `joints` (each a junction of the fitted meet) between the meet's ends. A joint a
        // rounding away from another cut is that cut ([`distinct_breaks`]). The crease's ends
        // are joints wherever the stations run on past them: the path turns from the crease to
        // its end tangent there and the meet's curvature jumps (row PF3961's run-ons; row PF4729,
        // a touch end's meet run on past the far end).
        let breaks: Vec<f64> = distinct_breaks(
            joints
                .iter()
                .copied()
                .chain([lo, hi])
                .filter(|&t| first_t < t && t < last_t && t != start_t)
                .collect(),
            (first_t, last_t),
        )
        .into_iter()
        .filter(|&t| (t - start_t).abs() > SAME_BREAK * (last_t - first_t))
        .collect();
        // The pieces end at the joints, and at the start where it is an end of the source crease
        // (the touch end, [`station_meet`]): the stations behind it run on along the crease's end
        // tangent, a path whose curvature jumps there, so one cubic across it keeps an error
        // proportional to its span and the doubling halves it only (row PF4729: the shell of two
        // sweeps of one circle went past 2^13 stations a side). A start inside the crease (row
        // PF2468's touch, PF3961's stretch) stays inside a piece.
        let mut ends: Vec<f64> = breaks.clone();
        if start_t <= interval.min() || start_t >= interval.max() {
            ends.push(start_t);
        }
        let mut cuts: Vec<f64> = breaks;
        cuts.extend([first_t, start_t, last_t]);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let Some(start_at) = cuts.iter().position(|&t| t == start_t) else {
            return Ok(None);
        };
        // the stations at `2 n` steps a piece each way from the start: even ones are the
        // fit's, odd ones check its spans
        let steps = 2 * n;
        let laid = |pieces: &[f64]| -> Vec<f64> {
            pieces
                .windows(2)
                .filter_map(|w| match *w {
                    [a, b] => Some((a, b)),
                    _ => None,
                })
                .flat_map(|(a, b)| {
                    (1..=steps).map(move |k| {
                        if k == steps {
                            b
                        } else {
                            a + (b - a) * (k as f64) / (steps as f64)
                        }
                    })
                })
                .collect()
        };
        let (before, after) = cuts.split_at(start_at);
        let ahead = laid(after);
        let behind_cuts: Vec<f64> = before.iter().copied().chain([start_t]).rev().collect();
        let behind = laid(&behind_cuts);
        let mut sides: [Vec<Laid>; 2] = [Vec::new(), Vec::new()];
        for (way, (slot, (ts, end))) in sides
            .iter_mut()
            .zip([(&behind, back_point), (&ahead, to_point)])
            .enumerate()
        {
            let mut side = Vec::with_capacity(ts.len());
            // the last station: the meet's parameters there less the source crease's feet are
            // carried to the next station as its guess
            let mut w = Walked {
                t: start_t,
                near: start,
                crease: crease0,
                halved,
            };
            for (k, &t) in ts.iter().enumerate() {
                budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
                if k + 1 == ts.len()
                    && let Some(p) = end
                {
                    side.push((t, p, None));
                    continue;
                }
                // a tangent station is carried: the offsets' parameters there are the
                // crease's own (each stands over its base along the normal)
                if let Some(p) = carry.filter(|_| inside(t)).and_then(|c| c(t)) {
                    let Some(crease) = here(t, curve.point(t), w.crease, budget)? else {
                        return Ok(None);
                    };
                    w = Walked {
                        t,
                        near: crease,
                        crease,
                        halved: w.halved,
                    };
                    side.push((t, p, Some(crease)));
                    continue;
                }
                match walk.to(w, t, budget)? {
                    Ok((next, p)) => {
                        w = next;
                        side.push((t, p, Some(next.near)));
                    }
                    // the meet ends before the run-on does: so do the stations
                    Err(reached) if !inside(t) && !inside(reached.t) => {
                        let Some(times) = brought.get_mut(way).filter(|b| **b < RUN_ENDS) else {
                            return Ok(None);
                        };
                        *times += 1;
                        halved = true;
                        if way == 0 {
                            first_t = reached.t;
                        } else {
                            last_t = reached.t;
                        }
                        continue 'laid;
                    }
                    Err(_) => return Ok(None),
                }
            }
            halved |= w.halved;
            *slot = side;
        }
        let [behind, ahead] = sides;
        let stations: Vec<Laid> = behind
            .into_iter()
            .rev()
            .chain(std::iter::once((start_t, from, Some(start))))
            .chain(ahead)
            .collect();
        let mut points: Vec<(f64, Point3)> = stations.iter().map(|&(t, p, _)| (t, p)).collect();
        if matches!(to, Far::Round)
            && let [(_, first), .., (_, last)] = &mut points[..]
        {
            // each solved from its own side round the ring, apart by their solves' rounding
            if first.distance(*last) > within {
                return Ok(None);
            }
            *last = *first;
        }
        // one cubic between joints, joined C0 at each (row `PF3961`: the meet's curvature
        // jumps where the faces' surfaces change polynomial and where it runs on past the
        // crease's ends); every cut lies on a station, `2 n` stations apart
        let pieces = pole_free(&points, &cuts, &ends, steps);
        let mut c: Option<scx_nurbs::NurbsCurve<3>> = None;
        let (mut dev, mut joint) = (0.0_f64, 0.0_f64);
        let mut from_at = 0;
        for j in pieces {
            let Some(segment) = points.get(from_at..=j * steps) else {
                return Ok(None);
            };
            from_at = j * steps;
            let Some((piece, d)) = cubic_through(segment) else {
                return Ok(None);
            };
            dev = dev.max(d);
            c = Some(match c {
                None => piece,
                // the pieces share their joint's station: their ends meet it to the fit's
                // rounding, and half their distance (measured) joins the record
                Some(c) => {
                    let gap = match (c.points().last(), piece.points().first()) {
                        (Some(p), Some(q)) => {
                            Point3::new(p[0], p[1], p[2]).distance(Point3::new(q[0], q[1], q[2]))
                        }
                        _ => f64::INFINITY,
                    };
                    joint = joint.max(0.5 * gap);
                    // allowed the approximation tolerance: the join's own reading of the
                    // ends' distance may round past `gap`
                    match c.joined(&piece, within) {
                        Ok(c) => c,
                        Err(_) => return Ok(None),
                    }
                }
            });
        }
        let Some(c) = c else {
            return Ok(None);
        };
        let c = Arc::new(c);
        let fit = Curve::Nurbs(Arc::clone(&c));
        let mut reaches = |by: f64, budget: &mut Budget| match reach.as_deref_mut() {
            Some(reach) => reach(&fit, by, budget),
            None => Ok(true),
        };
        if halved || dev <= within {
            // the fit read densely against the offsets: its odd stations miss the bends next
            // to a cut (row PF3961, fix round)
            let off = off_offsets([sa, sb], &c, &stations, &cuts, budget, stop)?;
            // a run-on reached by halved steps is taken only where it is read on both offsets
            // and comes to the faces round the crease's ends
            if dev <= within && (!halved || off <= within) {
                if halved && !reaches(within, budget)? {
                    return Ok(None);
                }
                let record = sampled_record((dev + joint).max(off) + bound, Owed::CreaseStations)?;
                return Ok(Some(Stations { curve: fit, record }));
            }
            // off by about the fit's own error, closer stations bring it down; further off, the
            // stations themselves lie off the faces or stop short: refused from the first
            // stations on, before they are doubled
            let miss = within.max(FIT_MISS * dev);
            if off > miss || !reaches(miss, budget)? {
                return Ok(None);
            }
        }
        // a cubic's error falls with the spans; where doubling them no longer brings it down
        // the stations are at their rounding, and the meet is refused
        if dev >= last {
            return Ok(None);
        }
        last = dev;
        n *= 2;
        brought = [0; 2];
    }
}

/// The fitted meet `c`'s largest distance from the exact offsets `[sa, sb]` it lies on, read
/// between its `stations` (row `PF3961`, fix round): the fit's own deviation is read only at
/// its odd stations, the middles of its spans, and misses where the meet bends sharply
/// between stations, which is next to a cut (a joint, the start, an end of the run-on: on
/// the ridge shelled outward, 1.06e-5 off at t = -0.001 beside the joint at the crease's
/// start, where the odd stations read 4.4e-6). So each gap between two stations that ends
/// at a cut is read at [`NEAR_CUT_SAMPLES`] parts across it (the doubling narrows these gaps
/// with the stations); elsewhere the odd stations read the spans as before. Each sample's foot is found from the nearer station's
/// parameters on that offset (the continued surfaces may bend back, [`station_meet_from`]'s
/// `own`). A gap with a station past either offset's domain is not read: the station solve
/// runs on there over the surface's polynomial continued, but the offset ends at its domain,
/// so that stretch of the meet (a run-on past the faces' margins, which the replacement trims
/// at the faces round the vertex) cannot lie on the face; a foot there lands on the domain's
/// edge, far off (0.13 on a turning crease's run-on), and says nothing of the edge kept.
/// Sampled, as the stations are (`Owed::CreaseStations`); a sample whose foot is not found
/// is no finite distance off.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a gap read, and the
/// inversions' own.
// perf: 2 x 7 inversions for each gap beside a cut, once per meet (PF3961 fix round): +1% to
// +13% of the shell op on the ridge lofts (research 88, "PF3961 fix round").
fn off_offsets(
    [sa, sb]: [&Surface; 2],
    c: &scx_nurbs::NurbsCurve<3>,
    stations: &[Laid],
    cuts: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, OffsetError> {
    use scx_num::vector2d::Point2;
    let mut worst = 0.0_f64;
    for w in stations.windows(2) {
        let [(t0, _, u0), (t1, _, u1)] = w else {
            continue;
        };
        let on = |uv: &Option<[f64; 4]>| {
            uv.is_none_or(|x| on_domain(sa, x[0], x[1]) && on_domain(sb, x[2], x[3]))
        };
        if !(on(u0) && on(u1)) {
            continue;
        }
        // only the gaps beside a cut: elsewhere the odd stations read the spans' middles
        if !cuts.iter().any(|c| c == t0 || c == t1) {
            continue;
        }
        let m = NEAR_CUT_SAMPLES;
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        for k in 1..m {
            let t = t0 + (t1 - t0) * (k as f64) / (m as f64);
            let uv = if 2 * k < m { u0.or(*u1) } else { u1.or(*u0) };
            let Ok(q) = c.point(t, Approach::Above) else {
                return Ok(f64::INFINITY);
            };
            let p = Point3::new(q[0], q[1], q[2]);
            let nears = [
                uv.map(|x| Point2::new(x[0], x[1])),
                uv.map(|x| Point2::new(x[2], x[3])),
            ];
            for (s, near) in [sa, sb].into_iter().zip(nears) {
                let d = inverted(s.invert(p, near, None, budget, stop))?
                    .map_or(f64::INFINITY, |i| i.foot().distance);
                worst = worst.max(d);
            }
        }
    }
    Ok(worst)
}

/// One unit of work, asked for before it is done, and the stop.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

/// An inversion's result, `None` where its search failed inside.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], its own: neither says anything of
/// where the foot is.
pub(crate) fn inverted(
    r: Result<scx_surface::Inversion<scx_num::vector2d::Point2>, scx_surface::SurfaceError>,
) -> Result<Option<scx_surface::Inversion<scx_num::vector2d::Point2>>, OffsetError> {
    match r {
        Ok(i) => Ok(Some(i)),
        Err(scx_surface::SurfaceError::Stopped) => Err(OffsetError::Stopped),
        Err(scx_surface::SurfaceError::Exhausted(_)) => Err(OffsetError::Exhausted),
        Err(_) => Ok(None),
    }
}

/// How many parts [`off_offsets`] reads a gap beside a cut in: a sampling density, not a
/// tolerance (the read is sampled either way, `Owed::CreaseStations`). Eight read the
/// ridge's outward bend at 1.037e-5 of the 1.057e-5 read at 512 a gap (the record adds the
/// nets' gap, 5e-6, on top), at +1% to +13% of the shell op where `steps` a gap cost up to
/// 2.1 times.
const NEAR_CUT_SAMPLES: usize = 8;

/// Whether `(u, v)` lies in the domain of `s` (a periodic or open direction holds every
/// parameter) ([`off_offsets`]).
fn on_domain(s: &Surface, u: f64, v: f64) -> bool {
    let holds = |d: ParamDomain, x: f64| match d {
        ParamDomain::Bounded(e) => e.min() <= x && x <= e.max(),
        ParamDomain::AtLeast { from, .. } => from <= x,
        ParamDomain::AtMost { to, .. } => x <= to,
        _ => true,
    };
    let d = s.domain();
    holds(d.u, u) && holds(d.v, v)
}

/// How far the parameter of `l`, a line in the parameters of `s`, runs from `t` the way `sign`
/// says before it leaves the domain of `s`.
fn line_room(l: &Line2, t: f64, sign: f64, s: &Surface) -> f64 {
    let room = |d: ParamDomain, x: f64, w: f64| {
        let left = match d {
            ParamDomain::Bounded(e) if w > 0.0 => e.max() - x,
            ParamDomain::Bounded(e) if w < 0.0 => x - e.min(),
            ParamDomain::AtLeast { from, .. } if w < 0.0 => x - from,
            ParamDomain::AtMost { to, .. } if w > 0.0 => to - x,
            _ => return f64::INFINITY,
        };
        left.max(0.0) / w.abs()
    };
    let (d, p, w) = (s.domain(), l.point(t), l.direction());
    room(d.u, p.x, w.x * sign).min(room(d.v, p.y, w.y * sign))
}

/// The cubic interpolated through the even stations of `points` (its ends included), and its
/// largest deviation from the odd ones between them ([`station_meet_from`],
/// [`smooth_piece`]); a station it cannot be read at is no finite distance from it. `None`
/// where the fit is refused.
fn cubic_through(points: &[(f64, Point3)]) -> Option<(scx_nurbs::NurbsCurve<3>, f64)> {
    let fit: Vec<[f64; 3]> = points
        .iter()
        .step_by(2)
        .map(|(_, p)| [p.x, p.y, p.z])
        .collect();
    let ts: Vec<f64> = points.iter().step_by(2).map(|(t, _)| *t).collect();
    let fixed = scx_nurbs::fit::End::Point;
    let degree = 3.min(fit.len().checked_sub(1)?);
    let spline = scx_nurbs::fit::interpolate(&fit, &ts, degree, &fixed, &fixed).ok()?;
    let c = spline.into_curve().ok()?;
    let dev = points
        .iter()
        .skip(1)
        .step_by(2)
        .map(|(t, p)| {
            c.point(*t, Approach::Above).map_or(f64::INFINITY, |q| {
                (Point3::new(q[0], q[1], q[2]) - *p).length()
            })
        })
        .fold(0.0_f64, f64::max);
    Some((c, dev))
}

/// A screen, not a proof: whether a crease's meet `c`, run on past the ends of the source crease,
/// is seen to come to the supporting plane of each flat face round either end (`ends`: moved,
/// those at the crease's start and those at its end) at a point on both walls' offsets
/// `[sa, sb]`. The plane is looked for between the run's two ends (not between the crease's
/// middle and one of them: on a low loft with a thick wall the moved crease may come to a face
/// before its middle): an end that lies in the plane is such a point, else ends strictly on
/// either side of it bracket one. That is one point at most: where the run crosses the plane more
/// than once, nothing says it is the corner's, and nothing here says it lies in the face.
///
/// A run-on reached by halved steps ([`Walk::to`]) may stop short of such a face (a square of 20
/// lofted 8 up to a circle of radius 5, open at both ends, 2 in: the walls part .22 under the
/// circle's plane), or come to it past where the walls are continued to (the same 20 up, 2.5 in,
/// 1.07 off one): the corner there is not found, and not before the walls are fitted. `by` is how
/// far off the walls and the plane the point may stand: the fit's own error while its stations
/// are still doubled.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a point read, and the
/// inversions' own.
fn meets_flats(
    c: &Curve,
    [sa, sb]: [&Surface; 2],
    ends: &[Vec<&Plane>; 2],
    by: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let ParamDomain::Bounded(run) = c.domain() else {
        return Ok(false);
    };
    for flat in ends.iter().flatten() {
        let (o, n) = (flat.frame().origin(), flat.frame().z().as_vec());
        // a point of the run and its height over the plane
        let read = |t: f64, budget: &mut Budget| {
            pay(budget, stop)?;
            let p = c.point(t);
            Ok((p, (p - o).dot(n)))
        };
        let on_walls = |p: Point3, budget: &mut Budget| {
            for s in [sa, sb] {
                let foot = inverted(s.invert(p, None, None, budget, stop))?;
                if foot.is_none_or(|i| i.foot().distance > by) {
                    return Ok(false);
                }
            }
            Ok(true)
        };
        let (mut lo, mut hi) = (run.min(), run.max());
        let (mut low, mut high) = (read(lo, budget)?, read(hi, budget)?);
        if low.1 == 0.0 || high.1 == 0.0 {
            let mut met = false;
            for (p, _) in [low, high].into_iter().filter(|(_, h)| *h == 0.0) {
                met = met || on_walls(p, budget)?;
            }
            if met {
                continue;
            }
            return Ok(false);
        }
        // strictly one on each side (and neither unreadable)
        if !((low.1 < 0.0 && high.1 > 0.0) || (low.1 > 0.0 && high.1 < 0.0)) {
            return Ok(false);
        }
        loop {
            let t = f64::midpoint(lo, hi);
            if t <= lo || t >= hi {
                break;
            }
            let mid = read(t, budget)?;
            if mid.1 == 0.0 {
                (low, high) = (mid, mid);
                break;
            }
            if (mid.1 > 0.0) == (low.1 > 0.0) {
                (lo, low) = (t, mid);
            } else {
                (hi, high) = (t, mid);
            }
        }
        // the parameters are neighbours: the nearer of the two points, if it is near at all
        let (p, h) = if high.1.abs() < low.1.abs() {
            high
        } else {
            low
        };
        if !(h.abs() <= by && on_walls(p, budget)?) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The flat faces round the vertices of a body, moved, each vertex's collected once and only when
/// it is asked for ([`meets_flats`]).
struct Flats<'a> {
    body: &'a Brep,
    closed: &'a BTreeMap<FaceId, &'a Surface>,
    images: &'a BTreeMap<VertexId, Point3>,
    round: BTreeMap<VertexId, Vec<(FaceId, &'a Plane)>>,
}

impl<'a> Flats<'a> {
    /// Those round `v` other than the `walls`; none where `v` goes to its image.
    ///
    /// # Errors
    ///
    /// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a vertex asked for,
    /// one a use of an edge read to collect its faces and one a face it has.
    fn at(
        &mut self,
        v: VertexId,
        walls: [FaceId; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<&'a Plane>, OffsetError> {
        pay(budget, stop)?;
        let round = match self.round.entry(v) {
            Entry::Occupied(known) => known.into_mut(),
            Entry::Vacant(slot) => {
                let mut flats = BTreeMap::new();
                let vertex = self
                    .body
                    .vertex(v)
                    .filter(|_| !self.images.contains_key(&v));
                for u in vertex
                    .iter()
                    .flat_map(|v| v.edges())
                    .flat_map(scx_brep::Edge::uses)
                {
                    pay(budget, stop)?;
                    let f = u.face();
                    if let Surface::Plane(p) = self
                        .closed
                        .get(&f.id())
                        .copied()
                        .unwrap_or_else(|| f.surface())
                    {
                        flats.insert(f.id(), p);
                    }
                }
                slot.insert(flats.into_iter().collect())
            }
        };
        let mut out = Vec::new();
        for &(f, p) in round.iter() {
            pay(budget, stop)?;
            if !walls.contains(&f) {
                out.push(p);
            }
        }
        Ok(out)
    }
}

/// The creases of `body` the extended join meets by stations (row `PF1511`, [`station_meet`]),
/// decided up front from the geometry: an edge between two faces that move onto a certified
/// net (their exact offsets in `exact`), or one onto a net and one onto a closed form (its own
/// exact offset, in `closed`; row `PF770`), not given already (`given`), whose moves (`alongs`
/// times the faces' natural normals) agree at one end or both, to the zone.
/// - At both ends: where the moves agree all along, the edge is carried, not met
///   ([`smooth_image`]); where they part between the ends it is left to the replacement. The
///   carried image runs on past an end whose vertex does not go to its image by the shorter
///   of the two faces' extension margins, or as far as both are continued there, where the edge
///   runs on along both faces' continued surfaces (rows `PF2722`, `PF12207`).
/// - At one end, the touch end: where its vertex goes to its image (`images`,
///   [`crate::smooth::vertex_images`]: every face there moves alike), the meet ends at that
///   image and the replacement's march meets the crease, the touch end a proved one (row
///   `PF1102`). Else the faces round the vertex may cut the meet past the touch point, and the
///   meet runs on through it: it is solved from that end, exactly at the vertex moved there,
///   back through it and past the other end by the shorter of the two faces' extension margins
///   (`margins`), and the replacement meets it with the faces round those vertices.
///
/// Each crease's curve runs as the old edge does, with its record: its stations' deviation
/// plus `bound`, the nets' gap, owing `Owed::CreaseStations`; a carried edge's
/// ([`smooth_image`]) holds its stations' distance off the faces' new surfaces, `nets`, in
/// place of `bound`.
///
/// # Errors
///
/// [`OffsetError::Unsupported`] ([`crate::OffsetUnsupported::Join`] with
/// [`crate::JoinWhy::Crease`]) where the meet of such a crease does not settle;
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
///
/// `pass` names which of these edges are read (row PF5792, [`Pass`]): before the fits `nets`
/// holds each face's offset as far as it is known (read for no point by the creases met then).
#[allow(clippy::too_many_arguments)]
pub(crate) fn creases(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
    (exact, closed): (&BTreeMap<FaceId, Surface>, &BTreeMap<FaceId, &Surface>),
    (margins, images): (&BTreeMap<FaceId, f64>, &BTreeMap<VertexId, Point3>),
    (nets, pass): (&BTreeMap<FaceId, &Surface>, Pass<'_>),
    given: &BTreeMap<EdgeId, Curve>,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, Met>, OffsetError> {
    let res = body.resolution();
    let (tol, within) = (res.zone().mm(), res.approx().mm());
    let mut out = BTreeMap::new();
    let mut flats = Flats {
        body,
        closed,
        images,
        round: BTreeMap::new(),
    };
    // The edges left to the replacement, by their faces, and the pairs of faces a crease of which
    // is tangent inside it: the section of such a pair's offsets passes through the touch whichever
    // of its creases is asked for, so the pair's other creases are met here too, after the rest.
    let mut left: BTreeMap<[FaceId; 2], Vec<EdgeId>> = BTreeMap::new();
    let mut touched: BTreeSet<[FaceId; 2]> = BTreeSet::new();
    let mut queue: VecDeque<(EdgeId, bool)> = body.edges().map(|e| (e.id(), false)).collect();
    loop {
        if queue.is_empty() {
            creases_beside(&touched, &mut left, &mut queue, budget, stop)?;
        }
        let Some((id, beside)) = queue.pop_front() else {
            break;
        };
        let Some(edge) = body.edge(id) else {
            continue;
        };
        if given.contains_key(&edge.id()) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let uses: Vec<_> = edge.uses().collect();
        let [ua, ub] = uses[..] else {
            continue;
        };
        let (fa, fb) = (ua.face().id(), ub.face().id());
        if fa == fb {
            continue;
        }
        // at least one face on a net: two closed forms meet in closed form
        if !(exact.contains_key(&fa) || exact.contains_key(&fb)) {
            continue;
        }
        let offset = |f: FaceId| exact.get(&f).or_else(|| closed.get(&f).copied());
        // each face's surface continued as far as its offset is: an exact offset's base (the
        // face's surface grown by its extension margin), a closed form's own surface
        let base_of = |f: FaceId| match exact.get(&f) {
            Some(Surface::Procedural(p)) => match p.definition() {
                scx_surface::Definition::Offset(o) => Some(o.base()),
                _ => None,
            },
            Some(_) => None,
            None => body.face(f).map(scx_brep::Face::surface),
        };
        let (Some(xa), Some(xb), Some(&da), Some(&db), Some(&na), Some(&nb)) = (
            offset(fa),
            offset(fb),
            alongs.get(&fa),
            alongs.get(&fb),
            nets.get(&fa),
            nets.get(&fb),
        ) else {
            continue;
        };
        let (UseGeom::Pcurve { curve: pa, .. }, UseGeom::Pcurve { curve: pb, .. }) =
            (ua.geom(), ub.geom())
        else {
            continue;
        };
        let (oa, ob) = (ua.face().surface(), ub.face().surface());
        // each face's move at the parameter `t` of the edge, from inside the edge
        let moves = |t: f64, side: Approach| -> Option<(Vec3, Vec3)> {
            let na = oa.normal(pa.point(t), [side; 2])?.as_vec() * da;
            let nb = ob.normal(pb.point(t), [side; 2])?.as_vec() * db;
            Some((na, nb))
        };
        let (lo, hi) = (interval.min(), interval.max());
        let at_lo = moves(lo, Approach::Above);
        let at_hi = moves(hi, Approach::Below);
        let agreed = |m: Option<(Vec3, Vec3)>| m.filter(|&(a, b)| (a - b).length() <= tol);
        let (agree_lo, agree_hi) = (agreed(at_lo), agreed(at_hi));
        // the moves agree at both ends: where they agree all along the faces are tangent
        // there and their offsets touch along the edge moved, which is not met but carried
        // ([`smooth_image`]), as `crate::smooth::moved_edges` carries a line or circle
        // Faces whose normals are a hair apart at an end, by their fit, are tangent there for
        // every wall, not only for one thin enough that the moves agree (row `PF12044`): two
        // faces asked the same distance, their normals within the pin's tangent sector at nine
        // places of the edge, its ends among them, are carried too. Sampled: nothing here or
        // later proves the angle between those places.
        let by = [da, db];
        let sector =
            |m: Option<(Vec3, Vec3)>| m.is_some_and(|(a, b)| crate::smooth::same_sector(a, b, by));
        let mut carried = agree_lo.is_some() && agree_hi.is_some();
        if !carried && sector(at_lo) && sector(at_hi) {
            carried = true;
            // perf: seven more normals of each face, only where both ends are in the sector
            for k in 1..8 {
                pay(budget, stop)?;
                let t = lo + (hi - lo) * f64::from(k) / 8.0;
                if !sector(moves(t, Approach::Above)) {
                    carried = false;
                    break;
                }
            }
        }
        if let Pass::Early { later, .. } = pass
            && (carried || later.contains(&edge.id()))
        {
            continue;
        }
        let pair = if fa < fb { [fa, fb] } else { [fb, fa] };
        let [va, vb] = edge.ends();
        // the two faces' moves at the crease's touches, carried ([`carried_station`]): moves that
        // agree to the zone have no half-difference to record
        let carry = |t: f64| {
            let (a, b) = agreed(moves(t, Approach::Above))?;
            carried_station(curve.point(t), (a, b), by, tol).map(|(p, _)| p)
        };
        // whether the crease is tangent inside it, or turns tangent at an end without passing
        // through (row `PF11901`): the offsets' section is not traced there
        let through = |budget: &mut Budget| -> Result<bool, OffsetError> {
            if beside {
                return Ok(true);
            }
            let faces = [(oa, pa), (ob, pb)];
            let apart = |t: f64| {
                let side = if t < hi {
                    Approach::Above
                } else {
                    Approach::Below
                };
                moves(t, side).map(|(a, b)| (a - b).length())
            };
            let agree = [agree_lo.is_some(), agree_hi.is_some()];
            tangent_inside(
                (curve, *interval),
                faces,
                by,
                (agree, &apart),
                tol,
                budget,
                stop,
            )
        };
        // the meet of such a crease: from its middle both ways, its tangent stations carried, to
        // the image of an end that has one, round to itself on a ring, else on past the end
        let meet_through = |past: f64, budget: &mut Budget| {
            let image = |v: VertexId, agree: Option<(Vec3, Vec3)>| {
                agree.and_then(|_| images.get(&v).copied())
            };
            let places = [image(va, agree_lo), image(vb, agree_hi)];
            let far = match places {
                [None, None] if va == vb => Far::Round,
                places => Far::Inside(places, past),
            };
            let faces = [(oa, pa), (ob, pb)];
            let crease = (curve, *interval);
            meet_inside(
                crease,
                [xa, xb],
                faces,
                far,
                &carry,
                bound,
                res,
                budget,
                stop,
            )?
            .ok_or_else(|| {
                OffsetError::Unsupported(crate::error::OffsetUnsupported::Join {
                    edge: Some(edge.id()),
                    why: crate::error::JoinWhy::Crease,
                })
            })
        };
        if carried {
            // An end whose vertex does not go to its image is where the faces round it cut
            // the image, which may be past the source edge's end: a wall's moved edge reaches
            // an open face's plane only beyond its moved end where the wall leans over it
            // (row `PF2722`, a loft's tangent corner ruling under its open top). The image
            // runs on past such an end, as a one-ended crease's meet does ([`Far::Past`]),
            // where the edge runs on along both faces' continued surfaces (the joint of two
            // walls tangent along it); the replacement meets it with the faces round the vertex.
            let past = margins
                .get(&fa)
                .copied()
                .unwrap_or(0.0)
                .min(margins.get(&fb).copied().unwrap_or(0.0));
            // Where both uses are straight in `(u, v)` the run-on is the uses' lines run on, on
            // the continued faces, as the pin runs on the edge's UV curve and lifts it to the
            // extended surface (`extend_trim_edges`; row `PF12207`): a wall curved along the edge
            // and continued as itself leaves the edge's end tangent at once.
            let bases = base_of(fa).zip(base_of(fb));
            let lines = pa.as_line().zip(pb.as_line());
            let run_moves = |t: f64, budget: &mut Budget| {
                let Some((ba, bb)) = bases else {
                    return Ok(None);
                };
                if let Some((la, lb)) = lines {
                    let (ua, ub) = (la.point(t), lb.point(t));
                    let (qa, qb) = (ba.point(ua), bb.point(ub));
                    let normals = ba
                        .normal(ua, [Approach::Above; 2])
                        .zip(bb.normal(ub, [Approach::Above; 2]));
                    let at = qa + (qb - qa) * 0.5;
                    return Ok(normals
                        .filter(|_| qa.distance(qb) <= tol)
                        .map(|(na, nb)| (at, (na.as_vec() * da, nb.as_vec() * db))));
                }
                let (end, side) = if t < lo {
                    (lo, Approach::Above)
                } else {
                    (hi, Approach::Below)
                };
                let Some(&d) = curve.jet::<1>(end, side).d.first() else {
                    return Ok(None);
                };
                let p = curve.point(end) + d * (t - end);
                let mv = |s: &Surface, d: f64, budget: &mut Budget| {
                    let i = inverted(s.invert(p, None, None, budget, stop))?;
                    Ok(i.filter(|i| i.foot().distance <= tol)
                        .and_then(|i| s.normal(i.foot().at, [Approach::Above; 2]))
                        .map(|n| n.as_vec() * d))
                };
                let Some(a) = mv(ba, da, budget)? else {
                    return Ok(None);
                };
                Ok(mv(bb, db, budget)?.map(|b| (p, (a, b))))
            };
            // where the two exact offsets cross at the parameter `t` past an end: in the plane
            // across the two uses' lines run on, at the point both faces have there
            let met = |t: f64| -> Option<Point3> {
                let ((la, lb), (ba, bb)) = lines.zip(bases)?;
                let (ua, ub) = (la.point(t), lb.point(t));
                let on = |s: &Surface, l: &Line2, uv: scx_num::vector2d::Point2| {
                    let j = s.jet::<1>(uv, [Approach::Above; 2]);
                    let along = j.get(1, 0)? * l.direction().x + j.get(0, 1)? * l.direction().y;
                    Some((s.point(uv), along))
                };
                let ((qa, along), (qb, too)) = (on(ba, &la, ua)?, on(bb, &lb, ub)?);
                let (at, along) = (qa + (qb - qa) * 0.5, (along + too).normalized()?.as_vec());
                let near = [ua.x, ua.y, ub.x, ub.y];
                station([xa, xb], at, along, near, within).map(|(_, p)| p)
            };
            let cross = |t: f64, budget: &mut Budget| {
                if !(exact.contains_key(&fa) && exact.contains_key(&fb)) {
                    return Ok(None);
                }
                pay(budget, stop)?;
                Ok(met(t))
            };
            // how far past its end the moved edge meets the other faces at `v`, each a plane
            // moved: along its end tangent, from its end moved. A length to try, no bound.
            // perf: one unit a use round the corner
            let needed = |v: VertexId, t: f64, side: Approach, dir: Vec3, budget: &mut Budget| {
                let Some(corner) = body.vertex(v) else {
                    return Ok(None);
                };
                pay(budget, stop)?;
                let Some((a, b)) = moves(t, side) else {
                    return Ok(None);
                };
                let from = curve.point(t) + (a + b) * 0.5;
                let mut far = 0.0_f64;
                for u in corner.edges().flat_map(scx_brep::Edge::fins) {
                    pay(budget, stop)?;
                    if u.face == fa || u.face == fb {
                        continue;
                    }
                    let Some(Surface::Plane(p)) = body.face(u.face).map(scx_brep::Face::surface)
                    else {
                        return Ok(None);
                    };
                    let (n, by) = (p.frame().z().as_vec(), alongs.get(&u.face).copied());
                    let off = (p.frame().origin() - from).dot(n) + by.unwrap_or(0.0);
                    let rate = dir.dot(n);
                    far = far.max(if rate == 0.0 { 0.0 } else { off / rate });
                }
                Ok(Some(far))
            };
            // how far, and whether past the tangent sector on the way, where it is met
            let none = (0.0, false);
            let run_end = |v: VertexId,
                           t: f64,
                           side: Approach,
                           budget: &mut Budget|
             -> Result<(f64, bool), OffsetError> {
                if past <= 0.0 || bases.is_none() || images.contains_key(&v) {
                    return Ok(none);
                }
                let Some(&d) = curve.jet::<1>(t, side).d.first() else {
                    return Ok(none);
                };
                let speed = d.length();
                if speed <= 0.0 {
                    return Ok(none);
                }
                let sign = if side == Approach::Above { -1.0 } else { 1.0 };
                // no farther than both faces are continued: one is continued less far than its
                // margin asks at a side where it comes to its fold sooner (row `PF8954`: a
                // loft that narrows from a circle to a slot, open at the slot)
                let run = lines.zip(bases).map_or(past, |((la, lb), (ba, bb))| {
                    let room = |l: &Line2, s: &Surface| line_room(l, t, sign, s);
                    past.min(room(&la, ba).min(room(&lb, bb)) * speed)
                });
                // decided up front: the run-on lies on both continued faces, which move it
                // alike (to the pin's tangent sector), at its middle and its far end
                let mut parts = false;
                for k in [0.5, 1.0] {
                    let Some((_, (a, b))) = run_moves(t + sign * run * k / speed, budget)? else {
                        return Ok(none);
                    };
                    parts |= !crate::smooth::near_tangent(a, b, tol);
                }
                if !parts {
                    return Ok((run, false));
                }
                // the edge itself is moved to its faces' crossing only for one distance
                if !crate::smooth::one_distance(by) {
                    return Ok(none);
                }
                // Where they turn apart on the way (row `PF12044`: two ruled pieces of one
                // chamfer share a ruling, tangent at its ends, and past the foot their normals
                // part) it is a crease there, where their offsets cross. One of them may fold
                // farther out, so what is tried is what the corner needs by the end's tangent:
                // to the other faces there, where all are planes, and a share past them.
                let Some(need) = needed(v, t, side, d * (sign / speed), budget)? else {
                    return Ok(none);
                };
                let run = run.min(need * (1.0 + NEED_SHARE));
                if run > 0.0 && cross(t + sign * run / speed, budget)?.is_some() {
                    Ok((run, true))
                } else {
                    Ok(none)
                }
            };
            let (back, cross_back) = run_end(va, interval.min(), Approach::Above, budget)?;
            let (ahead, cross_ahead) = run_end(vb, interval.max(), Approach::Below, budget)?;
            let run_on = RunOn {
                back,
                ahead,
                moves: &run_moves,
                cross: [cross_back, cross_ahead].map(|met| met.then_some(&cross as &RunCross<'_>)),
            };
            let breaks = moved_breaks(curve, [(oa, pa), (ob, pb)], *interval, budget, stop)?;
            let image = smooth_image(
                (curve, *interval),
                &breaks,
                (&|t: f64| moves(t, Approach::Above), by),
                (back > 0.0 || ahead > 0.0).then_some(&run_on),
                [xa, xb],
                [na, nb],
                res,
                budget,
                stop,
            )?;
            match image {
                Smooth::Parts => {
                    if through(budget)? {
                        let stations = meet_through(past, budget)?;
                        out.insert(edge.id(), Met::whole(stations));
                        touched.insert(pair);
                    } else {
                        left.entry(pair).or_default().push(edge.id());
                    }
                }
                Smooth::Image(made) => {
                    out.insert(edge.id(), Met::whole(made));
                }
                Smooth::Refused => {
                    return Err(OffsetError::Unsupported(
                        crate::error::OffsetUnsupported::Join {
                            edge: Some(edge.id()),
                            why: crate::error::JoinWhy::Crease,
                        },
                    ));
                }
            }
            continue;
        }
        let past = || {
            margins
                .get(&fa)
                .copied()
                .unwrap_or(0.0)
                .min(margins.get(&fb).copied().unwrap_or(0.0))
        };
        let refused = || {
            OffsetError::Unsupported(crate::error::OffsetUnsupported::Join {
                edge: Some(edge.id()),
                why: crate::error::JoinWhy::Crease,
            })
        };
        // asked only of a run-on reached by halved steps
        let mut reach = |c: &Curve, by: f64, budget: &mut Budget| {
            let [v, w] = edge.ends();
            let ends = [
                flats.at(v, [fa, fb], budget, stop)?,
                flats.at(w, [fa, fb], budget, stop)?,
            ];
            meets_flats(c, [xa, xb], &ends, by, budget, stop)
        };
        // the moves agree at neither end: where the crease turns from concave to convex at one
        // point inside it, proved the only one, the faces are tangent there and their offsets
        // touch; the meet is solved from that point both ways, on past both ends (row PF2468).
        // Where the turn keeps its sign but the faces are tangent along a stretch inside the
        // crease (row PF3961: two patches of a form, creased at both ends and G1 between),
        // the meet starts inside that stretch and runs both ways to the creased ends; its
        // tangent stations are carried (the solve across the crease is singular there).
        if agree_lo.is_none() && agree_hi.is_none() {
            let faces = [(oa, pa), (ob, pb)];
            let ring = va == vb;
            let touch = if beside || ring {
                None
            } else {
                interior_touch((curve, *interval), faces, budget)?
            };
            let breaks = moved_breaks(curve, faces, *interval, budget, stop)?;
            let stretch = if touch.is_some() || beside || ring {
                None
            } else {
                tangent_start(*interval, &breaks, &|t| carry(t).is_some())
            };
            // no one touch proved and none at a break or midway between two (row `PF11901`)
            if touch.is_none() && stretch.is_none() {
                if through(budget)? {
                    let stations = meet_through(past(), budget)?;
                    out.insert(edge.id(), Met::whole(stations));
                    touched.insert(pair);
                } else {
                    left.entry(pair).or_default().push(edge.id());
                }
                continue;
            }
            // the meet's start: the touch moved by the first face, or the stretch's carried
            // station (on both offsets, as the moves agree to the zone there)
            // where both offsets are exact offsets of the faces' own (continued) surfaces, the
            // crease's parameters on them are its pcurves'
            let lines = pa.as_line().zip(pb.as_line());
            let own = |t: f64| {
                let (a, b) = if interval.min() <= t && t <= interval.max() {
                    (pa.point(t), pb.point(t))
                } else {
                    let (la, lb) = lines?;
                    (la.point(t), lb.point(t))
                };
                Some([a.x, a.y, b.x, b.y])
            };
            let own: Option<&Own<'_>> =
                (exact.contains_key(&fa) && exact.contains_key(&fb)).then_some(&own);
            // the meet's joints, for a stretch's: the knots and the crease's ends (its run-ons)
            let mut joints: Vec<f64> = Vec::new();
            let (t0, from, carry): (f64, Point3, Option<&Carry<'_>>) = if let Some(t0) = touch {
                let Some((a, _)) = agreed(moves(t0, Approach::Above)) else {
                    continue;
                };
                (t0, curve.point(t0) + a, None)
            } else {
                joints.extend(breaks.iter().copied().chain([lo, hi]));
                let Some(t0) = stretch else {
                    continue;
                };
                let Some(start) = carry(t0) else {
                    continue;
                };
                (t0, start, Some(&carry))
            };
            let past = past();
            let made = station_meet_from(
                [xa, xb],
                bound,
                (curve, *interval),
                (from, t0, past),
                Far::Past(past),
                &joints,
                (carry.and(own), carry),
                Some(&mut reach),
                res,
                budget,
                stop,
            )?
            .ok_or_else(refused)?;
            out.insert(edge.id(), Met::whole(made));
            touched.insert(pair);
            continue;
        }
        // exactly one end where the moves agree: there the offsets touch, and the meet runs
        // on through that point to the faces round the vertex
        // A touch end whose vertex goes to its image ([`crate::smooth::vertex_images`], row
        // `PF6`: every face there moves alike, so every offset passes through the image) is
        // the end of the meet, met there by the replacement's march as a proved touch end (row
        // `PF1102`). The stations are for a touch end the faces round it cut past the touch
        // point (16806: 0.15 past it), where the meet runs on through the node, which the march
        // does not (#21215 edge 10, the tube's round beside the flare's, touches at an image).
        let touch = if agree_lo.is_some() { va } else { vb };
        if let Pass::Early { later_ends, .. } = pass
            && later_ends.contains(&touch)
        {
            continue;
        }
        if through(budget)? {
            let stations = meet_through(past(), budget)?;
            out.insert(edge.id(), Met::whole(stations));
            touched.insert(pair);
            continue;
        }
        if images.contains_key(&touch) {
            left.entry(pair).or_default().push(edge.id());
            continue;
        }
        let point = |v| body.vertex(v).map(scx_brep::Vertex::point);
        let (Some(pa0), Some(pb0)) = (point(va), point(vb)) else {
            continue;
        };
        let past = past();
        let meet = (curve, *interval);
        // the meet starts at an end where the moves agree: the start, or the end with the
        // crease run the other way (and its meet turned back)
        let made = match (agree_lo, agree_hi) {
            (Some((a, _)), _) => station_meet_from(
                [xa, xb],
                bound,
                meet,
                (pa0 + a, interval.min(), past),
                Far::Past(past),
                &[],
                (None, None),
                Some(&mut reach),
                res,
                budget,
                stop,
            )?,
            (None, Some((b, _))) => {
                let turned = interval.negated();
                let mut reach =
                    |c: &Curve, by: f64, budget: &mut Budget| reach(&c.reversed(), by, budget);
                station_meet_from(
                    [xa, xb],
                    bound,
                    (&curve.reversed(), turned),
                    (pb0 + b, turned.min(), past),
                    Far::Past(past),
                    &[],
                    (None, None),
                    Some(&mut reach),
                    res,
                    budget,
                    stop,
                )?
                .map(|s| Stations {
                    curve: s.curve.reversed(),
                    record: s.record,
                })
            }
            (None, None) => continue,
        };
        let made = made.ok_or_else(refused)?;
        out.insert(
            edge.id(),
            Met {
                stations: made,
                touch: Some(touch),
            },
        );
    }
    Ok(out)
}

/// The derivative of an edge's `(curve, interval)` at its parameter `t`, read from inside the edge:
/// its curve may run on past its end round a corner (the outline of a loft's section, one curve
/// over all its sides; row `PF12506`).
fn edge_tangent((curve, interval): (&Curve, Extent1d), t: f64) -> Option<Vec3> {
    let side = if t < interval.max() {
        Approach::Above
    } else {
        Approach::Below
    };
    curve.jet::<1>(t, side).d.first().copied()
}

/// The one point inside the crease `(curve, interval)` between the faces on `[(surface,
/// pcurve); 2]` where they are tangent (row PF2468): where the crease is concave at one end
/// and convex at the other, its parameter, found up front from the geometry.
///
/// The signed turn `(n_a x n_b) . T` of the faces' normals about the crease's tangent changes
/// sign between the ends, so the normals are parallel at some point inside: bisected to
/// rounding. That it is the only such point is proved by intervals, the crease cut in halves
/// (a refinement by a stated test, not a retry): on each part either the normals' cross
/// product is enclosed away from zero (no touch there), or `k = (N_a x N_b) . e`, `N` the
/// surfaces' unnormalized normals `S_u x S_v` and `e` the tangent at the bisected point, has a
/// derivative enclosed away from zero. The parts of the second kind must be one run, their
/// derivatives of one sign: `k` is monotone over it, so its one zero is the one touch.
///
/// `None` where the turn does not change sign, a surface is not a NURBS surface, a pcurve is
/// not affine (a line, or a NURBS line of two points), or the proof fails before the parts
/// reach rounding.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]: one unit a part.
fn interior_touch(
    (curve, interval): (&Curve, Extent1d),
    faces: [(&Surface, &scx_curve::Curve2); 2],
    budget: &mut Budget,
) -> Result<Option<f64>, OffsetError> {
    use scx_num::interval::Ivl;
    use scx_nurbs_surface::About;
    let side = [Approach::Above; 2];
    // the signed turn at `t`, read on the faces' surfaces
    let turn = |t: f64| -> Option<f64> {
        let [na, nb] = faces.map(|(s, pc)| s.normal(pc.point(t), side).map(UnitVec3::as_vec));
        Some(na?.cross(nb?).dot(edge_tangent((curve, interval), t)?))
    };
    let (mut lo, mut hi) = (interval.min(), interval.max());
    let (Some(at_lo), Some(at_hi)) = (turn(lo), turn(hi)) else {
        return Ok(None);
    };
    if at_lo * at_hi >= 0.0 || (at_lo * at_hi).is_nan() {
        return Ok(None);
    }
    loop {
        let mid = 0.5 * (lo + hi);
        if !(lo < mid && mid < hi) {
            break;
        }
        let Some(m) = turn(mid) else {
            return Ok(None);
        };
        if m == 0.0 {
            (lo, hi) = (mid, mid);
            break;
        }
        if (m < 0.0) == (at_lo < 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t0 = 0.5 * (lo + hi);
    let Some(e) = curve
        .jet::<1>(t0, Approach::Above)
        .d
        .first()
        .and_then(|d| d.normalized())
    else {
        return Ok(None);
    };
    let e = [e.x, e.y, e.z].map(Ivl::from);
    // each face's surface and its pcurve as `p + v t`, in intervals
    let mut affine = Vec::with_capacity(2);
    for (s, pc) in faces {
        let Surface::Nurbs(net) = s else {
            return Ok(None);
        };
        let (p, v) = match pc {
            scx_curve::Curve2::Line(l) => {
                let (o, d) = (l.origin(), l.direction());
                (
                    [Ivl::from(o.x), Ivl::from(o.y)],
                    [Ivl::from(d.x), Ivl::from(d.y)],
                )
            }
            scx_curve::Curve2::Nurbs(n)
                if n.degree() == 1 && n.points().len() == 2 && n.weights().is_none() =>
            {
                let (k0, k1) = (n.domain().min(), n.domain().max());
                let [[ax, ay], [bx, by]] = *n.points() else {
                    return Ok(None);
                };
                let span = Ivl::from(k1) - Ivl::from(k0);
                let ends = [(ax, bx), (ay, by)];
                let v = ends.map(|(a, b)| (Ivl::from(b) - Ivl::from(a)) / span);
                let [vx, vy] = v;
                let p = [(ends[0].0, vx), (ends[1].0, vy)]
                    .map(|(a, v)| Ivl::from(a) - v * Ivl::from(k0));
                (p, v)
            }
            _ => return Ok(None),
        };
        affine.push((net, p, v));
    }
    let cross = |a: [Ivl; 3], b: [Ivl; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let add = |a: [Ivl; 3], b: [Ivl; 3]| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let scale = |a: [Ivl; 3], k: Ivl| [a[0] * k, a[1] * k, a[2] * k];
    let zero_in = |x: Ivl| x.lo <= 0.0 && 0.0 <= x.hi;
    // each surface's unnormalized normal over the part `t`, and its derivative along the crease
    let normals = |t: Ivl| -> Option<[([Ivl; 3], [Ivl; 3]); 2]> {
        let mut out = [([Ivl::from(0.0); 3], [Ivl::from(0.0); 3]); 2];
        for (slot, (net, p, v)) in out.iter_mut().zip(&affine) {
            // the pcurve lies on the face, inside its surface's domain: the rounding outward of
            // its enclosure is cut back there
            let on = |axis: scx_nurbs_surface::ParamAxis, x: Ivl| match net.param_domain(axis) {
                ParamDomain::Bounded(d) => Ivl::new(x.lo.max(d.min()), x.hi.min(d.max())),
                _ => x,
            };
            let uv = [
                on(scx_nurbs_surface::ParamAxis::U, p[0] + v[0] * t),
                on(scx_nurbs_surface::ParamAxis::V, p[1] + v[1] * t),
            ];
            let j = net.partials_over::<2>(uv, 0, About::Middle).ok()?;
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
            let du = add(scale(suu, v[0]), scale(suv, v[1]));
            let dv = add(scale(suv, v[0]), scale(svv, v[1]));
            *slot = (cross(su, sv), add(cross(du, sv), cross(su, dv)));
        }
        Some(out)
    };
    // the parts where `k` is monotone, with the sign of its derivative
    let mut monotone: Vec<(f64, f64, bool)> = Vec::new();
    let mut parts = vec![(interval.min(), interval.max())];
    while let Some((a, b)) = parts.pop() {
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        let Some([(na, da), (nb, db)]) = normals(Ivl::new(a, b)) else {
            return Ok(None);
        };
        if !cross(na, nb).into_iter().all(zero_in) {
            continue;
        }
        let dk = dot(add(cross(da, nb), cross(na, db)), e);
        if !zero_in(dk) {
            monotone.push((a, b, dk.lo > 0.0));
            continue;
        }
        let mid = 0.5 * (a + b);
        if !(a < mid && mid < b) {
            return Ok(None);
        }
        parts.push((a, mid));
        parts.push((mid, b));
    }
    monotone.sort_by(|x, y| x.0.total_cmp(&y.0));
    let one_run = monotone
        .windows(2)
        .all(|w| matches!(w, [x, y] if x.1 == y.0 && x.2 == y.2));
    let holds =
        monotone.first().is_some_and(|f| f.0 <= t0) && monotone.last().is_some_and(|l| t0 <= l.1);
    Ok((one_run && holds).then_some(t0))
}

/// A parameter inside the crease `interval` where its faces are tangent (row `PF3961`), found
/// up front from the geometry: the first of the crease's `breaks` ([`moved_breaks`]: where
/// the faces' surfaces or the pcurves change polynomial) and the middles of the pieces between
/// them, in order along the crease, where `tangent(t)` holds. Two spline patches that a form
/// joins G1 only at its knots (SolidCraft's forms prototype: creased at the ends, the faces'
/// cross derivatives matched at each inner knot) are tangent at those breaks; a stretch where
/// they agree polynomial by polynomial holds a piece's middle. `None` where none is tangent.
fn tangent_start(interval: Extent1d, breaks: &[f64], tangent: &dyn Fn(f64) -> bool) -> Option<f64> {
    let (lo, hi) = (interval.min(), interval.max());
    let cuts: Vec<f64> = core::iter::once(lo)
        .chain(breaks.iter().copied().filter(|&t| lo < t && t < hi))
        .chain([hi])
        .collect();
    cuts.windows(2)
        .flat_map(|w| match *w {
            [a, b] if a < b => [Some(a).filter(|&a| a > lo), Some(0.5 * (a + b))],
            _ => [None, None],
        })
        .flatten()
        .find(|&t| tangent(t))
}

/// Moves the creases `left` of the pairs of faces `touched` to the `queue`, to be met at stations.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] (one unit a crease) and [`OffsetError::Stopped`].
fn creases_beside(
    touched: &BTreeSet<[FaceId; 2]>,
    left: &mut BTreeMap<[FaceId; 2], Vec<EdgeId>>,
    queue: &mut VecDeque<(EdgeId, bool)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    for pair in touched {
        for e in left.remove(pair).into_iter().flatten() {
            pay(budget, stop)?;
            queue.push_back((e, true));
        }
    }
    Ok(())
}

/// Whether the crease `(curve, interval)` is tangent inside it ([`touch_inside`]) or turns tangent
/// without passing through at an end where its faces' moves agree ([`turns_slowly`]; `agree` at its
/// start and its end, `apart` how far the moves part).
///
/// # Errors
///
/// As those two.
fn tangent_inside(
    (curve, interval): (&Curve, Extent1d),
    faces: [(&Surface, &scx_curve::Curve2); 2],
    by: [f64; 2],
    (agree, apart): ([bool; 2], &dyn Fn(f64) -> Option<f64>),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let over = (interval.min(), interval.max());
    for (at, agree) in [over.0, over.1].into_iter().zip(agree) {
        if agree && turns_slowly(over, at, apart, tol, budget, stop)? {
            return Ok(true);
        }
    }
    let breaks = moved_breaks(curve, faces, interval, budget, stop)?;
    touch_inside(over, &breaks, faces, by, tol, budget, stop)
}

/// The meet of a crease that is tangent inside it ([`tangent_inside`], row `PF11901`): from its middle
/// both ways to `far`, its tangent stations carried (`carry`). `None` where it does not settle.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
#[allow(clippy::too_many_arguments)]
fn meet_inside(
    (curve, interval): (&Curve, Extent1d),
    offsets: [&Surface; 2],
    faces: [(&Surface, &scx_curve::Curve2); 2],
    far: Far,
    carry: &Carry<'_>,
    bound: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Stations>, OffsetError> {
    let back = match far {
        Far::Inside([None, _], past) => past,
        Far::Inside(..) | Far::At(_) | Far::Past(_) | Far::Round => 0.0,
    };
    let middle = interval.mid();
    let at = curve.point(middle);
    let from = if let Some(p) = carry(middle) {
        p
    } else {
        pay(budget, stop)?;
        let Some(along) = edge_tangent((curve, interval), middle) else {
            return Ok(None);
        };
        let mut foot = |s: &Surface| {
            inverted(s.invert(at, None, None, budget, stop)).map(|i| i.map(|i| i.foot().at))
        };
        let [sa, sb] = offsets;
        let (Some(u), Some(v)) = (foot(sa)?, foot(sb)?) else {
            return Ok(None);
        };
        let near = [u.x, u.y, v.x, v.y];
        let Some((_, p)) = station(offsets, at, along, near, res.approx().mm()) else {
            return Ok(None);
        };
        p
    };
    let mut joints = moved_breaks(curve, faces, interval, budget, stop)?;
    joints.extend([interval.min(), interval.max()]);
    station_meet_from(
        offsets,
        bound,
        (curve, interval),
        (from, middle, back),
        far,
        &joints,
        (None, Some(carry)),
        None,
        res,
        budget,
        stop,
    )
}

/// Whether a crease over `(lo, hi)` is tangent inside it, at points or along stretches anywhere
/// between its `breaks` ([`moved_breaks`]) or at them, however many and whether or not the crease
/// turns from concave to convex there (row `PF11901`): whether the faces' moves (`by` along their
/// natural normals) are proved within the zone `tol` of each other over a piece of it that is
/// not joined to an end by such pieces. A pipe set on a reducer that leans past it on one side
/// only is creased round a whole turn, concave there and convex elsewhere, and tangent at the two
/// points between; where one side of the reducer runs straight on with the pipe it is tangent at
/// one.
///
/// The difference of the moves is enclosed ([`moves_apart`]) on the pieces between the breaks,
/// each halved while it is neither proved past the zone nor within it: a crease with no such
/// point is told by pieces proved apart, most often at once. A piece still undecided after
/// [`PARTING_SPLITS`] halvings (one that holds a point where the moves part by the zone itself)
/// counts as apart.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] (one unit a piece) and [`OffsetError::Stopped`].
fn touch_inside(
    (lo, hi): (f64, f64),
    breaks: &[f64],
    faces: [(&Surface, &scx_curve::Curve2); 2],
    by: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let inner = breaks.iter().copied().filter(|&t| lo < t && t < hi);
    let cuts: Vec<f64> = core::iter::once(lo).chain(inner).chain([hi]).collect();
    // the next piece along the crease on top
    let mut pieces: Vec<(f64, f64, u32)> = cuts
        .windows(2)
        .rev()
        .filter_map(|w| match *w {
            [a, b] if a < b => Some((a, b, 0)),
            _ => None,
        })
        .collect();
    // whether the pieces read last, joined, are within the zone, and whether from `lo` on
    let (mut within, mut from_lo) = (false, true);
    while let Some((a, b, depth)) = pieces.pop() {
        pay(budget, stop)?;
        let m = a + 0.5 * (b - a);
        let apart = moves_apart(faces, by, (a, b)).map(Vec3::norm);
        if apart.is_some_and(|d| d.hi <= tol) {
            within = true;
            continue;
        }
        let split = depth < PARTING_SPLITS && a < m && m < b;
        if split && apart.is_none_or(|d| d.lo <= tol) {
            pieces.push((m, b, depth + 1));
            pieces.push((a, m, depth + 1));
            continue;
        }
        if within && !from_lo {
            return Ok(true);
        }
        (within, from_lo) = (false, false);
    }
    Ok(false)
}

/// Whether a crease over `(lo, hi)` whose faces' moves agree at its end `at` turns tangent
/// there without passing through (row `PF11901`): from half way to where the moves part by the
/// zone `tol`, going in from that end, to there, they part by more than `8 / 3` of what they did.
/// Moves that grow from the end in proportion part by twice, and those that grow with the square
/// by four times. The faces' offsets then touch along more than the point to the zone (a reducer
/// that runs straight on with its pipe along one line, the crease cut on that line), and no
/// march tells their branches apart there; a crease that passes through meets its offsets at an
/// angle that grows from the end.
///
/// The place is found by doubling from `2^-26` ([`PARTING_SPLITS`]) of the crease, read at
/// points: a choice of route and no proof.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] (one unit a place) and [`OffsetError::Stopped`].
fn turns_slowly(
    (lo, hi): (f64, f64),
    at: f64,
    apart: &dyn Fn(f64) -> Option<f64>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let way = if at > lo { lo - hi } else { hi - lo };
    let mut half = None;
    for k in (0..=PARTING_SPLITS).rev() {
        pay(budget, stop)?;
        let Some(d) = apart((at + way * scx_num::fmath::powi(0.5, k.cast_signed())).clamp(lo, hi))
        else {
            return Ok(false);
        };
        if d > tol {
            return Ok(half.is_some_and(|half: f64| 8.0 * half < 3.0 * d));
        }
        half = Some(d);
    }
    Ok(false)
}

/// How far, as a share of what the corner past it needs by its end tangent, a run-on where its
/// faces' offsets cross goes past that ([`creases`], row `PF12044`): the crossing bends off the
/// tangent. A trial's length, not a tolerance and no proof: a crossing may bend back before the
/// other face or meet it more than once. The edge still has to find its end on it, or is refused.
const NEED_SHARE: f64 = 1.0 / 32.0;

/// How far a smooth edge's image runs on past each end of its source edge ([`smooth_image`],
/// row `PF2722`): `back` past its start and `ahead` past its end, in model length at the
/// source's speed there. `moves(t)` is the run-on's point at the parameter `t` past an end and
/// each face's move there, read on the face's surface continued there (the base its exact offset
/// is made on): on the uses' own lines run on where both are straight in `(u, v)` (row
/// `PF12207`), else on the source's end tangent; `None` where the point is not on both,
/// a spent budget and a stop as such. `cross(t)` is given past the start, and past the end, where
/// the faces turn apart there by more than a tangent edge's do (row `PF12044`): the run-on is then
/// where their offsets cross beside that point, but for the stretch by the edge's end where they
/// still move alike to the zone.
struct RunOn<'a> {
    back: f64,
    ahead: f64,
    moves: &'a RunMoves<'a>,
    cross: [Option<&'a RunCross<'a>>; 2],
}

/// Where the two exact offsets cross at a parameter of the edge past its end ([`RunOn::cross`]).
type RunCross<'a> = dyn Fn(f64, &mut Budget) -> Result<Option<Point3>, OffsetError> + 'a;

/// The two faces' moves at a parameter of their edge ([`smooth_image`]).
type EdgeMoves<'a> = dyn Fn(f64) -> Option<(Vec3, Vec3)> + 'a;

/// A run-on's point and the two faces' moves there ([`RunOn::moves`]).
type RunMoves<'a> = dyn Fn(f64, &mut Budget) -> Result<Option<RunPoint>, OffsetError> + 'a;

/// A point of a run-on, and the two faces' moves there.
type RunPoint = (Point3, (Vec3, Vec3));

/// What [`smooth_image`] makes of an edge whose faces' moves agree at both ends.
enum Smooth {
    /// The moves part between the ends: no smooth edge (left to the replacement's meet).
    Parts,
    /// The edge moved, a cubic through its stations, with its record.
    Image(Stations),
    /// The cubic does not come within the approximation tolerance of the stations.
    Refused,
}

/// A smooth edge `(curve, interval)` between two faces on certified nets, or one on a net and
/// one on a closed form, moved by the offset (row `PF770`, #24797's chamfer pieces on the
/// rounded edge, two nets tangent along a ruling). `moves(t)` is each face's move at the
/// edge's parameter `t` (its distance times its natural normal there); where they agree to the
/// zone at every station, the faces are tangent along the edge, their exact offsets `[sa, sb]`
/// touch along `curve(t) + move(t)`, and a meet of the two would be a touch the general
/// method cannot trace. The pin carries such an edge as a tangent sector (`EdgeuseOffset`,
/// the edge moved, never met), as [`crate::smooth::moved_edges`] does where the moved edge is
/// a line or a circle; here it is a cubic interpolated through the moved stations, one piece
/// for the edge and one for each run-on past its ends ([`RunOn`]), joined C0 at the source
/// edge's ends (row `PF2950`: the continued faces may move the run-on with a slope jump
/// there). In each piece the stations double until the moved edge at each span's middle lies within the approximation
/// tolerance of the cubic (a refinement by that stated bound, as [`station_meet`]'s, not a
/// retry: it stops, refused, where a doubling no longer lowers the deviation). Between
/// stations the cubic is sampled: recorded `Owed::CreaseStations` (the same proof owed as a
/// crease's stations: that the cubic lies within its record of both faces between them) with
/// its largest deviation plus the largest distance of a station off the faces' new surfaces
/// `[na, nb]` (their nets, measured at the station, not the nets' fit aim: row PF3232). Each
/// station is checked on both exact offsets `[sa, sb]` to the approximation tolerance.
///
/// **Near-tangent** (row `PF2455`). The moves may part between the ends by more than the zone yet
/// stay within the pin's tangent sector ([`crate::smooth::near_tangent`], half a degree): a round
/// stored as its NURBS form alone (a STEP input, or a pin record's form) is tangent to its walls
/// only to its fit, its normal off theirs by about `1e-5` rad. The pin takes such an edge as a
/// tangent sector too and carries it (`EdgeuseOffset`). The station is then where the moved tangent
/// planes cross, for faces moved by one distance (`by`, row `PF12044`), else the mean of the two
/// moves, `h` (half their difference) from each exact offset ([`carried_station`]): either is
/// checked on both to the approximation tolerance plus `h`. Its distance off the nets is measured
/// as any station's (row PF3232: where the offsets part across the edge and are grown to meet
/// there, [`gaps`], the station lies on both, and `h`, half the gap, would let the trims' fit lie
/// that far off them). Moves past the sector part, as before.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a station.
/// [`OffsetDefect::NotFinite`] where the cubic deviates by no finite distance (PF1549).
#[allow(clippy::too_many_arguments)]
fn smooth_image(
    (curve, interval): (&Curve, Extent1d),
    breaks: &[f64],
    (moves, by): (&EdgeMoves<'_>, [f64; 2]),
    run_on: Option<&RunOn<'_>>,
    [sa, sb]: [&Surface; 2],
    [na, nb]: [&Surface; 2],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Smooth, OffsetError> {
    let tol = res.zone().mm();
    let within = res.approx().mm();
    let (lo, hi) = (interval.min(), interval.max());
    // the source edge run on past its ends (row `PF2722`), and the parameters the stations span
    let ends = run_on.and_then(|r| {
        let lo_d = *curve.jet::<1>(lo, Approach::Above).d.first()?;
        let hi_d = *curve.jet::<1>(hi, Approach::Below).d.first()?;
        let (ls, hs) = (lo_d.length(), hi_d.length());
        (ls > 0.0 && hs > 0.0).then(|| (r, lo - r.back / ls, hi + r.ahead / hs))
    });
    let (first_t, last_t) = ends.map_or((lo, hi), |(_, a, b)| (a, b));
    // the edge moved at `t`, where both faces move it alike (to the zone: no allowance) or
    // within the pin's tangent sector (half the moves' difference allowed and recorded)
    let moved = |t: f64, budget: &mut Budget| -> Result<Option<(Point3, f64)>, OffsetError> {
        let past = match ends {
            Some((r, ..)) if t < lo => Some((r, r.cross[0])),
            Some((r, ..)) if t > hi => Some((r, r.cross[1])),
            _ => None,
        };
        let moved = match past {
            Some((r, cross)) => {
                let moved = (r.moves)(t, budget)?;
                if let (Some((_, (a, b))), Some(cross)) = (moved, cross)
                    && (a - b).length() > tol
                {
                    return Ok(cross(t, budget)?.map(|p| (p, 0.0)));
                }
                moved
            }
            None => moves(t).map(|m| (curve.point(t), m)),
        };
        Ok(moved.and_then(|(at, m)| carried_station(at, m, by, tol)))
    };
    // a station's distance off the two faces' new surfaces `[na, nb]`, the farther foot's
    // (each foot a point of its surface, so a bound on the station's distance from it),
    // where it lies on both exact offsets within the approximation tolerance plus its
    // half-difference
    // perf: two more inversions a station, onto the faces' nets (row PF3232)
    let on = |p: Point3, half: f64, budget: &mut Budget| -> Result<Option<f64>, OffsetError> {
        for s in [sa, sb] {
            let i = inverted(s.invert(p, None, None, budget, stop))?;
            // a foot not found, or one too far: not on that offset
            if !i.is_some_and(|i| i.foot().distance <= within + half) {
                return Ok(None);
            }
        }
        let mut off = 0.0_f64;
        for s in [na, nb] {
            let Some(i) = inverted(s.invert(p, None, None, budget, stop))? else {
                return Ok(None);
            };
            off = off.max(i.foot().distance);
        }
        Ok(Some(off))
    };
    // the stations' parameters in pieces (row `PF2950`): the run-on before the source edge,
    // the edge cut at its `breaks`, the run-on after it. The moved run-on meets the moved
    // edge with a slope jump where the faces' continuation is only G1 to them (the Ruled
    // continuation), and the moved edge's curvature jumps where the faces are only C2 (their
    // normals C1); one cubic through uniform stations across such a junction converges as
    // the square of the spacing or not at all and stalls short of the tolerance. Each piece
    // is fitted on its own and the pieces are joined C0, a knot of the cubic's degree at
    // each junction.
    let cuts: Vec<f64> = core::iter::once(first_t)
        .chain(core::iter::once(lo).filter(|&lo| first_t < lo))
        .chain(breaks.iter().copied().filter(|&t| lo < t && t < hi))
        .chain([hi])
        .chain(core::iter::once(last_t).filter(|&last| hi < last))
        .collect();
    let cuts: Vec<f64> = cuts.windows(2).fold(
        cuts.first().copied().into_iter().collect(),
        |mut v: Vec<f64>, w| {
            if let [a, b] = *w
                && a < b
            {
                v.push(b);
            }
            v
        },
    );
    // a piece no wider than Test 15's zone is merged into its neighbour (`collapse_poles`,
    // row PF3905): its ends and middle moved all within the zone of its start
    // perf: one more station a piece whose ends lie within the zone; the cuts' stations are
    // read once here and reused by the pieces' fits at every doubling (fewer than before)
    let last = cuts.len().saturating_sub(1);
    let at_cut = (cuts.iter().map(|&t| moved(t, budget)))
        .collect::<Result<Vec<Option<(Point3, f64)>>, OffsetError>>()?;
    let mut failed = None;
    let ends = collapse_poles((1..=last).collect(), |from, to| {
        let (Some(&a), Some(&b), Some(&Some((p, _))), Some(&Some((q, _)))) = (
            cuts.get(from),
            cuts.get(to),
            at_cut.get(from),
            at_cut.get(to),
        ) else {
            return false;
        };
        if failed.is_some() || q.distance(p) >= INNER_POLE_ZONE {
            return false;
        }
        match moved(0.5 * (a + b), budget) {
            Ok(m) => m.is_some_and(|(m, _)| m.distance(p) < INNER_POLE_ZONE),
            Err(e) => {
                failed = Some(e);
                false
            }
        }
    });
    if let Some(e) = failed {
        return Err(e);
    }
    let pieces = core::iter::once(0)
        .chain(ends)
        .collect::<Vec<usize>>()
        .windows(2)
        .filter_map(|w| match *w {
            [i, j] => Some((cuts.get(i).copied()?, cuts.get(j).copied()?)),
            _ => None,
        })
        .collect::<Vec<_>>();
    // the pieces' end stations are the cuts' (each piece's fit reads its ends at every
    // doubling): read from `at_cut`, not moved again
    let moved_at = |t: f64, budget: &mut Budget| match cuts.binary_search_by(|c| c.total_cmp(&t)) {
        Ok(i) => Ok(at_cut.get(i).copied().flatten()),
        Err(_) => moved(t, budget),
    };
    let mut curve: Option<scx_nurbs::NurbsCurve<3>> = None;
    let (mut dev, mut off, mut joint) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (a, b) in pieces {
        let piece = match smooth_piece((a, b), &moved_at, Some(&on), within, budget, stop)? {
            Piece::Fitted(piece) => piece,
            Piece::Parts => return Ok(Smooth::Parts),
            Piece::Refused => return Ok(Smooth::Refused),
        };
        dev = dev.max(piece.dev);
        off = off.max(piece.off);
        curve = Some(match curve {
            None => piece.curve,
            // the pieces share their junction's station (both read `moved` at the same
            // parameter), and each cubic meets it to its solve's rounding: the joint is their
            // ends' midpoint, half their distance from each, added to the record. Asked within the
            // approximation tolerance and not the distance itself, which `joined` rounds another
            // way (row PF7836: one unit in the last place past it, a whole edge refused)
            Some(c) => {
                let gap = match (c.points().last(), piece.curve.points().first()) {
                    (Some(p), Some(q)) => {
                        Point3::new(p[0], p[1], p[2]).distance(Point3::new(q[0], q[1], q[2]))
                    }
                    _ => f64::INFINITY,
                };
                joint = joint.max(0.5 * gap);
                match c.joined(&piece.curve, within) {
                    Ok(c) => c,
                    Err(_) => return Ok(Smooth::Refused),
                }
            }
        });
    }
    let Some(c) = curve else {
        return Ok(Smooth::Refused);
    };
    let record = sampled_record(dev + joint + off, Owed::CreaseStations)?;
    Ok(Smooth::Image(Stations {
        curve: Curve::Nurbs(Arc::new(c)),
        record,
    }))
}

/// The parameters strictly inside `interval` where the source edge `curve` moved by its
/// faces may fail to be three times differentiable, sorted (row `PF2950`): the curve's own
/// knots, each pcurve's knots, and where a straight pcurve (a line, or a NURBS line of one
/// span) crosses a knot line of its face's NURBS surface inside the surface's domain. Where a
/// face's surface is only C2 its normal is only C1, and the moved edge's curvature jumps. A
/// curved pcurve's crossings are not found: its fit converges more slowly across them and may
/// refuse, as before.
///
/// Every knot walked is paid for before it is read, those that are no break too, and the stop
/// asked each [`KNOTS_A_READ`] of them.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn moved_breaks(
    curve: &Curve,
    faces: [(&Surface, &scx_curve::Curve2); 2],
    interval: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, OffsetError> {
    use scx_curve::Curve2;
    use scx_nurbs_surface::ParamAxis;
    let (lo, hi) = (interval.min(), interval.max());
    let mut out: Vec<f64> = Vec::new();
    let mut walk = |knots: &[f64], at: &dyn Fn(f64) -> Option<f64>| {
        for part in knots.chunks(KNOTS_A_READ) {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            budget
                .charge(part.len() as u64)
                .map_err(|_| OffsetError::Exhausted)?;
            out.extend(
                part.iter()
                    .filter_map(|&k| at(k))
                    .filter(|&t| lo < t && t < hi),
            );
        }
        Ok::<(), OffsetError>(())
    };
    if let Curve::Nurbs(n) = curve {
        walk(n.knots(), &Some)?;
    }
    for (surface, pcurve) in faces {
        let straight = match pcurve {
            Curve2::Line(_) => true,
            Curve2::Nurbs(n) => {
                walk(n.knots(), &Some)?;
                n.degree() == 1 && n.points().len() == 2
            }
            _ => false,
        };
        let Surface::Nurbs(net) = surface else {
            continue;
        };
        if !straight {
            continue;
        }
        // a straight pcurve is affine in `t`: its uv at the interval's ends give each knot
        // line's crossing
        let (a, b) = (pcurve.point(lo), pcurve.point(hi));
        for (axis, (x0, x1)) in [(ParamAxis::U, (a.x, b.x)), (ParamAxis::V, (a.y, b.y))] {
            if x0 == x1 {
                continue;
            }
            let knots = net.knots(axis);
            let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
                continue;
            };
            let (k0, k1) = (x0.min(x1), x0.max(x1));
            walk(knots, &|k| {
                (first < k && k < last && k0 < k && k < k1)
                    .then(|| lo + (hi - lo) * (k - x0) / (x1 - x0))
            })?;
        }
    }
    // the sort and the pass over what is kept: at most seven runs, each in order already
    budget
        .charge(out.len() as u64)
        .map_err(|_| OffsetError::Exhausted)?;
    Ok(distinct_breaks(out, (lo, hi)))
}

/// The indices into `cuts` the meet's pieces end at (each joint, and the last cut), with a
/// joint dropped where a piece it bounds would be an inner pole: every one of the piece's
/// stations (`points`, `steps` a piece between cuts) within [`INNER_POLE_ZONE`] of its first,
/// as the pin's trace drops a point bounding such a span (`SurfaceIntersector::
/// collapse_pole_spans`, #30534: the span's interior end first, else its far one, never the
/// meet's ends). Two joints of one meet a rounding of a knot line apart in space (the cabin
/// shell's rear round, row PF3905) would write a span the body check fails
/// ([`ShapeTest::InnerPoles`](scx_curve::ShapeTest)). The merged piece is fitted and
/// recorded as any other (its deviation within the approximation tolerance, else the
/// stations double), as the pin keeps the drop only where `span_keeps_accuracy` passes.
fn pole_free(points: &[(f64, Point3)], cuts: &[f64], joints: &[f64], steps: usize) -> Vec<usize> {
    let last = cuts.len().saturating_sub(1);
    let ends: Vec<usize> = (1..=last)
        .filter(|&j| j == last || cuts.get(j).is_some_and(|c| joints.contains(c)))
        .collect();
    let pole = |from: usize, to: usize| {
        points.get(from * steps..=to * steps).is_some_and(|seg| {
            seg.first()
                .is_some_and(|&(_, p0)| seg.iter().all(|&(_, p)| p.distance(p0) < INNER_POLE_ZONE))
        })
    };
    collapse_poles(ends, pole)
}

/// The piece ends `ends` (indices into the cuts, the last the meet's end, the start 0
/// implied) with an end dropped wherever `pole(from, to)` reads the piece between two of them
/// as an inner pole: the pin's `SurfaceIntersector::collapse_pole_spans` (#30534), the one
/// rule [`scx_curve::collapse_pole_spans`] keeps for every run (a field trace's vertices
/// too). The piece's interior end before it goes first, merging it into the piece before,
/// else (the first piece) its far end, merging it into the piece after; never the start or
/// the last. Every merge is taken: a piece's stations are the meet's own.
fn collapse_poles(ends: Vec<usize>, pole: impl FnMut(usize, usize) -> bool) -> Vec<usize> {
    let mut kept: Vec<usize> = core::iter::once(0).chain(ends).collect();
    scx_curve::collapse_pole_spans(&mut kept, pole, |_, _| true);
    kept.split_off(1)
}

/// `breaks` sorted, each kept only more than [`SAME_BREAK`] of the span inside `(lo, hi)` and
/// past the break kept before it. A crossing is read through a pcurve's affine map, so it may
/// fall a rounding away from the interval's end or another break (the spline prism's round:
/// one unit in the last place below its end), which would leave a piece too short to hold
/// stations; such a break is that end's or that break's junction.
fn distinct_breaks(mut breaks: Vec<f64>, (lo, hi): (f64, f64)) -> Vec<f64> {
    breaks.sort_by(f64::total_cmp);
    let near = SAME_BREAK * (hi - lo);
    let mut kept: Vec<f64> = Vec::with_capacity(breaks.len());
    for t in breaks {
        let after = kept.last().copied().unwrap_or(lo);
        if t - after > near && hi - t > near {
            kept.push(t);
        }
    }
    kept
}

/// The knots [`moved_breaks`] pays for at once.
const KNOTS_A_READ: usize = 64;

/// The points an edge from `lo` to `hi` is read at, in order: its ends, its `breaks` and the
/// middle between each two of them.
pub(crate) fn breaks_and_middles(
    breaks: &[f64],
    (lo, hi): (f64, f64),
) -> impl Iterator<Item = f64> + '_ {
    let mut last = lo;
    core::iter::once(lo).chain(breaks.iter().copied().chain([hi]).flat_map(move |t| {
        let middle = 0.5 * (last + t);
        last = t;
        [middle, t]
    }))
}

/// How close, as a share of the edge's parameter span, two of [`moved_breaks`]' cuts are the
/// same junction: far above a parameter's rounding through a pcurve's map, far below any
/// span of the stations (the doubling stops long before a piece's spacing reaches it).
const SAME_BREAK: f64 = 1e-9;

/// The station of a smooth edge's point `at` moved by its two faces `(a, b)`, asked the
/// distances `by`, with half the moves' difference; `None` past the pin's tangent sector
/// ([`crate::smooth::near_tangent`]), where the moves part. Three cases, apart from each other:
///
/// - The moves agree to the zone `tol`: their mean, and no difference to allow for.
/// - They do not, and the faces are asked one distance: where the moved tangent planes cross
///   ([`planes_cross`], row `PF12044`).
/// - Else, two distances less than the zone apart (row `PF2455`): the mean, which lies off both
///   offsets by up to half the difference recorded. Where those offsets cross is not asked: at a
///   hair of an angle it is far along them, and no station's distance from them tells where.
fn carried_station(
    at: Point3,
    (a, b): (Vec3, Vec3),
    by: [f64; 2],
    tol: f64,
) -> Option<(Point3, f64)> {
    if !crate::smooth::near_tangent(a, b, tol) {
        return None;
    }
    let apart = (a - b).length();
    let mean = at + (a + b) * 0.5;
    if apart <= tol {
        return Some((mean, 0.0));
    }
    let crossed = planes_cross(at, (a, b), by).unwrap_or(mean);
    Some((crossed, 0.5 * apart))
}

/// The point across an edge from `at` that both tangent planes hold, each moved by its face's move
/// `a` or `b`, where the two are one distance along two normals: `(a + b) |a|^2 / (|a|^2 + a.b)`.
/// The mean of the moves lies short of it, by 1.9e-5 of the distance at half a degree. `None` for
/// two distances (`by`), where that sum holds neither plane.
fn planes_cross(at: Point3, (a, b): (Vec3, Vec3), by: [f64; 2]) -> Option<Point3> {
    let sum = a + b;
    // the same in both orders
    let share = (a.dot(a) + b.dot(b)) / sum.dot(sum);
    (crate::smooth::one_distance(by) && share.is_finite()).then(|| at + sum * share)
}

/// The gaps the offsets of a body's faces leave across their smooth edges carried
/// near-tangent (row PF3232): for each edge between two moved faces (`alongs`, each face's
/// distance along its natural normal), one at least of `nets` (a NURBS face whose offset is a
/// net), whose moves agree at both ends ([`creases`]' carried edges, [`smooth_image`]), the
/// width the offsets part by across it ([`parting_gap`]), the widest at any of
/// its stations; edges where they overlap, or part by no more than the zone, are not listed.
///
/// Read from the source faces' normals alone, before any face is offset, at the stations
/// [`smooth_image`] fits on the edge (its run-ons past the ends aside: no gap is read there),
/// so the sides beside a gap are grown once, up front (`crate::join`). Sampled as the margins
/// are (`crate::margin`): it sizes the growth across the gap, nothing else.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]: one unit a station.
pub(crate) fn gaps(
    body: &Brep,
    alongs: &BTreeMap<FaceId, f64>,
    nets: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, f64>, OffsetError> {
    let res = body.resolution();
    let (tol, within) = (res.zone().mm(), res.approx().mm());
    let mut out = BTreeMap::new();
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let uses: Vec<_> = edge.uses().collect();
        let [ua, ub] = uses[..] else {
            continue;
        };
        let (fa, fb) = (ua.face().id(), ub.face().id());
        if fa == fb || !(nets.contains(&fa) || nets.contains(&fb)) {
            continue;
        }
        let (Some(&da), Some(&db)) = (alongs.get(&fa), alongs.get(&fb)) else {
            continue;
        };
        let (UseGeom::Pcurve { curve: pa, .. }, UseGeom::Pcurve { curve: pb, .. }) =
            (ua.geom(), ub.geom())
        else {
            continue;
        };
        let (oa, ob) = (ua.face().surface(), ub.face().surface());
        let moves = |t: f64, side: Approach| -> Option<(Vec3, Vec3)> {
            let na = oa.normal(pa.point(t), [side; 2])?.as_vec() * da;
            let nb = ob.normal(pb.point(t), [side; 2])?.as_vec() * db;
            Some((na, nb))
        };
        let (lo, hi) = (interval.min(), interval.max());
        let agree = |m: Option<(Vec3, Vec3)>| m.is_some_and(|(a, b)| (a - b).length() <= tol);
        if !(agree(moves(lo, Approach::Above)) && agree(moves(hi, Approach::Below))) {
            continue;
        }
        let breaks = moved_breaks(curve, [(oa, pa), (ob, pb)], *interval, budget, stop)?;
        let moved = |t: f64, _: &mut Budget| {
            Ok(moves(t, Approach::Above)
                .and_then(|m| carried_station(curve.point(t), m, [da, db], tol)))
        };
        let cuts: Vec<f64> = core::iter::once(lo)
            .chain(breaks.iter().copied().filter(|&t| lo < t && t < hi))
            .chain([hi])
            .collect();
        // the widest parting at any station of the pieces (the crossing component of the
        // moves' difference may change sign along a near-tangent edge: a refitted round's
        // normals wave about its walls', overlapping in one stretch and parting in the next)
        let parting = |t: f64| {
            parting_gap(
                (curve, *interval),
                (ua.sense(), oa, pa),
                &|t: f64| moves(t, Approach::Above),
                t,
            )
        };
        let mut gap = 0.0_f64;
        for w in cuts.windows(2) {
            let [a, b] = *w else { continue };
            if a >= b {
                continue;
            }
            match smooth_piece((a, b), &moved, None, within, budget, stop)? {
                Piece::Fitted(piece) => {
                    gap = piece.at.iter().map(|&t| parting(t)).fold(gap, f64::max);
                }
                Piece::Parts | Piece::Refused => {
                    gap = 0.0;
                    break;
                }
            }
        }
        // a gap within the zone is a meet: the offsets reach each other to it
        if gap > tol {
            out.insert(edge.id(), gap);
        }
    }
    Ok(out)
}

/// The width of the gap two faces' offsets leave across their smooth edge `(curve, interval)`
/// at its parameter `t` (row PF3232); 0 where the offsets overlap there or `t` lies past the
/// edge. `a` is the face of the use of sense `sense`, on the surface `surface` with pcurve
/// `pcurve`; `moves(t)` is each face's move there, `(w_a, w_b)`.
///
/// Face `a` lies to the left of its use about its natural normal `n` (`crate::margin`), so
/// `i = n x run` points into it, across the edge; face `b` lies on the other side. Offset `a`
/// covers the edge moved by `w_a` and the side `+i` of it, offset `b` the edge moved by `w_b`
/// and the side `-i`: along `i` they leave a gap of `(w_a - w_b) . i` where that is positive
/// (an outward shell of a box's edge, `w_a = d z`, `w_b = -d y`, `i = y`: a gap `d`), and
/// overlap where it is negative (the inward shell of it). The faces' normals agree to the
/// pin's tangent sector, so the width read across `b`'s side is the same to second order.
fn parting_gap(
    (curve, interval): (&Curve, Extent1d),
    (sense, surface, pcurve): (scx_num::frame::Sense, &Surface, &scx_curve::Curve2),
    moves: &dyn Fn(f64) -> Option<(Vec3, Vec3)>,
    t: f64,
) -> f64 {
    if !(interval.min() <= t && t <= interval.max()) {
        return 0.0;
    }
    let (Some((wa, wb)), Some(natural), Some(d)) = (
        moves(t),
        surface.normal(pcurve.point(t), [Approach::Above; 2]),
        edge_tangent((curve, interval), t),
    ) else {
        return 0.0;
    };
    let run = if sense == scx_num::frame::Sense::Forward {
        d
    } else {
        -d
    };
    let Some(into) = natural.as_vec().cross(run).normalized() else {
        return 0.0;
    };
    (wa - wb).dot(into.as_vec()).max(0.0)
}

/// A station's distance off the two nets, `None` where it is off its faces by more than
/// the zone and its half difference ([`smooth_image`]).
type OnNets<'a> = dyn Fn(Point3, f64, &mut Budget) -> Result<Option<f64>, OffsetError> + 'a;

/// The edge moved at `t`, with half the moves' difference there ([`smooth_piece`]).
type Moved<'a> = dyn Fn(f64, &mut Budget) -> Result<Option<(Point3, f64)>, OffsetError> + 'a;

/// One piece of [`smooth_image`]'s fit, over the parameters `(a, b)`.
enum Piece {
    /// A station's moves part: no smooth edge.
    Parts,
    /// The cubic does not come within the approximation tolerance of the stations, or a
    /// station is not on both exact offsets.
    Refused,
    /// The cubic through the piece's stations.
    Fitted(Fitted),
}

/// A piece's cubic ([`Piece::Fitted`]), its largest deviation from the stations between its
/// own, the largest distance of a station off the two faces' new surfaces, and its stations'
/// parameters.
struct Fitted {
    curve: scx_nurbs::NurbsCurve<3>,
    dev: f64,
    off: f64,
    at: Vec<f64>,
}

/// The cubic through the moved stations over `(a, b)`, one piece of [`smooth_image`]: the
/// stations double until the moved edge at each span's middle lies within `within` of the
/// cubic (a refinement by that stated bound, not a retry: it stops, refused, where a doubling
/// no longer lowers the deviation). `moved(t)` is the station at `t` with its half-difference,
/// `on(p, half)` the distance of `p` off the two faces' new surfaces, `None` where it is not
/// on both exact offsets (no `on`: the stations alone, as [`gaps`] reads them before the
/// offsets are made).
fn smooth_piece(
    (a, b): (f64, f64),
    moved: &Moved<'_>,
    on: Option<&OnNets<'_>>,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Piece, OffsetError> {
    let mut n: usize = 2;
    let mut last = f64::INFINITY;
    loop {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        // `2 n` spans: even stations are the fit's, odd ones check its spans
        let steps = 2 * n;
        let mut points: Vec<(f64, Point3)> = Vec::with_capacity(steps + 1);
        let mut halves: Vec<f64> = Vec::with_capacity(steps + 1);
        for k in 0..=steps {
            budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
            // the piece's own ends exactly, so neighbouring pieces share their junction
            let t = if k == steps {
                b
            } else {
                a + (b - a) * (k as f64) / (steps as f64)
            };
            let Some((p, half)) = moved(t, budget)? else {
                return Ok(Piece::Parts);
            };
            points.push((t, p));
            halves.push(half);
        }
        let Some((c, dev)) = cubic_through(&points) else {
            return Ok(Piece::Refused);
        };
        if dev <= within {
            let mut off = 0.0_f64;
            if let Some(on) = on {
                for (&(_, p), &half) in points.iter().zip(&halves) {
                    let Some(d) = on(p, half, budget)? else {
                        return Ok(Piece::Refused);
                    };
                    off = off.max(d);
                }
            }
            return Ok(Piece::Fitted(Fitted {
                curve: c,
                dev,
                off,
                at: points.iter().map(|&(t, _)| t).collect(),
            }));
        }
        if dev >= last {
            return Ok(Piece::Refused);
        }
        last = dev;
        n *= 2;
    }
}

/// The rounds moved in place: each one's exact offset and the part of it its net was fitted over.
pub(crate) type MovedRounds = BTreeMap<FaceId, (Surface, scx_num::extent2d::Extent2d)>;

/// The mitres of `body`'s rounds moved in place (their exact offsets in `rounds`), each solved
/// on the exact offsets ([`mitre`], row `PF9011`). Decided from the body and the asks alone: an
/// edge not given between a moved round and a round beside it (moved in place too, or a cylinder
/// or torus, its offset in `closed`), with one end, and one only, at a corner that goes to its
/// image (`images`: every face there moves alike, so there the two rounds touch). The section
/// stepped along is that of the round whose rail ends with the source mitre ([`mitre::reach`]).
///
/// # Errors
///
/// [`OffsetError::Unsupported`] ([`crate::OffsetUnsupported::Join`] with
/// [`crate::JoinWhy::Crease`]) naming a mitre that does not settle or ends before a rail, and
/// [`crate::BlendWhy::Short`] the round a mitre runs past the end of;
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn mitres(
    body: &Brep,
    (rounds, closed): (&MovedRounds, &BTreeMap<FaceId, &Surface>),
    images: &BTreeMap<VertexId, Point3>,
    given: &BTreeMap<EdgeId, Curve>,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, Stations)>, OffsetError> {
    let mut out = Vec::new();
    let mut read = BTreeSet::new();
    for edge in rounds
        .keys()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| f.uses().map(scx_brep::Use::edge).collect::<Vec<_>>())
    {
        if given.contains_key(&edge.id()) || !read.insert(edge.id()) {
            continue;
        }
        let EdgeShape::Curve { interval, .. } = edge.shape() else {
            continue;
        };
        let uses: Vec<_> = edge.uses().collect();
        let [ua, ub] = uses[..] else {
            continue;
        };
        if ua.face().id() == ub.face().id() {
            continue;
        }
        let [start, end] = edge.ends();
        let (from_start, corner) = match (images.get(&start), images.get(&end)) {
            (Some(&p), None) => (true, p),
            (None, Some(&p)) => (false, p),
            _ => continue,
        };
        let offset = |f: FaceId| {
            rounds.get(&f).map(|r| &r.0).or_else(|| {
                let s = closed.get(&f).copied()?;
                matches!(s, Surface::Cylinder(_) | Surface::Torus(_)).then_some(s)
            })
        };
        let (Some(xa), Some(xb)) = (offset(ua.face().id()), offset(ub.face().id())) else {
            continue;
        };
        let refused = || {
            OffsetError::Unsupported(crate::error::OffsetUnsupported::Join {
                edge: Some(edge.id()),
                why: crate::error::JoinWhy::Crease,
            })
        };
        let (vertex, zone) = (
            if from_start { end } else { start },
            body.resolution().zone().mm(),
        );
        let reach = |on: &scx_brep::Use<'_>, beside: &scx_brep::Use<'_>| {
            rounds
                .contains_key(&on.face().id())
                .then(|| mitre::reach(on, beside, from_start, vertex, zone))
                .flatten()
        };
        // the round whose own rail ends with the mitre, else the one that goes on to its rail
        let (on, other, round, beside, far) = match (reach(&ua, &ub), reach(&ub, &ua)) {
            (Some((far, true)), _) => (ua, ub, xa, xb, far),
            (_, Some((far, true))) => (ub, ua, xb, xa, far),
            (Some((far, _)), _) => (ua, ub, xa, xb, far),
            (_, Some((far, _))) => (ub, ua, xb, xa, far),
            (None, None) => return Err(refused()),
        };
        let UseGeom::Pcurve { curve: pcurve, .. } = on.geom() else {
            continue;
        };
        let ask = mitre::Ask {
            fitted: [on.face().id(), other.face().id()]
                .map(|f| rounds.get(&f).map(|&(_, over)| (f, over))),
            round,
            beside,
            pcurve,
            interval: *interval,
            from_start,
            corner,
            far,
            bound,
        };
        let made = mitre::mitre(&ask, body.resolution(), budget, stop)?.ok_or_else(refused)?;
        out.push((edge.id(), made));
    }
    Ok(out)
}

/// The record of a sampled curve that deviates `dev_mm` from its samples, owed `owed`.
///
/// # Errors
///
/// [`OffsetDefect::NotFinite`] where `dev_mm` is not finite: the sampling failed, which says
/// nothing of whether the faces meet, so it is neither a missing meet nor a zero (exact)
/// claim (PF1549).
pub(crate) fn sampled_record(dev_mm: f64, owed: Owed) -> Result<Arc<Recorded>, OffsetError> {
    let acc = Accuracy::new(Length::from_mm(dev_mm))
        .ok_or(OffsetError::Defect(OffsetDefect::NotFinite { owed }))?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Sampled { owed },
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line;
    use scx_num::frame::Frame;

    /// The plane `z = 0` over `y >= 0` beside the patch `z = y s(x)` over `y <= 0`, both over
    /// `x` in `[0, 1]`, joined along the x axis, `s = c x (x - 1/2) (x - 1)` a cubic (its
    /// Bernstein coefficients `c (0, 1/6, -1/6, 0)`): the edge, its two pcurves and the faces.
    fn bent_pair(c: f64) -> (Curve, [Surface; 2], [scx_curve::Curve2; 2]) {
        use scx_curve::{Curve2, Line2};
        use scx_num::vector2d::{Point2, Vec2};
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let k = |d: usize| {
            let mut v = vec![0.0; d + 1];
            v.extend(vec![1.0; d + 1]);
            KnotVector::new(d, v).unwrap()
        };
        let flat = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let a = NurbsSurface::new(k(1), k(1), Net::new(2, 2, flat).unwrap(), None).unwrap();
        let b = [0.0, 1.0 / 6.0, -1.0 / 6.0, 0.0];
        let bent: Vec<[f64; 3]> = (0..4)
            .flat_map(|i| {
                let x = f64::from(i) / 3.0;
                [[x, -1.0, -c * b[i as usize]], [x, 0.0, 0.0]]
            })
            .collect();
        let b = NurbsSurface::new(k(3), k(1), Net::new(4, 2, bent).unwrap(), None).unwrap();
        let line =
            |y: f64| Curve2::Line(Line2::new(Point2::new(0.0, y), Vec2::new(1.0, 0.0)).unwrap());
        let edge =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        (
            edge,
            [Surface::from(a), Surface::from(b)],
            [line(0.0), line(1.0)],
        )
    }

    /// A near-G1 parting that vanishes at the edge's ends and middle (the sampled read's only
    /// points) is proved: with `s = c x (x - 1/2) (x - 1)`, the bent face's normal
    /// `(0, -s, 1) / sqrt(1 + s^2)` leaves the plane's `+z` by `atan |s|`, most at
    /// `x = 1/2 -+ sqrt(3) / 6` where `|s| = c sqrt(3) / 36`, so the moves `h` long part by
    /// `2 h sin(atan(|s|) / 2)` there. At `c = 0.01`, `h = 1` that is `4.81e-4`, past a zone of
    /// `1e-5` and inside the half-degree sector: a near-G1 crease, its widest bounded by the
    /// closed form from above. At `c = 0` the two faces are one plane: smooth.
    #[test]
    fn a_parting_between_the_reads_is_proved_a_crease() {
        let (edge, [sa, sb], [pa, pb]) = bent_pair(0.01);
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let s_max = 0.01 * 3.0_f64.sqrt() / 36.0;
        // `2 sin(t / 2)` with `tan t = s`: `2 sqrt((1 - cos t) / 2)`, `cos t = 1 / sqrt(1 + s^2)`
        let exact = 2.0 * (0.5 * (1.0 - 1.0 / (1.0 + s_max * s_max).sqrt())).sqrt();
        let got = parting(
            (&edge, unit),
            [(&sa, &pa), (&sb, &pb)],
            1.0,
            1.0e-5,
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap();
        assert!(!got.smooth && got.sector, "{got:?}");
        assert!(got.widest >= exact, "{got:?} < {exact}");
        let (edge, [sa, sb], [pa, pb]) = bent_pair(0.0);
        let got = parting(
            (&edge, unit),
            [(&sa, &pa), (&sb, &pb)],
            1.0,
            1.0e-5,
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap();
        assert!(got.smooth && got.sector && got.widest <= 1.0e-5, "{got:?}");
    }

    /// Whether the crease of [`bent_pair`] over `run` is tangent inside it, the faces moved 1 and
    /// the zone `1e-5`.
    fn touches(
        c: f64,
        run: (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let (_, [sa, sb], [pa, pb]) = bent_pair(c);
        touch_inside(
            run,
            &[],
            [(&sa, &pa), (&sb, &pb)],
            [1.0; 2],
            1.0e-5,
            budget,
            stop,
        )
    }

    /// The bent pair is tangent at 0, 1/2 and 1 and nowhere else (`s = c x (x - 1/2) (x - 1)`):
    /// over the whole edge the touch in the middle is found, whichever way the patch bends, over a
    /// half of it the touches are its ends' and are not inside, and between them there is none. Where
    /// the faces are one plane the touch is joined to both ends.
    #[test]
    fn a_touch_is_inside_where_no_touch_joins_it_to_an_end() {
        let stop = Stop::new();
        let any = |c: f64, run| touches(c, run, &mut Budget::unlimited(), &stop).unwrap();
        for c in [1.0, -1.0] {
            assert!(any(c, (0.0, 1.0)) && any(c, (0.3, 0.9)));
            assert!(!any(c, (0.0, 0.5)) && !any(c, (0.5, 1.0)) && !any(c, (0.1, 0.4)));
        }
        assert!(!any(0.0, (0.0, 1.0)));
    }

    /// The search pays a unit a piece before it reads it: the grant it uses is enough, one less is
    /// not, and a stop set before it is handed on.
    #[test]
    fn a_search_for_a_touch_pays_and_stops() {
        let go = Stop::new();
        let mut all = Budget::unlimited();
        let found = touches(1.0, (0.0, 1.0), &mut all, &go).unwrap();
        assert!(found && all.used() > 2);
        assert!(touches(1.0, (0.0, 1.0), &mut Budget::new(all.used()), &go).is_ok());
        for grant in [0, all.used() / 2, all.used() - 1] {
            let spent = touches(1.0, (0.0, 1.0), &mut Budget::new(grant), &go);
            assert!(matches!(spent, Err(OffsetError::Exhausted)), "{grant}");
        }
        let stop = Stop::new();
        stop.set();
        let stopped = touches(1.0, (0.0, 1.0), &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
    }

    /// Moves that part in proportion from an end pass through there, and those that part by the
    /// square do not, read from either end; moves that never part, and a piece with no moves, say
    /// nothing.
    #[test]
    fn a_touch_that_grows_by_the_square_is_slow() {
        let stop = Stop::new();
        let slow = |at: f64, apart: &dyn Fn(f64) -> Option<f64>, budget: &mut Budget| {
            turns_slowly((0.0, 1.0), at, apart, 1.0e-5, budget, &stop)
        };
        let free = Budget::unlimited;
        for at in [0.0, 1.0] {
            for by in [1e-3, 0.1, 30.0] {
                let line = |t: f64| Some(by * (t - at).abs());
                let square = |t: f64| Some(by * (t - at) * (t - at));
                assert!(!slow(at, &line, &mut free()).unwrap());
                assert!(slow(at, &square, &mut free()).unwrap());
            }
            assert!(!slow(at, &|_| Some(0.0), &mut free()).unwrap());
            assert!(!slow(at, &|_| None, &mut free()).unwrap());
        }
        let mut all = free();
        slow(0.0, &|t| Some(t * t), &mut all).unwrap();
        let short = slow(0.0, &|t| Some(t * t), &mut Budget::new(all.used() - 1));
        assert!(matches!(short, Err(OffsetError::Exhausted)));
    }

    /// A parting over an edge whose faces' normals turn so far along it that no enclosure
    /// over the whole edge holds them off zero (a review finding on PR #16): the unit cylinder about
    /// `z` along its circle `v = 0` for half a turn, read on one face at `u` and on the other
    /// at `u + delta` (its pcurve moved round by `delta`), so the two normals stand `delta`
    /// apart at every point and the moves `h = 1` long part by `2 sin(delta / 2)`. The
    /// whole edge's `|N|` is enclosed down to zero, so the edge is halved, not read smooth:
    /// at `delta = 1e-3` it is a crease within the half-degree sector, at `delta = 0` smooth.
    #[test]
    fn a_parting_whose_normals_turn_round_the_edge_is_halved_not_read_smooth() {
        use scx_curve::{Circle, Curve2, Line2};
        use scx_num::frame::Sense;
        use scx_num::units::Length;
        use scx_num::vector2d::{Point2, Vec2};
        use scx_surface::Cylinder;
        let cyl = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        let edge =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
        let half = Extent1d::new(0.0, core::f64::consts::PI).unwrap();
        let along =
            |du: f64| Curve2::Line(Line2::new(Point2::new(du, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let delta = 1.0e-3_f64;
        let (pa, pb) = (along(0.0), along(delta));
        let got = parting(
            (&edge, half),
            [(&cyl, &pa), (&cyl, &pb)],
            1.0,
            1.0e-5,
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap();
        let exact = 2.0 * scx_num::fmath::sin(0.5 * delta);
        assert!(!got.smooth && got.sector, "{got:?}");
        assert!(got.widest >= 0.99 * exact, "{got:?} < {exact}");
        let got = parting(
            (&edge, half),
            [(&cyl, &pa), (&cyl, &pa)],
            1.0,
            1.0e-5,
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap();
        assert!(got.smooth && got.sector && got.widest <= 1.0e-5, "{got:?}");
    }

    /// A short edge across a long net: every knot of the net is paid for, those outside the
    /// edge too, before it is read, and the stop ends the walk.
    #[test]
    fn a_walk_over_knots_outside_the_edge_is_paid_for() {
        use scx_curve::{Curve2, Line2};
        use scx_num::vector2d::{Point2, Vec2};
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        let net = |spans: u32| {
            let n = f64::from(spans);
            let mut knots = vec![0.0];
            knots.extend((0..=spans).map(|i| f64::from(i) / n));
            knots.push(1.0);
            let points = (0..=spans)
                .flat_map(|i| [0.0, 1.0].map(|y| [f64::from(i) / n, y, 0.0]))
                .collect();
            let along = KnotVector::new(1, knots).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(spans as usize + 1, 2, points).unwrap();
            Surface::from(NurbsSurface::new(along, across, net, None).unwrap())
        };
        let edge =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let on = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let short = Extent1d::new(0.0, 1.6e-3).unwrap();
        for spans in [1000, 8000] {
            let s = net(spans);
            let walk = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                moved_breaks(&edge, [(&s, &on); 2], short, &mut budget, stop)
            };
            let knots = 2 * (u64::from(spans) + 3);
            let inside = 2 * u64::from(spans / 1000 * 8 / 5);
            let whole = knots + inside;
            let got = walk(whole, &Stop::new()).unwrap();
            assert_eq!(2 * got.len() as u64, inside, "{spans}");
            assert!(matches!(
                walk(whole - 1, &Stop::new()),
                Err(OffsetError::Exhausted)
            ));
            let stop = Stop::new();
            stop.set();
            assert!(matches!(walk(whole, &stop), Err(OffsetError::Stopped)));
        }
    }

    /// A crossing a rounding below the edge's end (the spline prism's round, PF2950's CI)
    /// or beside another break is that junction, not a piece of its own: a piece of no
    /// width cannot hold stations and refused the edge. Breaks a real span apart stay.
    #[test]
    fn breaks_a_rounding_from_an_end_or_each_other_are_one_junction() {
        let (lo, hi): (f64, f64) = (15.932_909_142_557_94, 30.918_611_168_925_143);
        let breaks = vec![
            hi.next_down(),
            20.0,
            lo.next_up(),
            20.0_f64.next_up(),
            25.0,
            25.0,
        ];
        assert_eq!(distinct_breaks(breaks, (lo, hi)), vec![20.0, 25.0]);
    }

    /// A joint whose piece of the meet would be an inner pole (all its stations within
    /// Test 15's zone of the first) is dropped, the piece merged into the one before (the
    /// pin's `collapse_pole_spans`, row PF3905): two joints 9e-7 apart in space, as on the
    /// cabin shell's rear round, leave one; a first piece that is a pole merges into the one
    /// after; the meet's last end is never dropped; pieces wider than the zone are kept.
    #[test]
    fn a_joint_bounding_a_pole_piece_is_dropped_as_the_pin_collapses_pole_spans() {
        let at = |xs: &[f64]| -> Vec<(f64, Point3)> {
            xs.iter()
                .enumerate()
                .map(|(i, &x)| (i as f64, Point3::new(x, 0.0, 0.0)))
                .collect()
        };
        let cuts = [0.0, 1.0, 2.0, 3.0];
        let joints = [1.0, 2.0];
        // steps 2: stations 0..=6, cuts at stations 0, 2, 4, 6
        let wide = at(&[0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]);
        assert_eq!(pole_free(&wide, &cuts, &joints, 2), vec![1, 2, 3]);
        let inner = at(&[0.0, 0.5, 1.0, 1.0 + 4.5e-7, 1.0 + 9e-7, 2.0, 3.0]);
        assert_eq!(pole_free(&inner, &cuts, &joints, 2), vec![2, 3]);
        let first = at(&[0.0, 4e-7, 8e-7, 1.0, 2.0, 2.5, 3.0]);
        assert_eq!(pole_free(&first, &cuts, &joints, 2), vec![2, 3]);
        let tail = at(&[0.0, 0.5, 1.0, 1.5, 2.0, 2.0 + 4e-7, 2.0 + 8e-7]);
        assert_eq!(pole_free(&tail, &cuts, &joints, 2), vec![1, 3]);
    }

    /// The gap's sign from the loop convention alone (row PF3232), on a box's edge: the top
    /// `z = 0` (outward `+z`) over `y >= 0`, the wall `y = 0` (outward `-y`) under it, the edge
    /// the x axis, used forward by the top (left of `+x` about `+z` is `+y`). Shelled outward
    /// by `d`, the top's offset starts at `y = 0` and the wall's ends at `y = -d`: a gap `d`
    /// wide. Shelled inward they overlap: no gap. The top's use reversed (run `-x`, the face
    /// to its left at `y <= 0`, the wall at `y = 0` outward `+y` then) reads the same.
    #[test]
    fn a_box_edge_shelled_outward_parts_by_the_distance_and_inward_overlaps() {
        use scx_curve::{Curve2, Line2};
        use scx_num::frame::Sense;
        use scx_num::vector2d::{Point2, Vec2};
        let top = Surface::Plane(Plane::new(Frame::WORLD));
        let edge = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let on_top = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let span = Extent1d::new(0.0, 4.0).unwrap();
        let d = 0.8;
        for (sense, wall) in [(Sense::Forward, -1.0), (Sense::Reversed, 1.0)] {
            let gap = |d: f64| {
                let moves =
                    move |_: f64| Some((Vec3::new(0.0, 0.0, d), Vec3::new(0.0, wall * d, 0.0)));
                parting_gap((&edge, span), (sense, &top, &on_top), &moves, 2.0)
            };
            assert!((gap(d) - d).abs() <= 1e-15, "{sense:?}: {}", gap(d));
            assert_eq!(gap(-d), 0.0, "{sense:?}");
        }
    }

    /// Two planes crossing along the y axis, met from an exact start and run on past the
    /// source crease's end (`Far::Past`): the cubic lies on the y axis out to the end plus the
    /// length asked, and is recorded Sampled owing `Owed::CreaseStations`.
    #[test]
    fn a_crease_met_past_its_transverse_end_runs_on_by_the_length_asked() {
        let ground = Surface::Plane(Plane::new(Frame::WORLD));
        let wall = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap(),
        ));
        let source =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let span = Extent1d::new(0.0, 4.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let met = station_meet(
            [&ground, &wall],
            0.0,
            (&source, span),
            (Point3::ORIGIN, 0.0),
            Far::Past(1.5),
            res,
            &mut budget,
            &stop,
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            met.record.basis,
            Basis::Sampled {
                owed: Owed::CreaseStations
            }
        );
        assert!(met.record.acc.length().mm() <= res.approx().mm());
        for i in 0..=11 {
            let t = 5.5 * f64::from(i) / 11.0;
            let p = met.curve.point(t);
            assert!(
                (p - Point3::new(0.0, t, 0.0)).length() <= 1e-9,
                "{t}: {p:?}"
            );
        }
    }

    /// The pin's hood corner (`issue_1502_thicken_rim_halves`): two rational patches stitched
    /// along the straight crease from `P20` to `P23`, tangent at its ends and bent by up to a
    /// degree between, each moved 2 along its natural normal. The offsets cross twice near
    /// each station: just off the crease (the meet) and again about a millimetre across it,
    /// and they lie closest between the two, where a station's solve is singular. A stale lift
    /// carried from the last station landed there (row `PF1951`); the crease's own feet moved
    /// by the last station's offset in parameters start at the meet. Every station settles,
    /// and the cubic lies on both offsets and within a few hundredths of the moved crease
    /// (the far crossing is a millimetre off).
    #[test]
    fn the_hood_corners_crease_meets_its_offsets_next_to_the_crease() {
        use scx_num::vector2d::Point2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        type P3 = [f64; 3];
        const P20: P3 = [31.680702858445635, 30.0, 23.592012766927596];
        const P23: P3 = [94.0, 60.0, 70.0];
        let patch = |rows: [[P3; 3]; 2], w: [[f64; 3]; 2], vm: f64| {
            let s = NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(2, vec![0.0, 0.0, 0.0, vm, vm, vm]).unwrap(),
                Net::new(2, 3, rows.iter().flatten().copied().collect()).unwrap(),
                Some(Net::new(2, 3, w.iter().flatten().copied().collect()).unwrap()),
            )
            .unwrap();
            Surface::Nurbs(Arc::new(s))
        };
        let a = patch(
            [
                [
                    P20,
                    [19.834329387008736, 30.0, 39.5],
                    [2.4186774283160227E-15, 30.0, 39.5],
                ],
                [P23, [47.0, 60.0, 70.0], [0.0, 60.0, 70.0]],
            ],
            [[1.0, 0.8936627288855027, 1.0], [1.0, 1.0, 1.0]],
            0.5,
        );
        let b = patch(
            [
                [
                    [33.260610741372545, 30.0, 21.306848033223808],
                    [32.510862160493126, 30.0, 22.47722741846382],
                    P20,
                ],
                [
                    [100.0, 59.151471862576145, 64.06030303803301],
                    [100.0, 60.0, 70.0],
                    P23,
                ],
            ],
            [
                [1.0, 1.0, 1.0],
                [1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0],
            ],
            1.0,
        );
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let moved = |s: &Surface, budget: &mut Budget| {
            let over = || match s {
                Surface::Nurbs(n) => Some(n.domain()),
                _ => None,
            };
            crate::surface::offset_over(s, Length::from_mm(2.0), over, 1e-7, budget, &stop)
                .unwrap()
                .surface
        };
        let (sa, sb) = (moved(&a, &mut budget), moved(&b, &mut budget));
        let (p20, p23) = (Point3::from(P20), Point3::from(P23));
        let source = Curve::Line(Line::through(p20, p23).unwrap());
        let span = Extent1d::new(0.0, 1.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        // the crease's ends moved: the faces' offsets agree there (tangent ends)
        let (from, to) = (
            sa.point(Point2::new(0.0, 0.0)),
            sa.point(Point2::new(1.0, 0.0)),
        );
        let met = station_meet(
            [&sa, &sb],
            0.0,
            (&source, span),
            (from, 0.0),
            Far::At(to),
            res,
            &mut budget,
            &stop,
        )
        .unwrap()
        .expect("every station settles");
        for i in 1..16 {
            let t = f64::from(i) / 16.0;
            let p = met.curve.point(t);
            for s in [&sa, &sb] {
                let foot = s.invert(p, None, None, &mut budget, &stop).unwrap();
                let gap = (s.point(foot.foot().at) - p).length();
                assert!(gap <= 1e-4, "{t}: {gap}");
            }
            // the crease moved by the mean of the two offsets' lifts there
            let c = source.point(t);
            let lift = |s: &Surface, budget: &mut Budget| {
                let f = s.invert(c, None, None, budget, &stop).unwrap().foot().at;
                s.point(f) - c
            };
            let mid = c + (lift(&sa, &mut budget) + lift(&sb, &mut budget)) * 0.5;
            assert!((p - mid).length() <= 0.05, "{t}: {:?}", p - mid);
        }
    }

    #[test]
    fn a_non_finite_deviation_is_a_defect_not_a_missing_meet() {
        for dev in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for owed in [Owed::TracedSpan, Owed::CreaseStations] {
                assert_eq!(
                    sampled_record(dev, owed),
                    Err(OffsetError::Defect(OffsetDefect::NotFinite { owed }))
                );
            }
        }
        let r = sampled_record(0.25, Owed::TracedSpan).unwrap();
        assert!((r.acc.length().mm() - 0.25).abs() < 1e-15);
        assert!(matches!(
            r.basis,
            Basis::Sampled {
                owed: Owed::TracedSpan
            }
        ));
    }

    /// A plane and a cylinder tangent along the y axis (a round's side), both moved up by 0.5:
    /// the moved edge is carried, not met. Their offsets touch along the line `z = 0.5`, and
    /// the image is the cubic through the moved stations, recorded Sampled owing
    /// `Owed::CreaseStations` at its stations' distance off the offsets' nets; where the
    /// moves part, the edge is no smooth one.
    #[test]
    fn a_smooth_edge_moved_alike_is_carried_onto_both_offsets() {
        let up = Vec3::new(0.0, 0.0, 0.5);
        let plane = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 0.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let round = Surface::Cylinder(
            scx_surface::Cylinder::new(
                Frame::new(
                    Point3::new(0.0, 0.0, 1.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                Length::from_mm(0.5),
                scx_num::frame::Sense::Forward,
            )
            .unwrap(),
        );
        let source =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let span = Extent1d::new(0.0, 4.0).unwrap();
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let alike = |_: f64| Some((up, up));
        let made = smooth_image(
            (&source, span),
            &[],
            (&alike, [0.5; 2]),
            None,
            [&plane, &round],
            [&plane, &round],
            res,
            &mut budget,
            &stop,
        )
        .unwrap();
        let Smooth::Image(made) = made else {
            panic!("not carried");
        };
        assert_eq!(
            made.record.basis,
            Basis::Sampled {
                owed: Owed::CreaseStations
            }
        );
        for i in 0..=8 {
            let t = 4.0 * f64::from(i) / 8.0;
            let p = made.curve.point(t);
            assert!(
                (p - Point3::new(0.0, t, 0.5)).length() <= 1e-9,
                "{t}: {p:?}"
            );
        }
        // the record is the stations' distance off the nets the faces' offsets are fitted
        // as: on the offsets themselves next to nothing, off a net 3e-6 above the plane's
        // offset that far
        assert!(made.record.acc.length().mm() <= 1e-9, "{:?}", made.record);
        let above = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 0.5 + 3e-6),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let Smooth::Image(off) = smooth_image(
            (&source, span),
            &[],
            (&alike, [0.5; 2]),
            None,
            [&plane, &round],
            [&above, &round],
            res,
            &mut budget,
            &stop,
        )
        .unwrap() else {
            panic!("not carried");
        };
        let acc = off.record.acc.length().mm();
        assert!((acc - 3e-6).abs() <= 1e-9, "{acc}");
        // moves that part between the ends: no smooth edge
        let parting = |t: f64| Some((up, up * (1.0 + t * (4.0 - t))));
        let made = smooth_image(
            (&source, span),
            &[],
            (&parting, [0.5; 2]),
            None,
            [&plane, &round],
            [&plane, &round],
            res,
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!(matches!(made, Smooth::Parts));
    }

    /// Two moves of one distance along normals a hair and just under half a degree apart: the point
    /// both moved tangent planes hold, the same in both orders. Of two distances 8e-6 apart, less
    /// than the zone, that sum holds neither plane (they cross 0.04 along them at the hair): they are
    /// no such pair in either order, and keep the mean where they were a tangent sector before.
    #[test]
    fn moves_of_one_distance_only_go_to_where_their_planes_cross() {
        use crate::smooth::{near_tangent, same_sector};
        let (tol, z) = (1e-5, Vec3::new(0.0, 0.0, 1.0));
        for (t, thin) in [(0.0002, true), (0.008_726_642_593_094, false)] {
            let n = Vec3::new(0.0, scx_num::fmath::sin(t), scx_num::fmath::cos(t));
            for (a, b) in [(z, n), (n, z)] {
                let by = [1.0, -1.0];
                assert!(near_tangent(a, b, tol) && same_sector(a, b, by), "{t}");
                let p = planes_cross(Point3::ORIGIN, (a, b), by).unwrap();
                let (off_a, off_b) = (p.to_vec().dot(a) - 1.0, p.to_vec().dot(b) - 1.0);
                assert!(off_a.abs() < 1e-15 && off_b.abs() < 1e-15, "{t}: {p:?}");
                let (q, half) = carried_station(Point3::ORIGIN, (a, b), by, tol).unwrap();
                assert!(
                    q == p && (half - 0.5 * (a - b).length()).abs() < 1e-15,
                    "{t}"
                );
            }
            let far = n * 1.000_008;
            for (a, b, by) in [(z, far, [1.0, 1.000_008]), (far, z, [1.000_008, 1.0])] {
                assert!(!same_sector(a, b, by), "{t}");
                assert!(planes_cross(Point3::ORIGIN, (a, b), by).is_none(), "{t}");
                let at = carried_station(Point3::ORIGIN, (a, b), by, tol);
                assert_eq!(
                    at.map(|(p, _)| p.to_vec()),
                    thin.then(|| (a + b) * 0.5),
                    "{t}"
                );
            }
        }
    }

    /// A run-on past an edge's end, where the faces turn apart and it is solved for: every grant
    /// short of what it takes comes back as spent, and a stop asked for in the solve as a stop,
    /// not as an edge without a run-on or one whose moves part.
    #[test]
    fn a_spent_grant_and_a_stop_in_a_run_on_are_handed_on() {
        let up = Vec3::new(0.0, 0.0, 0.5);
        let plane = Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 0.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let source = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
        let run = |budget: &mut Budget, ask: bool| {
            let stop = Stop::new();
            let moves = |t: f64, budget: &mut Budget| {
                pay(budget, &stop)?;
                Ok(Some((
                    Point3::new(0.0, t, 0.0),
                    (up, up + Vec3::new(1e-3, 0.0, 0.0)),
                )))
            };
            let cross = |t: f64, budget: &mut Budget| {
                if ask {
                    stop.set();
                }
                pay(budget, &stop)?;
                Ok(Some(Point3::new(0.0, t, 0.5)))
            };
            let run_on = RunOn {
                back: 0.0,
                ahead: 1.0,
                moves: &moves,
                cross: [None, Some(&cross)],
            };
            smooth_image(
                (&source, Extent1d::new(0.0, 4.0).unwrap()),
                &[],
                (&|_: f64| Some((up, up)), [0.5; 2]),
                Some(&run_on),
                [&plane, &plane],
                [&plane, &plane],
                res,
                budget,
                &stop,
            )
        };
        let mut all = Budget::unlimited();
        let Ok(Smooth::Image(made)) = run(&mut all, false) else {
            panic!("not carried");
        };
        let end = made.curve.point(5.0) - Point3::new(0.0, 5.0, 0.5);
        assert!(end.length() < 1e-12, "{end:?}");
        assert!(run(&mut Budget::new(all.used()), false).is_ok());
        for grant in 0..all.used() {
            let spent = run(&mut Budget::new(grant), false);
            assert!(matches!(spent, Err(OffsetError::Exhausted)), "{grant}");
        }
        let stopped = run(&mut Budget::unlimited(), true);
        assert!(matches!(stopped, Err(OffsetError::Stopped)));
    }

    /// Row `PF12506`: beside the middle of a crease that is tangent there, a plane's `u` of 10
    /// asked to move by 7e-16 cannot, and a loft's `v` of 2e-5 beside it can: steps of that size
    /// are the points' rounding. A step well past the last digit of the largest term is not, nor
    /// is one that is not a number.
    #[test]
    fn a_step_below_the_points_last_digit_is_rounding() {
        let point = Vec3::new(-1.5e-4, 8.7, 15.0);
        let partials = [Vec3::X, Vec3::Y, Vec3::Y * 18.0, Vec3::X * 8.0];
        let values = [9.99984, 8.7, 2.515_625, 2e-5];
        let rounds = |steps| at_rounding([point; 2], partials, values, steps);
        assert!(rounds([7e-16, 0.0, 0.0, 9e-17]));
        assert!(!rounds([1e-13, 0.0, 0.0, 9e-17]));
        assert!(!rounds([7e-16, f64::NAN, 0.0, 9e-17]));
        // the size counts, not the unit: the same places a thousand times smaller
        let small =
            |steps| at_rounding([point * 1e-3; 2], partials.map(|p| p * 1e-3), values, steps);
        assert!(small([7e-16, 0.0, 0.0, 9e-17]) && !small([1e-13, 0.0, 0.0, 9e-17]));
    }

    /// The curve from `a` to `b` in one straight span over the parameters `[lo, hi]`.
    fn straight([lo, hi]: [f64; 2], [a, b]: [Point3; 2]) -> Curve {
        let knots = scx_nurbs::KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
        let points = [a, b].map(|p| [p.x, p.y, p.z]).to_vec();
        Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ))
    }

    /// The plane through `at` with the normal `n`.
    fn plane(at: Point3, n: Vec3) -> Plane {
        let x = if n.x == 0.0 { Vec3::X } else { Vec3::Y };
        Plane::new(Frame::new(at, n, x).unwrap())
    }

    /// The plane `z = 0` and the patch `z = x y` over `[0, 1] x [-1, 0]`, tangent at the origin
    /// and meeting along the x axis, from the origin along a crease on that axis whose
    /// parameters run over `n` neighbouring numbers. The stations asked for lie closer than the
    /// numbers do: a step that rounds to its own start has nothing left to halve, and spent all
    /// it was given. With one or two numbers there is no meet (0.8.0 says so in 18 units); from
    /// three on the stations fit.
    #[test]
    fn a_crease_a_few_neighbouring_numbers_long_ends_its_walk() {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = vec![
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, -1.0, -1.0],
            [1.0, 0.0, 0.0],
        ];
        let patch = NurbsSurface::new(k(), k(), Net::new(2, 2, net).unwrap(), None).unwrap();
        let (ground, patch) = (
            Surface::Plane(Plane::new(Frame::WORLD)),
            Surface::from(patch),
        );
        let to = Point3::new(1.0, 0.0, 0.0);
        for n in 1..=16_u32 {
            let b = 1.0 + f64::from(n) * f64::EPSILON;
            let crease = straight([1.0, b], [Point3::ORIGIN, to]);
            let mut budget = Budget::new(8192);
            let met = station_meet(
                [&ground, &patch],
                1e-8,
                (&crease, Extent1d::new(1.0, b).unwrap()),
                (Point3::ORIGIN, 0.0),
                Far::At(to),
                Resolution::default(),
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(met.is_some(), n > 2, "{n}: {} units", budget.used());
            let most = if n > 2 { 200 } else { 18 };
            assert!(budget.used() <= most, "{n}: {} units", budget.used());
        }
    }

    /// The walk along the x axis, the meet of the planes `y = 0` and `z = 0`, whose crease has
    /// feet only where `open` says; `each` runs before every step.
    fn walked(
        (from, t): (f64, f64),
        open: &dyn Fn(f64) -> bool,
        each: &dyn Fn(),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<f64, f64>, OffsetError> {
        let walls = [Vec3::Y, Vec3::Z].map(|n| Surface::Plane(plane(Point3::ORIGIN, n)));
        let path = |t: f64| Some((Point3::new(t, 0.0, 0.0), Vec3::X));
        let feet = |t: f64| {
            let at = Point3::new(t, 0.0, 0.0);
            let [a, b] = [&walls[0], &walls[1]].map(|s| {
                s.invert(at, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .foot()
                    .at
            });
            [a.x, a.y, b.x, b.y]
        };
        let here = |t: f64, _: Point3, _: [f64; 4], _: &mut Budget| {
            each();
            Ok(open(t).then(|| feet(t)))
        };
        let walk = Walk {
            offsets: [&walls[0], &walls[1]],
            path: &path,
            asked_past: None,
            here: &here,
            within: 1e-5,
            stop,
        };
        let start = Walked {
            t: from,
            near: feet(from),
            crease: feet(from),
            halved: false,
        };
        Ok(walk
            .to(start, t, budget)?
            .map(|(w, _)| w.t)
            .map_err(|w| w.t))
    }

    /// A target no step reaches, a few neighbouring numbers off, either way: the walk ends short
    /// of it, at the last number before it, in a few units.
    #[test]
    fn a_walk_between_neighbouring_numbers_ends() {
        for n in 0..=16_u32 {
            for way in [1.0, -1.0] {
                let mut t = 1.5_f64;
                let mut before = t;
                for _ in 0..n {
                    before = t;
                    t = if way > 0.0 {
                        t.next_up()
                    } else {
                        t.next_down()
                    };
                }
                let mut budget = Budget::new(64);
                let got = walked((1.5, t), &|x| x != t, &|| (), &mut budget, &Stop::new());
                assert_eq!(got, Ok(Err(before)), "{n} numbers, way {way}");
            }
        }
        // no finite step
        for t in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            let mut budget = Budget::new(0);
            let got = walked((1.5, t), &|_| false, &|| (), &mut budget, &Stop::new());
            assert_eq!(got, Ok(Err(1.5)), "{t}");
        }
    }

    /// A stop set while a step runs is a stop, in the step in one and in a halved one, and not
    /// the walk's end; the grant that suffices is the work done, and one short is Exhausted.
    #[test]
    fn a_walk_passes_on_a_stop_and_a_spent_budget() {
        use core::sync::atomic::{AtomicU32, Ordering::Relaxed};
        // the step in one: stopped before a halved step is paid for
        for t in [2.0, 1.5, 1.5_f64.next_up()] {
            let (stop, mut budget) = (Stop::new(), Budget::new(64));
            let got = walked((1.5, t), &|_| false, &|| stop.set(), &mut budget, &stop);
            assert_eq!((got, budget.used()), (Err(OffsetError::Stopped), 0), "{t}");
        }
        let open = |x: f64| x < 1.9;
        let run = |grant: u64, stop_at: u32| {
            let (stop, steps) = (Stop::new(), AtomicU32::new(0));
            let each = || {
                if steps.fetch_add(1, Relaxed) + 1 == stop_at {
                    stop.set();
                }
            };
            let mut budget = Budget::new(grant);
            let got = walked((1.5, 2.0), &open, &each, &mut budget, &stop);
            (got, budget.used(), steps.load(Relaxed))
        };
        let (got, used, steps) = run(1000, 0);
        assert!(
            matches!(got, Ok(Err(t)) if (1.89..1.9).contains(&t)),
            "{got:?}"
        );
        assert_eq!(u64::from(steps), used + 1);
        assert_eq!(run(used, 0).0, got);
        assert_eq!(run(used - 1, 0).0, Err(OffsetError::Exhausted));
        // in the middle, and in the last step
        for at in [steps / 2, steps] {
            assert_eq!(run(1000, at).0, Err(OffsetError::Stopped), "step {at}");
        }
    }

    /// The plane `y = 0` meets the cylinder of radius 1 about the x axis along `z = 1` and along
    /// `z = -1`. A step past the crease that starts nearer the wrong one finds it, and is halved
    /// where it is asked twice, as two half steps come to the other; a step along the crease is
    /// taken as it is. The half steps cost a unit each and ask the stop first.
    #[test]
    fn a_step_past_the_crease_that_lands_on_another_meet_is_halved() {
        use core::sync::atomic::{AtomicU32, Ordering::Relaxed};
        let round = scx_surface::Cylinder::new(
            Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap(),
            Length::from_mm(1.0),
            scx_num::frame::Sense::Forward,
        );
        let walls = [
            Surface::Plane(plane(Point3::ORIGIN, Vec3::Y)),
            Surface::Cylinder(round.unwrap()),
        ];
        let path = |t: f64| Some((Point3::new(t, 0.0, 1.0), Vec3::X));
        let feet = |t: f64, z: f64| {
            let at = Point3::new(t, 0.0, z);
            let [a, b] = [&walls[0], &walls[1]].map(|s| {
                let foot = s.invert(at, None, None, &mut Budget::unlimited(), &Stop::new());
                foot.unwrap().foot().at
            });
            [a.x, a.y, b.x, b.y]
        };
        // the walk from 1.5 to 2, asked twice past `end`, its first guess at `z = first`,
        // `stop` set in the step `stop_at`
        let run = |end: Option<f64>, first: f64, grant: u64, stop_at: u32| {
            let (stop, steps) = (Stop::new(), AtomicU32::new(0));
            let here = |t: f64, _: Point3, _: [f64; 4], _: &mut Budget| {
                let k = steps.fetch_add(1, Relaxed) + 1;
                if k == stop_at {
                    stop.set();
                }
                Ok(Some(feet(t, if k == 1 { first } else { 1.0 })))
            };
            let walk = Walk {
                offsets: [&walls[0], &walls[1]],
                path: &path,
                asked_past: end.map(|end| Extent1d::new(0.0, end).unwrap()),
                here: &here,
                within: 1e-5,
                stop: &stop,
            };
            let start = Walked {
                t: 1.5,
                near: feet(1.5, 1.0),
                crease: feet(1.5, 1.0),
                halved: false,
            };
            let mut budget = Budget::new(grant);
            let got = walk.to(start, 2.0, &mut budget);
            let got = got.map(|r| r.map(|(w, p)| (w.halved, p.z.round())).map_err(|w| w.t));
            (got, budget.used())
        };
        // (asked past, first guess), the walk's answer and its units
        for (end, first, want, units) in [
            (None, 1.0, (false, 1.0), 0),
            (Some(2.0), 1.0, (false, 1.0), 0),
            (Some(2.0), -1.0, (false, -1.0), 0),
            (Some(1.5), 1.0, (false, 1.0), 2),
            (Some(1.5), -1.0, (true, 1.0), 4),
            (Some(1.0), 1.0, (false, 1.0), 2),
        ] {
            let what = format!("end {end:?}, first guess {first}");
            assert_eq!(run(end, first, 64, 0), (Ok(Ok(want)), units), "{what}");
            assert_eq!(run(end, first, units, 0).0, Ok(Ok(want)), "{what}");
            for grant in 0..units {
                let got = run(end, first, grant, 0).0;
                assert_eq!(got, Err(OffsetError::Exhausted), "{what}, {grant} units");
            }
            for at in 1..=u32::try_from(units).unwrap() {
                let got = run(end, first, 64, at).0;
                assert_eq!(got, Err(OffsetError::Stopped), "{what}, step {at}");
            }
        }
    }

    /// The run `(t, 0, 0)` on the walls `y = 0` and `z = 0`, asked for the plane `x = a`: an end
    /// in the plane is a meet, one past it isn't, whichever way the plane faces, the run runs,
    /// the walls are given and the plane is listed.
    #[test]
    fn a_run_comes_to_a_flat_face_whichever_way_it_faces() {
        let walls = [Vec3::Y, Vec3::Z].map(|n| Surface::Plane(plane(Point3::ORIGIN, n)));
        let ends = [Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)];
        for (a, want) in [
            (0.0, true),
            (1e-7, true),
            (0.5, true),
            (1.0, true),
            (-1e-7, false),
            (1.000_000_1, false),
        ] {
            for n in [Vec3::X, -Vec3::X] {
                let flat = plane(Point3::new(a, 0.0, 0.0), n);
                for run in [ends, [ends[1], ends[0]]] {
                    let c = straight([0.0, 1.0], run);
                    for list in [[vec![&flat], vec![]], [vec![], vec![&flat]]] {
                        for pair in [[&walls[0], &walls[1]], [&walls[1], &walls[0]]] {
                            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                            let got = meets_flats(&c, pair, &list, 5e-6, &mut budget, &stop);
                            assert_eq!(got, Ok(want), "x = {a}, normal {n:?}, run {run:?}");
                        }
                    }
                }
            }
        }
    }

    /// The point in the plane has to stand on both walls, an end of the run too; a run that
    /// jumps over the plane between two neighbouring parameters is not in it; parameters whose
    /// sum is past the largest number are halved all the same.
    #[test]
    fn a_run_is_read_at_the_flat_face() {
        let ask = |run: [f64; 2], ends: [Point3; 2], a: f64| {
            let walls = [Vec3::Y, Vec3::Z].map(|n| Surface::Plane(plane(Point3::ORIGIN, n)));
            let got = [Vec3::X, -Vec3::X].map(|n| {
                let flat = plane(Point3::new(a, 0.0, 0.0), n);
                meets_flats(
                    &straight(run, ends),
                    [&walls[0], &walls[1]],
                    &[vec![&flat], vec![]],
                    5e-6,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
            });
            assert_eq!(got[0], got[1], "{run:?} {a}");
            got[0]
        };
        let x = |x: f64, y: f64| Point3::new(x, y, 0.0);
        // off a wall by 1e-3 x: at the plane, and at the run's end in it
        assert!(ask([0.0, 1.0], [x(0.0, 0.0), x(1.0, 1e-3)], 0.001));
        assert!(!ask([0.0, 1.0], [x(0.0, 0.0), x(1.0, 1e-3)], 0.5));
        assert!(!ask([0.0, 1.0], [x(0.0, 0.0), x(1.0, 1e-3)], 1.0));
        assert!(!ask(
            [1.0, 1.0_f64.next_up()],
            [x(0.0, 0.0), x(1.0, 0.0)],
            0.5
        ));
        assert!(ask([1e308, 1.5e308], [x(0.0, 0.0), x(1.0, 0.0)], 0.3));
    }

    /// Every point read is asked for: the grant that suffices is the work done, one short is
    /// Exhausted, and a stop is a stop, before anything is read.
    #[test]
    fn a_run_read_at_flat_faces_pays_and_asks_the_stop() {
        let walls = [Vec3::Y, Vec3::Z].map(|n| Surface::Plane(plane(Point3::ORIGIN, n)));
        let c = straight([0.0, 1.0], [Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)]);
        for a in [0.0, 0.3] {
            let flat = plane(Point3::new(a, 0.0, 0.0), Vec3::X);
            let run = |many: usize, grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let ends = [vec![&flat; many], vec![]];
                let got = meets_flats(&c, [&walls[0], &walls[1]], &ends, 5e-6, &mut budget, stop);
                (got, budget.used())
            };
            let (got, one) = run(1, 10_000, &Stop::new());
            assert_eq!(got, Ok(true));
            assert_eq!(run(4, 10_000, &Stop::new()), (Ok(true), 4 * one));
            assert_eq!(run(4, 4 * one, &Stop::new()).0, Ok(true));
            assert_eq!(
                run(4, 4 * one - 1, &Stop::new()).0,
                Err(OffsetError::Exhausted)
            );
            let stop = Stop::new();
            stop.set();
            assert_eq!(run(1, 10_000, &stop), (Err(OffsetError::Stopped), 0));
        }
    }

    /// The flat faces round the tip of a pyramid of `n` sides are collected once, one unit a use
    /// of an edge there, and read again at one a face; a vertex that goes to its image has none
    /// and is paid for too.
    #[test]
    fn the_flat_faces_round_a_vertex_are_paid_for_and_collected_once() {
        use scx_brep::{Document, op::PlainCx};
        for n in [8_usize, 32] {
            let mut corners: Vec<Point3> = (0..n)
                .map(|i| {
                    let turn = core::f64::consts::TAU * (i as f64) / (n as f64);
                    let (s, c) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
                    Point3::new(10.0 * c, 10.0 * s, 0.0)
                })
                .collect();
            corners.push(Point3::new(0.0, 0.0, 10.0));
            let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect()];
            rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n]));
            let doc = Document::default();
            let body = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let tip = body.vertices().find(|v| v.point().z > 5.0).unwrap();
            let edge = tip.edges().next().unwrap();
            let walls: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
            let walls = [walls[0], walls[1]];
            let (closed, none) = (BTreeMap::new(), BTreeMap::new());
            let fresh = |images| Flats {
                body: &body,
                closed: &closed,
                images,
                round: BTreeMap::new(),
            };
            let ask = |flats: &mut Flats<'_>, grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let got = flats.at(tip.id(), walls, &mut budget, stop);
                (got.map(|f| f.len()), budget.used())
            };
            let (go, units) = (Stop::new(), n as u64);
            let mut flats = fresh(&none);
            assert_eq!(ask(&mut flats, 1000, &go), (Ok(n - 2), 1 + 3 * units));
            assert_eq!(ask(&mut flats, 1000, &go), (Ok(n - 2), 1 + units));
            assert_eq!(ask(&mut fresh(&none), 1 + 3 * units, &go).0, Ok(n - 2));
            // a grant spent while collecting leaves nothing half collected
            let mut flats = fresh(&none);
            for short in [0, units, 3 * units] {
                assert_eq!(ask(&mut flats, short, &go).0, Err(OffsetError::Exhausted));
            }
            assert_eq!(ask(&mut flats, 1000, &go).0, Ok(n - 2));
            let stop = Stop::new();
            stop.set();
            assert_eq!(ask(&mut flats, 1000, &stop), (Err(OffsetError::Stopped), 0));
            let images = BTreeMap::from([(tip.id(), tip.point())]);
            let mut flats = fresh(&images);
            assert_eq!(ask(&mut flats, 1000, &go), (Ok(0), 1));
            assert_eq!(ask(&mut flats, 0, &go).0, Err(OffsetError::Exhausted));
        }
    }
}
