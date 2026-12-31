// Written for solidcorex. Apache-2.0.

//! Row `PF11822`: an end whose opening widens before the wall beside the edge ends.
//!
//! A hole open at a block's side has its mouth countersunk, and a plate lies on the block. The
//! hole's upright edges end on the countersink, below the plate. A blend no wider than the mouth
//! ends there whole. A wider one passes beside the mouth: its rail runs on up the block's side as
//! far as that side goes, to the plate's underside. The end face carried on (the countersink's
//! cone, a chamfered mouth's plane) meets that rail only farther up, inside the plate, so a
//! region ended on it alone cuts a notch in the plate.
//!
//! **What ends the blend there.** The face the rail leaves its support through: past it the wall
//! that is blended is no more. [`over_end`] finds it on the support's own boundary, followed from
//! the edge's end to the first side that reaches the rail. The region is kept before that face's
//! plane as well as before the end face carried on, so what lies past it stays as it was, and the
//! blend below is the one the part has with nothing on it.
//!
//! It does so only where that face looks back at the end, across a concave side of the support
//! (the plate's underside, the plate standing out past the wall), and where the edge does not run
//! up against a wall at its end (a window's edge under its filled corner). A face that looks away
//! ends nothing: material past its plane may well be the blend's to take.
//!
//! Where the two supports end on two planes, the one that ends the blend first is kept if the two
//! are one within the tolerance over all of its section that comes between them ([`offsets`],
//! [`first_of`]), in either order of the supports; else the end is refused.
//!
//! **Not taken**: a turned round, a side that is no plane, and a wall that goes on beside the
//! opening past the plate (flush with it), where no face ends the rail.
//! Nor a blend asked with [`crate::WallFoot::CutUnder`]: it goes on under a wall's foot, so also under a
//! notch's floor that rises over it. This does not tell such a floor from a plate, so a plate over a widened
//! mouth is cut into there (open, row `PF12509`).
//!
//! [`past_support`] asks the same of an edge between supports of any kind, for a blend written
//! as a solid of its own ([`crate::cone_wall`]).
//!
//! The pin's `end_under_a_ceiling` reads the first of the two, and cuts its sheet on that plane
//! alone. Both are kept here: where the opening narrows again before the plate, the end face
//! still ends the blend.

use core::cmp::Ordering;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Law;

use super::{
    Check, Continued, Cut, FillWall, Round, Taper, apex_axis, at_end, cone_corners, cone_meets,
    section_hull,
};
use crate::crease_net::{REACH_TRIES, most_rate, stood_off};
use crate::flat::{Flats, Halt};
use crate::outline::DIR_TOL;
use crate::own_plane::{OwnPlane, of_net};
use crate::plan::{Character, character};
use crate::{Bend, InsertError, PlanError, RollWhy};

/// The planes that end the straight round `r` past its end `v`, besides its cut there: one, or
/// none where the cut ends the region first or no plane does (module docs). Refused where the two
/// supports end on different planes.
#[allow(clippy::too_many_arguments)] // the end, and what reads it
pub(super) fn over_end(
    body: &Brep,
    r: &Round,
    v: VertexId,
    cut: &Cut,
    flats: &mut Flats,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Check<Option<FillWall>>, InsertError> {
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(Ok(None));
    };
    if r.turned.is_some() || cut.touches {
        return Ok(Ok(None));
    }
    let (d, feet, _) = at_end(r, v);
    // the region's lines along the edge where the cut ends them
    let last = (-cut.normal, (at - cut.at).dot(cut.normal));
    let capped = if last.0.dot(d) < 0.0 {
        offsets(r, v, &[last], budget, cx.stop)?
    } else {
        None
    };
    let mut found: Option<(Vec3, f64, FaceId)> = None;
    pay(1, budget, cx.stop)?;
    let (from, out) = if r.ends[0] == v {
        (0.0, -1.0)
    } else {
        (r.taper.as_ref().map_or(0.0, Taper::len), 1.0)
    };
    let grows = match &r.taper {
        Some(Taper::Cone { grow, .. }) => Grows::Evenly(out * grow / r.scale(from)),
        Some(taper @ Taper::Net { law, .. }) if taper.varies() => Grows::With(law, from, out),
        _ => Grows::No,
    };
    for (face, foot) in r.faces.into_iter().zip(feet) {
        let beside = Beside {
            width: foot.length(),
            grows,
        };
        let Some(side) = side_reached(body, (face, r.edge, v), (at, d), beside, budget, cx)? else {
            continue;
        };
        if cx.promotes() {
            pay_region(body, side, budget, cx.stop)?;
        }
        let Some(p) = flats.plane(body, side, r.chain, budget, cx)? else {
            continue;
        };
        let Some(n) = crate::runout::outward_of(body, side, &p) else {
            continue;
        };
        // away from the end, and how far past it along the edge
        let up = if n.dot(d) > 0.0 { -n } else { n };
        let rise = -up.dot(d);
        if rise <= DIR_TOL {
            continue;
        }
        let high = (p.frame().origin() - at).dot(up);
        if high / rise <= tol {
            continue;
        }
        // it looks away
        if up.dot(n) > 0.0 {
            continue;
        }
        // the cut ends every line of the region before the plane, and each runs up to it
        let ended = capped.as_ref().is_some_and(|over| {
            over.iter().all(|h| {
                let q = *h - d * past(last, d, *h);
                q.dot(up) <= high + tol
            })
        });
        if ended && all_climb(r, up) {
            continue;
        }
        found = match found {
            None => Some((up, high, side)),
            // one plane, however far the region reaches
            Some(one) if (one.0, one.1) == (up, high) => Some(one),
            Some(one) => {
                let two = (up, high, side);
                let pair = [(one.0, one.1), (up, high)];
                let over = offsets(r, v, &pair, budget, cx.stop)?;
                match first_of(pair, d, &over.unwrap_or_default(), tol) {
                    Some(0) => Some(one),
                    Some(_) => Some(two),
                    None => return Ok(Err(RollWhy::Cap { vertex: v })),
                }
            }
        };
    }
    Ok(Ok(found.map(|(up, high, face)| FillWall {
        wall: Continued::Plane {
            at: at + up * high,
            normal: up,
        },
        face,
        within: None,
    })))
}

/// How far a rail runs beside its edge's line past the edge's end.
#[derive(Clone, Copy)]
struct Beside<'a> {
    /// At the end.
    width: f64,
    grows: Grows<'a>,
}

/// How a blend's section changes past its edge's end.
#[derive(Clone, Copy)]
pub(crate) enum Grows<'a> {
    /// Not at all.
    No,
    /// By this share of its size at the end in each millimetre.
    Evenly(f64),
    /// With the law, from its parameter at the end on by so much in each millimetre.
    With(&'a Law, f64, f64),
}

impl Grows<'_> {
    /// How many times as large as at the end the section is, over all of `t` millimetres past it.
    fn over(self, t: Ivl) -> Option<Ivl> {
        match self {
            Self::No => Some(Ivl::from(1.0)),
            Self::Evenly(by) => Some(Ivl::from(1.0) + Ivl::from(by) * t),
            Self::With(law, end, step) => {
                let x = Ivl::from(end) + Ivl::from(step) * t;
                let size = law.at(end);
                (size > 0.0)
                    .then(|| law.range(x.lo, x.hi))
                    .flatten()
                    .map(|x| x * Ivl::from(1.0 / size))
            }
        }
    }
}

impl Beside<'_> {
    /// The least the rail is off the line over all of `t` millimetres past the end; nothing where that
    /// is not told.
    fn least(self, t: Ivl) -> f64 {
        match self.grows {
            Grows::No => self.width,
            grows => grows.over(t).map_or(0.0, |by| self.width * by.lo),
        }
    }
}

/// One payment of `work`, the stop asked first.
fn pay(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    #[cfg(test)]
    tests::sets_the_stop(stop);
    stop.check().map_err(|_| Halt::Stopped)?;
    budget.charge(work).map_err(Halt::Exhausted)
}

/// Pays for the outline of a net's `face` and for its box before either is read; nothing for a face
/// on any other surface, which no caller here reads them of.
fn pay_region(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(());
    };
    if !matches!(f.surface(), Surface::Nurbs(_)) {
        return Ok(());
    }
    for _ in f.uses() {
        pay(1, budget, stop)?;
    }
    match f.read_region_within(budget, stop) {
        Err(CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(InsertError::Stopped),
        // not read: the reader finds no box either
        Ok(()) | Err(_) => Ok(()),
    }
}

/// Pays for all that a first reading of the box of `w` reads ([`Brep::read_boxes_by`]), read before
/// or not, and builds it.
pub(crate) fn pay_box(w: &Brep, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    w.read_boxes_by(|n| pay(u64::try_from(n).unwrap_or(u64::MAX), budget, stop))
}

/// Offsets from the edge, square to it, whose hull holds those of the round `r`'s region past its end
/// `v` as far as it reaches any of `planes` (each a normal that looks back at the end, and its height
/// over the vertex).
///
/// A round of one size has its section's. The lines a linear taper's region is swept along lean, and
/// each is taken where it meets each plane, as [`super::cone_region`] cuts it. Any other taper's
/// section is taken at the most its law comes to on the way ([`most_on_the_way`]). `None` where a
/// section has no hull, or it is not certain that a line meets a plane, or how far out.
///
/// # Errors
///
/// A spent budget or a stop.
fn offsets(
    r: &Round,
    v: VertexId,
    planes: &[(Vec3, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec3>>, Halt> {
    match &r.taper {
        Some(Taper::Cone { grow, len, cone }) => {
            let at = r.start + r.dir * if r.ends[0] == v { 0.0 } else { *len };
            let swept = apex_axis(cone).and_then(|(apex, w, _)| cone_corners(r, (apex, w)));
            let Some((_, corners)) = swept else {
                return Ok(None);
            };
            let met = planes.iter().flat_map(|(up, high)| {
                corners.iter().map(move |w| {
                    let x = cone_meets(r, (*w, *grow), (at + *up * *high, *up))?;
                    climbs(r, (*w, *grow), *up).then(|| *w * r.scale(x))
                })
            });
            Ok(met.collect())
        }
        Some(taper @ Taper::Net { square, .. }) if taper.varies() => {
            let Some([a, back, b]) = stood_off(r.dir, r.feet) else {
                return Ok(None);
            };
            let hull = [r.feet[0], a, back, b, r.feet[1]];
            let most = most_on_the_way(r, v, planes, &hull, *square, budget, stop)?;
            Ok(most.map(|k| hull.map(|h| h * k).to_vec()))
        }
        _ => Ok(section_hull(r, v).map(|(_, hull)| hull.to_vec())),
    }
}

/// Whether the line a linear taper's region is swept along through `w`, growing by `grow`, runs on
/// towards the plane of the normal `up` the way the edge does.
fn climbs(r: &Round, (w, grow): (Vec3, f64), up: Vec3) -> bool {
    (r.dir + w * grow).dot(up) * r.dir.dot(up) > 0.0
}

/// [`climbs`] of every line of `r`'s region: always for lines along the edge.
fn all_climb(r: &Round, up: Vec3) -> bool {
    let Some(Taper::Cone { grow, cone, .. }) = &r.taper else {
        return true;
    };
    apex_axis(cone)
        .and_then(|(apex, w, _)| cone_corners(r, (apex, w)))
        .is_some_and(|(_, corners)| corners.iter().all(|w| climbs(r, (*w, *grow), up)))
}

/// The most a net's section `hull` (at the edge's start, about the edge) is scaled by on the way from
/// the end `v` to where its lines meet `planes`: no less than 1, as the line behind the edge doesn't
/// shrink. A scale is right when the law, enclosed over all that lines as wide as that reach, does not
/// come to more; then so is the scale it does come to. The first right one of a row each a quarter more
/// than the last is taken, and tightened so. A rolling ball's sections lean (all but a `square` one's): a
/// point lies as far from its feet along the edge as its height off the edge times the lean, which
/// widens the reach. `None` where no scale of the row is right, or a section leans by more than half a
/// right angle.
///
/// # Errors
///
/// A spent budget or a stop.
fn most_on_the_way(
    r: &Round,
    v: VertexId,
    planes: &[(Vec3, f64)],
    hull: &[Vec3],
    square: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Halt> {
    let Some(Taper::Net { law, r0, len, .. }) = &r.taper else {
        return Ok(None);
    };
    let (d, _, _) = at_end(r, v);
    let [ua, ub] = r.feet.map(super::unit);
    let (Some(ua), Some(ub)) = (ua, ub) else {
        return Ok(None);
    };
    let Some(half) = super::unit(ua + ub).map(|bis| ua.cross(bis).length()) else {
        return Ok(None);
    };
    let wide = hull.iter().map(|h| h.length()).fold(0.0, f64::max);
    let (from, out) = if r.ends[0] == v {
        (0.0, -1.0)
    } else {
        (*len, 1.0)
    };
    // what the law comes to over the reach of a section scaled by `most`
    let comes_to = |most: f64, budget: &mut Budget| -> Result<Option<f64>, Halt> {
        pay(1, budget, stop)?;
        let met = (planes.iter()).flat_map(|p| hull.iter().map(|h| past(*p, d, *h * most)));
        let (lo, hi) = met.fold((0.0_f64, 0.0_f64), |(lo, hi), t| (lo.min(t), hi.max(t)));
        let run = |by: f64| {
            let (a, b) = (from + out * (lo - by), from + out * (hi + by));
            (a.min(b), a.max(b))
        };
        let lean = if square {
            0.0
        } else {
            // no more than its height off the edge, so the rate is read over that much more
            let (a, b) = run(wide * most);
            let Some(rate) = Extent1d::new(a, b).and_then(|over| most_rate(law, over)) else {
                return Ok(None);
            };
            rate / half
        };
        let (a, b) = run(lean * wide * most);
        Ok((lean <= 1.0)
            .then(|| law.range(a, b))
            .flatten()
            .map(|size| (size.hi / r0).max(1.0)))
    };
    let mut most = r.scale(from).max(1.0);
    for _ in 0..2 * REACH_TRIES {
        if let Some(mut to) = comes_to(most, budget)?
            && to <= most
        {
            for _ in 0..REACH_TRIES {
                match comes_to(to, budget)? {
                    Some(less) if less < to => to = less,
                    _ => break,
                }
            }
            return Ok(Some(to));
        }
        most *= 1.25;
    }
    Ok(None)
}

/// How far past the end, against `d`, the line along the edge through `h` from it meets the plane
/// of the normal `up` at the height `high` over the end.
fn past((up, high): (Vec3, f64), d: Vec3, h: Vec3) -> f64 {
    (h.dot(up) - high) / up.dot(d)
}

/// Which of two planes ends a blend past its end, where the lines along its edge through every
/// point of the hull of `over` (from the end) meet both within `tol` of each other: the one they
/// all meet first, or where the two cross within the tolerance, either being right, the one met
/// first at the nearest. The answer names the same plane in either order of the two. `None` where
/// a line meets them farther apart, or the hull is empty.
///
/// How far apart they are met runs linearly over the hull, so its corners bound it.
fn first_of(planes: [(Vec3, f64); 2], d: Vec3, over: &[Vec3], tol: f64) -> Option<usize> {
    let near = |h: &Vec3| (past(planes[0], d, *h) - past(planes[1], d, *h)).abs() <= tol;
    if over.is_empty() || !over.iter().all(near) {
        return None;
    }
    // sorted, a plane met no later on every line comes first
    let [a, b] = planes.map(|p| {
        let mut met: Vec<f64> = over.iter().map(|h| past(p, d, *h)).collect();
        met.sort_by(f64::total_cmp);
        let (up, high) = p;
        met.extend([up.x, up.y, up.z, high]);
        met
    });
    let order = (a.iter().zip(&b))
        .map(|(x, y)| x.total_cmp(y))
        .find(|o| o.is_ne());
    Some(usize::from(order == Some(Ordering::Greater)))
}

/// The most pieces [`within`] encloses a curve in.
const PIECES: usize = 256;

/// Whether `curve` over `over` stays nearer than a rail `beside` the line through `at` along the unit
/// `d`, whose edge ends at `at` and runs along `d`:
/// `Some(true)` where its enclosures over halvings of the range all do, `Some(false)` at a middle
/// that stands as far off as the rail or more, `None` where [`PIECES`] of them do not tell.
///
/// perf: a step a pole for each piece.
///
/// # Errors
///
/// A spent budget or a stop.
fn within(
    curve: &Curve,
    over: Extent1d,
    (at, d): (Point3, Vec3),
    beside: Beside<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    let poles = match curve {
        Curve::Nurbs(n) => n.points().len(),
        _ => 1,
    };
    let step = u64::try_from(poles).unwrap_or(u64::MAX);
    // the direction's own rounding
    let short = 1.0 - 8.0 * f64::EPSILON;
    let [dx, dy, dz] = [d.x, d.y, d.z].map(Ivl::from);
    let nearer = |p: Point3<Ivl>| {
        let (x, y, z) = (p.x - at.x.into(), p.y - at.y.into(), p.z - at.z.into());
        let off = norm3_upper([y * dz - z * dy, z * dx - x * dz, x * dy - y * dx].map(Ivl::mag));
        off <= beside.least(-(x * dx + y * dy + z * dz)) * short
    };
    let mut left = vec![(over.min(), over.max())];
    for _ in 0..PIECES {
        let Some((a, b)) = left.pop() else {
            return Ok(Some(true));
        };
        pay(step, budget, stop)?;
        if nearer(curve.enclose_over(a, b)) {
            continue;
        }
        let m = f64::midpoint(a, b);
        let w = curve.point(m) - at;
        if w.cross(d).length() >= beside.least(Ivl::from(-w.dot(d))) {
            return Ok(Some(false));
        }
        if !(a < m && m < b) {
            return Ok(None);
        }
        left.extend([(m, b), (a, m)]);
    }
    Ok(left.is_empty().then_some(true))
}

/// Whether `curve` over `over` is proved to stay within `tol` of the line through `at` along the
/// unit `d`, its chord: a line, a net whose stored poles all do, with positive weights
/// ([`Curve::line_within_paid`]), else a curve whose enclosures do ([`within`]). The same in both
/// modes.
///
/// perf: one step a pole; past that as [`within`], and a bent curve is told at the first middle
/// that stands off.
///
/// # Errors
///
/// A spent budget or a stop.
fn straight(
    curve: &Curve,
    over: Extent1d,
    line: (Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    pay(1, budget, stop)?;
    match curve {
        Curve::Line(_) => return Ok(true),
        // a pole says nothing of the end pieces run on past the knots
        Curve::Nurbs(n) if n.domain().min() <= over.min() && over.max() <= n.domain().max() => {
            let paid = || pay(1, budget, stop).map_err(InsertError::from);
            if curve.line_within_paid(over, tol, paid)?.is_some() {
                return Ok(true);
            }
        }
        _ => {}
    }
    let beside = Beside {
        width: tol,
        grows: Grows::No,
    };
    Ok(within(curve, over, line, beside, budget, stop)? == Some(true))
}

/// The plane of the face the rails leave their supports through past the end `v` of the straight
/// edge `edge`, as [`over_end`] finds it: a point and the unit normal that looks back at the
/// edge. `faces` are the edge's two supports, each with its foot at `v`, `grows` how far the section
/// grows past it, and `w` the blend it ends, whose
/// box two planes are compared over ([`first_of`]). `Ok(None)` where no plane does, `Err` where the two
/// supports end on different ones.
///
/// A net is read as the plane its own corners span where the whole face is proved on it
/// ([`crate::own_plane`]), whether or not geometry is promoted: only the place of the cut is
/// taken from it. An edge not proved straight has none ([`straight`]).
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::type_complexity, clippy::too_many_arguments)] // a refusal inside the call's own errors
pub(crate) fn past_support(
    body: &Brep,
    edge: EdgeId,
    v: VertexId,
    (faces, grows): ([(FaceId, Point3); 2], Grows<'_>),
    w: &Brep,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Result<Option<(Point3, Vec3)>, ()>, InsertError> {
    let (Some(e), Some(at)) = (body.edge(edge), body.vertex(v).map(scx_brep::Vertex::point)) else {
        return Ok(Ok(None));
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(Ok(None));
    };
    let [a, b] = [e.start(), e.end()].map(scx_brep::Vertex::point);
    let other = if e.start().id() == v { b } else { a };
    // from the end into the edge
    let Some(d) = (other - at).normalized() else {
        return Ok(Ok(None));
    };
    let off = |q: Point3| {
        let w = q - at;
        (w - *d * w.dot(*d)).length()
    };
    if !straight(curve, *interval, (at, *d), tol, budget, cx.stop)? {
        return Ok(Ok(None));
    }
    let mut found: Option<(Vec3, f64)> = None;
    for (face, foot) in faces {
        let beside = Beside {
            width: off(foot),
            grows,
        };
        let Some(side) = side_reached(body, (face, edge, v), (at, *d), beside, budget, cx)? else {
            continue;
        };
        let Some((on, n)) = plane_of(body, side, *d, tol, budget, cx.stop)? else {
            continue;
        };
        let up = if n.dot(*d) < 0.0 { -n } else { n };
        let rise = up.dot(*d);
        let high = (on - at).dot(up);
        if rise <= DIR_TOL || -high / rise <= tol {
            continue;
        }
        found = match found {
            None => Some((up, high)),
            Some(one) => {
                pay_box(w, budget, cx.stop)?;
                let over = w.bounding_box().map(|b| b.corners().map(|q| q - at));
                match first_of([one, (up, high)], *d, over.as_ref().map_or(&[], |o| o), tol) {
                    Some(0) => Some(one),
                    Some(_) => Some((up, high)),
                    None => return Ok(Err(())),
                }
            }
        };
    }
    Ok(Ok(found.map(|(up, high)| (at + up * high, up))))
}

/// A point and the unit normal of the plane `face` lies on: its own, or a net's corners' where
/// the whole net is proved on it and it is not square to `toward`. The net's outline, box and poles
/// and the places tried on it are paid for first.
fn plane_of(
    body: &Brep,
    face: FaceId,
    toward: Vec3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let net = match f.surface() {
        Surface::Plane(p) => return Ok(Some((p.frame().origin(), p.frame().z().into()))),
        Surface::Nurbs(net) => net,
        _ => return Ok(None),
    };
    pay_region(body, face, budget, stop)?;
    let work = net.points().points().len() + crate::own_plane::PLACES * f.uses().count();
    pay(u64::try_from(work).unwrap_or(u64::MAX), budget, stop)?;
    let Some(on) = f.uses().next().map(|u| u.start().point()) else {
        return Ok(None);
    };
    Ok(match of_net(body, face, on, None, toward, tol) {
        Some(OwnPlane::On { at, normal }) => Some((at, normal)),
        _ => None,
    })
}

/// The face across the first edge of `face`'s boundary, followed from the end `v` of the blended
/// edge, that comes as far from that edge's line (through `at` along `d`) as the rail `beside` it, at its far end or
/// on the way there ([`within`]). `None` where the edge next to the blended one does so (the rail
/// ends on the end face) or is concave (the blended edge runs up against a wall), where the edge
/// reached is not concave: a face across a concave one looks back at the end, and where an edge
/// passed is not told to stay nearer.
fn side_reached(
    body: &Brep,
    (face, edge, v): (FaceId, EdgeId, VertexId),
    line: (Point3, Vec3),
    beside: Beside<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<FaceId>, InsertError> {
    let (at, d) = line;
    let mut first = None;
    for u in body.face(face).into_iter().flat_map(scx_brep::Face::uses) {
        pay(1, budget, cx.stop)?;
        if u.record().edge == edge {
            first = Some(u);
            break;
        }
    }
    let Some(first) = first else {
        return Ok(None);
    };
    let onward = first.end().id() == v;
    let mut u = first;
    for k in 0.. {
        pay(1, budget, cx.stop)?;
        u = if onward { u.next() } else { u.prev() };
        let id = u.record().edge;
        let far = if onward { u.end() } else { u.start() };
        if id == edge {
            return Ok(None);
        }
        let concave = |budget: &mut Budget| match character(body, id, beside.width, budget, cx.stop)
        {
            Ok(c) => Ok(matches!(c, Character::Sharp(Bend::Concave))),
            Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(false),
        };
        if k == 0 && concave(budget)? {
            return Ok(None);
        }
        let w = far.point() - at;
        if (w - d * w.dot(d)).length() < beside.least(Ivl::from(-w.dot(d))) {
            // a line is farthest off at an end, as is a rail that leans evenly; any other edge may
            // turn back on the way, and a rail that bends may turn in to meet a line
            let bends = matches!(beside.grows, Grows::With(..));
            let stays = match u.edge().shape() {
                EdgeShape::Curve { curve, interval }
                    if bends || !matches!(curve, Curve::Line(_)) =>
                {
                    within(curve, *interval, line, beside, budget, cx.stop)?
                }
                _ => Some(true),
            };
            match stays {
                Some(true) => continue,
                Some(false) => {}
                None => return Ok(None),
            }
        }
        if k == 0 || !concave(budget)? {
            return Ok(None);
        }
        for x in body.edge(id).into_iter().flat_map(scx_brep::Edge::fins) {
            pay(1, budget, cx.stop)?;
            if x.face != face {
                return Ok(Some(x.face));
            }
        }
        return Ok(None);
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, Proofs, Scratch, Settings};
    use scx_brep::{Document, UseGeom};
    use scx_curve::Curve2;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_surface::blend::{LawRound, Measure};
    use scx_testkit::bodies::made;

    use super::*;

    /// The stop (by address) set at a payment here, and how many payments go first.
    static LATE: std::sync::Mutex<Option<(usize, usize)>> = std::sync::Mutex::new(None);

    fn key(stop: &Stop) -> usize {
        core::ptr::from_ref(stop).addr()
    }

    pub(super) fn sets_the_stop(stop: &Stop) {
        let mut at = LATE.lock().unwrap();
        match &mut *at {
            Some((k, 0)) if *k == key(stop) => {
                stop.set();
                *at = None;
            }
            Some((k, left)) if *k == key(stop) => *left -= 1,
            _ => {}
        }
    }

    /// How far along the edge the wave below stands on its chord, besides both ends.
    const STILL: [f64; 5] = [0.1, 0.3, 0.5, 0.7, 0.9];

    /// The controls of degree 7 of a wave as high as `high` between its zeros at both ends and at
    /// [`STILL`].
    fn wave(high: f64) -> Vec<f64> {
        let choose = |n: usize, k: usize| {
            (0..k).fold(1.0, |c, i| {
                c * f64::from(u32::try_from(n - i).unwrap())
                    / f64::from(u32::try_from(i + 1).unwrap())
            })
        };
        let mut c = vec![1.0];
        for zero in STILL.into_iter().chain([0.0, 1.0]) {
            let n = c.len() - 1;
            let by = [-zero, 1.0 - zero];
            c = (0..=n + 1)
                .map(|k| {
                    let low = if k <= n {
                        c[k] * by[0] * choose(n, k)
                    } else {
                        0.0
                    };
                    let up = if k > 0 {
                        c[k - 1] * by[1] * choose(n, k - 1)
                    } else {
                        0.0
                    };
                    (low + up) / choose(n + 1, k)
                })
                .collect();
        }
        let at = |t: f64| t * (1.0 - t) * STILL.iter().map(|z| t - z).product::<f64>();
        let most = (0..=1000)
            .map(|i| at(f64::from(i) / 1000.0).abs())
            .fold(0.0, f64::max);
        c.iter().map(|x| x * high / most).collect()
    }

    /// A block 12 x 16 x 6 under a plate that stands 3 out past its side x = 0, a slot cut through
    /// both, its mouth below the plate from (10, 5.5) to (10.5, 6) in y and z: flat, or the quadratic with
    /// its middle control at `mouth`. The slot's side at y = 10 waves by `high` up to the mouth, at z = 5.5. With it the edge of that side at x = 0, its upper end, and the side at
    /// x = 0 and the slot's.
    fn waved(
        high: f64,
        mouth: Option<[f64; 2]>,
        cx: &mut Cx<'_>,
    ) -> (Brep, EdgeId, VertexId, [FaceId; 2]) {
        let mm = Length::from_mm;
        let corner = |x: f64, z: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let low = made::block(&corner(0.0, 0.0), [12.0, 16.0, 6.0].map(mm), cx.doc)
            .unwrap()
            .body;
        let top = made::block(&corner(-3.0, 6.0), [15.0, 16.0, 3.0].map(mm), cx.doc)
            .unwrap()
            .body;
        let body = boolean(&low, &top, BooleanOp::Union, cx).unwrap().body;
        let p = Point2::new;
        let side: Vec<Point2> = wave(high)
            .iter()
            .zip(0_u8..)
            .map(|(y, k)| p(10.0 + y, 5.5 * f64::from(k) / 7.0))
            .collect();
        let ring = [
            p(10.5, 6.0),
            p(10.5, 10.0),
            p(6.0, 10.0),
            p(6.0, -1.0),
            p(10.0, -1.0),
            p(10.0, 0.0),
        ];
        let (from, to) = (p(10.0, 5.5), p(10.5, 6.0));
        // the same curve, a degree up
        let up = |q: Point2, m: Point2| q + (m - q) * (2.0 / 3.0);
        let mouth = mouth.map(|[y, z]| p(y, z)).map_or_else(
            || Segment::line(from, to),
            |m| Segment::cubic(from, up(from, m), up(to, m), to),
        );
        let mut outline = vec![Segment::bezier(&side).unwrap(), mouth];
        outline.extend(ring.windows(2).map(|w| Segment::line(w[0], w[1])));
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let across = Frame::new(Point3::new(-9.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let slot = scx_make::extrude(&region, &across, scx_make::Span::new(mm(0.0), mm(13.0)), cx);
        let body = boolean(&body, &slot.unwrap().body, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let near = |v: Point3, w: [f64; 3]| (v - Point3::new(w[0], w[1], w[2])).length() < 1e-6;
        let edge = body
            .edges()
            .find(|e| {
                let ends = [e.start().point(), e.end().point()];
                ends.iter().any(|q| near(*q, [0.0, 10.0, 0.0]))
                    && ends.iter().any(|q| near(*q, [0.0, 10.0, 5.5]))
            })
            .unwrap();
        let v = [edge.start(), edge.end()]
            .into_iter()
            .find(|v| v.point().z > 5.0)
            .unwrap()
            .id();
        let mut faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        faces.sort_by_key(|f| !matches!(body.face(*f).unwrap().surface(), Surface::Plane(_)));
        let (edge, faces) = (edge.id(), <[FaceId; 2]>::try_from(faces).unwrap());
        (body, edge, v, faces)
    }

    /// A paid read, and whether it finds what it looks for.
    type Read<'a> = &'a dyn Fn(&mut Budget, &Cx<'_>) -> Result<bool, InsertError>;

    fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// An edge that waves between five places on its chord is no straight one, in either mode; the
    /// same edge with no wave ends at the plate's underside.
    #[test]
    fn a_wave_through_five_places_of_its_chord_is_not_straight() {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (high, ends) in [(0.0, true), (0.05, false)] {
                run(proofs, |cx| {
                    let (body, edge, v, [side, wall]) = waved(high, None, cx);
                    let EdgeShape::Curve { curve, interval } = body.edge(edge).unwrap().shape()
                    else {
                        panic!("no curve");
                    };
                    let y = |k: f64| curve.point(interval.evaluate(k)).y - 10.0;
                    assert!(matches!(curve, Curve::Nurbs(_)));
                    assert!(STILL.iter().all(|k| y(*k).abs() < 1e-9), "{high}");
                    assert_eq!(y(0.03).abs() > 1e-3, high > 0.0);
                    let feet = [
                        (side, Point3::new(0.0, 11.2, 5.5)),
                        (wall, Point3::new(1.2, 10.0, 5.5)),
                    ];
                    let mut budget = Budget::unlimited();
                    let got = past_support(
                        &body,
                        edge,
                        v,
                        (feet, Grows::No),
                        &body,
                        1e-5,
                        &mut budget,
                        cx,
                    );
                    let got = got.unwrap().unwrap();
                    assert_eq!(got.is_some(), ends, "{proofs:?} {high}: {got:?}");
                    if let Some((at, back)) = got {
                        assert!((at.z - 6.0).abs() < 1e-9 && (back + Vec3::Z).length() < 1e-9);
                    }
                });
            }
        }
    }

    /// A wave lower than the tolerance whose controls stand off by more is told by its enclosures;
    /// the reading is paid for and stops when told.
    #[test]
    fn a_wave_within_the_tolerance_is_straight_and_the_reading_is_paid() {
        let curve = |high: f64| {
            let y = wave(high);
            let points: Vec<[f64; 3]> = y
                .iter()
                .zip(0_u8..)
                .map(|(y, k)| [0.0, *y, f64::from(k)])
                .collect();
            let knots = [[0.0; 8], [1.0; 8]].concat();
            let knots = scx_nurbs::KnotVector::new(7, knots).unwrap();
            Curve::Nurbs(
                scx_nurbs::NurbsCurve::new(knots, points, None)
                    .unwrap()
                    .into(),
            )
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let line = (Point3::ORIGIN, Vec3::Z);
        let read = |c: &Curve, budget: &mut Budget, stop: &Stop| {
            straight(c, over, line, 1e-5, budget, stop)
        };
        let (low, stop) = (curve(8e-6), Stop::new());
        assert!(low.line_within(over, 1e-5).is_none());
        assert!(read(&low, &mut Budget::unlimited(), &stop).unwrap());
        assert!(!read(&curve(1.2e-5), &mut Budget::unlimited(), &stop).unwrap());
        let few = read(&low, &mut Budget::new(12), &stop);
        assert!(matches!(few, Err(InsertError::Exhausted(_))), "{few:?}");
        stop.set();
        let halted = read(&low, &mut Budget::unlimited(), &stop);
        assert!(matches!(halted, Err(InsertError::Stopped)), "{halted:?}");
    }

    /// Two planes met within the tolerance all over the section are one, the one met first, in
    /// either order; two that part farther off are not, however near they are at the end.
    #[test]
    fn two_planes_are_one_only_over_the_whole_section() {
        let square = |x: f64| [[0.0, 0.0], [x, 0.0], [x, 9.0], [0.0, 9.0]];
        let over = |x: f64| square(x).map(|[x, y]| Vec3::new(x, y, 0.0));
        // z = high + tilt x, looking down, over the end of an edge that comes up along z
        let plane = |tilt: f64, high: f64| {
            let n = Vec3::new(tilt, 0.0, -1.0);
            let l = n.length();
            (n * (1.0 / l), -high / l)
        };
        let level = plane(0.0, 1.0);
        for (other, wide, first) in [
            // coplanar halves, and one a hair over the other
            (plane(0.0, 1.0), 1e5, Some(level)),
            (plane(0.0, 1.0 + 1e-7), 1e5, Some(level)),
            // the same heights at the end, 5e-7 apart at 1000 and 5e-5 at 100000
            (plane(5e-10, 1.0), 1e3, Some(level)),
            (plane(5e-10, 1.0), 1e5, None),
            (plane(-5e-10, 1.0), 1e3, Some(plane(-5e-10, 1.0))),
            (plane(-5e-10, 1.0), 1e5, None),
            // crossing within the section: the one met first at the nearest
            (plane(2e-9, 1.0 - 1e-6), 1e3, Some(plane(2e-9, 1.0 - 1e-6))),
            // apart, and at an angle
            (plane(0.0, 1.001), 10.0, None),
            (plane(0.05, 1.0), 10.0, None),
        ] {
            for pair in [[level, other], [other, level]] {
                let got = first_of(pair, -Vec3::Z, &over(wide), 1e-5).map(|k| pair[k]);
                assert_eq!(got, first, "{other:?} over {wide}");
            }
        }
        assert!(first_of([level, level], -Vec3::Z, &[], 1e-5).is_none());
    }

    /// The round of a right corner whose edge comes up along z to the origin, there at its start or its
    /// end `v`, its feet 1 long there along x and y; past it they grow by `grow` a millimetre.
    fn corner(body: &Brep, v_first: bool, grow: f64, kind: Kind) -> (Round, VertexId) {
        let edge = body.edges().next().unwrap();
        let len = 2.0;
        let (at_v, dir) = if v_first {
            (0.0, -Vec3::Z)
        } else {
            (len, Vec3::Z)
        };
        // the size at x along the edge
        let size = |x: f64| 1.0 - grow * (x - at_v).abs();
        let (s0, s1) = (size(0.0), size(len));
        let start = Point3::ORIGIN - dir * at_v;
        let feet = [Vec3::X, Vec3::Y].map(|f| f * s0);
        let law = |round| {
            // a parabola where the ball rolls: its bend is a hundredth of its size
            let bend = if round == LawRound::RollingBall {
                0.01
            } else {
                0.0
            };
            let values = [s0, 0.5 * (s0 + s1) - bend, s1];
            Law::new(Measure::Radius, round, &values, 0.0, 1.0 / len).unwrap()
        };
        let taper = match kind {
            Kind::Constant => None,
            Kind::Cone => {
                let grow = (s1 - s0) / (len * s0);
                let apex = start - dir * (1.0 / grow);
                let to_ball = start + feet[0] + feet[1] - apex;
                let (w, far) = (to_ball.normalized().unwrap(), to_ball.length());
                let half = scx_num::fmath::asin(s0 / far);
                let across = Vec3::from(w.cross(Vec3::X).normalized().unwrap());
                let frame = Frame::new(apex + *w * far, *w, across).unwrap();
                let radius = Length::from_mm(far * scx_num::fmath::tan(half));
                let cone = scx_surface::Cone::new(frame, radius, half, Sense::Forward).unwrap();
                Some(Taper::Cone { grow, len, cone })
            }
            Kind::Square | Kind::Rolling => {
                let square = kind == Kind::Square;
                let round = if square {
                    LawRound::CrossSection
                } else {
                    LawRound::RollingBall
                };
                Some(Taper::Net {
                    law: law(round),
                    r0: s0,
                    len,
                    square,
                })
            }
        };
        let r = Round {
            chain: 0,
            edge: edge.id(),
            ask: 0,
            start,
            dir,
            feet,
            circle: None,
            equal_chamfer: None,
            ends: [edge.start().id(), edge.end().id()],
            faces: [body.faces().next().unwrap().id(); 2],
            blend: None,
            turned: None,
            walls: [None; 2],
            taper,
            off: [false; 2],
            floors: [None; 2],
            note: None,
            arcs: Vec::new(),
            across: Vec::new(),
            beside: Vec::new(),
            landed: <[_; 2]>::default(),
        };
        let v = r.ends[usize::from(!v_first)];
        (r, v)
    }

    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Kind {
        Constant,
        Cone,
        Square,
        Rolling,
    }

    /// Two planes that a growing round meets are compared where its feet meet them, wider than at its
    /// end: planes 1 + 2x and 1 - e/2 + (2 + 0.85 e) x over the end are within the tolerance e at
    /// x = 1, where a round of one size meets them, and out to x = 1.6, but 1.2 e apart at x = 2, where
    /// the growing foot does. At either end of the edge, in either order.
    #[test]
    fn a_growing_round_meets_two_planes_past_its_section() {
        const E: f64 = 1e-5;
        let plane = |tilt: f64, high: f64| {
            let n = Vec3::new(tilt, 0.0, -1.0);
            let l = n.length();
            (n * (1.0 / l), -high / l)
        };
        let doc = Document::default();
        let body = made::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc)
            .unwrap()
            .body;
        let one = plane(2.0, 1.0);
        let [part, close] = [0.85, 0.2].map(|by| plane(2.0 + by * E, 1.0 - 0.5 * E));
        for kind in [Kind::Constant, Kind::Cone, Kind::Square, Kind::Rolling] {
            for v_first in [true, false] {
                let (r, v) = corner(&body, v_first, 0.2, kind);
                let ask = |pair: [(Vec3, f64); 2], budget: &mut Budget, stop: &Stop| {
                    let over = offsets(&r, v, &pair, budget, stop)?;
                    let d = at_end(&r, v).0;
                    let first = first_of(pair, d, &over.unwrap_or_default(), E);
                    Ok::<_, Halt>(first.map(|k| pair[k]))
                };
                let name = format!("{kind:?}, at its start {v_first}");
                let grows = kind != Kind::Constant;
                for (two, want) in [
                    (part, (!grows).then_some(part)),
                    (close, Some(close)),
                    (one, Some(one)),
                ] {
                    for pair in [[one, two], [two, one]] {
                        let got = ask(pair, &mut Budget::unlimited(), &Stop::new());
                        assert_eq!(got.unwrap(), want, "{name}: {two:?}");
                    }
                }
                // the foot as far out as it meets the plane 1 + 2x: at 1, or 1 + 0.2 (1 + 2x)
                let over = offsets(&r, v, &[one], &mut Budget::unlimited(), &Stop::new());
                let over = over.unwrap().unwrap();
                let far = over.iter().map(|h| h.x).fold(0.0, f64::max);
                assert_eq!(far >= 2.0 - 1e-12, grows, "{name}: {far}");
                assert!(far < 4.0, "{name}: {far}");
                // a plane as steep as the foot grows is not met
                let steep = plane(6.0, 1.0);
                let met = offsets(&r, v, &[steep], &mut Budget::unlimited(), &Stop::new());
                assert_eq!(met.unwrap().is_none(), grows, "{name}");
                assert_eq!(all_climb(&r, steep.0), kind != Kind::Cone, "{name}");
                if matches!(kind, Kind::Square | Kind::Rolling) {
                    let short = ask([one, part], &mut Budget::new(1), &Stop::new());
                    assert!(matches!(short, Err(Halt::Exhausted(_))), "{name}");
                    let stop = Stop::new();
                    stop.set();
                    let halted = ask([one, part], &mut Budget::unlimited(), &stop);
                    assert!(matches!(halted, Err(Halt::Stopped)), "{name}");
                }
            }
        }
    }

    /// A block with one of its straight edges trimmed on one side by a line of `spans` pieces: its
    /// faces, edges and box are the block's.
    fn finely_trimmed(spans: u32) -> Brep {
        let doc = Document::default();
        let side = Length::from_mm(20.0);
        let block = made::block(&Frame::WORLD, [side; 3], &doc).unwrap().body;
        let face = block.faces().next().unwrap().id();
        let mut draft = block.edit();
        let geom = &mut draft.face_mut(face).unwrap().loops[0].uses[0].geom;
        let UseGeom::Pcurve { curve, interval } = geom else {
            panic!("no trim");
        };
        let at = |k: u32| match k {
            0 => interval.min(),
            k if k == spans => interval.max(),
            k => interval.min() + interval.length() * f64::from(k) / f64::from(spans),
        };
        let points = (0..=spans).map(|k| curve.point(at(k))).map(|p| [p.x, p.y]);
        let mut knots = vec![at(0)];
        knots.extend((0..=spans).map(at));
        knots.push(at(spans));
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let line = scx_nurbs::NurbsCurve::new(knots, points.collect(), None);
        *curve = Curve2::Nurbs(Arc::new(line.unwrap()));
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The box of a body is paid for with all that a first reading of it reads, a trim of many pieces
    /// too, the same on a body read before. A grant one short, or one for few pieces given for many,
    /// and a stop on the way end it.
    #[test]
    fn a_box_is_paid_for_by_the_pieces_of_its_trims() {
        const FEW: u32 = 64;
        const MANY: u32 = 10_000;
        let read = |body: &Brep, limit: u64, late: Option<usize>| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            if let Some(k) = late {
                *LATE.lock().unwrap() = Some((key(&stop), k));
            }
            let got = pay_box(body, &mut budget, &stop);
            (got, budget.used())
        };
        let price = |spans: u32| {
            let body = finely_trimmed(spans);
            let [cold, warm] = [(); 2].map(|()| {
                let (got, used) = read(&body, u64::MAX, None);
                assert!(got.is_ok());
                used
            });
            assert_eq!(cold, warm, "{spans}");
            assert!(body.bounding_box().is_some());
            for body in [&body, &finely_trimmed(spans)] {
                assert!(read(body, cold, None).0.is_ok());
                let (short, _) = read(body, cold - 1, None);
                assert!(matches!(short, Err(Halt::Exhausted(_))), "{spans}");
            }
            cold
        };
        let (few, many) = (price(FEW), price(MANY));
        // the points and knots stored, at sixteen a unit
        assert!(many - few > u64::from(MANY - FEW) / 8, "{few} {many}");
        let (short, _) = read(&finely_trimmed(MANY), few, None);
        assert!(matches!(short, Err(Halt::Exhausted(_))));
        for after in [0, 5, 40] {
            let (got, used) = read(&finely_trimmed(MANY), u64::MAX, Some(after));
            assert!(matches!(got, Err(Halt::Stopped)), "{after}");
            assert!(used < many, "{after}: {used} of {many}");
        }
    }

    /// A block's upright edge whose corner is cut off below a plate that stands out past both its
    /// sides, the plate's part past y = 0 rising along x by `tilt`: both rails leave their sides
    /// at the plate. Level, both do at one plane, in either order of the sides; tilted, at two,
    /// which is refused.
    #[test]
    fn two_sides_end_at_one_plane_in_either_order() {
        for (tilt, one) in [(0.0, true), (0.05, false)] {
            run(Proofs::Prove, |cx| {
                let mm = Length::from_mm;
                let block = |at: [f64; 3], z: Vec3, x: Vec3, size: [f64; 3], cx: &Cx<'_>| {
                    let at = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
                    made::block(&at, size.map(mm), cx.doc).unwrap().body
                };
                let low = block([0.0; 3], Vec3::Z, Vec3::X, [10.0, 10.0, 6.0], cx);
                // the corner within 0.5 of (0, 0, 6) along each axis
                let n = Vec3::new(-1.0, -1.0, 1.0);
                let cut = block(
                    [-5.0, 3.5, 4.0],
                    n,
                    Vec3::new(1.0, -1.0, 0.0),
                    [12.0, 12.0, 4.0],
                    cx,
                );
                let low = boolean(&low, &cut, BooleanOp::Subtract, cx).unwrap().body;
                let past_x = block([-3.0, 0.0, 6.0], Vec3::Z, Vec3::X, [13.0, 10.0, 3.0], cx);
                let along = Vec3::new(1.0, 0.0, tilt);
                let up = Vec3::new(-tilt, 0.0, 1.0);
                let past_y = block([0.0, -3.0, 6.0], up, along, [9.0, 3.0, 2.0], cx);
                let body = boolean(&low, &past_x, BooleanOp::Union, cx).unwrap().body;
                let body = boolean(&body, &past_y, BooleanOp::Union, cx).unwrap().body;
                let edge = body.edges().find(|e| {
                    let ends = [e.start().point(), e.end().point()];
                    ends.iter()
                        .all(|q| q.x.abs() < 1e-6 && q.y.abs() < 1e-6 && q.z < 5.9)
                });
                let edge = edge.unwrap();
                let v = [edge.start(), edge.end()]
                    .into_iter()
                    .find(|v| (v.point().z - 5.5).abs() < 1e-6)
                    .unwrap()
                    .id();
                let feet = edge.fins().map(|f| {
                    let Surface::Plane(p) = body.face(f.face).unwrap().surface() else {
                        panic!("no plane");
                    };
                    let along_x = Vec3::from(p.frame().z()).y.abs() > 0.5;
                    let foot = if along_x { [1.2, 0.0] } else { [0.0, 1.2] };
                    (f.face, Point3::new(foot[0], foot[1], 5.5))
                });
                let feet = <[_; 2]>::try_from(feet.collect::<Vec<_>>()).unwrap();
                let read = |feet| {
                    let mut budget = Budget::unlimited();
                    past_support(
                        &body,
                        edge.id(),
                        v,
                        (feet, Grows::No),
                        &low,
                        1e-5,
                        &mut budget,
                        cx,
                    )
                    .unwrap()
                };
                let [a, b] = [feet, [feet[1], feet[0]]].map(read);
                assert_eq!(a, b);
                assert_eq!(a.is_ok(), one, "{tilt}: {a:?}");
                if let Ok(found) = a {
                    let (at, back) = found.unwrap();
                    assert!((at.z - 6.0).abs() < 1e-9 && (back + Vec3::Z).length() < 1e-9);
                }
            });
        }
    }

    /// A mouth that swells to 1.6 beside the edge and ends 0.5 from it takes a rail 1.2 off, which
    /// so ends on the mouth and not at the plate; a flat mouth between the same ends doesn't reach
    /// the rail, nor does the swollen one a rail 2 off.
    #[test]
    fn a_mouth_that_turns_back_takes_the_rail_on_the_way() {
        const SWOLLEN: Option<[f64; 2]> = Some([13.0, 5.75]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            // sizes over the last 5.5: 0.45 at the mouth's foot, growing by 0.3 in a millimetre, evenly or
            // bent, or shrinking: 0.45 + 0.3 x 0.5 is past the mouth, 0.5 wide
            let law = |values: &[f64]| {
                Law::new(Measure::Radius, LawRound::CrossSection, values, 0.0, 1.0).unwrap()
            };
            let (up, bent, down) = (
                law(&[0.45, 0.75]),
                law(&[0.45, 0.6, 0.76]),
                law(&[0.6, 0.3]),
            );
            for (row, (mouth, width, grows, ends)) in [
                (None, 1.2, Grows::No, true),
                (SWOLLEN, 1.2, Grows::No, false),
                (SWOLLEN, 2.0, Grows::No, true),
                (None, 0.45, Grows::No, false),
                (None, 0.45, Grows::Evenly(2.0 / 3.0), true),
                (None, 0.45, Grows::With(&up, 0.0, 1.0), true),
                (None, 0.45, Grows::With(&bent, 0.0, 1.0), true),
                (None, 0.6, Grows::No, true),
                (None, 0.6, Grows::Evenly(-0.5), false),
                (None, 0.6, Grows::With(&down, 0.0, 1.0), false),
            ]
            .into_iter()
            .enumerate()
            {
                run(proofs, |cx| {
                    let (body, edge, v, [side, _]) = waved(0.0, mouth, cx);
                    let line = (Point3::new(0.0, 10.0, 5.5), -Vec3::Z);
                    let mut budget = Budget::unlimited();
                    let beside = Beside { width, grows };
                    let got = side_reached(&body, (side, edge, v), line, beside, &mut budget, cx);
                    let got = got.unwrap();
                    assert_eq!(got.is_some(), ends, "{proofs:?} {width} at {row}");
                    if let Some(face) = got {
                        let n = crate::runout::outward(&body, face).unwrap();
                        assert!((n + Vec3::Z).length() < 1e-9);
                    }
                });
            }
        }
    }

    /// The search of a side for the blended edge is paid use by use, also where none is it, and a
    /// net's outline, box and poles before they are read. A grant one short and a stop on the way
    /// end each.
    #[test]
    fn the_searches_and_reads_are_paid_for() {
        let doc = Document::default();
        let sides: u32 = 64;
        let round = |k: u32| {
            let a = f64::from(k % sides) * core::f64::consts::TAU / f64::from(sides);
            Point2::new(9.0 * scx_num::fmath::cos(a), 9.0 * scx_num::fmath::sin(a))
        };
        let outline = (0..sides).map(|k| Segment::line(round(k), round(k + 1)));
        let body = run(Proofs::Prove, |cx| {
            let region = Region::new(outline.collect(), vec![], cx.doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
            scx_make::extrude(&region, &Frame::WORLD, span, cx)
                .unwrap()
                .body
        });
        let cap = body.faces().find(|f| f.uses().count() == 64).unwrap().id();
        let upright = body
            .edges()
            .find(|e| e.fins().all(|f| f.face != cap))
            .unwrap();
        let (edge, v) = (upright.id(), upright.start().id());
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let net = twin.faces().find(|f| f.uses().count() == 64).unwrap().id();
        let line = (upright.start().point(), Vec3::Z);
        let search = |budget: &mut Budget, cx: &Cx<'_>| {
            let beside = Beside {
                width: 1.0,
                grows: Grows::No,
            };
            side_reached(&body, (cap, edge, v), line, beside, budget, cx).map(|f| f.is_some())
        };
        let read = |budget: &mut Budget, cx: &Cx<'_>| {
            plane_of(&twin, net, Vec3::Z, 1e-5, budget, cx.stop).map(|p| p.is_some())
        };
        let asks: [(Read<'_>, bool, u64); 2] = [(&search, false, 64), (&read, true, 64 + 64 * 64)];
        for (ask, found, least) in asks {
            let call = |limit: u64, late: Option<usize>| {
                let settings = Settings::new();
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let mut budget = Budget::new(limit);
                if let Some(k) = late {
                    *LATE.lock().unwrap() = Some((key(&stop), k));
                }
                let got = ask(&mut budget, &cx);
                (got, budget.used())
            };
            let (got, work) = call(u64::MAX, None);
            assert_eq!(got.unwrap(), found);
            assert!(work >= least, "{work}");
            for limit in [0, 40, work - 1] {
                let (got, _) = call(limit, None);
                assert!(
                    matches!(got, Err(InsertError::Exhausted(_))),
                    "{limit}: {got:?}"
                );
            }
            let (got, used) = call(u64::MAX, Some(40));
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
            assert_eq!(used, 40);
        }
    }
}
