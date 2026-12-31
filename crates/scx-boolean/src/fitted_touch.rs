// Written for solidcorex. Apache-2.0.
//! Where a fitted edge touches a face that one of the edge's own walls touches along a line: two holes
//! side by side through a post, the first one's rim against the second one's wall.
//!
//! The rim is a NURBS curve within its recorded accuracy of the two walls' true section, so its nearest
//! place to the other wall is known across the touch as well as the curve is, and along it far worse: by
//! `sqrt(2 e / k)` at most for an error `e` and a curvature `k` between them, 3e-5 mm for a rim 5e-6 off.
//! The walls' own touch is a line in closed form, and stage 4 answers the pair with it. A vertex at the
//! rim's nearest place stands beside that line: the pieces of the rim about it lie past each other in the
//! new wall, and the body is refused, or is built with the corner out of place.
//!
//! The three surfaces meet in one place, where the walls' line crosses the edge's other wall. That place is
//! the touch, and the edge's is its foot there. The surfaces know nothing of the face's trim: the touch is
//! moved only where the whole way there is proved to lie on one patch of the face ([`one_patch`]).
//!
//! Walls with no such line in closed form are left as they are read: of two holes, a cylinder beside one
//! stored as a net is such a pair.
//!
//! The rim's error also hides a touch. Two walls a gap apart under the coincidence are one along the line,
//! and a rim that stands off its own wall on the far side passes the other by the gap and its error: past
//! the coincidence, where no contact is read. The line then ended at no point, and the cut was refused.
//! [`missed`] reads such an edge once more, its recorded accuracy allowed for, and takes the touch only
//! where the walls there are proved nearer than the resolution.

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, PoisonError};

use scx_brep::{Edge, EdgeShape, Face, FaceId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::round_up;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection, IntersectionCurve};
use scx_surface::{
    Closed, Contact as HitContact, CurveSurfaceHit, Surface, SurfaceError, intersect_curve,
};

use crate::contact::{Parts, Scanned, Touched, on_the_face, pair_accuracy};
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::top_speed;
use crate::geom::{EdgeFoot, Operands, Side, edge_foot_by_span, pay, recorded, surface_foot};
use crate::guard::{closed_form_curve_origin, coords_rounding, feet_rounding, inf_norm};
use crate::returning::{beyond, proved, rims_clear};

/// The most steps the line's crossing with the other wall is solved in: from a start beside it each
/// squares the error.
const STEPS: usize = 8;

/// The share of the reach a step is the last one within: the error it leaves is of its square. Places
/// nearer than that are one, and distances that near each other are equal.
pub(crate) const NEAR: f64 = 1e-4;

/// The least cosine between the normals of two walls beside a line they touch along. Beside it they
/// turn by some `sqrt(2 e k)`, so walls 60 degrees apart there touch along no line this near unless the
/// hole is of the reach's own size.
const LEVEL: f64 = 0.5;

/// A touch placed by the three surfaces: the place, and its foot on the edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Placed {
    /// The edge's parameter the touch was found at.
    pub(crate) from: f64,
    /// Where the walls' line of touch crosses the edge's other wall.
    pub(crate) at: Point3,
    /// Its foot on the touched face.
    pub(crate) uv: Point2,
    /// Its foot on the edge.
    pub(crate) foot: EdgeFoot,
}

/// What one wall says of a touch. No line of touch and a tie are two answers: the first leaves the touch to the
/// edge's other wall, the second to neither, as that wall's place excludes none of the tied ones.
#[derive(Debug, Clone, PartialEq)]
enum Among<T> {
    /// No line of touch there, or one that crosses nothing here.
    No,
    /// One place.
    One(T),
    /// Several, and nothing says which is meant.
    Open,
}

/// A place beside the touch that was found, as it is held against another.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Place {
    at: Point3,
    /// From the touch that was found to here, taken before the coordinates are added where it can be.
    by: Vec3,
    /// What `by` is allowed for the rounding of the coordinates it was read at: to first order, not a proof of
    /// the error of a crossing's root. It only keeps places from being taken for one.
    loose: f64,
}

/// Which of `places` stands for all of them: they agree within the stated allowances, no more than `apart` from
/// each other in a box of that diagonal with [`Place::loose`] counted. It is the least by its numbers, so the order they are read in
/// decides nothing. A single one stands for itself. None where they may be apart, or there is none.
fn one_place(places: &[Place], apart: f64) -> Option<usize> {
    if places.len() < 2 {
        return places.len().checked_sub(1);
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    let mut loose = 0.0_f64;
    for x in places {
        for ((lo, hi), x) in lo.iter_mut().zip(&mut hi).zip([x.by.x, x.by.y, x.by.z]) {
            *lo = lo.min(x);
            *hi = hi.max(x);
        }
        loose = loose.max(x.loose);
    }
    let [lo, hi] = [lo, hi].map(|[x, y, z]| Vec3::new(x, y, z));
    let read = places
        .iter()
        .all(|x| x.by.length().is_finite() && x.loose.is_finite());
    let one = read && (hi - lo).length() + 2.0 * loose <= apart;
    let key = |x: &Place| [x.by.x, x.by.y, x.by.z, x.at.x, x.at.y, x.at.z];
    let least = places.iter().enumerate().min_by(|(_, a), (_, b)| {
        let by = key(a).into_iter().zip(key(b)).map(|(a, b)| a.total_cmp(&b));
        by.fold(std::cmp::Ordering::Equal, std::cmp::Ordering::then)
    });
    least.map(|x| x.0).filter(|_| one)
}

/// How far a point `p` read on `c` can be off by rounding: `otherwise` where the curve is no closed form.
fn loose_on(c: &Curve, p: Point3, otherwise: f64) -> f64 {
    closed_form_curve_origin(c).map_or(otherwise, |o| coords_rounding(inf_norm(p), inf_norm(o)))
}

/// Where the fitted edge `ed` of `side`, read as touching the face `other` at `t`, touches it by the
/// surfaces (see the module). `None` for an exact edge, where no wall of the edge touches `other` along a
/// curve in closed form, and where that place is none of this touch's: off the edge, or with a place
/// between the two farther than `reach` from `other`. Nor where both walls touch `other` and give two
/// places, nor where one touches it along lines as near that do ([`Among::Open`]), whatever the other wall says:
/// nothing here says which is meant. The touch then stays where it was found.
///
/// Placed here or left, under either proof mode, the touch is a contact on a curved NURBS edge and the pieces
/// of that edge owe [`Owed::NurbsEdgeFoot`](scx_num::cert::Owed::NurbsEdgeFoot): a touch left where it was
/// found is a debt on the body, never a silent answer.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]; [`pair_accuracy`]'s and the feet's.
// perf: per tangent hit of a fitted edge up to four feet; the closed form of `other` with each of the edge's
// two walls that is level with it there, and a few feet more where they touch.
pub(crate) fn placed(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    (curve, t): (&Curve, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, BooleanError> {
    if !matches!(curve, Curve::Nurbs(_))
        || recorded(ed.accuracy()).is_none_or(|a| a.length().mm() <= 0.0)
    {
        return Ok(None);
    }
    let mut fins = ed.fins();
    let (Some(p), Some(q), None) = (fins.next(), fins.next(), fins.next()) else {
        return Ok(None);
    };
    let (Some(p), Some(q)) = (ops.of(side).face(p.face), ops.of(side).face(q.face)) else {
        return Ok(None);
    };
    let near = (curve.point(t), reach * NEAR);
    let by = (ops, side, touched);
    let mut walls = [(Among::No, q), (Among::No, p)];
    for ((lines, _), own) in walls.iter_mut().zip([p, q]) {
        *lines = touch_of(by, own, other, near, budget, stop)?;
    }
    placed_by((ed, side), other, (curve, t), &walls, reach, budget, stop)
}

/// [`placed`] by the two walls of the edge: for each the lines `other` touches it along, and the wall across the
/// edge from it, which they cross.
fn placed_by(
    (ed, side): (Edge<'_>, Side),
    other: Face<'_>,
    (curve, t): (&Curve, f64),
    walls: &[(Among<Vec<Curve>>, Face<'_>); 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, BooleanError> {
    let from = curve.point(t);
    let mut places = Vec::with_capacity(2);
    for (lines, third) in walls {
        let lines = match lines {
            Among::No => continue,
            Among::Open => return Ok(None),
            Among::One(lines) => lines,
        };
        match one_crossing((lines, from), (*third, side), reach, budget, stop)? {
            Among::No => {}
            Among::Open => return Ok(None),
            Among::One(tied) => places.push(tied),
        }
    }
    // Every place of a wall that has one goes on to the end: near the one that stands for its wall is not near
    // the rest of them. The least of all of them is the least of its own wall, so that one alone has a foot. Where
    // it misses the edge the others of its wall may not, and could speak against the other wall: only a wall with
    // a single place is left out for a miss.
    let (mut found, mut feet) = (Vec::new(), Vec::new());
    for tied in places {
        let least = one_place(&tied, reach * NEAR);
        let Some(x) = least.and_then(|i| tied.get(i)) else {
            return Ok(None);
        };
        let alone = tied.len() == 1;
        let Some(foot) = edge_foot_by_span(ed, side, x.at, reach, budget, stop)? else {
            if alone {
                continue;
            }
            return Ok(None);
        };
        // One touch: the edge stays by the wall from the one place to the other.
        let one = match Extent1d::new(t.min(foot.t), t.max(foot.t)) {
            Some(run) => proved(curve, run, other.surface(), reach, budget, stop)?,
            None => foot.t == t,
        };
        if one {
            feet.extend((0..tied.len()).map(|i| (Some(i) == least).then_some(foot)));
            found.extend(tied);
        } else if !alone {
            return Ok(None);
        }
    }
    let Some(i) = one_place(&found, reach * NEAR) else {
        return Ok(None);
    };
    let (Some(x), Some(Some(foot))) = (found.get(i), feet.get(i)) else {
        return Ok(None);
    };
    let (uv, ..) = surface_foot(other, side.other(), x.at, budget, stop)?;
    Ok(Some(Placed {
        from: t,
        at: x.at,
        uv,
        foot: *foot,
    }))
}

/// Whether the fitted edge `ed` comes from where the touch `x` was found to where it is placed on one patch
/// of the face `other`: within `reach` of its surface all the way, with no edge that ends the face and no
/// vertex of it, a seam's end or a pole, in the ball about the way. A place no more than `reach` off the
/// way, as the seam's is, lies in that ball. One left open is a no. A way that lies in a window whole is on
/// one patch as well: the face test at the end of it leaves the touch out, as it would have at its start.
///
/// The surfaces place a touch without the face's trim: past a window in the face, or in one, it would be
/// lost with the touch it was found as.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
// perf: per touch placed so, one gap search and one distance from each edge that ends the face.
pub(crate) fn one_patch(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    x: &Placed,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, .. } = ed.shape() else {
        return Ok(false);
    };
    let Some(run) = Extent1d::new(x.from.min(x.foot.t), x.from.max(x.foot.t)) else {
        return Ok(false);
    };
    pay(1, budget, stop)?;
    let ball = round_up(round_up(top_speed(curve, run) * round_up(run.length())) + reach);
    if !ball.is_finite() {
        return Ok(false);
    }
    let (p, fside) = (curve.point(x.from), side.other());
    let mut scanned = Scanned::default();
    if let Some(parts) = touched.parts(fside, other.id()) {
        for v in &parts.vertices {
            stop.check()?;
            scanned.pass(1, budget)?;
            let clear = ops.of(fside).vertex(*v).is_some_and(|v| {
                let own = recorded(v.accuracy()).map_or(0.0, |a| a.length().mm());
                beyond(v.point(), p, round_up(ball + own))
            });
            if !clear {
                return Ok(false);
            }
        }
    }
    Ok(rims_clear(
        ops,
        (fside, other),
        None,
        (p, ball),
        &mut scanned,
        budget,
        stop,
    )? && proved(curve, run, other.surface(), reach, budget, stop)?)
}

/// The touches of the fitted edge `ed` of `side` with the face `other` that `hits`, read at `reach`, leave
/// out: the two walls touch, and the edge, held up to its recorded accuracy off its own wall, passes
/// the other one farther off than `reach`. `surface` over `over` is the face as it is read. Each is where
/// the surfaces and the face's trim place it ([`on_the_face`]), in the order of the edge's parameter,
/// and two at one place are one: the place in space, as in
/// [`placed_by_surfaces`](crate::contact::placed_by_surfaces).
///
/// # Errors
///
/// As [`placed`], and the intersector's by `failed`; every search is on `budget`.
// perf: per fitted edge and face whose boxes meet, the closed form of the face with each of the edge's
// walls but for leaning cylinders; the edge is read against the face once more only where one of them
// touches it. A touch found is held against the hit on either side of it, not against each. Beside a net a pair
// is paid its poles, and the product of the profiles' only where both walls have one (PF12845).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
pub(crate) fn missed(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    (curve, interval): (&Curve, &Extent1d),
    (surface, over): (&Surface, &Extent2d),
    hits: &[CurveSurfaceHit],
    reach: f64,
    failed: impl Fn(SurfaceError) -> BooleanError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Placed>, BooleanError> {
    let mut out = Vec::new();
    let Some(off) = recorded(ed.accuracy()).map(|a| a.length().mm()) else {
        return Ok(out);
    };
    if !matches!(curve, Curve::Nurbs(_)) || off <= 0.0 {
        return Ok(out);
    }
    let mut walls = Vec::new();
    for own in ed.fins().filter_map(|fin| ops.of(side).face(fin.face)) {
        pay(1, budget, stop)?;
        if !leaning(own.surface(), other.surface())
            && !touches_of((ops, side, touched), own, other, budget, stop)?.is_empty()
        {
            walls.push(own);
        }
    }
    let wide = reach + off;
    let Some(res) = Resolution::new(Length::from_mm(wide)).filter(|_| !walls.is_empty()) else {
        return Ok(out);
    };
    let found =
        intersect_curve(curve, interval, surface, over, res, budget, stop).map_err(failed)?;
    pay((hits.len() + found.len()) as u64 / 64, budget, stop)?;
    let had = runs(hits);
    for h in found {
        let CurveSurfaceHit::Point {
            t,
            contact: HitContact::Tangent,
            ..
        } = h
        else {
            continue;
        };
        // One the hits have: the edge stays by the face from there to here. Any way to a farther hit on a
        // side holds the way to the nearest, so that one is asked alone. That is the geometry: an enclosure that
        // fails need not be monotone under restriction, so the proof over the shorter way can be left open where one
        // over the longer closes. The touch is then read as one more.
        if had_at(&had, (curve, t), other.surface(), wide, budget, stop)? {
            continue;
        }
        // A tie at either wall places none, so it adds none ([`Among::Open`]).
        let at = placed(
            (ops, side, touched),
            ed,
            other,
            (curve, t),
            wide,
            budget,
            stop,
        )?;
        let at = match at {
            Some(at) => {
                let read = (recorded(ed.accuracy()), wide);
                on_the_face(ops, touched, (side, ed), other, at, read, budget, stop)?
            }
            None => None,
        };
        let Some(x) = at else {
            continue;
        };
        // Only walls nearer than the resolution, past the rounding of copies: at the resolution they
        // may be two.
        let zone = ops.a.resolution().zone().mm();
        let bar = zone - (ops.coincidence(None, None) - zone);
        let on = other.surface().point(x.uv);
        for own in &walls {
            let (_, foot, _) = surface_foot(*own, side, x.at, budget, stop)?;
            if foot.distance(on) < bar {
                out.push(x);
                break;
            }
        }
    }
    out.sort_by(|a, b| a.foot.t.total_cmp(&b.foot.t));
    out.dedup_by(|x, kept| x.at.distance(kept.at) <= wide * NEAR);
    Ok(out)
}

/// Where the edge has `hits`: each a run of its parameter, in the order of their starts, with the farthest
/// end of it and of those before it.
fn runs(hits: &[CurveSurfaceHit]) -> Vec<[f64; 2]> {
    let mut runs: Vec<[f64; 2]> = hits
        .iter()
        .map(|h| match *h {
            CurveSurfaceHit::Point { t, .. } => [t, t],
            CurveSurfaceHit::Overlap { t } => [t.min(), t.max()],
        })
        .collect();
    runs.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut end = f64::NEG_INFINITY;
    for [_, to] in &mut runs {
        end = end.max(*to);
        *to = end;
    }
    runs
}

/// Whether one of `runs` ([`runs`]) holds the place `t` of `curve`, or the curve is proved within `wide` of
/// `surface` from the nearest on either side to there.
fn had_at(
    runs: &[[f64; 2]],
    (curve, t): (&Curve, f64),
    surface: &Surface,
    wide: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    pay(1, budget, stop)?;
    let (before, after) = runs.split_at(runs.partition_point(|r| r[0] <= t));
    let before = before.last().map(|r| r[1]);
    if before.is_some_and(|to| to >= t) {
        return Ok(true);
    }
    let sides = [
        before.and_then(|to| Extent1d::new(to, t)),
        after.first().and_then(|r| Extent1d::new(t, r[0])),
    ];
    for run in sides.into_iter().flatten() {
        if proved(curve, run, surface, wide, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `a` and `b` are cylinders whose axes lean from each other by 30 degrees and more: along a line of
/// touch both walls have one normal, square to both axes, so these touch at a point at most. Their closed
/// form is the dearest of all, and most holes through a round wall cross it so.
fn leaning(a: &Surface, b: &Surface) -> bool {
    let (Surface::Cylinder(a), Surface::Cylinder(b)) = (a, b) else {
        return false;
    };
    let [m, n] = [a, b].map(|k| k.frame().z().as_vec());
    m.cross(n).length() >= 0.5
}

/// The lines a face of `a` and one of `b` touch along ([`touches_of`]), each pair read once for the
/// operation. A memo of what the operands decide.
#[derive(Debug, Default)]
pub(crate) struct TouchMemo(Mutex<TouchLines>);

type TouchLines = BTreeMap<(FaceId, FaceId), Arc<[Curve]>>;

impl TouchMemo {
    fn read(&self) -> std::sync::MutexGuard<'_, TouchLines> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }
}

impl Clone for TouchMemo {
    fn clone(&self) -> Self {
        Self(Mutex::new(self.read().clone()))
    }
}

impl PartialEq for TouchMemo {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

/// The curves the faces `own` of `side` and `other` touch along, as stage 4 reads the pair.
// perf: the closed form reads a wall's whole net, and the edges round one wall ask the same pair again and
// again (a thread's shell: 378 asks of 33 pairs): each pair is read, and paid for, once (`PF12845`).
fn touches_of(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    own: Face<'_>,
    other: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Arc<[Curve]>, BooleanError> {
    // A face stage 2 does not hold is in no pair of stage 4's.
    let (Some(mine), Some(theirs)) = (
        touched.parts(side, own.id()),
        touched.parts(side.other(), other.id()),
    ) else {
        return Ok(Arc::default());
    };
    let faces = match side {
        Side::A => [(own, mine), (other, theirs)],
        Side::B => [(other, theirs), (own, mine)],
    };
    let [(a, _), (b, _)] = faces;
    pay(1, budget, stop)?;
    let key = (a.id(), b.id());
    let known = touched.touch_lines().read().get(&key).map(Arc::clone);
    if let Some(known) = known {
        return Ok(known);
    }
    let (Some(ae), Some(be)) = (a.uv_box(), b.uv_box()) else {
        return Ok(Arc::default());
    };
    let (sa, sb) = (a.surface(), b.surface());
    pay(price([sa, sb]), budget, stop)?;
    let crossed = analytic::profile_pairs(sa, sb, ops.a.resolution());
    pay(crossed, budget, stop)?;
    pay(records([mine, theirs]), budget, stop)?;
    let read = pair_accuracy(ops, faces, budget, stop)?;
    let met = ops.closed_form_unless_one([sa, sb], [&ae, &be], read)?;
    let curves = match met {
        Closed::Solved(Intersection::Pieces { curves, .. }) => curves,
        _ => Vec::new(),
    };
    let touch = |c: IntersectionCurve| (c.contact == analytic::Contact::Tangent).then_some(c.curve);
    let lines: Arc<[Curve]> = curves.into_iter().filter_map(touch).collect();
    touched.touch_lines().read().insert(key, Arc::clone(&lines));
    Ok(lines)
}

/// The curve of [`touches_of`] nearest to `from`,
/// with those as near at the same place ([`nearest_ones`]).
fn touch_of(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    own: Face<'_>,
    other: Face<'_>,
    (from, apart): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Among<Vec<Curve>>, BooleanError> {
    if !level([(own, side), (other, side.other())], from, budget, stop)? {
        return Ok(Among::No);
    }
    let lines = touches_of((ops, side, touched), own, other, budget, stop)?;
    let several = lines.len() > 1;
    let mut feet: Vec<(Place, Curve)> = Vec::new();
    for curve in lines.iter().cloned() {
        let Some(s) = nearest(&curve, from, budget, stop)? else {
            // One of several with no foot to hold against the others' leaves them undecided.
            if several {
                return Ok(Among::Open);
            }
            continue;
        };
        let at = curve.point(s);
        let (by, loose) = (at - from, loose_on(&curve, at, apart));
        feet.push((Place { at, by, loose }, curve));
    }
    Ok(nearest_ones(feet, apart))
}

/// The curves of `feet`, each its foot and the curve, that may be no more than `apart` farther than the nearest.
/// [`Among::Open`] where the places of these may be apart ([`one_place`]): nothing says which is meant. Every
/// one is held against the rest, so the order they are read in decides nothing.
fn nearest_ones(mut feet: Vec<(Place, Curve)>, apart: f64) -> Among<Vec<Curve>> {
    let far = |x: &(Place, Curve)| (x.0.by.length(), x.0.loose);
    let least = feet.iter().map(far).map(|(d, loose)| d + loose);
    let Some(least) = least.min_by(f64::total_cmp) else {
        return Among::No;
    };
    feet.retain(|x| {
        let (d, loose) = far(x);
        d - loose <= least + apart
    });
    let (places, curves): (Vec<_>, Vec<_>) = feet.into_iter().unzip();
    match one_place(&places, apart) {
        Some(_) => Among::One(curves),
        None => Among::Open,
    }
}

/// Whether two walls stand level at `p`, nearly enough to touch beside it ([`LEVEL`]). Where one has no
/// normal the walls themselves are asked.
fn level(
    walls: [(Face<'_>, Side); 2],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mut normals = [None; 2];
    for (n, (face, side)) in normals.iter_mut().zip(walls) {
        stop.check()?;
        let (uv, ..) = surface_foot(face, side, p, budget, stop)?;
        *n = face.surface().normal(uv, [Approach::Above; 2]);
    }
    let [Some(m), Some(n)] = normals else {
        return Ok(true);
    };
    Ok(m.as_vec().dot(n.as_vec()).abs() >= LEVEL)
}

/// What reading two walls for their closed form is paid: a unit, and one a pole of each stored as a net.
/// Where their profiles are crossed piece by piece, [`analytic::profile_pairs`] is paid beside it.
fn price(walls: [&Surface; 2]) -> u64 {
    let [a, b] = walls.map(|s| s.net().map_or(0, |n| n.points().points().len() as u64));
    1 + a + b
}

/// What [`pair_accuracy`] reads of two faces: each wide vertex of one beside each wide edge of the
/// other, 64 a unit.
fn records([a, b]: [&Parts; 2]) -> u64 {
    let read = |x: &Parts, y: &Parts| {
        x.wide_edges.len() as u64 + x.wide.len() as u64 * (1 + y.wide_edges.len() as u64)
    };
    (read(a, b) + read(b, a)) / 64
}

/// The parameter of the foot of `p` on the whole of `c`; `None` where the curve gives none.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
fn nearest(
    c: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    pay(1, budget, stop)?;
    match c.invert_within(p, None, budget, stop) {
        Ok(inv) => Ok(Some(inv.foot().at)),
        Err(CurveError::Exhausted(x)) => Err(BooleanError::of_budget(x)),
        Err(CurveError::Stopped) => Err(BooleanError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// Where `lines`, all as near to `from` at one place, cross the wall of `third` beside it. That place is off the
/// wall by as much as the edge is, so lines that lean from each other there can cross it apart:
/// [`Among::Open`] then, and where one of several does not cross it. All of the places, as they are held against
/// the other wall's too.
fn one_crossing(
    (lines, from): (&[Curve], Point3),
    (third, side): (Face<'_>, Side),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Among<Vec<Place>>, BooleanError> {
    let mut places = Vec::with_capacity(lines.len());
    for line in lines {
        match crossing((line, from), (third, side), reach, budget, stop)? {
            Some(x) => places.push(x),
            None if lines.len() > 1 => return Ok(Among::Open),
            None => return Ok(Among::No),
        }
    }
    Ok(match one_place(&places, reach * NEAR) {
        Some(_) => Among::One(places),
        None if places.is_empty() => Among::No,
        None => Among::Open,
    })
}

/// Where `line` crosses the wall of `third`, beside `from`.
fn crossing(
    (line, from): (&Curve, Point3),
    (third, side): (Face<'_>, Side),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Place>, BooleanError> {
    let Some(mut s) = nearest(line, from, budget, stop)? else {
        return Ok(None);
    };
    // The one wall here no earlier step need have read: paid for alike, read before or not.
    (third.read_region_within(budget, stop)).map_err(|e| match e {
        CurveError::Exhausted(x) => BooleanError::of_budget(x),
        CurveError::Stopped => BooleanError::Cancelled,
        _ => BooleanError::Defect(BooleanDefect::NoUvBox {
            operand: side.operand(),
            face: third.id(),
        }),
    })?;
    for _ in 0..STEPS {
        pay(1, budget, stop)?;
        let j = line.jet::<1>(s, Approach::Above);
        let (uv, foot, off) = surface_foot(third, side, j.point, budget, stop)?;
        let Some(n) = third.surface().normal(uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let step = (foot - j.point).dot(n.as_vec()) / j.d[0].dot(n.as_vec());
        if !step.is_finite() {
            return Ok(None);
        }
        let next = s + step;
        if (step * j.d[0].length()).abs() <= reach * NEAR {
            // Along the line a rounding counts for as much more as the line is flat to the wall: a first-order
            // allowance, not a proof of the root's error.
            let lean = (j.d[0].dot(n.as_vec()) / j.d[0].length()).abs();
            let read = loose_on(line, j.point, reach * NEAR) + feet_rounding([third; 2], j.point);
            return Ok((off <= reach).then(|| Place {
                at: line.point(next),
                by: (j.point - from) + j.d[0] * step,
                loose: read / lean,
            }));
        }
        s = next;
    }
    Ok(None)
}

#[cfg(test)]
#[path = "fitted_touch_tests.rs"]
mod tests;
