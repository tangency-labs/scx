// Written for solidcorex. Apache-2.0.
//! The uv route of [`imprint_curves`](super::imprint_curves) (`PF105`; the pin's
//! `split_face_by_curves` through `merge_curves_on_surface`, which classifies each curve
//! against the face in its uv): curves on a face whose surface is not a plane.
//!
//! 1. **Each curve's pcurve.** The curve over its [`Cut`]'s span gets its pcurve on the
//!    face's surface at the curve's own parameter ([`fit_pcurve`]: exact where the surface
//!    has a closed form for it, else a B-spline whose 3-D gap from the curve is certified
//!    within the zone). A curve the fit proves farther than that from the surface is
//!    [`CutRefusal::OffFace`]; one with no pcurve in one piece (it crosses the surface's
//!    seam or a pole) is [`CutUnsupported::Pcurve`]. A line, parabola or hyperbola needs an
//!    interval here: a whole one has no end on a curved face to fit to.
//! 2. **Where they meet.** Each pcurve is met with every use's pcurve of the face's loops
//!    (the boundary, at the edge's own parameter) and with every later curve's, by halving
//!    both parameter ranges: a pair of ranges whose certified boxes
//!    ([`Curve2::enclose_over`]) stand apart by more than the zone's reach in uv holds no
//!    meet; a pair whose interval Jacobian `[a'(S), -b'(T)]` has a determinant clear of 0
//!    holds at most one (the difference map is one-to-one there), found by Newton's method
//!    and kept when its two points on the surface are within the coincidence. A pair that
//!    stays singular (a touch, or a shared stretch) is [`CutUnsupported::Undecided`]. Two
//!    lines along one line that only share an end meet there and nowhere else
//!    (`end_to_end`, `PF937`). Two curves of any kind that share an end and are proved to
//!    leave it to opposite sides (a chain's rail continued from one piece onto the next,
//!    tangent at the joint, `PF2558`) meet there and nowhere near it (`shared_end`); only
//!    the rest of their ranges is halved. So do two lines, circles or NURBS curves that leave
//!    it the same way, tangent, and are proved to bend apart (`bends_apart`, `PF8635`: the
//!    cut of a round by a base its foot runs past ends on the base's rim along it, at both of
//!    its ends), with the one other crossing a gap at the end opens (`PF8924`), and so does one
//!    of them that ends inside the other, along it (`inside_end`).
//!    A curve that ends on another it runs along there (a
//!    round's section, tangent to the rim its rail leaves by, `PF7501`) meets it at that end
//!    alone where their curvatures are proved to part them (`touch`).
//!    A curve whose end lies on a line inside its span and leaves it along it, to one side,
//!    meets it at that end alone as far as it is proved to move off it (`touching_end`, `PF9048`).
//!    On a surface with a period the second of a pair is met at every whole period at which
//!    its reach comes to the first's (`lifted_meets`, `PF7147`): the seam is crossed, and
//!    which side of it a curve starting on it is written on decides nothing.
//!    Two curves that come to their meet at a shallow angle are within the coincidence of each
//!    other before it: every place found there is the one meet (`once_met`, `PF11574`).
//!    This pair search runs in the local coordinates of an analytic surface (`at_home`), so a
//!    turned body's curves are told apart as the body's as it stands. An open curve's end that
//!    hangs in the face, itself and its image within the coincidence of one place of an edge,
//!    is on that edge (`landed`), as on the plane's route.
//! 3. **What is kept.** Between consecutive meets a stretch is kept when its middle lies
//!    inside the face ([`scx_brep::Face::contains_uv`], proved); a curve with nothing kept is
//!    [`CutRefusal::Misses`], an open end inside the face that meets nothing
//!    [`CutRefusal::Dangles`]. A closed curve other than a circle is cut at its start too,
//!    so each piece is one interval of its parameter.
//! 4. **The imprint** is the plane route's ([`super::imprint_kept`]): each meet a merged
//!    point on the face's vertex, on the edge it was met on at the edge's parameter, or
//!    inside the face; each kept stretch a section with its pcurve; stage 5 cuts the face.
use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::pcurve::moved_by_periods;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, UseGeom, UvSide, VertexId};
use scx_curve::{Curve, Curve2, CurveError, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, numerator_off};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Cone, Cylinder, PcurveAim, PcurveFit, PcurveFitError, Plane, Sphere, Surface, Torus, fit_pcurve,
};

use super::{
    Cut, CutRefusal, CutUnsupported, Imprinted, Piece, coincidence, imprint_kept, nearest_vertex,
    one_more,
};
use crate::contact::On;
use crate::error::{BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::curve_failed;
use crate::points::Point;

/// The most halvings of a pair of ranges before a singular pair is not answered.
const DEPTH: u32 = 40;

/// The most pairs of ranges one meeting of two curves looks at.
const PAIRS: usize = 20_000;

/// The most pairs of whole periods one meeting of two curves is looked at in.
const LIFTS: f64 = 20_000.0;

/// `2^53`: below it every whole number is an `f64`, and one more is the next one.
const WHOLE: f64 = 9_007_199_254_740_992.0;

/// The most Newton steps for one meet.
const STEPS: usize = 40;

/// The most the sine between two lines may be for them to count as along one line.
const PARALLEL: f64 = 1e-12;

/// The most a curve's end may be off a line to be on it ([`touching_end`]), of the coincidence. One
/// farther off is the search's, and [`landed`]'s, which reads the curve itself and not its image.
const ON_LINE: f64 = 0.01;

/// One curve read in the face's uv.
struct Read {
    curve: Curve,
    span: Extent1d,
    /// A circle or an ellipse over a whole turn.
    turn: bool,
    /// Another curve whose ends are one point, over its span (given or its whole).
    closed: bool,
    pcurve: Curve2,
    /// The uv box the pcurve reaches over the span ([`reach_of`]).
    reach: Option<Extent2d>,
}

/// One use of the face's loops in uv: its pcurve over its edge's interval.
struct Rim {
    edge: EdgeId,
    pcurve: Curve2,
    t: Extent1d,
    /// The uv box the pcurve reaches over `t` ([`reach_of`]).
    reach: Option<Extent2d>,
}

/// A merged point of the cut: in uv, in space, and the face's edges it lies on.
struct Mark {
    uv: Point2,
    at: Point3,
    edges: Vec<(EdgeId, f64)>,
}

const fn refuse(c: CutRefusal) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::Cut(c))
}

const fn unsupported(c: CutUnsupported) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Cut(c))
}

/// Curves `curves` imprinted on the face `view` of `body`, whose surface is not a plane.
pub(super) fn imprint_uv(
    body: &Brep,
    view: Face<'_>,
    curves: &[Cut],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Imprinted, BooleanError> {
    let res = cx.doc.resolution();
    let face = view.id();
    let surface = view.surface();
    if matches!(surface, Surface::Procedural(_)) {
        return Err(unsupported(CutUnsupported::Surface(face)));
    }
    let stop = cx.stop;
    let coin = coincidence(body, res);
    let rims = rims(view, coin);
    let cuts = (curves.iter().enumerate())
        .map(|(i, c)| read(view, i, c, res, coin, budget, stop))
        .collect::<Result<Vec<_>, _>>()?;
    let slack = uv_slack(view, coin);
    let home = at_home(surface);
    let near = home.as_ref().unwrap_or(surface);
    let mut marks: Vec<Mark> = Vec::new();
    let mut on: Vec<Vec<(f64, usize)>> = vec![Vec::new(); cuts.len()];
    for (i, c) in cuts.iter().enumerate() {
        for r in &rims {
            let found = lifted_meets(
                [&c.pcurve, &r.pcurve],
                [c.span, r.t],
                [c.reach, r.reach],
                near,
                slack,
                coin,
                budget,
                stop,
            )?
            .ok_or_else(|| unsupported(CutUnsupported::Undecided(i)))?;
            for (s, t) in found {
                let k = note(&mut marks, c.pcurve.point(s), surface, coin);
                if let Some(m) = marks.get_mut(k)
                    && !m.edges.iter().any(|(e, _)| *e == r.edge)
                {
                    m.edges.push((r.edge, t));
                }
                add(&mut on, i, s, k);
            }
        }
        for (j, d) in cuts.iter().enumerate().skip(i + 1) {
            let found = lifted_meets(
                [&c.pcurve, &d.pcurve],
                [c.span, d.span],
                [c.reach, d.reach],
                near,
                slack,
                coin,
                budget,
                stop,
            )?
            .ok_or_else(|| unsupported(CutUnsupported::Undecided(i)))?;
            for (s, t) in found {
                let k = note(&mut marks, c.pcurve.point(s), surface, coin);
                add(&mut on, i, s, k);
                add(&mut on, j, t, k);
            }
        }
    }
    let mut kept: Vec<Piece> = Vec::new();
    let mut met: Vec<Vec<usize>> = Vec::with_capacity(cuts.len());
    for (i, c) in cuts.iter().enumerate() {
        let before = kept.len();
        let mut ms = on.get(i).cloned().unwrap_or_default();
        landed(
            body, c, view, &rims, &mut marks, coin, &mut ms, budget, stop,
        )?;
        let again = from_first_meet(i, c, &ms, &marks, view, res, coin, budget, stop)?;
        let c = again.as_ref().unwrap_or(c);
        met.push(ms.iter().map(|(_, k)| *k).collect());
        pieces(i, c, ms, view, surface, &mut marks, coin, &mut kept)?;
        if kept.len() == before {
            return Err(refuse(CutRefusal::Misses(i)));
        }
    }
    let points = merged(body, view, &marks, budget, stop)?;
    imprint_kept(
        body,
        face,
        (points, BTreeSet::new()),
        (&kept, &met),
        cx,
        budget,
    )
}

/// An analytic surface in its local coordinates, with the same parameters, for the pair search:
/// boxes, meets at shared ends and poles, Newton's residual and the meets' sameness are all read
/// there, while the marks are placed on the surface as it lies. Its certified boxes
/// ([`space_box`]) then run along its own axes however the body is turned. A curve 2e-5 from a
/// cylinder's rim, parallel to it, is told apart from the rim by one box there, and in a turned
/// frame only over ranges as short as the gap (row PF7665). `None` for a surface with no frame,
/// read as it is.
fn at_home(surface: &Surface) -> Option<Surface> {
    let f = Frame::WORLD;
    match surface {
        Surface::Plane(_) => Some(Surface::Plane(Plane::new(f))),
        Surface::Cylinder(s) => Cylinder::new(f, s.radius(), s.sense())
            .ok()
            .map(Surface::Cylinder),
        Surface::Cone(s) => Cone::new(f, s.radius(), s.half_angle(), s.sense())
            .ok()
            .map(Surface::Cone),
        Surface::Sphere(s) => Sphere::new(f, s.radius(), s.sense())
            .ok()
            .map(Surface::Sphere),
        // a horn torus is not one of `new`'s
        Surface::Torus(s) => Torus::new(f, s.major(), s.minor(), s.sense())
            .ok()
            .map(Surface::Torus),
        _ => None,
    }
}

/// Marks each end of the open curve `c` that hangs inside the face within the coincidence of
/// one of its edges: the end is on that edge, at its foot, as the plane route's is (its `meets`
/// takes an end of either within the resolution of the other). A curve that comes to an edge at
/// a slope of 0.03 and stops 6e-7 short of it would cross it 2e-5 further on, which is no meet
/// of the two (row PF7665). The piece keeps the curve in space, so the curve's own end must
/// reach the edge there, and its image on the surface too: the image stands up to the zone off
/// the curve, and may be within the coincidence of an edge the curve is farther from. An end
/// already at a mark, or past the face, is left. The foot on an edge of a NURBS curve is a
/// search under `budget` ([`Curve::invert_within`]), and one that fails is no answer that the
/// end is off that edge ([`curve_failed`]).
#[expect(clippy::too_many_arguments, reason = "the call's read-only context")]
fn landed(
    body: &Brep,
    c: &Read,
    view: Face<'_>,
    rims: &[Rim],
    marks: &mut Vec<Mark>,
    coin: f64,
    ms: &mut Vec<(f64, usize)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    if c.closed || c.turn {
        return Ok(());
    }
    let met = |m: &(f64, usize)| m.0;
    let first = ms.iter().map(met).reduce(f64::min);
    let last = ms.iter().map(met).reduce(f64::max);
    let (lo, hi) = (c.span.min(), c.span.max());
    for (end, to) in [(lo, first.unwrap_or(hi)), (hi, last.unwrap_or(lo))] {
        let at = view.surface().point(c.pcurve.point(end));
        let own = c.curve.point(end);
        let hangs = !marks.iter().any(|m| m.at.distance(at) <= coin)
            && view.contains_uv(c.pcurve.point(0.5 * (end + to))) == Some(UvSide::Inside);
        if !hangs {
            continue;
        }
        let mut near: Option<(f64, EdgeId, f64)> = None;
        for r in rims {
            stop.check()?;
            budget.charge(1)?;
            let Some(EdgeShape::Curve { curve, .. }) = body.edge(r.edge).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            let found = curve
                .invert_within(own, Some(&r.t), budget, stop)
                .map_err(|e| curve_failed(e, r.edge, crate::geom::Side::A))?;
            let t = found.foot().at.clamp(r.t.min(), r.t.max());
            let on = curve.point(t);
            let d = on.distance(own).max(on.distance(at));
            if d <= coin && near.is_none_or(|n| d < n.0) {
                near = Some((d, r.edge, t));
            }
        }
        let Some((_, edge, t)) = near else {
            continue;
        };
        marks.push(Mark {
            uv: c.pcurve.point(end),
            at,
            edges: vec![(edge, t)],
        });
        ms.push((end, marks.len() - 1));
    }
    Ok(())
}

/// Curve `i`'s span and pcurve on the face's surface.
fn read(
    view: Face<'_>,
    i: usize,
    c: &Cut,
    res: Resolution,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Read, BooleanError> {
    let surface = view.surface();
    let aim = PcurveAim::within(res.zone().mm());
    let conic = matches!(c.curve, Curve::Circle(_) | Curve::Ellipse(_));
    let span = match (c.interval, c.curve.domain()) {
        (Some(t), _) | (None, ParamDomain::Bounded(t)) => t,
        (None, ParamDomain::Periodic { .. }) if conic => {
            Extent1d::new(0.0, TAU).ok_or_else(|| unsupported(CutUnsupported::Curve(i)))?
        }
        _ => return Err(unsupported(CutUnsupported::Curve(i))),
    };
    let turn = conic && span.length() >= TAU - 1e-9;
    // Closed whether its interval is given or not: a loop's two ends meet each other,
    // so neither hangs (a drop round a wall, PF2978).
    let closed = !turn
        && c.curve
            .point(span.min())
            .distance(c.curve.point(span.max()))
            <= coin;
    let pcurve = match fit_pcurve(&c.curve, surface, span, aim, res, budget, stop) {
        Ok(PcurveFit::Exact(p)) => p,
        Ok(PcurveFit::Fitted(f)) => f.curve(),
        Err(PcurveFitError::OffSurface { .. }) => return Err(refuse(CutRefusal::OffFace(i))),
        Err(PcurveFitError::AtAim { .. }) => {
            return Err(unsupported(CutUnsupported::Undecided(i)));
        }
        Err(PcurveFitError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
        Err(PcurveFitError::Stopped) => return Err(BooleanError::Cancelled),
        Err(PcurveFitError::ProceduralFace) => {
            return Err(unsupported(CutUnsupported::Surface(view.id())));
        }
        Err(_) => return Err(unsupported(CutUnsupported::Pcurve(i))),
    };
    let reach = reach_of(&pcurve, span, surface, coin);
    Ok(Read {
        curve: c.curve.clone(),
        span,
        turn,
        closed,
        pcurve,
        reach,
    })
}

/// Curve `i`, a circle or an ellipse over a whole turn, read again over the turn from the first of its meets `ms`
/// (#4791). Its pcurve on a spline surface is fitted over the one turn and ends there, and the piece from its last
/// meet to its first runs across the turn's start: from the first meet on, no piece does. `None` where there is
/// nothing to read again: no meet, the first one at the turn's start, or a pcurve that goes on round, as on an
/// analytic surface.
///
/// The meets stay as they are: each one's parameter is in the new turn too, and its place is held to the
/// new pcurve as it is to the other curve's there, within the coincidence.
#[expect(clippy::too_many_arguments, reason = "the call's read-only context")]
fn from_first_meet(
    i: usize,
    c: &Read,
    ms: &[(f64, usize)],
    marks: &[Mark],
    view: Face<'_>,
    res: Resolution,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, BooleanError> {
    let first = ms.iter().map(|m| m.0).reduce(f64::min);
    let Some(t) = first
        .filter(|&s| c.turn && s > c.span.min() && matches!(c.pcurve, Curve2::Nurbs(_)))
        .and_then(|s| Extent1d::new(s, s + TAU))
    else {
        return Ok(None);
    };
    let again = read(
        view,
        i,
        &Cut::over(c.curve.clone(), t),
        res,
        coin,
        budget,
        stop,
    )?;
    let stays = ms.iter().all(|&(s, k)| {
        let at = view.surface().point(again.pcurve.point(s));
        marks.get(k).is_some_and(|m| m.at.distance(at) <= coin)
    });
    if stays {
        Ok(Some(again))
    } else {
        Err(unsupported(CutUnsupported::Undecided(i)))
    }
}

/// The uses of the face's loops with a pcurve (a pole's point use bounds nothing).
fn rims(view: Face<'_>, coin: f64) -> Vec<Rim> {
    let mut out = Vec::new();
    for lp in &view.record().loops {
        for u in &lp.uses {
            if let UseGeom::Pcurve { curve, interval } = &u.geom {
                out.push(Rim {
                    edge: u.edge,
                    pcurve: curve.clone(),
                    t: *interval,
                    reach: reach_of(curve, *interval, view.surface(), coin),
                });
            }
        }
    }
    out
}

/// How far apart in uv two boxes may stand and still hold points within `coin` of each
/// other on the surface: `coin` over the surface's slowest speed on a 5 by 5 grid of the
/// face's uv box, four times over. `None` where the surface stops there (a pole): no
/// distance in uv bounds one on the surface, and [`meets`] tells boxes apart in space.
pub(crate) fn uv_slack(view: Face<'_>, coin: f64) -> Option<f64> {
    let Some(b) = view.uv_box() else {
        return Some(coin);
    };
    let (u, v) = (b.x_interval(), b.y_interval());
    let mut slow = f64::INFINITY;
    for i in 0..5_u8 {
        for j in 0..5_u8 {
            let at = Point2::new(
                u.min() + u.length() * f64::from(i) / 4.0,
                v.min() + v.length() * f64::from(j) / 4.0,
            );
            let jet = view
                .surface()
                .jet::<1>(at, [Approach::Above, Approach::Above]);
            for d in [jet.get(1, 0), jet.get(0, 1)].into_iter().flatten() {
                slow = slow.min(d.length());
            }
        }
    }
    (slow > 0.0 && slow.is_finite()).then(|| 4.0 * coin / slow)
}

/// Where the pcurves `c[0]` over `t[0]` and `c[1]` over `t[1]` meet: each meet's parameter
/// on both, by halving (the module's step 2). `None` where a pair of ranges stays singular
/// to the last halving, or the pairs run past [`PAIRS`].
///
/// With no `slack` (a face reaching a pole, [`uv_slack`]) a pair is told apart by the
/// surface's certified boxes over its ranges ([`Surface::box_over`]) standing more than
/// `coin` apart in space, and a singular pair whose boxes both lie within `2 coin` of a pole
/// meets there: in uv the pole is a line, along which two curves to it need not meet,
/// and two meridians run parallel to it (row PF1173). The reach is a meet's: one curve's
/// point within `coin` of the pole, the other's within `coin` of it. Each curve's parameter
/// there is the end of its span or range nearest the pole (a curve to the pole ends on it),
/// kept where the two points are within `coin`, so every such pair gives the one meet.
pub(crate) fn meets(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    surface: &Surface,
    slack: Option<f64>,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(f64, f64)>>, BooleanError> {
    let [a, b] = c;
    if let Some(end) = end_to_end(c, t, surface, slack, coin) {
        return Ok(Some(vec![end]));
    }
    let poles: Vec<Point3> = if slack.is_none() {
        surface
            .pole_lines()
            .into_iter()
            .flatten()
            .map(|p| p.point)
            .collect()
    } else {
        Vec::new()
    };
    // two ends at one place of the surface meet there, one point of uv or two (across a seam,
    // or at a pole, where u says nothing); that says nothing of the ranges beside them
    let mut found: Vec<(f64, f64)> = joined_ends(c, t, surface, coin)
        .map(|[(s, _), (u, _)]| (s, u))
        .collect();
    // the ends the two share in uv too: the meet of what lies in one's merge ball
    let joints: Vec<(Point3, (f64, f64))> = joined_ends(c, t, surface, coin)
        .filter(|&[(s, _), (u, _)]| one_place([a.point(s), b.point(u)], surface, slack))
        .map(|[(s, _), (u, _)]| (surface.point(a.point(s)), (s, u)))
        .collect();
    let whole = ([t[0].min(), t[0].max()], [t[1].min(), t[1].max()]);
    let mut stack = vec![(whole.0, whole.1, 0_u32)];
    // two curves that share an end and leave it apart (a chain's joint): that end is their
    // one meet near it, and only the rest of the two ranges is searched
    let ends: Vec<_> = joined_ends(c, t, surface, coin)
        .filter(|&[(s, _), (u, _)]| one_place([a.point(s), b.point(u)], surface, slack))
        .collect();
    if let Some((first, rest)) = ends.split_first()
        && let Some(shared) = shared_end(c, t, *first, surface, coin, budget, stop)?
    {
        found.push(shared.at);
        found.extend(shared.also);
        stack.clear();
        let [na, nb] = shared.near;
        let far = [far_of(whole.0, na), far_of(whole.1, nb)];
        // where the two share their other ends too, that end is their one meet near it as well
        // (an arc from a rim back to it, PF8635), and so is one's other end inside the other
        let left = match far {
            [Some(fa), Some(fb)] => Extent1d::new(fa[0], fa[1]).zip(Extent1d::new(fb[0], fb[1])),
            _ => None,
        };
        let mut other = None;
        if let Some((la, lb)) = left {
            if let Some(&end) =
                (rest.iter()).find(|[(s, _), (u, _)]| *s != shared.at.0 && *u != shared.at.1)
            {
                other = shared_end(c, [la, lb], end, surface, coin, budget, stop)?;
            }
            if other.is_none() {
                other = inside_end(c, [la, lb], t, surface, coin, budget, stop)?;
            }
        }
        if let Some(fa) = far[0] {
            if let Some(o) = &other {
                found.push(o.at);
                found.extend(o.also);
                stack.extend(sides_of(fa, o.near[0]).map(|mid| (mid, whole.1, 0)));
                stack.extend(sides_of(whole.1, o.near[1]).map(|rest| (o.near[0], rest, 0)));
            } else {
                stack.push((fa, whole.1, 0));
            }
        }
        if let Some(fb) = far[1] {
            stack.push((na, fb, 0));
        }
    } else if slack.is_some()
        && let Some(touch) = match touching_end(c, t, surface, coin) {
            None => inside_end(c, t, t, surface, coin, budget, stop)?,
            held => held,
        }
    {
        // an end of one that lies on the other, a line, inside its span and leaves it along it to
        // one side: their one meet over the stretch that is proved on; the rest is searched
        found.push(touch.at);
        found.extend(touch.also);
        stack.clear();
        let [na, nb] = touch.near;
        for fa in sides_of(whole.0, na) {
            // the curve that ends may lie so at its other end too: both ends of a round's cut a
            // hair inside the rim's two (row PF8923)
            let mut other = None;
            for fb in sides_of(whole.1, nb) {
                let left = Extent1d::new(fa[0], fa[1]).zip(Extent1d::new(fb[0], fb[1]));
                if let (None, Some((la, lb))) = (&other, left) {
                    other = inside_end(c, [la, lb], t, surface, coin, budget, stop)?;
                }
            }
            if let Some(o) = other {
                found.push(o.at);
                found.extend(o.also);
                stack.extend(sides_of(fa, o.near[0]).map(|mid| (mid, whole.1, 0)));
                stack.extend(sides_of(whole.1, o.near[1]).map(|rest| (o.near[0], rest, 0)));
            } else {
                stack.push((fa, whole.1, 0));
            }
        }
        stack.extend(sides_of(whole.1, nb).map(|far| (na, far, 0)));
    }
    let mut looked = 0_usize;
    while let Some((sa, sb, depth)) = stack.pop() {
        looked += 1;
        if looked > PAIRS {
            return Ok(None);
        }
        budget.charge(1)?;
        stop.check()?;
        let (ba, bb) = (a.enclose_over(sa[0], sa[1]), b.enclose_over(sb[0], sb[1]));
        let spaced = match slack {
            Some(slack) => {
                if apart(ba, bb, slack) {
                    continue;
                }
                None
            }
            None => match (space_box(surface, ba), space_box(surface, bb)) {
                (Some(ka), Some(kb)) => {
                    if ka.min_distance(&kb) > coin {
                        continue;
                    }
                    Some((ka, kb))
                }
                _ => None,
            },
        };
        let (ja, jb) = (
            a.enclose_jet_over(sa[0], sa[1]).d[0],
            b.enclose_jet_over(sb[0], sb[1]).d[0],
        );
        let det = ja.x * jb.y - ja.y * jb.x;
        let singular = !(det.lo > 0.0 || det.hi < 0.0);
        if singular
            && let Some((ka, kb)) = spaced
            && let Some(pole) = poles.iter().copied().find(|&p| {
                ka.max_distance_to_point(p) <= 2.0 * coin
                    && kb.max_distance_to_point(p) <= 2.0 * coin
            })
        {
            let (s, u) = (
                nearest(a, sa, t[0], surface, pole),
                nearest(b, sb, t[1], surface, pole),
            );
            let (p, q) = (surface.point(a.point(s)), surface.point(b.point(u)));
            if p.distance(q) <= coin {
                found.push((s, u));
            }
            continue;
        }
        if !singular {
            // At most one meet here: Newton's from the middle, kept on both surfaces' points.
            if let Some((s, u)) = newton(a, b, sa, sb, [t[0], t[1]]) {
                let (p, q) = (surface.point(a.point(s)), surface.point(b.point(u)));
                if p.distance(q) <= coin {
                    found.push((s, u));
                    continue;
                }
            }
            // Its steps may go to and fro over a joint and miss the one there is: with none found
            // the pair holds none only where that is proved, and is halved else (row PF8924)
            if none_in([a, b], [sa, sb], [ja, jb], det, budget, stop)? {
                continue;
            }
        }
        // The slack is a bound by the surface's slowest speed: two curves that stay side by
        // side within it are told apart in space, as at a pole. Where one of the pieces lies
        // whole within `coin` of a shared end, every point the two have in common does too,
        // and is that end's meet: a rail that comes to its joint almost at rest (a chamfer as
        // large as the rim's radius of curvature) may pass it by a rounding. A pair with
        // neither piece so near may hold another meet, and is halved.
        if slack.is_some()
            && let (Some(ka), Some(kb)) = (space_box(surface, ba), space_box(surface, bb))
        {
            if ka.min_distance(&kb) > coin {
                continue;
            }
            if let Some((_, at)) = joints.iter().find(|(p, _)| {
                ka.max_distance_to_point(*p) <= coin || kb.max_distance_to_point(*p) <= coin
            }) {
                found.push(*at);
                continue;
            }
        }
        if slack.is_some()
            && let Some(at) = touch(c, t, [sa, sb], surface, coin)
        {
            found.push(at);
            continue;
        }
        if depth >= DEPTH {
            return Ok(None);
        }
        let (ma, mb) = (0.5 * (sa[0] + sa[1]), 0.5 * (sb[0] + sb[1]));
        for ra in [[sa[0], ma], [ma, sa[1]]] {
            for rb in [[sb[0], mb], [mb, sb[1]]] {
                stack.push((ra, rb, depth + 1));
            }
        }
    }
    let out = one_a_place(c, t, surface, found, coin);
    once_met(c, t, surface, &out, coin, budget, stop).map(Some)
}

/// The places of `found` in their order along the first curve, one of those within `coin` of each
/// other there: a meet on the line between two pairs of ranges is found from both.
///
/// Where the two meet stays before where they only come near, and a root before a place that passes
/// the test of a residual alone ([`MET`]), but for an end of either: between two roots a little over
/// `coin` apart such a place is within it of both, and is no root of its own ([`beside_a_meet`]).
/// Kept in the place of one of them it would take that crossing with it (#2399).
fn one_a_place(
    [a, b]: [&Curve2; 2],
    t: [Extent1d; 2],
    surface: &Surface,
    mut found: Vec<(f64, f64)>,
    coin: f64,
) -> Vec<(f64, f64)> {
    let [ends, others] = t.map(|t| [t.min(), t.max()]);
    let gap = |(s, u): (f64, f64)| {
        surface
            .point(a.point(s))
            .distance(surface.point(b.point(u)))
    };
    let met = |m| gap(m) <= MET * coin;
    let root = |m: (f64, f64)| {
        let (p, q) = (a.point(m.0), b.point(m.1));
        ends.contains(&m.0) || others.contains(&m.1) || (p - q).length() <= rounding([p, q])
    };
    found.sort_by(|p, q| p.0.total_cmp(&q.0));
    let mut out: Vec<(f64, f64)> = Vec::with_capacity(found.len());
    for m in found {
        let p = surface.point(a.point(m.0));
        if let Some(same) =
            (out.iter_mut()).find(|(s0, _)| surface.point(a.point(*s0)).distance(p) <= coin)
        {
            if met(m) && (!met(*same) || root(m) && !root(*same)) {
                *same = m;
            }
            continue;
        }
        out.push(m);
    }
    out
}

/// How near the places of a meet of two curves stand, as a share of the coincidence, where the two
/// cross or touch there: Newton's root, or a shared end, but for its rounding. One farther off is a
/// place where they only come within the coincidence.
const MET: f64 = 1e-3;

/// The most halvings, and the most parts read, a stretch between two meets is told by ([`beside`]),
/// and the most spans of a curve or patches of a net that one read goes over there.
const BESIDE_DEPTH: u32 = 10;
const BESIDE_READS: u32 = 64;
const BESIDE_SPANS: usize = 256;

/// The meets of `found`, in their order along the first curve and farther than `coin` apart on it,
/// each told once (row PF11574).
///
/// Two curves that come together at a shallow angle are within the coincidence of each other well
/// before they meet, and the pairs of ranges there each give a place that is no root, only near
/// one: a cut that crosses an edge at 0.006 would be cut at eight such places, up to 2.4e-3 short
/// of the crossing. Where the two are proved to keep within the coincidence of each other from one
/// place to the next ([`beside`]), only those where they meet stay, or the nearest where they meet
/// at none.
///
/// Of the places given, every one where the two points stand within [`MET`] of the coincidence of
/// each other stays, since the curves may change sides at each, and every one at an end of either
/// curve, which is on the other there. So does what holds both ends of the first curve, which lies
/// along the other. That is a test of a residual, on the places given alone: of places within `coin`
/// of each other on the first curve the caller has kept one, not always the end, and a root whose
/// place was not brought near enough counts as a place that is only near.
///
/// Where the two touch, the residual tells nothing: it falls with the square of the way to the
/// touch, and a place 1.5e-5 beside it stands within [`MET`] of the coincidence with no root there. A
/// place from which Newton's steps run on to another of the places is only near too (#2399: the cut
/// of a round by the bore its rail runs onto touches the bore's rim where the rail crosses it, and
/// the rim was cut a second time beside that). A second crossing beside a touch is a root of its
/// own, however thin the lens before it, and the steps stay there. One where the two stand apart
/// across their way by no more than their numbers round by ([`ROUNDED`]) is met as well as can be
/// told, and stays: the steps from it are the rounding's alone.
fn once_met(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    surface: &Surface,
    found: &[(f64, f64)],
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, f64)>, BooleanError> {
    let [ends, others] = t.map(|t| [t.min(), t.max()]);
    let gap = |&(s, u): &(f64, f64)| {
        let [a, b] = c;
        // an end of either on the other is a place of its own, however near it is written
        if ends.contains(&s) || others.contains(&u) {
            return 0.0;
        }
        surface
            .point(a.point(s))
            .distance(surface.point(b.point(u)))
    };
    let met = MET * coin;
    let mut pay = |work: usize| -> Result<(), BooleanError> {
        stop.check()?;
        budget.charge(work as u64)?;
        Ok(())
    };
    if found.len() < 2 {
        return Ok(found.to_vec());
    }
    pay(found.len())?;
    // each place with how far apart the two are there
    let mut found: Vec<((f64, f64), f64)> = found.iter().map(|m| (*m, gap(m))).collect();
    beside_a_meet(c, t, surface, &mut found, coin, &mut pay)?;
    let mut out = Vec::with_capacity(found.len());
    let mut left = found.as_slice();
    while let Some((first, rest)) = left.split_first() {
        // as many of the places as are one after another within the coincidence
        let (mut last, mut n) = (first, 1);
        for next in rest {
            // two where they meet stay whatever lies between them
            let near = last.1 > met || next.1 > met;
            if !(near && beside(c, [last.0, next.0], surface, coin, &mut pay)?) {
                break;
            }
            (last, n) = (next, n + 1);
        }
        let (run, after) = left.split_at(n);
        left = after;
        let whole = ends.iter().all(|e| run.iter().any(|m| m.0.0 == *e));
        let places = run.iter().map(|m| m.0);
        if n == 1 || whole {
            out.extend(places);
        } else if run.iter().any(|m| m.1 <= met) {
            out.extend(run.iter().filter(|m| m.1 <= met).map(|m| m.0));
        } else {
            let nearest = run.iter().min_by(|a, b| a.1.total_cmp(&b.1));
            out.extend(nearest.map(|m| m.0));
        }
    }
    Ok(out)
}

/// Marks those of `found` (each a place with how far apart the two curves are there) that stand
/// within [`MET`] of `coin` of each other with no root of their own: Newton's steps from each run on
/// to another such place ([`runs_on`]). They are written as far apart as one that is only near.
///
/// The farthest apart is asked first, and one marked is no place for the rest to run on to: of
/// several beside one touch the nearest to it stays, whichever curve is first and whichever way each
/// runs. Each step is paid with the places it is held against.
fn beside_a_meet(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    surface: &Surface,
    found: &mut [((f64, f64), f64)],
    coin: f64,
    pay: Pay<'_>,
) -> Result<(), BooleanError> {
    let met = MET * coin;
    let mut asked: Vec<&mut ((f64, f64), f64)> = found.iter_mut().filter(|m| m.1 <= met).collect();
    asked.sort_by(|a, b| b.1.total_cmp(&a.1));
    let places: Vec<Point3> = (asked.iter())
        .map(|m| surface.point(c[0].point(m.0.0)))
        .collect();
    let (mut left, mut stay) = (places.as_slice(), Vec::new());
    for m in asked {
        let Some((place, rest)) = left.split_first() else {
            break;
        };
        left = rest;
        if m.1 > 0.0 && runs_on(c, t, m.0, [stay.as_slice(), rest], surface, coin, pay)? {
            m.1 = 2.0 * met;
        } else {
            stay.push(*place);
        }
    }
    Ok(())
}

/// How many roundings of their largest coordinate two curves stand apart across their way, at most,
/// where they meet: each point's own evaluation, and their difference.
const ROUNDED: f64 = 16.0;

/// How far apart `p` and `q` may stand by their rounding alone ([`ROUNDED`]). Near the origin a
/// curve's own numbers are larger than its point's: no less than what 1 rounds by.
fn rounding([p, q]: [Point2; 2]) -> f64 {
    let far = [p.x, p.y, q.x, q.y].map(f64::abs);
    ROUNDED * f64::EPSILON * far.into_iter().fold(1.0, f64::max)
}

/// Whether Newton's steps from the place `at` of the two curves, held to their spans `t`, come
/// within `coin` of one of `places` on the surface before the two meet to their rounding. Each step
/// is paid with the places it is held against.
fn runs_on(
    [a, b]: [&Curve2; 2],
    t: [Extent1d; 2],
    mut at: (f64, f64),
    places: [&[Point3]; 2],
    surface: &Surface,
    coin: f64,
    pay: Pay<'_>,
) -> Result<bool, BooleanError> {
    let work = 1 + places.iter().map(|p| p.len()).sum::<usize>();
    let r = t.map(|t| [t.min(), t.max()]);
    for _ in 0..STEPS {
        pay(work)?;
        let (ja, jb) = (
            a.jet::<1>(at.0, Approach::Above),
            b.jet::<1>(at.1, Approach::Above),
        );
        let (p, q, gap) = (ja.point, jb.point, ja.point - jb.point);
        let rounded = rounding([p, q]);
        let way = ja.d[0];
        if (way.x * gap.y - way.y * gap.x).abs() <= rounded * way.length() {
            return Ok(false);
        }
        let step = newton_step(at, [way, jb.d[0]], gap, r);
        let Some(next) = step.filter(|&next| next != at) else {
            return Ok(false);
        };
        at = next;
        let p = surface.point(a.point(at.0));
        if places.into_iter().flatten().any(|q| q.distance(p) <= coin) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What [`beside`] pays before each read, and where it looks at the stop.
type Pay<'a> = &'a mut dyn FnMut(usize) -> Result<(), BooleanError>;

/// The work of one read of `surface` over `uv`: the patches of a net there, or how much of a
/// definition the read goes over ([`Surface::box_work`]). `None` where it is too much for one read,
/// and where nothing is read since a net's copies cannot be told.
///
/// Patches are counted over the ranges the enclosures read `uv` at ([`Surface::jet_parts`]), not
/// over its exact copies: far along a period a range so narrow that it is one place is read at two,
/// a rounding of the way back apart, with all the knots between them.
fn surface_work(surface: &Surface, uv: Extent2d) -> Option<usize> {
    let p = match surface {
        Surface::Nurbs(_) => return surface.jet_parts(uv, BESIDE_SPANS),
        Surface::Procedural(p) => p,
        _ => return Some(1),
    };
    let Some(net) = p.exact_shared_net() else {
        return Some(surface.box_work(uv).saturating_add(1)).filter(|n| *n <= SPANS);
    };
    // its partials are read over the net's ranges, its box over those of its own domain
    let net = Surface::Nurbs(net.clone());
    let (u, v) = (uv.x_interval(), uv.y_interval());
    let mut boxed = 0_usize;
    for (u0, u1) in surface.parts_read(ParamAxis::U, u.min(), u.max())? {
        for (v0, v1) in surface.parts_read(ParamAxis::V, v.min(), v.max())? {
            let part = Extent2d::from_bounds(u0, v0, u1, v1)?;
            boxed = boxed.saturating_add(net.jet_parts(part, BESIDE_SPANS)?);
        }
    }
    let read = net.jet_parts(uv, BESIDE_SPANS)?.max(boxed);
    (read <= BESIDE_SPANS).then_some(read)
}

/// Whether two curves on `surface` are proved to keep within `coin` of each other from the meet
/// `ends[0]` to the meet `ends[1]`, the parameter of the one taken evenly with the other's.
///
/// Over a stretch of length `h` in its parameter a curve in space stands off the straight way
/// between its two ends by no more than `h / 4` of how much its derivative varies there, and the
/// two straight ways stand no farther apart than their ends do. The stretch is halved until these
/// three together are within `coin`; one whose middle is farther off is not told, nor one not told
/// in [`BESIDE_DEPTH`] halvings or [`BESIDE_READS`], nor one with a read of a curve or a net over
/// more than [`BESIDE_SPANS`] spans or patches, which is not made. Each read is paid by what it
/// goes over before it is made.
fn beside(
    [a, b]: [&Curve2; 2],
    ends: [(f64, f64); 2],
    surface: &Surface,
    coin: f64,
    pay: Pay<'_>,
) -> Result<bool, BooleanError> {
    let curve = |c: &Curve2, r: [f64; 2], pay: Pay<'_>| -> Result<bool, BooleanError> {
        let n = spans_read(c, r);
        if n <= BESIDE_SPANS {
            pay(n)?;
        }
        Ok(n <= BESIDE_SPANS)
    };
    let over = |p: Point2<Ivl>, pay: Pay<'_>| -> Result<Option<Extent2d>, BooleanError> {
        let uv = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi);
        let Some((uv, n)) = uv.and_then(|uv| Some((uv, surface_work(surface, uv)?))) else {
            return Ok(None);
        };
        pay(n)?;
        Ok(Some(uv))
    };
    let place = |c: &Curve2, t: f64, pay: Pay<'_>| -> Result<Option<Extent3d>, BooleanError> {
        if !curve(c, [t, t], pay)? {
            return Ok(None);
        }
        let uv = over(c.enclose_over(t, t), pay)?;
        Ok(uv.and_then(|uv| surface.box_over(uv)))
    };
    // the places `m` with at most how far apart the two are there, within `coin`
    let near = |m: (f64, f64), pay: Pay<'_>| -> Result<Option<_>, BooleanError> {
        let (Some(p), Some(q)) = (place(a, m.0, pay)?, place(b, m.1, pay)?) else {
            return Ok(None);
        };
        let off = |lo: f64, hi: f64, x: f64, y: f64| {
            let d = Ivl::new(lo, hi) - Ivl::new(x, y);
            d.mag()
        };
        let ([p0, p1], [q0, q1]) = ([p.min(), p.max()], [q.min(), q.max()]);
        let apart = norm3_upper([
            off(p0.x, p1.x, q0.x, q1.x),
            off(p0.y, p1.y, q0.y, q1.y),
            off(p0.z, p1.z, q0.z, q1.z),
        ]);
        Ok((apart <= coin).then_some((m, apart)))
    };
    // at most how far `c` stands off its chord over `x` to `y`
    let bow = |c: &Curve2, x: f64, y: f64, pay: Pay<'_>| -> Result<Option<f64>, BooleanError> {
        let r = [x.min(y), x.max(y)];
        if !curve(c, r, pay)? {
            return Ok(None);
        }
        let j = c.enclose_jet_over(r[0], r[1]);
        let Some((su, sv)) = over(j.point, pay)?.and_then(|uv| surface.partials_over(uv)) else {
            return Ok(None);
        };
        let d = su * j.d[0].x + sv * j.d[0].y;
        let wide = [d.x, d.y, d.z].map(|x| (Ivl::from(x.hi) - Ivl::from(x.lo)).mag());
        let h = Ivl::from(y) - Ivl::from(x);
        // a chord error is a length: its bound is the larger end of its enclosure
        Ok(Some(
            (h * Ivl::from(norm3_upper(wide))).times_point(0.25).mag(),
        ))
    };
    let (Some(first), Some(last)) = (near(ends[0], pay)?, near(ends[1], pay)?) else {
        return Ok(false);
    };
    let mut stack = vec![(first, last, 0_u32)];
    let mut reads = 0_u32;
    while !stack.is_empty() && reads < BESIDE_READS {
        let Some((x, y, depth)) = stack.pop() else {
            break;
        };
        reads += 1;
        let ((s0, u0), (s1, u1)) = (x.0, y.0);
        let Some(p) = bow(a, s0, s1, pay)? else {
            return Ok(false);
        };
        let Some(q) = bow(b, u0, u1, pay)? else {
            return Ok(false);
        };
        let off = Ivl::from(x.1.max(y.1)) + Ivl::from(p) + Ivl::from(q);
        if off.hi <= coin {
            continue;
        }
        if depth >= BESIDE_DEPTH {
            return Ok(false);
        }
        let Some(mid) = near((0.5 * (s0 + s1), 0.5 * (u0 + u1)), pay)? else {
            return Ok(false);
        };
        stack.push((x, mid, depth + 1));
        stack.push((mid, y, depth + 1));
    }
    Ok(stack.is_empty())
}

/// The uv box `c` reaches over `t`, each side within `coin` of its own, on a surface with a
/// period; `None` on one with none, where no period is asked, and where it has no proved extent.
/// Not the pcurve's enclosure, which over a wide range may have no end (a chart inverse
/// whose own box holds the axis).
fn reach_of(c: &Curve2, t: Extent1d, surface: &Surface, coin: f64) -> Option<Extent2d> {
    let d = surface.domain();
    if d.u.period().is_none() && d.v.period().is_none() {
        return None;
    }
    c.extent_over(t.min(), t.max(), coin)
}

/// Where `c[0]` over `t[0]` and `c[1]` over `t[1]` meet on the surface ([`meets`]), whatever
/// period of it each is written in: the second is met at every whole period along u and v
/// at which its reach comes to the first's ([`lifts`]), none where those cannot be told or are
/// more than [`LIFTS`]. Two curves written on either side of the
/// surface's seam meet on it all the same, and which side a curve that starts on the seam
/// is written on is one rounding of its start (PF7147: a hole's wall, turned in space).
#[expect(clippy::too_many_arguments, reason = "the call's read-only context")]
fn lifted_meets(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    reach: [Option<Extent2d>; 2],
    surface: &Surface,
    slack: Option<f64>,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(f64, f64)>>, BooleanError> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    if periods == [None, None] {
        budget.charge(1)?;
        stop.check()?;
        return meets(c, t, surface, slack, coin, budget, stop);
    }
    let [Some(a), Some(b)] = reach else {
        return Ok(None);
    };
    let (Some(us), Some(vs)) = (
        lifts([a.x_interval(), b.x_interval()], periods[0], slack, coin),
        lifts([a.y_interval(), b.y_interval()], periods[1], slack, coin),
    ) else {
        return Ok(None);
    };
    if us.count() == 0.0 || vs.count() == 0.0 {
        return Ok(Some(Vec::new())); // no period to walk along one, however many along the other
    }
    if us.count() * vs.count() > LIFTS {
        return Ok(None);
    }
    let mut out: Vec<(f64, f64)> = Vec::new();
    for m in us.each() {
        for n in vs.each() {
            // a pair that `meets` answers from its ends alone is work too
            budget.charge(1)?;
            stop.check()?;
            let at = if m == 0.0 && n == 0.0 {
                None
            } else {
                let geom = UseGeom::Pcurve {
                    curve: c[1].clone(),
                    interval: t[1],
                };
                match moved_by_periods(surface, &geom, [m, n]) {
                    Some(UseGeom::Pcurve { curve, .. }) => Some(curve),
                    _ => return Ok(None),
                }
            };
            let pair = [c[0], at.as_ref().unwrap_or(c[1])];
            let Some(found) = meets(pair, t, surface, slack, coin, budget, stop)? else {
                return Ok(None);
            };
            out.extend(found);
        }
    }
    Ok(Some(out))
}

/// The whole numbers from `lo` to `hi` (none where `hi` is the less), each below [`WHOLE`] in
/// size, so that a step of one from any of them is exact.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Lifts {
    lo: f64,
    hi: f64,
}

impl Lifts {
    fn count(self) -> f64 {
        (self.hi - self.lo + 1.0).max(0.0)
    }

    fn each(self) -> impl Iterator<Item = f64> {
        core::iter::successors(Some(self.lo), |m| Some(m + 1.0)).take_while(move |m| *m <= self.hi)
    }
}

/// The whole periods by which `x[1]` moves to come within `slack` of `x[0]`; 0 alone with no
/// period. With no `slack` (a pole in the face, where uv does not bound a distance and
/// [`meets`] tells the curves apart in space) within half a period: a place has an image
/// that near every other's. So too with a `slack` longer than that: at a net's pole the partial is
/// a rounding, no zero, and [`uv_slack`] comes to 1e10 there (row `PF5973`). Each of the two
/// extents may stand `coin` past its curve, and the move may round by as much. The ends are
/// rounded outward.
///
/// `None` where that rounding may be more, or a period's number is past the whole numbers an
/// `f64` tells apart.
fn lifts(x: [Extent1d; 2], period: Option<f64>, slack: Option<f64>, coin: f64) -> Option<Lifts> {
    let Some(p) = period.filter(|p| *p > 0.0) else {
        return Some(Lifts { lo: 0.0, hi: 0.0 });
    };
    let [a, b] = x;
    let half = 0.5 * p;
    let near = Ivl::from(slack.map_or(half, |s| s.min(half))) + Ivl::from(3.0) * Ivl::from(coin);
    let least = (Ivl::from(a.min()) - near - Ivl::from(b.max())) / Ivl::from(p);
    let most = (Ivl::from(a.max()) + near - Ivl::from(b.min())) / Ivl::from(p);
    let (lo, hi) = (least.lo.ceil(), most.hi.floor());
    let far = lo.abs().max(hi.abs());
    let size = b.min().abs().max(b.max().abs()) + far * p;
    (lo.is_finite() && hi.is_finite() && far < WHOLE && size * f64::EPSILON <= coin)
        .then_some(Lifts { lo, hi })
}

/// The pairs of an end of `c[0]` over `t[0]` and one of `c[1]` over `t[1]` whose points on
/// the surface lie within `coin` of each other: each end's parameter, and the way its curve
/// runs from it into its span.
fn joined_ends<'a>(
    c: [&'a Curve2; 2],
    t: [Extent1d; 2],
    surface: &'a Surface,
    coin: f64,
) -> impl Iterator<Item = [(f64, f64); 2]> + 'a {
    let ends = |t: Extent1d| [(t.min(), 1.0), (t.max(), -1.0)];
    ends(t[0])
        .into_iter()
        .flat_map(move |p| ends(t[1]).map(|q| [p, q]))
        .filter(move |[(s, _), (u, _)]| {
            let (p, q) = (surface.point(c[0].point(*s)), surface.point(c[1].point(*u)));
            p.distance(q) <= coin
        })
}

/// Whether two uv points at one place of the surface are one point of uv too, and not two
/// across its seam: within `slack` each way ([`uv_slack`]), and with none (a pole, where one
/// place has many u) less than half a period apart.
fn one_place(at: [Point2; 2], surface: &Surface, slack: Option<f64>) -> bool {
    let d = surface.domain();
    let near = |gap: f64, period: Option<f64>| match (slack, period) {
        (Some(slack), _) => gap.abs() <= slack,
        (None, Some(p)) => gap.abs() < 0.5 * p,
        (None, None) => true,
    };
    near(at[0].x - at[1].x, d.u.period()) && near(at[0].y - at[1].y, d.v.period())
}

/// Two curves' shared end ([`shared_end`]).
struct SharedEnd {
    /// The ends' parameters.
    at: (f64, f64),
    /// The one other meet over the ranges `near`, where a gap at the end opens one past the
    /// coincidence ([`bends_apart`]): a proved crossing, its place proved within the coincidence.
    also: Option<(f64, f64)>,
    /// The range next to the end on each curve over which there is no other meet.
    near: [[f64; 2]; 2],
}

/// The parts of `whole` on either side of `near`.
fn sides_of(whole: [f64; 2], near: [f64; 2]) -> impl Iterator<Item = [f64; 2]> {
    [[whole[0], near[0]], [near[1], whole[1]]]
        .into_iter()
        .filter(|r| r[0] < r[1])
}

/// The part of `whole` outside `near`, which holds one of its ends: `None` where `near` is
/// all of it.
fn far_of(whole: [f64; 2], near: [f64; 2]) -> Option<[f64; 2]> {
    if near[0] <= whole[0] && near[1] >= whole[1] {
        None
    } else if near[0] <= whole[0] {
        Some([near[1], whole[1]])
    } else {
        Some([whole[0], near[0]])
    }
}

/// The one meet of two curves that share an end (their points there within the
/// coincidence) and leave it apart, as a chain's rail does at the joint of two of its
/// pieces: the ends' parameters, and the range next to the end on each curve over which
/// that is proved. Over each such range the curve's certified derivative, taken into the
/// range from the end, has a positive part along `d` (for the first curve) or along `-d`
/// (for the second), `d` the first curve's direction into its range at the end: each moves
/// steadily away from the end, the two to opposite sides of the line through it square to
/// `d`, so the two pieces meet nowhere but at the end (within the ends' own gap, the same
/// place). Each range is halved toward its end until that holds (at most [`DEPTH`] times);
/// `None` where it never holds (the halving search then decides). `end` is one of
/// [`joined_ends`]', in one place of uv, and the ranges stay within `t`. Two that leave the end
/// the same way instead are [`bends_apart`]'s.
fn shared_end(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    end: [(f64, f64); 2],
    surface: &Surface,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SharedEnd>, BooleanError> {
    let [(s, sa), (u, sb)] = end;
    budget.charge(1)?;
    stop.check()?;
    if !paid([(c[0], [s, s]), (c[1], [u, u])], budget, stop)? {
        return Ok(None);
    }
    // the first curve's direction into its range at the end
    let j = c[0].enclose_jet_over(s, s).d[0];
    let (dx, dy) = (sa * j.x.mid(), sa * j.y.mid());
    if !(dx.is_finite() && dy.is_finite()) || (dx == 0.0 && dy == 0.0) {
        return Ok(None);
    }
    let [ta, tb] = t;
    let other = c[1].enclose_jet_over(u, u).d[0];
    if sb * (other.x.mid() * dx + other.y.mid() * dy) > 0.0 {
        return bends_apart(c, t, end, surface, coin, budget, stop);
    }
    let na = moves_off(c[0], ta, (s, sa), [dx, dy], budget, stop)?;
    let nb = moves_off(c[1], tb, (u, sb), [-dx, -dy], budget, stop)?;
    Ok(na.zip(nb).map(|(na, nb)| SharedEnd {
        at: (s, u),
        also: None,
        near: [na, nb],
    }))
}

/// The range of `curve` next to its end `at`, halved until the curve is proved to move steadily
/// along `way` over it from the end; `None` where it is not in [`DEPTH`] halvings. Each one is
/// charged before it is read, with the spans its box goes over ([`paid`]), and one of too many is
/// halved unread.
fn moves_off(
    curve: &Curve2,
    span: Extent1d,
    (at, sign): (f64, f64),
    [dx, dy]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, BooleanError> {
    let mut w = span.length();
    for halved in 0..=DEPTH {
        let r = if sign > 0.0 {
            [at, (at + w).min(span.max())]
        } else {
            [(at - w).max(span.min()), at]
        };
        // (the first box itself is in the caller's charge)
        budget.charge(u64::from(halved > 0))?;
        if paid([(curve, r)], budget, stop)? {
            let j = curve.enclose_jet_over(r[0], r[1]).d[0];
            let along = j.x.times_point(sign * dx) + j.y.times_point(sign * dy);
            if along.lo > 0.0 {
                return Ok(Some(r));
            }
        }
        w *= 0.5;
    }
    Ok(None)
}

/// The one meet of two curves over the ranges `r` of their spans `t` where one, ending in its
/// range, touches the other there (row `PF7501`): the parameters of the end and of the other's
/// foot of it, their points within `coin`. Proved from the two as graphs over the ending curve's
/// tangent, `x` along it from the end: both run steadily along it over their ranges, so at a
/// common point each is its Taylor polynomial about its own end or foot, the second derivative
/// taken between there and the point. Collected in powers of `x`, the height of one over the
/// other is `g + m x + c x^2 / 2`; where `c` keeps one sign over the ranges, at least `c0` in
/// size, that is 0 nowhere past `x0 = (|m| + sqrt(m^2 + 2 c0 |g|)) / c0`. The other's foot need
/// not be at `x = 0`: where it ends short of there, `g` and `m` are its polynomial's, not its own.
///
/// Every common point then lies on the ending curve within `x0` of its end. It is the end's meet
/// only where the surface's certified box over that stretch stands within `coin` of the end's
/// point: in space, for no bound in uv says how far the surface carries it. A gap at the end may
/// open two crossings; where they can lie farther off than that, they are meets of their own.
///
/// The argument needs the two slopes to be continuous over the ranges, so a corner in either,
/// its ends included, proves nothing ([`one_slope`]). `None` where it is not proved over these
/// ranges (the halving goes on).
fn touch(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    r: [[f64; 2]; 2],
    surface: &Surface,
    coin: f64,
) -> Option<(f64, f64)> {
    let [first, second] = [(c[0], t[0], r[0]), (c[1], t[1], r[1])];
    for (turned, (a, ta, ra), (b, tb, rb)) in [(false, first, second), (true, second, first)] {
        for (end, held) in [(ta.min(), ra[0]), (ta.max(), ra[1])] {
            if end != held {
                continue;
            }
            let ja = a.jet::<1>(end, Approach::Above);
            let (p, len) = (ja.point, ja.d[0].length());
            if !(len.is_finite() && len > 0.0) {
                continue;
            }
            let (dx, dy) = (ja.d[0].x / len, ja.d[0].y / len);
            // the other's foot: its point at x = 0, no farther from its range than its length
            let mut u = 0.5 * (rb[0] + rb[1]);
            for _ in 0..STEPS {
                let jb = b.jet::<1>(u, Approach::Above);
                let (off, d) = (jb.point - p, jb.d[0]);
                let by = (off.x * dx + off.y * dy) / (d.x * dx + d.y * dy);
                let next = (u - by).clamp(tb.min(), tb.max());
                if !next.is_finite() || next == u {
                    break;
                }
                u = next;
            }
            let wide = rb[1] - rb[0];
            if u < rb[0] - wide || u > rb[1] + wide {
                continue;
            }
            let rb = [rb[0].min(u), rb[1].max(u)];
            if !(one_slope(a, ra) && one_slope(b, rb)) {
                continue;
            }
            if touches((a, end, ra), (b, u, rb), [dx, dy], surface, coin) {
                return Some(if turned { (u, end) } else { (end, u) });
            }
        }
    }
    None
}

/// Whether [`touch`]'s argument holds for the curve `a`, ending at `end` of its range `ra`, and
/// `b` over `rb` with its foot of that end at `u`, their slopes continuous there: every point the
/// two share lies within `coin` of the end. The graphs are read on the axes `x = d . (p - end)`
/// and `y` square to it, for the direction `d` as it is stored, along `a`'s own way and of any length: with `D = d . d` a
/// graph's second derivative is `D (c' x c'') / (d . c')^3`, and a place `(x, y)` stands at
/// `(x d + y d') / D` from the end. Every step is an enclosure, a product too small to hold
/// among them; a bound that is zero, subnormal or not finite proves nothing.
fn touches(
    (a, end, ra): (&Curve2, f64, [f64; 2]),
    (b, u, rb): (&Curve2, f64, [f64; 2]),
    [dx, dy]: [f64; 2],
    surface: &Surface,
    coin: f64,
) -> bool {
    let over = |r: [f64; 2]| Ivl::new(r[0], r[1]);
    let size = Ivl::from(dx).square() + Ivl::from(dy).square();
    // a curve's slope and second derivative as a graph over x
    let graph = |c: &Curve2, r: Ivl| -> Option<[Ivl; 2]> {
        let [d1, d2] = c.enclose_derivs_over::<2>(r).d;
        let along = d1.x.times_point(dx) + d1.y.times_point(dy);
        if !(along.lo > 0.0 || along.hi < 0.0) {
            return None;
        }
        let up = d1.y.times_point(dx) - d1.x.times_point(dy);
        let turn = (d1.x * d2.y - d1.y * d2.x) * size;
        Some([up / along, turn / (along * along * along)])
    };
    let (Some([sa, ka]), Some([_, kb])) = (graph(a, over(ra)), graph(b, over(rb))) else {
        return false;
    };
    let (Some([s0, _]), Some([s1, _])) = (graph(a, Ivl::from(end)), graph(b, Ivl::from(u))) else {
        return false;
    };
    let (at, foot) = (
        a.enclose_derivs_over::<1>(Ivl::from(end)).point,
        b.enclose_derivs_over::<1>(Ivl::from(u)).point,
    );
    // The height over `a`, as a polynomial in `x`, of `b` written about its own foot, at
    // `x = short`: `h + s1 (x - short) + k (x - short)^2 / 2`, `k` its second derivative at some
    // place between the foot and `x`. For a common point that place is on `b` over `rb`, which
    // holds both, so `k` is in `kb` though `b` may end at its foot and never come to `x = 0`.
    let (gx, gy) = (foot.x - at.x, foot.y - at.y);
    let short = gx.times_point(dx) + gy.times_point(dy);
    let height = gy.times_point(dx) - gx.times_point(dy);
    let gap = (height - s1 * short + (kb * short.square()).times_point(0.5)).mag();
    let slope = (s1 - s0 - kb * short).mag();
    let least = (kb - ka).mig();
    let split = Ivl::from(least) * Ivl::from(gap).times_point(2.0);
    // how far along the tangent a common point may lie
    let under = Ivl::from(slope).square() + split;
    let far = ((Ivl::from(slope) + under.sqrt()) / Ivl::from(least)).hi;
    if ![least, gap, slope, split.hi, under.hi, far]
        .iter()
        .all(|x| x.is_normal() && *x > 0.0)
    {
        return false;
    }
    // the ending curve's points so near its end, on the side it runs to: a box in uv about the
    // end, met with the curve's own over its range
    let x = if end == ra[0] {
        Ivl::new(0.0, far)
    } else {
        Ivl::new(-far, 0.0)
    };
    let y = sa * x;
    let whole = a.enclose_over(ra[0], ra[1]);
    let near = Point2::new(
        at.x + (x.times_point(dx) - y.times_point(dy)) / size,
        at.y + (x.times_point(dy) + y.times_point(dx)) / size,
    );
    let met = |p: Ivl, q: Ivl| Ivl::new(p.lo.max(q.lo), p.hi.min(q.hi).max(p.lo.max(q.lo)));
    let near = Point2::new(met(near.x, whole.x), met(near.y, whole.y));
    let place = surface.point(a.point(end));
    surface.point(b.point(u)).distance(place) <= coin
        && space_box(surface, near).is_some_and(|k| k.max_distance_to_point(place) <= coin)
}

/// Whether `c`'s slope is known to be continuous over the range `r`, its ends included: no
/// interior knot there where a NURBS curve may turn a corner. A traced curve's inverse through a
/// chart is not asked for its corners, and is not taken.
fn one_slope(c: &Curve2, r: [f64; 2]) -> bool {
    let corner = |knots: Vec<f64>| knots.iter().any(|k| r[0] <= *k && *k <= r[1]);
    match c {
        Curve2::Nurbs(n) => !corner(n.c0_knots()),
        Curve2::OnChart(o) => matches!(
            o.curve(),
            Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) | Curve::Parabola(_)
        ),
        _ => true,
    }
}

/// The cells each curve's range is read in by [`bends_apart`].
const CELLS: u8 = 32;

/// The most knots of the two curves inside the ranges [`bends_apart`] reads them over: past it the
/// ranges are halved unread.
const KNOTS: usize = 512;

/// The most pieces of a net [`fastest`] reads.
const PIECES: usize = 1024;

/// A stretch of one curve read as a graph over the shared tangent ([`bends_apart`]).
struct Bent {
    /// Where it lies along the tangent, enclosed.
    x: Ivl,
    /// The graph's second derivative over it.
    bend: Ivl,
}

/// Two curves' graphs over one direction, each next to the end they share.
struct Graph {
    /// The point at the end, and from the point both graphs are seen from ([`seen_from`]).
    start: Point2<Ivl>,
    seen: Point2<Ivl>,
    /// The slope there.
    slope: Ivl,
    cells: Vec<Bent>,
    /// What the slope steps by at the knots inside the range, any of them together, and 0: rounding
    /// where the curve is smooth there, as a circle written in quarters is, and the way a corner
    /// turns where it is not.
    steps: Ivl,
}

/// Whether [`bends_apart`] reads the curve: a line, a circle or a NURBS curve.
const fn read_as_graph(c: &Curve2) -> bool {
    matches!(c, Curve2::Line(_) | Curve2::Circle(_) | Curve2::Nurbs(_))
}

/// The first and second derivative over `[lo, hi]` of a curve with no knot inside it. A NURBS
/// curve's are its own at `lo` and what the third adds over the way from there: the hull of the
/// second alone is the whole span's however short the cell.
fn first_two(c: &Curve2, lo: f64, hi: f64) -> [[Ivl; 2]; 2] {
    if !matches!(c, Curve2::Nurbs(_)) {
        let [d1, d2] = c.enclose_derivs_over::<2>(Ivl::new(lo, hi)).d;
        return [[d1.x, d1.y], [d2.x, d2.y]];
    }
    let [d1, d2] = c.jet_over::<Ivl, 2>(Ivl::from(lo), Approach::Above).d;
    let [_, _, d3] = c.enclose_derivs_over::<3>(Ivl::new(lo, hi)).d;
    let h = Ivl::new(0.0, (Ivl::from(hi) - Ivl::from(lo)).hi);
    let d2 = [d2.x + d3.x * h, d2.y + d3.y * h];
    [[d1.x + d2[0] * h, d1.y + d2[1] * h], d2]
}

/// The point of a clamped NURBS curve without weights at an end of its knots, its own first or
/// last control point: with no rounding, where a gap of the coordinates' last bits decides
/// ([`last_common`]). With weights the stored point is a quotient, rounded, and is not taken.
fn end_point(c: &Curve2, t: f64) -> Option<Point2> {
    let Curve2::Nurbs(n) = c else {
        return None;
    };
    if n.weights().is_some() {
        return None;
    }
    // the knots rise, so an end is clamped where the knot `degree` from it is the same
    let (knots, degree) = (n.knots(), n.degree());
    let last = knots.len().checked_sub(1)?;
    let is = |i: Option<usize>| i.and_then(|i| knots.get(i)) == Some(&t);
    let [x, y] = if is(Some(0)) && is(Some(degree)) {
        *n.points().first()?
    } else if is(Some(last)) && is(last.checked_sub(degree)) {
        *n.points().last()?
    } else {
        return None;
    };
    Some(Point2::new(x, y))
}

/// Where `c` is at `t`, from `o`, enclosed; `None` where it is not. A NURBS curve's by de Boor's
/// halvings of its control points taken from `o`: near the point `o` they round by their own spacing
/// and not by how far the curve lies from the origin, where 3e-13 of rounding at 60 hid whether two
/// curves cross within 2e-5 of their end (row PF8924). With weights they are the stored numerators
/// `H`, which every point is read from, less `w o` with that product's own rounding: `w P` is only
/// near `H`, by 2.5e-13 at 4000, which is as much as a crossing 6e-5 on turns on. A line and a circle
/// are taken from `o` by their origin and centre.
fn seen_from(c: &Curve2, t: f64, o: Point2) -> Option<Point2<Ivl>> {
    let away = |p: Point2<Ivl>| Point2::new(p.x - Ivl::from(o.x), p.y - Ivl::from(o.y));
    if let Some(p) = end_point(c, t) {
        return Some(away(Point2::new(p.x.into(), p.y.into())));
    }
    let on = |p: Point2<Ivl>| (p.x.is_finite() && p.y.is_finite()).then_some(p);
    let n = match c {
        Curve2::Nurbs(n) => n,
        Curve2::Line(l) => {
            let (from, d, t) = (away(l.origin().map(Ivl::from)), l.direction(), Ivl::from(t));
            return on(Point2::new(
                from.x + t.times_point(d.x),
                from.y + t.times_point(d.y),
            ));
        }
        Curve2::Circle(k) => {
            // over its angle a circle's place from its centre is its second derivative turned round
            let [_, d2] = k.jet_over::<Ivl, 2>(Ivl::from(t)).d;
            let from = away(k.frame().origin().map(Ivl::from));
            return on(Point2::new(from.x - d2.x, from.y - d2.y));
        }
        _ => return on(away(c.enclose_derivs_over::<1>(Ivl::from(t)).point)),
    };
    let (knots, degree) = (n.knots(), n.degree());
    let count = n.points().len();
    // the span of `t`, the last one at the curve's end
    let span = (knots.partition_point(|k| *k <= t).checked_sub(1)?).min(count.checked_sub(1)?);
    let first = span.checked_sub(degree)?;
    let mut d: Vec<[Ivl; 3]> = (first..=span)
        .map(|i| {
            if let (Some(h), Some(w)) = (n.weighted_points(), n.weights()) {
                let ([x, y], w) = (*h.get(i)?, *w.get(i)?);
                // (none is exactly 0)
                let less =
                    |h: f64, o: f64| numerator_off(h, w, o).unwrap_or_else(|| Ivl::from(0.0));
                return Some([less(x, o.x), less(y, o.y), Ivl::from(w)]);
            }
            let [x, y] = *n.points().get(i)?;
            let p = away(Point2::new(x.into(), y.into()));
            Some([p.x, p.y, Ivl::from(1.0)])
        })
        .collect::<Option<_>>()?;
    for level in 1..=degree {
        for j in (level..=degree).rev() {
            let (lo, hi) = (
                *knots.get(first + j)?,
                *knots.get(first + j + degree + 1 - level)?,
            );
            let wide = Ivl::from(hi) - Ivl::from(lo);
            if !wide.is_positive() {
                return None;
            }
            let part = (Ivl::from(t) - Ivl::from(lo)) / wide;
            let ([x0, y0, w0], [x1, y1, w1]) = (*d.get(j - 1)?, *d.get(j)?);
            let mix = |a: Ivl, b: Ivl| a + part * (b - a);
            *d.get_mut(j)? = [mix(x0, x1), mix(y0, y1), mix(w0, w1)];
        }
    }
    let [x, y, w] = *d.last()?;
    match n.weights() {
        Some(_) if w.is_positive() => on(Point2::new(x / w, y / w)),
        Some(_) => None,
        None => on(Point2::new(x, y)),
    }
}

/// The knots of `c` strictly inside `r`, each as often as it is there.
fn knots_in(c: &Curve2, r: [f64; 2]) -> &[f64] {
    let Curve2::Nurbs(n) = c else {
        return &[];
    };
    let knots = n.knots();
    let from = knots.partition_point(|k| *k <= r[0]);
    let to = knots.partition_point(|k| *k < r[1]);
    knots.get(from..to).unwrap_or_default()
}

/// The most spans of a curve read in one go, between two looks at the budget and the stop
/// ([`paid`]).
const SPANS: usize = 1 << 14;

/// How many spans an enclosure of `c` over `r` goes over, the point `r[0] == r[1]` too. A curve on a
/// chart tells its own ([`OnChart::spans_over`](scx_curve::OnChart::spans_over)): it reads its 3-D
/// curve over the range its parameter's shift is taken back to, rounded outward, which far along the
/// parameter holds thousands of knots that are one number with an end of `r`, or with a point.
pub(crate) fn spans_read(c: &Curve2, r: [f64; 2]) -> usize {
    match c {
        Curve2::OnChart(o) => o.spans_over(r[0], r[1]),
        _ => 1 + knots_in(c, r).len(),
    }
}

/// Charges the enclosures `reads` before they are made and looks at the stop: each span but the
/// first of each, which is in the caller's own charge. `false`, and nothing charged, where they go
/// over more than [`SPANS`] together: they are not to be made then.
fn paid<const N: usize>(
    reads: [(&Curve2, [f64; 2]); N],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    stop.check()?;
    let spans = reads
        .iter()
        .fold(0_usize, |n, (c, r)| n.saturating_add(spans_read(c, *r)));
    if spans > SPANS {
        return Ok(false);
    }
    budget.charge(spans.saturating_sub(N) as u64)?;
    Ok(true)
}

/// `curve` over the cells of `r` from its end `at` on, cut at its knots, each a graph over `along`
/// (a unit direction, taken into the range from the end by `sign`). `None` where a cell is not
/// proved one, or the curve may part at a knot.
fn graph(
    curve: &Curve2,
    r: [f64; 2],
    (at, sign): (f64, f64),
    along: [f64; 2],
    o: Point2,
) -> Option<Graph> {
    let [dx, dy] = along;
    let on = |x: Ivl, y: Ivl| x.times_point(dx) + y.times_point(dy);
    let off = |x: Ivl, y: Ivl| y.times_point(dx) - x.times_point(dy);
    let point = |t: f64| curve.enclose_derivs_over::<1>(Ivl::from(t)).point;
    let slope = |t: f64, side: Approach| {
        let [d] = curve.jet_over::<Ivl, 1>(Ivl::from(t), side).d;
        let run = on(d.x, d.y).times_point(sign);
        run.is_positive().then(|| off(d.x, d.y) / on(d.x, d.y))
    };
    let start =
        end_point(curve, at).map_or_else(|| point(at), |p| Point2::new(p.x.into(), p.y.into()));
    let into = if sign > 0.0 {
        Approach::Above
    } else {
        Approach::Below
    };
    let first = slope(at, into)?;
    let far = if sign > 0.0 { r[1] } else { r[0] };
    let mut nodes: Vec<f64> = (0..CELLS)
        .map(|i| at + (far - at) * (f64::from(i) / f64::from(CELLS)))
        .chain([far])
        .collect();
    let mut steps = Ivl::from(0.0);
    if let Curve2::Nurbs(n) = curve {
        for run in knots_in(curve, r).chunk_by(|a, b| a == b) {
            let k = *run.first()?;
            if run.len() > n.degree() {
                return None;
            }
            // from the cell before it to the one after, the way the graph runs
            let (up, down) = (slope(k, Approach::Above)?, slope(k, Approach::Below)?);
            let step = if sign > 0.0 { up - down } else { down - up };
            steps = steps + step.hull(Ivl::from(0.0));
            nodes.push(k);
        }
        nodes.sort_by(|a, b| (sign * a).total_cmp(&(sign * b)));
        nodes.dedup();
    }
    let x = |t: f64| {
        let p = point(t);
        on(p.x - start.x, p.y - start.y)
    };
    let mut cells = nodes
        .windows(2)
        .map(|w| {
            let &[t0, t1] = w else {
                return None;
            };
            let [[ux, uy], [wx, wy]] = first_two(curve, t0.min(t1), t0.max(t1));
            let (x1, y1) = (on(ux, uy), off(ux, uy));
            if !x1.times_point(sign).is_positive() {
                return None;
            }
            let bend = (x1 * off(wx, wy) - y1 * on(wx, wy)) / (x1 * x1.square());
            bend.is_finite().then_some(Bent {
                x: x(t0).hull(x(t1)),
                bend,
            })
        })
        .collect::<Option<Vec<Bent>>>()?;
    // the places rise from cell to cell but for their rounding: widened by it, both ends do
    // ([`last_common`] walks two graphs' cells side by side)
    let mut most = f64::NEG_INFINITY;
    for c in &mut cells {
        most = most.max(c.x.hi);
        c.x.hi = most;
    }
    let mut least = f64::INFINITY;
    for c in cells.iter_mut().rev() {
        least = least.min(c.x.lo);
        c.x.lo = least;
    }
    Some(Graph {
        start,
        seen: seen_from(curve, at, o)?,
        slope: first,
        cells,
        steps,
    })
}

/// The one meet of two curves that share the end `end` and leave it the same way
/// (row `PF8635`), as a base's cut of a round leaves the base's rim. Over the first curve's
/// tangent there each is a graph over its range next to the end ([`graph`]). From the later of
/// the two starts on, `x` along the tangent, let `h` be the height of one over the other, read to
/// the side it is proved to bend to, and before there only one of the two is there. With `h''`
/// between `c > 0` and `C`, and what the slope steps by at the knots passed between `a <= 0` and
/// `b >= 0`, `h` lies between the parabolas `g + (s + a) x + c x^2 / 2` and
/// `G + (S + b) x + C x^2 / 2`, `g`, `G` the least and the most the height may be at the later
/// start and `s`, `S` the slope. So a common point lies where the lower one is not over 0 nor the
/// upper one under it ([`last_common`]). A corner that turns against the bend lowers the first by
/// all it turns, so nothing past it is told by the bend alone.
///
/// Where the lower one has no zero farther than `coin` from the end, whatever the two have in
/// common over the ranges is the end's own meet. Else a gap or a slope to the other side opens a
/// second crossing, a meet of its own however thin the lens before it (row `PF8924`: a round's cut
/// of a base leaves the rim with a gap of 3e-11 and crosses it 0.17 um on, where no halving tells
/// the two apart). It is told where the upper parabola is proved under 0 somewhere, which holds the
/// common points in two stretches: the first within `coin` of the end, or of the second crossing;
/// and the second one where `h` is proved to rise all along, which has one zero ([`crossing_past`]).
/// What is told neither way, a graze too, is the halving search's.
///
/// Lines, circles and NURBS curves are read ([`read_as_graph`]), a NURBS curve cut at its knots.
/// Lengths in uv are taken to the surface by its fastest speed over the ranges ([`fastest`]). Both
/// ranges are halved toward the end until it is proved, at most [`DEPTH`] times; `None` where it
/// never is (the halving search then decides). The answer is for the widest ranges it holds on:
/// two that part slowly are within `coin` of each other a long way on, where the search takes the
/// corner of its ranges for a meet. Each halving is charged the cells and knots it reads, and reads
/// no more than [`KNOTS`].
fn bends_apart(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    end: [(f64, f64); 2],
    surface: &Surface,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SharedEnd>, BooleanError> {
    if !c.iter().all(|c| read_as_graph(c)) {
        return Ok(None);
    }
    let [(s, sa), (u, sb)] = end;
    let j = c[0].enclose_jet_over(s, s).d[0];
    let (dx, dy) = (sa * j.x.mid(), sa * j.y.mid());
    let len = scx_num::fmath::hypot(dx, dy);
    let along = [dx / len, dy / len];
    if !along.iter().all(|x| x.is_finite()) {
        return Ok(None);
    }
    let next = |span: Extent1d, at: f64, sign: f64, w: f64| {
        if sign > 0.0 {
            [at, (at + w).min(span.max())]
        } else {
            [(at - w).max(span.min()), at]
        }
    };
    let mut w = [t[0].length(), t[1].length()];
    let o = c[0].point(s);
    let mut widest: Option<([[f64; 2]; 2], f64)> = None;
    for _ in 0..=DEPTH {
        let near = [next(t[0], s, sa, w[0]), next(t[1], u, sb, w[1])];
        w = w.map(|x| 0.5 * x);
        let read = knots_in(c[0], near[0]).len() + knots_in(c[1], near[1]).len();
        stop.check()?;
        if read > KNOTS {
            budget.charge(1)?;
            continue;
        }
        budget.charge(2 * u64::from(CELLS) + read as u64)?;
        if let (Some(a), Some(b)) = (
            graph(c[0], near[0], (s, sa), along, o),
            graph(c[1], near[1], (u, sb), along, o),
        ) && let Some(common) = last_common(&a, &b, along)
            && let Some(speed) = fastest(surface, c, near, budget)?
        {
            let at = (s, u);
            // what the wider ranges have in common lies on these where it is no farther than
            // these reach: they hold no more than these do
            let (wide, most) = *widest.get_or_insert((near, common.far));
            let over = if most <= common.reach { wide } else { near };
            let also = if speed * common.far <= coin {
                None
            } else if let Some(past) = &common.past
                && common.far <= common.reach
                && speed * past.first.min(2.0 * past.width) <= coin
                && let Some(also) = crossing_past(c, end, near, along, (&a, &b), past, speed, coin)
            {
                Some(also)
            } else {
                continue;
            };
            return Ok(Some(SharedEnd {
                at,
                also,
                near: over,
            }));
        }
    }
    Ok(None)
}

/// No less than how far apart on the surface two points of `c` over the ranges `r` lie for each unit
/// between them in uv; `None` where its derivatives there have no enclosure. A net's pieces there
/// are charged before they are read, and more than [`PIECES`] are not.
fn fastest(
    surface: &Surface,
    c: [&Curve2; 2],
    r: [[f64; 2]; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, BooleanError> {
    if matches!(surface, Surface::Plane(_)) {
        return Ok(Some(1.0));
    }
    let [[lo, hi], [from, to]] = r;
    let (a, b) = (c[0].enclose_over(lo, hi), c[1].enclose_over(from, to));
    let (x, y) = (a.x.hull(b.x), a.y.hull(b.y));
    if let Surface::Nurbs(n) = surface {
        let pieces =
            (pieces_along(n, ParamAxis::U, x)).saturating_mul(pieces_along(n, ParamAxis::V, y));
        if pieces > PIECES {
            return Ok(None);
        }
        budget.charge(pieces as u64)?;
    }
    let Some(j) =
        Extent2d::from_bounds(x.lo, y.lo, x.hi, y.hi).and_then(|over| surface.jet_over(over))
    else {
        return Ok(None);
    };
    let dot = |a: Vec3<Ivl>, b: Vec3<Ivl>| a.x * b.x + a.y * b.y + a.z * b.z;
    // the greater eigenvalue of the metric is no more than its longer row
    let (uu, vv, uv) = (dot(j.su, j.su), dot(j.sv, j.sv), dot(j.su, j.sv));
    let speed = (Ivl::from(uu.hi.max(vv.hi)) + Ivl::from(uv.mag()))
        .sqrt()
        .hi;
    Ok(speed.is_finite().then_some(speed))
}

/// No fewer than the knot spans of `n` along `axis` that `x` goes over, told without reading them;
/// past its ends, where a net with a period is read a turn on, every knot for each turn.
fn pieces_along(n: &NurbsSurface<3>, axis: ParamAxis, x: Ivl) -> usize {
    let (knots, (lo, hi)) = (n.knots(axis), n.knot_vector(axis).ends());
    if lo <= x.lo && x.hi <= hi {
        let from = knots.partition_point(|k| *k < x.lo);
        return knots.partition_point(|k| *k <= x.hi) - from + 1;
    }
    let turn = n.period(axis).map_or(hi - lo, |p| p.min(hi - lo));
    let turns = ((x.hi - x.lo) / turn).ceil() + 1.0;
    // (one past every whole number is none too many, and one not told is)
    if turns.is_finite() {
        knots.len().saturating_mul(turns as usize)
    } else {
        usize::MAX
    }
}

/// The height over the tangent and the slope of the graph of `cells`, `rise` high and `slope`
/// steep at its start, at any place `d` on from there: `h + s d + k d^2 / 2` and `s + k d`, `k`
/// its bend over every cell that `d` reaches. `None` where the graph may end before.
fn carried(g: &Graph, rise: Ivl, d: Ivl) -> Option<(Ivl, Ivl)> {
    let (cells, slope) = (&g.cells, g.slope);
    if d.hi == 0.0 {
        return Some((rise, slope));
    }
    if cells.last()?.x.lo < d.hi {
        return None;
    }
    let bend = (cells.iter())
        .filter(|c| c.x.lo <= d.hi)
        .map(|c| c.bend)
        .reduce(Ivl::hull)?;
    let slope = slope + g.steps;
    let turned = slope * d + (bend * d.square()).times_point(0.5);
    Some((rise + turned, slope + bend * d))
}

/// The points two graphs may have in common over the ranges they are read on ([`last_common`]).
struct Common {
    /// None lies farther than this from their shared end.
    far: f64,
    /// The crossing past the end, where the height is proved under 0 somewhere before it.
    past: Option<Past>,
    /// Both graphs run at least so far along the direction.
    reach: f64,
}

/// A stretch that holds two graphs' second common point, and what lies before it.
struct Past {
    /// The common points before it lie no farther than this from the shared end.
    first: f64,
    /// All of them, the second too, lie within this of each other.
    width: f64,
    /// Where the stretch begins, from the later start on.
    from: f64,
    /// The least the slope may be at the later start, and the least the bend: from `from` on the
    /// height rises at no less than `lean + bend from`.
    lean: f64,
    bend: f64,
    /// How far the second graph starts from the first along the direction.
    shift: Ivl,
}

/// The second common point that `past` tells of, by Newton's method from the far end of its
/// stretch, where the height leads down to it. The height is under 0 before the stretch, not under
/// it at its end, and rises from `past.from` on at `m > 0` or more, so it has one zero there; and
/// where the two points found stand apart by a height of `e` (what they stand apart along the
/// direction taken by the steepest slope into it, their own rounding too), that zero lies within
/// `e / m` along it (the mean value theorem). `None` where that is not proved to be within half
/// of `coin` on the surface.
#[expect(clippy::too_many_arguments, reason = "the proof's read-only context")]
fn crossing_past(
    c: [&Curve2; 2],
    end: [(f64, f64); 2],
    near: [[f64; 2]; 2],
    [dx, dy]: [f64; 2],
    (first, second): (&Graph, &Graph),
    past: &Past,
    speed: f64,
    coin: f64,
) -> Option<(f64, f64)> {
    let start = |c: &Curve2, (at, _): (f64, f64), [lo, hi]: [f64; 2]| {
        let d = c.jet::<1>(at, Approach::Above).d[0];
        (at + (past.from + past.width) / (d.x * dx + d.y * dy)).clamp(lo, hi)
    };
    let from = (start(c[0], end[0], near[0]), start(c[1], end[1], near[1]));
    let (mut s, mut u) = newton_from(c[0], c[1], from, near)?;
    let seen = |s: f64, u: f64| {
        let o = c[0].point(s);
        Some((o, seen_from(c[0], s, o)?, seen_from(c[1], u, o)?))
    };
    // on from there by the gap as it is seen from near by: far out the points themselves round by
    // more than two curves at a hair's angle part in the coincidence
    for _ in 0..CLOSER {
        let (_, p, q) = seen(s, u)?;
        let gap = Vec2::new((p.x - q.x).mid(), (p.y - q.y).mid());
        let d = [(c[0], s), (c[1], u)].map(|(c, t)| c.jet::<1>(t, Approach::Above).d[0]);
        (s, u) = newton_step((s, u), d, gap, near)?;
    }
    let (o, p, q) = seen(s, u)?;
    let on = |x: Ivl, y: Ivl| x.times_point(dx) + y.times_point(dy);
    let off = |x: Ivl, y: Ivl| y.times_point(dx) - x.times_point(dy);
    let later = Ivl::new(past.shift.lo.max(0.0), past.shift.hi.max(0.0));
    let (o, start) = (Point2::<Ivl>::new(o.x.into(), o.y.into()), first.start);
    let x = on(p.x + o.x - start.x, p.y + o.y - start.y) - later;
    let steep = steepest(first).max(steepest(second));
    let (gx, gy) = (q.x - p.x, q.y - p.y);
    let gap = Ivl::from(off(gx, gy).mag()) + Ivl::from(on(gx, gy).mag()) * Ivl::from(steep);
    let least = Ivl::from(past.lean) + Ivl::from(past.bend) * Ivl::from(past.from.min(x.lo));
    if !(x.lo >= 0.0 && least.lo > 0.0) {
        return None;
    }
    let away = gap / least * (Ivl::from(1.0) + Ivl::from(steep)) * Ivl::from(speed);
    (away.hi <= 0.5 * coin).then_some((s, u))
}

/// How many steps [`crossing_past`] takes by the gap seen from near by.
const CLOSER: usize = 3;

/// No less than the slope of `g` anywhere on it, in size.
fn steepest(g: &Graph) -> f64 {
    let (long, bent) = g.cells.iter().fold((0.0_f64, 0.0_f64), |(l, k), p| {
        (l.max(p.x.mag()), k.max(p.bend.mag()))
    });
    (Ivl::from(g.slope.mag()) + Ivl::from(g.steps.mag()) + Ivl::from(long) * Ivl::from(bent)).hi
}

/// The hull of `q`'s bend less `p`'s over the places both graphs have, the second `shift` on from
/// the first. Both graphs' cells rise ([`graph`]), so the two are walked side by side. `None` where
/// so many lie over each other that more than 16 pairs for each cell would be read (their places
/// are then little but rounding).
fn turning(a: &[Bent], b: &[Bent], shift: Ivl) -> Option<Ivl> {
    let mut turn: Option<Ivl> = None;
    let mut left = 16 * (a.len() + b.len());
    let mut b = b;
    for p in a {
        while let Some((q, rest)) = b.split_first()
            && (q.x + shift).hi < p.x.lo
        {
            b = rest;
        }
        for q in b.iter().take_while(|q| (q.x + shift).lo <= p.x.hi) {
            left = left.checked_sub(1)?;
            let d = q.bend - p.bend;
            turn = Some(turn.map_or(d, |t| t.hull(d)));
        }
    }
    turn
}

/// What two graphs over `along` may have in common from their shared end on ([`bends_apart`]);
/// `None` where their bends are not proved to differ to one side.
fn last_common(first: &Graph, second: &Graph, [dx, dy]: [f64; 2]) -> Option<Common> {
    let (a, b) = (&first.cells, &second.cells);
    let (pa, pb) = (first.seen, second.seen);
    let (ox, oy) = (pb.x - pa.x, pb.y - pa.y);
    // the second starts so far along the tangent from the first, and so high over it
    let shift = ox.times_point(dx) + oy.times_point(dy);
    let rise = oy.times_point(dx) - ox.times_point(dy);
    // over the places both have, and so from the later start on
    let turn = turning(a, b, shift)?;
    let side = if turn.lo > 0.0 {
        1.0
    } else if turn.hi < 0.0 {
        -1.0
    } else {
        return None;
    };
    // each read at the later start, however the two starts lie
    let on = |x: Ivl| Ivl::new(x.lo.max(0.0), x.hi.max(0.0));
    let (ya, sa) = carried(first, Ivl::from(0.0), on(shift))?;
    let (yb, sb) = carried(second, rise, on(-shift))?;
    let high = (yb - ya).times_point(side);
    // the slope with whatever of the steps lies before a place
    let lean = (sb - sa + second.steps - first.steps).times_point(side);
    let (c, most) = (turn.mig(), turn.mag());
    let two = Ivl::from(2.0);
    // where the lower parabola is not over 0, from `least` to `x`
    let (g, s) = (Ivl::from(high.lo), Ivl::from(lean.lo));
    let under = s.square() - two * Ivl::from(c) * g;
    let (least, x) = if g.lo >= 0.0 && s.lo >= 0.0 || under.hi < 0.0 {
        (0.0, 0.0)
    } else {
        let root = Ivl::new(under.lo.max(0.0), under.hi).sqrt();
        let near = if g.lo > 0.0 {
            (two * g / (root - s)).lo.max(0.0)
        } else {
            0.0
        };
        (near, ((root - s) / Ivl::from(c)).hi)
    };
    let steep = Ivl::from(1.0) + Ivl::from(steepest(first).max(steepest(second)));
    let out = |x: f64| ((Ivl::from(x.max(0.0)) + Ivl::from(shift.mag())) * steep).hi;
    // where the upper one is under 0, from `down` to `up`
    let (g, s) = (Ivl::from(high.hi), Ivl::from(lean.hi));
    let under = s.square() - two * Ivl::from(most) * g;
    let past = (under.lo > 0.0 && (g.hi <= 0.0 || s.hi < 0.0))
        .then(|| {
            let root = under.sqrt() - s;
            let down = if g.hi <= 0.0 {
                0.0
            } else {
                (two * g / root).hi
            };
            (down, (root / Ivl::from(most)).lo)
        })
        .filter(|(down, up)| down < up)
        .map(|(down, up)| Past {
            first: out(down),
            width: ((Ivl::from(x) - Ivl::from(least)) * steep).hi,
            from: up,
            lean: lean.lo,
            bend: c,
            shift,
        });
    let reach = [a, b]
        .into_iter()
        .filter_map(|c| c.last().map(|c| c.x.mig()))
        .fold(f64::INFINITY, f64::min);
    let far = out(x);
    far.is_finite().then_some(Common { far, past, reach })
}

/// The most the sine between two curves may be, where one ends inside the other, for the end to be
/// read by [`inside_end`]: one that leaves more steeply is the halving search's.
const ALONG: f64 = 0.01;

/// The meet of two curves, in either order, at an end of one that lies within `coin` of the other
/// inside its span and leaves it along it (row `PF8924`: a round's cut that ends on the rim a hair
/// short of the corner before it). The other is taken in two at the end's foot: from there on the
/// ending curve's side they share an end and are proved to bend apart ([`bends_apart`]), and the
/// part behind the foot runs the opposite way ([`shared_end`]). `t` are the ranges looked at, and
/// only an end that is one of the curve's whole span `spans` is taken. `None` where no end is so,
/// or it is not proved.
fn inside_end(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    spans: [Extent1d; 2],
    surface: &Surface,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SharedEnd>, BooleanError> {
    if !c.iter().all(|c| read_as_graph(c)) {
        return Ok(None);
    }
    for turned in [false, true] {
        let ([a, b], [ta, tb], own) = if turned {
            ([c[1], c[0]], [t[1], t[0]], spans[1])
        } else {
            (c, t, spans[0])
        };
        for (end, sign) in [(ta.min(), 1.0), (ta.max(), -1.0)] {
            if end != own.min() && end != own.max() {
                continue;
            }
            budget.charge(1)?;
            stop.check()?;
            let p = a.point(end);
            let u = match b.invert(p, Some(&tb), budget, stop) {
                Ok(on) => on.foot().at,
                Err(CurveError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
                Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
                Err(_) => continue,
            };
            if !(tb.min() < u && u < tb.max())
                || surface.point(b.point(u)).distance(surface.point(p)) > coin
            {
                continue;
            }
            let d = a.jet::<1>(end, Approach::Above).d[0];
            let e = b.jet::<1>(u, Approach::Above).d[0];
            if (d.x * e.y - d.y * e.x).abs() > ALONG * d.length() * e.length() {
                continue;
            }
            let halves = Extent1d::new(tb.min(), u).zip(Extent1d::new(u, tb.max()));
            let Some((back, on)) = halves else {
                continue;
            };
            let mut half = |tb: Extent1d, way: f64| {
                let ends = [(end, sign), (u, way)];
                shared_end([a, b], [ta, tb], ends, surface, coin, budget, stop)
            };
            let Some(below) = half(back, -1.0)? else {
                continue;
            };
            let Some(above) = half(on, 1.0)? else {
                continue;
            };
            // of the ending curve the shorter of the two ranges, which both hold its end
            let short = |x: [f64; 2], y: [f64; 2]| if x[1] - x[0] < y[1] - y[0] { x } else { y };
            let na = short(below.near[0], above.near[0]);
            let nb = [below.near[1][0], above.near[1][1]];
            let also = above.also.or(below.also);
            return Ok(Some(if turned {
                SharedEnd {
                    at: (u, end),
                    also: also.map(|(s, u)| (u, s)),
                    near: [nb, na],
                }
            } else {
                SharedEnd {
                    at: (end, u),
                    also,
                    near: [na, nb],
                }
            }));
        }
    }
    Ok(None)
}

/// The meet of a curve with a line, in either order, at an end of the curve that lies on the line
/// inside its span and leaves it along the line to one side (row `PF9048`: a round is tangent to
/// the wall it rolls on, so its section on an end face leaves the wall's edge there along it): a
/// touch, which no halving tells from two crossings. Three things are proved of the curve's range
/// `near` the end:
///
/// - its part next to the end lies whole within `coin` of the end in space, so whatever that part
///   has in common with the line is the end's meet, as at a shared end ([`meets`]);
/// - where that part ends, `f`, the determinant of the line's direction and the way from its
///   origin to the curve, is proved clear of 0;
/// - past there `f` is proved to move on away from 0, over stretches each as long as all before it,
///   up to the first where that is not proved.
///
/// So the end is the one meet over `near`, and the rest of the curve is the halving search's. A
/// curve that crosses the line again, however near the end past the merge distance, turns back
/// first, and `near` stops short of the turn. `None` where no end is so, or not proved. Not asked
/// where uv does not tell places apart (a pole).
fn touching_end(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    surface: &Surface,
    coin: f64,
) -> Option<SharedEnd> {
    match c {
        [a, Curve2::Line(line)] => touching(a, line, t, surface, coin),
        [Curve2::Line(line), a] => {
            let SharedEnd { at, near, .. } = touching(a, line, [t[1], t[0]], surface, coin)?;
            Some(SharedEnd {
                at: (at.1, at.0),
                also: None,
                near: [near[1], near[0]],
            })
        }
        _ => None,
    }
}

/// [`touching_end`] of the curve `a` over `t[0]` with `line` over `t[1]`.
fn touching(
    a: &Curve2,
    line: &Line2,
    t: [Extent1d; 2],
    surface: &Surface,
    coin: f64,
) -> Option<SharedEnd> {
    let (o, d) = (line.point(0.0), line.direction());
    let (dx, dy) = (Ivl::from(d.x), Ivl::from(d.y));
    let f = |x: f64, y: f64| {
        let q = a.enclose_over(x, y);
        dx * (q.y - Ivl::from(o.y)) - dy * (q.x - Ivl::from(o.x))
    };
    let (lo, hi) = (t[0].min(), t[0].max());
    [(lo, 1.0), (hi, -1.0)].into_iter().find_map(|(end, sign)| {
        let p = a.point(end);
        let u = ((p.x - o.x) * d.x + (p.y - o.y) * d.y) / (d.x * d.x + d.y * d.y);
        let at = surface.point(p);
        let off = surface.point(line.point(u)).distance(at);
        if !(t[1].min() < u && u < t[1].max() && off <= ON_LINE * coin) {
            return None;
        }
        // the ranges proved are kept by their own ends, never by a width: the span's width rounds,
        // and one that says the whole span is reached may stop short of its other end (t2 1305B)
        let other = if sign > 0.0 { hi } else { lo };
        let ordered = |x: f64, y: f64| [x.min(y), x.max(y)];
        let into = |w: f64| (end + sign * w).clamp(lo, hi);
        let mut w = hi - lo;
        let held = (0..=DEPTH).find_map(|_| {
            w *= 0.5;
            let to = into(w);
            let [x, y] = ordered(end, to);
            let ball = space_box(surface, a.enclose_over(x, y))?;
            (x < y && ball.max_distance_to_point(at) <= coin).then_some(to)
        })?;
        let from = f(held, held);
        let side = if from.lo > 0.0 {
            sign
        } else if from.hi < 0.0 {
            -sign
        } else {
            return None;
        };
        let mut far = held;
        while far != other {
            // each stretch as long as all before it; the last ends at the span's other end itself
            w *= 2.0;
            let next = if w < hi - lo { into(w) } else { other };
            let [x, y] = ordered(far, next);
            let j = a.enclose_jet_over(x, y).d[0];
            if x < y && (dx * j.y - dy * j.x).times_point(side).lo > 0.0 {
                far = next;
            } else {
                break;
            }
        }
        (far != held).then_some(SharedEnd {
            at: (end, u),
            also: None,
            near: [ordered(end, far), [t[1].min(), t[1].max()]],
        })
    })
}

/// The one meet of two lines along one line that share an end and run opposite ways from
/// it, as an edge of the boundary that carries a curve on past the face does: the ends'
/// parameters. Away from the end they only come farther apart, so there is no other.
fn end_to_end(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    surface: &Surface,
    slack: Option<f64>,
    coin: f64,
) -> Option<(f64, f64)> {
    let [Curve2::Line(a), Curve2::Line(b)] = c else {
        return None;
    };
    let (da, db) = (a.direction(), b.direction());
    if (da.x * db.y - da.y * db.x).abs() > PARALLEL * da.length() * db.length() {
        return None;
    }
    joined_ends(c, t, surface, coin)
        .find(|[(s, sa), (u, sb)]| {
            sa * sb * da.dot(db) < 0.0
                && one_place([c[0].point(*s), c[1].point(*u)], surface, slack)
        })
        .map(|[(s, _), (u, _)]| (s, u))
}

/// The surface's certified box in space over the uv box `b`; `None` where it has none.
fn space_box(surface: &Surface, b: Point2<Ivl>) -> Option<Extent3d> {
    surface.box_over(Extent2d::from_bounds(b.x.lo, b.y.lo, b.x.hi, b.y.hi)?)
}

/// The parameter of `c` nearest `pole` in space among the ends of its range `r` and of
/// its whole span `whole`.
fn nearest(c: &Curve2, r: [f64; 2], whole: Extent1d, surface: &Surface, pole: Point3) -> f64 {
    [whole.min(), whole.max(), r[0], r[1]]
        .into_iter()
        .map(|s| (surface.point(c.point(s)).distance(pole), s))
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .map_or(r[0], |(_, s)| s)
}

/// Whether the curves are proved to meet nowhere over the ranges `r`, from their middles `m`: with
/// the derivatives over the ranges in `d`, whose determinant `det` is clear of 0, a meet lies at
/// `m - J^-1 (a(m) - b(m))` for some `J` in `[a', -b']` (the mean value theorem for each coordinate,
/// joints and all), and all of that lies outside a range of one of the two. It is asked of a pair
/// whose determinant is clear of 0 where Newton's method found no meet, and that such a pair is empty
/// is all it tells: where a crossing is, how many there are, and the pairs whose determinant is not
/// clear of 0 are the search's own. The points in the middle are charged before they are read, and
/// where they go over too many spans ([`paid`]) nothing is told.
fn none_in(
    [a, b]: [&Curve2; 2],
    r: [[f64; 2]; 2],
    [da, db]: [Vec2<Ivl>; 2],
    det: Ivl,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let [s, u] = r.map(|r| 0.5 * (r[0] + r[1]));
    if !paid([(a, [s, s]), (b, [u, u])], budget, stop)? {
        return Ok(false);
    }
    let (p, q) = (a.enclose_over(s, s), b.enclose_over(u, u));
    let (x, y) = (p.x - q.x, p.y - q.y);
    let past = |at: f64, step: Ivl, r: [f64; 2]| {
        let to = Ivl::from(at) + step;
        to.hi < r[0] || r[1] < to.lo
    };
    // [da, -db] (ds, du) = -(x, y), and `det` is da x db
    Ok(past(s, (db.x * y - db.y * x) / det, r[0]) || past(u, (da.x * y - da.y * x) / det, r[1]))
}

/// Whether two boxes stand more than `slack` apart in either coordinate.
fn apart(a: Point2<Ivl>, b: Point2<Ivl>, slack: f64) -> bool {
    a.x.lo > b.x.hi + slack
        || b.x.lo > a.x.hi + slack
        || a.y.lo > b.y.hi + slack
        || b.y.lo > a.y.hi + slack
}

/// Newton's method on `a(s) - b(u) = 0` from the middle of the ranges `sa` and `sb`, each
/// step's point held to the ranges, and to the curves' whole spans `whole` at their ends
/// (a curve a hair short of the other meets it at its end).
fn newton(
    a: &Curve2,
    b: &Curve2,
    sa: [f64; 2],
    sb: [f64; 2],
    whole: [Extent1d; 2],
) -> Option<(f64, f64)> {
    let held = |r: [f64; 2], w: Extent1d| [r[0].max(w.min()), r[1].min(w.max())];
    let from = (0.5 * (sa[0] + sa[1]), 0.5 * (sb[0] + sb[1]));
    newton_from(a, b, from, [held(sa, whole[0]), held(sb, whole[1])])
}

/// [`newton`] from the parameters `from`, each step held to the ranges `r`.
fn newton_from(a: &Curve2, b: &Curve2, from: (f64, f64), r: [[f64; 2]; 2]) -> Option<(f64, f64)> {
    let (mut s, mut u) = from;
    for _ in 0..STEPS {
        let (ja, jb) = (
            a.jet::<1>(s, Approach::Above),
            b.jet::<1>(u, Approach::Above),
        );
        let gap = ja.point - jb.point;
        let (ns, nu) = newton_step((s, u), [ja.d[0], jb.d[0]], gap, r)?;
        let done =
            (ns - s).abs() <= 1e-15 * (1.0 + s.abs()) && (nu - u).abs() <= 1e-15 * (1.0 + u.abs());
        (s, u) = (ns, nu);
        if done {
            break;
        }
    }
    Some((s, u))
}

/// One step of it, from the places `(s, u)` whose points stand `gap` apart.
fn newton_step(
    (s, u): (f64, f64),
    [da, db]: [Vec2; 2],
    gap: Vec2,
    r: [[f64; 2]; 2],
) -> Option<(f64, f64)> {
    // [da, -db] (ds, du) = -gap
    let det = -da.x * db.y + da.y * db.x;
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    let ds = (-gap.x * -db.y - -db.x * -gap.y) / det;
    let du = (da.x * -gap.y - da.y * -gap.x) / det;
    let hold = |x: f64, r: [f64; 2]| x.clamp(r[0], r[1]);
    Some((hold(s + ds, r[0]), hold(u + du, r[1])))
}

/// The index of the mark at `uv` (the one within `coin` of it on the surface, else a new
/// one).
fn note(marks: &mut Vec<Mark>, uv: Point2, surface: &Surface, coin: f64) -> usize {
    let at = surface.point(uv);
    if let Some(k) = marks.iter().position(|m| m.at.distance(at) <= coin) {
        return k;
    }
    marks.push(Mark {
        uv,
        at,
        edges: Vec::new(),
    });
    marks.len() - 1
}

/// Records mark `k` at parameter `s` of curve `i`, once.
fn add(on: &mut [Vec<(f64, usize)>], i: usize, s: f64, k: usize) {
    if let Some(m) = on.get_mut(i)
        && !m.iter().any(|(_, j)| *j == k)
    {
        m.push((s, k));
    }
}

/// The pieces of curve `c` between its marks `ms` that lie inside the face, into `kept`.
#[expect(clippy::too_many_arguments, reason = "the call's read-only context")]
fn pieces(
    i: usize,
    c: &Read,
    mut ms: Vec<(f64, usize)>,
    view: Face<'_>,
    surface: &Surface,
    marks: &mut Vec<Mark>,
    coin: f64,
    kept: &mut Vec<Piece>,
) -> Result<(), BooleanError> {
    let inside = |t: f64| -> Result<bool, BooleanError> {
        match view.contains_uv(c.pcurve.point(t)) {
            Some(UvSide::Inside) => Ok(true),
            Some(UvSide::Outside | UvSide::Near) => Ok(false),
            None => Err(unsupported(CutUnsupported::Undecided(i))),
        }
    };
    // A closed curve that is not a turn is cut at its start, so each piece is one interval.
    if c.closed {
        let k = note(marks, c.pcurve.point(c.span.min()), surface, coin);
        ms.retain(|(_, j)| *j != k);
        ms.push((c.span.min(), k));
        ms.push((c.span.max(), k));
    }
    if c.turn && !ms.is_empty() {
        // On a turn every mark's parameter is read in the turn from the span's start.
        for m in &mut ms {
            m.0 = c.span.min() + (m.0 - c.span.min()).rem_euclid(TAU);
        }
    }
    ms.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    let mut push = |a: f64, b: f64, ends: Option<[usize; 2]>| -> Result<(), BooleanError> {
        if let Some(t) = Extent1d::new(a, b)
            && inside(t.mid())?
        {
            kept.push(Piece {
                cut: i,
                curve: c.curve.clone(),
                t,
                ends,
                pcurve: Some(c.pcurve.clone()),
            });
        }
        Ok(())
    };
    let (Some(first), Some(last)) = (ms.first().copied(), ms.last().copied()) else {
        if c.turn {
            push(c.span.min(), c.span.max(), None)?;
        } else if inside(c.span.mid())? {
            return Err(refuse(CutRefusal::Dangles(i)));
        }
        return Ok(());
    };
    for w in ms.windows(2) {
        if let [(ta, pa), (tb, pb)] = *w {
            push(ta, tb, Some([pa, pb]))?;
        }
    }
    if c.turn {
        push(last.0, first.0 + TAU, Some([last.1, first.1]))?;
    } else if !c.closed {
        // The stretches beyond the first and the last mark: inside the face, an end hangs.
        let far = |t: f64, k: usize| {
            marks
                .get(k)
                .is_some_and(|m| m.at.distance(c.curve.point(t)) > coin)
        };
        for (a, b, at, k) in [
            (c.span.min(), first.0, c.span.min(), first.1),
            (last.0, c.span.max(), c.span.max(), last.1),
        ] {
            if let Some(t) = Extent1d::new(a.min(b), a.max(b))
                && far(at, k)
                && inside(t.mid())?
            {
                return Err(refuse(CutRefusal::Dangles(i)));
            }
        }
    }
    Ok(())
}

/// The merged points of stage 5: each mark on the face's vertex within coincidence of it,
/// else on the edges it was met on (at the edge's parameter), else inside the face.
fn merged(
    body: &Brep,
    view: Face<'_>,
    marks: &[Mark],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point>, BooleanError> {
    let ops = crate::geom::Operands { a: body, b: body };
    let mut verts: Vec<VertexId> = view
        .loops()
        .flat_map(|lp| lp.uses().flat_map(|u| u.edge().ends()))
        .collect();
    verts.sort_unstable();
    verts.dedup();
    let mut out = Vec::with_capacity(marks.len());
    for m in marks {
        if let Some((v, vp)) = nearest_vertex(ops, &verts, m.at, &mut || one_more(budget, stop))? {
            out.push(Point {
                at: vp,
                anchor: Some((crate::geom::Side::A, v)),
                gap: 0.0,
                on: [vec![On::Vertex(v)], Vec::new()],
                tangent: false,
                banded: false,
                crossed: 0.0,
                inside: Vec::new(),
            });
            continue;
        }
        let mut on: Vec<On> = m
            .edges
            .iter()
            .map(|&(edge, t)| On::Edge { edge, t })
            .collect();
        on.sort_by_key(|o| match o {
            On::Edge { edge, .. } => Some(*edge),
            _ => None,
        });
        if on.is_empty() {
            on.push(On::Face {
                face: view.id(),
                uv: m.uv,
            });
        }
        out.push(Point {
            at: m.at,
            anchor: None,
            gap: 0.0,
            on: [on, Vec::new()],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        });
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::PI;
    use std::sync::Arc;

    use scx_curve::Circle2;
    use scx_num::frame::{Frame2, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::blend::{
        Blend, BlendNet, NetFit, NetParts, Section, Side, Size, SpanClaim, Support, Undecided,
    };
    use scx_surface::{BlendSurface, Procedural};

    use super::*;

    fn span(lo: f64, hi: f64) -> Extent1d {
        Extent1d::new(lo, hi).unwrap()
    }

    fn line(at: [f64; 2], along: [f64; 2]) -> Curve2 {
        let [x, y] = at;
        let [dx, dy] = along;
        Curve2::Line(Line2::new(Point2::new(x, y), Vec2::new(dx, dy)).unwrap())
    }

    fn wall() -> Surface {
        let r = Length::from_mm(1.0);
        Surface::Cylinder(Cylinder::new(Frame::WORLD, r, Sense::Forward).unwrap())
    }

    /// What [`meets`] answers on a plane for the line `(t, 0)` and a spline of `points` on `knots`,
    /// both over `[0, 1]` and within 1e-5, taken in either order: the line's parameters.
    fn beside_a_line(knots: Vec<f64>, points: Vec<[f64; 2]>) -> [Option<Vec<f64>>; 2] {
        let degree = knots.iter().take_while(|k| **k == 0.0).count() - 1;
        let kv = KnotVector::new(degree, knots).unwrap();
        let b = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()));
        let a = line([0.0, 0.0], [1.0, 0.0]);
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (t, coin) = ([span(0.0, 1.0); 2], 1e-5);
        [false, true].map(|turned| {
            let c = if turned { [&b, &a] } else { [&a, &b] };
            let (mut budget, stop) = (Budget::unlimited(), &Stop::new());
            let found = meets(c, t, &plane, Some(4.0 * coin), coin, &mut budget, stop).unwrap();
            found.map(|m| m.iter().map(|&(s, u)| if turned { u } else { s }).collect())
        })
    }

    /// Row PF8635 (t2 1290U): a spline that leaves a line at their shared end, turns a corner at a
    /// knot and crosses it again at 0.75 is met there too.
    #[test]
    fn a_corner_after_a_shared_end_does_not_hide_the_next_crossing() {
        let points = vec![[0.0, 0.0], [0.5, 0.000_32], [1.0, -0.000_32]];
        for found in beside_a_line(vec![0.0, 0.0, 0.5, 1.0, 1.0], points) {
            let found = found.unwrap();
            assert_eq!(found.len(), 2, "{found:?}");
            assert!(found[0].abs() < 1e-9 && (found[1] - 0.75).abs() < 1e-6);
        }
    }

    /// Row PF8635 (t2 1290U): `y = 0.0001 t (t - 0.5)` dips under the line by 0.625 of the
    /// coincidence and crosses it again half way along: never the shared end alone.
    #[test]
    fn a_dip_thinner_than_the_coincidence_is_not_a_shared_end_s_touch() {
        let points = vec![[0.0, 0.0], [0.5, -0.000_025], [1.0, 0.000_05]];
        for found in beside_a_line(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], points) {
            let both = found.as_ref().is_none_or(|m| {
                m.iter().any(|t| t.abs() < 1e-6) && m.iter().any(|t| (t - 0.5).abs() < 0.1)
            });
            assert!(both, "{found:?}");
        }
    }

    /// Row PF8635 (t2 1295M): a smooth spline that starts 9e-6 before the line's end, 1e-8 over
    /// it, bends down before the line begins and comes back through it at 3.7967e-5, outside the
    /// end's merge ball, is met there too whichever curve is first.
    #[test]
    fn a_bend_before_the_later_of_two_starts_does_not_hide_the_next_crossing() {
        let h = 1e-8;
        let points = vec![
            [-9e-6, h],
            [-7e-6, h],
            [-4e-6, h],
            [26e-6, h - 30e-6],
            [55e-6, h - 30e-6 + 29e-6 * 1.9],
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0625, 0.09375, 1.0, 1.0, 1.0];
        for found in beside_a_line(knots, points) {
            let found = found.unwrap();
            assert_eq!(found.len(), 2, "{found:?}");
            assert!(found[0].abs() < 1e-5 && (found[1] - 3.796_664e-5).abs() < 1e-9);
        }
    }

    /// The same within one polynomial piece: in micrometres from its start, 9 before the line's, the
    /// cubic `0.01 - 0.01 x^2 (1 - x / 25.5)` bends down until 8.5 and up over all the line has. Undecided or both,
    /// never the shared end alone.
    #[test]
    fn one_piece_s_bend_before_the_later_start_does_not_hide_the_next_crossing() {
        let points = vec![
            [-9e-6, 0.01e-6],
            [11e-6, 0.01e-6],
            [31e-6, -11.99e-6],
            [51e-6, (0.01 - 36.0 + 36.0 * 60.0 / 25.5) * 1e-6],
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        for found in beside_a_line(knots, points) {
            let both = found.as_ref().is_none_or(|m| {
                m.iter().any(|t| t.abs() < 1e-5) && m.iter().any(|t| (t - 16.46e-6).abs() < 1e-8)
            });
            assert!(both, "{found:?}");
        }
    }

    /// The dip's curve without its dip, `y = 0.0001 t^2`: 0.316 long within the coincidence, and
    /// met at the shared end alone.
    #[test]
    fn a_curve_that_bends_off_a_line_from_a_shared_end_meets_it_there_alone() {
        let points = vec![[0.0, 0.0], [0.5, 0.0], [1.0, 0.000_1]];
        for found in beside_a_line(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], points) {
            assert_eq!(found, Some(vec![0.0]));
        }
    }

    /// The meets' parameters on both curves, or `None` undecided.
    type Found = Result<Option<Vec<(f64, f64)>>, BooleanError>;

    /// What `lifted_meets` answers for lines on the unit wall within 1e-5, and the work spent.
    fn on_the_wall(
        c: [&Curve2; 2],
        t: [Extent1d; 2],
        mut budget: Budget,
        stop: &Stop,
    ) -> (Found, u64) {
        let (wall, coin) = (wall(), 1e-5);
        let reach = [
            reach_of(c[0], t[0], &wall, coin),
            reach_of(c[1], t[1], &wall, coin),
        ];
        assert!(reach[0].is_some() && reach[1].is_some());
        let slack = Some(4.0 * coin);
        let found = lifted_meets(c, t, reach, &wall, slack, coin, &mut budget, stop);
        (found, budget.used())
    }

    /// The line `y = 0` and the quadratic `y = x (x - 1.5) / 8` on a plane, in units of the
    /// merge distance: they share the end at 0, leave it the same way and cross again at 1.5.
    /// All of the first `[0, 1.8]` of both lies within 2 of the end, and the crossing is
    /// outside the end's merge ball: it is a meet of its own.
    #[test]
    fn a_crossing_past_a_shared_ends_merge_ball_is_met() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let far = 14.4;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, far, far, far]).unwrap();
        let y = |x: f64| x * (x - 1.5) / 8.0;
        let points = vec![[0.0, 0.0], [0.5 * far, -0.75 * far / 8.0], [far, y(far)]];
        let b = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        assert!((b.point(3.0).y - y(3.0)).abs() < 1e-12);
        let a = line([0.0, 0.0], [1.0, 0.0]);
        let whole = span(0.0, far);
        for c in [[&a, &b], [&b, &a]] {
            let mut budget = Budget::unlimited();
            let found = meets(
                c,
                [whole; 2],
                &plane,
                Some(4.0),
                1.0,
                &mut budget,
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            let near = |x: f64| {
                let on = |c: &Curve2, t: f64| c.point(t).distance(Point2::new(x, 0.0)) <= 1.0;
                found
                    .iter()
                    .filter(|&&(s, u)| on(c[0], s) && on(c[1], u))
                    .count()
            };
            assert_eq!((near(0.0), near(1.5)), (1, 1), "{found:?}");
        }
    }

    /// A parabola `y = k x^2 + gap` over `[-far, far]`, or from 0 where `half`, on a plane.
    fn parabola(k: f64, gap: f64, far: f64, half: bool) -> (Curve2, Extent1d) {
        parabola_over(k, gap, [if half { 0.0 } else { -far }, far])
    }

    /// The parabola `y = k x^2 + gap` over `[from, far]`, on a plane.
    fn parabola_over(k: f64, gap: f64, [from, far]: [f64; 2]) -> (Curve2, Extent1d) {
        let knots = KnotVector::new(2, vec![from, from, from, far, far, far]).unwrap();
        let points = vec![
            [from, k * from * from + gap],
            [0.5 * (from + far), k * from * far + gap],
            [far, k * far * far + gap],
        ];
        let c = NurbsCurve::new(knots, points, None).unwrap();
        (Curve2::Nurbs(Arc::new(c)), span(from, far))
    }

    /// The curve run the other way over the same range.
    fn back(c: &Curve2, t: Extent1d) -> Curve2 {
        let Curve2::Nurbs(n) = c else {
            panic!("a parabola is a NURBS curve");
        };
        let knots = n.knots().iter().rev().map(|k| t.min() + t.max() - k);
        let knots = KnotVector::new(n.degree(), knots.collect()).unwrap();
        let points = n.points().iter().rev().copied().collect();
        let weights = n.weights().map(|w| w.iter().rev().copied().collect());
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, weights).unwrap()))
    }

    /// The meets of `a` and `b` on `surface` within 1e-5 (slack 4e-5) by the `x` of their points
    /// on the two: for either first and either way each runs. `None` undecided.
    fn met_at(
        (a, ta): &(Curve2, Extent1d),
        (b, tb): &(Curve2, Extent1d),
        surface: &Surface,
    ) -> Vec<Option<Vec<[f64; 2]>>> {
        let coin = 1e-5;
        let mut answers = Vec::new();
        for (a, b) in [
            (a.clone(), b.clone()),
            (back(a, *ta), b.clone()),
            (a.clone(), back(b, *tb)),
            (back(a, *ta), back(b, *tb)),
        ] {
            for first in [true, false] {
                let (c, t) = if first {
                    ([&a, &b], [*ta, *tb])
                } else {
                    ([&b, &a], [*tb, *ta])
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let found = meets(c, t, surface, Some(4.0 * coin), coin, &mut budget, &stop);
                let of = |m: &(f64, f64)| [c[0].point(m.0).x, c[1].point(m.1).x];
                answers.push(found.unwrap().map(|f| f.iter().map(of).collect()));
            }
        }
        answers
    }

    /// Whether no answer leaves out the crossing at `x`: each has a meet with its point on one of
    /// the curves within `near` of it in `x` (meets as near as that are one), or is undecided.
    fn kept(answers: &[Option<Vec<[f64; 2]>>], x: f64, near: f64) -> bool {
        (answers.iter().flatten()).all(|f| f.iter().flatten().any(|m| (m - x).abs() <= near))
    }

    /// A curve that ends on the middle of another, tangent to it (row `PF7501`): one meet, at the
    /// end, where every crossing a gap there can open lies within the coincidence (a gap of 1e-12
    /// opens two 4.5e-6 either side). A crossing farther off is never taken for it, and two bent
    /// the same are not told apart.
    #[test]
    fn a_curve_that_ends_tangent_on_another_meets_it_once() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let of = |k: f64, gap: f64| {
            let (a, b) = (parabola(0.15, 0.0, 0.7, true), parabola(k, gap, 2.0, false));
            met_at(&a, &b, &plane)
        };
        for gap in [1e-12, 0.0, -1e-12] {
            for found in of(0.1, gap) {
                let one = found.as_ref().is_some_and(|f| f.len() == 1);
                assert!(
                    one && kept(std::slice::from_ref(&found), 0.0, 1e-5),
                    "{gap}: {found:?}"
                );
            }
        }
        assert!(of(0.15, 0.0).iter().all(Option::is_none));
        for gap in [1e-11, 1e-9, 1e-7] {
            let found = of(0.1, gap);
            assert!(kept(&found, (gap / 0.05).sqrt(), 1e-5), "{gap}: {found:?}");
        }
    }

    /// A gap within the coincidence whose crossing is three coincidences from the end (row
    /// `PF7501`): the crossing is found, not taken for the end's touch.
    #[test]
    fn a_crossing_past_the_coincidence_is_no_touch() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let a = parabola(0.0, 0.0, 1e-4, true);
        let b = parabola(1e4, -9e-6, 1e-4, false);
        let found = met_at(&a, &b, &plane);
        assert!(kept(&found, 3e-5, 1e-5), "{found:?}");
        assert!(found.iter().all(Option::is_some), "{found:?}");
    }

    /// Row `PF8924`: `y = 0.1 x (x - x1)` leaves the line at their shared end, a lens under it
    /// 0.025 `x1`² deep (7e-10 at 17 coincidences), and crosses it at `x1`: both are met, however
    /// thin the lens, and the crossing is where the closed form has it.
    #[test]
    fn a_lens_beside_a_shared_end_is_met_at_both_its_corners() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let line = parabola(0.0, 0.0, 0.5, true);
        for x1 in [1.7e-4, 1e-3, 0.02] {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 0.5]).unwrap();
            let points = vec![[0.0, 0.0], [0.25, -0.025 * x1], [0.5, 0.05 * (0.5 - x1)]];
            let c = NurbsCurve::new(knots, points, None).unwrap();
            let dips = (Curve2::Nurbs(Arc::new(c)), span(0.0, 0.5));
            for found in met_at(&line, &dips, &plane) {
                let found = found.unwrap_or_else(|| panic!("{x1}: undecided"));
                assert_eq!(found.len(), 2, "{x1}: {found:?}");
                let near = |x: f64| found.iter().any(|m| (m[0] - x).abs() < 1e-9);
                assert!(near(0.0) && near(x1), "{x1}: {found:?}");
            }
        }
    }

    /// A place beside a touch is no second meet (#2399). `y = 0.43 x^2` touches the line at 0, and
    /// at 1.46e-5 and 1e-4 beside it is 9e-11 and 4e-9 off, within a thousandth of the coincidence:
    /// the touch alone stays, at an end of a curve or in its middle, either first and in either
    /// order. A line that crosses at such a place meets twice, and both stay.
    #[test]
    fn a_place_beside_a_touch_is_no_second_meet() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let told = |a: &(Curve2, Extent1d), b: &(Curve2, Extent1d), found: &[(f64, f64)]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let (c, t) = ([&a.0, &b.0], [a.1, b.1]);
            once_met(c, t, &plane, found, 1e-5, &mut budget, &stop).unwrap()
        };
        let line = parabola(0.0, 0.0, 0.5, false);
        for half in [true, false] {
            let bent = parabola(0.43, 0.0, 0.5, half);
            for beside in [1.46e-5, 1e-4] {
                let found = [(0.0, 0.0), (beside, beside)];
                assert_eq!(told(&line, &bent, &found), [(0.0, 0.0)], "{half} {beside}");
                assert_eq!(told(&bent, &line, &found), [(0.0, 0.0)], "{half} {beside}");
            }
            if !half {
                let found = [(-2e-5, -2e-5), (0.0, 0.0)];
                assert_eq!(told(&line, &bent, &found), [(0.0, 0.0)]);
                assert_eq!(told(&bent, &line, &found), [(0.0, 0.0)]);
            }
        }
        // y = 0.43 x (x - x1): the lens under the line is 2e-11 to 1e-9 deep
        for x1 in [1.46e-5, 1e-4] {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 0.5]).unwrap();
            let points = vec![[0.0, 0.0], [0.25, -0.1075 * x1], [0.5, 0.215 * (0.5 - x1)]];
            let c = NurbsCurve::new(knots, points, None).unwrap();
            let dips = (Curve2::Nurbs(Arc::new(c)), span(0.0, 0.5));
            let found = [(0.0, 0.0), (x1, x1)];
            assert_eq!(told(&line, &dips, &found), found, "{x1}");
            assert_eq!(told(&dips, &line, &found), found, "{x1}");
        }
    }

    /// Of two places on either side of a touch that is not among them the nearer stays (#2399),
    /// whichever curve is first and whichever way the two run. `y = 0.43 x^2` is 3.5e-11 off the
    /// line at -9e-6 and 2.8e-11 at 8e-6.
    #[test]
    fn of_two_places_beside_a_touch_the_nearer_stays() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (line, bent) = (
            parabola(0.0, 0.0, 0.5, false),
            parabola(0.43, 0.0, 0.5, false),
        );
        for way in [1.0, -1.0] {
            let turned = |c: &(Curve2, Extent1d)| {
                let c = if way < 0.0 {
                    back(&c.0, c.1)
                } else {
                    c.0.clone()
                };
                (c, span(-0.5, 0.5))
            };
            let (a, b) = (turned(&line), turned(&bent));
            let mut found = [-9e-6_f64, 8e-6].map(|x| (way * x, way * x));
            found.sort_by(|p, q| p.0.total_cmp(&q.0));
            for c in [[&a, &b], [&b, &a]] {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let (c, t) = (c.map(|c| &c.0), c.map(|c| c.1));
                let told = once_met(c, t, &plane, &found, 1e-5, &mut budget, &stop).unwrap();
                assert_eq!(told, [(way * 8e-6, way * 8e-6)], "{way}");
            }
        }
    }

    /// Two crossings 1.79e-5 apart with the lens between them 8e-12 deep, found beside places that
    /// pass the test of a residual and are no roots, before the one and between the two: both
    /// crossings stay (#2399), in either order of the curves.
    #[test]
    fn a_place_between_two_crossings_takes_neither_with_it() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (x1, coin) = (1.79e-5, 1e-5);
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // y = 0.1 x (x - x1) over -0.5 to 0.5
        let points = vec![
            [-0.5, 0.05 * (0.5 + x1)],
            [0.0, -0.025],
            [0.5, 0.05 * (0.5 - x1)],
        ];
        let bow = NurbsCurve::new(knots, points, None).unwrap();
        let bow = (Curve2::Nurbs(Arc::new(bow)), span(0.0, 1.0));
        let line = parabola(0.0, 0.0, 0.5, false);
        for found in [
            vec![-3.6e-6, 0.0, 8.2e-6, x1],
            vec![0.0, 8.2e-6, x1],
            vec![-3.6e-6, 0.0, 8.2e-6, x1, x1 + 3.6e-6],
        ] {
            for turned in [false, true] {
                let pair = |x: &f64| if turned { (*x, x + 0.5) } else { (x + 0.5, *x) };
                let list: Vec<_> = found.iter().map(pair).collect();
                let (c, t) = if turned {
                    ([&line.0, &bow.0], [line.1, bow.1])
                } else {
                    ([&bow.0, &line.0], [bow.1, line.1])
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let one = one_a_place(c, t, &plane, list, coin);
                let told = once_met(c, t, &plane, &one, coin, &mut budget, &stop).unwrap();
                assert_eq!(told, [pair(&0.0), pair(&x1)], "{found:?} {turned}");
            }
        }
    }

    /// The look for places beside a touch is paid before each step by the places it is held
    /// against: `n` of them cost `n` a step. A stop at any payment ends it there, and so does a
    /// grant one short.
    #[test]
    fn places_beside_a_touch_are_paid_before_they_are_read() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (line, bent) = (
            parabola(0.0, 0.0, 0.5, false),
            parabola(1e-3, 0.0, 0.5, false),
        );
        let (c, t) = ([&line.0, &bent.0], [line.1, bent.1]);
        for n in [2_u32, 16, 64] {
            let found: Vec<(f64, f64)> = (0..n)
                .map(|i| 1.1e-5 * f64::from(i))
                .map(|x| (x, x))
                .collect();
            let look = |stop_at: usize| {
                let (stop, mut paid) = (Stop::new(), Vec::new());
                let mut rated: Vec<_> = found.iter().map(|m| (*m, 1e-3 * m.0 * m.0)).collect();
                let told = beside_a_meet(c, t, &plane, &mut rated, 1e-5, &mut |w| {
                    if paid.len() == stop_at {
                        stop.set();
                    }
                    stop.check()?;
                    paid.push(w);
                    Ok(())
                });
                (told, paid)
            };
            let (told, all) = look(usize::MAX);
            told.unwrap();
            assert!(all.len() + 1 >= found.len(), "{n}: {all:?}");
            assert!(all.iter().all(|w| *w <= found.len()), "{n}: {all:?}");
            for k in [0, all.len() / 2, all.len() - 1] {
                let (told, paid) = look(k);
                assert!(matches!(told, Err(BooleanError::Cancelled)), "{n} {k}");
                assert_eq!(paid, all[..k]);
            }
            let (mut whole, stop) = (Budget::unlimited(), Stop::new());
            let free = once_met(c, t, &plane, &found, 1e-5, &mut whole, &stop).unwrap();
            assert_eq!(free, [(0.0, 0.0)], "{n}");
            let need = whole.used();
            let once = |grant| once_met(c, t, &plane, &found, 1e-5, &mut Budget::new(grant), &stop);
            assert_eq!(once(need).unwrap(), free);
            let short = once(need - 1);
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{n}: {short:?}"
            );
        }
    }

    /// Row `PF8924`: `y = 0.1 (x - 12e-6) (x - 15e-6)` starts 1.8e-11 over the line and dips under
    /// it by 2e-13 past the end's merge ball, within two of it: the farther crossing is met.
    #[test]
    fn a_graze_beside_a_shared_end_is_decided() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let line = parabola(0.0, 0.0, 0.5, true);
        let (sum, product) = (27e-6, 18e-11);
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 0.5]).unwrap();
        let points = vec![
            [0.0, 0.1 * product],
            [0.25, 0.1 * (product - 0.25 * sum)],
            [0.5, 0.1 * (0.25 - 0.5 * sum + product)],
        ];
        let c = NurbsCurve::new(knots, points, None).unwrap();
        let dips = (Curve2::Nurbs(Arc::new(c)), span(0.0, 0.5));
        let found = met_at(&line, &dips, &plane);
        assert!(found.iter().all(Option::is_some), "{found:?}");
        assert!(kept(&found, 15e-6, 1e-8), "{found:?}");
    }

    /// `y = bow x^2` met with `y = bow x^2 + h(x)`, `h` a spline on `knots` of heights `heights`,
    /// over both their ranges, either first, the second run the other way where `turned`: the
    /// meets' `x`, sorted. `None` undecided.
    fn on_a_parabola(
        (knots, degree, heights): (&[f64], usize, &[f64]),
        bow: f64,
        turned: bool,
    ) -> [Option<Vec<f64>>; 2] {
        let points = heights.iter().enumerate().map(|(i, h)| {
            // the abscissa is the parameter: its control points are the knots' means, and the
            // square's the means of their products in pairs
            let k = &knots[i + 1..=i + degree];
            let (sum, squares) = (k.iter().sum::<f64>(), k.iter().map(|k| k * k).sum::<f64>());
            let n = degree as f64;
            [sum / n, bow * (sum * sum - squares) / (n * (n - 1.0)) + h]
        });
        let kv = KnotVector::new(degree, knots.to_vec()).unwrap();
        let b = Curve2::Nurbs(Arc::new(
            NurbsCurve::new(kv, points.collect(), None).unwrap(),
        ));
        let t = span(knots[0], knots[knots.len() - 1]);
        let b = if turned { back(&b, t) } else { b };
        let a = if bow == 0.0 {
            line([0.0, 0.0], [1.0, 0.0])
        } else {
            parabola_over(bow, 0.0, [t.min(), t.max()]).0
        };
        let (plane, coin) = (Surface::Plane(Plane::new(Frame::WORLD)), 1e-5);
        [[&a, &b], [&b, &a]].map(|c| {
            let (mut budget, stop) = (Budget::unlimited(), &Stop::new());
            let slack = Some(4.0 * coin);
            let found = meets(c, [t; 2], &plane, slack, coin, &mut budget, stop).unwrap();
            found.map(|m| m.iter().map(|&(s, _)| c[0].point(s).x).collect())
        })
    }

    /// Row `PF8924` (t2 1360A): `k (x (x - 1) + g (x - 2))` up to `x = 2` and `k (x - 3) (x - 4)`
    /// from there, `k = g = 1 / 1024`: it bends up on both, and turns down at the joint. The
    /// crossings past the first are met too, in either order; with `g = 0` as well.
    #[test]
    fn a_corner_against_the_bend_hides_no_crossing() {
        let k = 1.0 / 1024.0;
        let knots = [0.0, 0.0, 0.0, 2.0, 2.0, 16.0, 16.0, 16.0];
        for (g, first) in [(k, 1.000_974_660_719_37), (0.0, 1.0)] {
            let heights = [-2.0 * g * k, -(1.0 + g) * k, 2.0 * k, -19.0 * k, 156.0 * k];
            for found in on_a_parabola((&knots, 2, &heights), 0.0, false) {
                let found = found.expect("undecided");
                // (the walk may tell one within the coincidence of the line beside its place too)
                for x in [0.0, first, 3.0, 4.0] {
                    let near = found.iter().any(|at| (at - x).abs() < 1e-9);
                    assert!(near, "{g}, {x}: {found:?}");
                }
            }
        }
    }

    /// Row `PF8924`: splines of degree 2 and 3 that leave a line or a parabola almost along it, with corners and
    /// smooth joints that turn either way: wherever one changes side, by itself read finely, a
    /// meet is told within the coincidence, or the pair is not decided. In either order.
    #[test]
    fn no_change_of_side_past_a_shared_end_is_lost() {
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / WHOLE
        };
        let (mut told, mut crossed) = (0, 0);
        for case in 0..CURVES {
            let degree = if next() < 0.7 { 2 } else { 3 };
            let mut knots = vec![0.0; degree + 1];
            let mut at = 0.0;
            for _ in 0..=(4.0 * next()) as usize {
                at += 0.2 + 2.0 * next();
                let times = 1 + (next() * degree as f64) as usize;
                knots.extend(vec![at; times]);
            }
            at += 0.2 + 2.0 * next();
            knots.extend(vec![at; degree + 1]);
            let size = [1.0, 0.1, 1e-2, 1e-3][(4.0 * next()) as usize];
            let mut heights: Vec<f64> = (0..knots.len() - degree - 1)
                .map(|_| size * (2.0 * next() - 1.0))
                .collect();
            // the end on the line or a hair off it, and the slope there small
            heights[0] = [0.0, 1e-11, -1e-11, 1e-9, -1e-9, 3e-6][(6.0 * next()) as usize];
            heights[1] = heights[0] + [0.0, 1e-9, -1e-6, -1e-4, 1e-5][(5.0 * next()) as usize];
            let bow = [0.0, 0.05, -0.3][(3.0 * next()) as usize];
            let found = on_a_parabola((&knots, degree, &heights), bow, next() < 0.5);
            let kv = KnotVector::new(degree, knots.clone()).unwrap();
            let points = heights.iter().map(|y| [*y, 0.0]).collect();
            let h = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()));
            let (n, y) = (20_000, |x: f64| h.point(x).x);
            // from past the end's own coincidence
            let x = |i: i32| 1.1e-5 + (at - 1.1e-5) * f64::from(i) / f64::from(n);
            for i in 0..n {
                let (mut lo, mut hi) = (x(i), x(i + 1));
                if y(lo) * y(hi) >= 0.0 {
                    continue;
                }
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if y(lo) * y(mid) <= 0.0 {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                crossed += 1;
                for f in found.iter().flatten() {
                    assert!(
                        f.iter().any(|m| (m - lo).abs() <= 1.1e-5),
                        "case {case}: {lo} in {f:?}, {knots:?} {heights:?}"
                    );
                }
            }
            told += found.iter().flatten().count();
        }
        println!("{told} of {} told, {crossed} changes of side", 2 * CURVES);
        assert!(told as f64 > 1.5 * f64::from(CURVES) && crossed > CURVES / 2);
    }

    /// The splines [`no_change_of_side_past_a_shared_end_is_lost`] reads, and
    /// [`no_change_of_side_of_a_weighted_curve_far_out_is_lost`].
    const CURVES: i32 = 400;

    /// Row `PF8924`: a curve seen from a point near it is enclosed as the curve itself is, on spline
    /// and rational arc, at a knot and inside a span, and far narrower where it lies far out.
    #[test]
    fn a_curve_is_seen_from_near_it_narrowly() {
        let kv = |k: Vec<f64>| KnotVector::new(2, k).unwrap();
        let far = |x: f64, y: f64| [x + 4000.0, y - 6000.0];
        let points = vec![far(0.0, 0.0), far(0.4, 0.1), far(1.0, -0.2), far(1.3, 0.5)];
        let knots = vec![0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0];
        let weights = Some(vec![1.0, 0.7, 1.2, 1.0]);
        for weights in [None, weights] {
            let n = NurbsCurve::new(kv(knots.clone()), points.clone(), weights).unwrap();
            let c = Curve2::Nurbs(Arc::new(n));
            for t in [0.0, 0.1, 0.3, 0.77, 1.0] {
                let o = c.point(t);
                let (p, q) = (
                    seen_from(&c, t, o).unwrap(),
                    c.enclose_derivs_over::<1>(Ivl::from(t)).point,
                );
                for (p, q, o) in [(p.x, q.x, o.x), (p.y, q.y, o.y)] {
                    let q = q - Ivl::from(o);
                    assert!(p.lo <= q.hi && q.lo <= p.hi, "{t}: {p:?} {q:?}");
                    assert!(p.mag() < 4e-12 && p.hi - p.lo < 2e-14, "{t}: {p:?}");
                }
            }
        }
    }

    /// Row `PF8924` (t2 1361S): of a curve with weights the place seen is the stored numerators', to
    /// the last bit of theirs: `sum b_i (H_i - w_i o)` over `sum b_i w_i`, both taken here in whole
    /// numbers, lies in it. At 4000 `H` is off `w P` by more than the crossings below turn on.
    #[test]
    fn a_weighted_curve_is_seen_where_its_numerators_lie() {
        let o = [4000.0, -6000.0];
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // `x` in units of `2^-e`, which hold it exactly
        let units = |x: f64, e: i32| {
            let y = x * scx_num::fmath::powi(2.0, e);
            assert!(y == y.trunc() && y.abs() < 1e30, "{x} {e}");
            y as i128
        };
        let mut off = 0;
        for w in [
            [0.7, 0.7, 0.7],
            [0.55, 0.55, 0.55],
            [0.7, 1.3, 0.55],
            [0.9, 0.3, 1.0],
        ] {
            let points = [[0.0, 0.0], [3e-8, 0.0], [7e-8, 1e-7]].map(|[x, y]| [o[0] + x, o[1] + y]);
            let n = NurbsCurve::new(kv.clone(), points.to_vec(), Some(w.to_vec())).unwrap();
            let h = n.weighted_points().unwrap().to_vec();
            let c = Curve2::Nurbs(Arc::new(n));
            for j in 0..=8_i32 {
                let p = seen_from(&c, f64::from(j) / 8.0, Point2::new(o[0], o[1])).unwrap();
                let b = [(8 - j) * (8 - j), 2 * j * (8 - j), j * j].map(i128::from);
                let below: i128 = (0..3).map(|i| b[i] * units(w[i], 54)).sum();
                for (axis, p) in [p.x, p.y].into_iter().enumerate() {
                    let over: i128 = (0..3)
                        .map(|i| b[i] * (units(h[i][axis], 54) - units(w[i], 54) * o[axis] as i128))
                        .sum();
                    // rounded outward to 2^-68, 3e-21
                    let fine = scx_num::fmath::powi(2.0, 68);
                    let (lo, hi) = ((p.lo * fine).floor() as i128, (p.hi * fine).ceil() as i128);
                    let at = over << 68;
                    assert!(lo * below <= at && at <= hi * below, "{w:?} {j}: {p:?}");
                    assert!(p.hi - p.lo < 1e-20, "{w:?} {j}: {p:?}");
                    off += i32::from(j == 0 && over != 0);
                }
            }
        }
        assert!(off > 3, "{off}");
    }

    /// Row `PF8924` (t2 1361S): a line at `y = 4000` and a quadratic of weights below 1 that starts on
    /// it along it: its stored numerators start 2.5e-13 under the line, so it crosses 3e-5 to 6e-5
    /// on. That crossing is told, in either order.
    #[test]
    fn a_weighted_curve_far_out_meets_a_line_past_their_shared_end() {
        let at = 4000.0;
        let net = |points: Vec<[f64; 2]>, weights: Option<Vec<f64>>| {
            let degree = points.len() - 1;
            let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
            let kv = KnotVector::new(degree, knots).unwrap();
            Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, points, weights).unwrap()))
        };
        let a = net(vec![[0.0, at], [1.0, at]], None);
        let (plane, coin) = (Surface::Plane(Plane::new(Frame::WORLD)), 1e-5);
        for (w, past) in [(0.55, 5.683_08e-5), (0.8, 4.712_16e-5), (0.9, 3.141_44e-5)] {
            let b = vec![[0.0, at], [0.5, at], [1.0, at + 1e-4]];
            let b = net(b, Some(vec![w; 3]));
            for c in [[&a, &b], [&b, &a]] {
                let (mut budget, stop) = (Budget::unlimited(), &Stop::new());
                let t = [span(0.0, 1.0); 2];
                let slack = Some(4.0 * coin);
                let found = meets(c, t, &plane, slack, coin, &mut budget, stop).unwrap();
                let found = found.expect("undecided");
                assert_eq!(found.len(), 2, "{w}: {found:?}");
                assert_eq!(found[0], (0.0, 0.0));
                let (s, u) = found[1];
                assert!((s - past).abs() < 0.5 * coin, "{w}: {found:?}");
                assert!((u - past).abs() < 0.5 * coin, "{w}: {found:?}");
            }
        }
    }

    /// Row `PF8924` (t2 1361S): splines with weights below 1 beside the line `y = 4000`, or 0 or -6000,
    /// from a common end almost along it. Which side of the line one is on is its stored numerators'
    /// less the weights times 4000: wherever that changes sign, read ever finer toward the end, a
    /// meet of its own is told, or the pair is not decided. In either order. It is told within the
    /// coincidence, or where the two stay within a few roundings of one another all the way from it.
    #[test]
    fn no_change_of_side_of_a_weighted_curve_far_out_is_lost() {
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / WHOLE
        };
        let (plane, coin) = (Surface::Plane(Plane::new(Frame::WORLD)), 1e-5);
        let (mut told, mut crossed, mut near, mut lost) = (0, 0, 0, Vec::new());
        for case in 0..CURVES {
            let degree = if next() < 0.7 { 2 } else { 3 };
            let mut knots = vec![0.0; degree + 1];
            let mut at = 0.0;
            for _ in 0..(3.0 * next()) as usize {
                at += 0.2 + 2.0 * next();
                let times = 1 + (next() * degree as f64) as usize;
                knots.extend(vec![at; times]);
            }
            at += 0.2 + 2.0 * next();
            knots.extend(vec![at; degree + 1]);
            let count = knots.len() - degree - 1;
            let y0 = [4000.0, 4000.0, 0.0, -6000.0][(4.0 * next()) as usize];
            let size = [1.0, 0.1, 1e-2, 1e-3, 1e-4][(5.0 * next()) as usize];
            let one = 0.3 + 0.7 * next();
            let same = next() < 0.5;
            let weights: Vec<f64> = (0..count)
                .map(|_| if same { one } else { 0.3 + 0.7 * next() })
                .collect();
            let mut heights: Vec<f64> = (0..count).map(|_| size * (2.0 * next() - 1.0)).collect();
            heights[0] = [0.0, 0.0, 1e-11, -1e-9][(4.0 * next()) as usize];
            let slopes = [0.0, 0.0, 1e-9, -1e-9, 1e-7, -1e-6, 1e-5];
            heights[1] = heights[0] + slopes[(7.0 * next()) as usize];
            let points = (0..count).map(|i| {
                let k = &knots[i + 1..=i + degree];
                [k.iter().sum::<f64>() / degree as f64, y0 + heights[i]]
            });
            let kv = KnotVector::new(degree, knots.clone()).unwrap();
            let n = NurbsCurve::new(kv.clone(), points.collect(), Some(weights.clone())).unwrap();
            let less = (n.weighted_points().unwrap().iter().zip(&weights))
                .map(|(h, w)| [numerator_off(h[1], *w, y0).map_or(0.0, Ivl::mid), 0.0]);
            let side = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, less.collect(), None).unwrap()));
            let side = |t: f64| side.point(t).x;
            let a = line([0.0, y0], [1.0, 0.0]);
            let b = Curve2::Nurbs(Arc::new(n));
            let t = [span(0.0, at), span(0.0, at)];
            let mut answers = Vec::new();
            for turned in [false, true] {
                let c = if turned { [&b, &a] } else { [&a, &b] };
                let (mut budget, stop) = (Budget::unlimited(), &Stop::new());
                let slack = Some(4.0 * coin);
                let found = meets(c, t, &plane, slack, coin, &mut budget, stop).unwrap();
                let on_b = |&(s, u): &(f64, f64)| if turned { s } else { u };
                answers.push(found.map(|f| f.iter().map(on_b).collect::<Vec<f64>>()));
            }
            // the same share of the way on at each step, from 1e-6 of it
            let n = 4000;
            let t = |i: i32| {
                at * scx_num::fmath::powf(10.0, -6.0 * (1.0 - f64::from(i) / f64::from(n)))
            };
            for i in 0..n {
                let (mut lo, mut hi) = (t(i), t(i + 1));
                if side(lo) * side(hi) >= 0.0 {
                    continue;
                }
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if side(lo) * side(mid) <= 0.0 {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                let x = b.point(lo).x;
                // the end's own coincidence, and past the line's
                if x < 1.1e-5 || x > at {
                    continue;
                }
                crossed += 1;
                near += i32::from(x < 1e-3);
                // the meet of another place than the end, there or where the two are no farther apart
                // all the way there than places at 4000 round by
                let there = |m: f64| {
                    let far = b.point(m).x;
                    let one = |i: i32| side(m + (lo - m) * f64::from(i) / 50.0).abs() < 2e-12;
                    far > 1.1e-5 && ((far - x).abs() <= 1.1e-5 || (0..=50).all(one))
                };
                for f in answers.iter().flatten() {
                    if !f.iter().any(|m| there(*m)) {
                        lost.push(format!(
                            "case {case}: {x} in {f:?}, {y0} {knots:?} {heights:?} {weights:?}"
                        ));
                    }
                }
            }
            told += answers.iter().flatten().count();
        }
        println!(
            "{told} of {} told, {crossed} changes of side, {near} within 1e-3 of the end",
            2 * CURVES
        );
        assert!(
            lost.is_empty(),
            "{}: {:?}",
            lost.len(),
            &lost[..lost.len().min(4)]
        );
        assert!(told as f64 > 1.5 * f64::from(CURVES) && crossed > CURVES / 2 && near > 10);
    }

    /// Row `PF8924` (t2 1361S): two cuts of the unit wall by leaning planes joined in a corner, as one
    /// curve through the wall's chart, beside the circle at height 0 written up to two turns off.
    /// Where it is past the circle by `d` at the joint, the crossing of each part is met, however
    /// near the joint and however unlike the two parts lean.
    #[test]
    fn a_corner_through_a_chart_hides_no_crossing_a_turn_away() {
        let q = core::f64::consts::FRAC_1_SQRT_2;
        let (wall, coin) = (wall(), 1e-5);
        let radius = Length::from_mm(1.0);
        let chart = scx_curve::ChartKind::Cylinder { radius };
        let chart = scx_curve::Chart::new(Frame::WORLD, Sense::Forward, chart).unwrap();
        let mut met = 0;
        for [m0, m1] in [
            [1.0, 1.0],
            [0.02, 1.0],
            [1.0, 0.02],
            [1.0, -0.02],
            [0.02, -1.0],
            [-0.3, 7.0],
        ] {
            for d in [0.01, -0.01, 1e-3, -1e-3, 1e-4, -1e-4] {
                let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
                let points = vec![
                    [1.0, 0.0, m0 - d],
                    [1.0, 1.0, m0 - d],
                    [0.0, 1.0, -d],
                    [-1.0, 1.0, m1 - d],
                    [-1.0, 0.0, m1 - d],
                ];
                let kv = KnotVector::new(2, knots).unwrap();
                let n = NurbsCurve::new(kv, points, Some(vec![1.0, q, 1.0, q, 1.0])).unwrap();
                let ends = [Point2::new(0.0, m0 - d), Point2::new(PI, m1 - d)];
                let curve = Curve::Nurbs(Arc::new(n));
                let b = scx_curve::OnChart::new(curve, chart, span(0.0, 2.0), ends).unwrap();
                let b = Curve2::OnChart(Arc::new(b));
                let at = |m: f64| (0.0 < d / m && d / m < 1.0).then_some(d / m);
                let on = |x: f64| chart.inverse(Point3::new(x, (1.0 - x * x).sqrt(), 0.0)).x;
                let places: Vec<f64> = (at(m0).map(on).into_iter())
                    .chain(at(m1).map(|x| on(-x)))
                    .collect();
                for turn in [-2.0, -1.0, 0.0, 1.0] {
                    let a = line([turn * TAU, 0.0], [1.0, 0.0]);
                    for turned in [false, true] {
                        let (c, t) = if turned {
                            ([&b, &a], [span(0.0, 2.0), span(-0.1, PI + 0.1)])
                        } else {
                            ([&a, &b], [span(-0.1, PI + 0.1), span(0.0, 2.0)])
                        };
                        let reach = [0, 1].map(|i| reach_of(c[i], t[i], &wall, coin));
                        let (mut budget, stop) = (Budget::unlimited(), &Stop::new());
                        let slack = Some(4.0 * coin);
                        let found =
                            lifted_meets(c, t, reach, &wall, slack, coin, &mut budget, stop);
                        let found = found.unwrap().expect("undecided");
                        let u = |&(s, u): &(f64, f64)| if turned { u } else { s };
                        for p in &places {
                            assert!(
                                found.iter().any(|f| (u(f) - p).abs() <= 1.1 * coin),
                                "{m0} {m1} {d} {turn}: {p} in {found:?}"
                            );
                            met += 1;
                        }
                    }
                }
            }
        }
        assert!(met > 200, "{met}");
    }

    /// The quadratic `y = k x^2` over `[0, 16]` in `n` spans.
    fn in_spans(n: u32, k: f64) -> Curve2 {
        let mut knots = vec![0.0; 2];
        knots.extend((0..=n).map(|i| 16.0 * f64::from(i) / f64::from(n)));
        knots.extend([16.0; 2]);
        let points = (knots[1..knots.len() - 1].windows(2))
            .map(|w| [0.5 * (w[0] + w[1]), k * w[0] * w[1]])
            .collect();
        let kv = KnotVector::new(2, knots).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()))
    }

    /// Row `PF8924` (t2 1361S): what the proofs at a shared end read is bounded or paid. A curve of
    /// 16,384 spans that bends off a line is read over no more than [`KNOTS`] of them, and one that
    /// leaves the other way pays each knot its boxes go over; both ask the budget and the stop.
    #[test]
    fn a_curve_of_many_spans_is_read_in_part_or_paid_for() {
        let (plane, coin) = (Surface::Plane(Plane::new(Frame::WORLD)), 1e-5);
        let whole = span(0.0, 16.0);
        let read = |a: &Curve2, b: &Curve2, limit: u64, stop: &Stop| {
            let (c, t, end) = ([a, b], [whole; 2], [(0.0, 1.0); 2]);
            let mut budget = Budget::new(limit);
            let found = shared_end(c, t, end, &plane, coin, &mut budget, stop);
            (found, budget.used())
        };
        let (on, off) = (line([0.0, 0.0], [1.0, 0.0]), line([0.0, 0.0], [-1.0, 0.0]));
        let go = Stop::new();
        let (few, many) = (in_spans(4, 0.01), in_spans(16_384, 0.01));
        let (found, _) = read(&on, &few, 1 << 20, &go);
        assert_eq!(found.unwrap().unwrap().near, [[0.0, 16.0]; 2]);
        let (found, spent) = read(&on, &many, 1 << 20, &go);
        let near = found.unwrap().unwrap().near[1];
        assert!(
            knots_in(&many, near).len() <= KNOTS && near[1] >= 0.25,
            "{near:?}"
        );
        assert!(spent < 1000, "{spent}");
        let (found, spent) = read(&off, &many, 1 << 20, &go);
        assert_eq!(found.unwrap().unwrap().near, [[0.0, 16.0]; 2]);
        assert_eq!(spent, 1 + 16_383);
        let stop = Stop::new();
        stop.set();
        for a in [&on, &off] {
            let (found, _) = read(a, &many, 1, &go);
            assert!(matches!(found, Err(BooleanError::Exhausted { .. })));
            let (found, _) = read(a, &many, 1 << 20, &stop);
            assert!(matches!(found, Err(BooleanError::Cancelled)));
        }
    }

    /// The unit wall's generator at angle 0 through its chart, `v` from 0 to 1, a polyline of `n` spans
    /// whose inner knots stand `gap` apart from 0 on, on a parameter that starts at `by`.
    fn generator(n: u32, gap: f64, by: f64) -> Curve2 {
        let mut knots = vec![0.0];
        knots.extend((0..n).map(|i| gap * f64::from(i)));
        knots.extend([1.0; 2]);
        let points = (knots[1..=n as usize + 1].iter())
            .map(|t| [1.0, 0.0, *t])
            .collect();
        let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let radius = Length::from_mm(1.0);
        let chart = scx_curve::ChartKind::Cylinder { radius };
        let chart = scx_curve::Chart::new(Frame::WORLD, Sense::Forward, chart).unwrap();
        let ends = [Point2::new(0.0, 0.0), Point2::new(0.0, 1.0)];
        let curve = Curve::Nurbs(Arc::new(n));
        let c = scx_curve::OnChart::new(curve, chart, span(0.0, 1.0), ends).unwrap();
        let shift = scx_curve::ParamShift::try_affine(by, 1.0).unwrap();
        Curve2::OnChart(Arc::new(c)).reparametrized(shift).unwrap()
    }

    /// Row `PF8924` (t2 1363H): the spans of a curve through a chart are counted where it is read. Far
    /// along its parameter thousands of its knots are one number with the end of a range, or with a
    /// point, and the read, rounded outward, goes over them all: paid for as on the parameter it was
    /// made on, or, over [`SPANS`], not made.
    #[test]
    fn a_shifted_curve_through_a_chart_pays_for_the_spans_it_is_read_over() {
        let two = |e: i32| scx_num::fmath::powi(2.0, e);
        let (go, set) = (Stop::new(), Stop::new());
        set.set();
        let (wall, coin) = (wall(), 1e-5);
        let down = line([0.0, 0.0], [0.0, -1.0]);
        let across = line([-0.5, 5.0], [1.0, 0.0]);
        let spans = |c: &Curve2, r: [f64; 2]| {
            let Curve2::OnChart(o) = c else {
                panic!("a curve through a chart");
            };
            o.spans_over(r[0], r[1]) as u64
        };
        // the clusters: at the range's end (2^52), and at a point too (2^30)
        for (n, e, by) in [
            (1024, 2, 0.0),
            (1024, 2, two(52)),
            (1024, 25, 0.0),
            (1024, 25, two(30)),
            (16_384, 2, 0.0),
            (16_384, 2, two(52)),
            (16_384, 25, two(30)),
        ] {
            let c = generator(n, 1.0 / (two(e) * f64::from(n)), by);
            let r = [by, by + 1.0];
            let (at, all) = (spans(&c, [by, by]), spans(&c, r));
            assert!(all >= u64::from(n), "{n} {e} {by}: {all}");
            assert_eq!(at > 1, by > 0.0, "{n} {e} {by}: {at}");
            let near = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                budget.charge(1).unwrap();
                let way = [0.0, 1.0];
                let found = moves_off(&c, span(r[0], r[1]), (by, 1.0), way, &mut budget, stop);
                (found, budget.used())
            };
            assert!(matches!(
                near(1, &go).0,
                Err(BooleanError::Exhausted { .. })
            ));
            assert_eq!(near(1 << 20, &set).0, Err(BooleanError::Cancelled));
            let (found, spent) = near(1 << 20, &go);
            let found = found.unwrap();
            if all <= SPANS as u64 {
                assert_eq!((found, spent), (Some(r), all), "{n} {e} {by}");
            } else {
                // (every halving still holds the cluster)
                assert_eq!((found, spent), (None, 1 + u64::from(DEPTH)), "{n} {e} {by}");
            }
            // the points at a shared end, before any range
            let shared = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let (t, end) = ([span(r[0], r[1]), span(0.0, 1.0)], [(by, 1.0), (0.0, 1.0)]);
                let found = shared_end([&c, &down], t, end, &wall, coin, &mut budget, stop);
                (found, budget.used())
            };
            assert!(matches!(
                shared(1, &go).0,
                Err(BooleanError::Exhausted { .. }) | Ok(None)
            ));
            assert!(matches!(
                shared(1 << 20, &set).0,
                Err(BooleanError::Cancelled)
            ));
            let (found, spent) = shared(1 << 20, &go);
            let found = found.unwrap();
            if at + 1 > SPANS as u64 {
                assert!(found.is_none() && spent == 1, "{n} {e} {by}: {spent}");
            } else if all <= SPANS as u64 {
                assert_eq!(found.unwrap().near, [r, [0.0, 1.0]]);
                assert_eq!(spent, 1 + (at - 1) + (all - 1), "{n} {e} {by}");
            }
            // the points in the middle of a pair, of a range about the cluster
            let about = [by, by];
            let none = |limit: u64, stop: &Stop| {
                let d = [
                    c.enclose_jet_over(r[0], r[1]).d[0],
                    across.enclose_jet_over(0.0, 1.0).d[0],
                ];
                let det = d[0].x * d[1].y - d[0].y * d[1].x;
                let mut budget = Budget::new(limit);
                let r = [about, [0.0, 1.0]];
                let none = none_in([&c, &across], r, d, det, &mut budget, stop);
                (none, budget.used())
            };
            assert_eq!(none(1 << 20, &set).0, Err(BooleanError::Cancelled));
            if at + 1 > SPANS as u64 {
                assert_eq!(none(1 << 20, &go), (Ok(false), 0));
            } else {
                assert_eq!(none(1 << 20, &go), (Ok(true), at - 1), "{n} {e} {by}");
                let short = none(0, &go).0;
                assert_eq!(short.is_err(), at > 1, "{short:?}");
            }
        }
    }

    /// Row `PF8924` (t2 1361S): a net's speed is read over no more than [`PIECES`] of its pieces, each
    /// paid for before; one that would read more is not told.
    #[test]
    fn a_net_of_many_pieces_is_not_read_for_its_speed() {
        let n = 200_u32;
        let kv = {
            let mut knots = vec![0.0];
            knots.extend((0..=n).map(f64::from));
            knots.push(f64::from(n));
            KnotVector::new(1, knots).unwrap()
        };
        let points = (0..=n)
            .flat_map(|i| (0..=n).map(move |j| [3.0 * f64::from(i), f64::from(j), 0.0]))
            .collect();
        let points = scx_nurbs_surface::Net::new(201, 201, points).unwrap();
        let net = NurbsSurface::new(kv.clone(), kv, points, None).unwrap();
        let net = Surface::Nurbs(Arc::new(net));
        let (a, b) = (line([0.5, 0.5], [1.0, 0.0]), line([0.5, 0.5], [0.0, 1.0]));
        let told = |far: f64, limit: u64| {
            let mut budget = Budget::new(limit);
            let speed = fastest(&net, [&a, &b], [[0.0, far]; 2], &mut budget);
            (speed, budget.used())
        };
        let (speed, spent) = told(3.0, 100);
        let speed = speed.unwrap().unwrap();
        assert!((3.0..3.2).contains(&speed), "{speed}");
        assert!((16..=25).contains(&spent), "{spent}");
        assert_eq!(told(3.0, 10).0, Err(BooleanError::Exhausted { limit: 10 }));
        assert_eq!(told(100.0, 100), (Ok(None), 0));
        // many of its cells over each other: not walked
        let cells = |n: usize| -> Vec<Bent> {
            let (x, bend) = (Ivl::new(0.0, 1.0), Ivl::from(1.0));
            (0..n).map(|_| Bent { x, bend }).collect()
        };
        assert!(turning(&cells(32), &cells(32), Ivl::from(0.0)).is_some());
        assert!(turning(&cells(500), &cells(500), Ivl::from(0.0)).is_none());
    }

    /// A line and a circle far out are seen from near them as they lie, and as narrowly.
    #[test]
    fn a_line_and_a_circle_are_seen_from_near_them_narrowly() {
        let round = Frame2::new(Point2::new(4000.0, -6000.0), Vec2::new(0.6, 0.8)).unwrap();
        let round = Circle2::new(round, Length::from_mm(0.5), Sense::Reversed).unwrap();
        for c in [Curve2::Circle(round), line([4000.0, -6000.0], [0.3, 0.7])] {
            for t in [0.0, 0.3, 2.0] {
                let o = c.point(t);
                let (p, q) = (
                    seen_from(&c, t, o).unwrap(),
                    c.enclose_derivs_over::<1>(Ivl::from(t)).point,
                );
                for (p, q, o) in [(p.x, q.x, o.x), (p.y, q.y, o.y)] {
                    let q = q - Ivl::from(o);
                    assert!(p.lo <= q.hi && q.lo <= p.hi, "{t}: {p:?} {q:?}");
                    assert!(p.mag() < 4e-12 && p.hi - p.lo < 1e-14, "{t}: {p:?}");
                }
            }
        }
    }

    /// Row `PF8923`: a rim held as a rational net, the quarter of the circle of radius 20 about
    /// the origin over its top, and a more bent curve that ends on that top, tangent to it: one
    /// meet, as with the circle itself.
    #[test]
    fn a_curve_that_ends_tangent_inside_a_rational_arc_meets_it_once() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let h = 20.0 * 0.5_f64.sqrt();
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let weights = Some(vec![1.0, 0.5_f64.sqrt(), 1.0]);
        let arc = NurbsCurve::new(knots, vec![[h, h], [0.0, 2.0 * h], [-h, h]], weights).unwrap();
        let rim = (Curve2::Nurbs(Arc::new(arc)), span(0.0, 1.0));
        for found in met_at(&parabola(-0.06, 20.0, 2.0, true), &rim, &plane) {
            let found = found.expect("undecided");
            assert_eq!(found.len(), 1, "{found:?}");
            assert!(found[0].iter().all(|x| x.abs() < 1e-5), "{found:?}");
        }
    }

    /// Row `PF8923`: the parabola `y = 0.1 (x^2 - 1)` over `[-1, 1]` and
    /// `y = (x^2 - 1) (0.1 + 0.05 (x^2 - 1))`, which runs a hair past both its ends and has its
    /// points and slopes there: one meet an end.
    #[test]
    fn a_curve_with_both_ends_inside_another_meets_it_twice() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let far = 1.001;
        let knots = KnotVector::new(4, [[-far; 5], [far; 5]].concat()).unwrap();
        // -0.05 + 0.05 x^4
        let (a, d) = (-0.05, 0.05 * far * far * far * far);
        let points = vec![
            [-far, a + d],
            [-0.5 * far, a - d],
            [0.0, a + d],
            [0.5 * far, a - d],
            [far, a + d],
        ];
        let c = NurbsCurve::new(knots, points, None).unwrap();
        let outer = (Curve2::Nurbs(Arc::new(c)), span(-far, far));
        let inner = parabola_over(0.1, -0.1, [-1.0, 1.0]);
        for found in met_at(&inner, &outer, &plane) {
            let found = found.expect("undecided");
            assert_eq!(found.len(), 2, "{found:?}");
            assert!(
                found.iter().all(|m| (m[0].abs() - 1.0).abs() < 1e-6),
                "{found:?}"
            );
        }
    }

    /// The chart `(u, v)` to `(fast u, slow v, 0)`, over `u` in `[-1, 1]` and `slow v` in it.
    fn chart(fast: f64, slow: f64) -> Surface {
        let knots = |x: f64| KnotVector::new(1, vec![-x, -x, x, x]).unwrap();
        let net = [[-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0]]
            .map(|[u, v]| [fast * u, v, 0.0])
            .to_vec();
        let net = scx_nurbs_surface::Net::new(2, 2, net).unwrap();
        let made = NurbsSurface::new(knots(1.0), knots(1.0 / slow), net, None);
        let made = Surface::Nurbs(Arc::new(made.unwrap()));
        let at = made.point(Point2::new(0.5, 0.25 / slow));
        assert!(
            at.distance(Point3::new(0.5 * fast, 0.25, 0.0)) < 1e-9,
            "{at:?}"
        );
        made
    }

    /// The argument holds for the tangent as it is stored, of any length and
    /// leaning a little: a touch is one, the crossing three coincidences off is not.
    #[test]
    fn a_touch_is_read_on_a_tangent_of_any_length() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (a, _) = parabola(0.0, 0.0, 1e-4, true);
        let of = |gap: f64, d: [f64; 2]| {
            let (b, _) = parabola(1e4, gap, 1e-4, false);
            let ending = (&a, 0.0, [0.0, 1e-4]);
            touches(ending, (&b, 0.0, [-1e-4, 1e-4]), d, &plane, 1e-5)
        };
        for size in [1.0 / 64.0, 0.25, 0.5, 1.0, 2.0, 4.0, 64.0] {
            for d in [[size, 0.0], [size, 1e-9 * size]] {
                assert!(of(-1e-8, d), "{d:?}");
                assert!(!of(-9e-6, d), "{d:?}");
            }
        }
    }

    /// The crossing three coincidences from the end on a chart whose `v` is as small as 1e-170:
    /// the products of a gap and a bend there are under the least double, and no answer may be
    /// the end alone for it.
    #[test]
    fn a_crossing_is_kept_whatever_the_chart_s_scale() {
        for slow in [1.0, 1e150, 1e160, 1e170] {
            let a = parabola(0.0, 0.0, 1e-4, true);
            let b = parabola(1e4 / slow, -9e-6 / slow, 1e-4, false);
            let found = met_at(&a, &b, &chart(1.0, slow));
            assert!(kept(&found, 3e-5, 1e-5), "{slow}: {found:?}");
        }
    }

    /// The same on a chart 1024 times as fast one way as the other: a crossing 5e-6 from the end
    /// in uv is 0.00512 mm from it, so it is measured in space.
    #[test]
    fn a_touch_is_measured_in_space() {
        let chart = chart(1024.0, 1.0);
        let a = parabola(0.0, 0.0, 1e-4, true);
        let b = parabola(1e4, -2.5e-7, 1e-4, false);
        let found = met_at(&a, &b, &chart);
        assert!(kept(&found, 5e-6, 1e-5 / 1024.0), "{found:?}");
    }

    /// A curve that begins past the other's end, its foot of that end clamped to its own: the two
    /// cross at 1.08e-5, just past both ends, and only the bend from the foot on tells how far off.
    /// In uv it is 1.8e-6 from the nearer end, but the chart runs so fast there that in space it
    /// stands more than 1e-5 from both: a meet of its own.
    #[test]
    fn a_crossing_past_a_clamped_foot_is_kept() {
        let (q, k) = (9e-6, 1000.0);
        let far = 1.6 * q;
        let sixth = (1.6 * 1.6 * 1.6) * (1.6 * 1.6 * 1.6);
        let knots = |degree: usize, lo: f64, hi: f64| {
            let ends = [lo, hi].into_iter();
            let all = ends.flat_map(|x| std::iter::repeat_n(x, degree + 1));
            KnotVector::new(degree, all.collect()).unwrap()
        };
        // x = 0.26 u + 0.74 q (u / q)^6
        let row = |j: usize| {
            let steep = if j == 6 { 0.74 * q * sixth } else { 0.0 };
            0.26 * far * j as f64 / 6.0 + steep
        };
        let net = (0..7).flat_map(|j| [[row(j), -1.0, 0.0], [row(j), 1.0, 0.0]]);
        let net = scx_nurbs_surface::Net::new(7, 2, net.collect()).unwrap();
        let (ku, kv) = (knots(6, 0.0, far), knots(1, -1.0, 1.0));
        let made = NurbsSurface::new(ku, kv, net, None);
        let steep = Surface::Nurbs(Arc::new(made.unwrap()));
        let along = |u: f64| steep.point(Point2::new(u, 0.0)).x;
        let crossing = along(1.2 * q);
        assert!((crossing - 2.269465344e-5).abs() < 1e-13, "{crossing:e}");
        assert!(crossing - along(q) > 1e-5);

        let a = parabola_over(k * (1.0 + 1.0 / 1.44), 0.0, [0.0, far]);
        let b = parabola_over(k, k * q * q, [q, 1.26 * q]);
        let found = met_at(&a, &b, &steep);
        let places: Vec<_> = (found.iter())
            .map(|f| (f.as_ref()).map(|f| f.iter().map(|m| m.map(along)).collect()))
            .collect();
        assert!(kept(&places, crossing, 1e-5), "{places:?}");
        assert!(found.iter().all(Option::is_some), "{found:?}");
    }

    /// A curve bent one way on both sides of a corner turns back at the corner and crosses the
    /// tangent twice more: its bend proves nothing across it.
    #[test]
    fn a_corner_is_no_smooth_touch() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let a = parabola(0.0, 0.0, 0.7, true);
        // y = x^2 to x = 0.1, then 0.01 - 0.3 d + d^2 with d = x - 0.1
        let knots = vec![-0.5, -0.5, -0.5, 0.1, 0.1, 0.7, 0.7, 0.7];
        let points = vec![
            [-0.5, 0.25],
            [-0.2, -0.05],
            [0.1, 0.01],
            [0.4, -0.08],
            [0.7, 0.19],
        ];
        let c = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
        let b = (Curve2::Nurbs(Arc::new(c)), span(-0.5, 0.7));
        let found = met_at(&a, &b, &plane);
        let root = 0.05_f64.sqrt();
        for at in [0.0, 0.25 - 0.5 * root, 0.25 + 0.5 * root] {
            assert!(kept(&found, at, 1e-5), "{at}: {found:?}");
        }
        assert!(found.iter().all(Option::is_some), "{found:?}");
    }

    /// A curve that leaves the end it shares with a line and comes back to the line far off, at a
    /// corner's far side or by a dip shallower than the coincidence: no answer is the end alone.
    #[test]
    fn a_curve_that_comes_back_past_a_shared_end_is_met_there() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let of = |degree: usize, knots: Vec<f64>, points: Vec<[f64; 2]>| {
            let knots = KnotVector::new(degree, knots).unwrap();
            let c = NurbsCurve::new(knots, points, None).unwrap();
            (Curve2::Nurbs(Arc::new(c)), span(0.0, 1.0))
        };
        let a = of(1, vec![0.0, 0.0, 1.0, 1.0], vec![[0.0, 0.0], [1.0, 0.0]]);
        let bent = of(
            1,
            vec![0.0, 0.0, 0.5, 1.0, 1.0],
            vec![[0.0, 0.0], [0.5, 3.2e-4], [1.0, -3.2e-4]],
        );
        let found = met_at(&a, &bent, &plane);
        assert!(
            kept(&found, 0.0, 1e-5) && kept(&found, 0.75, 1e-5),
            "{found:?}"
        );
        assert!(found.iter().all(Option::is_some), "{found:?}");
        // y = 1e-4 x (x - 0.5)
        let dip = of(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![[0.0, 0.0], [0.5, -2.5e-5], [1.0, 5e-5]],
        );
        let found = met_at(&a, &dip, &plane);
        assert!(kept(&found, 0.5, 1e-5), "{found:?}");
    }

    /// What `off`, over `[0, 1]`, has in common with the unit wall's ruling `u = 0` from `v = -1`
    /// to 2: the curve's parameters, in both orders and both ways round of each curve.
    fn on_the_ruling(knots: &[f64], points: &[[f64; 2]]) -> Vec<Option<Vec<f64>>> {
        let degree = points.len() - 1;
        let curve = |points: Vec<[f64; 2]>| {
            let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        let ways = [
            (curve(points.to_vec()), false),
            (curve(points.iter().rev().copied().collect()), true),
        ];
        let rulings = [line([0.0, -1.0], [0.0, 1.0]), line([0.0, 2.0], [0.0, -1.0])];
        let mut all = Vec::new();
        for (off, turned) in &ways {
            for ruling in &rulings {
                for curve_first in [true, false] {
                    let (c, t) = if curve_first {
                        ([off, ruling], [span(0.0, 1.0), span(0.0, 3.0)])
                    } else {
                        ([ruling, off], [span(0.0, 3.0), span(0.0, 1.0)])
                    };
                    let (found, _) = on_the_wall(c, t, Budget::unlimited(), &Stop::new());
                    all.push(found.unwrap().map(|found| {
                        let mut at: Vec<f64> = found
                            .iter()
                            .map(|&(s, u)| if curve_first { s } else { u })
                            .map(|s| if *turned { 1.0 - s } else { s })
                            .collect();
                        at.sort_by(f64::total_cmp);
                        at
                    }));
                }
            }
        }
        all
    }

    /// Row `PF9048`: the quadratic `u = v^2 / 2` over `v` in `[0, 1]` on the unit wall starts on
    /// the wall's ruling `u = 0`, inside the ruling's span and along it: one meet, at its start.
    /// Moved to dip past the ruling by more than the merge distance first it has two crossings,
    /// and the start is no meet.
    #[test]
    fn a_curve_that_leaves_a_line_along_it_meets_it_at_its_end_only() {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        for at in on_the_ruling(&knots, &[[0.0, 0.0], [0.0, 0.5], [0.5, 1.0]]) {
            assert_eq!(at, Some(vec![0.0]));
        }
        // u = v^2 / 2 - v / 4 + 1 / 50: roots at v = 0.1 and 0.4
        for at in on_the_ruling(&knots, &[[0.02, 0.0], [-0.105, 0.5], [0.27, 1.0]]) {
            let at = at.unwrap();
            assert!(
                matches!(at.as_slice(), [a, b] if (a - 0.1).abs() < 1e-9 && (b - 0.4).abs() < 1e-9),
                "{at:?}"
            );
        }
    }

    /// Row `PF9048`, review 1302V: `u = v (v - r)` leaves the ruling and `u = v^2 (v - r)` leaves
    /// it along it, and each crosses it again at `v = r`, 25 to 100 merge distances from its
    /// start. The start is never told as the one meet: both are found, or it is left undecided.
    #[test]
    fn a_curve_that_comes_back_to_a_line_is_not_told_as_meeting_it_at_its_end_only() {
        for r in [0.001, 0.0005, 0.00025] {
            let quadratic = [[0.0, 0.0], [-0.5 * r, 0.5], [1.0 - r, 1.0]];
            let third = 1.0 / 3.0;
            let cubic = [
                [0.0, 0.0],
                [0.0, third],
                [-third * r, 2.0 * third],
                [1.0 - r, 1.0],
            ];
            for (what, all) in [
                (
                    "quadratic",
                    on_the_ruling(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &quadratic),
                ),
                (
                    "cubic",
                    on_the_ruling(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &cubic),
                ),
            ] {
                for at in all.into_iter().flatten() {
                    assert!(
                        matches!(at.as_slice(), [a, b] if a.abs() <= 1e-5 && (b - r).abs() <= 1e-5),
                        "{what} r {r}: {at:?}"
                    );
                }
            }
        }
    }

    /// Row `PF9048`, review 1305B: a spline on the wall's ruling at its start that comes back over it
    /// at `3 h / 4`, `h = 2^-56`, in a tail of its span the span's width rounds away. What is
    /// proved of the start leaves that tail to the search, in both orders and both ways round.
    #[test]
    fn a_crossing_in_a_tail_the_spans_width_rounds_away_is_not_told_as_the_ends() {
        let h = scx_num::fmath::powi(2.0, -56);
        let curve = |knots: Vec<f64>, points: Vec<[f64; 2]>| {
            let knots = KnotVector::new(1, knots).unwrap();
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        let points = vec![[0.0, 0.0], [0.01, 1.0], [-0.01, 1.5]];
        let back = points.iter().rev().copied().collect();
        let ruling = line([0.0, -1.0], [0.0, 1.0]);
        for (off, over, start, crossing) in [
            (
                curve(vec![-1.0, -1.0, 0.5 * h, h, h], points),
                span(-1.0, h),
                -1.0,
                0.75 * h,
            ),
            (
                curve(vec![-h, -h, -0.5 * h, 1.0, 1.0], back),
                span(-h, 1.0),
                1.0,
                -0.75 * h,
            ),
        ] {
            assert!(off.point(crossing).distance(Point2::new(0.0, 1.25)) < 1e-12);
            let along = span(0.0, 3.0);
            let one = touching_end([&off, &ruling], [over, along], &wall(), 1e-5).unwrap();
            let two = touching_end([&ruling, &off], [along, over], &wall(), 1e-5).unwrap();
            assert_eq!((one.at.0, two.at.1), (start, start));
            for near in [one.near[0], two.near[1]] {
                assert!(!(near[0] <= crossing && crossing <= near[1]), "{near:?}");
            }
            for (c, t, first) in [
                ([&off, &ruling], [over, along], true),
                ([&ruling, &off], [along, over], false),
            ] {
                let (found, _) = on_the_wall(c, t, Budget::unlimited(), &Stop::new());
                if let Some(found) = found.unwrap() {
                    let at: Vec<f64> = found
                        .iter()
                        .map(|m| if first { m.0 } else { m.1 })
                        .collect();
                    assert!(at.len() == 2 && at.contains(&start), "{at:?}");
                }
            }
        }
    }

    /// Two curves from one point that both end at a pole, less than half a turn apart there:
    /// they meet at both ends, though in uv only at the first (`u` a turn over `[0, 1]`, the
    /// pole at `v = 1`).
    #[test]
    fn two_curves_to_a_pole_from_one_point_meet_at_both() {
        let r = Length::from_mm(1.0);
        let ball = Surface::Sphere(Sphere::new(Frame::WORLD, r, Sense::Forward).unwrap());
        let (a, b) = (line([0.0, 0.5], [0.2, 0.5]), line([0.0, 0.5], [-0.2, 0.5]));
        let t = [span(0.0, 1.0); 2];
        let mut budget = Budget::unlimited();
        let found = meets([&a, &b], t, &ball, None, 1e-5, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!(found, vec![(0.0, 0.0), (1.0, 1.0)]);
    }

    #[test]
    fn a_line_is_met_whichever_period_it_is_written_in() {
        let a = line([0.0, 0.0], [1.0, 0.0]);
        for turns in [-3.0, 0.0, 2.0, 40.0] {
            let b = line([1.0 + turns * TAU, -1.0], [0.0, 1.0]);
            let t = [span(0.0, 2.0), span(0.0, 2.0)];
            let (found, _) = on_the_wall([&a, &b], t, Budget::unlimited(), &Stop::new());
            let found = found.unwrap().unwrap();
            assert_eq!(found.len(), 1, "{turns}: {found:?}");
            assert!((found[0].0 - 1.0).abs() < 1e-9 && (found[0].1 - 1.0).abs() < 1e-9);
        }
    }

    #[test]
    fn the_periods_asked_hold_both_ends_of_the_range() {
        let of = |a: [f64; 2], b: [f64; 2], slack| {
            let x = [span(a[0], a[1]), span(b[0], b[1])];
            let l = lifts(x, Some(1.0), slack, 1e-9).unwrap();
            l.each().collect::<Vec<_>>()
        };
        assert_eq!(of([0.0, 1.0], [0.25, 0.5], Some(0.0)), vec![0.0]);
        assert_eq!(of([0.0, 1.0], [0.0, 1.0], Some(0.0)), vec![-1.0, 0.0, 1.0]);
        assert_eq!(of([0.0, 0.1], [0.5, 0.6], Some(0.0)), Vec::<f64>::new());
        // at a pole every place has an image within half a period of any other's
        assert_eq!(of([0.0, 0.1], [0.5, 0.6], None), vec![-1.0, 0.0]);
        let x = [span(0.0, 1.0), span(5.0, 6.0)];
        let still = lifts(x, None, Some(0.0), 1e-9).unwrap();
        assert_eq!(still.each().collect::<Vec<_>>(), vec![0.0]);
    }

    /// At `2^53` periods one more is the same number, and past the coincidence a move rounds:
    /// no period is told there.
    #[test]
    fn a_period_no_number_tells_is_not_asked() {
        for (at, coin) in [(WHOLE, 1e-5), (WHOLE, 10.0), (-WHOLE, 10.0), (1e13, 1e-5)] {
            let far = Extent1d::new(at * TAU, at * TAU).unwrap();
            let x = [far, span(0.0, 0.0)];
            assert_eq!(lifts(x, Some(TAU), Some(0.0), coin), None, "{at} {coin}");
        }
        let huge = [span(-f64::MAX, f64::MAX), span(0.0, 0.0)];
        assert_eq!(lifts(huge, Some(TAU), Some(0.0), 1e-5), None);
        // the curve itself, a long way round
        let a = line([WHOLE * TAU, 0.0], [0.0, 1.0]);
        let b = line([0.0, 0.0], [0.0, 1.0]);
        let t = [span(0.0, 1.0); 2];
        let (found, spent) = on_the_wall([&a, &b], t, Budget::new(10), &Stop::new());
        assert_eq!((found, spent), (Ok(None), 0));
    }

    /// Two lines round the wall 1,000 times, one going on where the other ends: at one period
    /// their ends answer at once, and each period is charged and asks the stop all the same.
    #[test]
    fn every_period_is_charged_and_asks_the_stop() {
        let round = 1_000.0 * TAU;
        let a = line([0.0, 0.0], [1.0, 0.0]);
        let up = line([0.0, 1.0], [1.0, 0.0]);
        let t = [span(0.0, round), span(0.0, round)];
        let (found, spent) = on_the_wall([&a, &up], t, Budget::new(50), &Stop::new());
        assert_eq!(found, Err(BooleanError::Exhausted { limit: 50 }));
        assert_eq!(spent, 51);
        let on = line([round, 0.0], [1.0, 0.0]);
        let short = [span(0.0, round), span(0.0, 1.0)];
        let (found, _) = on_the_wall([&a, &on], short, Budget::new(0), &Stop::new());
        assert_eq!(found, Err(BooleanError::Exhausted { limit: 0 }));
        let stop = Stop::new();
        stop.set();
        for (c, t) in [([&a, &up], t), ([&a, &on], short)] {
            let (found, _) = on_the_wall(c, t, Budget::unlimited(), &stop);
            assert_eq!(found, Err(BooleanError::Cancelled));
        }
        // more periods than are looked at: undecided, before any work
        let t = [span(0.0, 100.0 * round), span(0.0, PI)];
        let (found, spent) = on_the_wall([&a, &up], t, Budget::new(50), &Stop::new());
        assert_eq!((found, spent), (Ok(None), 0));
    }

    /// Two reaches on a torus (of period 1 each way) that no period brings together along one
    /// parameter are met nowhere, at once, though along the other a billion and more would do.
    #[test]
    fn no_period_along_one_parameter_ends_the_search() {
        let [major, minor] = [3.0, 1.0].map(Length::from_mm);
        let ring = Torus::new(Frame::WORLD, major, minor, Sense::Forward).unwrap();
        let ring = Surface::Torus(ring);
        let c = line([0.0, 0.0], [1.0, 0.0]);
        for (long, coin) in [(1e9, 1e-5), (4e13, 1e-2)] {
            let (wide, start) = (span(0.0, long), span(0.0, 0.01));
            let (low, high) = (span(0.0, 0.01), span(0.5, 0.51));
            let period = ring.domain().u.period();
            let periods = lifts([wide, start], period, Some(coin), coin).unwrap();
            assert!(periods.count() >= long);
            let along_u = [
                Extent2d::from_intervals(wide, low),
                Extent2d::from_intervals(start, high),
            ];
            let along_v = [
                Extent2d::from_intervals(low, wide),
                Extent2d::from_intervals(high, start),
            ];
            for reach in [along_u, along_v] {
                let mut budget = Budget::new(0);
                let found = lifted_meets(
                    [&c, &c],
                    [start; 2],
                    reach.map(Some),
                    &ring,
                    Some(coin),
                    coin,
                    &mut budget,
                    &Stop::new(),
                );
                assert_eq!(found, Ok(Some(Vec::new())), "{long}");
                assert_eq!(budget.used(), 0);
            }
        }
    }

    /// Row `PF11574` (#2399 B): an arc of 2 comes to a line at slopes of 0.001 to 0.1 and ends on it,
    /// or goes on across it. Within the coincidence of the line before the crossing and after it, it
    /// meets it once, at the crossing. In either order.
    #[test]
    fn a_shallow_crossing_is_one_meet() {
        let (plane, coin) = (Surface::Plane(Plane::new(Frame::WORLD)), 1e-5);
        let line = Line2::new(Point2::new(-1.0, 0.0), Vec2::new(2.0, 0.0)).unwrap();
        let line = Curve2::Line(line);
        let mut undecided = Vec::new();
        for slope in [0.001_f64, 0.003, 0.006, 0.02, 0.1] {
            // the arc's centre under the line: it crosses X = 0 at `to`, and the line again at `other`
            let angle = scx_num::fmath::atan(slope);
            let (sin, cos) = scx_num::fmath::sin_cos(angle);
            let centre = Point2::new(2.0 * sin, -2.0 * cos);
            let (to, other) = (PI / 2.0 + angle, PI / 2.0 - angle);
            let arc = Frame2::new(centre, Vec2::new(1.0, 0.0)).unwrap();
            let arc = Circle2::new(arc, Length::from_mm(2.0), Sense::Forward).unwrap();
            let arc = Curve2::Circle(arc);
            for past in [0.0, 0.3 * angle, 0.02] {
                let t = [span(to - past, to + 0.3), span(0.0, 1.0)];
                for turned in [false, true] {
                    let (c, t) = if turned {
                        ([&line, &arc], [t[1], t[0]])
                    } else {
                        ([&arc, &line], t)
                    };
                    let (mut budget, stop) = (Budget::unlimited(), &Stop::new());
                    let slack = Some(4.0 * coin);
                    let found = meets(c, t, &plane, slack, coin, &mut budget, stop).unwrap();
                    let Some(found) = found else {
                        undecided.push((slope, past, turned));
                        continue;
                    };
                    let at = |m: &(f64, f64)| if turned { m.1 } else { m.0 };
                    // its own start is on the line where it is within the coincidence of it
                    let start = centre.y + 2.0 * scx_num::fmath::sin(to - past);
                    let hangs = past > 0.0 && start.abs() <= coin;
                    let want = 1 + usize::from(other >= to - past) + usize::from(hangs);
                    assert_eq!(found.len(), want, "{slope} {past} {turned}: {found:?}");
                    let there = found.iter().any(|m| (at(m) - to).abs() < 1e-6);
                    assert!(there, "{slope} {past} {turned}: {found:?}");
                }
            }
        }
        // not told, and no sliver: both crossings of a lens 1e-6 and 9e-6 thick
        assert!(
            undecided
                .iter()
                .all(|&(slope, past, _)| slope < 0.0031 && past == 0.02)
        );
    }

    /// Where two curves come near each other and meet nowhere, they have one place in common at
    /// most: a parabola whose bottom stands 2e-6 to 9e-6 over the line.
    #[test]
    fn a_curve_that_only_comes_near_is_met_at_most_once() {
        let (plane, coin) = (Surface::Plane(Plane::new(Frame::WORLD)), 1e-5);
        let line = Line2::new(Point2::new(-1.0, 0.0), Vec2::new(2.0, 0.0)).unwrap();
        let line = Curve2::Line(line);
        for off in [2e-6, 5e-6, 9e-6] {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[-0.7, 0.49 + off], [0.1, -0.63 + off], [0.9, 0.81 + off]];
            let bow = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            let (mut budget, stop) = (Budget::unlimited(), &Stop::new());
            let (c, t) = ([&bow, &line], [span(0.0, 1.0); 2]);
            let found = meets(c, t, &plane, Some(4.0 * coin), coin, &mut budget, stop).unwrap();
            assert!(
                found.as_ref().is_none_or(|f| f.len() <= 1),
                "{off}: {found:?}"
            );
        }
    }

    /// The two lines y = 0 and y = 3e-6 of a plane as curves of `n` spans, near each other all
    /// along.
    fn side_by_side(n: usize) -> [Curve2; 2] {
        [0.0, 3e-6].map(|y| {
            let at = |i: usize| i as f64 / n as f64;
            let mut knots: Vec<f64> = (0..=n).map(at).collect();
            knots.insert(0, 0.0);
            knots.push(1.0);
            let points = (0..=n).map(|i| [at(i), y]).collect();
            let knots = KnotVector::new(1, knots).unwrap();
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        })
    }

    /// What [`beside`] tells of the curves from `r[0]` to `r[1]`, with the payments it made; the
    /// caller's stop is set at the payment `stop_at`.
    fn told(
        [a, b]: &[Curve2; 2],
        surface: &Surface,
        r: [f64; 2],
        stop_at: usize,
    ) -> (Result<bool, BooleanError>, Vec<usize>) {
        let (stop, mut paid) = (Stop::new(), Vec::new());
        let told = beside([a, b], r.map(|t| (t, t)), surface, 1e-5, &mut |n| {
            if paid.len() == stop_at {
                stop.set();
            }
            stop.check()?;
            paid.push(n);
            Ok(())
        });
        (told, paid)
    }

    /// A read of the stretch between two places is paid by the spans it goes over, and one over
    /// more than [`BESIDE_SPANS`] is not made: the places stay two. A short stretch of a long curve
    /// costs what is in it.
    #[test]
    fn a_stretch_is_paid_by_its_spans_before_it_is_read() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        for n in [8, 256, 16384, 65536] {
            let c = side_by_side(n);
            let (long, paid) = told(&c, &plane, [0.125, 0.875], usize::MAX);
            assert_eq!(long.unwrap(), n * 3 / 4 <= BESIDE_SPANS, "{n}");
            assert!(paid.iter().all(|p| *p <= BESIDE_SPANS), "{n}: {paid:?}");
            let sum: usize = paid.iter().sum();
            if n * 3 / 4 <= BESIDE_SPANS {
                assert!(sum >= 2 * n * 3 / 4, "{n}: {sum}");
            } else {
                assert!(sum <= 16, "{n}: {sum}");
            }
            let short = [0.5, 0.5 + 8.0 / n.max(16) as f64];
            let (short, paid) = told(&c, &plane, short, usize::MAX);
            assert!(short.unwrap(), "{n}");
            assert!(paid.iter().sum::<usize>() <= 40, "{n}: {paid:?}");
        }
    }

    /// A stop set at any payment ends it there, and so does a grant one short.
    #[test]
    fn a_stop_and_a_short_grant_end_the_read_of_a_stretch() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let c = side_by_side(256);
        let (_, all) = told(&c, &plane, [0.125, 0.875], usize::MAX);
        for k in 0..all.len() {
            let (cut, paid) = told(&c, &plane, [0.125, 0.875], k);
            assert!(matches!(cut, Err(BooleanError::Cancelled)), "{k}: {cut:?}");
            assert_eq!(paid, all[..k]);
        }
        // and the list of the two places
        let need = all.iter().sum::<usize>() as u64 + 2;
        let found = [(0.125, 0.125), (0.875, 0.875)];
        let once = |grant: u64| {
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let t = [span(0.0, 1.0); 2];
            once_met([&c[0], &c[1]], t, &plane, &found, 1e-5, &mut budget, &stop)
        };
        assert!(matches!(
            once(need - 1),
            Err(BooleanError::Exhausted { .. })
        ));
        assert_eq!(once(need).unwrap().len(), 1);
    }

    /// The patches of a net under a read are paid too, in both directions together, and too many
    /// are not read.
    #[test]
    fn the_patches_under_a_stretch_are_paid() {
        let flat = |n: usize| {
            let at = |i: usize| i as f64 / n as f64;
            let mut knots: Vec<f64> = (0..=n).map(at).collect();
            knots.insert(0, 0.0);
            knots.push(1.0);
            let points = (0..=n)
                .flat_map(|i| (0..=n).map(move |j| [at(i), at(j), 0.0]))
                .collect();
            let [ku, kv] = [0, 1].map(|_| KnotVector::new(1, knots.clone()).unwrap());
            let net = scx_nurbs_surface::Net::new(n + 1, n + 1, points).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()))
        };
        let across = [0.0, 3e-6]
            .map(|y| Curve2::Line(Line2::new(Point2::new(0.0, y), Vec2::new(1.0, 1.0)).unwrap()));
        for (n, taken) in [(8, true), (16, true), (64, false)] {
            let surface = flat(n);
            let (told, paid) = told(&across, &surface, [0.13, 0.87], usize::MAX);
            assert_eq!(told.unwrap(), taken, "{n}");
            assert!(paid.iter().all(|p| *p <= BESIDE_SPANS), "{n}: {paid:?}");
            let most = paid.into_iter().max().unwrap();
            assert_eq!(most > n * n / 3, taken, "{n}: {most}");
        }
    }

    /// A cylinder's wall as a net of `n + 4` spans with a period along `axis`, `n` of its knots
    /// within 6e-11 of each other just under the parameter 0.25.
    fn crowded(n: usize, axis: ParamAxis) -> NurbsSurface<3> {
        let mut at = vec![0.1];
        at.extend((1..=n).map(|i| 0.25 - 8e-11 + 6e-11 * i as f64 / n as f64));
        at.extend([0.6, 0.9, 1.1]);
        let round = |u: f64| {
            // the last place is the first one again, to the bit
            let turn = if u == 1.1 { 0.0 } else { u - 0.1 };
            let (sin, cos) = scx_num::fmath::sin_cos(TAU * turn);
            [cos, sin]
        };
        let ends = |mut t: Vec<f64>| {
            t.insert(0, t[0]);
            t.push(t[t.len() - 1]);
            KnotVector::new(1, t).unwrap()
        };
        let (m, along, across) = (at.len(), ends(at.clone()), ends(vec![0.0, 1.0]));
        let place = |i: usize, z: f64| {
            let [x, y] = round(at[i]);
            [x, y, z]
        };
        let (ku, kv, net) = if axis == ParamAxis::U {
            let points = (0..m)
                .flat_map(|i| [place(i, 0.0), place(i, 1.0)])
                .collect();
            (along, across, scx_nurbs_surface::Net::new(m, 2, points))
        } else {
            let points = [0.0, 1.0]
                .into_iter()
                .flat_map(|z| (0..m).map(move |i| (i, z)));
            let points = points.map(|(i, z)| place(i, z)).collect();
            (across, along, scx_nurbs_surface::Net::new(2, m, points))
        };
        let net = NurbsSurface::new(ku, kv, net.unwrap(), None).unwrap();
        net.with_period(axis).unwrap()
    }

    /// The lines `off` 0 and 3e-6 along the other direction, `at` along `axis`.
    fn across(axis: ParamAxis, at: f64) -> [Curve2; 2] {
        [0.0, 3e-6].map(|off| {
            let (o, d) = if axis == ParamAxis::U {
                (Point2::new(at, off), Vec2::new(0.0, 1.0))
            } else {
                (Point2::new(off, at), Vec2::new(1.0, 0.0))
            };
            Curve2::Line(Line2::new(o, d).unwrap())
        })
    }

    /// The place 1048576.25 along a period of 1. What encloses the next number begins here, and is
    /// read from its exact copy to a rounding below it.
    const FAR: f64 = 1_048_576.25;

    /// Many periods along a net a place is read a rounding off its exact copy, with every knot
    /// between the two: the read is paid by what it goes over, or not made. In both directions; the
    /// exact copy itself and a place two numbers on are one patch.
    #[test]
    fn a_place_many_periods_along_is_paid_by_what_is_read() {
        let r = [0.25, 0.75];
        for axis in [ParamAxis::U, ParamAxis::V] {
            for patches in [9, 255, 256, 257, 8193] {
                let surface = Surface::Nurbs(Arc::new(crowded(patches - 1, axis)));
                let (made, paid) = told(&across(axis, FAR.next_up()), &surface, r, usize::MAX);
                let taken = patches <= BESIDE_SPANS;
                let made = made.unwrap();
                // among knots 2e-13 apart the box is wider than the coincidence: read, and not told
                assert!(
                    made == (patches == 9),
                    "{axis:?} {patches}: {made} {paid:?}"
                );
                // the line's place and then the surface there, or no more than the four lines
                if taken {
                    assert_eq!(paid[..2], [1, patches], "{axis:?} {patches}");
                } else {
                    assert_eq!(paid, [1; 4], "{axis:?} {patches}");
                }
                for near in [0.25, FAR.next_up().next_up()] {
                    let (made, paid) = told(&across(axis, near), &surface, r, usize::MAX);
                    assert!(made.unwrap(), "{axis:?} {patches} {near}");
                    assert!(paid.iter().all(|p| *p == 1), "{axis:?} {near}: {paid:?}");
                }
            }
            // a grant for the two places, the line and all but one of the patches ends it before the read
            let surface = Surface::Nurbs(Arc::new(crowded(254, axis)));
            let [a, b] = across(axis, FAR.next_up());
            let (mut budget, stop) = (Budget::new(257), Stop::new());
            let (t, found) = ([span(0.0, 1.0); 2], r.map(|t| (t, t)));
            let cut = once_met([&a, &b], t, &surface, &found, 1e-5, &mut budget, &stop);
            assert!(matches!(cut, Err(BooleanError::Exhausted { .. })));
            assert_eq!(budget.used(), 258);
        }
    }

    /// A round's face whose net is the wall of [`crowded`] with `n` crowded knots, each three times.
    fn crowded_round(n: usize) -> Surface {
        let plane = |z: Vec3| {
            let frame = Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap();
            let rail = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
            Support::new(
                Arc::new(Surface::Plane(Plane::new(frame))),
                Side::Front,
                Curve2::Line(rail),
            )
        };
        let spine = scx_curve::Line::new(Point3::new(0.0, 1.0, 1.0), Vec3::X).unwrap();
        let round = Blend::new(
            [plane(Vec3::Z), plane(Vec3::Y)],
            Curve::Line(spine),
            Size::Constant(Length::from_mm(1.0)),
            Section::Circle,
        );
        let wall = crowded(n, ParamAxis::U);
        let at = &wall.knots(ParamAxis::U)[1..n + 5];
        let (mut rows, mut knots) = (Vec::new(), vec![at[0]]);
        for (i, u) in at.iter().enumerate() {
            knots.extend([*u; 3]);
            let place = |k: usize| wall.points().points()[2 * k];
            if i > 0 {
                let [p, q] = [place(i - 1), place(i)];
                let part = |t: f64| [0, 1].map(|k| p[k] + (q[k] - p[k]) * t);
                rows.extend([part(1.0 / 3.0), part(2.0 / 3.0)]);
            }
            let [x, y, _] = place(i);
            rows.push([x, y]);
        }
        knots.push(at[n + 3]);
        let points = rows
            .iter()
            .flat_map(|[x, y]| [0.0, 0.5, 1.0].map(|z| [*x, *y, z]));
        let points = scx_nurbs_surface::Net::new(rows.len(), 3, points.collect()).unwrap();
        let weights = scx_nurbs_surface::Net::new(rows.len(), 3, vec![1.0; 3 * rows.len()]);
        let net = NurbsSurface::new(
            KnotVector::new(3, knots).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            points,
            Some(weights.unwrap()),
        );
        let claim = SpanClaim::Unproven {
            sampled: 0.0,
            why: Undecided::Sampled,
        };
        let net = BlendNet::from_parts(NetParts {
            blend: round.unwrap(),
            tolerance: 1e-6,
            fit: NetFit::Exact,
            joints: Vec::new(),
            claims: vec![claim; n + 3],
            net: net.unwrap().with_period(ParamAxis::U).unwrap(),
            revolved: None,
            reserve: None,
        });
        Surface::Procedural(Arc::new(
            Procedural::new(BlendSurface::from(net.unwrap())).unwrap(),
        ))
    }

    /// The same for a round's face, which is its net: a knot there three times is one.
    #[test]
    fn a_rounds_face_is_paid_as_its_net_is_read() {
        let at = |u: f64| Extent2d::from_bounds(u, 0.25, u, 0.25).unwrap();
        for patches in [9, 255, 256, 257] {
            let face = crowded_round(patches - 1);
            let wide = Extent2d::from_bounds(FAR, 0.25, FAR.next_up(), 0.25).unwrap();
            let work = surface_work(&face, wide);
            assert_eq!(
                work,
                (patches <= BESIDE_SPANS).then_some(patches),
                "{patches}"
            );
            for near in [0.25, 0.3, FAR.next_up().next_up().next_up()] {
                assert_eq!(surface_work(&face, at(near)), Some(1), "{patches} {near}");
            }
        }
    }

    /// Not more than [`BESIDE_READS`] parts are read, whether the last was told or not.
    #[test]
    fn a_stretch_is_told_in_so_many_parts_at_most() {
        // the two run side by side on circles, so every part has the same bow
        let arc = |r: f64| {
            let frame = Frame2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
            Curve2::Circle(Circle2::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let c = [arc(1.0), arc(1.0 + 3e-6)];
        let mut last = Vec::new();
        for run in [1e-3, 0.01, 0.05, 0.1, 0.2, 0.4, 0.8] {
            let (told, paid) = told(&c, &plane, [0.0, run], usize::MAX);
            // four payments a place, and as many a part; a part halved has a place more
            assert!(
                paid.len() <= 8 + 8 * BESIDE_READS as usize,
                "{run}: {}",
                paid.len()
            );
            last.push(told.unwrap());
        }
        assert!(last[0] && !last[6], "{last:?}");
        assert!(last.is_sorted_by(|a, b| a >= b), "{last:?}");
    }
}
