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
//!    the rest of their ranges is halved. So do two on a plane that leave it the same way,
//!    tangent, and are proved to bend apart (`bends_apart`, a spline's single
//!    polynomial piece against a line or a circle only, `PF8635`: the cut of a round by a
//!    base its foot runs past ends on the base's rim along it, at both of its ends).
//!    On a surface with a period the second of a pair is met at every whole period at which
//!    its reach comes to the first's (`lifted_meets`, `PF7147`): the seam is crossed, and
//!    which side of it a curve starting on it is written on decides nothing.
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
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{
    Cone, Cylinder, PcurveAim, PcurveFit, PcurveFitError, Plane, Sphere, Surface, Torus, fit_pcurve,
};

use super::{Cut, CutRefusal, CutUnsupported, Imprinted, Piece, coincidence, imprint_kept};
use crate::contact::On;
use crate::error::{BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::recorded;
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
    cx: &mut Cx<'_>,
) -> Result<Imprinted, BooleanError> {
    let res = cx.doc.resolution();
    let face = view.id();
    let surface = view.surface();
    if matches!(surface, Surface::Procedural(_)) {
        return Err(unsupported(CutUnsupported::Surface(face)));
    }
    let mut budget = cx.budget();
    let stop = cx.stop;
    let coin = coincidence(body, res);
    let rims = rims(view, coin);
    let cuts = read(view, curves, res, coin, &mut budget, stop)?;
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
                &mut budget,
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
                &mut budget,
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
    for (i, c) in cuts.iter().enumerate() {
        let before = kept.len();
        let mut ms = on.get(i).cloned().unwrap_or_default();
        landed(body, c, view, &rims, &mut marks, coin, &mut ms);
        pieces(i, c, ms, view, surface, &mut marks, coin, &mut kept)?;
        if kept.len() == before {
            return Err(refuse(CutRefusal::Misses(i)));
        }
    }
    let points = merged(body, view, &marks);
    imprint_kept(body, face, (points, BTreeSet::new()), &kept, cx, budget)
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
/// already at a mark, or past the face, is left.
fn landed(
    body: &Brep,
    c: &Read,
    view: Face<'_>,
    rims: &[Rim],
    marks: &mut Vec<Mark>,
    coin: f64,
    ms: &mut Vec<(f64, usize)>,
) {
    if c.closed || c.turn {
        return;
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
        let foot = |r: &Rim| -> Option<(f64, EdgeId, f64)> {
            let EdgeShape::Curve { curve, .. } = body.edge(r.edge)?.shape() else {
                return None;
            };
            let t = curve.invert(own, Some(&r.t)).ok()?.foot().at;
            let t = t.clamp(r.t.min(), r.t.max());
            let on = curve.point(t);
            let d = on.distance(own).max(on.distance(at));
            (d <= coin).then_some((d, r.edge, t))
        };
        let Some((_, edge, t)) = rims
            .iter()
            .filter_map(foot)
            .min_by(|a, b| a.0.total_cmp(&b.0))
        else {
            continue;
        };
        marks.push(Mark {
            uv: c.pcurve.point(end),
            at,
            edges: vec![(edge, t)],
        });
        ms.push((end, marks.len() - 1));
    }
}

/// Each curve's span and pcurve on the face's surface.
fn read(
    view: Face<'_>,
    curves: &[Cut],
    res: Resolution,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Read>, BooleanError> {
    let surface = view.surface();
    let aim = PcurveAim::within(res.zone().mm());
    let mut out = Vec::with_capacity(curves.len());
    for (i, c) in curves.iter().enumerate() {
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
        out.push(Read {
            curve: c.curve.clone(),
            span,
            turn,
            closed,
            pcurve,
            reach,
        });
    }
    Ok(out)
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
/// distance in uv bounds one on the surface, and [`meets`] tells boxes apart in space. So too
/// where that comes to more than the whole box: a net's partial at its pole is a rounding, no zero,
/// and a slack of 1e10 parts nothing (row `PF5973`).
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
    let slack = 4.0 * coin / slow;
    (slack > 0.0 && slack <= u.length().max(v.length())).then_some(slack)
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
        && let Some(shared) = shared_end(c, t, *first, surface, coin)
    {
        found.push(shared.at);
        stack.clear();
        let [na, nb] = shared.near;
        let far = [far_of(whole.0, na), far_of(whole.1, nb)];
        // where the two share their other ends too, that end is their one meet near it as well
        // (an arc from a rim back to it, PF8635)
        let other = rest
            .iter()
            .find(|[(s, _), (u, _)]| *s != shared.at.0 && *u != shared.at.1)
            .and_then(|&end| {
                let [Some(fa), Some(fb)] = far else {
                    return None;
                };
                let left = [Extent1d::new(fa[0], fa[1])?, Extent1d::new(fb[0], fb[1])?];
                shared_end(c, left, end, surface, coin)
            });
        if let Some(fa) = far[0] {
            if let Some(o) = &other {
                found.push(o.at);
                if let Some(mid) = far_of(fa, o.near[0]) {
                    stack.push((mid, whole.1, 0));
                }
                if let Some(rest) = far_of(whole.1, o.near[1]) {
                    stack.push((o.near[0], rest, 0));
                }
            } else {
                stack.push((fa, whole.1, 0));
            }
        }
        if let Some(fb) = far[1] {
            stack.push((na, fb, 0));
        }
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
                }
            }
            continue;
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
    // A meet on the line between two pairs of ranges is found from both.
    found.sort_by(|p, q| p.0.total_cmp(&q.0));
    let mut out: Vec<(f64, f64)> = Vec::with_capacity(found.len());
    for (s, u) in found {
        let p = surface.point(a.point(s));
        if out
            .iter()
            .any(|(s0, _)| surface.point(a.point(*s0)).distance(p) <= coin)
        {
            continue;
        }
        out.push((s, u));
    }
    Ok(Some(out))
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
/// that near every other's. Each of the two extents may stand `coin` past its curve, and the
/// move may round by as much. The ends are rounded outward.
///
/// `None` where that rounding may be more, or a period's number is past the whole numbers an
/// `f64` tells apart.
fn lifts(x: [Extent1d; 2], period: Option<f64>, slack: Option<f64>, coin: f64) -> Option<Lifts> {
    let Some(p) = period.filter(|p| *p > 0.0) else {
        return Some(Lifts { lo: 0.0, hi: 0.0 });
    };
    let [a, b] = x;
    let near = Ivl::from(slack.unwrap_or(0.5 * p)) + Ivl::from(3.0) * Ivl::from(coin);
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
    /// The range next to the end on each curve over which it is the only meet.
    near: [[f64; 2]; 2],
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
) -> Option<SharedEnd> {
    let [(s, sa), (u, sb)] = end;
    // the first curve's direction into its range at the end
    let j = c[0].enclose_jet_over(s, s).d[0];
    let (dx, dy) = (sa * j.x.mid(), sa * j.y.mid());
    if !(dx.is_finite() && dy.is_finite()) || (dx == 0.0 && dy == 0.0) {
        return None;
    }
    // each curve's range next to its end, halved until it moves steadily away along its way
    let near = |curve: &Curve2, span: Extent1d, at: f64, sign: f64, way: f64| -> Option<[f64; 2]> {
        let whole = [span.min(), span.max()];
        let mut w = whole[1] - whole[0];
        for _ in 0..=DEPTH {
            let r = if sign > 0.0 {
                [at, (at + w).min(whole[1])]
            } else {
                [(at - w).max(whole[0]), at]
            };
            let j = curve.enclose_jet_over(r[0], r[1]).d[0];
            let along = j.x.times_point(sign * way * dx) + j.y.times_point(sign * way * dy);
            if along.lo > 0.0 {
                return Some(r);
            }
            w *= 0.5;
        }
        None
    };
    let [ta, tb] = t;
    let other = c[1].enclose_jet_over(u, u).d[0];
    if sb * (other.x.mid() * dx + other.y.mid() * dy) > 0.0 {
        return bends_apart(c, t, end, surface, coin);
    }
    let na = near(c[0], ta, s, sa, 1.0)?;
    let nb = near(c[1], tb, u, sb, -1.0)?;
    Some(SharedEnd {
        at: (s, u),
        near: [na, nb],
    })
}

/// The cells each curve's range is read in by [`bends_apart`].
const CELLS: u8 = 32;

/// A stretch of one curve read as a graph over the shared tangent ([`bends_apart`]).
struct Bent {
    /// Where it lies along the tangent, enclosed.
    x: Ivl,
    /// The graph's second derivative over it.
    bend: Ivl,
}

/// Whether `c` is, over the range `r`, one polynomial piece of degree three or less of a NURBS
/// curve without weights: no interior knot in the range, its ends included.
fn one_piece(c: &Curve2, r: [f64; 2]) -> bool {
    let Curve2::Nurbs(n) = c else {
        return false;
    };
    let ends = [n.knots().first(), n.knots().last()];
    n.degree() <= 3
        && n.weights().is_none()
        && !(n.knots().iter()).any(|k| r[0] <= *k && *k <= r[1] && !ends.contains(&Some(k)))
}

/// Whether [`bends_apart`] takes the two curves over the ranges `r`: a spline over [`one_piece`]
/// (the cut of a round's sampled ring) and a line or a circle (the rim), in either order.
fn taken(c: [&Curve2; 2], r: [[f64; 2]; 2]) -> bool {
    let plain = |c: &Curve2| matches!(c, Curve2::Line(_) | Curve2::Circle(_));
    plain(c[0]) && one_piece(c[1], r[1]) || plain(c[1]) && one_piece(c[0], r[0])
}

/// The first and second derivative over `[lo, hi]` of a curve [`taken`] there. A
/// spline's second derivative is linear in `t`, so its values at the two ends bound it; the net's
/// own hull is the whole span's however short the cell.
fn first_two(c: &Curve2, lo: f64, hi: f64) -> [[Ivl; 2]; 2] {
    let at = |t: Ivl| {
        let [d1, d2] = c.enclose_derivs_over::<2>(t).d;
        [[d1.x, d1.y], [d2.x, d2.y]]
    };
    if !matches!(c, Curve2::Nurbs(_)) {
        return at(Ivl::new(lo, hi));
    }
    let [[d1, a], [_, b]] = [lo, hi].map(|t| at(Ivl::from(t)));
    let d2 = [a[0].hull(b[0]), a[1].hull(b[1])];
    let h = Ivl::new(0.0, (Ivl::from(hi) - Ivl::from(lo)).hi);
    [[d1[0] + d2[0] * h, d1[1] + d2[1] * h], d2]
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
    let (first, last) = (n.knots().first()?, n.knots().last()?);
    let clamped = |k: f64| n.knots().iter().filter(|x| **x == k).count() > n.degree();
    let [x, y] = if t == *first && clamped(t) {
        *n.points().first()?
    } else if t == *last && clamped(t) {
        *n.points().last()?
    } else {
        return None;
    };
    Some(Point2::new(x, y))
}

/// `curve` over the cells of `r` from its end `at` on, each a graph over `along` (a unit
/// direction, taken into the range from the end by `sign`): the point and the slope at the end
/// and each cell's bend. `None` where a cell is not proved one.
fn graph(
    curve: &Curve2,
    r: [f64; 2],
    (at, sign): (f64, f64),
    along: [f64; 2],
) -> Option<(Point2<Ivl>, Ivl, Vec<Bent>)> {
    let [dx, dy] = along;
    let on = |x: Ivl, y: Ivl| x.times_point(dx) + y.times_point(dy);
    let off = |x: Ivl, y: Ivl| y.times_point(dx) - x.times_point(dy);
    let point = |t: f64| curve.enclose_derivs_over::<1>(Ivl::from(t)).point;
    let start =
        end_point(curve, at).map_or_else(|| point(at), |p| Point2::new(p.x.into(), p.y.into()));
    let [[ex, ey], _] = first_two(curve, at, at);
    let run = on(ex, ey).times_point(sign);
    if !run.is_positive() {
        return None;
    }
    let far = if sign > 0.0 { r[1] } else { r[0] };
    let node = |i: u8| {
        if i == CELLS {
            far
        } else {
            at + (far - at) * (f64::from(i) / f64::from(CELLS))
        }
    };
    let x = |t: f64| {
        let p = point(t);
        on(p.x - start.x, p.y - start.y)
    };
    let cells = (0..CELLS)
        .map(|i| {
            let (t0, t1) = (node(i), node(i + 1));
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
    Some((start, off(ex, ey) / on(ex, ey), cells))
}

/// The one meet of two curves of a plane that share the end `end` and leave it the same way
/// (row `PF8635`), as a base's cut of a round leaves the base's rim. Over the first curve's
/// tangent there each is a graph over its range next to the end ([`graph`]). From the later of
/// the two starts on, `x` along the tangent, the height `h` of one over the other is
/// `h(0) + h'(0) x + h''(x*) x^2 / 2`, and before it only one of the two is there. Where `h''`
/// is proved to keep one sign, at least `c` in size, `h` read to that side is no less than
/// `g + s x + c x^2 / 2`, `g` and `s` the least the height and the slope may be at the later
/// start, and has no zero past that parabola's. Where that lies within `coin` of the end, whatever
/// the two have in common over the ranges is the end's own meet. A gap or a slope to the other
/// side opens a second crossing, and where that may lie farther off it is one of its own.
///
/// Only a spline's single piece and a line or a circle are read ([`taken`]). Both ranges are halved toward the end until it is
/// proved, at most [`DEPTH`] times; `None` where it never is, and off a plane, where a distance
/// in uv is not one on the surface (the halving search then decides).
fn bends_apart(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    end: [(f64, f64); 2],
    surface: &Surface,
    coin: f64,
) -> Option<SharedEnd> {
    if !matches!(surface, Surface::Plane(_)) {
        return None;
    }
    let [(s, sa), (u, sb)] = end;
    let j = c[0].enclose_jet_over(s, s).d[0];
    let (dx, dy) = (sa * j.x.mid(), sa * j.y.mid());
    let len = scx_num::fmath::hypot(dx, dy);
    let along = [dx / len, dy / len];
    if !along.iter().all(|x| x.is_finite()) {
        return None;
    }
    let next = |span: Extent1d, at: f64, sign: f64, w: f64| {
        if sign > 0.0 {
            [at, (at + w).min(span.max())]
        } else {
            [(at - w).max(span.min()), at]
        }
    };
    let mut w = [t[0].length(), t[1].length()];
    for _ in 0..=DEPTH {
        let near = [next(t[0], s, sa, w[0]), next(t[1], u, sb, w[1])];
        w = w.map(|x| 0.5 * x);
        if taken(c, near)
            && let (Some(a), Some(b)) = (
                graph(c[0], near[0], (s, sa), along),
                graph(c[1], near[1], (u, sb), along),
            )
            && last_common(&a, &b, along).is_some_and(|far| far <= coin)
        {
            return Some(SharedEnd { at: (s, u), near });
        }
    }
    None
}

/// The height over the tangent and the slope of the graph of `cells`, `rise` high and `slope`
/// steep at its start, at any place `d` on from there: `h + s d + k d^2 / 2` and `s + k d`, `k`
/// its bend over every cell that `d` reaches. `None` where the graph may end before.
fn carried(cells: &[Bent], (rise, slope): (Ivl, Ivl), d: Ivl) -> Option<(Ivl, Ivl)> {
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
    let turned = slope * d + (bend * d.square()).times_point(0.5);
    Some((rise + turned, slope + bend * d))
}

/// No less than how far from their shared end two graphs over `along` may have a point in common
/// ([`bends_apart`]); `None` where their bends are not proved to differ to one side.
fn last_common(
    (pa, ma, a): &(Point2<Ivl>, Ivl, Vec<Bent>),
    (pb, mb, b): &(Point2<Ivl>, Ivl, Vec<Bent>),
    [dx, dy]: [f64; 2],
) -> Option<f64> {
    let (ox, oy) = (pb.x - pa.x, pb.y - pa.y);
    // the second starts so far along the tangent from the first, and so high over it
    let shift = ox.times_point(dx) + oy.times_point(dy);
    let rise = oy.times_point(dx) - ox.times_point(dy);
    // over the places both have, and so from the later start on
    let turn = (a.iter())
        .flat_map(|p| b.iter().map(move |q| (p, q, q.x + shift)))
        .filter(|(p, _, x)| p.x.lo <= x.hi && x.lo <= p.x.hi)
        .map(|(p, q, _)| q.bend - p.bend)
        .reduce(Ivl::hull)?;
    let side = if turn.lo > 0.0 {
        1.0
    } else if turn.hi < 0.0 {
        -1.0
    } else {
        return None;
    };
    // each read at the later start, however the two starts lie
    let on = |x: Ivl| Ivl::new(x.lo.max(0.0), x.hi.max(0.0));
    let (ya, sa) = carried(a, (Ivl::from(0.0), *ma), on(shift))?;
    let (yb, sb) = carried(b, (rise, *mb), on(-shift))?;
    let g = (yb - ya).times_point(side).lo;
    let s = (sb - sa).times_point(side).lo;
    let c = turn.mig();
    let x = if g >= 0.0 && s >= 0.0 {
        0.0
    } else {
        let under = Ivl::from(s).square() - Ivl::from(2.0) * Ivl::from(c) * Ivl::from(g);
        if under.hi < 0.0 {
            0.0
        } else {
            (under.hi.sqrt() - s + 8.0 * f64::EPSILON * s.abs()) / c
        }
    };
    let (long, bent) = a.iter().fold((0.0_f64, 0.0_f64), |(l, k), p| {
        (l.max(p.x.mag()), k.max(p.bend.mag()))
    });
    let steep = ma.mag() + long * bent;
    let far = (x.max(0.0) + shift.mag()) * (1.0 + steep) * (1.0 + 1e-9);
    far.is_finite().then_some(far)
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
    let hold = |x: f64, r: [f64; 2], w: Extent1d| x.clamp(r[0].max(w.min()), r[1].min(w.max()));
    let (mut s, mut u) = (0.5 * (sa[0] + sa[1]), 0.5 * (sb[0] + sb[1]));
    for _ in 0..STEPS {
        let (ja, jb) = (
            a.jet::<1>(s, Approach::Above),
            b.jet::<1>(u, Approach::Above),
        );
        let (r, da, db) = (ja.point - jb.point, ja.d[0], jb.d[0]);
        // [da, -db] (ds, du) = -r
        let det = -da.x * db.y + da.y * db.x;
        if det == 0.0 || !det.is_finite() {
            return None;
        }
        let ds = (-r.x * -db.y - -db.x * -r.y) / det;
        let du = (da.x * -r.y - da.y * -r.x) / det;
        let (ns, nu) = (hold(s + ds, sa, whole[0]), hold(u + du, sb, whole[1]));
        let done =
            (ns - s).abs() <= 1e-15 * (1.0 + s.abs()) && (nu - u).abs() <= 1e-15 * (1.0 + u.abs());
        (s, u) = (ns, nu);
        if done {
            break;
        }
    }
    Some((s, u))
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
fn merged(body: &Brep, view: Face<'_>, marks: &[Mark]) -> Vec<Point> {
    let ops = crate::geom::Operands { a: body, b: body };
    let mut verts: Vec<VertexId> = view
        .loops()
        .flat_map(|lp| lp.uses().flat_map(|u| u.edge().ends()))
        .collect();
    verts.sort_unstable();
    verts.dedup();
    let mut out = Vec::with_capacity(marks.len());
    for m in marks {
        let near = verts.iter().copied().find_map(|v| {
            let vv = body.vertex(v)?;
            let c = ops.coincidence(recorded(vv.record().accuracy.as_deref()), None);
            (vv.point().distance(m.at) <= c).then_some((v, vv.point()))
        });
        if let Some((v, vp)) = near {
            out.push(Point {
                at: vp,
                anchor: Some((crate::geom::Side::A, v)),
                gap: 0.0,
                on: [vec![On::Vertex(v)], Vec::new()],
                tangent: false,
                banded: false,
                crossed: 0.0,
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
        });
    }
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::PI;
    use std::sync::Arc;

    use scx_curve::Line2;
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};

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
}
