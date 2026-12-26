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
//!    A curve that ends on another it runs along there (a
//!    round's section, tangent to the rim its rail leaves by, `PF7501`) meets it at that end
//!    alone where their curvatures are proved to part them (`touch`).
//!    A curve whose end lies on a line inside its span and leaves it along it, to one side,
//!    meets it at that end alone as far as it is proved to move off it (`touching_end`, `PF9048`).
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
use scx_curve::{Curve, Curve2, Line2};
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
    } else if slack.is_some()
        && let Some(touch) = touching_end(c, t, surface, coin)
    {
        // an end of one that lies on the other, a line, inside its span and leaves it along it to
        // one side: their one meet over the stretch that is proved on; the rest is searched
        found.push(touch.at);
        stack.clear();
        let [na, nb] = touch.near;
        if let Some(far) = far_of(whole.0, na) {
            stack.push((far, whole.1, 0));
        }
        if let Some(far) = far_of(whole.1, nb) {
            stack.push((na, far, 0));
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
            let SharedEnd { at, near } = touching(a, line, [t[1], t[0]], surface, coin)?;
            Some(SharedEnd {
                at: (at.1, at.0),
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
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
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

    /// The chart `(u, v)` to `(fast u, slow v, 0)`, over `u` in `[-1, 1]` and `slow v` in it.
    fn chart(fast: f64, slow: f64) -> Surface {
        let knots = |x: f64| KnotVector::new(1, vec![-x, -x, x, x]).unwrap();
        let net = [[-1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [1.0, 1.0]]
            .map(|[u, v]| [fast * u, v, 0.0])
            .to_vec();
        let net = scx_nurbs_surface::Net::new(2, 2, net).unwrap();
        let made = scx_nurbs_surface::NurbsSurface::new(knots(1.0), knots(1.0 / slow), net, None);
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
        let made = scx_nurbs_surface::NurbsSurface::new(ku, kv, net, None);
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
}
