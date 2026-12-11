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
//!    the rest of their ranges is halved.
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
use scx_brep::{Brep, EdgeId, Face, UseGeom, UvSide, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{PcurveAim, PcurveFit, PcurveFitError, Surface, fit_pcurve};

use super::{Cut, CutRefusal, CutUnsupported, Imprinted, Piece, coincidence, imprint_kept};
use crate::contact::On;
use crate::error::{BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::recorded;
use crate::points::Point;

/// The most halvings of a pair of ranges before a singular pair is not answered.
const DEPTH: u32 = 40;

/// The most pairs of ranges one meeting of two curves looks at.
const PAIRS: usize = 20_000;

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
}

/// One use of the face's loops in uv: its pcurve over its edge's interval.
struct Rim {
    edge: EdgeId,
    pcurve: Curve2,
    t: Extent1d,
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
    let rims = rims(view);
    let cuts = read(view, curves, res, coin, &mut budget, stop)?;
    let slack = uv_slack(view, coin);
    let mut marks: Vec<Mark> = Vec::new();
    let mut on: Vec<Vec<(f64, usize)>> = vec![Vec::new(); cuts.len()];
    for (i, c) in cuts.iter().enumerate() {
        for r in &rims {
            let found = meets(
                [&c.pcurve, &r.pcurve],
                [c.span, r.t],
                surface,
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
            let found = meets(
                [&c.pcurve, &d.pcurve],
                [c.span, d.span],
                surface,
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
        let ms = on.get(i).cloned().unwrap_or_default();
        pieces(i, c, ms, view, surface, &mut marks, coin, &mut kept)?;
        if kept.len() == before {
            return Err(refuse(CutRefusal::Misses(i)));
        }
    }
    let points = merged(body, view, &marks);
    imprint_kept(body, face, (points, BTreeSet::new()), &kept, cx, budget)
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
            Err(PcurveFitError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
            Err(PcurveFitError::Stopped) => return Err(BooleanError::Cancelled),
            Err(PcurveFitError::ProceduralFace) => {
                return Err(unsupported(CutUnsupported::Surface(view.id())));
            }
            Err(_) => return Err(unsupported(CutUnsupported::Pcurve(i))),
        };
        out.push(Read {
            curve: c.curve.clone(),
            span,
            turn,
            closed,
            pcurve,
        });
    }
    Ok(out)
}

/// The uses of the face's loops with a pcurve (a pole's point use bounds nothing).
fn rims(view: Face<'_>) -> Vec<Rim> {
    let mut out = Vec::new();
    for lp in &view.record().loops {
        for u in &lp.uses {
            if let UseGeom::Pcurve { curve, interval } = &u.geom {
                out.push(Rim {
                    edge: u.edge,
                    pcurve: curve.clone(),
                    t: *interval,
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
    if let Some(end) = end_to_end(c, t, surface, coin) {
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
    let mut found: Vec<(f64, f64)> = Vec::new();
    let whole = ([t[0].min(), t[0].max()], [t[1].min(), t[1].max()]);
    let mut stack = vec![(whole.0, whole.1, 0_u32)];
    // two curves that share an end and leave it apart (a chain's joint): that end is their
    // one meet near it, and only the rest of the two ranges is searched
    if let Some(shared) = shared_end(c, t, surface, coin) {
        found.push(shared.at);
        stack.clear();
        let [na, nb] = shared.near;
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
/// `None` where no ends are shared or it never holds (the halving search then decides).
fn shared_end(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    surface: &Surface,
    coin: f64,
) -> Option<SharedEnd> {
    let ends = |t: Extent1d| [(t.min(), 1.0), (t.max(), -1.0)];
    let ((s, sa), (u, sb)) = ends(t[0])
        .into_iter()
        .flat_map(|p| ends(t[1]).map(|q| (p, q)))
        .find(|((s, _), (u, _))| {
            surface
                .point(c[0].point(*s))
                .distance(surface.point(c[1].point(*u)))
                <= coin
        })?;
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
    let na = near(c[0], ta, s, sa, 1.0)?;
    let nb = near(c[1], tb, u, sb, -1.0)?;
    Some(SharedEnd {
        at: (s, u),
        near: [na, nb],
    })
}

/// The one meet of two lines along one line that share an end and run opposite ways from
/// it, as an edge of the boundary that carries a curve on past the face does: the ends'
/// parameters. Away from the end they only come farther apart, so there is no other.
fn end_to_end(
    c: [&Curve2; 2],
    t: [Extent1d; 2],
    surface: &Surface,
    coin: f64,
) -> Option<(f64, f64)> {
    let [Curve2::Line(a), Curve2::Line(b)] = c else {
        return None;
    };
    let (da, db) = (a.direction(), b.direction());
    if (da.x * db.y - da.y * db.x).abs() > PARALLEL * da.length() * db.length() {
        return None;
    }
    // each end with the way its line runs from it into its span
    let ends = |t: Extent1d| [(t.min(), 1.0), (t.max(), -1.0)];
    ends(t[0])
        .into_iter()
        .flat_map(|p| ends(t[1]).map(|q| (p, q)))
        .find(|((s, sa), (u, sb))| {
            let (p, q) = (surface.point(c[0].point(*s)), surface.point(c[1].point(*u)));
            sa * sb * da.dot(db) < 0.0 && p.distance(q) <= coin
        })
        .map(|((s, _), (u, _))| (s, u))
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
        });
    }
    out
}
