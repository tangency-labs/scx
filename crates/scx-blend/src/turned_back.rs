// Written for solidcorex. Apache-2.0.
//! A corner round's rail that ends past its side edge's far end (the pin's
//! `rail_passes_side_edge_end`, `fillet_corner/topology/nx1_end.rs`, solidcraft#15767; with
//! its `leaves_off_e`, `edge_clear_of_segment`, `Cylinder::holds_segment` and
//! `cylinder_of`).
//!
//! At a corner `v` where a round ends on its end face `P`, the rail on support `S` meets `P`
//! where it crosses `S`'s edge `E` (between `S` and `P`, from `v` to its far vertex `W`). Where
//! the round is wide enough the rail crosses `E`'s line past `W`, at `R`; and where `P`'s
//! boundary stops at `W` (the edges `N` at `W` between `P` and another face turn off `E`:
//! a foot round's contact circle turning back on `P`, or a boss's bottom edge square to `E`),
//! `P` does not reach `R`. `R` then lies in a lobe of `S` past `W` (under the foot round), and
//! the round's end is still `P`'s plane: the round is cut by `P`'s surface from the other
//! rail's end to `R`, `E` goes (`P` lies on both its sides once the round is in), and a new
//! edge from `R` to `W` along `E`'s line bounds `S`'s lobe and `P` (a cap edge). Before this
//! the end was read as the rail running past its end face onto the face beyond (the cut
//! crossing the foot round): a sound solid, its volume wrong.
//!
//! **Decided from geometry, in closed form.** It holds where all of these do (the pin's
//! conditions, in its order):
//! - the round is of one size (a constant ball, chord width or chamfer offsets) between two
//!   planes along a straight edge, or a plane and the cylinder its other rail rolled onto, and
//!   `E` is a line: the rail is then a line, and `R` is its
//!   crossing with `E`'s line, the two lines' nearest points, which must meet within the
//!   body's tolerance;
//! - `R` lies past `W` along `E` by more than the tolerance;
//! - at `W`, at least one open edge `N` between `P` and a face other than `S` leaves, and
//!   every such `N` leaves more than 45 degrees from running on along `E` ([`leaves_off_e`]);
//! - `P` is a plane, or a cylinder holding `E`'s line from `W` to `R`
//!   ([`Cylinder::holds_segment`]);
//! - `R` lies inside `S`, away from its boundary, and no boundary edge of `S` crosses the
//!   open segment from `W` to `R` ([`edge_clear_of_segment`]).
//!
//! **The clearance, for every curve.** The pin proves a boundary edge clear of the segment
//! from a line's ends or a B-spline's control points (its other kinds unproved). Here a
//! line is read the same way, and every other kind by the curve's interval enclosures over
//! pieces of its interval, halved where they do not decide: a piece wholly before `W`,
//! past `R`, or to one side of the segment's line by more than the tolerance is clear; a
//! piece of an edge ending at `W` inside that neighbourhood must lie on one side of the line,
//! within the rounding, bounded by its second-order Taylor form from its start (an edge
//! tangent to `E` at `W`, as a foot round's edge on `S` is, leaves the line only to second
//! order there).
//!
//! **Cost.** Only an end of a corner whose round ends on its end face, of one size between
//! planes along a line, reads it: a few closed forms, one point's classification in `S`, and
//! `S`'s edges' enclosures.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, SurfaceError};

use crate::Run;
use crate::flat::Halt;

/// A rail that ends past its side edge's far end (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct TurnedBack {
    /// The rail, 0 or 1.
    pub(crate) rail: usize,
    /// `E`, the rail's support's edge on the end face, which goes.
    pub(crate) side: EdgeId,
    /// `W`, `E`'s far vertex, which stays.
    pub(crate) far: VertexId,
    /// `S`, the rail's support.
    pub(crate) support: FaceId,
    /// `P`, the end face.
    pub(crate) end_face: FaceId,
    /// The rail's (the spine's) parameter at `R`.
    pub(crate) t: f64,
    /// `R`, the rail's end.
    pub(crate) point: Point3,
    /// For a rail rolled onto the face beyond its support ([`rolled_turned_back`]): `N`, the
    /// edge between that face and `P` that turns back at `W`, whose curve continued back past
    /// `W` the end runs along to `R` (the roll re-ends `N` there). `None` for a rail that did
    /// not roll, whose cap edge runs along `E`'s line.
    pub(crate) along: Option<EdgeId>,
}

/// The planes of `run`'s supports and of `end_face`, each with the proved bound on its face's
/// distance from it: a plane as it is, or a net proved within the approximation tolerance of one
/// over the face ([`crate::flat::plane_bound`]), as the pin's `is_planar` reads it (row
/// `PF7332`). A face that is neither is left out. Nothing is put on a plane: the faces keep
/// their nets.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
// perf: PF7332: at each end on one end face, one recognition per net among the three faces
pub(crate) fn planes_at(
    body: &Brep,
    run: &Run,
    end_face: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, (Plane, Length)>, Halt> {
    let mut planes = BTreeMap::new();
    let Some(acc) = Accuracy::new(Length::from_mm(tol)) else {
        return Ok(planes);
    };
    for f in run.faces().into_iter().chain([end_face]) {
        if let Some(p) = crate::flat::plane_bound(body, f, acc, budget, stop)? {
            planes.insert(f, p);
        }
    }
    Ok(planes)
}

/// The rail of `run` that ends past its side edge's far end at corner `v`, whose end face
/// is `end_face` and whose other edges are `others` (module docs), within `tol` or the
/// body's resolution, the larger; `None` where neither does. `planes` are the planes the faces
/// are ([`planes_at`]).
pub(crate) fn turned_back(
    body: &Brep,
    run: &Run,
    v: VertexId,
    end_face: FaceId,
    others: &[EdgeId],
    planes: &BTreeMap<FaceId, (Plane, Length)>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TurnedBack>, Halt> {
    let plane = |f: FaceId| planes.get(&f).map(|(p, _)| *p);
    // the body's tolerance, as the pin's: a cap edge no longer than it is no edge (a rail
    // ending within it of W ends on E as before)
    let tol = tol.max(body.resolution().zone().mm());
    let blend = run.blend();
    if matches!(blend.size(), scx_surface::blend::Size::Law(_))
        || !matches!(blend.spine().single(), Some(Curve::Line(_)))
        || !run
            .faces()
            .iter()
            .all(|&f| plane(f).is_some() || rolls_on_cylinder(body, f))
    {
        return Ok(None);
    }
    for k in 0..2 {
        for &e in others {
            let Some(at) = at_rail(body, run, v, k, e, end_face, &plane, tol) else {
                continue;
            };
            if ends_inside(body, &at, budget, stop)? {
                return Ok(Some(at.0));
            }
        }
    }
    Ok(None)
}

/// Whether `f` is a cylinder, the face a rail beside a plane rolled onto over a smooth edge (the
/// first round of a corner, solidcore's `contact_beside_rolled_rail`, #38653). The run's own spine
/// and rails are of the ball between the plane and this face: a spine that is one line runs along
/// it, and the other rail's line is the contact there, which solidcore finds again from the two
/// offset profiles.
fn rolls_on_cylinder(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_)))
}

/// The sine of the kernel's angle tolerance (the pin's `ANG_TOL_DEG`, 0.5 degrees), within
/// which the end face runs on into the face beyond ([`end_face_runs_on`]).
pub(crate) const RUN_ON_SIN: f64 = 0.008_726_535_498_373_935;

/// Row `PF1863` (the pin's `side_edgeuse_across_end_face_run_on`, `blend_corner/end.rs`, and
/// its `end_face_run_on_rail_face`, `fillet_geom/p2.rs`, #23834): whether the end face `P` of
/// a turned-back end `tb` runs on tangentially past `W` into a face `H`, so that a convex blend
/// does not turn back there. At `W` stand exactly three edges: `E`, `N` between the rail's
/// support `S` and `H`, and `T` between `P` and `H`. `S` meets `H` at a sharp `N` (by the pin's
/// fillet tangency; where `N` is tangent the rail rolls over it, which is not this end), and `P`
/// runs on into `H` across `T` within the kernel's angle tolerance. `P` and `H` are then one
/// smooth surface there: a convex blend takes material off up to it, so its rail ends on `N`
/// (the plan's leave onto `H`) and the blend is cut by `H` and `P` in turn ([`crate::corner::end_chain`]).
/// A concave blend adds material only up to `P`'s plane, which `H` does not bound: `false` there
/// (`convex` unset), the pin's condition.
///
/// Row `PF7133`: a chamfer runs on as a round does, where the pin's rule here is for rounds
/// only. solidcore-ops builds the chamfer of #23834's rib run on too, but leaves a column's
/// standing above the round its side runs down to, or refuses it (docs/12
/// `chamfer-stops-above-the-face-its-end-runs-on-into`).
///
/// A face whose foot at `W` is refused is read as not tangent, the pin's
/// `check_tangential_edgeuse_at_vertex` failing to `FALSE` (RD18, [`crate::corner::tangent_at`]):
/// the answer then owes [`scx_num::cert::Owed::PinRetry`].
///
/// # Errors
///
/// [`crate::TraceError::Exhausted`] or [`crate::TraceError::Stopped`] where a tangency read runs
/// out or is stopped.
pub(crate) fn end_face_runs_on(
    body: &Brep,
    tb: &TurnedBack,
    convex: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<crate::retried::Retried<bool>, crate::TraceError> {
    use crate::retried::Retried;
    let no = Ok(Retried::clean(false));
    if !convex || tb.along.is_some() {
        return no;
    }
    let Some(w) = body.vertex(tb.far) else {
        return no;
    };
    let edges: Vec<EdgeId> = w.edges().map(scx_brep::Edge::id).collect();
    if edges.len() != 3 {
        return no;
    }
    let (s, p) = (tb.support, tb.end_face);
    let (mut on_s, mut on_p) = (None, None);
    for &x in &edges {
        if x == tb.side {
            continue;
        }
        let Some(edge) = body.edge(x) else {
            return no;
        };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let [a, b] = faces.as_slice() else {
            return no;
        };
        let other = |of: FaceId| match (*a == of, *b == of) {
            (true, false) => Some(*b),
            (false, true) => Some(*a),
            _ => None,
        };
        if let Some(h) = other(s).filter(|&h| h != p) {
            on_s = Some((x, h, edge.start().id() == edge.end().id()));
        } else if let Some(h) = other(p).filter(|&h| h != s) {
            on_p = Some((x, h));
        }
    }
    let (Some((n, h, n_closed)), Some((t, h_p))) = (on_s, on_p) else {
        return no;
    };
    if h != h_p || n_closed {
        return no;
    }
    let sharp = crate::corner::tangent_at(body, n, tb.far, budget, stop)?;
    if sharp.value {
        return Ok(Retried {
            value: false,
            retried: sharp.retried,
        });
    }
    let smooth = crate::corner::tangent_within(body, t, tb.far, RUN_ON_SIN, budget, stop)?;
    Ok(Retried {
        value: smooth.value,
        retried: sharp.retried.or(smooth.retried),
    })
}

/// [`turned_back`] for rail `k` and side edge `e`.
#[allow(clippy::too_many_arguments)]
fn at_rail(
    body: &Brep,
    run: &Run,
    v: VertexId,
    k: usize,
    e: EdgeId,
    p_face: FaceId,
    plane: &impl Fn(FaceId) -> Option<Plane>,
    tol: f64,
) -> Option<(TurnedBack, SegmentFrame)> {
    let s_face = *run.faces().get(k)?;
    let support = run.blend().supports().get(k)?;
    // E: a line from v to W, between S and P
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    crate::flat::line_of(curve, *interval, tol)?;
    let far = match (edge.start().id(), edge.end().id()) {
        (a, b) if a == v && b != v => b,
        (a, b) if b == v && a != v => a,
        _ => return None,
    };
    let mut faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    faces.sort_unstable();
    faces.dedup();
    if faces.len() != 2 || !faces.contains(&s_face) || !faces.contains(&p_face) {
        return None;
    }
    let p = body.face(p_face)?;
    let s_plane = plane(s_face)?;
    let p_cylinder = match plane(p_face) {
        Some(_) => None,
        None => Some(cylinder_of(p.surface())?),
    };
    // the rail, a line in the spine's parameter: o + t d
    let [lo, hi] = *run.rails().get(k)?;
    let over = scx_num::extent1d::Extent1d::new(lo.min(hi), lo.max(hi))?;
    let Curve::Line(rail) = crate::geom::analytic_rail(run, support, over, tol)? else {
        return None;
    };
    let (o, d) = (rail.origin(), rail.direction());
    let origin = body.vertex(v)?.point();
    let w = body.vertex(far)?.point();
    let u = *(w - origin).normalized()?;
    // R: the rail's crossing with E's line, origin + l u, the lines' nearest points
    let (a, b) = (d.dot(u), o - origin);
    let dd = d.dot(d);
    let det = dd - a * a;
    // a NaN fails each of these comparisons, and the end is not read
    (det > DIR_TOL * dd).then_some(())?;
    let t = (a * b.dot(u) - b.dot(d)) / det;
    let l = b.dot(u) + t * a;
    let r = origin + u * l;
    let miss = (o + d * t - r).length();
    (miss <= tol).then_some(())?;
    let past = l - (w - origin).dot(u);
    (past > tol).then_some(())?;
    // a cylindrical P holds E's line from W to R
    if let Some(c) = p_cylinder
        && !c.holds_segment(w, r, tol)
    {
        return None;
    }
    // N at W: between P and a face other than S, one at least, none running on along E
    if !stops_at(body, e, far, (s_face, p_face), u)? {
        return None;
    }
    // the cap edge from R to W on S: no boundary edge of S crosses it
    let across = *s_plane.frame().z().cross(u).normalized()?;
    let frame = SegmentFrame {
        w,
        along: u,
        across,
        length: (r - w).dot(u),
        tol,
    };
    let tb = TurnedBack {
        rail: k,
        side: e,
        far,
        support: s_face,
        end_face: p_face,
        t,
        point: r,
        along: None,
    };
    Some((tb, frame))
}

/// Whether the end [`at_rail`] read lies inside its support, away from the boundary, and no
/// boundary edge of the support crosses the cap edge. A net's foot is a search, so it is charged
/// to `budget`; a foot not found is not inside.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
fn ends_inside(
    body: &Brep,
    (tb, frame): &(TurnedBack, SegmentFrame),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some(s) = body.face(tb.support) else {
        return Ok(false);
    };
    let foot = match s
        .surface()
        .invert(tb.point, None, s.uv_box().as_ref(), budget, stop)
    {
        Ok(foot) => foot,
        Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(false),
    };
    if s.contains_uv(foot.foot().at) != Some(UvSide::Inside) {
        return Ok(false);
    }
    let mut edges: Vec<EdgeId> = s
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|x| x.edge().id())
        .collect();
    edges.sort_unstable();
    edges.dedup();
    Ok(edges
        .iter()
        .all(|&x| edge_clear_of_segment(body, x, tb.far, frame)))
}

/// A rolled rail's end inside the face it rolled onto (the pin's `rolled_rail_turns_back`,
/// `fillet_corner/topology/nx1_end.rs`, solidcraft#15767 case 1): the side edge `E` at the
/// corner `v` between the face `S` the rail rolled off and the end face `P`, its far vertex
/// `W` on the smooth edge `T` it rolled over, and `N`, the edge at `W` between the face `X`
/// it rolled onto and `P`, which turns back along `E` there ([`turns_back`]): a boss standing
/// taller than the end face, whose foot runs round the boss away from the rail. `P`'s surface
/// meets `X` along `N`'s curve continued back past `W`, and the rail ends where it crosses
/// `P`'s surface, inside `X`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RolledBack {
    /// `E`, which goes with the face rolled off.
    pub(crate) side: EdgeId,
    /// `W`, `E`'s far vertex, an end of `T`.
    pub(crate) far: VertexId,
    /// `N`, which turns back at `W`.
    pub(crate) along: EdgeId,
    /// `X`, the face rolled onto.
    pub(crate) onto: FaceId,
    /// `P`, the end face.
    pub(crate) end_face: FaceId,
}

/// [`RolledBack`] for the rail of the asked edge `edge` rolled onto `onto` at the edge's end
/// `v` (`rolled`, the plan's [`crate::tangent_roll::RolledOver`]); `None` where no side of
/// `edge` rolled onto `onto`, or the topology at `v` and `W` is not the turned-back one. The
/// pin's order: `E` the open edge at `v` between the face rolled off and another face `P`
/// (not the face rolled onto), `T` (smooth, the plan's roll-over) ending at `E`'s far vertex
/// `W`, and the first open edge `N` at `W` between the face rolled onto and `P` whose tangent
/// leaving `W` turns back along `E`'s arriving there.
pub(crate) fn rolled_turns_back(
    body: &Brep,
    rolled: &[crate::tangent_roll::RolledOver],
    edge: EdgeId,
    onto: FaceId,
    v: VertexId,
) -> Option<RolledBack> {
    let r = rolled.iter().find(|r| r.edge == edge && r.onto == onto)?;
    let faces_of = |x: EdgeId| -> Vec<FaceId> {
        let mut fs: Vec<FaceId> = body
            .edge(x)
            .map_or_default(|e| e.fins().map(|f| f.face).collect());
        fs.sort_unstable();
        fs.dedup();
        fs
    };
    let far_edge = body.edge(r.far)?;
    let t_ends = [far_edge.start().id(), far_edge.end().id()];
    body.vertex(v)?.edges().find_map(|e| {
        let (a, b) = (e.start().id(), e.end().id());
        let far = match (a, b) {
            (a, b) if a == v && b != v => b,
            (a, b) if b == v && a != v => a,
            _ => return None,
        };
        let fs = faces_of(e.id());
        let [f0, f1] = fs[..] else {
            return None;
        };
        let p = match (f0 == r.off, f1 == r.off) {
            (true, false) => f1,
            (false, true) => f0,
            _ => return None,
        };
        if p == onto || !t_ends.contains(&far) {
            return None;
        }
        // E's tangent arriving at W
        let te = -crate::runout::leaving(body, e.id(), far)?;
        body.vertex(far)?.edges().find_map(|n| {
            if n.id() == e.id() || n.start().id() == n.end().id() {
                return None;
            }
            let nf = faces_of(n.id());
            if !(nf.contains(&onto) && nf.contains(&p)) {
                return None;
            }
            let tn = crate::runout::leaving(body, n.id(), far)?;
            turns_back(te, tn).then_some(RolledBack {
                side: e.id(),
                far,
                along: n.id(),
                onto,
                end_face: p,
            })
        })
    })
}

/// [`rolled_turns_back`] with the rail's end: where rail `k` of `run` first crosses the end
/// face's surface (continued past the face) between `from` and `to` of its run, the rail's
/// crossing with `P`'s extended surface (the pin's `RailXExtendedEdgeuse` end); `None` where
/// the topology is not the turned-back one or the rail does not cross it there.
#[allow(clippy::too_many_arguments)]
pub(crate) fn rolled_turned_back(
    body: &Brep,
    rolled: &[crate::tangent_roll::RolledOver],
    run: &Run,
    k: usize,
    v: VertexId,
    [from, to]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TurnedBack>, crate::runout::Missed> {
    let Some(onto) = run.faces().get(k).copied() else {
        return Ok(None);
    };
    let Some(rb) = rolled_turns_back(body, rolled, run.at_vertex(body, v), onto, v) else {
        return Ok(None);
    };
    let Some(t) =
        crate::runout::end_surface_crossing(run, k, body, rb.end_face, [from, to], budget, stop)?
    else {
        return Ok(None);
    };
    let Some(s) = run.blend().supports().get(k) else {
        return Ok(None);
    };
    let point = s.surface().point(s.rail().point(t));
    Ok(Some(TurnedBack {
        rail: k,
        side: rb.side,
        far: rb.far,
        support: rb.onto,
        end_face: rb.end_face,
        t,
        point,
        along: Some(rb.along),
    }))
}

/// The sine squared below which the rail and the side edge count as parallel (no crossing),
/// as the pin's.
const DIR_TOL: f64 = 1.0e-9;

/// Whether `N`'s tangent `tn` leaving `W` turns back along `E`'s tangent `te` arriving there:
/// within 45 degrees of antiparallel, `te . tn <= -cos 45° |te| |tn|` and negative (the pin's
/// `turns_back`, #16354). 45 degrees lies midway between antiparallel and square: every
/// tangent `T` counted smooth to the pin's tangency keeps `N` within it where
/// `sin phi >= tan delta sqrt(1 + cos^2 phi)` (`phi` the angle between `S` and `P`, `delta`
/// `T`'s crease). A zero vector, and NaN, do not turn back: the comparisons fail.
pub(crate) fn turns_back(te: Vec3, tn: Vec3) -> bool {
    let d = te.dot(tn);
    d < 0.0 && d <= -(OFF_E_COS * te.length() * tn.length())
}

/// The cosine of 45 degrees, the margin between an `N` that runs on along `E` and one that
/// does not ([`leaves_off_e`]), and between one that turns back and one that does not
/// ([`turns_back`]).
const OFF_E_COS: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// Whether `N`'s tangent `tn` leaving `W` does not run on along `E`'s tangent `te` arriving
/// there: more than 45 degrees from parallel, `te . tn < cos 45° |te| |tn|` (turned back,
/// square to `E`, or between; the pin's `leaves_off_e`). A zero vector, and NaN, do not
/// leave off `E`: the comparison fails.
pub(crate) fn leaves_off_e(te: Vec3, tn: Vec3) -> bool {
    te.dot(tn) < OFF_E_COS * te.length() * tn.length()
}

/// Whether end face `p_face` stops at `far`, the far vertex of its side edge `e` with support
/// `s_face`, which arrives there along `u`: an open edge at `far` between `p_face` and a face
/// other than `s_face` leaves, and each such edge leaves off `e` ([`leaves_off_e`]). `None`
/// where `far` is no vertex of `body`.
pub(crate) fn stops_at(
    body: &Brep,
    e: EdgeId,
    far: VertexId,
    (s_face, p_face): (FaceId, FaceId),
    u: Vec3,
) -> Option<bool> {
    let mut stops = false;
    for n in body.vertex(far)?.edges() {
        if n.id() == e || n.start().id() == n.end().id() {
            continue;
        }
        let on_p = n.fins().any(|f| f.face == p_face);
        let on_s = n.fins().any(|f| f.face == s_face);
        if !on_p || on_s {
            continue;
        }
        let Some(tn) = crate::runout::leaving(body, n.id(), far) else {
            continue;
        };
        if !leaves_off_e(u, tn) {
            return Some(false);
        }
        stops = true;
    }
    Some(stops)
}

/// A cylinder's axis, through `origin` along the unit `axis`, and its `radius`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Cylinder {
    origin: Point3,
    axis: Vec3,
    radius: f64,
}

impl Cylinder {
    /// Whether every point of the segment from `a` to `b` lies on the cylinder within `tol`,
    /// in closed form (the pin's `Cylinder::holds_segment`): with `p` and `q` the parts of
    /// `a - origin` and `b - a` square to the axis, a point's distance from the axis is
    /// `|p + t q|` for `t` in `[0, 1]`, convex in `t`, so largest at an end and smallest at
    /// the segment's nearest point to the axis (`t = -p.q / q.q`, clamped). Those three
    /// distances must lie within `tol` of the radius, less the projections' rounding. NaN
    /// does not hold.
    pub(crate) fn holds_segment(&self, a: Point3, b: Point3, tol: f64) -> bool {
        let square = |v: Vec3| v - self.axis * v.dot(self.axis);
        let (p, q) = (square(a - self.origin), square(b - a));
        let qq = q.dot(q);
        let t = if qq > 0.0 {
            (-p.dot(q) / qq).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let size = (a - self.origin).length() + (b - a).length() + self.radius;
        let slack = tol - gamma(16) * size;
        p.length() - self.radius <= slack
            && (p + q).length() - self.radius <= slack
            && self.radius - (p + q * t).length() <= slack
    }
}

/// The cylinder `surface` is, unbounded along its axis (the pin's `cylinder_of`); `None` for
/// any other surface, or a radius that is not finite and positive.
pub(crate) fn cylinder_of(surface: &Surface) -> Option<Cylinder> {
    let Surface::Cylinder(c) = surface else {
        return None;
    };
    let radius = c.radius().mm();
    (radius.is_finite() && radius > 0.0).then(|| Cylinder {
        origin: c.frame().origin(),
        axis: *c.frame().z(),
        radius,
    })
}

/// The open segment from `W` to `R` on `S`'s plane, in its own frame: `along` from `W`
/// towards `R`, `across` square to it in the plane, `length` its length, `tol` the body's
/// tolerance.
struct SegmentFrame {
    w: Point3,
    along: Vec3,
    across: Vec3,
    length: f64,
    tol: f64,
}

impl SegmentFrame {
    /// `p` in the frame: along and across the segment from `W`.
    fn coords(&self, p: Point3) -> (f64, f64) {
        let v = p - self.w;
        (v.dot(self.along), v.dot(self.across))
    }

    /// An enclosure of `p` in the frame.
    fn coords_ivl(&self, p: Point3<Ivl>) -> (Ivl, Ivl) {
        let c = Ivl::from;
        let v = [p.x - c(self.w.x), p.y - c(self.w.y), p.z - c(self.w.z)];
        let dot = |a: Vec3| v[0] * c(a.x) + v[1] * c(a.y) + v[2] * c(a.z);
        (dot(self.along), dot(self.across))
    }

    /// An enclosure of a vector in the frame's across coordinate.
    fn across_ivl(&self, d: Vec3<Ivl>) -> Ivl {
        let c = Ivl::from;
        d.x * c(self.across.x) + d.y * c(self.across.y) + d.z * c(self.across.z)
    }
}

/// The most pieces [`edge_clear_of_segment`] reads of one edge.
const MOST_PIECES: usize = 4096;

/// The most halvings of one piece.
const MOST_HALVINGS: u32 = 52;

/// Whether the boundary edge `x` of `S` is proved not to cross the open segment of `frame`
/// (from `W`, the vertex `far`, to `R`; the pin's `edge_clear_of_segment`), with `err` the
/// rounding of the frame's coordinates:
/// - an edge with no end at `W` keeps clear by more than the tolerance plus `err`: a line's
///   two ends both before `W`, both past `R`, or both on one side of the segment's line by
///   that; another curve's pieces each so (module docs);
/// - a line from `W` is clear unless it runs along the segment's line toward `R` (its far
///   end within the tolerance of the line, ahead of `W`: it lies on the segment);
/// - another curve from `W` lies, where it is near the segment, on one side of its line
///   within `err` of its own start's side: it never reaches the other side, so it does not
///   cross the segment. Touching is not crossing.
///
/// An edge not proved (a collapsed one, or pieces past [`MOST_PIECES`]) is not clear.
fn edge_clear_of_segment(body: &Brep, x: EdgeId, far: VertexId, frame: &SegmentFrame) -> bool {
    let Some(edge) = body.edge(x) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    let ends = [edge.start().id(), edge.end().id()];
    let at_w = ends.contains(&far);
    let (lo, hi) = (interval.min(), interval.max());
    let (p0, p1) = (curve.point(lo), curve.point(hi));
    let size = [p0, p1, frame.w]
        .iter()
        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
        .fold(frame.length.abs(), f64::max);
    let err = gamma(16) * size;
    if !err.is_finite() {
        return false;
    }
    let clear = frame.tol + err;
    if let Curve::Line(_) = curve {
        let coords = [frame.coords(p0), frame.coords(p1)];
        if at_w {
            // the line's end away from W
            let away = if (p0 - frame.w).length() > (p1 - frame.w).length() {
                coords[0]
            } else {
                coords[1]
            };
            let (a, h) = away;
            return a.is_finite() && h.is_finite() && !(h.abs() <= clear && a > 0.0);
        }
        let all = |f: &dyn Fn(f64, f64) -> bool| coords.iter().all(|&(a, h)| f(a, h));
        return all(&|a, _| a < -clear)
            || all(&|a, _| a > frame.length + clear)
            || all(&|_, h| h > clear)
            || all(&|_, h| h < -clear);
    }
    // the curve's start at W, where it is one: a piece near the segment is read from it
    let from_w = ends[1] == far && ends[0] != far;
    let mut above = at_w;
    let mut below = at_w;
    let mut start_h = 0.0_f64;
    if at_w {
        let at = if from_w { hi } else { lo };
        start_h = frame.coords(curve.point(at)).1;
        if !start_h.is_finite() {
            return false;
        }
    }
    let mut stack = vec![(lo, hi, 0_u32)];
    let mut read = 0_usize;
    while let Some((a, b, halvings)) = stack.pop() {
        read += 1;
        if read > MOST_PIECES {
            return false;
        }
        let (pa, ph) = frame.coords_ivl(curve.enclose_over(a, b));
        let away =
            pa.hi < -clear || pa.lo > frame.length + clear || ph.lo > clear || ph.hi < -clear;
        if away {
            continue;
        }
        if at_w {
            // one side of the line, from the piece's end nearer W to second order
            let (t0, span) = if from_w {
                (b, Ivl::new(a - b, 0.0))
            } else {
                (a, Ivl::new(0.0, b - a))
            };
            let at0 = curve.enclose_derivs_over::<1>(Ivl::from(t0));
            let over = curve.enclose_derivs_over::<2>(Ivl::new(a, b));
            let (_, h0) = frame.coords_ivl(at0.point);
            let h1 = frame.across_ivl(at0.d[0]);
            let h2 = frame.across_ivl(over.d[1]);
            let h = h0 + h1 * span + Ivl::new(0.5, 0.5) * h2 * (span * span);
            let floor = start_h.min(0.0) - err;
            let ceiling = start_h.max(0.0) + err;
            let up = ph.lo >= floor || h.lo >= floor;
            let down = ph.hi <= ceiling || h.hi <= ceiling;
            if up || down {
                above &= up;
                below &= down;
                if above || below {
                    continue;
                }
                return false;
            }
        }
        if halvings >= MOST_HALVINGS {
            return false;
        }
        let m = 0.5 * (a + b);
        if !(a < m && m < b) {
            return false;
        }
        stack.push((a, m, halvings + 1));
        stack.push((m, b, halvings + 1));
    }
    !at_w || above || below
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    /// The pin's `leaving_off_e_needs_to_be_farther_than_45_degrees_from_running_on`.
    #[test]
    fn leaving_off_e_needs_to_be_farther_than_45_degrees_from_running_on() {
        let te = Vec3::new(1.0, 0.0, 0.0);
        let at = |deg: f64| {
            let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
            Vec3::new(c, s, 0.0)
        };
        assert!(!leaves_off_e(te, at(0.0)));
        assert!(!leaves_off_e(te, at(44.0)));
        assert!(leaves_off_e(te, at(46.0)));
        assert!(leaves_off_e(te, at(90.0)));
        assert!(leaves_off_e(te, at(180.0)));
        assert!(!leaves_off_e(te, Vec3::new(0.0, 0.0, 0.0)));
        assert!(!leaves_off_e(te, Vec3::new(f64::NAN, 0.0, 0.0)));
    }

    /// The pin's `turning_back_needs_to_be_nearer_antiparallel_than_square` (#16354): within
    /// 45 degrees of `E`'s tangent reversed, and nothing short of it; a tangent merely past
    /// square (the old test's negative dot product) is not turned back, nor zero or NaN.
    #[test]
    fn turning_back_needs_to_be_nearer_antiparallel_than_square() {
        let te = Vec3::new(2.0, 0.0, 0.0);
        let at = |deg: f64| {
            let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
            Vec3::new(-3.0 * c, 3.0 * s, 0.0)
        };
        assert!(turns_back(te, at(0.0)));
        assert!(turns_back(te, at(44.9)));
        assert!(!turns_back(te, at(45.1)));
        assert!(te.dot(at(80.0)) < 0.0);
        assert!(!turns_back(te, at(80.0)));
        assert!(!turns_back(te, -at(0.0)));
        assert!(!turns_back(te, at(90.0)));
        assert!(!turns_back(te, Vec3::new(0.0, 0.0, 0.0)));
        assert!(!turns_back(Vec3::new(0.0, 0.0, 0.0), at(0.0)));
        let nan = Vec3::new(f64::NAN, f64::NAN, f64::NAN);
        assert!(!turns_back(te, nan));
        assert!(!turns_back(nan, at(0.0)));
    }

    /// `E` and `N` at a `T` tangent only within a tolerance (the pin's `tolerance_tangent`):
    /// `P` is z = 0, `S`'s normal at `phi` from `P`'s, `X`'s normal `delta` off `S`'s in the
    /// direction at `theta` from the one square to the `nP, nS` plane.
    fn tolerance_tangent(phi: f64, delta: f64, theta: f64) -> (Vec3, Vec3) {
        use scx_num::fmath::sin_cos;
        let ((sp, cp), (sd, cd), (st, ct)) = (sin_cos(phi), sin_cos(delta), sin_cos(theta));
        let n_p = Vec3::new(0.0, 0.0, 1.0);
        let n_s = Vec3::new(sp, 0.0, cp);
        let square = Vec3::new(0.0, 1.0, 0.0);
        let in_plane = Vec3::new(cp, 0.0, -sp);
        let off = square * ct + in_plane * st;
        let n_x = n_s * cd + off * sd;
        (n_p.cross(n_s), -n_p.cross(n_x))
    }

    /// `sin phi / (tan delta sqrt(1 + cos^2 phi))`: at least 1 where every offset direction
    /// keeps `N` within 45 degrees of antiparallel.
    fn margin(phi: f64, delta: f64) -> f64 {
        let (s, c) = scx_num::fmath::sin_cos(phi);
        s / (scx_num::fmath::tan(delta) * (1.0 + c * c).sqrt())
    }

    /// The pin's `a_t_tangent_only_within_tolerance_still_turns_back`: every tolerance-tangent
    /// `T` on the safe side of `sin phi >= tan delta sqrt(1 + cos^2 phi)` turns back in every
    /// offset direction, and the same geometry continuing (`N` reversed) does not; just inside
    /// the bound some direction does not.
    #[test]
    fn a_t_tangent_only_within_tolerance_still_turns_back() {
        let thetas = || (0..720).map(|i| f64::from(i) * core::f64::consts::TAU / 720.0);
        let (te, tn) = tolerance_tangent(20.0_f64.to_radians(), 0.02, 0.0);
        let off = scx_num::fmath::acos(-te.dot(tn) / (te.length() * tn.length()));
        assert!(off > 0.03 && (off - 0.0585).abs() < 1e-3, "{off}");
        assert!(turns_back(te, tn));
        assert!(!turns_back(te, -tn));
        for delta in [0.0, 1e-6, 0.01, 0.03, 0.1] {
            for phi_deg in [1.0_f64, 2.5, 5.0, 9.0, 20.0, 45.0, 90.0, 135.0, 175.0] {
                let phi = phi_deg.to_radians();
                if margin(phi, delta) < 1.001 {
                    continue;
                }
                for theta in thetas() {
                    let (te, tn) = tolerance_tangent(phi, delta, theta);
                    assert!(
                        turns_back(te, tn),
                        "delta {delta}, phi {phi_deg}, theta {theta}"
                    );
                    assert!(
                        !turns_back(te, -tn),
                        "delta {delta}, phi {phi_deg}, theta {theta}"
                    );
                }
            }
        }
        for delta in [0.03_f64, 0.1] {
            let bound = |m: f64| {
                let t = m * scx_num::fmath::tan(delta);
                let t2 = t * t;
                scx_num::fmath::asin((t2 * 2.0 / (1.0 + t2)).sqrt())
            };
            let outside = bound(1.001);
            assert!((margin(outside, delta) - 1.001).abs() < 1e-9);
            assert!(thetas().all(|theta| {
                let (te, tn) = tolerance_tangent(outside, delta, theta);
                turns_back(te, tn)
            }));
            let inside = bound(0.99);
            assert!(thetas().any(|theta| {
                let (te, tn) = tolerance_tangent(inside, delta, theta);
                !turns_back(te, tn)
            }));
        }
    }

    /// The pin's `a_cylinder_holds_a_segment_only_within_the_tolerance_all_along_it`: a
    /// ruling holds; a chord, whose middle dips inside, does not; a ruling off by more than
    /// the tolerance does not.
    #[test]
    fn a_cylinder_holds_a_segment_only_within_the_tolerance_all_along_it() {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap(),
        );
        let c = cylinder_of(&s).unwrap();
        let tol = 1e-6;
        let ruling = (Point3::new(2.0, 0.0, -3.0), Point3::new(2.0, 0.0, 5.0));
        assert!(c.holds_segment(ruling.0, ruling.1, tol));
        let chord = (Point3::new(2.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0));
        assert!(!c.holds_segment(chord.0, chord.1, tol));
        let off = (
            Point3::new(2.0 + 1e-5, 0.0, 0.0),
            Point3::new(2.0 + 1e-5, 0.0, 1.0),
        );
        assert!(!c.holds_segment(off.0, off.1, tol));
        let plane = Surface::Plane(Plane::new(frame));
        assert!(cylinder_of(&plane).is_none());
    }
}
