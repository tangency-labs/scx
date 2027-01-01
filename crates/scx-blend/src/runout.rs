// Written for solidcorex. Apache-2.0.
//! A round that runs out on a smooth face at an end face (row `BL35`, research 80's
//! "BL35 as built").
//!
//! At an [`EndKind::RunsOut`](crate::EndKind::RunsOut) vertex `v` the trace of one rail (or
//! both) ran past the vertex to its reach without leaving its support: the support's edge
//! across the end of the round meets the rail exactly at (or within the tolerance of) the
//! vertex, so the leave search, which skips the vertex's own crossing, certified none. Where
//! the vertex is a plain end, its two other edges bounding the one end face `F` (each with
//! one support), the end is [`EndKind::OnEndFace`](crate::EndKind::OnEndFace)'s cut by `F`
//! after all: a rail that left onto `F` ends where it left, and a rail `k` that ran out ends
//! where it crosses its support's edge `e_k = S_k ∩ F`. That crossing is the root of the
//! signed side of the rail's foot `x_k(t)` from `e_k` on `S_k`,
//!
//! ```text
//! g(t) = (x_k(t) - q(t)) · (n_k(x_k(t)) × τ(q(t))),   q(t) the foot of x_k(t) on e_k,
//! ```
//!
//! bracketed by a scan from inside the run (as far before the vertex as the trace ran past
//! it) out to where the trace stopped, and bisected to the parameter's resolution. The root
//! is kept only where its point lies on `e_k` itself (within its interval) to the trace's
//! reach; a sign that never changes (an end face tangent to the support, whose cut of the
//! round meets the rail at a node) or a crossing beyond the edge's end (the cut needs a
//! spoke of its own across the support, research 80 `BL35` Open) is refused as
//! [`GeomError::RunOut`](crate::GeomError::RunOut).
//!
//! Where the side still falls toward `e_k` at the trace's end, a curved `e_k` is crossed past
//! where the trace stopped, and the trace runs on until the scan brackets it (row `PT10b`,
//! [`run_on`]), as the pin's run-out rail runs to its crossing with the extended edge use. A
//! side that falls to a least value inside the scan and rises again without changing sign is
//! a rail touching `e_k`: the least (golden section) is its end, kept by the same reach.
//! Where both are circles that touch from outside, a trace that stopped beside `e_k` ends at
//! their touch, in closed form (row `PF8629`, [`circles_meet`]).
//! Where that least lies inside `e_k`'s interval but farther than the reach, the edge dips
//! away from the rail short of it: the rail ends there, the crest, and the round is capped
//! past the vertex ([`FaceEnd::Crest`](crate::FaceEnd::Crest), row NG4, #23675).
//!
//! The vertex's other edges then re-end at the rails' ends and `F` takes the cut, as for any
//! cut by an end face ([`crate::insert`]): nothing new is written there.

use std::borrow::Cow;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, UseGeom, VertexId};
use scx_curve::{
    Circle, Curve, Curve2, CurveError, Inversion, Line, PairEquations, PropertyError, Seen,
};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Recorded;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Support;
use scx_surface::{Plane, Recognized, Surface, SurfaceError, recognize};

use crate::crease_end::EndSolid;
use crate::end_sheet::{Sheet, SheetExit};
use crate::end_trim::{self, Rail, Trim};
use crate::flat::Halt;
use crate::own_turn::OwnTurn;
use crate::pieces::EdgePieces;
use crate::retried::Retried;
use crate::{Leave, Plan, Run, TraceEnd, TraceError};

mod over_end;
mod past_side;

pub(crate) use over_end::{fit as over_end_fit, takes_away};
pub(crate) use past_side::fit as past_side_fit;
pub(crate) use past_side::fit_before_trace as past_side_fit_before_trace;
pub(crate) use past_side::overflow as overflow_fit;

/// The samples of the scan for the crossing's sign change.
const SCAN: usize = 32;

/// The bisection steps after it (each halves the bracket).
const HALVINGS: usize = 64;

/// The end face of a run-out end at `v` of the round on `e`, the faces' and edges' shape
/// only (no geometry is read): `v` has two other edges, both on one face `F` that is no
/// support, each on one support; and each rail of `e`'s run at `v` either leaves onto `F`
/// or runs out. `None` otherwise (the row's other shapes, `BL10`).
pub(crate) fn end_face(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<FaceId> {
    end_shape(body, plan, v, e).map(|(f, _)| f)
}

/// [`end_face`] at a vertex of two other edges only (row `BL35`), not a crowded one.
pub(crate) fn plain_end_face(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<FaceId> {
    match shape(body, plan, v, e)? {
        (f, None) => Some(f),
        (_, Some(_)) => None,
    }
}

/// [`end_face`]'s face, with, at row `PT15g`'s crowded vertex, the support `S_o` whose rail
/// runs out past the vertex and the face `G` across from the end face (else `None`).
///
/// A crowded vertex has three other edges: `a` between support `S_l` and the end face `F`,
/// `b` between the other support `S_o` and a face `G` that is no support, and `c` between
/// `F` and `G` (a boss standing over a block's edge: `G` the boss's underside where it
/// overhangs). `S_l`'s rail leaves onto `F`; `S_o`'s runs out on its own face past the
/// vertex, where `F`'s surface continued past its edge `c` cuts it (the pin's cliff overflow,
/// `fillet_cliff_overflow.rs`: the end face's surface continued past its edge). `G`, `b` and
/// `c` keep ending at the vertex; `S_o` and `F` meet from it to the rail's end along a new
/// edge ([`crate::insert`]'s continuation). Where a face at the vertex is flush with the
/// vertex's cap, the cap ends the round there instead ([`crate::corner::runout_cap`], row
/// `PT6`), as on main.
pub(crate) fn end_shape(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
) -> Option<(FaceId, Option<[FaceId; 2]>)> {
    match shape(body, plan, v, e)? {
        (_, Some(_)) if crate::corner::runout_cap(body, plan, v, e).is_some() => None,
        got => Some(got),
    }
}

/// [`end_shape`] before the flush cap is preferred.
fn shape(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
) -> Option<(FaceId, Option<[FaceId; 2]>)> {
    let corner = plan.corner(v)?;
    let (run, leaves) = run_at(plan, e, v)?;
    let end = end_at(body, e, v)?;
    let supports = run.faces();
    let own = run_of(plan, e)?.0.faces();
    let faces = |x: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(x)?.fins().map(|f| f.face).collect();
        fs.try_into().ok()
    };
    // row PF1186: a face the round rolled off stands at the vertex for the support it
    // rolled onto ([`crate::tangent_roll::support_of`])
    let off = |fs: [FaceId; 2]| -> Option<(FaceId, FaceId)> {
        // row PF4949: so does the face the run rolled off part way along, for the support of
        // its piece to this end ([`run_at`]), which keeps the run's other support in its slot
        let support = |x| {
            crate::tangent_roll::support_of(plan.rolled_over(), e, &supports, x).or_else(|| {
                let slot = own.iter().position(|&f| f == x)?;
                supports.get(slot).copied()
            })
        };
        match fs.map(support) {
            [Some(s), None] => Some((s, fs[1])),
            [None, Some(s)] => Some((s, fs[0])),
            _ => None,
        }
    };
    let traced = run.ends();
    let left_onto = |j: usize| {
        leaves
            .iter()
            .find(|l| l.rail() == j && l.end() == end)
            // a rail leaving on the end face's own corner leaves onto that face
            // ([`crate::plan::end_face_corner`])
            .map(|l| crate::plan::end_face_corner(body, run, l, v).unwrap_or_else(|| l.onto()))
    };
    // a support's own seam that ends at the vertex, running on from the end face's edge on
    // that support, is in the end (the pin's seam side, #2843): the rail ends on the seam
    // ([`crossing`]) and the end face is the other side's
    let seams: Vec<(FaceId, EdgeId)> = supports
        .iter()
        .filter_map(|&s| side_seam(body, s, v, e).map(|x| (s, x.id())))
        .collect();
    let others: Vec<EdgeId> = corner
        .others()
        .iter()
        .copied()
        .filter(|x| !seams.iter().any(|(_, y)| y == x))
        .collect();
    let others = match &others[..] {
        [_, _] => others,
        _ => corner.others().to_vec(),
    };
    match &others[..] {
        [a, b] => {
            let ((sa, f), (sb, g)) = (off(faces(*a)?)?, off(faces(*b)?)?);
            if f != g || sa == sb {
                return None;
            }
            if !seams.iter().all(|&(s, seam)| {
                [(sa, *a), (sb, *b)]
                    .iter()
                    .any(|&(t, x)| t == s && runs_on(body, x, seam, v))
            }) {
                return None;
            }
            let mut ran_out = false;
            for (j, ends) in traced.iter().enumerate() {
                match (left_onto(j), ends.get(end)?) {
                    (Some(onto), _) if onto == f => {}
                    // the rail runs on over a hollow edge past the end face, onto the wall below it
                    // (row PF9585)
                    (Some(_), _)
                        if plan
                            .past_first(e, v)
                            .is_some_and(|p| p.rail == j && p.first == f) => {}
                    (None, TraceEnd::RunsOut { .. }) => ran_out = true,
                    (None, TraceEnd::Boundary { .. })
                        if supports
                            .get(j)
                            .is_some_and(|&s| past_real_edge(body, v, s, f)) =>
                    {
                        ran_out = true;
                    }
                    _ => return None,
                }
            }
            ran_out.then_some((f, None))
        }
        [x, y, z] => {
            // two edges each between one support and a face that is none, the third
            // between those two faces
            let fs = [faces(*x)?, faces(*y)?, faces(*z)?];
            let mut sides = Vec::new();
            let mut across = None;
            for f in fs {
                match off(f) {
                    Some(p) => sides.push(p),
                    None if !supports.contains(&f[0]) && !supports.contains(&f[1]) => {
                        if across.replace(f).is_some() {
                            return None;
                        }
                    }
                    None => return None,
                }
            }
            let (&[(sa, fa), (sb, fb)], Some(c)) = (&sides[..], across) else {
                return None;
            };
            if sa == sb || fa == fb || !(c.contains(&fa) && c.contains(&fb)) {
                return None;
            }
            // row PF7802: two end faces that run on into each other along a generator they share
            // (a barrel and the web tangent to it, [`one_wall`]) are one end, plain: a rail runs out on its own
            // support, and the face on that support's side edge cuts it
            let across = others
                .iter()
                .copied()
                .find(|&e| faces(e).is_some_and(|f| f == c));
            if across.is_some_and(|e| one_wall(body, v, e, [fa, fb])) {
                let mut cut = None;
                for (j, ends) in traced.iter().enumerate() {
                    let s = *supports.get(j)?;
                    let mine = if s == sa { fa } else { fb };
                    match (left_onto(j), ends.get(end)?) {
                        (Some(onto), _) if onto == mine => {}
                        (None, TraceEnd::RunsOut { .. }) if cut.is_none() => cut = Some(mine),
                        _ => return None,
                    }
                }
                return cut.map(|f| (f, None));
            }
            // one rail leaves onto its side's face (the end face), the other runs out
            let mut shape = None;
            for (j, ends) in traced.iter().enumerate() {
                let s = *supports.get(j)?;
                let (mine, theirs) = if s == sa { (fa, fb) } else { (fb, fa) };
                match (left_onto(j), ends.get(end)?) {
                    (Some(onto), _) if onto == mine => {
                        if shape.replace((mine, theirs)).is_some() {
                            return None;
                        }
                    }
                    (None, TraceEnd::RunsOut { .. }) => {}
                    _ => return None,
                }
            }
            let (f, g) = shape?;
            // the support whose rail runs out
            let ran = traced.iter().enumerate().find_map(|(j, ends)| {
                matches!(ends.get(end), Some(TraceEnd::RunsOut { .. }))
                    .then(|| supports.get(j).copied())
                    .flatten()
            })?;
            Some((f, Some([ran, g])))
        }
        _ => None,
    }
}

/// The edge between the two end faces of a plain end at `v` ([`shape`]) that share it as a
/// generator ([`one_wall`], row `PF7802`), and the support whose side edge is on the one that
/// does not cut the round: the edge runs on between the two to the end of that support's rail.
pub(crate) fn smooth_seam(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
) -> Option<(EdgeId, FaceId)> {
    let others = plan.corner(v)?.others();
    if others.len() != 3 {
        return None;
    }
    let cut = plain_end_face(body, plan, v, e)?;
    let supports = run_at(plan, e, v)?.0.faces();
    let on = |x: EdgeId| -> Vec<FaceId> {
        body.edge(x)
            .map_or_default(|x| x.fins().map(|f| f.face).collect())
    };
    let (seam, other) = others.iter().find_map(|&x| match on(x)[..] {
        [f, g]
            if (f == cut || g == cut)
                && !supports.contains(&f)
                && !supports.contains(&g)
                && one_wall(body, v, x, [f, g]) =>
        {
            Some((x, if f == cut { g } else { f }))
        }
        _ => None,
    })?;
    let support = supports.into_iter().find(|s| {
        others
            .iter()
            .any(|&x| on(x).contains(s) && on(x).contains(&other))
    })?;
    Some((seam, support))
}

/// Whether the straight edge `e`'s end `v` is one a round past its own edge can be cut at (row
/// `PF7802`): one end face across it, or two that are one wall ([`one_wall`]). Any other end is
/// left to the routes that read it before.
pub(crate) fn one_end(body: &Brep, e: EdgeId, v: VertexId) -> bool {
    let on = |x: EdgeId| -> Vec<FaceId> {
        body.edge(x)
            .map_or_default(|x| x.fins().map(|f| f.face).collect())
    };
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let supports = on(e);
    let others: Vec<EdgeId> = vertex
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e)
        .collect();
    match others.len() {
        2 => true,
        3 => others.iter().any(|&x| match on(x)[..] {
            [f, g] => {
                !supports.contains(&f) && !supports.contains(&g) && one_wall(body, v, x, [f, g])
            }
            _ => false,
        }),
        _ => false,
    }
}

/// Whether `faces` are a plane and a cylinder tangent to it along the straight edge `x` between
/// them, with the material on one side of both at `x`'s end `v`, and `x` can be carried on past
/// `v` as it is stored: both its uses run along it ([`runs_as_stored`]) as far past `v` as the
/// body reaches. The line `x` lies on is then in both surfaces there. Any other pair, however
/// smooth at `v`, may part beyond it, and so may any other image of `x`: neither is one wall.
fn one_wall(body: &Brep, v: VertexId, x: EdgeId, faces: [FaceId; 2]) -> bool {
    let surface = |f| body.face(f).map(scx_brep::Face::surface);
    if !matches!(
        faces.map(surface),
        [Some(Surface::Plane(_)), Some(Surface::Cylinder(_))]
            | [Some(Surface::Cylinder(_)), Some(Surface::Plane(_))]
    ) {
        return false;
    }
    let Some(edge) = body.edge(x) else {
        return false;
    };
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = edge.shape()
    else {
        return false;
    };
    let Some(size) = body.bounding_box().map(|b| (b.max() - b.min()).length()) else {
        return false;
    };
    // the line's own point, which `v` may stand off
    let past = size / line.direction().length();
    let (at, over) = match edge.ends() {
        [a, b] if a == b => return false,
        [a, _] if a == v => (
            interval.min(),
            Extent1d::new(interval.min() - past, interval.max()),
        ),
        [_, b] if b == v => (
            interval.max(),
            Extent1d::new(interval.min(), interval.max() + past),
        ),
        _ => return false,
    };
    let at = line.point(at);
    let [Some(m), Some(n)] = faces.map(|f| crate::cliff::outward_at(body, f, at)) else {
        return false;
    };
    over.is_some_and(|over| {
        let uses = edge
            .uses()
            .map(|u| (u.face().surface(), u.geom(), u.bound()));
        runs_as_stored(line, uses, &over, body.resolution())
    }) && m.dot(n) > 0.0
        && m.cross(n).length() <= crate::crease::SMOOTH * m.length() * n.length()
}

/// Whether an edge on the line `line` may be read over `over` with its `uses` (each its face's
/// surface, its image and its record) as they are stored: each is a straight line in the chart
/// of a plane or a cylinder, and its point there is within its record (the approximation
/// accuracy where it has none) of the line's at every parameter of `over`. On a plane the gap
/// between the two is linear in the parameter, so its ends bound it. On a cylinder so is the
/// gap of the use with its `u` held at the start of `over`, and the use leaves that one by no
/// more than the radius times the arcs' largest rate ([`scx_curve::arcs::Arcs::rates_most`]; `u` is
/// the chart's parameter, not an angle) times how far its `u` goes. Every number is enclosed,
/// and a gap with no finite bound is not within anything.
pub(crate) fn runs_as_stored<'a>(
    line: &Line,
    uses: impl IntoIterator<Item = (&'a Surface, &'a UseGeom, Option<&'a Recorded>)>,
    over: &Extent1d,
    res: Resolution,
) -> bool {
    let all = Ivl::new(over.min(), over.max());
    uses.into_iter().all(|(surface, geom, record)| {
        let UseGeom::Pcurve {
            curve: Curve2::Line(image),
            ..
        } = geom
        else {
            return false;
        };
        let held = image.point(over.min());
        let aside = match surface {
            Surface::Plane(_) => Ivl::from(0.0),
            Surface::Cylinder(c) => {
                let most = (image.point_over(all).x - Ivl::from(held.x)).mag();
                Ivl::from(c.radius().mm()) * Ivl::from(c.arcs().rates_most()[0]) * Ivl::from(most)
            }
            _ => return false,
        };
        let within = record.map_or_else(|| res.approx().mm(), |r| r.acc.length().mm());
        [over.min(), over.max()].into_iter().all(|t| {
            let t = Ivl::from(t);
            let uv = image.point_over(t);
            let p = match surface {
                Surface::Plane(s) => s.eval(uv.x, uv.y, held),
                Surface::Cylinder(s) => s.eval(Ivl::from(held.x), uv.y, held),
                _ => return false,
            };
            let gap = p - line.point_over(t);
            let most = Ivl::from(norm3_upper([gap.x.mag(), gap.y.mag(), gap.z.mag()])) + aside;
            most.is_finite() && most.mag() <= within
        })
    })
}

/// Whether the side edge at the end's vertex `v` between support `s` and end face `f` ends
/// at its far end on a real edge of `s`: an edge between `s` and a face that is neither `s`
/// nor `f`. A rail on `s` stopped at its face's boundary there ran past the side edge's far
/// end across that edge, which the pin does not continue (a real edge between two faces is a
/// corner, the fork's 63c7962): the End of mixed convexity whose rail overflows its side
/// edge, refused naming its fit ([`overflow_fit`], row PF1095).
fn past_real_edge(body: &Brep, v: VertexId, s: FaceId, f: FaceId) -> bool {
    let Some(edge) = body.vertex(v).and_then(|w| {
        let mut sides = w.edges().filter(|x| {
            let fs: Vec<FaceId> = x.fins().map(|fin| fin.face).collect();
            matches!(fs[..], [p, q] if (p == s && q == f) || (p == f && q == s))
        });
        let x = sides.next()?;
        sides.next().is_none().then_some(x)
    }) else {
        return false;
    };
    let far = match [edge.start().id(), edge.end().id()] {
        [a, b] if a == v && b != v => b,
        [a, b] if b == v && a != v => a,
        _ => return false,
    };
    body.vertex(far).is_some_and(|w| {
        w.edges().any(|y| {
            let fs: Vec<FaceId> = y.fins().map(|fin| fin.face).collect();
            matches!(fs[..], [p, q] if (p == s && q != s && q != f) || (q == s && p != s && p != f))
        })
    })
}

/// Whether rail `k` of the run of `e` at its end at `v`, on end face `f`, stopped on its
/// face's boundary without leaving it, on a real edge past its side edge's far end
/// ([`past_real_edge`], row PF1095): the topology and the trace's end only, no geometry read.
pub(crate) fn overflows_real_edge(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
    k: usize,
    f: FaceId,
) -> bool {
    let (Some((run, leaves)), Some(end)) = (run_of(plan, e), end_at(body, e, v)) else {
        return false;
    };
    matches!(
        run.ends().get(k).and_then(|ends| ends.get(end)),
        Some(TraceEnd::Boundary { .. })
    ) && !leaves.iter().any(|l| l.rail() == k && l.end() == end)
        && run
            .faces()
            .get(k)
            .is_some_and(|&s| past_real_edge(body, v, s, f))
}

/// Whether a rail's trace end `at`, at end `end` (0 the start) of a run whose vertex is at
/// spine parameter `t_v`, stopped on its face's boundary wholly past the vertex without
/// leaving its face (`left`): the rail ran on past the vertex on its own support, as a
/// run-out rail does, and stopped on another edge of it (#2843's chamfer clear of the seam:
/// the rail on the flat runs on past the end disc to the seam). Trace facts only.
pub(crate) fn stops_past(at: &TraceEnd, end: usize, t_v: f64, left: bool) -> bool {
    let TraceEnd::Boundary { bracket: [a, b] } = *at else {
        return false;
    };
    !left
        && if end == 0 {
            a.max(b) < t_v
        } else {
            a.min(b) > t_v
        }
}

/// Why a run-out rail's end is not found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Missed {
    /// No crossing of the support's edge on the end face, or one beyond its end.
    NoCrossing,
    /// The crossing, at this parameter, lies on the edge's curve past its far end (the end
    /// that is not the vertex): the end may be a spoke ([`spoke`], row `BL35s`).
    PastFar(f64),
    /// A second rail of one end that crosses its side edge's line past the far end, where the
    /// first is a spoke ([`Missed::PastFar`]): it did cross, and only one can be a spoke.
    SecondFar,
    /// The rail comes nearest the edge, at this parameter, short of it and inside the
    /// edge's interval: the edge dips away from the rail there (row NG4,
    /// [`FaceEnd::Crest`](crate::FaceEnd::Crest)).
    Crest(f64),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The read was stopped.
    Stopped,
    /// A foot or a side the module's root function needs could not be read (an inversion
    /// or a region test that failed for a cause other than the budget or a stop). Never
    /// read as no crossing or off the face: the end is refused (retry audit PF1219).
    Unread,
}

/// Whether a rail that stands at `p` where it meets the line `curve` of a side edge is off the
/// edge, past the end at the vertex (`first`: its interval's start) by more than `tol`.
fn off_near_end(
    p: Point3,
    curve: &Curve,
    (first, interval): (bool, &Extent1d),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(Inversion::Outside(_)) => {
            let to = |x: f64| (p - curve.point(x)).length();
            let (a, b) = (to(interval.min()), to(interval.max()));
            let (near, far) = if first { (a, b) } else { (b, a) };
            Ok(near < far && near > tol)
        }
        // a spline goes no further than its end: a foot there is of a point past it
        Ok(Inversion::Inside(f)) => {
            let end = if first {
                interval.min()
            } else {
                interval.max()
            };
            Ok(matches!(curve, Curve::Nurbs(_)) && f.at == end && f.distance > tol)
        }
        Err(CurveError::Exhausted(x)) => Err(Missed::Exhausted(x)),
        Err(CurveError::Stopped) => Err(Missed::Stopped),
        Err(_) => Err(Missed::Unread),
    }
}

/// Whether side edge `x` of a round's support runs straight on from the round's edge `e` past its end
/// `v` (row `PF9719`, [`crate::chain::runs_on`]). As the size grows from nothing the rail's crossing
/// with `x`'s curve then moves from `v` out along `x`, as [`crate::own_turn`] shows in closed form
/// for a rail on a circle. Where `x` bends toward the rail's side the rail also meets that curve
/// carried on back past `v`, inside the support. `false` where a direction is not read, and for an edge
/// that leaves at an angle, whose ends keep the first crossing.
fn straight_on(body: &Brep, (e, x, v): (EdgeId, EdgeId, VertexId)) -> bool {
    matches!(crate::chain::runs_on(body, e, x, v), Ok(true))
}

/// The first parameter of `[a, b]` where support `s`'s rail, standing at `stands(t)`, crosses the
/// edge itself, within `tol` of a point of its interval; `None` where every crossing the scan
/// sees is off it.
fn crossing_on_edge(
    (s, stands): (&Support, impl Fn(f64) -> Point3),
    (curve, line, interval): (&Curve, Option<(usize, f64)>, &Extent1d),
    [a, b]: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let side =
        |t: f64, budget: &mut Budget| side_of(s, (curve, line), (t, stands(t)), budget, stop);
    let mut lo = (a, side(a, budget)?.ok_or(Missed::NoCrossing)?);
    for i in 1..=SCAN {
        let t = a + (b - a) * (i as f64 / SCAN as f64);
        let g = side(t, budget)?.ok_or(Missed::NoCrossing)?;
        if g == 0.0 || (lo.1 != 0.0 && (g > 0.0) != (lo.1 > 0.0)) {
            let at = if g == 0.0 {
                t
            } else {
                bisect(lo.1 > 0.0, [lo.0, t], side, budget)?
            };
            match curve.invert_within(stands(at), Some(interval), budget, stop) {
                Ok(Inversion::Inside(f)) if f.distance <= tol => return Ok(Some(at)),
                Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(Missed::Stopped),
                _ => {}
            }
        }
        lo = (t, g);
    }
    Ok(None)
}

/// Row `PF7438`: what the plan proved of a run's end on an end face written as a net
/// ([`crate::end_sheet`]); empty at every other end.
#[derive(Clone, Copy)]
struct EndNet<'a> {
    /// The net carried on, where either rail was run out through it ([`Run::end_sheet`]).
    written: Option<&'a Surface>,
    /// This rail's own first crossing of it ([`Run::sheet_exit`]).
    exit: Option<&'a SheetExit>,
}

impl<'a> EndNet<'a> {
    fn of(run: &'a Run, k: usize, end: usize) -> Self {
        Self {
            written: run.end_sheet(end),
            exit: run.sheet_exit(k, end),
        }
    }
}

/// The parameter where rail `k` of `run`, which ran out at end `end` (vertex `v` at spine
/// parameter `tv`, the trace stopped at `reached`), crosses its support's edge on end face
/// `f`: the module's root, within `reach` of the edge. `inner` is the rail's other end.
/// With it, whether the rail ran past the vertex end of a bounded side edge, so crossed
/// the end face's surface beyond the face (row `TB16`, [`past_vertex`]). Handed up owing
/// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry) where a tangent seam's test read a
/// refused foot as the pin reads it ([`crate::corner::tangent_at`], RD18). With `facing`
/// (an end whose side edge, continued across seams' vertices, runs to the chain's other end:
/// the pin's `facing_end`, row PF4831), a rail nearest the side edge's curve past its far end,
/// on one of those pieces ([`nearest_on_pieces`]), is a [`Missed::Crest`] there.
#[allow(clippy::too_many_arguments)]
pub(crate) fn crossing(
    body: &Brep,
    run: &Run,
    k: usize,
    f: FaceId,
    v: VertexId,
    ts: [f64; 3],
    reach: f64,
    facing: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Retried<Result<(f64, bool), Missed>> {
    let mut retried = None;
    let [tv, _, inner] = ts;
    let net = EndNet::of(run, k, usize::from(inner < tv));
    let mut value = match search(body, run, (k, f, v), ts, budget, stop) {
        Ok(window) => crossing_owing(
            body,
            run,
            (k, f, v),
            net,
            (tv, window),
            (reach, facing),
            budget,
            stop,
            &mut retried,
        )
        // row PF7421: the crossing read is the end's own, or none
        .and_then(|(t, past)| {
            let own = window.branch.is_none_or(|b| {
                run.blend()
                    .supports()
                    .get(k)
                    .is_some_and(|s| b.is_at(s.surface().point(s.rail().point(t))))
            });
            own.then_some((t, past)).ok_or(Missed::NoCrossing)
        }),
        Err(m) => Err(m),
    };
    // row PF7438: a rail the plan ran out through a net is cut at the crossing the plan proved
    // to be its first, however it was found here
    if let (Ok((t, _)), Some(exit), Some(s)) = (&value, net.exit, run.blend().supports().get(k))
        && !exit.is(s, *t, reach)
    {
        value = Err(Missed::NoCrossing);
    }
    Retried { value, retried }
}

/// Where [`crossing`] looks for a run-out rail's crossing, in the rail's parameter.
#[derive(Debug, Clone, Copy)]
struct Window {
    /// Where the scan starts, inside the vertex.
    start: f64,
    /// Where it ends: where the trace stopped, or short of it.
    stop: f64,
    /// How far in the rail may be read where the scan finds nothing: its other end.
    inner: f64,
    /// Row `PF7421`: the end's branch of its round face carried on past the vertex, where it is
    /// certain ([`near_branch`]). The window then holds that crossing and no other.
    branch: Option<Branch>,
}

/// The one window [`crossing`] searches, decided before it reads anything: about the end's own
/// crossing where that is certain ([`Branch::window`], row `PF7421`), wherever the trace stopped;
/// else from as far inside the vertex as the trace ran past it (not past the rail's other end) out
/// to where it stopped.
fn search(
    body: &Brep,
    run: &Run,
    (k, f, v): (usize, FaceId, VertexId),
    [tv, reached, inner]: [f64; 3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Window, Missed> {
    let support = *run.faces().get(k).ok_or(Missed::NoCrossing)?;
    let s = run.blend().supports().get(k).ok_or(Missed::NoCrossing)?;
    let branch = match side_edge(body, run.at_vertex(body, v), v, support, f) {
        Some((x, w)) => near_branch(body, run, (k, f), (x.id(), w), tv, budget, stop)?,
        None => None,
    };
    // row PF8781: a rail on a circle, its two crossings told apart by the half turn that holds each
    if let Some(own) = own_turn(body, run, k, v, tv) {
        let [start, stop] = own.window(inner, reached).ok_or(Missed::NoCrossing)?;
        return Ok(Window {
            start,
            stop,
            inner: start,
            branch: None,
        });
    }
    let span = reached - tv;
    let back = tv - span;
    let branch = match branch {
        Some(Meets::At(b)) => Some(b),
        // no crossing of that end's is there to find, whatever else a scan met
        Some(Meets::Misses { .. }) => return Err(Missed::NoCrossing),
        None => None,
    };
    if let Some(b) = branch {
        // as far out as the scan below looks, of a trace that stopped short of the vertex too
        let out = if (reached - inner).abs() >= (back - inner).abs() {
            reached
        } else {
            back
        };
        let along = |t: f64| b.along(s.surface().point(s.rail().point(t)));
        let [start, stop] = b
            .window(along, [inner, out], budget)?
            .ok_or(Missed::NoCrossing)?;
        return Ok(Window {
            start,
            stop,
            inner: start,
            branch,
        });
    }
    let start = if (back - inner) * span >= 0.0 {
        back
    } else {
        inner
    };
    Ok(Window {
        start,
        stop: reached,
        inner,
        branch: None,
    })
}

/// Row `PF8781`: the end's own crossing of rail `k` of `run` at the vertex `v`, `tv` in the
/// spine's parameter, where the rail is a circle that meets the side edge's line twice.
pub(crate) fn own_turn(body: &Brep, run: &Run, k: usize, v: VertexId, tv: f64) -> Option<OwnTurn> {
    let (s, &on) = (run.blend().supports().get(k)?, run.faces().get(k)?);
    let foot = s.surface().point(s.rail().point(tv));
    let e = run.along(body).ok()?;
    OwnTurn::of(body, (&e, v), run.blend(), (k, on), (foot, tv))
}

/// Row `PF4949`: whether rail `k` of `run`, run out at end `end` (vertex `v`), meets end face
/// `f` between the rail's other end and where its trace stopped: the crossing the end is cut at
/// ([`crossing`], read as [`crate::geom`] reads it), which looks as far inside the vertex as
/// the trace ran past it and so, of a trace that stopped short of the vertex, past its stop. A
/// rail that only comes nearest its side edge, or crosses its line past the far end, is not cut.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn cut_on_trace(
    body: &Brep,
    run: &Run,
    k: usize,
    (f, v, end): (FaceId, VertexId, usize),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Ok((_, [t0, t1])) = run.along(body).and_then(|e| e.curve(body)) else {
        return Ok(false);
    };
    let tv = if end == 0 { t0 } else { t1 };
    let (Some(TraceEnd::RunsOut { t: reached }), Some(&inner)) = (
        run.ends().get(k).and_then(|e| e.get(end)).copied(),
        run.rails().get(k).and_then(|r| r.get(1 - end)),
    ) else {
        return Ok(false);
    };
    let reach = run.one_point(tol);
    let ts = [tv, reached, inner];
    // a proof owed here is recorded by the end's own reading of the same crossing
    match crossing(body, run, k, f, v, ts, reach, false, budget, stop).value {
        Ok((t, _)) => Ok(inner.min(reached) <= t && t <= inner.max(reached)),
        Err(Missed::Exhausted(x)) => Err(TraceError::Exhausted(x)),
        Err(Missed::Stopped) => Err(TraceError::Stopped),
        Err(
            Missed::NoCrossing
            | Missed::SecondFar
            | Missed::Unread
            | Missed::Crest(_)
            | Missed::PastFar(_),
        ) => Ok(false),
    }
}

/// Side edge `x` at `v` and the pieces that continue it across seams' vertices
/// ([`crate::chain::side_chain`]), in order from `v`, with the last piece's far vertex: the
/// pin's `side_edge_pieces` walked from the End's own vertex (#32020, row PF4831). Just `x`
/// and its far vertex where it continues across none; `None` where `x` is no edge or closed.
pub(crate) fn side_pieces(body: &Brep, x: EdgeId, v: VertexId) -> Option<(Vec<EdgeId>, VertexId)> {
    let steps = crate::chain::side_chain(body, x, v).ok()?;
    let mut pieces = vec![x];
    pieces.extend(steps.iter().map(|s| s.next));
    let last = body.edge(*pieces.last()?)?;
    let from = steps.last().map_or(v, |s| s.at);
    let [a, b] = last.ends();
    let far = if a == from {
        b
    } else if b == from {
        a
    } else {
        return None;
    };
    (far != from).then_some((pieces, far))
}

/// Whether `p`'s nearest point on the pieces past side edge `x`'s far end
/// ([`side_pieces`]) is as near as `own`, its foot's distance on `x`'s curve run past that
/// end, to `reach`: the curve's nearest point lies on those pieces (the pin's nearest approach
/// taken over all the side edge's pieces, `side_edge_pieces`, #32020, row PF4831).
fn nearest_on_pieces(
    body: &Brep,
    x: EdgeId,
    v: VertexId,
    p: Point3,
    (own, reach): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    let Some((pieces, _)) = side_pieces(body, x, v) else {
        return Ok(false);
    };
    for e in pieces.iter().skip(1) {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(*e).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        let d = match curve.invert_within(p, Some(interval), budget, stop) {
            Ok(Inversion::Inside(foot)) => foot.distance,
            Ok(Inversion::Outside(_)) => (p - curve.point(interval.min()))
                .length()
                .min((p - curve.point(interval.max())).length()),
            Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(Missed::Stopped),
            Err(_) => continue,
        };
        if d <= own + reach {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`crossing`], noting in `retried` the proof a tangent seam's test owes.
#[allow(clippy::too_many_arguments)]
fn crossing_owing(
    body: &Brep,
    run: &Run,
    (k, f, v): (usize, FaceId, VertexId),
    net: EndNet<'_>,
    (tv, window): (f64, Window),
    (reach, facing): (f64, bool),
    budget: &mut Budget,
    stop: &Stop,
    retried: &mut Option<scx_num::cert::Owed>,
) -> Result<(f64, bool), Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    let support = *run.faces().get(k).ok_or(Missed::NoCrossing)?;
    let s = run.blend().supports().get(k).ok_or(Missed::NoCrossing)?;
    let vertex = body.vertex(v).ok_or(Missed::NoCrossing)?;
    // the side edge, from the vertex it leaves the end from
    let (ek, v) = match side_edge(body, run.at_vertex(body, v), v, support, f) {
        Some((x, w)) => (Some(x), w),
        None => (None, v),
    };
    let Window {
        start,
        stop: reached,
        inner,
        branch,
    } = window;
    let turned = branch.is_some();
    let span = reached - tv;
    // a crowded vertex's run-out rail (row PT15g, [`end_shape`]): its support meets the end
    // face at no edge there, so its end is its crossing with the end face's surface,
    // continued past the face, within the reach of the vertex (as TB16's past a bounded
    // side edge)
    let Some(ek) = ek else {
        let t = if let Some(exit) = net.exit {
            exit.at()
        } else {
            let fs = continued(body, f, net.written, budget, stop)?;
            let deep = body.resolution().approx().mm();
            dips_through(s, &fs, [start, reached], deep, budget, stop)?
        };
        let q = s.surface().point(s.rail().point(t));
        // within the round's section there of the vertex: the rails' chord at the vertex
        let chord = {
            let ps: Vec<Point3> = run
                .blend()
                .supports()
                .iter()
                .map(|x| x.surface().point(x.rail().point(tv)))
                .collect();
            match ps[..] {
                [a, b] => (a - b).length(),
                _ => 0.0,
            }
        };
        return if (q - vertex.point()).length() <= reach + chord {
            Ok((t, true))
        } else {
            Err(Missed::NoCrossing)
        };
    };
    let EdgeShape::Curve { curve, interval } = ek.shape() else {
        return Err(Missed::NoCrossing);
    };
    // row PF1602 (pin #17723): a tangent seam written as a NURBS arc runs on past the vertex
    // as the circle it is ([`seam_continued`]), not as its spline's clamped end (row TB16)
    let arc = match curve {
        Curve::Nurbs(_) => {
            let near = body.resolution().approx().mm();
            match seam_continued(curve, *interval, near, budget, stop)? {
                Some(arc) if tangent_seam(body, ek.id(), v, budget, stop)?.owing(retried) => {
                    Some(arc)
                }
                _ => None,
            }
        }
        _ => None,
    };
    let (curve, interval) = match &arc {
        Some((c, i)) => (c.as_ref(), i),
        None => (curve, interval),
    };
    // row PF3176: a rail whose trace stopped on `e_k` itself, its point there within the
    // tolerance (and the edge's accuracy) of the edge inside its interval, crosses it there,
    // as a foot within that tolerance of its face's boundary edge is on it (the trace's
    // grazing rule, ruling 12-08). The scan below reads that stop's side by rounding alone,
    // and where `e_k` turns back over the run its window's mirror end lies on the curve too:
    // the front edge of a 50 x 50 x 20 block rounded 25 beside the left floor edge rounded 5
    // stops the left rail at (0, 10, 5) on the round's arc, whose circle passes through the
    // scan's start (0, 40, 5), which the scan took by the sign of a rounding. The pin solves
    // the crossing from guesses on the edge itself (`calc_rail_int_edgeuse`).
    let tol = body.resolution().approx().mm() + crate::chain::accuracy(body, ek);
    // the same edge where a seam runs on as its circle, whose side is read on that
    let line = match &arc {
        Some(_) => None,
        None => line_of(body, run, k, support, ek.id()),
    };
    // where the rail stands (row PF7932): at the ball's own contact where available and within
    // reach, else at the traced foot, for the scan, the least and the roots alike, on a line of
    // the support's parameters too. The trace only has to agree with it, to its bound and the
    // tolerance: its foot's error `e` would part a touch into two roots `sqrt(R e)` along the
    // edge, or close two roots into a touch
    let within = run.bound() + body.resolution().approx().mm();
    let stands = |t: f64| crate::geom::foot(run, s, t, within);
    let end = SideEnd {
        body,
        support: (s, support),
        stands: &stands,
        at: (f, v),
        asked: run.at_vertex(body, v),
        net,
        edge: ek.id(),
        curve,
        line,
        interval: *interval,
        ends: if ek.start().id() == v {
            [interval.min(), interval.max()]
        } else {
            [interval.max(), interval.min()]
        },
        past: run.past().contains(&true),
        span: [start, reached],
        reach,
        facing,
        turned,
    };
    // row PF8629: a rail and a side edge known to be circles that touch from outside
    let circles = |t: f64| {
        let over = Extent1d::new(start.min(reached), start.max(reached))?;
        let near = body.resolution().approx().mm();
        match (crate::geom::analytic_rail(run, s, over, near)?, curve) {
            (Curve::Circle(rail), Curve::Circle(edge)) => {
                circles_meet(&rail, edge, tol, [start, reached], t)
            }
            _ => None,
        }
    };
    // the first place past the vertex the rail comes to ([`comes_to`]): a crown before a deeper one or before a
    // crossing is the end, whether or not a sample of the scan below shows the side rise behind it
    let first_place = match comes_to(
        body,
        run,
        k,
        ek.id(),
        [tv, reached, reached + span],
        (true, &mut *budget),
        stop,
    )? {
        Some(ComesTo::At { t, meets })
            if (reached - t) * span > 0.0 && (t - start) * span > 0.0 =>
        {
            Some((t, meets))
        }
        _ => None,
    };
    // whether it comes there before `t`, by more than the tolerance
    let before = |t: f64| {
        first_place
            .filter(|x| (t - x.0) * span > 0.0 && (stands(t) - stands(x.0)).length() > 4.0 * tol)
    };
    let stopped = s.surface().point(s.rail().point(reached));
    match curve.invert_within(stopped, Some(interval), budget, stop) {
        Ok(Inversion::Inside(f))
            if f.distance <= tol
                && let Some((t, meets)) = before(reached) =>
        {
            return end.admits(t, !meets, budget, stop, retried);
        }
        Ok(Inversion::Inside(f)) if f.distance <= tol => {
            // such a stop is anywhere within `sqrt(tol)` of the touch
            if let Some(t) = circles(reached) {
                let p = stands(t);
                let on =
                    crate::foot::on_curve(curve.invert_within(p, Some(interval), budget, stop))?;
                if matches!(on, Inversion::Inside(f) if f.distance <= tol) {
                    return Ok((t, false));
                }
            }
            if let Some(t) = end.before_stop(tol, budget, stop, retried)? {
                return Ok((t, false));
            }
            return Ok((reached, false));
        }
        Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(Missed::Stopped),
        _ => {}
    }
    let side =
        |t: f64, budget: &mut Budget| side_of(s, (curve, line), (t, stands(t)), budget, stop);
    let at = |i: usize| start + (reached - start) * (i as f64 / SCAN as f64);
    let first = (start, side(start, budget)?.ok_or(Missed::NoCrossing)?);
    let mut lo = first;
    let mut hi = None;
    // the sample nearest the edge, for a rail that touches it without crossing
    let mut near = (0, lo.1.abs());
    for i in 1..=SCAN {
        let t = at(i);
        let g = side(t, budget)?.ok_or(Missed::NoCrossing)?;
        if g == 0.0 || (g > 0.0) != (lo.1 > 0.0) {
            hi = Some((t, g));
            break;
        }
        if g.abs() < near.1 {
            near = (i, g.abs());
        }
        lo = (t, g);
    }
    // a side nearest the edge where the scan starts, short of the rail's other end: the
    // crossing lies further inside the vertex than the trace ran past it (an end face slanted
    // back over the run), the first one met going back from there toward that end. So too
    // for a rail traced on its support continued past its face (row PF1160, [`Run::past`]),
    // wherever its side is nearest: it ran on past where it left its face across `e_k`, the
    // crossing the trace did not stop at (a cap rail past a cusp's plane, its side falling
    // back toward the plane as the round turns past the cusp)
    let past = run.past().get(k).copied().unwrap_or(false);
    let early = match hi {
        Some((b, _)) => before(b),
        // a meeting beside the nearest sample is read there, as the crossing it is
        None if near.0 > 0 => first_place.filter(|x| {
            let to = at(if x.1 { near.0 - 1 } else { near.0 + 1 });
            (to - x.0) * span > 0.0
        }),
        None => None,
    };
    if hi.is_none() && early.is_none() && (near.0 == 0 || past) && start != inner {
        lo = first;
        let back = |i: usize| start + (inner - start) * (i as f64 / SCAN as f64);
        let mut close = (0, first.1.abs());
        for i in 1..=SCAN {
            let t = back(i);
            let g = side(t, budget)?.ok_or(Missed::NoCrossing)?;
            if g == 0.0 || (g > 0.0) != (lo.1 > 0.0) {
                hi = Some((t, g));
                break;
            }
            if g.abs() < close.1 {
                close = (i, g.abs());
            }
            lo = (t, g);
        }
        // row PF1992: no sample across, the side least at one between two others: the rail may
        // cross the edge and come back between two samples, as the scan out from the vertex reads
        // it below. A chamfer's rail just under the top of its round end face's circle crosses
        // that circle on either side of the top; its end is the first of the two met. Only where
        // the end finds no crossing otherwise: a least of the scan out, a trace stopped at the
        // vertex and a turned spline's end keep the readings below.
        // perf: read only where neither scan crossed, before the end is refused
        let read_below = (1..SCAN).contains(&near.0)
            || span == 0.0
            || matches!(curve, Curve::Nurbs(_)) && turned;
        if hi.is_none() && !read_below && (1..SCAN).contains(&close.0) {
            let (positive, from) = (first.1 > 0.0, back(close.0 - 1));
            let m = least([from, back(close.0 + 1)], positive, side, budget)?;
            // past the edge by more than the zone: a rail no farther past it only touches it, and
            // which side it reads is rounding's (a round of 0.5 along a cylinder's top line)
            if let Some(g) = side(m, budget)?
                && (g > 0.0) != positive
                && g.abs() > body.resolution().zone().mm()
            {
                lo = (from, first.1);
                hi = Some((m, g));
            }
        }
    }
    let mut touches = hi.is_none();
    let t = match (early, hi) {
        (Some((t, meets)), None) => {
            touches = !meets;
            t
        }
        (_, Some((b, gb))) => {
            let t = if gb == 0.0 {
                b
            } else {
                bisect(lo.1 > 0.0, [lo.0, b], side, budget)?
            };
            // the sample behind the crossing may lie past the place, the crossing before it
            match early.and_then(|_| before(t)) {
                Some((t, meets)) => {
                    touches = !meets;
                    t
                }
                None => t,
            }
        }
        // row PT10b: a side that falls to a least value inside the scan and rises again is a
        // rail that touches the edge there (the run-out ends tangent to it): the least is the
        // end, kept as a crossing is, where its point is on the edge to the reach. A least of
        // the other side is a rail that crosses the edge and back between two samples, nearly
        // tangent (#2358, a radius just under the one whose rail touches the rim): its end is
        // the first crossing, from the sample before
        (None, None) if (1..SCAN).contains(&near.0) => {
            let (positive, from) = (lo.1 > 0.0, at(near.0 - 1));
            let m = least([from, at(near.0 + 1)], positive, side, budget)?;
            match side(m, budget)? {
                Some(g) if g != 0.0 && (g > 0.0) != positive => {
                    touches = false;
                    bisect(positive, [from, m], side, budget)?
                }
                _ => m,
            }
        }
        // a trace stopped at the vertex itself (a spine end with no speed is not run on past
        // it, row `PF1246`), the side nearest the edge there: the crossing is at the vertex
        // where the rail's point there is on the edge to the reach (checked below, as any)
        (None, None) if span == 0.0 && near.0 == 0 => start,
        // a spline's foot is its clamped end's, so its scan may see no crossing past the vertex
        (None, None) if matches!(curve, Curve::Nurbs(_)) && turned => {
            let (near, far) = if ek.start().id() == v {
                (interval.min(), interval.max())
            } else {
                (interval.max(), interval.min())
            };
            let span = [start, reached];
            return past_vertex(
                body,
                s,
                f,
                net,
                curve,
                [near, far],
                span,
                reach,
                budget,
                stop,
            )
            .map(|t| (t, true));
        }
        (None, None) => {
            return Err(Missed::NoCrossing);
        }
    };
    // PF8269: a rail traced on its support continued past its face ([`Run::past`]) can cross a
    // straight edge's line twice, once either side of the vertex: a circle about the round's
    // axis meets the line tangent to the round as far off on both. The end is on the edge. On
    // the line past the vertex there is no end face, and a face cut there folds over itself.
    // PF9719: so can any rail and any edge that runs straight on from the round's ([`straight_on`]). The
    // scan starts as far inside the vertex as the trace ran past it, so the size alone said
    // whether it met the crossing behind the vertex first. That one is never the end: the
    // support goes on there, and the end is on the edge or not found.
    // perf: one more scan, only where such a rail's first crossing is off the edge.
    let ahead = run
        .along(body)
        .ok()
        .and_then(|link| link.at_vertex(body, v))
        .is_some_and(|e| straight_on(body, (e, ek.id(), v)));
    let t = if !touches
        && (ahead || end.past && curve.as_line().is_some())
        && off_near_end(
            stands(t),
            curve,
            (ek.start().id() == v, interval),
            tol,
            budget,
            stop,
        )? {
        let own = crossing_on_edge(
            (s, stands),
            (curve, line, interval),
            [start, reached],
            tol,
            budget,
            stop,
        )?;
        match own {
            Some(own) => own,
            None if ahead => return Err(Missed::NoCrossing),
            None => t,
        }
    } else {
        t
    };
    end.admits(t, touches, budget, stop, retried)
}

/// Row `PF8629`: where circle `rail`, run from `span[0]` toward `span[1]`, first meets circle
/// `edge` from outside, within a step of the scan from `t`: `None` unless the two are in one
/// plane and overlap there by no more than `tol` ([`circles_meet`]'s callers have the rail at or
/// beside the edge). Two circles meet nowhere else near, and between their two crossings the
/// rail is no farther than that overlap past the edge. Where the crossings are one point within
/// `tol`, or the circles stand apart, it is the touch, on the line of the centres; else the
/// first crossing. No other pair is read: a rail near an edge may cross it, leave it and come
/// back, and its end is where it first does.
///
/// The place given lies on the window searched, `span`: a first crossing before its start is not
/// one the rail comes to there (review 1284P), and nothing past the trace's stop is given. `None`
/// for either, and the end is sought as any other.
fn circles_meet(rail: &Circle, edge: &Circle, tol: f64, span: [f64; 2], t: f64) -> Option<f64> {
    let (o, x) = (rail.frame().origin(), Vec3::from(rail.frame().x()));
    let (y, z) = (Vec3::from(rail.frame().y()), Vec3::from(rail.frame().z()));
    let (rho, b) = (rail.radius().mm(), edge.radius().mm());
    let to = edge.frame().origin() - o;
    let tilt = Vec3::from(edge.frame().z()).cross(z).length() * b;
    if to.dot(z).abs() > tol || tilt > tol {
        return None;
    }
    let d = to.length();
    let overlap = rho + b - d;
    // from outside: neither centre inside the other circle
    if d <= rho.max(b) || overlap > tol {
        return None;
    }
    let angle = fmath::atan2(to.dot(y), to.dot(x));
    let angle = match rail.sense() {
        Sense::Forward => angle,
        Sense::Reversed => -angle,
    };
    let turn = core::f64::consts::TAU;
    let touch = angle + turn * ((t - angle) / turn).round();
    let [start, reached] = span;
    if (touch - t).abs() > (reached - start).abs() / SCAN as f64 {
        return None;
    }
    // half the angle between the crossings, as the rail's centre sees them
    let half = overlap.max(0.0) * (b + d - rho) / (4.0 * d * rho);
    let half = 2.0 * fmath::asin(half.sqrt().min(1.0));
    let at = if 2.0 * rho * half <= tol {
        touch
    } else {
        touch - half.copysign(reached - start)
    };
    (at >= start.min(reached) && at <= start.max(reached)).then_some(at)
}

/// A run-out rail and the side edge its end is sought on ([`crossing`]), as read.
struct SideEnd<'a> {
    body: &'a Brep,
    /// The rail's support and its face.
    support: (&'a Support, FaceId),
    /// Where the rail stands at a parameter (row PF7932).
    stands: &'a dyn Fn(f64) -> Point3,
    /// The end face, and the vertex the side edge leaves the end from.
    at: (FaceId, VertexId),
    /// The asked edge the run ends on there.
    asked: EdgeId,
    net: EndNet<'a>,
    edge: EdgeId,
    curve: &'a Curve,
    /// The edge as a line of the support's own parameters ([`line_of`]).
    line: Option<(usize, f64)>,
    interval: Extent1d,
    /// The edge's parameters at that vertex and at its far end.
    ends: [f64; 2],
    /// Whether a rail of the run was traced on past its face ([`Run::past`]).
    past: bool,
    /// The rail's parameters the crossing is sought between, the second where its trace stopped.
    span: [f64; 2],
    reach: f64,
    facing: bool,
    /// Whether the end is the near side of a cylinder that turned back ([`Window::branch`]).
    turned: bool,
}

impl SideEnd<'_> {
    /// Row `PF6877`: where a rail whose trace stopped within `tol` of the edge crossed it just before
    /// it stopped: the end is that crossing, not the stop, which may stand the tolerance off along
    /// the rail (a wedge's end 9e-6 wide, its net's grown domain ending where the rail does).
    /// `None` where the last step does not cross, or crosses the edge's line where no rail may
    /// end ([`SideEnd::admits`]: past the edge's far end, say): the stop is on the edge, and stays
    /// the end.
    fn before_stop(
        &self,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
        retried: &mut Option<scx_num::cert::Owed>,
    ) -> Result<Option<f64>, Missed> {
        let mut owed = None;
        let t = match self.last_crossing(tol, budget, stop) {
            Ok(None)
            | Err(
                Missed::NoCrossing
                | Missed::PastFar(_)
                | Missed::SecondFar
                | Missed::Crest(_)
                | Missed::Unread,
            ) => {
                return Ok(None);
            }
            Ok(Some(t)) => t,
            Err(x @ (Missed::Exhausted(_) | Missed::Stopped)) => return Err(x),
        };
        // the stop is within `tol` of the edge itself, and so must a crossing past its far end be:
        // the reach an end is found within is wider, and is no reason to leave the edge
        let p = (self.stands)(t);
        let [near, far] = self.ends;
        let to = |x: f64| (p - self.curve.point(x)).length();
        let past = match self
            .curve
            .invert_within(p, Some(&self.interval), budget, stop)
        {
            Ok(Inversion::Inside(f)) => f.at == far && f.distance > tol,
            Ok(Inversion::Outside(_)) => to(far) < to(near) && to(far) > tol,
            Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(Missed::Stopped),
            Err(_) => true,
        };
        if past {
            return Ok(None);
        }
        match self.admits(t, false, budget, stop, &mut owed) {
            // the crossing itself, on the edge or run on past the vertex along it
            Ok((at, false)) if at == t => {
                *retried = retried.or(owed);
                Ok(Some(t))
            }
            Err(x @ (Missed::Exhausted(_) | Missed::Stopped)) => Err(x),
            Ok(_)
            | Err(
                Missed::NoCrossing
                | Missed::PastFar(_)
                | Missed::SecondFar
                | Missed::Crest(_)
                | Missed::Unread,
            ) => Ok(None),
        }
    }

    /// Where the rail crossed the edge's curve in the scan's last step before it stopped, within
    /// four of `tol` of the stop.
    fn last_crossing(
        &self,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Missed> {
        let (s, _) = self.support;
        let [start, reached] = self.span;
        let from = start + (reached - start) * ((SCAN - 1) as f64 / SCAN as f64);
        let off = |t: f64, budget: &mut Budget| {
            side_of(
                s,
                (self.curve, self.line),
                (t, (self.stands)(t)),
                budget,
                stop,
            )
        };
        let (Some(a), Some(b)) = (off(from, budget)?, off(reached, budget)?) else {
            return Ok(None);
        };
        if a == 0.0 || b == 0.0 || (a > 0.0) == (b > 0.0) {
            return Ok(None);
        }
        let t = bisect(a > 0.0, [from, reached], off, budget)?;
        let point = self.stands;
        Ok(((point(t) - point(reached)).length() <= 4.0 * tol).then_some(t))
    }

    /// Whether the rail may end at `t`, a crossing of the edge's curve or, with `touches`, where
    /// it only comes nearest it, and the end there ([`crossing`]).
    fn admits(
        &self,
        t: f64,
        touches: bool,
        budget: &mut Budget,
        stop: &Stop,
        retried: &mut Option<scx_num::cert::Owed>,
    ) -> Result<(f64, bool), Missed> {
        let &SideEnd {
            body,
            support: (s, support),
            stands,
            at: (f, v),
            asked,
            net,
            edge,
            curve,
            line: _,
            interval,
            ends: [near, far],
            past,
            span,
            reach,
            facing,
            turned,
        } = self;
        // on the edge itself or its extension past the vertex (where the end face runs on over
        // the round's run-out), never past the edge's far end: there the cut is no part of the
        // end face (research 80 `BL35` Open). An inversion's foot outside the interval is the
        // curve's, not moved to the interval's end, so a foot past the far end is measured from
        // that end (never less than the true distance: a refusal, not a wrong end).
        let p = stands(t);
        let (on, past_far) = match curve.invert_within(p, Some(&interval), budget, stop) {
            // a foot at the vertex end of a bounded curve off it is the curve's clamped end, not
            // a crossing: the rail runs past the vertex (row TB16, below)
            Ok(Inversion::Inside(foot))
                if matches!(curve, Curve::Nurbs(_))
                    && foot.distance > 0.0
                    && (foot.at == near || (foot.at == far && foot.distance > reach && turned)) =>
            {
                match seam_run_on(curve, [near, far], p, reach, budget, stop)? {
                    Some(d) if tangent_seam(body, edge, v, budget, stop)?.owing(retried) => {
                        (d, None)
                    }
                    _ => {
                        return beyond(
                            body,
                            (s, support, f, v, asked),
                            net,
                            (curve, [near, far]),
                            (span, t),
                            reach,
                            budget,
                            stop,
                        );
                    }
                }
            }
            Ok(Inversion::Inside(f)) => (f.distance, None),
            // past the end nearer the point (by distance: a periodic curve's parameter wraps)
            Ok(Inversion::Outside(foot)) => {
                let to = |x: f64| (p - curve.point(x)).length();
                let (dn, df) = (to(near), to(far));
                if df < dn && !turned {
                    (df, Some(foot.distance))
                } else if let Curve::Nurbs(_) = curve
                    && let Some(d) = seam_run_on(curve, [near, far], p, reach, budget, stop)?
                    && tangent_seam(body, edge, v, budget, stop)?.owing(retried)
                {
                    (d, None)
                } else if matches!(curve, Curve::Nurbs(_)) {
                    return beyond(
                        body,
                        (s, support, f, v, asked),
                        net,
                        (curve, [near, far]),
                        (span, t),
                        reach,
                        budget,
                        stop,
                    );
                } else if past
                    && foot.distance <= reach
                    && tangent_seam(body, edge, v, budget, stop)?.owing(retried)
                {
                    // row PF1160: a rail of a run traced past a face ([`Run::past`]), on a
                    // tangent seam's own curve continued past the vertex (the pin's
                    // `run_tangent_seam_on_in_its_surface`), where the end face only touches
                    // the support: the rail ends past the end face, whose cut runs on its surface
                    // beyond the face to the touching point (row TB16's extended cut)
                    return Ok((t, true));
                } else {
                    (foot.distance, None)
                }
            }
            Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(Missed::Stopped),
            Err(_) => return Err(Missed::NoCrossing),
        };
        match past_far {
            _ if on <= reach => Ok((t, false)),
            // on the curve itself past the far end, where that end is a seam's vertex and the
            // point lies on the edge continuing `e_k` across it: the rail ends on that next piece
            // of the same two faces (the pin's `calc_rail_int_edgeuse` continued by
            // `side_edgeuse_across_seam_vertex`, the fork's 63c7962; row PF2423), which insert
            // re-ends there, as for a trace that left its face there
            Some(own)
                if own <= reach && on_side_chain(body, edge, v, &[p], reach, budget, stop)? =>
            {
                Ok((t, false))
            }
            // on the curve itself, past the far end
            Some(own) if own <= reach => Err(Missed::PastFar(t)),
            // row PF4831 (the pin's #32020 `side_edge_pieces`): a facing end's rail nearest the
            // side edge's curve past its far end, where the edge runs on across seams' vertices
            // and that nearest point lies on the pieces beyond: a crest on them
            Some(own)
                if touches
                    && facing
                    && nearest_on_pieces(body, edge, v, p, (own, reach), budget, stop)? =>
            {
                Err(Missed::Crest(t))
            }
            // row NG4 (#23675): a rail nearest the edge inside it, short of it: the edge dips
            // away from the rail, and the end is capped past the vertex there
            None if touches => Err(Missed::Crest(t)),
            _ => Err(Missed::NoCrossing),
        }
    }
}

/// Whether one of `ps` lies within `reach` of an edge that continues side edge `x` at `v`
/// across seams' vertices, inside that edge's interval ([`crate::chain::side_chain`]; the
/// pin's `calc_rail_int_edgeuse` continued by `side_edgeuse_across_seam_vertex`, the fork's
/// 63c7962): a seam is the surface's parameterisation, so a rail end past `x`'s far end
/// there is on the next edge of the same two faces.
pub(crate) fn on_side_chain(
    body: &Brep,
    x: EdgeId,
    v: VertexId,
    ps: &[Point3],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    let Ok(steps) = crate::chain::side_chain(body, x, v) else {
        return Ok(false);
    };
    for s in steps {
        let Some(EdgeShape::Curve { curve, interval }) =
            body.edge(s.next).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        for &q in ps {
            let foot = match curve.invert_within(q, None, budget, stop) {
                Ok(inv) => *inv.foot(),
                Err(CurveError::Exhausted(e)) => return Err(Missed::Exhausted(e)),
                Err(CurveError::Stopped) => return Err(Missed::Stopped),
                Err(_) => continue,
            };
            let mut at = foot.at;
            if let Some(per) = curve.domain().period() {
                at += per * ((interval.mid() - at) / per).round();
            }
            if foot.distance <= reach && interval.contains_value(at, 0.0) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A tangent seam's curve as it continues past its edge (row PF1602, pin #17723): a line, a
/// circle or an ellipse is itself, over the edge's `interval`; a rational quadratic NURBS curve
/// proved within `tol` of a circle's arc both ways ([`Curve::as_arc_by`], paid from `budget`) is that circle, over the
/// arc's angles, its start at the interval's start. A seam a boolean wrote as a NURBS arc (the
/// pin's revolved end cap whose flat side runs tangent into a torus band) then runs on as the
/// band's parameter circle it is, as the pin's `run_tangent_seam_on_in_its_surface` runs its
/// trim on along the surface's parameter line. `None` for any other curve.
///
/// # Errors
///
/// [`Missed::Exhausted`] and [`Missed::Stopped`] from the arc's proof.
pub(crate) fn seam_continued<'c>(
    curve: &'c Curve,
    interval: Extent1d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Cow<'c, Curve>, Extent1d)>, Missed> {
    Ok(match curve {
        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) => {
            Some((Cow::Borrowed(curve), interval))
        }
        Curve::Nurbs(_) => {
            let arc = curve.as_arc_by(interval, tol, &mut |work| {
                stop.check().map_err(|_| Missed::Stopped)?;
                budget.charge(work).map_err(Missed::Exhausted)
            })?;
            arc.map(|(circle, over, _)| (Cow::Owned(Curve::Circle(circle)), over))
        }
        _ => None,
    })
}

/// The distance of `p` from the NURBS side edge `curve` run on past its vertex end `near` as
/// itself, over its own domain beyond the edge's interval (`[near, far]`): where its foot
/// there is within `reach`. A tangent seam that is a net's iso line (a G2 round's seam with
/// the flat it leaves, its net built past the face) runs on past the vertex as the curve it
/// is, as a line runs on as its line: the pin's rail/edge crossing (`RailEdgeuseIntersect`,
/// `fillet_corner/topology.rs`, the nx1 end's tangent side edge) follows the seam T on as
/// itself past the vertex, and the rail's end there is the tangent end (row PF5203). `None`
/// where the domain ends at the vertex or the foot is off the run-on by more than `reach`.
fn seam_run_on(
    curve: &Curve,
    [near, far]: [f64; 2],
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let Curve::Nurbs(n) = curve else {
        return Ok(None);
    };
    let domain = n.domain();
    let past = if near < far {
        Extent1d::new(domain.min(), near)
    } else {
        Extent1d::new(near, domain.max())
    };
    let Some(past) = past.filter(|x| x.length() > 0.0) else {
        return Ok(None);
    };
    match curve.invert_within(p, Some(&past), budget, stop) {
        Ok(Inversion::Inside(foot)) if foot.distance <= reach => Ok(Some(foot.distance)),
        Ok(_) => Ok(None),
        Err(CurveError::Exhausted(x)) => Err(Missed::Exhausted(x)),
        Err(CurveError::Stopped) => Err(Missed::Stopped),
        // a foot that could not be read is never read as none (retry audit PF1219)
        Err(_) => Err(Missed::Unread),
    }
}

/// Whether side edge `x`'s faces meet tangentially at `v` ([`crate::corner::tangent_at`],
/// with the proof it owes).
fn tangent_seam(
    body: &Brep,
    x: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, Missed> {
    crate::corner::tangent_at(body, x, v, budget, stop).map_err(|e| match e {
        TraceError::Exhausted(x) => Missed::Exhausted(x),
        _ => Missed::Stopped,
    })
}

/// Where support `s`'s rail crosses the edge `curve` on it inside `[a, b]`: the module's
/// root of the signed side `g`, bisected to the parameter's resolution. An open end's rail
/// ends there, on its free edge (row `BCE5-1`, the pin's fillet vertex on its side edge that
/// `calc_fillet_end_with_lookup` starts from).
///
/// # Errors
///
/// [`Missed::NoCrossing`] where `g` is read with one sign at both ends (decided: no crossing
/// that the bracket holds by the sign rule); [`Missed::Unread`] where `g` is not read at an
/// end or inside (undecided); [`Missed::Exhausted`] and [`Missed::Stopped`].
pub(crate) fn across(
    s: &Support,
    curve: &Curve,
    [a, b]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Missed> {
    budget.charge(1).map_err(Missed::Exhausted)?;
    // a side not read is undecided, never no crossing
    let side = |t: f64, budget: &mut Budget| {
        side(s, (curve, None), t, budget, stop)?
            .ok_or(Missed::Unread)
            .map(Some)
    };
    let ga = side(a, budget)?.ok_or(Missed::Unread)?;
    let gb = side(b, budget)?.ok_or(Missed::Unread)?;
    if ga == 0.0 {
        return Ok(a);
    }
    if gb == 0.0 {
        return Ok(b);
    }
    if (ga > 0.0) == (gb > 0.0) {
        return Err(Missed::NoCrossing);
    }
    bisect(ga > 0.0, [a, b], side, budget)
}

/// The root of `g` in `[a, b]`, where its sign at `a` is `positive` and it changes by `b`,
/// bisected [`HALVINGS`] times.
fn bisect(
    positive: bool,
    [mut a, mut b]: [f64; 2],
    mut g: impl FnMut(f64, &mut Budget) -> Result<Option<f64>, Missed>,
    budget: &mut Budget,
) -> Result<f64, Missed> {
    for _ in 0..HALVINGS {
        let m = 0.5 * (a + b);
        if m == a || m == b {
            break;
        }
        let x = g(m, budget)?.ok_or(Missed::NoCrossing)?;
        if x == 0.0 {
            return Ok(m);
        }
        if (x > 0.0) == positive {
            a = m;
        } else {
            b = m;
        }
    }
    Ok(0.5 * (a + b))
}

/// Where `g`, on the side `positive` at `a` and `b`, comes least far onto that side in
/// `[a, b]`, by golden section over [`HALVINGS`] steps (it falls then rises there: the scan's
/// least sample is inside it). Past the edge, it is where `g` runs farthest onto the other.
fn least(
    [mut a, mut b]: [f64; 2],
    positive: bool,
    mut g: impl FnMut(f64, &mut Budget) -> Result<Option<f64>, Missed>,
    budget: &mut Budget,
) -> Result<f64, Missed> {
    const R: f64 = 0.618_033_988_749_894_8;
    let sign = if positive { 1.0 } else { -1.0 };
    let mut size = |t: f64, budget: &mut Budget| -> Result<f64, Missed> {
        Ok(sign * g(t, budget)?.ok_or(Missed::NoCrossing)?)
    };
    let (mut c, mut d) = (b - R * (b - a), a + R * (b - a));
    let (mut gc, mut gd) = (size(c, budget)?, size(d, budget)?);
    for _ in 0..HALVINGS {
        if gc < gd {
            (b, d, gd) = (d, c, gc);
            c = b - R * (b - a);
            gc = size(c, budget)?;
        } else {
            (a, c, gc) = (c, d, gd);
            d = a + R * (b - a);
            gd = size(d, budget)?;
        }
    }
    Ok(0.5 * (a + b))
}

/// Row `TB16`: the parameter in `[a, b]` where support `s`'s rail crosses the surface `fs`
/// (the end face's, continued past its face): the sign change of the rail point's side of
/// `fs` ([`side_of_surface`]) found by the module's scan and bisected.
fn on_surface(
    s: &Support,
    fs: &Surface,
    [a, b]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Missed> {
    let side = |t: f64, budget: &mut Budget| side_of_surface(s, fs, t, budget, stop);
    let at = |i: usize| a + (b - a) * (i as f64 / SCAN as f64);
    let mut lo = (a, side(a, budget)?.ok_or(Missed::NoCrossing)?);
    for i in 1..=SCAN {
        let t = at(i);
        let g = side(t, budget)?.ok_or(Missed::NoCrossing)?;
        if g == 0.0 {
            return Ok(t);
        }
        if (g > 0.0) != (lo.1 > 0.0) {
            return bisect(lo.1 > 0.0, [lo.0, t], side, budget);
        }
        lo = (t, g);
    }
    Err(Missed::NoCrossing)
}

/// [`on_surface`], and where it finds no crossing, the first of two within one step of its scan
/// (row `PF7884`: a chamfer past a split support that all but grazes the end). The side is read where
/// the rail comes nearest to `fs` beside the scan's least sample ([`least`]); a dip through `fs` by
/// more than `deep` is a crossing, one within it a graze, which ends nothing.
///
/// For the leaves and the ends of [`crate::plan`]'s split support alone: the other searches take a
/// rail that starts on `fs` and stays by it for no crossing, and choose their end by that.
fn dips_through(
    s: &Support,
    fs: &Surface,
    [a, b]: [f64; 2],
    deep: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Missed> {
    match on_surface(s, fs, [a, b], budget, stop) {
        Err(Missed::NoCrossing) => {}
        found => return found,
    }
    let side = |t: f64, budget: &mut Budget| side_of_surface(s, fs, t, budget, stop);
    let at = |i: usize| a + (b - a) * (i as f64 / SCAN as f64);
    let first = side(a, budget)?.ok_or(Missed::NoCrossing)?;
    let mut nearest = (0, first.abs());
    for i in 1..=SCAN {
        let g = side(at(i), budget)?.ok_or(Missed::NoCrossing)?.abs();
        if g < nearest.1 {
            nearest = (i, g);
        }
    }
    let positive = first > 0.0;
    let from = at(nearest.0.saturating_sub(1));
    let t = least(
        [from, at((nearest.0 + 1).min(SCAN))],
        positive,
        side,
        budget,
    )?;
    let g = side(t, budget)?.ok_or(Missed::NoCrossing)?;
    if (g > 0.0) == positive || g.abs() <= deep {
        return Err(Missed::NoCrossing);
    }
    bisect(positive, [from, t], side, budget)
}

/// Whether rail `k` of `run` crosses end face `f`'s surface, continued past the face, over
/// `[a, b]` of its trace: the pin's search for the rail's end on that surface
/// (`rail_crossing_nearest`), whose failure is the corner's vertices failing.
pub(crate) fn meets_end_surface(
    run: &Run,
    k: usize,
    body: &Brep,
    f: FaceId,
    [a, b]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Missed> {
    Ok(end_surface_crossing(run, k, body, f, [a, b], budget, stop)?.is_some())
}

/// Where rail `k` of `run` first crosses end face `f`'s surface, continued past the face,
/// over `[a, b]` of its trace ([`meets_end_surface`]'s search); `None` where it does not.
pub(crate) fn end_surface_crossing(
    run: &Run,
    k: usize,
    body: &Brep,
    f: FaceId,
    [a, b]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let Some(s) = run.blend().supports().get(k) else {
        return Ok(None);
    };
    let written = run.end_sheet(usize::from(a < b));
    let fs = match continued(body, f, written, budget, stop) {
        Ok(fs) => fs,
        Err(m @ (Missed::Exhausted(_) | Missed::Stopped)) => return Err(m),
        Err(_) => return Ok(None),
    };
    match on_surface(s, &fs, [a, b], budget, stop) {
        Ok(t) => Ok(Some(t)),
        Err(Missed::NoCrossing) => Ok(None),
        Err(m) => Err(m),
    }
}

/// [`end_surface_crossing`] by [`dips_through`]: a dip through the surface within one step of the
/// scan is a crossing too.
pub(crate) fn end_surface_dip(
    run: &Run,
    k: usize,
    body: &Brep,
    f: FaceId,
    span: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let Some(s) = run.blend().supports().get(k) else {
        return Ok(None);
    };
    let written = run.end_sheet(usize::from(span[0] < span[1]));
    let fs = match continued(body, f, written, budget, stop) {
        Ok(fs) => fs,
        Err(m @ (Missed::Exhausted(_) | Missed::Stopped)) => return Err(m),
        Err(_) => return Ok(None),
    };
    let deep = body.resolution().approx().mm();
    match dips_through(s, &fs, span, deep, budget, stop) {
        Ok(t) => Ok(Some(t)),
        Err(Missed::NoCrossing) => Ok(None),
        Err(m) => Err(m),
    }
}

/// Where rail `k` of `run` crosses end face `f`'s surface, continued past the face, nearest
/// `vertex` over the span of its trace (row `PF6777`; the pin's `rail_crossing_nearest`); `None`
/// where it does not.
pub(crate) fn end_surface_nearest(
    run: &Run,
    k: usize,
    body: &Brep,
    f: FaceId,
    (vertex, span): (Point3, [f64; 2]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let Some(s) = run.blend().supports().get(k) else {
        return Ok(None);
    };
    let fs = continued(body, f, None, budget, stop)?;
    match nearest_on_surface(s, &fs, span, vertex, budget, stop) {
        Ok(t) => Ok(Some(t)),
        Err(Missed::NoCrossing) => Ok(None),
        Err(m) => Err(m),
    }
}

/// Row `PF7421` (the pin's #34329): where leave `l` of `run`, at its end vertex `v`, crosses the
/// far side of a round end face whose arc turned back ([`near_branch`]), the run-out the rail has
/// instead, as the end face and the side edge that turned back, whose end is carried on past the
/// vertex; `None` for any other leave.
///
/// The end face's edge on the rail's support leaves `v` away from the rail (the plate whose left
/// side is an arc of more than half a turn, its bottom edge blended), so the rail met on that edge
/// further on is met behind a lobe of the support that is no part of the end. The end is that
/// face carried on past `v` the other way. A trace too short to reach the far side runs out
/// there and ends so ([`crossing`]); this reads one that reached it the same way, so the end does
/// not hang on how far the trace runs. The rail runs out where it left, and [`crossing`] reads its
/// end about the near crossing alone. Where the run holds no point of the near side (a plate
/// shorter than the round face is wide), the end is refused by name ([`crate::GeomError::RunOut`]),
/// not cut behind the lobe.
///
/// A leave past the chord's middle onto any other face is the same (row `PF7728`): a rail that
/// passes the lobe without meeting the arc leaves the support over whatever lies beyond it (the
/// tilted nose's, over the block's bottom), and is behind the end all the same.
///
/// # Errors
///
/// The budget's and the stop's: nothing else leaves the question open.
pub(crate) fn turned_away(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, EdgeId)>, Halt> {
    let k = l.rail();
    let Some(f) = runs_out_onto(body, v, run.at_vertex(body, v), &run.faces()) else {
        return Ok(None);
    };
    let Ok((_, [t0, t1])) = run.along(body).and_then(|e| e.curve(body)) else {
        return Ok(None);
    };
    // past the vertex along the spine, on the rail's last parameter on its face
    let [lo, hi] = l.t();
    let (t_v, inside) = if l.end() == 0 { (t0, hi) } else { (t1, lo) };
    let past = inside - t_v;
    if past == 0.0 || (past < 0.0) != (l.end() == 0) {
        return Ok(None);
    }
    let (Some(s), Some(&support)) = (run.blend().supports().get(k), run.faces().get(k)) else {
        return Ok(None);
    };
    let Some((side, _)) = support_edge(body, v, run.at_vertex(body, v), support) else {
        return Ok(None);
    };
    let at = s.surface().point(s.rail().point(inside));
    // a leave on the near side itself: the trimmed face is there, and is the end as it stands
    let near = match near_branch(body, run, (k, f), (side, v), t_v, budget, stop)? {
        Some(Meets::At(branch)) => branch.is_near(at),
        Some(Meets::Misses {
            vertex,
            way,
            middle,
        }) => {
            let at = (at - vertex).dot(way);
            at.abs() < middle.abs() || at * middle < 0.0
        }
        None => return Ok(None),
    };
    Ok((!near).then_some((f, side)))
}

/// How the rail of [`near_branch`]'s family meets the end face carried on.
#[derive(Debug, Clone, Copy)]
enum Meets {
    /// It passes through it.
    At(Branch),
    /// It does not, or the body's accuracy does not tell: the blend is wider there than the
    /// cylinder reaches, and nothing carried on from the vertex ends it (row `PF7728`). Where the
    /// rail passes nearest the cylinder's axis, along `way` from `vertex`. On another face, two
    /// crossings may also compete ([`on_trim`]), and the place is where the trim comes nearest the
    /// rail.
    Misses {
        vertex: Point3,
        way: Vec3,
        middle: f64,
    },
}

/// The two points where a straight rail meets the round surface an end face carries on
/// ([`near_branch`]), as distances along the blended edge from its end vertex.
#[derive(Debug, Clone, Copy)]
struct Branch {
    vertex: Point3,
    way: Vec3,
    /// The one the blend ends at: the cylinder carried on from the vertex.
    near: f64,
    /// The other: the cylinder's far side. On another face the next one out of the body, infinite
    /// where there is none.
    far: f64,
    /// The next one on the other side of `near`, infinite where there is none.
    inner: f64,
    /// How far from `near` the rail's own crossing may be read.
    within: f64,
}

impl Branch {
    /// How far along the blended edge from its vertex `p` lies.
    fn along(&self, p: Point3) -> f64 {
        (p - self.vertex).dot(self.way)
    }

    /// Whether the rail's point `p` lies nearer the near crossing than any other. That it is that
    /// crossing, it doesn't say ([`Self::is_at`]).
    fn is_near(&self, p: Point3) -> bool {
        let at = self.along(p);
        let to = |x: f64| (at - x).abs();
        to(self.near) < to(self.far) && to(self.near) < to(self.inner)
    }

    /// Whether the rail's crossing read at `p` is the near one, as well as that is known.
    fn is_at(&self, p: Point3) -> bool {
        self.is_near(p) && (self.along(p) - self.near).abs() <= self.within
    }

    /// The part of the rail about the near crossing: from the chord's middle to as far the other
    /// side of the crossing, or half way to a crossing there, within `[inner, out]`, the rail's other end and where its trace
    /// stopped; `along` is [`Self::along`] of the rail's point at a parameter. Where the trace
    /// stopped decides nothing else, on the far crossing or anywhere past the middle. `None` where
    /// the near crossing is not between the two ends found.
    ///
    /// The rail is straight and runs one way, so `along` takes each value once.
    fn window(
        &self,
        along: impl Fn(f64) -> f64,
        [inner, out]: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Option<[f64; 2]>, Missed> {
        let rises = along(out) > along(inner);
        let mut at = |to: f64| {
            let short = |t: f64| (along(t) < to) == rises;
            if !short(inner) {
                Ok(inner)
            } else if short(out) {
                Ok(out)
            } else {
                let side = |t: f64, _: &mut Budget| Ok(Some(if short(t) { 1.0 } else { -1.0 }));
                bisect(true, [inner, out], side, budget)
            }
        };
        // a crossing known to `within` is looked for no further off: past its face's end the side
        // edge's own curve, which the rail is read against, may be another curve than the face's
        let room = 100.0 * self.within;
        let [out, inward] =
            [self.far, self.inner].map(|x| (0.5 * (x - self.near)).clamp(-room, room));
        let other = if inward.abs() < out.abs() {
            inward
        } else {
            -out
        };
        let ends = [at(self.near + other)?, at(self.near + out)?];
        let [a, b] = ends.map(|t| along(t) - self.near);
        Ok(((a <= 0.0 && b >= 0.0) || (a >= 0.0 && b <= 0.0)).then_some(ends))
    }
}

/// Row `PF7421`: where rail `k` of `run` meets end face `f`, carried on past `v`, for the one family
/// whose end can lie behind a face that turned back; `None` for every other end.
///
/// The family: a straight edge between two planes, blended at one size all along, ending at `v` on
/// a curved face, whose edge `x` with the rail's support is curved and leaves `v` away from the
/// rail. A net counts as the plane or the round face it is proved to be, the round one over its
/// surface carried on as well ([`carried_solid`]), which is where the end is read.
///
/// On a cylinder, a cone or a ball the crossing is certain (a cone and a ball: issue 3389): at a size
/// growing from nothing to the asked one the rail is a line moving parallel to itself, from the edge
/// to where it is. The inside of a cylinder, a ball or one nappe of a cone is convex, so if the first
/// and the last of these lines pass through it, all between do, and none touches its wall: each
/// meets it once going in and once coming out, and the two never change places. A line that goes into
/// a cone and never comes out (steeper than its sides) is left out. The vertex is one of the two on
/// the first line, so the end is the same one on the last. The first line is held to pass through
/// the solid thinner by the body's accuracy, and for a net the last too, so neither the net's
/// deviation nor the vertex's place can change which one it is. Where the first does and the last
/// does not, the end is refused by name ([`Meets::Misses`]).
///
/// On any other face the crossings have no such order, and the end is read off the face's trim from
/// the vertex to the rail ([`on_trim`]).
///
/// perf: closed form on analytic faces; a net costs a recognition for each of the three faces, and a
/// face of another kind one to three plane sections.
fn near_branch(
    body: &Brep,
    run: &Run,
    (k, f): (usize, FaceId),
    (x, v): (EdgeId, VertexId),
    t_v: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meets>, Halt> {
    let sole = run.at_vertex(body, v);
    // topology and the kinds first
    if end_at(body, sole, v).is_none()
        || runs_out_onto(body, v, sole, &run.faces()) != Some(f)
        || matches!(run.blend().size(), scx_surface::blend::Size::Law(_))
        || run.blend().supports().iter().any(|s| s.lead().is_some())
        || !matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(x) if !matches!(x, Surface::Plane(_))
        )
    {
        return Ok(None);
    }
    let (Some(s), Some(edge), Some(side), Some(vertex)) = (
        run.blend().supports().get(k),
        body.edge(sole),
        body.edge(x),
        body.vertex(v),
    ) else {
        return Ok(None);
    };
    let (
        EdgeShape::Curve { curve, interval },
        EdgeShape::Curve {
            curve: arc,
            interval: over,
        },
    ) = (edge.shape(), side.shape())
    else {
        return Ok(None);
    };
    let approx = body.resolution().approx();
    let Some(acc) = Accuracy::new(approx) else {
        return Ok(None);
    };
    let Some((_, way)) = crate::flat::line_of(curve, *interval, approx.mm()) else {
        return Ok(None);
    };
    let beside = s.surface().point(s.rail().point(t_v));
    if crate::flat::line_of(arc, *over, approx.mm()).is_some()
        || !leaving(body, x, v)
            .is_some_and(|out| out.dot(beside - vertex.point()) < -body.resolution().zone().mm())
    {
        return Ok(None);
    }
    // both supports are the edge's own faces, and planes
    for g in run.faces() {
        if !edge.fins().any(|fin| fin.face == g)
            || crate::flat::proved_plane(body, g, acc, budget, stop)?.is_none()
        {
            return Ok(None);
        }
    }
    let Some(solid) = carried_solid(body, f, budget, stop)? else {
        // the edge's other end, along it from the vertex
        let [a, b] = [edge.start(), edge.end()].map(|x| (x.point() - vertex.point()).dot(way));
        let inward = a + b;
        let inward = way * inward.signum();
        return on_trim(body, f, [vertex.point(), beside], inward, budget, stop);
    };
    // how far the solid's wall may stand from the end face, and the vertex from it
    let slack = 2.0 * approx.mm() + crate::chain::accuracy(body, side);
    // half the way through the solid and its middle, along the edge from the vertex's own station,
    // of the line through `p`
    let chord = |p: Point3, solid: Option<EndSolid>| {
        let [lo, hi] = solid?.chord(p, way)?;
        (lo.is_finite() && hi.is_finite()).then_some((0.5 * (lo + hi), 0.5 * (hi - lo)))
    };
    let Some((mid, _)) = chord(vertex.point(), solid.thinner(slack)) else {
        return Ok(None);
    };
    let off = solid.off(vertex.point());
    if !off.is_some_and(|off| off.abs() <= slack) || mid == 0.0 {
        return Ok(None);
    }
    // the rail's own line meets the end face's own surface or does not; a net is told from it only
    // as near as it is proved (a chamfer 1e-5 short of the limit builds on the cylinder itself)
    let own = body
        .face(f)
        .is_some_and(|x| !matches!(x.surface(), Surface::Nurbs(_)));
    let thinner = if own {
        Some(solid)
    } else {
        solid.thinner(slack)
    };
    let from = (beside - vertex.point()).dot(way);
    let (Some(_), Some((m, half))) = (chord(beside, thinner), chord(beside, Some(solid))) else {
        // the vertex's own line, along the same way, passes through, so there is such a place
        return Ok(solid.deepest(beside, way).map(|t| Meets::Misses {
            vertex: vertex.point(),
            way,
            middle: from + t,
        }));
    };
    // the vertex is where its line comes out (its middle behind it) or goes in
    let out = if mid < 0.0 { half } else { -half };
    Ok(Some(Meets::At(Branch {
        vertex: vertex.point(),
        way,
        near: from + m + out,
        far: from + m - out,
        inner: if out > 0.0 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        },
        within: f64::INFINITY,
    })))
}

/// [`near_branch`] on an end face that is no cylinder, cone or ball (row `PF12742`): a barrel, an
/// oval, a wall turned or drawn from a spline. The blend's end is where the face's own trim, carried
/// on from the vertex over the support, first reaches the rail's line ([`crate::end_trim`]), read
/// at the asked size alone.
///
/// - Reached by a simple trim: [`Meets::At`], with the next places beside it where the face meets the
///   line, whichever part of the face they are on.
/// - Not reached so, and the line meets the face in two places or more: they compete, and nothing
///   tells which is the end. [`Meets::Misses`], refused by name. So is a trim that turns back over the
///   edge while the line meets the face nowhere: the blend is wider than the face. And so is one that
///   goes back over the edge inside the body on its way to the rail: it cuts the edge in pieces, and a
///   chamfer built there was no valid body.
/// - Read, but as well one way as another ([`Trim::Unsure`]): refused by name too.
/// - Else `None`: the trim couldn't be read, or the one place there is isn't shown to be on it. The
///   end is read as at any other face, and the cut has to pass its own checks.
///
/// A small face may end short of the rail, so it is carried on by up to sixteen times its own size.
///
/// perf: a plane section of the face, up to three where its trim ends on the rim
fn on_trim(
    body: &Brep,
    f: FaceId,
    [vertex, beside]: [Point3; 2],
    inward: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Meets>, Halt> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let over = beside - vertex;
    let over = over - inward * over.dot(inward);
    let rail = Rail {
        vertex,
        inward,
        over,
        reach: body.span() + over.length(),
    };
    let mut lost = None;
    for grow in [1.0, 4.0, 16.0] {
        let carried = carried_on_by(face, grow);
        let (surface, on) = match &carried {
            Some((surface, on)) => (surface, *on),
            None => match round_the_vertex(face.surface(), vertex, budget, stop)? {
                Some(on) => (face.surface(), on),
                None => return Ok(None),
            },
        };
        match end_trim::trim((surface, &on), &rail, body.resolution(), budget, stop)? {
            None => break,
            Some(Trim::Unsure) => {
                return Ok(Some(Meets::Misses {
                    vertex,
                    way: inward,
                    middle: 0.0,
                }));
            }
            Some(Trim::End {
                near,
                others: [far, inner],
                within,
            }) => {
                return Ok(Some(Meets::At(Branch {
                    vertex,
                    way: inward,
                    near,
                    far,
                    inner,
                    within,
                })));
            }
            Some(Trim::Lost {
                met,
                middle,
                rim,
                back,
                parted,
            }) => {
                lost = (met > 1 || parted || (met == 0 && back)).then_some(Meets::Misses {
                    vertex,
                    way: inward,
                    middle,
                });
                if !rim || carried.is_none() {
                    break;
                }
            }
        }
    }
    Ok(lost)
}

/// The whole of a closed surface, in a box about `p`'s foot on it, so that a curve through `p` isn't
/// cut at a seam beside it: one period where it closes, else as far as it goes (a barrel's arc,
/// turned about an axis that its circle crosses). `None` for a surface without an end.
fn round_the_vertex(
    s: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, Halt> {
    let at = match s.invert(p, None, None, budget, stop) {
        Ok(i) => i.into_foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(None),
    };
    let domain = s.domain();
    let over = |d: &ParamDomain, at: f64| match (d.period(), d) {
        (Some(turn), _) => Extent1d::new(at - 0.5 * turn, at + 0.5 * turn),
        (None, ParamDomain::Bounded(b)) => Some(*b),
        _ => None,
    };
    Ok(over(&domain.u, at.x)
        .zip(over(&domain.v, at.y))
        .map(|(u, v)| Extent2d::from_intervals(u, v)))
}

/// The end of a rail `s` (on face `support`) that runs past the vertex `v` along its edge on
/// the end face `f` (`curve`, its vertex end at `near`), crossed at `t` of the scan `span`.
/// Where the support's own seam ends at `v` (a closed face whose seam runs on from the
/// vertex, as the end face's edge does: the pin's seam side, #2843, the end face picked from
/// the side edge that is not the seam) the rail crosses the seam there, and ends on it where
/// the end face's surface, continued past the face, holds that point to the reach (the pin's
/// end face extended over the seam, `finish_nx1_end`); a point off either refuses. Else
/// [`past_vertex`]'s crossing of the end face's surface.
#[allow(clippy::too_many_arguments)]
fn beyond(
    body: &Brep,
    (s, support, f, v, e): (&Support, FaceId, FaceId, VertexId, EdgeId),
    net: EndNet<'_>,
    (curve, [near, far]): (&Curve, [f64; 2]),
    (span, t): ([f64; 2], f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, bool), Missed> {
    let Some(seam) = side_seam(body, support, v, e) else {
        return past_vertex(
            body,
            s,
            f,
            net,
            curve,
            [near, far],
            span,
            reach,
            budget,
            stop,
        )
        .map(|t| (t, true));
    };
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        return Err(Missed::NoCrossing);
    };
    let p = s.surface().point(s.rail().point(t));
    let on = match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(Inversion::Inside(foot)) => foot.distance,
        Err(CurveError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(Missed::Stopped),
        Ok(Inversion::Outside(_)) | Err(_) => return Err(Missed::NoCrossing),
    };
    let fs = continued(body, f, net.written, budget, stop)?;
    let off = match fs.invert(p, None, None, budget, stop) {
        Ok(i) => (p - i.into_foot().point).length(),
        Err(SurfaceError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(Missed::Stopped),
        Err(_) => return Err(Missed::NoCrossing),
    };
    // past the end face, on its surface continued: the rib is cut on it there (row TB16)
    if on <= reach && off <= reach {
        Ok((t, true))
    } else {
        Err(Missed::NoCrossing)
    }
}

/// The seam in the run-out end of `e` at `v` ([`end_face`]'s, the pin's seam side, #2843): a
/// support's own seam ending at `v`, which re-ends where its rail crosses it. `None` where the
/// end is no run-out end or no seam is in it.
pub(crate) fn seam_in_end(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<EdgeId> {
    end_face(body, plan, v, e)?;
    let (run, _) = run_of(plan, e)?;
    run.faces()
        .iter()
        .find_map(|&s| side_seam(body, s, v, e).map(scx_brep::Edge::id))
}

/// Whether edge `x` runs on into edge `y` at their common vertex `v`: they leave `v`
/// opposite ways, within the kernel's angle (`PARALLEL_ANGLE_RAD`, the pin's
/// `SM_ANG_TOL_RAD`).
pub(crate) fn runs_on(body: &Brep, x: EdgeId, y: EdgeId, v: VertexId) -> bool {
    match (leaving(body, x, v), leaving(body, y, v)) {
        (Some(a), Some(b)) => a.dot(b) <= -fmath::cos(PARALLEL_ANGLE_RAD),
        _ => false,
    }
}

/// [`own_seam`] where the seam is an edge of the end of `e`: a ball's at its pole or along `e` is not ([`crate::ball_seam`]).
fn side_seam(body: &Brep, face: FaceId, v: VertexId, e: EdgeId) -> Option<scx_brep::Edge<'_>> {
    own_seam(body, face, v).filter(|x| crate::ball_seam::at_end(body, v, x.id(), e).is_none())
}

/// The edge at `v` whose two fins are both on `face`: the face's own seam ending there.
pub(crate) fn own_seam(body: &Brep, face: FaceId, v: VertexId) -> Option<scx_brep::Edge<'_>> {
    let mut seams = body.vertex(v)?.edges().filter(|x| {
        let mut fins = x.fins();
        matches!((fins.next(), fins.next(), fins.next()), (Some(a), Some(b), None) if a.face == face && b.face == face)
    });
    let seam = seams.next()?;
    seams.next().is_none().then_some(seam)
}

/// The crossing of a rail that runs past vertex end `near` of a bounded side-edge curve
/// (its other end `far`), which has no continuation of its own: the rail's crossing with
/// the end face `f`'s surface, the side edge continued past the vertex as where its faces
/// meet (row `TB16`; the pin's `RailXExtendedEdgeuse`, `fillet_executive/session.rs`), the
/// one of the scan `span` nearest the vertex (the pin's `calc_rail_int_end_surface`, by
/// `rail_crossing_nearest`). It is kept within `reach` of the vertex, or past the vertex,
/// ahead of it along the edge's way out (row PF541: a rail far off a sharp edge crosses
/// the end face's surface as far off the vertex, and Insert continues the side edge to it,
/// `extend_past`). A crossing behind the vertex is on the edge's own side, no continuation
/// of it, and a straight edge's is its line's, left to the exact routes: both refused as no
/// crossing, as before.
#[allow(clippy::too_many_arguments)]
fn past_vertex(
    body: &Brep,
    s: &Support,
    f: FaceId,
    net: EndNet<'_>,
    curve: &Curve,
    [near, far]: [f64; 2],
    span: [f64; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Missed> {
    let vertex = curve.point(near);
    // row PF7438: the first crossing, where the plan proved it, not the nearest the scan sees
    let t = if let Some(exit) = net.exit {
        exit.at()
    } else {
        let fs = continued(body, f, net.written, budget, stop)?;
        nearest_on_surface(s, &fs, span, vertex, budget, stop)?
    };
    let off = s.surface().point(s.rail().point(t)) - vertex;
    if off.length() <= reach {
        return Ok(t);
    }
    // a straight side edge written as a spline (scx's own guard, not the pin's): its faces
    // continued meet along its line, which the exact route builds where they are planes
    // written as splines, blended as planes after the run-out (row PF835); the marched
    // continuation, sampled, is kept for a curved edge, which has no exact route
    if curve.as_line().is_some() {
        return Err(Missed::NoCrossing);
    }
    // the edge's way out at the vertex: its tangent there, turned away from its far end
    let (side, sign) = if far > near {
        (Approach::Above, -1.0)
    } else {
        (Approach::Below, 1.0)
    };
    let Some(tau) = curve.tangent_dir(near, side) else {
        return Err(Missed::NoCrossing);
    };
    if sign * off.dot(Vec3::from(tau)) > reach {
        Ok(t)
    } else {
        Err(Missed::NoCrossing)
    }
}

/// End face `f`'s surface continued past the face: the one continuation the rib is cut on
/// and the face takes on ([`scx_surface::extend`], as geom's end box), so a rail end found
/// on it lies on the surface the cut runs over. A NURBS or procedural surface is carried on
/// by its own end pieces over the face's uv box grown by its own size on every side (the
/// same surface bit for bit on its domain); an analytic kind is its own continuation, and a
/// continuation refused leaves the surface as it is. A foot on the face's bounded surface
/// alone stops at the domain's edge, so the side read past it was the tangent plane's
/// there, which no surface carries (blend-corner-ends slice 20: a cubic end face's rail end
/// 0.24 off the cut's continuation, its rib refused).
///
/// A NURBS continuation proved within the approximation tolerance of a plane over the whole
/// grown box ([`scx_surface::recognize`]'s certificate, as [`crate::flat::proved_plane`]
/// reads a wall over its face) is read as that plane: a wall written as a net, as a loft
/// writes it, is a plane continued, and every point read on it is then a closed form, where
/// the net's certified foot search refines its patches at each read (row PF1182: the 1080
/// sloped basin's run-out reads were 2.3x the case's cost before the net was continued).
///
/// Row `PF7438`: at an end the plan ran a rail out through a net, `written` is that net
/// ([`Run::end_sheet`]), and it is read as it is: no plane stands in for it.
fn continued<'a>(
    body: &'a Brep,
    f: FaceId,
    written: Option<&'a Surface>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cow<'a, Surface>, Missed> {
    if let Some(net) = written {
        return Ok(Cow::Borrowed(net));
    }
    let face = body.face(f).ok_or(Missed::NoCrossing)?;
    let Some((surface, to)) = carried_on(face) else {
        return Ok(Cow::Borrowed(face.surface()));
    };
    let acc = Accuracy::new(body.resolution().approx());
    if let (Surface::Nurbs(_), Some(acc)) = (&surface, acc) {
        match recognize(&surface, &to, acc, budget, stop) {
            Ok(Some(Recognized {
                surface: plane @ Surface::Plane(_),
                deviation,
                ..
            })) if deviation <= acc.length() => return Ok(Cow::Owned(plane)),
            Err(SurfaceError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(Missed::Stopped),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(Cow::Owned(surface))
}

/// A NURBS or procedural face's surface carried on over its uv box grown by its own size on
/// every side, and that grown box: [`continued`]'s surface, as it is written. `None` for an
/// analytic kind, its own continuation, and where it is not carried on.
fn carried_on(face: scx_brep::Face<'_>) -> Option<(Surface, Extent2d)> {
    carried_on_by(face, 1.0)
}

/// [`carried_on`], the box grown by `grow` times its own size on every side.
fn carried_on_by(face: scx_brep::Face<'_>, grow: f64) -> Option<(Surface, Extent2d)> {
    let fs = face.surface();
    if !matches!(fs, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return None;
    }
    let to = face.uv_box()?.expanded_relative(grow)?;
    // a net's pole is not passed (row PF9540)
    let to = scx_surface::short_of_poles(fs, to);
    let e = scx_surface::extend(fs, to).ok()?;
    Some((e.surface, to))
}

/// The solid of the cylinder, cone or ball end face `f` is, carried on past the face: its own, or
/// the one its net carried on ([`carried_on`]) is proved within the approximation tolerance of over
/// the whole grown box.
/// `None` for any other face.
fn carried_solid(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EndSolid>, Halt> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let round = |s: &Surface| match s {
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => EndSolid::of(s),
        _ => None,
    };
    if let Some(solid) = round(face.surface()) {
        return Ok(Some(solid));
    }
    let (Some((net @ Surface::Nurbs(_), to)), Some(acc)) =
        (carried_on(face), Accuracy::new(body.resolution().approx()))
    else {
        return Ok(None);
    };
    match recognize(&net, &to, acc, budget, stop) {
        Ok(Some(Recognized {
            surface, deviation, ..
        })) if deviation <= acc.length() => Ok(round(&surface)),
        Err(SurfaceError::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(Halt::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// Row `PF7438`: where support `s`'s rail first crosses NURBS end face `f`'s surface, carried on
/// past the face ([`carried_on`]), between its parameters `ts` (on the edge, and the last on its
/// face), the rail known to `clear`; the proof is [`crate::end_sheet`]'s, on the net as written,
/// and no plane is read off it. `None` where the face is no NURBS face or no first crossing is
/// proved.
///
/// # Errors
///
/// [`Missed::Exhausted`] or [`Missed::Stopped`] where the proof runs out or is stopped.
pub(crate) fn exit_net(
    body: &Brep,
    f: FaceId,
    ([vertex, edge], tol): ([Point3; 2], f64),
    s: &Support,
    (ts, clear): ([f64; 2], f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SheetExit>, Missed> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let (Some((sheet @ Surface::Nurbs(_), over)), Some(own)) = (carried_on(face), face.uv_box())
    else {
        return Ok(None);
    };
    let Some(foot) = crate::end_sheet::foot_of(&sheet, vertex, tol, budget, stop)? else {
        return Ok(None);
    };
    let end = Sheet {
        net: &sheet,
        over,
        face: own,
        foot,
    };
    crate::end_sheet::first_exit(s, ts, (edge, clear), &end, budget, stop)
}

/// The parameter in `[a, b]` where support `s`'s rail crosses the surface `fs` nearest
/// `vertex`: every sign change of the scan ([`on_surface`]'s) bisected, the nearest kept.
fn nearest_on_surface(
    s: &Support,
    fs: &Surface,
    [a, b]: [f64; 2],
    vertex: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Missed> {
    let side = |t: f64, budget: &mut Budget| side_of_surface(s, fs, t, budget, stop);
    let at = |i: usize| a + (b - a) * (i as f64 / SCAN as f64);
    let off = |t: f64| (s.surface().point(s.rail().point(t)) - vertex).length();
    let mut best: Option<(f64, f64)> = None;
    let mut keep = |t: f64| {
        let d = off(t);
        if best.is_none_or(|(_, e)| d < e) {
            best = Some((t, d));
        }
    };
    let mut lo = (a, side(a, budget)?.ok_or(Missed::NoCrossing)?);
    if lo.1 == 0.0 {
        keep(a);
    }
    for i in 1..=SCAN {
        let t = at(i);
        let g = side(t, budget)?.ok_or(Missed::NoCrossing)?;
        if g == 0.0 {
            keep(t);
        } else if lo.1 != 0.0 && (g > 0.0) != (lo.1 > 0.0) {
            keep(bisect(lo.1 > 0.0, [lo.0, t], side, budget)?);
        }
        lo = (t, g);
    }
    best.map(|(t, _)| t).ok_or(Missed::NoCrossing)
}

/// The signed side of support `s`'s rail point at `t` from the surface `fs`: along `fs`'s
/// normal at the point's foot on it. `None` where the normal is not defined there; a foot
/// not read is [`Missed::Unread`].
fn side_of_surface(
    s: &Support,
    fs: &Surface,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let p = s.surface().point(s.rail().point(t));
    let foot = match fs.invert(p, None, None, budget, stop) {
        Ok(i) => i.into_foot(),
        Err(SurfaceError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(Missed::Stopped),
        Err(_) => return Err(Missed::Unread),
    };
    let Some(n) = fs.normal(foot.at, [Approach::Above; 2]) else {
        return Ok(None);
    };
    Ok(Some((p - foot.point).dot(Vec3::from(n))))
}

/// The line `(axis, value)` of support `k`'s own parameters that edge `e` of its face runs
/// along ([`crate::leave::iso::edge_iso_on`]), which [`side`] reads the edge's side by; `None`
/// where the edge is no such line, or the support repeats along `axis`.
fn line_of(body: &Brep, run: &Run, k: usize, face: FaceId, e: EdgeId) -> Option<(usize, f64)> {
    let s = run.blend().supports().get(k)?.surface();
    let continued = run.continued().get(k).copied().unwrap_or(false);
    let (axis, at) = crate::leave::iso::edge_iso_on(body, face, (s, continued), e)?;
    let d = s.domain();
    let along = if axis == 0 { d.u } else { d.v };
    along.period().is_none().then_some((axis, at))
}

/// The signed side `g(t)` of support `s`'s rail point at `t` from the edge `curve` on the
/// support (the module docs' root function); `None` where the normal, the foot or its
/// tangent is not read.
///
/// An edge that is a line of the support's own parameters ([`line_of`]) is read in them:
/// `g` is the foot's parameter less the line's value, of the same sign up to one sign for the
/// whole edge, and no foot on the edge is sought. The nearest point of the edge in space can
/// lie on the other side of a thin part, where the support turns round its tip and holds
/// both sides (one closed wall, row `PF7381`): the sign there was of the wrong side, and a
/// rail still inside its face was read as crossing its end. The callers use `g`'s sign, its
/// order and its ratios only.
fn side(
    s: &Support,
    (curve, line): (&Curve, Option<(usize, f64)>),
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let uv = s.rail().point(t);
    if let Some(line) = line {
        return Ok(Some(off_line(uv, line)));
    }
    side_of(s, (curve, None), (t, s.surface().point(uv)), budget, stop)
}

/// The parameters `uv` less the value of the line `(axis, value)` ([`line_of`]).
const fn off_line(uv: Point2, (axis, at): (usize, f64)) -> f64 {
    let x = if axis == 0 { uv.x } else { uv.y };
    x - at
}

/// The parameters of the support's point `p` beside its point at `uv`, by one step along the
/// tangent plane there: `uv` itself where `p` is that point, or the partials do not span the
/// plane. No nearest point is sought, which could lie across a thin part's tip (row `PF7381`).
///
/// The step's error is of second order in the distance only locally, where the support is regular
/// and its partials well conditioned. No caller relies on it today: a line of the parameters
/// ([`line_of`]) is read on nets and procedural supports alone, and a contact other than the
/// traced foot is given on the five analytic kinds alone, so `uv` comes back. Should the two ever
/// meet on one support, check the sign near a singular end first.
fn params_at(s: &Surface, uv: Point2, p: Point3) -> Point2 {
    let d = p - s.point(uv);
    if d.length() == 0.0 {
        return uv;
    }
    let j = s.jet::<1>(uv, [Approach::Above; 2]);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return uv;
    };
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = a * c - b * b;
    let (x, y) = (su.dot(d), sv.dot(d));
    if det > 1e-12 * a * c {
        Point2::new(uv.x + (c * x - b * y) / det, uv.y + (a * y - b * x) / det)
    } else {
        uv
    }
}

/// [`side`], of the point `p` of the support at the rail's `t`: its parameters are read there too
/// ([`params_at`]) where the edge is a line of them.
fn side_of(
    s: &Support,
    (curve, line): (&Curve, Option<(usize, f64)>),
    (t, p): (f64, Point3),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Missed> {
    let uv = s.rail().point(t);
    if let Some(line) = line {
        return Ok(Some(off_line(params_at(s.surface(), uv, p), line)));
    }
    let Some(n) = s.surface().normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    // a failed inversion is the step's refusal, not no foot (row `PF1555`)
    let i = crate::foot::on_curve(curve.invert_within(p, None, budget, stop))?;
    let foot = i.foot().at;
    let Some(tau) = curve.tangent_dir(foot, Approach::Above) else {
        return Ok(None);
    };
    let across = Vec3::from(n).cross(Vec3::from(tau));
    Ok(Some((p - curve.point(foot)).dot(across)))
}

/// The most times a run is traced on past an open end ([`run_on`]).
pub(crate) const RUN_ON: usize = 3;

/// How far past an open end a rail may run on along an edge it leaves along (row `PF936`), of
/// the traced edge's parameter range, or of its support face's length along the edge where
/// that is longer ([`support_reach`], row PF1957): as far as the pin extends a blend's support
/// surfaces past their domains to find where a rail ends (half of each domain's size, then all
/// of it: `fillet_geom/p2.rs`'s retry, `FilletSolver::reaching_extension`).
pub(crate) const REACH: f64 = 1.0;

/// How far past the place a rail is run on to it is traced, of the way there: what [`bends_to`]'s estimate is
/// taken to be off by, and more than a step of the scan that then reads the end.
const SLACK: f64 = 0.1;

/// Row `PT10b`: where the trace of `run` must run on to past each open end (`joins` none,
/// the edge's ends at spine parameters `tv`) for a rail that ran out there to cross its
/// support's other edge at the vertex. A rail whose signed side `g` ([`side`]) from that
/// edge falls toward zero from the vertex to where the rail stopped, without crossing, may be
/// owed the crossing further on. Where the rail and the edge are both curves known past the trace,
/// [`comes_to`] says where they first meet or pass nearest, and the trace runs on to there; where that place is on the
/// run already made it does not run on. Else the line through the two
/// sides puts it (`t*`). Where
/// that is no further past where the rail stopped than the rail ran past the vertex, the trace
/// runs on twice its step to `t*`, and at least as far again as it ran past the vertex (a side
/// that levels off is doubled out over the rounds); where it is further but within [`REACH`]
/// of the edge's range past the vertex (the round the pin extends to find where a rail ends),
/// at an edge that neither runs on from the traced one nor, where no other round's
/// corner is, continues it within the pin's tangency (the smooth vertex's End), and the side falls all the way over the run, twice its
/// step, to that reach (a short first run toward an edge that turns back short of the rail,
/// row NG4's crest). Where the edge runs on (a rail
/// that leaves the vertex along its edge, the tangent continuation of the run's, and bends to
/// it like a parabola: row `PF936`),
/// [`bends_to`] says how far, at most [`REACH`] of the edge's range past the vertex, and a
/// trace already run on that far (`on`, the rounds before) is not run on again. How far is an
/// estimate only: the crossing is found on the traced rail. Only at a vertex whose two other edges
/// each run between a support and one end face ([`end_face`]'s corner). `None` at an end
/// that needs none (a joined end, rails that crossed or left, a side that does not fall, or
/// an edge continuing the run's, as at a near-straight turn).
///
/// Two asked edges that `turned` says the plan holds in two chains are a corner, however straight
/// the one continues the other, where no third edge is asked at the vertex (row `PF12455`).
pub(crate) fn run_on(
    body: &Brep,
    run: &Run,
    joins: [Option<VertexId>; 2],
    tv: [f64; 2],
    on: [Option<f64>; 2],
    asked: impl Fn(EdgeId) -> bool,
    meets: impl Fn(VertexId) -> bool,
    turned: impl Fn(EdgeId, EdgeId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<f64>; 2], Missed> {
    let mut further = [None; 2];
    let Ok(link) = run.along(body) else {
        return Ok(further);
    };
    let Ok(verts) = link.ends(body) else {
        return Ok(further);
    };
    if verts[0] == verts[1] {
        return Ok(further);
    }
    let edge_reach = REACH * (tv[1] - tv[0]).abs();
    // the plan turns at the vertex from `own`'s round to `other`'s, the only two asked there (row
    // PF12455): with a third asked edge each rail meets that one's round instead
    let turned = |own: EdgeId, other: EdgeId, v: VertexId| {
        let two = |x: VertexId| {
            let on = body
                .vertex(x)
                .map(|x| x.edges().filter(|e| asked(e.id())).count());
            on == Some(2)
        };
        turned(own, other) && two(v)
    };
    // another asked edge comes in at the vertex and is not the traced one running on, or the plan
    // turns there from one round to the other: a corner of two rounds
    let corner_at = |own: EdgeId, v: VertexId| {
        body.vertex(v).is_some_and(|x| {
            x.edges().any(|x| {
                !run.covers(x.id())
                    && asked(x.id())
                    && (turned(own, x.id(), v) || !crate::plan::continues_at(body, own, x.id(), v))
            })
        })
    };
    // per end, how far past the vertex its rails that crossed their edge inside the trace
    // need it to run: twice the secant's step to the furthest crossing ([`share_turn`])
    let mut crossed: [Option<f64>; 2] = [None; 2];
    for (end, slot) in further.iter_mut().enumerate() {
        let (None, Some(&v), Some(&t_v)) = (
            joins.get(end).copied().flatten(),
            verts.get(end),
            tv.get(end),
        ) else {
            continue;
        };
        // the edge that ends there
        let own = link.at_end(end);
        if runs_out_onto(body, v, own, &run.faces()).is_none() {
            continue;
        }
        for (j, (ends, s)) in run.ends().iter().zip(run.blend().supports()).enumerate() {
            let Some(TraceEnd::RunsOut { t: reached }) = ends.get(end).copied() else {
                continue;
            };
            let Some(&support) = run.faces().get(j) else {
                continue;
            };
            let Some((next, curve)) = support_edge(body, v, own, support) else {
                continue;
            };
            budget.charge(1).map_err(Missed::Exhausted)?;
            // row PF8781: the own crossing is known, and so is how far the trace must run
            if let Some(own) = own_turn(body, run, j, v, t_v) {
                let out = if end == 0 { -1.0 } else { 1.0 };
                let need = (2.0 * own.past()).clamp(0.0, own.most());
                if (reached - t_v) * out < own.past() {
                    let want = t_v + out * need;
                    if on.get(end).copied().flatten() != Some(want) {
                        *slot = Some(want);
                    }
                } else if own.past() > 0.0
                    && let Some(c) = crossed.get_mut(end)
                {
                    *c = Some(c.map_or(need, |x: f64| x.max(need)));
                }
                continue;
            }
            let curve = (curve, line_of(body, run, j, support, next));
            let reach = edge_reach.max(support_reach(body, run, support, end, t_v));
            let (Some(gv), Some(gr)) = (
                side(s, curve, t_v, budget, stop)?,
                side(s, curve, reached, budget, stop)?,
            ) else {
                continue;
            };
            // across it inside the trace: its need, for the open turn's share
            if (gv > 0.0) != (gr > 0.0) || gv == 0.0 || gr == 0.0 {
                let step = if gv == gr {
                    0.0
                } else {
                    (gv / (gv - gr)).abs()
                };
                let need = 2.0 * step.min(1.0) * (reached - t_v).abs();
                if let Some(c) = crossed.get_mut(end) {
                    *c = Some(c.map_or(need, |x: f64| x.max(need)));
                }
            }
            // falling toward the edge, past the vertex, not yet across it
            if !(gv != 0.0 && (gv > 0.0) == (gr > 0.0) && gr.abs() < gv.abs()) {
                continue;
            }
            let out = reached - t_v;
            if !(out != 0.0 && (end == 1) == (out > 0.0)) {
                continue;
            }
            // and not across it inside the vertex either, where `crossing`'s scan starts, unless the
            // end is owed ahead (row PF9719)
            match side(s, curve, t_v - out, budget, stop)? {
                Some(gb) if gb != 0.0 && (gb > 0.0) == (gv > 0.0) => {}
                Some(_) if straight_on(body, (own, next, v)) => {}
                _ => continue,
            }
            let limit = t_v + out.signum() * reach;
            if on.get(end).copied().flatten() == Some(limit) {
                continue;
            }
            // where the rail and the edge are curves known past the trace, they are asked where
            // they meet; else the line through the rail's two sides stands for them
            // where that is not told the line stands for them too: [`crossing`] asks again, and declines the end
            let known = match comes_to(
                body,
                run,
                j,
                next,
                [t_v, reached, limit],
                (false, &mut *budget),
                stop,
            ) {
                Err(Missed::Unread) => None,
                known => known?,
            };
            let at = match known {
                Some(ComesTo::Beyond) => continue,
                Some(ComesTo::At { t, .. }) => t,
                None => reached + gr * out / (gv - gr),
            };
            // so far past a known place that the scan of the end has it between two stations; a run that
            // goes half of that past it does already
            let past = |by: f64| t_v + (at - t_v) * (1.0 + by);
            if known.is_some() && (past(0.5 * SLACK) - reached) * out <= 0.0 {
                continue;
            }
            let past = past(SLACK);
            let far = (at - reached).abs() > out.abs();
            let bends = far && matches!(crate::chain::runs_on(body, own, next, v), Ok(true));
            // Not past an edge that continues the run's within the pin's tangency, unless near:
            // that is the smooth vertex's End, square to the edge (Brett D166; the pin's cap of a
            // missed rail is not taken there). By the rule before D166 not where the round run on past
            // the vertex runs out of the part ([`crate::plan::run_on_leaves`], the pin's
            // `run_on_leaves_the_part`: a rim a hair off tangent, its bend no deeper than
            // the tolerance): there the End is the run-out's, and the rail is traced on to its
            // crossing as the pin's run-out rail is (row PF1661). Not where a second asked
            // edge makes the vertex a corner of two rounds and the edge crossed is not
            // asked: the pin asks its test only at a lone end (`FilletCorner`'s one blended
            // edge use, `end_at_smooth_vertex`), and each rail is owed its crossing with
            // the edge between the two rounds however near that edge is to its tangent (row
            // PF6523); nor at an end that meets a chamfer of another pass (`meets`, row
            // PF7768), the same corner built in turns. A chain that runs on through the
            // vertex is one round, not a corner. Two edges the plan turns between, the only
            // two asked there, are a corner
            // however straight they run on (row PF12455: a wall across a tunnel that starts
            // to climb): the rail beside the edge between them is owed its crossing with it,
            // and the one on the face both share meets the other round's rail, not its edge
            if far
                && !bends
                && ((at - t_v).abs() > reach
                    || (!meets(v)
                        && (asked(next) || !corner_at(own, v))
                        && crate::plan::continues_at(body, own, next, v)
                        && (run.stops()
                            || turned(own, next, v)
                            || !crate::plan::run_on_leaves(
                                body,
                                v,
                                own,
                                next,
                                (crate::plan::Reach::of_run(run), run.cut()),
                                budget,
                                stop,
                            )
                            .map_err(missed_of)?)))
            {
                continue;
            }
            let want = if known.is_some() {
                if (past - limit) * out > 0.0 {
                    limit
                } else {
                    past
                }
            } else if !far {
                // twice the secant's step, and at least as far again as the run already went
                reached + out.signum() * (2.0 * (at - reached).abs()).max(out.abs())
            } else if !bends {
                // past where the secant is owed: one whose secant crossing lies within the
                // reach the pin extends the round over to find where a rail ends (a short first
                // run toward an edge that turns back short of the rail: row NG4's crest,
                // #23675), falling all the way over the run (its middle between its ends), is
                // traced on twice the secant's step, to the reach; `crossing` proves the end
                match side(s, curve, t_v + 0.5 * out, budget, stop)? {
                    Some(gm)
                        if (gm > 0.0) == (gv > 0.0)
                            && gr.abs() < gm.abs()
                            && gm.abs() < gv.abs() => {}
                    _ => continue,
                }
                let far = reached + out.signum() * 2.0 * (at - reached).abs();
                if (far - limit) * out > 0.0 {
                    limit
                } else {
                    far
                }
            } else {
                // one that bends to it from along it is owed it where the parabola puts it
                let Some(gm) = side(s, curve, t_v + 0.5 * out, budget, stop)? else {
                    continue;
                };
                let Some(x) = bends_to([gv, gm, gr]).map(|x| x * out.abs()) else {
                    continue;
                };
                if x * (1.0 - SLACK) > reach {
                    continue;
                }
                let far = x * (1.0 + SLACK);
                if far < reach {
                    t_v + out.signum() * far
                } else {
                    limit
                }
            };
            *slot = Some(match *slot {
                Some(w) if (w - want) * out >= 0.0 => w,
                _ => want,
            });
        }
    }
    Ok(share_turn(body, run, tv, joins, further, crossed))
}

/// Where a rail run on past the vertex comes to the support's edge there ([`comes_to`]).
#[derive(Clone, Copy)]
enum ComesTo {
    /// The rail's parameter where it first meets the edge's curve or passes nearest it, nearer there than on
    /// either side: the end is that crossing (`meets`), or the crest.
    At { t: f64, meets: bool },
    /// Not within the reach: the rail still nears the edge there.
    Beyond,
}

/// Where rail `j` of `run` comes to the curve of its side edge `next`, run on from the vertex at `t_v` past the
/// trace's stop `reached` as far as `limit`. The two curves are asked themselves: a rail that only nears the edge
/// over the run made does not owe it a crossing. The rail is the closed form the round's own rails are written in
/// ([`crate::geom::analytic_rail`]).
///
/// `None` where one of the two is not known there, and the line through the rail's two sides still stands for it
/// ([`run_on`]): a rail with no closed form (a round whose size varies on curved faces, a sampled sweep) is
/// known only as far as it is traced; a curve that ends (a spline that is no circle's arc) has nothing past its end
/// to come to, and one with more breaks than the search takes is not searched. With `scanned` also where the two are
/// such that no scan of the run can miss the place ([`turns_once`]).
fn comes_to(
    body: &Brep,
    run: &Run,
    j: usize,
    next: EdgeId,
    [t_v, reached, limit]: [f64; 3],
    (scanned, budget): (bool, &mut Budget),
    stop: &Stop,
) -> Result<Option<ComesTo>, Missed> {
    let (Some(s), Some(edge)) = (run.blend().supports().get(j), body.edge(next)) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let tol = body.resolution().approx().mm();
    let Some(traced) = Extent1d::spanning(t_v, reached) else {
        return Ok(None);
    };
    let Some(rail) = crate::geom::analytic_rail(run, s, traced, tol) else {
        return Ok(None);
    };
    // a rail along an edge written as a spline is a spline too: a straight one runs on as its line, any other is known
    // only as far as it goes
    let rail = rail.as_line().map_or(rail, Curve::Line);
    if let ParamDomain::Bounded(over) = rail.domain()
        && !(over.min() <= t_v.min(limit) && t_v.max(limit) <= over.max())
    {
        return Ok(None);
    }
    // perf: a scan of the run reads such an end by itself
    if scanned && turns_once(&rail, curve, tol) {
        return Ok(None);
    }
    comes_near(&rail, (curve, *interval), [t_v, limit], tol, budget, stop)
}

/// Whether the rail that leaves its face at `l`, over the side edge of the end at `v`, comes to a crown before it: a
/// place past the vertex where it is nearest that edge, short of it, and parts from it by the resolution or more
/// ([`comes_to`]). It ends there, not at the later crossing. So too where that is not told: [`crossing`] asks again, and
/// declines the end.
pub(crate) fn crown_before(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let (j, own) = (l.rail(), run.at_vertex(body, v));
    if runs_out_onto(body, v, own, &run.faces()).is_none() {
        return Ok(false);
    }
    let Ok((_, tv)) = run.along(body).and_then(|e| e.curve(body)) else {
        return Ok(false);
    };
    let t_v = if l.end() == 0 { tv[0] } else { tv[1] };
    let Some((next, _)) = run
        .faces()
        .get(j)
        .and_then(|&support| support_edge(body, v, own, support))
        .filter(|(next, _)| *next == l.edge())
    else {
        return Ok(false);
    };
    let [lo, hi] = l.t();
    let at = 0.5 * (lo + hi);
    let out = if l.end() == 0 { -1.0 } else { 1.0 };
    if (at - t_v) * out <= 0.0 {
        return Ok(false);
    }
    let way = [t_v, at, at + (at - t_v)];
    let t = match comes_to(body, run, j, next, way, (true, &mut *budget), stop) {
        Ok(Some(ComesTo::At { t, meets: false })) => t,
        Ok(_) => return Ok(false),
        Err(Missed::Exhausted(x)) => return Err(Halt::Exhausted(x)),
        Err(Missed::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(true),
    };
    let tol = body.resolution().approx().mm();
    let on = |t: f64| {
        run.blend()
            .supports()
            .get(j)
            .map(|s| s.surface().point(s.rail().point(t)))
    };
    let apart = matches!((on(t), on(at)), (Some(p), Some(q)) if (p - q).length() > 4.0 * tol);
    Ok((at - t) * out > 0.0 && apart)
}

/// Whether the distance from a point that runs along `rail` to `edge` falls and grows again once at most in a turn, but
/// for where the two meet: two lines, or lines and circles that lie in one plane, share an axis or stand square to each
/// other. The nearest of the stations of a scan is then beside the one place where the rail is nearest, and no
/// such place comes before a crossing.
fn turns_once(rail: &Curve, edge: &Curve, tol: f64) -> bool {
    let line = edge.as_line().map(Curve::Line);
    let edge = line.as_ref().unwrap_or(edge);
    let along = |a: Vec3, b: Vec3| a.cross(b).length() <= 1e-9 * a.length() * b.length();
    let square = |a: Vec3, b: Vec3| a.dot(b).abs() <= 1e-9 * a.length() * b.length();
    match (rail, edge) {
        (Curve::Line(_), Curve::Line(_)) => true,
        (Curve::Line(l), Curve::Circle(c)) | (Curve::Circle(c), Curve::Line(l)) => {
            let n = Vec3::from(c.frame().z());
            let level = (l.origin() - c.frame().origin()).dot(n).abs() <= tol;
            along(l.direction(), n) || square(l.direction(), n) && level
        }
        (Curve::Circle(a), Curve::Circle(b)) => {
            let n = Vec3::from(b.frame().z());
            let to = b.frame().origin() - a.frame().origin();
            along(Vec3::from(a.frame().z()), n)
                && (to.dot(n).abs() <= tol || to.cross(n).length() <= tol)
        }
        _ => false,
    }
}

/// `n` units of the search for where a rail comes to its side edge, the stop looked at first.
fn pay_near(n: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Missed> {
    if stop.is_set() {
        return Err(Missed::Stopped);
    }
    budget.charge(n).map_err(Missed::Exhausted)
}

/// [`comes_to`] for the closed form `rail`, from `t_v` as far as `limit`: the first place ahead where the distance
/// between the two curves is least about it, a meeting among them. A later place may be nearer still (an ellipse about
/// a rail that is a circle, a wavy side): the rail ends before it comes there. A place where the distance only stops
/// falling, or rises by less than the resolution (twice `tol`) before it falls on, is not one: a ripple that shallow is a shoulder, though
/// passing over it can move the end by the whole way to the next crown.
///
/// # Errors
///
/// The budget's and the stop's, both asked before each span of the edge is read, and [`Missed::Unread`] where it is
/// not told whether the distance is least at a place.
fn comes_near(
    rail: &Curve,
    edge: (&Curve, Extent1d),
    way: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ComesTo>, Missed> {
    comes_near_paid(rail, edge, way, tol, &mut pay_near, budget, stop)
}

/// [`comes_near`], what its own walks take paid by `pay`.
fn comes_near_paid(
    rail: &Curve,
    (curve, interval): (&Curve, Extent1d),
    [t_v, limit]: [f64; 2],
    tol: f64,
    pay: &mut dyn FnMut(u64, &mut Budget, &Stop) -> Result<(), Missed>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ComesTo>, Missed> {
    pay(1, budget, stop)?;
    // a rail that closes on itself passes everything within its first turn
    let limit = match rail.domain().period() {
        Some(turn) if (limit - t_v).abs() > turn => t_v + turn.copysign(limit - t_v),
        _ => limit,
    };
    let Some(ahead) = Extent1d::spanning(t_v, limit).filter(|x| x.length() > 0.0) else {
        return Ok(None);
    };
    // a trace that stopped at the vertex itself leaves no way ahead on which the distance could fall and grow by the
    // resolution
    let speed = rail.jet::<1>(t_v, Approach::Above).d[0].length();
    if ahead.length() * speed <= 2.0 * tol {
        return Ok(None);
    }
    // a spline that is a line or a circle's arc runs on as that, as the line or the arc itself does
    let line = curve.as_line().map(Curve::Line);
    let curve = line.as_ref().unwrap_or(curve);
    let arc = curve.as_arc_by(interval, tol, &mut |work| pay(work, budget, stop))?;
    let arc = arc.map(|(circle, over, _)| (Curve::Circle(circle), over));
    let (curve, interval) = arc.as_ref().map_or((curve, interval), |(c, i)| (c, *i));
    let whole = if let Some(turn) = curve.domain().period() {
        // parted opposite the edge, whose own end may be the place
        let from = interval.mid() - 0.5 * turn;
        Extent1d::new(from, from + turn)
    } else if let Curve::Line(line) = curve {
        // past the feet of all the rail ahead
        let far = rail.enclose_over(ahead.min(), ahead.max());
        let from = line.origin();
        let off = [(far.x, from.x), (far.y, from.y), (far.z, from.z)]
            .map(|(x, o)| (x.lo - o).abs().max((x.hi - o).abs()));
        let most = off.iter().sum::<f64>() / line.direction().length();
        Extent1d::new(-most, most)
    } else {
        Some(interval)
    };
    let Some(whole) = whole else {
        return Ok(None);
    };
    let beside = Beside {
        rail,
        curve,
        whole,
        way: [t_v, limit],
        tol,
        least: 2.0 * tol,
    };
    let Some(places) = beside.places(pay, budget, stop)? else {
        return Ok(None);
    };
    if let Some((t, meets)) = beside.first_end(&places, interval, budget, stop)? {
        return Ok(Some(ComesTo::At { t, meets }));
    }
    // still nearing it at the limit, or nearest where a curve ends: what that does past there is not known
    if curve.domain().period().is_none() && !matches!(curve, Curve::Line(_)) {
        let foot = curve.point(beside.foot(limit, whole, budget, stop)?.0);
        if [whole.min(), whole.max()]
            .iter()
            .any(|t| (curve.point(*t) - foot).length() <= tol)
        {
            return Ok(None);
        }
    }
    Ok(Some(ComesTo::Beyond))
}

/// A rail and the curve of the side edge it is run on beside ([`comes_near`]).
struct Beside<'a> {
    rail: &'a Curve,
    curve: &'a Curve,
    /// The part of the curve asked.
    whole: Extent1d,
    /// The rail's parameters at the vertex and where it is asked no further.
    way: [f64; 2],
    tol: f64,
    /// The resolution, which a rise or a fall of the distance has to reach to count.
    least: f64,
}

/// A part of a rail and of the curve beside it that may hold a place where the two are nearest about it: a point of
/// each, or a stretch.
#[derive(Clone, Copy)]
struct Place {
    rail: [f64; 2],
    curve: [f64; 2],
    /// Whether the distance is known to keep its value along it: a point, or a stretch of two curves with no spline.
    sure: bool,
}

/// A point of the curve on the way along it: its parameter, how far it is from the rail, the rail's parameter beside
/// it, and the [`Place`] it is an end of, where the rail may end there.
#[derive(Clone, Copy)]
struct Turn {
    s: f64,
    d: f64,
    t: f64,
    place: Option<usize>,
    /// Whether it belongs to a [`Place`] that is not ahead: beside another part of the rail, or before the way starts.
    elsewhere: bool,
    /// Whether the distance may have turned unseen since the point before.
    unseen: bool,
}

/// The most pieces a [`Place`] known as a stretch is read in.
const PIECES: usize = 512;

impl Beside<'_> {
    /// `1`, or `-1` where the rail is run on against its parameter.
    fn sign(&self) -> f64 {
        (self.way[1] - self.way[0]).signum()
    }

    /// How far the parameter of the rail, and of the curve about `at`, goes over `d`.
    fn over(&self, d: f64, at: Option<f64>) -> f64 {
        let (c, t, most) = match at {
            Some(t) => (self.curve, t, self.whole.length()),
            None => (self.rail, self.way[0], (self.way[1] - self.way[0]).abs()),
        };
        let speed = c.jet::<1>(t, Approach::Above).d[0].length();
        (d / speed.max(1e-300)).min(most)
    }

    /// The nearest point of the curve over `within` to the rail at `t`: its parameter and how far it is.
    fn foot(
        &self,
        t: f64,
        within: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, f64), Missed> {
        let p = self.rail.point(t);
        let found = self.curve.invert_within(p, Some(&within), budget, stop);
        let foot = self
            .curve
            .foot_within(&within, p, crate::foot::on_curve(found)?);
        Ok((foot.at, foot.distance))
    }

    /// The part of the curve asked from `half` before `s[0]` to `half` past `s[1]`.
    fn about(&self, s: [f64; 2], half: f64) -> Option<Extent1d> {
        let lo = (s[0] - half).max(self.whole.min());
        let hi = (s[1] + half).min(self.whole.max());
        Extent1d::new(lo, hi).filter(|x| x.length() > 0.0)
    }

    /// Whether `s` is an end of `x` that is none of the curve asked.
    fn cut_off(&self, s: f64, x: Extent1d) -> bool {
        (s <= x.min() && x.min() > self.whole.min()) || (s >= x.max() && x.max() < self.whole.max())
    }

    /// Every part that may hold such a place, in the order the rail comes to them: the two curves' common normals and
    /// meetings, and the feet of the curve's corners. A spline is read span by span, each paid for before. `None` where
    /// the search does not take the two.
    fn places(
        &self,
        pay: &mut dyn FnMut(u64, &mut Budget, &Stop) -> Result<(), Missed>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Place>>, Missed> {
        let Some(ahead) = Extent1d::spanning(self.way[0], self.way[1]) else {
            return Ok(None);
        };
        let mut found: Vec<Place> = Vec::new();
        let mut read = |over: Extent1d, budget: &mut Budget| -> Result<bool, Missed> {
            let normals = PairEquations::Normal(Seen::Whole);
            let zeros = self
                .rail
                .pair_zeros(ahead, self.curve, over, normals, self.tol, budget, stop);
            match zeros {
                Ok(zeros) => found.extend(zeros.iter().map(|z| {
                    if z.proved && z.to.is_none() {
                        return Place {
                            rail: [z.at[0]; 2],
                            curve: [z.at[1]; 2],
                            sure: true,
                        };
                    }
                    let [rail, curve] = z.within.map(|x| [x.min(), x.max()]);
                    let sure = z.proved && !matches!(self.curve, Curve::Nurbs(_));
                    Place { rail, curve, sure }
                })),
                Err(PropertyError::Exhausted(x)) => return Err(Missed::Exhausted(x)),
                Err(PropertyError::Stopped) => return Err(Missed::Stopped),
                Err(_) => return Ok(false),
            }
            Ok(true)
        };
        let mut corners: Vec<f64> = Vec::new();
        if let Curve::Nurbs(n) = self.curve {
            let units = scx_curve::enclosure_units(self.curve);
            let (mut from, mut times) = (self.whole.min(), 0);
            let first = n.knots().partition_point(|u| *u <= from);
            for &u in n.knots().iter().skip(first) {
                pay(units, budget, stop)?;
                let to = u.min(self.whole.max());
                if let Some(over) = Extent1d::new(from, to).filter(|x| x.length() > 0.0) {
                    if !read(over, budget)? {
                        return Ok(None);
                    }
                    times = 0;
                }
                if to >= self.whole.max() {
                    break;
                }
                from = to;
                times += 1;
                // as many knots as the degree: the curve may turn there
                if times == n.degree() {
                    corners.push(to);
                }
            }
        } else {
            pay(1, budget, stop)?;
            if !read(self.whole, budget)? {
                return Ok(None);
            }
        }
        for s in corners {
            pay(1, budget, stop)?;
            let p = self.curve.point(s);
            let foot = self.rail.invert_within(p, Some(&ahead), budget, stop);
            if let Inversion::Inside(foot) = crate::foot::on_curve(foot)? {
                found.push(Place {
                    rail: [foot.at; 2],
                    curve: [s; 2],
                    sure: true,
                });
            }
        }
        pay(found.len() as u64, budget, stop)?;
        found.sort_by(|a, b| a.rail[0].total_cmp(&b.rail[0]));
        // what is undecided on both sides of a knot is one place
        let mut out: Vec<Place> = Vec::with_capacity(found.len());
        // those the next may still touch, so that a long row of places is not gone through for each
        let mut open: Vec<usize> = Vec::new();
        let near = self.over(4.0 * self.tol, None);
        for x in found {
            pay(1 + open.len() as u64, budget, stop)?;
            open.retain(|&i| out.get(i).is_some_and(|y| x.rail[0] <= y.rail[1] + near));
            let one = open.iter().rev().copied().find(|&i| {
                out.get(i).is_some_and(|y| {
                    let along = self.over(4.0 * self.tol, Some(y.curve[1]));
                    x.curve[0] <= y.curve[1] + along && y.curve[0] <= x.curve[1] + along
                })
            });
            if let Some(y) = one.and_then(|i| out.get_mut(i)) {
                y.rail[1] = y.rail[1].max(x.rail[1]);
                y.curve = [y.curve[0].min(x.curve[0]), y.curve[1].max(x.curve[1])];
                y.sure = false;
            } else {
                open.push(out.len());
                out.push(x);
            }
        }
        if self.sign() < 0.0 {
            out.reverse();
        }
        Ok(Some(out))
    }

    /// The curve's point at `s` on the way along it, the rail's parameter beside it the turn of it next to `t`.
    fn turn_at(&self, s: f64, t: f64, budget: &mut Budget, stop: &Stop) -> Result<Turn, Missed> {
        pay_near(1, budget, stop)?;
        let found = self
            .rail
            .invert_within(self.curve.point(s), None, budget, stop);
        let foot = crate::foot::on_curve(found)?;
        let foot = foot.foot();
        let turns = self
            .rail
            .domain()
            .period()
            .map_or(0.0, |p| p * ((t - foot.at) / p).round());
        Ok(Turn {
            s,
            d: foot.distance,
            t: foot.at + turns,
            place: None,
            elsewhere: false,
            unseen: false,
        })
    }

    /// The curve's points along `place`, the `i`-th, into `turns`: its ends, and between them as many as it takes for
    /// the distance to turn by no more than a quarter of the tolerance between each and the next ([`Beside::keeps`]).
    fn along(
        &self,
        (i, place): (usize, &Place),
        turns: &mut Vec<Turn>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Missed> {
        let sign = self.sign();
        let first = if sign > 0.0 {
            place.rail[0]
        } else {
            place.rail[1]
        };
        let mid = 0.5 * (place.rail[0] + place.rail[1]);
        let [a, b] = place.curve;
        // beside the rail there, not on another turn or the far side of it; told at the middle, as the ranges of the
        // two curves are known apart and an end of one need not be beside an end of the other
        let near = self.over(100.0 * self.tol, None);
        let t = self.turn_at(0.5 * (a + b), mid, budget, stop)?.t;
        let own = t >= place.rail[0] - near
            && t <= place.rail[1] + near
            && (first - self.way[0]) * sign > 0.0;
        let mark = |x: Turn| Turn {
            place: own.then_some(i),
            elsewhere: !own,
            ..x
        };
        let mut last = mark(self.turn_at(a, mid, budget, stop)?);
        turns.push(last);
        if a == b {
            return Ok(());
        }
        let mut open = vec![mark(self.turn_at(b, mid, budget, stop)?)];
        let mut pieces = 0;
        while let Some(&to) = open.last() {
            pay_near(1, budget, stop)?;
            let keeps = place.sure || !own || self.keeps(&last, &to);
            pieces += 1;
            let m = 0.5 * (last.s + to.s);
            if keeps || pieces > PIECES || m <= last.s || m >= to.s {
                last = Turn {
                    unseen: !keeps,
                    ..to
                };
                turns.push(last);
                open.pop();
            } else {
                open.push(mark(self.turn_at(m, mid, budget, stop)?));
            }
        }
        Ok(())
    }

    /// The first place ahead where the rail ends, and whether the two meet there: else the distance falls to it and
    /// grows behind it, by the resolution or more each.
    ///
    /// It is read along the curve, how far its points are from the rail: that turns at `places` alone, so one walk
    /// from each to the next tells what it does on either side of all of them. No place is judged by a look at a set
    /// distance, and no turn between two looks is missed.
    fn first_end(
        &self,
        places: &[Place],
        interval: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, bool)>, Missed> {
        #[cfg(test)]
        if !places.is_empty() && crate::end_unread::cut_short(stop) {
            return Err(Missed::Unread);
        }
        let sign = self.sign();
        let near = self.over(4.0 * self.tol, None);
        let first_of = |x: &Place| if sign > 0.0 { x.rail[0] } else { x.rail[1] };
        let mut turns: Vec<Turn> = Vec::with_capacity(2 * places.len() + 4);
        let mut meets: Option<f64> = None;
        for (i, x) in places.iter().enumerate() {
            let from = turns.len();
            self.along((i, x), &mut turns, budget, stop)?;
            let mut own = turns.iter().skip(from);
            if meets.is_none()
                && x.rail[1] - x.rail[0] <= near
                && own.any(|y| y.place.is_some() && y.d <= self.tol)
            {
                // two that only touch meet over a stretch: where they are nearest in it
                let [a, b] = x.rail;
                let way = if sign > 0.0 { [a, b] } else { [b, a] };
                let t = match self.least_in(way, 0.5 * (x.curve[0] + x.curve[1]), budget, stop) {
                    Ok(t) => t,
                    Err(Missed::Unread) => first_of(x),
                    Err(m) => return Err(m),
                };
                meets = Some(t);
            }
        }
        // where the way along the curve starts and ends: its points beside the ends of the rail's way, the edge's own
        // ends before others
        let mut ways = Vec::with_capacity(2);
        for t in self.way {
            let foot = self.foot(t, self.whole, budget, stop)?.0;
            let mut best: Option<Turn> = None;
            for s in [interval.min(), interval.max(), foot] {
                let turn = self.turn_at(s, t, budget, stop)?;
                if best.is_none_or(|b| (turn.t - t).abs() < (b.t - t).abs()) {
                    best = Some(turn);
                }
            }
            ways.extend(best);
        }
        let &[start, end] = ways.as_slice() else {
            return Err(Missed::Unread);
        };
        let along = if end.s >= start.s { 1.0 } else { -1.0 };
        for (x, out) in [(start, -along), (end, along)] {
            // nothing past it where no place lies there; else, or where the way comes round to its start, the curve's
            // own end stands for it
            let last = start.s != end.s
                && turns
                    .iter()
                    .all(|y| y.place.is_none() || (y.s - x.s) * out < 0.0);
            let whole = if out > 0.0 {
                self.whole.max()
            } else {
                self.whole.min()
            };
            if last {
                turns.retain(|y| (y.s - x.s) * out < 0.0);
                turns.push(x);
            } else {
                turns.push(self.turn_at(whole, x.t, budget, stop)?);
            }
        }
        pay_near(turns.len() as u64, budget, stop)?;
        turns.sort_by(|a, b| (a.s * along).total_cmp(&(b.s * along)));
        // the same stretch of the curve beside another part of the rail says nothing new
        let mut within = f64::NEG_INFINITY;
        let mut left = turns.len();
        turns.retain(|x| {
            left -= 1;
            let place = x.place.and_then(|i| places.get(i));
            if let Some(place) = place {
                within = within.max((place.curve[0] * along).max(place.curve[1] * along));
            }
            place.is_some() || left == 0 || x.s * along > within
        });
        let end = self.walk(&turns, budget, stop)?;
        let end = end.and_then(|k| turns.get(k).map(|x| (k, *x)));
        match (meets, end) {
            (Some(t), None) => Ok(Some((t, true))),
            (Some(t), Some((_, e))) if (e.t - t) * sign >= -near => Ok(Some((t, true))),
            (_, Some((k, x))) => {
                let Some(place) = x.place.and_then(|i| places.get(i)) else {
                    return Err(Missed::Unread);
                };
                // between the points of the stretch on either side of it
                let own = |k: Option<usize>| {
                    k.and_then(|k| turns.get(k))
                        .filter(|y| y.place == x.place)
                        .map_or(x.t, |y| y.t)
                };
                let (a, b) = (own(k.checked_sub(1)), own(Some(k + 1)));
                let way = if place.curve[0] == place.curve[1] {
                    place.rail
                } else {
                    [a.min(b).min(x.t), a.max(b).max(x.t)]
                };
                let way = if sign > 0.0 { way } else { [way[1], way[0]] };
                let t = self.least_in(way, x.s, budget, stop)?;
                Ok(Some((t, x.d <= self.tol)))
            }
            (None, None) => Ok(None),
        }
    }

    /// The one of `turns`, an end of a place, that the rail comes to first of all the distance falls to and grows
    /// behind by the resolution or more. From the start of the way any fall counts, and at its limit any growth; but not at
    /// the end of a curve that ends before: what comes behind it is not known.
    fn walk(
        &self,
        turns: &[Turn],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, Missed> {
        let sign = self.sign();
        let least = 1e-6 * self.tol;
        let near = self.over(4.0 * self.tol, None);
        let Some((&start, rest)) = turns.split_first() else {
            return Ok(None);
        };
        // the highest since the last fall, and whether that is the start; the lowest since the last rise
        let (mut high, mut at_start, mut low) = (start.d, true, None::<(usize, Turn)>);
        let mut best: Option<(usize, f64)> = None;
        let mut untold = false;
        for (k, &x) in rest.iter().enumerate() {
            pay_near(1, budget, stop)?;
            let last = k + 1 == rest.len() && (x.t - self.way[1]).abs() <= near;
            untold |= x.unseen;
            let by = |edge: bool| if edge { least } else { self.least };
            match low {
                None if x.d > high => (high, at_start) = (x.d, false),
                None if high - x.d >= by(at_start || last) => low = Some((k + 1, x)),
                // a hair lower, but no place: the same point of the curve, beside another part of the rail
                Some((_, l))
                    if x.d
                        < l.d
                            - if last || x.place.is_none() {
                                least
                            } else {
                                0.0
                            } =>
                {
                    low = Some((k + 1, x));
                }
                // the same point of the curve, beside another part of the rail
                Some((_, l)) if l.place.is_none() && x.place.is_some() && x.d <= l.d + least => {
                    low = Some((k + 1, x));
                }
                Some((i, l)) if x.d - l.d >= by(last) => {
                    if untold {
                        return Err(Missed::Unread);
                    }
                    (high, at_start, low) = (x.d, false, None);
                    // nearest there beside a part of the rail that is not ahead
                    if l.elsewhere {
                        continue;
                    }
                    // the distance turned where no place was found
                    if l.place.is_none() {
                        return Err(Missed::Unread);
                    }
                    if best.is_none_or(|b| (l.t - b.1) * sign < 0.0) {
                        best = Some((i, l.t));
                    }
                }
                _ => {}
            }
        }
        if best.is_none() && untold {
            return Err(Missed::Unread);
        }
        Ok(best.map(|b| b.0))
    }

    /// Whether the distance only grows or only falls from the curve's point `from` to `to`, or keeps its value within a
    /// quarter of the tolerance. It runs off at the rate the curve leaves the rail at, and that rate changes by no more
    /// than the two bend between.
    fn keeps(&self, from: &Turn, to: &Turn) -> bool {
        let size = |v: Vec3<Ivl>| norm3_upper([v.x.mag(), v.y.mag(), v.z.mag()]);
        let dot = |a: Vec3<Ivl>, b: Vec3<Ivl>| a.x * b.x + a.y * b.y + a.z * b.z;
        let fine = 0.25 * self.tol;
        let long = (to.s - from.s).abs();
        let edge = self
            .curve
            .enclose_jet2_hull_centred(Ivl::new(from.s.min(to.s), from.s.max(to.s)));
        let speed = size(edge.d[0]);
        if long * speed <= fine {
            return true;
        }
        let rail = self
            .rail
            .enclose_jet2_hull_centred(Ivl::new(from.t.min(to.t), from.t.max(to.t)));
        let w = edge.point - rail.point;
        // how fast the point beside it runs along the rail, by its own equation `w . r' = 0`
        let least = dot(rail.d[0], rail.d[0]).lo;
        let give = (dot(rail.d[0], rail.d[0]) - dot(w, rail.d[1])).lo;
        if least <= 0.0 || give <= 0.0 {
            return false;
        }
        let turns = size(rail.d[1]) * (speed * size(rail.d[0]) / give) / least.sqrt();
        let bends = turns * speed + size(edge.d[1]);
        let c = self.curve.jet::<1>(from.s, Approach::Above);
        let off = c.point - self.rail.point(from.t);
        let leaves = (off.dot(c.d[0]) / off.length().max(1e-300)).abs();
        bends * long < leaves || long * (leaves + bends * long) <= fine
    }

    /// The curve's point beside the rail's `t`, gone on from its point `s` over `step` of the rail.
    fn follow(
        &self,
        t: f64,
        s: f64,
        step: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, f64), Missed> {
        let mut half = self.over(4.0 * step + self.tol, Some(s));
        for _ in 0..8 {
            let x = self.about([s, s], half).ok_or(Missed::Unread)?;
            let foot = self.foot(t, x, budget, stop)?;
            if !self.cut_off(foot.0, x) {
                return Ok(foot);
            }
            half *= 4.0;
        }
        Err(Missed::Unread)
    }

    /// The rail's point at `t` from the curve's beside it, without the part along the curve, how far it is, the
    /// curve's parameter there, and the rail's own way there, likewise without the part along the curve. Its point
    /// is gone on to from `s` over `step` of the rail.
    fn beside(
        &self,
        t: f64,
        (s, step): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec3, f64, f64, Vec3), Missed> {
        let (at, d) = self.follow(t, s, step, budget, stop)?;
        let a = self.rail.jet::<1>(t, Approach::Above);
        let b = self.curve.jet::<1>(at, Approach::Above);
        let along = b.d[0];
        let inside = along.dot(along) > 0.0 && at > self.whole.min() && at < self.whole.max();
        // the foot's own rounding, along the curve, is no part of it
        let across = |w: Vec3| {
            if inside {
                w - along * (w.dot(along) / along.dot(along))
            } else {
                w
            }
        };
        Ok((across(a.point - b.point), d, at, across(a.d[0])))
    }

    /// Where from `first` to `last` the rail first stops nearing the curve, whose point beside them is about `s`.
    ///
    /// Where the two touch, the distance says nothing of its own slope but rounding. What still tells the place is
    /// the side of the curve the rail makes for: that changes over where the two run alike.
    fn least_in(
        &self,
        [mut first, mut last]: [f64; 2],
        mut s: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Missed> {
        let sign = self.sign();
        let fine = self.over(0.01 * self.tol, None);
        if (last - first).abs() <= fine {
            return Ok(0.5 * (first + last));
        }
        let wide = (self.rail.point(last) - self.rail.point(first)).length();
        let (.., before) = self.beside(first, (s, wide), budget, stop)?;
        let (.., behind) = self.beside(last, (s, wide), budget, stop)?;
        let turns = before.dot(behind) < 0.0;
        while (last - first).abs() > fine {
            let mid = 0.5 * (first + last);
            if mid == first || mid == last {
                break;
            }
            let step = (self.rail.point(mid) - self.rail.point(first)).length();
            let (w, d, at, way) = self.beside(mid, (s, step), budget, stop)?;
            let nears = if turns && d <= self.tol {
                way.dot(before) > 0.0
            } else {
                let speed = self.rail.jet::<1>(mid, Approach::Above).d[0].length();
                sign * w.dot(way) < -1e-12 * d * speed
            };
            if nears {
                (first, s) = (mid, at);
            } else {
                last = mid;
            }
        }
        Ok(0.5 * (first + last))
    }
}

/// Row `PF2593`: an open arc of a circle or an ellipse, whose spine runs on past each end as
/// itself, leaves a turn of `g = 2π − (t1 − t0)` open between its ends. The trace first runs to
/// where the ends' tangent lines meet, or up to half the turn each way if the tangents diverge
/// (see [`crate::trace`]). A rail that must run on further at one
/// end (`further`) may take the turn the other end does not need: where the other end's rails
/// all crossed their edges inside its trace, at `crossed` past its vertex at most, that end
/// is run to `crossed` and this one up to `g` less it, so the two runs past the ends do not
/// overlap: where they take the whole turn between them they meet in one section. The trace takes both runs
/// as given where they fit in the turn together ([`turn_shared`]). A hinge's knuckle cap
/// circle, open 26.9° where the leaf joins it, has its rail on the cap's plane cross the
/// leaf's side 17.9° past one end and its top 3.3° past the other: the closing extension
/// stops both at 13.4°. Elsewhere `further` as it is.
fn share_turn(
    body: &Brep,
    run: &Run,
    tv: [f64; 2],
    joins: [Option<VertexId>; 2],
    mut further: [Option<f64>; 2],
    crossed: [Option<f64>; 2],
) -> [Option<f64>; 2] {
    let Some(gap) = (run.along(body).ok()).and_then(|e| open_turn(body, &e, joins, tv)) else {
        return further;
    };
    for end in 0..2 {
        let other = 1 - end;
        let (Some(w), None, Some(need), Some(&t), Some(&t_o)) = (
            further.get(end).copied().flatten(),
            further.get(other).copied().flatten(),
            crossed.get(other).copied().flatten(),
            tv.get(end),
            tv.get(other),
        ) else {
            continue;
        };
        let (dir, dir_o) = if end == 0 { (-1.0, 1.0) } else { (1.0, -1.0) };
        let past = (w - t) * dir;
        // within half the turn the closing extension holds as before
        if !(past > 0.5 * gap && need < 0.5 * gap) {
            continue;
        }
        if let Some(slot) = further.get_mut(end) {
            *slot = Some(t + dir * past.min(gap - need));
        }
        if let Some(slot) = further.get_mut(other) {
            *slot = Some(t_o + dir_o * need);
        }
    }
    further
}

/// The turn an open arc of a circle or an ellipse leaves between its ends, at spine
/// parameters `tv` (its angle): `2π` less its sweep. `None` for any other curve, a joined
/// end (the chain's spine runs on along the next link) or a closed edge.
pub(crate) fn open_turn(
    body: &Brep,
    e: &crate::link_edge::LinkEdge<'_>,
    joins: [Option<VertexId>; 2],
    tv: [f64; 2],
) -> Option<f64> {
    if joins.iter().any(Option::is_some) {
        return None;
    }
    let (curve, _) = e.curve(body).ok()?;
    if !matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
        return None;
    }
    let gap = core::f64::consts::TAU - (tv[1] - tv[0]).abs();
    (gap > 0.0 && !e.is_closed(body).ok()?).then_some(gap)
}

/// How far past an open end on the edge `e`, an arc of a circle or an ellipse, a run of the chain
/// of `links` goes round before it meets the run past the chain's other end or the chain itself:
/// the turn that all its arcs of that one circle leave, half of it where both ends are on it (row
/// `PF8856`: a rim cut in two by a seam leaves no more open than one that is whole). `None` for any
/// other curve, and where they leave nothing.
pub(crate) fn open_turn_past(
    body: &Brep,
    e: &crate::link_edge::LinkEdge<'_>,
    links: &[EdgePieces],
) -> Option<f64> {
    let (curve, _) = e.curve(body).ok()?;
    let (frame, [a, b]) = match curve {
        Curve::Circle(c) => (*c.frame(), [c.radius().mm(); 2]),
        Curve::Ellipse(c) => (*c.frame(), [c.semi_x().mm(), c.semi_y().mm()]),
        _ => return None,
    };
    let tol = body.resolution().approx().mm();
    // what of the turn an edge of a link holds, where it is an arc of the same curve
    let held = |x: EdgeId| -> Option<f64> {
        let edge = body.edge(x)?;
        let EdgeShape::Curve {
            curve: other,
            interval,
        } = edge.shape()
        else {
            return None;
        };
        let same = matches!(other, Curve::Circle(_) | Curve::Ellipse(_))
            && [0.0, 0.3, 0.7, 1.0].iter().all(|k| {
                let p = other.point(interval.min() + k * interval.length());
                let d = p - frame.origin();
                let [x, y] = [d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec())];
                let at = fmath::atan2(y / b, x / a);
                // the angle runs either way by the curve's sense
                [at, -at]
                    .iter()
                    .any(|t| (curve.point(*t) - p).length() <= tol)
            });
        same.then(|| interval.length())
    };
    let all = links.iter().flat_map(EdgePieces::iter);
    let gap = core::f64::consts::TAU - all.filter_map(held).sum::<f64>();
    let ends = [links.first()?, links.last()?];
    let both = ends.iter().all(|x| x.iter().any(|x| held(x).is_some()));
    (gap > 0.0).then_some(if both { 0.5 * gap } else { gap })
}

/// Whether runs past an open arc's ends to `on` (spine parameters, its ends at `tv`) fit in
/// the turn it leaves open together ([`share_turn`]): then the trace takes them past the
/// closing extension.
pub(crate) fn turn_shared(gap: Option<f64>, tv: [f64; 2], on: [Option<f64>; 2]) -> bool {
    let (Some(gap), [Some(a), Some(b)]) = (gap, on) else {
        return false;
    };
    let past = (tv[0] - a).max(0.0) + (b - tv[1]).max(0.0);
    // the rounding of the sums that made and measure the runs
    let rounding = 8.0 * f64::EPSILON * (tv[0].abs() + tv[1].abs() + gap);
    past <= gap + rounding
}

/// Row PF1957: how far, in spine parameter, the rail on `support` may run on past end `end` (at
/// spine parameter `t_v`) by its face's size: [`REACH`] of the face's length along the spine's
/// tangent there (its box's), the pin's extension of a support surface by its domain's size.
/// A rail that leaves a short edge along a long face (the top's edge of a strip 10 wide, its
/// rail on the side wall running on 30 past the strip to the wall's rim) reaches its crossing
/// as the pin's does. 0 where the face has no box or the spine no speed there.
///
/// [`REACH`] 1.0 is the pin's factor 0.5 after its B465 retry doubles it, taken up front with
/// no retry. The face's box along the tangent is close to the pin's measure, the support
/// surface's parameter domain scaled to 3D, not the same: they differ where the surface's
/// domain is larger than the face (an untrimmed spline, a plane made larger than its loop),
/// on a curved face (the box's length is not the arc's) and on a face slanted to the spine
/// (the box's projection is longer than the face's extent along it).
fn support_reach(body: &Brep, run: &Run, support: FaceId, end: usize, t_v: f64) -> f64 {
    let Some(b) = body.face(support).and_then(scx_brep::Face::bounding_box) else {
        return 0.0;
    };
    let side = if end == 0 {
        Approach::Above
    } else {
        Approach::Below
    };
    let d = run.blend().spine().jet::<1>(t_v, side).d[0];
    let speed = d.length();
    if !(speed.is_finite() && speed > 0.0) {
        return 0.0;
    }
    let size = b.max() - b.min();
    let along = (d.x * size.x).abs() + (d.y * size.y).abs() + (d.z * size.z).abs();
    // `along / speed` in length, over the speed again for the parameter
    REACH * along / (speed * speed)
}

/// [`Missed`] for a refusal of [`crate::plan::run_on_leaves`]: an edge whose curve or
/// reading at the vertex fails is [`Missed::Unread`], never read as no run-on.
fn missed_of(e: crate::PlanError) -> Missed {
    match e {
        crate::PlanError::Exhausted(x) => Missed::Exhausted(x),
        crate::PlanError::Stopped => Missed::Stopped,
        _ => Missed::Unread,
    }
}

/// Where the parabola through the sides `g` at 0, 1/2 and 1 next reaches zero past 1.
fn bends_to([g0, gm, g1]: [f64; 3]) -> Option<f64> {
    let c = 2.0 * (g0 - 2.0 * gm + g1);
    let b = g1 - g0 - c;
    let root = (b * b - 4.0 * c * g0).sqrt();
    // `c = 0` is the line: its root is the secant's, too far already
    let first = [(-b + root) / (2.0 * c), (-b - root) / (2.0 * c)]
        .into_iter()
        .filter(|x| x.is_finite() && *x > 1.0)
        .fold(f64::INFINITY, f64::min);
    first.is_finite().then_some(first)
}

/// The one end face of vertex `v` of edge `e` where it is a run-out's corner as [`end_face`]
/// reads one: two other edges, each between a support (one of `supports`) and that face.
pub(crate) fn runs_out_onto(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    supports: &[FaceId],
) -> Option<FaceId> {
    let vertex = body.vertex(v)?;
    let mut ends = Vec::new();
    for x in vertex.edges().filter(|x| x.id() != e) {
        let fs: Vec<FaceId> = x.fins().map(|g| g.face).collect();
        let off = match fs[..] {
            [s, f] | [f, s] if supports.contains(&s) && !supports.contains(&f) => Some((s, f)),
            _ => None,
        };
        ends.push(off?);
    }
    match ends[..] {
        [(sa, f), (sb, g)] if f == g && sa != sb => Some(f),
        _ => None,
    }
}

/// Whether `e`, between the faces `supports`, ends at its vertex `v` on two end faces that meet in an
/// edge there, each beside one support across a convex edge: a bar's side that bends where `e` runs
/// across. A rail on one support then runs on past its own end face, to where the other one takes
/// the blend over. Where an end face stands up from its support instead, as a boss's wall does, the
/// rail runs into it and has no open stretch to cross.
///
/// # Errors
///
/// [`Halt`] before a step of the two readings of convexity that the budget does not cover, or a set
/// `stop`: that is no answer about the end.
pub(crate) fn ends_on_two(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    supports: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let Some(others) = just::<_, 3>(vertex.edges().filter(|x| x.id() != e)) else {
        return Ok(false);
    };
    let (mut first, mut second, mut between) = (None, None, None);
    for x in others {
        let Some([f, g]) = just(x.fins().map(|f| f.face)) else {
            return Ok(false);
        };
        let (s, end) = match (supports.contains(&f), supports.contains(&g)) {
            (true, false) => (f, g),
            (false, true) => (g, f),
            (false, false) => {
                between = Some([f, g]);
                continue;
            }
            (true, true) => return Ok(false),
        };
        let slot = if first.is_none() {
            &mut first
        } else {
            &mut second
        };
        *slot = Some((s, end, x.id()));
    }
    let (Some((s, f, x)), Some((t, g, y)), Some([a, b])) = (first, second, between) else {
        return Ok(false);
    };
    if s == t || f == g || ((f, g) != (a, b) && (f, g) != (b, a)) {
        return Ok(false);
    }
    for x in [x, y] {
        let sine = crate::turned_back::RUN_ON_SIN;
        match scx_bodyq::convex_at_metered(body, x, v, sine, budget, stop) {
            Ok(scx_bodyq::Convexity::Convex) => {}
            Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
                return Err(Halt::Exhausted(Exhausted { limit }));
            }
            Err(scx_bodyq::BodyqError::Cancelled) => return Err(Halt::Stopped),
            // not proved convex
            Ok(_) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// The items of `it` where there are `N` of them and no more: at most one past the `N`th is read, however
/// many there are.
fn just<T, const N: usize>(it: impl Iterator<Item = T>) -> Option<[T; N]> {
    it.take(N + 1).collect::<Vec<_>>().try_into().ok()
}

/// The edge at `v` other than `e` that bounds face `support`, and its curve: `None` unless
/// there is one such edge.
pub(crate) fn support_edge(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    support: FaceId,
) -> Option<(EdgeId, &Curve)> {
    let mut found = body
        .vertex(v)?
        .edges()
        .filter(|x| x.id() != e && x.fins().any(|g| g.face == support));
    let ek = found.next()?;
    if found.next().is_some() {
        return None;
    }
    match ek.shape() {
        EdgeShape::Curve { curve, .. } => Some((ek.id(), curve)),
        EdgeShape::Collapsed => None,
    }
}

/// Whether edge `x` is proved convex at its end `v`, its faces apart by more than the angle within which
/// an end face runs on ([`crate::turned_back::end_face_runs_on`]).
pub(crate) fn proved_convex(body: &Brep, x: EdgeId, v: VertexId) -> bool {
    matches!(
        scx_bodyq::convex_at(body, x, v, crate::turned_back::RUN_ON_SIN),
        Ok(scx_bodyq::Convexity::Convex)
    )
}

/// Row `PF7341`: per end of edge `e` (`joins` none there), whether one of its blend's rails passes
/// the far end `w` of its side edge at the vertex `v`: `w` lies between the edge and the rail, so the
/// rail does not end on that side edge, and where its face runs on past it (a column's side that
/// goes on down to the round beside its foot) the rail runs on down the face, to be traced as far as it
/// is on it. A side edge that leads away from the rail, or reaches it, is none: there the rail ends
/// at `v`'s own end face, or on the edge. Only at a vertex whose two other edges each run between
/// a support and one end face, neither of them asked ([`runs_out_onto`]). Nor at a convex side edge of a
/// convex blend: no face of the solid lies past it for the rail to run down to, the end face bounds the
/// material, and the grown domain does. Nor where the side edge carried on straight meets the rail off
/// the support's face: there no end turns back onto a shelf ([`crate::turned_back::turned_back`] asks the
/// same), and the end is cut where the blend comes to it.
///
/// # Errors
///
/// [`TraceError::Exhausted`] or [`TraceError::Stopped`] from reading that point on the face.
///
/// `feet`: the points the rails start from beside the edge's middle `at`, on `faces`. Read before the
/// trace and first order (a rail is taken to keep its distance): it says only that the trace may
/// go on past a support's grown domain, and decides no end.
pub(crate) fn passes_side_edges(
    body: &Brep,
    e: &crate::link_edge::LinkEdge<'_>,
    faces: [FaceId; 2],
    (at, feet): (Point3, [Point3; 2]),
    joins: [Option<VertexId>; 2],
    asked: impl Fn(EdgeId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[bool; 2], TraceError> {
    let Ok(ends) = e.ends(body) else {
        return Ok([false; 2]);
    };
    let zone = body.resolution().zone().mm();
    let sides = |e: EdgeId, v: VertexId| faces.map(|f| support_edge(body, v, e, f).map(|(x, _)| x));
    let mut passes = |e: EdgeId, v: VertexId, x: EdgeId, support: FaceId, foot: Point3| {
        if proved_convex(body, e, v) && proved_convex(body, x, v) {
            return Ok(false);
        }
        let (Some(from), Some(x)) = (body.vertex(v), body.edge(x)) else {
            return Ok(false);
        };
        let w = if x.start().id() == v {
            x.end()
        } else {
            x.start()
        };
        let over = foot - at;
        let along = (w.point() - from.point()).dot(over) / over.length();
        if !(along > zone && along < over.length() - zone) {
            return Ok(false);
        }
        let meets = from.point() + (w.point() - from.point()) * (over.length() / along);
        match scx_bodyq::face_contains(body, support, meets, budget, stop) {
            Ok(on) => Ok(on),
            Err(scx_bodyq::BodyqError::Cancelled) => Err(TraceError::Stopped),
            Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
                Err(TraceError::Exhausted(Exhausted { limit }))
            }
            Err(_) => Ok(false),
        }
    };
    let mut out = [false; 2];
    for (((end, slot), v), join) in out.iter_mut().enumerate().zip(ends).zip(joins) {
        let e = e.at_end(end);
        let [Some(a), Some(b)] = sides(e, v) else {
            continue;
        };
        *slot = join.is_none()
            && ends[0] != ends[1]
            && !asked(a)
            && !asked(b)
            && runs_out_onto(body, v, e, &faces).is_some()
            && (passes(e, v, a, faces[0], feet[0])? || passes(e, v, b, faces[1], feet[1])?);
    }
    Ok(out)
}

/// Where a blend as wide as its face, near enough, may fall ([`far_ends`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct FarEnd {
    /// The rail (0 or 1) on that face, and its end (0 or 1).
    pub(crate) rail: usize,
    pub(crate) end: usize,
    /// The side edge the rail passes.
    pub(crate) side: EdgeId,
    /// The corner at the face's far end the rail comes by ([`far_corner`]).
    corner: Option<VertexId>,
    /// A point the face's depth is measured from, the unit direction across the face, and that depth.
    from: Point3,
    across: Vec3,
    depth: f64,
    /// The rounding of a depth read from the stored coordinates.
    rounding: f64,
}

/// The rounding of a depth across a face read from stored coordinates no larger than `size`.
pub(crate) fn depth_rounding(size: f64) -> f64 {
    scx_num::certified::gamma(16) * 4.0 * size
}

/// The far ends of a blend's rails, and per rail and end the proof owed where a normal refused on the way
/// was read as the pin reads it.
pub(crate) type FarEnds = Retried<Vec<FarEnd>, [[Option<scx_num::cert::Owed>; 2]; 2]>;

impl FarEnds {
    /// The ends, what their reads owe added to `owed` (the first one stands).
    pub(crate) fn owing(self, owed: &mut Option<scx_num::cert::Owed>) -> Vec<FarEnd> {
        *owed = self.retried.into_iter().flatten().fold(*owed, Option::or);
        self.value
    }
}

impl FarEnd {
    /// How far `p`, a point on the rail, stands short of the face's far end.
    pub(crate) fn short(&self, p: Point3) -> f64 {
        self.depth - (p - self.from).dot(self.across)
    }

    /// Whether the stored numbers do not tell the rail through `p` from one on the far end.
    pub(crate) fn untold(&self, p: Point3) -> bool {
        self.short(p) <= self.rounding
    }

    /// Whether `leave` shows the rail short of the far end: it crosses off its face there by more than the
    /// crossing's own bound, and at the face's corner ([`far_corner`]; a crossing at another vertex the
    /// boundary is split at says nothing of that corner). One that crosses farther along (the round below
    /// tangent to the rail at the corner) leaves a sliver of the face the check does not settle.
    pub(crate) fn shown_short(&self, leave: &Leave) -> bool {
        leave.contact().is_none()
            && self.corner.is_some()
            && leave.vertex() == self.corner
            && self.short(leave.point()) > leave.bound() + self.rounding
    }
}

/// The corner of `face` a rail passing its side edge `side` past the vertex `w` comes by at the face's far
/// end: the first vertex `at_end` holds for, along the face's boundary from `w` away from `side`. Not `w`
/// itself, where the end face runs on into the next, nor a vertex the boundary is split at on the way.
fn far_corner(
    body: &Brep,
    face: FaceId,
    (side, w): (EdgeId, VertexId),
    at_end: impl Fn(Point3) -> bool,
) -> Option<VertexId> {
    body.face(face)?.loops().find_map(|l| {
        let uses: Vec<_> = l.uses().collect();
        let i = uses.iter().position(|u| u.edge().id() == side)?;
        let n = uses.len();
        let ahead = uses.get(i)?.end().id() == w;
        (1..n).find_map(|k| {
            let u = uses.get(if ahead { i + k } else { i + n - k } % n)?;
            let to = if ahead { u.end() } else { u.start() };
            at_end(to.point()).then(|| to.id())
        })
    })
}

/// Row `PF8754`: where a rail of `e`'s convex blend comes within `tol` of its face's far end, where a
/// support is a net, the end face runs on smoothly past the side edge into the face beyond
/// ([`crate::turned_back::end_face_runs_on`]) and the side edge is not proved convex. The blend is as
/// wide as its face: it runs on down that face, or a last place wider it stands off it and ends on the
/// end face, and rounding says which. So the blend is refused unless its rail is shown short of the end:
/// one the stored numbers do not tell from it before the trace ([`FarEnd::untold`]), any other by its
/// crossing ([`FarEnd::shown_short`]). Between planes [`crate::trace`]'s `rests` reads a rail on the end in
/// closed form, and only one just short of it, past which a face is still a net, is held to its crossing:
/// a body on nets that are planes is read so ([`crate::flat_corner::nets`]). A blend as wide as a face whose end face stops at the side edge is the same body either
/// way. So is one at a convex side edge: there the end face bounds the material the blend cuts, and
/// nothing is left standing on it.
///
/// `feet` and `at` as in [`passes_side_edges`].
///
/// A normal refused on the way is read as the pin reads it, and may leave an end out or put one in: the
/// proof owed is handed up per rail and end, with no end found too ([`crate::retried`]).
///
/// # Errors
///
/// As [`crate::turned_back::end_face_runs_on`].
pub(crate) fn far_ends(
    body: &Brep,
    e: &crate::link_edge::LinkEdge<'_>,
    faces: [FaceId; 2],
    (at, feet): (Point3, [Point3; 2]),
    convex: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FarEnds, TraceError> {
    let mut out = FarEnds {
        value: Vec::new(),
        retried: [[None; 2]; 2],
    };
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    let Ok(ends) = e.ends(body) else {
        return Ok(out);
    };
    if !convex {
        return Ok(out);
    }
    let on_nets = faces.into_iter().any(net);
    for (rail, (&support, foot)) in faces.iter().zip(feet).enumerate() {
        let over = foot - at;
        let width = over.length();
        // how far across the face reaches, and the largest coordinate that is read from
        let (mut depth, mut size) = (0.0_f64, at.to_vec().length() + foot.to_vec().length());
        for u in body
            .face(support)
            .into_iter()
            .flat_map(|f| f.uses().collect::<Vec<_>>())
        {
            for w in [u.start(), u.end()] {
                depth = depth.max((w.point() - at).dot(over) / width);
                size = size.max(w.point().to_vec().length());
            }
        }
        // short of the end the rail is known to `tol`; past it, the stored numbers tell
        let rounding = depth_rounding(size);
        if !(-rounding..=tol.max(rounding)).contains(&(depth - width)) {
            continue;
        }
        for (at_end, v) in ends.into_iter().enumerate() {
            let e = e.at_end(at_end);
            let (Some(end_face), Some((side, _))) = (
                runs_out_onto(body, v, e, &faces),
                support_edge(body, v, e, support),
            ) else {
                continue;
            };
            if proved_convex(body, side, v) {
                continue;
            }
            let Some(far) = body
                .edge(side)
                .and_then(|x| [x.start(), x.end()].into_iter().find(|w| w.id() != v))
            else {
                continue;
            };
            // between planes, only where the rail may run on beside a face that is a net
            let beyond = far.edges().any(|x| x.fins().any(|f| net(f.face)));
            if !on_nets && !beyond {
                continue;
            }
            let end = crate::turned_back::TurnedBack {
                rail,
                side,
                far: far.id(),
                support,
                end_face,
                t: 0.0,
                point: foot,
                along: None,
            };
            let runs_on = crate::turned_back::end_face_runs_on(body, &end, convex, budget, stop)?;
            if let Some(slot) = out.retried.get_mut(rail).and_then(|r| r.get_mut(at_end)) {
                *slot = runs_on.retried;
            }
            if runs_on.value {
                out.value.push(FarEnd {
                    rail,
                    end: at_end,
                    side,
                    corner: far_corner(body, support, (side, far.id()), |p| {
                        depth - (p - at).dot(over) / width <= rounding
                    }),
                    from: at,
                    across: over / width,
                    depth,
                    rounding,
                });
            }
        }
    }
    Ok(out)
}

/// Which end of `e` is `v` (`0` its start); `None` for a closed edge.
pub(crate) fn end_at(body: &Brep, e: EdgeId, v: VertexId) -> Option<usize> {
    let edge = body.edge(e)?;
    match (edge.start().id() == v, edge.end().id() == v) {
        (true, false) => Some(0),
        (false, true) => Some(1),
        _ => None,
    }
}

/// The traced run of `e`, with its leaves.
pub(crate) fn run_of(plan: &Plan, e: EdgeId) -> Option<(&Run, &[Leave])> {
    plan.first_run(e)
}

/// The run of `e` that reaches its end at `v`, with its leaves: the piece it rolled on to
/// that end over a smooth seam part way along ([`crate::plan::Planned::run_ending`], the pin's
/// geometry after its rollover), else the traced run ([`run_of`]).
pub(crate) fn run_at(plan: &Plan, e: EdgeId, v: VertexId) -> Option<(&Run, &[Leave])> {
    plan.chains()
        .iter()
        .find_map(|c| c.piece_ending(e, v))
        .or_else(|| run_of(plan, e))
}

/// The side edge between support `support` of the run on `e` and end face `f` at `e`'s end `v`,
/// with the vertex it leaves the end from. That is `v`, or, where the support is a face the
/// round rolled onto part way along (row `PF4949`), the far vertex `W` of the rolled-off
/// face's side edge: the end face's boundary runs on there between the end face and the
/// support (the pin's `side_edgeuse_across_rolled_edge`). `None` where `f` meets the support
/// at neither.
fn side_edge(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    support: FaceId,
    f: FaceId,
) -> Option<(scx_brep::Edge<'_>, VertexId)> {
    let between = |w: VertexId, a: FaceId| {
        body.vertex(w)?.edges().find(|x| {
            let fs: Vec<FaceId> = x.fins().map(|g| g.face).collect();
            fs.contains(&a) && fs.contains(&f)
        })
    };
    if let Some(x) = between(v, support) {
        return Some((x, v));
    }
    let own: Vec<FaceId> = body.edge(e)?.fins().map(|g| g.face).collect();
    own.into_iter().find_map(|off| {
        let x = between(v, off)?;
        let w = match x.ends() {
            [a, b] if a == v && b != v => b,
            [a, b] if b == v && a != v => a,
            _ => return None,
        };
        // across the rolled-over edge only: it leaves `W` between the two faces
        body.vertex(w)?.edges().find(|t| {
            let fs: Vec<FaceId> = t.fins().map(|g| g.face).collect();
            fs.contains(&off) && fs.contains(&support)
        })?;
        Some((between(w, support)?, w))
    })
}

/// The two blended edges at the mixed corner `v` (row `BL11`) whose rails cross before
/// it ([`crate::corner::CornerRoute::RailsCross`], research 80 "`BL35j` as built"): they
/// touch there (meet tangent, here turning back on each other, so their common face closes
/// to a cusp: 76's rails-cross peg) and one of the blended edges runs out there, unled by
/// any leave. Pass 1's round would then end by running out against the other pass's round
/// across the cusp, a corner the two passes do not define. `None` where no such pair is.
pub(crate) fn rails_cross(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    blended: &[EdgeId],
) -> Option<[EdgeId; 2]> {
    let touch = |a: EdgeId, b: EdgeId| crate::chain::touch(body, a, b, v).unwrap_or(false);
    let pair = blended.iter().find_map(|&a| {
        blended
            .iter()
            .find(|&&b| a != b && touch(a, b))
            .map(|&b| [a, b])
    })?;
    blended
        .iter()
        .any(|&e| runs_out(plan, body, v, e))
        .then_some(pair)
}

/// Whether a rail of the run on `e` runs out at `v`, unled by any leave.
fn runs_out(plan: &Plan, body: &Brep, v: VertexId, e: EdgeId) -> bool {
    let (Some((run, leaves)), Some(end)) = (run_of(plan, e), end_at(body, e, v)) else {
        return false;
    };
    run.ends().iter().enumerate().any(|(j, ends)| {
        matches!(ends.get(end), Some(TraceEnd::RunsOut { .. }))
            && !leaves.iter().any(|l| l.rail() == j && l.end() == end)
    })
}

/// The least sine of the angle by which a spoke's faces must clear each other's planes
/// ([`spoke`]): nearer than that the end is refused, not built.
const CLEAR: f64 = 1e-2;

/// A run-out rail's end past its support edge's far end (row `BL35s`, research 80's
/// "BL35s as built"): the support `S_k`'s edge `e_k = S_k ∩ F` runs from the vertex `v` to
/// its far vertex `W`, where `F`'s next edge `N` (between `F` and a face `X`) and `S_k`'s
/// next edge `M` (between `S_k` and `X`) leave; the rail crosses `e_k`'s line past `W` at
/// `R`. The round cut by `F`'s plane then reaches below `X`: the part of the cut beyond `N`
/// is a new face on `F`'s plane facing the round, bounded by the cut from `N` to `R`, the
/// spoke from `R` back along `e_k`'s line to `W`, and `N` from `W` to where the cut crosses
/// it. `e_k` and `v` go.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SpokeAt {
    /// The rail that ran out.
    pub(crate) rail: usize,
    /// Its support's edge on the end face, `e_k`.
    pub(crate) edge: EdgeId,
    /// That edge's far vertex, `W`.
    pub(crate) far: VertexId,
    /// The end face's next edge at `W`, `N`.
    pub(crate) across: EdgeId,
    /// The support's next edge at `W`, `M`.
    pub(crate) along: EdgeId,
    /// The face beyond both, `X`.
    pub(crate) beyond: FaceId,
    /// The rail's end, `R`.
    pub(crate) end: Point3,
}

/// The spoke end of rail `k` of `run` at `v` on end face `f`, where the rail crosses its
/// support's edge's line past the far end at parameter `t`, by the faces' shape and their
/// planes (no search): `S_k`, `F` and `X` planes, `e_k` and `N` lines, `W` with the three
/// edges `e_k`, `N` and `M` only; `M` leaving `W` into `F`'s outer side and the spoke
/// running into `X`'s inner side, each by more than [`CLEAR`]; `R` on `e_k`'s line past `W`
/// by more than `reach`; `N` leaving `W` to the side of `e_k`'s line the other rail's foot is on
/// (row PF7333). The cut runs from that foot to `R`, so it lies on that side alone: an `N` that
/// leaves to the other side never meets it, and the end is read as turned back
/// ([`crate::turned_back`]), a concave round's beside a step. `None` otherwise.
pub(crate) fn spoke(
    body: &Brep,
    run: &Run,
    k: usize,
    f: FaceId,
    v: VertexId,
    t: f64,
    reach: f64,
) -> Option<SpokeAt> {
    let sk = *run.faces().get(k)?;
    let s = run.blend().supports().get(k)?;
    let r = s.surface().point(s.rail().point(t));
    let faces = |x: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(x)?.fins().map(|g| g.face).collect();
        let [a, b]: [FaceId; 2] = fs.try_into().ok()?;
        (a != b).then_some([a, b])
    };
    let e = body
        .vertex(v)?
        .edges()
        .find(|x| faces(x.id()).is_some_and(|fs| fs.contains(&sk) && fs.contains(&f)))?;
    let (ek, start) = (e.id(), e.start().id());
    let w = if start == v { e.end().id() } else { start };
    if w == v
        || !matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    {
        return None;
    }
    let at_w: Vec<EdgeId> = body.vertex(w)?.edges().map(scx_brep::Edge::id).collect();
    if at_w.len() != 3 || !at_w.contains(&ek) {
        return None;
    }
    let mut across = None;
    let mut along = None;
    for &x in at_w.iter().filter(|&&x| x != ek) {
        match faces(x)? {
            [a, g] | [g, a] if a == f && g != sk => across = Some((x, g)),
            [a, g] | [g, a] if a == sk && g != f => along = Some((x, g)),
            _ => return None,
        }
    }
    let ((n, beyond), (m, x2)) = (across?, along?);
    if beyond != x2 {
        return None;
    }
    let plane = |g: FaceId| -> Option<Vec3> { outward(body, g) };
    let (out_f, out_x) = (plane(f)?, plane(beyond)?);
    plane(sk)?;
    if !matches!(
        body.edge(n)?.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    ) {
        return None;
    }
    let (pv, pw) = (body.vertex(v)?.point(), body.vertex(w)?.point());
    let u = Vec3::from((pw - pv).normalized()?);
    // M leaves W into F's outer side, the spoke runs into X's inner side
    let m_out = leaving(body, m, w)?;
    if !(m_out.dot(out_f) > CLEAR && u.dot(out_x) < -CLEAR) {
        return None;
    }
    let o = run.blend().supports().get(1 - k)?;
    let foot = o.surface().point(o.rail().point(t)) - r;
    let n_out = leaving(body, n, w)?;
    if !on_foot_side(u, n_out, foot) {
        return None;
    }
    let past = (r - pw).dot(u);
    let off = (r - pw) - u * past;
    (past > reach && off.length() <= reach).then_some(SpokeAt {
        rail: k,
        edge: ek,
        far: w,
        across: n,
        along: m,
        beyond,
        end: r,
    })
}

/// Whether a direction `n` leaves the line along the unit `u` to the side `foot` lies on, all
/// on one plane ([`spoke`], row PF7333). Along the line itself is neither side.
fn on_foot_side(u: Vec3, n: Vec3, foot: Vec3) -> bool {
    let square = |x: Vec3| x - u * x.dot(u);
    square(n).dot(square(foot)) > 0.0
}

/// The unit outward normal of plane face `g` (away from the solid); `None` for any other
/// surface.
pub(crate) fn outward(body: &Brep, g: FaceId) -> Option<Vec3> {
    let face = body.face(g)?;
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    outward_of(body, g, p)
}

/// The unit outward normal of face `g`, whose surface is the plane `p` or proved one
/// ([`crate::flat::Flats::plane`], its normal the surface's own).
pub(crate) fn outward_of(body: &Brep, g: FaceId, p: &Plane) -> Option<Vec3> {
    let n = Vec3::from(p.frame().z());
    Some(
        if body.face(g)?.shell(FaceSide::Front).region().is_solid() {
            -n
        } else {
            n
        },
    )
}

/// The unit tangent of edge `x` leaving its end `w`.
pub(crate) fn leaving(body: &Brep, x: EdgeId, w: VertexId) -> Option<Vec3> {
    let edge = body.edge(x)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    if edge.start().id() == w {
        curve
            .tangent_dir(interval.min(), Approach::Above)
            .map(Vec3::from)
    } else if edge.end().id() == w {
        curve
            .tangent_dir(interval.max(), Approach::Below)
            .map(|d| -Vec3::from(d))
    } else {
        None
    }
}

/// Whether the body leaves room for a spoke's new face, whose box (with the round's cut
/// over it) is `region`: no face but the support, the end face and the face beyond meets
/// it, and no edge of those three but `e_k`, `N` and `M` does, within `reach`. Every other
/// part of the body is then clear of the new face, so it bounds the solid there alone.
pub(crate) fn clear(
    body: &Brep,
    s: &SpokeAt,
    own: [FaceId; 2],
    region: Extent3d,
    reach: f64,
) -> bool {
    let Some(grown) = region.expanded(reach) else {
        return false;
    };
    let [sk, f] = own;
    let mine = [sk, f, s.beyond];
    if body.faces_meeting(grown).any(|g| !mine.contains(&g.id())) {
        return false;
    }
    let skip = [s.edge, s.across, s.along];
    body.edges().all(|x| {
        if skip.contains(&x.id()) || !x.fins().any(|g| mine.contains(&g.face)) {
            return true;
        }
        x.bounding_box()
            .is_some_and(|b| b.are_disjoint(&grown, 0.0))
    })
}

/// The most edges [`side_chain`] walks along a face's side past a blend's end.
const SIDE_EDGES: usize = 16;

/// The most pieces [`no_deeper`] splits a side edge into. A piece's enclosure narrows in
/// proportion to its length, so a bound not met by then is not proved.
const DEPTH_PIECES: usize = 1 << 12;

/// The side of face `f` past the end `v` of a blend along its edge `e` (#24528's run on
/// into the part): `f`'s edges running on smoothly from `e` at `v`, each from the last, in
/// order, to the vertex `corner` where `f`'s next edge `next` turns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SideChain {
    /// The side edges, from `v` on.
    pub(crate) edges: Vec<EdgeId>,
    /// Where the side turns.
    pub(crate) corner: VertexId,
    /// `f`'s edge on from `corner`.
    pub(crate) next: EdgeId,
}

/// [`SideChain`] of face `f` past `v` along `e`; `None` where no edge of `f` runs on from `e`
/// at `v`, where `f` meets a vertex of the walk at other than one edge besides the one
/// walked in on, or where the walk closes or passes [`SIDE_EDGES`] edges.
///
/// # Errors
///
/// [`TraceError`] where an edge is not read.
pub(crate) fn side_chain(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    f: FaceId,
) -> Result<Option<SideChain>, TraceError> {
    // the one edge of `f` at `w` other than `x`
    let beside = |w: VertexId, x: EdgeId| -> Option<EdgeId> {
        let mut on_f = body
            .vertex(w)?
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&y| {
                y != x
                    && body
                        .edge(y)
                        .is_some_and(|ey| ey.fins().any(|fin| fin.face == f))
            });
        let first = on_f.next()?;
        on_f.all(|y| y == first).then_some(first)
    };
    let mut edges = Vec::new();
    let (mut x, mut w) = (e, v);
    for _ in 0..SIDE_EDGES {
        let Some(y) = beside(w, x) else {
            return Ok(None);
        };
        if !crate::chain::runs_on(body, x, y, w)? {
            return Ok((!edges.is_empty()).then_some(SideChain {
                edges,
                corner: w,
                next: y,
            }));
        }
        let edge = body.edge(y).ok_or(TraceError::NoEdge { edge: y })?;
        let (s, t) = (edge.start().id(), edge.end().id());
        let far = if s == w { t } else { s };
        if s == t || far == v {
            return Ok(None);
        }
        edges.push(y);
        (x, w) = (y, far);
    }
    Ok(None)
}

/// Whether every point of `edges` lies within `limit` of `o` along unit `m`,
/// `(p - o) · m <= limit`, proved on enclosures of the curves' pieces
/// ([`Curve::enclose_over`]), split in halves until each piece's bound holds; `false` where
/// a bound is not proved within [`DEPTH_PIECES`] pieces of an edge.
///
/// # Errors
///
/// [`TraceError`] where an edge is not read; the budget's.
pub(crate) fn no_deeper(
    body: &Brep,
    edges: &[EdgeId],
    o: Point3,
    m: Vec3,
    limit: f64,
    budget: &mut Budget,
) -> Result<bool, TraceError> {
    // the largest of a linear function over a box, rounded up by a few ulps of its terms
    let top = |b: Point3<Ivl>| {
        let along = |i: Ivl, c: f64, k: f64| {
            let (a, z) = ((i.lo - c) * k, (i.hi - c) * k);
            a.max(z) + 4.0 * f64::EPSILON * (a.abs() + z.abs() + c.abs() * k.abs())
        };
        along(b.x, o.x, m.x) + along(b.y, o.y, m.y) + along(b.z, o.z, m.z)
    };
    for &x in edges {
        let (curve, [a, b]) = crate::chain::curve_of(body, x)?;
        let mut pieces = vec![(a, b)];
        let mut split = 0;
        while let Some((a, b)) = pieces.pop() {
            budget.charge(1)?;
            let bound = top(curve.enclose_over(a, b));
            if bound <= limit {
                continue;
            }
            let mid = 0.5 * (a + b);
            split += 1;
            if !(bound.is_finite() && a < mid && mid < b) || split >= DEPTH_PIECES {
                return Ok(false);
            }
            pieces.push((a, mid));
            pieces.push((mid, b));
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use core::f64::consts::TAU;
    use std::sync::Arc;

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_curve::Ellipse;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// A rail that is a whole circle, asked further than a turn, comes to an edge it never meets where its first
    /// turn passes nearest: a line and a wider circle placed at known turns from the start, 0.9 off there. The place
    /// is held by its distance, which the search settles to the tolerance.
    #[test]
    fn a_circle_rail_comes_nearest_within_its_first_turn() {
        let tol = Document::default().resolution().approx().mm();
        let circle = |o: Point3, r: f64| {
            let f = Frame::new(o, Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let mut wrong = Vec::new();
        for (start, way) in [(0.0, 1.0), (0.0, -1.0), (1.3, 1.0), (1.3, -1.0)] {
            for turns in [0.02, 0.08, 0.125, 0.25, 0.5, 0.75, 0.9] {
                let at = start + way * turns * TAU;
                let out = Vec3::new(fmath::cos(at), fmath::sin(at), 0.0);
                let across = Vec3::new(-out.y, out.x, 0.0);
                for r in [3.0, 6.7, 11.0] {
                    let line = Line::new(Point3::ORIGIN + out * (r + 0.9), across).unwrap();
                    let far = Point3::ORIGIN - out * (2.5 * r);
                    let wide = circle(far, 3.5 * r + 0.9);
                    for (what, edge, span) in [
                        ("line", Curve::Line(line), [-1.0, 1.0]),
                        ("circle", wide, [at - 0.2, at + 0.2]),
                    ] {
                        let got = comes_near(
                            &circle(Point3::ORIGIN, r),
                            (&edge, Extent1d::new(span[0], span[1]).unwrap()),
                            [start, start + way * 2.0 * TAU],
                            tol,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        );
                        let place = match got {
                            Ok(Some(ComesTo::At { t, .. })) => Some(t),
                            _ => None,
                        };
                        let nearest = place.is_some_and(|t| {
                            let p = Vec3::new(fmath::cos(t), fmath::sin(t), 0.0) * r;
                            let off = if what == "line" {
                                r + 0.9 - p.dot(out)
                            } else {
                                3.5 * r + 0.9 - (p + out * (2.5 * r)).length()
                            };
                            (t - at).abs() < 0.5 * TAU && off <= 0.9 + tol
                        });
                        if !nearest {
                            wrong.push(format!(
                                "{what}, r {r}, {turns} turns from {start}: at {place:?} for {at}"
                            ));
                        }
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    }

    /// The rail of a disc of radius 20 rounded by 2, and an ellipse about it of half axes 24 and 19, moved by `off` along
    /// the short one: from 59 degrees on the rail nears both ends of the short axis, never to meet the ellipse.
    fn rail_in_an_ellipse(off: f64) -> [Curve; 2] {
        let at = |y: f64| Frame::new(Point3::new(0.0, y, 0.0), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let rail = Circle::new(at(0.0), mm(18.0), Sense::Forward).unwrap();
        let ellipse = Ellipse::new(at(off), mm(24.0), mm(19.0), Sense::Forward).unwrap();
        [Curve::Circle(rail), Curve::Ellipse(ellipse)]
    }

    /// The first near place ahead is the rail's end, though one half a turn on is as near (`off` 0) or nearer: at the
    /// short axis on the side the rail runs to, either way round.
    #[test]
    fn a_rail_comes_to_the_first_near_place_ahead_not_the_nearest() {
        let tol = Document::default().resolution().approx().mm();
        for (off, way) in [
            (0.0, 1.0),
            (0.05, 1.0),
            (-0.05, 1.0),
            (0.0, -1.0),
            (0.05, -1.0),
        ] {
            let [rail, edge] = rail_in_an_ellipse(off);
            // the edge's piece about the end of the short axis the rail comes to
            let [t_v, first] = [59.0_f64, 90.0].map(|a| way * a.to_radians());
            let over = Extent1d::new(first - 0.5, first + 0.5).unwrap();
            let limit = t_v + way * 5.0;
            let got = comes_near(
                &rail,
                (&edge, over),
                [t_v, limit],
                tol,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let Ok(Some(ComesTo::At { t, .. })) = got else {
                panic!("{off} {way}: no place")
            };
            assert!((t - first).abs() < 1e-6, "{off} {way}: {t}, not {first}");
        }
    }

    /// A hollow's arc that ends short of its crown and the same arc written as a spline: the rail comes to the
    /// crown of the circle either way.
    #[test]
    fn a_rail_comes_to_the_same_place_past_an_arc_and_its_spline_copy() {
        let tol = Document::default().resolution().approx().mm();
        let f = Frame::new(Point3::new(5.0, -14.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let hollow = Circle::new(f, Length::from_mm(14.87), Sense::Forward).unwrap();
        let arc = Curve::Circle(hollow);
        let over = Extent1d::new(1.7, 1.9).unwrap();
        let copy = Curve::Nurbs(Arc::new(arc.nurbs_over(over).unwrap()));
        let rail = Curve::Line(Line::new(Point3::new(0.0, 2.0, 0.0), Vec3::X).unwrap());
        for edge in [&arc, &copy] {
            let got = comes_near(
                &rail,
                (edge, over),
                [0.0, 40.0],
                tol,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let Ok(Some(ComesTo::At { t, .. })) = got else {
                panic!("no place")
            };
            assert!((t - 5.0).abs() < 1e-6, "{t}");
        }
    }

    /// The clamped spline over `knots` through no more than its controls `xy`, as it is or run the other way.
    fn flat_spline(degree: usize, knots: &[f64], xy: &[[f64; 2]], back: bool) -> Curve {
        let mut knots = knots.to_vec();
        let mut points: Vec<_> = xy.iter().map(|[x, y]| [*x, *y, 0.0]).collect();
        if back {
            let end = knots.last().copied().unwrap();
            knots = knots.iter().rev().map(|k| end - k).collect();
            points.reverse();
        }
        let knots = KnotVector::new(degree, knots).unwrap();
        Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ))
    }

    /// Where the level rail `high` up comes to `edge`, run on from `way[0]` to `way[1]`.
    fn level_comes_to(edge: &Curve, high: f64, way: [f64; 2]) -> Option<f64> {
        let rail = Curve::Line(Line::new(Point3::new(0.0, high, 0.0), Vec3::X).unwrap());
        let Curve::Nurbs(n) = edge else { panic!() };
        let tol = Document::default().resolution().approx().mm();
        let got = comes_near(
            &rail,
            (edge, n.domain()),
            way,
            tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        match got.unwrap() {
            Some(ComesTo::At { t, .. }) => Some(t),
            _ => None,
        }
    }

    /// A place where the rail only stops nearing the edge, or parts from it by less than the resolution and nears it
    /// on, does not end it; one where it parts by more does. The same whichever way the edge or the rail runs.
    #[test]
    fn a_rail_runs_on_past_a_shoulder_to_the_crown() {
        let y = [0.0, 1.75, 0.5, 1.25, 1.0];
        let edge = |tilt: f64, back: bool| {
            let xy: Vec<_> = (0_u8..)
                .zip(y)
                .map(|(i, y)| [3.0 * f64::from(i), y + tilt * f64::from(i) / 4.0])
                .collect();
            let knots = [[0.0; 5], [1.0; 5]].concat();
            flat_spline(4, &knots, &xy, back)
        };
        for (tilt, first) in [
            (-0.01, 5.665_779),
            // a dip 4e-7 deep
            (-1e-4, 10.499_733),
            (0.0, 10.5),
            (0.01, 10.526_357),
        ] {
            for back in [false, true] {
                let got = level_comes_to(&edge(tilt, back), 2.0, [0.0, 12.0]);
                assert!(
                    got.is_some_and(|t| (t - first).abs() < 2e-5),
                    "{tilt} {back}: {got:?} for {first}"
                );
            }
        }
        for back in [false, true] {
            let got = level_comes_to(&edge(0.0, back), 2.0, [12.0, 0.0]);
            assert!(
                got.is_some_and(|t| (t - 10.5).abs() < 1e-5),
                "{back}: {got:?}"
            );
        }
    }

    /// A dip of 3.4e-5 behind the first crown, over three times the resolution, ends the rail there however short the
    /// side is, whether the second crown stands clear of the rail (2.4) or past it (1.04): the looks away from a
    /// place stop at the next one, so none of them passes over the dip.
    #[test]
    fn a_rail_ends_before_a_dip_however_short() {
        for long in [12.0, 1.0, 0.1, 0.01] {
            let xy: Vec<_> = (0_u8..)
                .zip([0.0, 1.75, 0.5, 1.25, 1.0])
                .map(|(i, y)| {
                    let i = f64::from(i) / 4.0;
                    [long * i, y - 0.002 * i]
                })
                .collect();
            let knots = [[0.0; 5], [1.0; 5]].concat();
            for back in [false, true] {
                for high in [1.04, 2.4] {
                    let got = level_comes_to(&flat_spline(4, &knots, &xy, back), high, [0.0, long]);
                    assert!(
                        got.is_some_and(|t| (t - 0.487_303_211 * long).abs() < 2e-6),
                        "{long} {back} {high}: {got:?}"
                    );
                }
            }
        }
    }

    /// The fall behind a crown counts from the resolution on, 1e-5: one of 1.04e-5 ends the rail, one of 9.5e-6 does not.
    #[test]
    fn a_dip_counts_from_the_resolution_on() {
        for (tilt, first) in [(-0.0009, 0.491_437_0), (-0.000_85, 0.874_810_9)] {
            let xy: Vec<_> = (0_u8..)
                .zip([0.0, 1.75, 0.5, 1.25, 1.0])
                .map(|(i, y)| {
                    let i = f64::from(i) / 4.0;
                    [12.0 * i, y + tilt * i]
                })
                .collect();
            let knots = [[0.0; 5], [1.0; 5]].concat();
            for back in [false, true] {
                let got = level_comes_to(&flat_spline(4, &knots, &xy, back), 2.4, [0.0, 12.0]);
                assert!(
                    got.is_some_and(|t| (t - 12.0 * first).abs() < 1e-3),
                    "{tilt} {back}: {got:?}"
                );
            }
        }
    }

    /// Two circles that touch from outside: the rail ends at the touch to 1e-7, from either side and however far it is
    /// asked on, though the distance about it is nothing but rounding.
    #[test]
    fn a_rail_that_touches_its_edge_ends_at_the_touch() {
        let tol = Document::default().resolution().approx().mm();
        let about = |x: f64, y: f64, r: f64| {
            let frame = Frame::new(Point3::new(x, y, 40.0), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let to = 1.2_f64;
        let rail = about(0.0, 0.0, 49.5);
        let edge = about(55.0 * fmath::cos(to), 55.0 * fmath::sin(to), 5.5);
        for way in [
            [to - 0.04, to + 0.9],
            [to - 0.013, to + 3.5],
            [to + 0.04, to - 0.9],
            [to + 0.021, to - 3.5],
        ] {
            let got = comes_near(
                &rail,
                (&edge, Extent1d::new(0.0, TAU).unwrap()),
                way,
                tol,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let Ok(Some(ComesTo::At { t, .. })) = got else {
                panic!("{way:?}: no place")
            };
            assert!(
                (t - to).abs() * 49.5 < 1e-7,
                "{way:?}: {:e}",
                (t - to) * 49.5
            );
        }
    }

    /// A crown so flat that its place is only known as a stretch still ends the rail, at its middle.
    #[test]
    fn a_rail_ends_at_a_flat_crown() {
        let xy: Vec<_> = (0_u8..)
            .zip([0.0, 2.0, 0.0, 2.0, 0.0])
            .map(|(i, y)| [3.0 * f64::from(i), y])
            .collect();
        let knots = [[0.0; 5], [1.0; 5]].concat();
        for back in [false, true] {
            for way in [[0.0, 12.0], [12.0, 0.0]] {
                let got = level_comes_to(&flat_spline(4, &knots, &xy, back), 2.0, way);
                assert!(
                    got.is_some_and(|t| (t - 6.0).abs() < 1e-2),
                    "{back} {way:?}: {got:?}"
                );
            }
        }
    }

    /// An edge that is level at a double knot and bends toward the rail behind it: the rail runs on past the knot to
    /// where it meets the edge, or to where it is nearest. At a corner that stands out it ends.
    #[test]
    fn a_rail_is_not_ended_by_a_knot_but_by_a_corner() {
        let xy: Vec<_> = (0_u8..)
            .zip([0.0, 1.0, 1.0, 1.0, 2.0, 3.0, 2.0])
            .map(|(i, y)| [2.0 * f64::from(i), y])
            .collect();
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
        let corner = [[0.0, 0.0], [4.0, 1.0], [8.0, 0.0], [12.0, 1.5], [16.0, 0.0]];
        for back in [false, true] {
            let edge = flat_spline(2, &knots, &xy, back);
            for (high, first) in [(1.5, 4.0 + 8.0_f64.sqrt()), (2.8, 10.0)] {
                let got = level_comes_to(&edge, high, [0.0, 24.0]);
                assert!(
                    got.is_some_and(|t| (t - first).abs() < 2e-5),
                    "{high} {back}: {got:?} for {first}"
                );
            }
            let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
            let got = level_comes_to(&flat_spline(1, &knots, &corner, back), 2.0, [0.0, 16.0]);
            assert!(
                got.is_some_and(|t| (t - 4.0).abs() < 2e-5),
                "{back}: {got:?}"
            );
        }
    }

    /// A rail that is a circle passes a spline that bends the same way, ever nearer it over the sizes, down to a gap
    /// no wider than the resolution: it comes to the one place, however the search has it, a point or a box.
    #[test]
    fn a_circle_rail_comes_to_a_spline_it_nearly_touches() {
        let tol = Document::default().resolution().approx().mm();
        let xy = [
            [40.0, 0.0],
            [42.895_254_161_172, 2.999_528_370_997],
            [47.771_246_278_497, 5.865_571_498_09],
            [51.726_750_763_708, 7.923_800_897_115],
        ];
        let x = Vec3::new(0.766_044_442_615_654, -0.642_787_610_286_377, 0.0);
        let f = Frame::new(
            Point3::new(46.364_439_661_875, 12.423_314_164_921, 0.0),
            Vec3::Z,
            x,
        );
        let f = f.unwrap();
        let knots = [[0.0; 4], [1.0; 4]].concat();
        for back in [false, true] {
            let edge = flat_spline(3, &knots, &xy, back);
            for i in 0..80 {
                let r = 6.501_67 - 0.0005 * f64::from(i);
                let rail = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
                let got = comes_near(
                    &Curve::Circle(rail),
                    (&edge, Extent1d::new(0.0, 1.0).unwrap()),
                    [0.0, -22.0],
                    tol,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                let Ok(Some(ComesTo::At { t, .. })) = got else {
                    panic!("{back} {r}: no place")
                };
                assert!((t + 0.366).abs() < 1e-3, "{back} {r}: {t}");
            }
        }
    }

    /// A spline of many spans is paid for and the stop heard before each is read, one that is never near too: what is
    /// done before a halt does not grow with the spline.
    #[test]
    fn a_long_edge_is_read_span_by_span() {
        let tol = Document::default().resolution().approx().mm();
        let rail = Curve::Line(Line::new(Point3::new(0.0, 2.0, 0.0), Vec3::X).unwrap());
        for n in [1024_u32, 4096] {
            let xy: Vec<_> = (0..n + 2)
                .map(|i| [f64::from(i), 0.2 * fmath::sin(f64::from(i))])
                .collect();
            let end = f64::from(n);
            let inner = (1..n).map(f64::from);
            let knots: Vec<_> = [0.0; 3].into_iter().chain(inner).chain([end; 3]).collect();
            let edge = flat_spline(2, &knots, &xy, false);
            let over = Extent1d::new(0.0, end).unwrap();
            for way in [[0.0, 24.0], [-12.0, -24.0]] {
                let ask = |grant: u64, stop_at: Option<u64>| {
                    let (mut budget, stop) = (Budget::new(grant), Stop::new());
                    let mut asked = 0;
                    let mut pay = |units: u64, budget: &mut Budget, stop: &Stop| {
                        if Some(asked) == stop_at {
                            stop.set();
                        }
                        asked += 1;
                        pay_near(units, budget, stop)
                    };
                    let got = comes_near_paid(
                        &rail,
                        (&edge, over),
                        way,
                        tol,
                        &mut pay,
                        &mut budget,
                        &stop,
                    );
                    (got.map(|_| ()), budget.used(), asked)
                };
                for grant in [0, 1] {
                    let (got, used, asked) = ask(grant, None);
                    assert!(matches!(got, Err(Missed::Exhausted(_))), "{n} {grant}");
                    assert_eq!((used, asked), (grant + 1, grant + 1), "{n} {grant}");
                }
                let (got, used, _) = ask(100, Some(0));
                assert!(matches!(got, Err(Missed::Stopped)));
                assert_eq!(used, 0);
                // in the middle of the walk
                let (got, used, asked) = ask(u64::MAX, Some(100));
                assert!(matches!(got, Err(Missed::Stopped)));
                assert_eq!(asked, 101);
                assert!(used < 5000, "{n} {way:?}: {used}");
                assert!(ask(u64::MAX, None).0.is_ok(), "{n} {way:?}");
            }
        }
    }

    /// A side with a ripple in every span, each far shallower than the resolution, rises to its crown at the end of
    /// the slope: the rail runs on past them all, and four times as many take no more than about four times the work.
    #[test]
    fn a_row_of_shallow_ripples_is_gone_along_once() {
        let tol = Document::default().resolution().approx().mm();
        let rail = Curve::Line(Line::new(Point3::new(0.0, 2.0, 0.0), Vec3::X).unwrap());
        let mut used = Vec::new();
        for n in [64_u32, 256] {
            let half = f64::from(n) / 2.0;
            // up by 1e-7 a span to the middle and down again, the controls 1e-6 above and below that by turns
            let xy: Vec<_> = (0..n + 2)
                .map(|i| {
                    let x = f64::from(i) - 0.5;
                    let up = if i % 2 == 0 { 1e-6 } else { -1e-6 };
                    [x, up - 1e-3 * ((x - half) / half).abs()]
                })
                .collect();
            let end = f64::from(n);
            let inner = (1..n).map(f64::from);
            let knots: Vec<_> = [0.0; 3].into_iter().chain(inner).chain([end; 3]).collect();
            for back in [false, true] {
                let edge = flat_spline(2, &knots, &xy, back);
                let mut budget = Budget::unlimited();
                let got = comes_near(
                    &rail,
                    (&edge, Extent1d::new(0.0, end).unwrap()),
                    [0.0, end],
                    tol,
                    &mut budget,
                    &Stop::new(),
                );
                let Ok(Some(ComesTo::At { t, meets: false })) = got else {
                    panic!("{n} {back}: no place")
                };
                assert!((t - half).abs() < 2.0, "{n} {back}: {t}");
                used.push(budget.used());
            }
        }
        let [a, b, c, d] = used[..] else { panic!() };
        assert!(c < 5 * a && d < 5 * b, "{used:?}");
    }

    /// The search is paid from the caller's budget: its exact cost is enough, one less ends as exhausted, and a stop
    /// set before it ends as stopped.
    #[test]
    fn where_a_rail_comes_to_is_paid_for_and_stops() {
        let tol = Document::default().resolution().approx().mm();
        let [rail, edge] = rail_in_an_ellipse(0.05);
        let over = Extent1d::new(1.0, 2.0).unwrap();
        let ask = |budget: &mut Budget, stop: &Stop| {
            comes_near(&rail, (&edge, over), [1.03, 6.0], tol, budget, stop)
        };
        let mut all = Budget::unlimited();
        assert!(matches!(
            ask(&mut all, &Stop::new()),
            Ok(Some(ComesTo::At { .. }))
        ));
        let cost = all.used();
        assert!(cost > 0);
        assert!(ask(&mut Budget::new(cost), &Stop::new()).is_ok());
        let short = ask(&mut Budget::new(cost - 1), &Stop::new());
        assert!(matches!(short, Err(Missed::Exhausted(_))));
        let stop = Stop::new();
        stop.set();
        let stopped = ask(&mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(Missed::Stopped)));
    }

    /// A bar `wide` wide whose bottom rises and whose side widens from x = 20 on, the edge across it there.
    fn bent_bar(wide: f64) -> (Brep, EdgeId) {
        let corners = [
            [0.0, 0.0, 0.0],
            [0.0, wide, 0.0],
            [0.0, wide, 34.0],
            [0.0, 0.0, 34.0],
            [20.0, 0.0, 0.0],
            [20.0, wide, 0.0],
            [20.0, 0.0, 34.0],
            [35.0, -15.0, 15.0],
            [35.0, wide, 15.0],
            [35.0, wide, 34.0],
            [35.0, -15.0, 34.0],
        ]
        .map(|[x, y, z]| Point3::new(x, y, z));
        let rings = [
            vec![3, 2, 1, 0],
            vec![7, 8, 9, 10],
            vec![0, 1, 5, 4],
            vec![4, 5, 8, 7],
            vec![1, 2, 9, 8, 5],
            vec![3, 6, 10, 9, 2],
            vec![0, 4, 6, 3],
            vec![4, 7, 10, 6],
        ];
        let body = solid(&corners, &rings);
        let across = [corners[4], corners[5]];
        let e = (body.edges())
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| across.iter().any(|p| v.point().distance(*p) < 1e-9))
            })
            .unwrap()
            .id();
        (body, e)
    }

    fn solid(corners: &[Point3], rings: &[Vec<usize>]) -> Brep {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_make::polyhedron(corners, rings, &mut cx).unwrap().body
    }

    /// Issue 4649: at a bar's bend the edge ends on two faces that meet, at the widening side. At the
    /// tip of a pyramid it does not, and however many edges meet there four of them are looked at, as
    /// three faces are of an edge with a thousand.
    #[test]
    fn a_crowded_end_is_read_no_further_than_it_takes() {
        let on_two = |body: &Brep, v: VertexId, e: EdgeId, on: &[FaceId]| {
            ends_on_two(body, v, e, on, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        let (body, e) = bent_bar(20.0);
        let edge = body.edge(e).unwrap();
        let supports: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let back = [supports[1], supports[0]];
        for v in [edge.start(), edge.end()] {
            let widens = v.point().y < 10.0;
            let got = [&supports[..], &back].map(|s| on_two(&body, v.id(), e, s));
            assert_eq!(got, [widens; 2], "{:?}", v.point());
        }
        for n in [3, 4, 5, 400] {
            let mut corners: Vec<Point3> = (0..n)
                .map(|i| {
                    let a = TAU * f64::from(i) / f64::from(n);
                    Point3::new(10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 0.0)
                })
                .collect();
            corners.push(Point3::new(0.0, 0.0, 9.0));
            let m = corners.len() - 1;
            let mut rings: Vec<Vec<usize>> = vec![(0..m).rev().collect()];
            rings.extend((0..m).map(|i| vec![i, (i + 1) % m, m]));
            let body = solid(&corners, &rings);
            let top = body.vertices().find(|v| v.point().z > 8.0).unwrap();
            for spoke in top.edges().take(8) {
                let on: Vec<FaceId> = spoke.fins().map(|f| f.face).collect();
                // four spokes end on two faces that meet, as the bar's do; no other number does
                assert_eq!(on_two(&body, top.id(), spoke.id(), &on), n == 4, "{n}");
            }
            let mut read = 0;
            let all = just::<_, 3>(top.edges().skip(1).inspect(|_| read += 1));
            assert_eq!((all.is_some(), read), (n == 4, (m - 1).min(4)));
        }
        let mut read = 0;
        assert!(just::<_, 2>((0..1000).inspect(|_| read += 1)).is_none());
        assert_eq!(read, 3);
    }

    /// The bar with every wall a spline, and the pcurves of one of the two side edges where `e` ends in `n`
    /// equal straight spans each: both readings of whether it is convex look through them, paid for as they go.
    /// A grant one short is spent and a stop is a stop, neither another kind of end.
    #[test]
    fn a_side_edge_in_many_spans_is_paid_for_and_stops() {
        let (body, e) = bent_bar(5.0);
        let doc = Document::default();
        let supports: Vec<FaceId> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
        let v = body.edge(e).unwrap();
        let v = [v.start(), v.end()]
            .into_iter()
            .find(|v| v.point().y < 1.0)
            .unwrap()
            .id();
        let mut draft = body.clone().into_draft();
        for f in body.faces() {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
        }
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let beside = body.vertex(v).unwrap().edges().filter(|x| {
            x.id() != e && x.fins().filter(|f| supports.contains(&f.face)).count() == 1
        });
        let sides: Vec<EdgeId> = beside.map(scx_brep::Edge::id).collect();
        assert_eq!(sides.len(), 2);
        for side in sides {
            let mut costs = Vec::new();
            for n in [4_u32, 64, 1024] {
                let mut draft = body.clone().into_draft();
                for f in body.edge(side).unwrap().fins().map(|f| f.face) {
                    let record = draft.face_mut(f).unwrap();
                    let uses = record.loops.iter_mut().flat_map(|l| &mut l.uses);
                    for u in uses.filter(|u| u.edge == side) {
                        let UseGeom::Pcurve { curve, interval } = &u.geom else {
                            panic!("a curve")
                        };
                        let at = |i: u32| {
                            let s = f64::from(i) / f64::from(n);
                            interval.min() + s * (interval.max() - interval.min())
                        };
                        let knots = [0].into_iter().chain(0..=n).chain([n]).map(at).collect();
                        let points = (0..=n).map(|i| curve.point(at(i))).map(|p| [p.x, p.y]);
                        let spans = scx_nurbs::NurbsCurve::<2>::new(
                            KnotVector::new(1, knots).unwrap(),
                            points.collect(),
                            None,
                        );
                        let curve = Curve2::Nurbs(Arc::new(spans.unwrap()));
                        let interval = *interval;
                        u.geom = UseGeom::Pcurve { curve, interval };
                    }
                }
                let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
                let ask = |budget: &mut Budget, stop: &Stop| {
                    ends_on_two(&body, v, e, &supports, budget, stop)
                };
                let mut all = Budget::unlimited();
                assert_eq!(ask(&mut all, &Stop::new()), Ok(true));
                let cost = all.used();
                assert!(cost > 2 * u64::from(n), "{n}: {cost}");
                assert_eq!(ask(&mut Budget::new(cost), &Stop::new()), Ok(true));
                for short in [0, 1, cost / 2, cost - 1] {
                    let got = ask(&mut Budget::new(short), &Stop::new());
                    assert!(matches!(got, Err(Halt::Exhausted(_))), "{short}: {got:?}");
                }
                let stop = Stop::new();
                stop.set();
                let mut none = Budget::unlimited();
                assert_eq!(ask(&mut none, &stop), Err(Halt::Stopped));
                assert_eq!(none.used(), 0);
                costs.push(cost);
            }
            assert!(costs[2] > 8 * costs[1], "{costs:?}");
        }
    }

    /// A rail of radius 48 beside a circle of radius 2 (row PF8629), run either way and in either
    /// sense: at 50 off the end is the touch; at a hair less, two crossings 3.9e-3 apart, it is
    /// the first of them the rail comes to, not the place between; a deeper overlap, a circle
    /// inside the other and one in another plane are not read.
    #[test]
    fn circles_meet_at_their_touch_or_their_first_crossing() {
        let circle = |o: Point3, r: f64, sense: Sense| {
            let f = Frame::new(o, Vec3::Z, Vec3::new(0.6, 0.8, 0.0)).unwrap();
            Circle::new(f, Length::from_mm(r), sense).unwrap()
        };
        let edge = circle(Point3::new(50.0, 0.0, 0.0), 2.0, Sense::Forward);
        for sense in [Sense::Forward, Sense::Reversed] {
            let rail = |r: f64| circle(Point3::ORIGIN, r, sense);
            // the direction to the other centre, in the frame turned by (0.6, 0.8)
            let touch = match sense {
                Sense::Forward => -fmath::atan2(0.8, 0.6),
                Sense::Reversed => fmath::atan2(0.8, 0.6),
            };
            let p = rail(48.0).point(touch);
            assert!(p.distance(Point3::new(48.0, 0.0, 0.0)) < 1e-12, "{p:?}");
            for way in [1.0, -1.0] {
                // the trace stopped 1e-3 mm past the touch
                let stop = touch + way * 1e-3 / 48.0;
                let span = [stop - way * 0.3, stop];
                let meet =
                    |rail: &Circle, edge: &Circle| circles_meet(rail, edge, 1e-5, span, stop);
                let at = meet(&rail(48.0), &edge).unwrap();
                assert!((at - touch).abs() < 1e-14, "{at} {touch}");
                let over = rail(48.000_001);
                let at = meet(&over, &edge).unwrap();
                assert!((touch - at) * way > 0.0, "the first: {at} {touch}");
                let p = over.point(at);
                assert!((p.distance(edge.frame().origin()) - 2.0).abs() < 1e-12);
                assert!((p.y.abs() - 1.959_6e-3).abs() < 1e-6, "{p:?}");
                assert!(meet(&rail(48.000_1), &edge).is_none());
                assert!(meet(&rail(52.0), &edge).is_none());
                let up = circle(Point3::new(50.0, 0.0, 1e-3), 2.0, Sense::Forward);
                assert!(meet(&rail(48.0), &up).is_none());
                // a trace that stopped short of the touch: nothing past its stop is given
                let short = touch - way * 1e-3 / 48.0;
                let span = [short - way * 0.3, short];
                assert!(circles_meet(&rail(48.0), &edge, 1e-5, span, short).is_none());
                // review 1284P: unit circles 1.999999 apart cross 1e-3 either side of the touch,
                // where the trace stopped. The first is on a long window, and 6e-4 before the
                // start of a short one
                let (one, two) = (rail(1.0), Point3::new(1.999_999, 0.0, 0.0));
                let two = circle(two, 1.0, Sense::Forward);
                let from =
                    |back: f64| circles_meet(&one, &two, 1e-5, [touch - way * back, touch], touch);
                let at = from(0.3).unwrap();
                assert!(((touch - at) * way - 1e-3).abs() < 1e-6, "{at} {touch}");
                assert_eq!(from(4e-4), None);
            }
        }
    }

    /// Row `PF8754`: a crossing shows the rail short of its face's far end only at that face's corner. At
    /// another vertex, or at none, the same crossing shows nothing, nor does a contact there.
    #[test]
    fn a_rail_is_shown_short_only_at_its_own_corner() {
        let body = scx_testkit::bodies::made::block(
            &Frame::WORLD,
            [Length::from_mm(1.0); 3],
            &Document::default(),
        )
        .unwrap()
        .body;
        let v: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
        let edge = body.edges().next().unwrap().id();
        let far = FarEnd {
            rail: 0,
            end: 0,
            side: edge,
            corner: Some(v[0]),
            from: Point3::ORIGIN,
            across: Vec3::new(1.0, 0.0, 0.0),
            depth: 10.0,
            rounding: 1e-12,
        };
        let point = Point3::new(10.0 - 1e-6, 0.0, 0.0);
        let leave = |vertex, contact| Leave {
            rail: 0,
            end: 0,
            t: [0.0; 2],
            point,
            bound: 1e-9,
            edge,
            at: 0.0,
            on_edge: point,
            gap: 0.0,
            onto: body.faces().next().unwrap().id(),
            vertex,
            smooth: false,
            slight: false,
            owed: None,
            contact,
            beside: None,
        };
        assert!(far.shown_short(&leave(Some(v[0]), None)));
        assert!(!far.shown_short(&leave(Some(v[1]), None)));
        assert!(!far.shown_short(&leave(None, None)));
        assert!(!far.shown_short(&leave(Some(v[0]), Some([0.0; 2]))));
        // with no corner found no crossing shows it, one at no vertex least of all
        let far = FarEnd {
            corner: None,
            ..far
        };
        assert!(!far.shown_short(&leave(None, None)));
    }

    /// Row `PF8754`: going round the face from the side edge's far vertex, a vertex the boundary is split at
    /// short of the far end is passed, either way round and wherever the loop starts.
    #[test]
    fn a_split_short_of_the_far_end_is_not_its_corner() {
        let block = scx_testkit::bodies::made::block(
            &Frame::WORLD,
            [Length::from_mm(10.0); 3],
            &Document::default(),
        )
        .unwrap()
        .body;
        let mut seen = 0;
        for f in block.faces() {
            for l in f.loops() {
                let uses: Vec<_> = l.uses().collect();
                for (i, u) in uses.iter().enumerate() {
                    let next = &uses[(i + 1) % 4];
                    let last = &uses[(i + 3) % 4];
                    for (w, first, second) in [
                        (u.end(), next.end(), uses[(i + 2) % 4].end()),
                        (u.start(), last.start(), uses[(i + 2) % 4].start()),
                    ] {
                        let side = (u.edge().id(), w.id());
                        let find = |at: Point3| {
                            far_corner(&block, f.id(), side, |p| (p - at).length() < 1e-9)
                        };
                        assert_eq!(find(first.point()), Some(first.id()));
                        assert_eq!(find(second.point()), Some(second.id()));
                        assert_eq!(find(Point3::new(99.0, 0.0, 0.0)), None);
                        // the nearer one is at the end too: it is the corner
                        let either = far_corner(&block, f.id(), side, |p| p != w.point());
                        assert_eq!(either, Some(first.id()));
                        seen += 1;
                    }
                }
            }
        }
        assert_eq!(seen, 48);
    }

    /// The side by a line of the parameters is read where the rail stands: a contact 1e-6 off the
    /// traced foot, along and off the line, has its own parameters to the step's square, and the
    /// foot itself keeps its own to the bit.
    #[test]
    fn the_contact_beside_a_foot_has_its_own_parameters() {
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward)
                .unwrap(),
        );
        let uv = Point2::new(0.3, 2.0);
        assert_eq!(params_at(&s, uv, s.point(uv)), uv);
        for to in [[1e-7, 1e-6], [-1e-7, 0.0], [0.0, -1e-6]] {
            let want = Point2::new(uv.x + to[0], uv.y + to[1]);
            let got = params_at(&s, uv, s.point(want));
            assert!((got.x - want.x).abs() < 1e-13, "{to:?}: {got:?}");
            assert!((got.y - want.y).abs() < 1e-13, "{to:?}: {got:?}");
            assert_eq!(off_line(got, (1, 2.0)) > 0.0, got.y > 2.0);
        }
    }

    /// The crossing on the edge is where the rail stands, not where its trace does (rows PF7932,
    /// PF8269). The rail stands on the unit circle in a plane, its trace on one 1e-3 wider, and
    /// the edge runs from the axis along x = `at`. At 0.8 the stand crosses it 0.6 up, half a
    /// thousandth and more beside the trace; at 1.0005 only the trace crosses it.
    #[test]
    fn a_crossing_on_the_edge_is_where_the_rail_stands() {
        let plane = Plane::new(Frame::WORLD);
        let circle = scx_curve::Circle2::new(
            scx_num::frame::Frame2::new(Point2::ORIGIN, scx_num::vector2d::Vec2::X).unwrap(),
            Length::from_mm(1.001),
            Sense::Forward,
        )
        .unwrap();
        let s = Support::new(
            Arc::new(Surface::Plane(plane)),
            scx_surface::blend::Side::Front,
            Curve2::Circle(circle),
        );
        let traced = |t: f64| s.surface().point(s.rail().point(t));
        let stands = |t: f64| Point3::new(fmath::cos(t), fmath::sin(t), 0.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let interval = Extent1d::new(0.0, 10.0).unwrap();
        for (at, up) in [(0.8, Some(0.6)), (1.0005, None)] {
            let foot = Point3::new(at, 0.0, 0.0);
            let edge = Curve::Line(Line::new(foot, Vec3::Y).unwrap());
            // by the edge's own inversion, and by the line of the plane's parameters it is
            for line in [None, Some((0, at))] {
                let mut find = |to: &dyn Fn(f64) -> Point3| {
                    let on = (&edge, line, &interval);
                    crossing_on_edge((&s, to), on, [-1.0, 1.1], 1e-9, &mut budget, &stop)
                        .ok()
                        .unwrap()
                };
                let by_trace = find(&traced).unwrap();
                let t = find(&stands);
                assert_eq!(t.is_some(), up.is_some(), "{at} {line:?}");
                if let (Some(t), Some(up)) = (t, up) {
                    assert!((stands(t) - Point3::new(at, up, 0.0)).length() < 1e-9);
                    assert!((stands(by_trace) - stands(t)).length() > 5e-4);
                }
            }
        }
        // The first crossing, 0.6 below the edge's end, is off it; one within the reach is not.
        let edge = Curve::Line(Line::new(Point3::new(0.8, 0.0, 0.0), Vec3::Y).unwrap());
        for (y, off) in [(-0.6, true), (-1e-3, false), (0.6, false)] {
            let p = Point3::new(0.8, y, 0.0);
            let got = off_near_end(p, &edge, (true, &interval), 2e-3, &mut budget, &stop);
            assert_eq!(got.ok(), Some(off), "{y}");
        }
    }

    /// A block of 10 whose front (y = 0) is a net of degree 2 across x and 1 up z, its middle
    /// row `bulge` off the plane (the net is `bulge` x 2t(1 - t) off it at t across), and the
    /// front.
    fn bulged_front(bulge: f64) -> (Brep, FaceId) {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = scx_make::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &mut cx).unwrap();
        let front = made.faces.sides[0];
        let mut d = made.body.into_draft();
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 10.0],
            [5.0, bulge, 0.0],
            [5.0, bulge, 10.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
        ];
        let net = NurbsSurface::new(u, v, Net::new(3, 2, net).unwrap(), None).unwrap();
        d.face_mut(front).unwrap().surface = Surface::Nurbs(Arc::new(net));
        d.write_pcurves_fitting(
            front,
            &doc,
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, front)
    }

    /// Row `PF6877`: a rail on the block's floor whose trace stops half a tolerance off the front
    /// edge, its last step from `(6.1, -0.5)` to `(-0.1, 0.5)` tolerances of the edge's far end, has
    /// crossed the edge's line 3 past that end. No rail ends there: the stop, on the edge, stays its
    /// end. The same step inside the edge crossed it on the edge, and the crossing is the end.
    #[test]
    fn a_stop_beside_an_edge_is_not_moved_past_the_edge_s_far_end() {
        let (body, front) = bulged_front(0.0);
        let tol = body.resolution().approx().mm();
        let floor = Surface::Plane(Plane::new(Frame::WORLD));
        let on = |p: Point3| p.y.abs() < 1e-9 && p.z.abs() < 1e-9;
        let edge = body
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap();
        let near = [edge.start(), edge.end()]
            .into_iter()
            .find(|w| w.point().x < 1.0)
            .unwrap();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            unreachable!("a line")
        };
        for (far, want) in [(10.0, None), (5.0, Some(31.5 / 32.0))] {
            let place = |x: f64, y: f64| Point2::new(far + x * tol, y * tol);
            let (from, to) = (place(6.1, -0.5), place(-0.1, 0.5));
            let whole = (to - from) * 32.0;
            let rail = scx_curve::Line2::new(to - whole, whole).unwrap();
            let s = Support::new(
                Arc::new(floor.clone()),
                scx_surface::blend::Side::Front,
                Curve2::Line(rail),
            );
            let end = SideEnd {
                body: &body,
                support: (&s, front),
                stands: &|t| s.surface().point(s.rail().point(t)),
                at: (front, near.id()),
                asked: edge.id(),
                net: EndNet {
                    written: None,
                    exit: None,
                },
                edge: edge.id(),
                curve,
                line: None,
                interval: *interval,
                ends: if edge.start().id() == near.id() {
                    [interval.min(), interval.max()]
                } else {
                    [interval.max(), interval.min()]
                },
                past: false,
                span: [0.0, 1.0],
                reach: 4.0 * tol,
                facing: false,
                turned: false,
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut retried = None;
            let found = end.last_crossing(tol, &mut budget, &stop).unwrap().unwrap();
            assert!((found - 31.5 / 32.0).abs() < 1e-9, "{found}");
            let kept = end.before_stop(tol, &mut budget, &stop, &mut retried);
            let kept = kept.unwrap();
            match want {
                None => assert_eq!(kept, None),
                Some(t) => assert!((kept.unwrap() - t).abs() < 1e-9, "{kept:?}"),
            }
            assert!(retried.is_none());
        }
    }

    /// Row PF1602 (pin #17723): a tangent seam written as a rational quadratic arc (here the
    /// quarter of the circle of radius 40 about (0, 0, -5) in the plane z = -5, as a boolean
    /// writes a torus band's parameter circle) continues past its end as that circle: the
    /// continuation 0.2 radians past the arc's end is the circle's point there. A spline that
    /// is no arc (the same points unweighted) has no continuation.
    #[test]
    fn a_seam_written_as_a_rational_arc_runs_on_as_its_circle() {
        let r = 40.0;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[r, 0.0, -5.0], [r, r, -5.0], [0.0, r, -5.0]];
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let arc = Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots.clone(), points.clone(), Some(vec![1.0, w, 1.0]))
                .unwrap(),
        ));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let read = |c, limit, stopped: bool| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            if stopped {
                stop.set();
            }
            let got = seam_continued(c, over, 1e-9, &mut budget, &stop);
            got.map(|x| x.map(|(c, a)| (c.into_owned(), a)))
        };
        let (circle, angles) = read(&arc, u64::MAX, false).unwrap().unwrap();
        assert!(matches!(circle, Curve::Circle(_)));
        assert!((angles.length() - core::f64::consts::FRAC_PI_2).abs() < 1e-12);
        let start = circle.point(angles.min());
        assert!(
            (start - Point3::new(r, 0.0, -5.0)).length() < 1e-9,
            "{start:?}"
        );
        let past = circle.point(angles.max() + 0.2);
        let want = Point3::new(-r * fmath::sin(0.2), r * fmath::cos(0.2), -5.0);
        assert!((past - want).length() < 1e-9, "{past:?}");
        let spline = Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ));
        assert!(read(&spline, u64::MAX, false).unwrap().is_none());
        // the arc's proof is paid, and a stop is asked before it is made
        assert!(matches!(read(&arc, 0, false), Err(Missed::Exhausted(_))));
        assert!(matches!(read(&arc, u64::MAX, true), Err(Missed::Stopped)));
    }

    fn read(body: &Brep, f: FaceId) -> Surface {
        continued(body, f, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .into_owned()
    }

    /// Row PF1182: a net that is a plane over its continued box is read as the plane, so
    /// the run-out's reads past the face are closed forms.
    #[test]
    fn a_planar_net_end_face_is_continued_as_its_plane() {
        let (body, front) = bulged_front(0.0);
        let Surface::Plane(p) = read(&body, front) else {
            panic!("a flat net is read as its plane");
        };
        let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
        assert!(n.cross(Vec3::new(0.0, 1.0, 0.0)).length() < 1e-12, "{n:?}");
    }

    /// A net within the tolerance of a plane over its face but not over the box it is
    /// continued to (its bulge grows past the face) stays the net continued: only the
    /// whole continuation proved a plane is read as one.
    #[test]
    fn a_net_flat_on_its_face_but_bent_past_it_is_continued_as_the_net() {
        let acc = Document::default().resolution().approx().mm();
        // within the tolerance over the face (half the bulge), past it at the grown box's
        // ends (four times the bulge)
        let (body, front) = bulged_front(1.2 * acc);
        let face = crate::flat::proved_plane(
            &body,
            front,
            Accuracy::new(Length::from_mm(acc)).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            matches!(face, Ok(Some(_))),
            "the face alone is proved a plane"
        );
        assert!(matches!(read(&body, front), Surface::Nurbs(_)));
    }

    /// Row `PF7421`: the window about the near crossing, on a rail of unit speed traced to the far
    /// one at -3 (the review's control). Shortened to half way between the stop and the near
    /// crossing's mirror past the vertex, the stop was -3 again to the bit; with the near crossing
    /// 1e-9 or 1e-6 nearer it moved, but by less than the tolerance. The window holds the near
    /// crossing and ends short of the far one in each, whichever way the rail runs, and with the
    /// far crossing on the run's own side; a run that ends before the near crossing has none.
    #[test]
    fn a_rail_s_window_holds_the_near_crossing_wherever_its_trace_stopped() {
        let branch = |near: f64, far: f64| Branch {
            vertex: Point3::new(0.0, 0.0, 0.0),
            way: Vec3::new(1.0, 0.0, 0.0),
            near,
            far,
            inner: if near > far {
                f64::INFINITY
            } else {
                f64::NEG_INFINITY
            },
            within: f64::INFINITY,
        };
        let window = |b: Branch, sign: f64, ends: [f64; 2]| {
            b.window(|t| sign * t, ends, &mut Budget::unlimited())
                .unwrap()
        };
        let far = -3.000_000_000_000_012;
        for near in [3.0_f64.next_down(), 3.0, 3.0 - 1e-9, 3.0 - 1e-6] {
            for stop in [-3.0, -2.9, far, -40.0] {
                for sign in [1.0, -1.0] {
                    let what = format!("near {near}, stop {stop}, sign {sign}");
                    let got = window(branch(near, far), sign, [sign * 9.0, sign * stop]);
                    let [a, b] = got.expect(&what).map(|t| sign * t);
                    assert!(b < near && near < a, "{what}: {a} {b}");
                    assert!((b - 0.5 * (near + far)).abs() < 1e-12, "{what}: {b}");
                    // the far crossing on the run's side of the near one
                    let got = window(branch(far, near), sign, [sign * 9.0, sign * stop]);
                    match got.map(|w| w.map(|t| sign * t)) {
                        Some([a, b]) => assert!(a <= far && far < b && b < 1.0, "{what}: {a} {b}"),
                        None => assert!(stop > far, "{what}"),
                    }
                }
            }
        }
        assert_eq!(window(branch(3.0, -3.0), 1.0, [2.0, -3.0]), None);
        assert_eq!(window(branch(3.0, -3.0), -1.0, [-2.0, 3.0]), None);
    }
}

#[cfg(test)]
mod side_tests {
    use super::*;

    /// The end face's next edge to the foot's side of the side edge, to the other, and exactly
    /// along it either way (row PF7333): only the first can meet the round's cut.
    #[test]
    fn only_an_edge_leaving_to_the_foots_side_meets_the_cut() {
        let v = |x: f64, y: f64| Vec3::new(x, y, 0.0);
        let (u, foot) = (v(0.0, 1.0), v(3.0, -3.0));
        for (n, meets) in [
            (v(1.0, 0.0), true),
            (v(1.0, -4.0), true),
            (v(1.0, 4.0), true),
            (v(-1.0, 0.0), false),
            (v(-1.0, -4.0), false),
            (v(0.0, 1.0), false),
            (v(0.0, -1.0), false),
        ] {
            assert_eq!(on_foot_side(u, n, foot), meets, "{n:?}");
        }
    }
}

#[cfg(test)]
mod as_stored_tests {
    use super::*;
    use scx_curve::Line2;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_surface::Cylinder;

    /// A use on a cylinder of radius 0.1 whose `u` is `3.5e-6 z`, on the line up its +X side,
    /// against the 5e-6 a body allows it (review 1262E). `u` is the chart's parameter, so the
    /// use leaves the line by 3.15e-6 at z = 1 and by 6.3e-6 at z = 2. The first is within the
    /// accuracy and the second is not, nor is any end past it, a use run far enough out for its
    /// height to round, or one with no finite end.
    #[test]
    fn a_use_turning_on_a_thin_cylinder_is_charged_what_it_leaves_the_line_by() {
        let r = 0.1;
        let thin = Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
        let up = Line::new(Point3::new(r, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let turning = |rate: f64| UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(rate, 1.0)).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let miss =
            |z: f64| (thin.point(Point2::new(3.5e-6 * z, z)) - Point3::new(r, 0.0, z)).length();
        assert!((miss(1.0) - 3.15e-6).abs() < 1e-8, "{}", miss(1.0));
        assert!((miss(2.0) - 6.3e-6).abs() < 1e-8, "{}", miss(2.0));
        let thin = Surface::Cylinder(thin);
        let res = Resolution::default();
        assert!((res.approx().mm() - 5e-6).abs() < 1e-12);
        for (rate, z, kept) in [
            (0.0, 1.0, true),
            (0.0, 4.0, true),
            (3.5e-6, 1.0, true),
            (3.5e-6, 2.0, false),
            (3.5e-6, 4.0, false),
            (-3.5e-6, 2.0, false),
            (0.0, 1e12, false),
            (0.0, f64::MAX, false),
        ] {
            let geom = turning(rate);
            let got = runs_as_stored(
                &up,
                [(&thin, &geom, None)],
                &Extent1d::new(0.0, z).unwrap(),
                res,
            );
            assert_eq!(got, kept, "u = {rate} z to z = {z}");
        }
    }
}
