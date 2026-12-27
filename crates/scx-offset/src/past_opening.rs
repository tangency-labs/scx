// Written for solidcorex. Apache-2.0.
//! An inset shell whose opening's plane the body passes through, where an edge's inset passes
//! that plane (the pin's `offset_executive/past_opening.rs`, solidcore#3454; row PF4621,
//! SolidCraft's `fuzz_seed_158_shell`).
//!
//! **The event.** The open faces lie on a plane P and the body reaches past P. A concave
//! edge E on the body's side of P, parallel to P, is the side towards P of a plane face N1.
//! E meets a face N2 on a plane, cone or cylinder whose material hides the line of N1 and P
//! (a cylinder joined across the end wall of a notch, lying through the opening's plane).
//! Inset by the wall, N1's plane between E and P lies wholly outside N2's inset, so the two
//! insets meet beyond P or not at all. The cavity has no edge there: N1's inset runs down to
//! P and ends on it, and N2's inset closes round beyond P. An offset that gives each face the
//! loops its input face has puts E's offset beyond P, where the faces cross themselves: the
//! whole body's offset changes topology and is refused.
//!
//! **How it is decided** ([`passes_opening`]), before anything is offset, as the pin decides
//! it. Every open face lies on one plane P and no other face does ([`opening_plane`]). The
//! body reaches past P only in faces that pass through it (a vertex on the body's side) or
//! lie on the surface of one that does ([`reaches_past`]). An edge E, concave along its whole
//! length, a line at one height over P, is the side towards P of the plane face N1 (no point
//! of N1 nearer P); E moved onto N1's inset lies on the body's side of P by more than the
//! zone; and the box of those points and their drops along N1's inset onto P is proved past
//! N2's inset surface, away from N2's material ([`scx_local::beyond_surface`]).
//!
//! **What is built** ([`shell_past_opening`]). The body is cut at P ([`sides`]): its part on
//! the body's side, open at the faces on P that face as the opening, and its part beyond,
//! open at the cut. Each part's seams are turned clear of their rims' features, as the pin
//! turns each side's (`Clearance::Features`: the cut gives a side rims the whole body's turn
//! did not see), and each is inset as a body of its own ([`offset_faces_opened`]). The two
//! cavities are united, and the shell is the body less the union, by the Boolean.
//!
//! **Where it declines** (`None`: the shell's ordinary route runs and says why it refuses).
//! No event is proved; a cut leaves a part that is no manifold solid or has no face on P; a
//! part's inset is refused; the union is no manifold solid or keeps a face on P that faces
//! the body's side (the far part's cavity ending on P under material whose own inset left no
//! cavity there). The decision reads the body only; no step is retried.
//!
//! Differences from the pin: the edge's hull is its two ends (the pin reads the control
//! points of any edge; the event is proved only for an edge at one height on N1's plane,
//! which is a line, so only lines are read); the edge's concavity is scx's proved
//! [`convex_along`] (the pin samples five points); the cutter is a block over the body's
//! face boxes (the pin bounds the faces' hulls). The cavity's faces are new to the caller
//! (`Origin::Free`): the pin adopts the united cavity's records as the offset's.

use std::collections::BTreeSet;

use scx_bodyq::{ConvexAlong, convex_along};
use scx_boolean::{BooleanError, BooleanOp, boolean, manifold, uncontacted};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, Face, FaceId, Origin};
use scx_curve::Curve;
use scx_local::{beyond_surface, outward_normal};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::consumed::extent;
use crate::error::OffsetError;
use crate::join::{Join, offset_faces_opened};
use crate::margin::outward_sign;
use crate::shell::{Outer, Shelled, operands_as};
use crate::surface::offset_over;
use crate::thin::outward_plane;

/// The pin's tangent sector for an edge's convexity, half a degree (`TANGENT_DEG`).
const TANGENT: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// A plane: a point on it and its unit normal (for a face's, out of the material).
#[derive(Debug, Clone, Copy)]
struct Plane {
    o: Point3,
    n: Vec3,
}

impl Plane {
    fn of(face: Face<'_>) -> Option<Self> {
        outward_plane(face).map(|(o, n)| Self { o, n })
    }

    /// The signed height of `q` over the plane.
    fn height(self, q: Point3) -> f64 {
        self.n.dot(q - self.o)
    }
}

/// How face `f` lies on `p`: facing as `p` does (`Some(true)`) or the other way
/// (`Some(false)`); `None` for a face on another plane or surface.
fn on_plane(face: Face<'_>, p: Plane, tol: f64) -> Option<bool> {
    let q = Plane::of(face)?;
    if q.n.cross(p.n).length() > EFF_ZERO_RAD {
        return None;
    }
    (p.height(q.o).abs() <= tol).then_some(q.n.dot(p.n) > 0.0)
}

/// The most `q · p.n` reaches over the points `q` of `face`: from the closed forms of its
/// edges ([`extent`]), else from its box (the pin reads any edge's control points; an edge
/// of another kind, such as two cylinders' meeting, is bounded here by the face's box, which
/// holds it and only reaches further). `None` for a face that cannot be enclosed.
fn top(face: Face<'_>, p: Plane) -> Option<f64> {
    extent(face, p.n).map(|(_, hi)| hi).or_else(|| {
        let b = face.bounding_box()?;
        b.corners()
            .iter()
            .map(|c| p.n.dot(c.to_vec()))
            .reduce(f64::max)
    })
}

/// The plane of the opening: the open faces' plane, facing out of the body, where every
/// open face lies on it and no other face of `body` does.
fn opening_plane(body: &Brep, opened: &BTreeSet<FaceId>, tol: f64) -> Option<Plane> {
    let first = opened.iter().next().and_then(|&f| body.face(f))?;
    let p = Plane::of(first)?;
    body.faces()
        .all(|f| on_plane(f, p, tol) == opened.contains(&f.id()).then_some(true))
        .then_some(p)
}

/// Whether `body` reaches past `p`, and only in faces that pass through it (a vertex on the
/// body's side by more than the zone) or lie on the surface of one that does (the piece a
/// seam splits off). `false` too for a face whose extent is not read.
fn reaches_past(body: &Brep, opened: &BTreeSet<FaceId>, p: Plane, tol: f64) -> bool {
    let h0 = p.n.dot(p.o.to_vec());
    let mut through: Vec<FaceId> = Vec::new();
    let mut beyond: Vec<FaceId> = Vec::new();
    for f in body.faces().filter(|f| !opened.contains(&f.id())) {
        let Some(hi) = top(f, p) else {
            return false;
        };
        if hi - h0 <= tol {
            continue;
        }
        let inside = f.uses().any(|u| {
            let e = u.edge();
            [e.start(), e.end()]
                .iter()
                .any(|v| p.height(v.point()) < -2.0 * tol)
        });
        if inside {
            through.push(f.id());
        } else {
            beyond.push(f.id());
        }
    }
    let surface = |f: FaceId| body.face(f).map(Face::surface);
    beyond.iter().all(|&f| {
        through
            .iter()
            .any(|&g| surface(f).is_some() && surface(f) == surface(g))
    }) && !through.is_empty()
}

/// The surface of face `face` inset by `wall` (> 0) into its material, for a plane, cylinder
/// or cone (the kinds [`beyond_surface`] proves against); `None` for another kind or where
/// the inset leaves no surface.
fn inset_surface(face: Face<'_>, wall: f64, aim: f64, cx: &Cx<'_>) -> Option<Surface> {
    if !matches!(
        face.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
    ) {
        return None;
    }
    let along = Length::from_mm(-wall * outward_sign(face));
    let mut budget = cx.budget();
    offset_over(
        face.surface(),
        along,
        || face.uv_extent(),
        aim,
        &mut budget,
        cx.stop,
    )
    .ok()
    .map(|o| o.surface)
}

/// Whether the inset by `wall` of edge `e` of `body`, between the plane face `n1` and `n2`,
/// passes the opening's plane `p` (module docs).
fn inset_passes(
    body: &Brep,
    e: scx_brep::Edge<'_>,
    [n1, n2]: [FaceId; 2],
    p: Plane,
    wall: f64,
    tol: f64,
    cx: &Cx<'_>,
) -> bool {
    let (Some(f1), Some(f2)) = (body.face(n1), body.face(n2)) else {
        return false;
    };
    let Some(side) = Plane::of(f1) else {
        return false;
    };
    // along `n1`'s plane towards `p`, rising by `slope` over `p` per unit
    let along = p.n - side.n * side.n.dot(p.n);
    let slope = along.dot(p.n);
    if slope.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return false;
    }
    // the edge's hull: a line's two ends
    if !matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    ) {
        return false;
    }
    let ends = [e.start().point(), e.end().point()];
    let (mut nearest, mut farthest) = (f64::NEG_INFINITY, f64::INFINITY);
    let mut strip: Vec<Point3> = Vec::new();
    for q in ends {
        let h = p.height(q);
        nearest = nearest.max(h);
        farthest = farthest.min(h);
        let moved = q - side.n * wall;
        let height = p.height(moved);
        if height.partial_cmp(&-tol) != Some(core::cmp::Ordering::Less) {
            return false;
        }
        strip.push(moved);
        strip.push(moved - along * (height / slope));
    }
    // `e` runs parallel to `p` and is `n1`'s side towards it
    let h0 = p.n.dot(p.o.to_vec());
    let behind = nearest - farthest <= tol && top(f1, p).is_some_and(|hi| hi - h0 <= nearest + tol);
    if !behind {
        return false;
    }
    // and concave along its whole length
    let mut budget = cx.budget();
    if !matches!(
        convex_along(body, e.id(), TANGENT, &mut budget, cx.stop),
        Ok(ConvexAlong::Concave)
    ) {
        return false;
    }
    let Some(inset) = inset_surface(f2, wall, body.resolution().approx().mm(), cx) else {
        return false;
    };
    let Some((at, outward)) = outward_normal(body, n2) else {
        return false;
    };
    let Some(strip) = Extent3d::hull(strip) else {
        return false;
    };
    beyond_surface(&inset, at, outward, &strip, tol)
}

/// The opening's plane where the inset by `wall` of an edge of `body` passes it (module
/// docs); `None` where none is proved to.
fn passes_opening(body: &Brep, opened: &BTreeSet<FaceId>, wall: f64, cx: &Cx<'_>) -> Option<Plane> {
    let tol = body.resolution().zone().mm();
    let p = opening_plane(body, opened, tol)?;
    if !reaches_past(body, opened, p, tol) {
        return None;
    }
    body.edges()
        .find(|e| {
            let faces: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
            let &[a, c] = faces.as_slice() else {
                return false;
            };
            !opened.contains(&a)
                && !opened.contains(&c)
                && (inset_passes(body, *e, [a, c], p, wall, tol, cx)
                    || inset_passes(body, *e, [c, a], p, wall, tol, cx))
        })
        .map(|_| p)
}

/// The stop or the budget's end in a Boolean's refusal, passed on; `None` for a refusal of
/// the Boolean's own, where the construction declines (the pin's `declined`).
fn halted(e: &BooleanError) -> Option<OffsetError> {
    match e {
        BooleanError::Cancelled => Some(OffsetError::Stopped),
        BooleanError::Exhausted { .. } => Some(OffsetError::Exhausted),
        _ => None,
    }
}

/// The frame and sizes of a block whose base lies on `p` and that holds every part of `body` beyond it, on the side
/// its normal points to: its other five planes lie outside the body's face boxes.
fn cutter_beyond(body: &Brep, p: Plane) -> Option<(Frame, [Length; 3])> {
    let mut all: Option<Extent3d> = None;
    for f in body.faces() {
        let b = f.bounding_box()?;
        all = Some(all.map_or(b, |a| a.union(b)));
    }
    let all = all?;
    let reference = if p.n.x.abs() <= p.n.y.abs() && p.n.x.abs() <= p.n.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if p.n.y.abs() <= p.n.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let u = p.n.cross(reference).normalized()?.as_vec();
    let v = p.n.cross(u).normalized()?.as_vec();
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for i in 0..8 {
        let pick = |bit: usize, a: f64, b: f64| if i & bit == 0 { a } else { b };
        let corner = Point3::new(
            pick(
                1,
                all.min_at(scx_num::vector3d::Axis::X),
                all.max_at(scx_num::vector3d::Axis::X),
            ),
            pick(
                2,
                all.min_at(scx_num::vector3d::Axis::Y),
                all.max_at(scx_num::vector3d::Axis::Y),
            ),
            pick(
                4,
                all.min_at(scx_num::vector3d::Axis::Z),
                all.max_at(scx_num::vector3d::Axis::Z),
            ),
        );
        let d = corner - p.o;
        for ((l, h), axis) in lo.iter_mut().zip(hi.iter_mut()).zip([u, v, p.n]) {
            *l = l.min(axis.dot(d));
            *h = h.max(axis.dot(d));
        }
    }
    let reach = (hi[0] - lo[0]) + (hi[1] - lo[1]) + (hi[2] - lo[2]);
    let size = [
        hi[0] - lo[0] + 2.0 * reach,
        hi[1] - lo[1] + 2.0 * reach,
        hi[2].max(0.0) + reach,
    ];
    if !size.iter().all(|s| s.is_finite() && *s > 0.0) {
        return None;
    }
    let origin = p.o + u * (lo[0] - reach) + v * (lo[1] - reach);
    let frame = Frame::new(origin, p.n, u)?;
    Some((frame, size.map(Length::from_mm)))
}

/// One side of the opening's plane: the part of the body there, and its faces on the plane,
/// which its inset keeps open.
struct Side {
    part: Brep,
    open: BTreeSet<FaceId>,
    beyond: bool,
    p: Plane,
}

/// `body` cut at `p`: its part on the body's side with the faces on `p` that face as the
/// opening, and its part beyond with the faces on `p` that face the other way (the cut).
/// `None` where a cut is not made, or leaves a part that is no manifold solid or has no such
/// face; a stop is returned.
fn sides(body: &Brep, p: Plane, cx: &mut Cx<'_>) -> Result<Option<[Side; 2]>, OffsetError> {
    let tol = body.resolution().zone().mm();
    let Some((frame, size)) = cutter_beyond(body, p) else {
        return Ok(None);
    };
    let cutter = match scx_make::block(&frame, size, cx) {
        Ok(made) => made.body,
        Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
    };
    let mut parts = Vec::new();
    for beyond in [false, true] {
        let o = if beyond {
            BooleanOp::Intersect
        } else {
            BooleanOp::Subtract
        };
        let part = match boolean(body, &cutter, o, cx) {
            Ok(done) if uncontacted(&done).is_ok() => done.body,
            Ok(_) => return Ok(None),
            Err(e) => return halted(&e).map_or(Ok(None), Err),
        };
        if part.faces().len() == 0 {
            return Ok(None);
        }
        let open: BTreeSet<FaceId> = part
            .faces()
            .filter(|f| on_plane(*f, p, tol) == Some(!beyond))
            .map(Face::id)
            .collect();
        if open.is_empty() {
            return Ok(None);
        }
        parts.push(Side {
            part,
            open,
            beyond,
            p,
        });
    }
    Ok(<[Side; 2]>::try_from(parts).ok())
}

/// The cavity of one side: its seams turned clear of their rims' features (the pin turns
/// each side's every time: the cut is the event that calls for it), then inset by the wall
/// with its faces on the plane open. `None` where the inset is refused; a stop is returned.
fn side_cavity(side: Side, wall: f64, cx: &mut Cx<'_>) -> Result<Option<Brep>, OffsetError> {
    let Side {
        part,
        open,
        beyond,
        p,
    } = side;
    let turned = crate::seams::clear_features(&part, cx).or_else(|| crate::seams::clear(&part, cx));
    let open = match turned {
        None => open,
        Some(_) => BTreeSet::new(),
    };
    let part = turned.map_or(part, |c| c.body);
    let tol = part.resolution().zone().mm();
    // the turn may renumber faces: the open ones are read again from the plane
    let open: BTreeSet<FaceId> = if open.is_empty() {
        part.faces()
            .filter(|f| on_plane(*f, p, tol) == Some(!beyond))
            .map(Face::id)
            .collect()
    } else {
        open
    };
    let asks: Vec<(FaceId, Length)> = part
        .faces()
        .map(Face::id)
        .filter(|f| !open.contains(f))
        .map(|f| (f, Length::from_mm(-wall)))
        .collect();
    match offset_faces_opened(&part, &asks, &open, Join::Extend, cx) {
        Ok(gated) => Ok(Some(gated.done.body)),
        Err(e @ (OffsetError::Stopped | OffsetError::Exhausted)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The inward shell of `body` by `wall` (> 0) open at `opened` where an edge's inset passes
/// the opening's plane (module docs): the body less the union of its two sides' cavities.
/// `None` where it declines (the caller's route runs); a stop is returned.
///
/// # Errors
///
/// [`OffsetError::Stopped`] from any step.
pub(crate) fn shell_past_opening(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    wall: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let tol = body.resolution().zone().mm();
    // perf: the decision reads every edge between two faces not open, once per inward shell
    // whose open faces lie on one plane the body passes (PF4621).
    let Some(p) = passes_opening(body, opened, wall, cx) else {
        return Ok(None);
    };
    let Some(parts) = sides(body, p, cx)? else {
        return Ok(None);
    };
    let mut united: Option<Brep> = None;
    for side in parts {
        let Some(made) = side_cavity(side, wall, cx)? else {
            return Ok(None);
        };
        if manifold(&made).is_err() {
            return Ok(None);
        }
        united = match united {
            None => Some(made),
            Some(first) => match boolean(&first, &made, BooleanOp::Union, cx) {
                Ok(done) => Some(done.body),
                Err(e) => return halted(&e).map_or(Ok(None), Err),
            },
        };
    }
    let Some(united) = united else {
        return Ok(None);
    };
    if manifold(&united).is_err() || united.faces().any(|f| on_plane(f, p, tol) == Some(false)) {
        return Ok(None);
    }
    let done = match boolean(outer.body, &united, BooleanOp::Subtract, cx) {
        Ok(done) => done,
        Err(e) => return halted(&e).map_or(Ok(None), Err),
    };
    if uncontacted(&done).is_err() {
        return Ok(None);
    }
    let changes = operands_as(done.changes, |_| vec![Origin::Free]);
    let report = Report::<Shelled>::empty(0).then(done.report.kind());
    Ok(Some(Done::new(done.body, changes, report)))
}
