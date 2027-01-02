// Written for solidcorex. Apache-2.0.

//! The ball's centre conic as a run's spine (row `PF901` group 11).
//!
//! Where a plane and a cylinder meet in an ellipse, the centre of a ball held at constant
//! offsets off both runs along an ellipse too: the offset plane's section of the offset
//! cylinder, the edge's own ellipse drawn in by the ratio of the two radii about where the
//! axis meets the offset plane. A round nearly as tight as its ball has a centre ellipse so
//! small that a plane square to the edge need not meet it at all: no ball's centre lies on that
//! station, and the trace on the edge's own spine is refused. The planes square to the centre's
//! ellipse each hold their centre, so the run is traced on it instead.
//!
//! Both ellipses are read at one parameter, the angle about the axis: the ball whose centre is
//! at `t` touches the cylinder on the ruling through the edge's point at `t`. So a run's ends
//! stay at its edge's, and where two cylinders run on into each other along a ruling, the two
//! runs' balls at the join are the one ball that touches that ruling.
//!
//! A cone's (row `PF7256`) is an ellipse too, by the same reading: the offset cone is the cone
//! carried along its axis, so its section by the offset plane is the edge's ellipse scaled from
//! the one apex to the other, each centre on the ruling direction of the edge's point.
//!
//! An edge that is a chain by itself takes this spine up front, where the planes square to the
//! edge do not meet the centre's ellipse one to one ([`folds`]).
//!
//! The pin builds such rounds along this conic always
//! (`fillet_exact::rational::plane_section`). In a chain of several edges it is the second
//! trace here, where the first one failed, so a chain that traces on its edges keeps its net.

use scx_brep::{Brep, EdgeId, FaceId, UvSide};
use scx_curve::{Curve, CurveError, Ellipse, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::blend::{Section, Size, Station, Support};
use scx_surface::{Cylinder, Surface, SurfaceError};

use super::{ABOVE, Run, TraceEnd};
use crate::TraceError;
use crate::chain::{Chain, curve_of};

/// Whether `e` is an ellipse between a plane and a cylinder.
pub(super) fn may_hold(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let (mut planes, mut cylinders) = (0, 0);
    for s in edge.fins().filter_map(|f| body.face(f.face)) {
        match s.surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Cylinder(_) => cylinders += 1,
            _ => {}
        }
    }
    (planes, cylinders) == (1, 1)
        && matches!(curve_of(body, e), Ok((c, _)) if matches!(c, Curve::Ellipse(_)))
}

/// The centre's ellipse (the module docs) of the ball of `size` at `offsets` off `supports`,
/// which meet in `edge`. `None` where the supports are not a plane and a cylinder or cone meeting
/// in an ellipse, the offsets do not hold along the edge, or the offset wall has no radius left.
pub(super) fn conic(
    edge: &Curve,
    supports: &[Support; 2],
    size: &Size,
    offsets: [f64; 2],
) -> Option<Curve> {
    let (Curve::Ellipse(edge), Size::Constant(_) | Size::Offsets(_)) = (edge, size) else {
        return None;
    };
    let [s0, s1] = supports;
    let [o0, o1] = [(s0, offsets[0]), (s1, offsets[1])].map(|(s, o)| o * s.side().sign());
    let (plane, off, wall, out) = match (s0.surface(), s1.surface()) {
        (p @ Surface::Plane(_), w @ (Surface::Cylinder(_) | Surface::Cone(_))) => (p, o0, w, o1),
        (w @ (Surface::Cylinder(_) | Surface::Cone(_)), p @ Surface::Plane(_)) => (p, o1, w, o0),
        _ => return None,
    };
    let n = plane.normal(Point2::ORIGIN, ABOVE)?.as_vec();
    let p = plane.point(Point2::ORIGIN);
    let q = p + n * off;
    let (centre, drawn) = match wall {
        Surface::Cylinder(cylinder) => {
            let (at, axis) = (cylinder.frame().origin(), cylinder.frame().z().as_vec());
            let facing = cylinder.normal(Point2::ORIGIN).as_vec();
            let outward = facing.dot(cylinder.point(Point2::ORIGIN) - at).signum();
            let drawn = 1.0 + out * outward / cylinder.radius().mm();
            (at + axis * ((q - at).dot(n) / axis.dot(n)), drawn)
        }
        Surface::Cone(cone) => {
            let axis = cone.frame().z().as_vec();
            let apex = cone.frame().origin() - axis * (cone.radius().mm() / cone.slope());
            // the offset cone is the cone carried along its axis
            let along = cone.normal(Point2::ORIGIN)?.as_vec().dot(axis);
            let to = apex + axis * (out / along);
            let drawn = (q - to).dot(n) / (p - apex).dot(n);
            (to + (edge.frame().origin() - apex) * drawn, drawn)
        }
        _ => return None,
    };
    if !(drawn > 0.0 && drawn.is_finite() && centre.is_finite()) {
        return None;
    }
    let f = edge.frame();
    let frame = Frame::new(centre, f.z().as_vec(), f.x().as_vec())?;
    let semi = [edge.semi_x(), edge.semi_y()].map(|s| Length::from_mm(s.mm() * drawn));
    Ellipse::new(frame, semi[0], semi[1], edge.sense())
        .ok()
        .map(Curve::Ellipse)
}

/// How many of the edge's planes over a run [`folds`] reads.
const PLANES: u32 = 128;

/// Whether the planes square to the ellipse `edge` over `[a, b]` miss the centre's ellipse
/// `centres` ([`conic`]) or turn back on it. With `x` the centre in the plane at `t`, the
/// planes run on along the centres while `(x - c) . c'' < |c'|^2`; past it, or where a plane
/// holds no centre, two stations share a centre or one has none.
///
/// Read at [`PLANES`] planes, the centre followed from one to the next: a route choice, no
/// claim. The run is certified by its own march on either spine.
pub(super) fn folds(edge: &Curve, centres: &Curve, [a, b]: [f64; 2]) -> bool {
    let (Curve::Ellipse(_), Curve::Ellipse(on)) = (edge, centres) else {
        return false;
    };
    let f = on.frame();
    let mut last: Option<f64> = None;
    for i in 0..=PLANES {
        let t = a + (b - a) * f64::from(i) / f64::from(PLANES);
        let j = edge.jet::<2>(t, Approach::Above);
        let [d1, d2] = j.d;
        // m + p cos s + q sin s = 0 on the centres
        let m = (f.origin() - j.point).dot(d1);
        let p = f.x().dot(d1) * on.semi_x().mm();
        let q = f.y().dot(d1) * on.semi_y().mm() * on.sense().sign();
        let across = fmath::hypot(p, q);
        if !(m.abs() < across) {
            return true;
        }
        let (mid, half) = (fmath::atan2(q, p), fmath::acos(-m / across));
        let from = last.unwrap_or(t);
        let turn = core::f64::consts::TAU;
        let near = |s: f64| from + (s - from + 0.5 * turn).rem_euclid(turn) - 0.5 * turn;
        let (u, v) = (near(mid + half), near(mid - half));
        let s = if (u - from).abs() <= (v - from).abs() {
            u
        } else {
            v
        };
        last = Some(s);
        if !((centres.point(s) - j.point).dot(d2) < d1.dot(d1)) {
            return true;
        }
    }
    false
}

/// The centre's ellipse of the ball of `size` at `offsets` off two cylinders of one radius
/// whose axes meet at the centre of `edge`, the ellipse they meet in (a mitre seam between two
/// rounds of one size, pin #26424; row `PF1862`). Scaled about the axes' meeting point by
/// `k`, each cylinder goes to the cylinder of radius `k r` about its own axis, so the two
/// offset cylinders (both drawn in, or both out, by one offset) meet in the edge's ellipse
/// scaled by `k = 1 + o / r` about its centre, read at the edge's own parameter: the ball whose
/// centre is at `t` touches each cylinder on the ruling through the edge's point at `t`.
///
/// Row `PF2221`: the seam may be stored as a NURBS curve (the pin's own bodies keep it as a
/// rational quadratic arc of the ellipse). The scaling about the axes' meeting point maps it
/// to the centres just the same, so its image is the spine, on the edge's own parameter (its
/// control points scaled, its weights and knots kept); the meeting point is then the axes'
/// own (their nearest points within `tol`), and the edge's middle must lie on both cylinders
/// within `tol`. Without it the edge's own normal planes were the stations, and where `R` is
/// near `r` they miss the small centre ellipse (`pt-0de850a5`, `pt-2b540f49`): a wrong root or
/// none.
///
/// `None` where the supports are not two such cylinders (radii, axes through the ellipse's
/// centre and the drawn ratio each within `tol`), where the offsets draw the cylinders out
/// (`k >= 1`, a concave seam: the centre's ellipse is the larger, and the edge's own normal
/// planes reach it, so the edge stays the spine, as for the elbow of `tests/open_round_seam.rs`),
/// or where the offset cylinders have no radius left (the still ball's lune,
/// [`crate::closed::still`]).
///
/// Row `PF8757`: a round stored as a NURBS face is the cylinder it was proved to stand for
/// ([`cylinder`]) where the operation promotes geometry (`promotes`, row `PF6194`); with
/// promotion disabled only a stored cylinder is read, since the reading chooses the spine.
///
/// The conic is the spine only: every station on it is solved and certified as on any spine,
/// so `tol` decides the route, not the result.
pub(super) fn mitre(
    edge: &Curve,
    supports: &[Support; 2],
    size: &Size,
    offsets: [f64; 2],
    tol: f64,
    promotes: bool,
) -> Option<Curve> {
    let (Curve::Ellipse(_) | Curve::Nurbs(_), Size::Constant(_) | Size::Offsets(_)) = (edge, size)
    else {
        return None;
    };
    let [s0, s1] = supports;
    let ((a, out_a), (b, out_b)) = (cylinder(s0, promotes)?, cylinder(s1, promotes)?);
    let r = a.radius().mm();
    if !((r - b.radius().mm()).abs() <= tol) {
        return None;
    }
    let centre = match edge {
        Curve::Ellipse(e) => e.frame().origin(),
        _ => crate::closed::mitre::axes_meet(a, b, tol)?,
    };
    let mut drawn = [0.0; 2];
    for ((s, (c, outward)), (o, k)) in [s0, s1]
        .into_iter()
        .zip([(a, out_a), (b, out_b)])
        .zip(offsets.into_iter().zip(&mut drawn))
    {
        let (at, axis) = (c.frame().origin(), c.frame().z().as_vec());
        let off = centre - at;
        if !((off - axis * off.dot(axis)).length() <= tol) {
            return None;
        }
        *k = 1.0 + o * s.side().sign() * outward / c.radius().mm();
    }
    let [k0, k1] = drawn;
    if !(k0 * r > tol && k0 < 1.0 && ((k0 - k1) * r).abs() <= tol) {
        return None;
    }
    match edge {
        Curve::Ellipse(edge) => {
            let semi = [edge.semi_x(), edge.semi_y()].map(|s| Length::from_mm(s.mm() * k0));
            Ellipse::new(*edge.frame(), semi[0], semi[1], edge.sense())
                .ok()
                .map(Curve::Ellipse)
        }
        Curve::Nurbs(n) => {
            // the edge is the cylinders' meeting: its middle `r` off both axes
            let d = n.domain();
            let mid = edge.point(0.5 * (d.min() + d.max()));
            for c in [a, b] {
                let (at, axis) = (c.frame().origin(), c.frame().z().as_vec());
                let w = mid - at;
                if !(((w - axis * w.dot(axis)).length() - r).abs() <= tol) {
                    return None;
                }
            }
            let scale = Affine::uniform_scaling(centre, k0).ok()?;
            match edge.transformed(&scale) {
                Ok((spine, shift)) if shift == ParamShift::NONE => Some(spine),
                _ => None,
            }
        }
        _ => None,
    }
}

/// The cylinder `support` is, or, where the operation `promotes` geometry (row `PF6194`), was
/// proved to stand for ([`Support::standing_for`]), and
/// whether its surface's own normal points away from the axis (`1.0`) or to it (`-1.0`).
pub(super) fn cylinder(support: &Support, promotes: bool) -> Option<(&Cylinder, f64)> {
    let (c, uv) = match (support.surface(), support.stand_in()) {
        (Surface::Cylinder(c), _) => (c, Point2::ORIGIN),
        (_, Some(claim)) if promotes => match claim.surface() {
            Surface::Cylinder(c) => {
                let over = claim.over();
                (c, over.mid())
            }
            _ => return None,
        },
        _ => return None,
    };
    let (at, axis) = (c.frame().origin(), c.frame().z().as_vec());
    let from = support.surface().point(uv) - at;
    let normal = support.surface().normal(uv, ABOVE)?.as_vec();
    let outward = normal.dot(from - axis * from.dot(axis));
    (outward != 0.0).then(|| (c, outward.signum()))
}

/// A constant round on the centre ellipse of a plane and a cylinder. Its
/// parameter is the angle of the ruling, also at the end of the trimmed wall.
pub(super) fn on_ellipse(body: &Brep, run: &Run) -> bool {
    let blend = run.blend();
    blend.section() == Section::Circle
        && matches!(blend.size(), Size::Constant(_))
        && matches!(blend.spine().single(), Some(Curve::Ellipse(_)))
        && may_hold(body, run.lead())
        && curve_of(body, run.lead()).is_ok_and(|(edge, _)| blend.spine().single() != Some(edge))
}

/// The ball where both rails of `run` reach join `i`. For placement, read
/// the vertex section. When checking a centre ellipse, read the section
/// the rails actually reached after placement (`moved`). A cut across the
/// rails at different parameters keeps its vertex section.
pub(super) fn end_ball(
    body: &Brep,
    run: &Run,
    i: usize,
    moved: bool,
    budget: &mut Budget,
) -> Result<Option<Station>, TraceError> {
    let [a, b] = run.ends().map(|e| e.get(i).copied());
    if !(matches!(a, Some(TraceEnd::Join { .. })) && matches!(b, Some(TraceEnd::Join { .. }))) {
        return Ok(None);
    }
    let t = match run.rails().map(|rail| rail.get(i).copied()) {
        [Some(t), Some(u)] if moved && t == u => t,
        _ => {
            let (_, ts) = run.along(body)?.curve(body)?;
            if i == 0 { ts[0] } else { ts[1] }
        }
    };
    let blend = run.blend();
    budget.charge(1)?;
    blend
        .station_from(t, blend.supports().each_ref().map(|s| s.rail().point(t)))
        .map(Some)
        .map_err(|cause| TraceError::Station {
            edge: run.lead(),
            cause,
        })
}

/// A station proves contact with supporting surfaces. At the change of
/// support each foot must also belong to the trimmed face, including its
/// boundary where the plane and cylinder meet along a ruling. A foot on a periodic chart is
/// read on the turn the face lies on ([`super::side_told_within`]).
///
/// perf: each face's region and the look at the foot, paid for by what they read, and where the
/// foot is not told inside the face's edges one by one, on the same budget.
fn touches_faces(
    body: &Brep,
    run: &Run,
    ball: &Station,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    for ((id, uv), foot) in run.faces().into_iter().zip(ball.uv()).zip(ball.feet()) {
        budget.charge(1)?;
        stop.check()?;
        let Some(face) = body.face(id) else {
            return Ok(false);
        };
        if super::side_told_within(face, uv, budget, stop)? != Some(UvSide::Inside)
            && !super::foot_on_boundary(body, id, foot, tol, budget, stop)?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Where `run`'s rail leaves its face across the smooth seam onto the face of `next`, the
/// link it joins at its edge's end `i` (`j` that end of `next`'s edge): the crossing's
/// certified spine parameter ([`crate::leave::leave`]) and the ball there (rows `PF1006`,
/// `PF1017`). The pin's Join (`join::rolled_sides`, solidcore-blend
/// `fillet_corner/topology/join.rs`; `fillet_geom/p2.rs` at a Join whose mate lies on the face
/// a rail rolled onto) takes the seam at the joint out of the edges between the two blends
/// where one blend's rail rolls over it onto the face the other blend runs on: nothing stands
/// between them there, so they meet in one section, the rolled rail's ball, however far from
/// the vertex the crossing is. The links meet at the crossing's section, and no roll-on piece
/// (row `BL47b`) is built between them. `None` where one rail does not end at the join and the
/// other cross there, the rails' faces are not one shared and one across the seam, no edge at
/// the joint's vertex lies between the crossed face and `next`'s, `next` does not reach its
/// join in both rails, or the rail's crossing is not read or is not that seam's.
pub(super) fn crossing_ball(
    body: &Brep,
    run: &Run,
    i: usize,
    next: &Run,
    j: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3)>, TraceError> {
    let joined = |e: Option<&TraceEnd>| matches!(e, Some(TraceEnd::Join { .. }));
    // row PF5195: a run that ends at a seam ball (row PF2076) has its rail's crossing of the
    // seam there proved with the ball ([`super::SeamCross`]): where the face across is the one
    // `next` runs on, that ball is the crossing's (`still_ball`'s hollow front at 1.999: the
    // front round's rail reaches the top face at the seam ball, the arc's round runs on it)
    if let Some(x) = run.seam_cross(i) {
        let reaches = next.ends().iter().all(|e| joined(e.get(j)));
        let Some(t) = run.rails().get(x.rail).and_then(|r| r.get(i)).copied() else {
            return Ok(None);
        };
        if !reaches || !next.faces().contains(&x.onto) {
            return Ok(None);
        }
        let blend = run.blend();
        budget.charge(1)?;
        return blend
            .station_from(t, blend.supports().each_ref().map(|s| s.rail().point(t)))
            .map(|st| Some((t, st.centre())))
            .map_err(|cause| TraceError::Station {
                edge: run.lead(),
                cause,
            });
    }
    let ends = run.ends().map(|e| e.get(i).copied());
    let (k, bracket) = match ends {
        [Some(TraceEnd::Boundary { bracket }), b] if joined(b.as_ref()) => (0, bracket),
        [a, Some(TraceEnd::Boundary { bracket })] if joined(a.as_ref()) => (1, bracket),
        _ => return Ok(None),
    };
    let (faces, theirs) = (run.faces(), next.faces());
    let (Some(&off), Some(&kept)) = (faces.get(k), faces.get(1 - k)) else {
        return Ok(None);
    };
    if theirs.contains(&off) || !theirs.contains(&kept) {
        return Ok(None);
    }
    let Some(across) = (0..2).find(|&m| theirs.get(m).is_some_and(|f| !faces.contains(f))) else {
        return Ok(None);
    };
    // row PF4306: `next`'s rail on the face rolled onto may leave it before the join, over a
    // smooth seam, and come back on it (the pin's TangentRollover split, hell.sc F20 E125):
    // the plan's piece back on it runs to the join's section ([`crate::plan`]'s `back_on`)
    let reaches = next.ends().iter().enumerate().all(|(m, e)| {
        joined(e.get(j)) || (m == across && matches!(e.get(j), Some(TraceEnd::Boundary { .. })))
    });
    if !reaches {
        return Ok(None);
    }
    let Some(&onto) = theirs.get(across) else {
        return Ok(None);
    };
    // the seam the rail rolls over is an edge at the joint between the crossed face and
    // `next`'s face across (the pin's `rolled_sides`), read before the certified crossing is
    // (its cost)
    let missing = || TraceError::NoEdge { edge: run.lead() };
    let [start, end] = run.along(body)?.ends(body)?;
    let vertex = body
        .vertex(if i == 0 { start } else { end })
        .ok_or_else(missing)?;
    let seam =
        |faces: Vec<FaceId>| faces.len() == 2 && faces.contains(&off) && faces.contains(&onto);
    let seams: Vec<EdgeId> = vertex
        .edges()
        .filter(|e| seam(e.fins().map(|f| f.face).collect()))
        .map(scx_brep::Edge::id)
        .collect();
    if seams.is_empty() {
        return Ok(None);
    }
    // row PF5314: a run the caller samples (the decision site SampledTrace's sampled arm, whose
    // mark the run carries) meets at the crossing its own march read ([`rolled_exit`]), as the
    // pin's Join takes the rolled rail's ball from its trace; a certified run's crossing is
    // proved by the leave
    if run.sampled() == Some(Owed::SampledTrace) {
        return rolled_exit(body, run, k, bracket, off, onto, &seams, budget, stop);
    }
    let l = match crate::leave::leave(body, run, k, i, bracket, true, budget, stop) {
        Ok(l) => l,
        // no crossing read there: the leaves read it as their own ([`crate::leave::leaves_read`])
        Err(TraceError::NoCrossing { .. } | TraceError::Grazing { .. }) => return Ok(None),
        Err(cause) => return Err(cause),
    };
    if l.onto() != onto {
        return Ok(None);
    }
    // row PF7802 (the pin's #36947): the seam may be a slight crease. Two chamfer faces of one
    // chain, one along a line and one along the arc it runs on into, are square to the edge on one
    // section but turn along it at unlike rates between their rails (about 1e-4 radians on a wall
    // leaning 3 degrees). A ball of one radius rolls over it where it swings within the body's zone,
    // as round a closed chain (row PF2075): the section's line may stand no farther off either face.
    // Twice that, the budget of a join across a side edge, left an edge 1.05e-5 off its face. The
    // other sizes state no radius (a chord's width is less than its ball's): a smooth seam only
    if !l.smooth() {
        let Size::Constant(radius) = run.blend().size() else {
            return Ok(None);
        };
        let swing = crate::plan::swing_over(body, &l, radius.mm(), budget, stop)?;
        if swing > body.resolution().zone().mm() {
            return Ok(None);
        }
    }
    let [a, b] = l.t();
    let t = 0.5 * (a + b);
    let blend = run.blend();
    blend
        .station_from(t, blend.supports().each_ref().map(|s| s.rail().point(t)))
        .map(|st| Some((t, st.centre())))
        .map_err(|cause| TraceError::Station {
            edge: run.lead(),
            cause,
        })
}

/// [`crossing_ball`] of a run traced by the pin's sampled trace (decision site `SampledTrace`'s
/// sampled arm, [`Owed::SampledTrace`] on the run): the crossing where rail `k` leaves its
/// face `off`, narrowed in the exit `bracket` its own march read (inside end first), and the
/// ball there. The pin's Join (`join::rolled_sides`, solidcore-blend
/// `fillet_corner/topology/join.rs`) takes the face a rail rolled onto from its trace
/// (`FilletSolver::rolled_faces`) and meets the other blend in the rolled rail's ball, with no
/// root search of its own. Taken only where one of the `seams` between the rail's face and
/// `onto` at the joint is smooth ([`crate::sides`]), as the pin rolls over a smooth far edge
/// only, or a crease the ball swings over within the zone ([`rolls_over`]), and the rail's foot just past the exit lies on `onto` within the seam's accuracy and
/// the station's bound (the pin's rolled rail classified on the face beyond). `None`
/// otherwise, as for a crossing the leave does not read.
///
/// The certified leave ([`crate::leave::leave`]) is not asked: on the sliver rim's ring
/// (SolidCraft T-4812, edge 18 into edge 23 across the smooth NURBS seam 17) the sampled run
/// on the edge's own spine leaves its face at t 22.2528, its foot there on the seam's line
/// (z 10, 1.7e-6 from the face across), but the NURBS system across the smooth seam (a
/// double root) reads no crossing there, even over a window 0.3 wider, so the links were
/// not joined and the plan refused the ring (`Rib`), then offered a false "fits 0".
#[allow(clippy::too_many_arguments)]
fn rolled_exit(
    body: &Brep,
    run: &Run,
    k: usize,
    [t_in, t_out]: [f64; 2],
    off: FaceId,
    onto: FaceId,
    seams: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3)>, TraceError> {
    let blend = run.blend();
    let station = |t: f64, budget: &mut Budget| {
        budget.charge(1)?;
        blend
            .station_from(t, blend.supports().each_ref().map(|s| s.rail().point(t)))
            .map_err(|cause| TraceError::Station {
                edge: run.lead(),
                cause,
            })
    };
    let past = station(t_out, budget)?;
    let [o0, o1] = past.offsets();
    let scale = o0.abs().max(o1.abs());
    let mut smooth = None;
    for &e in seams {
        match crate::sides(body, e, scale, budget, stop) {
            Err(TraceError::Smooth { .. }) => {
                smooth = body.edge(e);
                break;
            }
            Err(cause @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(cause),
            // a slight crease the ball swings over within the zone, as the certified arm takes
            // it ([`crossing_ball`], row PF12088)
            Ok(_) if rolls_over(body, blend.size(), e, past.feet().get(k), budget, stop)? => {
                smooth = body.edge(e);
                break;
            }
            // a sharp seam, or one whose sides are not read: the rail does not roll over it
            Ok(_) | Err(_) => {}
        }
    }
    let Some(seam) = smooth else {
        return Ok(None);
    };
    let face = body
        .face(onto)
        .ok_or(TraceError::RegionUnproved { face: onto })?;
    let Some(&foot) = past.feet().get(k) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let inv = match face.surface().invert(foot, None, None, budget, stop) {
        Ok(inv) => inv,
        Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
        // no foot on the face across: no crossing onto it read
        Err(_) => return Ok(None),
    };
    let reach = crate::chain::accuracy(body, seam) + past.bound();
    let on = inv.foot().distance <= reach
        && face
            .contains_uv(inv.foot().at)
            .is_some_and(|s| s != UvSide::Outside);
    if !on {
        return Ok(None);
    }
    // the crossing narrowed in the bracket by halves, each read by the rail's foot on its own
    // face (inside or near it: on the face), until the halves meet in f64: the links' joint
    // section is the crossing's own, as the leave's narrowed root is (the bracket's middle,
    // 1.2e-7 past the root on the focal-distance fuzz round's link, left the rib off the
    // next link's end: `Rib`)
    // perf: one station and one point-in-face test a halving, about 25 a sampled crossing
    let own = body
        .face(off)
        .ok_or(TraceError::RegionUnproved { face: off })?;
    let (mut a, mut b) = (t_in, t_out);
    let mut last = None;
    loop {
        let m = 0.5 * (a + b);
        if m == a || m == b {
            break;
        }
        let st = station(m, budget)?;
        let Some(&uv) = st.uv().get(k) else {
            return Ok(None);
        };
        if own.contains_uv(uv) == Some(UvSide::Outside) {
            b = m;
        } else {
            a = m;
            last = Some(st);
        }
    }
    let centre = match last {
        Some(st) => st.centre(),
        None => station(a, budget)?.centre(),
    };
    Ok(Some((a, centre)))
}

/// Whether a ball of one radius swings over the crease `seam` by at most the body's zone where a
/// rail's `foot` just past it stands: the bound [`crossing_ball`] holds a certified crossing to
/// (row `PF7802`). `false` for another size, which states no radius.
fn rolls_over(
    body: &Brep,
    size: &Size,
    seam: EdgeId,
    foot: Option<&Point3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (Size::Constant(radius), Some(&foot)) = (size, foot) else {
        return Ok(false);
    };
    let (curve, [lo, hi]) = curve_of(body, seam)?;
    let Some(over) = Extent1d::new(lo, hi) else {
        return Ok(false);
    };
    let t = match curve.invert_within(foot, Some(&over), budget, stop) {
        Ok(x) => x.foot().at,
        Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(TraceError::Stopped),
        Err(_) => return Ok(false),
    };
    let swing = crate::plan::swing_at(body, (seam, t), radius.mm(), budget, stop)?;
    Ok(swing <= body.resolution().zone().mm())
}

/// Whether the runs of `chain` meet at each join both of whose runs reach it in one ball, its
/// centres within `tol` and the stations' bounds: runs on their own spines need not.
pub(super) fn joined(
    body: &Brep,
    chain: &Chain,
    runs: &[Run],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let ahead = |k: usize| {
        chain
            .links()
            .get(k)
            .map_or(1, |l| usize::from(l.is_forward()))
    };
    let pairs = runs.len() - usize::from(!chain.is_closed());
    for k in 0..pairs {
        let next = (k + 1) % runs.len();
        let (Some(a), Some(b)) = (runs.get(k), runs.get(next)) else {
            continue;
        };
        let ellipse = on_ellipse(body, a) || on_ellipse(body, b);
        let (Some(p), Some(q)) = (
            end_ball(body, a, ahead(k), ellipse, budget)?,
            end_ball(body, b, 1 - ahead(next), ellipse, budget)?,
        ) else {
            continue;
        };
        if !((p.centre() - q.centre()).length() <= tol + p.bound() + q.bound()) {
            return Ok(false);
        }
        if ellipse
            && !(touches_faces(body, a, &p, tol, budget, stop)?
                && touches_faces(body, b, &q, tol, budget, stop)?)
        {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
#[path = "centre_tests.rs"]
mod tests;
#[cfg(test)]
pub(crate) use tests::{sets_the_stop, stops_after};
