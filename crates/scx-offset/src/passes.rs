// Written for solidcorex. Apache-2.0.
//! A face beside a moved plane that the move closes to nothing on the way, taken out before
//! the move (row `PF875`, research 88 "offset port slice 5 as built"): a port of the pin's
//! `first_closing` and `closes_at` (`offset_faces.rs`).
//!
//! The pin moves the planes in passes: where a face beside them closes short of the distance
//! (a chamfer between a pocket's floor and its wall once the floor rises by the chamfer's
//! height), it moves them that far, the local operation squeezes the face out, and the rest of
//! the move is made on the body without it. Moved in one step, the face beside would be
//! carried past its own far edges and turned inside out. scx decides the same events up
//! front and makes one move: a face closing at height `h` closes to the edge where the moved
//! plane at `h` meets the face across its far edges, which is where that face and the plane
//! meet once the closing face is deleted and its neighbours extended to close the gap
//! ([`scx_local::delete_faces`]). So the body less the closing faces, moved by the whole
//! distance, is the pin's last pass. Heights are read on the body as given: deleting a face
//! moves no plane, so a later event's height from the unmoved plane is the pin's height on
//! the moved body plus the distance already moved.
//!
//! The events are read wherever every asked face is a plane moved by one distance, on a body
//! of planes too (the pin's #24440): the winding route ([`crate::planar`]) resolves the move
//! made in one step, where a chamfer beside a pocket's floor raised past it is extended
//! with the floor instead of consumed, and a block's top lowered past its chamfers leaves
//! them standing; so the closing faces are taken out first, and the winding route sees only
//! the body the last pass moves. A closing at the distance itself (within the tolerances)
//! counts, where the pin's one pass squeezes the face out of the same body. Every face that
//! closes at the first height goes in one deletion, as the pin's pass squeezes them together.
//!
//! A move that ends with a moved plane meeting a face that stays (a floor raised to the top
//! of its step, the wall between closing to nothing) is the pin's last pass followed by its
//! join across the closed walls (`join_across_closed_walls`, the faces on the new surfaces
//! found by `on_target`): one face on the plane where there were two. scx makes it as the
//! deletion of the moved planes that land with the faces that close there, the face that
//! stays extended over their place ([`landing`]); the moved planes that do not land move on,
//! on that body, as they do in the pin's one local operation.

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::{Curve, PointQuery, Zero};
use scx_local::{LocalError, delete_faces};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetUnsupported};
use crate::join::Offset;

/// A moved plane: its point and outward unit normal.
#[derive(Clone, Copy)]
struct Plane {
    origin: Point3,
    normal: Vec3,
}

/// What [`squeezed`] made of the move: the body less the faces that close on the way and the
/// planes that land, still to be moved, or the body the whole move makes, where every moved
/// plane lands on a face that stays ([`landing`]).
pub(crate) enum Squeezed {
    /// The body less the closing faces and the landed planes; the move of the asked faces
    /// left in it is still to be made on it.
    Closed(Done<Offset>),
    /// The moved faces landed and joined with the faces they meet: the move is made.
    Landed(Done<Offset>),
}

/// `body` less the faces that the move of `asks` closes on the way (module docs), or `None`
/// where no face closes or the events are not read. Where the move ends with every moved
/// plane meeting a face that stays ([`landing`]), the whole move is made here.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the closing face and the moved faces where
/// its gap does not close; the deletion's defect or stop as [`OffsetError::Local`].
pub(crate) fn squeezed(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Squeezed>, OffsetError> {
    let Some(&(_, d)) = asks.first() else {
        return Ok(None);
    };
    let distance = d.mm();
    if asks
        .iter()
        .any(|&(f, x)| x.mm() != distance || outward_level(body, f).is_none())
    {
        return Ok(None);
    }
    let moved: Vec<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let tol = Accuracy::of_zone(body.resolution().zone());
    let mut done: Option<Done<Offset>> = None;
    // Every pass deletes a face that is not moved, so there are fewer than the body's faces.
    for _ in 0..body.faces().len() {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let cur = done.as_ref().map_or(body, |x| &x.body);
        let closing = first_closing(cur, &moved, distance, tol, cx.stop);
        if closing.is_empty() {
            break;
        }
        let cut = deleted(cur, &closing, &moved, cx)?;
        done = Some(then(done, cut));
    }
    let cur = done.as_ref().map_or(body, |x| &x.body);
    if let Some(Landing { all, gone }) = landing(cur, &moved, distance, tol) {
        let cut = deleted(cur, &gone, &moved, cx)?;
        let cut = then(done, cut);
        return Ok(Some(if all {
            Squeezed::Landed(cut)
        } else {
            Squeezed::Closed(cut)
        }));
    }
    Ok(done.map(Squeezed::Closed))
}

/// Whether `c` is a face that the move of `asks` closes on the way, as [`squeezed`] reads
/// the events: every asked face a plane moved by one distance, `c` not asked and closing
/// ([`closes_at`]) beside one of them on the move's side.
pub(crate) fn closes(body: &Brep, asks: &[(FaceId, Length)], c: FaceId, stop: &Stop) -> bool {
    let Some(&(_, d)) = asks.first() else {
        return false;
    };
    let distance = d.mm();
    let moved: Vec<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    if moved.contains(&c) {
        return false;
    }
    let tol = Accuracy::of_zone(body.resolution().zone());
    let mut levels = Vec::with_capacity(asks.len());
    for &(f, x) in asks {
        match outward_level(body, f) {
            Some(l) if x.mm() == distance => levels.push((f, l)),
            _ => return false,
        }
    }
    let Some(face) = body.face(c) else {
        return false;
    };
    levels.iter().any(|&(f, l)| {
        face.uses().any(|u| u.edge().fins().any(|x| x.face == f))
            && closes_at_any(body, c, l, &moved, tol, stop)
                .is_some_and(|k| !k.meets_staying && k.height * distance > 0.0)
    })
}

/// `faces` deleted from `body`, the neighbours extended to close the gap; a gap that does not
/// close is [`OffsetUnsupported::TopologyChanges`] naming `faces` and the `moved` faces.
fn deleted(
    body: &Brep,
    faces: &[FaceId],
    moved: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    delete_faces(body, faces, cx)
        .map(|cut| Done::new(cut.body, cut.changes, Report::empty(cut.report.work)))
        .map_err(|e| match e {
            LocalError::Refused(_) | LocalError::Unsupported(_) => {
                let mut named = faces.to_vec();
                named.extend(moved.iter().filter(|f| !faces.contains(f)));
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces: named })
            }
            e => OffsetError::Local(e),
        })
}

/// `cut` made after `prev`, their changes and work summed.
fn then(prev: Option<Done<Offset>>, cut: Done<Offset>) -> Done<Offset> {
    match prev {
        None => cut,
        Some(prev) => {
            let work = prev.report.work.saturating_add(cut.report.work);
            let changes = prev.changes.then(cut.changes, &cut.body, |o| o);
            Done::new(cut.body, changes, Report::empty(work))
        }
    }
}

/// The moved planes that land and the faces to delete with them, where the move of the planes
/// `moved` by `distance` ends on faces that stay (the pin's `join_across_closed_walls`, with
/// `on_target` finding the faces on the new planes): a moved plane lands where a face beside
/// it closes at the distance itself, within the tolerances, against a face that stays in the
/// moved plane there ([`closes_at`], `meets_staying`), a pocket's floor raised to the top.
/// The local operation moves the plane there, squeezes out the faces that close and joins the
/// moved face with the face it meets, one face on one plane. That is the face that stays,
/// extended over the moved face's place to its neighbours extended to meet it, which is `body`
/// with the landing planes and the faces that close beside them at the distance deleted
/// ([`scx_local::delete_faces`]). The planes that do not land move on, on that body, and meet
/// the face that stays as the pin's do. `None` where no moved plane lands.
fn landing(body: &Brep, moved: &[FaceId], distance: f64, tol: Accuracy) -> Option<Landing> {
    let mut landed = Vec::new();
    let mut gone = Vec::new();
    for &f in moved {
        let p = outward_plane(body, f)?;
        let mut meets = false;
        let mut closing_here = Vec::new();
        for u in body.face(f)?.uses() {
            for c in u.edge().fins().map(|x| x.face) {
                if moved.contains(&c) {
                    continue;
                }
                let Some(closing) = closes_at(body, c, p, moved, tol) else {
                    continue;
                };
                let at = closing.height * distance > 0.0
                    && closing.tolerance.covers(Length::from_mm(
                        (closing.height.abs() - distance.abs()).abs(),
                    ));
                if at {
                    // A face that stays facing the moved plane (a block's top lowered onto
                    // its bottom) is no landing: the solid between closes, the winding
                    // route's collapse.
                    if closing.meets_staying && !closing.merges {
                        return None;
                    }
                    meets |= closing.meets_staying;
                    if !closing_here.contains(&c) {
                        closing_here.push(c);
                    }
                }
            }
        }
        if meets {
            landed.push(f);
            gone.push(f);
            for c in closing_here {
                if !gone.contains(&c) {
                    gone.push(c);
                }
            }
        }
    }
    (!landed.is_empty()).then_some(Landing {
        all: landed.len() == moved.len(),
        gone,
    })
}

/// What [`landing`] found: the faces to delete, and whether every moved plane lands.
struct Landing {
    all: bool,
    gone: Vec<FaceId>,
}

/// The faces that the move of the planes (or cylinders, [`Level`]) `moved` by `distance` closes first, at or short of
/// the distance by the tolerances ([`closes_at`]): every face whose closing height is the
/// first one, within the two faces' slacks, as the pin's pass to that height squeezes out
/// every face that closes there (four chamfers mitred round a floor close together, and one
/// deleted alone leaves its mitres against faces that are still there). Empty when none
/// closes on the way, when a moved face is neither a plane nor a cylinder, or when a moved plane meets a face
/// that stays before it, within the same tolerances: moved there, the moved face would merge
/// with the face that stays and the pin's next pass would carry both on.
fn first_closing(
    body: &Brep,
    moved: &[FaceId],
    distance: f64,
    tol: Accuracy,
    stop: &Stop,
) -> Vec<FaceId> {
    let mut planes = Vec::with_capacity(moved.len());
    for &f in moved {
        let Some(l) = outward_level(body, f) else {
            return Vec::new();
        };
        planes.push((f, l));
    }
    // Each closing face beside the moved planes: its height and slack.
    let mut closing: Vec<(f64, Accuracy, FaceId)> = Vec::new();
    let mut stays: Option<f64> = None;
    for &(f, p) in &planes {
        let Some(face) = body.face(f) else {
            return Vec::new();
        };
        for u in face.uses() {
            for c in u.edge().fins().map(|x| x.face) {
                if moved.contains(&c) {
                    continue;
                }
                let Some(Closing {
                    height,
                    tolerance,
                    meets_staying,
                    ..
                }) = closes_at_any(body, c, p, moved, tol, stop)
                else {
                    continue;
                };
                if height * distance <= 0.0 {
                    continue;
                }
                // the closing's least height: the low end of its range
                let near = tolerance.lowest(Length::from_mm(height.abs())).mm();
                if meets_staying {
                    if stays.is_none_or(|x| near < x) {
                        stays = Some(near);
                    }
                } else if near <= distance.abs() && closing.iter().all(|x| x.2 != c) {
                    closing.push((height.abs(), tolerance, c));
                }
            }
        }
    }
    let Some(&(first, slack, _)) = closing.iter().min_by(|a, b| a.0.total_cmp(&b.0)) else {
        return Vec::new();
    };
    if stays.is_some_and(|s| first >= s) {
        return Vec::new();
    }
    closing
        .iter()
        .filter(|&&(h, t, _)| (slack + t).covers(Length::from_mm(h - first)))
        .map(|&(_, _, c)| c)
        .collect()
}

/// Face `f`'s plane with its normal turned out of the solid, `None` for a face that is not a
/// plane or has solid on both sides or neither.
fn outward_plane(body: &Brep, f: FaceId) -> Option<Plane> {
    let face = body.face(f)?;
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let solid = |side| face.shell(side).region().is_solid();
    let z = pl.frame().z().as_vec();
    let normal = match (
        solid(scx_brep::FaceSide::Front),
        solid(scx_brep::FaceSide::Back),
    ) {
        (false, true) => z,
        (true, false) => -z,
        _ => return None,
    };
    Some(Plane {
        origin: pl.frame().origin(),
        normal,
    })
}

/// A face beside a moved plane that closes to nothing as the plane moves ([`closes_at`]):
/// the height along the plane's normal where it closes, the largest of its vertices' slacks,
/// whether the moved plane meets a face that stays there, and whether every such face faces
/// the way the moved plane does (the two merge; one facing it closes the solid between).
struct Closing {
    height: f64,
    tolerance: Accuracy,
    meets_staying: bool,
    merges: bool,
}

/// Vertex point `x`'s height above `p` along its normal, and how far it may be from a plane
/// at that height: its tolerance `acc` and a bound on the height's rounding (each difference
/// of coordinates rounded once, then three products and their sum, so at most gamma(5) of the
/// sum of the products' magnitudes).
fn height(p: Plane, x: Point3, acc: Accuracy) -> (f64, Accuracy) {
    let (n, d) = (p.normal, x - p.origin);
    let magnitude = n.x.abs() * d.x.abs() + n.y.abs() * d.y.abs() + n.z.abs() * d.z.abs();
    (n.dot(d), acc + Length::from_mm(gamma(5) * magnitude))
}

/// The height along `p`'s normal at which face `c`, beside a moved face on the plane `p`,
/// closes to nothing as that plane moves along its normal (the pin's `closes_at`). `c` is a
/// plane bounded by lines, each of its vertices on `p` or on the parallel plane at that
/// height (each to its own tolerance and the rounding of its height, [`height`]), with at
/// least one vertex on each. Every edge of it on `p` is an edge of a moved face, and no other
/// edge of it is. Then the face lies between the two planes, its far edges stay where they
/// are, and the moved plane at that height holds them: it closes to an edge where the moved
/// plane meets the face across. `None` for any other face. Where a face across a far edge is
/// a plane lying in the moved plane at that height (a pocket's top beside its wall, the floor
/// raised to the top), the move meets a face that stays there and the faces would merge:
/// the closing is marked `meets_staying`, no event, and a bound for the events beyond it.
fn closes_at(body: &Brep, c: FaceId, p: Plane, moved: &[FaceId], tol: Accuracy) -> Option<Closing> {
    let face = body.face(c)?;
    if !matches!(face.surface(), Surface::Plane(_)) {
        return None;
    }
    let acc = |v: scx_brep::Vertex<'_>| tol.max(v.accuracy().map_or(Accuracy::ZERO, |r| r.acc));
    let mut far: Vec<(f64, Accuracy)> = Vec::new();
    let mut far_edges = Vec::new();
    let mut tolerance = Accuracy::ZERO;
    let mut on_p = false;
    for u in face.uses() {
        let e = u.edge();
        if !matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            return None;
        }
        let mut ends_far = 0;
        for v in [e.start(), e.end()] {
            let (h, slack) = height(p, v.point(), acc(v));
            tolerance = tolerance.max(acc(v));
            if slack.short_of(Length::from_mm(h.abs())) {
                ends_far += 1;
                far.push((h, slack));
            } else {
                on_p = true;
            }
        }
        let beside_moved = e.fins().any(|x| moved.contains(&x.face));
        if beside_moved != (ends_far == 0) {
            return None;
        }
        if ends_far == 2 {
            far_edges.push(e.id());
        }
    }
    let &(top, top_slack) = far.iter().max_by(|x, y| x.0.abs().total_cmp(&y.0.abs()))?;
    let at_top =
        |(h, slack): (f64, Accuracy)| (slack + top_slack).covers(Length::from_mm((h - top).abs()));
    if !on_p || !far.iter().all(|&x| at_top(x)) {
        return None;
    }
    let mut meets_staying = false;
    let mut merges = true;
    for e in far_edges {
        for g in body.edge(e)?.fins().map(|x| x.face) {
            let Some(gf) = body.face(g) else { continue };
            if g == c || !matches!(gf.surface(), Surface::Plane(_)) {
                continue;
            }
            let in_moved_plane = gf.uses().all(|x| {
                let e = x.edge();
                [e.start(), e.end()]
                    .into_iter()
                    .all(|v| at_top(height(p, v.point(), acc(v))))
            });
            if in_moved_plane {
                meets_staying = true;
                merges &= outward_plane(body, g).is_some_and(|q| q.normal.dot(p.normal) > 0.0);
            }
        }
    }
    Some(Closing {
        height: top,
        tolerance,
        meets_staying,
        merges,
    })
}

/// A moved face's surface as a family of levels, each the surface moved by a distance along
/// the face's outward normal (the pin's `Level`, #26099): a plane, or a cylinder about the
/// axis through `origin` along the unit `axis`, of radius `radius`, whose outward normal
/// points away from the axis (`sign` 1) or toward it (-1). A cylinder moved by `e` and then
/// by `d - e` is the cylinder of radius `r ± d`, as a plane moved twice is the plane moved by
/// the sum, so a closing on the way only splits the move in two.
#[derive(Clone, Copy)]
enum Level {
    /// A moved plane.
    Plane(Plane),
    /// A moved cylinder.
    Cylinder {
        origin: Point3,
        axis: Vec3,
        radius: f64,
        sign: f64,
    },
}

/// Face `f`'s levels ([`Level`]): its plane ([`outward_plane`]) or its cylinder with the
/// side its solid lies on; `None` for any other face, or one with solid on both sides or
/// neither.
fn outward_level(body: &Brep, f: FaceId) -> Option<Level> {
    if let Some(p) = outward_plane(body, f) {
        return Some(Level::Plane(p));
    }
    let face = body.face(f)?;
    let Surface::Cylinder(c) = face.surface() else {
        return None;
    };
    let solid = |side| face.shell(side).region().is_solid();
    // the surface's own normal points away from the axis for a forward cylinder
    let own = c.sense().sign();
    let sign = match (
        solid(scx_brep::FaceSide::Front),
        solid(scx_brep::FaceSide::Back),
    ) {
        (false, true) => own,
        (true, false) => -own,
        _ => return None,
    };
    Some(Level::Cylinder {
        origin: c.frame().origin(),
        axis: c.frame().z().as_vec(),
        radius: c.radius().mm(),
        sign,
    })
}

/// The distance from the axis of a cylinder's levels to `x`, and a bound on its rounding (the
/// difference, its part along the axis taken off, the length: each a few roundings of
/// magnitudes at most `|x - origin|`).
fn axis_distance(origin: Point3, axis: Vec3, x: Point3) -> (f64, f64) {
    let d = x - origin;
    let perp = d - axis * axis.dot(d);
    let mag = d.x.abs() + d.y.abs() + d.z.abs();
    (perp.length(), gamma(12) * mag)
}

/// Vertex point `x`'s level (the distance the surface moves along its outward normal to reach
/// it) and how far it may be from it: its tolerance `acc` and the level's rounding.
fn level_height(l: Level, x: Point3, acc: Accuracy) -> (f64, Accuracy) {
    match l {
        Level::Plane(p) => height(p, x, acc),
        Level::Cylinder {
            origin,
            axis,
            radius,
            sign,
        } => {
            let (rho, err) = axis_distance(origin, axis, x);
            (
                sign * (rho - radius),
                acc + Length::from_mm(err) + Length::from_mm(gamma(1) * radius),
            )
        }
    }
}

/// [`closes_at`] on the levels `l` of the moved face it is beside.
fn closes_at_any(
    body: &Brep,
    c: FaceId,
    l: Level,
    moved: &[FaceId],
    tol: Accuracy,
    stop: &Stop,
) -> Option<Closing> {
    match l {
        Level::Plane(p) => closes_at(body, c, p, moved, tol),
        Level::Cylinder { .. } => closes_at_level(body, c, l, moved, tol, stop),
    }
}

/// The lowest and the highest level ([`level_height`]) along edge `e`'s curve over its
/// interval, each with its slack, for a cylinder's levels ([`curve_level_range`]). `None` for
/// a collapsed edge or another level.
fn edge_level_range(
    e: scx_brep::Edge<'_>,
    l: Level,
    acc: Accuracy,
    stop: &Stop,
) -> Option<[(f64, Accuracy); 2]> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    curve_level_range(curve, *interval, l, acc, stop)
}

/// The lowest and the highest level ([`level_height`]) along `curve` over `interval`, each
/// with its slack, for a cylinder's levels (the pin's `edge_level_range`): a level is the
/// distance from the axis less the radius, so its extremes along the curve are the
/// distance's, at the ends or where the distance seen along the axis is stationary. In closed
/// form for a line (its nearest approach to the axis) and a circle about a line along the
/// axis (the two points in line with the axis and its centre); for any other curve by the
/// certified search for the nearest and farthest points seen along the axis
/// ([`Curve::point_solve`], [`PointQuery::Projected`], the pin's `ProjectedMinimize` and
/// `ProjectedMaximize`). `None` for another level, or where the search fails or is stopped
/// (the event declined, as the pin declines it where its solve fails; a stop is then caught
/// by the pass's own check).
fn curve_level_range(
    curve: &Curve,
    interval: scx_num::extent1d::Extent1d,
    l: Level,
    acc: Accuracy,
    stop: &Stop,
) -> Option<[(f64, Accuracy); 2]> {
    let Level::Cylinder { origin, axis, .. } = l else {
        return None;
    };
    let interval = &interval;
    let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
    let mut at: Vec<Point3> = vec![a, b];
    match curve {
        Curve::Line(_) => {
            let v = b - a;
            let vp = v - axis * axis.dot(v);
            let ap = (a - origin) - axis * axis.dot(a - origin);
            let vv = vp.dot(vp);
            if vv > 0.0 {
                let s = -ap.dot(vp) / vv;
                if s > 0.0 && s < 1.0 {
                    at.push(a + v * s);
                }
            }
        }
        Curve::Circle(k) => {
            let z = k.frame().z().as_vec();
            // its plane square to the axis, within rounding: two unit vectors (each within a
            // rounding or two of length one) and their dot product's own three roundings
            if (z.dot(axis).abs() - 1.0).abs() > gamma(6) {
                solved(curve, *interval, origin, axis, acc, stop, &mut at)?;
                return Some(extremes(at, l, origin, acc));
            }
            let o = k.frame().origin();
            let cp = (o - origin) - axis * axis.dot(o - origin);
            let (x, y) = (k.frame().x().as_vec(), k.frame().y().as_vec());
            // the angle's sense on the circle's own frame
            let turn = (k.point(core::f64::consts::FRAC_PI_2) - o).dot(y).signum();
            let (lo, hi) = (interval.min(), interval.max());
            for s in [1.0, -1.0] {
                // the point of the circle along `±cp` from its centre (any point when the
                // centre is on the axis: every distance is the radius)
                let t0 = fmath::atan2(turn * s * cp.dot(y), s * cp.dot(x));
                let tau = core::f64::consts::TAU;
                let mut t = t0 + tau * ((lo - t0) / tau).floor();
                while t < lo {
                    t += tau;
                }
                if t < hi {
                    at.push(k.point(t));
                }
            }
        }
        _ => solved(curve, *interval, origin, axis, acc, stop, &mut at)?,
    }
    Some(extremes(at, l, origin, acc))
}

/// The least and greatest level ([`level_height`]) over the points `at`, each with its slack.
fn extremes(at: Vec<Point3>, l: Level, origin: Point3, acc: Accuracy) -> [(f64, Accuracy); 2] {
    let mut lo = (f64::INFINITY, Accuracy::ZERO);
    let mut hi = (f64::NEG_INFINITY, Accuracy::ZERO);
    for x in at {
        let (h, slack) = level_height(l, x, acc);
        // the closed form's own rounding: the edge's points within their accuracy
        let slack = slack + Length::from_mm(gamma(16) * (x - origin).length());
        if h < lo.0 {
            lo = (h, slack);
        }
        if h > hi.0 {
            hi = (h, slack);
        }
    }
    [lo, hi]
}

/// The points of `curve` over `interval` nearest to and farthest from the axis through
/// `origin` along `axis`, seen along it, pushed to `at` ([`curve_level_range`]); `None` where
/// the search fails or is stopped.
fn solved(
    curve: &Curve,
    interval: scx_num::extent1d::Extent1d,
    origin: Point3,
    axis: Vec3,
    acc: Accuracy,
    stop: &Stop,
    at: &mut Vec<Point3>,
) -> Option<()> {
    let view = axis.normalized()?;
    for farthest in [false, true] {
        let query = PointQuery::Projected {
            at: origin,
            view,
            farthest,
        };
        // O(the curve's pieces): one certified zero search, as the pin's solve. Its
        // tolerance is the level's accuracy, which `point_solve` takes as a number until it
        // takes an `Accuracy`.
        let tol = acc.reveal_length().mm();
        let found = curve
            .point_solve(interval, query, tol, &mut Budget::unlimited(), stop)
            .ok()?;
        for a in found {
            match a.at {
                Zero::At(t) | Zero::Near(t) => at.push(curve.point(t)),
                Zero::Along(run) => at.extend([run.min(), run.max()].map(|t| curve.point(t))),
            }
        }
    }
    Some(())
}

/// [`closes_at`] for a moved face on a cylinder ([`Level`], the pin's `closes_at_level`,
/// #26099). Face `c` beside it, on any surface, closes to nothing at the level `top` when
/// each of its edges either has both ends on the moved surface and is an edge of a moved
/// face, or is no edge of one; its vertices off the moved surface all lie on the level
/// `top`; every edge with both ends there lies on that level along its length; and every
/// edge lies between the moved surface and that level along its length (its extreme levels
/// in closed form, [`edge_level_range`]). A notch's ceiling beside the moved wall, whose one
/// corner off the wall is where the notch's two walls cross, closes to that corner; the
/// notch's wall beside it closes to the line where the two walls cross. Where a face across
/// an edge on the level `top` has every vertex on that level, the closing is marked
/// `meets_staying`. `None` for any other face.
///
/// The face's interior is not solved: a face whose edges all lie in the band but which bulges
/// past the level `top` between them is taken as closing there. As in the pin that costs at
/// most a refusal, never a wrong body: the deletion that takes it out
/// ([`scx_local::delete_faces`]) and the move after are each checked.
fn closes_at_level(
    body: &Brep,
    c: FaceId,
    l: Level,
    moved: &[FaceId],
    tol: Accuracy,
    stop: &Stop,
) -> Option<Closing> {
    let face = body.face(c)?;
    let acc = |v: scx_brep::Vertex<'_>| tol.max(v.accuracy().map_or(Accuracy::ZERO, |r| r.acc));
    let mut far: Vec<(f64, Accuracy)> = Vec::new();
    let mut tolerance = Accuracy::ZERO;
    let mut on = false;
    let mut edges = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        let mut ends_far = 0;
        let mut e_acc = Accuracy::ZERO;
        for v in [e.start(), e.end()] {
            let (h, slack) = level_height(l, v.point(), acc(v));
            tolerance = tolerance.max(acc(v));
            e_acc = e_acc.max(acc(v));
            if slack.short_of(Length::from_mm(h.abs())) {
                ends_far += 1;
                far.push((h, slack));
            } else {
                on = true;
            }
        }
        let beside_moved = e.fins().any(|x| moved.contains(&x.face));
        if beside_moved && ends_far != 0 {
            return None;
        }
        edges.push((e, ends_far, e_acc));
    }
    let &(top, top_slack) = far.iter().max_by(|x, y| x.0.abs().total_cmp(&y.0.abs()))?;
    let at_top =
        |(h, slack): (f64, Accuracy)| (slack + top_slack).covers(Length::from_mm((h - top).abs()));
    if !on || !far.iter().all(|&x| at_top(x)) {
        return None;
    }
    let (band_lo, band_hi) = if top > 0.0 { (0.0, top) } else { (top, 0.0) };
    let mut top_edges = Vec::new();
    for (e, ends_far, e_acc) in edges {
        if e.fins().any(|x| moved.contains(&x.face)) {
            continue;
        }
        let [lo, hi] = edge_level_range(e, l, e_acc, stop)?;
        // each end's range against the band widened by both slacks
        let below = top_slack.lowest(lo.1.lowest(Length::from_mm(band_lo)));
        let above = top_slack.highest(hi.1.highest(Length::from_mm(band_hi)));
        if lo.0 < below.mm() || hi.0 > above.mm() {
            return None;
        }
        if ends_far == 2 {
            if !(at_top(lo) && at_top(hi)) {
                return None;
            }
            top_edges.push(e.id());
        }
    }
    let mut meets_staying = false;
    let mut merges = true;
    for e in top_edges {
        for g in body.edge(e)?.fins().map(|x| x.face) {
            if g == c {
                continue;
            }
            let Some(gf) = body.face(g) else { continue };
            let on_top = gf.uses().all(|x| {
                let e = x.edge();
                [e.start(), e.end()]
                    .into_iter()
                    .all(|v| at_top(level_height(l, v.point(), acc(v))))
            });
            if on_top {
                meets_staying = true;
                merges = false;
            }
        }
    }
    Some(Closing {
        height: top,
        tolerance,
        meets_staying,
        merges,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};

    /// A circle leaning off a cylinder's axis (no closed form here): its lowest and highest
    /// levels are found by the search (the pin's `ProjectedMinimize` and `ProjectedMaximize`),
    /// within their slack of the levels sampled along it and holding every one of them.
    #[test]
    fn a_leaning_circles_level_range_is_searched() {
        let f = Frame::new(
            Point3::new(14.0, 3.0, 5.0),
            Vec3::new(0.2, 0.7, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap();
        let curve = Curve::Circle(Circle::new(f, Length::from_mm(4.0), Sense::Forward).unwrap());
        let l = Level::Cylinder {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            radius: 10.0,
            sign: 1.0,
        };
        for (a, b) in [(0.0, core::f64::consts::TAU), (0.4, 2.9), (3.5, 5.0)] {
            let ivl = Extent1d::new(a, b).unwrap();
            let [lo, hi] = curve_level_range(
                &curve,
                ivl,
                l,
                Accuracy::of_zone(Length::from_mm(1e-9)),
                &Stop::new(),
            )
            .unwrap();
            let (mut slo, mut shi) = (f64::INFINITY, f64::NEG_INFINITY);
            for i in 0..=20_000 {
                let t = a + (b - a) * f64::from(i) / 20_000.0;
                let (h, _) = level_height(l, curve.point(t), Accuracy::ZERO);
                slo = slo.min(h);
                shi = shi.max(h);
            }
            assert!(
                lo.0 <= lo.1.highest(Length::from_mm(slo)).mm() && slo - lo.0 <= 1e-6,
                "{a}..{b}: {lo:?} vs {slo}"
            );
            assert!(
                hi.0 >= hi.1.lowest(Length::from_mm(shi)).mm() && hi.0 - shi <= 1e-6,
                "{a}..{b}: {hi:?} vs {shi}"
            );
        }
    }
}
