// Written for solidcorex. Apache-2.0.
//! Thin features (research 80 `OF8`, `OF9`, `OF13`): an inward shell of a body with a pin,
//! boss or cone no wider than twice the wall.
//!
//! A feature whose material the wall reaches through holds no cavity: its sides' insets
//! collapse or cross, and the offset refuses. The shell is still defined: with the feature's
//! faces taken off (the footprint dropped from the face it stands on,
//! [`scx_local::delete_faces`]) the body's offset is the cavity, the face under the feature
//! running on across its footprint as a mitred offset does; the shell is the whole body, the
//! feature left solid, less that cavity.
//!
//! **The feature.** A plane face, the *base*, neither open nor curved, and one of its loops,
//! the *footprint*: the feature is every face reached from the faces across the footprint
//! without crossing the base. It is a feature only when none of its faces meets the base
//! elsewhere, none is open, and every point of its edges lies on the base's outer side.
//! Then the feature is a solid standing on the base over the footprint, bounded by its
//! faces and the footprint's disc in the base plane.
//!
//! **Certificate.** A feature is taken off only where every point in it lies within the wall
//! of the body's boundary, so no cavity is lost. Its faces are planes, cylinders and cones:
//! each is ruled, so along any direction its extent is its edges' (a line on the face carries
//! a linear function to the face's boundary), and the footprint's disc has its loop's extent.
//! The feature is thin when along some direction `u` in the base plane it is no wider than
//! twice the wall. From any point `p` of it the line through `p` along `u` runs parallel to
//! the base, so it leaves the feature through the feature's own faces (the body's boundary),
//! on both sides, at most that width apart: one of the two is at most the wall away. The
//! directions read are the base's axes, the normals of the feature's planes, for each
//! cylinder or cone the direction across its axis in the base plane (and square to that),
//! and each footprint edge's chord laid in the base (and square to that; at most 64 in
//! all); a line's extent is its ends', a circle's or ellipse's that of the whole curve
//! (never less than the arc's).
//!
//! **NURBS faces** (the pin's #23953, `consumed.rs` `hull`): a face on a NURBS surface with
//! positive weights lies in the hull of its control net restricted to the face's uv box,
//! and in the union of the pieces' hulls when that box is cut into 2, 4 or 8 pieces along
//! each parameter; its edges lie on it, so they are read through it. The box is cut finer
//! until a direction shows the feature thin (a lofted neck whose net bulges past the
//! surface). A NURBS edge with positive weights on a face of another kind (a loft's rim kept
//! as a NURBS circle on the cone a Boolean reads its wall as, row `PF4669`) lies in the hull
//! of its control points over its interval, cut into as many pieces along it (the pin's
//! `boundary_hull`). A procedural face (a thread's flank and root on a post, row `PF4976`,
//! the pin's #31523) is read the same way by its net over its uv box, each hull point
//! widened by how far the surface stands from the net ([`scx_surface::Procedural::net_pad`]).
//! Any other face or edge kind is not certified.
//!
//! **A face that runs out on the base** (the pin's `boundary_before`, #31523): a thread's
//! flank meets the face its post stands on, and its uv box goes on below it, so the net over
//! the box reaches below the base where the face does not. Where the net's depth below the
//! base is monotone along one parameter, the face's lowest point is on its boundary, and its
//! edges are read instead ([`boundary_floor`]).
//!
//! This covers the cylinder pins of `OF8` (width `2r`), the convex prism bosses of `OF9`
//! (two opposite sides), and (`OF13`) bosses of planes that are not convex, cones and
//! frustums, and pins tilted on their base. The pin's lesson (`thin_features.rs`,
//! solidcore#3353): every thin feature is taken off together, before one offset of what is
//! left, never one shell per feature. The pin finds features across convex edges and
//! takes one off where its room test shows no cavity (a test that proves a cavity, not its
//! absence); here the width proves there is none.
//!
//! **Dome** (research 80 `PM1-3ac`, the pin's #23036, solidcore `thin_features.rs`
//! `Reached`): a feature of one sphere face holding its material inside, its centre on the
//! base's inner side, is thin when its radius `R` is at most the wall. Every point `p` of
//! it lies in the ball; the ray from the centre through `p` rises away from the base (the
//! centre is on or below it), so it leaves the ball through the face itself, at most `R`
//! from `p`. The pin takes such a single face whose rim is all creases where its inset
//! collapses; the radius is that collapse, certified.
//!
//! **A dome's own void** (the pin's `dome_void`, solidcraft#22788): a dome whose radius is
//! past the wall but whose inset ball misses the insets of the planes it stands on keeps that
//! ball as a void of its own; the offset of its sphere face builds it so. Where the ball
//! touches one of those insets at one point the two voids would meet there, and the shell is
//! refused by name before any offset ([`voids_touch`], [`OffsetError::VoidsTouch`]).
//!
//! Not built (research 80 `OF13 as built`): features on curved bases or on an open face,
//! faces of other kinds (a dome of several faces, a torus), outward
//! shells (an outward wall
//! never fills a convex feature).

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, Origin};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, SurfaceError};

use crate::caps::Work as CapWork;
use crate::error::OffsetError;
use crate::features::{BandedPocket, count, pay, pay_for, region_for};
use crate::join::{Join, offset_body_by};
use crate::shell::{Outer, Shelled, by_boolean, operands_as, solid_boolean};

/// How close two directions are to parallel (the sine of their angle).
const PARALLEL: f64 = 1.0e-9;

/// The faces of every thin feature of `body` the inward wall `t < 0` reaches through (module
/// docs), ascending; empty when there is none. All of it comes out of `look`.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn thin_pins(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: Length,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<FaceId>, OffsetError> {
    let work = &mut CapWork {
        budget: look,
        stop: cx.stop,
    };
    let mut out: BTreeSet<FaceId> = BTreeSet::new();
    if t.mm() >= 0.0 {
        return Ok(Vec::new());
    }
    for face in body.faces() {
        pay(work, 1)?;
        if opened.contains(&face.id()) {
            continue;
        }
        let Some((o, n)) = outward_plane(face) else {
            continue;
        };
        pay_for(face, work)?;
        for lp in face.loops() {
            // Each set of faces joined across edges off the base is a feature of its own: a
            // boss whose footprint touches the base's rim (the pin's #23121) shares its loop
            // with the body's sides.
            let mut seen: BTreeSet<FaceId> = BTreeSet::new();
            for u in lp.uses() {
                for seed in u.edge().fins().map(|f| f.face) {
                    if seed == face.id() || seen.contains(&seed) {
                        continue;
                    }
                    let (reached, thin) =
                        feature(body, face.id(), lp, seed, (o, n), opened, t, work, cx)?;
                    seen.extend(reached);
                    out.extend(thin.unwrap_or_default());
                }
            }
        }
    }
    Ok(out.into_iter().collect())
}

/// The faces joined to `seed` across edges off `base`, and the feature they make standing on
/// `base` over its edges in the loop `footprint`, when it is one (module docs) and thin for
/// the wall `t`.
fn feature(
    body: &Brep,
    base: FaceId,
    footprint: scx_brep::Loop<'_>,
    seed: FaceId,
    on: (Point3, Vec3),
    opened: &BTreeSet<FaceId>,
    t: Length,
    work: &mut CapWork<'_>,
    cx: &mut Cx<'_>,
) -> Result<(BTreeSet<FaceId>, Option<Vec<FaceId>>), OffsetError> {
    pay(work, count(footprint.uses().len()))?;
    let rim: BTreeSet<EdgeId> = footprint.uses().map(|u| u.edge().id()).collect();
    let mut found: BTreeSet<FaceId> = BTreeSet::from([seed]);
    let mut todo: Vec<FaceId> = vec![seed];
    let mut whole = true;
    while let Some(f) = todo.pop() {
        whole &= !opened.contains(&f);
        let Some(face) = body.face(f) else {
            return Ok((found, None));
        };
        pay_for(face, work)?;
        for u in face.uses() {
            let e = u.edge();
            for g in e.fins().map(|x| x.face) {
                if g == base {
                    // The feature meets the base only round its footprint.
                    whole &= rim.contains(&e.id());
                } else if found.insert(g) {
                    todo.push(g);
                }
            }
        }
    }
    let thin = if whole {
        let chords: Vec<Vec3> = footprint
            .uses()
            .map(|u| u.end().point() - u.start().point())
            .collect();
        thin_feature(body, base, &found, &chords, on, t, work, cx).transpose()?
    } else {
        None
    };
    Ok((found, thin))
}

/// The faces `found`, a feature standing on `base` over a footprint whose edges run along
/// `chords` (module docs), when it is thin for the wall `t`.
fn thin_feature(
    body: &Brep,
    base: FaceId,
    found: &BTreeSet<FaceId>,
    chords: &[Vec3],
    (o, n): (Point3, Vec3),
    t: Length,
    work: &mut CapWork<'_>,
    cx: &mut Cx<'_>,
) -> Option<Result<Vec<FaceId>, OffsetError>> {
    // A spent budget or a stop is the answer.
    macro_rules! paid {
        ($paid:expr) => {
            match $paid {
                Ok(read) => read,
                Err(e) => return Some(Err(e)),
            }
        };
    }
    let tol = body.resolution().xsect().mm();
    // The directions across the feature, in the base plane.
    let fr = body.face(base)?;
    let Surface::Plane(bp) = fr.surface() else {
        return None;
    };
    let mut dirs: Vec<Vec3> = vec![bp.frame().x().as_vec(), bp.frame().y().as_vec()];
    let mut across = |v: Vec3| {
        let w = v - n * n.dot(v);
        if let Some(u) = w.normalized() {
            let u = u.as_vec();
            if w.length() > PARALLEL && dirs.len() < MAX_DIRECTIONS {
                dirs.push(u);
                dirs.push(n.cross(u));
            }
        }
    };
    // The footprint's chords laid in the base (the pin's #23953): a neck lofted from a turned
    // section is thinnest across its own edges, not the base's axes.
    for &c in chords {
        across(c);
    }
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    // The NURBS faces and the procedural ones, read by their control nets (module docs).
    let mut nets: Vec<NetFace<'_>> = Vec::new();
    // A dome's radius: the feature one sphere face holding its material inside, its centre
    // on the base's inner side.
    let mut dome: Option<f64> = None;
    for &f in found {
        let face = body.face(f)?;
        paid!(pay_for(face, work));
        match face.surface() {
            Surface::Plane(pl) => across(pl.frame().z().as_vec()),
            Surface::Cylinder(c) => across(n.cross(c.frame().z().as_vec())),
            Surface::Cone(c) => across(n.cross(c.frame().z().as_vec())),
            Surface::Sphere(s) if found.len() == 1 => {
                let c = s.frame().origin();
                if n.dot(c - o) > tol || !holds_inside(face, s) {
                    return None;
                }
                dome = Some(s.radius().mm());
            }
            Surface::Nurbs(s) => {
                let positive = s
                    .weights()
                    .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
                if !positive {
                    return None;
                }
                let cover = paid!(face.net_cover_past_within(|n| pay(work, n)));
                paid!(pay(work, count(s.points().points().len())));
                let (uv, pad) = net_part(s, cover?)?;
                nets.push(NetFace {
                    face: f,
                    net: s,
                    uv,
                    pad,
                });
            }
            // A procedural face (a thread's flank and root, a screw sweep) lies within its
            // net's pad of the net over the face's uv box (the pin reads its sweep's own net:
            // `consumed.rs` `hull`, #31523).
            Surface::Procedural(p) => {
                paid!(region_for(face, work));
                let uv = face.uv_box()?;
                let (net, pad) = p.net_over(&uv)?;
                paid!(pay(work, count(net.points().points().len())));
                // an estimate is proved first where proofs are asked for (row PF7071),
                // else the shell, thin here or not, rests on it
                let pad = if p.stated_estimate(cx.settings.proofs).is_some() {
                    cx.rest_on_nets(body);
                    pad
                } else {
                    match p.proved_gap(work.budget, work.stop) {
                        Ok(gap) => gap,
                        Err(SurfaceError::Stopped) => return Some(Err(OffsetError::Stopped)),
                        Err(SurfaceError::Exhausted(_)) => {
                            return Some(Err(OffsetError::Exhausted));
                        }
                        Err(_) => return None,
                    }
                };
                let positive = net
                    .weights()
                    .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
                if !positive || !pad.is_finite() {
                    return None;
                }
                nets.push(NetFace {
                    face: f,
                    net,
                    uv,
                    pad,
                });
            }
            _ => return None,
        }
        edges.extend(face.uses().map(|u| u.edge().id()));
    }
    // A dome is thin by its radius alone (module docs); its edges' extents are not read (its
    // seam's circle reaches below the base).
    if let Some(r) = dome {
        return (r <= -t.mm() + tol).then(|| Ok(found.iter().copied().collect()));
    }
    // Every edge's extent along each direction, and on the base's outer side.
    let mut lo = vec![f64::INFINITY; dirs.len()];
    let mut hi = vec![f64::NEG_INFINITY; dirs.len()];
    let mut low = f64::INFINITY;
    let mut take = |c: Point3, reach: &dyn Fn(Vec3) -> f64| {
        for (i, &u) in dirs.iter().enumerate() {
            let (m, r) = (u.dot(c.to_vec()), reach(u));
            if let (Some(l), Some(h)) = (lo.get_mut(i), hi.get_mut(i)) {
                *l = l.min(m - r);
                *h = h.max(m + r);
            }
        }
        low = low.min(n.dot(c - o) - reach(n));
    };
    // Points on the feature (its edges' ends): their spread along a direction is a lower
    // bound on its width there.
    let mut on: Vec<Point3> = Vec::new();
    // The NURBS edges not on a NURBS face of the feature, read by their control hulls.
    let mut curves: Vec<(&scx_nurbs::NurbsCurve<3>, scx_num::extent1d::Extent1d)> = Vec::new();
    for e in edges {
        let edge = body.edge(e)?;
        // its reach along each direction, and the control points of a NURBS one
        let poles = match edge.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                ..
            } => c.points().len(),
            _ => 0,
        };
        paid!(pay(work, count(edge.fins().len() + poles)));
        on.extend([edge.start().point(), edge.end().point()]);
        match edge.shape() {
            EdgeShape::Collapsed => take(edge.start().point(), &|_| 0.0),
            EdgeShape::Curve { curve, interval } => match curve {
                Curve::Line(_) => {
                    take(edge.start().point(), &|_| 0.0);
                    take(edge.end().point(), &|_| 0.0);
                }
                Curve::Circle(c) => {
                    let (fz, r) = (c.frame().z().as_vec(), c.radius().mm());
                    take(c.frame().origin(), &|u: Vec3| {
                        r * (u - fz * fz.dot(u)).length()
                    });
                }
                Curve::Ellipse(c) => {
                    let (fx, fy) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                    let (a, b) = (c.semi_x().mm(), c.semi_y().mm());
                    take(c.frame().origin(), &|u: Vec3| {
                        scx_num::fmath::hypot(a * fx.dot(u), b * fy.dot(u))
                    });
                }
                // An edge of a NURBS face lies in that face's net hull, read below.
                _ if edge
                    .fins()
                    .any(|x| found.contains(&x.face) && on_net(body, x.face)) => {}
                // A NURBS edge with positive weights lies in its control hull over its
                // interval (the pin's `boundary_hull`), read below with the nets: a loft's
                // rim kept as a NURBS circle on the cone the Boolean reads its wall as.
                Curve::Nurbs(c) if c.weights().is_none_or(|w| w.iter().all(|&x| x > 0.0)) => {
                    curves.push((c, *interval));
                }
                _ => return None,
            },
        }
    }
    let wall = 2.0 * -t.mm() + tol;
    if nets.is_empty() && curves.is_empty() {
        let thin = low >= -tol && lo.iter().zip(&hi).any(|(l, h)| h - l <= wall);
        return thin.then(|| Ok(found.iter().copied().collect()));
    }
    // No cut can show it thin where its own points are already wider along every direction.
    let spread = |u: Vec3| {
        let (l, h) = on
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
                let m = u.dot(p.to_vec());
                (l.min(m), h.max(m))
            });
        h - l
    };
    paid!(pay(work, count(dirs.len()).saturating_mul(count(on.len()))));
    if dirs.iter().all(|&u| spread(u) > wall) {
        return None;
    }
    let poles = |g: &NetFace<'_>| count(g.net.points().points().len());
    for g in &nets {
        // four passes over the net, and the control points of its edges
        paid!(pay(work, poles(g).saturating_mul(4)));
        paid!(crate::join::pay_outline(
            body.face(g.face)?,
            work.budget,
            work.stop
        ));
    }
    // Where a face's net over its uv box reaches below the base, its trimmed part may still
    // stand on it: the floor its boundary shows (the pin's `boundary_before`, #31523), read
    // once per face.
    let floors: Vec<Option<f64>> = nets
        .iter()
        .map(|g| boundary_floor(body, g, (o, n)))
        .collect();
    // Each NURBS face lies in the hull of its net over its uv box (positive weights), and
    // in the union of its pieces' hulls when the box is cut: cut finer until a direction
    // shows the feature thin (the pin's 1, 2, 4, 8 pieces). Each NURBS edge read by its own
    // hull is cut into as many pieces along its interval (the pin's `boundary_hull`).
    let mut pieces = 1_u32;
    while pieces <= MAX_PIECES {
        let (mut lo, mut hi, mut low) = (lo.clone(), hi.clone(), low);
        let mut hulls: Vec<Point3> = Vec::new();
        for (g, floor) in nets.iter().zip(&floors) {
            // each piece is cut out of the whole net
            let cuts = u64::from(pieces).saturating_mul(u64::from(pieces));
            paid!(pay(work, poles(g).saturating_mul(cuts)));
            let mut below = f64::INFINITY;
            for p in net_hull(g.net, g.uv, pieces)? {
                for (i, &u) in dirs.iter().enumerate() {
                    let m = u.dot(p.to_vec());
                    if let (Some(l), Some(h)) = (lo.get_mut(i), hi.get_mut(i)) {
                        *l = l.min(m - g.pad);
                        *h = h.max(m + g.pad);
                    }
                }
                below = below.min(n.dot(p - o) - g.pad);
            }
            low = low.min(match floor {
                Some(f) if below < -tol => *f,
                _ => below,
            });
        }
        // perf: a split per piece of each NURBS edge read by its own hull, only on a feature
        // that edge refused before (not measured)
        for (c, over) in &curves {
            let cuts = count(c.points().len()).saturating_mul(u64::from(pieces));
            paid!(pay(work, cuts));
            hulls.extend(curve_hull(c, *over, pieces)?);
        }
        for p in hulls {
            for (i, &u) in dirs.iter().enumerate() {
                let m = u.dot(p.to_vec());
                if let (Some(l), Some(h)) = (lo.get_mut(i), hi.get_mut(i)) {
                    *l = l.min(m);
                    *h = h.max(m);
                }
            }
            low = low.min(n.dot(p - o));
        }
        if low >= -tol && lo.iter().zip(&hi).any(|(l, h)| h - l <= wall) {
            return Some(Ok(found.iter().copied().collect()));
        }
        pieces *= 2;
    }
    None
}

/// The most pieces a NURBS face's uv box is cut into along each parameter.
const MAX_PIECES: u32 = 8;

/// The most directions read across a feature.
const MAX_DIRECTIONS: usize = 64;

/// Whether the face `f` of `body` is read by a net: on a NURBS or a procedural surface.
fn on_net(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
}

/// A face of a feature read by a control net ([`thin_feature`]).
struct NetFace<'a> {
    /// The face.
    face: FaceId,
    /// The net: the NURBS surface itself, or a procedural surface's net.
    net: &'a scx_nurbs_surface::NurbsSurface<3>,
    /// The face's uv box, within the net's domain.
    uv: scx_num::extent2d::Extent2d,
    /// How far the face's surface stands from the net at the same `uv` (0 for a NURBS face;
    /// [`scx_surface::Procedural::net_pad`]).
    pad: f64,
}

/// The lowest the face `g` reaches along the base's outward normal `n` from the base point
/// `o`, read from its boundary (the pin's `boundary_before`, `consumed.rs`, #31523): `None`
/// where that is not shown. The whole uv box may cross the base where the face does not: a
/// thread's flank runs out along the plane it stands on, and its box goes on below. Where the
/// net's depth along `n` is monotone along one parameter over the whole net, the trimmed
/// region has no interior minimum: from any point of it that parameter line falls until it
/// leaves the region, at its boundary. The depth is monotone there when every two neighbours
/// of the net along that direction step the same way, beyond their rounding, and have one
/// positive weight, for then the weights factor out of the derivative in that direction.
/// The face's own points stand within its pad of the net's, so its floor is its edges' less
/// twice the pad. Its edges are read by their extents (a line's ends, a circle's or ellipse's
/// whole curve) or, for a NURBS curve with positive weights, by the control points over its
/// interval; any other edge shows nothing.
fn boundary_floor(body: &Brep, g: &NetFace<'_>, (o, n): (Point3, Vec3)) -> Option<f64> {
    let pts = g.net.points();
    let (rows, cols) = (pts.nrows(), pts.ncols());
    let weight = |i: usize, j: usize| g.net.weights().map_or(Some(1.0), |w| w.get(i, j).copied());
    let at = |i: usize, j: usize| Some((Point3::from_array(*pts.get(i, j)?), weight(i, j)?));
    let pairs = |down: bool| {
        let (a, b) = if down { (rows, cols) } else { (cols, rows) };
        (0..a)
            .flat_map(|x| (1..b).map(move |y| (x, y)))
            .map(|(x, y)| {
                let (i0, j0, i1, j1) = if down {
                    (x, y - 1, x, y)
                } else {
                    (y - 1, x, y, x)
                };
                Some((at(i0, j0)?, at(i1, j1)?))
            })
            .collect::<Option<Vec<_>>>()
    };
    // along a row (`v`), then across the rows (`u`)
    let monotone = one_way(&pairs(true)?, n) || one_way(&pairs(false)?, n);
    if !monotone {
        return None;
    }
    let face = body.face(g.face)?;
    let mut floor = f64::INFINITY;
    for u in face.uses() {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            floor = floor.min(n.dot(edge.start().point() - o));
            continue;
        };
        let lowest = match curve {
            Curve::Line(_) => n
                .dot(edge.start().point() - o)
                .min(n.dot(edge.end().point() - o)),
            Curve::Circle(c) => {
                let fz = c.frame().z().as_vec();
                n.dot(c.frame().origin() - o) - c.radius().mm() * (n - fz * fz.dot(n)).length()
            }
            Curve::Ellipse(c) => {
                let (fx, fy) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                n.dot(c.frame().origin() - o)
                    - scx_num::fmath::hypot(
                        c.semi_x().mm() * fx.dot(n),
                        c.semi_y().mm() * fy.dot(n),
                    )
            }
            Curve::Nurbs(c) if c.weights().is_none_or(|w| w.iter().all(|&x| x > 0.0)) => {
                curve_hull(c, *interval, 1)?
                    .into_iter()
                    .map(|p| n.dot(p - o))
                    .fold(f64::INFINITY, f64::min)
            }
            _ => return None,
        };
        floor = floor.min(lowest);
    }
    let floor = floor - 2.0 * g.pad;
    floor.is_finite().then_some(floor)
}

/// A control point and its weight.
type Weighted = (Point3, f64);

/// Whether every step between two control points (each with its weight) changes the depth
/// along `n` in one sense, beyond its rounding, between two points of one positive weight
/// (the pin's `one_way`). Coincident points do not change it; `false` for no step.
fn one_way(steps: &[(Weighted, Weighted)], n: Vec3) -> bool {
    let (mut rises, mut falls) = (false, false);
    for &((q, wq), (r, wr)) in steps {
        #[allow(clippy::float_cmp)]
        let same = wq == wr;
        if !same || wq.is_nan() || wq <= 0.0 || wq.is_infinite() {
            return false;
        }
        if q == r {
            continue;
        }
        let step = n.dot(r - q);
        let magnitude = n.x.abs() * (q.x.abs() + r.x.abs())
            + n.y.abs() * (q.y.abs() + r.y.abs())
            + n.z.abs() * (q.z.abs() + r.z.abs());
        // a step that is not a number shows no sense
        if step
            .abs()
            .partial_cmp(&(scx_num::certified::gamma(32) * magnitude))
            != Some(core::cmp::Ordering::Greater)
        {
            return false;
        }
        rises |= step > 0.0;
        falls |= step < 0.0;
    }
    rises != falls
}

/// The control points of `c` over its interval `over` cut into `pieces` equal parts (the pin's
/// `boundary_hull`, `crv_split` at each cut): with positive weights each part lies in their
/// hull. `None` when a part cannot be cut out.
fn curve_hull(
    c: &scx_nurbs::NurbsCurve<3>,
    over: scx_num::extent1d::Extent1d,
    pieces: u32,
) -> Option<Vec<Point3>> {
    let k = f64::from(pieces);
    let at = |i: u32| over.min() + over.length() * f64::from(i) / k;
    let inside = |u: f64| u > c.domain().min() && u < c.domain().max();
    // The curve from the interval's start; then each part split off its front.
    let mut rest = if inside(over.min()) {
        c.split(over.min()).ok()?.1
    } else {
        c.clone()
    };
    let mut out = Vec::new();
    for i in 1..=pieces {
        let u = if i == pieces { over.max() } else { at(i) };
        if u > rest.domain().min() && u < rest.domain().max() {
            let (part, after) = rest.split(u).ok()?;
            out.extend(part.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)));
            rest = after;
        } else if i == pieces {
            out.extend(rest.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)));
        }
    }
    Some(out)
}

/// The part of its net `s` a face is on, and how far from the net over it the face goes where it
/// runs on past an open end: [`Face::net_cover_past`] in millimetres, by the control points' box. Every
/// hull of the net over the part, whole or in pieces, holds the face with that much round it.
pub(crate) fn net_cover(
    face: Face<'_>,
    s: &scx_nurbs_surface::NurbsSurface<3>,
) -> Option<(scx_num::extent2d::Extent2d, f64)> {
    net_part(s, face.net_cover_past()?)
}

/// [`net_cover`] of a face whose [`Face::net_cover_past`] is read already.
pub(crate) fn net_part(
    s: &scx_nurbs_surface::NurbsSurface<3>,
    (uv, past): (scx_num::extent2d::Extent2d, f64),
) -> Option<(scx_num::extent2d::Extent2d, f64)> {
    if past == 0.0 {
        return Some((uv, 0.0));
    }
    let hull = scx_num::extent3d::Extent3d::hull(net_hull(s, uv, 1)?)?;
    Some((uv, past * (hull.max() - hull.min()).length()))
}

/// The control points of `s` over the box `uv`, all of it, cut into `pieces` by `pieces` boxes, or
/// `None` when a piece cannot be cut out.
pub(crate) fn net_hull(
    s: &scx_nurbs_surface::NurbsSurface<3>,
    uv: scx_num::extent2d::Extent2d,
    pieces: u32,
) -> Option<Vec<Point3>> {
    let k = f64::from(pieces);
    // The box's own two sides at the ends: `a + (b - a)` can fall short of `b`, and over a short
    // last span that is a good part of the zone.
    let at = |a: f64, b: f64, i: u32| match i {
        0 => a,
        i if i == pieces => b,
        i => a + (b - a) * f64::from(i) / k,
    };
    let (u0, u1, v0, v1) = (uv.x_min(), uv.x_max(), uv.y_min(), uv.y_max());
    let mut out = Vec::new();
    for i in 0..pieces {
        for j in 0..pieces {
            let b = scx_num::extent2d::Extent2d::from_bounds(
                at(u0, u1, i),
                at(v0, v1, j),
                at(u0, u1, i + 1),
                at(v0, v1, j + 1),
            )?;
            let piece = s.restrict(&b).ok()?;
            out.extend(
                piece
                    .points()
                    .points()
                    .iter()
                    .map(|&[x, y, z]| Point3::new(x, y, z)),
            );
        }
    }
    Some(out)
}

/// The inward shell of `body` by the wall `thickness` with `opened` open, its thin pins
/// ([`thin_pins`]) left solid (module docs): the body less the offset of the body without
/// them. `None` when there is no such pin, or a step refuses (the caller's refusal stands);
/// a stop or an exhausted budget is returned. Where what is left has a thread whose turns run
/// into each other its cavity is chosen up front ([`crate::features::cavity_in_bands`], its reading
/// out of `look`), and from there on whatever a step refuses is the shell's refusal.
///
/// `chosen` is such a thread's pocket, read with the pins still on: then `None` says that there is
/// no pin, and nothing else. A pin whose deletion refuses is the shell's refusal, and what is left
/// without that thread to be taken off in bands is refused by its name
/// ([`crate::features::BandedPocket::lost`]).
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from any step; any error of a step
/// after such a choice, or with `chosen`.
pub(crate) fn shell_without_pins(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    thickness: Length,
    chosen: Option<&BandedPocket>,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let mut pins = thin_pins(body, opened, thickness, look, cx)?;
    if pins.is_empty() {
        return Ok(None);
    }
    // The domes whose inset balls are voids of their own come off with the pins and their
    // balls are cut back in after (the pin's #26445, `steps` and `taking_off`): the offset of
    // the body without the pins is built face by face and refuses the ball as a change of
    // topology, where the shell's direct route builds it.
    let domes = if opened.is_empty() {
        let work = &mut CapWork {
            budget: &mut *look,
            stop: cx.stop,
        };
        pay_domes(body, work)?;
        dome_voids(body, thickness)
    } else {
        Vec::new()
    };
    pins.extend(domes.iter().map(|d| d.0));
    pins.sort_unstable();
    pins.dedup();
    let kept = |e: OffsetError| match e {
        OffsetError::Stopped => Err(e),
        e if e.out_of_work() => Err(OffsetError::of_spent(e.kind()).unwrap_or(e)),
        _ => Ok(None),
    };
    let base = match scx_local::delete_picks_alone(body, &pins, cx) {
        Ok(d) => d,
        Err(e) => {
            return match OffsetError::of_spent(e.kind()) {
                Some(spent) => Err(spent),
                None if chosen.is_some() => Err(OffsetError::Local(e)),
                None => Ok(None),
            };
        }
    };
    // What is left is hollowed as a body of its own: bores whose grown interiors are proved to
    // overlap take the feature split, chosen from the body (row `PF7690`, `crate::features`).
    let banded = crate::features::cavity_in_bands(&base.body, opened, thickness, look, cx)
        .map_err(|e| crate::shell::wall(e, thickness, body))?;
    if let (None, Some(pocket)) = (&banded, chosen) {
        return Err(pocket.lost());
    }
    let in_bands = banded.is_some();
    let kept = |e: OffsetError| if in_bands { Err(e) } else { kept(e) };
    let other = if let Some(other) = banded {
        other
    } else if let Some(cross) =
        crate::features::CrossHoles::of(&base.body, opened, thickness.mm(), look, cx)?
    {
        match cross.cavity(&base.body, opened, thickness, look, cx) {
            Ok(other) => other,
            Err(e) => return kept(e),
        }
    } else if crate::features::bores_meet(&base.body, opened, thickness.mm(), look, cx)? {
        match crate::features::cavity(&base.body, opened, thickness, Join::Extend, look, cx) {
            Ok(Some(o)) => o,
            Ok(None) => return Ok(None),
            Err(e) => return kept(e),
        }
    } else {
        let asks: Vec<(FaceId, Length)> = base
            .body
            .faces()
            .map(Face::id)
            .filter(|f| !opened.contains(f))
            .map(|f| (f, thickness))
            .collect();
        let other = match offset_body_by(&base.body, &asks, Join::Extend, cx) {
            Ok(o) => o,
            Err(e) => return kept(e),
        };
        // The kept source's cone apexes take the ball about them, as on the shell's direct
        // route (the pin's extended offset caps every apex: `crate::apex`). The route is the
        // shell's once its offset is made, so a cap refused is the shell's refusal, not a route
        // missed.
        crate::apex::capped(&base.body, &asks, Join::Extend, other, cx)
            .map_err(|e| crate::shell::wall(e, thickness, body))?
    };
    let mut done = match by_boolean(outer, &other, thickness.mm(), base.report.kind(), cx) {
        Ok(done) => done,
        Err(e) => return kept(e),
    };
    for (dome, frame, radius) in domes {
        // O(1) per dome: one sphere and one Boolean, as the pin.
        let ball = match scx_make::sphere(&frame, Length::from_mm(radius), cx) {
            Ok(ball) => ball,
            Err(e) => match OffsetError::of_spent(e.kind()) {
                Some(spent) => return Err(spent),
                None if in_bands => return Err(crate::direct::feature::construction(&e)),
                None => return Ok(None),
            },
        };
        let cut = match solid_boolean(&done.body, &ball.body, BooleanOp::Subtract, cx) {
            Ok(cut) => cut,
            Err(e) => match OffsetError::of_spent(e.kind()) {
                Some(spent) => return Err(spent),
                None => return kept(OffsetError::Boolean(e)),
            },
        };
        // The ball's faces are the dome's inset; its edges and vertices are new.
        let own = operands_as(cut.changes, |x| match x {
            Entity::Face(_) => vec![Origin::Offset(Entity::Face(dome))],
            _ => vec![Origin::Free],
        });
        let changes = done.changes.then(own, &cut.body, |o| o);
        done = Done::new(cut.body, changes, done.report.then(cut.report.kind()));
    }
    Ok(Some(done))
}

/// A dome's inset ball for an inward shell with no face open (the pin's `DomeInset`).
enum DomeInset {
    /// It touches the inset of a plane the dome stands on at this point.
    Touches(Point3),
    /// It misses every inset: a void of its own, its frame (the sphere's) and radius.
    Void(Frame, f64),
}

/// Pays for [`dome_voids`]: a look at every face, and where one is a sphere the box of every face, and
/// for each sphere every face again.
fn pay_domes(body: &Brep, work: &mut CapWork<'_>) -> Result<(), OffsetError> {
    let mut balls = 0;
    for f in body.faces() {
        pay(work, 1)?;
        balls += usize::from(matches!(f.surface(), Surface::Sphere(_)));
    }
    if balls == 0 {
        return Ok(());
    }
    for f in body.faces() {
        pay_for(f, work)?;
        region_for(f, work)?;
        pay(work, count(balls))?;
    }
    Ok(())
}

/// The domes of `body` whose inset balls for the wall `t < 0` are voids of their own: each
/// face, its sphere's frame and the ball's radius.
fn dome_voids(body: &Brep, t: Length) -> Vec<(FaceId, Frame, f64)> {
    body.faces()
        .filter_map(|face| match dome_inset(body, face, -t.mm())? {
            DomeInset::Void(frame, r) => Some((face.id(), frame, r)),
            DomeInset::Touches(_) => None,
        })
        .collect()
}

/// The first dome of `body` whose inset ball, for an inward shell by `t < 0` with no face open,
/// touches the inset of a plane it stands on at one point: the face and that point (the pin's
/// `dome_void` and `domes`, `thin_features.rs`, solidcraft#22788; the shell refuses it by name,
/// [`OffsetError::VoidsTouch`], before any offset). `None` where there is none.
///
/// A dome is a sphere face holding its material inside ([`holds_inside`]), radius `r > |t|`,
/// standing only on planes (every face across its edges). Its inset ball, radius `r - |t|`
/// about the centre, against each plane's inset (the plane `|t|` inside along its outward
/// normal): the centre's distance `s` from it decides, exactly from the definitions, within the
/// body's crossing resolution. Below `r - |t|` the ball crosses the inset and runs into the main
/// cavity (no decision here, as the pin); at it, it touches. A ball that misses every inset is
/// a void of its own, which the shell's offset builds as such (the pin takes the dome off and
/// cuts the ball back in; scx's offset of the sphere face is that ball already).
///
/// The touch is the cavity's only where nothing else comes into the ball: each plane the dome
/// stands on meets the sphere only along the dome's rim, outside its footprint, so every point
/// of it is at least `r` from the centre; every other face is shown at least `r` from it by its
/// box or, where the box comes nearer, by the certified floor of its surface's distance over its
/// uv box (the pin's `face_distance_lower_bound`, [`scx_surface::Surface::distance_floor`]). A
/// face neither proves declines the decision, and the shell goes on as before.
pub(crate) fn voids_touch(body: &Brep, t: Length) -> Option<(FaceId, Point3)> {
    body.faces()
        .find_map(|face| match dome_inset(body, face, -t.mm())? {
            DomeInset::Touches(at) => Some((face.id(), at)),
            DomeInset::Void(..) => None,
        })
}

/// The inset ball of `face` for the wall `wall > 0` ([`voids_touch`]'s dome, the pin's
/// `dome_void`): `None` where `face` is no dome, its ball crosses a plane's inset, or another
/// face is not proved clear of the ball.
fn dome_inset(body: &Brep, face: Face<'_>, wall: f64) -> Option<DomeInset> {
    if wall.is_nan() || wall <= 0.0 {
        return None;
    }
    let tol = body.resolution().xsect().mm();
    let Surface::Sphere(s) = face.surface() else {
        return None;
    };
    if !holds_inside(face, s) {
        return None;
    }
    let r = s.radius().mm();
    let inner = r - wall;
    if inner.is_nan() || inner <= 0.0 {
        return None;
    }
    let centre = s.frame().origin();
    let mut feet: BTreeSet<FaceId> = BTreeSet::new();
    let mut touch = None;
    for u in face.uses() {
        for g in u.edge().fins().map(|x| x.face) {
            if g == face.id() || !feet.insert(g) {
                continue;
            }
            let (o, n) = outward_plane(body.face(g)?)?;
            // The inset plane lies `wall` inside along -n: the centre's distance from it.
            let d = n.dot(centre - o) + wall;
            if d.abs() < inner - tol {
                return None;
            }
            if d.abs() <= inner + tol {
                touch = Some(centre - n * (inner * d.signum()));
            }
        }
    }
    if feet.is_empty() {
        return None;
    }
    let point = scx_num::extent3d::Extent3d::from_point(centre)?;
    // Two certificates, either proves: the face's box (cheap), else the certified floor of its
    // surface's distance over its uv box (the pin's `face_distance_lower_bound`).
    let clear = body
        .faces()
        .filter(|g| g.id() != face.id() && !feet.contains(&g.id()))
        .all(|g| {
            g.bounding_box()
                .is_some_and(|b| b.min_distance(&point) >= r)
                || g.surface()
                    .distance_floor(centre, g.uv_box().as_ref(), r)
                    .is_some_and(|d| d >= r)
        });
    if !clear {
        return None;
    }
    Some(match touch {
        Some(at) => DomeInset::Touches(at),
        None => DomeInset::Void(*s.frame(), inner),
    })
}

/// Whether the sphere face `face` (on `s`) holds its material inside the sphere: its solid
/// side is the one the sphere's normal points away from, where that normal points out of
/// the centre, or the other way round.
pub(crate) fn holds_inside(face: Face<'_>, s: &scx_surface::Sphere) -> bool {
    let uv = scx_num::vector2d::Point2::new(0.0, 0.5);
    let out = s.normal(uv).as_vec().dot(s.point(uv) - s.frame().origin()) > 0.0;
    let solid = |side| face.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => out,
        (true, false) => !out,
        _ => false,
    }
}

/// A face's plane with its unit normal pointing away from the material, or `None` for a
/// face not on a plane or with material on neither or both sides.
pub(crate) fn outward_plane(face: Face<'_>) -> Option<(Point3, Vec3)> {
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let solid = |side| face.shell(side).region().is_solid();
    let z = pl.frame().z().as_vec();
    let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => z,
        (true, false) => -z,
        _ => return None,
    };
    Some((pl.frame().origin(), n))
}

/// How far apart two stored unit axes may turn and still count as parallel for
/// [`crossing_bosses`]: the rounding of a unit vector's components (the pin's
/// `AXIS_PARALLEL`).
const AXIS_PARALLEL: f64 = 1e-12;

/// The pin's tangent sector for [`crossing_bosses`]'s edge, half a degree (`TANGENT_DEG`).
const BOSS_TANGENT: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// The narrowest pair of crossing bosses of `body` whose insets by the wall `wall > 0` miss
/// each other: the first boss's face and the wall every thinner one of which keeps them
/// crossing, `(r_a + r_b - d) / 2` (the pin's `crossing_bosses`, `thin_features.rs`,
/// solidcraft#18284; at that wall itself they only touch, so it is refused too:
/// [`OffsetError::BossInsetsPart`]). `None` where there is none.
///
/// Two bosses qualify where their side faces, each on a cylinder with its material inside
/// ([`boss_cylinder`]), share an edge that is reflex (proved concave, `scx_bodyq`'s
/// [`convex_mid`](scx_bodyq::convex_mid) at the pin's half-degree tangent sector), their axes
/// are parallel ([`AXIS_PARALLEL`]) and `d` apart, and the cylinders cross
/// (`|r_a - r_b| < d < r_a + r_b`). The edge is a line where the two sides cross, and its
/// offset is where the inset cylinders, of radii `r_a - wall` and `r_b - wall` on the same
/// axes, meet. With `(r_a - wall) + (r_b - wall) <= d` (within the body's crossing resolution,
/// as [`voids_touch`] reads a touch) they miss each other or touch along one line only: the
/// edge has no offset to mate and the hollow it should give changes topology there (the void
/// splits under the bosses' shared top). Insets that cross by more are left to the offset; so
/// is a pair with an inset of no radius, which is the inset's collapse.
///
/// Read only after a closed inward shell has been refused ([`crate::shell`]): it names the
/// cause of a refusal and never refuses a shell that builds. An edge whose convexity is not
/// proved counts as no such pair, as the pin's failed query does.
pub(crate) fn crossing_bosses(body: &Brep, wall: f64) -> Option<(FaceId, Length)> {
    if !(wall.is_finite() && wall > 0.0) {
        return None;
    }
    let bosses: Vec<(FaceId, (Point3, Vec3, f64))> = body
        .faces()
        .filter_map(|f| Some((f.id(), boss_cylinder(f)?)))
        .collect();
    if bosses.len() < 2 {
        return None;
    }
    let tol = body.resolution().xsect().mm();
    let mut found: Option<(FaceId, f64)> = None;
    for &(fa, (oa, za, ra)) in &bosses {
        let face = body.face(fa)?;
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        for u in face.uses() {
            let e = u.edge();
            if !seen.insert(e.id()) {
                continue;
            }
            let fins: Vec<FaceId> = e.fins().map(|x| x.face).collect();
            let [x, y] = fins.as_slice() else {
                continue;
            };
            let fb = if *x == fa { *y } else { *x };
            // Each pair once, from its first face.
            if fb <= fa {
                continue;
            }
            let Some(&(_, (ob, zb, rb))) = bosses.iter().find(|(g, _)| *g == fb) else {
                continue;
            };
            if za.cross(zb).length() > AXIS_PARALLEL {
                continue;
            }
            let apart = ob - oa;
            let d = (apart - za * za.dot(apart)).length();
            let (ia, ib) = (ra - wall, rb - wall);
            let cross = d > (ra - rb).abs() && d < ra + rb;
            // Insets that cross by no more than the resolution only touch.
            if !(cross && ia > 0.0 && ib > 0.0) || ia + ib > d + tol {
                continue;
            }
            if !matches!(
                scx_bodyq::convex_mid(body, e.id(), BOSS_TANGENT),
                Ok(scx_bodyq::Convexity::Concave)
            ) {
                continue;
            }
            let largest = (ra + rb - d) / 2.0;
            match found {
                Some((_, l)) if l <= largest => {}
                _ => found = Some((fa, largest)),
            }
        }
    }
    found.map(|(f, l)| (f, Length::from_mm(l)))
}

/// The cylinder of a boss's side face: its axis's origin and unit direction and its radius,
/// where `face` is on a cylinder and holds its material inside it (its normal away from the
/// material points away from the axis; the pin's `boss_cylinder`). `None` otherwise.
fn boss_cylinder(face: Face<'_>) -> Option<(Point3, Vec3, f64)> {
    let Surface::Cylinder(c) = face.surface() else {
        return None;
    };
    let (origin, axis, radius) = (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
    if !(radius.is_finite() && radius > 0.0) {
        return None;
    }
    let uv = scx_num::vector2d::Point2::new(0.0, 0.0);
    let at = c.point(uv);
    let from_axis = at - origin;
    let radial = from_axis - axis * axis.dot(from_axis);
    let out = c.normal(uv).as_vec().dot(radial) > 0.0;
    let solid = |side| face.shell(side).region().is_solid();
    let holds = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => out,
        (true, false) => !out,
        _ => false,
    };
    holds.then_some((origin, axis, radius))
}
