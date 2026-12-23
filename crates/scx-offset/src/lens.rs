// Written for solidcorex. Apache-2.0.
//! An empty lens (the pin's `offset_executive/empty_lens.rs`, research 88 "offset port slice
//! 14 as built"): a face of two edges whose offset shrinks to nothing, its two neighbours
//! meeting each other directly where it was.
//!
//! **The lens.** A plane face `P` of one loop of two runs of edges, each run between `P` and
//! a neighbour (`N1`, `N2`, two faces), every edge convex along its whole length, whose two
//! corners are where only `P`, `N1` and `N2` meet and any vertex inside a run where only `P`
//! and that run's face meet (on its own seam: research 88 "offset port slice 17 as built"):
//! the cut a plane takes off the rim between two faces (a flat across a cylinder's top
//! edge). The planar winding route drops a lens of planes.
//!
//! **The strip** (research 88 "offset port slice 15 as built"). A plane face `P` of one loop
//! of four edges to four distinct faces, every edge convex: a chamfer across an edge between
//! `N1` and `N2`, its ends on the faces at the edge's ends. Moved in, its offset shrinks to the
//! line `N1' ∩ N2'` and past it to nothing, as a lens's does.
//!
//! **The event.** Moved in, the lens's offset `P'` can shrink to nothing: the offsets of `N1`
//! and `N2` no longer reach `P'`, and the edges `N1 ∩ N2` at the lens's two vertices run on
//! into each other. Its trim then has no corners, and the face-by-face offset would refuse it
//! as a change of topology.
//!
//! **The route, decided up front** ([`empty`]). The face's offset is empty when the moved
//! neighbours' meet `C' = N1' ∩ N2'` lies wholly on `P'`'s inner side, within the resolution
//! (a face moved to a line or a point goes too: the pin's `empty::collapsed`), while the meet
//! before the move lies beyond `P` (the face cuts it off: neighbours that part towards `P` do
//! not qualify). It is decided in closed form:
//! - a lens on a plane and a cylinder or cone across its axis, or a sphere (research 88
//!   "offset port slice 16 as built"): `C'` is a circle in the moved plane, its greatest
//!   height along `P`'s outward normal `n` `n·c + r' |n - (n·m)m|` ([`meet_top`]); for a
//!   cylinder of radius 10 and height 20 cut by `z - x = 29`, all moved in by `d`, empty where
//!   `d >= 1/(2 - √2)`;
//! - a lens on a cylinder or cone and a plane at a slant to its axis (a mitre, research 88
//!   "offset port slices 19 and 20 as built"): `C'` is an ellipse, its greatest height in
//!   closed form ([`section_top`]), for a cylinder `n·c + r' |n - m (n·z)/(m·z)|` for the
//!   axis `z`;
//! - a strip whose opposite neighbours `N1`, `N2` are planes meeting in a line square to `n`:
//!   its height is constant, from a point of the line ([`line_top`]).
//!
//! **A lens on a sphere or a cylinder** (research 88 "offset-exec2 slice 1 as built"), its
//! material inside: the same event, with "below the moved plane" read as "within the moved
//! radius of the centre or axis" ([`round_lens`]). The meet must be a circle (a plane and a
//! cylinder or cone across its axis, or a sphere), whose greatest distance from a centre, or
//! from an axis along or square to its normal, is closed form ([`Ring::far`]); for a cylinder
//! of radius 10 and height 20 whose top rim is cut by the cylinder of radius 100 about the
//! axis along `y` through `(56.2, 0, -56.2)`, all moved in by `d`, empty from `d ≈ 2.341`.
//!
//! **A lens on a sphere, a cylinder or a cone with its material outside** (a notch the round
//! solid cuts in its neighbours' rim, its edges still convex: research 88 "offset-exec4 slice
//! 1 as built"): moved in, the round solid grows and the meet moves away from it, so the lens
//! goes once the moved meet keeps out of the grown solid ([`hollow_lens`], [`Ring::near`]);
//! for a cylinder of radius 10 and height 20 less the cone of radius `10.5 + z/2` about the
//! vertical through `(-30, 0)`, from `d ≈ 1.309`. A cylinder's axis may also cross the
//! circle's square ([`Ring::near_across`], ledger-offset-34): for the same cylinder less the
//! cylinder of radius 4 along `y` through `(-12, 0, 22)`, from `d = (4 - 2√2)/(√2 - 1) ≈ 2.828`.
//! A cone's axis not along the circle's, or a cylinder's at a slant to it, has no closed form;
//! its least level is bounded by a certified search over the circle's angle ([`keeps_level`],
//! ledger-offset-34 slices 2 and 3). Where the neighbours are a plane at a slant to a cylinder's
//! or cone's axis their meet is an ellipse, not a circle ([`meet_oval`], [`section_oval`]: on
//! a cone, off the axis), and the same search reads it for a sphere, cylinder or cone lens
//! (ledger-offset-37 slices 1 and 3): for the cylinder of radius 10 cut by the plane through
//! `(0, 0, 20)` tilted 20° about `y`, less the cylinder of radius 4 along `y` through
//! `(-13, 0, 24)`, the lens goes between `d = 2` and `2.5`; on the frustum of radius
//! `10 - z/20` instead, with the cylinder through `(-12, 0, 23)`, between `2.5` and `3`.
//!
//! **A lens on a NURBS face** (research 88 "offset-exec5 slice 1 as built"), its neighbours'
//! meet a circle: there is no closed form, so the moved meet is shown to keep the lens's own
//! move from the surface over the face's parameter box by a certified lower bound, interval
//! enclosures of the surface halved down to the resolution ([`spline_lens`], [`keeps_off`]);
//! for the cylinder of radius 10 and height 20 less a degree-2 loft through circles about the
//! vertical through `(-30, 0)` (radius 11 at `z = -1`, 15 at 11, 23 at 23), from about
//! `d ≈ 0.98` (the moved rim keeps about 0.0088 more than `d` at `d = 1`). Where the
//! neighbours are a plane at a slant to a cylinder's or cone's axis their meet is an ellipse
//! ([`meet_oval`]), read the same way by a lower bound exact at its nearest point
//! ([`Oval::below`], ledger-offset-42).
//!
//! A face the asked planes close as they pass it, by the pin's offset of faces' reading
//! ([`crate::passes::closes`]: a chamfer beside a block's top lowered past it), is no lens
//! here: the passes squeeze it out with every face closing beside it, where deleting it alone
//! would leave its mitres against chamfers still there. Convexity is read last, on a face that
//! passes. Other faces take the face-by-face offset,
//! as before. Several empty faces go one at a time: the rest, offset, is read again (research
//! 88 "offset port slice 18 as built": two lenses on one rim).
//!
//! **What is built.** An empty face is deleted ([`scx_local::delete_faces`]: a lens's `N1`
//! and `N2` meet along their own rim, a chamfer's close to the sharp edge) and what is left is
//! offset. Near the lens the body is the one
//! without it cut by `P`'s side, every edge there convex, so its sharp offset is the other's
//! offset cut by `P'`'s side; that cut takes nothing when the whole offset lies on `P'`'s
//! inner side, which is checked ([`Lens::inside`]: every face's extent along `n`, planes,
//! cylinders and cones by their edges, a sphere by its ball, a NURBS face by its net, at most
//! `P'`'s height; for a round lens every face's distance from the centre or axis, read the
//! same way, at most the moved radius; for one with its material outside every face's extent
//! along the normal of the grown solid's tangent plane at the meet's nearest point at least
//! the plane's level, [`About::tangent`]; for a NURBS lens every face's box at least the
//! lens's move from the surface by the same bound, and one vertex of each shell in the body's
//! material, [`spline_clear`]). A deletion refused, or an offset not shown inside, is
//! [`OffsetUnsupported::TopologyChanges`] naming the lens.
//!
//! The pin decides the event from its edges' trims (neither curve reaches the third offset at
//! either vertex) and mates the neighbours' offsets across the lens; here the neighbours are
//! mated before the offset, the event decided from the closed-form meet and proved on the
//! result. The pin's `empty::collapsed` removes, after the offset, a plane face whose straight
//! edges' hull is a line within the tolerance; here such a face is a strip or a lens that the
//! up-front test takes. Not built: a lens on a torus, or beside one (the pin refuses those
//! past their event too: ledger-offset-28 slice 2, ledger-offset-42 slice 1); a lens on a
//! NURBS face whose neighbours meet in neither a circle nor a plane's ellipse; a round lens
//! whose meet is neither a circle nor a plane's ellipse on a cylinder or cone; a strip on a
//! curved face; a concave lens (a notch's ceiling: the shell builds the pin's slotted frustum
//! by its own route); other neighbour pairs; and a collapsed face of other shapes.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, ConvexAlong, PointClass, classify_point_under, convex_along};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeShape, Face, FaceId, FaceSide, UvSide};
use scx_curve::Curve;
use scx_local::{Deleted, LocalError};
use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Alignment, Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

use crate::consumed::extent;
use crate::error::{OffsetError, OffsetUnsupported};
use crate::thin::{net_hull, outward_plane};

mod twin;

use twin::Twin;

/// `face`'s two neighbours where it is a lens (module docs; its convexity is read by
/// [`convex`]).
fn lens_of(face: Face<'_>) -> Option<[FaceId; 2]> {
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let edges: Vec<_> = lp.uses().map(scx_brep::Use::edge).collect();
    let other = |e: &scx_brep::Edge<'_>| {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        match fins.as_slice() {
            [x, y] if *x == face.id() && *y != face.id() => Some(*y),
            [x, y] if *y == face.id() && *x != face.id() => Some(*x),
            _ => None,
        }
    };
    let by: Vec<FaceId> = edges.iter().map(other).collect::<Option<_>>()?;
    let ids: BTreeSet<_> = edges.iter().map(|e| e.id()).collect();
    // Two runs of edges, one on each neighbour, in turn round the loop.
    let turns = (0..by.len())
        .filter(|&i| by.get(i) != by.get((i + 1) % by.len()))
        .count();
    let pair: Vec<FaceId> = by
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let [n1, n2] = pair[..] else {
        return None;
    };
    if ids.len() != edges.len() || turns != 2 {
        return None;
    }
    // Its two corners are where only the three faces meet; a vertex inside a run is where only
    // the lens and that run's face meet (on that face's own seam).
    let three = BTreeSet::from([face.id(), n1, n2]);
    let mut seen = BTreeSet::new();
    let mut corners = 0;
    for v in edges.iter().flat_map(|e| [e.start(), e.end()]) {
        if !seen.insert(v.id()) {
            continue;
        }
        let at: BTreeSet<FaceId> = v.edges().flat_map(|e| e.fins().map(|f| f.face)).collect();
        if at == three {
            corners += 1;
        } else if at.len() != 2 || !at.contains(&face.id()) {
            return None;
        }
    }
    (corners == 2).then_some([n1, n2])
}

/// The distance `face` is asked to move by, zero where it is not asked.
fn asked(asks: &[(FaceId, Length)], face: FaceId) -> f64 {
    asks.iter()
        .find(|&&(f, _)| f == face)
        .map_or(0.0, |&(_, d)| d.mm())
}

/// `1` where `face`'s natural normal points out of its material, `-1` where it points in.
fn out_sign(face: Face<'_>) -> f64 {
    if face.shell(FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    }
}

/// The greatest height along `n` of the moved neighbours' meet `C' = N1' ∩ N2'` near the
/// lens, in closed form; `None` for other pairs, or where the moved surface shrinks past
/// its axis or centre or misses the moved plane (normal `m`):
/// - a cylinder or cone and any plane not along its axis: `C'` is an ellipse, its greatest
///   height the larger root of a quadratic ([`section_top`]; research 88 "offset port slices
///   19 and 20 as built"); across the axis the circle's `n·c + r' |n - (n·m)m|`, `c` on the
///   axis and `r'` the radius at that height. A cone's radii are read at two of its points
///   and its move is over `cos α` (`√(1 + k²)` for the slope `k`);
/// - a sphere and any plane: a circle about the centre's foot `c` on the plane,
///   `r' = √(R'² - e²)` for the moved radius `R'` and the centre's distance `e` from the
///   plane.
fn meet_top(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)], n: Vec3) -> Option<f64> {
    let Moved { m, level, round } = moved(body, pair, asks)?;
    let tol = body.resolution().xsect().mm();
    match round {
        Round::Axial { o, z, a, k } => section_top(n, m, level, (o, z), (a, k), tol),
        Round::Ball { o, big } => {
            let e = level - m.dot(o.to_vec());
            let r2 = big * big - e * e;
            if r2 <= 0.0 {
                return None;
            }
            let r = r2.sqrt();
            if r <= tol {
                return None;
            }
            // A circle about the centre's foot `c`: `n·c + r |n - (n·m)m|`.
            Some(n.dot(o.to_vec()) + n.dot(m) * e + r * (n - m * n.dot(m)).length())
        }
    }
}

/// A lens's plane and round neighbours moved by `asks` ([`moved`]).
struct Moved {
    /// The plane's outward normal.
    m: Vec3,
    /// The moved plane's level along `m`.
    level: f64,
    /// The moved round neighbour.
    round: Round,
}

/// A round neighbour moved.
#[derive(Clone, Copy, Debug)]
enum Round {
    /// A cylinder (`k = 0`) or cone about the axis `z` through `o`, of radius `a + k w` at
    /// height `w` along it.
    Axial { o: Point3, z: Vec3, a: f64, k: f64 },
    /// A sphere about `o` of radius `big`.
    Ball { o: Point3, big: f64 },
}

/// The pair's plane and round neighbour moved by `asks` (see [`meet_top`]); `None` for other
/// pairs, a cylinder along the plane, or a sphere moved to its centre.
fn moved(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)]) -> Option<Moved> {
    let faces = pair.map(|f| body.face(f));
    let [Some(x), Some(y)] = faces else {
        return None;
    };
    let (round, plane) = match (x.surface(), y.surface()) {
        (_, Surface::Plane(_)) => (x, y),
        (Surface::Plane(_), _) => (y, x),
        _ => return None,
    };
    let (o2, m) = outward_plane(plane)?;
    let level = m.dot(o2.to_vec()) + asked(asks, plane.id());
    if let Surface::Cylinder(c) = round.surface()
        && m.is_perpendicular_to(c.frame().z().as_vec(), EFF_ZERO_RAD)
    {
        return None;
    }
    let round = round_moved(body, round, asks)?;
    Some(Moved { m, level, round })
}

/// The cylinder, cone or sphere `round` moved by `asks`; `None` for other surfaces or a
/// sphere moved to its centre.
fn round_moved(body: &Brep, round: Face<'_>, asks: &[(FaceId, Length)]) -> Option<Round> {
    let tol = body.resolution().xsect().mm();
    let moved = asked(asks, round.id());
    Some(match round.surface() {
        Surface::Cylinder(c) => {
            // The way out: the natural normal (away from the axis when forward) turned out
            // of the material.
            let r = c.radius().mm() + c.sense().sign() * out_sign(round) * moved;
            Round::Axial {
                o: c.frame().origin(),
                z: c.frame().z().as_vec(),
                a: r,
                k: 0.0,
            }
        }
        Surface::Cone(c) => {
            let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
            let read = |v: f64| {
                let p = c.point(Point2::new(0.0, v));
                let w = z.dot(p - o);
                let radial = (p - o) - z * w;
                (w, radial)
            };
            let ((w0, a0), (w1, a1)) = (read(0.0), read(1.0));
            let (rho0, rho1) = (a0.length(), a1.length());
            let k = (rho1 - rho0) / (w1 - w0);
            // The natural normal's side of the axis, at the wider of the two points.
            let (v, radial) = if rho0 >= rho1 { (0.0, a0) } else { (1.0, a1) };
            let natural = c.normal(Point2::new(0.0, v))?.as_vec();
            let away = natural.dot(radial).signum() * out_sign(round);
            let grow = away * moved * (1.0 + k * k).sqrt();
            Round::Axial {
                o,
                z,
                a: rho0 - k * w0 + grow,
                k,
            }
        }
        Surface::Sphere(sp) => {
            let big = sp.radius().mm() + sp.sense().sign() * out_sign(round) * moved;
            if big <= tol {
                return None;
            }
            Round::Ball {
                o: sp.frame().origin(),
                big,
            }
        }
        _ => return None,
    })
}

/// The moved neighbours' meet `C' = N1' ∩ N2'` where it is a circle (a cylinder or cone
/// across its axis, or a sphere, and a plane): its centre, the plane's normal and its radius,
/// above the resolution. `None` otherwise.
fn meet_circle(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)]) -> Option<Ring> {
    let Moved { m, level, round } = moved(body, pair, asks)?;
    let tol = body.resolution().xsect().mm();
    let (c, r) = match round {
        Round::Axial { o, z, a, k } => {
            if !m.is_parallel_to(z, EFF_ZERO_RAD) {
                return None;
            }
            let w = (level - m.dot(o.to_vec())) / m.dot(z);
            (o + z * w, a + k * w)
        }
        Round::Ball { o, big } => {
            let e = level - m.dot(o.to_vec());
            let r2 = big * big - e * e;
            if r2 <= 0.0 {
                return None;
            }
            (o + m * e, r2.sqrt())
        }
    };
    (r > tol).then_some(Ring { c, m, r })
}

/// The greatest height along `n` of the section of the round surface of radius `a + k w` at
/// height `w` along the axis `z` through `o` (a cylinder where `k = 0`) by the plane
/// `m·p = level`, where that section is an ellipse on the surface's own side of its axis, of
/// radius above `tol` all round; `None` otherwise.
///
/// For `u` square to `z`, the section's point over `u` lies at height
/// `w = (L - a (m·u)) / (m·z + k (m·u))` (`L = level - m·o`) and radius
/// `ρ = R / (m·z + k (m·u))` (`R = a (m·z) + k L`), and its height along `n` less `n·o` is
/// `(A + b·u) / (D + e·u)`, with `A = (n·z) L`, `b = R n⊥ - (n·z) a m⊥`, `D = m·z` and
/// `e = k m⊥` (`⊥` the part square to `z`). With `D > |e|` (taking the signs so that
/// `D > 0`) the section is an ellipse; `R > 0` puts it on the surface's side. A height `λ`
/// is reached where `A - λD + (b - λe)·u = 0` has a unit `u`, that is where
/// `(A - λD)² <= |b - λe|²`, a quadratic in `λ` opening up, so the greatest is its larger
/// root. Across the axis (`m⊥ = 0`) it is the circle's `n·c + ρ |n⊥|`; for a cylinder it is
/// `n·c + a |n - m (n·z)/(m·z)|`.
fn section_top(
    n: Vec3,
    m: Vec3,
    level: f64,
    (o, z): (Point3, Vec3),
    (a, k): (f64, f64),
    tol: f64,
) -> Option<f64> {
    let l = level - m.dot(o.to_vec());
    let (mz, nz) = (m.dot(z), n.dot(z));
    let (m_perp, n_perp) = (m - z * mz, n - z * nz);
    let s = mz.signum();
    let (big_a, b, d, e) = (
        s * nz * l,
        (n_perp * (a * mz + k * l) - m_perp * (nz * a)) * s,
        s * mz,
        m_perp * (k * s),
    );
    let r = s * (a * mz + k * l);
    let reach = e.length();
    // The least radius, where the denominator is greatest.
    if d <= reach || r / (d + reach) <= tol {
        return None;
    }
    let q = d * d - reach * reach;
    let p = big_a * d - b.dot(e);
    let c = big_a * big_a - b.dot(b);
    let disc = p * p - q * c;
    if disc < 0.0 {
        return None;
    }
    Some(n.dot(o.to_vec()) + (p + disc.sqrt()) / q)
}

/// `face`'s two pairs of opposite neighbours where it is a strip (module docs; its convexity
/// is read by [`convex`]).
fn strip_of(face: Face<'_>) -> Option<[[FaceId; 2]; 2]> {
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let edges: Vec<_> = lp.uses().map(scx_brep::Use::edge).collect();
    let [a, b, c, d] = edges.as_slice() else {
        return None;
    };
    let other = |e: &scx_brep::Edge<'_>| {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        match fins.as_slice() {
            [x, y] if *x == face.id() && *y != face.id() => Some(*y),
            [x, y] if *y == face.id() && *x != face.id() => Some(*x),
            _ => None,
        }
    };
    let n = [other(a)?, other(b)?, other(c)?, other(d)?];
    if n.iter().collect::<BTreeSet<_>>().len() != 4 {
        return None;
    }
    Some([[n[0], n[2]], [n[1], n[3]]])
}

/// Whether every edge of `face` is convex along its whole length.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`] where the context's budget runs
/// out or its stop is set (PF1489); any other refusal of an edge's read is an edge that is not
/// shown convex.
fn convex(body: &Brep, face: Face<'_>, cx: &Cx<'_>) -> Result<bool, OffsetError> {
    let mut budget = cx.budget();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        match convex_along(body, u.edge().id(), EFF_ZERO_RAD, &mut budget, cx.stop) {
            Ok(ConvexAlong::Convex) => {}
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => return Ok(false),
        }
    }
    Ok(true)
}

/// The height along `n` of the moved planes' meet `N1' ∩ N2'`, a line along the strip;
/// `None` where the pair is not two planes meeting in a line square to `n`. With unit normals
/// `m1`, `m2` at levels `c1`, `c2` and `u = m1 × m2`, a point of the line is
/// `(c1 (m2 × u) + c2 (u × m1)) / |u|²`.
fn line_top(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)], n: Vec3) -> Option<f64> {
    let [Some(x), Some(y)] = pair.map(|f| body.face(f)) else {
        return None;
    };
    let (o1, m1) = outward_plane(x)?;
    let (o2, m2) = outward_plane(y)?;
    if m1.alignment(m2, EFF_ZERO_RAD) != Alignment::Neither {
        return None;
    }
    let u = m1.cross(m2);
    if !u.is_perpendicular_to(n, EFF_ZERO_RAD) {
        return None;
    }
    let c1 = m1.dot(o1.to_vec()) + asked(asks, x.id());
    let c2 = m2.dot(o2.to_vec()) + asked(asks, y.id());
    let q = (m2.cross(u) * c1 + u.cross(m1) * c2) * (1.0 / u.dot(u));
    Some(n.dot(q))
}

/// The body with its lens deleted, where `body` has a lens whose offset by `asks` is empty
/// (module docs): its moved neighbours' meet lies wholly below its moved plane, by
/// [`meet_top`], or within its moved sphere or cylinder, by [`round_lens`]. `None` where
/// there is no such lens.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the lens where its deletion is refused;
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
pub(crate) fn empty(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Lens>, OffsetError> {
    let tol = body.resolution().xsect().mm();
    let mut found = None;
    for f in body.faces() {
        // A face beside moved planes that closes as they pass it is the pin's offset of
        // faces' event: squeezed out on the way with every face that closes beside it
        // (`crate::passes`), never deleted alone here.
        // A plane with no empty lens or strip cannot be picked here. Check
        // that first, so a long side beside many moved faces needs no search
        // for closing events. Curved tests can spend budget or fail, so keep
        // the exclusion ahead of those.
        let closes = || crate::passes::closes(body, asks, f.id(), cx.stop);
        let side = match (outward_plane(f), f.surface()) {
            (Some((o, n)), _) => plane_lens(body, f, asks, (o, n), tol).filter(|_| !closes()),
            (None, _) if closes() => continue,
            (None, Surface::Nurbs(net)) => spline_lens(body, f, net, asks, tol, cx)?,
            (None, _) => round_lens(body, f, asks, tol, cx)?,
        };
        if let Some(side) = side
            && convex(body, f, cx)?
        {
            found = Some((f.id(), side));
            break;
        }
    }
    let Some((lens, side)) = found else {
        return Ok(None);
    };
    let cut = scx_local::delete_faces(body, &[lens], cx).map_err(|e| match e {
        LocalError::Refused(_) | LocalError::Unsupported(_) => refused(lens),
        LocalError::Stopped => OffsetError::Stopped,
        e => OffsetError::Local(e),
    })?;
    Ok(Some(Lens {
        cut,
        face: lens,
        side,
    }))
}

/// The side of the plane face `f` (point `o`, outward normal `n`) moved by `asks`, where `f`
/// is a lens or a strip whose offset is empty: its neighbours' meet cut off by the face, and
/// below the face's moved plane once moved (within the resolution: a face moved to a line
/// goes too, the pin's `empty::collapsed`).
fn plane_lens(
    body: &Brep,
    f: Face<'_>,
    asks: &[(FaceId, Length)],
    (o, n): (Point3, Vec3),
    tol: f64,
) -> Option<Side> {
    let level = n.dot(o.to_vec());
    let height = level + asked(asks, f.id());
    let gone = |before: Option<f64>, after: Option<f64>| {
        before.is_some_and(|t| t > level + tol) && after.is_some_and(|t| t <= height + tol)
    };
    let empty = if let Some(pair) = lens_of(f) {
        gone(meet_top(body, pair, &[], n), meet_top(body, pair, asks, n))
    } else if let Some(pairs) = strip_of(f) {
        pairs
            .into_iter()
            .any(|pair| gone(line_top(body, pair, &[], n), line_top(body, pair, asks, n)))
    } else {
        false
    };
    empty.then_some(Side::Plane { n, height })
}

/// The side of the lens `f` on a sphere, a cylinder or a cone with its material inside, moved
/// by `asks`, where its offset is empty: its neighbours' meet is a circle ([`meet_circle`])
/// reaching farther than the face's radius from its centre or axis, and within the moved
/// radius once moved (within the resolution), each read in closed form ([`Ring::far`]). A
/// cone's reach is its level `ρ - t tan α` (the distance from the axis less the radius's
/// growth along it: the radius at the frame's origin on the cone), and its offset by `δ` is
/// the level `r + δ √(1 + tan² α)`. `None` for other faces, and where the circle's reach is
/// only bounded.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`] (a lens read by [`keeps_level`]).
fn round_lens(
    body: &Brep,
    f: Face<'_>,
    asks: &[(FaceId, Length)],
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Option<Side>, OffsetError> {
    let Some((about, radius, away)) = round_of(f) else {
        return Ok(None);
    };
    // A cone's level moves by the offset over the cosine of its half-angle.
    let stretch = match about {
        About::Cone(_, _, k) => (1.0 + k * k).sqrt(),
        About::Point(_) | About::Line(..) => 1.0,
    };
    if away < 0.0 {
        return hollow_lens(body, f, asks, (about, radius, stretch), tol, cx);
    }
    if away <= 0.0 {
        return Ok(None);
    }
    Ok(full_lens(body, f, asks, (about, radius, stretch), tol))
}

/// `f`'s centre or axis, radius, and the sign of its outward normal's part away from them
/// (positive where the material is inside) for a sphere, a cylinder or a cone; `None` for
/// other faces.
fn round_of(f: Face<'_>) -> Option<(About, f64, f64)> {
    let (about, radius) = match f.surface() {
        Surface::Sphere(s) => (About::Point(s.frame().origin()), s.radius().mm()),
        Surface::Cylinder(c) => (
            About::Line(c.frame().origin(), c.frame().z().as_vec()),
            c.radius().mm(),
        ),
        Surface::Cone(c) => (
            About::Cone(c.frame().origin(), c.frame().z().as_vec(), c.slope()),
            c.radius().mm(),
        ),
        _ => return None,
    };
    // The outward normal points away from the centre or axis: the material is inside.
    let away = match f.surface() {
        Surface::Sphere(s) => s.sense().sign(),
        Surface::Cylinder(c) => c.sense().sign(),
        Surface::Cone(c) => c.sense().sign(),
        _ => return None,
    } * out_sign(f);
    Some((about, radius, away))
}

/// [`round_lens`] with its material inside (`about`, `radius` and `stretch` as for
/// [`hollow_lens`]).
fn full_lens(
    body: &Brep,
    f: Face<'_>,
    asks: &[(FaceId, Length)],
    (about, radius, stretch): (About, f64, f64),
    tol: f64,
) -> Option<Side> {
    let moved = radius + asked(asks, f.id()) * stretch;
    if moved <= tol {
        return None;
    }
    let pair = lens_of(f)?;
    let (before, true) = meet_circle(body, pair, &[])?.far(about) else {
        return None;
    };
    let (after, true) = meet_circle(body, pair, asks)?.far(about) else {
        return None;
    };
    (before > radius + tol && after <= moved + tol).then_some(Side::Round {
        about,
        radius: moved,
    })
}

/// The side of the concave lens `f` on a sphere, a cylinder or a cone with its material outside
/// (a notch the round solid cuts in its neighbours' rim: research 88 "offset-exec4 slice 1 as
/// built"), moved by `asks`, where its offset is empty. Moved in, the round solid grows (its
/// radius, or a cone's level, by `-δ` over the cosine of its half-angle) and the neighbours'
/// meet moves away from it: the lens goes once the moved meet lies wholly outside the grown
/// solid. So: the meet before the move dips into the round solid (its least distance from the
/// centre or axis, or a cone's least level, less than the face's radius) and once moved keeps
/// out of the grown one, each read in closed form ([`Ring::near`]), or for a cone whose axis
/// is not along the circle's, or a cylinder's at a slant to it, by a certified search ([`keeps_level`]: the meet's least level
/// before the move at a point of it, once moved by a lower bound). `about`, `radius` and
/// `stretch` are the face's centre or axis, radius and level per unit of offset. `None` for
/// other faces, and where the least distance is neither closed form nor searched.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`] (the search's budget).
fn hollow_lens(
    body: &Brep,
    f: Face<'_>,
    asks: &[(FaceId, Length)],
    (about, radius, stretch): (About, f64, f64),
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Option<Side>, OffsetError> {
    // The outward normal points to the centre or axis: an offset out (positive) shrinks it.
    let moved = radius - asked(asks, f.id()) * stretch;
    if moved <= tol {
        return Ok(None);
    }
    let Some(pair) = lens_of(f) else {
        return Ok(None);
    };
    // The meet before and after the move: a circle, read in closed form where one exists and
    // searched otherwise, or an ellipse (a plane at a slant to a cylinder), always searched.
    let read = |asks: &[(FaceId, Length)], floor: f64| -> Result<Kept, OffsetError> {
        let search = |oval: Option<Oval>| match oval {
            Some(oval) => keeps_level(oval, about, floor, tol, cx),
            None => Ok(Kept::Unknown),
        };
        if let Some(ring) = meet_circle(body, pair, asks) {
            return match about {
                About::Cone(_, w, _) if !w.is_parallel_to(ring.m, EFF_ZERO_RAD) => {
                    search(ring.oval(w))
                }
                About::Line(_, w)
                    if !w.is_parallel_to(ring.m, EFF_ZERO_RAD)
                        && !w.is_perpendicular_to(ring.m, EFF_ZERO_RAD) =>
                {
                    search(ring.oval(w))
                }
                _ => Ok(match ring.near(about) {
                    Some((d, u)) if d >= floor => Kept::Clear(u),
                    Some(_) => Kept::Below,
                    None => Kept::Unknown,
                }),
            };
        }
        search(meet_oval(body, pair, asks))
    };
    if read(&[], radius - tol)? != Kept::Below {
        return Ok(None);
    }
    let Kept::Clear(u) = read(asks, moved - tol)? else {
        return Ok(None);
    };
    let (n, level) = about.tangent(u, moved);
    Ok(Some(Side::Clear { n, level }))
}

/// What [`keeps_level`] (or a closed form) shows of a circle against a level.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kept {
    /// A point of the circle lies below the level.
    Below,
    /// Every point lies at or above it; the unit direction square to the axis from it towards
    /// the circle's lowest point met.
    Clear(Vec3),
    /// Neither shown within the resolution.
    Unknown,
}

/// Whether the level `ρ - k t` round the closed curve `oval` keeps at or above `floor` (`ρ`
/// the distance from the axis through `q` along the unit `w`, `t` the height along it; `k = 0`
/// for a cylinder; for a centre, the distance from it): [`Kept::Below`] at the first point found
/// below, [`Kept::Clear`] where a certified lower bound shows every point at or above, else
/// [`Kept::Unknown`]. It reads a cone lens whose axis is not along its rim's, or a cylinder lens
/// whose axis is at a slant to it (ledger-offset-34 slices 2 and 3), and any round lens whose
/// neighbours meet in an ellipse (ledger-offset-37 slice 1).
///
/// There is no closed form: the level's turning points round a circle are the roots of a
/// quartic in `cos θ` (for a cone square to the circle, `(a sin θ)² = k² (a² + b²) cos² θ`
/// with `a = v·e + r cos θ`, `b = v·m`; at a slant, or round an ellipse, a trigonometric
/// polynomial of higher degree), and a root missed or misplaced would decide the lens wrongly.
/// So the curve's angle is halved, branch and bound: the level is Lipschitz in space with
/// constant `√(1 + k²)` (its gradient is the unit direction away from the axis plus `-k w`,
/// square to it; 1 for a centre), and an arc of angle `Δ` of `c + a cos θ + b sin θ` lies within
/// `max(|a|, |b|) Δ / 2` of its middle point along the curve (its speed is at most the longer
/// semi-axis), so over the arc the level is at least its value there less
/// `√(1 + k²) max(|a|, |b|) Δ / 2`. An arc whose bound reaches `floor` is done; one whose bound
/// would fall within `tol / 2` of its middle's value without reaching it is not shown. This
/// refines by a stated error bound (not a retry), one unit of budget per arc, and stops as
/// soon as the answer is known.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`] where the budget runs out.
fn keeps_level(
    oval: Oval,
    about: About,
    floor: f64,
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Kept, OffsetError> {
    let Oval { c, a, b } = oval;
    let at = |theta: f64| {
        let (s, co) = scx_num::fmath::sin_cos(theta);
        c + a * co + b * s
    };
    let slope = match about {
        About::Cone(_, _, k) => (1.0 + k * k).sqrt(),
        About::Point(_) | About::Line(..) => 1.0,
    };
    let lip = slope * a.length().max(b.length());
    let mut budget = cx.budget();
    let (mut best, mut best_at) = (f64::INFINITY, 0.0);
    let mut arcs = vec![(0.0, core::f64::consts::TAU)];
    while let Some((lo, hi)) = arcs.pop() {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        let mid = 0.5 * (lo + hi);
        let level = about.from(at(mid));
        if level < floor {
            return Ok(Kept::Below);
        }
        if level < best {
            (best, best_at) = (level, mid);
        }
        let reach = lip * 0.5 * (hi - lo);
        if level - reach >= floor {
            continue;
        }
        if reach <= 0.5 * tol || !(lo < mid && mid < hi) {
            return Ok(Kept::Unknown);
        }
        arcs.push((lo, mid));
        arcs.push((mid, hi));
    }
    let toward = match about {
        About::Point(o) => at(best_at) - o,
        About::Line(q, w) | About::Cone(q, w, _) => {
            let v = at(best_at) - q;
            v - w * w.dot(v)
        }
    };
    Ok(match toward.normalized() {
        Some(u) => Kept::Clear(u.as_vec()),
        None => Kept::Unknown,
    })
}

/// A closed curve `c + a cos θ + b sin θ` (`a` and `b` square: an ellipse, or a circle where
/// they are of one length), searched by [`keeps_level`].
#[derive(Clone, Copy, Debug)]
struct Oval {
    c: Point3,
    a: Vec3,
    b: Vec3,
}

/// A NURBS lens's moved meet ([`spline_lens`]): a circle, read by its closed-form distance
/// ([`Ring::gap`]), an ellipse ([`Oval::gap`]), or the meet of two round neighbours
/// ([`Twin::clear`]).
#[derive(Clone, Copy)]
enum Meet {
    Ring(Ring),
    Oval(Oval),
    Twin(Twin),
}

impl Meet {
    /// A lower bound on the curve's distance from the box `[lo, hi]`, enough to show it at
    /// least `least` (a meet of two rounds gives `least` where shown, else `-∞`; `tol` the
    /// resolution its search stops at).
    fn gap(self, (lo, hi): (Point3, Point3), least: f64, tol: f64) -> f64 {
        match self {
            Meet::Ring(ring) => ring.gap(lo, hi),
            Meet::Oval(oval) => oval.gap(lo, hi),
            Meet::Twin(twin) => {
                if twin.clear((lo, hi), least, tol) {
                    least
                } else {
                    f64::NEG_INFINITY
                }
            }
        }
    }
}

impl Oval {
    /// A lower bound on the curve's distance from the box `[lo, hi]`: its distance from the
    /// box's middle `p` bounded from below ([`Oval::below`]), less half the box's diagonal (every
    /// point of the box is within that of `p`).
    fn gap(self, lo: Point3, hi: Point3) -> f64 {
        self.below(lo + (hi - lo) * 0.5) - 0.5 * (hi - lo).length()
    }

    /// A lower bound on the distance of `p` from the curve, exact at its nearest point (an
    /// ellipse `c + a cos θ + b sin θ`, `a` and `b` square; a circle where they are of one
    /// length). With `h` the height of `p` off the curve's plane and `q` its foot there, the
    /// distance squared to any point `x` of the curve is `h² + |q - x|²`, so it is at least
    /// `h² + g²` for any `g` at most `q`'s distance from the curve in the plane:
    /// - outside, the region the ellipse bounds is convex and lies behind the line tangent at any
    ///   of its points `e(θ)`, so `q`'s distance is at least `(q - e(θ))·ν(θ)` for the outward
    ///   normal `ν`; at the nearest point it is the distance itself, so `θ` is taken there, by
    ///   Newton steps on `(e(θ) - q)·e'(θ) = 0` from `q`'s own angle on the scaled circle; any
    ///   `θ` gives a bound, so the steps' accuracy is only its tightness;
    /// - inside, at `s` of the way out from the centre along a ray (`s < 1`), the region holds the
    ///   disc of radius `(1 - s) B` about `q` (`B` the shorter semi-axis: the convex hull of the
    ///   disc of radius `B` about the centre and the point the ray meets the curve), so `q` is at
    ///   least that from the curve.
    fn below(self, p: Point3) -> f64 {
        let Oval { c, a, b } = self;
        let (big_a, big_b) = (a.length(), b.length());
        let (Some(ua), Some(ub)) = (a.normalized(), b.normalized()) else {
            return 0.0;
        };
        let (ua, ub) = (ua.as_vec(), ub.as_vec());
        let v = p - c;
        let (x, y) = (v.dot(ua), v.dot(ub));
        let h = (v - ua * x - ub * y).length();
        let s = ((x / big_a) * (x / big_a) + (y / big_b) * (y / big_b)).sqrt();
        let flat = if s < 1.0 {
            (1.0 - s) * big_a.min(big_b)
        } else {
            // Newton's steps while they shrink: they stop at the root to rounding, and any `t`
            // they end on gives a bound.
            let mut t = scx_num::fmath::atan2(y / big_b, x / big_a);
            let mut last = f64::INFINITY;
            loop {
                let (sn, co) = scx_num::fmath::sin_cos(t);
                let squeeze = big_b * big_b - big_a * big_a;
                let f = squeeze * sn * co + big_a * x * sn - big_b * y * co;
                let df = squeeze * (co * co - sn * sn) + big_a * x * co + big_b * y * sn;
                let step = f / df;
                if step.is_nan() || step.abs() >= last {
                    break;
                }
                t -= step;
                last = step.abs();
            }
            let (sn, co) = scx_num::fmath::sin_cos(t);
            let (nx, ny) = (big_b * co, big_a * sn);
            let norm = scx_num::fmath::hypot(nx, ny);
            if norm <= 0.0 {
                0.0
            } else {
                (((x - big_a * co) * nx + (y - big_b * sn) * ny) / norm).max(0.0)
            }
        };
        (h * h + flat * flat).sqrt()
    }
}

/// The moved neighbours' meet `C' = N1' ∩ N2'` where it is an ellipse, not a circle: a plane
/// at a slant to a cylinder's or cone's axis (neither along nor square to it; [`moved`] leaves
/// out a plane along the axis), [`section_oval`]. `None` for other pairs, a circle
/// ([`meet_circle`]), or a section that is not a closed ellipse at least the resolution across.
fn meet_oval(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)]) -> Option<Oval> {
    let Moved { m, level, round } = moved(body, pair, asks)?;
    let tol = body.resolution().xsect().mm();
    let Round::Axial { o, z, a, k } = round else {
        return None;
    };
    section_oval(m, level, (o, z), (a, k), tol)
}

/// The moved meet of the pair where both are round, a cylinder or cone and a cylinder, cone or
/// sphere ([`Twin`], ledger-offset-42 slice 2); `None` for other pairs or two spheres.
fn meet_twin(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)]) -> Option<Twin> {
    let [Some(x), Some(y)] = pair.map(|f| body.face(f)) else {
        return None;
    };
    let (x, y) = (round_moved(body, x, asks)?, round_moved(body, y, asks)?);
    match (x, y) {
        (Round::Axial { .. }, _) => Twin::new(x, y),
        (_, Round::Axial { .. }) => Twin::new(y, x),
        _ => None,
    }
}

/// The section of the cylinder (`k = 0`) or cone of radius `a + k w` at height `w` along the
/// axis `z` through `o` by the plane `m·p = level` at a slant to it ([`meet_oval`]). With `m`
/// unit, `m = m_z z + m_p e1` (`e1` unit, square to the axis, `m_p > 0`) and `L = level - m·o`,
/// the plane meets the cone's two lines in the plane of `z` and `e1` at heights
/// `w± = (L ∓ m_p a)/(m_z ± m_p k)` (the line `+e1`, then `-e1`): its vertices `V±`. The section
/// is symmetric about that plane, so the ellipse's centre is their midpoint `c`, one semi-axis
/// `V+ - c`, and the other along `e2 = z × e1` (in the plane, square to `e1` and `z`) of length
/// `√((a + k w_c)² - c1²)`, `w_c` and `c1` being `c`'s height and offset along `e1`: the point
/// there lies on the cone. A cylinder's centre is on its axis (`c1 = 0`), its semi-axes `a` and
/// `a/|m_z|`. `None` for a plane square to the axis (a circle) or along it, a plane at or past a
/// cone's line's slope (`|m_z| <= m_p |k|`: no closed section), a vertex at a radius within
/// `tol` of none (the apex or the other nappe), or a semi-axis within `tol`.
fn section_oval(
    m: Vec3,
    level: f64,
    (o, z): (Point3, Vec3),
    (a, k): (f64, f64),
    tol: f64,
) -> Option<Oval> {
    if m.is_parallel_to(z, EFF_ZERO_RAD) || m.is_perpendicular_to(z, EFF_ZERO_RAD) {
        return None;
    }
    let mz = m.dot(z);
    let across = m - z * mz;
    let mp = across.length();
    let e1 = across.normalized()?.as_vec();
    if mz.abs() <= mp * k.abs() {
        return None;
    }
    let l = level - m.dot(o.to_vec());
    let w0 = (l - mp * a) / (mz + mp * k);
    let w1 = (l + mp * a) / (mz - mp * k);
    let (r0, r1) = (a + k * w0, a + k * w1);
    if r0 <= tol || r1 <= tol {
        return None;
    }
    let v0 = o + z * w0 + e1 * r0;
    let v1 = o + z * w1 - e1 * r1;
    let c = v0 + (v1 - v0) * 0.5;
    let wc = (c - o).dot(z);
    let c1 = (c - o).dot(e1);
    let rc = a + k * wc;
    let half = rc * rc - c1 * c1;
    let major = v0 - c;
    if half <= tol * tol || major.length() <= tol {
        return None;
    }
    Some(Oval {
        c,
        a: major,
        b: z.cross(e1) * half.sqrt(),
    })
}

/// The side of the lens `f` on a NURBS surface `net`, moved in by `asks`, where its offset is
/// empty: its neighbours' meet a circle ([`meet_circle`]) or an ellipse ([`meet_oval`];
/// ledger-offset-42) that, once moved, keeps at least the lens's own move `keep` from the face
/// (within the resolution), shown by a certified lower bound ([`keeps_off`] with
/// [`Meet::gap`]). There is no closed form for a NURBS lens, so the face is read over its
/// whole parameter box: the surface there holds the face, so a bound on
/// the box is a bound on the face (a part of the surface outside the face that comes nearer
/// leaves the lens to the face-by-face offset). `None` for a lens not moved in, other
/// neighbours, or a meet not shown clear.
///
/// Moved in, the body is the body without the lens `B0` less the far side `L` of the face, so
/// its offset is `B0`'s offset with every point within `keep` of `L` taken away. A point `x`
/// of `B0`'s offset outside `L` is at least `min(keep, |x - F|)` from `L` (a nearest point of
/// `L` either lies on the face `F` or beyond `B0`'s boundary, which `x` keeps `keep` from), so
/// the lens's offset takes nothing where the offset keeps `keep` from the face and lies in the
/// body's material: [`spline_clear`] proves both on the result.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
fn spline_lens(
    body: &Brep,
    f: Face<'_>,
    net: &NurbsSurface<3>,
    asks: &[(FaceId, Length)],
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Option<Side>, OffsetError> {
    // Moved in (a negative ask), the far side grows by `keep`.
    let keep = -asked(asks, f.id());
    if keep <= tol {
        return Ok(None);
    }
    let Some(pair) = lens_of(f) else {
        return Ok(None);
    };
    // A circle (a plane across a round neighbour's axis, or a sphere) or an ellipse (a plane at
    // a slant to a cylinder's or cone's axis), by the neighbours' kinds: the two never both
    // read.
    let meet = match meet_circle(body, pair, asks) {
        Some(ring) => Meet::Ring(ring),
        None => match (meet_oval(body, pair, asks), meet_twin(body, pair, asks)) {
            (Some(oval), _) => Meet::Oval(oval),
            (None, Some(twin)) => Meet::Twin(twin),
            (None, None) => return Ok(None),
        },
    };
    let Some(uv) = f.uv_box().and_then(|b| b.intersect(net.domain())) else {
        return Ok(None);
    };
    let least = keep - tol;
    let clear = keeps_off(
        net,
        uv,
        (least, tol),
        |lo, hi| meet.gap((lo, hi), least, tol),
        cx,
    )?;
    Ok(clear.then(|| Side::Spline {
        net: Box::new(net.clone()),
        uv,
        keep,
    }))
}

/// Whether the offset `done` of the body without a NURBS lens (`net` over `uv`, kept `keep`
/// from: [`spline_lens`]) is shown clear of the lens's far side grown by `keep`: every face's
/// box keeps `keep` from the surface over `uv`, within the resolution ([`keeps_off`] with
/// [`box_gap`]), and every shell of `done` lies in `body`'s material. The second is read at
/// one vertex of each shell ([`classify_point`]): a shell keeps off the face and, being an
/// offset inward, off the rest of `body`'s boundary, so it never crosses that boundary and
/// lies wholly on the side of its vertex. A shell with no vertex is not shown.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
fn spline_clear(
    body: &Brep,
    done: &Brep,
    (net, uv, keep): (&NurbsSurface<3>, Extent2d, f64),
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let tol = done.resolution().xsect().mm();
    let least = keep - tol;
    for f in done.faces() {
        // The face's box: its edges' reach where it reads them ([`extent`]), else its own
        // certified box (an edge traced across two rounds).
        let face = match (extent(f, Vec3::X), extent(f, Vec3::Y), extent(f, Vec3::Z)) {
            (Some(x), Some(y), Some(z)) => (Point3::new(x.0, y.0, z.0), Point3::new(x.1, y.1, z.1)),
            _ => match f.bounding_box() {
                Some(b) => (b.min(), b.max()),
                None => return Ok(false),
            },
        };
        // The face's box first; where it falls short, the face itself, cell by cell
        // ([`FaceCells`]).
        // perf: a face whose box comes within `keep` of a piece of the far side is read over
        // cells of its uv box (ledger-offset-43 slice 2).
        let mut cells = f.uv_box().and_then(|uv| FaceCells::new(f, uv));
        if !keeps_off(
            net,
            uv,
            (least, tol),
            |lo, hi| {
                let g = box_gap(face, (lo, hi));
                match &mut cells {
                    Some(cells) if g < least => cells.gap((lo, hi), least),
                    _ => g,
                }
            },
            cx,
        )? {
            return Ok(false);
        }
    }
    let mut budget = cx.budget();
    for shell in done.shells() {
        let vertex = shell
            .faces()
            .flat_map(|(f, _)| {
                f.uses()
                    .map(|u| u.edge().start().point())
                    .collect::<Vec<_>>()
            })
            .next();
        let Some(p) = vertex else {
            return Ok(false);
        };
        cx.rest_on_nets(body);
        let solid = match classify_point_under(body, p, cx.settings.proofs, &mut budget, cx.stop) {
            Ok(PointClass::In(r)) => body.region(r).is_some_and(scx_brep::Region::is_solid),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            _ => false,
        };
        if !solid {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Face `f` enclosed cell by cell over its uv box, for [`spline_clear`]: the box is halved
/// both ways into cells, kept as a tree that each question grows only where it must and
/// that later questions read again. A cell the face's loops prove outside its region
/// ([`Face::side_of_cell`]) holds no point of it; every other is enclosed by its surface over
/// it ([`Surface::box_over`], certified). The face is so bounded by its trims, not its whole
/// box: a moved wall whose box corner reaches past its trimmed top, near a lens's far side.
struct FaceCells<'a> {
    face: Face<'a>,
    /// Each cell: its uv box, its surface's box (`None` outside the face), and its halves.
    cells: Vec<Cell>,
}

/// A cell of [`FaceCells`].
struct Cell {
    uv: Extent2d,
    held: Option<(Point3, Point3)>,
    kids: Kids,
}

/// A cell's halves.
#[derive(Clone, Copy)]
enum Kids {
    /// Not made yet.
    Unmade,
    /// The four halves' places.
    Made([usize; 4]),
    /// It halves no further in `f64`, or a half is not enclosed.
    None,
}

impl<'a> FaceCells<'a> {
    /// `face` over its uv box `uv`; `None` where its surface's box over it is not enclosed.
    fn new(face: Face<'a>, uv: Extent2d) -> Option<Self> {
        let first = Self::cell(face, uv)?;
        Some(Self {
            face,
            cells: vec![first],
        })
    }

    fn cell(face: Face<'_>, uv: Extent2d) -> Option<Cell> {
        let held = if face.side_of_cell(uv) == Some(UvSide::Outside) {
            None
        } else {
            let b = face.surface().box_over(uv)?;
            Some((b.min(), b.max()))
        };
        Some(Cell {
            uv,
            held,
            kids: Kids::Unmade,
        })
    }

    /// A lower bound on the face's distance from the box `[lo, hi]`, enough to show it at
    /// least `least`: `least` where shown, else `-∞`. A cell whose box falls short is halved
    /// while it is wider than the box asked: a finer cell than that shows little more than
    /// the caller's own halving of `[lo, hi]` does, so the search stops there.
    fn gap(&mut self, (lo, hi): (Point3, Point3), least: f64) -> f64 {
        let asked = lo.distance(hi);
        let mut todo = vec![0_usize];
        while let Some(i) = todo.pop() {
            let Some(c) = self.cells.get(i) else {
                return f64::NEG_INFINITY;
            };
            let Some(b) = c.held else {
                continue;
            };
            if box_gap(b, (lo, hi)) >= least {
                continue;
            }
            if b.0.distance(b.1) <= asked {
                return f64::NEG_INFINITY;
            }
            let kids = if let Kids::Unmade = c.kids {
                let kids = self.halves(c.uv);
                if let Some(c) = self.cells.get_mut(i) {
                    c.kids = kids;
                }
                kids
            } else {
                c.kids
            };
            let Kids::Made(kids) = kids else {
                return f64::NEG_INFINITY;
            };
            todo.extend(kids);
        }
        least
    }

    /// The four halves of the cell `uv`, appended ([`Kids::None`] where it halves no further
    /// in `f64` or a half is not enclosed).
    fn halves(&mut self, uv: Extent2d) -> Kids {
        let (m, x0, x1) = (uv.mid(), uv.min(), uv.max());
        if !(x0.x < m.x && m.x < x1.x && x0.y < m.y && m.y < x1.y) {
            return Kids::None;
        }
        let parts = [
            (x0, m),
            (Point2::new(m.x, x0.y), Point2::new(x1.x, m.y)),
            (Point2::new(x0.x, m.y), Point2::new(m.x, x1.y)),
            (m, x1),
        ];
        let mut made = Vec::with_capacity(4);
        for (a, z) in parts {
            let Some(cell) = Extent2d::from_corners(a, z).and_then(|c| Self::cell(self.face, c))
            else {
                return Kids::None;
            };
            made.push(cell);
        }
        let at = self.cells.len();
        self.cells.extend(made);
        Kids::Made([at, at + 1, at + 2, at + 3])
    }
}

/// Whether every point of the surface `net` over the parameter box `uv` is shown at least
/// `least` from a set (`tol` the resolution), where `gap(lo, hi)` bounds from below the set's distance from the box
/// `[lo, hi]`. Each parameter box's piece of the surface is cut out
/// ([`NurbsSurface::restrict`]) and enclosed by the box of its control points (with every
/// weight positive the piece lies in their hull; the cut's rounding is far below the
/// resolution), and halved both ways while its bound falls short; it fails at a point of the
/// surface (a corner of the piece's net) nearer than `least`, or a piece whose box is within
/// the resolution across, or that halves no further in `f64`. The
/// stop is the definition's: an enclosure within the resolution is a point at the resolution,
/// so the search is adaptive subdivision by a stated bound, not a retry. One unit of the
/// context's budget a box.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
fn keeps_off(
    net: &NurbsSurface<3>,
    uv: Extent2d,
    (least, tol): (f64, f64),
    mut gap: impl FnMut(Point3, Point3) -> f64,
    cx: &Cx<'_>,
) -> Result<bool, OffsetError> {
    // The hull holds the surface only where every weight is positive.
    if !net
        .weights()
        .is_none_or(|w| w.points().iter().all(|&x| x > 0.0))
    {
        return Ok(false);
    }
    let mut budget = cx.budget();
    let Ok(whole) = net.restrict(&uv) else {
        return Ok(false);
    };
    let mut pieces = vec![(uv, whole)];
    while let Some((b, piece)) = pieces.pop() {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        let points = piece.points();
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in points.points() {
            for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
        let (lo, hi) = (
            Point3::new(lo[0], lo[1], lo[2]),
            Point3::new(hi[0], hi[1], hi[2]),
        );
        if !(hi - lo).length().is_finite() {
            return Ok(false);
        }
        if gap(lo, hi) >= least {
            continue;
        }
        // The net's corners are the piece's corners, points of the surface.
        let (rows, cols) = (points.nrows(), points.ncols());
        for (i, j) in [(0, 0), (0, cols - 1), (rows - 1, 0), (rows - 1, cols - 1)] {
            if let Some(&[x, y, z]) = points.get(i, j) {
                let p = Point3::new(x, y, z);
                if gap(p, p) < least {
                    return Ok(false);
                }
            }
        }
        let (u0, u1, v0, v1) = (b.x_min(), b.x_max(), b.y_min(), b.y_max());
        let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        if (hi - lo).length() <= tol || !(u0 < um && um < u1 && v0 < vm && vm < v1) {
            return Ok(false);
        }
        for (a, c) in [(u0, um), (um, u1)] {
            for (e, g) in [(v0, vm), (vm, v1)] {
                let Some(q) = Extent2d::from_bounds(a, e, c, g) else {
                    return Ok(false);
                };
                let Ok(part) = piece.restrict(&q) else {
                    return Ok(false);
                };
                pieces.push((q, part));
            }
        }
    }
    Ok(true)
}

/// The distance between the boxes `a` and `b` (each its least and greatest corner): along
/// each axis the gap between their ranges, none where they overlap.
fn box_gap(a: (Point3, Point3), b: (Point3, Point3)) -> f64 {
    let along = |a0: f64, a1: f64, b0: f64, b1: f64| (b0 - a1).max(a0 - b1).max(0.0);
    let x = along(a.0.x, a.1.x, b.0.x, b.1.x);
    let y = along(a.0.y, a.1.y, b.0.y, b.1.y);
    let z = along(a.0.z, a.1.z, b.0.z, b.1.z);
    (x * x + y * y + z * z).sqrt()
}

/// A centre or an axis (a point and a unit direction) that a round lens's surface is about,
/// or a cone's axis with the slope `tan α` of its radius along it.
#[derive(Clone, Copy, Debug)]
enum About {
    Point(Point3),
    Line(Point3, Vec3),
    Cone(Point3, Vec3, f64),
}

impl About {
    /// The distance of `p` from it; for a cone, its level `ρ - k t` (`ρ` the distance from
    /// the axis, `t` the height along it), convex as the distance is, its sublevel sets the
    /// solid cones inside one nappe.
    fn from(self, p: Point3) -> f64 {
        match self {
            About::Point(o) => (p - o).length(),
            About::Line(q, w) => {
                let v = p - q;
                (v - w * w.dot(v)).length()
            }
            About::Cone(q, w, k) => About::Line(q, w).from(p) - k * w.dot(p - q),
        }
    }

    /// The plane tangent to the round solid of radius `radius` about it (a cone's: its level
    /// at most `radius`) facing the unit direction `u` (square to the axis for a cylinder or
    /// cone): its unit normal `n`, pointing away from the solid, and level `n·p`. The solid,
    /// convex, lies wholly at or below that level. For a cone of slope `k` the tangent plane
    /// along the ruling over `u` has the normal `(u - k w)/√(1 + k²)` and the level
    /// `n·q + radius/√(1 + k²)`: at a point `q + ρ e + t w` of the solid
    /// `n·(p - q) = (ρ (e·u) - k t)/√(1 + k²) <= (ρ - k t)/√(1 + k²) <= radius/√(1 + k²)`.
    fn tangent(self, u: Vec3, radius: f64) -> (Vec3, f64) {
        match self {
            About::Point(o) | About::Line(o, _) => (u, u.dot(o.to_vec()) + radius),
            About::Cone(q, w, k) => {
                let s = (1.0 + k * k).sqrt();
                let n = (u - w * k) * (1.0 / s);
                (n, n.dot(q.to_vec()) + radius / s)
            }
        }
    }
}

/// A circle: its centre `c`, unit normal `m` and radius `r`.
#[derive(Clone, Copy, Debug)]
struct Ring {
    c: Point3,
    m: Vec3,
    r: f64,
}

impl Ring {
    /// The circle as an [`Oval`] whose angle starts along `m × w` (`w` an axis not along `m`).
    /// `None` where `w` is along `m`.
    fn oval(self, w: Vec3) -> Option<Oval> {
        let Ring { c, m, r } = self;
        let e = m.cross(w).normalized()?.as_vec();
        Some(Oval {
            c,
            a: e * r,
            b: m.cross(e) * r,
        })
    }

    /// A lower bound on the circle's distance from the box `[lo, hi]`: its distance from the
    /// box's middle `p`, `√(h² + (ρ - r)²)` with `h` and `ρ` the parts of `p - c` along and
    /// across `m`, less half the box's diagonal (every point of the box is within that of
    /// `p`). The closed form [`Oval::gap`] reaches by Newton's steps, kept for its speed.
    fn gap(self, lo: Point3, hi: Point3) -> f64 {
        let Ring { c, m, r } = self;
        let p = lo + (hi - lo) * 0.5;
        let v = p - c;
        let h = v.dot(m);
        let rho = (v - m * h).length();
        (h * h + (rho - r) * (rho - r)).sqrt() - 0.5 * (hi - lo).length()
    }

    /// The greatest distance of the whole circle from `about`, and whether it is exact: for a
    /// centre `o`, `√(h² + (ρ + r)²)` with `h` and `ρ` the parts of `c - o` along and across
    /// `m`; for an axis along `m`, `|(c - q)⊥| + r`; for an axis `w` square to `m`,
    /// `√((|v·e| + r)² + (v·m)²)` for `v = c - q` and `e = m × w`. For any other axis an
    /// upper bound: the distance squared is the sum of the squares along `a = w × m` (unit)
    /// and `b = w × a`, each at most `(|v·u| + r |u⊥m|)²`.
    ///
    /// For a cone, the level's greatest value: along `m` the height is fixed, so it is the
    /// axis's reach less `k t` at the centre; otherwise a bound, the axis's reach plus the
    /// greatest of `-k t` round the circle, `-k t_c + |k| r |w⊥m|`.
    fn far(self, about: About) -> (f64, bool) {
        let Ring { c, m, r } = self;
        match about {
            About::Cone(q, w, k) => {
                let (reach, exact) = self.far(About::Line(q, w));
                let t = w.dot(c - q);
                if w.is_parallel_to(m, EFF_ZERO_RAD) {
                    return (reach - k * t, exact);
                }
                let wm = w.dot(m);
                let across = (1.0 - wm * wm).max(0.0).sqrt();
                (reach - k * t + k.abs() * r * across, false)
            }
            About::Point(o) => {
                let v = c - o;
                let h = v.dot(m);
                let rho = (v - m * h).length();
                ((h * h + (rho + r) * (rho + r)).sqrt(), true)
            }
            About::Line(q, w) => {
                let v = c - q;
                if w.is_parallel_to(m, EFF_ZERO_RAD) {
                    return ((v - w * w.dot(v)).length() + r, true);
                }
                let Some(a) = w.cross(m).normalized().map(scx_num::math::UnitVec3::as_vec) else {
                    return ((v - w * w.dot(v)).length() + r, true);
                };
                if w.is_perpendicular_to(m, EFF_ZERO_RAD) {
                    let across = v.dot(a).abs() + r;
                    let along = v.dot(m);
                    return ((across * across + along * along).sqrt(), true);
                }
                let b = w.cross(a);
                let part = |u: Vec3| {
                    let um = u.dot(m);
                    let t = v.dot(u).abs() + r * (1.0 - um * um).max(0.0).sqrt();
                    t * t
                };
                ((part(a) + part(b)).sqrt(), false)
            }
        }
    }

    /// The least distance of the whole circle from `about` (for a cone, the level's least
    /// value), exact, with the unit direction from the centre, or square to the axis, towards
    /// that nearest point: for a centre `o`, `√(h² + (ρ - r)²)` with `h` and `ρ` the parts of
    /// `c - o` along and across `m`, towards the point of the circle nearest `o`'s foot on its
    /// plane; for an axis along `m` lying outside the circle, `|(c - q)⊥| - r` (less `k t` at
    /// the centre for a cone), towards `(c - q)⊥`; for a line axis `w` square to `m`
    /// ([`Ring::near_across`]), `√(max(|v·e| - r, 0)² + (v·m)²)` for `v = c - q` and
    /// `e = m × w`. `None` for any other axis, a cone's axis not along `m`, an axis along `m`
    /// through or within the circle, an axis across it that meets it, or a centre on the
    /// circle's own axis (no one nearest point).
    fn near(self, about: About) -> Option<(f64, Vec3)> {
        let Ring { c, m, r } = self;
        if let About::Line(q, w) = about
            && w.is_perpendicular_to(m, EFF_ZERO_RAD)
        {
            return self.near_across(q, w);
        }
        match about {
            About::Point(o) => {
                let v = c - o;
                let h = v.dot(m);
                let across = v - m * h;
                let rho = across.length();
                let toward = across.normalized()?.as_vec();
                let u = (c - toward * r - o).normalized()?.as_vec();
                Some(((h * h + (rho - r) * (rho - r)).sqrt(), u))
            }
            About::Line(q, w) | About::Cone(q, w, _) => {
                if !w.is_parallel_to(m, EFF_ZERO_RAD) {
                    return None;
                }
                let v = c - q;
                let across = v - w * w.dot(v);
                let rho = across.length();
                if rho <= r {
                    return None;
                }
                let u = across.normalized()?.as_vec();
                let k = match about {
                    About::Cone(_, _, k) => k,
                    About::Point(_) | About::Line(..) => 0.0,
                };
                Some((rho - r - k * w.dot(v), u))
            }
        }
    }

    /// The least distance of the whole circle from the line through `q` along the unit `w`
    /// square to the circle's normal `m`, exact, with the unit direction square to `w` from the
    /// line towards that nearest point (a lens notched by a cylinder whose axis crosses the
    /// rim's axis square: ledger-offset-34).
    ///
    /// With `e = m × w` the circle's points are `c + r (cos θ e + sin θ w)`, and their distance
    /// from the line has the parts `v·e + r cos θ` along `e` and `v·m` along `m` (`v = c - q`;
    /// the part along `w` is along the line), so its square `(v·e + r cos θ)² + (v·m)²` is
    /// least where `|v·e + r cos θ|` is: `max(|v·e| - r, 0)`. Outside (`|v·e| > r`) the nearest
    /// point is `c - sign(v·e) r e`, one point, towards `(|v·e| - r) sign(v·e) e + (v·m) m`;
    /// within, the two points where `cos θ = -v·e / r` both lie `(v·m) m` from the line, so the
    /// direction is `sign(v·m) m`. `None` where the line meets the circle (the distance is 0,
    /// no direction).
    fn near_across(self, q: Point3, w: Vec3) -> Option<(f64, Vec3)> {
        let Ring { c, m, r } = self;
        let e = m.cross(w).normalized()?.as_vec();
        let v = c - q;
        let (ve, vm) = (v.dot(e), v.dot(m));
        let gap = (ve.abs() - r).max(0.0);
        let toward = e * (gap * ve.signum()) + m * vm;
        let u = toward.normalized()?.as_vec();
        Some(((gap * gap + vm * vm).sqrt(), u))
    }
}

/// The greatest distance from `about` of any point of `face`, bounded from above; `None`
/// where the face or one of its edges is of a kind not read. A plane, cylinder or cone face
/// is read on its edges (the distance squared from a point or a line is convex along each
/// straight line, so it is greatest on the boundary of a plane face and at a ruling's ends
/// on a cylinder or cone), a circle edge as its whole circle ([`Ring::far`]); a sphere face
/// by its ball; a NURBS face by its net's hull.
fn far(face: Face<'_>, about: About) -> Option<f64> {
    let mut most = 0.0_f64;
    match face.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => {
            for e in face.uses().map(scx_brep::Use::edge) {
                let reach = match e.shape() {
                    EdgeShape::Collapsed => about.from(e.start().point()),
                    EdgeShape::Curve { curve, .. } => match curve {
                        Curve::Line(_) => about
                            .from(e.start().point())
                            .max(about.from(e.end().point())),
                        Curve::Circle(c) => {
                            Ring {
                                c: c.frame().origin(),
                                m: c.frame().z().as_vec(),
                                r: c.radius().mm(),
                            }
                            .far(about)
                            .0
                        }
                        _ => return None,
                    },
                };
                most = most.max(reach);
            }
        }
        Surface::Sphere(s) => {
            let (o, r) = (s.frame().origin(), s.radius().mm());
            most = match about {
                // The axis's reach plus the greatest of `-k t` over the ball.
                About::Cone(q, w, k) => {
                    About::Line(q, w).from(o) + r - k * w.dot(o - q) + k.abs() * r
                }
                About::Point(_) | About::Line(..) => about.from(o) + r,
            };
        }
        Surface::Nurbs(s) => {
            let positive = s
                .weights()
                .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
            if !positive {
                return None;
            }
            let uv = face.uv_box()?.intersect(s.domain())?;
            for p in net_hull(s, uv, 1)? {
                most = most.max(about.from(p));
            }
        }
        _ => return None,
    }
    Some(most)
}

/// The refusal for a lens whose offset is not shown empty.
fn refused(lens: FaceId) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces: vec![lens],
        cause: None,
    })
}

/// Where an empty lens's moved surface bounds the offset.
#[derive(Clone, Debug)]
enum Side {
    /// A plane: its outward normal `n` and its moved height along it.
    Plane { n: Vec3, height: f64 },
    /// A sphere, cylinder or cone with its material inside: within `radius` of `about` (for
    /// a cone, at a level at most `radius`).
    Round { about: About, radius: f64 },
    /// A sphere, cylinder or cone with its material outside (a concave lens): the grown round
    /// solid lies at or below `level` along `n` ([`About::tangent`]), and the offset must lie
    /// at or above it.
    Clear { n: Vec3, level: f64 },
    /// A NURBS face (its surface `net` over the face's parameter box `uv`): the offset must
    /// keep `keep` from it and lie in the body's material ([`spline_lens`]).
    Spline {
        net: Box<NurbsSurface<3>>,
        uv: Extent2d,
        keep: f64,
    },
}

/// An empty lens deleted ([`empty`]).
pub(crate) struct Lens {
    /// The body without it.
    pub(crate) cut: Done<Deleted>,
    face: FaceId,
    /// Its moved surface's side.
    side: Side,
}

impl Lens {
    /// Checks that the offset `done` of the body without the lens lies on the inner side of
    /// the lens's moved surface, so the lens's offset cuts nothing from it. `body` is the body
    /// with the lens, read for a NURBS lens ([`spline_lens`]).
    ///
    /// # Errors
    ///
    /// [`OffsetUnsupported::TopologyChanges`] naming the lens where a face is not shown
    /// inside; [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
    pub(crate) fn inside(
        &self,
        body: &Brep,
        done: &Brep,
        cx: &mut Cx<'_>,
    ) -> Result<(), OffsetError> {
        let tol = done.resolution().xsect().mm();
        let shown = match &self.side {
            &Side::Plane { n, height } => done
                .faces()
                .all(|f| extent(f, n).is_some_and(|(_, hi)| hi <= height + tol)),
            &Side::Round { about, radius } => done
                .faces()
                .all(|f| far(f, about).is_some_and(|r| r <= radius + tol)),
            &Side::Clear { n, level } => done
                .faces()
                .all(|f| extent(f, n).is_some_and(|(lo, _)| lo >= level - tol)),
            Side::Spline { net, uv, keep } => {
                spline_clear(body, done, (net.as_ref(), *uv, *keep), cx)?
            }
        };
        if shown {
            Ok(())
        } else {
            Err(refused(self.face))
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_testkit::bodies::made::block;

    use super::*;

    /// The least level of a circle from a parallel cone's axis and the tangent plane there: the
    /// circle of radius 8 about `(0, 0, 18)` and the cone about the vertical through
    /// `(-30, 0, -1)` of radius `12 + z/2` (slope 0.5) nearest at `(-8, 0, 18)`, level
    /// `22 - 0.5·19 = 12.5`; the plane through the cone's ruling over `+x` holds every point of
    /// that ruling and no point of the cone above it.
    #[test]
    fn a_circles_least_level_from_a_cone_and_its_tangent_plane() {
        let ring = Ring {
            c: Point3::new(0.0, 0.0, 18.0),
            m: Vec3::Z,
            r: 8.0,
        };
        let cone = About::Cone(Point3::new(-30.0, 0.0, -1.0), Vec3::Z, 0.5);
        let (level, u) = ring.near(cone).unwrap();
        assert!((level - 12.5).abs() < 1e-12);
        assert!((u - Vec3::X).length() < 1e-15);
        let (n, top) = cone.tangent(u, 12.0);
        for t in [-1.0, 0.0, 7.0, 30.0] {
            let on = Point3::new(-30.0 + 12.0 + 0.5 * t, 0.0, t - 1.0);
            assert!((n.dot(on.to_vec()) - top).abs() < 1e-12);
            let across = Point3::new(-30.0, 12.0 + 0.5 * t, t - 1.0);
            assert!(n.dot(across.to_vec()) < top);
        }
        // An axis along the circle's, within it, has no one nearest point; one across it under
        // the circle's inside is 18 below its two nearest points, the direction straight up
        // (ledger-offset-34, [`Ring::near_across`]); a cone's axis across it is not read.
        let inside = About::Line(Point3::new(1.0, 0.0, 0.0), Vec3::Z);
        assert!(ring.near(inside).is_none());
        let (gap, u) = ring.near(About::Line(Point3::ORIGIN, Vec3::X)).unwrap();
        assert!((gap - 18.0).abs() < 1e-14 && (u - Vec3::Z).length() < 1e-15);
        assert!(
            ring.near(About::Cone(Point3::ORIGIN, Vec3::X, 0.5))
                .is_none()
        );
    }

    /// The least distance of a circle from a line square to its normal (ledger-offset-34): the
    /// circle of radius 10 about `(0, 0, 20)` square to `z`, from the line along `y` through
    /// `(-12, 0, 22)`, is `2√2` towards `(1, 0, -1)/√2` (its point `(-10, 0, 20)`); through
    /// `(-5, 0, 22)`, over the circle's inside, `2` straight down from it (the two points
    /// `(-5, ±√75, 20)`); through `(-5, 0, 20)` the line meets the circle: no direction.
    #[test]
    fn a_circles_least_distance_from_a_line_across_it() {
        let ring = Ring {
            c: Point3::new(0.0, 0.0, 20.0),
            m: Vec3::Z,
            r: 10.0,
        };
        let line = |x: f64, z: f64| About::Line(Point3::new(x, 0.0, z), Vec3::Y);
        let (gap, u) = ring.near(line(-12.0, 22.0)).unwrap();
        assert!((gap - 8.0_f64.sqrt()).abs() < 1e-14);
        assert!((u - Vec3::new(1.0, 0.0, -1.0) * (0.5_f64.sqrt())).length() < 1e-15);
        let (gap, u) = ring.near(line(-5.0, 22.0)).unwrap();
        assert!((gap - 2.0).abs() < 1e-14);
        assert!((u + Vec3::Z).length() < 1e-15);
        assert!(ring.near(line(-5.0, 20.0)).is_none());
        // Brute force round the circle agrees.
        let (q, w) = (Point3::new(-12.0, 3.0, 22.0), Vec3::Y);
        let least = (0..100_000)
            .map(|i| {
                let t = f64::from(i) * core::f64::consts::TAU / 100_000.0;
                let p = Point3::new(
                    10.0 * scx_num::fmath::cos(t),
                    10.0 * scx_num::fmath::sin(t),
                    20.0,
                );
                About::Line(q, w).from(p)
            })
            .fold(f64::INFINITY, f64::min);
        let (gap, _) = ring.near(About::Line(q, w)).unwrap();
        assert!(gap <= least && least - gap < 1e-6);
    }

    /// The level of a circle from a cone's axis across it (ledger-offset-34 slices 2 and 3):
    /// the circle of radius 7 about `(0, 0, 17)` square to `z`, the cone about the line along `y`
    /// (or at a slant) through `(-12, 0, 22)` with slope 0.05: against a 200 000-point brute
    /// force's least level `L`, it is shown clear of `L - 1e-4` (the direction square to the
    /// axis, towards the circle) and below `L + 1e-4` at a resolution of 1e-5; at a resolution of
    /// 1e-3 the 1e-4 margin is not shown either way; a spent budget is an error.
    #[test]
    fn a_circles_level_from_a_cone_across_it_is_bounded() {
        let ring = Ring {
            c: Point3::new(0.0, 0.0, 17.0),
            m: Vec3::Z,
            r: 7.0,
        };
        let doc = Document::default();
        let mut plain = PlainCx::new();
        for w in [
            Vec3::Y,
            Vec3::new(0.0, -0.98, 0.2) * (1.0 / 1.0004_f64.sqrt()),
        ] {
            let (q, k) = (Point3::new(-12.0, 0.0, 22.0), 0.05);
            let cone = About::Cone(q, w, k);
            let least = (0..200_000)
                .map(|i| {
                    let t = f64::from(i) * core::f64::consts::TAU / 200_000.0;
                    let (s, co) = scx_num::fmath::sin_cos(t);
                    cone.from(Point3::new(7.0 * co, 7.0 * s, 17.0))
                })
                .fold(f64::INFINITY, f64::min);
            let oval = ring.oval(w).unwrap();
            let mut keeps = |floor, tol| keeps_level(oval, cone, floor, tol, &plain.cx(&doc));
            let Ok(Kept::Clear(u)) = keeps(least - 1e-4, 1e-5) else {
                panic!("{w:?}: not clear below {least}");
            };
            assert!(u.dot(w).abs() < 1e-14 && u.x > 0.0, "{u:?}");
            assert_eq!(keeps(least + 1e-4, 1e-5), Ok(Kept::Below));
            assert_eq!(keeps(least - 1e-4, 1e-3), Ok(Kept::Unknown));
        }
        let mut spent = PlainCx::with_budget(0);
        assert_eq!(
            keeps_level(
                ring.oval(Vec3::Y).unwrap(),
                About::Cone(Point3::ORIGIN, Vec3::Y, 0.05),
                0.0,
                1e-5,
                &spent.cx(&doc)
            ),
            Err(OffsetError::Exhausted)
        );
    }

    /// The ellipse a plane at a slant cuts from a cone (ledger-offset-37 slice 3), off its axis:
    /// every point lies on the plane and at the cone's radius at its height; the cylinder's
    /// (`k = 0`) is centred on the axis; a plane at the cone's line's slope or steeper across it
    /// (no closed section) is refused.
    #[test]
    fn an_ellipse_cut_from_a_cone_lies_on_both() {
        let (s, c) = scx_num::fmath::sin_cos(20.0_f64.to_radians());
        let m = Vec3::new(s, 0.0, c);
        let level = m.dot(Vec3::new(0.0, 0.0, 20.0));
        let o = Point3::new(1.0, 2.0, 0.0);
        for k in [-0.05, 0.0, 0.3] {
            let oval = section_oval(m, level, (o, Vec3::Z), (10.0, k), 1e-9).unwrap();
            for i in 0..64 {
                let (sn, co) =
                    scx_num::fmath::sin_cos(f64::from(i) * core::f64::consts::TAU / 64.0);
                let p = oval.c + oval.a * co + oval.b * sn;
                let w = (p - o).dot(Vec3::Z);
                let r = (p - o - Vec3::Z * w).length();
                assert!((m.dot(p.to_vec()) - level).abs() < 1e-12, "{k} {p:?}");
                assert!((r - (10.0 + k * w)).abs() < 1e-11, "{k} {p:?} {r}");
            }
            assert_eq!(
                (oval.c - o - Vec3::Z * (oval.c - o).dot(Vec3::Z)).length() < 1e-12,
                k == 0.0
            );
        }
        let steep = Vec3::new(0.95, 0.0, 0.1).normalized().unwrap().as_vec();
        assert!(section_oval(steep, 0.0, (o, Vec3::Z), (10.0, 0.5), 1e-9).is_none());
    }

    /// The ellipse a plane at a slant cuts from a cylinder (ledger-offset-37): every point lies
    /// on the plane and the radius from the axis; and the certified search round it against a
    /// line axis at a slant agrees with a 200 000-point brute force: clear 1e-4 below its least
    /// distance, below 1e-4 above it, undecided at a resolution of 1e-3.
    #[test]
    fn an_ellipse_cut_from_a_cylinder_and_its_distance_from_a_line() {
        let (s, c) = scx_num::fmath::sin_cos(20.0_f64.to_radians());
        let m = Vec3::new(s, 0.0, c);
        let level = m.dot(Vec3::new(0.0, 0.0, 15.0));
        let oval = section_oval(
            m,
            level,
            (Point3::new(1.0, 2.0, 0.0), Vec3::Z),
            (5.0, 0.0),
            1e-9,
        )
        .unwrap();
        let at = |t: f64| {
            let (s, co) = scx_num::fmath::sin_cos(t);
            oval.c + oval.a * co + oval.b * s
        };
        let axis = About::Line(Point3::new(1.0, 2.0, 0.0), Vec3::Z);
        for i in 0..64 {
            let p = at(f64::from(i) * core::f64::consts::TAU / 64.0);
            assert!((m.dot(p.to_vec()) - level).abs() < 1e-12, "{p:?}");
            assert!((axis.from(p) - 5.0).abs() < 1e-12, "{p:?}");
        }
        assert!(section_oval(Vec3::Z, 15.0, (Point3::ORIGIN, Vec3::Z), (5.0, 0.0), 1e-9).is_none());
        let (s, co) = scx_num::fmath::sin_cos(60.0_f64.to_radians());
        let about = About::Line(Point3::new(-12.0, 0.0, 22.0), Vec3::new(0.0, -s, co));
        let least = (0..200_000)
            .map(|i| about.from(at(f64::from(i) * core::f64::consts::TAU / 200_000.0)))
            .fold(f64::INFINITY, f64::min);
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut keeps = |floor, tol| keeps_level(oval, about, floor, tol, &plain.cx(&doc));
        assert!(matches!(keeps(least - 1e-4, 1e-5), Ok(Kept::Clear(_))));
        assert_eq!(keeps(least + 1e-4, 1e-5), Ok(Kept::Below));
        assert_eq!(keeps(least - 1e-4, 1e-3), Ok(Kept::Unknown));
    }

    /// The lower bound on a point's distance from an ellipse (ledger-offset-42): the ellipse a
    /// plane tilted 20° cuts from a cylinder of radius 10, against a brute force (4000 samples
    /// refined by golden section): never above it, and within 1e-9 of it for points outside
    /// the ellipse's region (on or off its plane); inside, at least `(1 - s)` times the shorter
    /// semi-axis; a circle's is exact.
    #[test]
    fn an_ellipses_distance_is_bounded_from_below() {
        let (s, c) = scx_num::fmath::sin_cos(20.0_f64.to_radians());
        let m = Vec3::new(s, 0.0, c);
        let oval = section_oval(m, 20.0 * c, (Point3::ORIGIN, Vec3::Z), (10.0, 0.0), 1e-9).unwrap();
        // The nearest of 4000 samples, then golden-section steps over the samples beside it
        // (the distance is unimodal there), to rounding.
        let brute = |p: Point3| {
            let at = |t: f64| {
                let (sn, co) = scx_num::fmath::sin_cos(t);
                (oval.c + oval.a * co + oval.b * sn - p).length()
            };
            let step = core::f64::consts::TAU / 4000.0;
            let best = (0..4000)
                .map(|i| f64::from(i) * step)
                .min_by(|s, t| at(*s).total_cmp(&at(*t)))
                .unwrap();
            let (mut lo, mut hi) = (best - step, best + step);
            let g = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..200 {
                let (u, v) = (hi - g * (hi - lo), lo + g * (hi - lo));
                if at(u) < at(v) {
                    hi = v;
                } else {
                    lo = u;
                }
            }
            at(0.5 * (lo + hi)).min(at(best))
        };
        let up = m * 3.0;
        for (p, outside) in [
            (oval.c + oval.a * 1.3, true),
            (oval.c + oval.b * 1.2 + oval.a * 0.4, true),
            (oval.c + oval.a * 0.9 + oval.b * 0.9 + up, true),
            (oval.c + oval.a * -2.0 + oval.b * 0.1 - up, true),
            (oval.c + oval.a * 0.5 + oval.b * 0.2, false),
            (oval.c + oval.b * 0.7 + up, false),
        ] {
            let (lower, truth) = (oval.below(p), brute(p));
            assert!(lower <= truth + 1e-12, "{p:?}: {lower} above {truth}");
            if outside {
                assert!(truth - lower < 1e-9, "{p:?}: {lower} against {truth}");
            } else {
                assert!(lower > 0.5 * truth, "{p:?}: {lower} against {truth}");
            }
        }
        let ring = Ring {
            c: Point3::new(1.0, 2.0, 3.0),
            m: Vec3::Z,
            r: 4.0,
        }
        .oval(Vec3::X)
        .unwrap();
        for (p, want) in [
            (Point3::new(1.0, 9.0, 7.0), 5.0),
            (Point3::new(2.0, 2.0, 3.0), 3.0),
        ] {
            assert!((ring.below(p) - want).abs() < 1e-12, "{p:?}");
        }
    }

    /// PF1651: the certified search on a flat patch (`z = 0` over `[0, 10]²`, a bilinear net)
    /// against a circle of radius 2 about `(5, 5, 3)` square to `z`, its distance 3 from the
    /// patch: shown at least 2.9, and not 3.5 (a point of the patch nearer), by the circle's
    /// bound ([`Ring::gap`]) or a box's ([`box_gap`]); and the search is charged to the budget.
    #[test]
    fn a_patchs_least_distance_is_bounded_by_halving() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
        ];
        let net = NurbsSurface::new(kv.clone(), kv, Net::new(2, 2, points).unwrap(), None).unwrap();
        let uv = net.domain();
        let ring = Ring {
            c: Point3::new(5.0, 5.0, 3.0),
            m: Vec3::Z,
            r: 2.0,
        };
        let tol = 1e-5;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let by_ring = |least| keeps_off(&net, uv, (least, tol), |lo, hi| ring.gap(lo, hi), &cx);
        assert_eq!(by_ring(2.9), Ok(true));
        assert_eq!(by_ring(3.5), Ok(false));
        let lid = (Point3::new(1.0, 2.0, 3.0), Point3::new(4.0, 8.0, 5.0));
        let by_box =
            |least| keeps_off(&net, uv, (least, tol), |lo, hi| box_gap(lid, (lo, hi)), &cx);
        assert_eq!(by_box(2.9), Ok(true));
        assert_eq!(by_box(3.5), Ok(false));
        let mut spent = PlainCx::with_budget(0);
        assert_eq!(
            keeps_off(
                &net,
                uv,
                (1.0, tol),
                |lo, hi| ring.gap(lo, hi),
                &spent.cx(&doc)
            ),
            Err(OffsetError::Exhausted)
        );
    }

    /// PF1489: a block's faces are convex along every edge, read under the context's own
    /// budget: a spent one ends the read as an error, not as a face that is not convex.
    #[test]
    fn convexity_is_read_under_the_contexts_budget() {
        let doc = Document::default();
        let b = block(&Frame::WORLD, [10.0, 6.0, 4.0].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let face = b.faces().next().unwrap();
        let mut plain = PlainCx::new();
        assert_eq!(convex(&b, face, &plain.cx(&doc)), Ok(true));
        let mut spent = PlainCx::with_budget(0);
        assert_eq!(
            convex(&b, face, &spent.cx(&doc)),
            Err(OffsetError::Exhausted)
        );
    }
}
