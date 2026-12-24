// Written for solidcorex. Apache-2.0.
//! What a profile on a partial wall is drawn round (PF7632): windows, parts of the body that stand on the
//! wall, and other faces of the wall itself.
//!
//! The wall's face has a loop for each of them, and the loop alone does not tell them apart. Its edges do:
//! where the face across an edge falls away from the wall, the wall ends at an opening; where it rises from
//! it, the body goes on up. A face on the same cylinder with its material on the same side is more of the
//! wall (a printed outline, the land inside a groove).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, Face, FaceId, VertexId};
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::outline::{self, WallLoop};
use super::{EmbossCause, Wall, cylinder_of};
use crate::emboss::rims;

/// What lies inside a profile.
#[derive(Debug, Clone, Default)]
pub(super) struct Within {
    /// The faces of the wall that have a part under the profile but the one it is drawn on.
    pub(super) land: BTreeSet<FaceId>,
    /// The faces at the windows' sides, each with a point of the window's rim on it.
    pub(super) windows: BTreeMap<FaceId, Point3>,
    /// The windows' rims.
    pub(super) rims: BTreeSet<EdgeId>,
    /// The faces that rise from the wall, at the feet of what stands on it, each with a point of the foot.
    pub(super) standing: BTreeMap<FaceId, Point3>,
}

/// Which way the body goes on across an edge of the wall.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    /// Away from the wall, into the material: the wall ends at an opening.
    Falls,
    /// Up from the wall: something stands there.
    Rises,
}

/// What a profile, `profile` from 1, holds of the body: it lies on `w`, clear by `tol` of the `loops` its face has,
/// and round those that `round` names. `raised` by its depth, or sunk.
///
/// # Errors
///
/// [`EmbossCause::Meets`] where a raised profile is drawn round something that stands on the wall, and where
/// a sunk one is drawn round a window and something standing that share a rim, or a window with more of the wall
/// inside it. [`EmbossCause::Unsettled`] where an edge is not told to rise or to fall, or a face of the wall is not
/// proved to lie wholly inside one of the loops or outside it; [`EmbossCause::Fit`] for a query that failed.
pub(super) fn read(
    body: &Brep,
    w: &Wall,
    (loops, round): (&[WallLoop], &[usize]),
    profile: usize,
    raised: bool,
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Within, EmbossCause> {
    let mut out = Within::default();
    if round.is_empty() {
        return Ok(out);
    }
    let unsettled = |at| EmbossCause::Unsettled { profile, at };
    let meets = || EmbossCause::Meets { raised };
    // The loops the profile is drawn round. The rest of what is inside it is the first face, so another face of
    // the wall lies in one of them, clear of the profile's boundary as the loop is, or not in the profile.
    let own = body.face(w.face).into_iter().flat_map(Face::loops);
    let held: Vec<(&WallLoop, BTreeSet<EdgeId>)> = loops
        .iter()
        .zip(own)
        .enumerate()
        .filter(|(i, _)| round.contains(i))
        .map(|(_, (l, own))| (l, own.uses().map(|u| u.edge().id()).collect()))
        .collect();
    for f in body.faces().filter(|f| f.id() != w.face) {
        if !same_wall(body, f, w, tol) {
            continue;
        }
        for (l, own) in &held {
            let at = || f.uses().next().map(|u| u.start().point());
            if outline::inside(f, (l, own), w, tol).ok_or_else(|| unsettled(at()))? {
                out.land.insert(f.id());
            }
        }
    }
    let of_wall = |f: FaceId| f == w.face || out.land.contains(&f);
    let first = body.face(w.face).into_iter().flat_map(Face::loops);
    let edges: BTreeMap<EdgeId, Edge<'_>> = first
        .enumerate()
        .filter(|(i, _)| round.contains(i))
        .flat_map(|(_, l)| l.uses())
        .chain(
            out.land
                .iter()
                .filter_map(|&f| body.face(f))
                .flat_map(Face::uses),
        )
        .map(|u| (u.edge().id(), u.edge()))
        .collect();

    let mut budget = cx.budget();
    // The rims of what is inside, in runs joined at their ends.
    let mut runs: Vec<(Side, BTreeSet<VertexId>)> = Vec::new();
    for (&id, &e) in &edges {
        let Some(by) = e.fins().map(|f| f.face).find(|&f| !of_wall(f)) else {
            continue;
        };
        let at = rims::middle(e).ok_or_else(|| unsettled(None))?;
        let side = match convex_along(body, id, EFF_ZERO_RAD, &mut budget, cx.stop) {
            Ok(ConvexAlong::Convex) => Side::Falls,
            Ok(ConvexAlong::Concave) => Side::Rises,
            Ok(_) => return Err(unsettled(Some(at))),
            Err(why @ (BodyqError::Exhausted { .. } | BodyqError::Cancelled)) => {
                let at = Some(at);
                return Err(EmbossCause::Interrupted { profile, at, why });
            }
            Err(e) => return Err(EmbossCause::Fit(e)),
        };
        if side == Side::Falls {
            out.windows.entry(by).or_insert(at);
            out.rims.insert(id);
        } else {
            out.standing.entry(by).or_insert(at);
        }
        let mut run = (side, BTreeSet::from([e.start().id(), e.end().id()]));
        let (joins, apart): (Vec<_>, Vec<_>) = runs
            .into_iter()
            .partition(|(_, at)| !at.is_disjoint(&run.1));
        // A window beside something that stands on its rim: what is under the one is not told from what is
        // under the other.
        if joins.iter().any(|(s, _)| *s != side) {
            return Err(meets());
        }
        run.1.extend(joins.into_iter().flat_map(|(_, at)| at));
        runs = apart;
        runs.push(run);
    }
    if raised {
        return if out.standing.is_empty() {
            Ok(out)
        } else {
            Err(meets())
        };
    }
    // Sunk round something standing, the cut is made over the wall with its windows closed, each a loop of its
    // own in the wall's own face.
    if !out.standing.is_empty() {
        let own = body.face(w.face).into_iter().flat_map(Face::loops);
        let closed: BTreeSet<EdgeId> = own
            .filter(|l| l.uses().all(|u| out.rims.contains(&u.edge().id())))
            .flat_map(|l| l.uses().map(|u| u.edge().id()))
            .collect();
        if closed != out.rims {
            return Err(meets());
        }
    }
    Ok(out)
}

/// Whether `face` is on the wall's cylinder, its material on the same side: proved within `tol` over all of its own
/// length, so that one not known to be is a floor.
fn same_wall(body: &Brep, face: Face<'_>, w: &Wall, tol: f64) -> bool {
    let (Some((o, axis, r, outside)), Surface::Cylinder(c)) =
        (cylinder_of(body, face.id()), face.surface())
    else {
        return false;
    };
    // The heights of a cylinder's uv are lengths from its origin along its axis, against it where the cylinder is
    // reversed, and the box of a face's holds its trims themselves, not the edges they may stand off.
    let up = axis * c.sense().sign();
    outside == w.outside
        && face
            .uv_box()
            .is_some_and(|uv| apart(w, (o, up, r), (uv.min().y, uv.max().y)) <= tol)
}

/// A bound, rounded up, on how far the cylinder of radius `r` about `axis` through `o` stands off the wall's from
/// `along.0` to `along.1` along it: what its axis stands off the wall's there, whose greatest is at an end; and what
/// its circles, which lean with it, differ from the wall's in radius. The same however its axis is written, and
/// wherever the two stand: only the difference of the origins is read. Infinite where it cannot be told.
fn apart(w: &Wall, (o, axis, r): (Point3, Vec3, f64), along: (f64, f64)) -> f64 {
    let held = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let (a, b) = (held(axis), held(w.axis));
    let between = Vec3::new(
        Ivl::from(o.x) - Ivl::from(w.o.x),
        Ivl::from(o.y) - Ivl::from(w.o.y),
        Ivl::from(o.z) - Ivl::from(w.o.z),
    );
    let off = |s: f64| {
        let travel = a.map(|c| c * Ivl::from(s));
        let d = Vec3::new(
            between.x + travel.x,
            between.y + travel.y,
            between.z + travel.z,
        );
        (d.cross(b).norm() / b.norm()).hi
    };
    // A leaning circle is seen along the wall's axis as an ellipse `r` by `r cos`; `1 - cos = sin^2 / (1 + cos)`.
    let lengths = a.norm_squared() * b.norm_squared();
    let sin2 = a.cross(b).norm_squared() / lengths;
    let cos = (a.dot(b) / lengths.sqrt()).mig();
    let wide = Ivl::from(r) - Ivl::from(w.r);
    let short = wide - Ivl::from(r) * sin2 / (Ivl::from(1.0) + Ivl::from(cos));
    // The frames' other axes are square to these, and unit, to rounding.
    let frames = 8.0 * f64::EPSILON * (r + w.r);
    let all = Ivl::from(off(along.0).max(off(along.1)))
        + Ivl::from(wide.mag().max(short.mag()))
        + Ivl::from(frames);
    if all.is_finite() {
        all.hi
    } else {
        f64::INFINITY
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::TAU;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{block, cylinder};

    /// How far a cylinder stands off the wall over a length of it holds every point of it there, and is no further
    /// than radius, centre and lean together put one; and it is the same with the origin elsewhere on the axis or
    /// the axis the other way.
    #[test]
    fn a_cylinder_s_distance_from_the_wall_is_that_of_its_farthest_point() {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let (r, high) = (Length::from_mm(10.0), Length::from_mm(20.0));
        let rod = cylinder(&at, r, high, &Document::default()).unwrap().body;
        let w = Wall {
            face: rod.faces().next().unwrap().id(),
            o: Point3::ORIGIN,
            axis: Vec3::Z,
            r: 10.0,
            outside: true,
            radial: Vec3::Y,
            round: Vec3::Z.cross(Vec3::Y),
            angles: (0.0, 0.0),
        };
        for (lean, centre, r) in [
            (0.0, 0.0, 10.0),
            (0.0, 0.8e-5, 10.0 + 0.8e-5),
            (0.0, 0.8e-5, 10.0 - 0.8e-5),
            (1e-4, 0.0, 10.0),
            (1e-6, -0.3e-5, 10.0 + 0.4e-5),
            (0.1, 0.5, 9.0),
        ] {
            let (sin, cos) = fmath::sin_cos(lean);
            let axis = Vec3::new(0.0, -sin, cos);
            let (o, along) = (Point3::new(0.0, centre, 0.0), (6.0, 9.0));
            let got = apart(&w, (o, axis, r), along);
            let square = axis.cross(Vec3::X);
            let mut most = 0.0_f64;
            for k in 0..=720 {
                let (s, c) = fmath::sin_cos(f64::from(k) * TAU / 720.0);
                for h in [6.0, 7.5, 9.0] {
                    let p = o + axis * h + (Vec3::X * c + square * s) * r;
                    most = most.max((fmath::hypot(p.x, p.y) - w.r).abs());
                }
            }
            let what = format!("lean {lean}, centre {centre}, radius {r}");
            assert!(most <= got + 1e-13, "{what}: {most} past {got}");
            // the lean's ellipse and the centre's offset are at their greatest a quarter turn apart
            assert!(
                got <= most + r * lean * lean + 1e-13,
                "{what}: {got} for {most}"
            );
            for (shift, way) in [(6.0, 1.0), (-1000.0, 1.0), (6.0, -1.0)] {
                let moved = (along.0 - shift, along.1 - shift);
                let ends = if way > 0.0 {
                    moved
                } else {
                    (-moved.1, -moved.0)
                };
                let again = apart(&w, (o + axis * shift, axis * way, r), ends);
                assert!((again - got).abs() < 1e-11, "{what}: {again} for {got}");
            }
        }
    }

    /// A drift a rounding past the tolerance is told from one within it wherever the two cylinders stand: at 2^24 a
    /// coordinate is held to 2^-28, and the drift of an axis added to one there is rounded to that. The axis leans
    /// 1e-6 either way, so that the wall is passed on one side and not reached on the other.
    #[test]
    fn a_drift_past_the_tolerance_is_seen_far_from_the_origin() {
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let rod = cylinder(&at, mm(10.0), mm(20.0), &Document::default())
            .unwrap()
            .body;
        let up = (1.0 - 1e-12_f64).sqrt();
        for x in [0.0, 16_777_216.0, -16_777_216.0] {
            let o = Point3::new(x, 0.0, 0.0);
            let w = Wall {
                face: rod.faces().next().unwrap().id(),
                o,
                axis: Vec3::Z,
                r: 10.0,
                outside: true,
                radial: Vec3::Y,
                round: Vec3::Z.cross(Vec3::Y),
                angles: (0.0, 0.0),
            };
            for lean in [1e-6, -1e-6] {
                let axis = Vec3::new(lean, 0.0, up);
                let off = |to: f64| apart(&w, (o, axis, 10.0), (6.0, to));
                assert!(
                    off(10.000_25) > 1e-5,
                    "from {x}, {lean}: {}",
                    off(10.000_25)
                );
                assert!(off(9.99) <= 1e-5, "from {x}, {lean}: {}", off(9.99));
            }
            assert!(apart(&w, (o, Vec3::Z, 10.0), (6.0, 9.0)) < 1e-13);
        }
    }

    /// A patch 6 to 10 along a leaning axis is on the wall or off it whichever way its cylinder is written: `v` runs
    /// against the axis of a reversed one. From `x = -8e-6` it stands 14e-6 to 18e-6 off the wall, from `8e-6` no more
    /// than 2e-6; read the other way along, each would be the other.
    #[test]
    fn a_patch_is_read_the_same_from_a_reversed_cylinder() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let up = Vec3::new(1e-6, 0.0, (1.0 - 1e-12_f64).sqrt());
        let mut taken = Vec::new();
        for x in [-8e-6, 8e-6] {
            let o = Point3::new(x, 0.0, 0.0);
            let across = Vec3::new(up.z, 0.0, -up.x);
            let rod = cylinder(
                &Frame::new(o, -up, across).unwrap(),
                mm(10.0),
                mm(20.0),
                &doc,
            );
            let at = Frame::new(Point3::new(6.0, -3.0, -10.0), Vec3::Z, Vec3::X).unwrap();
            let cut = block(&at, [mm(6.0), mm(6.0), mm(4.0)], &doc).unwrap().body;
            let forward = boolean(
                &rod.unwrap().body,
                &cut,
                BooleanOp::Intersect,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            // the patch is the same on both sides of `y = 0`
            let mut mirrored = forward.edit();
            let across_y = Affine::reflection(Point3::ORIGIN, Vec3::Y).unwrap();
            mirrored.transform(&across_y, &doc).unwrap();
            let mirrored = mirrored.finish(&doc).unwrap().0;
            for (body, sense) in [(&forward, Sense::Forward), (&mirrored, Sense::Reversed)] {
                let (f, c) = body
                    .faces()
                    .find_map(|f| match f.surface() {
                        Surface::Cylinder(c) => Some((f, c)),
                        _ => None,
                    })
                    .unwrap();
                let v = f.uv_box().unwrap();
                assert_eq!(c.sense(), sense);
                assert!((v.min().y - 6.0).abs() < 1e-4 && (v.max().y - 10.0).abs() < 1e-4);
                let w = Wall {
                    face: f.id(),
                    o: Point3::ORIGIN,
                    axis: Vec3::Z,
                    r: 10.0,
                    outside: true,
                    radial: Vec3::X,
                    round: Vec3::Y,
                    angles: (0.0, 0.0),
                };
                taken.push((x, sense, same_wall(body, f, &w, 1e-5)));
            }
        }
        assert_eq!(
            taken,
            [
                (-8e-6, Sense::Forward, false),
                (-8e-6, Sense::Reversed, false),
                (8e-6, Sense::Forward, true),
                (8e-6, Sense::Reversed, true),
            ]
        );
    }
}
