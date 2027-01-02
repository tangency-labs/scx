// Written for solidcorex. Apache-2.0.
//! Shells beside rounds that end on each other on a wall that is neither flat nor a ball (issue 2830).
//!
//! - **The oval post**: an oval with half axes 18 and 10, 30 high, joined to a post of radius 9, 20 high,
//!   its axis at (14, 6); the two uprights between them and the edge along the lower post's top rounded
//!   0.3. The oval's seam, at x 18, cuts the round on that top in two.
//! - **The egg**: a block 50 by 50 by 40 with half an ellipse, 12 by 15, turned about z hollowed out at its
//!   middle, and a square duct 9 by 9 from z 2 to its top; the four edges between the two rounded.
//!
//! **Volumes.** A shell is the solid less the one inside it, or the one outside it less the solid. That
//! other solid is built by itself: every size moved, joined or cut there, and the sharp edges rounded at the
//! radius that goes with it. No round is taken off a body on that way.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Proofs};
use scx_brep::{Brep, Edge, EdgeId, Face, FaceId};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::foot_over_a_seam::{stands, under};
use crate::sc_b11::{blended, face_at, mm, vol, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// How far a volume may be off, as a part of it: the stored rounds' own fits.
const FIT: f64 = 1e-7;

const fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn arc([major, minor]: [Vec2; 2], start: Point2, end: Point2) -> Segment {
    Segment::Ellipse {
        centre: Point2::ORIGIN,
        major,
        ratio: minor.length() / major.length(),
        start,
        end,
        sense: Sense::Forward,
    }
}

/// `body` with its walls that are not flat moved by `by`.
fn grown(body: Brep, by: f64) -> Brep {
    if by == 0.0 {
        return body;
    }
    let walls: Vec<_> = body
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| (f.id(), mm(by)))
        .collect();
    with_cx(|cx| offset_faces(&body, &walls, Join::Extend, cx))
        .unwrap()
        .body
}

/// `body` with every edge between a curved wall that is no cylinder (the oval, the egg) and a face `beside`
/// takes rounded `r`.
fn rounded(body: &Brep, beside: impl Fn(&Surface) -> bool, r: f64) -> Brep {
    let edges = beside_the_wall(body, beside);
    blended(body, edges, Size::Radius(mm(r)), Section::Circle)
}

/// The edges [`rounded`] rounds.
fn beside_the_wall(body: &Brep, beside: impl Fn(&Surface) -> bool) -> Vec<EdgeId> {
    let wall = |f: &Surface| !matches!(f, Surface::Plane(_) | Surface::Cylinder(_));
    let edges = body.edges().filter(|e| {
        let on: Vec<&Surface> = e
            .fins()
            .filter_map(|n| body.face(n.face).map(Face::surface))
            .collect();
        matches!(on[..], [a, b] if (wall(a) && beside(b)) || (wall(b) && beside(a)))
    });
    edges.map(Edge::id).collect()
}

/// The oval post with every wall `by` farther out, its foot left at z 0, rounded `r`.
fn oval_post(by: f64, r: f64) -> Brep {
    let axes = [Vec2::new(18.0, 0.0), Vec2::new(0.0, 10.0)];
    let (left, right) = (at(-18.0, 0.0), at(18.0, 0.0));
    let sharp = |cx: &mut Cx<'_>| {
        let rim = vec![arc(axes, right, left), arc(axes, left, right)];
        let region = Region::new(rim, vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(30.0 + by));
        scx_make::extrude_joined(&region, &[vec![true, true]], &Frame::WORLD, span, cx)
            .unwrap()
            .body
    };
    let oval = grown(with_cx(sharp), by);
    let body = with_cx(|cx| {
        let axis = Frame::new(Point3::new(14.0, 6.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let post = scx_make::cylinder(&axis, mm(9.0 + by), mm(20.0 + by), cx).unwrap();
        boolean(&oval, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let top = 20.0 + by;
    let post = |f: &Surface| match f {
        Surface::Plane(p) => (p.frame().origin().z - top).abs() < 1e-9,
        f => matches!(f, Surface::Cylinder(_)),
    };
    rounded(&body, post, r)
}

/// The block with an egg hollowed out, its seam turned by so many degrees, and the duct; every wall moved
/// out of the solid by `by`, the four edges rounded `r`.
fn egg_and_duct(seam: f64, by: f64, r: f64) -> Brep {
    rounded(&sharp_egg(seam, by), is_duct, r)
}

/// [`egg_and_duct`] with its edges sharp.
fn sharp_egg(seam: f64, by: f64) -> Brep {
    let cuboid = |half: f64, z: [f64; 2], cx: &mut Cx<'_>| {
        let frame = Frame::new(Point3::new(-half, -half, z[0]), Vec3::Z, Vec3::X).unwrap();
        let size = [2.0 * half, 2.0 * half, z[1] - z[0]].map(mm);
        scx_make::block(&frame, size, cx).unwrap().body
    };
    let (sin, cos) = scx_num::fmath::sin_cos(seam.to_radians());
    let egg = with_cx(|cx| {
        let axes = [Vec2::new(0.0, 15.0), Vec2::new(-12.0, 0.0)];
        let (low, high) = (at(0.0, -15.0), at(0.0, 15.0));
        let rim = vec![arc(axes, low, high), Segment::line(high, low)];
        let region = Region::new(rim, vec![], cx.doc.resolution()).unwrap();
        // the sketch's y is the axis the egg is turned about
        let sketch = Frame::new(
            Point3::ORIGIN,
            Vec3::new(sin, -cos, 0.0),
            Vec3::new(cos, sin, 0.0),
        );
        scx_make::revolve(&region, &sketch.unwrap(), scx_make::Turn::Full, cx)
            .unwrap()
            .body
    });
    let egg = grown(egg, -by);
    with_cx(|cx| {
        let block = cuboid(25.0 + by, [-20.0 - by, 20.0 + by], cx);
        let duct = cuboid(4.5 - by, [2.0, 32.0], cx);
        let hollow = boolean(&block, &egg, BooleanOp::Subtract, cx).unwrap();
        boolean(&hollow.body, &duct, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// Whether `f` is a wall of the duct.
fn is_duct(f: &Surface) -> bool {
    let Surface::Plane(p) = f else { return false };
    let (n, o) = (p.frame().z().as_vec(), p.frame().origin().to_vec());
    n.z.abs() < 0.5 && n.dot(o).abs() < 10.0
}

fn shelled(body: &Brep, open: &[FaceId], by: f64, proofs: Proofs, tag: &str) -> Brep {
    under(proofs, |cx| shell(body, open, mm(by), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
        .body
}

/// Open below. Wider than the round, thinner than it, and outward, where the rounds shrink.
#[test]
fn an_oval_post_with_rounded_uprights_is_shelled() {
    for (by, r) in [(-1.5, 0.3), (-0.5, 1.0), (1.0, 1.5)] {
        let body = oval_post(0.0, r);
        let want = (vol(&body) - vol(&oval_post(by, r - by))).abs();
        for proofs in BOTH {
            let tag = format!("oval by {by} {proofs:?}");
            let foot = face_at(&body, [-10.0, 0.0, 0.0]);
            let made = shelled(&body, &[foot], by, proofs, &tag);
            stands(&made, want, FIT, &tag);
        }
    }
}

/// Closed, the wall thinner than the rounds, inward and outward, the egg's seam in a round or beside one.
#[test]
fn a_wall_thinner_than_the_rounds_beside_an_egg_is_shelled() {
    for (seam, by, r) in [(0.0, -0.25, 0.3), (30.0, -0.25, 0.3), (0.0, 0.5, 0.3)] {
        let body = egg_and_duct(seam, 0.0, r);
        let want = (vol(&body) - vol(&egg_and_duct(seam, by, r + by))).abs();
        for proofs in BOTH {
            let tag = format!("egg seam {seam} by {by} {proofs:?}");
            stands(&shelled(&body, &[], by, proofs, &tag), want, FIT, &tag);
        }
    }
}

/// Rounds of 1 that grow to 1.25 outward. Under Prove the rounds are made again on fits whose surface can't be
/// continued past the corner as far as the mitre's search takes it: refused, naming that, and no internal
/// error. Under Sample the shell builds. The part itself is rounded under Sample: on the fits of Prove its
/// shell builds in both.
#[test]
fn rounds_beside_an_egg_that_cannot_run_on_past_their_corner_are_refused_by_name() {
    let (by, r) = (0.25, 1.0);
    let sharp = sharp_egg(0.0, 0.0);
    let ask = BlendAsk {
        edges: beside_the_wall(&sharp, is_duct),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let body = under(Proofs::Sample, |cx| blend(&sharp, &[ask], cx))
        .unwrap()
        .done
        .body;
    let want = (vol(&body) - vol(&egg_and_duct(0.0, by, r + by))).abs();
    let tag = "egg, 1 and 0.25 out";
    stands(
        &shelled(&body, &[], by, Proofs::Sample, tag),
        want,
        FIT,
        tag,
    );
    let e = under(Proofs::Prove, |cx| {
        shell(&body, &[], mm(by), Join::Extend, cx)
    })
    .unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
    assert!(format!("{e:?}").contains("NetEnds"), "{e:?}");
}
