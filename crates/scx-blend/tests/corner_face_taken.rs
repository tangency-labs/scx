// Written for solidcorex. Apache-2.0.

//! Row `PF8547`: a corner's small face used up whole by the rounds of its edges
//! (`crate::corner_face`; the case lab's `box_sphere_cap`).
//!
//! Truth: every edge of a convex part rounded at `s` leaves what a ball of radius `s` inside it
//! reaches. Where the ball resting on a cube corner's three sides lies wholly inside the face
//! that cuts the corner off, that is the cube's own rounded body: `a^3 + 6 a^2 s + 3 pi a s^2 +
//! 4/3 pi s^3` with `a = 20 - 2 s`. For a centred ball of radius `R` it is so from
//! `R = s + sqrt(3) (10 - s)` up.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn cube(cx: &mut Cx<'_>) -> Brep {
    scx_make::block(&at(-10.0, -10.0, -10.0), [mm(20.0); 3], cx)
        .unwrap()
        .body
}

/// The cube of side 20 about the origin and the ball of radius `r` about `c` in common.
fn capped(r: f64, c: [f64; 3]) -> Brep {
    with(Proofs::Prove, true, |cx| {
        let ball = scx_make::sphere(&at(c[0], c[1], c[2]), mm(r), cx).unwrap();
        boolean(&cube(cx), &ball.body, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    })
}

/// The cube less its corner at `(10, 10, 10)` past the plane `x + y + z = 30 - t`.
fn cut(t: f64) -> Brep {
    with(Proofs::Prove, true, |cx| {
        let n = Vec3::new(1.0, 1.0, 1.0) / 3f64.sqrt();
        let x = Vec3::new(1.0, -1.0, 0.0) / 2f64.sqrt();
        let y = n.cross(x);
        let foot = Point3::ORIGIN + n * ((30.0 - t) / 3f64.sqrt()) - x * 20.0 - y * 20.0;
        let tool = scx_make::block(&Frame::new(foot, n, x).unwrap(), [mm(40.0); 3], cx).unwrap();
        boolean(&cube(cx), &tool.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The edges between two faces: a ball's or cone's own seam is none to round.
fn edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            on.len() == 2 && on[0] != on[1]
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(b: &Brep, s: f64, proofs: Proofs, promotes: bool) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: edges(b),
        size: Size::Radius(mm(s)),
        section: Section::Circle,
    };
    with(proofs, promotes, |cx| blend(b, &[ask], cx))
}

/// The volume of the cube of side 20 with every edge rounded at `s`.
fn whole(s: f64) -> f64 {
    let a = 20.0 - 2.0 * s;
    a * a * a + 6.0 * a * a * s + 3.0 * PI * a * s * s + 4.0 / 3.0 * PI * s * s * s
}

/// The size of the centred ball at which its patch on a corner is a point.
fn limit(s: f64) -> f64 {
    s + 3f64.sqrt() * (10.0 - s)
}

fn clean(b: &Brep, what: &str) {
    let full = with(Proofs::Prove, true, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap()
    });
    assert_eq!(full.class, Class::Solid, "{what}");
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
}

fn gone(got: &Blended) -> Vec<Removal> {
    got.done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect()
}

/// `got` is the cube with every edge rounded at `s`: 6 planes, 12 cylinders and 8 balls of
/// radius `s`, each about the one point its three cylinders' axes meet in, so that it is tangent to
/// all three all along.
fn is_rounded_cube(got: &Blended, s: f64, within: f64, faces: usize, what: &str) {
    let out = &got.done.body;
    clean(out, what);
    let v = vol(out);
    assert!((v - whole(s)).abs() <= within, "{what}: {v}");
    assert_eq!(out.faces().count(), 26, "{what}");
    let (mut balls, mut rounds) = (0, 0);
    for f in out.faces() {
        let on_axis = |p: Point3, k: usize| (p.to_array()[k].abs() - (10.0 - s)).abs() < 1e-9;
        match f.surface() {
            Surface::Sphere(b) => {
                balls += 1;
                assert!((b.radius().mm() - s).abs() < 1e-9, "{what}");
                let o = b.frame().origin();
                assert!((0..3).all(|k| on_axis(o, k)), "{what}: {o:?}");
            }
            Surface::Cylinder(c) => {
                rounds += 1;
                assert!((c.radius().mm() - s).abs() < 1e-9, "{what}");
                let z = Vec3::from(c.frame().z()).to_array();
                let o = c.frame().origin();
                assert!(
                    (0..3).all(|k| z[k].abs() > 0.5 || on_axis(o, k)),
                    "{what}: {o:?}"
                );
            }
            Surface::Plane(_) => {}
            other => panic!("{what}: {other:?}"),
        }
    }
    assert_eq!((balls, rounds), (8, 12), "{what}");
    assert_eq!(gone(got).len(), faces, "{what}");
}

/// At the size where the ball's patch is a point, a hair either side of it within rounding, and at
/// every size above to where the ball leaves the cube (`10 sqrt 3`), the body is the rounded cube.
#[test]
fn a_balls_corners_are_one_ball_from_the_exact_size_up() {
    for (s, d) in [
        (1.0, 0.0),
        (1.0, 1e-9),
        (1.0, 0.012),
        (1.0, 0.7),
        (2.0, 0.0),
        (4.0, 0.3),
    ] {
        let b = capped(limit(s) + d, [0.0; 3]);
        for p in BOTH {
            let what = format!("s {s} d {d} {p:?}");
            let got = rounded(&b, s, p, true).unwrap_or_else(|e| panic!("{what}: {e}"));
            is_rounded_cube(&got, s, 1e-7, 8, &what);
        }
    }
}

/// Short of that size by `d`, the centres of the balls at the patch's corners stand `sqrt(6) d` apart. Up to twice
/// the resolution, 1e-5 mm, two vertices there are one, and the patch is left out with a record that holds the
/// volume moved; farther apart it is there, and the body goes on from one to the other.
#[test]
fn a_balls_patch_is_left_out_where_its_balls_are_one_vertex_apart() {
    // the first size kept, `one * 1.001`, takes minutes to build: `corner_face`'s own test reads it
    let one = 2e-5 / 6f64.sqrt();
    for (d, left) in [
        (2.7e-7, false),
        (5e-6, false),
        (one * 0.999, false),
        (1e-3, true),
    ] {
        let b = capped(limit(1.0) - d, [0.0; 3]);
        let what = format!("short by {d}");
        let got = rounded(&b, 1.0, Proofs::Sample, true).unwrap_or_else(|e| panic!("{what}: {e}"));
        let out = &got.done.body;
        if left {
            clean(out, &what);
            assert_eq!(out.faces().count(), 74, "{what}");
            assert!(gone(&got).is_empty(), "{what}");
            // the volume is continuous there: the corner balls stand `sqrt(3) d` off
            let short = whole(1.0) - vol(out);
            assert!(
                short > 0.0 && short < 8.0 * TAU * 3f64.sqrt() * d,
                "{what}: {short}"
            );
        } else {
            is_rounded_cube(&got, 1.0, 1e-7, 8, &what);
            assert_eq!(gone(&got), vec![Removal::Collapsed; 8], "{what}");
            let held: Vec<_> = out.removed().iter().map(|r| r.bound).collect();
            assert_eq!(held.len(), 8, "{what}");
            // each corner of the exact body is less than this short of the ball's
            assert!(
                held.iter().all(|&h| h >= FRAC_PI_2 * 3f64.sqrt() * d),
                "{what}: {held:?}"
            );
        }
    }
}

/// A plane cut `t` deep is used up from `s = t / (3 - sqrt 3)`, `0.789 t`: the rule is no ball's.
#[test]
fn a_plane_cuts_corner_is_one_ball_from_its_own_size_up() {
    for t in [1.0, 2.0] {
        let b = cut(t);
        let least = t / (3.0 - 3f64.sqrt());
        for s in [least * (1.0 + 1e-15), least + 1e-3, least + 1.0] {
            for p in BOTH {
                let what = format!("t {t} s {s} {p:?}");
                let got = rounded(&b, s, p, true).unwrap_or_else(|e| panic!("{what}: {e}"));
                is_rounded_cube(&got, s, 1e-7, 1, &what);
            }
        }
        // short of it some of the cut is left
        let got = rounded(&b, least - 0.05, Proofs::Sample, true).unwrap();
        assert!(gone(&got).is_empty());
        assert!(vol(&got.done.body) < whole(least - 0.05));
    }
}

/// A cone round the cube's upright axis cuts its four top corners off.
#[test]
fn a_cones_corners_are_one_ball() {
    let b = with(Proofs::Prove, true, |cx| {
        let cone = scx_make::cone(&at(0.0, 0.0, -11.0), [mm(35.0), mm(13.0)], mm(22.0), cx);
        boolean(&cube(cx), &cone.unwrap().body, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    assert_eq!(b.faces().count(), 10);
    for p in BOTH {
        let what = format!("{p:?}");
        let got = rounded(&b, 1.0, p, true).unwrap_or_else(|e| panic!("{what}: {e}"));
        is_rounded_cube(&got, 1.0, 1e-7, 4, &what);
    }
}

/// On nets the faces are read as the ball and planes they are, where that is allowed.
#[test]
fn a_nets_corners_are_one_ball_where_promoted() {
    for (b, faces) in [
        (capped(limit(1.0), [0.0; 3]), 8),
        (capped(16.6, [0.0; 3]), 8),
        (cut(1.0), 1),
    ] {
        let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let b = nurbs_twin_of(&b, &all).unwrap().body;
        for p in BOTH {
            let what = format!("{faces} {p:?}");
            let got = rounded(&b, 1.0, p, true).unwrap_or_else(|e| panic!("{what}: {e}"));
            is_rounded_cube(&got, 1.0, 1e-7, faces, &what);
        }
        let off = rounded(&b, 1.0, Proofs::Sample, false);
        assert!(
            matches!(off, Err(InsertError::CornerSolve { .. })),
            "{faces}: not promoted"
        );
    }
}

/// A ball off centre: each corner by its own distance. The ball about `(0.1, 0.1, 0.1)` of 16.6
/// lies round the corner ball at `(9, 9, 9)` (`8.9 sqrt 3 = 15.415` from its centre, under 15.6)
/// and not round the one at `(-9, -9, -9)` (15.762).
#[test]
fn each_corner_goes_by_its_own_size() {
    let b = capped(16.6, [0.1; 3]);
    for p in BOTH {
        let got = rounded(&b, 1.0, p, true).unwrap_or_else(|e| panic!("{p:?}: {e}"));
        let out = &got.done.body;
        clean(out, "off centre");
        let at_corner = |sign: f64| {
            let c = Point3::new(9.0 * sign, 9.0 * sign, 9.0 * sign);
            out.faces()
                .filter(|f| {
                    matches!(f.surface(), Surface::Sphere(s)
                    if (s.radius().mm() - 1.0).abs() < 1e-9 && (s.frame().origin() - c).length() < 1e-9)
                })
                .count()
        };
        assert_eq!((at_corner(1.0), at_corner(-1.0)), (1, 0), "{p:?}");
        // the four corners on the ball's far side keep their patches
        assert_eq!(gone(&got), vec![Removal::Rounded; 4], "{p:?}");
        assert_eq!(out.faces().count(), 50, "{p:?}");
        assert!(vol(out) < whole(1.0));
    }
}

/// Another solid standing in the space the cut leaves: the corner is not closed over it.
#[test]
fn a_corner_another_solid_stands_in_is_not_closed() {
    let b = cut(6.0);
    let all = edges(&b);
    let two = with(Proofs::Prove, true, |cx| {
        let small = scx_make::block(&at(9.4, 9.4, 9.4), [mm(0.3); 3], cx).unwrap();
        boolean(&b, &small.body, BooleanOp::Union, cx).unwrap().body
    });
    let ask = |edges: Vec<EdgeId>| BlendAsk {
        edges,
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    let alone = with(Proofs::Sample, true, |cx| blend(&b, &[ask(all)], cx)).unwrap();
    assert!((vol(&alone.done.body) - whole(5.0)).abs() < 1e-7);
    let long: Vec<EdgeId> = two
        .edges()
        .filter(|e| (e.end().point() - e.start().point()).length() > 1.0)
        .map(scx_brep::Edge::id)
        .collect();
    let got = with(Proofs::Sample, true, |cx| blend(&two, &[ask(long)], cx));
    assert!(
        matches!(got, Err(InsertError::TooLarge { .. })),
        "{:?}",
        got.map(|g| vol(&g.done.body))
    );
}
