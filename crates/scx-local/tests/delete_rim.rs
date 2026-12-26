// Written for solidcorex. Apache-2.0.
//! A flat deleted from a round bar gives the bar back with the same edges wherever the bar
//! stands: no vertex is left where the kept and the grown arc of one circle meet, and the ones
//! that are corners, or a split the caller made, stay. Two arcs that make up a whole rim the
//! wall's seam ends on are left as two on a cylinder where their pcurves differ, everywhere
//! alike; on a cone whose other rim is whole they close.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;

use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::delete_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// Runs `f` with a context under `proofs`.
fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (d, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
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

/// Upright on z = 0, its x axis (where a round wall has its seam) the other way from +x.
fn upright(x: f64) -> Frame {
    Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::new(-1.0, 0.0, 0.0)).unwrap()
}

fn cylinder(x: f64, r: f64) -> Brep {
    let mut p = PlainCx::new();
    let made = scx_make::cylinder(&upright(x), mm(r), mm(17.0), &mut p.cx(&doc()));
    made.unwrap().body
}

/// `b` less what lies past `d` from the z axis in the direction at angle `a` about it.
fn flat(b: &Brep, d: f64, a: f64) -> Brep {
    let (n, t) = (
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
        Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0),
    );
    let f = Frame::new(
        Point3::ORIGIN + n * d - t * 40.0 - Vec3::Z * 40.0,
        Vec3::Z,
        n,
    )
    .unwrap();
    let size = [40.0, 80.0, 80.0].map(mm);
    let tool = scx_make::block(&f, size, &mut PlainCx::new().cx(&doc()));
    with_cx(|cx| boolean(b, &tool.unwrap().body, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The plane face of `b` square to the direction at angle `a` about z, on that side.
fn flat_at(b: &Brep, a: f64) -> FaceId {
    let n = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    let mut found = b.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs() > 1.0 - 1e-9)
            && f.uses()
                .all(|u| (u.start().point() - Point3::ORIGIN).dot(n) > 0.0)
    });
    let f = found.next().unwrap();
    assert!(found.next().is_none());
    f.id()
}

/// `b` scaled, then turned about a skew axis, then moved along another.
fn placed(b: &Brep, scale: f64, angle: f64, d: f64) -> Brep {
    let mut draft = b.edit();
    for map in [
        Affine::uniform_scaling(Point3::ORIGIN, scale).unwrap(),
        Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), angle).unwrap(),
        Affine::translation(Vec3::new(d, -0.35 * d, 1.1 * d)),
    ] {
        draft.transform(&map, &doc()).unwrap();
    }
    draft.finish(&doc()).unwrap().0
}

/// Every edge used twice, a solid with nothing found by the full check, and `want` mm3.
fn sound(b: &Brep, want: f64, of: &str) {
    for e in b.edges() {
        // a pole's own edge has the one use
        let uses = if matches!(e.shape(), EdgeShape::Collapsed) {
            1
        } else {
            2
        };
        assert_eq!(e.fins().len(), uses, "{of}");
    }
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid, "{of}: {found:?}");
    let v = vol(b);
    assert!((v - want).abs() <= 1e-9 * want, "{of}: {v}, not {want}");
}

/// The area a flat `d` from the centre takes off a disc of radius `r`.
fn segment(r: f64, d: f64) -> f64 {
    r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
}

/// The flat of a bar at `(name, body with the flat at +x, faces, edges, vertices, volume)`,
/// deleted at 60 places in each mode.
fn everywhere(name: &str, cut: &Brep, want: [usize; 3], volume: f64) {
    let gone = flat_at(cut, 0.0);
    let mut wrong = Vec::new();
    for scale in [0.25, 1.0, 4.0] {
        for angle in [0.0, 0.23, -0.47, 1.9] {
            for d in [0.0, 17.3, 4_100.0, 630_000.0, 1_000_000.0] {
                let b = placed(cut, scale, angle, d);
                assert_eq!(counts(&b), counts(cut));
                for proofs in BOTH {
                    let of = format!("{name} x{scale} turned {angle} moved {d} {proofs:?}");
                    let made = under(proofs, |cx| delete_faces(&b, &[gone], cx));
                    let body = made.unwrap_or_else(|e| panic!("{of}: {e:?}")).body;
                    sound(&body, volume * scale * scale * scale, &of);
                    if counts(&body) != want {
                        wrong.push((of, counts(&body)));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "want {want:?}, {} not: {wrong:#?}",
        wrong.len()
    );
}

/// `whole` with one rim in two arcs.
fn one_split(whole: &Brep) -> [usize; 3] {
    let [f, e, v] = counts(whole);
    [f, e + 1, v + 1]
}

#[test]
fn a_cylinder_s_flat_deleted_is_the_same_everywhere() {
    let whole = cylinder(0.0, 11.0);
    let full = PI * 121.0 * 17.0;
    everywhere("cylinder", &flat(&whole, 9.0, 0.0), one_split(&whole), full);
}

#[test]
fn a_flat_deleted_beside_another_leaves_no_vertex_on_the_rims() {
    let whole = cylinder(0.0, 11.0);
    let other = flat(&whole, 8.0, PI);
    let left = (PI * 121.0 - segment(11.0, 8.0)) * 17.0;
    everywhere("two flats", &flat(&other, 9.0, 0.0), [4, 6, 4], left);
}

fn cone() -> (Brep, f64) {
    let (radii, h) = ([11.0, 7.0].map(mm), mm(12.0));
    let made = scx_make::cone(&upright(0.0), radii, h, &mut PlainCx::new().cx(&doc()));
    (made.unwrap().body, PI * 4.0 * (121.0 + 77.0 + 49.0))
}

#[test]
fn a_cone_s_flat_deleted_is_the_same_everywhere() {
    let (whole, full) = cone();
    everywhere("cone", &flat(&whole, 6.0, 0.0), counts(&whole), full);
}

/// Over the lower rim alone, ending in a hyperbola on the wall: one arc grows over the gap.
#[test]
fn a_cone_s_flat_over_one_rim_deleted_gives_the_whole_rim_everywhere() {
    let (whole, full) = cone();
    everywhere("cone, low", &flat(&whole, 9.0, 0.0), counts(&whole), full);
}

/// What a flat `d` from the axis takes off a taper of radii 11 below and 10 above, 17 high,
/// crossing both rims: the segments' areas over the height, in closed form.
fn off_a_taper(d: f64) -> f64 {
    let to = |r: f64| {
        let half = (r * r - d * d).sqrt();
        fmath::powi(r, 3) / 3.0 * fmath::acos(d / r) - 2.0 / 3.0 * d * r * half
            + fmath::powi(d, 3) / 3.0 * fmath::ln(r + half)
    };
    (to(11.0) - to(10.0)) * 17.0
}

/// A flat that just touches a taper's smaller rim, beside one that crosses it: the wall's two
/// parts meet in a point there, and both rims close again wherever the part stands.
#[test]
fn a_taper_s_flat_that_touches_the_small_rim_is_deleted_everywhere() {
    let made = with_cx(|cx| scx_make::cone(&upright(0.0), [mm(11.0), mm(10.0)], mm(17.0), cx));
    let side = core::f64::consts::FRAC_PI_2;
    let left = flat(&made.unwrap().body, 9.5, side);
    let volume = PI * 17.0 / 3.0 * (121.0 + 110.0 + 100.0) - off_a_taper(9.5);
    everywhere("touching", &flat(&left, 10.0, 0.0), counts(&left), volume);
}

/// PF7952: the flat that touches the small rim alone, its point on the wall's seam and opposite
/// it. The wall goes whole round again and takes its seam at the point.
#[test]
fn a_taper_s_only_flat_that_touches_the_small_rim_is_deleted_everywhere() {
    let volume = PI * 17.0 / 3.0 * (121.0 + 110.0 + 100.0);
    for turned in [0.0, PI] {
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::Z,
            Vec3::new(-fmath::cos(turned), 0.0, 0.0),
        );
        let made = with_cx(|cx| scx_make::cone(&f.unwrap(), [mm(11.0), mm(10.0)], mm(17.0), cx));
        let whole = made.unwrap().body;
        everywhere("alone", &flat(&whole, 10.0, 0.0), counts(&whole), volume);
    }
}

/// PF7953: the touching flat meets the next one along an edge, on either side of it: the next
/// flat and the lower end run on to their corner. A taper of radii 12 and 5, 17 high, less
/// `x > 5` and `y > 4.75` (or `y < -4.75`); the volume left by the other flat is the taper's
/// less its segments' over the height.
#[test]
fn a_taper_s_touching_flat_that_meets_the_next_is_deleted_everywhere() {
    let made = with_cx(|cx| scx_make::cone(&upright(0.0), [mm(12.0), mm(5.0)], mm(17.0), cx));
    let whole = made.unwrap().body;
    // The segments' areas over the radius, in closed form, and the taper's 17 / 7 mm of height
    // to each of radius.
    let to = |r: f64| {
        let (d, half) = (4.75, (r * r - 4.75 * 4.75).sqrt());
        fmath::powi(r, 3) / 3.0 * fmath::acos(d / r) - 2.0 / 3.0 * d * r * half
            + fmath::powi(d, 3) / 3.0 * fmath::ln(r + half)
    };
    let volume = PI * 17.0 / 3.0 * (144.0 + 60.0 + 25.0) - (to(12.0) - to(5.0)) * 17.0 / 7.0;
    assert!((volume - 3_328.900_379_904_7).abs() < 1e-9, "{volume}");
    for side in [PI / 2.0, -PI / 2.0] {
        let left = flat(&whole, 4.75, side);
        everywhere("meeting", &flat(&left, 5.0, 0.0), counts(&left), volume);
    }
}

#[test]
fn a_ball_cap_s_flat_deleted_gives_a_whole_rim_everywhere() {
    let ball = scx_make::sphere(&upright(0.0), mm(11.0), &mut PlainCx::new().cx(&doc()));
    let f = Frame::new(Point3::new(-20.0, -20.0, 3.0), Vec3::Z, Vec3::X).unwrap();
    let over = scx_make::block(&f, [40.0; 3].map(mm), &mut PlainCx::new().cx(&doc()));
    let (ball, over) = (ball.unwrap().body, over.unwrap().body);
    let whole = with_cx(|cx| boolean(&ball, &over, BooleanOp::Intersect, cx));
    let whole = whole.unwrap().body;
    let full = PI * 64.0 * (33.0 - 8.0) / 3.0;
    everywhere("ball cap", &flat(&whole, 7.0, 0.0), counts(&whole), full);
}

/// The next flat starts where the deleted one ended: that vertex is its corner and stays, and
/// only the far one goes.
#[test]
fn a_corner_of_the_next_flat_stays() {
    // Chords over 80 degrees each, one from -80 to 0, the next from 0 to 80.
    let (half, r) = (PI * 2.0 / 9.0, 11.0);
    let d = r * fmath::cos(half);
    let next = flat(&cylinder(0.0, r), d, half);
    let both = flat(&next, d, -half);
    let gone = flat_at(&both, -half);
    assert_eq!(counts(&both)[0], counts(&next)[0] + 1);
    let want = (PI * r * r - segment(r, d)) * 17.0;
    for (scale, angle, m) in [(1.0, 0.0, 0.0), (1.0, 0.23, 630_000.0), (0.25, -0.47, 1e6)] {
        let b = placed(&both, scale, angle, m);
        for proofs in BOTH {
            let of = format!("x{scale} turned {angle} moved {m} {proofs:?}");
            let made = under(proofs, |cx| delete_faces(&b, &[gone], cx)).unwrap();
            sound(&made.body, want * scale * scale * scale, &of);
            assert_eq!(counts(&made.body), counts(&next), "{of}");
        }
    }
}

/// Two walls of one radius on axes `apart` meet in two edges; a flat over one of them is
/// deleted, and both rims come back in two arcs of two circles, never one.
#[test]
fn arcs_of_two_circles_close_together_stay_two() {
    for apart in [0.5, 0.05] {
        let (a, b) = (cylinder(0.0, 11.0), cylinder(apart, 11.0));
        let lens = with_cx(|cx| boolean(&a, &b, BooleanOp::Intersect, cx));
        let lens = lens.unwrap().body;
        let cut = flat(&lens, 9.0, PI / 2.0);
        let gone = flat_at(&cut, PI / 2.0);
        let want = 2.0 * segment(11.0, apart / 2.0) * 17.0;
        for (scale, angle, m) in [(1.0, 0.0, 0.0), (1.0, 0.23, 630_000.0)] {
            let b = placed(&cut, scale, angle, m);
            for proofs in BOTH {
                let of = format!("{apart} apart, moved {m} {proofs:?}");
                let made = under(proofs, |cx| delete_faces(&b, &[gone], cx));
                let made = made.unwrap_or_else(|e| panic!("{of}: {e:?}"));
                sound(&made.body, want, &of);
                assert_eq!(counts(&made.body), counts(&lens), "{of}");
            }
        }
    }
}

/// A split of the rim the caller made, away from the flat, is not the delete's to join.
#[test]
fn a_split_of_the_rim_away_from_the_flat_stays() {
    let whole = cylinder(0.0, 11.0);
    let cut = flat(&whole, 9.0, 0.0);
    let gone = flat_at(&cut, 0.0);
    // The top rim's first quarter from its seam (on -x), cut half way.
    let (rim, t) = cut
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                interval,
            } if e.start().point().z > 16.0 && e.end().point().z > 16.0 => {
                Some((e.id(), interval.mid()))
            }
            _ => None,
        })
        .unwrap();
    let mut d = cut.edit();
    let (v, _) = d.split_edge(rim, t).unwrap();
    let split = d.finish(&doc()).unwrap().0;
    let [f, e, n] = counts(&whole);
    for m in [0.0, 630_000.0] {
        let b = placed(&split, 1.0, 0.23, m);
        for proofs in BOTH {
            let made = under(proofs, |cx| delete_faces(&b, &[gone], cx)).unwrap();
            sound(&made.body, PI * 121.0 * 17.0, "split");
            assert_eq!(
                counts(&made.body),
                [f, e + 1, n + 1],
                "moved {m} {proofs:?}"
            );
            assert!(!made.changes.vertices.kept(v).is_empty());
        }
    }
}
