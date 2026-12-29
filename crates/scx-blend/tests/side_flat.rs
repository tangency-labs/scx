// Written for solidcorex. Apache-2.0.
//! A round in the corner between two wings, one's underside level and the other's level for 2 and
//! then a plane falling away: the rail over the step runs past its short edge, and the round ends
//! on the level plane (rows `PF7332` and `PF7333`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use crate::sc::{mm, vol};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
/// The round's radius.
const R: f64 = 3.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The side view over `(u, z)` through `ring`, extruded 10 from `frame`.
fn slab(ring: &[[f64; 2]], frame: &Frame) -> Brep {
    let doc = Document::default();
    let p: Vec<_> = ring.iter().map(|&[u, z]| Point2::new(u, z)).collect();
    let n = p.len();
    let ring = (0..n)
        .map(|i| Segment::line(p[i], p[(i + 1) % n]))
        .collect();
    let region = Region::new(ring, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

/// The box `(-5..5)^2 x 0..10` with a wing 10 long on its faces at `x = 5` and `y = 5`, the
/// underside of one level and of the other falling by `d` degrees from 2 out; the falling one
/// is the wing along `y`, or along `x` where `along_x`.
fn wings(d: f64, along_x: bool) -> Brep {
    let low = -8.0 * fmath::tan(d.to_radians());
    let flat = [[-5.0, 0.0], [15.0, 0.0], [15.0, 10.0], [-5.0, 10.0]];
    let step = [
        [5.0, 0.0],
        [7.0, 0.0],
        [15.0, low],
        [15.0, 10.0],
        [5.0, 10.0],
    ];
    let on_x = Frame::new(Point3::new(0.0, 5.0, 0.0), -Y, X).unwrap();
    let on_y = Frame::new(Point3::new(-5.0, 0.0, 0.0), X, Y).unwrap();
    let (level, falling) = if along_x { (on_y, on_x) } else { (on_x, on_y) };
    with_cx(|cx| {
        boolean(
            &slab(&flat, &level),
            &slab(&step, &falling),
            BooleanOp::Union,
            cx,
        )
        .unwrap()
        .body
    })
}

/// `b` with every face a net.
fn nets(b: &Brep) -> Brep {
    let mut faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    faces.sort_unstable();
    scx_bodyq::nurbs_twin_of(b, &faces).unwrap().body
}

fn is_net(s: &scx_surface::Surface) -> bool {
    matches!(s, scx_surface::Surface::Nurbs(_))
}

/// The edge from `(5, 5, 0)` to `(5, 5, 10)`, both placed by `on`, rounded.
fn rounded(b: &Brep, on: &Affine, proofs: Proofs) -> Result<Brep, InsertError> {
    let at = |z: f64| {
        b.vertices()
            .find(|v| v.point().distance(on.apply(Point3::new(5.0, 5.0, z))) < 1e-8)
            .unwrap()
            .id()
    };
    let ends = [at(0.0), at(10.0)];
    let edge = b
        .edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)))
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|x| x.done.body)
}

/// `b` placed by `on`.
fn placed(b: &Brep, on: &Affine) -> Brep {
    let doc = Document::with_resolution(b.resolution());
    let mut e = b.edit();
    e.transform(on, &doc).unwrap();
    e.finish(&doc).unwrap().0
}

/// `b`, already placed by `on`, rounds to a sound solid that ends on the level plane, its nets
/// still nets: the fill is the square on the two feet less the ball's quarter disc, from the
/// level plane up, `(1 - pi / 4) R^2` over 10.
fn ends_level(b: &Brep, on: &Affine, name: &str) {
    let fill = 10.0 * R * R * (1.0 - core::f64::consts::FRAC_PI_4);
    let was = b.faces().filter(|f| is_net(f.surface())).count();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let at = format!("{name} {proofs:?}");
        let x = rounded(b, on, proofs).unwrap_or_else(|e| panic!("{at}: {e:?}"));
        with_cx(|cx| {
            let report = scx_check::check(&x, cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{at}: {report:?}");
            assert!(report.list.is_empty(), "{at}: {:?}", report.list);
            assert!(report.undecided.is_empty(), "{at}: {:?}", report.undecided);
            scx_check::contract(&x, cx, Contacts::Refused).unwrap();
        });
        assert_eq!(
            x.faces().filter(|f| is_net(f.surface())).count(),
            was,
            "{at}"
        );
        let got = vol(&x) - vol(b);
        assert!((got - fill).abs() < 1e-6, "{at}: {got} for {fill}");
        for end in [
            Point3::new(5.0 + R, 5.0, 0.0),
            Point3::new(5.0, 5.0 + R, 0.0),
        ] {
            let end = on.apply(end);
            assert!(
                x.vertices().any(|v| v.point().distance(end) < 1e-8),
                "{at}: no vertex at {end:?}"
            );
        }
    }
}

/// Followed under the falling plane the round would be 0.00123 larger at 5 degrees.
#[test]
fn a_round_beside_a_falling_step_ends_on_the_level_plane() {
    let still = Affine::translation(Vec3::new(0.0, 0.0, 0.0));
    for d in [1.0, 5.0, 15.0, 30.0, 60.0] {
        for along_x in [false, true] {
            let b = wings(d, along_x);
            ends_level(&b, &still, &format!("{d} {along_x} planes"));
            ends_level(&nets(&b), &still, &format!("{d} {along_x} nets"));
        }
    }
}

/// The same, turned about a slanting axis and moved away from the origin.
#[test]
fn a_round_beside_a_falling_step_turned_and_moved_ends_on_the_level_plane() {
    let turn = Affine::rotation(
        Point3::new(300.0, -200.0, 100.0),
        Vec3::new(1.0, 2.0, 3.0),
        0.7,
    )
    .unwrap();
    for d in [5.0, 30.0] {
        for along_x in [false, true] {
            let b = placed(&wings(d, along_x), &turn);
            ends_level(&b, &turn, &format!("turned {d} {along_x} planes"));
            ends_level(&nets(&b), &turn, &format!("turned {d} {along_x} nets"));
        }
    }
}

/// Both wings fall away from 2 out, so both rails run past their side edges at one end: only
/// one can turn back, and the round is refused, never followed down a step.
#[test]
fn a_round_between_two_falling_steps_is_refused() {
    let low = -8.0 * fmath::tan(5f64.to_radians());
    let step = [
        [5.0, 0.0],
        [7.0, 0.0],
        [15.0, low],
        [15.0, 10.0],
        [5.0, 10.0],
    ];
    let flat = [[-5.0, 0.0], [5.0, 0.0], [5.0, 10.0], [-5.0, 10.0]];
    let on_x = Frame::new(Point3::new(0.0, 5.0, 0.0), -Y, X).unwrap();
    let on_y = Frame::new(Point3::new(-5.0, 0.0, 0.0), X, Y).unwrap();
    let join = |a: &Brep, b: &Brep| with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body);
    let b = join(
        &join(&slab(&flat, &on_x), &slab(&step, &on_x)),
        &slab(&step, &on_y),
    );
    let still = Affine::translation(Vec3::new(0.0, 0.0, 0.0));
    for (name, b) in [("planes", b.clone()), ("nets", nets(&b))] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = rounded(&b, &still, proofs);
            assert!(
                matches!(
                    got,
                    Err(InsertError::Geom { .. }
                        | InsertError::BesideOpening {
                            why: scx_blend::BesideWhy::NotBuilt,
                            ..
                        })
                ),
                "{name} {proofs:?}: {:?}",
                got.map(|_| ())
            );
        }
    }
}
