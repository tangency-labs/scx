// Written for solidcorex. Apache-2.0.
//! The emboss (`scx_plastic::emboss`, research 88 PT38) against closed-form volumes: a
//! raised and a sunk rectangle on a block's top, a rectangle on a cylinder's wall (the
//! prism's strip between the wall and the raised radius), and the pin's refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::{PointClass, classify_point, nurbs_twin, nurbs_twin_of};
use scx_boolean::{
    BooleanError, BooleanOp, BooleanUnsupported, Imprint, boolean, boolean_all, imprint,
};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Finding, Scope, Undecided, check};
use scx_make::{Span, Turn, extrude, polyhedron, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_plastic::FeatureError;
use scx_plastic::emboss::{DEPTH, Emboss, EmbossCause, Miss, Missed, emboss, emboss_anchor};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn rect(w: f64, h: f64) -> Region {
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [(-a, -b), (a, -b), (a, b), (-a, b)];
    let segs = (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A 40 x 30 x 10 block and its top face.
fn slab() -> (Brep, FaceId) {
    let m = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap();
    (m.body, m.faces.top)
}

fn cause<T: core::fmt::Debug>(r: Result<T, FeatureError<EmbossCause>>) -> EmbossCause {
    match r.unwrap_err() {
        FeatureError::Op { cause, .. } => cause,
        other => panic!("{other:?}"),
    }
}

/// The one profile a refusal says misses the face, with why, and its point nearest the face.
fn missed(got: &EmbossCause) -> ((usize, Miss), Point3) {
    let EmbossCause::NotFitting { profiles } = got else {
        panic!("{got:?}");
    };
    let [Missed { profile, at, why }] = profiles[..] else {
        panic!("{got:?}");
    };
    ((profile, why), at.unwrap())
}

#[test]
fn a_raised_rectangle_adds_its_prism_over_the_face() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    // the sketch lies above the face: the prism reaches down onto it
    for z in [10.0, 25.0] {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([20.0, 15.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face: top,
            at: p(20.0, 15.0, 10.0),
            depth: 2.0,
        };
        let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
        near(
            volume(out.body.body()),
            40.0 * 30.0 * 10.0 + 6.0 * 4.0 * 2.0,
            1e-7,
        );
    }
}

#[test]
fn a_sunk_rectangle_removes_its_prism_from_the_face() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: -3.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(
        volume(out.body.body()),
        40.0 * 30.0 * 10.0 - 6.0 * 4.0 * 3.0,
        1e-7,
    );
}

#[test]
fn two_profiles_are_applied_together() {
    let (body, top) = slab();
    let at = |cx: f64, w: f64, h: f64| {
        let (a, b) = (0.5 * w, 0.5 * h);
        let c = [(cx - a, -b), (cx + a, -b), (cx + a, b), (cx - a, b)];
        let segs = (0..4)
            .map(|i| {
                Segment::line(
                    Point2::new(c[i].0, c[i].1),
                    Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
                )
            })
            .collect();
        Region::new(segs, Vec::new(), doc().resolution()).unwrap()
    };
    let regions = [at(-8.0, 6.0, 4.0), at(8.0, 5.0, 5.0)];
    let e = Emboss {
        regions: &regions,
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(volume(out.body.body()), 12_000.0 + 24.0 + 25.0, 1e-7);
    // one of them off the face names it
    let off = [at(-8.0, 6.0, 4.0), at(40.0, 5.0, 5.0)];
    let e = Emboss { regions: &off, ..e };
    let (which, at) = missed(&cause(with_cx(|cx| emboss(&body, &e, cx))));
    assert_eq!(which, (2, Miss::Off));
    near(at.x, 57.5, 1e-6);
    near(at.z, 10.0, 1e-4);
}

/// The area of the annular strip `|y| <= w` between circles of radii `r1 < r2` (on one side).
fn strip(r1: f64, r2: f64, w: f64) -> f64 {
    let f = |r: f64| w * (r * r - w * w).sqrt() + r * r * (w / r).asin();
    f(r2) - f(r1)
}

#[test]
fn a_rectangle_on_a_cylinder_wall_is_the_prism_between_the_wall_and_the_raised_radius() {
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let body = m.body;
    let r = rect(2.0, 3.0);
    // tangent plane at x = 10: its x runs round the wall (+y), its y along the axis
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([10.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: m.faces.wall,
        at: p(10.0, 0.0, 10.0),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    let base = PI * 100.0 * 20.0;
    // the straight prism of width 2 through the ring, 3 high, outside the wall
    near(
        volume(out.body.body()),
        base + 3.0 * strip(10.0, 11.0, 1.0),
        1e-6,
    );
    // sunk by the same depth removes the strip between radii 9 and 10
    let e = Emboss { depth: -1.0, ..e };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(
        volume(out.body.body()),
        base - 3.0 * strip(9.0, 10.0, 1.0),
        1e-6,
    );
}

/// The rod of `radius` about z, 20 long, its wall one face with its seam at angle 0, or in two half
/// turns that meet at angles 0 and pi, or the bore of `radius` through a rod 10 thicker.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Round {
    Rod,
    Halves,
    Bore,
}

fn round(kind: Round, radius: f64) -> Brep {
    let upright = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let rod = |f: &Frame, r: f64, h: f64| {
        cylinder(f, Length::from_mm(r), Length::from_mm(h), &doc())
            .unwrap()
            .body
    };
    match kind {
        Round::Rod => rod(&upright, radius, 20.0),
        Round::Halves => {
            let (a, b) = (Point2::new(radius, 0.0), Point2::new(-radius, 0.0));
            let half = |s, e| Segment::arc(Point2::new(0.0, 0.0), s, e, Sense::Forward);
            let reg =
                Region::new(vec![half(a, b), half(b, a)], Vec::new(), doc().resolution()).unwrap();
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
            with_cx(|cx| extrude(&reg, &upright, span, cx))
                .unwrap()
                .body
        }
        Round::Bore => {
            let hole = frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let (outer, hole) = (rod(&upright, radius + 10.0, 20.0), rod(&hole, radius, 22.0));
            with_cx(|cx| boolean(&outer, &hole, BooleanOp::Subtract, cx))
                .unwrap()
                .body
        }
    }
}

/// `width` x 3 put on `kind`'s wall by `depth`, on the plane that touches the wall at `angle`, on
/// each face of the wall in turn (the answer must not depend on which half is picked): the volume
/// it changes, its body clean under the full check, or the cause it is refused by.
fn on_round(
    kind: Round,
    radius: f64,
    width: f64,
    depth: f64,
    angle: f64,
) -> Vec<Result<f64, EmbossCause>> {
    let body = round(kind, radius);
    let before = volume(&body);
    let (st, ct) = angle.sin_cos();
    let r = rect(width, 3.0);
    let walls: Vec<FaceId> = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - radius).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), if kind == Round::Halves { 2 } else { 1 });
    walls
        .into_iter()
        .map(|face| {
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: frame(
                    [radius * ct, radius * st, 10.0],
                    [ct, st, 0.0],
                    [-st, ct, 0.0],
                ),
                face,
                at: p(radius * ct, radius * st, 10.0),
                depth,
            };
            match with_cx(|cx| emboss(&body, &e, cx)) {
                Ok(out) => {
                    let found = with_cx(|cx| check(out.body.body(), cx, Scope::Full)).unwrap();
                    assert!(
                        found.is_clean(),
                        "{kind:?} {width} by {depth} at {angle}: {found:?}"
                    );
                    Ok(volume(out.body.body()) - before)
                }
                Err(FeatureError::Op { cause, .. }) => Err(cause),
                Err(other) => panic!("{other:?}"),
            }
        })
        .collect()
}

/// The volume a rectangle `width` x 3 changes: the straight prism through the ring between the
/// wall and the raised or sunk radius.
fn ring_part(kind: Round, radius: f64, width: f64, depth: f64) -> f64 {
    let inward = (depth < 0.0) != (kind == Round::Bore);
    let (a, b) = if inward {
        (radius - depth.abs(), radius)
    } else {
        (radius, radius + depth.abs())
    };
    depth.signum() * 3.0 * strip(a, b, 0.5 * width)
}

/// A profile wide beside its wall: under its sides the wall falls far from the tangent plane at
/// its middle, and the emboss must still cover it there. On a rod of radius 30 a rectangle 40
/// wide has sides that land 7.6 below that plane. The same holds in a bore, and wherever the
/// wall's seam runs: through the profile's middle (angle 0), off it (1), beside it (pi / 2) and
/// opposite (pi).
#[test]
fn a_wide_rectangle_is_raised_and_sunk_over_its_whole_width() {
    for kind in [Round::Rod, Round::Halves, Round::Bore] {
        for angle in [0.0, 1.0, FRAC_PI_2, PI] {
            for depth in [1.0, -1.0] {
                let want = ring_part(kind, 30.0, 40.0, depth);
                for got in on_round(kind, 30.0, 40.0, depth, angle) {
                    near(got.unwrap(), want, 1e-6);
                }
            }
        }
    }
}

/// The pin's own cases (`a_projected_emboss_reaches_the_wall_at_a_wide_profiles_ends`): shallow,
/// narrow, deep, sunk, and 58 wide by 10, past the ring's inner circle on the overlap's side.
#[test]
fn a_projected_emboss_reaches_the_wall_at_a_wide_profile_s_ends() {
    for (width, depth) in [
        (40.0, 0.5),
        (4.0, 0.5),
        (40.0, 3.0),
        (50.0, -3.0),
        (58.0, 10.0),
    ] {
        for got in on_round(Round::Rod, 30.0, width, depth, 0.0) {
            near(
                got.unwrap(),
                ring_part(Round::Rod, 30.0, width, depth),
                1e-6,
            );
        }
    }
}

/// Almost as wide, and exactly as wide, as what it lands on: the rod where the depth leaves the axis, the floor's or
/// cap's circle where it goes towards it.
#[test]
fn a_rectangle_as_wide_as_the_wall_is_whole() {
    for (kind, width, depth) in [
        (Round::Rod, 19.0, 1.0),
        (Round::Rod, 19.98, 1.0),
        (Round::Rod, 15.98, -2.0),
        (Round::Bore, 19.98, -1.0),
        (Round::Bore, 15.98, 2.0),
        (Round::Rod, 20.0, 1.0),
        (Round::Rod, 16.0, -2.0),
        (Round::Halves, 20.0, 1.0),
        (Round::Bore, 20.0, -1.0),
        (Round::Bore, 16.0, 2.0),
    ] {
        for angle in [0.0, 1.0] {
            for got in on_round(kind, 10.0, width, depth, angle) {
                near(got.unwrap(), ring_part(kind, 10.0, width, depth), 1e-6);
            }
        }
    }
}

/// A profile wider than the wall it is put on does not land on it whole, and is refused: one wider
/// than the rod or bore where the depth leaves the axis, one wider than the floor's or cap's
/// circle where it goes towards it.
#[test]
fn a_profile_wider_than_the_wall_does_not_fit() {
    for (kind, width, depth) in [
        (Round::Rod, 21.0, 1.0),
        (Round::Rod, 17.0, -2.0),
        (Round::Halves, 21.0, 1.0),
        (Round::Bore, 21.0, -1.0),
        (Round::Bore, 17.0, 2.0),
    ] {
        for got in on_round(kind, 10.0, width, depth, 0.0) {
            let (which, at) = missed(&got.unwrap_err());
            assert_eq!(which, (1, Miss::Wide), "{kind:?} {width} by {depth}");
            near(at.y.abs(), 0.5 * width, 1e-9);
        }
    }
    // within the floor's circle, of radius 8
    for got in on_round(Round::Rod, 10.0, 14.0, -2.0, 0.0) {
        near(got.unwrap(), ring_part(Round::Rod, 10.0, 14.0, -2.0), 1e-6);
    }
}

/// A boss on a plate over a blind bore of the same radius and axis: two walls, not one, so a
/// profile laid at the bore's height with the boss picked lies off the boss.
#[test]
fn a_bore_under_a_boss_of_its_radius_is_another_wall() {
    let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let rod = |z: f64, r: f64, h: f64| {
        cylinder(&at(z), Length::from_mm(r), Length::from_mm(h), &doc())
            .unwrap()
            .body
    };
    let op = |a: &Brep, b: &Brep, how| with_cx(|cx| boolean(a, b, how, cx)).unwrap().body;
    let plate = op(
        &rod(0.0, 20.0, 12.0),
        &rod(-1.0, 10.0, 11.0),
        BooleanOp::Subtract,
    );
    let body = op(&plate, &rod(12.0, 10.0, 10.0), BooleanOp::Union);
    let boss = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9)
                && f.bounding_box().is_some_and(|b| b.min().z > 11.0)
        })
        .unwrap()
        .id();
    let r = rect(6.0, 3.0);
    let on = |z: f64| {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            face: boss,
            at: p(10.0, 0.0, 17.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&body, &e, cx))
    };
    let out = on(17.0).unwrap();
    near(
        volume(out.body.body()) - volume(&body),
        3.0 * strip(10.0, 11.0, 3.0),
        1e-6,
    );
    let (which, at) = missed(&cause(on(5.0)));
    assert_eq!(which, (1, Miss::Off));
    near(at.z, 6.5, 1e-6);
}

/// A sketch turned on its plane is laid square to the axis, by its x across the wall or along it,
/// whichever it is nearer: the fit is read in the prism's frame, not off the turned sketch. On a
/// rod of radius 10, 13 x 18 fits however it is turned, though its turned box is 20.3 wide, and
/// 20.4 x 1 never does, though its turned box is 18.2 wide.
#[test]
fn a_turned_sketch_is_read_as_it_is_laid() {
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(40.0),
        &doc(),
    )
    .unwrap();
    let base = volume(&m.body);
    let raise = |w: f64, h: f64, degrees: f64| {
        let r = rect(w, h);
        let (s, c) = degrees.to_radians().sin_cos();
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, c, s]),
            face: m.faces.wall,
            at: p(10.0, 0.0, 20.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&m.body, &e, cx)).map(|out| volume(out.body.body()) - base)
    };
    let want = 18.0 * strip(10.0, 11.0, 6.5);
    for degrees in [0.0, 30.0, -30.0, 180.0] {
        near(raise(13.0, 18.0, degrees).unwrap(), want, 1e-6);
        let (which, at) = missed(&cause(raise(20.4, 1.0, degrees)));
        assert_eq!(which, (1, Miss::Wide), "{degrees}");
        near(at.y.abs(), 10.2, 1e-9);
    }
    // nearer the axis than across it: the sketch's x runs along the wall
    for degrees in [90.0, 60.0, -90.0, -120.0] {
        near(raise(18.0, 13.0, degrees).unwrap(), want, 1e-6);
        let (which, at) = missed(&cause(raise(1.0, 20.4, degrees)));
        assert_eq!(which, (1, Miss::Wide), "{degrees}");
        near(at.y.abs(), 10.2, 1e-9);
    }
}

/// The rod of radius 30 with a hole of radius 0.5 drilled along x at (`y`, `z`), from x = `from`
/// out through its wall, and each face of its wall.
fn drilled_from(kind: Round, y: f64, z: f64, from: f64) -> (Brep, Vec<FaceId>) {
    let drill = cylinder(
        &frame([from, y, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Length::from_mm(0.5),
        Length::from_mm(40.0 - from),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&round(kind, 30.0), &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let walls: Vec<FaceId> = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), if kind == Round::Halves { 2 } else { 1 });
    (body, walls)
}

fn drilled(kind: Round, y: f64) -> (Brep, Vec<FaceId>) {
    drilled_from(kind, y, 10.8, 20.0)
}

/// Whether `q` is outside the solid.
fn open_at(body: &Brep, q: Point3) -> bool {
    classify_point(body, q, &mut Budget::unlimited(), &Stop::new()).unwrap()
        == PointClass::In(body.outside().id())
}

/// A circular hole of a sketch, of radius `r`.
fn void(at: Point2, r: f64) -> Vec<Segment> {
    let (a, b) = (at + Vec2::new(r, 0.0), at - Vec2::new(r, 0.0));
    vec![
        Segment::arc(at, a, b, Sense::Reversed),
        Segment::arc(at, b, a, Sense::Reversed),
    ]
}

/// A wide profile raised or sunk over a small hole through the wall, away from its middle and its corners,
/// adds or removes the ring less the hole, and the hole stays open. A profile with a hole of its own there
/// leaves that part of the wall as it was, raised or sunk. The same whether the wall is one face or
/// two, with the hole beside the edge the two share or across it.
#[test]
fn a_profile_over_an_opening_leaves_it_open() {
    for kind in [Round::Rod, Round::Halves] {
        for y in [7.0, 0.0] {
            let (body, walls) = drilled(kind, y);
            let before = volume(&body);
            let plain = rect(40.0, 3.0);
            let pierced = Region::new(
                plain.outer().segments().to_vec(),
                vec![void(Point2::new(y, 0.8), 0.6)],
                doc().resolution(),
            )
            .unwrap();
            for face in walls {
                let on = |r: &Region, depth: f64| {
                    let e = Emboss {
                        regions: std::slice::from_ref(r),
                        plane: frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                        face,
                        at: p(30.0, 0.0, 10.0),
                        depth,
                    };
                    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
                    let out = out.body.body();
                    let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
                    assert!(found.is_clean(), "{kind:?} {y} {depth}: {found:?}");
                    for x in [25.0, 28.5, 29.5, 30.5] {
                        assert!(open_at(out, p(x, y, 10.8)), "{kind:?} {y} {depth} {x}");
                    }
                    volume(out) - before
                };
                // the ring between the two radii, less its part over a hole of radius `r`
                let want = |depth: f64, r: f64| {
                    let (a, b) = if depth > 0.0 {
                        (30.0, 31.0)
                    } else {
                        (29.0, 30.0)
                    };
                    ring_part(Round::Rod, 30.0, 40.0, depth)
                        - depth.signum() * (round_part(b, y, r) - round_part(a, y, r))
                };
                for depth in [1.0, -1.0] {
                    near(on(&plain, depth), want(depth, 0.5), 1e-6);
                    near(on(&pierced, depth), want(depth, 0.6), 1e-6);
                }
            }
        }
    }
}

/// Simpson's rule over `[a, b]` in 400 steps.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 400_u32;
    let step = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|k| {
            let weight = match k {
                0 | 400 => 1.0,
                _ if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + step * f64::from(k))
        })
        .sum();
    sum * step / 3.0
}

/// The volume between the circles of radii `r1 < r2` along x, over the part of the disc of radius
/// `r` centred `y` off their axis that lies below `y + r sin(t1)` and above `y + r sin(t0)`: over
/// `s = y + r sin(t)` the integrand is smooth in `t`.
fn disc_part((r1, r2): (f64, f64), y: f64, r: f64, (t0, t1): (f64, f64)) -> f64 {
    integral(t0, t1, |t| {
        let (sin, cos) = t.sin_cos();
        let s = y + r * sin;
        2.0 * r * cos * r * cos * ((r2 * r2 - s * s).sqrt() - (r1 * r1 - s * s).max(0.0).sqrt())
    })
}

/// The volume under the circle of `radius` along x, over the disc of radius `r` centred `y` off its
/// axis.
fn round_part(radius: f64, y: f64, r: f64) -> f64 {
    disc_part((0.0, radius), y, r, (-FRAC_PI_2, FRAC_PI_2))
}

/// A clipped profile a report names: the profile, the face that cuts it off and where.
type Clip = (usize, FaceId, Point3);

fn clips(warnings: &[Warning]) -> Vec<Clip> {
    warnings
        .iter()
        .filter_map(|w| match (w.entity, w.kind) {
            (Entity::Face(by), WarningKind::ProfileClipped { profile, at }) => {
                Some((profile, by, p(at[0].mm(), at[1].mm(), at[2].mm())))
            }
            _ => None,
        })
        .collect()
}

/// `e` put on `body`, clean under the full check: the result and its clipped profiles.
fn built(body: &Brep, e: &Emboss<'_>) -> Result<(Brep, Vec<Clip>), EmbossCause> {
    match with_cx(|cx| emboss(body, e, cx)) {
        Ok(out) => {
            let b = out.body.body().clone();
            let found = with_cx(|cx| check(&b, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{found:?}");
            Ok((b, clips(&out.report.warnings)))
        }
        Err(FeatureError::Op { cause, .. }) => Err(cause),
        Err(other) => panic!("{other:?}"),
    }
}

/// `w` x `h` put by `depth` on the plane touching the rod of radius 30 at height `z`.
fn put(
    body: &Brep,
    face: FaceId,
    [w, h]: [f64; 2],
    z: f64,
    depth: f64,
) -> Result<(Brep, Vec<Clip>), EmbossCause> {
    let r = rect(w, h);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([30.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face,
        at: p(30.0, 0.0, z),
        depth,
    };
    built(body, &e)
}

/// The radii the ring raised or sunk by `depth` on the rod of radius 30 lies between.
fn ring30(depth: f64) -> (f64, f64) {
    (30.0 + depth.min(0.0), 30.0 + depth.max(0.0))
}

/// Raised and sunk alike (ruling D105), a profile over a drilled hole covers the wall that is
/// there, and the hole stays open through the added height and below the floor: with the hole inside
/// the profile, across its side, and wider than it, which splits the letter in two. Each piece
/// attaches, the wall beside the hole is raised or sunk, and the warning names the profile, the hole's wall
/// and a point on it.
#[test]
fn a_profile_across_an_opening_covers_the_wall_that_is_there() {
    // 0.4 = 0.5 sin(t): the strip 0.8 high leaves the disc there
    let t = 0.6_f64.asin();
    for depth in [-1.0, 1.0] {
        let ring = ring30(depth);
        let part = |h: f64| h * strip(ring.0, ring.1, 2.5);
        let disc = |y: f64, over: (f64, f64)| disc_part(ring, y, 0.5, over);
        let wide = 0.8 * strip(ring.0, ring.1, 0.3) + 2.0 * disc(0.0, (t, FRAC_PI_2));
        for (y, h, z, want, beside) in [
            (
                0.0,
                3.0,
                10.0,
                part(3.0) - disc(0.0, (-FRAC_PI_2, FRAC_PI_2)),
                [-0.7, 0.7],
            ),
            (
                2.5,
                3.0,
                10.0,
                part(3.0) - disc(2.5, (-FRAC_PI_2, 0.0)),
                [1.8, -1.8],
            ),
            (0.0, 0.8, 10.8, part(0.8) - wide, [-0.7, 0.7]),
        ] {
            for (kind, from) in [
                (Round::Rod, 20.0),
                (Round::Halves, 20.0),
                (Round::Rod, -40.0),
            ] {
                let (body, walls) = drilled_from(kind, y, 10.8, from);
                for face in walls {
                    let (out, cut) = put(&body, face, [5.0, h], z, depth).unwrap();
                    near(volume(&out) - volume(&body), depth * want, 1e-6);
                    for x in [25.0, 28.5, 29.5, 30.3] {
                        assert!(open_at(&out, p(x, y, 10.8)), "{kind:?} {y} {x}");
                    }
                    for s in beside {
                        assert_eq!(open_at(&out, p(29.5, s, 10.8)), depth < 0.0);
                        assert_eq!(open_at(&out, p(30.3, s, 10.8)), depth < 0.0);
                        assert!(!open_at(&out, p(28.5, s, 10.8)));
                    }
                    // on the far side the wall is as it was
                    assert!(!open_at(&out, p(-29.5, 1.5, 10.0)));
                    assert!(open_at(&out, p(-30.3, 1.5, 10.0)));
                    let [(1, by, at)] = cut[..] else {
                        panic!("{kind:?} {y} {depth}: {cut:?}");
                    };
                    let hole = body.face(by).unwrap();
                    assert!(
                        matches!(hole.surface(), Surface::Cylinder(c) if c.radius().mm() < 1.0)
                    );
                    near((at.y - y).hypot(at.z - 10.8), 0.5, 1e-6);
                }
            }
        }
    }
}

/// A hole that grazes the profile's side. From outside it takes nothing, and nothing is named.
/// From inside the letter ends in two sharp edges that meet on its side: sunk, the floor and the hole
/// are one opening; raised, the two are joined round the hole, and each has an edge of its own there.
/// Either way one warning says the letter was opened along the line (row PF8542).
#[test]
fn a_hole_that_grazes_a_profile_s_side() {
    for kind in [Round::Rod, Round::Halves] {
        for depth in [-1.0, 1.0] {
            let ring = ring30(depth);
            let whole = 3.0 * strip(ring.0, ring.1, 2.5);
            let (body, walls) = drilled(kind, 3.0);
            for face in walls {
                let (out, cut) = put(&body, face, [5.0, 3.0], 10.0, depth).unwrap();
                near(volume(&out) - volume(&body), depth * whole, 1e-6);
                assert_eq!(cut, []);
                assert!(open_at(&out, p(29.5, 3.0, 10.8)));
            }
        }
    }
    let r = rect(5.0, 3.0);
    for kind in [Round::Rod, Round::Halves] {
        let (stored, _) = drilled(kind, 2.0);
        // the hole's wall as a net; the rod's own as one is refused wherever the hole is (`PatchChoice`)
        let hole: Vec<FaceId> = (stored.faces())
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 1.0))
            .map(scx_brep::Face::id)
            .collect();
        let net = nurbs_twin_of(&stored, &hole).unwrap().body;
        for (form, body) in [("stored", &stored), ("net", &net)] {
            // the faces of the rod's wall: they reach its side at x 30, and stand up along it
            let walls = body.faces().filter(|f| {
                f.bounding_box()
                    .is_some_and(|b| b.max().x > 29.9 && b.max().z - b.min().z > 19.0)
            });
            for (face, proofs) in
                walls.flat_map(|f| [Proofs::Prove, Proofs::Sample].map(|x| (f.id(), x)))
            {
                // with the reading of nets as lines and planes off too: the contact is opened alike
                for (depth, off) in [(-1.0, false), (1.0, false), (-1.0, true), (1.0, true)] {
                    let case = format!("{kind:?} {form} {proofs:?} {depth}, promotion off {off}");
                    let ring = ring30(depth);
                    let gone = disc_part(ring, 2.0, 0.5, (-FRAC_PI_2, FRAC_PI_2));
                    let want = 3.0 * strip(ring.0, ring.1, 2.5) - gone;
                    let e = Emboss {
                        regions: std::slice::from_ref(&r),
                        plane: frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                        face,
                        at: p(30.0, 0.0, 10.0),
                        depth,
                    };
                    let d = doc();
                    let settings = Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(off);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
                    let done = emboss(body, &e, &mut cx);
                    let unread = off && form == "net" && proofs == Proofs::Prove;
                    if unread && depth < 0.0 {
                        // Not the contact, which the letter's own cut has opened: the hole's net and the
                        // letter's longer one of the same wall then meet in the last cut, a pair no general
                        // route proves.
                        let pair = matches!(
                            done,
                            Err(FeatureError::Op {
                                cause: EmbossCause::Boolean(BooleanError::Unsupported(
                                    BooleanUnsupported::SsiPair { .. }
                                )),
                                ..
                            })
                        );
                        assert!(pair, "{case}");
                        continue;
                    }
                    let done = done.unwrap_or_else(|x| panic!("{case}: {x:?}"));
                    let out = done.body.body();
                    let found = check(out, &mut cx, Scope::Full).unwrap();
                    // the same pair leaves the check undecided, with nothing found
                    let sound = if unread {
                        found.list.is_empty()
                    } else {
                        found.is_clean()
                    };
                    assert!(sound, "{case}: {found:?}");
                    let moved = volume(out) - volume(body);
                    assert!(
                        (moved - depth * want).abs() < 1e-6,
                        "{case}: {moved} for {want}"
                    );
                    assert_eq!(clips(&done.report.warnings).len(), 1, "{case}");
                    assert!(out.edges().all(|e| e.fins().len() == 2), "{case}");
                    assert_eq!(out.lumps().count(), 1, "{case}");
                    // open through the letter and on into the wall
                    for x in [28.5, 29.5, 30.5] {
                        assert!(open_at(out, p(x, 2.0, 10.8)), "{case}: {x}");
                    }
                    if depth > 0.0 {
                        // the hole's own walls go up to the letter's top, 31 from the axis
                        let through = out.faces().any(|f| {
                            f.bounding_box().is_some_and(|b| {
                                b.max().x > 30.8 && b.min().z > 10.29 && b.max().z < 11.31
                            })
                        });
                        assert!(through, "{case}");
                    }
                    let on = opened_on(out, &done.report.warnings);
                    assert_eq!(on.len(), 1, "{case}");
                    beside_the_line(on[0], [2.5, 10.8]);
                }
            }
        }
    }
}

/// The volume between the circles of `ring` along x, over the disc of radius `r` centred `y` off their
/// axis, below the side of a letter: the plane `w` from the radius at angle `turn`, along it.
fn disc_below((r1, r2): (f64, f64), y: f64, r: f64, turn: f64, w: f64) -> f64 {
    let (sin, cos) = turn.sin_cos();
    // where the side comes to a circle, the integrand has a corner
    let corner = |q: f64| {
        let s = (q * q - w * w).sqrt() * sin + w * cos;
        ((s - y) / r).clamp(-1.0, 1.0).asin()
    };
    let mut ends = [-FRAC_PI_2, corner(r1), corner(r2), FRAC_PI_2];
    ends.sort_by(f64::total_cmp);
    let part = |t: f64| {
        let s = y + r * t.sin();
        let (near, far) = ((r1 * r1 - s * s).sqrt(), (r2 * r2 - s * s).sqrt());
        let near = if sin.abs() < 1e-12 {
            near
        } else {
            near.max((s * cos - w) / sin)
        };
        2.0 * (r * t.cos()).powi(2) * (far - near).max(0.0)
    };
    (ends.windows(2)).map(|e| integral(e[0], e[1], part)).sum()
}

/// A letter that is not centred on the tangent plane's line is laid round the wall: its prism stands on
/// the wall at the angle its middle comes to by arc length, so its sides lean to a hole drilled along x.
/// Such a hole, drawn to just meet the letter's side, meets the leaning side at one point of its wall, and
/// comes out through it above that point: raised and sunk, the volume is the laid prism's less the hole's
/// part of it. Taken as if its sides ran along x, the letter would seem up to 7.4e-3 short (row PF9203).
/// A hole drilled along the letter's own radius does meet the side along a line, and the letter is opened there.
#[test]
fn a_letter_off_the_middle_beside_a_hole_is_the_one_laid_round_the_wall() {
    for from in [-1.5, -0.5, 0.0, 0.5, 1.0] {
        let (turn, w) = (0.5 * (from + 2.5) / 30.0, 0.5 * (2.5 - from));
        let c = [(from, -1.5), (2.5, -1.5), (2.5, 1.5), (from, 1.5)];
        let r = polygon(&c);
        // the drill along x, at y 2; along the letter's radius, 0.5 inside its side
        for (along, off) in [(0.0, 2.0), (turn, w - 0.5)] {
            let (sin, cos) = f64::sin_cos(along);
            let start = [20.0 * cos - off * sin, 20.0 * sin + off * cos, 10.8];
            let drill = cylinder(
                &frame(start, [cos, sin, 0.0], [-sin, cos, 0.0]),
                Length::from_mm(0.5),
                Length::from_mm(20.0),
                &doc(),
            )
            .unwrap()
            .body;
            let rod = round(Round::Rod, 30.0);
            let body = with_cx(|cx| boolean(&rod, &drill, BooleanOp::Subtract, cx))
                .unwrap()
                .body;
            let face = the_face(
                &body,
                |f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 29.0),
            );
            for depth in [-1.0, 1.0] {
                let ring = ring30(depth);
                let e = Emboss {
                    regions: std::slice::from_ref(&r),
                    plane: frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                    face,
                    at: p(30.0, 0.0, 10.0),
                    depth,
                };
                let done = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
                let out = done.body.body();
                let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
                assert!(found.is_clean(), "{from} {along} {depth}: {found:?}");
                let want =
                    3.0 * strip(ring.0, ring.1, w) - disc_below(ring, off, 0.5, turn - along, w);
                near(volume(out) - volume(&body), depth * want, 1e-6);
                assert!(out.edges().all(|e| e.fins().len() == 2));
            }
        }
    }
}

/// The middle of each edge of `out` that `warnings` say was opened. Each is one of `out`'s own, between
/// two faces, along a hole's axis (x) and in the letter's height.
fn opened_on(out: &Brep, warnings: &[Warning]) -> Vec<Point3> {
    let how = Removal::Opened;
    let said = warnings
        .iter()
        .filter(|w| w.kind == WarningKind::FeatureRemoved { how });
    said.map(|w| {
        let Entity::Edge(e) = w.entity else {
            panic!("{w:?}");
        };
        let e = out.edge(e).unwrap();
        assert_eq!(e.fins().len(), 2);
        let [a, b] = e.ends().map(|v| out.vertex(v).unwrap().point());
        assert!((a.y - b.y).hypot(a.z - b.z) < 1e-4, "{a:?} {b:?}");
        near((a.x - b.x).abs(), 1.0, 0.1);
        a + (b - a) * 0.5
    })
    .collect()
}

/// `at` is on one of the two edges that stand where a hole of radius 0.5 meets a side at y and z: within the
/// zone, 1e-5, of the side, and as far along it as the hole takes to go that deep.
fn beside_the_line(at: Point3, [y, z]: [f64; 2]) {
    near(at.y, y, 1e-5);
    near(at.z, z, (2.0 * 0.5 * 1e-5_f64).sqrt());
}

/// Two letters alike, one over the other, each with a hole that just meets its side: each step before the
/// last makes the same edge ids for the two, and each warning still names its own letter's edge of the
/// result. So it does where one letter has a hole at either side.
#[test]
fn each_letter_s_opening_is_named_on_its_own_edge() {
    let letter = |up: f64| {
        let c = [
            [-2.5, up - 1.5],
            [2.5, up - 1.5],
            [2.5, up + 1.5],
            [-2.5, up + 1.5],
        ];
        let at = |i: usize| Point2::new(c[i % 4][0], c[i % 4][1]);
        let sides = (0..4).map(|i| Segment::line(at(i), at(i + 1))).collect();
        Region::new(sides, Vec::new(), doc().resolution()).unwrap()
    };
    let (stored, _) = drilled(Round::Rod, 2.0);
    let cases: [([[f64; 2]; 2], Vec<Region>); 2] = [
        ([[2.5, 10.8], [2.5, 14.8]], vec![letter(0.0), letter(4.0)]),
        ([[-2.5, 10.8], [2.5, 10.8]], vec![letter(0.0)]),
    ];
    for (holes, regions) in cases {
        let [y, z] = holes.into_iter().find(|h| *h != [2.5, 10.8]).unwrap();
        let across = frame(
            [20.0, y - 0.5 * y.signum(), z],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        );
        let [r, long] = [0.5, 20.0].map(Length::from_mm);
        let drill = cylinder(&across, r, long, &doc()).unwrap().body;
        let cut = with_cx(|cx| boolean(&stored, &drill, BooleanOp::Subtract, cx));
        let body = cut.unwrap().body;
        let wall = body.faces().find(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9),
        );
        for depth in [-1.0, 1.0] {
            let e = Emboss {
                regions: &regions,
                plane: frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                face: wall.unwrap().id(),
                at: p(30.0, 0.0, 10.0),
                depth,
            };
            let done = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
            let out = done.body.body();
            assert!(out.edges().all(|e| e.fins().len() == 2));
            let mut on = opened_on(out, &done.report.warnings);
            on.sort_by(|a, b| (a.y + a.z).total_cmp(&(b.y + b.z)));
            assert_eq!(on.len(), 2, "{holes:?} {depth}: {on:?}");
            for (at, [y, z]) in on.iter().zip(holes) {
                beside_the_line(*at, [y, z]);
            }
        }
    }
}

/// A profile wholly in an opening is a missed letter, raised or sunk, and is named beside one that
/// lands.
#[test]
fn a_profile_in_an_opening_misses() {
    let (body, walls) = drilled(Round::Rod, 0.0);
    let regions = [rect(5.0, 3.0), rect(0.4, 0.4)];
    for depth in [1.0, -1.0] {
        // the square's corner is its point nearest the rim, wherever round it
        let corner = |at: Point3| {
            near(
                (at.y.abs() - 0.2).hypot((at.z - 10.8).abs() - 0.2),
                0.0,
                1e-4,
            );
        };
        let (which, at) = missed(&put(&body, walls[0], [0.4, 0.4], 10.8, depth).unwrap_err());
        assert_eq!(which, (1, Miss::Off));
        corner(at);
        let e = Emboss {
            regions: &regions,
            plane: frame([30.0, 0.0, 10.8], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            face: walls[0],
            at: p(30.0, 0.0, 10.8),
            depth,
        };
        let (which, at) = missed(&built(&body, &e).unwrap_err());
        assert_eq!(which, (2, Miss::Off));
        corner(at);
    }
}

/// Past a rod's or a bore's end a profile is cut off at the end, raised and sunk, and never put on
/// the end's own face; one wholly past it, or touching it, misses.
#[test]
fn a_profile_past_a_rod_s_end_is_cut_off_there() {
    for kind in [Round::Rod, Round::Halves, Round::Bore] {
        let body = round(kind, 30.0);
        let walls: Vec<FaceId> = body
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9)
            })
            .map(scx_brep::Face::id)
            .collect();
        for face in walls {
            for depth in [-1.0, 1.0] {
                // outwards from the wall is into the bore's material
                let added = if kind == Round::Bore { -depth } else { depth };
                let ring = ring30(added);
                for (z, left) in [(19.0, 2.5), (20.0, 1.5), (21.0, 0.5)] {
                    let (out, cut) = put(&body, face, [5.0, 3.0], z, depth).unwrap();
                    near(
                        volume(&out) - volume(&body),
                        depth * left * strip(ring.0, ring.1, 2.5),
                        1e-6,
                    );
                    let x = 30.0 + 0.5 * added;
                    assert_eq!(open_at(&out, p(x, 0.3, 19.9)), depth < 0.0);
                    for x in [29.5, 30.5] {
                        assert!(open_at(&out, p(x, 0.3, 20.05)), "{kind:?} {z} {depth}");
                        assert_eq!(
                            open_at(&out, p(-x, 0.3, 19.9)),
                            open_at(&body, p(-x, 0.3, 19.9))
                        );
                    }
                    let [(1, by, at)] = cut[..] else {
                        panic!("{kind:?} {z} {depth}: {cut:?}");
                    };
                    assert!(matches!(
                        body.face(by).unwrap().surface(),
                        Surface::Plane(_)
                    ));
                    near(at.z, 20.0, 1e-9);
                }
                // touching the end, a strip of 4e-6 past it, and clear of it
                for (z, why) in [
                    (21.5, Miss::Sliver),
                    (21.499_996, Miss::Sliver),
                    (24.0, Miss::Off),
                ] {
                    let got = put(&body, face, [5.0, 3.0], z, depth).unwrap_err();
                    let (which, at) = missed(&got);
                    assert_eq!(which, (1, why), "{kind:?} {z} {depth}");
                    near(at.z, (z - 1.5).max(20.0), 1e-5);
                }
            }
        }
    }
}

/// The slab with a hole of radius 1 drilled down through its top at (20, 15), and the top.
fn drilled_slab() -> (Brep, FaceId) {
    let drill = cylinder(
        &frame([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.0),
        Length::from_mm(12.0),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&slab().0, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 9.0))
        .unwrap()
        .id();
    (body, top)
}

/// The area of the disc of radius 1 at x > `u`.
fn beyond(u: f64) -> f64 {
    let u = u.clamp(-1.0, 1.0);
    u.acos() - u * (1.0 - u * u).sqrt()
}

/// The same rule on a flat face (PF6657), where the sketch looks down on it, up at it from below,
/// or down at a slant, the profile sliding along x by `tan` as the prism goes up: the hole stays
/// open, a profile it cuts in two keeps both parts, and past the block's edge it is cut off.
#[test]
fn a_flat_face_s_openings_and_edges_cut_a_profile_as_a_wall_s_do() {
    let (body, top) = drilled_slab();
    let (sin, cos) = (PI / 6.0).sin_cos();
    let views = [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 1.0, 0.0),
        ([0.0, 0.0, -1.0], [1.0, 0.0, 0.0], 1.0, 0.0),
        ([sin, 0.0, cos], [cos, 0.0, -sin], cos, sin / cos),
    ];
    // the disc of radius 1 between the lines half a unit either side of its middle
    let band = 0.75_f64.sqrt() + 2.0 * 0.5_f64.asin();
    for (z, x, stretch, tan) in views {
        // the profile 6 x `h`, its middle's x on the face, and the faces that cut it off
        for (h, at, cuts) in [
            (4.0, 20.0, 1),
            (4.0, 23.0, 1),
            (1.0, 20.0, 1),
            (4.0, 39.0, 1),
            (4.0, 35.0, 0),
            (4.0, 10.0, 0),
        ] {
            for depth in [-1.0, 1.0] {
                let r = rect(6.0 * stretch, h);
                let e = Emboss {
                    regions: std::slice::from_ref(&r),
                    plane: frame([at, 15.0, 10.0], z, x),
                    face: top,
                    at: p(5.0, 5.0, 10.0),
                    depth,
                };
                let (out, cut) = built(&body, &e)
                    .unwrap_or_else(|c| panic!("6 x {h} at {at} by {depth}, {tan}: {c:?}"));
                // the prism's section `s` above the face: 6 x `h` round `at + s tan`
                let area = |s: f64| {
                    let (lo, hi) = (at + s * tan - 3.0, at + s * tan + 3.0);
                    let hole = if h < 2.0 {
                        band
                    } else {
                        beyond(lo - 20.0) - beyond(hi - 20.0)
                    };
                    h * (hi.min(40.0) - lo) - hole
                };
                let want = integral(depth.min(0.0), depth.max(0.0), area);
                near(volume(&out) - volume(&body), depth.signum() * want, 1e-6);
                for z in [5.0, 8.5, 9.5, 10.5] {
                    assert!(open_at(&out, p(20.0, 15.0, z)), "{h} {at} {z}");
                }
                for z in [9.5, 10.5] {
                    assert!(open_at(&out, p(40.05, 15.0, z)));
                }
                assert_eq!(cut.len(), cuts, "{h} at {at} by {depth}: {cut:?}");
                assert!(cut.iter().all(|c| c.0 == 1));
            }
        }
        for (w, h, at, why) in [
            (0.5, 0.5, 20.0, Miss::Off),
            (6.0, 4.0, 43.0, Miss::Sliver),
            (6.0, 4.0, 42.999_996, Miss::Sliver),
            (6.0, 4.0, 60.0, Miss::Off),
        ] {
            // aslant, the first two pass the hole's rim or the block's edge above or below the face
            // alone: the face is not under them either
            for depth in [-1.0, 1.0] {
                let r = rect(w * stretch, h);
                let e = Emboss {
                    regions: std::slice::from_ref(&r),
                    plane: frame([at, 15.0, 10.0], z, x),
                    face: top,
                    at: p(5.0, 5.0, 10.0),
                    depth,
                };
                let (which, by) = missed(&built(&body, &e).unwrap_err());
                assert_eq!(which, (1, why), "{w} x {h} at {at} by {depth}");
                assert!((by.y - 15.0).abs() <= 0.5 * h + 1e-9);
                if at > 40.0 {
                    // its near side leans by `tan`: the foot of the block's edge on it
                    let gap = (at - 43.0).max(0.0) / (1.0 + tan * tan);
                    near(by.x, 40.0 + gap, 1e-3);
                }
            }
        }
    }
}

/// A sketch leaning on the face over a hole: the prism lands on one side of the hole and, further
/// along, passes over or under the far side's face, the hole between the two. Only what stands on the
/// face is raised, only what lies under it is sunk, and the far side is as it was.
#[test]
fn a_leaning_profile_leaves_the_far_side_of_an_opening() {
    let (body, top) = drilled_slab();
    let (sin, cos) = (PI / 6.0).sin_cos();
    let r = rect(3.2 * cos, 0.8);
    for depth in [-2.0, 2.0] {
        // the lean that carries the profile towards the hole as it leaves the face
        let k = -f64::signum(depth);
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame(
                [20.9, 15.0, 10.0],
                [k * sin, 0.0, cos],
                [cos, 0.0, -k * sin],
            ),
            face: top,
            at: p(5.0, 5.0, 10.0),
            depth,
        };
        let (out, cut) = built(&body, &e).unwrap();
        // the strip 0.8 wide from the hole to the far side, which is at 22.5 on the face
        let hole = 0.4 * 0.84_f64.sqrt() + 0.4_f64.asin();
        let want = 2.0 * (0.8 * 2.5 - hole) - 0.8 * 2.0 * sin / cos;
        near(volume(&out) - volume(&body), depth.signum() * want, 1e-6);
        let z = 10.0 + 0.5 * depth;
        for (x, there) in [(18.9, depth < 0.0), (21.5, depth > 0.0), (20.0, false)] {
            assert_eq!(!open_at(&out, p(x, 15.0, z)), there, "{x} by {depth}");
        }
        assert_eq!(cut.len(), 1);
    }
}

/// The same lean, sunk 2, with the profile's side on the hole's rim at the face, or up to 4e-6 into the hole or
/// 6e-6 short of it: below the face the side is in the hole, so the pocket and the hole are one opening, and the walls
/// left on either side of it run out at the rim's one point. The slab joins them elsewhere, so each is taken
/// back to a corner of its own, recorded and warned, as for any cut (PF8475).
#[test]
fn a_leaning_side_on_a_hole_s_rim_ends_in_two_corners() {
    let (body, top) = drilled_slab();
    let (sin, cos) = (PI / 6.0).sin_cos();
    let r = rect(6.0 * cos, 4.0);
    // the side is at 21 on the face; at 24.01 it is clear of the rim there, and nothing touches
    for (at, touch) in [
        (23.99, false),
        (23.999_996, true),
        (23.999_999, true),
        (24.0, true),
        (24.000_001, true),
        (24.000_004, true),
        (24.000_006, true),
        (24.01, false),
    ] {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([at, 15.0, 10.0], [sin, 0.0, cos], [cos, 0.0, -sin]),
            face: top,
            at: p(5.0, 5.0, 10.0),
            depth: -2.0,
        };
        let done = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
        let out = done.body.body();
        // 6 x 4 by 2, less the hole's part of it
        let gone = |s: f64| beyond(at - 23.0 + s * sin / cos);
        let want = 48.0 - integral(-2.0, 0.0, gone);
        near(volume(&body) - volume(out), want, 1e-5);
        let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{at}: {found:?}");
        let how = Removal::Opened;
        let opened: Vec<Entity> = done
            .report
            .warnings
            .iter()
            .filter(|w| w.kind == WarningKind::FeatureRemoved { how })
            .map(|w| w.entity)
            .collect();
        assert_eq!(opened.len(), usize::from(touch), "{at}");
        assert!(
            !(done.report.warnings.iter()).any(|w| matches!(w.kind, WarningKind::Pinched { .. })),
            "{at}"
        );
        for v in opened {
            let Entity::Vertex(v) = v else {
                panic!("{at}: {v:?}");
            };
            let v = out.vertex(v).unwrap().point();
            near((v - p(21.0, 15.0, 10.0)).length(), 0.0, 0.01);
        }
        assert!(open_at(out, p(20.0, 15.0, 9.0)) && open_at(out, p(21.0, 15.0, 9.0)));
        assert!(!open_at(out, p(20.9, 16.2, 9.9)));
    }
}

/// The lean again, on a bar that ends across the hole's middle, sunk through: the two prongs beside the hole
/// are left with the rim's one point between them and nothing else. That contact is all that holds them
/// together, so it stays one vertex, named (PF8475).
#[test]
fn a_leaning_side_that_leaves_two_prongs_one_point_names_it() {
    let bar = block(
        &frame([20.0, 13.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [20.0, 4.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    let drill = cylinder(
        &frame([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.0),
        Length::from_mm(12.0),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&bar, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = the_face(&body, |f| f.bounding_box().unwrap().min().z > 9.0);
    let (sin, cos) = (PI / 6.0).sin_cos();
    let r = rect(6.0 * cos, 6.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([24.0, 15.0, 10.0], [sin, 0.0, cos], [cos, 0.0, -sin]),
        face: top,
        at: p(35.0, 15.0, 10.0),
        depth: -12.0,
    };
    let done = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    let out = done.body.body();
    let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
    let [Finding::VertexNotManifold { vertex, pieces: 2 }] = found.list[..] else {
        panic!("{found:?}");
    };
    let v = out.vertex(vertex).unwrap().point();
    near((v - p(21.0, 15.0, 10.0)).length(), 0.0, 1e-5);
    let named: Vec<Point3> = done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Pinched { at } => Some(p(at[0].mm(), at[1].mm(), at[2].mm())),
            _ => None,
        })
        .collect();
    assert_eq!(named, [v]);
}

/// `body` cut by the faces of the box from `lo` to `hi`, its solid as it was.
fn cut_along(body: &Brep, lo: [f64; 3], hi: [f64; 3], how: Imprint) -> Brep {
    let tool = block(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| imprint(body, &tool, how, cx)).unwrap().body
}

/// The face of `body` for which `of` holds; there is one.
fn the_face(body: &Brep, of: impl Fn(&scx_brep::Face<'_>) -> bool) -> FaceId {
    let found: Vec<FaceId> = body.faces().filter(of).map(scx_brep::Face::id).collect();
    let [one] = found[..] else {
        panic!("{found:?}");
    };
    one
}

/// The slab of [`drilled_slab`] cut along y = 15, so that its hole's wall is two faces: a profile is said
/// to be cut off by the half it runs into, by both where it runs into both, each with a point of its cut
/// over or under that half.
#[test]
fn a_hole_s_wall_in_two_faces_is_named_by_the_one_that_cuts() {
    let body = cut_along(
        &drilled_slab().0,
        [-1.0, 15.0, -1.0],
        [41.0, 32.0, 11.0],
        Imprint::Edges,
    );
    let half = |upper: bool| {
        the_face(&body, |f| {
            matches!(f.surface(), Surface::Cylinder(_))
                && (f.inner_point().unwrap().y > 15.0) == upper
        })
    };
    let (lower, upper) = (half(false), half(true));
    let tops: Vec<FaceId> = body
        .faces()
        .filter(|f| f.bounding_box().unwrap().min().z > 9.0)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 2);
    // the profile's middle and height, and the halves it is cut off by
    for (x, y, h, by) in [
        (20.0, 14.0, 1.0, vec![lower]),
        (20.0, 16.0, 1.0, vec![upper]),
        (20.0, 15.0, 4.0, vec![lower, upper]),
        // its side ends on the line between the halves, 4e-6 past it, and 0.01 past it
        (21.0, 14.5, 1.0, vec![lower]),
        (21.0, 14.500_004, 1.0, vec![lower]),
        (21.0, 14.51, 1.0, vec![lower, upper]),
    ] {
        for &face in &tops {
            for depth in [1.0, -1.0] {
                let r = rect(1.0, h);
                let e = Emboss {
                    regions: std::slice::from_ref(&r),
                    plane: frame([x, y, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                    face,
                    at: p(5.0, 5.0, 10.0),
                    depth,
                };
                let (_, cut) = built(&body, &e).unwrap();
                let mut want = by.clone();
                want.sort();
                let named: Vec<FaceId> = cut.iter().map(|c| c.1).collect();
                assert_eq!(named, want, "{x} {y} by {depth}");
                for (_, by, at) in cut {
                    near((at.x - 20.0).hypot(at.y - 15.0), 1.0, 1e-9);
                    assert_eq!(at.y > 15.0, by == upper, "{at:?}");
                    assert!((at.x - x).abs() < 0.5 + 1e-5 && (at.y - y).abs() < 0.5 * h + 1e-5);
                    let up = (at.z - 10.0) / depth;
                    assert!((-1e-9..=1.0 + 1e-9).contains(&up), "{at:?}");
                }
            }
        }
    }
}

/// The same of a drilled rod's hole, whose wall the cut along y = 0 leaves in one face on one side and, at its
/// seam at height 10.8, in two on the other, and of the rod's end in two halves: the hole goes on through the
/// ring, and the ring's end is one face along both halves.
#[test]
fn a_rod_s_end_and_hole_in_several_faces_are_named_by_those_that_cut() {
    let rod = cut_along(
        &drilled(Round::Rod, 0.0).0,
        [-41.0, 0.0, -1.0],
        [41.0, 41.0, 21.0],
        Imprint::Edges,
    );
    let wall = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9);
    let face = rod.faces().find(wall).unwrap().id();
    assert_eq!(rod.faces().filter(wall).count(), 2);
    let bore = |at: Point3| {
        the_face(&rod, |f| {
            let q = f.inner_point().unwrap();
            matches!(f.surface(), Surface::Cylinder(_))
                && !wall(f)
                && (q.y > 0.0) == (at.y > 0.0)
                && (at.y < 0.0 || (q.z > 10.8) == (at.z > 10.8))
        })
    };
    let end = |at: Point3| {
        the_face(&rod, |f| {
            f.bounding_box().unwrap().min().z > 19.0
                && (f.inner_point().unwrap().y > 0.0) == (at.y > 0.0)
        })
    };
    // the profile's middle, width and height, and how many faces cut it off
    for (y, z, w, h, count) in [
        (0.5, 10.8, 0.5, 0.5, 2),
        (0.5, 11.05, 0.5, 0.4, 1),
        (-0.5, 10.8, 0.5, 0.5, 1),
        (0.0, 10.8, 2.0, 0.5, 3),
        (2.0, 20.0, 2.0, 3.0, 1),
        (-2.0, 20.0, 2.0, 3.0, 1),
        (0.4, 20.0, 2.0, 3.0, 2),
    ] {
        for depth in [1.0, -1.0] {
            let r = rect(w, h);
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: frame([30.0, y, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                face,
                at: p(30.0, 0.0, z),
                depth,
            };
            let (_, cut) = built(&rod, &e).unwrap();
            assert_eq!(cut.len(), count, "{y} {z} by {depth}: {cut:?}");
            for (_, by, at) in cut {
                let want = if z < 20.0 { bore(at) } else { end(at) };
                assert_eq!(by, want, "{at:?}");
            }
        }
    }
}

/// A block's side in two faces under one edge line of its top, which is whole: the slab has one side
/// along both.
#[test]
fn a_block_s_side_in_two_faces_is_named_by_the_one_that_cuts() {
    let (block, _) = slab();
    let body = cut_along(
        &block,
        [20.0, -5.0, -1.0],
        [41.0, 0.0, 11.0],
        Imprint::EdgesAndFaces,
    );
    let half = |far: bool| {
        the_face(&body, |f| {
            f.bounding_box().unwrap().max().y < 1.0 && (f.inner_point().unwrap().x > 20.0) == far
        })
    };
    let (low, high) = (half(false), half(true));
    let top = the_face(&body, |f| f.bounding_box().unwrap().min().z > 9.0);
    for (x, by) in [
        (15.0, vec![low]),
        (25.0, vec![high]),
        (20.0, vec![low, high]),
    ] {
        for depth in [1.0, -1.0] {
            let r = rect(4.0, 4.0);
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: frame([x, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: top,
                at: p(5.0, 5.0, 10.0),
                depth,
            };
            let (out, cut) = built(&body, &e).unwrap();
            near(volume(&out) - volume(&body), 8.0 * depth, 1e-9);
            let mut want = by.clone();
            want.sort();
            let named: Vec<FaceId> = cut.iter().map(|c| c.1).collect();
            assert_eq!(named, want, "{x} by {depth}");
            for (_, by, at) in cut {
                near(at.y, 0.0, 1e-9);
                assert_eq!(at.x > 20.0, by == high, "{at:?}");
                assert!((at.x - x).abs() < 2.0 + 1e-9);
            }
        }
    }
}

/// A profile whose side runs flush with the face's end and steps out past it is cut off there: the
/// flush part alone is the profile's own, and the warning is given for the step.
#[test]
fn a_step_past_a_flush_side_is_cut_off() {
    let (body, top) = slab();
    let shape = |c: &[(f64, f64)]| {
        let c: Vec<Point2> = c.iter().map(|&(x, y)| Point2::new(x, y)).collect();
        let sides = (0..c.len())
            .map(|i| Segment::line(c[i], c[(i + 1) % c.len()]))
            .collect();
        Region::new(sides, Vec::new(), doc().resolution()).unwrap()
    };
    let step = shape(&[
        (-3.0, -2.0),
        (0.0, -2.0),
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 2.0),
        (-3.0, 2.0),
    ]);
    // one leg 2 over the face, the other by 4e-6, which is left out
    let legs = shape(&[
        (1.0, -1.0),
        (-0.000_004, -1.0),
        (-0.000_004, -3.0),
        (3.0, -3.0),
        (3.0, 3.0),
        (-2.0, 3.0),
        (-2.0, 1.0),
        (1.0, 1.0),
    ]);
    for (r, area) in [(step, 12.0), (legs, 4.0)] {
        for depth in [-1.0, 1.0] {
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: frame([40.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: top,
                at: p(5.0, 5.0, 10.0),
                depth,
            };
            let (out, cut) = built(&body, &e).unwrap();
            near(volume(&out) - volume(&body), depth * area, 1e-6);
            let [(1, _, at)] = cut[..] else {
                panic!("{area} {depth}: {cut:?}");
            };
            near(at.x, 40.0, 1e-9);
        }
    }
}

/// A flat side stored as two faces is one wall: a profile across the edge they share is whole,
/// whichever of them is picked, and is cut off only where the side ends.
#[test]
fn a_flat_side_in_two_faces_is_one_wall() {
    let c = [
        (0.0, 0.0),
        (20.0, 0.0),
        (40.0, 0.0),
        (40.0, 30.0),
        (0.0, 30.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let sides = (0..5)
        .map(|i| Segment::line(c[i], c[(i + 1) % 5]))
        .collect();
    let outline = Region::new(sides, Vec::new(), doc().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let upright = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let body = with_cx(|cx| extrude(&outline, &upright, span, cx))
        .unwrap()
        .body;
    let walls: Vec<FaceId> = body
        .faces()
        .filter(|f| f.bounding_box().is_some_and(|b| b.max().y < 1.0))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), 2);
    let r = rect(6.0, 4.0);
    for face in walls {
        for depth in [-2.0, 2.0] {
            for (x, z, area, cuts) in [(21.0, 5.0, 24.0, 0), (21.0, 9.0, 18.0, 1)] {
                let e = Emboss {
                    regions: std::slice::from_ref(&r),
                    plane: frame([x, 0.0, z], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
                    face,
                    at: p(x, 0.0, z),
                    depth,
                };
                let (out, cut) = built(&body, &e).unwrap();
                near(volume(&out) - volume(&body), depth * area, 1e-6);
                assert_eq!(cut.len(), cuts, "{z} {depth}: {cut:?}");
            }
        }
    }
}

/// A closed polygon.
fn polygon(c: &[(f64, f64)]) -> Region {
    let at = |i: usize| Point2::new(c[i % c.len()].0, c[i % c.len()].1);
    let sides = (0..c.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect();
    Region::new(sides, Vec::new(), doc().resolution()).unwrap()
}

/// The emboss of `r` by `depth` under `proofs`, checked clean; the volume it adds.
fn added(body: &Brep, r: &Region, plane: Frame, face: FaceId, depth: f64, proofs: Proofs) -> f64 {
    let d = doc();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let e = Emboss {
        regions: std::slice::from_ref(r),
        plane,
        face,
        at: plane.origin(),
        depth,
    };
    let out = emboss(body, &e, &mut cx).unwrap();
    let out = out.body.body();
    assert!(check(out, &mut cx, Scope::Full).unwrap().is_clean());
    volume(out) - volume(body)
}

/// How a block's top ends at x = 38.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Beside {
    /// A chamfer falls away from it.
    Chamfer,
    /// A slope rises out of it, away from it.
    Rise,
    /// The side leans in under it, to x = 36, and goes down from there.
    Under,
    /// A slope rises out of it and leans back over it, to x = 36, where the block ends.
    Over,
}

/// PF6779. A letter 6 x 4 on a block's top, `gap` from an edge where the next face makes 30, 45 or 60
/// degrees with the top. Raised or sunk by 2, wholly on the top, it adds or removes its whole prism, less
/// only what the block has not there (sunk where the side leans in under the letter) or has already
/// (raised where a slope hangs over it). The face beside the wall used to be carried on through
/// the slab, and cut the letter off: 40.78 for 48 beside the 45 degree chamfer.
#[test]
fn a_letter_near_a_leaning_side_is_whole() {
    let square = rect(6.0, 4.0);
    for degrees in [30.0_f64, 45.0, 60.0] {
        // the slope goes 2 across and `fall` up or down
        let fall = 2.0 * degrees.to_radians().tan();
        for beside in [Beside::Chamfer, Beside::Rise, Beside::Under, Beside::Over] {
            let side = match beside {
                Beside::Chamfer => vec![(40.0, 0.0), (40.0, 10.0 - fall), (38.0, 10.0)],
                Beside::Rise => vec![(40.0, 0.0), (40.0, 10.0 + fall), (38.0, 10.0)],
                Beside::Under => vec![(36.0, 0.0), (36.0, 10.0 - fall), (38.0, 10.0)],
                Beside::Over => vec![
                    (40.0, 0.0),
                    (40.0, 10.0 + fall),
                    (36.0, 10.0 + fall),
                    (38.0, 10.0),
                ],
            };
            let mut c = vec![(0.0, 0.0)];
            c.extend(side);
            c.push((0.0, 10.0));
            let body = with_cx(|cx| {
                extrude(
                    &polygon(&c),
                    &frame([0.0, 30.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
                    Span::new(Length::from_mm(0.0), Length::from_mm(30.0)),
                    cx,
                )
            })
            .unwrap()
            .body;
            let level = |f: &scx_brep::Face<'_>| {
                f.bounding_box()
                    .is_some_and(|b| (b.min().z - 10.0).abs() < 1e-3 && b.max().z - 10.0 < 1e-3)
            };
            let top = body.faces().find(level).unwrap().id();
            let twin = nurbs_twin(&body, &[]).unwrap().body;
            let twin_top = twin.faces().find(level).unwrap().id();
            for gap in [0.1, 1.0] {
                // The area the slope takes from the letter's section, 2 high: it comes `2 - gap` in over
                // the height it reaches, and stays there under a side that goes on down.
                let across = 2.0 / fall;
                let h = fall.min(2.0);
                let wedge = 0.5 * (h * across - gap).max(0.0).powi(2) / across;
                let below = wedge + (2.0 - h) * (2.0 - gap);
                let plane = frame([35.0 - gap, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                for (depth, want) in [
                    (
                        2.0,
                        if beside == Beside::Over {
                            48.0 - 4.0 * wedge
                        } else {
                            48.0
                        },
                    ),
                    (
                        -2.0,
                        if beside == Beside::Under {
                            4.0 * below - 48.0
                        } else {
                            -48.0
                        },
                    ),
                ] {
                    for (body, top) in [(&body, top), (&twin, twin_top)] {
                        for proofs in [Proofs::Sample, Proofs::Prove] {
                            let got = added(body, &square, plane, top, depth, proofs);
                            assert!(
                                (got - want).abs() < 1e-6,
                                "{degrees} {beside:?} {gap} {depth} {proofs:?}: {got} for {want}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The same on a rod of radius 30 beside a cone that goes in or out by 5 over a height of 5.
#[test]
fn a_letter_on_a_wall_beside_a_cone_is_whole() {
    let square = rect(6.0, 4.0);
    for end in [25.0, 35.0] {
        let side = polygon(&[
            (0.0, 0.0),
            (30.0, 0.0),
            (30.0, 20.0),
            (end, 25.0),
            (0.0, 25.0),
        ]);
        let turned = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let body = with_cx(|cx| revolve(&side, &turned, Turn::Full, cx))
            .unwrap()
            .body;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        for gap in [0.1, 1.0] {
            let plane = frame([30.0, 0.0, 18.0 - gap], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            for (depth, want) in [
                (2.0, 4.0 * strip(30.0, 32.0, 3.0)),
                (-2.0, -4.0 * strip(28.0, 30.0, 3.0)),
            ] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    near(
                        added(&body, &square, plane, wall, depth, proofs),
                        want,
                        1e-6,
                    );
                }
            }
        }
    }
}

/// A hole drilled askew through a block's top goes on straight through a raised letter over it, and a
/// sunk one leaves it as it was; the letter keeps its size.
#[test]
fn a_drilled_hole_goes_on_through_a_letter() {
    let (block, _) = slab();
    let lean = 30.0_f64.to_radians();
    let axis = [lean.sin(), 0.0, lean.cos()];
    let from = [20.0 - 30.0 * axis[0], 15.0, 10.0 - 30.0 * axis[2]];
    let drill = cylinder(
        &frame(from, axis, [0.0, 1.0, 0.0]),
        Length::from_mm(0.5),
        Length::from_mm(60.0),
        &doc(),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&block, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 9.0))
        .unwrap()
        .id();
    let plane = frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    // a level section of the hole is an ellipse
    let hole = PI * 0.25 / lean.cos();
    for depth in [2.0, -2.0] {
        let got = added(&body, &rect(8.0, 4.0), plane, top, depth, Proofs::Sample);
        near(got, depth * (32.0 - hole), 1e-6);
    }
}

/// The section of an opening through a wall, or of a post on it, drawn round (0, 0).
fn opening(shape: &str) -> Region {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let segs = match shape {
        "circle" => vec![Segment::circle(q(0.0, 0.0), 0.5, Sense::Forward)],
        "square" => return rect(1.0, 1.0),
        "slot" => vec![
            Segment::line(q(-0.6, -0.4), q(0.6, -0.4)),
            Segment::arc(q(0.6, 0.0), q(0.6, -0.4), q(0.6, 0.4), Sense::Forward),
            Segment::line(q(0.6, 0.4), q(-0.6, 0.4)),
            Segment::arc(q(-0.6, 0.0), q(-0.6, 0.4), q(-0.6, -0.4), Sense::Forward),
        ],
        "oval" => {
            let k = 0.552_284_749_830_793_4;
            let quarter = |s: f64, t: f64, flip: bool| {
                let c = [
                    q(0.8 * s, 0.0),
                    q(0.8 * s, 0.45 * k * t),
                    q(0.8 * k * s, 0.45 * t),
                    q(0.0, 0.45 * t),
                ];
                let [p0, p1, p2, p3] = if flip { [c[3], c[2], c[1], c[0]] } else { c };
                Segment::Cubic {
                    start: p0,
                    c1: p1,
                    c2: p2,
                    end: p3,
                }
            };
            vec![
                quarter(1.0, 1.0, false),
                quarter(-1.0, 1.0, true),
                quarter(-1.0, -1.0, false),
                quarter(1.0, -1.0, true),
            ]
        }
        "ellipse" => vec![
            Segment::Ellipse {
                centre: q(0.0, 0.0),
                major: Vec2::new(0.8, 0.0),
                ratio: 0.5,
                start: q(0.8, 0.0),
                end: q(-0.8, 0.0),
                sense: Sense::Forward,
            },
            Segment::Ellipse {
                centre: q(0.0, 0.0),
                major: Vec2::new(0.8, 0.0),
                ratio: 0.5,
                start: q(-0.8, 0.0),
                end: q(0.8, 0.0),
                sense: Sense::Forward,
            },
        ],
        _ => unreachable!(),
    };
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

/// What a wall of radius 30 loses of the ring between the radii `r` to the section `shape` run straight
/// across it along the ring's x: over the section's width `y`, its height there by the ring's reach.
fn straight_part(shape: &str, (r1, r2): (f64, f64)) -> f64 {
    let reach = |y: f64| (r2 * r2 - y * y).sqrt() - (r1 * r1 - y * y).sqrt();
    // two half discs of radius `r`, `c` to either side
    let rounds = |c: f64, r: f64| {
        2.0 * integral(0.0, FRAC_PI_2, |t| {
            2.0 * (r * t.cos()).powi(2) * reach(c + r * t.sin())
        })
    };
    let flat = |c: f64, h: f64| h * integral(-c, c, reach);
    match shape {
        "circle" => rounds(0.0, 0.5),
        "square" => flat(0.5, 1.0),
        "slot" => flat(0.6, 0.8) + rounds(0.6, 0.4),
        // four cubics: x and z of the first at `t`
        "oval" => {
            let k = 0.552_284_749_830_793_4;
            let at = |c: [f64; 4], t: f64| {
                let u = 1.0 - t;
                c[0] * u * u * u + 3.0 * (c[1] * u * u * t + c[2] * u * t * t) + c[3] * t * t * t
            };
            let rate = |c: [f64; 4], t: f64| {
                let u = 1.0 - t;
                3.0 * ((c[1] - c[0]) * u * u + 2.0 * (c[2] - c[1]) * u * t + (c[3] - c[2]) * t * t)
            };
            let (x, z) = ([0.8, 0.8, 0.8 * k, 0.0], [0.0, 0.45 * k, 0.45, 0.45]);
            -4.0 * integral(0.0, 1.0, |t| at(z, t) * rate(x, t) * reach(at(x, t)))
        }
        _ => unreachable!(),
    }
}

/// `body` with every side of the opening or post along `way` at (`at`) held as a net.
fn sides_as_nets(body: &Brep, at: Point3, way: Vec3) -> Brep {
    let sides: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            let b = f.bounding_box().unwrap();
            let floor =
                matches!(f.surface(), Surface::Plane(q) if q.frame().z().as_vec().dot(way).abs() > 0.99);
            let far = |p: Point3| (p - at).cross(way).length();
            !floor && far(b.min()) < 6.0 && far(b.max()) < 6.0
        })
        .map(scx_brep::Face::id)
        .collect();
    let twin = nurbs_twin_of(body, &sides).unwrap();
    // a freeform side is a net already
    assert!(sides.iter().all(|f| {
        twin.rewritten.contains(f) || matches!(body.face(*f).unwrap().surface(), Surface::Nurbs(_))
    }));
    twin.body
}

/// The prism of `shape` along `way`, from 8 before `at` to 8 past it.
fn through(shape: &str, at: Point3, way: Vec3, x: Vec3) -> Brep {
    let span = Span::new(Length::from_mm(-8.0), Length::from_mm(8.0));
    let on = Frame::new(at, way, x).unwrap();
    with_cx(|cx| extrude(&opening(shape), &on, span, cx))
        .unwrap()
        .body
}

/// A letter over an opening of a round wall is the ring's part less the opening run straight on, whatever
/// the opening's section and whatever holds its sides, on a rod and in a bore; and one round a post
/// that stands on the wall meets the post all the way up, and all the way down. Square to the wall the sides
/// would flare: by 1.3e-2 over the round hole of radius 0.5, by 2.4e-2 over the slot.
#[test]
fn a_letter_over_an_opening_or_round_a_post_meets_its_straight_sides() {
    let at = p(30.0, 0.0, 10.0);
    for (kind, post) in [
        (Round::Rod, false),
        (Round::Bore, false),
        (Round::Rod, true),
    ] {
        let bare = round(kind, 30.0);
        let out = if kind == Round::Bore {
            -Vec3::X
        } else {
            Vec3::X
        };
        for shape in ["circle", "square", "slot", "oval"] {
            let how = if post {
                BooleanOp::Union
            } else {
                BooleanOp::Subtract
            };
            let stored = with_cx(|cx| boolean(&bare, &through(shape, at, out, Vec3::Y), how, cx))
                .unwrap()
                .body;
            let nets = sides_as_nets(&stored, at, out);
            for (held, body) in [("stored", &stored), ("nets", &nets)] {
                let face = body
                    .faces()
                    .find(|f| {
                        matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9)
                    })
                    .unwrap()
                    .id();
                for depth in [1.0, -1.0] {
                    if depth < 0.0 && !post {
                        continue;
                    }
                    let r = rect(6.0, 4.0);
                    let e = Emboss {
                        regions: std::slice::from_ref(&r),
                        plane: Frame::new(at, out, Vec3::Y).unwrap(),
                        face,
                        at: p(30.0, 2.9, 10.0),
                        depth,
                    };
                    let to = 30.0 + depth * out.x;
                    let ring = (to.min(30.0), to.max(30.0));
                    let want = 4.0 * strip(ring.0, ring.1, 3.0) - straight_part(shape, ring);
                    let (got, _) = built(body, &e).unwrap_or_else(|e| {
                        panic!("{kind:?} {post} {shape} {held} {depth}: {e:?}")
                    });
                    near(volume(&got) - volume(body), depth * want, 1e-6);
                }
            }
        }
    }
}

/// A square and a round hole through a block's top at 30 degrees go on at that slant through a raised letter,
/// held as they are or as nets. The volume cannot tell: a side square to the top has the same.
#[test]
fn a_leaning_opening_goes_on_at_its_slant() {
    let (block, _) = slab();
    let at = p(20.0, 15.0, 10.0);
    let (s, c) = 30.0_f64.to_radians().sin_cos();
    let way = Vec3::new(s, 0.0, c);
    for shape in ["circle", "square"] {
        let tool = through(shape, at, way, Vec3::X);
        let stored = with_cx(|cx| boolean(&block, &tool, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        for body in [&stored, &sides_as_nets(&stored, at, way)] {
            let top = body
                .faces()
                .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 9.9))
                .unwrap()
                .id();
            let r = rect(6.0, 4.0);
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: top,
                at: p(17.5, 15.0, 10.0),
                depth: 2.0,
            };
            let (got, _) = built(body, &e).unwrap();
            let up = 1.9;
            let middle = at + way * (up / c);
            // 0.5 across the way is 0.5 / cos 30 along the top
            for off in [-0.57, 0.57] {
                assert!(open_at(&got, middle + Vec3::X * off), "{shape} {off}");
            }
            for off in [-0.59, 0.59] {
                assert!(!open_at(&got, middle + Vec3::X * off), "{shape} {off}");
            }
        }
    }
}

/// The letter 6 x 4 over a tapered round opening at the middle of it, raised by `depth` on the rod (`out` 1) or
/// in the bore (`out` -1) of radius 30: the ring's part less the cone's, whose radius at `x` from the wall's
/// axis is `cone(x)`. Along the wall's axis the cone takes twice the root over it at each point.
fn over_a_cone(out: f64, depth: f64, cone: impl Fn(f64) -> f64) -> f64 {
    let to = 30.0 + out * depth;
    let (r1, r2) = (to.min(30.0), to.max(30.0));
    let taken = integral(r1, r2, |r| {
        // the turn the cone's rim is at on this radius
        let mut most = 0.0_f64;
        for _ in 0..60 {
            most = (cone(r * most.cos()) / r).asin();
        }
        r * integral(-FRAC_PI_2, FRAC_PI_2, |u| {
            let t = most * u.sin();
            let (y, x) = (r * t.sin(), r * t.cos());
            let up = (cone(x).powi(2) - y * y).max(0.0).sqrt();
            most * u.cos() * 2.0 * up
        })
    });
    4.0 * strip(r1, r2, 3.0) - taken
}

/// A tapered hole of a round wall goes on along its own cone through raised text, on a rod and in a bore,
/// opening outwards or closing; and where its cone would close under the text's top the letter is refused, and
/// one beside it is whole.
#[test]
fn raised_text_over_a_tapered_hole_of_a_round_wall_goes_on_along_its_cone() {
    let on = frame([22.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let raise = |body: &Brep, out: f64, z: f64, depth: f64| {
        let wall = the_face(
            body,
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9),
        );
        let r = rect(6.0, 4.0);
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([30.0, 0.0, z], [out, 0.0, 0.0], [0.0, 1.0, 0.0]),
            face: wall,
            at: p(30.0, 0.0, z),
            depth,
        };
        built(body, &e).map(|(got, _)| volume(&got) - volume(body))
    };
    for (kind, out) in [(Round::Rod, 1.0), (Round::Bore, -1.0)] {
        let bare = round(kind, 30.0);
        for (first, last) in [(0.5, 0.82), (1.6, 0.4)] {
            let radii = [first, last].map(Length::from_mm);
            let drill = with_cx(|cx| scx_make::cone(&on, radii, Length::from_mm(20.0), cx))
                .unwrap()
                .body;
            let body = with_cx(|cx| boolean(&bare, &drill, BooleanOp::Subtract, cx))
                .unwrap()
                .body;
            let want = over_a_cone(out, 1.0, |x| first + (last - first) * (x - 22.0) / 20.0);
            near(raise(&body, out, 10.0, 1.0).unwrap(), want, 1e-6);
            let whole = 4.0 * strip(30.0_f64.min(30.0 + out), 30.0_f64.max(30.0 + out), 3.0);
            near(raise(&body, out, 15.0, 1.0).unwrap(), whole, 1e-6);
        }
    }
    // the apex 2 over the wall
    let radii = [2.5, 0.0].map(Length::from_mm);
    let drill = with_cx(|cx| scx_make::cone(&on, radii, Length::from_mm(10.0), cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&round(Round::Rod, 30.0), &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let want = over_a_cone(1.0, 1.5, |x| 0.25 * (32.0 - x));
    near(raise(&body, 1.0, 10.0, 1.5).unwrap(), want, 1e-6);
    let Err(EmbossCause::OpeningCloses {
        profile: 1, face, ..
    }) = raise(&body, 1.0, 10.0, 3.0)
    else {
        panic!("not refused by its opening");
    };
    assert!(matches!(
        body.face(face).unwrap().surface(),
        Surface::Cone(_)
    ));
}

/// An opening square to a block's top is one whatever holds its sides: raised text over it builds.
#[test]
fn raised_text_over_a_square_opening_held_as_nets_builds() {
    let (block, _) = slab();
    let at = p(20.0, 15.0, 10.0);
    for (shape, area) in [("circle", PI * 0.25), ("square", 1.0)] {
        let tool = through(shape, at, Vec3::Z, Vec3::X);
        let body = with_cx(|cx| boolean(&block, &tool, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let body = sides_as_nets(&body, at, Vec3::Z);
        let r = rect(6.0, 4.0);
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face: the_face(&body, |f| f.bounding_box().unwrap().min().z > 9.9),
            at: p(17.5, 15.0, 10.0),
            depth: 1.0,
        };
        let (got, _) = built(&body, &e).unwrap();
        near(volume(&got) - volume(&body), 24.0 - area, 1e-6);
    }
}

/// A hole of a bore's wall that opens towards the bore's axis, its apex 2 deep in the wall: raised inwards the
/// letter goes along the cone at every height, since the apex is on the wall's other side. On the rod the same
/// cone closes over the wall. The Full check finds nothing, but leaves the wall and the cone
/// undecided where they meet highest or lowest, wherever their seams are, as after a plain Boolean.
#[test]
fn raised_text_over_a_hole_that_opens_into_a_bore_goes_on_along_its_cone() {
    let way = Vec3::new(0.5_f64.cos(), 0.5_f64.sin(), 0.0);
    let radii = [2.5, 0.0].map(Length::from_mm);
    let on = Frame::new(
        p(0.0, 0.0, 10.0) + way * 22.0,
        way,
        Vec3::new(-1.0, 1.0, 0.6),
    )
    .unwrap();
    let drill = with_cx(|cx| scx_make::cone(&on, radii, Length::from_mm(10.0), cx))
        .unwrap()
        .body;
    for (kind, out) in [(Round::Bore, -1.0), (Round::Rod, 1.0)] {
        let bare = round(kind, 30.0);
        let body = with_cx(|cx| boolean(&bare, &drill, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let r = rect(6.0, 4.0);
        let at = p(0.0, 0.0, 10.0) + way * 30.0;
        for depth in [2.0, 3.0] {
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: Frame::new(at, way * out, Vec3::Z.cross(way)).unwrap(),
                face: the_face(
                    &body,
                    |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9),
                ),
                at,
                depth,
            };
            let got = with_cx(|cx| emboss(&body, &e, cx));
            if out > 0.0 {
                assert!(matches!(
                    got,
                    Err(FeatureError::Op {
                        cause: EmbossCause::OpeningCloses { profile: 1, .. },
                        ..
                    })
                ));
            } else {
                let want = over_a_cone(out, depth, |x| 0.25 * (32.0 - x));
                let got = got.unwrap();
                let got = got.body.body();
                let found = with_cx(|cx| check(got, cx, Scope::Full)).unwrap();
                assert!(found.list.is_empty(), "{found:?}");
                // the wall and the cone, at the rim's top or foot, and nothing else
                let round = |f: FaceId| got.face(f).unwrap().surface().clone();
                let known = |u: &Undecided| {
                    let Undecided::SsiRefused { a, b, cause } = u else {
                        return false;
                    };
                    let pair = match (round(*a), round(*b)) {
                        (Surface::Cylinder(c), Surface::Cone(_))
                        | (Surface::Cone(_), Surface::Cylinder(c)) => {
                            (c.radius().mm() - 30.0).abs() < 1e-9
                        }
                        _ => false,
                    };
                    let ends = [0.5, -0.5].map(|up| at + Vec3::Z * up);
                    let there = |q: Point3| ends.iter().any(|e| (q - *e).length() < 1e-5);
                    pair && cause.name() == "ssi_unresolved" && cause.at().is_some_and(there)
                };
                assert!(
                    found.undecided.len() <= 1 && found.undecided.iter().all(known),
                    "{found:?}"
                );
                near(volume(got) - volume(&body), want, 1e-6);
            }
        }
    }
}

/// The prism of `profile`, drawn in x and z about (20, 10), from y = 14.5 to 15.5; or `turned`, in y and z about
/// (15, 10), from x = 10 to 30.
fn across(profile: Vec<Segment>, turned: bool) -> Brep {
    let (on, long) = if turned {
        (
            frame([10.0, 15.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            20.0,
        )
    } else {
        (
            frame([20.0, 15.5, 10.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
            1.0,
        )
    };
    let r = Region::new(profile, Vec::new(), doc().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(long));
    with_cx(|cx| extrude(&r, &on, span, cx)).unwrap().body
}

/// A window through a block's top with one flat side or more at a slant to it has no way carried on: raised text
/// over it is refused by name, whatever holds the sides. Square to the top it would be off by the slant, 2.0e-1
/// over the drafted window. A window with a rounded edge has no way on there, and the text ends square to the top.
#[test]
fn raised_text_over_a_drafted_window_is_refused() {
    let (block, _) = slab();
    let at = p(20.0, 15.0, 10.0);
    // 1 wide at the top, a tenth wider on each side for each mm up
    let leaning = || {
        lines(&[
            (-0.4, -1.0),
            (0.4, -1.0),
            (0.6, 1.0),
            (-0.6, 1.0),
            (-0.4, -1.0),
        ])
    };
    let window = across(leaning(), false);
    let drafted = {
        let wide = {
            let r = Region::new(leaning(), Vec::new(), doc().resolution()).unwrap();
            let on = frame([20.0, 16.0, 10.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(2.0));
            with_cx(|cx| extrude(&r, &on, span, cx)).unwrap().body
        };
        with_cx(|cx| boolean(&wide, &across(leaning(), true), BooleanOp::Intersect, cx))
            .unwrap()
            .body
    };
    let rounded = {
        let (l, r) = ((-0.5, -0.3), (0.5, -0.3));
        let mut side = vec![Segment::line(
            Point2::new(-0.5, -1.0),
            Point2::new(0.5, -1.0),
        )];
        side.push(Segment::line(Point2::new(0.5, -1.0), Point2::new(r.0, r.1)));
        side.push(arc((0.8, -0.3), r, (0.8, 0.0), Sense::Reversed));
        side.extend([
            Segment::line(Point2::new(0.8, 0.0), Point2::new(0.8, 1.0)),
            Segment::line(Point2::new(0.8, 1.0), Point2::new(-0.8, 1.0)),
            Segment::line(Point2::new(-0.8, 1.0), Point2::new(-0.8, 0.0)),
        ]);
        side.push(arc((-0.8, -0.3), (-0.8, 0.0), l, Sense::Reversed));
        side.push(Segment::line(
            Point2::new(l.0, l.1),
            Point2::new(-0.5, -1.0),
        ));
        across(side, false)
    };
    for (tool, mouth) in [(&window, None), (&drafted, None), (&rounded, Some(1.6))] {
        let stored = with_cx(|cx| boolean(&block, tool, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        for body in [&stored, &sides_as_nets(&stored, at, Vec3::Z)] {
            let r = rect(6.0, 4.0);
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: the_face(body, |f| f.bounding_box().unwrap().min().z > 9.9),
                at: p(17.5, 15.0, 10.0),
                depth: 1.0,
            };
            let got = built(body, &e);
            if let Some(mouth) = mouth {
                near(volume(&got.unwrap().0) - volume(body), 24.0 - mouth, 1e-6);
            } else {
                assert!(matches!(
                    got,
                    Err(EmbossCause::OpeningNotStraight { profile: 1, .. })
                ));
            }
        }
    }
}

/// On a block's top a tapered hole goes on along its cone: the letter less a frustum. Where the cone comes to
/// its apex under the letter's top, or runs into the hole beside it, the letter is refused by that name.
#[test]
fn raised_text_over_a_tapered_hole_of_a_block_goes_on_along_its_cone() {
    let (block, _) = slab();
    let cone = |radii: [f64; 2], h: f64| {
        let on = frame([20.0, 15.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let l = Length::from_mm;
        with_cx(|cx| scx_make::cone(&on, radii.map(l), l(h), cx))
            .unwrap()
            .body
    };
    let raise = |tools: &[Brep], depth: f64| {
        let tools: Vec<&Brep> = tools.iter().collect();
        let body = with_cx(|cx| boolean_all(&block, &tools, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let r = rect(6.0, 4.0);
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face: the_face(&body, |f| f.bounding_box().unwrap().min().z > 9.9),
            at: p(17.5, 15.0, 10.0),
            depth,
        };
        built(&body, &e).map(|(got, _)| volume(&got) - volume(&body))
    };
    let frustum = |a: f64, b: f64, h: f64| PI * h * (a * a + a * b + b * b) / 3.0;
    // radius 0.5 at the top, 2 in 100 and 1 in 1 wider, and 1 in 4 narrower
    near(
        raise(&[cone([0.4, 0.7], 15.0)], 1.0).unwrap(),
        24.0 - frustum(0.5, 0.52, 1.0),
        1e-6,
    );
    near(
        raise(&[cone([0.0, 1.5], 6.0)], 0.5).unwrap(),
        12.0 - frustum(1.25, 1.375, 0.5),
        1e-6,
    );
    let narrow = || cone([1.75, 0.0], 7.0);
    near(
        raise(&[narrow()], 1.0).unwrap(),
        24.0 - frustum(0.5, 0.25, 1.0),
        1e-6,
    );
    assert!(matches!(
        raise(&[narrow()], 2.5),
        Err(EmbossCause::OpeningCloses { profile: 1, .. })
    ));
    // radius 1 at the top and 2 at 1 over it, a hole of 0.5 starting 1.4 from its axis
    let beside = cylinder(
        &frame([21.9, 15.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(0.5),
        Length::from_mm(12.0),
        &doc(),
    )
    .unwrap()
    .body;
    let wide = {
        let on = frame([20.0, 15.0, 9.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let l = Length::from_mm;
        with_cx(|cx| scx_make::cone(&on, [l(0.0), l(3.0)], l(3.0), cx))
            .unwrap()
            .body
    };
    assert!(matches!(
        raise(&[wide.clone(), beside.clone()], 1.0),
        Err(EmbossCause::OpeningMeets { profile: 1, .. })
    ));
}

/// A keyway 4 wide that runs out through one end of a rod's or a bore's wall, or both, goes on straight through a
/// letter over its side: what is left is the ring's part past the keyway's flat side. Square to the wall
/// its side would lean 2/30 off it, 1.3e-1 for the letter 4 high.
#[test]
fn raised_text_beside_a_keyway_meets_its_side_run_straight_on() {
    for (kind, out) in [(Round::Rod, 1.0), (Round::Bore, -1.0)] {
        let bare = round(kind, 30.0);
        for from in [-1.0, 5.0] {
            let l = Length::from_mm;
            let key = block(
                &frame([27.0, -2.0, from], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                [l(6.0), l(4.0), l(30.0)],
                &doc(),
            )
            .unwrap()
            .body;
            let body = with_cx(|cx| boolean(&bare, &key, BooleanOp::Subtract, cx))
                .unwrap()
                .body;
            // the letter's middle on the keyway's side
            let turn = (2.0_f64 / 30.0).asin();
            let radial = Vec3::new(turn.cos(), turn.sin(), 0.0);
            let at = p(0.0, 0.0, 10.0) + radial * 30.0;
            let r = rect(3.0, 4.0);
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: Frame::new(at, radial * out, Vec3::Z.cross(radial)).unwrap(),
                face: the_face(
                    &body,
                    |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 30.0).abs() < 1e-9),
                ),
                at,
                depth: 1.0,
            };
            let (got, _) = built(&body, &e).unwrap();
            let ring = (30.0_f64.min(30.0 + out), 30.0_f64.max(30.0 + out));
            let want = 4.0
                * integral(ring.0, ring.1, |r| {
                    r * (turn + (1.5 / r).asin() - (2.0 / r).asin())
                });
            near(volume(&got) - volume(&body), want, 1e-6);
        }
    }
}

/// A flat milled in a rod's wall, 12 high between two square ends, 5 deep: a letter over its edge is cut off
/// square to the wall there, as at a chamfer, whether the flat runs out through the rod's end or not.
#[test]
fn raised_text_beside_a_milled_flat_ends_square_to_the_wall() {
    let bare = round(Round::Rod, 30.0);
    let l = Length::from_mm;
    for (from, high) in [(4.0, 12.0), (4.0, 30.0)] {
        let mill = block(
            &frame([25.0, -40.0, from], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [l(10.0), l(80.0), l(high)],
            &doc(),
        )
        .unwrap()
        .body;
        let body = with_cx(|cx| boolean(&bare, &mill, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let radial = Vec3::new(25.0 / 30.0, 275.0_f64.sqrt() / 30.0, 0.0);
        let at = p(0.0, 0.0, 10.0) + radial * 30.0;
        let r = rect(3.0, 4.0);
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: Frame::new(at, radial, Vec3::Z.cross(radial)).unwrap(),
            face: the_face(&body, |f| matches!(f.surface(), Surface::Cylinder(_))),
            at,
            depth: 1.0,
        };
        let (got, _) = built(&body, &e).unwrap();
        near(
            volume(&got) - volume(&body),
            2.0 * strip(30.0, 31.0, 1.5),
            1e-6,
        );
    }
}

/// `body`, a rod of radius 30 with openings, its wall cut at height `at` into two faces, the upper one held in a
/// frame of its own that starts 3 higher, or at the top and runs down.
fn split_at(body: &Brep, at: f64, down: bool) -> Brep {
    let body = cut_along(body, [-41.0, -41.0, at], [41.0, 41.0, 41.0], Imprint::Edges);
    let wall = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 29.0);
    let upper = the_face(&body, |f| {
        wall(f) && f.bounding_box().unwrap().max().z > 19.0
    });
    let on = if down {
        frame([0.0, 0.0, 20.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])
    } else {
        frame([0.0, 0.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
    };
    let c = scx_surface::Cylinder::new(on, Length::from_mm(30.0), Sense::Forward).unwrap();
    let mut draft = body.edit();
    draft.face_mut(upper).unwrap().surface = Surface::Cylinder(c);
    draft.write_pcurves(upper, &doc()).unwrap();
    let body = draft.finish(&doc()).unwrap().0;
    assert_eq!(body.faces().filter(wall).count(), 2);
    body
}

/// The rod drilled along x at `y` with a hole of radius 0.5, all through, and the letter 14 x 4 raised 1 over
/// the middle of the hole's rim: the change of volume.
fn over_a_hole_at(bare: &Brep, y: f64) -> Result<f64, EmbossCause> {
    let way = frame([-40.0, y, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let l = Length::from_mm;
    let drill = cylinder(&way, l(0.5), l(80.0), &doc()).unwrap().body;
    let body = with_cx(|cx| boolean(bare, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let up = (y / 30.0).min(1.0);
    let out = Vec3::new((1.0 - up * up).sqrt(), up, 0.0);
    let at = Point3::new(0.0, 0.0, 10.0) + out * 30.0;
    let round = Vec3::Z.cross(out);
    let r = rect(14.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: Frame::new(at, out, round).unwrap(),
        face: body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 1.0))
            .unwrap()
            .id(),
        at: at + Vec3::Z * 1.9,
        depth: 1.0,
    };
    built(&body, &e).map(|(got, _)| volume(&got) - volume(&body))
}

/// The wall's two faces may be held in frames of other origins and other ways along the axis: the opening
/// across their joint is one all the same. Its area added up from each face's own origin came out as none.
#[test]
fn an_opening_across_two_frames_of_the_wall_is_one() {
    let at = p(30.0, 0.0, 10.0);
    let want = 4.0 * strip(30.0, 31.0, 3.0) - straight_part("square", (30.0, 31.0));
    for (joint, down) in [(10.0, false), (10.2, false), (10.0, true), (9.8, true)] {
        let tool = through("square", at, Vec3::X, Vec3::Y);
        let whole = with_cx(|cx| boolean(&round(Round::Rod, 30.0), &tool, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let body = split_at(&whole, joint, down);
        let r = rect(6.0, 4.0);
        for face in body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        {
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: Frame::new(at, Vec3::X, Vec3::Y).unwrap(),
                face: face.id(),
                at: p(
                    30.0,
                    0.0,
                    if face.bounding_box().unwrap().max().z > 15.0 {
                        11.9
                    } else {
                        8.1
                    },
                ),
                depth: 1.0,
            };
            let (got, _) = built(&body, &e).unwrap_or_else(|e| panic!("{joint} {down}: {e:?}"));
            near(volume(&got) - volume(&body), want, 1e-6);
        }
    }
}

/// A round hole and a tapered one beside it whose rims share one point of the wall, whichever was cut first. A
/// body holds two rims that touch as one loop, so the round one cannot be closed by itself: text raised over
/// either is refused at the corner between them, never built with the tapered one's sides flared.
#[test]
fn text_over_an_opening_that_touches_a_drilled_hole_is_refused() {
    let l = Length::from_mm;
    // its seam away from the holes
    let upright = frame([0.0; 3], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
    let bare = cylinder(&upright, l(30.0), l(20.0), &doc()).unwrap().body;
    let on = frame([20.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let drill = cylinder(&on, l(0.5), l(20.0), &doc()).unwrap().body;
    // a square on its corner, wider by 0.1 each way for each mm out, a corner on the hole's rim at the wall
    let x0 = (900.0_f64 - 0.25).sqrt();
    let corners: Vec<Point3> = [-5.0, 2.0]
        .into_iter()
        .flat_map(|x: f64| {
            let w = 1.0 + 0.1 * x;
            [(-w, 0.0), (0.0, -w), (w, 0.0), (0.0, w)].map(|(y, z)| p(x0 + x, 1.5 + y, 10.0 + z))
        })
        .collect();
    let rings: Vec<Vec<usize>> = vec![
        vec![0, 3, 2, 1],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    let taper = with_cx(|cx| polyhedron(&corners, &rings, cx)).unwrap().body;
    for tools in [[&drill, &taper], [&taper, &drill]] {
        let body = tools.iter().fold(bare.clone(), |b, tool| {
            with_cx(|cx| boolean(&b, tool, BooleanOp::Subtract, cx))
                .unwrap()
                .body
        });
        let wall = the_face(
            &body,
            |f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 1.0),
        );
        let touching = body
            .vertices()
            .find(|v| (v.point() - p(x0, 0.5, 10.0)).length() < 1e-4)
            .unwrap()
            .id();
        // over the tapered one, over both, and over the round one's far half
        for (y, w) in [(1.5_f64, 1.0), (0.0, 6.0), (-1.0, 2.0)] {
            let r = rect(w, 4.0);
            let out = Vec3::new((900.0 - y * y).sqrt(), y, 0.0) * (1.0 / 30.0);
            let at = Point3::ORIGIN + Vec3::Z * 10.0 + out * 30.0;
            let e = Emboss {
                regions: std::slice::from_ref(&r),
                plane: Frame::new(at, out, Vec3::Z.cross(out)).unwrap(),
                face: wall,
                at: at + Vec3::Z * 1.9,
                depth: 1.0,
            };
            let Err(EmbossCause::Offset(why)) = built(&body, &e) else {
                panic!("{y}: not refused by the sheet");
            };
            assert!(
                format!("{why:?}").contains(&format!("{touching:?}")),
                "{y}: {why:?}"
            );
        }
    }
}

/// A net that runs along the opening from end to end but bows 2.5e-5 aside at its middle is not straight there,
/// however long it is.
#[test]
fn an_opening_whose_side_bows_is_not_straight() {
    let on = frame([-470.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let l = Length::from_mm;
    let tool = with_cx(|cx| extrude(&rect(2.0, 1.0), &on, Span::new(l(0.0), l(1000.0)), cx))
        .unwrap()
        .body;
    let side = the_face(&tool, |f| f.bounding_box().unwrap().min().z > 10.4);
    let twin = nurbs_twin_of(&tool, &[side]).unwrap().body;
    let flat = twin.face(side).unwrap().surface().clone();
    let Surface::Nurbs(net) = &flat else {
        panic!("a net");
    };
    let d = net.domain();
    let (us, vs) = ([d.x_min(), d.x_max()], [d.y_min(), d.y_max()]);
    let knots = |[a, b]: [f64; 2]| KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let mut points = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let mid = |[a, b]: [f64; 2], k: i32| a + 0.5 * f64::from(k) * (b - a);
            let q = flat.point(Point2::new(mid(us, i), mid(vs, j)));
            let up = if (i, j) == (1, 1) { 1e-4 } else { 0.0 };
            points.push([q.x, q.y, q.z + up]);
        }
    }
    let net = Net::new(3, 3, points).unwrap();
    let bowed = NurbsSurface::new(knots(us), knots(vs), net, None).unwrap();
    let mut draft = twin.edit();
    draft.face_mut(side).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(bowed));
    let tool = draft.finish(&doc()).unwrap().0;
    let body = with_cx(|cx| boolean(&round(Round::Rod, 30.0), &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: the_face(&body, |f| matches!(f.surface(), Surface::Cylinder(_))),
        at: p(30.0, 0.0, 11.9),
        depth: 1.0,
    };
    let Err(EmbossCause::OpeningNotStraight { profile: 1, .. }) = built(&body, &e) else {
        panic!("not refused by its opening");
    };
}

/// A round hole beside the axis of a rod goes straight on through raised text while all of it passes inside the
/// rod: 0.5 short of the rod's side too, where it is inside the wall's circle but not one 1 smaller.
#[test]
fn a_hole_near_the_side_of_a_rod_goes_on_through_raised_text() {
    let bare = round(Round::Rod, 30.0);
    let inside = over_a_hole_at(&bare, 29.0).unwrap();
    // the hole's lines run from the wall's circle to the raised one
    let run = |y: f64| (961.0 - y * y).sqrt() - (900.0 - y * y).sqrt();
    let n = 20_000;
    let part: f64 = (0..n)
        .map(|k| {
            let a = PI * (f64::from(k) + 0.5) / f64::from(n);
            // y = 29 + 0.5 cos a, the hole 2 * 0.5 sin a high there
            let (s, c) = a.sin_cos();
            run(29.0 + 0.5 * c) * s * 0.5 * s * PI / f64::from(n)
        })
        .sum();
    near(inside, 4.0 * strip(30.0, 31.0, 7.0) - part, 1e-6);
    // one that touches the rod's side, and one that breaks through it, are refused
    assert!(over_a_hole_at(&bare, 29.5).is_err());
    let through = over_a_hole_at(&bare, 29.7);
    assert!(
        matches!(through, Err(EmbossCause::OpeningNotStraight { .. })),
        "{through:?}"
    );
}

/// A block's section, `x` to the right and `z` up, from (0, 0) along the floor to its right side and up to
/// the end of its top; and the body 30 deep along y with its top face.
fn sectioned(side: Vec<Segment>) -> (Brep, FaceId) {
    sectioned_on(side, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The same with `z` along `up` and `x` along `right`.
fn sectioned_on(side: Vec<Segment>, up: [f64; 3], right: [f64; 3]) -> (Brep, FaceId) {
    let [up, right] = [up, right].map(|c| Vec3::new(c[0], c[1], c[2]));
    let y = up.cross(right);
    let foot = Point2::new(0.0, 0.0);
    let far = Point2::new(0.0, 10.0);
    let mut c = vec![Segment::line(foot, side[0].start())];
    let edge = side[side.len() - 1].end();
    c.extend(side);
    c.extend([Segment::line(edge, far), Segment::line(far, foot)]);
    let region = Region::new(c, Vec::new(), doc().resolution()).unwrap();
    let upright = Frame::new(p(0.0, 0.0, 0.0) + y * 30.0, -y, right).unwrap();
    let deep = Span::new(Length::from_mm(0.0), Length::from_mm(30.0));
    let body = with_cx(|cx| extrude(&region, &upright, deep, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| {
            let at = f.inner_point().unwrap().to_vec();
            at.dot(up) > 9.99 && at.dot(right) < 38.0
        })
        .unwrap()
        .id();
    (body, top)
}

/// The lines through `c` in turn.
fn lines(c: &[(f64, f64)]) -> Vec<Segment> {
    c.windows(2)
        .map(|w| Segment::line(Point2::new(w[0].0, w[0].1), Point2::new(w[1].0, w[1].1)))
        .collect()
}

fn arc(centre: (f64, f64), from: (f64, f64), to: (f64, f64), sense: Sense) -> Segment {
    let p = |c: (f64, f64)| Point2::new(c.0, c.1);
    Segment::arc(p(centre), p(from), p(to), sense)
}

/// A letter 4 deep along y, from x = 34 to `end`, sunk by `depth` into the top at z = 10 of a block
/// whose section past x = 38 is `side`. What it takes has the section it should: at each point of a grid
/// the result is solid where the block was, less the letter's outline above its floor as far as `stop`
/// (where the way down from the top ends) and above `under` (the next layer of the block). The volume
/// taken is 4 times `area`. Nothing is cut below the floor.
fn sinks(side: Vec<Segment>, end: f64, depth: f64, stop: f64, under: f64, area: f64) {
    let (body, top) = sectioned(side);
    let plane = frame(
        [(34.0 + end) / 2.0, 15.0, 10.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    );
    let letter = rect(end - 34.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&letter),
        plane,
        face: top,
        at: plane.origin(),
        depth: -depth,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    let out = out.body.body();
    assert!(
        with_cx(|cx| check(out, cx, Scope::Full))
            .unwrap()
            .is_clean()
    );
    near(volume(&body) - volume(out), 4.0 * area, 1e-6);
    // Off every line of the sections: they are at multiples of 0.05, or curved.
    for i in 0..36 {
        for k in 0..24 {
            let (x, z) = (33.52 + 0.25 * f64::from(i), 5.02 + 0.25 * f64::from(k));
            let q = p(x, 15.0, z);
            let gone = x > 34.0 && x < end.min(stop) && z > (10.0 - depth).max(under);
            assert_eq!(open_at(out, q), gone || open_at(&body, q), "{x} {z}");
        }
    }
    // Just under the floor, and past the letter's end in y, the block is as it was.
    for x in [34.5, 37.99, 38.01, 38.5, 39.5] {
        for q in [p(x, 15.0, 10.0 - depth - 1e-3), p(x, 17.001, 9.99 - depth)] {
            assert_eq!(open_at(out, q), open_at(&body, q), "{q:?}");
        }
    }
}

/// PF6779. The step beyond the chamfer goes down `slope` for each mm: 2.5e-6 is less than two faces part by
/// over the text's depth, yet it takes the step 2.5e-5 further down under the letter, past the resolution,
/// so the text goes on over it. A level step, or one that rises, is a ledge.
#[test]
fn a_step_that_goes_down_by_little_is_no_ledge() {
    let step = |slope: f64| {
        lines(&[
            (50.0, 0.0),
            (50.0, 9.0 - 11.0 * slope),
            (39.0, 9.0),
            (38.0, 10.0),
        ])
    };
    let (far, low) = (f64::INFINITY, f64::NEG_INFINITY);
    for slope in [2.5e-6, 4e-6] {
        sinks(step(slope), 49.0, 2.0, far, low, 19.5 - 50.0 * slope);
    }
    for slope in [0.0, -2.5e-6, -4e-6] {
        sinks(step(slope), 49.0, 2.0, 39.0, low, 9.5);
    }
}

/// PF6779. The level step stays a ledge, and the one that goes down 2.5e-6 for each mm none, however the
/// block is turned: its own planes then round off level.
#[test]
fn a_ledge_is_one_however_the_block_is_turned() {
    for (a, b) in [(0.3_f64, 1.1_f64), (1.0, 0.2), (2.4, 4.0), (4.4, 5.9)] {
        let ((sa, ca), (sb, cb)) = (a.sin_cos(), b.sin_cos());
        let (up, right) = ([sa * cb, sa * sb, ca], [ca * cb, ca * sb, -sa]);
        for (slope, area) in [(0.0, 9.5), (2.5e-6, 19.5 - 50.0 * 2.5e-6)] {
            let side = lines(&[
                (50.0, 0.0),
                (50.0, 9.0 - 11.0 * slope),
                (39.0, 9.0),
                (38.0, 10.0),
            ]);
            let (body, top) = sectioned_on(side, up, right);
            let [z, x] = [up, right].map(|c| Vec3::new(c[0], c[1], c[2]));
            let middle = p(0.0, 0.0, 0.0) + x * 41.5 + z.cross(x) * 15.0 + z * 10.0;
            let got = added(
                &body,
                &rect(15.0, 4.0),
                Frame::new(middle, z, x).unwrap(),
                top,
                -2.0,
                Proofs::Prove,
            );
            near(got, -4.0 * area, 1e-6);
        }
    }
}

/// PF6779. Text sunk past an edge takes the material under its outline down to its depth, as far as the
/// way from the top goes down: a chamfer, two in a row, a drafted side. It stops square at a ledge, at a
/// groove's foot, and does not touch the groove's far side, nor a second rise under the letter.
/// Before, the slab stood square to the top at its edge and left the chamfer as a sharp ridge.
#[test]
fn sunk_text_goes_down_past_the_edge_to_the_foot() {
    let far = f64::INFINITY;
    let low = f64::NEG_INFINITY;
    let chamfer = |a: f64| lines(&[(38.0 + a, 0.0), (38.0 + a, 10.0 - a), (38.0, 10.0)]);
    sinks(chamfer(2.0), 40.0, 2.0, far, low, 10.0);
    sinks(chamfer(1.0), 40.0, 2.0, far, low, 9.5);
    let two = || lines(&[(40.0, 0.0), (40.0, 7.5), (39.0, 9.5), (38.0, 10.0)]);
    sinks(two(), 40.0, 2.0, far, low, 41.25 / 4.0);
    sinks(two(), 40.0, 3.0, far, low, 65.0 / 4.0);
    let t = 5.0_f64.to_radians().tan();
    let draft = lines(&[(38.0 + 10.0 * t, 0.0), (38.0, 10.0)]);
    sinks(draft, 40.0, 2.0, far, low, 8.0 + 2.0 * t);
    // a ledge at z = 9
    let ledge = || lines(&[(50.0, 0.0), (50.0, 9.0), (39.0, 9.0), (38.0, 10.0)]);
    sinks(ledge(), 40.0, 2.0, 39.0, low, 9.5);
    sinks(ledge(), 40.0, 0.5, far, low, 2.125);
    // a groove with its foot at (40, 8)
    let groove = [
        (50.0, 0.0),
        (50.0, 10.0),
        (42.0, 10.0),
        (40.0, 8.0),
        (38.0, 10.0),
    ];
    for (end, depth, area) in [
        (40.0, 2.0, 10.0),
        (40.0, 3.0, 16.0),
        (41.0, 3.0, 16.0),
        (43.0, 3.0, 16.0),
    ] {
        sinks(lines(&groove), end, depth, 40.0, low, area);
    }
}

/// Over a rounded edge the floor is flat, at the depth asked, out to the block's side. Main used to move
/// the round down with the wall and cut 0.858 below the floor.
#[test]
fn text_sunk_over_a_rounded_edge_has_a_flat_floor() {
    let round = || {
        let mut c = lines(&[(39.0, 0.0), (39.0, 9.0)]);
        c.push(arc((38.0, 9.0), (39.0, 9.0), (38.0, 10.0), Sense::Forward));
        c
    };
    // under the round, down to `d` below the top: the integral of sqrt(2 u - u^2) from 0 to d
    let half = 0.5_f64;
    let first = FRAC_PI_2 / 2.0 - 0.5 * (half * (1.0 - half * half).sqrt() + half.asin());
    for (depth, area) in [
        (0.5, 2.0 + first),
        (1.0, 4.0 + FRAC_PI_2 / 2.0),
        (2.0, 9.0 + FRAC_PI_2 / 2.0),
    ] {
        sinks(round(), 40.0, depth, f64::INFINITY, f64::NEG_INFINITY, area);
    }
}

/// A side that goes down and up again, a trough of radius 2.5 with its lowest line at (40, 9), in one face
/// and in two: the text stops at that line. A round nose, whose side turns under at (40, 8): it is cut
/// off with its lower half standing below the floor.
#[test]
fn sunk_text_stops_where_a_curved_side_turns() {
    let up = [(50.0, 0.0), (50.0, 10.0), (42.0, 10.0)];
    let c = (40.0, 11.5);
    let whole = arc(c, (42.0, 10.0), (38.0, 10.0), Sense::Reversed);
    let halves = [
        arc(c, (42.0, 10.0), (40.0, 9.0), Sense::Reversed),
        arc(c, (40.0, 9.0), (38.0, 10.0), Sense::Reversed),
    ];
    // under the trough, above z = 8, from x = 38 to 40
    let area = 7.0 - (1.5 + 3.125 * 0.8_f64.asin());
    for sides in [vec![whole], halves.to_vec()] {
        for end in [40.0, 41.0] {
            let mut side = lines(&up);
            side.extend(sides.iter().copied());
            sinks(side, end, 2.0, 40.0, f64::NEG_INFINITY, 8.0 + area);
        }
    }
    let mut nose = lines(&[(38.0, 0.0), (38.0, 6.0)]);
    nose.push(arc((38.0, 8.0), (38.0, 6.0), (38.0, 10.0), Sense::Forward));
    let area = PI + 0.75_f64.sqrt() + PI / 3.0;
    sinks(
        nose,
        41.0,
        3.0,
        f64::INFINITY,
        f64::NEG_INFINITY,
        12.0 + area,
    );
}

/// Text deeper than the plate it is on leaves the next layer of the block alone, with the letter on the
/// plate and past its chamfered edge.
#[test]
fn sunk_text_leaves_the_layer_below() {
    let plate = lines(&[
        (45.0, 0.0),
        (45.0, 8.5),
        (20.0, 8.5),
        (20.0, 9.0),
        (39.0, 9.0),
        (38.0, 10.0),
    ]);
    sinks(plate.clone(), 36.0, 2.0, f64::INFINITY, 8.75, 2.0);
    sinks(plate, 41.0, 2.0, f64::INFINITY, 8.75, 4.5);
}

/// The body of t2's control for the way down past a sloping edge: a top at z = 0 for x <= 0 between y = 0
/// and 2, a slope z = -x from there to the line x = 1 + y, and past that line a triangle that
/// rises across it, z = x - 2 - 2 y, though it lies wholly under the line's upper end. `split` parts
/// the triangle along y = 1.
fn past_a_sloping_edge(split: bool) -> (Brep, FaceId) {
    let slope = |x: f64| p(x, x - 1.0, -x);
    let rise = |x: f64, y: f64| p(x, y, x - 2.0 - 2.0 * y);
    let mut corners = vec![
        p(-10.0, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        slope(1.0),
        rise(5.0, 3.5),
        slope(3.0),
        p(0.0, 2.0, 0.0),
        p(-10.0, 2.0, 0.0),
    ];
    let foot = |q: Point3| p(q.x, q.y, -10.0);
    for i in 0..7 {
        corners.push(foot(corners[i]));
    }
    let mut rings: Vec<Vec<usize>> = vec![vec![0, 1, 5, 6], (7..14).rev().collect()];
    rings.extend((0..7).map(|i| {
        let next = (i + 1) % 7;
        vec![i, i + 7, next + 7, next]
    }));
    if split {
        // on the line, and on the triangle's side from (1, 0) to (5, 3.5)
        corners.extend([slope(2.0), rise(1.0 + 4.0 / 3.5, 1.0)]);
        rings.extend([vec![1, 2, 14, 4, 5], vec![2, 15, 14], vec![14, 15, 3, 4]]);
        rings[4] = vec![2, 9, 10, 3, 15];
    } else {
        rings.extend([vec![1, 2, 4, 5], vec![2, 3, 4]]);
    }
    let made = with_cx(|cx| polyhedron(&corners, &rings, cx)).unwrap();
    let top = made
        .body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > -1e-3))
        .unwrap()
        .id();
    (made.body, top)
}

/// Text sunk 2.5 over that top, its slope and the start of the triangle: it goes down to its depth as
/// far as the line, and the triangle, which rises from the line, is left alone.
#[test]
fn sunk_text_stops_at_a_sloping_edge_the_next_face_rises_from() {
    for split in [false, true] {
        let (body, top) = past_a_sloping_edge(split);
        let (x0, x1, half) = (-1.0, 2.1, 0.02);
        let plane = frame(
            [0.5 * (x0 + x1), 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        );
        let letter = rect(x1 - x0, 2.0 * half);
        let e = Emboss {
            regions: std::slice::from_ref(&letter),
            plane,
            face: top,
            at: p(-0.5, 1.0, 0.0),
            depth: -2.5,
        };
        let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
        let out = out.body.body();
        let found = with_cx(|cx| check(out, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{split}: {found:?}");
        assert!(!open_at(out, p(2.08, 1.0, -2.2)), "{split}");
        assert!(open_at(out, p(1.9, 1.0, -2.2)), "{split}");
        // 2.5 deep under the top, and under the slope to x = 1 + y the integral of 2.5 - x
        let section = 2.5 + 2.5 * 2.0 - 0.5 * (4.0 + half * half / 3.0);
        near(volume(&body) - volume(out), 2.0 * half * section, 1e-9);
    }
}

/// Part of the block that hangs over a slot, less deep than the text: where the web that carries it is
/// under the letter, the letter and what is below the slot are one piece of the block, and the text
/// goes through the slot to its depth. Where the web is beside the letter
/// (`sunk_text_leaves_the_layer_below`) the block below the slot is another layer, and is left.
#[test]
fn sunk_text_goes_on_below_a_slot_whose_web_is_under_it() {
    let hanging = |web: f64| {
        lines(&[
            (45.0, 0.0),
            (45.0, 8.5),
            (web, 8.5),
            (web, 9.0),
            (39.0, 9.0),
            (38.0, 10.0),
        ])
    };
    let far = f64::INFINITY;
    // above the slot 4.5, the web 0.5 high from 34 to 36, and 0.5 below it as far as the chamfer's foot
    sinks(hanging(36.0), 41.0, 2.0, 39.0, f64::NEG_INFINITY, 8.0);
    sinks(hanging(33.0), 41.0, 2.0, far, 8.75, 4.5);
}

/// A block's top held as a net, where the operation may not read a net as the plane it is: a letter on
/// the top is sunk as ever, one past its rounded edge is refused by name, since the way for a curved
/// wall would cut below the depth. A stored plane is a plane either way.
#[test]
fn a_flat_net_is_not_read_as_a_plane_where_that_is_off() {
    let mut round = lines(&[(39.0, 0.0), (39.0, 9.0)]);
    round.push(arc((38.0, 9.0), (39.0, 9.0), (38.0, 10.0), Sense::Forward));
    let (body, top) = sectioned(round);
    // every face a net but the round one: a net that can be level is refused by itself
    let rounds: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let twin = nurbs_twin(&body, &rounds).unwrap().body;
    let level = |f: &scx_brep::Face<'_>| {
        f.bounding_box()
            .is_some_and(|b| b.min().z > 9.99 && b.min().x < 1e-3)
    };
    let twin_top = twin.faces().find(level).unwrap().id();
    let run = |body: &Brep, face, x: f64, off: bool| {
        let d = doc();
        let settings = Settings::new().with_geometry_promotion_disabled(off);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let letter = rect(6.0, 4.0);
        let e = Emboss {
            regions: std::slice::from_ref(&letter),
            plane: frame([x, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face,
            at: p(20.0, 15.0, 10.0),
            depth: -1.0,
        };
        emboss(body, &e, &mut cx).map(|out| volume(body) - volume(out.body.body()))
    };
    for off in [false, true] {
        near(run(&twin, twin_top, 30.0, off).unwrap(), 24.0, 1e-6);
        near(run(&body, top, 37.0, off).unwrap(), 16.0 + PI, 1e-6);
    }
    near(run(&twin, twin_top, 37.0, false).unwrap(), 16.0 + PI, 1e-6);
    assert_eq!(
        cause(run(&twin, twin_top, 37.0, true)),
        EmbossCause::FlatUnread { profile: 1 }
    );
}

/// What cuts text off past a leaning edge is what ends it. Text wholly on the top is not cut off, 0.1 from the
/// chamfer or 1 (before, the slab leant with the chamfer and a sunk letter was said to be cut off by it). Sunk
/// text that ends over the chamfer is whole too, and past it is cut off by the block's side; raised
/// text ends at the top's edge, and the chamfer is named.
#[test]
fn a_letter_is_said_to_be_cut_off_only_where_it_is() {
    let side = lines(&[(39.0, 0.0), (39.0, 9.0), (38.0, 10.0)]);
    let (body, top) = sectioned(side);
    let letter = rect(6.0, 4.0);
    // the letter's end, and the x of the face that cuts it off raised and sunk
    for (end, raised, sunk) in [
        (37.0, None, None),
        (37.9, None, None),
        (38.5, Some(38.0), None),
        (40.0, Some(38.0), Some(39.0)),
    ] {
        for (depth, at) in [(2.0, raised), (-2.0, sunk)] {
            let e = Emboss {
                regions: std::slice::from_ref(&letter),
                plane: frame([end - 3.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: top,
                at: p(20.0, 15.0, 10.0),
                depth,
            };
            let (_, cut) = built(&body, &e).unwrap();
            let Some(x) = at else {
                assert_eq!(cut, [], "{end} {depth}");
                continue;
            };
            let [(1, by, q)] = cut[..] else {
                panic!("{end} {depth}: {cut:?}");
            };
            near(q.x, x, 1e-9);
            let named = body.face(by).unwrap().bounding_box().unwrap();
            assert_eq!(named.min().x < 38.5, depth > 0.0, "{end} {depth}");
        }
    }
}

/// A top that bends by a small angle at x = 20, up or down, under a letter 4 before the bend and 2 past
/// it. Within the resolution over the whole face it is one flat wall. Past that raised text ends at the
/// bend. Sunk text goes on down under a side that falls, to its depth, and ends at one that rises.
#[test]
fn a_shallow_bend_ends_the_wall_past_the_resolution() {
    let letter = rect(6.0, 4.0);
    for (rise, one) in [
        (1e-7, true),
        (-1e-7, true),
        (1e-6, false),
        (-1e-6, false),
        (1e-3, false),
        (-1e-3, false),
        (0.2, false),
        (-0.2, false),
    ] {
        let side = lines(&[(40.0, 0.0), (40.0, 10.0 + 20.0 * rise), (20.0, 10.0)]);
        let (body, top) = sectioned(side);
        for depth in [1.0, -1.0] {
            let e = Emboss {
                regions: std::slice::from_ref(&letter),
                plane: frame([19.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: top,
                at: p(10.0, 15.0, 10.0),
                depth,
            };
            let (out, cut) = built(&body, &e).unwrap_or_else(|c| panic!("{rise} {depth}: {c:?}"));
            let on = depth < 0.0 && rise < 0.0;
            let want = if one {
                24.0
            } else if on {
                24.0 + 8.0 * rise
            } else {
                16.0
            };
            // the cap or floor of a wall in two faces lies along the picked one's plane: the bend is within 2e-6
            near(volume(&out) - volume(&body), depth * want, 1e-5);
            assert_eq!(cut.len(), usize::from(!one && !on), "{rise} {depth}");
        }
    }
}

/// A side within the resolution of square over the letter's depth is square, and one just past it is cut
/// to its own slope: either way the body is sound and the volume is the letter's on the top.
#[test]
fn a_side_as_good_as_square_is_square() {
    let zone = doc().resolution().zone().mm();
    for off in [0.4, 0.9, 1.1, 4.0] {
        let side = lines(&[(38.0 + 5.0 * off * zone, 0.0), (38.0, 10.0)]);
        let (body, top) = sectioned(side);
        let plane = frame([37.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let got = added(&body, &rect(6.0, 4.0), plane, top, -2.0, Proofs::Sample);
        assert!((got + 32.0).abs() < 8.0 * off * zone + 1e-6, "{off}: {got}");
    }
}

/// A trough held as a spline: where it turns is not found, and the text over it is refused with the
/// profile and a point of the face.
#[test]
fn sunk_text_is_refused_where_a_turn_is_not_found() {
    let mut side = lines(&[(50.0, 0.0), (50.0, 10.0), (42.0, 10.0)]);
    side.push(arc(
        (40.0, 11.5),
        (42.0, 10.0),
        (38.0, 10.0),
        Sense::Reversed,
    ));
    let (body, _) = sectioned(side);
    let body = nurbs_twin(&body, &[]).unwrap().body;
    let top = body
        .faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|b| b.min().z > 9.99 && b.min().x < 1e-3)
        })
        .unwrap()
        .id();
    let letter = rect(6.0, 4.0);
    let plane = frame([37.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let e = Emboss {
        regions: std::slice::from_ref(&letter),
        plane,
        face: top,
        at: plane.origin(),
        depth: -2.0,
    };
    let got = cause(with_cx(|cx| emboss(&body, &e, cx)));
    let EmbossCause::Turns {
        profile: 1,
        at: Some(at),
        ..
    } = got
    else {
        panic!("{got:?}");
    };
    assert!(at.x > 38.0 && at.x < 42.0 && at.z < 10.0, "{at:?}");
}

/// A countersunk hole under sunk text: the cone's side goes down into the hole, so the text takes the
/// material under it too, and leaves the hole as it was.
#[test]
fn text_sunk_over_a_countersink_leaves_no_ridge() {
    let (block, _) = slab();
    let side = polygon(&[
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 9.0),
        (2.0, 10.0),
        (3.0, 11.0),
        (0.0, 11.0),
    ]);
    let turned = frame([20.0, 15.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let sink = with_cx(|cx| revolve(&side, &turned, Turn::Full, cx))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &sink, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.min().z > 9.99))
        .unwrap()
        .id();
    let plane = frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    // the cone's frustum between radius 2 and 1, 1 high, and the hole below it
    let hole = PI * (4.0 + 2.0 + 1.0) / 3.0 + PI;
    near(
        added(&body, &rect(8.0, 6.0), plane, top, -2.0, Proofs::Sample),
        -(96.0 - hole),
        1e-6,
    );
}

/// A slot 1 wide and 2 high through a rod's wall, its sides along one another and so not square to the
/// round wall. Text sunk over it leaves the slot as it was, with no wedge along its sides.
#[test]
fn text_sunk_over_a_slot_in_a_round_wall_leaves_no_wedge() {
    let cut = block(
        &frame([10.0, 6.5, 9.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [30.0, 1.0, 2.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    for kind in [Round::Rod, Round::Halves] {
        let body = with_cx(|cx| boolean(&round(kind, 30.0), &cut, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let plane = frame([30.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        // the ring between radius 29 and 30 from y = `a` to `b`
        let ring = |a: f64, b: f64| {
            let under =
                |r: f64, y: f64| 0.5 * (y * (r * r - y * y).sqrt() + r * r * (y / r).asin());
            under(30.0, b) - under(30.0, a) - under(29.0, b) + under(29.0, a)
        };
        let want = 3.0 * ring(-10.0, 10.0) - 2.0 * ring(6.5, 7.5);
        near(want, 59.154, 1e-3);
        let got = added(&body, &rect(20.0, 3.0), plane, wall, -1.0, Proofs::Sample);
        near(got, -want, 1e-6);
    }
}

/// A wide hole that leans 60 degrees meets the top in an ellipse 16 long. The letter covers it, and the
/// hole goes through its whole height wherever round the hole the rim's one vertex is: at its far end,
/// its near end or beside it.
#[test]
fn a_leaning_hole_is_open_through_a_letter_wherever_its_rim_starts() {
    let block = block(
        &frame([-40.0, -20.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [80.0, 40.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    let (st, ct) = 60.0_f64.to_radians().sin_cos();
    let axis = [st, 0.0, ct];
    for start in [[ct, 0.0, -st], [-ct, 0.0, st], [0.0, 1.0, 0.0]] {
        let drill = cylinder(
            &frame(axis.map(|a| -40.0 * a), axis, start),
            Length::from_mm(4.0),
            Length::from_mm(80.0),
            &doc(),
        )
        .unwrap()
        .body;
        let body = with_cx(|cx| boolean(&block, &drill, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let top = body
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.min().z > -0.1))
            .unwrap()
            .id();
        let plane = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        for depth in [1.0, -1.0] {
            let got = added(&body, &rect(24.0, 12.0), plane, top, depth, Proofs::Sample);
            near(got, depth * (288.0 - 16.0 * PI / ct), 1e-6);
        }
    }
}

/// The straight edges of a wall: a trough of radius 15 cut half a turn round along the top of a
/// block (the pin's `projected_emboss_on_concave_and_convex_cylinders`). A square at its bottom is
/// whole; one laid past the trough's edge, and one laid short of it whose far side lands past it,
/// are cut off at the edge. Flush with a rod's end a rectangle is whole; 0.01 past it, 0.01 of it is
/// cut off.
#[test]
fn a_profile_is_held_to_the_wall_s_straight_edges() {
    let cube = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0; 3].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    let tool = cylinder(
        &frame([20.0, -1.0, 40.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(15.0),
        Length::from_mm(42.0),
        &doc(),
    )
    .unwrap()
    .body;
    let trough = with_cx(|cx| boolean(&cube, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let wall = trough
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let shifted = |x0: f64, x1: f64| {
        let c = [(x0, -3.0), (x1, -3.0), (x1, 3.0), (x0, 3.0)].map(|(x, y)| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        Region::new(sides, Vec::new(), doc().resolution()).unwrap()
    };
    for depth in [1.0, -1.0] {
        let on = |r: &Region| {
            let e = Emboss {
                regions: std::slice::from_ref(r),
                plane: frame([20.0, 20.0, 45.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                face: wall,
                at: p(20.0, 20.0, 25.0),
                depth,
            };
            with_cx(|cx| emboss(&trough, &e, cx))
        };
        let out = on(&shifted(-3.0, 3.0)).unwrap();
        near(
            volume(out.body.body()) - volume(&trough),
            2.0 * ring_part(Round::Bore, 15.0, 6.0, depth),
            1e-6,
        );
        // The edge is a quarter turn from the bottom, at `limit` from the middle of the profile,
        // which is `half` wide: the ring there, between the circles of radii `a` and `b`.
        let (a, b) = if depth > 0.0 {
            (14.0, 15.0)
        } else {
            (15.0, 16.0)
        };
        for (x0, x1) in [(20.0, 26.0), (1.0, 23.0)] {
            let (half, limit) = (0.5 * (x1 - x0), FRAC_PI_2 - 0.5 * (x0 + x1) / 15.0);
            // where the profile's side and the edge meet, both are read from there
            let kink = (half / limit.sin()).clamp(a, b);
            let past = |rho: f64| rho * (half / rho).asin().min(limit);
            let area = 0.5 * strip(a, b, half) + integral(a, kink, past) + integral(kink, b, past);
            let out = on(&shifted(x0, x1)).unwrap();
            near(
                volume(out.body.body()) - volume(&trough),
                depth * 6.0 * area,
                1e-6,
            );
            assert_eq!(clips(&out.report.warnings).len(), 1);
        }
        assert_eq!(missed(&cause(on(&shifted(30.0, 36.0)))).0, (1, Miss::Off));
    }
    let rod = round(Round::Rod, 10.0);
    let face = rod
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let r = rect(6.0, 4.0);
    let at = |z: f64| {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([10.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            face,
            at: p(10.0, 0.0, 10.0),
            depth: 1.0,
        };
        with_cx(|cx| emboss(&rod, &e, cx))
    };
    let out = at(18.0).unwrap();
    near(
        volume(out.body.body()) - volume(&rod),
        4.0 * strip(10.0, 11.0, 3.0),
        1e-6,
    );
    assert_eq!(clips(&out.report.warnings), []);
    let out = at(18.01).unwrap();
    near(
        volume(out.body.body()) - volume(&rod),
        3.99 * strip(10.0, 11.0, 3.0),
        1e-6,
    );
    assert_eq!(clips(&out.report.warnings).len(), 1);
}

#[test]
fn profiles_that_miss_the_face_are_named() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([100.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 2.0,
    };
    let (which, at) = missed(&cause(with_cx(|cx| emboss(&body, &e, cx))));
    assert_eq!(which, (1, Miss::Off));
    near(at.x, 97.0, 1e-6);
    // and a rectangle beyond the end of a cylinder's wall
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([10.0, 0.0, 23.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: m.faces.wall,
        at: p(10.0, 0.0, 10.0),
        depth: 1.0,
    };
    let (which, at) = missed(&cause(with_cx(|cx| emboss(&m.body, &e, cx))));
    assert_eq!(which, (1, Miss::Off));
    near(at.z, 21.0, 1e-6);
}

#[test]
fn bad_parameters_are_refused_by_cause() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let base = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 2.0,
    };
    for depth in [0.0, f64::NAN, 1e-9, 2e6] {
        assert!(!DEPTH.contains(&depth.abs()) || depth.is_nan());
        let e = Emboss { depth, ..base };
        assert_eq!(
            cause(with_cx(|cx| emboss(&body, &e, cx))),
            EmbossCause::Params
        );
    }
    let none = Emboss {
        regions: &[],
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &none, cx))),
        EmbossCause::Params
    );
    let far = Emboss {
        at: p(f64::NAN, 0.0, 0.0),
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &far, cx))),
        EmbossCause::Frame
    );
    // a wall deeper than its radius
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let deep = Emboss {
        face: m.faces.wall,
        depth: 9.9,
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&m.body, &deep, cx))),
        EmbossCause::DepthPastRadius
    );
}

#[test]
fn a_pick_is_put_on_its_surface() {
    let (body, top) = slab();
    let q = emboss_anchor(&body, top, p(20.0, 15.0, 10.0004)).unwrap();
    near(q.z, 10.0, 1e-12);
    assert!(matches!(
        emboss_anchor(&body, top, p(20.0, 15.0, 11.0)),
        Err(FeatureError::Op {
            cause: EmbossCause::Pick,
            ..
        })
    ));
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let q = emboss_anchor(&m.body, m.faces.wall, p(10.02, 0.0, 5.0)).unwrap();
    near(q.x, 10.0, 1e-12);
    assert!(emboss_anchor(&m.body, m.faces.wall, p(0.0, 0.0, 5.0)).is_err());
}

/// A hole as wide as the letter, inside it: the two parts above and below it meet only along the
/// two lines where it touches the letter's sides, so they stay joined there and the raised letter is
/// refused, naming a line.
#[test]
fn a_letter_held_together_by_a_line_alone_is_unattached() {
    for kind in [Round::Rod, Round::Halves] {
        let (body, walls) = drilled(kind, 0.0);
        for face in walls {
            let got = put(&body, face, [1.0, 3.0], 10.8, 1.0).unwrap_err();
            let EmbossCause::Unattached { profile: 1, at } = got else {
                panic!("{kind:?}: {got:?}");
            };
            near(at.y.abs(), 0.5, 1e-5);
            near(at.z, 10.8, 1e-5);
        }
    }
}
