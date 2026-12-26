// Written for solidcorex. Apache-2.0.
//! The round between three flat faces that replaces the middle one (issue 669): the top of a
//! rib and the bottom of a groove.
//!
//! What to expect is closed form. In a corner of angle `t` between its two faces a ball of radius
//! `r` leaves out `r^2 (1 / tan(t / 2) - (pi - t) / 2)` of the section: [`corner_area`]. The
//! issue's three volumes at length 30 are in [`shapes`]; they were worked out apart from this
//! code, by the same closed form and by adding up slices.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendedFull, FullAsk, FullError, MadeBlend, MadeFull, blend_full};
use scx_bodyq::{Tangency, tangent_all_along};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, Located};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, Sense};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::b3::{
    blend, block, chamfer, close, cut, cylinder, extrude_on, faces, fillet, frame, full_clean, mm,
    p2, p3, plane_xz, polygon, round_ask, shells, union, vol, with_cx,
};

/// The length of every rib and groove, which run from y = 0 to y = -30.
const LONG: f64 = 30.0;

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The section of a rib in (x, z): the middle face from `a` to `b`, `a` on the left, and each
/// wall from there down to its foot. Turned upside down it is the section of a groove.
#[derive(Debug, Clone, Copy)]
struct Shape {
    name: &'static str,
    a: [f64; 2],
    b: [f64; 2],
    feet: [[f64; 2]; 2],
    /// The angles between the middle face and the walls, degrees.
    corners: [f64; 2],
    radius: f64,
    /// What the round takes off a rib, and adds to a groove.
    volume: f64,
}

/// The issue's first three cases.
fn shapes() -> [Shape; 3] {
    let tan = |degrees: f64| fmath::tan(degrees.to_radians());
    let (low, out) = (-40.0 * tan(15.0), 10.0 + 50.0 * tan(10.0));
    [
        Shape {
            name: "walls 40 apart",
            a: [-20.0, 0.0],
            b: [20.0, 0.0],
            feet: [[-20.0, -50.0], [20.0, -50.0]],
            corners: [90.0, 90.0],
            radius: 20.0,
            volume: 5_150.444_078,
        },
        Shape {
            name: "a top slanting by 15 degrees",
            a: [-20.0, low],
            b: [20.0, 0.0],
            feet: [[-20.0, -50.0], [20.0, -50.0]],
            corners: [105.0, 75.0],
            radius: 20.0,
            volume: 5_997.072_408,
        },
        Shape {
            name: "walls leaning out by 10 degrees",
            a: [-10.0, 0.0],
            b: [10.0, 0.0],
            feet: [[-out, -50.0], [out, -50.0]],
            corners: [100.0, 100.0],
            radius: 11.917_535_925_942_1,
            volume: 1_201.280_739,
        },
    ]
}

/// The area a ball of radius `r` leaves out in a corner of `degrees` between two faces.
fn corner_area(r: f64, degrees: f64) -> f64 {
    let t = degrees.to_radians();
    r * r * (1.0 / fmath::tan(t / 2.0) - (PI - t) / 2.0)
}

/// `outline` in (x, z) over the length of a rib.
fn prism(outline: &[[f64; 2]]) -> Brep {
    extrude_on(&plane_xz(), polygon(outline), Vec::new(), 0.0, LONG)
}

impl Shape {
    /// The rib, or the groove that is the same section in the open.
    fn body(&self, groove: bool) -> Brep {
        let ([fa, fb], [a, b]) = (self.feet, [self.a, self.b]);
        if !groove {
            return prism(&[fa, fb, b, a]);
        }
        let up = |[x, z]: [f64; 2]| [x, -z];
        prism(&[
            [-60.0, -40.0],
            [60.0, -40.0],
            [60.0, -fb[1]],
            up(fb),
            up(b),
            up(a),
            up(fa),
            [-60.0, -fa[1]],
        ])
    }

    /// The faces of the rib or of the groove, in `body`.
    fn ask(&self, body: &Brep, groove: bool) -> FullAsk {
        let at = |[x, z]: [f64; 2]| p3(x, -LONG / 2.0, if groove { -z } else { z });
        let part = |p: [f64; 2], q: [f64; 2], t: f64| {
            at([p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t])
        };
        FullAsk {
            sides: [
                vec![face_at(body, part(self.a, self.feet[0], 0.4))],
                vec![face_at(body, part(self.b, self.feet[1], 0.4))],
            ],
            middle: vec![face_at(body, part(self.a, self.b, 0.5))],
        }
    }

    /// What the round adds to a rib (less than nothing) or to a groove.
    fn added(&self, groove: bool) -> f64 {
        let area: f64 = self
            .corners
            .map(|t| corner_area(self.radius, t))
            .iter()
            .sum();
        LONG * if groove { area } else { -area }
    }
}

/// The flat face of `b` whose plane `q` lies on, within the box of its edges' ends and middles.
fn face_at(b: &Brep, q: Point3) -> FaceId {
    let near = 1e-6;
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
            let inside = |axis: Vec3| {
                let of = |e: scx_brep::Edge<'_>| {
                    let ends = [e.start().point(), e.end().point(), e.middle().unwrap()];
                    ends.map(|p| (p - q).dot(axis))
                };
                let (lo, hi) = f
                    .uses()
                    .flat_map(|u| of(u.edge()))
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                        (lo.min(x), hi.max(x))
                    });
                lo <= near && hi >= -near
            };
            (q - p.frame().origin()).dot(n).abs() < near
                && [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
                    .iter()
                    .all(|a| inside(Vec3::from_array(*a)))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "{q:?}: {found:?}");
    found[0]
}

/// The one edge `f` and `g` share.
fn edge_between(b: &Brep, f: FaceId, g: FaceId) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| [f, g].iter().all(|x| e.fins().any(|fin| fin.face == *x)))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

/// The ask for the three faces, one to a place.
fn ask(sides: [FaceId; 2], middle: FaceId) -> FullAsk {
    FullAsk {
        sides: sides.map(|f| vec![f]),
        middle: vec![middle],
    }
}

/// The three faces of an ask with one to a place.
fn named(ask: &FullAsk) -> ([FaceId; 2], FaceId) {
    ([ask.sides[0][0], ask.sides[1][0]], ask.middle[0])
}

fn run(b: &Brep, asks: &[FullAsk]) -> Result<BlendedFull, FullError> {
    with_cx(|cx| blend_full(b, asks, cx))
}

/// The refusal of `asks` on `b`, which is left as it was.
fn refused(b: &Brep, asks: &[FullAsk]) -> FullError {
    let before = scx_record::write_text(b).unwrap();
    let e = run(b, asks).unwrap_err();
    assert_eq!(before, scx_record::write_text(b).unwrap());
    assert!(!e.to_string().is_empty());
    e
}

/// `b` moved by `map`, its entities under their names.
fn moved(b: &Brep, map: &Affine) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    draft.transform(map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The face `m` is a cylinder of radius `r` with two straight edges, one on its wall and one on
/// the round's other face, tangent along both.
fn runs_on_smoothly(b: &Brep, m: &MadeFull, r: f64, what: &str) {
    let face = b.face(m.face()).unwrap();
    let Surface::Cylinder(c) = face.surface() else {
        panic!("{what}: {:?}", face.surface());
    };
    close(c.radius().mm(), r, 1e-9, what);
    let MadeBlend::Rolled(rolled) = m.blend() else {
        panic!("{what}: {:?}", m.blend());
    };
    assert_eq!(rolled.section(), Section::Circle, "{what}");
    let mut across = Vec::new();
    for e in face.uses().map(scx_brep::Use::edge) {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("{what}: a collapsed edge");
        };
        if !matches!(curve, Curve::Line(_)) {
            continue;
        }
        let t = tangent_all_along(b, e.id(), 1e-7, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(matches!(t, Tangency::Tangent { .. }), "{what}: {t:?}");
        across.push(e.fins().map(|f| f.face).find(|f| *f != m.face()).unwrap());
    }
    assert_eq!(across.len(), 2, "{what}: {across:?}");
    assert!(across.contains(&m.between()[0]), "{what}: the wall");
}

/// `ask` on `b` gives a clean body with `added` more volume (to `within`), one face more (two for
/// the middle one, which is gone), a ball of radius `r`, and a record that names its wall and the
/// middle face for each face made, side A's first.
fn built(b: &Brep, ask: &FullAsk, r: f64, (added, within): (f64, f64), what: &str) -> BlendedFull {
    let out = run(b, std::slice::from_ref(ask)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    full_clean(out.body(), what);
    let got = vol(out.body()) - vol(b);
    assert!((got - added).abs() < within, "{what}: {got} for {added}");
    assert_eq!(faces(out.body()), faces(b) + 1, "{what}");
    let (sides, middle) = named(ask);
    assert!(
        out.body().face(middle).is_none(),
        "{what}: the middle stays"
    );
    let [[least, most]] = out.radii[..] else {
        panic!("{what}: {:?}", out.radii);
    };
    assert_eq!(least, most, "{what}");
    close(least.mm(), r, 1e-9, what);
    let between: Vec<_> = out.made.iter().map(MadeFull::between).collect();
    assert_eq!(between, sides.map(|s| [s, middle]), "{what}");
    for m in &out.made {
        assert_eq!(m.ask(), 0, "{what}");
        runs_on_smoothly(out.body(), m, r, what);
    }
    out
}

/// The issue's three volumes, taken off a rib and added in a groove. The body is the one the two
/// edge rounds of that radius give, bit for bit.
#[test]
fn the_known_volumes_are_built() {
    for shape in shapes() {
        for groove in [false, true] {
            let what = format!("{}, groove {groove}", shape.name);
            let b = shape.body(groove);
            let ask = shape.ask(&b, groove);
            let added = shape.added(groove);
            assert!((added.abs() - shape.volume).abs() < 1e-6, "{what}: {added}");
            let out = built(&b, &ask, shape.radius, (added, 1e-6), &what);
            let (sides, middle) = named(&ask);
            let edges = sides.map(|s| edge_between(&b, s, middle)).to_vec();
            let rounds = blend(&b, &[round_ask(edges, out.radii[0][0].mm())]).unwrap();
            assert_eq!(
                scx_record::write_text(out.body()).unwrap(),
                scx_record::write_text(&rounds).unwrap(),
                "{what}"
            );
        }
    }
}

/// The sides named the other way round give the same round, its faces in the other order.
#[test]
fn swapped_sides_give_the_same_round() {
    for shape in shapes() {
        for groove in [false, true] {
            let what = format!("{}, groove {groove}", shape.name);
            let b = shape.body(groove);
            let ([one, two], middle) = named(&shape.ask(&b, groove));
            let added = (shape.added(groove), 1e-6);
            built(&b, &ask([two, one], middle), shape.radius, added, &what);
        }
    }
}

/// Turned to a skew position and moved far off, the same rounds are built.
#[test]
fn a_turned_and_far_moved_body_rounds_the_same() {
    let turn = Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for far in [0.0, 1e3, 2e4] {
        let shift = Affine::translation(Vec3::new(far, -2.0 * far, 1.5 * far));
        for shape in shapes() {
            for groove in [false, true] {
                let what = format!("{}, groove {groove}, {far} off", shape.name);
                let b = shape.body(groove);
                let ask = shape.ask(&b, groove);
                let b = moved(&moved(&b, &turn), &shift);
                built(&b, &ask, shape.radius, (shape.added(groove), 1e-4), &what);
            }
        }
    }
}

/// The ends follow the rules of an edge round: a rib between two blocks and a groove closed at
/// both ends are rounded up to the walls there, over the same length.
#[test]
fn a_round_between_end_walls_stops_at_them() {
    for shape in shapes() {
        let what = format!("{}, a rib between blocks", shape.name);
        let near = block([-60.0, 0.0, -60.0], [60.0, 20.0, 30.0]);
        let far = block([-60.0, -50.0, -60.0], [60.0, -LONG, 30.0]);
        let b = union(&union(&shape.body(false), &near), &far);
        let ask = shape.ask(&b, false);
        built(&b, &ask, shape.radius, (shape.added(false), 1e-6), &what);

        let what = format!("{}, a closed groove", shape.name);
        let up = |[x, z]: [f64; 2]| [x, -z];
        let [fa, fb] = shape.feet;
        let open = prism(&[up(shape.a), up(shape.b), up(fb), up(fa)]);
        let b = cut(&block([-60.0, -50.0, -40.0], [60.0, 20.0, 45.0]), &open);
        let ask = shape.ask(&b, true);
        built(&b, &ask, shape.radius, (shape.added(true), 1e-6), &what);
    }
}

/// Two ribs and the groove between them in one call: each inner wall serves two rounds, a convex
/// and a concave one. The faces made come ask by ask, side A's first.
#[test]
fn a_comb_is_rounded_in_one_call() {
    let b = prism(&[
        [0.0, -10.0],
        [30.0, -10.0],
        [30.0, 20.0],
        [20.0, 20.0],
        [20.0, 0.0],
        [10.0, 0.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ]);
    let at = |x: f64, z: f64| face_at(&b, p3(x, -LONG / 2.0, z));
    let walls = [0.0, 10.0, 20.0, 30.0].map(|x| at(x, 11.0));
    let [top, floor, other] = [at(5.0, 20.0), at(15.0, 0.0), at(25.0, 20.0)];
    let asks = [
        ask([walls[0], walls[1]], top),
        ask([walls[1], walls[2]], floor),
        ask([walls[3], walls[2]], other),
    ];
    let out = run(&b, &asks).unwrap();
    full_clean(out.body(), "a comb");
    // two ribs lose what one groove gains
    let one = 2.0 * corner_area(5.0, 90.0) * LONG;
    let added = vol(out.body()) - vol(&b);
    assert!((added + one).abs() < 1e-6, "{added}");
    assert_eq!(faces(out.body()), faces(&b) + 3);
    assert_eq!(out.radii.len(), 3);
    for [least, most] in &out.radii {
        assert_eq!(least, most);
        close(least.mm(), 5.0, 1e-12, "a comb");
    }
    let names: Vec<_> = out.made.iter().map(|m| (m.ask(), m.between())).collect();
    let want: Vec<_> = asks
        .iter()
        .enumerate()
        .flat_map(|(i, a)| {
            let (sides, middle) = named(a);
            sides.map(|s| (i, [s, middle]))
        })
        .collect();
    assert_eq!(names, want);
    for m in &out.made {
        runs_on_smoothly(out.body(), m, 5.0, "a comb");
    }
}

/// A wall that ends above the ball's contact is refused, with both lengths: over the whole
/// round, at one of the two walls, over a part of the length, and in a groove. A little
/// longer, each is built.
#[test]
fn a_wall_too_short_for_the_ball_is_refused() {
    let [upright, slanted, _] = shapes();
    let short = |shape: Shape, feet: [f64; 2]| Shape {
        feet: [[shape.a[0], feet[0]], [shape.b[0], feet[1]]],
        ..shape
    };
    let ledge = |top: f64| {
        let step = block([-30.0, -20.0, -50.0], [-20.0, -10.0, top]);
        union(&upright.body(false), &step)
    };
    let setback = 20.0 / fmath::tan(37.5_f64.to_radians());
    let both = [-19.9, -19.9];
    let cases = [
        (
            "both",
            upright,
            short(upright, both).body(false),
            false,
            0,
            19.9,
            20.0,
        ),
        (
            "a groove",
            upright,
            short(upright, both).body(true),
            true,
            0,
            19.9,
            20.0,
        ),
        (
            "the higher side",
            slanted,
            short(slanted, [-50.0, -26.0]).body(false),
            false,
            1,
            26.0,
            setback,
        ),
        ("a ledge", upright, ledge(-12.0), false, 0, 12.0, 20.0),
    ];
    for (what, shape, b, groove, side, has, needs) in cases {
        // the walls are looked up near the middle face, above every ledge
        let near = Shape {
            feet: [shape.a, shape.b].map(|[x, z]| [x, z - 20.0]),
            ..shape
        };
        let ask = near.ask(&b, groove);
        let e = refused(&b, std::slice::from_ref(&ask));
        assert_eq!(e.kind(), ErrorKind::Refused, "{what}");
        assert_eq!(e.loci(), ask.sides[side][0].loci(), "{what}");
        let FullError::TooShort {
            face,
            reaches,
            needed,
            radius,
        } = e
        else {
            panic!("{what}: {e:?}");
        };
        assert_eq!(face, ask.sides[side][0], "{what}");
        close(reaches.mm(), has, 1e-9, what);
        close(needed.mm(), needs, 1e-9, what);
        close(radius.mm(), 20.0, 1e-9, what);
    }
    for (what, shape, b) in [
        ("both", upright, short(upright, [-20.1, -20.1]).body(false)),
        ("one", slanted, short(slanted, [-50.0, -26.2]).body(false)),
        ("a ledge", upright, ledge(-21.0)),
    ] {
        let near = Shape {
            feet: [shape.a, shape.b].map(|[x, z]| [x, z - 20.0]),
            ..shape
        };
        let ask = near.ask(&b, false);
        built(&b, &ask, 20.0, (shape.added(false), 1e-6), what);
    }
}

/// The lower edge of a wall is a curve that only passes under the middle face, its highest point
/// past the face's end: the wall is as short as the curve is there. A rib 40 wide, its middle face
/// from x = 0 to 10 and its ball 20 in radius. The wall widens below that face, and its lower edge
/// runs from x = -30 to 20
/// - on the arc of radius 30 about (-10, -40), `40 - sqrt(800)` = 11.716 down at x = 0;
/// - on the parabola `z = -10 - (x + 10)^2 / 60`, `35 / 3` = 11.667 down there.
///
/// Both go on down to more than 20 at x = 20. So too seen from the other side, where the curve is
/// that high at the far end of the face.
///
/// And an arc of that radius whose highest point, 15 down, is under the face.
#[test]
fn a_curve_that_passes_under_the_middle_face_ends_the_wall() {
    let left = p2(-30.0, 500.0_f64.sqrt() - 40.0);
    let curves = [
        (
            "an arc",
            Segment::arc(p2(-10.0, -40.0), left, p2(20.0, -40.0), Sense::Reversed),
            40.0 - 800.0_f64.sqrt(),
        ),
        (
            "a parabola",
            Segment::parabola(p2(-30.0, -50.0 / 3.0), p2(-5.0, 0.0), p2(20.0, -25.0)),
            35.0 / 3.0,
        ),
        (
            "an arc highest under the face",
            Segment::arc(
                p2(5.0, -45.0),
                p2(-19.0, -27.0),
                p2(29.0, -27.0),
                Sense::Reversed,
            ),
            15.0,
        ),
    ];
    for (what, curve, has) in curves {
        for mirrored in [false, true] {
            let what = format!("{what}, mirrored {mirrored}");
            let (a, b) = (p2(0.0, 0.0), p2(10.0, 0.0));
            let outline = vec![
                curve,
                Segment::line(curve.end(), p2(30.0, -10.0)),
                Segment::line(p2(30.0, -10.0), b),
                Segment::line(b, a),
                Segment::line(a, p2(-30.0, -5.0)),
                Segment::line(p2(-30.0, -5.0), curve.start()),
            ];
            let on = if mirrored {
                // seen from the other side, with x = 0 where x = 10 was
                frame(
                    p3(10.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(-1.0, 0.0, 0.0),
                )
            } else {
                plane_xz()
            };
            let b = extrude_on(&on, outline, Vec::new(), 0.0, 40.0);
            let far = if mirrored { 40.0 } else { -40.0 };
            let ask = ask(
                [0.0, far].map(|y| face_at(&b, p3(5.0, y, -5.0))),
                face_at(&b, p3(5.0, far / 2.0, 0.0)),
            );
            let e = refused(&b, std::slice::from_ref(&ask));
            let FullError::TooShort {
                face,
                reaches,
                needed,
                radius,
            } = e
            else {
                panic!("{what}: {e:?}");
            };
            assert_eq!(face, ask.sides[0][0], "{what}");
            close(reaches.mm(), has, 1e-6, &what);
            close(needed.mm(), 20.0, 1e-9, &what);
            close(radius.mm(), 20.0, 1e-9, &what);
        }
    }
}

/// A chamfer or a round between the middle face and a wall, and a notch in one end of the
/// corner, are refused and named; so is a wall that does not border the middle at all.
#[test]
fn a_face_between_the_middle_and_a_wall_is_refused() {
    let [upright, ..] = shapes();
    let b = upright.body(false);
    let edge = p3(-20.0, -LONG / 2.0, 0.0);
    for (what, b) in [
        ("a chamfer", chamfer(&b, &[edge], 3.0).unwrap()),
        ("a round", fillet(&b, &[edge], 3.0).unwrap()),
    ] {
        let ask = upright.ask(&b, false);
        let e = refused(&b, std::slice::from_ref(&ask));
        let FullError::Between { face } = e else {
            panic!("{what}: {e:?}");
        };
        // the one face that borders both
        edge_between(&b, face, ask.middle[0]);
        edge_between(&b, face, ask.sides[0][0]);
        assert_eq!(e.loci(), face.loci(), "{what}");
    }
    let notched = cut(&b, &block([-25.0, -35.0, -5.0], [-10.0, -20.0, 5.0]));
    let e = refused(&notched, &[upright.ask(&notched, false)]);
    let side = face_at(&notched, p3(-10.0, -25.0, -2.5));
    assert_eq!(e, FullError::Between { face: side });

    let ([one, _], middle) = named(&upright.ask(&b, false));
    let bottom = face_at(&b, p3(0.0, -LONG / 2.0, -50.0));
    let e = refused(&b, &[ask([one, bottom], middle)]);
    assert_eq!(e, FullError::Apart { face: bottom });
    let b = upright.body(true);
    let ([one, _], middle) = named(&upright.ask(&b, true));
    let outside = face_at(&b, p3(60.0, -LONG / 2.0, 5.0));
    let e = refused(&b, &[ask([one, outside], middle)]);
    assert_eq!(e, FullError::Apart { face: outside });
}

/// Three faces no ball lies between: a step, the walls of a pocket with the face round its
/// mouth, a wall that all but goes on in the middle face, a middle too narrow to round.
#[test]
fn faces_no_ball_lies_between_are_refused() {
    let y = -LONG / 2.0;
    let step = prism(&[
        [-20.0, -40.0],
        [40.0, -40.0],
        [40.0, 40.0],
        [20.0, 40.0],
        [20.0, 0.0],
        [-20.0, 0.0],
    ]);
    let at = |x: f64, z: f64| face_at(&step, p3(x, y, z));
    let e = refused(
        &step,
        &[ask([at(-20.0, -5.0), at(20.0, 5.0)], at(0.0, 0.0))],
    );
    assert_eq!(e, FullError::Step);

    let pocket = cut(
        &block([-60.0, -60.0, -40.0], [60.0, 30.0, 50.0]),
        &block([-20.0, -30.0, 0.0], [20.0, 0.0, 60.0]),
    );
    let sides = [-20.0, 20.0].map(|x| face_at(&pocket, p3(x, y, 5.0)));
    let mouth = face_at(&pocket, p3(-40.0, y, 50.0));
    let e = refused(&pocket, &[ask(sides, mouth)]);
    assert_eq!(e, FullError::NotBetween { face: mouth });

    let drop = 10.0 * fmath::tan(0.3_f64.to_radians());
    let bent = prism(&[
        [-20.0, -40.0],
        [30.0, -40.0],
        [30.0, -drop],
        [20.0, 0.0],
        [-20.0, 0.0],
    ]);
    let slope = face_at(&bent, p3(25.0, y, -drop / 2.0));
    let sides = [face_at(&bent, p3(-20.0, y, -5.0)), slope];
    let e = refused(&bent, &[ask(sides, face_at(&bent, p3(0.0, y, 0.0)))]);
    assert_eq!(e, FullError::Smooth { face: slope });

    let thin = block([0.0, -30.0, 0.0], [1e-4, 0.0, 1.0]);
    let sides = [0.0, 1e-4].map(|x| face_at(&thin, p3(x, y, 0.5)));
    let e = refused(&thin, &[ask(sides, face_at(&thin, p3(5e-5, y, 1.0)))]);
    let FullError::TooNarrow { radius } = e else {
        panic!("{e:?}");
    };
    close(radius.mm(), 5e-5, 1e-9, "a middle 0.0001 wide");
}

/// The wedge and the ring of the issue, not built yet, each refused by its own name, and any
/// other curved face with the face.
#[test]
fn the_shapes_not_built_yet_are_refused_by_name() {
    let wedge = extrude_on(
        &crate::sc::b3::plane_xy(),
        polygon(&[[0.0, -15.0], [60.0, -9.0], [60.0, 9.0], [0.0, 15.0]]),
        Vec::new(),
        0.0,
        40.0,
    );
    let sides = [-12.0, 12.0].map(|y| face_at(&wedge, p3(30.0, y, 20.0)));
    let e = refused(&wedge, &[ask(sides, face_at(&wedge, p3(30.0, 0.0, 40.0)))]);
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    let FullError::Wedge { angle } = e else {
        panic!("{e:?}");
    };
    close(angle, 2.0 * fmath::atan2(6.0, 60.0), 1e-9, "a wedge");

    let round = |b: &Brep, r: f64| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(r)))
            .unwrap()
            .id()
    };
    let rod = cylinder([0.0; 3], UP, 18.0, 10.0);
    let ring = cut(&rod, &cylinder([0.0, 0.0, -1.0], UP, 14.0, 12.0));
    let walls = [round(&ring, 14.0), round(&ring, 18.0)];
    let e = refused(&ring, &[ask(walls, face_at(&ring, p3(0.0, 0.0, 10.0)))]);
    assert_eq!(e, FullError::Ring);
    assert_eq!(e.kind(), ErrorKind::Unsupported);

    let half = cut(&rod, &block([-20.0, -20.0, -1.0], [0.0, 20.0, 11.0]));
    let (curved, flat) = (round(&half, 18.0), face_at(&half, p3(0.0, 0.0, 5.0)));
    let e = refused(
        &half,
        &[ask([flat, curved], face_at(&half, p3(9.0, 0.0, 10.0)))],
    );
    assert_eq!(e, FullError::NotFlat { face: curved });
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    let caps = [0.0, 10.0].map(|z| face_at(&half, p3(9.0, 0.0, z)));
    let e = refused(&half, &[ask(caps, curved)]);
    assert_eq!(e, FullError::NotFlat { face: curved });
}

/// What cannot be read as an ask is refused before anything is built: no faces, one face in two
/// places, two asks for one face, several faces to a side, faces of two solids or of another
/// body.
#[test]
fn asks_that_say_nothing_are_refused() {
    let [upright, ..] = shapes();
    let b = upright.body(false);
    let whole = upright.ask(&b, false);
    let ([one, two], middle) = named(&whole);
    let bottom = face_at(&b, p3(0.0, -LONG / 2.0, -50.0));
    assert_eq!(refused(&b, &[]), FullError::NoAsks);
    let empty = FullAsk {
        middle: Vec::new(),
        ..whole.clone()
    };
    assert_eq!(refused(&b, &[empty]), FullError::NoFaces);
    for (twice, face) in [
        (ask([one, one], middle), one),
        (ask([one, two], two), two),
        (ask([middle, two], middle), middle),
    ] {
        assert_eq!(refused(&b, &[twice]), FullError::Twice { face });
    }
    let several = FullAsk {
        sides: [vec![one, bottom], vec![two]],
        middle: vec![middle],
    };
    let second = FullAsk {
        middle: vec![bottom],
        ..several.clone()
    };
    assert_eq!(refused(&b, &[second]), FullError::Twice { face: bottom });
    let e = refused(&b, &[several]);
    assert_eq!(e, FullError::SeveralFaces { face: bottom });
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    let e = refused(&b, &[whole.clone(), whole.clone()]);
    let asks = [0, 1];
    assert_eq!(e, FullError::AskedTwice { face: middle, asks });
    let e = refused(&b, &[whole.clone(), ask([middle, bottom], one)]);
    assert_eq!(e, FullError::AskedTwice { face: one, asks });

    let loose = union(&b, &block([100.0, -30.0, -50.0], [120.0, 0.0, 0.0]));
    assert_eq!(shells(&loose), 2);
    let other = face_at(&loose, p3(100.0, -15.0, -5.0));
    let ([near, _], top) = named(&upright.ask(&loose, false));
    let e = refused(&loose, &[ask([near, other], top)]);
    assert_eq!(e, FullError::TwoSolids);
    // that face is of the joined body only
    assert!(b.face(other).is_none());
    let e = refused(&b, &[ask([one, other], middle)]);
    assert_eq!(e, FullError::NoFace { face: other });

    let fine = Document::with_resolution(Resolution::new(Length::from_mm(1e-6)).unwrap());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&fine, &settings, &mut scratch, &stop, &NoTrace);
    let e = blend_full(&b, &[whole], &mut cx).unwrap_err();
    assert_eq!(e, FullError::OtherDocument);
}

/// A set stop and a spent budget end the operation as what they are, at any point of it.
#[test]
fn a_stop_and_a_budget_end_it() {
    let [upright, ..] = shapes();
    let b = upright.body(false);
    let asks = [upright.ask(&b, false)];
    let within = |settings: Settings, stop: &Stop| {
        let doc = Document::default();
        let mut scratch = Scratch::new();
        blend_full(
            &b,
            &asks,
            &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace),
        )
    };
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        within(Settings::new(), &stop).unwrap_err().kind(),
        ErrorKind::Cancelled
    );
    let free = Stop::new();
    let mut spent = 0;
    for limit in (0..24).map(|i| 1_u64 << i) {
        match within(Settings::new().with_budget(limit), &free) {
            Ok(out) => full_clean(out.body(), "within a budget"),
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                spent += 1;
            }
        }
    }
    assert!((1..24).contains(&spent), "{spent}");
}
