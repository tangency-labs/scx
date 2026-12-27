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
use scx_brep::op::{Cx, NoTrace, Outcome, Proofs, Scratch, Settings};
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

/// A hinge lug with a slanting end, rounded, then drilled (issue 704, `tri_tangent_lug` of pull
/// request 723). The two parallel walls set the ball's radius. A pin hole in the crown is closed,
/// breaks out through one of its faces, or misses it. What the hole takes is the lens two circles
/// share.
#[test]
fn a_pin_hole_in_a_slanting_lug_s_crown_is_closed_breaks_out_or_misses() {
    let (a, bore) = (14.0, 2.0);
    let slant = 17.0_f64.to_radians();
    let up = a * fmath::tan(slant);
    let b = prism(&[[-a, -38.0], [a, -38.0], [a, up], [-a, -up]]);
    let [left, top, right] =
        [[-a, -30.0], [0.0, 0.0], [a, -30.0]].map(|[x, z]| face_at(&b, p3(x, -LONG / 2.0, z)));
    let ends = corner_area(a, 107.0) + corner_area(a, 73.0);
    let added = (-LONG * ends, 1e-6);
    let made = built(&b, &ask([left, right], top), a, added, "the lug");
    let head = made.body();
    let centre = -a / fmath::cos(slant);
    for (off, more, what) in [
        (0.5, 1, "closed"),
        // the bore's wall, and the crown's face in two
        (0.78, 2, "broken out"),
        (1.18, 0, "missed"),
    ] {
        let [x, z] = [a * off, a / 2.0];
        let done = cut(
            head,
            &cylinder(
                [x, -LONG - 1.0, centre + z],
                [0.0, 1.0, 0.0],
                bore,
                LONG + 2.0,
            ),
        );
        let d = fmath::hypot(x, z);
        let lens = if d <= a - bore {
            PI * bore * bore
        } else if d >= a + bore {
            0.0
        } else {
            let u = (d * d + a * a - bore * bore) / (2.0 * d);
            let h = (a * a - u * u).sqrt();
            a * a * fmath::atan2(h, u) + bore * bore * fmath::atan2(h, d - u) - d * h
        };
        full_clean(&done, what);
        assert_eq!(shells(&done), 1, "{what}");
        let gone = vol(head) - vol(&done);
        assert!((gone - LONG * lens).abs() < 1e-6, "{what}: {gone}");
        assert_eq!(faces(&done), faces(head) + more, "{what}");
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

/// `asks` on `b` are refused for a wall that is too short for a ball of radius 20: one of `walls`.
fn too_short_for_20(b: &Brep, asks: &[FullAsk], walls: [FaceId; 2], what: &str) {
    match run(b, asks) {
        Err(FullError::TooShort { face, radius, .. }) => {
            assert!(walls.contains(&face), "{what}: {face:?}");
            close(radius.mm(), 20.0, 1e-9, what);
        }
        Err(e) => panic!("{what}: refused, but not for the wall: {e:?}"),
        Ok(out) => panic!(
            "{what}: built, {} mm^3 of {}, where the ball has no wall to touch",
            vol(out.body()),
            vol(b)
        ),
    }
}

/// Two asks share both walls: a block 40 wide, rounded over its top and over its bottom in one
/// call. Each ball has radius 20 and touches the walls 20 from its middle face, so together they
/// need 40 of each wall. At 41 both are built. At 30 the top ball would touch the wall 20 down,
/// where the bottom round leaves the part only `sqrt(20^2 - 10^2)` = 17.32 wide to each side.
#[test]
fn a_wall_too_short_for_the_two_balls_it_serves_is_refused() {
    let slab = |high: f64| {
        let b = prism(&[[-20.0, -high], [20.0, -high], [20.0, 0.0], [-20.0, 0.0]]);
        let at = |x: f64, z: f64| face_at(&b, p3(x, -LONG / 2.0, z));
        let walls = [at(-20.0, -high / 2.0), at(20.0, -high / 2.0)];
        let asks = [at(0.0, 0.0), at(0.0, -high)].map(|middle| ask(walls, middle));
        (b, walls, asks)
    };
    let (b, _, asks) = slab(41.0);
    let out = run(&b, &asks).unwrap();
    full_clean(out.body(), "41 high");
    let taken = vol(&b) - vol(out.body());
    assert!((taken - 4.0 * corner_area(20.0, 90.0) * LONG).abs() < 1e-6);
    assert_eq!(out.made.len(), 4);

    let (b, walls, asks) = slab(30.0);
    too_short_for_20(&b, &asks, walls, "30 high");
}

/// A wall that is deep enough for the ball only past the end of the middle face. The middle face
/// runs from y = 0 to 30, the ball needs 20 of the wall, and the wall's lower edge falls from the
/// corner at y = 0 to 10 down at y = 50: at most 6 down under the middle face. From y = 50 on the
/// wall is 30 deep. With a side 0.01 high between the corner and that edge it is the same wall.
#[test]
fn a_wall_deep_enough_only_past_the_middle_face_is_refused() {
    let on = frame(
        p3(-20.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let rest = [
        [50.0, -10.0],
        [50.0, -30.0],
        [60.0, -30.0],
        [60.0, -2.0],
        [30.0, -2.0],
        [30.0, 0.0],
    ];
    let stub = [[0.0, 0.0], [0.0, -0.01]];
    for (what, start) in [("a side of 0.01", &stub[..]), ("no side", &stub[..1])] {
        let outline = [start, &rest[..]].concat();
        let b = extrude_on(&on, polygon(&outline), Vec::new(), 0.0, 40.0);
        let at = |x: f64, z: f64| face_at(&b, p3(x, 15.0, z));
        let walls = [at(-20.0, -1.0), at(20.0, -1.0)];
        too_short_for_20(&b, &[ask(walls, at(0.0, 0.0))], walls, what);
    }
}

/// The two contacts may coincide. At exactly 40 high the walls disappear into a cylinder.
#[test]
fn two_rounds_can_meet_exactly_on_the_wall() {
    let b = prism(&[[-20.0, -40.0], [20.0, -40.0], [20.0, 0.0], [-20.0, 0.0]]);
    let at = |x: f64, z: f64| face_at(&b, p3(x, -LONG / 2.0, z));
    let walls = [at(-20.0, -20.0), at(20.0, -20.0)];
    let asks = [at(0.0, 0.0), at(0.0, -40.0)].map(|middle| ask(walls, middle));
    let out = run(&b, &asks).unwrap();
    full_clean(out.body(), "40 high");
    close(
        vol(out.body()),
        PI * 20.0 * 20.0 * LONG,
        1e-6,
        "a full cylinder",
    );
}

/// A rib and the groove beside it each need 5 of the same wall, in either order.
#[test]
fn a_short_comb_names_the_wall_shared_by_the_rib_and_groove() {
    let b = prism(&[
        [0.0, -10.0],
        [30.0, -10.0],
        [30.0, 9.0],
        [20.0, 9.0],
        [20.0, 0.0],
        [10.0, 0.0],
        [10.0, 9.0],
        [0.0, 9.0],
    ]);
    let at = |x: f64, z: f64| face_at(&b, p3(x, -LONG / 2.0, z));
    let shared = at(10.0, 4.0);
    let mut asks = [
        ask([at(0.0, 4.0), shared], at(5.0, 9.0)),
        ask([shared, at(20.0, 4.0)], at(15.0, 0.0)),
    ];
    for _ in 0..2 {
        let FullError::TooShort {
            face,
            reaches,
            needed,
            ..
        } = refused(&b, &asks)
        else {
            panic!("expected the short wall between the rib and groove");
        };
        assert_eq!(face, shared);
        close(reaches.mm(), 4.0, 1e-9, "wall left after the first round");
        close(needed.mm(), 5.0, 1e-9, "wall needed by the second round");
        asks.reverse();
    }
}

/// A sloping end cuts the round short, but leaves a stretch of wall under the top.
#[test]
fn an_end_can_lean_in_under_the_middle_face() {
    let on = frame(
        p3(-20.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    for angle in [10.0_f64, 40.0] {
        let shift = 30.0 * fmath::tan(angle.to_radians());
        let outline = [[0.0, 0.0], [shift, -30.0], [60.0, -30.0], [60.0, 0.0]];
        let b = extrude_on(&on, polygon(&outline), Vec::new(), 0.0, 40.0);
        let walls = [-20.0, 20.0].map(|x| face_at(&b, p3(x, 40.0, -10.0)));
        let middle = face_at(&b, p3(0.0, 40.0, 0.0));
        let out = run(&b, &[ask(walls, middle)]).unwrap();
        full_clean(out.body(), "a sloping end");
        close(out.radii[0][0].mm(), 20.0, 1e-9, "a sloping end");
    }
}

/// A plate 40 thick over `outline` in (y, z), so that a ball of radius 20 fits between its faces.
fn plate(outline: &[[f64; 2]]) -> Brep {
    let on = frame(
        p3(-20.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    extrude_on(&on, polygon(outline), Vec::new(), 0.0, 40.0)
}

/// The round over the side of a [`plate`] that `middle` is a point of; `wall` is one of its face.
fn over(b: &Brep, wall: [f64; 2], middle: [f64; 2]) -> FullAsk {
    let at = |x: f64, [y, z]: [f64; 2]| face_at(b, p3(x, y, z));
    ask([at(-20.0, wall), at(20.0, wall)], at(0.0, middle))
}

fn squared(x: f64) -> f64 {
    x * x
}

/// The volume of a [`plate`] whose section `x` from the middle has the area `area(d)`, where
/// `d = 20 - sqrt(20^2 - x^2)` is the width of the strip each round takes off its side there.
fn by_slices(area: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000_u32;
    let step = PI / 2.0 / f64::from(n);
    let slice = |i: u32| {
        let c = fmath::cos((f64::from(i) + 0.5) * step);
        2.0 * 20.0 * c * area(20.0 * (1.0 - c)) * step
    };
    (0..n).map(slice).sum()
}

/// The rounds of 20 that [`blend`] makes along the edges of `asks`.
fn plain_rounds(b: &Brep, asks: &[FullAsk]) -> Brep {
    let rim = |f: FaceId| -> Vec<EdgeId> {
        let uses = b.face(f).unwrap().uses();
        uses.map(|u| u.edge().id()).collect()
    };
    let round = |a: &FullAsk| {
        let top = rim(a.middle[0]);
        let walls = a.sides.iter().flat_map(|s| rim(s[0]));
        round_ask(walls.filter(|e| top.contains(e)).collect(), 20.0)
    };
    blend(b, &asks.iter().map(round).collect::<Vec<_>>()).unwrap()
}

/// `asks` in either order and in both proof modes: one volume, `want`, that of the plain rounds
/// of the same edges, and clean.
fn built_either_way<const N: usize>(
    b: &Brep,
    mut asks: [FullAsk; N],
    want: f64,
    within: f64,
    what: &str,
) {
    let plain = plain_rounds(b, &asks);
    close(vol(&plain), want, within, what);
    for _ in 0..2 {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend_full(b, &asks, &mut cx).unwrap();
            full_clean(out.body(), what);
            close(vol(out.body()), vol(&plain), 1e-6, what);
            assert_eq!(faces(out.body()), faces(&plain), "{what}");
        }
        asks.reverse();
    }
}

/// `asks` are refused in either order, for a wall that is too short for a ball of radius 20.
fn too_short_either_way<const N: usize>(b: &Brep, mut asks: [FullAsk; N], what: &str) {
    let [near, far] = [0, 1].map(|k: usize| asks[0].sides[k][0]);
    for _ in 0..2 {
        too_short_for_20(b, &asks, [near, far], what);
        asks.reverse();
    }
}

/// A plate 100 by 80 with a corner cut off by 0.5, rounded over the two sides beside the cut. The
/// two balls take a strip of the wall each, and one strip ends the other like at a square corner.
/// An end that leans by 1e-7 of a degree, in or out, is no other case than the upright one.
#[test]
fn two_rounds_beside_a_cut_corner_do_not_hang_on_a_right_angle() {
    // what is left of the cut goes with the first quarter of a millimetre
    let area = |d: f64| (100.0 - d) * (80.0 - d) - squared((0.5 - 2.0 * d).max(0.0)) / 2.0;
    let want = by_slices(area);
    for lean in [-1e-7_f64, 0.0, 1e-7] {
        let low = 100.0 - 80.0 * fmath::tan(lean.to_radians());
        let b = plate(&[
            [0.0, -80.0],
            [low, -80.0],
            [100.0, -0.5],
            [99.5, 0.0],
            [0.0, 0.0],
        ]);
        let asks = [[50.0, 0.0], [(low + 100.0) / 2.0, -40.25]].map(|m| over(&b, [50.0, -40.0], m));
        built_either_way(&b, asks, want, 1e-3, &format!("leaning by {lean}"));
    }
}

/// The cut itself, 7 long, rounded together with the top beside it. The wall widens below the cut, so
/// its line of contact is longer than the cut. The top's strip takes the line from its start to 8.3
/// along: all that is left lies past the cut's own end.
#[test]
fn a_short_side_keeps_the_line_of_contact_past_its_own_end() {
    let area = |d: f64| 100.0 * (80.0 - d) - squared(5.0 + d * (2.0_f64.sqrt() - 1.0)) / 2.0;
    let b = plate(&[
        [0.0, -80.0],
        [100.0, -80.0],
        [100.0, -5.0],
        [95.0, 0.0],
        [0.0, 0.0],
    ]);
    let asks = [[50.0, 0.0], [97.5, -2.5]].map(|m| over(&b, [50.0, -40.0], m));
    built_either_way(&b, asks, by_slices(area), 1e-3, "the cut and the top");
}

/// A short side between a top that ends before it and a wall that ends just past it. The top's ball
/// takes the short side's line of contact as far as 6.9 along it. Where the wall ends 5 along, nothing
/// of the line is left, though there would be some if the wall went on. A line does not count where
/// there is no wall.
#[test]
fn a_line_of_contact_does_not_count_past_the_wall() {
    let b = plate(&[
        [0.0, -80.0],
        [80.5, -80.0],
        [80.5, -22.5],
        [98.5, -4.5],
        [98.0, -4.0],
        [95.0, -1.0],
        [80.0, 0.0],
        [0.0, 0.0],
    ]);
    let asks = [[40.0, 0.0], [96.5, -2.5]].map(|m| over(&b, [40.0, -40.0], m));
    too_short_either_way(&b, asks, "no wall past the short side");
}

/// The end of a plate, `high` long, beside its top. The top's strip, measured one resolution short,
/// leaves `high - 20` and one resolution of the end's line. From half a resolution on that is enough.
/// `blend` has the last word on so thin a rest: here only the wall's length is judged.
#[test]
fn half_a_resolution_of_a_shared_line_is_enough() {
    for (part, enough) in [(0.6, true), (0.4, false)] {
        let zone = Document::default().resolution().zone().mm();
        let high = 20.0 - (1.0 - part) * zone;
        let b = plate(&[[0.0, -high], [70.0, -high], [70.0, 0.0], [0.0, 0.0]]);
        let mut asks = [[35.0, 0.0], [70.0, -10.0]].map(|m| over(&b, [35.0, -10.0], m));
        if !enough {
            too_short_either_way(&b, asks, "four tenths");
            continue;
        }
        for _ in 0..2 {
            let got = run(&b, &asks);
            assert!(!matches!(got, Err(FullError::TooShort { .. })), "{got:?}");
            asks.reverse();
        }
    }
}

/// Two sides that stand beside each other, 30 apart in height and 20 along the wall: the top ends
/// where the wall goes on almost level, and there neither ball is in the other's way. What the two
/// take off is what each takes off alone.
#[test]
fn two_sides_beside_each_other_do_not_share_the_wall() {
    let b = plate(&[
        [60.0, -30.0],
        [110.0, -30.0],
        [110.0, -10.0],
        [40.0, 0.0],
        [0.0, 0.0],
        [0.0, -25.0],
        [30.0, -25.0],
    ]);
    let asks = [[20.0, 0.0], [85.0, -30.0]].map(|m| over(&b, [35.0, -10.0], m));
    let taken: f64 = asks
        .iter()
        .map(|a| vol(&b) - vol(run(&b, std::slice::from_ref(a)).unwrap().body()))
        .sum();
    built_either_way(&b, asks, vol(&b) - taken, 1e-6, "side by side");
}

/// Two balls whose lines of contact cross part way along the wall: each has some of the wall to
/// itself, and the two rounds meet over the rest. The plate is 38 high at one end, 45 at the other.
#[test]
fn two_opposite_rounds_may_cut_each_other_short() {
    let slope = 7.0_f64 / 60.0;
    // the height at y is 38 + slope y, less the two strips
    let area = |d: f64| {
        let low = 38.0 - d * (1.0 + (1.0 + slope * slope).sqrt());
        let high = low + 7.0;
        (squared(high.max(0.0)) - squared(low.max(0.0))) / (2.0 * slope)
    };
    let b = plate(&[[0.0, -38.0], [60.0, -45.0], [60.0, 0.0], [0.0, 0.0]]);
    let asks = [[30.0, 0.0], [30.0, -41.5]].map(|m| over(&b, [30.0, -20.0], m));
    built_either_way(&b, asks, by_slices(area), 1e-3, "38 to 45 high");
}

/// Two middle faces that meet at the thin end of a wall: at 25 deep the two balls take all of it,
/// though each alone finds enough; at 60 deep a part is left to each.
#[test]
fn two_rounds_that_meet_at_a_corner_must_leave_some_wall() {
    let wedge = |deep: f64| {
        let b = plate(&[[0.0, 0.0], [60.0, -deep], [60.0, 0.0]]);
        let asks = [[30.0, 0.0], [30.0, -deep / 2.0]].map(|m| over(&b, [50.0, -10.0], m));
        (b, asks)
    };
    let (b, asks) = wedge(25.0);
    for one in &asks {
        full_clean(run(&b, std::slice::from_ref(one)).unwrap().body(), "alone");
    }
    too_short_either_way(&b, asks, "25 deep");
    let (b, mut asks) = wedge(60.0);
    let volumes = [(); 2].map(|()| {
        let out = run(&b, &asks).unwrap();
        full_clean(out.body(), "60 deep");
        asks.reverse();
        vol(out.body())
    });
    close(volumes[0], volumes[1], 1e-6, "60 deep");
}

/// A window through both walls. Its ceiling is a middle face of the same two walls, which go on up
/// from it to the top of the plate: it is rounded alone, together with the top where the two are
/// 41 apart, and not where they are 30 apart.
#[test]
fn the_ceiling_of_a_window_is_a_middle_face_too() {
    for high in [41.0, 30.0] {
        let b = cut(
            &plate(&[[0.0, -120.0], [100.0, -120.0], [100.0, 0.0], [0.0, 0.0]]),
            &block([-50.0, 30.0, -high - 40.0], [50.0, 70.0, -high]),
        );
        let ceiling = over(&b, [5.0, -60.0], [50.0, -high]);
        let top = over(&b, [5.0, -60.0], [50.0, 0.0]);
        let off = |long: f64| 2.0 * corner_area(20.0, 90.0) * long;
        let out = run(&b, std::slice::from_ref(&ceiling)).unwrap();
        full_clean(out.body(), "the ceiling alone");
        close(
            vol(out.body()),
            vol(&b) - off(40.0),
            1e-6,
            "the ceiling alone",
        );
        let both = [top, ceiling];
        if high > 40.0 {
            let want = vol(&b) - off(40.0) - off(100.0);
            built_either_way(&b, both, want, 1e-6, "the ceiling and the top");
        } else {
            too_short_either_way(&b, both, "the ceiling and the top");
        }
    }
}

/// An opening in the wall does not count against the contact: the rounds are made as though it were
/// filled, and it cuts them, as the plain rounds of the same edges are (ruled 12-27). Here the opening
/// lies where the top's ball touches; with 10 and 18 left beside it, it takes all that the balls of the
/// two ends leave of that line.
#[test]
fn an_opening_does_not_count_against_the_contact() {
    let whole = plate(&[[0.0, -80.0], [60.0, -80.0], [60.0, 0.0], [0.0, 0.0]]);
    for (beside, volume) in [
        (10.0, 147_916.579_295),
        (18.0, 151_549.832_788),
        (22.0, 153_465.152_132),
    ] {
        let b = cut(
            &whole,
            &block([-50.0, beside, -23.0], [50.0, 60.0 - beside, -17.0]),
        );
        let area = |d: f64| {
            (60.0 - 2.0 * d) * (80.0 - d)
                - (60.0 - 2.0 * beside.max(d)) * (23.0 - d).clamp(0.0, 6.0)
        };
        close(by_slices(area), volume, 1e-3, "the slices");
        let asks = [[30.0, 0.0], [60.0, -40.0], [0.0, -40.0]].map(|m| over(&b, [12.0, -60.0], m));
        built_either_way(
            &b,
            asks,
            volume,
            1e-5,
            &format!("{beside} beside the opening"),
        );
    }
}

/// A short top on a wider wall, so that the whole line of contact can lie in the opening, past both
/// ends of the top: built too, as the filled part's round with the opening cut out of it.
#[test]
fn the_whole_line_of_contact_may_lie_in_an_opening() {
    let b = cut(
        &plate(&[
            [0.0, -80.0],
            [60.0, -80.0],
            [60.0, -15.0],
            [40.0, -15.0],
            [40.0, 0.0],
            [20.0, 0.0],
            [20.0, -15.0],
            [0.0, -15.0],
        ]),
        &block([-50.0, 1.0, -23.0], [50.0, 59.0, -19.5]),
    );
    // the opening's top half millimetre takes a little of what the round takes
    let area = |d: f64| {
        20.0 * (15.0 - d).max(0.0) + 60.0 * 65.0 - 20.0 * (d - 15.0).max(0.0) - 58.0 * 3.5
            + 20.0 * (d - 19.5).max(0.0)
    };
    let asks = [over(&b, [30.0, -50.0], [30.0, 0.0])];
    built_either_way(&b, asks, by_slices(area), 1e-3, "all of it in the opening");
}

/// The same opening, 18 from one end, run out through the other. It is a notch in the wall's outer
/// edge there, and that edge counts: the notch is nearer than the contact. The plain round of the top
/// alone builds, and the notch cuts it.
#[test]
fn a_notch_open_to_the_outer_edge_counts() {
    let b = cut(
        &plate(&[[0.0, -80.0], [60.0, -80.0], [60.0, 0.0], [0.0, 0.0]]),
        &block([-50.0, 18.0, -23.0], [50.0, 70.0, -17.0]),
    );
    let top = over(&b, [12.0, -60.0], [30.0, 0.0]);
    let sides = [0, 1].map(|k: usize| top.sides[k][0]);
    too_short_for_20(&b, std::slice::from_ref(&top), sides, "a notch");
    let plain = plain_rounds(&b, std::slice::from_ref(&top));
    let area = |d: f64| 60.0 * (80.0 - d) - 42.0 * (23.0 - d).clamp(0.0, 6.0);
    full_clean(&plain, "the plain round");
    close(vol(&plain), by_slices(area), 1e-3, "the plain round");
}

/// Two middle faces that meet at a corner, 60 deep at the other end, where the wall ends in an arc that
/// is hollow. Past 48.3 along the top's line neither ball is in the other's way. An arc 5 deep leaves
/// the wall there; one 14 deep takes it, though both ends of the arc are where the straight end's were.
#[test]
fn a_curved_side_gives_a_line_of_contact_only_where_the_wall_is() {
    let whole = plate(&[[0.0, 0.0], [60.0, -60.0], [60.0, 0.0]]);
    for (deep, enough) in [(5.0_f64, true), (14.0, false)] {
        let radius = (900.0 + deep * deep) / (2.0 * deep);
        let centre = 60.0 - deep + radius;
        let b = cut(
            &whole,
            &cylinder([-60.0, centre, -30.0], [1.0, 0.0, 0.0], radius, 120.0),
        );
        let asks = [[20.0, 0.0], [20.0, -20.0]].map(|m| over(&b, [40.0, -15.0], m));
        if !enough {
            too_short_either_way(&b, asks, "14 deep");
            continue;
        }
        // from the slope, d inside it, to the arc, over the heights below the top's strip
        let area = |d: f64| {
            let wide = |z: f64| {
                let arc = centre - (radius * radius - (z + 30.0) * (z + 30.0)).sqrt();
                arc + z - d * 2.0_f64.sqrt()
            };
            let (mut low, mut high) = (-60.0, -d);
            for _ in 0..50 {
                let half = 0.5 * (low + high);
                if wide(half) < 0.0 {
                    low = half;
                } else {
                    high = half;
                }
            }
            let step = (-d - high) / 200.0;
            (0..200)
                .map(|i| wide(high + (f64::from(i) + 0.5) * step) * step)
                .sum()
        };
        built_either_way(&b, asks, by_slices(area), 1e-2, "5 deep");
    }
}

/// Two rounds of [`blend`] on a rib whose walls lean by 10 degrees, their bands on its top overlapping
/// by 0.0005: one round over the corner of the walls, and no less so with another solid a kilometre
/// away. Only the rounds that fill the top exactly are two.
#[test]
fn rounds_that_overlap_a_little_are_one_wherever_another_solid_stands() {
    let [_, _, leaning] = shapes();
    let b = leaning.body(false);
    let whole = leaning.ask(&b, false);
    full_clean(
        run(&b, std::slice::from_ref(&whole)).unwrap().body(),
        "full",
    );
    let far = union(&b, &block([1e6, 0.0, 0.0], [1e6 + 10.0, 10.0, 10.0]));
    let radius = 20.0005 / (2.0 * fmath::tan(40.0_f64.to_radians()));
    // the walls meet at 20 degrees over the top, which cuts off the corner's tip
    let tip = 100.0 / fmath::tan(10.0_f64.to_radians());
    let want = vol(&b) - LONG * (corner_area(radius, 20.0) - tip);
    let made = [(&b, 0.0), (&far, 1000.0)].map(|(b, more)| {
        let ([one, two], top) = named(&leaning.ask(b, false));
        let edges = [one, two].map(|w| edge_between(b, w, top));
        let out = blend(b, &[round_ask(edges.to_vec(), radius)]).unwrap();
        full_clean(&out, "overlapping");
        (vol(&out) - more, faces(&out) - faces(b))
    });
    close(made[0].0, want, 1e-6, "one round");
    close(made[1].0, want, 1e-4, "with a solid far away");
    assert_eq!(made[0].1, made[1].1);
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

/// Between leaning walls the two halves of the round must fit whatever rounding does. Ten
/// kilometres out they still do; a thousand kilometres out rounding is no longer small beside the
/// resolution, and the round is refused by name.
#[test]
fn a_part_too_far_out_for_its_numbers_is_refused() {
    let [_, _, leaning] = shapes();
    let b = leaning.body(false);
    let whole = leaning.ask(&b, false);
    let at = |x: f64| moved(&b, &Affine::translation(Vec3::new(x, 0.0, 0.0)));
    let out = run(&at(1e7), std::slice::from_ref(&whole)).unwrap();
    assert_eq!(out.made.len(), 2);
    close(out.radii[0][0].mm(), leaning.radius, 1e-6, "10 km out");
    let e = refused(&at(1e9), &[whole]);
    let FullError::TooFar { rounding } = e else {
        panic!("{e:?}");
    };
    assert!(rounding.mm() > 1e-6, "{rounding:?}");
    assert_eq!(e.kind(), ErrorKind::Refused);
}

/// Many faces to a side, and many holes in a wall, are paid for before they are looked through: a
/// short budget ends the operation there, and so does a stop.
#[test]
fn the_faces_named_and_the_holes_of_a_wall_are_paid_for() {
    let [upright, ..] = shapes();
    let b = upright.body(false);
    let one = upright.ask(&b, false);
    let long = FullAsk {
        sides: one.sides.clone().map(|s| vec![s[0]; 50_000]),
        ..one.clone()
    };
    let doc = Document::default();
    let kind = |limit: u64, stop: &Stop| {
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let e = blend_full(&b, std::slice::from_ref(&long), &mut cx).unwrap_err();
        (e.kind(), scratch.unreported())
    };
    let set = Stop::new();
    set.set();
    assert_eq!(kind(10_000, &Stop::new()).0, ErrorKind::Exhausted);
    assert_eq!(kind(u64::MAX, &set).0, ErrorKind::Cancelled);

    // walls too short for the ball, so that only the reading is paid for
    let read = |holes: u32| {
        let mut b = plate(&[[0.0, -19.0], [100.0, -19.0], [100.0, 0.0], [0.0, 0.0]]);
        for y in (0..holes).map(|i| 5.0 + 8.0 * f64::from(i)) {
            b = cut(&b, &block([-50.0, y, -12.0], [50.0, y + 4.0, -8.0]));
        }
        let asks = [over(&b, [2.0, -2.0], [50.0, 0.0])];
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = blend_full(&b, &asks, &mut cx).unwrap_err();
        assert!(matches!(e, FullError::TooShort { .. }), "{e:?}");
        scratch.unreported()
    };
    // four edges to a hole, in the first wall
    assert!(read(12) >= read(0) + 12 * 4, "{} {}", read(12), read(0));
}
