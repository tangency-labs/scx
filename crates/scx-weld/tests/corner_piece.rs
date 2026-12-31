// Written for solidcorex. Apache-2.0.
//! The piece round one outside corner between two beads (`corner_between`). The volumes are
//! worked out from the shape alone, by Pappus's theorem or by an integral over the turn.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{
    BeadError, BeadJoint, BeadRun, CornerError, CornerPiece, CornerWhy, Crown, Joint, Legs, bead,
    beads, corner_between,
};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn prism(outer: Vec<Segment>, low: f64, h: f64) -> Brep {
    let region = Region::new(outer, Vec::new(), Document::default().resolution()).unwrap();
    let at = Frame::new(Point3::new(0.0, 0.0, low), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| {
        extrude(&region, &at, Span::new(Length::ZERO, mm(h)), cx)
            .unwrap()
            .body
    })
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::Line {
        start: Point2::new(a[0], a[1]),
        end: Point2::new(b[0], b[1]),
    }
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| line(p[i], p[(i + 1) % p.len()]))
        .collect()
}

fn plate() -> Brep {
    let p = [[-60.0, -60.0], [60.0, -60.0], [60.0, 60.0], [-60.0, 60.0]];
    prism(polygon(&p), -10.0, 10.0)
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

/// A post on a plate, its top at `h`, with a corner at the origin round which its two walls
/// turn by `turn`: the first wall along y = 0 to x = -30, its outside +y; the second 30 long
/// too. `radius` above 0 rounds the corner off. With the post's two feet at the corner.
struct Post {
    part: Brep,
    feet: [EdgeId; 2],
    round: Option<FaceId>,
}

fn post(turn: f64, radius: f64, h: f64) -> Post {
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let along = |t: f64| [t * c, -t * s];
    let far = [-30.0 + 30.0 * c, -30.0 * s];
    let outline = if radius > 0.0 {
        let t = radius * fmath::tan(0.5 * turn);
        vec![
            line([-t, 0.0], [-30.0, 0.0]),
            line([-30.0, 0.0], far),
            line(far, along(30.0)),
            line(along(30.0), along(t)),
            Segment::Arc {
                centre: Point2::new(-t, -radius),
                start: Point2::new(along(t)[0], along(t)[1]),
                end: Point2::new(-t, 0.0),
                sense: Sense::Forward,
            },
        ]
    } else {
        polygon(&[[0.0, 0.0], [-30.0, 0.0], far, along(30.0)])
    };
    let part = union(&plate(), &prism(outline, 0.0, h));
    let feet = [[-15.0, 0.0], along(15.0)].map(|q| foot_at(&part, q));
    let round = part
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id);
    Post { part, feet, round }
}

/// The edge on the plate's top through `q`.
fn foot_at(part: &Brep, q: [f64; 2]) -> EdgeId {
    let q = Point3::new(q[0], q[1], 0.0);
    part.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
                (a.distance(q) + b.distance(q) - a.distance(b)).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The plate's top, on which every bead's first leg runs.
fn top(part: &Brep) -> FaceId {
    let foot = foot_at(part, [-15.0, 0.0]);
    part.edge(foot)
        .unwrap()
        .uses()
        .map(scx_brep::Use::face)
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-9))
        .unwrap()
        .id()
}

/// A bead along `edge`: `legs[0]` on the plate, `legs[1]` up the wall.
fn along(part: &Brep, edge: EdgeId, legs: [f64; 2]) -> BeadJoint {
    BeadJoint::Edge {
        part: 0,
        joint: Joint {
            edge,
            legs: Legs::Distances(legs.map(mm)),
            along: Some(top(part)),
            across: None,
        },
    }
}

fn piece(p: &Post, legs: [[f64; 2]; 2], crowns: [Crown; 2]) -> Result<CornerPiece, CornerError> {
    let [a, b] = [0, 1].map(|i| along(&p.part, p.feet[i], legs[i]));
    let before = scx_record::encode(&p.part).unwrap();
    let round = p.round.map(|f| (0, f));
    let got =
        with_cx(|cx| corner_between(&[&p.part], [(&a, crowns[0]), (&b, crowns[1])], round, cx));
    assert_eq!(scx_record::encode(&p.part).unwrap(), before);
    got
}

/// The volume of a body the full check finds a solid without a fault.
fn volume(b: &Brep) -> f64 {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid, "{found:?}");
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    mass(b, &spec, &mut Scratch::new(), budget, &stop)
        .unwrap()
        .volume
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "got {got}, want {want}"
    );
}

/// The section between the plate (leg `a`), a wall `radius` off the axis (leg `h`) and a crown
/// of the signed sagitta `s`, turned by `turn` about the axis: `turn` times the integral of
/// `(r^2 - radius^2) / 2` over the height, along the crown.
fn turned(turn: f64, radius: f64, [a, h]: [f64; 2], s: f64) -> f64 {
    let chord = fmath::hypot(a, h);
    let at = |t: f64| -> [f64; 2] {
        if s == 0.0 {
            return [radius + a * (1.0 - t), h * t];
        }
        // the circle through both toes: its centre `rho - |s|` behind the chord's middle
        let size = s.abs();
        let rho = (0.25 * chord * chord + size * size) / (2.0 * size);
        let half = fmath::asin(0.5 * chord / rho);
        let bend = (2.0 * t - 1.0) * half;
        let along = rho * fmath::sin(bend);
        let out = s.signum() * (rho * fmath::cos(bend) - (rho - size));
        let (dir, n) = ([-a / chord, h / chord], [h / chord, a / chord]);
        [
            radius + 0.5 * a + dir[0] * along + n[0] * out,
            0.5 * h + dir[1] * along + n[1] * out,
        ]
    };
    let n = 20_000;
    let sum: f64 = (0..n)
        .map(|i| {
            let [p, m, q] = [0.0, 0.5, 1.0].map(|k| at((f64::from(i) + k) / f64::from(n)));
            let f = |r: f64| 0.5 * (r * r - radius * radius);
            (f(p[0]) + 4.0 * f(m[0]) + f(q[0])) / 6.0 * (q[1] - p[1])
        })
        .sum();
    turn * sum
}

const FLAT: [Crown; 2] = [Crown::Flat; 2];

/// Two flat beads of legs 3 at a sharp corner: part of a cone of radius and height 3, so
/// `turn 3^3 / 6` = 4.5 `turn`, 9 pi / 4 = 7.068583 at 90 degrees.
#[test]
fn a_sharp_corner_of_equal_beads_is_part_of_a_cone() {
    for turn in [FRAC_PI_2, FRAC_PI_3, 2.0 * FRAC_PI_3] {
        let got = piece(&post(turn, 0.0, 20.0), [[3.0; 2]; 2], FLAT).unwrap();
        close(volume(got.body()), 4.5 * turn);
        assert!((got.angle - turn).abs() < 1e-12, "{}", got.angle);
        assert!(got.at.distance(Point3::new(0.0, 0.0, 0.0)) < 1e-9);
        assert_eq!(got.lean, None);
    }
    close(4.5 * FRAC_PI_2, 7.068_583_470_577_035);
}

/// Round an upright edge of radius 5: a triangle of 4.5 mm^2 whose centre runs at the radius
/// 6, so 13.5 pi = 42.411501 at 90 degrees. A radius of 0.001 comes out next to the sharp
/// corner, 4.5 (pi / 2) 1.001 = 7.075652.
#[test]
fn a_rounded_corner_is_the_section_turned_about_its_axis() {
    for (turn, radius) in [(FRAC_PI_2, 5.0), (FRAC_PI_3, 5.0), (FRAC_PI_2, 0.001)] {
        let p = post(turn, radius, 20.0);
        let got = piece(&p, [[3.0; 2]; 2], FLAT).unwrap();
        close(volume(got.body()), 4.5 * turn * (radius + 1.0));
        assert!((got.angle - turn).abs() < 1e-9, "{}", got.angle);
        // its wall is the post's round itself
        let wall = got.body().faces().any(|f| match f.surface() {
            Surface::Cylinder(c) => (c.radius().mm() - radius).abs() < 1e-12,
            _ => false,
        });
        assert!(wall);
    }
    close(4.5 * FRAC_PI_2 * 6.0, 13.5 * PI);
}

/// A flat, a convex and a concave crown, sharp and round a radius of 5.
#[test]
fn crowns_turn_with_the_section() {
    for radius in [0.0, 5.0] {
        let p = post(FRAC_PI_2, radius, 20.0);
        for (crown, s) in [
            (Crown::Flat, 0.0),
            (Crown::Convex(mm(0.4)), 0.4),
            (Crown::Concave(mm(0.4)), -0.4),
        ] {
            let got = piece(&p, [[3.0, 4.0]; 2], [crown; 2]).unwrap();
            close(volume(got.body()), turned(FRAC_PI_2, radius, [3.0, 4.0], s));
        }
    }
}

/// Legs of 3 at one bead and 4 at the other. Over a quarter turn the blend's toe on the plate
/// is the rational quadratic of the control points `(3, 0)`, `(3.5, 3.5)`, `(0, 4)` with the
/// middle weight `c = cos 45`, and its height the one of 3, 3.5, 4 (the blended revolve's
/// definition): the corner's body is the cone from its root over that sweep, `1/6` of the
/// integral of `height (x dy - y dx)`. With both beads it is one body of exactly the three
/// volumes, so its ends are the beads' ends.
#[test]
fn beads_of_different_legs_blend_and_join() {
    let p = post(FRAC_PI_2, 0.0, 20.0);
    let legs = [[3.0; 2], [4.0; 2]];
    let got = piece(&p, legs, FLAT).unwrap();
    let c = fmath::cos(0.5 * FRAC_PI_2);
    let at = |t: f64| -> [f64; 3] {
        let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * c, t * t];
        let w = b[0] + b[1] + b[2];
        [
            (3.0 * b[0] + 3.5 * b[1]) / w,
            (3.5 * b[1] + 4.0 * b[2]) / w,
            (3.0 * b[0] + 3.5 * b[1] + 4.0 * b[2]) / w,
        ]
    };
    let n = 200_000;
    let want: f64 = (0..n)
        .map(|i| {
            let [p, q] = [0.0, 1.0].map(|k| at((f64::from(i) + k) / f64::from(n)));
            (p[0] * q[1] - p[1] * q[0]) * 0.5 * (p[2] + q[2]) / 6.0
        })
        .sum();
    close(volume(got.body()), want);
    // between the two beads' own quarter cones
    assert!(want > 4.5 * FRAC_PI_2 && want < 64.0 / 6.0 * FRAC_PI_2);
    joined(&p, legs, FLAT, &got, (4.5 + 8.0) * 30.0 + want);
}

/// Both beads and the piece joined are one clean solid of `want` mm^3.
fn joined(p: &Post, legs: [[f64; 2]; 2], crowns: [Crown; 2], got: &CornerPiece, want: f64) {
    let mut sum = got.body().clone();
    for i in [0, 1] {
        let BeadJoint::Edge { joint, .. } = along(&p.part, p.feet[i], legs[i]) else {
            panic!()
        };
        let one = with_cx(|cx| bead(&p.part, joint, crowns[i], &BeadRun::whole(), cx).unwrap());
        sum = union(&sum, one.body());
    }
    close(volume(&sum), want);
}

/// Round a radius the two straight walls are 25 long, and a convex bead beside a flat one
/// closes too.
#[test]
fn a_rounded_corner_joins_its_beads() {
    let p = post(FRAC_PI_2, 5.0, 20.0);
    let got = piece(&p, [[3.0; 2]; 2], FLAT).unwrap();
    joined(&p, [[3.0; 2]; 2], FLAT, &got, 9.0 * 25.0 + 27.0 * FRAC_PI_2);
    let crowns = [Crown::Flat, Crown::Convex(mm(0.4))];
    let legs = [[3.0; 2], [3.0, 4.0]];
    let got = piece(&p, legs, crowns).unwrap();
    let v = volume(got.body());
    let (lo, hi) = (
        turned(FRAC_PI_2, 5.0, [3.0; 2], 0.0),
        turned(FRAC_PI_2, 5.0, [3.0, 4.0], 0.4),
    );
    assert!(lo < v && v < hi, "{lo} {v} {hi}");
    // the convex bead's section: its triangle and the circle's segment over the chord of 5
    let rho = (6.25 + 0.16) / 0.8;
    let segment = rho * rho * fmath::asin(2.5 / rho) - 2.5 * (rho - 0.4);
    let area = 4.5 + 6.0 + segment;
    joined(&p, legs, crowns, &got, area * 25.0 + v);
}

/// The sharp corner's piece is the wrap `beads` makes: the weld is the two beads and it.
#[test]
fn it_is_the_wrap_of_the_whole_weld() {
    let p = post(FRAC_PI_2, 0.0, 20.0);
    let crown = Crown::Convex(mm(0.4));
    let legs = [[3.0; 2], [4.0, 3.5]];
    let got = piece(&p, legs, [crown; 2]).unwrap();
    let both = [0, 1].map(|i| along(&p.part, p.feet[i], legs[i]));
    let weld = with_cx(|cx| beads(&[&p.part], &both, crown, &BeadRun::whole(), cx).unwrap());
    assert_eq!(weld.len(), 1);
    joined(&p, legs, [crown; 2], &got, volume(weld[0].body()));
}

/// Every refusal by name.
#[test]
fn what_is_no_such_corner_is_refused_by_name() {
    let p = post(FRAC_PI_2, 0.0, 20.0);
    let three = [3.0; 2];
    let [a, b] = [0, 1].map(|i| along(&p.part, p.feet[i], three));
    let call = |parts: &[&Brep], x: &BeadJoint, y: &BeadJoint, round| {
        with_cx(|cx| corner_between(parts, [(x, Crown::Flat), (y, Crown::Flat)], round, cx))
            .unwrap_err()
    };
    let opposite = along(&p.part, foot_at(&p.part, [-15.0, -30.0]), three);
    assert_eq!(
        call(&[&p.part], &a, &opposite, None),
        CornerError::Ends { pairs: 0 }
    );
    assert_eq!(
        call(&[&p.part], &a, &a, None),
        CornerError::Ends { pairs: 2 }
    );
    assert_eq!(call(&[], &a, &b, None), CornerError::NoPart { part: 0 });
    let face = top(&p.part);
    assert_eq!(
        call(&[&p.part], &a, &b, Some((0, face))),
        CornerError::RoundNotCylinder { face }
    );
    let gone = FaceId::from_raw(9999);
    assert_eq!(
        call(&[&p.part], &a, &b, Some((0, gone))),
        CornerError::NoFace { face: gone }
    );
    // the bead's own refusals: a wall of 2 under a leg of 3, a crown past the wall, two halves
    let low = piece(&post(FRAC_PI_2, 0.0, 2.0), [three; 2], FLAT).unwrap_err();
    assert_eq!(bead_error(low), "toe_off_face");
    for (crown, name) in [
        (Crown::Concave(mm(1.0)), "bead_cuts_face"),
        (Crown::Convex(mm(1.0)), "bead_cuts_face"),
        (Crown::Halves([mm(0.1), mm(0.2)]), "halves_along_toes"),
    ] {
        let e = piece(&p, [three; 2], [Crown::Flat, crown]).unwrap_err();
        assert_eq!(bead_error(e), name);
    }
    // an inside corner: two posts' walls that meet, seen from the void between them
    let l = [
        [0.0, 0.0],
        [-30.0, 0.0],
        [-30.0, -30.0],
        [30.0, -30.0],
        [30.0, 30.0],
        [0.0, 30.0],
    ];
    let part = union(&plate(), &prism(polygon(&l), 0.0, 20.0));
    let [x, y] = [[-15.0, 0.0], [0.0, 15.0]].map(|q| along(&part, foot_at(&part, q), three));
    assert!(matches!(
        call(&[&part], &x, &y, None),
        CornerError::Corner {
            why: CornerWhy::NotOutside,
            ..
        }
    ));
}

/// A round wall the two walls do not run on into: the post's corner with a pin through it,
/// whose radius is 5 but whose axis is the corner's own upright, so both feet end on it.
#[test]
fn a_round_that_does_not_carry_the_walls_on_is_refused() {
    let p = post(FRAC_PI_2, 0.0, 20.0);
    let pin = with_cx(|cx| {
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        scx_make::cylinder(&at, mm(5.0), mm(20.0), cx).unwrap().body
    });
    let part = union(&p.part, &pin);
    let round = part
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let [a, b] = [[-15.0, 0.0], [0.0, -15.0]].map(|q| along(&part, foot_at(&part, q), [3.0; 2]));
    let got = with_cx(|cx| {
        corner_between(
            &[&part],
            [(&a, Crown::Flat), (&b, Crown::Flat)],
            Some((0, round)),
            cx,
        )
    });
    assert!(
        matches!(
            got,
            Err(CornerError::Corner {
                why: CornerWhy::RoundApart,
                ..
            })
        ),
        "{got:?}"
    );
}

/// The post of [`post`] at 90 degrees, its second wall leaning `lean` degrees out over its bead.
fn leaning(lean: f64) -> Post {
    let shift = 20.0 * fmath::tan(lean.to_radians());
    let region = Region::new(
        polygon(&[[-30.0, 0.0], [0.0, 0.0], [shift, 20.0], [-30.0, 20.0]]),
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap();
    let side = Frame::new(Point3::new(-30.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::ZERO, mm(30.0));
    let body = with_cx(|cx| extrude(&region, &side, span, cx).unwrap().body);
    let part = union(&plate(), &body);
    let feet = [[-15.0, 0.0], [0.0, -15.0]].map(|q| foot_at(&part, q));
    Post {
        part,
        feet,
        round: None,
    }
}

/// One wall leaning 10 degrees out over its bead, or back from it. Out, the piece is cut
/// behind both walls and joins the beads to the weld `beads` makes, and tells the lean; back,
/// its section would reach behind the axis.
#[test]
fn a_leaning_wall_is_cut_or_refused() {
    let (p, legs) = (leaning(10.0), [[3.0; 2]; 2]);
    let got = piece(&p, legs, FLAT).unwrap();
    assert!((got.lean.unwrap() - 10.0).abs() < 1e-9, "{:?}", got.lean);
    let both = [0, 1].map(|i| along(&p.part, p.feet[i], legs[i]));
    let weld = with_cx(|cx| beads(&[&p.part], &both, Crown::Flat, &BeadRun::whole(), cx).unwrap());
    joined(&p, legs, FLAT, &got, volume(weld[0].body()));
    assert!(matches!(
        piece(&leaning(-10.0), legs, FLAT),
        Err(CornerError::Corner {
            why: CornerWhy::LeansAway,
            ..
        })
    ));
}

/// The piece and both beads united in each of the six orders, sharp and round a radius of 5,
/// and the piece asked for with its beads the other way round: always one clean solid of the
/// two beads and the turned triangle.
#[test]
fn it_joins_its_beads_in_every_order() {
    for (radius, long) in [(0.0, 30.0), (5.0, 25.0)] {
        let p = post(FRAC_PI_2, radius, 20.0);
        let [a, b] = [0, 1].map(|i| along(&p.part, p.feet[i], [3.0; 2]));
        let round = p.round.map(|f| (0, f));
        let made = [(&a, &b), (&b, &a)].map(|(x, y)| {
            let asked = [(x, Crown::Flat), (y, Crown::Flat)];
            with_cx(|cx| corner_between(&[&p.part], asked, round, cx).unwrap())
        });
        let own = 4.5 * FRAC_PI_2 * (radius + 1.0);
        let [one, two] = [a, b].map(|j| {
            let BeadJoint::Edge { joint, .. } = j else {
                panic!()
            };
            with_cx(|cx| {
                bead(&p.part, joint, Crown::Flat, &BeadRun::whole(), cx)
                    .unwrap()
                    .body()
                    .clone()
            })
        });
        for piece in &made {
            close(volume(piece.body()), own);
            let all = [&one, &two, piece.body()];
            for order in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let [x, y, z] = order.map(|i| all[i]);
                close(volume(&union(&union(x, y), z)), 9.0 * long + own);
            }
        }
    }
}

/// The part turned and moved off every axis: the piece is as large, and turns by the same
/// angle at the corner's new place. Equal beads at 90 degrees; a flat bead of legs 3 and a
/// convex one of 3 and 4 at 60, since a blend's turn changes from one arc to two past 90.
#[test]
fn a_turned_part_gets_the_same_piece() {
    let turn = Affine::translation(Vec3::new(4.0, -7.0, 2.5))
        * Affine::rotation(Point3::new(1.0, 2.0, -3.0), Vec3::new(0.3, -1.0, 0.8), 0.91).unwrap();
    let crowns = [Crown::Flat, Crown::Convex(mm(0.4))];
    for radius in [0.0, 5.0] {
        for (angle, legs, crowns) in [
            (FRAC_PI_2, [[3.0; 2]; 2], FLAT),
            (FRAC_PI_3, [[3.0; 2], [3.0, 4.0]], crowns),
        ] {
            let p = post(angle, radius, 20.0);
            let mut edit = p.part.edit();
            edit.transform(&turn, &Document::default()).unwrap();
            let moved = edit.finish(&Document::default()).unwrap().0;
            let plain = piece(&p, legs, crowns).unwrap();
            // the moved part keeps its edges' and faces' ids
            let [a, b] = [0, 1].map(|i| along(&p.part, p.feet[i], legs[i]));
            let asked = [(&a, crowns[0]), (&b, crowns[1])];
            let round = p.round.map(|f| (0, f));
            let got = with_cx(|cx| corner_between(&[&moved], asked, round, cx).unwrap());
            close(volume(got.body()), volume(plain.body()));
            assert!((got.angle - angle).abs() < 1e-9, "{}", got.angle);
            assert!(got.at.distance(turn.apply(plain.at)) < 1e-9);
        }
    }
}

/// The work is charged to the caller's budget: a call reports what it spent, a budget of just
/// that much makes the same piece, and one less is refused by name. A leaning wall's piece is
/// also cut, so its work has a boolean's in it.
#[test]
fn the_work_is_the_caller_s() {
    let run = |p: &Post, limit: u64| {
        let [a, b] = [0, 1].map(|i| along(&p.part, p.feet[i], [3.0; 2]));
        let asked = [(&a, Crown::Flat), (&b, Crown::Flat)];
        let mut own = PlainCx::with_budget(limit);
        let got = corner_between(
            &[&p.part],
            asked,
            p.round.map(|f| (0, f)),
            &mut own.cx(&Document::default()),
        );
        (got, own.charged())
    };
    for p in [
        post(FRAC_PI_2, 0.0, 20.0),
        post(FRAC_PI_2, 5.0, 20.0),
        leaning(10.0),
    ] {
        let (got, charged) = run(&p, u64::MAX);
        let work = got.unwrap().done.report.work;
        assert!(work > 0);
        assert_eq!(charged, work);
        assert_eq!(run(&p, work).0.unwrap().done.report.work, work);
        for limit in [work - 1, 1] {
            assert_eq!(
                run(&p, limit).0.err(),
                Some(CornerError::Exhausted { limit })
            );
        }
    }
}

#[test]
fn a_stopped_call_makes_no_piece() {
    let p = post(FRAC_PI_2, 0.0, 20.0);
    let [a, b] = [0, 1].map(|i| along(&p.part, p.feet[i], [3.0; 2]));
    let (d, settings) = (Document::default(), Settings::new());
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let got = corner_between(
        &[&p.part],
        [(&a, Crown::Flat), (&b, Crown::Flat)],
        None,
        &mut cx,
    );
    assert_eq!(got.err(), Some(CornerError::Stopped));
}

fn bead_error(e: CornerError) -> &'static str {
    let CornerError::Bead { error, .. } = e else {
        panic!("{e:?}")
    };
    match error {
        BeadError::Refused(r) => BeadError::Refused(r).name(),
        other => other.name(),
    }
}
