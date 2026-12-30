// Written for solidcorex. Apache-2.0.
//! Delete Face on rounds that meet in a corner and end on other faces: a block with its upright and
//! top edges rounded, the inside corner of a tray and of a pocket, one corner of a block, and a corner
//! under an arched top. The edges are sharp again: the body as it was, whose volume is known by hand.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_local::delete_faces;
use scx_make::{Span, block, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// How the operations prove what they build: in full, and by samples as an application asks.
const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let to = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The block from `lo` to `hi`.
fn between(proofs: Proofs, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    with_cx(proofs, |cx| block(&at, size, cx)).unwrap().body
}

/// `b` with the edges whose two ends `pick` takes rounded at `r`.
fn rounded(
    proofs: Proofs,
    what: &str,
    b: &Brep,
    r: f64,
    pick: impl Fn(Point3, Point3) -> bool,
) -> Brep {
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| pick(e.start().point(), e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty(), "{what}");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let done = with_cx(proofs, |cx| blend(b, &[ask], cx));
    done.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body
}

/// The faces of `b` that `was` has no face on the surface of: what the rounding made.
fn made(b: &Brep, was: &Brep) -> Vec<FaceId> {
    let old: Vec<FaceId> = was.faces().map(scx_brep::Face::id).collect();
    b.faces()
        .map(scx_brep::Face::id)
        .filter(|f| !old.contains(f))
        .collect()
}

fn sound(what: &str, b: &Brep) {
    let r = with_cx(Proofs::Prove, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap()
    });
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// The `gone` faces of `b` deleted: `faces` faces and the volume `want`, checked in full.
fn sharp(proofs: Proofs, what: &str, b: &Brep, gone: &[FaceId], (faces, want): (usize, f64)) {
    let back = with_cx(proofs, |cx| delete_faces(b, gone, cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    assert_eq!(back.faces().len(), faces, "{what}");
    let got = vol(&back);
    assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
    sound(what, &back);
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

/// Whether an edge from `p` to `q` has an end at `at`.
fn from(p: Point3, q: Point3, at: [f64; 3]) -> bool {
    let at = Point3::new(at[0], at[1], at[2]);
    p.distance(at) < 1e-6 || q.distance(at) < 1e-6
}

/// Issue 793: a 60 x 40 x 25 block, its upright edges rounded and then the edges round its top, as
/// large as the uprights' (a ball at each corner), smaller (a ring piece) and larger uprights.
#[test]
fn all_the_rounds_of_a_block_come_off() {
    for proofs in MODES {
        let b = between(proofs, [0.0; 3], [60.0, 40.0, 25.0]);
        for (upright, top) in [(5.0, 5.0), (5.0, 3.0), (8.0, 1.0)] {
            let what = format!("{proofs:?}, uprights {upright}, top {top}");
            let one = rounded(proofs, &what, &b, upright, |p, q| {
                near(p.x, q.x) && near(p.y, q.y)
            });
            let two = rounded(proofs, &what, &one, top, |p, q| {
                near(p.z, 25.0) && near(q.z, 25.0)
            });
            let curved: Vec<FaceId> = two
                .faces()
                .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
                .map(scx_brep::Face::id)
                .collect();
            assert!(curved.len() >= 12, "{what}: {}", curved.len());
            sharp(proofs, &what, &two, &curved, (6, 60_000.0));
        }
    }
}

/// The three rounds of one corner with the ball between them: outside, and inside a tray open on two
/// sides and a pocket.
#[test]
fn the_rounds_of_one_corner_come_off_with_their_ball() {
    for proofs in MODES {
        let b = between(proofs, [0.0; 3], [60.0, 60.0, 40.0]);
        let tray = |hi: f64| {
            let tool = between(proofs, [4.0; 3], [hi, hi, 50.0]);
            let ask = BooleanOp::Subtract;
            with_cx(proofs, |cx| boolean(&b, &tool, ask, cx))
                .unwrap()
                .body
        };
        for (what, part, at, want) in [
            ("block", b.clone(), [60.0, 0.0, 40.0], 144_000.0),
            ("tray", tray(70.0), [4.0; 3], 144_000.0 - 56.0 * 56.0 * 36.0),
            (
                "pocket",
                tray(56.0),
                [4.0; 3],
                144_000.0 - 52.0 * 52.0 * 36.0,
            ),
        ] {
            for r in [1.0, 3.0] {
                let what = format!("{proofs:?}, {what}, {r}");
                let round = rounded(proofs, &what, &part, r, |p, q| from(p, q, at));
                let gone = made(&round, &part);
                assert_eq!(gone.len(), 4, "{what}");
                sharp(proofs, &what, &round, &gone, (part.faces().len(), want));
            }
        }
    }
}

/// A corner under an arched top: 40 wide, 30 deep and 20 high at its sides, the top an arc of radius
/// 50. Its upright edge and the two edges of the top that meet it, one of them an arc.
#[test]
fn the_rounds_of_a_corner_under_an_arch_come_off() {
    for proofs in MODES {
        let (half, high, deep, r) = (20.0_f64, 20.0, 30.0, 50.0_f64);
        let mid = Point2::new(0.0, high - (r * r - half * half).sqrt());
        let [a, b, c, d] = [
            Point2::new(-half, 0.0),
            Point2::new(half, 0.0),
            Point2::new(half, high),
            Point2::new(-half, high),
        ];
        let lines = vec![
            Segment::line(a, b),
            Segment::line(b, c),
            Segment::arc(mid, c, d, Sense::Forward),
            Segment::line(d, a),
        ];
        // the profile's plane upright, its normal along -y: the part from y = -30 to 0
        let at = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let part = prism(proofs, lines, (&at, deep));
        let turn = 2.0 * fmath::asin(half / r);
        let want = deep * (2.0 * half * high + 0.5 * r * r * (turn - fmath::sin(turn)));
        assert!((vol(&part) - want).abs() < 1e-9 * want);
        for r in [1.0, 3.0] {
            let what = format!("{proofs:?}, arch, {r}");
            let round = rounded(proofs, &what, &part, r, |p, q| {
                from(p, q, [half, 0.0, high])
            });
            let gone = made(&round, &part);
            assert_eq!(gone.len(), 4, "{what}");
            sharp(proofs, &what, &round, &gone, (6, want));
        }
    }
}

/// The region inside `lines` in the plane of `at`, `long` deep along its normal.
fn prism(proofs: Proofs, lines: Vec<Segment>, (at, long): (&Frame, f64)) -> Brep {
    let region = Region::new(lines, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(long));
    with_cx(proofs, |cx| extrude(&region, at, span, cx))
        .unwrap()
        .body
}

/// `part` with its upright edges rounded by 5 and the edges round its top, at `high`, by 5 and by 3: all of
/// them off again.
fn uprights_and_top(proofs: Proofs, what: &str, part: &Brep, high: f64, want: f64) {
    assert!((vol(part) - want).abs() < 1e-9 * want, "{what}");
    for top in [5.0, 3.0] {
        let what = format!("{proofs:?}, {what}, top {top}");
        let one = rounded(proofs, &what, part, 5.0, |p, q| {
            near(p.x, q.x) && near(p.y, q.y)
        });
        let two = rounded(proofs, &what, &one, top, |p, q| {
            near(p.z, high) && near(q.z, high)
        });
        let gone = made(&two, part);
        assert_eq!(gone.len(), 12, "{what}");
        sharp(proofs, &what, &two, &gone, (part.faces().len(), want));
    }
}

/// The uprights' rounds end on a curved face: the bottom of a part 40 wide, 30 deep and 20 high at its sides
/// is an arc of radius 50.
#[test]
fn rounds_that_end_on_a_round_bottom_come_off() {
    for proofs in MODES {
        let (half, high, deep, r) = (20.0_f64, 20.0, 30.0, 50.0_f64);
        let mid = Point2::new(0.0, (r * r - half * half).sqrt());
        let [a, b, c, d] = [
            Point2::new(-half, 0.0),
            Point2::new(half, 0.0),
            Point2::new(half, high),
            Point2::new(-half, high),
        ];
        let lines = vec![
            Segment::arc(mid, a, b, Sense::Forward),
            Segment::line(b, c),
            Segment::line(c, d),
            Segment::line(d, a),
        ];
        let at = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let part = prism(proofs, lines, (&at, deep));
        let turn = 2.0 * fmath::asin(half / r);
        let want = deep * (2.0 * half * high + 0.5 * r * r * (turn - fmath::sin(turn)));
        uprights_and_top(proofs, "round bottom", &part, high, want);
    }
}

/// Walls that meet at 60 and at 120 degrees: a rhombic prism, its sides 40 long.
#[test]
fn rounds_between_leaning_walls_come_off() {
    for proofs in MODES {
        let up = 20.0 * 3.0_f64.sqrt();
        let at = [
            Point2::new(0.0, 0.0),
            Point2::new(40.0, 0.0),
            Point2::new(60.0, up),
            Point2::new(20.0, up),
        ];
        let lines = (0..4).map(|i| Segment::line(at[i], at[(i + 1) % 4]));
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let part = prism(proofs, lines.collect(), (&frame, 25.0));
        uprights_and_top(proofs, "rhombus", &part, 25.0, 1000.0 * up);
    }
}

/// A pocket's upright rounds end on the part's top, which loses the piece between each arc and the pocket's
/// sharp corner. A hole 2 across and 5 deep in one of these pieces goes with it, or the delete is refused:
/// no loop is left outside the top's outline.
#[test]
fn a_hole_in_the_piece_a_rounds_end_takes_is_not_left_in_the_air() {
    for proofs in MODES {
        let cut = |a: &Brep, tool: &Brep| {
            with_cx(proofs, |cx| boolean(a, tool, BooleanOp::Subtract, cx))
                .unwrap()
                .body
        };
        let block = between(proofs, [0.0; 3], [60.0, 60.0, 40.0]);
        let part = cut(&block, &between(proofs, [4.0; 3], [56.0, 56.0, 50.0]));
        let what = format!("{proofs:?}");
        let inside = |p: Point3| p.x > 3.0 && p.x < 57.0 && p.y > 3.0 && p.y < 57.0;
        let one = rounded(proofs, &what, &part, 20.0, |p, q| {
            inside(p) && near(p.x, q.x) && near(p.y, q.y)
        });
        let two = rounded(proofs, &what, &one, 3.0, |p, q| {
            inside(p) && near(p.z, 4.0) && near(q.z, 4.0)
        });
        let gone = made(&two, &part);
        assert_eq!(gone.len(), 12, "{what}");
        let want = 144_000.0 - 52.0 * 52.0 * 36.0;
        sharp(proofs, &what, &two, &gone, (part.faces().len(), want));
        let at = Frame::new(Point3::new(7.0, 7.0, 35.0), Vec3::Z, Vec3::X).unwrap();
        let drill = with_cx(proofs, |cx| scx_make::cylinder(&at, mm(1.0), mm(20.0), cx))
            .unwrap()
            .body;
        let holed = cut(&two, &drill);
        assert_eq!(holed.faces().len(), two.faces().len() + 2, "{what}");
        if let Ok(back) = with_cx(proofs, |cx| delete_faces(&holed, &gone, cx)) {
            assert_eq!(back.body.faces().len(), part.faces().len(), "{what}");
            let got = vol(&back.body);
            assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
            sound(&what, &back.body);
        }
    }
}
