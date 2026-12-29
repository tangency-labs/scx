// Written for solidcorex. Apache-2.0.
//! Shells SolidCraft reported (12-07): rows PF1699, PF1700 and PF1701.
//!
//! - PF1701: a shell is a one-operand call, so no origin in its changes names an operand.
//!   A plate with a hole, the hole open, shelled by -2.5 (and +2.5): the shell's Boolean of
//!   the body and its offset passed the offset's faces through as `Operand(1, ..)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, Origin};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (s, mut sc, st) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &s, &mut sc, &st, &NoTrace))
}

fn poly(c: &[Point2]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| Segment::line(c[i], c[(i + 1) % c.len()]))
        .collect()
}

fn extrude(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    z0: f64,
    h: f64,
) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let doc = Document::default();
    let r = Region::new(outer, holes, doc.resolution()).unwrap();
    let at = Frame::new(Point3::new(0.0, 0.0, z0), Vec3::Z, Vec3::X).unwrap();
    scx_make::extrude(
        &r,
        &at,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
}

/// Every origin in `changes` that names an operand, and every coincidence (an operand's
/// entity lying on the body's).
fn operands(changes: &Changes) -> Vec<String> {
    let names = |o: &Origin| matches!(o, Origin::Operand(..));
    let mut out = Vec::new();
    for (f, os) in &changes.faces.created {
        out.extend(
            os.iter()
                .filter(|o| names(o))
                .map(|o| format!("face {f:?}: {o:?}")),
        );
    }
    for (e, os) in &changes.edges.created {
        out.extend(
            os.iter()
                .filter(|o| names(o))
                .map(|o| format!("edge {e:?}: {o:?}")),
        );
    }
    for (v, os) in &changes.vertices.created {
        out.extend(
            os.iter()
                .filter(|o| names(o))
                .map(|o| format!("vertex {v:?}: {o:?}")),
        );
    }
    let (faces, edges, vertices) = (&changes.faces, &changes.edges, &changes.vertices);
    let taken = (faces.merged.iter().flat_map(|m| &m.taken))
        .chain(edges.merged.iter().flat_map(|m| &m.taken))
        .chain(vertices.merged.iter().flat_map(|m| &m.taken));
    out.extend(taken.filter(|o| names(o)).map(|o| format!("taken: {o:?}")));
    out.extend(changes.faces.coincident.iter().map(|c| format!("{c:?}")));
    out.extend(changes.edges.coincident.iter().map(|c| format!("{c:?}")));
    out.extend(changes.vertices.coincident.iter().map(|c| format!("{c:?}")));
    out
}

fn plate_with_hole() -> (Brep, scx_brep::FaceId) {
    let m = extrude(
        poly(&[q(0.0, 0.0), q(40.0, 0.0), q(40.0, 30.0), q(0.0, 30.0)]),
        vec![vec![Segment::circle(q(20.0, 15.0), 5.0, Sense::Reversed)]],
        0.0,
        12.5,
    );
    let hole = m.faces.walls[1][0];
    (m.body, hole)
}

/// PF1701: the plate shelled inward with its hole open names no operand; the cavity's
/// faces are offsets of the body's faces.
#[test]
fn pf1701_inward_shell_names_no_operand() {
    let (body, hole) = plate_with_hole();
    let done = with_cx(|cx| shell(&body, &[hole], mm(-2.5), Join::Extend, cx)).unwrap();
    assert_eq!(operands(&done.changes), Vec::<String>::new());
    let offsets = done
        .changes
        .faces
        .created
        .iter()
        .filter(|(_, os)| os.iter().any(|o| matches!(o, Origin::Offset(_))))
        .count();
    assert!(offsets > 0, "{:?}", done.changes.faces.created);
}

/// PF1701: outward as well.
#[test]
fn pf1701_outward_shell_names_no_operand() {
    let (body, hole) = plate_with_hole();
    let done = with_cx(|cx| shell(&body, &[hole], mm(2.5), Join::Extend, cx)).unwrap();
    assert_eq!(operands(&done.changes), Vec::<String>::new());
}

/// The closed prism of the report: a triangle-like section with an arc top (inradius about
/// 4.45), 30 deep.
fn prism() -> Brep {
    let yc = 10.0 - (400.0f64 - 1.0).sqrt();
    let outer = vec![
        Segment::line(q(-10.0, 0.0), q(10.0, 0.0)),
        Segment::line(q(10.0, 0.0), q(1.0, 10.0)),
        Segment::arc(q(0.0, yc), q(1.0, 10.0), q(-1.0, 10.0), Sense::Forward),
        Segment::line(q(-1.0, 10.0), q(-10.0, 0.0)),
    ];
    extrude(outer, vec![], 0.0, 30.0).body
}

/// PF1699: shelled closed by -5, past its room, the prism is refused, not handed back
/// unhollowed, named by the room test as the pin names it (`WallLeavesNoRoom`, row PF4924):
/// a closed shell's witness had to be more than the wall and half a zone in, and the deepest
/// point inside is the section's incentre, its inradius from the base and both sides
/// `10 x + 9 y = 100`: `100 / (9 + sqrt(181))`, 4.4537 (the arc, radius 20, stands farther).
/// The pin's search reaches 4.451516 at -5 and -4.5 alike.
#[test]
fn pf1699_closed_prism_past_its_room_refuses() {
    let body = prism();
    let zone = Document::default().resolution().zone().mm();
    let inradius = 100.0 / (9.0 + 181.0_f64.sqrt());
    for t in [-5.0, -4.5] {
        let r = with_cx(|cx| shell(&body, &[], mm(t), Join::Extend, cx));
        let Err(scx_offset::OffsetError::NoRoom {
            wall,
            needs,
            deepest: Some(deepest),
        }) = r
        else {
            panic!("t {t}: {:?}", r.map(|d| d.changes));
        };
        assert_eq!(wall.mm(), -t);
        assert!(
            (needs.mm() - (-t + 0.5 * zone)).abs() <= 1e-12,
            "t {t}: {needs:?}"
        );
        let deepest = deepest.mm();
        assert!(
            deepest <= inradius + 1e-9 && deepest > inradius - 1e-2,
            "t {t}: {deepest} vs {inradius}"
        );
    }
}

/// The block of the report: 100 x 100 x 50 with two r 10 bosses 20 high on its top, their
/// axes 18 apart, so that they overlap and meet in two concave creases.
fn bosses() -> Brep {
    let square = poly(&[
        q(-50.0, -50.0),
        q(50.0, -50.0),
        q(50.0, 50.0),
        q(-50.0, 50.0),
    ]);
    let block = extrude(square, vec![], 0.0, 50.0).body;
    let boss = |y: f64| {
        extrude(
            vec![Segment::circle(q(20.0, y), 10.0, Sense::Forward)],
            vec![],
            50.0,
            20.0,
        )
        .body
    };
    let union = |a: &Brep, b: &Brep| {
        with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    union(&union(&block, &boss(9.0)), &boss(-9.0))
}

/// PF1700: shelled closed by -2, the two bosses' walls move to r 8 with axes 18 apart, so
/// they part: the sharp wall has no face across the creases, and the two r 8 cavities with a
/// fin between them (thicker than the wall) are not the shell. The refusal names the
/// parting bosses as the pin's does (`BossInsetsPart`, PF4420): a wall under
/// (10 + 10 - 18) / 2 = 1 keeps the insets crossing.
#[test]
fn pf1700_bosses_whose_walls_part_refuse() {
    let body = bosses();
    let r = with_cx(|cx| shell(&body, &[], mm(-2.0), Join::Extend, cx));
    match r {
        Err(scx_offset::OffsetError::BossInsetsPart { below, .. }) => {
            assert!((below.mm() - 1.0).abs() < 1e-9, "{below:?}");
        }
        r => panic!("{:?}", r.map(|d| d.body.faces().len())),
    }
}
