// Written for solidcorex. Apache-2.0.
//! Blend overflow against closed forms (row `BL16`'s truth). A block 3 high with its top
//! front edge rounded at 4: the round is wider than the front face, so it rolls the front
//! face away and meets the bottom where its circle about `(y, z) = (4, -1)` crosses `z = 0`,
//! at `y = 4 - sqrt(15)`. The section loses `A = 12 - (4π - sqrt(15)/2 - 8 asin(1/4))` (the
//! front strip less the circle's part over `z` in `[0, 3]`), and the faces' areas follow:
//! top `6·10`, back `3·10`, bottom `(6 + sqrt(15))·10`, each end `30 - A`, the cylinder
//! `4·acos(1/4)·10` (its arc from the top foot to the crossing). A concave step whose wall
//! is lower than the round runs the top on to the round, gaining
//! `8 - 8π/3 + 2 sqrt(3)` of section. Each result passes the check as a solid and its
//! contract. A round too wide for both its faces is refused by name. A rail leaving partway
//! runs on and is trimmed at the crease (row `BL36c`): a narrowing cap's round and a pocket's
//! rim chamfer and round, mitred at its corners, against their closed forms; a concave one
//! is refused by name. A wall written as NURBS planes is trimmed the same (row `BL16n`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeOverflow, InsertError, Size, TurnChoice, blend,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn cuboid(hi: [f64; 3]) -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, hi.map(mm), &Document::default())
        .unwrap()
        .body
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn run(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

/// [`run`] rolling past a face's far edge (row `PF3892`, [`EdgeOverflow::RollPast`]): the
/// round built on the face continued and trimmed at its crease, as before the pin's #30567.
fn run_rolling_past(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    blend_with(body, &asks, &opts, &mut cx)
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, acc(), &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn surface_area(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    area(b, acc(), &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

#[test]
fn rolling_past_a_round_wider_than_the_front_face_rolls_onto_the_bottom() {
    let body = cuboid([10.0, 10.0, 3.0]);
    let e = edge_at(&body, p(5.0, 0.0, 3.0));
    let got = run_rolling_past(&body, e, 4.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let s15 = 15.0_f64.sqrt();
    let lost = 12.0 - (4.0 * PI - 0.5 * s15 - 8.0 * fmath::asin(0.25));
    close(vol(out), 300.0 - 10.0 * lost);
    let faces = [
        60.0,
        30.0,
        (6.0 + s15) * 10.0,
        30.0 - lost,
        30.0 - lost,
        4.0 * fmath::acos(0.25) * 10.0,
    ];
    close(surface_area(out), faces.iter().sum());
    // the front face is gone: top, back, bottom, two ends and the round
    assert_eq!(out.faces().len(), 6);
    assert_eq!(got.made.len(), 1);
    let m = &got.made[0];
    assert_eq!((m.edge(), m.chain(), m.ask()), (e, 0, 0));
    assert!(matches!(
        out.face(m.face()).unwrap().surface(),
        Surface::Cylinder(_)
    ));
    // the definition kept: the round's cylinder, radius 4 about (y, z) = (4, -1)
    let Some(scx_surface::blend::ExactRound::Cylinder(c)) = m.blend().exact() else {
        panic!("{:?}", m.blend().exact());
    };
    close(c.radius().mm(), 4.0);
    let o = c.frame().origin();
    close(o.y, 4.0);
    close(o.z, -1.0);
    // the crossing on the bottom is a vertex at y = 4 - sqrt(15)
    let at = |q: Point3| out.vertices().any(|v| (v.point() - q).length() < 1e-9);
    assert!(at(p(0.0, 4.0 - s15, 0.0)) && at(p(10.0, 4.0 - s15, 0.0)));
    assert!(at(p(0.0, 4.0, 3.0)) && at(p(10.0, 4.0, 3.0)));
}

#[test]
fn a_concave_round_taller_than_its_wall_rolls_on_the_wall_s_sharp_rim() {
    // a step along z: the floor y = 0 for x in [0, 10], the wall x = 0 up to y = 2, the top
    // y = 2 back to x = -5; the inside edge at (0, 0) rounded at 4. The ball is off the wall
    // and rolls on its sharp rim (0, 2) (row LP1-NG2, the pin's edge support): its centre
    // stays 4 above the floor and is 4 from the rim, at (sqrt(12), 4). The section gains the
    // triangle (0, 0), (sqrt(12), 0), (0, 2) less the ball's segment over the chord from its
    // foot to the rim (length 4, a sixth of a turn)
    let body = prism(
        &[
            [-5.0, -5.0],
            [10.0, -5.0],
            [10.0, 0.0],
            [0.0, 0.0],
            [0.0, 2.0],
            [-5.0, 2.0],
        ],
        4.0,
    );
    let e = edge_at(&body, p(0.0, 0.0, 2.0));
    let got = run(&body, e, 4.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let s3 = 3.0_f64.sqrt();
    let gained = 2.0 * s3 - 8.0 * (PI / 3.0 - s3 / 2.0);
    close(vol(out), 85.0 * 4.0 + 4.0 * gained);
    // six sides and two caps; the wall is rolled away and the round takes its place
    assert_eq!(out.faces().len(), 8);
    // the round runs from its foot on the floor to the rim, which stays
    let at = |q: Point3| out.vertices().any(|v| (v.point() - q).length() < 1e-9);
    assert!(at(p(2.0 * s3, 0.0, 0.0)) && at(p(2.0 * s3, 0.0, 4.0)));
    assert!(at(p(0.0, 2.0, 0.0)) && at(p(0.0, 2.0, 4.0)));
}

/// `body` with every line edge written as a NURBS line of degree 1 over an interval that is
/// not its length, as an import writes a straight edge (the pin's recorded bodies).
fn straight_nurbs(body: &Brep) -> Brep {
    use scx_curve::Curve;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let doc = Document::default();
    let mut draft = body.edit();
    for g in body.edges() {
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = g.shape()
        else {
            continue;
        };
        let ends = [g.start().point(), g.end().point()].map(|p| [p.x, p.y, p.z]);
        let knots = KnotVector::new(1, vec![12.9, 12.9, 38.7, 38.7]).unwrap();
        let line = NurbsCurve::new(knots, ends.to_vec(), None).unwrap();
        draft.edge_mut(g.id()).unwrap().shape = EdgeShape::Curve {
            interval: line.domain(),
            curve: Curve::Nurbs(Arc::new(line)),
        };
    }
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// The step of [`a_concave_round_taller_than_its_wall_rolls_on_the_wall_s_sharp_rim`] with
/// its straight edges degree-1 NURBS curves rolls on the rim alike: the pin's
/// `edge_is_curved` takes a straight edge of any kind for the sharp far edge (it samples
/// the curve against its chord); here its control points prove it straight
/// (`flat::line_of`), so the roll and its volume are the line edges'.
#[test]
fn a_round_taller_than_its_wall_rolls_on_the_rim_with_its_straight_edges_as_nurbs() {
    let body = straight_nurbs(&prism(
        &[
            [-5.0, -5.0],
            [10.0, -5.0],
            [10.0, 0.0],
            [0.0, 0.0],
            [0.0, 2.0],
            [-5.0, 2.0],
        ],
        4.0,
    ));
    assert!(body.edges().all(|g| !matches!(
        g.shape(),
        EdgeShape::Curve {
            curve: scx_curve::Curve::Line(_),
            ..
        }
    )));
    let e = edge_at(&body, p(0.0, 0.0, 2.0));
    let got = run(&body, e, 4.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let s3 = 3.0_f64.sqrt();
    let gained = 2.0 * s3 - 8.0 * (PI / 3.0 - s3 / 2.0);
    close(vol(out), 85.0 * 4.0 + 4.0 * gained);
    assert_eq!(out.faces().len(), 8);
    let at = |q: Point3| out.vertices().any(|v| (v.point() - q).length() < 1e-9);
    assert!(at(p(2.0 * s3, 0.0, 0.0)) && at(p(2.0 * s3, 0.0, 4.0)));
    assert!(at(p(0.0, 2.0, 0.0)) && at(p(0.0, 2.0, 4.0)));
}

#[test]
fn a_round_too_wide_for_both_its_faces_runs_off_their_cliffs() {
    // a 12 mm round on a 10 mm block runs off both faces it rolls on, across their cliffs
    // (row BL16-rest, the pin's cliff overflow): the section is the square less what lies
    // outside the circle of radius 12 about (12, 12), which crosses the far faces at
    // 12 - sqrt(140); the square keeps the integral of sqrt(144 - u^2) - 2 over u in
    // [-sqrt(140), -2] of its 100, times the 10 of the edge
    let body = cuboid([10.0; 3]);
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let got = run(&body, e, 12.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let f = |u: f64| 0.5 * (u * (144.0 - u * u).sqrt() + 144.0 * fmath::asin(u / 12.0));
    let (a, b) = (-(140.0_f64.sqrt()), -2.0);
    let kept = f(b) - f(a) - 2.0 * (b - a);
    close(vol(out), 1000.0 - (100.0 - kept) * 10.0);
}

#[test]
fn a_rail_leaving_partway_is_trimmed_at_the_crease() {
    // the cap of a prism narrowing from 4 to 1, y <= 4 - 0.3 x: the round's rail y = 2 on
    // the cap leaves across the slant at x = 20/3, and the round runs on through it (row
    // BL36c). Its section, the square [0, 2] less the ball about (y, z) = (2, 3), has
    // h(y) = 2 - sqrt(4 - (2 - y)^2) above y; past x = 20/3 only y <= w = 4 - 0.3 x of it is
    // in the material, so the round takes `(20/3)(4 - pi) + (1/0.3) int_1^2 A(w) dw`, with
    // `int_1^2 A = int_0^1 h + int_1^2 h (2 - y) = 1/3 - 2 pi/3 + 3 sqrt(3)/2`.
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 1.0], [0.0, 4.0]], 5.0);
    let e = edge_at(&body, p(5.0, 0.0, 5.0));
    let got = run(&body, e, 2.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let s3 = 3.0_f64.sqrt();
    let tail = 1.0 / 3.0 - 2.0 * PI / 3.0 + 1.5 * s3;
    let lost = 20.0 / 3.0 * (4.0 - PI) + tail / 0.3;
    close(vol(out), 125.0 - lost);
    assert!(!got.made.is_empty());
    for m in &got.made {
        assert_eq!((m.edge(), m.chain(), m.ask()), (e, 0, 0));
        let Surface::Cylinder(c) = out.face(m.face()).unwrap().surface() else {
            panic!("{:?}", out.face(m.face()).unwrap().surface());
        };
        close(c.radius().mm(), 2.0);
    }
}

#[test]
fn rolling_past_a_round_wider_than_its_wall_is_trimmed_at_the_crease() {
    // an L in (x, y), 10 long in z: a wall 1 thick and 5 high on a base 4 wide and 2 high.
    // The wall's outer top edge rounded at 2 is off the wall's 1 mm top (row BL36d): its
    // section, the square [0, 2] x [3, 5] less the ball about (2, 3), is kept where it lies
    // in the wall, x <= 1, so the round takes `int_1^2 (2 - sqrt(4 - u^2)) du`
    // `= 2 - 2 pi/3 + sqrt(3)/2` per length (the pin's crease trim, as its 2845 stepped wall)
    let body = prism(
        &[
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 2.0],
            [1.0, 2.0],
            [1.0, 5.0],
            [0.0, 5.0],
        ],
        10.0,
    );
    let e = edge_at(&body, p(0.0, 5.0, 5.0));
    let got = run_rolling_past(&body, e, 2.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let lost = 10.0 * (2.0 - 2.0 * PI / 3.0 + 3.0_f64.sqrt() / 2.0);
    close(vol(out), 110.0 - lost);
    for m in &got.made {
        let Surface::Cylinder(c) = out.face(m.face()).unwrap().surface() else {
            panic!("{:?}", out.face(m.face()).unwrap().surface());
        };
        close(c.radius().mm(), 2.0);
    }
}

/// `body` with the plane faces through `q` written as the degree-1 NURBS surfaces of their
/// planes over a wide uv box (as a loft writes its flat walls), their pcurves fitted.
fn written_as_nurbs(body: &Brep, q: Point3) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    let over = Extent2d::from_bounds(-50.0, -50.0, 50.0, 50.0).unwrap();
    for f in body.faces() {
        let Surface::Plane(plane) = f.surface() else {
            continue;
        };
        if (q - plane.frame().origin()).dot(*plane.frame().z()).abs() > 1e-9 {
            continue;
        }
        let nurbs = Surface::Nurbs(Arc::new(plane.to_nurbs(&over).unwrap()));
        draft.edit_face(f.id(), |r| r.surface = nurbs).unwrap();
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

#[test]
fn a_round_wider_than_a_wall_written_as_nurbs_is_trimmed_at_the_crease() {
    // the L wall above with the edge's two faces NURBS surfaces that are planes (row BL16n,
    // the corpus's 1080 lofted basins): each is proved its plane and put on it, and the
    // round rolled past takes the same `2 - 2 pi/3 + sqrt(3)/2` per length; kept, the default,
    // it takes what `a_round_wider_than_its_wall_keeps_the_wall_top_s_inner_edge` takes on
    // stored planes (row PF7782)
    let body = written_as_nurbs(
        &prism(
            &[
                [0.0, 0.0],
                [4.0, 0.0],
                [4.0, 2.0],
                [1.0, 2.0],
                [1.0, 5.0],
                [0.0, 5.0],
            ],
            10.0,
        ),
        p(0.0, 5.0, 5.0),
    );
    let nurbs = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count();
    assert_eq!(nurbs, 2);
    let e = edge_at(&body, p(0.0, 5.0, 5.0));
    let kept = run(&body, e, 2.0).unwrap().done.body;
    sound(&kept);
    close(
        vol(&kept),
        110.0 - 10.0 * (1.5 * 3.0_f64.sqrt() - 2.0 * PI / 3.0),
    );
    let got = run_rolling_past(&body, e, 2.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let lost = 10.0 * (2.0 - 2.0 * PI / 3.0 + 3.0_f64.sqrt() / 2.0);
    close(vol(out), 110.0 - lost);
    for m in &got.made {
        let Surface::Cylinder(c) = out.face(m.face()).unwrap().surface() else {
            panic!("{:?}", out.face(m.face()).unwrap().surface());
        };
        close(c.radius().mm(), 2.0);
    }
}

#[test]
fn two_rounds_on_a_narrow_flat_round_the_corner_as_one() {
    // a 10 x 10 x 5 block whose vertical edge at (10, 10) is broken by a 1e-4 flat at 45
    // degrees: both edges of the flat rounded at 1 are off it, and truth is one quarter
    // cylinder about (9, 9) across both, the corner rounded at 1 with the flat taken (row
    // PF3962, ruled by the owner 12-14): the block less the corner's 5 (1 - pi/4), whatever
    // the flat's width, as the sliver between it and the corner lies in what the round takes
    let body = prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 9.9999],
            [9.9999, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![
            edge_at(&body, p(10.0, 9.9999, 2.5)),
            edge_at(&body, p(9.9999, 10.0, 2.5)),
        ],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let got = blend(&body, &asks, &mut cx).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out), 500.0 - 5.0 * (1.0 - PI / 4.0));
    let [m] = got.made.as_slice() else {
        panic!("{:?}", got.made);
    };
    let Surface::Cylinder(c) = out.face(m.face()).unwrap().surface() else {
        panic!("{:?}", out.face(m.face()).unwrap().surface());
    };
    close(c.radius().mm(), 1.0);
    let axis = c.frame().origin();
    close(axis.x, 9.0);
    close(axis.y, 9.0);
    assert!(got.done.report.warnings.iter().any(|w| matches!(
        w.kind,
        scx_brep::op::WarningKind::FeatureRemoved {
            how: scx_brep::op::Removal::Rounded
        }
    )));
    assert!(
        out.removed()
            .iter()
            .any(|r| r.how == scx_brep::op::Removal::Rounded)
    );
}

#[test]
fn a_concave_rail_leaving_partway_is_kept_within_the_plate_s_slanting_side() {
    // the same narrowing floor, 2 high, against a wall 5 high along y = 0: the inside edge
    // rounded at 2 and at 2.9 adds the full round, cut by the floor's slanting side carried
    // on up (row PF10771; the pin refuses it, naming the largest whose rail stays on the
    // floor, row PF6362). Truth: the round's section r^2 (1 - pi / 4) all along the 10, less
    // what hangs over the slanting side, the integral of (r - sqrt(r^2 - u^2)) (c - u) 10 / 3
    // over u from 0 to c = r - 1
    let doc = Document::default();
    let floor = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 1.0], [0.0, 4.0]], 2.0);
    let frame = Frame::new(
        p(0.0, -1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wall = made::block(&frame, [10.0, 1.0, 5.0].map(mm), &doc)
        .unwrap()
        .body;
    for proofs in [scx_brep::op::Proofs::Prove, scx_brep::op::Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = scx_boolean::boolean(&floor, &wall, scx_boolean::BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let e = edge_at(&body, p(5.0, 0.0, 2.0));
        for r in [2.0, 2.9] {
            let asks = [BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let out =
                blend(&body, &asks, &mut cx).unwrap_or_else(|x| panic!("{proofs:?} {r}: {x:?}"));
            let c = r - 1.0;
            let s = (r * r - c * c).sqrt();
            let under =
                c * (c * s + r * r * fmath::asin(c / r)) / 2.0 - (r * r * r - s * s * s) / 3.0;
            let over = (r * c * c / 2.0 - under) * 10.0 / 3.0;
            let want = 100.0 + 10.0 * r * r * (1.0 - PI / 4.0) - over;
            let got = vol(&out.done.body);
            assert!(
                (got - want).abs() < 1e-6,
                "{proofs:?} {r}: {got} for {want}"
            );
        }
    }
}

#[test]
fn a_round_ending_at_a_shallow_crease_ends_on_the_plane_through_it() {
    // a block 8 deep whose bottom runs flat to x = 0.8 and then rises at 3 degrees, its top
    // drafted the other way, z = 10 - (x - 0.8) tan 3 (the corpus's 15437 crease case with y
    // and z swapped). The round R2.6 on the top's edge with the rising bottom ends at the
    // crease vertex (0.8, 0, 10), whose third face, the flat bottom, lies 3 degrees off the
    // round's own face: the top's rail crosses its plane about 50 past the vertex, off the
    // flat bottom's edges. The round ends instead on the plane through the vertex that holds
    // the crease and is otherwise square to the edge, where the rising bottom's rail reaches
    // its face's end on the crease: the vertex is smooth to the pin's tangency, and the cap
    // holds the crease (the pin's `end_cap`). Truth is the corpus case's closed form: the
    // block 467.508936903, less the corner's spandrel between that plane and the far end
    // face, 7.560028058.
    let doc = Document::default();
    let t = fmath::tan(3.0_f64.to_radians());
    let block = prism(
        &[
            [0.0, 0.0],
            [0.8, 0.0],
            [6.0, 5.2 * t],
            [6.0, 8.0],
            [0.0, 8.0],
        ],
        12.0,
    );
    let n = Vec3::new(t, 0.0, 1.0);
    let frame = Frame::new(p(-1.0, -1.0, 10.0 + 1.8 * t), n, Vec3::new(1.0, 0.0, -t)).unwrap();
    let cut = made::block(&frame, [9.0, 12.0, 5.0].map(mm), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&block, &cut, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    close(vol(&body), 467.508_936_903);
    let e = edge_at(&body, p(3.4, 2.6 * t, 10.0 - 2.6 * t));
    let got = run(&body, e, 2.6).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out), 467.508_936_903 - 7.560_028_058);
    // the crease vertex stays, the round's cap through it
    assert!(
        out.vertices()
            .any(|v| (v.point() - p(0.8, 0.0, 10.0)).length() < 1e-9)
    );
}

/// A plate 60 x 40 x 10 with a pocket 30 x 20 x 5 in the middle of its top, and the four
/// rim edges of the pocket.
fn pocketed() -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let plate = cuboid([60.0, 40.0, 10.0]);
    let frame = Frame::new(
        p(15.0, 10.0, 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let pocket = made::block(&frame, [30.0, 20.0, 6.0].map(mm), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&plate, &pocket, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rims = [
        p(30.0, 10.0, 10.0),
        p(45.0, 20.0, 10.0),
        p(30.0, 30.0, 10.0),
        p(15.0, 20.0, 10.0),
    ]
    .map(|q| edge_at(&body, q))
    .to_vec();
    (body, rims)
}

fn rims(size: &Size, section: Section, turn: TurnChoice) -> (Blended, f64) {
    let (body, edges) = pocketed();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges,
        size: size.clone(),
        section,
    }];
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let got = blend_with(&body, &asks, &opts, &mut cx).unwrap();
    sound(&got.done.body);
    let v = vol(&got.done.body);
    (got, v)
}

#[test]
fn a_pocket_rim_chamfer_runs_on_and_mitres_at_the_corners() {
    // each rim edge (100 mm in all) loses its triangle, d^2 / 2 across; at each of the four
    // corners the chamfers run on past the edges' ends and meet in a mitre, max(s, t) + u < d
    // in the quadrant beyond both, d^3 / 3 more
    let d = 4.9;
    let (got, v) = rims(
        &Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
        TurnChoice::default(),
    );
    close(v, 21000.0 - (50.0 * d * d + 4.0 / 3.0 * d * d * d));
    assert!(got.made.len() >= 4);
}

/// The mitre asked: the rounds run on past the corners and meet on the bisector planes. The
/// default (`Auto`) sweeps each corner instead (the convex rounds about the concave corner
/// edge, row `PF505`), as the pin's `Turn::Auto` does: the pin builds 20637.361185887861 there
/// and 20632.094254428743 mitred (row `PF2594`, measured on the pin; before it, scx's default
/// kept the mitre only by a leave read 10 past the vertex, beyond both turns' reach).
#[test]
fn a_pocket_rim_round_runs_on_and_mitres_at_the_corners() {
    // the same with a round of 4: (1 - pi/4) r^2 across the edges, and at each corner
    // int 2w over the section, r^3 (5/3 - pi/2)
    let r = 4.0;
    let (_, auto) = rims(&Size::Radius(mm(r)), Section::Circle, TurnChoice::Auto);
    close(auto, 20_637.361_185_887_861);
    let (got, v) = rims(&Size::Radius(mm(r)), Section::Circle, TurnChoice::Mitre);
    close(
        v,
        21000.0 - (100.0 * (1.0 - PI / 4.0) * r * r + 4.0 * r * r * r * (5.0 / 3.0 - PI / 2.0)),
    );
    assert!(got.made.len() >= 4);
    for m in &got.made {
        assert!(matches!(
            got.done.body.face(m.face()).unwrap().surface(),
            Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-12
        ));
    }
}

/// The closed circle edge at height `z` of radius `rho` about the z axis through `(cx, cy)`.
fn rim_at(body: &Brep, cx: f64, cy: f64, z: f64, rho: f64) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => {
                let o = c.frame().origin();
                (o.x - cx).abs() < 1e-9
                    && (o.y - cy).abs() < 1e-9
                    && (o.z - z).abs() < 1e-9
                    && (c.radius().mm() - rho).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// Row `BL36`: a disc R13 x 2 with its top rim rounded r2.5. The ball's circle in
/// `(rho, z)` is about `(10.5, -0.5)`, tangent to the top and to the wall continued below
/// the bottom, so the round takes the whole wall and meets the bottom at
/// `rho = 10.5 + sqrt(6)`. With `z + 1/2 = 2.5 sin t`, `rho = 10.5 + 2.5 cos t` for `t` from
/// `asin(1/5)` to `π/2`, the material taken is `π ∫ (169 - rho²) dz`, whose integrand is
/// `146.875 c - 131.25 c² - 15.625 c³` in `c = cos t`.
#[test]
fn rolling_past_a_disc_rim_round_past_its_wall_rolls_onto_the_bottom() {
    let body = made::cylinder(&Frame::WORLD, mm(13.0), mm(2.0), &Document::default())
        .unwrap()
        .body;
    let e = rim_at(&body, 0.0, 0.0, 2.0, 13.0);
    let got = run_rolling_past(&body, e, 2.5).unwrap();
    let out = &got.done.body;
    sound(out);
    let anti = |t: f64| {
        let (s, c) = (fmath::sin(t), fmath::cos(t));
        146.875 * s - 131.25 * (t / 2.0 + s * c / 2.0) - 15.625 * (s - s * s * s / 3.0)
    };
    let taken = PI * (anti(PI / 2.0) - anti(fmath::asin(0.2)));
    close(vol(out), PI * 338.0 - taken);
    // the wall is used up: the top, the round and the bottom
    assert_eq!(out.faces().len(), 3);
    let m = &got.made[0];
    let Some(scx_surface::blend::ExactRound::Torus(t)) = m.blend().exact() else {
        panic!("{:?}", m.blend().exact());
    };
    close(t.major().mm(), 10.5);
    close(t.minor().mm(), 2.5);
    // the bottom is a disc of radius 10.5 + sqrt(6)
    let bottom = rim_at(out, 0.0, 0.0, 0.0, 10.5 + 6.0_f64.sqrt());
    assert!(out.edge(bottom).is_some());
}

/// Row `BL36`: a plate 40 x 40 x 10 with a through hole R5 at `(20, 20)`, its top rim
/// rounded r12. The ball's circle is about `(rho, z) = (17, -2)`, so the round takes the whole
/// wall and trims the bottom's hole back to `rho = 17 - sqrt(140)`. With `u = z + 2`, the
/// material taken is `π ∫_2^12 ((17 - sqrt(144 - u²))² - 25) du`
/// `= π (4080 - 1720/3 - 34 S)`, `S = ∫_2^12 sqrt(144 - u²) du = 36π - sqrt(140) - 72 asin(1/6)`.
#[test]
fn rolling_past_a_hole_rim_round_past_the_plate_trims_the_bottom() {
    let doc = Document::default();
    let hole = made::Hole {
        centre: [20.0, 20.0],
        radius: 5.0,
    };
    let body = made::plate(&Frame::WORLD, [40.0, 40.0], mm(10.0), &[hole], &doc)
        .unwrap()
        .body;
    let e = rim_at(&body, 20.0, 20.0, 10.0, 5.0);
    let got = run_rolling_past(&body, e, 12.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let s140 = 140.0_f64.sqrt();
    let big_s = 36.0 * PI - s140 - 72.0 * fmath::asin(1.0 / 6.0);
    let taken = PI * (4080.0 - 1720.0 / 3.0 - 34.0 * big_s);
    close(vol(out), 16000.0 - 250.0 * PI - taken);
    // the four sides, the top, the bottom and the round
    assert_eq!(out.faces().len(), 7);
    let bottom = rim_at(out, 20.0, 20.0, 0.0, 17.0 - s140);
    assert!(out.edge(bottom).is_some());
}

/// Row `BL36`: a second hole through the plate stands inside the region the r12 roll takes. It was
/// refused by name; row `PF8643` rolls the plate without it and takes it from the result: the
/// round's height `sqrt(144 - (17 - rho)^2) - 2` over the hole's disc comes off, by midpoint sums.
#[test]
fn rolling_past_a_rim_roll_opens_another_hole_in_its_band() {
    let doc = Document::default();
    let hole = made::Hole {
        centre: [20.0, 20.0],
        radius: 5.0,
    };
    // a second hole whose wall stands inside the region the r12 roll takes
    let near = made::Hole {
        centre: [20.0, 31.0],
        radius: 2.0,
    };
    let body = made::plate(&Frame::WORLD, [40.0, 40.0], mm(10.0), &[hole, near], &doc)
        .unwrap()
        .body;
    let e = rim_at(&body, 20.0, 20.0, 10.0, 5.0);
    let got = run_rolling_past(&body, e, 12.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let s140 = 140.0_f64.sqrt();
    let big_s = 36.0 * PI - s140 - 72.0 * fmath::asin(1.0 / 6.0);
    let taken = PI * (4080.0 - 1720.0 / 3.0 - 34.0 * big_s);
    let (n, m) = (2000_u32, 720_u32);
    let mut column = 0.0;
    for i in 0..n {
        let s = 2.0 * (f64::from(i) + 0.5) / f64::from(n);
        for j in 0..m {
            let a = 2.0 * PI * (f64::from(j) + 0.5) / f64::from(m);
            let rho = fmath::hypot(11.0 + s * fmath::cos(a), s * fmath::sin(a));
            let h = (144.0 - (17.0 - rho) * (17.0 - rho)).sqrt() - 2.0;
            column += h * s * (2.0 / f64::from(n)) * (2.0 * PI / f64::from(m));
        }
    }
    let want = 16000.0 - 250.0 * PI - taken - column;
    assert!((vol(out) - want).abs() < 1e-4, "{} for {want}", vol(out));
}

/// `∫ sqrt(r² - u²) du` from 0 to `u`.
fn quarter(u: f64, r: f64) -> f64 {
    (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r)) / 2.0
}

/// Row `PF3892` (the pin's #30567): the block 3 high, its top front edge rounded 4, keeps the
/// front face's bottom edge. The ball is tangent to the top, its centre `(xc, -1)` with
/// `xc = sqrt 15`, and passes through the bottom edge `(0, 0)`: each section loses the
/// region above that arc, `4 xc - ∫₀^xc sqrt(16 - u²) du`.
#[test]
fn a_round_wider_than_the_front_face_keeps_its_bottom_edge() {
    let body = cuboid([10.0, 10.0, 3.0]);
    let e = edge_at(&body, p(5.0, 0.0, 3.0));
    let got = run(&body, e, 4.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let xc = 15.0_f64.sqrt();
    close(vol(out), 300.0 - 10.0 * (4.0 * xc - quarter(xc, 4.0)));
    assert_eq!(out.faces().len(), 6);
    let at = |q: Point3| out.vertices().any(|v| (v.point() - q).length() < 1e-9);
    assert!(at(p(0.0, 0.0, 0.0)) && at(p(10.0, 0.0, 0.0)));
    assert!(at(p(0.0, xc, 3.0)) && at(p(10.0, xc, 3.0)));
}

/// Row `PF3892`: the L's wall 1 thick, its outer top edge rounded 2, keeps the wall top's
/// inner edge `(1, 5)` (the pin's `issue_2845_stepped_wall` keeping its inner edge): the ball
/// is tangent to the outer face `x = 0`, its centre `(2, 5 - sqrt 3)`, and passes through
/// `(1, 5)`; the section loses `sqrt 3 - ∫₁² sqrt(4 - u²) du = 3 sqrt(3)/2 - 2π/3`.
#[test]
fn a_round_wider_than_its_wall_keeps_the_wall_top_s_inner_edge() {
    let body = prism(
        &[
            [0.0, 0.0],
            [4.0, 0.0],
            [4.0, 2.0],
            [1.0, 2.0],
            [1.0, 5.0],
            [0.0, 5.0],
        ],
        10.0,
    );
    let e = edge_at(&body, p(0.0, 5.0, 5.0));
    let got = run(&body, e, 2.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let lost = 10.0 * (1.5 * 3.0_f64.sqrt() - 2.0 * PI / 3.0);
    close(vol(out), 110.0 - lost);
    let at = |q: Point3| out.vertices().any(|v| (v.point() - q).length() < 1e-9);
    assert!(at(p(1.0, 5.0, 0.0)) && at(p(1.0, 5.0, 10.0)));
}

/// Row `PF3892`: the plate's hole rim rounded r12 keeps the hole's bottom rim (rig
/// `every-hole-top-rim-r12-past-plate-bottom`, the pin's
/// `a_round_of_a_hole_rim_past_the_plate_bottom_builds`): in `(rho, z)` the ball is tangent to
/// the top, its centre `(rc, -2)` with `rc = 5 + xc`, `xc = sqrt 140`, and passes through the
/// bottom rim `(5, 0)`; the round takes `2π (rc (12 xc - Q(xc)) - 6 xc² + (12³ - 2³)/3)`,
/// `Q(u) = ∫₀^u sqrt(144 - w²) dw`. The round is an exact torus.
#[test]
fn a_hole_rim_round_past_the_plate_keeps_the_bottom_rim() {
    let doc = Document::default();
    let hole = made::Hole {
        centre: [20.0, 20.0],
        radius: 5.0,
    };
    let body = made::plate(&Frame::WORLD, [40.0, 40.0], mm(10.0), &[hole], &doc)
        .unwrap()
        .body;
    let e = rim_at(&body, 20.0, 20.0, 10.0, 5.0);
    let got = run(&body, e, 12.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let xc = 140.0_f64.sqrt();
    let rc = 5.0 + xc;
    let taken = 2.0 * PI * (rc * (12.0 * xc - quarter(xc, 12.0)) - 6.0 * xc * xc + 1720.0 / 3.0);
    let want = 16000.0 - 250.0 * PI - taken;
    close(want, 13_811.173_028_388_774);
    close(vol(out), want);
    assert_eq!(out.faces().len(), 7);
    assert!(out.edge(rim_at(out, 20.0, 20.0, 0.0, 5.0)).is_some());
    let Some(scx_surface::blend::ExactRound::Torus(t)) = got.made[0].blend().exact() else {
        panic!("{:?}", got.made[0].blend().exact());
    };
    close(t.major().mm(), rc);
    close(t.minor().mm(), 12.0);
}

/// Row `PF3892`: with a second hole standing in the region the r12 round takes, the round
/// keeping the bottom rim cuts through that hole's top: one solid, the pin's volume
/// (13704.987689432292, probed at the pin).
#[test]
fn a_rim_round_keeping_its_bottom_rim_cuts_through_a_hole_beside_it() {
    let doc = Document::default();
    let hole = made::Hole {
        centre: [20.0, 20.0],
        radius: 5.0,
    };
    let near = made::Hole {
        centre: [20.0, 31.0],
        radius: 2.0,
    };
    let body = made::plate(&Frame::WORLD, [40.0, 40.0], mm(10.0), &[hole, near], &doc)
        .unwrap()
        .body;
    let e = rim_at(&body, 20.0, 20.0, 10.0, 5.0);
    let got = run(&body, e, 12.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let v = vol(out);
    assert!(
        (v - 13_704.987_689_432_292).abs() <= 1e-8 * v,
        "{v} against the pin's"
    );
}

/// A tube about z from radius 8 to 10, 20 high; a quarter of it (between the planes `x = 0`
/// and `y = 0`) for `quarter`.
fn tube(quarter: bool) -> Brep {
    use scx_num::frame::Sense;
    let doc = Document::default();
    let o = Point2::new(0.0, 0.0);
    let region = if quarter {
        let segs = vec![
            Segment::line(Point2::new(8.0, 0.0), Point2::new(10.0, 0.0)),
            Segment::arc(
                o,
                Point2::new(10.0, 0.0),
                Point2::new(0.0, 10.0),
                Sense::Forward,
            ),
            Segment::line(Point2::new(0.0, 10.0), Point2::new(0.0, 8.0)),
            Segment::arc(
                o,
                Point2::new(0.0, 8.0),
                Point2::new(8.0, 0.0),
                Sense::Reversed,
            ),
        ];
        Region::new(segs, vec![], doc.resolution()).unwrap()
    } else {
        Region::new(
            vec![Segment::circle(o, 10.0, Sense::Forward)],
            vec![vec![Segment::circle(o, 8.0, Sense::Reversed)]],
            doc.resolution(),
        )
        .unwrap()
    };
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body
}

/// The tube's outer top edge blended at `size`: the top is 2 wide, so the blend is off it
/// and runs on past the inner wall, cut there.
fn tube_rim(quarter: bool, size: &Size, section: Section) -> (Blended, f64) {
    let body = tube(quarter);
    let e = if quarter {
        let s = fmath::sin(PI / 4.0) * 10.0;
        edge_at(&body, p(s, s, 20.0))
    } else {
        rim_at(&body, 0.0, 0.0, 20.0, 10.0)
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: size.clone(),
        section,
    }];
    let got = blend(&body, &asks, &mut cx).unwrap();
    sound(&got.done.body);
    assert!(!got.made.is_empty());
    let v = vol(&got.done.body);
    (got, v)
}

#[test]
fn a_tube_rim_chamfer_past_its_top_is_a_cone_cut_by_the_inner_wall() {
    // the chamfer's line z = 27 - rho takes rho - 7 off the height at each radius past the
    // inner wall (rho in [8, 10]): 2 pi int rho (rho - 7) = 220 pi / 3 off 720 pi
    let (_, v) = tube_rim(
        false,
        &Size::Chamfer(Chamfer::Equal(mm(3.0))),
        Section::Chord,
    );
    close(v, 720.0 * PI - 220.0 * PI / 3.0);
}

#[test]
fn a_tube_rim_round_past_its_top_is_a_torus_cut_by_the_inner_wall() {
    // the round's circle about (rho, z) = (7, 17), radius 3, takes 3 - sqrt(9 - (rho - 7)^2)
    // at each radius in [8, 10]: 2 pi (54 - I), I = int_1^3 (u + 7) sqrt(9 - u^2) du
    let (_, v) = tube_rim(false, &Size::Radius(mm(3.0)), Section::Circle);
    let i = 8.0 * 8.0_f64.sqrt() / 3.0
        + 7.0 * (9.0 * PI / 4.0 - (8.0_f64.sqrt() / 2.0 + 4.5 * fmath::asin(1.0 / 3.0)));
    close(v, 720.0 * PI - 2.0 * PI * (54.0 - i));
}

#[test]
fn a_quarter_tube_rim_chamfer_ends_on_its_planes_through_the_axis() {
    // the quarter of the whole tube's: its end faces x = 0 and y = 0 hold the axis, so the
    // turned region ends on them
    let (_, v) = tube_rim(
        true,
        &Size::Chamfer(Chamfer::Equal(mm(3.0))),
        Section::Chord,
    );
    close(v, (720.0 * PI - 220.0 * PI / 3.0) / 4.0);
}

/// Row `BL36b`: a disc R13 x 2 with its top rim chamfered 3 and 3. The chord runs from
/// `(rho, z) = (10, 2)` along `z = 12 - rho`, past the 2 mm wall, and meets the bottom at
/// `rho = 12`: the wall is used up and the cone band runs onto the plane square to the axis
/// (the crease path, as the tube's). Over `rho` in `[10, 12]` it takes `rho - 10` off the
/// height, and the whole 2 over `[12, 13]`: `2 pi (int_10^12 rho (rho - 10) + 25) = 286 pi / 3`
/// off `338 pi`.
#[test]
fn a_disc_rim_chamfer_past_its_wall_is_a_cone_onto_the_bottom() {
    let body = made::cylinder(&Frame::WORLD, mm(13.0), mm(2.0), &Document::default())
        .unwrap()
        .body;
    let e = rim_at(&body, 0.0, 0.0, 2.0, 13.0);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(3.0))),
        section: Section::Chord,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend(&body, &asks, &mut cx).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out), 338.0 * PI - 286.0 * PI / 3.0);
    assert_eq!(out.faces().len(), 3);
    assert!(out.edge(rim_at(out, 0.0, 0.0, 0.0, 12.0)).is_some());
}

/// Row `LP1-NG2` (the pin's `a_round_wider_than_a_step_rolls_on_the_step_s_sharp_rim`): a
/// boss R5.5 on a disc R7 x 10, the inside rim at `z = 10` rounded r10. The ball is off the
/// 1.5 wide step and rolls on the disc's sharp rim `(rho, z) = (7, 10)`: its centre stays 10
/// out from the boss, at `(15.5, 10 + sqrt(27.75))`. The section gained is the triangle
/// `(5.5, 10), (5.5, 10 + s), (7, 10)` less the ball's segment over the chord from its foot
/// to the rim, turned about the axis (Pappus: area times the turn of its centroid).
#[test]
fn a_round_wider_than_a_step_rolls_on_the_step_s_sharp_rim() {
    let doc = Document::default();
    let disc = made::cylinder(&Frame::WORLD, mm(7.0), mm(10.0), &doc)
        .unwrap()
        .body;
    let up = Frame::new(
        p(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = made::cylinder(&up, mm(5.5), mm(20.0), &doc).unwrap().body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&disc, &boss, scx_boolean::BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let e = rim_at(&body, 0.0, 0.0, 10.0, 5.5);
    let got = run(&body, e, 10.0).unwrap();
    let out = &got.done.body;
    sound(out);
    let s = 27.75_f64.sqrt();
    // the triangle's moment about the axis: area 1.5 s / 2 at rho = (5.5 + 5.5 + 7) / 3
    let tri = 0.75 * s * 6.0;
    // the segment: the chord from (5.5, 10 + s) to (7, 10) about c = (15.5, 10 + s), half
    // angle a with sin a = chord / 20; its moment the sector's less the triangle's
    let chord = (2.25 + 27.75_f64).sqrt();
    let a = fmath::asin(chord / 20.0);
    let mid = |x0: f64, x1: f64| 0.5 * (x0 + x1);
    // the sector's centroid lies 2 r sin a / (3 a) from c along the chord's bisector, pointing
    // from c to the chord's midpoint
    let (mx, my) = (mid(5.5, 7.0), mid(10.0 + s, 10.0));
    let (dx, dy) = (mx - 15.5, my - (10.0 + s));
    let dl = (dx * dx + dy * dy).sqrt();
    let sector = 100.0 * a * (15.5 + dx / dl * 20.0 * fmath::sin(a) / (3.0 * a));
    let triangle_c = 0.5 * chord * dl * ((15.5 + 5.5 + 7.0) / 3.0);
    let segment = sector - triangle_c;
    let want = PI * 49.0 * 10.0 + PI * 30.25 * 20.0 + 2.0 * PI * (tri - segment);
    close(vol(out), want);
    let m = &got.made[0];
    let Some(scx_surface::blend::ExactRound::Torus(t)) = m.blend().exact() else {
        panic!("{:?}", m.blend().exact());
    };
    close(t.major().mm(), 15.5);
    close(t.minor().mm(), 10.0);
}

/// The pin's #13757 (`issue_2845_stepped_wall.rs`, `pair_at_the_step_*`): a 4 mm wall on a
/// 7 mm base, so the base stands 3 mm proud as a ledge, its back face an L (here the L in
/// (x, y) extruded 40 in z, the back face the top cap). The wall's back edge and the
/// ledge's, which share no vertex, rounded at 3 < r <= 4: only the ledge's round is wider
/// than its face. The pin pairs the two (its `overflow_end_pairs`, the ledge's end section
/// running past the step onto the wall's rail face) and rounds them in one pass; each round
/// takes its own quarter section, `(1 - pi/4) r^2` over 42 + 10 mm. Here they are built asked
/// as one ask (one pass) and as two (the ledge's first, row `PF1271`; the pairs of row
/// `PF1438`'s rest are not needed for this body), both the closed form, with the pin's
/// counts.
#[test]
fn a_wall_and_ledge_round_at_a_step_with_only_the_ledge_past_its_face() {
    let body = prism(
        &[
            [16.0, -50.0],
            [23.0, -50.0],
            [23.0, -40.0],
            [20.0, -40.0],
            [20.0, 2.0],
            [16.0, 2.0],
        ],
        40.0,
    );
    let (wall, ledge) = (
        edge_at(&body, p(20.0, -19.0, 40.0)),
        edge_at(&body, p(23.0, -45.0, 40.0)),
    );
    let doc = Document::default();
    for (r, counts) in [(3.5, [10, 24, 16]), (4.0, [10, 23, 15])] {
        let ask = |edges: Vec<EdgeId>| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        for asks in [
            vec![ask(vec![wall, ledge])],
            vec![ask(vec![wall]), ask(vec![ledge])],
        ] {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = blend(&body, &asks, &mut cx).unwrap();
            let out = &got.done.body;
            sound(out);
            close(vol(out), 9520.0 - (1.0 - PI / 4.0) * r * r * 52.0);
            assert_eq!(
                [
                    out.faces().count(),
                    out.edges().count(),
                    out.vertices().count()
                ],
                counts,
                "r {r}, {} asks",
                asks.len()
            );
            assert_eq!(got.made.len(), 2, "r {r}");
        }
    }
}

/// A block notched from the side. Round the bottom edge of the notch, then
/// chamfer the concave arc where the round meets the standing wall. The arc is
/// a quarter circle on a square wall and a quarter ellipse on a leaning one.
fn chamfer_notch_arc(lean: f64, d: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let mut cx = plain.cx(&doc);
    let block = cuboid([20.0; 3]);
    let frame = Frame::new(
        p(12.0, 12.0, -2.0),
        Vec3::new(-lean, 0.0, 1.0),
        Vec3::new(1.0, 0.0, lean),
    )
    .unwrap();
    let tool = made::block(&frame, [mm(25.0); 3], &doc).unwrap().body;
    let body = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let edge = edge_at(&body, p(16.0 - lean, 12.0, 0.0));
    let rounded = run(&body, edge, 0.15).unwrap().done.body;
    let arc = rounded
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point() - p(12.0, 12.0, 0.0)).length() < 0.5)
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![arc],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let got = blend(&rounded, &[ask], &mut cx).unwrap();
    assert_eq!(got.made.len(), 1);
    assert_eq!(got.made[0].edge(), arc);
    let out = got.done.body;
    assert_eq!(out.faces().len(), rounded.faces().len() + 1);
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(report.is_clean(), "{report:?}");
    sound(&out);
    (rounded, out)
}

#[test]
fn an_open_circle_chamfer_keeps_the_wall_loop_simple() {
    let (r, d) = (0.15, 0.3);
    let (before, after) = chamfer_notch_arc(0.0, d);
    // Added quarter annulus of radii r and r + d - x at distance x from the wall.
    close(vol(&after) - vol(&before), PI * d * d * (r + d / 3.0) / 4.0);
}

#[test]
fn an_open_ellipse_chamfer_keeps_both_rails_on_one_turn() {
    let (before, after) = chamfer_notch_arc(0.06, 0.4);
    // The fill between the wall, the round and the chamfer's lines, each 0.4 from the arc along
    // the wall and along the round in the plane square to the arc, integrated outside the kernel
    // (its last three refinements lie within 4e-8 of each other). The body may miss it by the
    // resolution over the chamfer's face, no larger than d by the square root of 2 wide and a
    // quarter turn of the outer foot's circle long.
    let truth = 0.035_541_32;
    let (r, d) = (0.15, 0.4);
    let face = d * 2.0_f64.sqrt() * 0.5 * PI * (r + d);
    let room = Document::default().resolution().zone().mm() * face;
    let added = vol(&after) - vol(&before);
    assert!(
        (added - truth).abs() <= room,
        "{added} is not {truth} within {room}"
    );
}
