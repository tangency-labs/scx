// Written for solidcorex. Apache-2.0.
//! The blend operation against closed forms (row `BL8c`'s truth). A block's edge rounded at
//! `r` loses the corner of its section outside the quarter circle, `(1 - π/4) r²` over the
//! edge's length, and gains one cylinder face. A cylinder's rim rounded at `r` loses that
//! section swept about the axis (Pappus: its area times the path of its centroid, at
//! `R - r + r / (6 (1 - π/4))` from the axis), and gains one torus face. A wall running on
//! tangentially into a quarter cylinder is one chain of two faces, losing the section along
//! the line and a quarter turn of it about the arc's axis. Each result passes the check and
//! its contract. Every corner this row does not build, and every other refusal, is named.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_blend::{BlendAsk, Blended, GeomError, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block() -> Brep {
    made::block(&frame([0.0; 3]), [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn cylinder() -> Brep {
    made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
        .unwrap()
        .body
}

/// A wall along `y = 0` running on into a quarter cylinder about `(10, 5)`, closed by two
/// lines, `h` high.
fn line_and_arc(h: f64) -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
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

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run_in(doc: Document, body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    run_in(Document::default(), body, asks)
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

/// The corner section's area at `r`.
fn section(r: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r
}

/// The volume the section at `r` sweeps turning `angle` about an axis `big` from the
/// material's outer face (Pappus).
fn swept(r: f64, big: f64, angle: f64) -> f64 {
    angle * ((big - r) * section(r) + r * r * r / 6.0)
}

fn surface_of(b: &Brep, f: FaceId) -> Surface {
    b.face(f).unwrap().surface().clone()
}

#[test]
fn a_block_edge_round_takes_the_corner_section_and_adds_a_cylinder() {
    for r in [0.5, 2.0, 4.5] {
        let body = block();
        let e = edge_at(&body, p(5.0, 0.0, 10.0));
        let got = run(&body, &[ask(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), 1000.0 - section(r) * 10.0);
        assert_eq!(out.faces().len(), 7);
        assert_eq!(got.made.len(), 1);
        let m = &got.made[0];
        assert_eq!((m.edge(), m.chain(), m.ask()), (e, 0, 0));
        assert!(matches!(surface_of(out, m.face()), Surface::Cylinder(_)));
        assert_eq!(m.blend().section(), Section::Circle);
        assert!(out.edge(e).is_none(), "the rounded edge is gone");
        assert!(got.done.report.work > 0);
    }
}

#[test]
fn a_concave_edge_round_adds_the_corner_section() {
    // an L: the inside edge along x at (y, z) = (5, 5)
    let doc = Document::default();
    let pts = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [5.0, 5.0],
        [5.0, 10.0],
        [0.0, 10.0],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body;
    let e = edge_at(&body, p(5.0, 5.0, 2.0));
    let r = 1.5;
    let got = run(&body, &[ask(vec![e], r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out), 75.0 * 4.0 + section(r) * 4.0);
    assert_eq!(out.faces().len(), body.faces().len() + 1);
    assert!(matches!(
        surface_of(out, got.made[0].face()),
        Surface::Cylinder(_)
    ));
}

#[test]
fn two_parallel_block_edges_round_in_one_draft() {
    let body = block();
    let a = edge_at(&body, p(5.0, 0.0, 10.0));
    let b = edge_at(&body, p(5.0, 10.0, 10.0));
    let got = run(&body, &[ask(vec![a, b], 2.0)]).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out), 1000.0 - 2.0 * section(2.0) * 10.0);
    assert_eq!(out.faces().len(), 8);
    assert_eq!(got.made.len(), 2);
}

#[test]
fn the_four_top_edges_of_a_block_turn_in_four_mitres() {
    let body = block();
    let top = [
        p(5.0, 0.0, 10.0),
        p(10.0, 5.0, 10.0),
        p(5.0, 10.0, 10.0),
        p(0.0, 5.0, 10.0),
    ]
    .map(|q| edge_at(&body, q));
    let r = 1.0;
    let got = run(&body, &[ask(top.to_vec(), r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    // each round stops on the bisector planes at both ends: short by the section's first
    // moment r^3 (5/6 - pi/4) at each
    let moment = r * r * r * (5.0 / 6.0 - FRAC_PI_4);
    close(vol(out), 1000.0 - 4.0 * (section(r) * 10.0 - 2.0 * moment));
    assert_eq!(out.faces().len(), 10);
    assert_eq!(got.made.len(), 4);
}

#[test]
fn a_cylinder_rim_round_is_a_torus_taking_the_swept_section() {
    for r in [0.5, 1.0, 2.0] {
        let body = cylinder();
        let e = edge_at(&body, p(-5.0, 0.0, 4.0));
        let got = run(&body, &[ask(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), PI * 25.0 * 4.0 - swept(r, 5.0, TAU));
        assert_eq!(out.faces().len(), 4);
        assert_eq!(got.made.len(), 1);
        assert!(matches!(
            surface_of(out, got.made[0].face()),
            Surface::Torus(_)
        ));
    }
}

#[test]
fn a_tangent_line_and_arc_round_as_one_chain_of_two_faces() {
    let body = line_and_arc(4.0);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let c = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let arc = edge_at(&body, p(10.0 + c, 5.0 - c, 4.0));
    let r = 1.0;
    let got = run(&body, &[ask(vec![line, arc], r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    let before = (50.0 + PI * 25.0 / 4.0) * 4.0;
    close(vol(&body), before);
    close(
        vol(out),
        before - section(r) * 10.0 - swept(r, 5.0, FRAC_PI_2),
    );
    assert_eq!(out.faces().len(), body.faces().len() + 2);
    assert_eq!(got.made.len(), 2);
    assert!(got.made.iter().all(|m| m.chain() == 0));
    let kinds: Vec<_> = got.made.iter().map(|m| surface_of(out, m.face())).collect();
    assert!(kinds.iter().any(|s| matches!(s, Surface::Cylinder(_))));
    assert!(kinds.iter().any(|s| matches!(s, Surface::Torus(_))));
}

#[test]
fn unequal_sizes_at_a_join_name_the_smaller() {
    // the line round between planes and the arc round beside a cylinder: no setback fill
    // takes the join, so the larger is too large and the smaller builds (row PF1137, the pin's
    // `join::unequal_blends`)
    let body = line_and_arc(4.0);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let c = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let arc = edge_at(&body, p(10.0 + c, 5.0 - c, 4.0));
    let err = run(&body, &[ask(vec![line], 1.0), ask(vec![arc], 0.5)]).unwrap_err();
    assert!(
        matches!(err, InsertError::TooLarge { edge, fits, .. } if edge == line && fits == 0.5),
        "{err:?}"
    );
    assert_eq!(err.name(), "blend_too_large");
    run(&body, &[ask(vec![line], 0.5), ask(vec![arc], 0.5)]).unwrap();
}

#[test]
fn a_conic_section_is_built_no_longer_refused() {
    // BL17b lifted the BL17 refusal; tests/law.rs holds the conic's volume to its closed form
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let mut a = ask(vec![e], 1.0);
    a.section = Section::Conic(Rho::new(0.5).unwrap());
    let got = run(&body, &[a]).unwrap();
    assert_eq!(got.made.len(), 1);
}

#[test]
fn a_body_of_another_document_is_refused() {
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let doc = Document::with_resolution(Resolution::new(mm(1e-4)).unwrap());
    let err = run_in(doc, &body, &[ask(vec![e], 1.0)]).unwrap_err();
    assert_eq!(err, InsertError::OtherDocument);
    assert_eq!(err.kind(), ErrorKind::Refused);
    assert_eq!(err.row(), None);
}

#[test]
fn plan_refusals_pass_through_by_name() {
    let body = block();
    let err = run(&body, &[ask(vec![], 1.0)]).unwrap_err();
    assert!(matches!(err, InsertError::Plan(_)), "{err:?}");
    assert_eq!(err.name(), "plan_no_edges");
}

#[test]
fn the_error_names_are_stable() {
    let e = InsertError::Geom {
        chain: 0,
        cause: GeomError::NeedsFitter {
            face: FaceId::from_raw(0),
        },
    };
    assert_eq!(e.row(), Some("BL8n"));
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert_eq!(InsertError::Stopped.kind(), ErrorKind::Cancelled);
}

/// A round bar of radius 5 along z from -1 cut by a plane through (0, 0, 5) tilted 20° about
/// x, its wall's seam turned `seam` degrees about z from x: the top rim is one closed edge
/// whose vertex sits on the seam, and a rail traced from there leaves the wall off the seam
/// wherever the wedge is not symmetric about it. Returns the body, the rim and the top face.
fn tilted_bar(seam: f64) -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let (s, c) = scx_num::fmath::sin_cos(20f64.to_radians());
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, -s, c));
    let y = z.cross(x);
    let o = p(0.0, 0.0, 5.0) - x * 30.0 - y * 30.0 - z * 40.0;
    let slab = made::block(
        &Frame::new(o, z, x).unwrap(),
        [mm(60.0), mm(60.0), mm(40.0)],
        &doc,
    )
    .unwrap()
    .body;
    let (sa, ca) = scx_num::fmath::sin_cos(seam.to_radians());
    let axes = Frame::new(
        p(0.0, 0.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(ca, sa, 0.0),
    );
    let bar = made::cylinder(&axes.unwrap(), mm(5.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_boolean::boolean(&bar, &slab, scx_boolean::BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body;
    let plane = |f: FaceId| matches!(body.face(f).unwrap().surface(), Surface::Plane(_));
    let rim = body
        .edges()
        .find(|e| {
            let high = match e.shape() {
                EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).z > 2.0,
                EdgeShape::Collapsed => false,
            };
            high && e.fins().any(|f| plane(f.face)) && e.fins().any(|f| !plane(f.face))
        })
        .unwrap()
        .id();
    let top = body
        .edge(rim)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| plane(*f));
    (body, rim, top.unwrap())
}

/// The body passes the check as a solid. Its contract is not asked: on these net faces
/// the contract's certified orientation sign stays undecided at its cell cap whether or not
/// a rail is split (doc 80, "BL-ins as built", Open).
fn solid(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

/// The areas of the wall and of the plane face beside the blend face `made`, and the
/// length of the wall's edges along `made`.
fn wall_top_rail(b: &Brep, made: FaceId) -> (f64, f64, f64) {
    let measure = |f: FaceId| {
        let face = b.face(f).unwrap();
        let acc = RelAccuracy::new(1e-12).unwrap();
        let est = scx_mass::face_area(
            face,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        est.unwrap().value
    };
    let mut beside = b.edges().filter(|e| e.fins().any(|f| f.face == made));
    let (mut wall, mut top, mut rail) = (None, None, 0.0);
    for e in beside.by_ref() {
        for f in e.fins().map(|f| f.face).filter(|f| *f != made) {
            match b.face(f).unwrap().surface() {
                Surface::Cylinder(_) => {
                    wall = Some(f);
                    let acc = RelAccuracy::new(1e-12).unwrap();
                    let len = scx_mass::edge_length(e, acc, &mut Budget::unlimited(), &Stop::new());
                    rail += len.unwrap().value;
                }
                Surface::Plane(_) => top = Some(f),
                _ => {}
            }
        }
    }
    (measure(wall.unwrap()), measure(top.unwrap()), rail)
}

#[test]
fn a_closed_rim_round_meets_the_wall_seam_wherever_it_lies() {
    // The ball's centre runs where the cylinder of radius 4 meets the plane offset 1 into
    // the bar. The wall's rail is the centre pushed out to radius 5, so the wall below it
    // is 2π·5 times the mean height 6 - 1/cos 20°; the top's rail is the centre pushed 1
    // along the plane's normal, an ellipse of area 16π/cos 20°.
    let c = scx_num::fmath::cos(20f64.to_radians());
    let (wall, top) = (TAU * 5.0 * (6.0 - 1.0 / c), 16.0 * PI / c);
    let mut rails = Vec::new();
    for (seam, split) in [(0.0, true), (37.0, true), (90.0, false)] {
        let (body, rim, _) = tilted_bar(seam);
        let got = run(&body, &[ask(vec![rim], 1.0)]).unwrap();
        let out = &got.done.body;
        solid(out);
        assert_eq!(out.faces().len(), 4);
        // where the rail leaves the wall off the seam it is split there: one more edge
        assert_eq!(out.edges().len(), if split { 6 } else { 5 }, "seam {seam}");
        let (w, t, rail) = wall_top_rail(out, got.made[0].face());
        close(w, wall);
        // the top's rail is fitted, so its area has a limit of its own: 2.14e-7 mm^2, what the
        // rail (25.95 mm) takes moved evenly by 8.25e-9 mm. An area bounds no single point of it.
        // The net promises 5e-6 mm, and how much of that it uses goes with
        // how long its proofs let its spans be: over 72 seams 2.8e-8 of area at most with 374
        // spans or more, 8.1e-8 with 290 (PF9430). The rail's own place is held in
        // `a_closed_rim_rounds_rails_lie_on_their_ellipses`.
        assert!((t - top).abs() <= 4e-9 * top, "seam {seam}: {t} != {top}");
        rails.push((rail, vol(out)));
    }
    // the volume has no closed form here, but turning the seam must not change it
    for (r, v) in &rails {
        close(*r, rails[2].0);
        close(*v, rails[2].1);
    }
}

#[test]
fn a_closed_rim_rounds_rails_lie_on_their_ellipses() {
    // The ball's centre is 1 below the top's plane and 4 from the bar's axis. The top's rail is
    // the centre pushed 1 along the plane's normal, the wall's the centre pushed out to 5.
    // Measured over these seams: 1.8e-8 mm at most on the top, 1e-14 on the wall, where the
    // net promises 5e-6.
    let (s, c) = scx_num::fmath::sin_cos(20f64.to_radians());
    let up = Vec3::new(0.0, -s, c);
    for seam in [
        0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 37.0, 45.0, 60.0, 75.0, 82.0, 90.0,
    ] {
        let (body, rim, _) = tilted_bar(seam);
        let got = run(&body, &[ask(vec![rim], 1.0)]).unwrap();
        let (out, made) = (&got.done.body, got.made[0].face());
        let mut seen = [false; 2];
        for e in out.edges().filter(|e| e.fins().any(|f| f.face == made)) {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("seam {seam}: a collapsed edge");
            };
            for f in e.fins().map(|f| f.face).filter(|f| *f != made) {
                let flat = matches!(out.face(f).unwrap().surface(), Surface::Plane(_));
                seen[usize::from(flat)] = true;
                for i in 0..=2000 {
                    let q = curve.point(interval.min() + interval.length() * f64::from(i) / 2000.0);
                    let high = q.x * up.x + q.y * up.y + (q.z - 5.0) * up.z;
                    // off the face's own surface, and the ball's centre there off where it
                    // runs; the two surfaces meet at 70 degrees or more, so the point is off
                    // the ellipse by no more than the sum over cos 20
                    let (plane, wall) = if flat {
                        let o = q - up;
                        (high, scx_num::fmath::hypot(o.x, o.y) - 4.0)
                    } else {
                        (
                            0.8 * (q.x * up.x + q.y * up.y) + (q.z - 5.0) * up.z + 1.0,
                            scx_num::fmath::hypot(q.x, q.y) - 5.0,
                        )
                    };
                    let off = (plane.abs() + wall.abs()) / c;
                    assert!(off <= 1e-7, "seam {seam}, top {flat}: {off:e} off at {q:?}");
                }
            }
        }
        assert_eq!(seen, [true; 2], "seam {seam}");
    }
}

#[test]
fn a_held_setback_chamfer_on_a_closed_rim_is_the_same_wherever_the_seam_lies() {
    // The wedge runs from 70° to 110° round the rim. The unequal chamfer takes fixed offsets
    // read at the rim's narrowest wedge (pin #25530) moved up to where no station folds, which
    // does not depend on the seam, and is inserted on its net; turning the seam moves only
    // the vertex.
    let mut seen: Vec<((f64, f64, f64), f64)> = Vec::new();
    for seam in [0.0, 37.0, 90.0] {
        let (body, rim, top) = tilted_bar(seam);
        let size = Size::Chamfer(scx_blend::Chamfer::Distances {
            first: mm(1.0),
            second: mm(0.6),
            along: top,
        });
        let chamfer = BlendAsk {
            edges: vec![rim],
            size,
            section: Section::Chord,
        };
        let got = run(&body, &[chamfer]).unwrap();
        let out = &got.done.body;
        solid(out);
        assert!(matches!(
            out.face(got.made[0].face()).unwrap().surface(),
            Surface::Procedural(_)
        ));
        seen.push((wall_top_rail(out, got.made[0].face()), vol(out)));
    }
    // the wedge the fold moves it to is the chain's widest bound's, found to within the
    // bound's gap (one tolerance over the setbacks' sum on the cosine, the pin's
    // `widest_wedge_bound`), so the seam moves the result within that gap's effect: the pin's
    // own twin tolerance, 1e-7
    let near = |a: f64, b: f64| assert!((a - b).abs() <= 1e-7 * b.abs().max(1.0), "{a} != {b}");
    let ((w0, t0, r0), v0) = seen[2];
    for ((w, t, r), v) in &seen {
        near(*w, w0);
        near(*t, t0);
        near(*r, r0);
        near(*v, v0);
    }
}
