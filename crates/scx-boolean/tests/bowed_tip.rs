// Written for solidcorex. Apache-2.0.
//! PF7023: an edge that starts within the coincidence of another body's face, bends, and truly
//! crosses that face a little further on. The slab's top is a disc of radius 2 cut by a chord; its
//! arc starts at the corner `(0, tip)` and runs down at slope 1/10. The leaning block starts at the plane
//! `z = 1 + LEAN y`, so the corner stands `LEAN tip` under that plane and the arc crosses it at
//! `y = 0`, `10 tip` from the corner. The arc's crossing was read as its end, so the section
//! `y = 0` was cut at the corner, off the line (`FacesCross`, `VertexOffEdge`), or nowhere (`Seeds`).

#![allow(missing_docs, clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

/// The disc's radius.
const R: f64 = 2.0;

fn slab(sides: Vec<Segment>, frame: &Frame, doc: Document) -> Brep {
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(1.0));
    extrude(&region, frame, span, &doc).unwrap().body
}

/// The slab, the leaning block `6 x 10 x 1`, both about `x = x0`, and the volumes of the slab and of
/// the two's common part: over the disc's part under `y = 0`, whose centre is `h` below that line,
/// the integral of `-lean y`.
fn bodies(lean: f64, tip: f64, x0: f64, doc: Document) -> ([Brep; 2], [f64; 2]) {
    let turn = fmath::atan(0.1);
    let centre = Point2::new(x0 + R * fmath::sin(turn), tip - R * fmath::cos(turn));
    let (corner, top) = (Point2::new(x0, tip), Point2::new(centre.x, centre.y + R));
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let disc = slab(
        vec![
            Segment::arc(centre, corner, top, Sense::Forward),
            Segment::line(top, corner),
        ],
        &up,
        doc,
    );
    let over = Frame::new(
        Point3::new(x0, 0.0, 1.0),
        Vec3::new(0.0, -lean, 1.0),
        Vec3::X,
    )
    .unwrap();
    let at = [[-3.0, -5.0], [3.0, -5.0], [3.0, 5.0], [-3.0, 5.0]].map(|[x, y]| Point2::new(x, y));
    let sides = at
        .into_iter()
        .zip(at.into_iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(a, b))
        .collect();
    let block = slab(sides, &over, doc);
    let whole = PI * R * R - R * R / 2.0 * (turn - fmath::sin(turn));
    let h = -centre.y;
    let w = (R * R - h * h).sqrt();
    let area = R * R * (PI - fmath::acos(h / R)) + h * w;
    let common = lean * (h * area + 2.0 / 3.0 * w * w * w);
    ([disc, block], [whole, common])
}

#[test]
fn an_arc_leaving_a_corner_near_a_leaning_face_is_cut_where_it_crosses_it() {
    let doc = Document::default();
    let mut failed = Vec::new();
    for (lean, tip, x0) in [
        (0.1, 2e-5, 0.0),
        (0.05, 2e-5, 0.0),
        (0.1, 5e-5, 0.0),
        (0.05, 5e-5, 2000.0),
        (0.05, 1.5e-4, 0.0),
        (0.1, 2e-5, 2000.0),
    ] {
        let ([disc, block], [whole, common]) = bodies(lean, tip, x0, doc);
        let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let (disc_net, block_net) = (twin(&disc), twin(&block));
        let (first, last) = (whole - common, 60.0 - common);
        let all = 60.0 + whole - common;
        for (name, a, b, op, want, count) in [
            (
                "union",
                &disc,
                &block,
                BooleanOp::Union,
                all,
                Some([10, 21, 14]),
            ),
            (
                "union, block first",
                &block,
                &disc,
                BooleanOp::Union,
                all,
                Some([10, 21, 14]),
            ),
            (
                "disc less block",
                &disc,
                &block,
                BooleanOp::Subtract,
                first,
                Some([5, 9, 6]),
            ),
            (
                "block less disc",
                &block,
                &disc,
                BooleanOp::Subtract,
                last,
                Some([8, 15, 10]),
            ),
            (
                "common",
                &disc,
                &block,
                BooleanOp::Intersect,
                common,
                Some([3, 3, 2]),
            ),
            (
                "common, block first",
                &block,
                &disc,
                BooleanOp::Intersect,
                common,
                Some([3, 3, 2]),
            ),
            (
                "disc a net, union",
                &disc_net,
                &block,
                BooleanOp::Union,
                all,
                None,
            ),
            (
                "disc a net, less block",
                &disc_net,
                &block,
                BooleanOp::Subtract,
                first,
                None,
            ),
            (
                "disc a net, common",
                &disc_net,
                &block,
                BooleanOp::Intersect,
                common,
                None,
            ),
            (
                "block a net, union",
                &disc,
                &block_net,
                BooleanOp::Union,
                all,
                None,
            ),
            (
                "block a net, less disc",
                &block_net,
                &disc,
                BooleanOp::Subtract,
                last,
                None,
            ),
            (
                "block a net, common",
                &disc,
                &block_net,
                BooleanOp::Intersect,
                common,
                None,
            ),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let at = format!("lean {lean}, tip {tip:e}, x {x0}, {proofs:?}, {name}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let body = match boolean(a, b, op, &mut cx) {
                    Ok(done) => done.body,
                    Err(e) => {
                        failed.push(format!("{at}: {e:?}").chars().take(400).collect());
                        continue;
                    }
                };
                let got = [
                    body.faces().count(),
                    body.edges().count(),
                    body.vertices().count(),
                ];
                if count.is_some_and(|c| c != got) {
                    failed.push(format!("{at}: {got:?}, want {count:?}"));
                }
                let volume = scx_mass::volume(
                    &body,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                if (volume - want).abs() > 1e-10 {
                    failed.push(format!("{at}: volume {volume}, want {want}"));
                }
                let proved = Settings::new();
                let mut cx = Cx::new(&doc, &proved, &mut scratch, &stop, &NoTrace);
                let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
                if !report.is_clean() || !report.undecided.is_empty() {
                    failed.push(
                        format!("{at}: {:?} undecided {:?}", report.list, report.undecided)
                            .chars()
                            .take(500)
                            .collect(),
                    );
                }
            }
        }
    }
    assert!(
        failed.is_empty(),
        "{} failed\n{}",
        failed.len(),
        failed.join("\n")
    );
}
