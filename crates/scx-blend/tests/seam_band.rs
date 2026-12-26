// Written for solidcorex. Apache-2.0.
//! A blend beside a closed face's seam (row LP1-NG1; the pin's `blend_seam_band` tests,
//! #24721 and #24940). The pin turned a cylinder's seam out of a chain's band when the
//! blend failed there; scx's cylinder carries the band across its seam, so the same
//! opening blends alike wherever the pin's seam lies outside the opening. The truth is the
//! twin: the same body with the seam turned to the opening's far side.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Finding, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The plate 40 x 40 x 10, a pin r 3 along -Y from (20, 0, 5), its seam at `seam` degrees
/// from +X toward +Z about it, joined, and a vertical hole r 1 at (20 + dx, -10) cut.
fn cross_hole(seam: f64, dx: f64) -> Brep {
    let doc = Document::default();
    let plate = block(
        &Frame::WORLD,
        [mm(40.0), mm(40.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(
        Point3::new(20.0, 0.0, 5.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(c, 0.0, s),
    )
    .unwrap();
    let pin = cylinder(&frame, mm(3.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let hole_frame = Frame::new(
        Point3::new(20.0 + dx, -10.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = cylinder(&hole_frame, mm(1.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| {
        let joined = boolean(&plate, &pin, BooleanOp::Union, cx).unwrap().body;
        boolean(&joined, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The edges of the stand-in's top opening: on the pin r 3 about (20, y, 5) and the hole
/// r 1 about (20 + dx, -10, z), above the pin's axis (sampled).
fn opening(b: &Brep, dx: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=16).all(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 16.0;
                let p = curve.point(t);
                let on_pin = (fmath::hypot(p.x - 20.0, p.z - 5.0) - 3.0).abs() < 1e-5;
                let on_hole = (fmath::hypot(p.x - 20.0 - dx, p.y + 10.0) - 1.0).abs() < 1e-5;
                on_pin && on_hole && p.z > 5.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `size` and `section` on every edge of the opening of `cross_hole(seam, dx)`; the
/// result's volume and face count. The body is not checked further: each blend here costs
/// about 4 s in the dev profile and a full check about as much again, and agreeing with the
/// twin to 1e-9 in volume and in faces is the property under test.
fn blend_opening(seam: f64, dx: f64, size: Size, section: Section) -> (f64, usize) {
    let b = cross_hole(seam, dx);
    let edges = opening(&b, dx);
    assert!(!edges.is_empty(), "seam {seam}: no opening");
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges,
            size,
            section,
        }];
        let out = blend_with(&b, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("seam {seam} dx {dx}: {e:?}"))
            .done
            .body;
        (vol(&out), out.faces().len())
    })
}

/// The seams (degrees) where the opening of a hole `dx` off the pin's axis meets the pin's
/// top, and the twin's seam: the middle of the far side.
fn opening_span(dx: f64) -> (f64, f64, f64) {
    let low = fmath::acos((dx + 1.0) / 3.0).to_degrees();
    let high = fmath::acos((dx - 1.0) / 3.0).to_degrees();
    (low, high, 0.5 * (low + high) - 180.0)
}

fn assert_twin(got: (f64, usize), twin: (f64, usize), what: &str) {
    assert_eq!(got.1, twin.1, "{what}: faces");
    let rel = (got.0 - twin.0).abs() / twin.0;
    assert!(
        rel < 1e-9,
        "{what}: volume {} against the twin's {}",
        got.0,
        twin.0
    );
}

/// The pin's `round_beside_the_seam_equals_twin`: the seam at 35.12 degrees, beside the
/// opening of a hole 0.5 off the axis, rounded r 0.6.
#[test]
fn round_beside_the_seam_equals_twin() {
    let (low, _, twin_seam) = opening_span(0.5);
    assert!(35.12 < low);
    let section = Section::Circle;
    let twin = blend_opening(twin_seam, 0.5, Size::Radius(mm(0.6)), section);
    let got = blend_opening(35.12, 0.5, Size::Radius(mm(0.6)), section);
    assert_twin(got, twin, "round r 0.6");
}

/// The pin's chamfer twin: the seam at 35.12 degrees, a hole 1 off the axis, chamfered 0.3.
#[test]
fn chamfer_beside_the_seam_equals_twin() {
    let (low, _, twin_seam) = opening_span(1.0);
    assert!(35.12 < low);
    let size = Size::Chamfer(Chamfer::Equal(mm(0.3)));
    let twin = blend_opening(twin_seam, 1.0, size.clone(), Section::Chord);
    let got = blend_opening(35.12, 1.0, size, Section::Chord);
    assert_twin(got, twin, "chamfer 0.3");
}

/// The pin's centred sweep (seams 56 to 124 against -90): a hole on the pin's axis rounded
/// r 0.5 with the seam just beside the opening builds the body with the seam opposite
/// (#24940: the pin turned only on a failure, and scx never needs to). One seam stands for
/// the sweep; the rest built alike when probed (60, 64, 68, 112 to 124).
#[test]
fn centred_sweep_equals_twin() {
    let (low, _, _) = opening_span(0.0);
    let twin = blend_opening(-90.0, 0.0, Size::Radius(mm(0.5)), Section::Circle);
    let seam = 68.0;
    assert!(seam < low);
    let got = blend_opening(seam, 0.0, Size::Radius(mm(0.5)), Section::Circle);
    assert_twin(got, twin, "seam 68");
}

/// #24554 (the pin's `seam_pieces`): the seam at 60.001 degrees cuts the opening of a hole
/// 0.5 off the axis into three edges, two of them 0.0095 long, which a round r 0.6 cannot
/// blend apart (the trace folds). The seam is turned off the chain, the pieces joined, and
/// the round builds as the twin's.
#[test]
fn a_seam_through_the_opening_turns_off_its_short_pieces() {
    let (_, _, twin_seam) = opening_span(0.5);
    let section = Section::Circle;
    let twin = blend_opening(twin_seam, 0.5, Size::Radius(mm(0.6)), section);
    let got = blend_opening(60.001, 0.5, Size::Radius(mm(0.6)), section);
    assert_twin(got, twin, "seam 60.001");
}

/// The seam at 60.0001 degrees touches the opening at one vertex, the opening one closed
/// edge there; blended across it, the round loops on the pin's face. The seam is turned
/// off the opening, and the round builds as the twin's.
#[test]
fn a_seam_touching_the_opening_turns_off_it() {
    let (_, _, twin_seam) = opening_span(0.5);
    let section = Section::Circle;
    let twin = blend_opening(twin_seam, 0.5, Size::Radius(mm(0.6)), section);
    let got = blend_opening(60.0001, 0.5, Size::Radius(mm(0.6)), section);
    assert_twin(got, twin, "seam 60.0001");
}

/// The edge of `b` through `at` (sampled to 1e-6).
fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4096).any(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
                (curve.point(t) - at).length() < 1e-3
            })
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

/// The unit tangent of `e` at its end `end` (0 start, 1 end), along the edge (central
/// difference).
fn end_tangent(b: &Brep, e: EdgeId, end: usize) -> Vec3 {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return Vec3::new(0.0, 0.0, 0.0);
    };
    let h = 1e-6 * (interval.max() - interval.min());
    let t = if end == 0 {
        interval.min() + h
    } else {
        interval.max() - h
    };
    (curve.point(t + h) - curve.point(t - h))
        .normalized()
        .unwrap()
        .as_vec()
}

/// `pick` and the edges that run on from it tangent within `degrees` at shared vertices.
fn tangent_chain(b: &Brep, pick: EdgeId, degrees: f64) -> Vec<EdgeId> {
    let cos = fmath::sin_cos(degrees.to_radians()).1;
    let mut chain = vec![pick];
    let mut i = 0;
    while i < chain.len() {
        let e = chain[i];
        let ends = b.edge(e).unwrap().ends();
        for (k, v) in ends.into_iter().enumerate() {
            let out = end_tangent(b, e, k) * if k == 1 { 1.0 } else { -1.0 };
            for n in b.edges() {
                if chain.contains(&n.id()) {
                    continue;
                }
                for (m, w) in n.ends().into_iter().enumerate() {
                    if w != v {
                        continue;
                    }
                    let on = end_tangent(b, n.id(), m) * if m == 0 { 1.0 } else { -1.0 };
                    if out.dot(on) > cos {
                        chain.push(n.id());
                    }
                }
            }
        }
        i += 1;
    }
    chain
}

/// #24782: a cut swept along a line, a quarter turn and a line out through a cylinder's
/// wall rounds r 0.25 alike wherever the cylinder's seam lies against the cut (the pin's
/// `a_swept_cut_rounds_at_the_cylinder_seam`, its truths: the cut part 6128.769529474,
/// rounded 6128.069499031). The cut and the round build to the pin's volumes at every
/// placement: the round's rail on the stock, far off the sharp edge, runs past the cut's
/// corner and ends where it crosses the roof's cone continued (row PF541).
#[test]
fn a_swept_cut_rounds_at_the_cylinder_seam() {
    swept_cut_rounds(Case::Volume);
}

/// #24782's other half: the stock's seam stays where it was given. With the seam at 0
/// degrees, in the cut's window, it is cut where its ruling crosses the window's edges
/// and the round's rail, the window's loop merged into the seam's, as the pin's `turn_seam`
/// back does. The body checks clean.
#[test]
fn a_swept_cut_round_keeps_the_cylinder_seam() {
    swept_cut_rounds(Case::Checked);
}

/// Row `PF9237`: the same on the part's NURBS twin. With the seam at 0 the cut parts it in two, and a
/// piece ends beside the window's upright edge, nearer it than the round's setback, on the window's
/// side: the rail, on the other, does not meet it. The net unrolled for it no longer stood for the
/// cylinder, and the body had a pair of faces nothing decided.
#[test]
fn a_swept_cut_rounds_at_the_seam_of_a_cylinders_net() {
    swept_cut_rounds(Case::Net);
}

/// What [`swept_cut_rounds`] asks of each rounded cut.
#[derive(Clone, Copy, PartialEq)]
enum Case {
    /// Its volume.
    Volume,
    /// And its seam in place, and its check clean.
    Checked,
    /// Of the part's NURBS twin: its volume, and its check decided and clean.
    Net,
}

fn swept_cut_rounds(case: Case) {
    use core::f64::consts::FRAC_PI_2;
    use scx_make::{Path, PathFrame, Piece, Shape, sweep};
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    let doc = Document::default();
    // the pin's placements; on the stock's net, those whose window's edges the seam does not cut (cut
    // there, the net refuses `PastFace`)
    let placements: &[(f64, f64)] = match case {
        Case::Volume | Case::Checked => &[
            (0.0, 10.0),
            (0.0, 0.0),
            (0.0, 5.0),
            (90.0, 0.0),
            (90.0, 90.0),
            (90.0, 95.0),
        ],
        Case::Net => &[(0.0, 10.0), (90.0, 0.0)],
    };
    for &(seam, angle) in placements {
        let (seam_sin, seam_cos) = fmath::sin_cos(seam.to_radians());
        let (sin, cos) = fmath::sin_cos(angle.to_radians());
        let rot = |x: f64, y: f64, z: f64| Point3::new(cos * x - sin * y, sin * x + cos * y, z);
        let rotv = |x: f64, y: f64, z: f64| Vec3::new(cos * x - sin * y, sin * x + cos * y, z);
        let stock_frame = Frame::new(
            Point3::new(0.0, 0.0, -20.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(seam_cos, seam_sin, 0.0),
        )
        .unwrap();
        let stock = cylinder(
            &stock_frame,
            mm(10.0),
            mm(20.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // The profile in the plane x = 0 at the path's start (0, 0, -12): its x the world's
        // +Y and its y the world's +Z, so (y, z + 12).
        let corners = [
            [1.25, 1.5],
            [-1.25, 1.5],
            [-1.25, 5.75],
            [0.0, 7.0],
            [1.25, 5.75],
        ];
        let segments: Vec<Segment> = corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .map(|(&a, &b)| Segment::line(Point2::from(a), Point2::from(b)))
            .collect();
        let profile = Region::new(segments, Vec::new(), doc.resolution()).unwrap();
        let plane = Frame::new(
            rot(0.0, 0.0, -12.0),
            rotv(1.0, 0.0, 0.0),
            rotv(0.0, 1.0, 0.0),
        )
        .unwrap();
        let pieces = [
            Piece::Line {
                from: rot(0.0, 0.0, -12.0),
                to: rot(7.25, 0.0, -12.0),
            },
            Piece::Arc {
                centre: rot(7.25, -1.5, -12.0),
                axis: Vec3::new(0.0, 0.0, -1.0).normalized().unwrap(),
                start: rot(7.25, 0.0, -12.0),
                angle: FRAC_PI_2,
            },
            Piece::Line {
                from: rot(8.75, -1.5, -12.0),
                to: rot(8.75, -9.5, -12.0),
            },
        ];
        let path = Path::new(&pieces, doc.resolution()).unwrap();
        let cut = sweep(
            &profile,
            &plane,
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let part = with_cx(|cx| boolean(&stock, &cut, BooleanOp::Subtract, cx).unwrap().body);
        let cut_volume = vol(&part);
        assert!(
            (cut_volume - 6_128.769_529_474).abs() < 1e-5,
            "cut at {angle}: {cut_volume}"
        );
        let part = match case {
            Case::Net => scx_bodyq::nurbs_twin(&part, &[]).unwrap().body,
            Case::Volume | Case::Checked => part,
        };
        let pick = edge_at(&part, rot(9.951_362_435, -0.985_081_565, -8.0));
        let edges = tangent_chain(&part, pick, 2.0);
        let made = with_cx(|cx| {
            let asks = [BlendAsk {
                edges,
                size: Size::Radius(mm(0.25)),
                section: Section::Circle,
            }];
            blend_with(&part, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("round at {angle} with the seam at {seam}: {e:?}"))
                .done
                .body
        });
        let rounded = vol(&made);
        assert!(
            (rounded - 6_128.069_499_031).abs() < 1e-5,
            "round at {angle} with the seam at {seam}: {rounded}"
        );
        if case == Case::Volume {
            continue;
        }
        // The put-back adds no finding. The round's corner vertex is wide at every placement,
        // the seam's in the window or not (blend-solver slice 13: a follow-up to PF541), so
        // only findings at a vertex wider than a millimetre are let through.
        let wide: Vec<_> = made
            .vertices()
            .filter(|v| v.accuracy().is_some_and(|a| a.acc.length().mm() > 1.0))
            .map(scx_brep::Vertex::id)
            .collect();
        let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
        for f in &report.list {
            let at_wide = match f {
                Finding::WideVertex { vertex, .. } => wide.contains(vertex),
                Finding::VerticesWithinCoincidence { a, b, .. } => {
                    wide.contains(a) || wide.contains(b)
                }
                _ => false,
            };
            assert!(at_wide, "{seam} {angle}: {f:?}");
        }
        assert!(
            report.undecided.is_empty(),
            "{seam} {angle}: {:?}",
            report.undecided
        );
        if case == Case::Net {
            continue;
        }

        // The stock's seam: an edge used twice by one face, on r 10, at `seam` degrees.
        let mut stock_seams = 0;
        for e in made.edges() {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            if faces.len() != 2 || faces[0] != faces[1] {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let middle = curve.point(0.5 * (interval.min() + interval.max()));
            if (fmath::hypot(middle.x, middle.y) - 10.0).abs() < 1e-7 {
                assert!((middle.x - 10.0 * seam_cos).abs() < 1e-7, "{seam} {angle}");
                assert!((middle.y - 10.0 * seam_sin).abs() < 1e-7, "{seam} {angle}");
                stock_seams += 1;
            }
        }
        assert!(stock_seams > 0, "the stock's seam at {seam}");
    }
}

/// A cylinder r 15 along X (x -30 to 30), its seam at `xseam` degrees about X from +Y toward
/// +Z, joined with a cylinder r 10 along Z (z -30 to 30), its seam at `zseam` degrees about Z
/// from +X (the pin's `crossed_cylinders`). The two intersection curves are mirror images
/// under z -> -z. The X seam at 90 crosses the top one at (+-10, 0, 15), at -90 the bottom
/// one, at 0 neither; the Z seam puts each curve's vertex at its angle (#25530).
fn crossed_cylinders(xseam: f64, zseam: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(xseam.to_radians());
    let along_x = Frame::new(
        Point3::new(-30.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, c, s),
    )
    .unwrap();
    let x = cylinder(&along_x, mm(15.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (s, c) = fmath::sin_cos(zseam.to_radians());
    let along_z = Frame::new(
        Point3::new(0.0, 0.0, -30.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let z = cylinder(&along_z, mm(10.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&x, &z, BooleanOp::Union, cx).unwrap().body)
}

/// The pin's `a_blend_across_the_other_cylinders_seam_equals_its_twin` (#25530): a blend of
/// the crossed cylinders' intersection curve is the same solid wherever either cylinder's seam
/// lies: across the curve, splitting it, or at another point of it. Before #25530 the pin
/// measured a chamfer 1 at the middle its seam's vertices placed, and with the X seam across
/// the curve or the Z seam at 90 or 45 it added 84.48 or 33.82 mm3 against 16.92. A closed
/// chamfer chain is now measured where its wedge is narrowest along it, which no seam moves.
/// The twin is the volume with both seams off the curves; the faces are not compared, as the
/// pieces a seam's vertex cuts the curve into each take a face.
#[test]
fn a_blend_across_the_other_cylinders_seam_equals_its_twin() {
    // the curves' points at 20 degrees about Z, off every seam placed below
    let (s, c) = fmath::sin_cos(20f64.to_radians());
    let (c, s) = (10.0 * c, 10.0 * s);
    let h = (225.0 - s * s).sqrt();
    let (top, bottom) = (Point3::new(c, s, h), Point3::new(c, s, -h));
    let blended = |b: &Brep, at: Point3, size: Size| {
        let section = match size {
            Size::Chamfer(_) => Section::Chord,
            _ => Section::Circle,
        };
        with_cx(|cx| {
            let asks = [BlendAsk {
                edges: vec![nearest_edge(b, at)],
                size,
                section,
            }];
            blend_with(b, &asks, &BlendOptions::default(), cx).map(|o| vol(&o.done.body))
        })
    };
    for size in [
        Size::Chamfer(Chamfer::Equal(mm(1.0))),
        Size::Radius(mm(1.0)),
    ] {
        let plain = crossed_cylinders(0.0, 0.0);
        let given = vol(&plain);
        let reference = blended(&plain, top, size.clone()).unwrap();
        let mut failed = Vec::new();
        for (xseam, zseam, at) in [
            (0.0, 0.0, bottom),
            (90.0, 0.0, top),
            (90.0, 0.0, bottom),
            (-90.0, 0.0, bottom),
            (-90.0, 0.0, top),
            (0.0, 90.0, top),
            (0.0, 45.0, bottom),
            (90.0, 45.0, top),
        ] {
            let b = crossed_cylinders(xseam, zseam);
            match blended(&b, at, size.clone()) {
                Ok(got) if (got - reference).abs() < 1e-7 * reference => {}
                Ok(got) => failed.push(format!(
                    "seams {xseam}, {zseam} at z {:.3}: added {:.4} against {:.4}",
                    at.z,
                    got - given,
                    reference - given,
                )),
                Err(e) => failed.push(format!("seams {xseam}, {zseam} at z {:.3}: {e}", at.z)),
            }
        }
        assert!(failed.is_empty(), "{size:?}: {failed:#?}");
    }
}

/// The edge of `b` nearest `at`, sampled finely enough to tell the crossed cylinders' edges
/// apart (they are 5 mm or more from each other near the points asked).
fn nearest_edge(b: &Brep, at: Point3) -> EdgeId {
    let gap = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=4096).fold(f64::INFINITY, |least, i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4096.0;
            least.min((curve.point(t) - at).length())
        })
    };
    let (e, d) = b
        .edges()
        .map(|e| (e.id(), gap(&e)))
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap();
    assert!(d < 0.05, "no edge near {at:?}: {d}");
    e
}

/// Rows `PF520`, `PF521`, `PF540` (LP1-NG1 sweep, refused when found, building on main by
/// 12-05): a hole 1 off the axis rounded r 0.4 at seam -110.905 (`RailOff` then) gives the
/// volume of the seams around it; a hole 0.5 off chamfered 0.8 (`Trace Stalled` / `Rail
/// Order` at every seam then) gives one volume at seams 35.12 and -145; and the hole 0.5 off
/// rounded r 0.6 with the seam at 99.5938, cutting the opening near its side (`Rail
/// NoSeries` on the joined edge then), gives its twin's volume
/// (`round_beside_the_seam_equals_twin`, 16545.830181382). Each with the opening's 10 faces.
#[test]
fn seams_that_failed_the_sweep_build_at_their_neighbours_volume() {
    let near = blend_opening(-110.905, 1.0, Size::Radius(mm(0.4)), Section::Circle);
    assert_twin(near, (16_547.377_661_362, 10), "PF520 seam -110.905");
    let chamfer = Size::Chamfer(Chamfer::Equal(mm(0.8)));
    let a = blend_opening(35.12, 0.5, chamfer.clone(), Section::Chord);
    let b = blend_opening(-145.0, 0.5, chamfer, Section::Chord);
    assert_twin(a, b, "PF521 chamfer 0.8");
    let side = blend_opening(99.5938, 0.5, Size::Radius(mm(0.6)), Section::Circle);
    assert_twin(side, (16_545.830_181_382, 10), "PF540 seam 99.5938");
}

/// The pin's `radial_hole` (solidcore#3474): a cylinder r 10 about +Z from 0 to `height`, its
/// seam the line at +X (y = 0), with a blind radial hole r 2 at each of `zs`, from 4 outside
/// the wall in to 6 from the axis, the hole's axis turned `turn` degrees about +Z from +X and
/// `off` to its left, its own seam at its bottom. At `turn` 0 and `off` 2 + 1e-5 the hole's
/// wall passes 1e-5 from the seam: the cut leaves the mouth touching the seam, split there in
/// two, the seam in two there too. The same hole a quarter turn round is the same solid, its
/// seam far from the hole.
fn radial_hole(turn: f64, off: f64, height: f64, zs: &[f64]) -> Brep {
    let doc = Document::default();
    let mut body = cylinder(
        &Frame::WORLD,
        mm(10.0),
        mm(height),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (s, c) = fmath::sin_cos(turn.to_radians());
    for &z in zs {
        let frame = Frame::new(
            Point3::new(6.0 * c - off * s, 6.0 * s + off * c, z),
            Vec3::new(c, s, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let tool = cylinder(&frame, mm(2.0), mm(8.0), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        body = with_cx(|cx| boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body);
    }
    body
}

/// The mouth of [`radial_hole`]'s hole at height `z`: its edges between the cylinder r 10 and
/// the hole's wall, the top piece (through the top of the mouth, where the wall at `z` + 2
/// meets the cylinder) first.
fn mouth(b: &Brep, turn: f64, off: f64, z: f64) -> Vec<EdgeId> {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let x = (100.0 - off * off).sqrt();
    let top = nearest_edge(b, Point3::new(x * c - off * s, x * s + off * c, z + 2.0));
    let (tc, tf) = (b.edge(top).unwrap(), |e: &scx_brep::Edge<'_>| {
        let mut on: Vec<_> = e.fins().map(|f| f.face).collect();
        on.sort_unstable();
        on
    });
    let mut out = vec![top];
    out.extend(
        b.edges()
            .filter(|e| e.id() != top && tf(e) == tf(&tc))
            .map(scx_brep::Edge::id),
    );
    out
}

/// `size` and `section` on each of `asks`' edges (one ask a list) of `b`: the volume and
/// the face, edge and vertex counts of the body, which with `checked` checks without a
/// finding. A check costs about ten times the blend here (2 to 17 s in the test profile), so
/// one body under test a kind is checked: the others are compared by volume and counts with
/// it or with the twins, as the pin compares them.
fn blended_counts(
    b: &Brep,
    asks: &[(Vec<EdgeId>, Size, Section)],
    checked: bool,
) -> Result<(f64, [usize; 3]), String> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|(edges, size, section)| BlendAsk {
            edges: edges.clone(),
            size: size.clone(),
            section: *section,
        })
        .collect();
    let out = with_cx(|cx| blend_with(b, &asks, &BlendOptions::default(), cx))
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    if checked {
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        if let Some(f) = report.list.first() {
            return Err(format!("{f:?}"));
        }
    }
    Ok((
        vol(&out),
        [
            out.faces().len(),
            out.edges().count(),
            out.vertices().count(),
        ],
    ))
}

/// The two kinds the pin's #3474 tests take: a round and an equal chamfer of `size`.
fn kinds(size: f64) -> [(&'static str, Size, Section); 2] {
    [
        ("round", Size::Radius(mm(size)), Section::Circle),
        (
            "chamfer",
            Size::Chamfer(Chamfer::Equal(mm(size))),
            Section::Chord,
        ),
    ]
}

/// The pin's `a_blend_on_a_hole_s_mouth_a_hair_off_the_seam_equals_its_twin`
/// (solidcore#3474, the pin's `seam_pieces::seam_touch`): a round or chamfer of 0.3 on the
/// mouth of a blind radial hole whose wall passes 1e-5 from the cylinder's seam builds the
/// solid its twin a quarter turn round builds: a body with the twin's counts (faces, edges,
/// vertices) and volume, which checks clean. The mouth touches the seam, split there in two,
/// and is picked by its top piece alone (run on into the other across the hole's own seam,
/// #2864) or by both. The seam is turned off the mouth and the pieces joined; blended across
/// the touch, each side's blend loops on the cylinder (`Loop`).
#[test]
fn a_blend_on_a_hole_s_mouth_a_hair_off_the_seam_equals_its_twin() {
    let off = 2.0 + 1e-5;
    let mut failed = Vec::new();
    for (name, size, section) in kinds(0.3) {
        let twin = radial_hole(90.0, off, 20.0, &[10.0]);
        let picked = mouth(&twin, 90.0, off, 10.0);
        assert_eq!(picked.len(), 1, "the twin's mouth is one closed edge");
        let reference = blended_counts(&twin, &[(picked, size.clone(), section)], false)
            .unwrap_or_else(|e| panic!("{name} on the twin a quarter turn round: {e}"));
        let body = radial_hole(0.0, off, 20.0, &[10.0]);
        let both = mouth(&body, 0.0, off, 10.0);
        assert_eq!(both.len(), 2, "the mouth's pieces");
        // the body is checked once a kind, picked by both pieces
        for (picks, checked) in [(vec![both[0]], false), (both.clone(), true)] {
            match blended_counts(&body, &[(picks.clone(), size.clone(), section)], checked) {
                Ok(got)
                    if (got.0 - reference.0).abs() < 1e-7 * reference.0 && got.1 == reference.1 => {
                }
                Ok(got) => failed.push(format!(
                    "{name} on {picks:?}: {got:?} against the twin's {reference:?}"
                )),
                Err(e) => failed.push(format!("{name} on {picks:?}: {e}")),
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// Row `PF2274` (the pin's `seam_turn::join_at`, its `delete_topological_vertex_joining`;
/// the pin test's own body, case `pt-27a2c0d4`): [`a_blend_on_a_hole_s_mouth_a_hair_off_the_seam_equals_its_twin`]
/// with the mouth's two pieces on two curve values, as the pin's body carries them (two
/// intersection curves the touch split), not one. The second piece's curve is the same
/// curve with a knot inserted, so the solid is unchanged and the twin's volume and counts
/// are still its truth. The seam turn joins the pieces across two curves where they run on
/// G1 ([`scx_brep::Draft::join_curves_at`]), as the pin joins them, and the blend then
/// builds the twin's solid, which checks clean; with the pieces left apart the round's
/// joint at the touch stood 5e-3 off its rib and was refused (`Unbounded`).
#[test]
fn a_hole_s_mouth_pieces_on_two_curves_join_across_the_seam_turn() {
    let off = 2.0 + 1e-5;
    let doc = Document::default();
    let mut failed = Vec::new();
    for (name, size, section) in kinds(0.3) {
        let twin = radial_hole(90.0, off, 20.0, &[10.0]);
        let picked = mouth(&twin, 90.0, off, 10.0);
        let reference = blended_counts(&twin, &[(picked, size.clone(), section)], false)
            .unwrap_or_else(|e| panic!("{name} on the twin a quarter turn round: {e}"));
        let body = radial_hole(0.0, off, 20.0, &[10.0]);
        let both = mouth(&body, 0.0, off, 10.0);
        assert_eq!(both.len(), 2, "the mouth's pieces");
        let mut draft = body.edit();
        let g = draft.edge_mut(both[1]).unwrap();
        let EdgeShape::Curve { curve, interval } = &mut g.shape else {
            panic!("the second piece has a curve");
        };
        let scx_curve::Curve::Nurbs(n) = curve else {
            panic!("the mouth's pieces are B-spline curves: {curve:?}");
        };
        let d = n.domain();
        let at = d.min() + 0.37 * (d.max() - d.min());
        *curve = scx_curve::Curve::Nurbs(std::sync::Arc::new(n.insert_knot(at, 1).unwrap()));
        let _ = interval;
        let (body, _) = draft.finish(&doc).unwrap();
        let curve_of = |e: EdgeId| match body.edge(e).unwrap().shape() {
            EdgeShape::Curve { curve, .. } => curve.clone(),
            EdgeShape::Collapsed => panic!("collapsed"),
        };
        assert_ne!(curve_of(both[0]), curve_of(both[1]), "two curve values");
        match blended_counts(&body, &[(both.clone(), size.clone(), section)], true) {
            Ok(got) if (got.0 - reference.0).abs() < 1e-7 * reference.0 && got.1 == reference.1 => {
            }
            Ok(got) => failed.push(format!("{name}: {got:?} against the twin's {reference:?}")),
            Err(e) => failed.push(format!("{name}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's `a_seam_turn_leaves_a_touching_mouth_s_pieces_of_two_sizes_apart`
/// (solidcore#3474): two of [`radial_hole`]'s holes at z 8 and z 22 of a cylinder r 10, h 30,
/// both walls 1e-5 from its seam, so that both mouths touch the seam. A round or chamfer on
/// the first mouth at 0.3 and on the second mouth's two pieces at 0.3 and 0.5 is refused or
/// keeps both sizes: its body is neither the one with the second mouth at 0.3 all round nor
/// the one at 0.5, which both build. Turning the seam off the first mouth joins the pieces at
/// every vertex the seam ended at, and an edge joined of two pieces takes one size.
#[test]
fn a_seam_turn_leaves_a_touching_mouth_s_pieces_of_two_sizes_apart() {
    let off = 2.0 + 1e-5;
    let body = radial_hole(0.0, off, 30.0, &[8.0, 22.0]);
    let [first, other] = [8.0, 22.0].map(|z| mouth(&body, 0.0, off, z));
    assert_eq!(
        (first.len(), other.len()),
        (2, 2),
        "each mouth in two pieces"
    );
    let mut failed = Vec::new();
    for ((name, at3, section), (_, at5, _)) in kinds(0.3).into_iter().zip(kinds(0.5)) {
        // the second mouth's pieces at `second`, one ask a size
        let blended_at = |second: [&Size; 2]| {
            let mut asks = vec![(first.clone(), at3.clone(), section)];
            if second[0] == second[1] {
                asks.push((other.clone(), second[0].clone(), section));
            } else {
                asks.push((vec![other[0]], second[0].clone(), section));
                asks.push((vec![other[1]], second[1].clone(), section));
            }
            blended_counts(&body, &asks, false)
        };
        // the second mouth at one size all round: both mouths' seams are turned off the chain
        let all = [&at3, &at5].map(|one| {
            let got = blended_at([one, one]);
            if let Err(e) = &got {
                failed.push(format!(
                    "{name} with the second mouth at {one:?} all round: {e}"
                ));
            }
            got
        });
        let Ok(mixed) = blended_at([&at3, &at5]) else {
            continue;
        };
        for got in all.into_iter().flatten() {
            if (mixed.0 - got.0).abs() < 1e-7 * got.0 && mixed.1 == got.1 {
                failed.push(format!(
                    "{name}: the second mouth at 0.3 and 0.5 built {mixed:?}, as at one size"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The seam of the pin's wall face (the edge it uses twice) in `b`: its pieces, each a line
/// on the wall (the face whose surface is a cylinder or cone about the pin's axis).
fn wall_seam_pieces(b: &Brep) -> Vec<EdgeId> {
    let wall = b
        .faces()
        .find(|f| match f.surface() {
            scx_surface::Surface::Cylinder(c) => c.frame().origin() == Point3::new(20.0, 0.0, 5.0),
            scx_surface::Surface::Cone(c) => c.frame().origin() == Point3::new(20.0, 0.0, 5.0),
            _ => false,
        })
        .expect("the pin's wall");
    let used: Vec<EdgeId> = wall.uses().map(|u| u.edge().id()).collect();
    let mut twice: Vec<EdgeId> = used
        .iter()
        .copied()
        .filter(|e| used.iter().filter(|x| *x == e).count() == 2)
        .collect();
    twice.sort_unstable();
    twice.dedup();
    twice
}

/// `cross_hole`'s part with the pin a frustum r 3 at the plate to r `far` at its end (a
/// cylinder at `far` 3), its seam at `seam`, and a centred hole; the round r 0.5 of the
/// opening's top edge, beside the seam, where the band's rail on the wall crosses the seam's
/// ruling. Row `PF2138`: the seam is cut across the rail's hole (as the pin's `seams_back`
/// turns its seam back), so no edge of the wall crosses another, and the seam is in two
/// pieces either side of the band.
fn round_across_the_seam(far: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let plate = block(
        &Frame::WORLD,
        [mm(40.0), mm(40.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(
        Point3::new(20.0, 0.0, 5.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(c, 0.0, s),
    )
    .unwrap();
    let pin = scx_make::cone(
        &frame,
        [mm(3.0), mm(far)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let hole_frame = Frame::new(
        Point3::new(20.0, -10.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = cylinder(&hole_frame, mm(1.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = with_cx(|cx| {
        let joined = boolean(&plate, &pin, BooleanOp::Union, cx).unwrap().body;
        boolean(&joined, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    assert_eq!(wall_seam_pieces(&b).len(), 1, "the input's seam is whole");
    // the opening's +Y point, on the wall's top: its radius there
    let r = 3.0 - 9.0 / 20.0 * (3.0 - far);
    let e = nearest_edge(&b, Point3::new(20.0, -9.0, 5.0 + r));
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        }];
        blend_with(&b, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("far {far} seam {seam}: {e:?}"))
            .done
            .body
    })
}

/// Row `PF2138` on the pin's cylinder (the pin's `round_r0_5_of_a_centred_hole_beside_the_
/// pins_seam_equals_its_twin`, seam 112): the band's rail crossed the whole seam, a face whose
/// edges crossed (the check's `LoopsCross`); cut there, the wall's edges cross nowhere, and
/// the body is the twin's (`centred_sweep_equals_twin`).
#[test]
fn a_round_across_a_cylinder_s_seam_cuts_the_seam_across_its_rail() {
    let out = round_across_the_seam(3.0, 112.0);
    assert_eq!(
        wall_seam_pieces(&out).len(),
        2,
        "the seam either side of the band"
    );
    let report = with_cx(|cx| scx_check::loops_cross(&out, cx)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    let twin = blend_opening(-90.0, 0.0, Size::Radius(mm(0.5)), Section::Circle);
    assert_twin((vol(&out), out.faces().len()), twin, "seam 112");
}

/// Row `PF2138` on a frustum (the pin's `round_of_a_hole_through_a_cone_beside_its_seam_
/// refuses_as_on_main`, seam 56): the pin refuses (its turned cone builds an invalid blend,
/// so it takes no turn and its rail fails at the seam); scx's band runs across the seam,
/// which is cut across the rail as on the cylinder, and the wall's edges cross nowhere.
#[test]
fn a_round_across_a_cone_s_seam_cuts_the_seam_across_its_rail() {
    let out = round_across_the_seam(2.0, 56.0);
    assert_eq!(
        wall_seam_pieces(&out).len(),
        2,
        "the seam either side of the band"
    );
    let report = with_cx(|cx| scx_check::loops_cross(&out, cx)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// A ball r 10 at the origin, its frame's `z` up and its seam meridian at `seam` degrees
/// from +X toward +Y, with a blind hole r 1 along +X from the centre, and the round r 0.5 of
/// the hole's mouth on the ball. At seam 7 the meridian passes between the mouth (which
/// reaches 5.74 degrees) and the band's rail on the ball beyond it; at seam 180 it lies on
/// the ball's far side (the twin).
fn round_across_the_ball_s_seam(seam: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let ball = scx_make::sphere(&frame, mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let along_x = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let hole = cylinder(&along_x, mm(1.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&ball, &hole, BooleanOp::Subtract, cx).unwrap().body);
    // the mouth's top point (the hole's own seam runs at y = 1)
    let e = nearest_edge(&b, Point3::new(9.949_874_371_066_2, 0.0, 1.0));
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        }];
        blend_with(&b, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("seam {seam}: {e:?}"))
            .done
            .body
    })
}

/// The seam edges (used twice by one face) of the ball's face.
fn ball_seam_pieces(b: &Brep) -> usize {
    let ball = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
        .expect("the ball's face");
    let used: Vec<EdgeId> = ball.uses().map(|u| u.edge().id()).collect();
    let mut twice: Vec<EdgeId> = used
        .iter()
        .copied()
        .filter(|e| used.iter().filter(|x| *x == e).count() == 2)
        .collect();
    twice.sort_unstable();
    twice.dedup();
    twice.len()
}

/// Row `PF2138` on a sphere (the pin's `seams_back` turns a sphere's seam out of a band and
/// back, its turn back cutting the meridian across the rail: `complete_merged_face_seam`):
/// the band's rail on the ball crossed the whole meridian (the check's `LoopsCross` at two
/// points either side of the mouth); cut there, the ball's edges cross nowhere, the body
/// checks clean, and it is the twin's (seam on the far side), volume and faces.
#[test]
fn a_round_across_a_ball_s_seam_cuts_the_meridian_across_its_rail() {
    let twin = round_across_the_ball_s_seam(180.0);
    assert_eq!(ball_seam_pieces(&twin), 1, "the twin's meridian is whole");
    let out = round_across_the_ball_s_seam(7.0);
    assert_eq!(
        ball_seam_pieces(&out),
        2,
        "the meridian either side of the band"
    );
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_twin(
        (vol(&out), out.faces().len()),
        (vol(&twin), twin.faces().len()),
        "seam 7",
    );
}

/// The pin's `round_of_a_hole_through_a_sphere_beside_its_seam_refuses_as_on_main`: a ball
/// r 5 at the origin, its seam at `seam` degrees from +X toward +Y, less a vertical through
/// hole r 1 at x 2.5, the top opening rounded r 0.5.
fn round_of_the_ball_s_opening(seam: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let ball = scx_make::sphere(&frame, mm(5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let up = Frame::new(
        Point3::new(2.5, 0.0, -10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = cylinder(&up, mm(1.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&ball, &hole, BooleanOp::Subtract, cx).unwrap().body);
    let e = nearest_edge(&b, Point3::new(2.5, 1.0, 4.213_074_886_588_179));
    with_cx(|cx| {
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        }];
        blend_with(&b, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("seam {seam}: {e:?}"))
            .done
            .body
    })
}

/// Row `PF2138` on the pin's ball (docs/12 `hole-round-beside-sphere-or-cone-seam-invalid`):
/// the pin refuses these placements (status 1006; it turns cylinders' seams only); scx
/// builds them (25, 29 and 33 of its 25 to 33 here) at the twin's volume and faces (the seam
/// on the far side), and where the
/// band's rail crosses the meridian the meridian is cut across it, so every body checks
/// clean (each left `LoopsCross` before the sphere's cut).
#[test]
fn the_pins_ball_rounds_beside_its_seam_check_clean_at_the_twins_volume() {
    let twin = round_of_the_ball_s_opening(180.0);
    let twin = (vol(&twin), twin.faces().len());
    // Each body's Full check costs about as much as its blend: the middle placement is
    // checked whole, the others for crossing loops (what the cut changes).
    for seam in [25.0, 29.0, 33.0] {
        let out = round_of_the_ball_s_opening(seam);
        let report = if seam == 29.0 {
            with_cx(|cx| scx_check::check(&out, cx, Scope::Full))
        } else {
            with_cx(|cx| scx_check::loops_cross(&out, cx))
        }
        .unwrap();
        assert!(report.list.is_empty(), "seam {seam}: {:?}", report.list);
        assert_twin(
            (vol(&out), out.faces().len()),
            twin,
            &format!("seam {seam}"),
        );
    }
}

/// The pin's `socket_under_channel` (solidcraft#21939): a 10 x 5 x 10 block at (-5, 0, 0), a
/// channel r 0.9 cut 6 up from (0, -`d`, 5), its seam at `seam` degrees from +X, and a ball
/// r 1 about (0, 0, 5) cut. The channel leaves the face y = 0 at x = +-sqrt(0.81 - d^2) and
/// runs over the socket's top.
fn socket_under_channel(d: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let corner = Frame::new(Point3::new(-5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = block(
        &corner,
        [mm(10.0), mm(5.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let axis = Frame::new(Point3::new(0.0, -d, 5.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let channel = cylinder(&axis, mm(0.9), mm(6.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let centre = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let socket = scx_make::sphere(&centre, mm(1.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| {
        let cut = boolean(&block, &channel, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        boolean(&cut, &socket, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// [`socket_under_channel`]'s channel split along its seam ruling at `seam` degrees, as the
/// pin's Boolean leaves it (scx's carries the channel across its seam as one face): a plane
/// through the channel's axis cuts the channel's face there into its face and the sliver
/// beside the rim's +X end. The plane's other ruling (`seam` + 180) lies outside the block.
fn sliver_split(b: &Brep, d: f64, seam: f64) -> Brep {
    let channel: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(channel.len(), 1, "d {d}: the channel is one face");
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let plane = Frame::new(Point3::new(0.0, -d, 5.0), Vec3::new(-s, c, 0.0), Vec3::Z).unwrap();
    let tool = scx_surface::Surface::Plane(scx_surface::Plane::new(plane));
    let out = with_cx(|cx| split_faces(b, &channel, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body;
    let pieces = out
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .count();
    assert_eq!(pieces, 2, "d {d}: the channel and its sliver");
    out
}

/// The pin's `a_round_ending_beside_a_seam_sliver_equals_its_twin` (solidcraft#21939, the
/// pin's `seam_pieces::splits_beside` at an end of the chain): a round of 0.2 on the socket's
/// rim (its edges on the face y = 0) with the channel's seam at 35.128 degrees. For `d` below
/// 0.9 sin 35.128 = 0.5179 the seam's ruling lies inside the block, just past where the
/// channel leaves the face, and splits the channel into its face and a sliver beside the
/// rim's +X end: at d = 0.5 the sliver's edge on the socket is 0.025 long, and the round's end
/// runs on along the channel past it. A seam is the surface's parameterisation, so the round
/// is the one the same part gives with the channel's seam at 180 degrees, outside the block:
/// the twin's volume (to 1e-9) and counts.
#[test]
fn a_round_ending_beside_a_seam_sliver_equals_its_twin() {
    let rim = |degrees: f64| {
        let (s, c) = fmath::sin_cos(degrees.to_radians());
        Point3::new(c, 0.0, 5.0 + s)
    };
    let pieces = |b: &Brep| {
        let mut edges = Vec::new();
        for p in [rim(-90.0), rim(-155.0), rim(20.0), rim(200.0)] {
            let e = nearest_edge(b, p);
            if !edges.contains(&e) {
                edges.push(e);
            }
        }
        edges
    };
    let round = |b: &Brep| (pieces(b), Size::Radius(mm(0.2)), Section::Circle);
    for d in [0.497, 0.5, 0.51] {
        let twin = socket_under_channel(d, 180.0);
        let reference = blended_counts(&twin, &[round(&twin)], false)
            .unwrap_or_else(|e| panic!("d {d}: the twin (seam at 180) builds: {e}"));
        let b = sliver_split(&socket_under_channel(d, 35.128), d, 35.128);
        let got =
            blended_counts(&b, &[round(&b)], d == 0.5).unwrap_or_else(|e| panic!("d {d}: {e}"));
        let rel = (got.0 - reference.0).abs() / reference.0;
        assert!(
            rel < 1e-9,
            "d {d}: volume {} against the twin's {}",
            got.0,
            reference.0
        );
        assert_eq!(got.1, reference.1, "d {d}: counts");
    }
}
