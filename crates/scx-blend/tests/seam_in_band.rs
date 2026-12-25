// Written for solidcorex. Apache-2.0.
//! A post's seam inside the band of a round that does not meet it (row PF6107, case lab
//! `post_cross_cut_seam`): a post r 10 cut across by a cylinder r 10 along y whose axis
//! passes through (10, *, 15), the cut's two edges (its curve on the post's wall and its line
//! across the top) rounded r 2. The curve turns back at (0, +-10, 15), so the round's rail on
//! the wall reaches about 11.5 degrees past the y axis there. A seam at 100 or 260 degrees
//! meets no edge of the cut but crosses that band; the round once crossed the seam's edge
//! with no vertex (`LoopsCross` x2, a wrong body returned as a success).
//!
//! The truth is the seam's own: a seam is no feature, so the body is the one with the seam
//! at 180 degrees, on the far side, where nothing crosses it (the pin builds that one to
//! 4304.522871). Every body checks Full clean, and its volume and area agree with it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    in_mode(Proofs::Prove, f)
}

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The post r 10, z 0 to 20, its seam at `seam` degrees about z from +x, less the cut r 10
/// along y through (10, *, 15).
fn cut_post(seam: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let post_frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let post = cylinder(
        &post_frame,
        mm(10.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut_frame = Frame::new(
        Point3::new(10.0, -15.0, 15.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = cylinder(&cut_frame, mm(10.0), mm(30.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&post, &cut, BooleanOp::Subtract, cx).unwrap().body)
}

/// The edges of `b` on the cut's cylinder: a point inside each, sampled, lies on it.
fn cut_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.min() + 0.37 * (interval.max() - interval.min()));
            (fmath::hypot(p.x - 10.0, p.z - 15.0) - 10.0).abs() < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The post r 10, z 0 to 20, its seam at `seam` degrees, less a slot along x from 8 to 12:
/// y within 2 of 0 from z 8 to 12, closed by half circles r 2 about z 8 and z 12. Its mouth on
/// the wall is a closed loop of four edges, two lines and two curves, smooth where they meet.
fn pocket_post(seam: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let post = cylinder(&frame, mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    // the slot's plane: its x the world's y, its y the world's z
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(2.0, 8.0), p(2.0, 12.0)),
        Segment::arc(p(0.0, 12.0), p(2.0, 12.0), p(-2.0, 12.0), Sense::Forward),
        Segment::line(p(-2.0, 12.0), p(-2.0, 8.0)),
        Segment::arc(p(0.0, 8.0), p(-2.0, 8.0), p(2.0, 8.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let at = Frame::new(
        Point3::new(8.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let span = Span::new(mm(0.0), mm(4.0));
    let tool = made::extrude(&region, &at, span, &doc).unwrap().body;
    with_cx(|cx| boolean(&post, &tool, BooleanOp::Subtract, cx).unwrap().body)
}

/// The pocket's mouth: its edges on the post's wall, the seam not among them.
fn mouth(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let mut faces = e.fins().map(|f| f.face);
            if faces.next() == faces.next() {
                return false;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.min() + 0.37 * (interval.max() - interval.min()));
            (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-6 && p.z > 5.5 && p.z < 14.5
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `b` blended by `asks`, checked Full with nothing found and nothing undecided: its volume
/// and area. `what` names it in a failure.
fn blended(b: &Brep, asks: &[BlendAsk], what: &str) -> (f64, f64) {
    blended_in(Proofs::Prove, b, asks, what)
}

/// [`blended`] under `proofs`.
fn blended_in(proofs: Proofs, b: &Brep, asks: &[BlendAsk], what: &str) -> (f64, f64) {
    in_mode(proofs, |cx| {
        let out = blend_with(b, asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        measured(&out, cx, what)
    })
}

/// The volume and area of `out`, checked Full clean.
fn measured(out: &Brep, cx: &mut Cx<'_>, what: &str) -> (f64, f64) {
    let report = scx_check::check(out, cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    assert!(
        report.undecided.is_empty(),
        "{what}: {:?}",
        report.undecided
    );
    let acc = RelAccuracy::new(1e-10).unwrap();
    let v = volume(
        out,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let a = area(
        out,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, a)
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// The cut post with the seam at `seam`, its cut's edges rounded r 2 as `how` asks them (0:
/// one ask in the order found, 1: one ask reversed, 2: an ask for each edge): the body
/// checked Full clean, its volume and area.
fn rounded_as(seam: f64, how: usize) -> (f64, f64) {
    let b = cut_post(seam);
    let mut edges = cut_edges(&b);
    assert_eq!(edges.len(), 2, "seam {seam}: the cut's edges");
    let asks = match how {
        0 => vec![round(edges, 2.0)],
        1 => {
            edges.reverse();
            vec![round(edges, 2.0)]
        }
        _ => edges.iter().map(|&e| round(vec![e], 2.0)).collect(),
    };
    blended(&b, &asks, &format!("seam {seam}, asked {how}"))
}

fn rounded(seam: f64) -> (f64, f64) {
    rounded_as(seam, 0)
}

/// The seam inside the band on either side (100 and 260 degrees, Brett's two reports; 104
/// and 258 near the band's edge, where the rail on the wall reaches 104.48 degrees, farther
/// from the cut's edge than the radius; 95 between the edge's turn and the rail) builds the
/// body of the seam on the far side; asked in the reverse order and an ask for each edge too
/// (the cut's two edges are a closed cycle: they share both ends on the top rim); and at 120,
/// outside the band.
#[test]
fn a_seam_in_the_band_is_no_feature() {
    let (v0, a0) = rounded(180.0);
    // the pin's volume with the seam at 180 (and at 0), to its record's digits
    assert!((v0 - 4_304.522_871).abs() < 1e-5, "far seam: {v0}");
    for (seam, how) in [
        (100.0, 0),
        (260.0, 0),
        (95.0, 0),
        (104.0, 0),
        (258.0, 0),
        (100.0, 1),
        (100.0, 2),
        (260.0, 1),
        (260.0, 2),
        (120.0, 0),
    ] {
        let (v, a) = rounded_as(seam, how);
        assert!(
            (v - v0).abs() < 1e-6,
            "seam {seam}: volume {v} against {v0}"
        );
        assert!((a - a0).abs() < 1e-5, "seam {seam}: area {a} against {a0}");
    }
}

/// The post on its NURBS image, its geometry not promoted: the wall is a closed net, whose
/// seam the round does not turn (row PF6147). With the seam in the band (100 and 260 degrees)
/// the rail crosses it, and the seam is cut across the hole the band leaves
/// (`scx_brep::seam::cut_across_holes`): the body is the analytic post's, as with the seam at
/// 180 degrees, where nothing crosses it.
#[test]
fn a_closed_net_s_seam_in_the_band_is_no_feature() {
    let run = |proofs: Proofs, seam: f64| {
        let b = scx_bodyq::nurbs_twin(&cut_post(seam), &[]).unwrap().body;
        let edges = cut_edges(&b);
        assert_eq!(edges.len(), 2, "seam {seam}: the cut's edges");
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(&b, &[round(edges, 2.0)], &BlendOptions::default(), &mut cx)
    };
    let (v0, a0) = rounded(180.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for seam in [180.0_f64, 100.0, 260.0] {
            let what = format!("{proofs:?} seam {seam}");
            let done = run(proofs, seam).unwrap_or_else(|e| panic!("{what}: {e}"));
            let (v, a) = in_mode(proofs, |cx| measured(&done.done.body, cx, &what));
            assert!((v - v0).abs() < 1e-5, "{what}: volume {v} against {v0}");
            assert!((a - a0).abs() < 1e-4, "{what}: area {a} against {a0}");
        }
    }
}

/// A closed loop of four edges: the mouth of a slot in the post's wall (11.54 degrees either
/// side of +x), rounded r 0.5 (its rail on the wall about 2.9 degrees past the mouth), with the
/// seam inside that band and meeting no edge of the mouth (13 and 347 degrees), builds the body
/// of the seam on the far side.
#[test]
fn a_seam_in_the_band_of_a_closed_loop_is_no_feature() {
    let at = |seam: f64| {
        let b = pocket_post(seam);
        let m = mouth(&b);
        assert_eq!(m.len(), 4, "seam {seam}: the mouth");
        blended(&b, &[round(m, 0.5)], &format!("pocket, seam {seam}"))
    };
    let (v0, a0) = at(180.0);
    for seam in [13.0, 347.0, 12.5] {
        let (v, a) = at(seam);
        assert!(
            (v - v0).abs() < 1e-6,
            "seam {seam}: volume {v} against {v0}"
        );
        assert!((a - a0).abs() < 1e-5, "seam {seam}: area {a} against {a0}");
    }
}

/// The cut's edges at two radii (r 2 on the curve, 2.5 on the line) are no one-radius chain:
/// the blend's own route takes them, with its split and crowded-end checks. With the seam on
/// the far side they build clean; in the band that route refuses (`Trim`), never a wrong body.
#[test]
fn a_chain_of_two_radii_takes_the_blend_route() {
    let at = |seam: f64| {
        let b = cut_post(seam);
        let edges = cut_edges(&b);
        let line = edges.iter().copied().find(|&e| is_line(&b, e)).unwrap();
        let curve = edges.iter().copied().find(|&e| e != line).unwrap();
        let asks = [round(vec![curve], 2.0), round(vec![line], 2.5)];
        with_cx(|cx| {
            blend_with(&b, &asks, &BlendOptions::default(), cx).map(|o| {
                let out = o.done.body;
                let report = scx_check::check(&out, cx, Scope::Full).unwrap();
                let v = volume(
                    &out,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                (report.list.len(), report.undecided.len(), v)
            })
        })
    };
    // with the seam on the far side the pair builds Full clean
    let Ok((0, 0, far)) = at(180.0) else {
        panic!("far seam: {:?}", at(180.0))
    };
    // in the band the blend's own route refuses (no wrong body), a leftover of row PF6107
    for seam in [100.0, 260.0] {
        match at(seam) {
            Err(_) => {}
            Ok((0, 0, v)) => assert!((v - far).abs() < 1e-6, "seam {seam}: {v} against {far}"),
            Ok(got) => panic!("seam {seam}: a wrong body {got:?}"),
        }
    }
}

fn is_line(b: &Brep, e: EdgeId) -> bool {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return false;
    };
    let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
    let m = curve.point(0.5 * (interval.min() + interval.max()));
    ((p + (q - p) * 0.5) - m).length() < 1e-9
}

/// The stress control at r 4.8 (t2's): the rail on the wall reaches where cos theta = -r / (10 - r)
/// at z 15, about 157.4 degrees, far past the cut's edge at 90; a seam at 154 is
/// inside the band, and the rail crosses it twice. It builds the body of the
/// seam on the far side. Under `Sample`, the reports' mode, where it runs in seconds.
#[test]
fn a_seam_in_a_wide_band_is_no_feature() {
    let at = |seam: f64| {
        let b = cut_post(seam);
        let edges = cut_edges(&b);
        let what = format!("r 4.8, seam {seam}");
        blended_in(Proofs::Sample, &b, &[round(edges, 4.8)], &what)
    };
    let (v0, a0) = at(180.0);
    let (v, a) = at(154.0);
    assert!((v - v0).abs() < 1e-6, "seam 154: volume {v} against {v0}");
    assert!((a - a0).abs() < 1e-5, "seam 154: area {a} against {a0}");
}

/// The cut post with a small pocket low on its back (the block x -12 to -8, y -1 to 1, z 1 to
/// 3, t2's), in the middle of the gap the cut leaves. With the seam at 100 or 260 the round
/// builds the body of the seam at 170, which its band does not reach.
#[test]
fn a_seam_in_the_band_beside_another_loop_of_the_wall_is_no_feature() {
    let at = |seam: f64| {
        let b = cut_post(seam);
        let doc = Document::default();
        let corner = Frame::new(
            Point3::new(-12.0, -1.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let size = [mm(4.0), mm(2.0), mm(2.0)];
        let tool = block(&corner, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let b = with_cx(|cx| boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body);
        let edges = cut_edges(&b);
        assert_eq!(edges.len(), 2, "seam {seam}: the cut's edges");
        let what = format!("pocket, seam {seam}");
        blended_in(Proofs::Sample, &b, &[round(edges, 2.0)], &what)
    };
    let (v0, a0) = at(170.0);
    for seam in [100.0, 260.0] {
        let (v, a) = at(seam);
        assert!(
            (v - v0).abs() < 1e-6,
            "seam {seam}: volume {v} against {v0}"
        );
        assert!((a - a0).abs() < 1e-5, "seam {seam}: area {a} against {a0}");
    }
}
