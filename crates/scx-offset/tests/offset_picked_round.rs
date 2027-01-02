// Written for solidcorex. Apache-2.0.
//! `offset_faces` on a picked round (row `PF3512`, the pin's #25638 `picked_rounds`): a clean
//! round asked without both faces it rolls on is not moved onto its offset surface; it is
//! taken off and made again at the radius `r - d` where its outward normals point away from
//! its section's centre (a round on a convex edge) and `r + d` where they point at it (a
//! fillet in a concave one), tangent to its faces again, the rounds mitred at its ends coming
//! off and going back with it at their own sizes. A round asked with both faces it rolls on
//! moves as a face, about its own axis.
//!
//! Ported from the pin's `offset/tests.rs` (#25638):
//! `a_picked_round_changes_its_radius_with_the_move_and_stays_tangent`,
//! `a_picked_round_on_a_body_read_from_its_record_changes_its_radius_the_same`,
//! `a_picked_concave_fillet_changes_its_radius_with_the_move_and_stays_tangent`,
//! `a_picked_fillet_and_the_end_it_ends_on_move_together`,
//! `a_picked_fillet_moves_with_both_faces_it_rolls_on_about_its_own_axis` and
//! `a_picked_fillet_moved_by_its_radius_is_refused` (scx: the round is gone, the edge sharp,
//! with a warning: the 12-12 sub-resolution ruling), each held to the pin's closed form.
//! The picks under the blend's own floor on shallow and square edges are scx's (review
//! pick-review-1 F1): the pin refuses them, as it refuses a round too small to put back.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn close(v: f64, want: f64, what: &str) {
    assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} != {want}");
}

/// The edge whose middle is `q`.
fn edge(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The plane face square to axis `axis` (0, 1, 2) at `at` through `q` (the first such face
/// whose box holds `q`).
fn plane(b: &Brep, axis: usize, at: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let (n, o) = (s.frame().z().as_vec(), s.frame().origin());
                [n.x, n.y, n.z][axis].abs() > 1.0 - 1e-12
                    && ([o.x, o.y, o.z][axis] - at).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The cylinder face of radius `r` whose axis runs along `along` through `on`.
fn round(b: &Brep, r: f64, on: Point3, along: Vec3) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Cylinder(c) => {
                let z = c.frame().z().as_vec();
                let off = c.frame().origin() - on;
                (c.radius().mm() - r).abs() < 1e-9
                    && z.cross(along).length() < 1e-12
                    && off.cross(along).length() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// `body` with the edges through `mids` rounded at `r` (one ask).
fn rounded(body: &Brep, mids: &[Point3], r: f64) -> Brep {
    let ask = BlendAsk {
        edges: mids.iter().map(|&q| edge(body, q)).collect(),
        size: AskSize::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap().done.body
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(
        &frame,
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// `faces` moved by `d`: checked as a solid; the body and its warnings.
fn moved(b: &Brep, faces: &[FaceId], d: f64) -> (Brep, Vec<WarningKind>) {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::from_mm(d))).collect();
    let done = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("d {d}: {e:?}"));
    let class = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid, "d {d}");
    let warnings = done.report.warnings.iter().map(|w| w.kind).collect();
    (done.body, warnings)
}

/// The pin's block 100 x 60 x 40 whose four top edges are rounded 28: the rounds' axes lie at
/// z = 12, the top is left 44 x 4, and two rounds meet along a quarter ellipse from a corner
/// of the top to a corner of the sides at z = 12. Here the block spans x 0..100, y 0..60.
fn block_with_four_top_rounds() -> Brep {
    let p = Point3::new;
    rounded(
        &block([0.0; 3], [100.0, 60.0, 40.0]),
        &[
            p(0.0, 30.0, 40.0),
            p(50.0, 0.0, 40.0),
            p(100.0, 30.0, 40.0),
            p(50.0, 60.0, 40.0),
        ],
        28.0,
    )
}

/// `f` over `[a, b]` by 5-point Gauss-Legendre on `n` equal panels.
fn gauss(a: f64, b: f64, n: usize, f: &dyn Fn(f64) -> f64) -> f64 {
    const X: [f64; 5] = [
        0.0,
        0.538_469_310_105_683_1,
        -0.538_469_310_105_683_1,
        0.906_179_845_938_664,
        -0.906_179_845_938_664,
    ];
    const W: [f64; 5] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let h = (b - a) / n as f64;
    (0..n)
        .map(|i| {
            let m = a + h * (i as f64 + 0.5);
            X.iter()
                .zip(W)
                .map(|(x, w)| w * f(m + 0.5 * h * x))
                .sum::<f64>()
                * 0.5
                * h
        })
        .sum()
}

/// The pin's `four_rounds_volume`: [`block_with_four_top_rounds`] with the round along y = 0
/// of radius `r` in place of 28, tangent to the top and to the side. At height z the body is
/// the rectangle 2 X by Yp + Ym, X = 50 and Yp = 30 up to z = 12 and 22 + s, 2 + s above it
/// (s = sqrt(28² - (z - 12)²), the three rounds of 28), and Ym = 30 up to z = 40 - r and
/// 30 - r + sqrt(r² - (z - 40 + r)²) above it (the round of `r`). Integrated in w, z = 40 - w²,
/// where both roots are smooth, over the stretches the heights 12 and 40 - r cut.
fn four_rounds_volume(r: f64) -> f64 {
    let section = |z: f64| {
        let s = ((784.0 - (z - 12.0) * (z - 12.0)).max(0.0)).sqrt();
        let (x, yp) = if z <= 12.0 {
            (50.0, 30.0)
        } else {
            (22.0 + s, 2.0 + s)
        };
        let ym = if z <= 40.0 - r {
            30.0
        } else {
            30.0 - r + ((r * r - (z - 40.0 + r) * (z - 40.0 + r)).max(0.0)).sqrt()
        };
        2.0 * x * (yp + ym)
    };
    let in_w = |w: f64| section(40.0 - w * w) * 2.0 * w;
    let (lo, hi) = (28.0_f64.min(r).sqrt(), 28.0_f64.max(r).sqrt());
    gauss(0.0, lo, 400, &in_w) + gauss(lo, hi, 400, &in_w) + gauss(hi, 40.0_f64.sqrt(), 400, &in_w)
}

/// The round of [`block_with_four_top_rounds`] along y = 0, radius 28 (axis y = 28, z = 12).
fn the_round(b: &Brep, r: f64) -> FaceId {
    round(b, r, Point3::new(0.0, 28.0, 12.0), Vec3::X)
}

/// The pin's `a_picked_round_changes_its_radius_with_the_move_and_stays_tangent`: the round
/// along y = 0, radius 28, moved by -2 (into the body) becomes the round of radius 30 between
/// the same top and side, and by +2 (out of it) the round of radius 26; its axis moves with
/// the radius. The body keeps its 10 faces.
#[test]
fn a_picked_round_changes_its_radius_with_the_move_and_stays_tangent() {
    let b = block_with_four_top_rounds();
    close(vol(&b), four_rounds_volume(28.0), "before");
    assert_eq!(counts(&b)[0], 10);
    let f = the_round(&b, 28.0);
    for (d, r) in [(-2.0, 30.0), (2.0, 26.0)] {
        let (m, warnings) = moved(&b, &[f], d);
        close(vol(&m), four_rounds_volume(r), &format!("d {d}"));
        assert_eq!(counts(&m)[0], 10, "d {d}");
        // the result's Sampled records (RailEnd, the rounds') are warned of (row PF3740);
        // nothing else is
        let sampled: Vec<WarningKind> = scx_brep::op::sampled_warnings(&m)
            .iter()
            .map(|w| w.kind)
            .collect();
        // A round made larger goes on over its sides, by more than the reading of a face that keeps its
        // axis can tell.
        let warnings: Vec<_> = warnings
            .into_iter()
            .filter(|&k| k != WarningKind::EndNotDecided)
            .collect();
        assert_eq!(warnings, sampled, "d {d}");
        // the round made again at `r`, on the axis `r` from the top and the side
        round(&m, r, Point3::new(0.0, r, 40.0 - r), Vec3::X);
    }
}

/// The pin's `a_picked_round_on_a_body_read_from_its_record_changes_its_radius_the_same`:
/// the body read back from its record, as an application holds it, gives the same bodies.
#[test]
fn a_picked_round_on_a_body_read_from_its_record_changes_its_radius_the_same() {
    let bytes = scx_record::encode(&block_with_four_top_rounds()).unwrap();
    for (d, r) in [(-2.0, 30.0), (2.0, 26.0)] {
        let b = scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default())
            .unwrap();
        let f = the_round(&b, 28.0);
        let (m, _) = moved(&b, &[f], d);
        close(vol(&m), four_rounds_volume(r), &format!("d {d}"));
        assert_eq!(counts(&m)[0], 10, "d {d}");
    }
}

/// The pin's L-shaped prism along x, 100 long: the block 100 x 60 x 40 less the corner
/// y > 30, z > 20, its concave edge (y = 30, z = 20) filleted 10. The fillet's axis is the
/// line y = 40, z = 30.
fn l_prism_with_a_concave_fillet() -> Brep {
    let l = with_cx(|cx| {
        boolean(
            &block([0.0; 3], [100.0, 60.0, 40.0]),
            &block([-1.0, 30.0, 20.0], [102.0, 31.0, 21.0]),
            BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    rounded(&l, &[Point3::new(50.0, 30.0, 20.0)], 10.0)
}

/// The volume of [`l_prism_with_a_concave_fillet`] with length `length` and the fillet of
/// radius `r`: the L's section, 60 x 40 less 30 x 20, plus the fillet's, the r x r square in
/// the corner less its quarter disc.
fn l_prism_volume(length: f64, r: f64) -> f64 {
    length * (60.0 * 40.0 - 30.0 * 20.0 + (1.0 - PI / 4.0) * r * r)
}

/// The fillet of [`l_prism_with_a_concave_fillet`] at radius `r`, tangent to the step z = 20
/// and the wall y = 30.
fn the_fillet(b: &Brep, r: f64) -> FaceId {
    round(b, r, Point3::new(0.0, 30.0 + r, 20.0 + r), Vec3::X)
}

/// The pin's `a_picked_concave_fillet_changes_its_radius_with_the_move_and_stays_tangent`:
/// a fillet in a concave edge goes back at `r + d`, its outward normals pointing at its axis.
/// Radius 10 by +2 (out of the body) becomes 12, by -2 becomes 8; 9 faces.
#[test]
fn a_picked_concave_fillet_changes_its_radius_with_the_move_and_stays_tangent() {
    let b = l_prism_with_a_concave_fillet();
    close(vol(&b), l_prism_volume(100.0, 10.0), "before");
    let before = counts(&b);
    assert_eq!(before[0], 9);
    let f = the_fillet(&b, 10.0);
    for (d, r) in [(2.0, 12.0), (-2.0, 8.0)] {
        let (m, warnings) = moved(&b, &[f], d);
        close(vol(&m), l_prism_volume(100.0, r), &format!("d {d}"));
        assert_eq!(counts(&m), before, "d {d}");
        assert!(warnings.is_empty(), "d {d}: {warnings:?}");
        the_fillet(&m, r);
    }
}

/// The pin's `a_picked_fillet_and_the_end_it_ends_on_move_together`: the fillet and the end
/// x = 100 it ends on, by +2: the prism is 102 long and the fillet, which runs on along the
/// moved end, has radius 12.
#[test]
fn a_picked_fillet_and_the_end_it_ends_on_move_together() {
    let b = l_prism_with_a_concave_fillet();
    let before = counts(&b);
    let (f, end) = (the_fillet(&b, 10.0), plane(&b, 0, 100.0));
    let (m, _) = moved(&b, &[f, end], 2.0);
    close(vol(&m), l_prism_volume(102.0, 12.0), "fillet and end");
    assert_eq!(counts(&m), before);
}

/// The pin's `a_picked_fillet_moves_with_both_faces_it_rolls_on_about_its_own_axis`: picked
/// with the step z = 20 and the wall y = 30, by +2, the fillet moves as a face: the step at
/// z = 22, the wall at y = 32 and the fillet of radius 10 - 2 = 8 about the same axis.
#[test]
fn a_picked_fillet_moves_with_both_faces_it_rolls_on_about_its_own_axis() {
    let b = l_prism_with_a_concave_fillet();
    let before = counts(&b);
    let (f, step, wall) = (the_fillet(&b, 10.0), plane(&b, 2, 20.0), plane(&b, 1, 30.0));
    let (m, _) = moved(&b, &[f, step, wall], 2.0);
    close(
        vol(&m),
        100.0 * (60.0 * 40.0 - 28.0 * 18.0 + (1.0 - PI / 4.0) * 8.0 * 8.0),
        "fillet, step and wall",
    );
    assert_eq!(counts(&m), before);
    round(&m, 8.0, Point3::new(0.0, 40.0, 30.0), Vec3::X);
}

/// The pin's `a_picked_fillet_moved_by_its_radius_is_refused`, under the 12-12 sub-resolution
/// ruling: the fillet (radius 10) by -10 has the radius 10 + (-10) = 0, and by -12 less than
/// zero. The pin refuses it (`OffsetFailure::Collapses`); scx takes the round off and leaves
/// the edge sharp, the L prism's own volume, and warns that the pick is not honoured.
#[test]
fn a_picked_fillet_moved_by_its_radius_leaves_the_edge_sharp() {
    let b = l_prism_with_a_concave_fillet();
    let f = the_fillet(&b, 10.0);
    for d in [-10.0, -12.0] {
        let (m, warnings) = moved(&b, &[f], d);
        close(vol(&m), l_prism_volume(100.0, 0.0), &format!("d {d}"));
        assert_eq!(counts(&m), [8, 18, 12], "d {d}");
        assert!(
            warnings.iter().any(|w| matches!(
                w,
                WarningKind::PickNotHonoured {
                    why: scx_brep::op::NotHonoured::RoundCollapses
                }
            )),
            "d {d}: {warnings:?}"
        );
    }
}

/// The work that move says is the least limit that makes it, the readings of the round's ends with it.
#[test]
fn a_picked_fillet_goes_on_the_work_it_says() {
    let b = l_prism_with_a_concave_fillet();
    let asks = [(the_fillet(&b, 10.0), Length::from_mm(-10.0))];
    let doc = Document::default();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_faces(&b, &asks, Join::Extend, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}

/// The pin's `l_prism_with_a_pad_on_its_top_round`: [`l_prism_with_a_concave_fillet`] with
/// its top edge at y = 0 (between the top z = 40 and the side y = 0) rounded 4, and a pad
/// 20 x 9, 5 high (x 40 to 60, y 1 to 10, z 40 to 45) standing on the top across the round's
/// contact line y = 4, its underside overhanging the round from y = 1 to 4.
fn l_prism_with_a_pad_on_its_top_round() -> Brep {
    let b = rounded(
        &l_prism_with_a_concave_fillet(),
        &[Point3::new(50.0, 0.0, 40.0)],
        4.0,
    );
    with_cx(|cx| {
        boolean(
            &b,
            &block([40.0, 1.0, 40.0], [20.0, 9.0, 5.0]),
            BooleanOp::Union,
            cx,
        )
    })
    .unwrap()
    .body
}

/// The pin's `a_picked_fillet_moves_with_a_top_a_pad_stands_on_over_its_round`: the pad comes
/// off before the top's round follows the top and goes back on after, and the picked fillet
/// changes its radius. The top and the fillet (radius 10) by +2: the top at z = 42 with the
/// round of 4 along y = 0, the pad standing on z = 42 with its top where it was, 3 high, and
/// the fillet of radius 12.
#[test]
fn a_picked_fillet_moves_with_a_top_a_pad_stands_on_over_its_round() {
    let spandrel = 1.0 - PI / 4.0;
    let b = l_prism_with_a_pad_on_its_top_round();
    let before = 100.0 * (60.0 * 40.0 - 30.0 * 20.0 + spandrel * (100.0 - 16.0)) + 20.0 * 9.0 * 5.0;
    close(vol(&b), before, "before");
    let (f, top) = (the_fillet(&b, 10.0), plane(&b, 2, 40.0));
    let (m, _) = moved(&b, &[top, f], 2.0);
    let after = 100.0 * (60.0 * 42.0 - 30.0 * 22.0 + spandrel * (144.0 - 16.0)) + 20.0 * 9.0 * 3.0;
    close(vol(&m), after, "after");
    assert_eq!(counts(&m), counts(&b));
}

/// The work that move says is the least limit that makes it: the look for the pad over the round is in it, and
/// ends with the limit rather than find nothing there.
#[test]
fn a_top_a_pad_stands_on_moves_on_the_work_it_says() {
    let b = l_prism_with_a_pad_on_its_top_round();
    let asks = [plane(&b, 2, 40.0), the_fillet(&b, 10.0)].map(|f| (f, Length::from_mm(2.0)));
    let doc = Document::default();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_faces(&b, &asks, Join::Extend, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}

/// The step z = 20 of [`l_prism_with_a_concave_fillet`] split by the plane x = 50 leaves the
/// fillet's contact line on it in two pieces on two faces. They are one support (issue 1402):
/// picked alone and moved +2, the fillet goes back at 12 as on the step whole, and the split
/// stays. The pin's `a_picked_blend_that_cannot_be_put_back_moves_as_a_face` moves it about its
/// own axis, to 8, 2 short of the wall and of the step.
#[test]
fn a_picked_fillet_beside_a_split_step_changes_its_radius() {
    let b = l_prism_with_a_concave_fillet();
    let step = plane(&b, 2, 20.0);
    let cut = Surface::Plane(scx_surface::Plane::new(
        Frame::new(Point3::new(50.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
    ));
    let b = with_cx(|cx| {
        scx_boolean::split_faces(&b, &[step], &[scx_boolean::Tool::Surface(&cut)], cx)
    })
    .unwrap()
    .body;
    close(vol(&b), l_prism_volume(100.0, 10.0), "split");
    assert_eq!(counts(&b), [10, 24, 16]);
    let (m, _) = moved(&b, &[the_fillet(&b, 10.0)], 2.0);
    close(vol(&m), l_prism_volume(100.0, 12.0), "moved");
    assert_eq!(counts(&m), counts(&b));
    round(&m, 12.0, Point3::new(0.0, 42.0, 32.0), Vec3::X);
}

/// A prism 30 long (z 0 to 30) on the section `p` (counter-clockwise, x-y), its edges sharp.
fn prism(p: &[[f64; 2]]) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};
    let doc = Document::default();
    let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    let sides = (0..p.len())
        .map(|i| Segment::line(q(i), q(i + 1)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(30.0));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The area of the polygon `p` (counter-clockwise).
fn area(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1])
        .sum::<f64>()
}

/// Whether `warnings` hold the pick's collapse.
fn collapsed(warnings: &[WarningKind]) -> bool {
    warnings.iter().any(|w| {
        matches!(
            w,
            WarningKind::PickNotHonoured {
                why: scx_brep::op::NotHonoured::RoundCollapses
            }
        )
    })
}

/// A pick whose new radius is above the resolution but under the least a round on its edge
/// builds at (scx-blend's floor, the pin's `round_too_small`: the round lies within the edge's
/// accuracy of the edge, `r (sec(turn / 2) - 1)` under the zone, or its chord is under 8
/// zones) is gone with the edge left sharp and the collapse warned, as one under the
/// resolution is; it is not refused (review pick-review-1 F1, its `pr1_shallow_small`; the
/// pin refuses, "too small to put back"). The prism's edge at (0, h) between faces at an
/// interior angle of 177 or 160 degrees is rounded 3 and the round picked by `3 - r'`; one
/// above the floor goes back at `r'`, the section less `r'^2 (cot(a / 2) - (pi - a) / 2)`.
#[test]
fn a_picked_round_under_the_blends_floor_on_its_edge_leaves_the_edge_sharp() {
    let cases: [(f64, f64, &[f64], &[f64]); 2] = [
        (177.0, 1.0, &[0.05], &[0.02, 0.01, 0.001, 1e-4, 2e-5]),
        (160.0, 4.0, &[0.01], &[1e-4, 2e-5]),
    ];
    for (deg, h, built, sharp) in cases {
        let a = deg.to_radians();
        let poly = [
            [0.0, h],
            [h / scx_num::fmath::tan(a), 0.0],
            [30.0, 0.0],
            [30.0, h],
        ];
        let poly: Vec<[f64; 2]> = if area(&poly) < 0.0 {
            poly.iter().rev().copied().collect()
        } else {
            poly.to_vec()
        };
        let sharp_body = prism(&poly);
        let b = rounded(&sharp_body, &[Point3::new(0.0, h, 15.0)], 3.0);
        let f = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let section = area(&poly);
        let corner = |r: f64| r * r * (1.0 / scx_num::fmath::tan(a / 2.0) - (PI - a) / 2.0);
        for &rn in built {
            let (m, warnings) = moved(&b, &[f], 3.0 - rn);
            close(
                vol(&m),
                30.0 * (section - corner(rn)),
                &format!("a {deg} r' {rn}"),
            );
            assert!(!collapsed(&warnings), "a {deg} r' {rn}: {warnings:?}");
        }
        for &rn in sharp {
            let (m, warnings) = moved(&b, &[f], 3.0 - rn);
            close(vol(&m), 30.0 * section, &format!("a {deg} r' {rn}"));
            assert_eq!(counts(&m), counts(&sharp_body), "a {deg} r' {rn}");
            assert!(collapsed(&warnings), "a {deg} r' {rn}: {warnings:?}");
        }
    }
}

/// The square edge of [`l_prism_with_a_concave_fillet`]: its fillet 10 picked by
/// `-(10 - 2e-5)` would go back at 2e-5, above the resolution but under the least a round
/// there builds at (its chord under 8 zones): the edge is left sharp, the collapse warned
/// (review pick-review-1 F1).
#[test]
fn a_picked_fillet_under_the_blends_floor_on_a_square_edge_leaves_the_edge_sharp() {
    let b = l_prism_with_a_concave_fillet();
    let f = the_fillet(&b, 10.0);
    let (m, warnings) = moved(&b, &[f], -(10.0 - 2e-5));
    close(vol(&m), l_prism_volume(100.0, 0.0), "r' 2e-5");
    assert_eq!(counts(&m), [8, 18, 12]);
    assert!(collapsed(&warnings), "{warnings:?}");
}

/// The top faces (plane z = 40) of `b` whose edge middles all satisfy `keep`.
fn top_pieces(b: &Brep, keep: &dyn Fn(Point3) -> bool) -> Vec<FaceId> {
    let on_top = plane_ids(b, 2, 40.0);
    on_top
        .into_iter()
        .filter(|&f| {
            b.edges()
                .filter(|e| e.fins().any(|x| x.face == f))
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
                    EdgeShape::Collapsed => None,
                })
                .all(keep)
        })
        .collect()
}

fn plane_ids(b: &Brep, axis: usize, at: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(s) => {
                let (n, o) = (s.frame().z().as_vec(), s.frame().origin());
                [n.x, n.y, n.z][axis].abs() > 1.0 - 1e-12
                    && ([o.x, o.y, o.z][axis] - at).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// A block 100 x 60 x 40 whose top is split by y = 30, the y < 30 piece again by x = 50, so
/// the top has a T vertex at (50, 30, 40): g (y > 30), h (x > 50) and k (x < 50). Moving g,
/// or h and k together, by +2 moves a step wall along the T (move-review-1, PF3527): the
/// two coplanar walls meet at the split as a run-on step mitre, and the split stays. Main
/// (before PF3527) built this body 8 faces / 18 edges / 12 vertices, with h and k silently
/// merged and the split edge dropped; it now builds 10 / 23 / 15 with h and k still two
/// faces (the user's split is kept, as the pin's 13-face case keeps its split).
#[test]
fn a_t_split_top_moved_keeps_its_split() {
    let b = block([0.0; 3], [100.0, 60.0, 40.0]);
    let cut = |b: &Brep, faces: &[FaceId], o: Point3, n: Vec3, x: Vec3| {
        let c = Surface::Plane(scx_surface::Plane::new(Frame::new(o, n, x).unwrap()));
        with_cx(|cx| scx_boolean::split_faces(b, faces, &[scx_boolean::Tool::Surface(&c)], cx))
            .unwrap()
            .body
    };
    let b = cut(
        &b,
        &top_pieces(&b, &|_| true),
        Point3::new(0.0, 30.0, 0.0),
        Vec3::Y,
        Vec3::X,
    );
    let b = cut(
        &b,
        &top_pieces(&b, &|p| p.y <= 30.0 + 1e-6),
        Point3::new(50.0, 0.0, 0.0),
        Vec3::X,
        Vec3::Y,
    );
    assert_eq!(counts(&b), [8, 18, 12]);
    let one = |keep: &dyn Fn(Point3) -> bool| {
        let f = top_pieces(&b, keep);
        assert_eq!(f.len(), 1);
        f[0]
    };
    let g = one(&|p| p.y >= 30.0 - 1e-6);
    let h = one(&|p| p.y <= 30.0 + 1e-6 && p.x >= 50.0 - 1e-6);
    let k = one(&|p| p.y <= 30.0 + 1e-6 && p.x <= 50.0 + 1e-6);
    for (what, faces) in [("g", vec![g]), ("h and k", vec![h, k])] {
        let (m, _) = moved(&b, &faces, 2.0);
        close(vol(&m), 100.0 * 60.0 * 40.0 + 3000.0 * 2.0, what);
        assert_eq!(counts(&m), [10, 23, 15], "{what}");
        // h and k are still two faces: at z = 42 when moved, at z = 40 beside the moved g
        let (hk, g_at) = if what == "g" {
            (40.0, 42.0)
        } else {
            (42.0, 40.0)
        };
        assert_eq!(plane_ids(&m, 2, hk).len(), 2, "{what}: h and k");
        assert_eq!(plane_ids(&m, 2, g_at).len(), 1, "{what}: g");
    }
}

/// SolidCraft's `issue_32441_shell_after_step_rounded_hole_and_boss`, reduced (row PF5101): a
/// block 40 x 40 x 20 with a hole of radius 5 and depth 3 from its top, its rim rounded 3, so
/// the round takes up the hole's side and its torus (major 8, minor 3, centre 17 up) meets the
/// hole's floor square at its tube's end. Shelled inward by `t`, the torus's offset ends at
/// the floor's height, `t` above the offset floor: it continues Ruled past its tube's end,
/// straight down (the cylinder of radius `5 + t`), as the pin's does, the limit of a round a
/// little smaller than the hole is deep. The cavity is the block less `t` all round with the
/// same hole in it: radius `5 + t`, depth 3 from the cavity's top, its rim rounded `3 - t`
/// (closed form: the rim round's removed ring by Pappus).
#[test]
fn a_hole_rim_round_taking_its_side_shells_straight_past_its_tube_end() {
    rim_round_shells(0.0, &[0.5, 1.0, 1.4]);
}

/// The same with the hole's seam turned round its axis: the round's face starts at the seam,
/// so its box round the torus does not start at zero, and the pcurves' enclosures can pass a
/// whole turn there (SolidCraft's #32441, its hole's seam at 0.0989 of a turn: refused
/// `NoBox` before the box was the face's own enclosure).
#[test]
fn a_hole_rim_round_shells_the_same_wherever_its_seam_lies() {
    // the last two within a zone of a quarter arc's end, on either side of it
    for turn in [
        0.098_937_707_704_096_4,
        0.3,
        0.5,
        0.77,
        0.25 - 1e-8,
        0.25 + 1e-8,
    ] {
        rim_round_shells(turn, &[0.5, 1.0, 1.4]);
    }
}

/// The same with the seam from just outside the zone of a quarter arc's end (1.4e-7 of a turn
/// here) to a thousandth of a turn from it, on either side: the turn's image then starts or ends
/// with a span as short as 1e-5 mm, and is a revolution all the same.
#[test]
fn a_hole_rim_round_shells_the_same_with_its_seam_near_a_quarter() {
    for by in [2e-7, 1e-6, 1e-5, 1e-4, 1e-3] {
        for turn in [0.25 + by, 0.25 - by] {
            rim_round_shells(turn, &[0.5]);
        }
    }
}

/// The block 40 x 40 x 20 with a hole of radius 5, 3 deep, its seam at `turn` of a turn, its
/// rim rounded 3 (all of its side), shelled closed at each of `walls`: the closed form each time.
fn rim_round_shells(turn: f64, walls: &[f64]) {
    let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]);
    let (sin, cos) = scx_num::fmath::sin_cos(2.0 * PI * turn);
    let x = Vec3::new(cos, sin, 0.0);
    let f = Frame::new(Point3::new(0.0, 0.0, 17.0), Vec3::Z, x).unwrap();
    let cyl = with_cx(|cx| {
        scx_make::cylinder(&f, Length::from_mm(5.0), Length::from_mm(4.0), cx)
            .unwrap()
            .body
    });
    let holed = with_cx(|cx| boolean(&plate, &cyl, BooleanOp::Subtract, cx).unwrap().body);
    let part = rounded(&holed, &[Point3::new(-5.0 * cos, -5.0 * sin, 20.0)], 3.0);
    // the ring a rim round of `r` on a hole of radius `a` takes off the hole's mouth (Pappus):
    // the square of side `r` by the mouth (centroid at `a + r / 2`) less the quarter disc
    // about `a + r` (centroid at `a + r - 4 r / 3 pi`), turned round the axis:
    // `2 pi (r^2 (a + r / 2) - (pi r^2 / 4)(a + r - 4 r / 3 pi))`
    let rim = |a: f64, r: f64| PI * r * r * ((2.0 - PI / 2.0) * a + (5.0 / 3.0 - PI / 2.0) * r);
    let outer = 40.0 * 40.0 * 20.0 - PI * 25.0 * 3.0 - rim(5.0, 3.0);
    close(vol(&part), outer, "the rounded part");
    for &t in walls {
        let side = 40.0 - 2.0 * t;
        let cavity = side * side * (20.0 - 2.0 * t)
            - PI * (5.0 + t) * (5.0 + t) * 3.0
            - rim(5.0 + t, 3.0 - t);
        let shelled = with_cx(|cx| {
            scx_offset::shell(&part, &[], Length::from_mm(-t), Join::Extend, cx)
                .unwrap_or_else(|e| panic!("seam at {turn}, shelled {t}: {e:?}"))
                .body
        });
        close(
            vol(&shelled),
            outer - cavity,
            &format!("seam at {turn}, shelled {t}"),
        );
        let class = with_cx(|cx| scx_check::check(&shelled, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "seam at {turn}, shelled {t}");
    }
}

/// The volume under the top quarter tube of a round of radius `r` on the mouth of a hole of
/// radius 5, 3 deep, in the block 20 high (the tube's circle about radius 8, height 17), over the
/// disc of radius `d` about radius 6.75, down to height `from`: the height
/// `17 + sqrt(r^2 - (8 - rho)^2)` integrated over the disc in polar coordinates (Simpson along
/// the radius, equal steps round, both far finer than the test's tolerance).
fn under_the_round(r: f64, d: f64, from: f64) -> f64 {
    const N: u32 = 200;
    let mut sum = 0.0;
    for i in 0..=N {
        let s = d * f64::from(i) / f64::from(N);
        let w = match i {
            0 | N => 1.0,
            _ if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        for k in 0..N {
            let (_, cos) = scx_num::fmath::sin_cos(2.0 * PI * f64::from(k) / f64::from(N));
            let rho = (6.75 * 6.75 + s * s + 2.0 * 6.75 * s * cos).sqrt();
            let height = 17.0 + (r * r - (8.0 - rho) * (8.0 - rho)).sqrt() - from;
            sum += w * s * height;
        }
    }
    sum * d / f64::from(3 * N) * 2.0 * PI / f64::from(N)
}

/// Row PF5101: the rim round's face with a pin hole (radius 0.3) through it 0.2 clear of its
/// seam. The wall 0.5 grows the hole to 0.8 in the cavity, over the seam: the new edge of the
/// cavity's round and the hole crosses the place where the round's image is cut, one trace, read
/// a turn on. The volume is the plain rim round's less the pin hole's column in the part, and
/// the grown one's in the cavity.
#[test]
fn a_hole_that_grows_over_the_rim_rounds_seam_crosses_the_images_cut() {
    let (a, r, t, pin) = (5.0, 3.0, 0.5, 0.3);
    let rim = |a: f64, r: f64| PI * r * r * ((2.0 - PI / 2.0) * a + (5.0 / 3.0 - PI / 2.0) * r);
    for turn in [0.0, 0.098_937_707_704_096_4, 0.77] {
        let (sin, cos) = scx_num::fmath::sin_cos(2.0 * PI * turn);
        let x = Vec3::new(cos, sin, 0.0);
        let cylinder = |x0: f64, y0: f64, z: f64, radius: f64, h: f64| {
            // `x0` along the seam's direction, `y0` across it
            let o = Point3::new(x0 * cos - y0 * sin, x0 * sin + y0 * cos, z);
            let f = Frame::new(o, Vec3::Z, x).unwrap();
            let (radius, h) = (Length::from_mm(radius), Length::from_mm(h));
            with_cx(|cx| scx_make::cylinder(&f, radius, h, cx).unwrap().body)
        };
        let cut =
            |b: &Brep, c: &Brep| with_cx(|cx| boolean(b, c, BooleanOp::Subtract, cx).unwrap().body);
        let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]);
        let holed = cut(&plate, &cylinder(0.0, 0.0, 17.0, a, 4.0));
        let round = rounded(&holed, &[Point3::new(-a * cos, -a * sin, 20.0)], r);
        // 0.5 off the seam's half plane, 6.75 from the axis
        let off = 0.5;
        let along = (6.75_f64 * 6.75 - off * off).sqrt();
        let part = cut(&round, &cylinder(along, off, -1.0, pin, 23.0));
        let outer =
            40.0 * 40.0 * 20.0 - PI * a * a * 3.0 - rim(a, r) - under_the_round(r, pin, 0.0);
        close(vol(&part), outer, &format!("seam at {turn}: the part"));
        let side = 40.0 - 2.0 * t;
        let cavity = side * side * (20.0 - 2.0 * t)
            - PI * (a + t) * (a + t) * 3.0
            - rim(a + t, r - t)
            - under_the_round(r - t, pin + t, t);
        let shelled = with_cx(|cx| {
            scx_offset::shell(&part, &[], Length::from_mm(-t), Join::Extend, cx)
                .unwrap_or_else(|e| panic!("seam at {turn}: {e:?}"))
                .body
        });
        close(vol(&shelled), outer - cavity, &format!("seam at {turn}"));
        let class = with_cx(|cx| scx_check::check(&shelled, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "seam at {turn}");
    }
}

/// Row PF5101: the rim round with the part cut off at `x = x0`, beside the axis: the round's face
/// is part of a turn, ending on a curve in its own `uv` that runs to the tube's end. The cavity's
/// round goes on from the tube's end, straight down the hole's moved side to its moved floor. The
/// volumes are the closed solid's, cut at `x0` and at `x0 + t`: over the ring at `rho` about the
/// axis the part past the plane is an arc of `2 acos(x0 / rho)`.
#[test]
fn a_rim_round_cut_beside_its_axis_shells_straight_past_its_tube_end() {
    const N: u32 = 2000;
    let (a, r, x0) = (5.0_f64, 3.0_f64, 1.0_f64);
    // what the hole (radius `a`, 3 deep) and its rim round (radius `r`) take off past `x0`
    let hole = |a: f64, r: f64, x0: f64| {
        let segment = a * a * scx_num::fmath::acos(x0 / a) - x0 * (a * a - x0 * x0).sqrt();
        // over the round, by the angle on its quarter circle, `rho = a + r - r cos`
        let mut sum = 0.0;
        for i in 0..=N {
            let w = match i {
                0 | N => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let (sin, cos) = scx_num::fmath::sin_cos(0.5 * PI * f64::from(i) / f64::from(N));
            let rho = a + r - r * cos;
            let depth = r * (1.0 - sin);
            sum += w * depth * 2.0 * rho * scx_num::fmath::acos(x0 / rho) * r * sin;
        }
        3.0 * segment + sum * 0.5 * PI / f64::from(3 * N)
    };
    let frame = Frame::new(Point3::new(0.0, 0.0, 17.0), Vec3::Z, Vec3::X).unwrap();
    let cyl = with_cx(|cx| {
        scx_make::cylinder(&frame, Length::from_mm(a), Length::from_mm(4.0), cx)
            .unwrap()
            .body
    });
    let cut =
        |b: &Brep, c: &Brep| with_cx(|cx| boolean(b, c, BooleanOp::Subtract, cx).unwrap().body);
    let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]);
    let round = rounded(&cut(&plate, &cyl), &[Point3::new(-a, 0.0, 20.0)], r);
    let part = cut(
        &round,
        &block([-21.0, -21.0, -1.0], [21.0 + x0, 42.0, 22.0]),
    );
    let outer = (20.0 - x0) * 40.0 * 20.0 - hole(a, r, x0);
    close(vol(&part), outer, "the part");
    for t in [0.5, 1.0, 1.4] {
        let cavity = (20.0 - x0 - 2.0 * t) * (40.0 - 2.0 * t) * (20.0 - 2.0 * t)
            - hole(a + t, r - t, x0 + t);
        let shelled = with_cx(|cx| {
            scx_offset::shell(&part, &[], Length::from_mm(-t), Join::Extend, cx)
                .unwrap_or_else(|e| panic!("shelled {t}: {e:?}"))
                .body
        });
        close(vol(&shelled), outer - cavity, &format!("shelled {t}"));
        let class = with_cx(|cx| scx_check::check(&shelled, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "shelled {t}");
    }
}
