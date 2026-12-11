// Written for solidcorex. Apache-2.0.
//! The other shells of research 88's PF87: a boss two walls wide (#24980), and the pin's cases
//! scx still refuses, each ignored under the row that holds its cause.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_bodyq::closest_to_point;
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan, cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_sheets, shell};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The frame at `o` about +Z.
fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&at(o), s.map(mm), cx))
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&at(o), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn ball(o: [f64; 3], r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(&at(o), mm(r), cx))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn vol(b: &Brep, acc: f64) -> f64 {
    let acc = RelAccuracy::new(acc).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` shelled by `t` (inward when negative) open at `open`, a solid.
fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Brep {
    let made = with_cx(|cx| shell(b, open, mm(t), Join::Extend, cx))
        .unwrap()
        .body;
    let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Import)).unwrap();
    assert_eq!(found.class, Class::Solid);
    made
}

fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() < rel * want.abs(), "{got} {want}");
}

/// The flat face at height `z`.
fn top(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let (d, e) = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - q).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-6, "no edge at {q:?}");
    e
}

fn blended(body: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

fn on(b: &Brep, f: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|x| f(x.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn is_ball(s: &Surface) -> bool {
    matches!(s, Surface::Sphere(_))
}

fn loft3495() -> Brep {
    use scx_make::loft::{Loft, Section as At, loft};
    let th = atan(0.25);
    let ang = [th, PI / 2.0, PI - th, PI + th, 1.5 * PI, 2.0 * PI - th];
    let on_circle = |a: f64| Point2::new(50.0 * cos(a), 50.0 * sin(a));
    let circle: Vec<Segment> = (0..6)
        .map(|i| Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: on_circle(ang[i]),
            end: on_circle(ang[(i + 1) % 6]),
            sense: Sense::Forward,
        })
        .collect();
    let p = [
        [50.0, 12.5],
        [0.0, 12.5],
        [-50.0, 12.5],
        [-50.0, -12.5],
        [0.0, -12.5],
        [50.0, -12.5],
    ];
    let rect: Vec<Segment> = (0..6)
        .map(|i| {
            Segment::line(
                Point2::new(p[i][0], p[i][1]),
                Point2::new(p[(i + 1) % 6][0], p[(i + 1) % 6][1]),
            )
        })
        .collect();
    with_cx(|cx| {
        loft(
            &[
                At::new(at([0.0; 3]), circle),
                At::new(at([0.0, 0.0, 100.0]), rect),
            ],
            &Loft::new(),
            cx,
        )
    })
    .unwrap()
    .body
}

/// A 100 block with one top edge rounded by 30 and a radius 25 hole down through the round,
/// its axis `y` from the edge's side.
fn holed_round(y: f64) -> Brep {
    let b = block([0.0; 3], [100.0; 3]);
    let b = blended(
        &b,
        vec![edge_at(&b, [50.0, 0.0, 100.0])],
        Size::Radius(mm(30.0)),
        Section::Circle,
    );
    op(
        &b,
        &cylinder([50.0, y, -5.0], 25.0, 110.0),
        BooleanOp::Subtract,
    )
}

/// [`holed_round`] with the hole's upper rim chamfered by 10.
fn fillet_hole(y: f64) -> Brep {
    let b = holed_round(y);
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (hypot(m.x - 50.0, m.y - y) - 25.0).abs() < 1.0 && m.z > 60.0
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 3);
    blended(
        &b,
        rim,
        Size::Chamfer(Chamfer::Equal(mm(10.0))),
        Section::Chord,
    )
}

/// `b` with `faces` on NURBS images of their surfaces.
fn nurbs_image(b: &Brep, faces: &[FaceId]) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = b.edit();
    for &f in faces {
        let face = b.face(f).unwrap();
        // One period: the box encloses its loops outward.
        let x = face.uv_box().unwrap();
        let hi = match face.surface().domain().u.period() {
            Some(p) => x.x_max().min(x.x_min() + p),
            None => x.x_max(),
        };
        // A sphere ends at its poles, and the box may pass one.
        let (lo_v, hi_v) = match face.surface().domain().v {
            ParamDomain::Bounded(v) => (x.y_min().max(v.min()), x.y_max().min(v.max())),
            _ => (x.y_min(), x.y_max()),
        };
        let x = Extent2d::from_bounds(x.x_min(), lo_v, hi, hi_v).unwrap();
        let image = face.surface().to_nurbs(&x).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    for &f in faces {
        d.write_pcurves_fitting(f, &doc, scx_brep::op::Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// #24980's fixture. A boss 2 by 2 by 2 on a block, its opposite walls exactly two walls of 1
/// apart: at 1 the boss holds no cavity and the block keeps its own; just under, the cavity
/// goes up into it. The pin settled its planar trims first, since its check for meeting walls
/// read them; a body here is only read, and its pcurves are written once.
#[test]
fn a_boss_two_walls_wide_holds_no_cavity_and_a_wider_one_does() {
    let b = op(
        &block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
        &block([-1.0, -1.0, 10.0], [2.0, 2.0, 2.0]),
        BooleanOp::Union,
    );
    for t in [1.0, 0.51, 0.5] {
        let (w, boss) = (20.0 - 2.0 * t, 2.0 - 2.0 * t);
        let cavity = w * w * (10.0 - 2.0 * t) + boss * boss * 2.0;
        near(vol(&shelled(&b, &[], -t), 1e-11), 4008.0 - cavity, 1e-10);
    }
}

/// #24967 (solidcore#3495), the pin's
/// `a_circle_to_rectangle_loft_shells_open_at_both_ends`. At each corner's ruling the offsets
/// of the two walls touch by the floor, and a second branch of their intersection crosses the
/// corner there, 0.031 above the floor. The corner runs on through that node.
#[test]
fn a_circle_to_rectangle_loft_shells_open_at_both_ends() {
    let b = loft3495();
    let made = shelled(&b, &[top(&b, 0.0), top(&b, 100.0)], -2.0);
    assert_eq!(
        (
            made.faces().count(),
            made.edges().count(),
            made.vertices().count()
        ),
        (14, 36, 24)
    );
    let len = hypot(100.0, 37.5);
    let faces: Vec<FaceId> = made.faces().map(scx_brep::Face::id).collect();
    for z in [5.0, 50.0, 95.0] {
        let y = 50.0 - 0.375 * z;
        let long = [1.0, -1.0].map(|s| Point3::new(0.0, s * (y - 200.0 / len), z - 75.0 / len));
        let short = [1.0, -1.0].map(|s| Point3::new(s * 48.0, 0.0, z));
        for p in long.into_iter().chain(short) {
            let n = closest_to_point(
                &made,
                &faces,
                &[],
                p,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            assert!(n.distance.mm() < 1e-6, "{p:?} {:?}", n.distance);
        }
    }
}

/// #25935 (the pin's `a_block_joined_across_a_shelled_circle_to_rectangle_loft_builds`): a
/// 70 x 25 x 29.5 block joined across the top of the loft shelled open at both ends
/// ([`a_circle_to_rectangle_loft_shells_open_at_both_ends`]): x -70..0, y -12.5..12.5,
/// z 70.5..100, its top in the rim's plane and its sides through the rectangle's long top
/// edges. A ruling of the loft's corner wall lies in a side's plane and meets the top edge
/// where the plane is tangent to the wall, a singular point of their intersection. The pin's
/// marcher stopped 2e-5 short of that point and the join was refused with the loop left open;
/// it now ends the curve on the point (`singular_splits::end_curves_at_singular_points`).
/// scx's march ends a branch on a proved node it reaches (`general::march`), so this holds
/// the answer: one valid solid holding the shell and part of the block (less than all of it:
/// the block overlaps the wall).
///
/// The block's top edge runs along the outer wall's straight top side, of degree 2, and on
/// past the patch's corner: the edge-face test reads the overlap from the side's control
/// points before any search (PF1856). The cavity is bounded by the walls' inner offsets,
/// which have no closed form, so the volume is checked by inclusion and exclusion against
/// the shell and the block's intersection, the block's own volume exact.
///
/// The block's side plane `y = 12.5` holds the long wall's whole top side and its ruling
/// where the arc passes `y = 12.5`, the plane tangent to the wall where they meet on the
/// patch's side: the side is a rim run and the ruling is traced as the quotient's zero set
/// off it (PF1859).
#[test]
fn a_block_joined_across_a_shelled_circle_to_rectangle_loft_builds() {
    let b = loft3495();
    let shell = &shelled(&b, &[top(&b, 0.0), top(&b, 100.0)], -2.0);
    let joined = op(
        shell,
        &block([-70.0, -12.5, 70.5], [70.0, 25.0, 29.5]),
        BooleanOp::Union,
    );
    let found = with_cx(|cx| scx_check::check(&joined, cx, Scope::Import)).unwrap();
    assert_eq!(found.class, Class::Solid);
    let (v, s) = (vol(&joined, 1e-9), vol(shell, 1e-9));
    let b = 70.0 * 25.0 * 29.5;
    assert!(v > s && v < s + b, "{v} against the shell's {s}");
    let tool = block([-70.0, -12.5, 70.5], [70.0, 25.0, 29.5]);
    near(vol(&tool, 1e-12), b, 1e-12);
    let common = vol(&op(shell, &tool, BooleanOp::Intersect), 1e-9);
    assert!(common > 0.0 && common < b, "{common}");
    near(v + common, s + b, 1e-8);
}

/// The volume of [`holed_round`] by Simpson's rule over the hole's sections across `y`, split
/// where the round meets the flat top.
fn holed_round_volume(y: f64) -> f64 {
    let section = |a: f64| {
        let d = 30.0 - (y + 25.0 * sin(a));
        let top = if d > 0.0 {
            70.0 + (900.0 - d * d).sqrt()
        } else {
            100.0
        };
        1250.0 * cos(a) * cos(a) * top
    };
    let simpson = |a: f64, b: f64| {
        let h = (b - a) / 2000.0;
        let inner: f64 = (1..2000)
            .map(|i| f64::from(2 + 2 * (i % 2)) * section(a + h * f64::from(i)))
            .sum();
        (section(a) + inner + section(b)) * h / 3.0
    };
    let s = (30.0 - y) / 25.0;
    let kink = atan(s / (1.0 - s * s).sqrt());
    let hole = simpson(-PI / 2.0, kink) + simpson(kink, PI / 2.0);
    1e6 - 90_000.0 * (1.0 - PI / 4.0) - hole
}

/// #24797: the chamfer of the hole's rim on a rounded edge, at the pin's volume. The pin has
/// (11, 27, 17): scx parts the chamfer's face where its rail leaves the flat top for the round.
fn rim_chamfered(y: f64, want: f64) {
    near(vol(&holed_round(y), 1e-8), holed_round_volume(y), 1e-8);
    let b = fillet_hole(y);
    assert_eq!(
        (b.faces().count(), b.edges().count(), b.vertices().count()),
        (13, 33, 21)
    );
    let found = with_cx(|cx| scx_check::check(&b, cx, Scope::Import)).unwrap();
    assert_eq!(found.class, Class::Solid);
    near(vol(&b, 1e-8), want, 1e-8);
}

/// The rim's traced edge is cut just past one of its vertices: an end off the round bent its
/// last span and the chamfer read a fold there (PF770).
#[test]
#[ignore = "slow tier: about 40 s; cargo test -p scx-offset -- --ignored"]
fn a_holes_rim_45_from_a_rounded_edges_side_is_chamfered() {
    rim_chamfered(45.0, 778_175.144_677_292);
}

#[test]
#[ignore = "slow tier: about 90 s; cargo test -p scx-offset -- --ignored"]
fn a_holes_rim_40_from_a_rounded_edges_side_is_chamfered() {
    rim_chamfered(40.0, 779_956.511_896_150);
}

/// #24797, the pin's `cube_with_fillet_punctured_by_chamfered_hole_shells_closed_and_open`: a
/// hole through a rounded edge, its rim chamfered, the hole's axis `y` from the edge's side.
/// Both shells are solids, and the open one lacks the slab under the bottom (the pin's test).
/// The pin's counts are (22, 56, 36) closed and open, on its 11 faces; scx parts the chamfer
/// where its rails leave the flat top for the round (13 faces, [`rim_chamfered`]), so its
/// shells have `counts`: each part's offset is a face, the cone parts met with the blend
/// parts' nets at stations and the blend parts' tangent rulings carried (row `PF770`). Each
/// shell's volume is the pin's, `pin`, closed and open, to 1e-8.
fn punctured(y: f64, counts: [(usize, usize, usize); 2], pin: [f64; 2]) {
    let b = fillet_hole(y);
    let closed = shelled(&b, &[], -2.0);
    let open = shelled(&b, &[top(&b, 0.0)], -2.0);
    for ((s, want), v) in [&closed, &open].into_iter().zip(counts).zip(pin) {
        assert_eq!(
            (s.faces().count(), s.edges().count(), s.vertices().count()),
            want
        );
        near(vol(s, 1e-10), v, 1e-8);
    }
    let slab = (96.0 * 96.0 - PI * 27.0 * 27.0) * 2.0;
    assert!((vol(&closed, 1e-8) - vol(&open, 1e-8) - slab).abs() < 1e-2);
}

/// At y 45 the chamfer's cone parts meet its blend parts at creases that turn tangent at the
/// hole's rail; their offsets are met at stations and the gate leaves those pairs to that
/// construction (row `PF1677`).
#[test]
#[ignore = "slow tier: about 120 s; cargo test -p scx-offset -- --ignored"]
fn a_chamfered_hole_45_from_a_rounded_edges_side_shells() {
    punctured(
        45.0,
        [(26, 68, 44), (26, 68, 44)],
        [133_827.269_336, 119_975.711_425],
    );
}

#[test]
#[ignore = "slow tier: about 60 s; cargo test -p scx-offset -- --ignored"]
fn a_chamfered_hole_40_from_a_rounded_edges_side_shells() {
    punctured(
        40.0,
        [(25, 67, 44), (25, 67, 44)],
        [133_626.834_441, 119_775.276_530],
    );
}

/// #24407. An eighth of a ball whose cap is a NURBS image, one side of it a pole: its offsets
/// are the concentric caps, and its shells the concentric eighths.
#[test]
fn a_nurbs_cap_with_a_pole_offsets_and_shells() {
    let b = op(
        &ball([0.0; 3], 10.0),
        &block([0.0; 3], [12.0; 3]),
        BooleanOp::Intersect,
    );
    let cap = on(&b, is_ball);
    let b = nurbs_image(&b, &cap);
    let sheet = |d: f64| with_cx(|cx| offset_sheets(&b, &[(cap[0], mm(d))], 0.01, cx));
    for d in [-2.0, 2.0] {
        let got = area(
            &sheet(d).unwrap().done.body,
            RelAccuracy::new(1e-8).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        near(got.unwrap().value, 0.5 * PI * (10.0 + d) * (10.0 + d), 1e-6);
    }
    assert!(sheet(-10.5).is_err(), "past the centre");
    let flats: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !cap.contains(f))
        .collect();
    for (t, want) in [(-1.0, PI / 6.0 * 271.0), (1.0, PI / 6.0 * 331.0)] {
        near(vol(&shelled(&b, &flats, t), 1e-8), want, 1e-6);
    }
}

/// #24407. A cylinder with a half ball on it, the ball in two NURBS halves that meet at its
/// pole, open at the bottom.
#[test]
fn a_cylinder_with_a_nurbs_dome_shells_inward() {
    nurbs_dome_shells(-1.0, 1112.0 / 3.0 * PI, true);
}

/// As the test above, outward. Apart from it because each is most of a minute (docs/13, PF773).
#[test]
fn a_cylinder_with_a_nurbs_dome_shells_outward() {
    nurbs_dome_shells(1.0, 1292.0 / 3.0 * PI, false);
}

/// `crossed`: also run the crossing search on the shell. The outward shell's search is
/// about 38 s, spent on the halves' pole pair it refuses (row PF2850's next slice), so only
/// the inward shell is searched until that slice; both take the same path at the seam.
fn nurbs_dome_shells(t: f64, want: f64, crossed: bool) {
    let b = op(
        &cylinder([0.0; 3], 10.0, 10.0),
        &ball([0.0, 0.0, 10.0], 10.0),
        BooleanOp::Union,
    );
    let middle = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let middle = Surface::Plane(Plane::new(middle.unwrap()));
    let b = with_cx(|cx| split_faces(&b, &on(&b, is_ball), &[Tool::Surface(&middle)], cx))
        .unwrap()
        .body;
    let b = nurbs_image(&b, &on(&b, is_ball));
    let made = shelled(&b, &[top(&b, 0.0)], t);
    near(vol(&made, 1e-8), want, 1e-6);
    if !crossed {
        return;
    }
    // The cylinder's offset meets each dome half's tangentially at the two vertices on its rim,
    // one where the cylinder's seam runs in: the crossing search decides both (corner balls
    // across the seam, row PF2850). The two halves' pair at the pole is the row's next slice.
    let found = with_cx(|cx| scx_check::faces_cross(&made, cx)).unwrap();
    for u in &found.undecided {
        let scx_check::Undecided::SsiRefused { a, b, .. } = u else {
            panic!("{u:?}");
        };
        let nurbs = |f: FaceId| matches!(made.face(f).unwrap().surface(), Surface::Nurbs(_));
        assert!(nurbs(*a) && nurbs(*b), "{u:?}");
    }
}

/// #25120. Half a torus (500, 0.5) with a notch in its flat rim, on the torus's seam and just
/// beside it, open at the flat face. The notch's wall and the torus's offset meet in a curve
/// about 0.1 across on a torus 1000 across.
#[test]
fn a_half_torus_notched_at_its_seam_shells() {
    let torus = with_cx(|cx| scx_make::torus(&at([0.0; 3]), mm(500.0), mm(0.5), cx))
        .unwrap()
        .body;
    let half = op(
        &torus,
        &block([-502.0, -502.0, 0.0], [1004.0, 1004.0, 2.0]),
        BooleanOp::Intersect,
    );
    for a in [0.0_f64, 0.0125] {
        let a = a.to_radians();
        let notch = cylinder([500.5 * cos(a), 500.5 * sin(a), 0.0], 0.06, 0.25);
        let b = op(&half, &notch, BooleanOp::Subtract);
        near(
            vol(&shelled(&b, &[top(&b, 0.0)], -0.05), 1e-10),
            234.403_420_788_661_86,
            1e-8,
        );
    }
}
