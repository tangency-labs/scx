// Written for solidcorex. Apache-2.0.
//! Shells the pin built or refused by name at its re-pin (303f928276), ported from its
//! `solidcore-ops` offset tests (area ledger-offset-5, research 88).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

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

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn up(at: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The pin's `make_box(corner, size)`.
fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    scx_make::block(
        &up(at),
        size.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// The edge of `b` whose middle is `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            (mid - p).length() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "one edge with its middle at {p:?}");
    found[0]
}

fn chamfered(b: &Brep, edges: Vec<EdgeId>, c: f64) -> Brep {
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(c))),
        section: Section::Chord,
    }];
    with_cx(|cx| blend(b, &asks, cx).unwrap().done.body)
}

/// The plane face of `b` in the plane `n . x = h`.
fn in_plane(b: &Brep, n: [f64; 3], h: f64) -> FaceId {
    let n = Vec3::new(n[0], n[1], n[2]);
    let on = |q: Point3| ((q - Point3::new(0.0, 0.0, 0.0)).dot(n) - h).abs() < 1e-6 * n.length();
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            let Surface::Plane(s) = f.surface() else {
                return false;
            };
            s.frame().z().as_vec().cross(n).length() < 1e-9 * n.length()
                && f.uses().all(|u| on(u.start().point()))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "one face in the plane {n:?} . x = {h}");
    found[0]
}

fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, open, mm(t), Join::Extend, cx).map(|d| d.body))
}

/// The pin's `slotted_block_with_a_chamfer`: a block `size` with a slot `width` wide cut
/// through it from top to bottom, from `slot` out through the block's far side in y, and the
/// top edge of one of the slot's walls, through `edge`, chamfered by `chamfer`.
fn slotted_block_with_a_chamfer(
    size: [f64; 3],
    slot: [f64; 2],
    width: f64,
    edge: [f64; 3],
    chamfer: f64,
) -> Brep {
    let slot_box = block(
        [slot[0], slot[1], -1.0],
        [width, size[1] - slot[1] + 1.0, size[2] + 2.0],
    );
    let b = cut(&block([0.0; 3], size), &slot_box);
    let e = edge_at(&b, edge);
    chamfered(&b, vec![e], chamfer)
}

/// The pin's solidcraft#17130 (`a_shell_thicker_than_a_chamfer_drops_the_chamfer_from_its_cavity`):
/// an inward shell thicker than a small chamfer. A chamfer of c between two faces at a right
/// angle is c sqrt 2 wide and its inset narrows by 2 t tan 22.5 deg, so it closes at
/// t = c / (2 - sqrt 2), 0.854 for c = 0.5; past that the cavity is the unchamfered body's.
///
/// First body: 37.5 x 37.5 x 7.5 with a slot 10 wide from (12.5, 20), 17.5 long, the top edge
/// of its wall x = 22.5 chamfered 0.5; open at the bottom. Its volume is
/// (37.5^2 - 10 17.5) 7.5 - 0.125 17.5 = 9232.1875, and the cavity at a wall of t is
/// ((37.5 - 2t)^2 - (10 + 2t) 17.5) (7.5 - t): 4824.875 at 2 and 6826.625 at 1.
///
/// Second body: 20 x 40 x 15 with a slot 7.5 wide from (5, 20), 20 long, the top edge of its
/// wall x = 5 chamfered 0.5; open at the side x = 20. Its volume is
/// (20 40 - 7.5 20) 15 - 0.125 20 = 9747.5, and the cavity at t is
/// ((20 - t)(40 - 2t) - (7.5 + 2t) 20)(15 - 2t): 4598 at 2 and 6916 at 1.
///
/// Either shell: 20 faces, 51 edges, 34 vertices (the pin's counts).
#[test]
fn a_shell_thicker_than_a_chamfer_drops_the_chamfer_from_its_cavity() {
    for (t, first, second) in [(2.0, 4824.875, 4598.0), (1.0, 6826.625, 6916.0)] {
        let b = slotted_block_with_a_chamfer(
            [37.5, 37.5, 7.5],
            [12.5, 20.0],
            10.0,
            [22.5, 28.75, 7.5],
            0.5,
        );
        assert!(rel(vol(&b), 9232.1875) < 1e-12, "{}", vol(&b));
        let open = in_plane(&b, [0.0, 0.0, 1.0], 0.0);
        let s = shelled(&b, &[open], -t).unwrap_or_else(|e| panic!("first {t}: {e:?}"));
        let want = 9232.1875 - first;
        assert!(rel(vol(&s), want) < 1e-9, "{t}: {} {want}", vol(&s));
        assert_eq!(counts(&s), [20, 51, 34], "{t}");
        solid(&s);

        let b = slotted_block_with_a_chamfer(
            [20.0, 40.0, 15.0],
            [5.0, 20.0],
            7.5,
            [5.0, 30.0, 15.0],
            0.5,
        );
        assert!(rel(vol(&b), 9747.5) < 1e-12, "{}", vol(&b));
        let open = in_plane(&b, [1.0, 0.0, 0.0], 20.0);
        let s = shelled(&b, &[open], -t).unwrap_or_else(|e| panic!("second {t}: {e:?}"));
        let want = 9747.5 - second;
        assert!(rel(vol(&s), want) < 1e-9, "{t}: {} {want}", vol(&s));
        assert_eq!(counts(&s), [20, 51, 34], "{t}");
        solid(&s);
    }
}

/// The pin's solidcraft#17130 where the strips that close meet each other: the 30 x 20 x 10
/// block with its four top edges chamfered 0.5, shelled closed with a wall of 2. The chamfers
/// take the frame between the top and the top inset by s, s from 0 to c:
/// int (600 - (30 - 2s)(20 - 2s)) ds = 50 c^2 - 4 c^3 / 3. None has an inset, so the cavity is
/// the plain block's, 26 x 16 x 6 (6 faces, 12 edges, 8 vertices), inside the outside's 10,
/// 20 and 12.
#[test]
fn a_closed_shell_thicker_than_the_chamfers_round_a_top_has_a_plain_cavity() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let picked = vec![
        edge_at(&b, [15.0, 0.0, 10.0]),
        edge_at(&b, [15.0, 20.0, 10.0]),
        edge_at(&b, [0.0, 10.0, 10.0]),
        edge_at(&b, [30.0, 10.0, 10.0]),
    ];
    let b = chamfered(&b, picked, 0.5);
    let body = 6000.0 - (50.0 * 0.25 - 4.0 * 0.125 / 3.0);
    assert!(rel(vol(&b), body) < 1e-12, "{}", vol(&b));
    let s = shelled(&b, &[], -2.0).unwrap();
    let want = body - 26.0 * 16.0 * 6.0;
    assert!(rel(vol(&s), want) < 1e-9, "{} {want}", vol(&s));
    assert_eq!(counts(&s), [16, 32, 20]);
    solid(&s);
}

/// The pin's solidcraft#17130 where the strip that closes is not the chamfer: a 10 x 30 x 10
/// block with both long top edges chamfered 4.5, leaving a top 1 wide between two faces at
/// 45 deg to it. Its inset closes at t = 1.207, so at a wall of 2 the chamfers' insets meet in
/// a ridge: in section a rectangle 6 by 5.5 - 2 sqrt 2 under a triangle 6 wide and 3 high,
/// 42 - 12 sqrt 2, over a length of 26. The body is (100 - 4.5^2) 30 = 2392.5. The cavity has
/// 7 faces, 15 edges and 10 vertices, inside the outside's 8, 18 and 12.
#[test]
fn a_shell_thicker_than_a_top_between_two_chamfers_ends_in_a_ridge() {
    let b = block([0.0; 3], [10.0, 30.0, 10.0]);
    let picked = vec![
        edge_at(&b, [0.0, 15.0, 10.0]),
        edge_at(&b, [10.0, 15.0, 10.0]),
    ];
    let b = chamfered(&b, picked, 4.5);
    assert!(rel(vol(&b), 2392.5) < 1e-12, "{}", vol(&b));
    let s = shelled(&b, &[], -2.0).unwrap();
    let want = 2392.5 - 26.0 * (42.0 - 12.0 * std::f64::consts::SQRT_2);
    assert!(rel(vol(&s), want) < 1e-9, "{} {want}", vol(&s));
    assert_eq!(counts(&s), [15, 33, 22]);
    solid(&s);
}

/// The pin's `opposing_opening_tubes_refuse_when_their_original_rails_meet` (row `PF1867`):
/// a cylinder r 5, 20 long, cut on y = -4, has a six-wide opening, its rails at x = -3 and
/// x = 3. Shelled open at the cut by a wall t >= 1, the moved circle r 5 - t misses (or at 1
/// touches) the opening, so the cavity runs out to it between the tubes of radius t about
/// the rails: in section the disc D of radius 5 - t and the triangle T from the axis to the
/// rails, less the two tubes' discs. Their width 6 - 2t closes at 3 (the pin's `FaceCloses`,
/// naming the cut face), though the cylinder itself permits an inset up to 5.
///
/// Closed form: with theta = 2 atan(3/4) the angle T spans at the axis and acos(3/5) its
/// angle at each rail, the section is 25 (2 pi - theta) / 2 + 12, and the cavity's
/// pi (5 - t)^2 + 12 - (5 - t)^2 theta / 2 - t^2 acos(3/5) (T meets D in the sector of D it
/// spans, since 5 - t <= 4, and each tube in its corner's sector, apart for t < 3), over the
/// length 20 - 2t between the moved caps.
#[test]
fn opposing_opening_tubes_refuse_when_their_original_rails_meet() {
    use scx_num::fmath::{acos, atan2};
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(-3.0, -4.0), p(3.0, -4.0)),
        Segment::arc(p(0.0, 0.0), p(3.0, -4.0), p(-3.0, -4.0), Sense::Forward),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = scx_make::extrude(
        &region,
        &up([0.0; 3]),
        scx_make::Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let pi = core::f64::consts::PI;
    let theta = 2.0 * atan2(3.0, 4.0);
    let section = 25.0 * (2.0 * pi - theta) / 2.0 + 12.0;
    assert!(rel(vol(&body), 20.0 * section) < 1e-12, "{}", vol(&body));
    let open = in_plane(&body, [0.0, -1.0, 0.0], 4.0);
    for t in [1.0, 1.5, 2.0, 2.5, 2.99] {
        let s = shelled(&body, &[open], -t).unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let d = 5.0 - t;
        let cavity = pi * d * d + 12.0 - d * d * theta / 2.0 - t * t * acos(0.6);
        let want = 20.0 * section - cavity * (20.0 - 2.0 * t);
        assert!(rel(vol(&s), want) < 1e-9, "{t}: {} {want}", vol(&s));
        solid(&s);
    }
    for t in [3.0, 3.01, 4.0] {
        match shelled(&body, &[open], -t) {
            Err(OffsetError::FaceCloses { face, largest, .. }) => {
                assert_eq!(face, open);
                assert!((largest.mm() - 3.0).abs() < 1e-12, "{largest:?}");
            }
            other => panic!("wall {t}: {:?}", other.map(|b| (vol(&b), counts(&b)))),
        }
    }
}

/// The pin's #22792 split sphere: a ball r 1200 cut to -240 <= z <= 720, with a notch r 115
/// from `base` up `height`, its axis 960 from the ball's (at (953.12, 114.73)), so the notch
/// crosses the sphere's seam (y = 0) and has its own seam on its outer side.
fn split_sphere(base: f64, height: f64) -> Brep {
    split_sphere_cut(base, height, false)
}

/// [`split_sphere`], with `kept_above` cutting the ball at z = -240 the way the app's Split
/// Body does (#27161): keeping its intersection with a box above that plane, rather than
/// subtracting a box below it.
fn split_sphere_cut(base: f64, height: f64, kept_above: bool) -> Brep {
    let ball = scx_make::sphere(
        &up([0.0; 3]),
        mm(1200.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let top = block([-1300.0, -1300.0, 720.0], [2600.0, 2600.0, 600.0]);
    let b = cut(&ball, &top);
    let b = if kept_above {
        let above = block([-1300.0, -1300.0, -240.0], [2600.0, 2600.0, 1600.0]);
        with_cx(|cx| boolean(&b, &above, BooleanOp::Intersect, cx))
            .unwrap()
            .body
    } else {
        let below = block([-1300.0, -1300.0, -1300.0], [2600.0, 2600.0, 1060.0]);
        cut(&b, &below)
    };
    let notch = scx_make::cylinder(
        &up([953.120_200_226_940_8, 114.725_254_060_978_67, base]),
        mm(115.0),
        mm(height),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    cut(&b, &notch)
}

/// The pin's #22792: the split sphere shelled 120 inward, closed. In the cavity both seams lie
/// in the notch's slot, so the offsets of the sphere and the notch lose their seams and the
/// edge they share breaks into two branches. Hand values (the pin's, by the area of each
/// height's section): the body 3899274073.70668, the shell 1571977505.58073713.
#[test]
fn a_split_sphere_notched_across_its_seam_shells_closed() {
    let b = split_sphere(-240.0, 960.0);
    assert!(rel(vol(&b), 3_899_274_073.706_684) < 1e-9, "{}", vol(&b));
    let s = shelled(&b, &[], -120.0).unwrap();
    assert!(rel(vol(&s), 1_571_977_505.580_737_1) < 1e-9, "{}", vol(&s));
    solid(&s);
}

/// The edges of [`split_sphere_cut`]'s body that run along its floor rim, the circle of
/// radius 1175.76 at z = -240 (an edge with both ends on it; the notch's floor circle has
/// none there), with each one's curve and interval.
fn floor_rim(b: &Brep) -> Vec<(EdgeId, scx_curve::Curve, Extent1d)> {
    // the rim's radius squared, 1200^2 - 240^2; within 1e-2 mm^2 is within about 4e-6 mm
    let radius_squared = 1_382_400.0;
    let on = |v| {
        let p = b.vertex(v).unwrap().point();
        (p.z + 240.0).abs() < 1e-6 && (p.x * p.x + p.y * p.y - radius_squared).abs() < 1e-2
    };
    b.edges()
        .filter_map(|e| {
            let [v0, v1] = e.ends();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            (on(v0) && on(v1)).then(|| (e.id(), curve.clone(), *interval))
        })
        .collect()
}

/// `b` with `edge` split at its curve's parameter `t`.
fn split_at(b: &Brep, edge: EdgeId, t: f64) -> Brep {
    let s = with_cx(|cx| scx_local::split_edge(b, edge, t, cx)).unwrap();
    assert!(matches!(s.at, scx_local::SplitAt::Made { .. }), "{t}");
    s.done.body
}

/// `b` with its floor rim split where the direction `toward` (in the xy plane, from the axis;
/// the seam's foot is at +x) meets it, wherever along the rim that lies: the point of the rim
/// edges, sampled 4000 times each, farthest along that direction (the pin's
/// `split_floor_rim_at`).
fn split_floor_rim_at(b: &Brep, toward: [f64; 2]) -> Brep {
    let [c, s] = toward;
    let mut best: Option<(f64, EdgeId, f64)> = None;
    for (e, curve, interval) in floor_rim(b) {
        for i in 0..=4000_u32 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 4000.0;
            let p = curve.point(t);
            let along = p.x * c + p.y * s;
            if best.is_none_or(|(most, _, _)| along > most) {
                best = Some((along, e, t));
            }
        }
    }
    let (_, e, t) = best.unwrap();
    split_at(b, e, t)
}

/// [`split_sphere_cut`] kept above, its floor rim made the pin's two arcs: scx's Split Body
/// cut leaves the rim one closed edge from the seam's foot, where the pin's leaves two arcs
/// with a joint a quarter turn from the seam, at (0, 1175.76, -240). The joint is put there.
fn split_sphere_in_two_arcs() -> Brep {
    let b = split_sphere_cut(-240.0, 960.0, true);
    let b = if floor_rim(&b).len() == 1 {
        split_floor_rim_at(&b, [0.0, 1.0])
    } else {
        b
    };
    assert_eq!(floor_rim(&b).len(), 2);
    b
}

/// The pin's #27161: #22792's split sphere cut the way the app's Split Body cuts it, the part
/// above z = -240 kept as its intersection with a box, its floor rim two arcs from the seam's
/// foot (1175.76, 0, -240) to a joint and back: a closed chain of two edges, where the
/// subtraction leaves one closed edge. The pin refused the shell before #27161 ("loses its
/// surface's seam, which meets the face's boundary at 1 end on 2 rims"). Hand values as
/// [`a_split_sphere_notched_across_its_seam_shells_closed`]. The counts are scx's own (scx
/// keeps no seam vertex the pin keeps): the kept-above body before the joint is
/// [`split_sphere`]'s, and the joint adds one edge and one vertex.
#[test]
fn a_split_sphere_notched_across_its_seam_shells_closed_with_its_rim_in_two_arcs() {
    let one = split_sphere_cut(-240.0, 960.0, true);
    assert_eq!(counts(&one), counts(&split_sphere(-240.0, 960.0)));
    assert!(
        rel(vol(&one), 3_899_274_073.706_684) < 1e-9,
        "{}",
        vol(&one)
    );
    let s = shelled(&one, &[], -120.0).unwrap();
    assert!(rel(vol(&s), 1_571_977_505.580_737_1) < 1e-9, "{}", vol(&s));
    let b = split_sphere_in_two_arcs();
    let [f, e, v] = counts(&one);
    assert_eq!(counts(&b), [f, e + 1, v + 1]);
    assert!(rel(vol(&b), 3_899_274_073.706_684) < 1e-9, "{}", vol(&b));
    let s = shelled(&b, &[], -120.0).unwrap();
    assert!(rel(vol(&s), 1_571_977_505.580_737_1) < 1e-9, "{}", vol(&s));
    solid(&s);
}

/// The pin's #27161 rim of three or four edges: the body of
/// [`a_split_sphere_notched_across_its_seam_shells_closed_with_its_rim_in_two_arcs`] with one
/// or both floor-rim arcs split at the middle of their parameter intervals. The extra
/// vertices change no geometry, so the volumes are the same hand values, and each split adds
/// one edge and one vertex to the body.
#[test]
fn a_split_sphere_notched_across_its_seam_shells_closed_with_its_rim_in_three_or_four_arcs() {
    for arcs in 1..=2 {
        let mut b = split_sphere_in_two_arcs();
        let [f, e, v] = counts(&b);
        for (edge, _, interval) in floor_rim(&b).into_iter().take(arcs) {
            b = split_at(&b, edge, 0.5 * (interval.min() + interval.max()));
        }
        assert_eq!(counts(&b), [f, e + arcs, v + arcs], "{arcs}");
        assert!(rel(vol(&b), 3_899_274_073.706_684) < 1e-9, "{arcs}");
        let s = shelled(&b, &[], -120.0).unwrap_or_else(|e| panic!("{arcs}: {e:?}"));
        assert!(
            rel(vol(&s), 1_571_977_505.580_737_1) < 1e-9,
            "{arcs}: {}",
            vol(&s)
        );
        solid(&s);
    }
}

/// The pin's #27161 rim edge wholly cut away: the body of
/// [`a_split_sphere_notched_across_its_seam_shells_closed_with_its_rim_in_two_arcs`] with a
/// vertex on its floor rim about 2 degrees to either side of the seam's foot (at +x; the
/// directions (1, 0.035) and (1, -0.035) are 2.004 degrees from it). The roots lie at about
/// -4.8 and 18.5 degrees, so the vertex is inside the piece of the rim the cut leaves out, and
/// the chain's edge between it and the foot lies wholly on that side. The volumes are the hand
/// values again, and no vertex of the cavity's floor (z = -120, radius squared
/// 1080^2 - 120^2) lies within a degree of the split.
#[test]
fn a_split_sphere_notched_across_its_seam_shells_closed_with_a_rim_edge_wholly_cut_away() {
    for toward in [[1.0, 0.035], [1.0, -0.035]] {
        let [c, s] = toward;
        let b = split_floor_rim_at(&split_sphere_in_two_arcs(), toward);
        assert_eq!(floor_rim(&b).len(), 3, "{s}");
        assert!(rel(vol(&b), 3_899_274_073.706_684) < 1e-9, "{s}");
        let sh = shelled(&b, &[], -120.0).unwrap_or_else(|e| panic!("{s}: {e:?}"));
        assert!(
            rel(vol(&sh), 1_571_977_505.580_737_1) < 1e-9,
            "{s}: {}",
            vol(&sh)
        );
        solid(&sh);
        let kept = sh
            .vertices()
            .filter(|v| {
                let p = v.point();
                let along = p.x * c + p.y * s;
                // cos(1 degree)^2 is 0.999695
                (p.z + 120.0).abs() < 1e-6
                    && along > 0.0
                    && along * along > 0.999_695 * 1_152_000.0 * (c * c + s * s)
            })
            .count();
        assert_eq!(kept, 0, "{s}");
    }
}

/// The same with the notch blind, from z = 0: the shell is this body 3909245488.78918 less
/// the through notch's cavity 2327296568.12595: 1581948920.66323 (the pin's hand values).
#[test]
fn a_split_sphere_with_a_blind_notch_across_its_seam_shells_closed() {
    let b = split_sphere(0.0, 720.0);
    assert!(rel(vol(&b), 3_909_245_488.789_178) < 1e-9, "{}", vol(&b));
    let s = shelled(&b, &[], -120.0).unwrap();
    assert!(rel(vol(&s), 1_581_948_920.663_231) < 1e-9, "{}", vol(&s));
    solid(&s);
}

/// The pin's #18252 (`a_blocks_sides_drafted_in_under_two_pins_on_its_rim_build_to_their_closed_forms`,
/// stress corpus S3289's pins on a block): a 4 x 3 x 2 block, two pins r 0.145, 0.29 high,
/// on its top at (1.76, +-0.155), each reaching x = 1.905, inside the rim at 2. The +X side
/// (then all four sides) drafted 3 degrees about z = 0, leaning in, comes in to
/// x = 2 - 2 t at the top (t = tan 3 degrees), under both pins: each pin's foot runs past the
/// rim, the part past it the pin's underside. Each pin adds pi 0.145^2 0.29: the +X side
/// alone 24 - 6 t + 2 pin, all four 24 - 28 t + 32 t^2 / 3 + 2 pin.
#[test]
fn a_blocks_sides_drafted_in_under_two_pins_on_its_rim_build_to_their_closed_forms() {
    use scx_num::vector3d::UnitVec3;
    use scx_surface::Plane;
    let pi = core::f64::consts::PI;
    let pin = pi * 0.145 * 0.145 * 0.29;
    let angle = 3.0_f64.to_radians();
    let t = scx_num::fmath::tan(angle);
    let one_side = 24.0 - 6.0 * t + 2.0 * pin;
    let four = 24.0 - 28.0 * t + 32.0 / 3.0 * t * t + 2.0 * pin;
    for (all, want) in [(false, one_side), (true, four)] {
        let mut b = block([-2.0, -1.5, 0.0], [4.0, 3.0, 2.0]);
        for y in [-0.155, 0.155] {
            let p = scx_make::cylinder(
                &up([1.76, y, 2.0]),
                mm(0.145),
                mm(0.29),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body;
            b = with_cx(|cx| boolean(&b, &p, BooleanOp::Union, cx))
                .unwrap()
                .body;
        }
        let mut faces = vec![in_plane(&b, [1.0, 0.0, 0.0], 2.0)];
        if all {
            faces.push(in_plane(&b, [-1.0, 0.0, 0.0], 2.0));
            faces.push(in_plane(&b, [0.0, 1.0, 0.0], 1.5));
            faces.push(in_plane(&b, [0.0, -1.0, 0.0], 1.5));
        }
        let neutral = Plane::new(Frame::WORLD);
        let d = with_cx(|cx| {
            scx_offset::draft_faces(
                &b,
                &faces,
                &neutral,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(angle),
                cx,
            )
        })
        .unwrap_or_else(|e| panic!("all {all}: {e:?}"));
        let got = vol(&d.body);
        assert!(rel(got, want) < 1e-9, "all {all}: {got} vs {want}");
        assert_eq!(counts(&d.body), [12, 26, 16], "all {all}");
        solid(&d.body);
    }
}
