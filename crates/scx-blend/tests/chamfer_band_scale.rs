// Written for solidcorex. Apache-2.0.
//! Chamfers whose bands overlap on a plane they share, refused before the build naming the
//! size that fits (the pin's `chamfer_band_scale.rs`, its #3190, #20450, #16645 and #21417
//! cases). The bands are read in closed form (the pin's `planar_bands`), pruned pair by pair
//! by the pin's `overlap_candidate`. Unequal chamfers name the scale that leaves the face a
//! thousand of the zone wide; equal ones name where the bands meet. Each size named builds,
//! against its closed form. Equal chamfers on two edges of one plane face, together wider than it,
//! build their `A ∩ B` instead (rule B, row `PF3953`, the owner's ruling 12-14,
//! re-truthed on purpose, docs/12 `equal-crossing-rounds-built-a-and-b`): a sharp ridge along
//! the face's middle. So do a straight edge and a hole's rim beside it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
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

/// The fit margin: a thousand of the model's zone.
fn margin() -> f64 {
    1000.0 * Document::default().resolution().zone().mm()
}

fn block(y0: f64, width: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, y0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(
        &frame,
        [mm(30.0), mm(width), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The prism over `corners` `h` high, and its top edges' middles.
fn prism(corners: &[(f64, f64)], h: f64) -> (Brep, Vec<[f64; 3]>) {
    let doc = Document::default();
    let n = corners.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body;
    let middles = (0..n)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            [(a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0, h]
        })
        .collect();
    (body, middles)
}

/// The edge whose curve passes through `q` at its middle.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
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

/// The face both edges bound.
fn shared(body: &Brep, a: EdgeId, b: EdgeId) -> FaceId {
    let on = |f: &scx_brep::Face<'_>, e: EdgeId| f.uses().any(|u| u.record().edge == e);
    body.faces()
        .find(|f| on(f, a) && on(f, b))
        .map(scx_brep::Face::id)
        .unwrap()
}

/// `edges` chamfered `size`: the volume of the result, checked a solid, or the refusal.
fn chamfer(body: &Brep, edges: &[EdgeId], size: Size) -> Result<(f64, usize), InsertError> {
    let doc = Document::default();
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section: Section::Chord,
    };
    let done = blend(body, &[ask], &mut PlainCx::new().cx(&doc))?.done.body;
    let report = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid);
    let v = volume(
        &done,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    Ok((v, done.faces().count()))
}

fn fits(result: Result<(f64, usize), InsertError>) -> f64 {
    match result {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        other => panic!("not refused as too large: {other:?}"),
    }
}

fn near(v: f64, want: f64, rel: f64) {
    assert!((v - want).abs() <= rel * want.abs(), "{v} vs {want}");
}

/// The 30 x 2 x 10 block's two top long edges, and its top face.
fn top_pair(y0: f64, width: f64) -> (Brep, [EdgeId; 2], FaceId) {
    let b = block(y0, width);
    let es = [
        edge_at(&b, [15.0, y0, 10.0]),
        edge_at(&b, [15.0, y0 + width, 10.0]),
    ];
    let top = shared(&b, es[0], es[1]);
    (b, es, top)
}

fn distances(d: [f64; 2], along: FaceId) -> Size {
    Size::Chamfer(Chamfer::Distances {
        first: mm(d[0]),
        second: mm(d[1]),
        along,
    })
}

/// Unequal chamfers (`d` along the top, then down the side) on the 2-wide top: refused
/// naming the scale `lambda = (2 - margin) / (2 d0)` of the ask, in its larger distance.
/// Chamfered `lambda d` the block builds: 600 less two right triangles of legs
/// `lambda d0`, `lambda d1` along 30.
fn unequal(d: [f64; 2]) {
    let (b, es, top) = top_pair(0.0, 2.0);
    let named = fits(chamfer(&b, &es, distances(d, top)));
    let lambda = (2.0 - margin()) / (2.0 * d[0]);
    near(named, lambda * d[0].max(d[1]), 1e-12);
    let (v, faces) = chamfer(&b, &es, distances(d.map(|x| x * lambda), top)).unwrap();
    near(v, 600.0 - 30.0 * lambda * d[0] * lambda * d[1], 1e-12);
    assert_eq!(faces, 8, "the top face kept, the margin wide");
}

/// #3190 (the pin's `unequal_chamfers_too_large_name_the_scale_that_leaves_the_margin`).
#[test]
fn unequal_chamfers_too_large_name_the_scale_that_leaves_the_margin() {
    unequal([1.5, 3.0]);
}

/// The pin's `unequal_chamfers_the_other_way_name_a_scale`: (3, 1.5), whose bands are each
/// wider than the face. Before this check scx refused it unrolled, naming nothing.
#[test]
fn unequal_chamfers_the_other_way_name_a_scale() {
    unequal([3.0, 1.5]);
}

/// The pin's `an_equal_chamfer_too_large_names_its_radius`: equal 1.5 named 1, where the
/// bands meet. Rule B (row `PF3953`) builds the two chamfers' `A ∩ B`: a ridge along the top's
/// middle, 600 less `30 (1.5² − 1² / 4)` = 540, seven faces. At 1 the top is used up: 600 less
/// two triangles of legs 1 along 30.
#[test]
fn an_equal_chamfer_past_where_the_bands_meet_builds_a_ridge() {
    let (b, es, _) = top_pair(0.0, 2.0);
    let (v, faces) = chamfer(&b, &es, Size::Chamfer(Chamfer::Equal(mm(1.5)))).unwrap();
    near(
        v,
        600.0 - 30.0 * crate::x::crossing_chamfers(1.5, 2.0),
        1e-12,
    );
    assert_eq!(faces, 7);
    let (v, faces) = chamfer(&b, &es, Size::Chamfer(Chamfer::Equal(mm(1.0)))).unwrap();
    near(v, 570.0, 1e-12);
    assert_eq!(faces, 7);
}

/// #20450 (the pin's `equal_chamfers_that_exactly_use_up_a_face_build_whatever_its_rounding`):
/// two 1 chamfers on a face 2 wide build, and so they do where the width is 2 only to the
/// rounding of the model's coordinates. A face narrower by 1e-9, which the pin refuses naming its
/// half, builds too: the two meet in a ridge at every size (row `PF8849`).
#[test]
fn equal_chamfers_that_exactly_use_up_a_face_build_whatever_its_rounding() {
    for (y0, width) in [(0.0, 2.0), (6.000_000_000_000_001, 1.999_999_999_999_999_1)] {
        let (b, es, _) = top_pair(y0, width);
        let (v, faces) = chamfer(&b, &es, Size::Chamfer(Chamfer::Equal(mm(1.0)))).unwrap();
        near(v, 570.0, 1e-12);
        assert_eq!(faces, 7, "{y0}: the top used up");
    }
    let width = 2.0 - 1e-9;
    let (b, es, _) = top_pair(0.0, width);
    let (v, faces) = chamfer(&b, &es, Size::Chamfer(Chamfer::Equal(mm(1.0)))).unwrap();
    near(
        v,
        300.0 * width - 30.0 * crate::x::crossing_chamfers(1.0, width),
        1e-12,
    );
    assert_eq!(faces, 7);
}

/// The pin's `chamfering_two_edges_of_a_plate_past_its_width_is_refused`: a 100 x 4 plate's
/// long top edges chamfered 3, which the pin refuses naming 2. Rule B (row `PF3953`) builds
/// the ridge: 4000 less `100 (3² − 2² / 4)` = 3200.
#[test]
fn chamfering_two_edges_of_a_plate_past_its_width_builds_a_ridge() {
    let (b, m) = prism(&[(0.0, 0.0), (100.0, 0.0), (100.0, 4.0), (0.0, 4.0)], 10.0);
    let es = [edge_at(&b, m[0]), edge_at(&b, m[2])];
    let (v, faces) = chamfer(&b, &es, Size::Chamfer(Chamfer::Equal(mm(3.0)))).unwrap();
    near(
        v,
        4000.0 - 100.0 * crate::x::crossing_chamfers(3.0, 4.0),
        1e-12,
    );
    assert_eq!(faces, 7);
}

/// #16645 (the pin's `chamfering_all_128_edges_of_an_outline_builds`): every top edge of a
/// regular 128-gon of radius 60, 20 high, chamfered 1: the prism less `P d^2 / 2 - K d^3 / 3`
/// for the perimeter `P` and `K = n tan(pi / n)`; faces 2 + 2n.
#[test]
fn chamfering_all_128_edges_of_an_outline_builds() {
    let (n, r, h, d) = (128_usize, 60.0, 20.0, 1.0);
    let nf = n as f64;
    let corners: Vec<(f64, f64)> = (0..n)
        .map(|i| {
            let t = TAU * i as f64 / nf;
            (r * fmath::cos(t), r * fmath::sin(t))
        })
        .collect();
    let (b, m) = prism(&corners, h);
    let es: Vec<EdgeId> = m.iter().map(|&p| edge_at(&b, p)).collect();
    let (v, faces) = chamfer(&b, &es, Size::Chamfer(Chamfer::Equal(mm(d)))).unwrap();
    let area = 0.5 * nf * r * r * fmath::sin(TAU / nf);
    let perimeter = 2.0 * nf * r * fmath::sin(PI / nf);
    let k = nf * fmath::tan(PI / nf);
    near(
        v,
        area * h - (perimeter * d * d / 2.0 - k * d * d * d / 3.0),
        1e-12,
    );
    assert_eq!(faces, 2 + 2 * n);
}

/// #21417 (the pin's `opposing_chamfers_on_a_skewed_or_tapered_face_name_their_fit`, its
/// open-ended part): a top 2 wide at x = 0 and `2 + skew` at x = 30. Equal 1.5 chamfers of
/// its long edges meet on the x = 0 cap at `2 cos / (1 + cos)`, which the pin names; there and
/// 0.01 below it the prism builds, less `d^2 / 2` along both edges. Past it they meet in a ridge
/// at any skew (row `PF8849`, Brett D159), which slopes where the face narrows: less what both
/// take, a triangle `o = d (1 + s) - w` wide and `o / (1 + s)` high at each `x`, `s` the slanted
/// edge's setback across the face to its own. 80 degree distance-angle chamfers name the scale
/// `(2 d - margin) / 3` of their 1.5, and build there.
#[test]
fn opposing_chamfers_on_a_skewed_or_tapered_face_name_their_fit() {
    for skew in [1e-14_f64, 1e-6, 1e-3, 0.5] {
        let (b, m) = prism(
            &[(0.0, 0.0), (30.0, 0.0), (30.0, 2.0 + skew), (0.0, 2.0)],
            10.0,
        );
        let es = [edge_at(&b, m[0]), edge_at(&b, m[2])];
        let slant = fmath::hypot(30.0, skew);
        let cos = 30.0 / slant;
        let want = 2.0 * cos / (1.0 + cos);
        let equal = |d: f64| Size::Chamfer(Chamfer::Equal(mm(d)));
        let (v, faces) = chamfer(&b, &es, equal(1.5)).unwrap();
        // both chamfers' prisms, less the integral of `o^2 / (2 (1 + s))` along the 30, `o` linear
        let s = 1.0 + slant / 30.0;
        let (o, p) = (1.5 * s - 2.0, 1.5 * s - 2.0 - skew);
        let twice = 10.0 * (o * o + o * p + p * p) / (2.0 * s);
        near(
            v,
            150.0 * (4.0 + skew) - 1.125 * (30.0 + slant) + twice,
            1e-10,
        );
        assert_eq!(faces, 7);
        for d in [want, want - 0.01] {
            let (v, _) = chamfer(&b, &es, equal(d)).unwrap();
            near(
                v,
                150.0 * (4.0 + skew) - d * d / 2.0 * (30.0 + slant),
                1e-10,
            );
        }
        let top = shared(&b, es[0], es[1]);
        let angled = |k: f64| {
            Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(1.5 * k),
                angle: 80.0 * PI / 180.0,
                along: top,
            })
        };
        let named = fits(chamfer(&b, &es, angled(1.0)));
        let scale = (2.0 * want - margin()) / 3.0;
        near(named, 1.5 * scale, 1e-8);
        chamfer(&b, &es, angled(named / 1.5)).unwrap();
    }
}

/// The pin's `narrow_curved_tip` (#19108): the outline (0, 0) (10, 0) (10, 0.6), a curve from
/// (10, 0.6) tangent there to y = 0.6 and bulging towards the origin, and back down x = 0,
/// swept 10 up. The pin's curve is a quadratic B-spline (control (5, 0.6)); the extrusion
/// here takes lines and arcs, so it is the quarter circle about (10, 10.6) to (0, 10.6),
/// which meets the line y = 0 the same way. The two chamfered top rims, the bottom line and
/// the curve, first meet across the 0.6 strip at x = 10: the bands' nearest pair is at the
/// ends of both edges and square across (the pin's global curve solve, here the common
/// normal of the two curves). The short rim between them stays sharp.
fn narrow_curved_tip(distance: f64, angle: f64) -> Result<(f64, usize), InsertError> {
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 0.6)),
        Segment::arc(p(10.0, 10.6), p(10.0, 0.6), p(0.0, 10.6), Sense::Reversed),
        Segment::line(p(0.0, 10.6), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body;
    let bottom = edge_at(&body, [5.0, 0.0, 10.0]);
    let curved = body
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            (q.z - 10.0).abs() < 1e-9 && q.x > 0.5 && q.x < 9.5 && q.y > 0.7
        })
        .unwrap()
        .id();
    let top = shared(&body, bottom, curved);
    let size = Size::Chamfer(Chamfer::DistanceAngle {
        distance: mm(distance),
        angle,
        along: top,
    });
    chamfer(&body, &[bottom, curved], size)
}

/// The pin's `a_distance_angle_chamfer_past_a_narrow_curved_tip_names_its_fit`: unequal
/// offsets (80 degrees) name the distance that leaves the margin across the 0.6 strip,
/// `(0.6 - margin) / 2`, and that distance builds; so does 0.2.
#[test]
fn a_distance_angle_chamfer_past_a_narrow_curved_tip_names_its_fit() {
    let angle = 80.0_f64.to_radians();
    for distance in [1.0, 0.5] {
        let named = fits(narrow_curved_tip(distance, angle));
        near(named, (0.6 - margin()) / 2.0, 1e-9);
        narrow_curved_tip(named, angle).unwrap();
    }
    narrow_curved_tip(0.2, angle).unwrap();
}

/// The pin's `an_equal_chamfer_names_the_endpoint_contact_of_a_curved_tip`: at 45 degrees the
/// offsets are equal and the fit is where the bands meet, 0.3 exactly, which builds.
#[test]
fn an_equal_chamfer_names_the_endpoint_contact_of_a_curved_tip() {
    let named = fits(narrow_curved_tip(1.0, core::f64::consts::FRAC_PI_4));
    assert!((named - 0.3).abs() <= 1e-12, "{named}");
    narrow_curved_tip(named, core::f64::consts::FRAC_PI_4).unwrap();
}

/// The top edges of the tube between radii 3 and 5, 10 high, about z.
fn tube_top() -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let up = |o: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, o),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let outer = made::cylinder(&up(0.0), mm(5.0), mm(10.0), &doc)
        .unwrap()
        .body;
    let inner = made::cylinder(&up(-1.0), mm(3.0), mm(12.0), &doc)
        .unwrap()
        .body;
    let mut plain = PlainCx::new();
    let tube = scx_boolean::boolean(
        &outer,
        &inner,
        scx_boolean::BooleanOp::Subtract,
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    let top = tube
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()).z - 10.0).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect::<Vec<_>>();
    assert_eq!(top.len(), 2);
    (tube, top)
}

/// Equal chamfers on both top circles of a tube 2 wide: every pair square across is nearest
/// (a stretch of common normals), and 1.2 names 1, where the bands meet. Before the curve arm
/// it was refused breaking through, naming nothing. At 1 the top is used up: the tube less
/// two rings of right triangles of legs 1, at centroid radii 14/3 and 10/3, `152 pi`; at 0.9,
/// `160 pi - 0.81 pi 8`.
#[test]
fn equal_chamfers_across_a_tube_s_top_name_where_the_rings_meet() {
    let (tube, top) = tube_top();
    let named = fits(chamfer(&tube, &top, Size::Chamfer(Chamfer::Equal(mm(1.2)))));
    near(named, 1.0, 1e-12);
    let (v, faces) = chamfer(&tube, &top, Size::Chamfer(Chamfer::Equal(mm(1.0)))).unwrap();
    near(v, 152.0 * PI, 1e-9);
    assert_eq!(faces, 5);
    let (v, faces) = chamfer(&tube, &top, Size::Chamfer(Chamfer::Equal(mm(0.9)))).unwrap();
    near(v, (160.0 - 0.81 * 8.0) * PI, 1e-9);
    assert_eq!(faces, 6);
}

/// Equal chamfers on a plate's top front edge (y = 0) and on the rim of a through hole of
/// radius 1 about (10, 2): the bands, on a line and a circle, are nearest at (10, 0) and
/// (10, 1). At 0.5 the plate (20 x 10 x 5 less the hole, `1000 - 5 pi`) loses a prism of legs 0.5
/// along 20 and a ring of legs 0.5 at centroid radius 7/6. At 0.6 the bands cross at the thin place
/// and the plate loses both all the same, what they share once: at the depth where each reaches `d`
/// past its edge, the circle of radius `1 + d` past the line `2 - d` from its centre (rule B as for two
/// straight edges; issue 3356, where one order of two rounds built so and the pin names 0.5).
#[test]
fn equal_chamfers_on_a_line_and_a_hole_s_rim_cross_at_the_thin_place() {
    let doc = Document::default();
    let at = |o: [f64; 3]| {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let plate = made::block(&at([0.0; 3]), [mm(20.0), mm(10.0), mm(5.0)], &doc)
        .unwrap()
        .body;
    let hole = made::cylinder(&at([10.0, 2.0, -1.0]), mm(1.0), mm(7.0), &doc)
        .unwrap()
        .body;
    let mut plain = PlainCx::new();
    let body = scx_boolean::boolean(
        &plate,
        &hole,
        scx_boolean::BooleanOp::Subtract,
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    let front = edge_at(&body, [10.0, 0.0, 5.0]);
    let rim = body
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            (q.z - 5.0).abs() < 1e-9 && (fmath::hypot(q.x - 10.0, q.y - 2.0) - 1.0).abs() < 1e-9
        })
        .unwrap()
        .id();
    let es = [front, rim];
    let (v, _) = chamfer(&body, &es, Size::Chamfer(Chamfer::Equal(mm(0.5)))).unwrap();
    let ring = TAU * (7.0 / 6.0) * 0.125;
    near(v, 1000.0 - 5.0 * PI - 20.0 * 0.125 - ring, 1e-9);
    // `d = 0.5 + 0.1 t^2`, by Simpson's rule: the lens grows as `t^3` from where the bands meet.
    let lens = |t: f64| {
        let d = 0.5 + 0.1 * t * t;
        let (r, c) = (1.0 + d, 2.0 - d);
        let half = (r * r - c * c).max(0.0).sqrt();
        (r * r * fmath::atan2(half, c) - c * half) * 0.2 * t
    };
    let n = 200_u32;
    let shared = (0..=n)
        .map(|i| {
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * lens(f64::from(i) / f64::from(n))
        })
        .sum::<f64>()
        / (3.0 * f64::from(n));
    let ring = TAU * 1.2 * 0.18;
    for es in [[front, rim], [rim, front]] {
        let (v, faces) = chamfer(&body, &es, Size::Chamfer(Chamfer::Equal(mm(0.6)))).unwrap();
        near(v, 1000.0 - 5.0 * PI - 20.0 * 0.18 - ring + shared, 1e-9);
        assert_eq!(faces, 9);
    }
}
