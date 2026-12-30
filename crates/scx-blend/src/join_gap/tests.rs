// Written for solidcorex. Apache-2.0.
//! Ported from the pin's `blend_corner::join_gap` tests and `blend_corner`'s
//! `blends_join_only_below_the_intersection_tolerance` (#16627, #13911): they check that the
//! code computes the module docs' formulas, rounded up; the bound itself is proved there.

use scx_num::fmath;

use super::*;

fn exact(value: f64) -> Bounded {
    Bounded { value, bound: 0.0 }
}

fn straight(arc: f64) -> EdgeBend {
    EdgeBend {
        curvature: 0.0,
        arc,
    }
}

fn close(got: f64, want: f64) -> bool {
    (got - want).abs() <= 1e-14 * want.abs()
}

#[test]
fn the_overlap_gap_computes_its_formula() {
    let beta = 5.9e-5_f64;
    let (c, s) = (exact(fmath::cos(beta)), exact(fmath::sin(beta)));
    // equal reaches, straight edges: R (sec beta - 1)
    let gap = overlap_gap([exact(1.0); 2], c, s, [straight(1.0); 2]).unwrap();
    let want = 1.0 / fmath::cos(beta) - 1.0;
    assert!(gap.value >= want && gap.value <= want + 1e-15, "{gap:?}");
    assert!(gap.bound < 1e-14, "{gap:?}");
    // a rail of an edge of curvature 0.625 at reach 1: kr = 0.625 / 0.375, the sagitta over
    // X = 2 tan beta, times sec beta
    let bent = EdgeBend {
        curvature: 0.625,
        arc: 1.0,
    };
    let gap = overlap_gap([exact(1.0); 2], c, s, [bent, straight(1.0)]).unwrap();
    let kr = 0.625 / 0.375;
    let x = 2.0 * fmath::tan(beta);
    let sag = kr * x * x / (1.0 + (1.0 - kr * kr * x * x).sqrt());
    let want = 1.0 / fmath::cos(beta) - 1.0 + sag / fmath::cos(beta);
    assert!(
        gap.value >= want && close(gap.value, want),
        "{gap:?} {want}"
    );
    // unequal reaches stand apart by their difference: first order
    let gap = overlap_gap(
        [exact(1.0), exact(0.9)],
        exact(1.0),
        exact(0.0),
        [straight(1.0); 2],
    )
    .unwrap();
    assert!((gap.value - 0.1).abs() < 1e-15);
    // the inputs' bounds carry through
    let wide = Bounded {
        value: 1.0,
        bound: 1e-12,
    };
    let gap = overlap_gap([wide, exact(1.0)], c, s, [straight(1.0); 2]).unwrap();
    assert!(gap.bound >= 1e-12, "{gap:?}");
}

#[test]
fn the_sagitta_exceeds_the_quadratic_term() {
    // k x^2 / (1 + sqrt(1 - k^2 x^2)) > k x^2 / 2, by 7% near k x = 1/2
    let sag = sagitta(1.0, 0.499).unwrap();
    assert!(
        close(
            sag,
            0.499 * 0.499 / (1.0 + (1.0 - 0.499_f64 * 0.499).sqrt())
        ),
        "{sag}"
    );
    assert!(sag > 0.5 * 0.499 * 0.499 * 1.07);
    assert_eq!(sagitta(1.0, 0.51), None);
    assert_eq!(sagitta(f64::NAN, 0.1), None);
    assert_eq!(sagitta(-1.0, 0.1), None);
    assert_eq!(sagitta(0.0, 1e6), Some(0.0));
}

#[test]
fn the_overlap_gap_refuses_what_it_cannot_bound() {
    let one = [exact(1.0); 2];
    let flat = [straight(1.0); 2];
    assert_eq!(overlap_gap(one, exact(0.0), exact(1.0), flat), None);
    assert_eq!(overlap_gap(one, exact(-0.5), exact(0.8), flat), None);
    assert_eq!(
        overlap_gap([exact(f64::NAN), exact(1.0)], exact(1.0), exact(0.0), flat),
        None
    );
    assert_eq!(
        overlap_gap([exact(1.0), exact(-1.0)], exact(1.0), exact(0.0), flat),
        None
    );
    // a zero reach, or one not proved positive: the crossing argument needs `R2 > 0`
    assert_eq!(
        overlap_gap([exact(1.0), exact(0.0)], exact(1.0), exact(0.0), flat),
        None
    );
    let unsure_reach = Bounded {
        value: 1e-12,
        bound: 2e-12,
    };
    assert_eq!(
        overlap_gap([exact(1.0), unsure_reach], exact(1.0), exact(0.0), flat),
        None
    );
    assert_eq!(overlap_gap(one, exact(f64::NAN), exact(0.0), flat), None);
    // a cosine not proved positive
    let unsure = Bounded {
        value: 1e-20,
        bound: 1e-19,
    };
    assert_eq!(overlap_gap(one, unsure, exact(0.0), flat), None);
    // tan beta past 1/2
    assert_eq!(overlap_gap(one, exact(0.8), exact(0.6), flat), None);
    // a rail that may fold at its reach, or bent too much over its run
    let folded = EdgeBend {
        curvature: 1.0,
        arc: 1.0,
    };
    assert_eq!(
        overlap_gap(one, exact(1.0), exact(0.0), [folded, straight(1.0)]),
        None
    );
    let tight = EdgeBend {
        curvature: 0.9,
        arc: 1.0,
    };
    assert_eq!(
        overlap_gap(one, exact(0.9), exact(0.4), [tight, straight(1.0)]),
        None
    );
    // a curvature bound over less edge than the rail runs: 1.05 X
    let beta = 1e-3_f64;
    let x = 2.0 * fmath::tan(beta);
    let (c, s) = (exact(fmath::cos(beta)), exact(fmath::sin(beta)));
    assert_eq!(
        overlap_gap(one, c, s, [straight(1.04 * x), straight(1.0)]),
        None
    );
    assert!(overlap_gap(one, c, s, [straight(1.06 * x), straight(1.0)]).is_some());
    let infinite = EdgeBend {
        curvature: f64::INFINITY,
        arc: 1.0,
    };
    assert_eq!(
        overlap_gap(one, exact(1.0), exact(0.0), [infinite, straight(1.0)]),
        None
    );
}

#[test]
fn a_rail_s_curvature_bound_follows_its_offset() {
    assert_eq!(rail_curvature(0.0, 1.0), Some(0.0));
    assert!(close(rail_curvature(0.25, 1.0).unwrap(), 0.25 / 0.75));
    assert!(rail_curvature(0.25, 1.0).unwrap() >= 0.25 / 0.75);
    assert!(close(rail_curvature(0.5, 1.0).unwrap(), 1.0));
    assert_eq!(rail_curvature(1.0, 1.0), None);
    assert_eq!(rail_curvature(f64::NAN, 1.0), None);
    assert_eq!(rail_curvature(0.1, -1.0), None);
    assert_eq!(rail_curvature(-0.1, 1.0), None);
}

/// #16627: in a body of intersection tolerance 2e-5 blends of size 1 join only below
/// `2 atan(1e-5)`, less the rounding margin, and never at that angle itself; no budget admits
/// no Join; no size keeps the tangency tolerance.
#[test]
fn blends_join_only_below_the_intersection_tolerance() {
    let deg = behind_deg(1.0, 2e-5, 10.0);
    let bound = (2.0 * fmath::atan(1e-5_f64)).to_degrees();
    assert!(deg < bound, "{deg} not below {bound}");
    let a = deg.to_radians();
    assert!(
        2.0 * fmath::tan(a / 2.0) < 2e-5,
        "{a}: the gap reaches the tolerance"
    );
    assert!(deg > bound * (1.0 - 1e-9), "{deg} far below {bound}");
    assert_eq!(behind_deg(1e12, 1e-5, 10.0), 0.0);
    assert_eq!(behind_deg(1.0, 0.0, 10.0), 0.0);
    assert_eq!(behind_deg(1.0, f64::NAN, 10.0), 0.0);
    assert_eq!(behind_deg(f64::NAN, 2e-5, 10.0), 0.0);
    assert_eq!(behind_deg(f64::INFINITY, 2e-5, 10.0), 0.0);
    assert!(close(behind_deg(0.0, 2e-5, 10.0), 10.0));
    // small blends: capped at the tangency tolerance
    assert!(close(behind_deg(1e-9, 2e-5, 2.0), 2.0));
}

/// An equal chamfer's offset `d tan(a / 2)` over a wedge span: the middle of the two ends'
/// offsets, bounded by half their spread and the rounding, so both ends lie within it; one
/// wedge gives the offset there. A chamfer of two distances takes no span (it keeps the
/// first-order bound).
#[test]
fn an_equal_chamfer_s_offset_covers_its_wedge_span() {
    use crate::size::Chamfer;
    use scx_num::units::Length;
    use scx_surface::blend::Section;
    let faces = [FaceId::from_raw(0), FaceId::from_raw(1)];
    let e = EdgeId::from_raw(0);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    };
    let (lo, hi) = (80f64.to_radians(), 100f64.to_radians());
    let r = chamfer_offsets(&ask, e, faces, [lo, hi]).unwrap();
    for w in [lo, hi] {
        let want = fmath::tan(0.5 * w);
        assert!(
            (r.value - want).abs() <= r.bound,
            "{w}: {r:?} against {want}"
        );
    }
    assert!(r.bound < 0.5 * (fmath::tan(0.5 * hi) - fmath::tan(0.5 * lo)) * (1.0 + 1e-12));
    let one = chamfer_offsets(&ask, e, faces, [lo, lo]).unwrap();
    assert!(close(one.value, fmath::tan(0.5 * lo)) && one.bound <= 1e-14);
    assert_eq!(
        offsets(&ask, e, faces, lo, Some([lo, hi])),
        Some(([r.value; 2], r.bound))
    );
    assert_eq!(offsets(&ask, e, faces, lo, None), None);
    let distances = BlendAsk {
        size: Size::Chamfer(Chamfer::Distances {
            first: Length::from_mm(1.0),
            second: Length::from_mm(1.0),
            along: faces[0],
        }),
        ..ask
    };
    assert_eq!(offsets(&distances, e, faces, lo, Some([lo, hi])), None);
}

/// #13911's corners: a plate 2 thick whose top outline is an arc of radius 50 into the
/// corner, then one of radius 40 turning 3.4e-3 degrees further towards the plate, and two
/// equal chamfers 1 on the arcs whose walls are cylinders, turning past #16627's first-order
/// angle (1.15e-3 degrees at the size) but with the shared section over the other chamfer.
/// Their wedges are all square, so the span is a right angle to its rounding, and the
/// over-side bound joins them (the pin's `join_tolerance_deg` with the chamfers' prepared
/// offsets); a chamfer of two distances still turns there.
#[test]
fn equal_chamfers_join_over_past_the_first_order_angle() {
    use crate::size::Chamfer;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::Span;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment};
    use scx_surface::blend::Section;
    use std::f64::consts::PI;

    let k = 3.4e-3_f64.to_radians();
    let p = Point2::new;
    let v = p(0.0, 0.0);
    let (c1, c2) = (p(0.0, 50.0), p(-40.0 * fmath::sin(k), 40.0 * fmath::cos(k)));
    let a = c1 + (v - c1).rotate(-PI / 3.0);
    let e = c2 + (v - c2).rotate(PI / 3.0);
    let doc = Document::default();
    let segs = vec![
        Segment::arc(c1, a, v, Sense::Forward),
        Segment::arc(c2, v, e, Sense::Forward),
        Segment::line(e, p(0.0, 60.0)),
        Segment::line(p(0.0, 60.0), a),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let near = |q: Point3| {
        body.edges()
            .find(|x| match x.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-6
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let top = |c: Point2, turn: f64| {
        let m = c + (v - c).rotate(turn);
        near(Point3::new(m.x, m.y, 2.0))
    };
    let edges = [top(c1, -PI / 6.0), top(c2, PI / 6.0)];
    let side = near(Point3::new(0.0, 0.0, 1.0));
    let corner = body
        .vertices()
        .find(|x| (x.point() - Point3::new(0.0, 0.0, 2.0)).length() < 1e-9)
        .unwrap()
        .id();
    let join = |size: Size| {
        let asks = [BlendAsk {
            edges: edges.to_vec(),
            size,
            section: Section::Chord,
        }];
        let ask_of: BTreeMap<EdgeId, usize> = edges.iter().map(|&x| (x, 0)).collect();
        let mut spans = Spans::new(&asks, &ask_of);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let blended = [(edges[0], &asks[0]), (edges[1], &asks[0])];
        let got = joins_across(&body, corner, blended, side, &mut spans, &mut budget, &stop);
        (got.unwrap(), spans.found)
    };
    let (got, found) = join(Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))));
    assert_eq!(got, Some(Across::Over));
    let [(_, Some([lo, hi]))] = found.as_slice() else {
        panic!("{found:?}")
    };
    assert!(
        (lo - 0.5 * PI).abs() < 1e-12 && (hi - 0.5 * PI).abs() < 1e-12,
        "{lo} {hi}"
    );
    let (got, _) = join(Size::Chamfer(Chamfer::Distances {
        first: Length::from_mm(1.0),
        second: Length::from_mm(1.0),
        along: body.edge(edges[0]).unwrap().fins().next().unwrap().face,
    }));
    assert_eq!(got, None);
}

/// Row PF3165, the control: two walls tangent at the joint all along their side edge (two
/// arcs meeting tangentially, extruded: the walls ruled along the top's normal) keep their
/// Join behind the second blend, read at the feet as at the vertex.
#[test]
fn walls_tangent_all_along_the_side_edge_still_join_behind() {
    use crate::size::Chamfer;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::Span;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment};
    use scx_surface::blend::Section;
    use std::f64::consts::PI;

    let p = Point2::new;
    let v = p(0.0, 0.0);
    let (c1, c2) = (p(0.0, 50.0), p(0.0, 40.0));
    let a = c1 + (v - c1).rotate(-PI / 3.0);
    let e = c2 + (v - c2).rotate(PI / 3.0);
    let doc = Document::default();
    let segs = vec![
        Segment::arc(c1, a, v, Sense::Forward),
        Segment::arc(c2, v, e, Sense::Forward),
        Segment::line(e, p(0.0, 60.0)),
        Segment::line(p(0.0, 60.0), a),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let near = |q: Point3| {
        body.edges()
            .find(|x| match x.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-6
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let top = |c: Point2, turn: f64| {
        let m = c + (v - c).rotate(turn);
        near(Point3::new(m.x, m.y, 2.0))
    };
    let edges = [top(c1, -PI / 6.0), top(c2, PI / 6.0)];
    let side = near(Point3::new(0.0, 0.0, 1.0));
    let corner = body
        .vertices()
        .find(|x| (x.point() - Point3::new(0.0, 0.0, 2.0)).length() < 1e-9)
        .unwrap()
        .id();
    // a chamfer of two distances takes no over-side model: the first-order bound decides,
    // read at the feet (measured along the top, which both edges share, so both set back)
    let faces_of =
        |e: EdgeId| -> Vec<FaceId> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let top_face = faces_of(edges[0])
        .into_iter()
        .find(|f| faces_of(edges[1]).contains(f))
        .unwrap();
    let asks = [BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Distances {
            first: Length::from_mm(1.0),
            second: Length::from_mm(1.0),
            along: top_face,
        }),
        section: Section::Chord,
    }];
    let ask_of: BTreeMap<EdgeId, usize> = edges.iter().map(|&x| (x, 0)).collect();
    let mut spans = Spans::new(&asks, &ask_of);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let blended = [(edges[0], &asks[0]), (edges[1], &asks[0])];
    let got = joins_across(&body, corner, blended, side, &mut spans, &mut budget, &stop);
    assert_eq!(got.unwrap(), Some(Across::Behind));
}

/// Row PF6217 (Brett's case lab report 4a7dfb07, `hole_rim_over_round`, "takes a lot longer
/// than I think it should"): a hole of radius 5 at (10, 25) through the block 50 x 50 x 10
/// whose top edge at x = 0 is rounded 10. The rim's arc on the round meets the hole's wall at
/// a wedge least at its lowest point, (5, 25, sqrt 75): the round's normal there is 30 degrees
/// off the vertical, so the wedge is exactly pi/3, an inner extreme; at the joints with the
/// top's arcs (x = 10) it is pi/2. A box enclosure of the faces' normals narrows only with
/// the piece, so the narrowest search halved to `MAX_PIECES` (three enclosures per halving,
/// about 12,000 budget units) before this row. Its offsets d tan(a / 2) already lie 9 (1 -
/// 1/sqrt 3) / 2 = 1.9 apart at single parameters, far past the body's intersection
/// tolerance, so no over-side join can hold: the search stops there. The span still holds
/// both extremes (lo <= pi/3, hi >= pi/2), 112 units spent.
#[test]
fn a_hole_rims_span_over_a_round_stops_once_too_wide_to_join() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_surface::blend::Section;

    let doc = Document::default();
    let up = |o: Point3| Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let mm = Length::from_mm;
    let on_edges = |body: &Brep, on: &dyn Fn(Point3) -> bool| -> Vec<EdgeId> {
        body.edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (0..=4)
                    .map(|k| {
                        interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0
                    })
                    .all(|t| on(curve.point(t)))
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let block = scx_make::block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top_edge = on_edges(&block, &|q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let rounded = crate::blend_with(
        &block,
        &[BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        }],
        &crate::BlendOptions::default(),
        &mut cx,
    )
    .unwrap()
    .done
    .body;
    let hole = scx_make::cylinder(
        &up(Point3::new(10.0, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = boolean(&rounded, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = on_edges(&body, &|q| {
        (fmath::hypot(q.x - 10.0, q.y - 25.0) - 5.0).abs() < 1e-7 && q.z > 1.0
    });
    assert!(
        rim.len() >= 2,
        "the rim's arcs on the top and on the round: {rim:?}"
    );
    let asks = [BlendAsk {
        edges: rim.clone(),
        size: Size::Chamfer(crate::size::Chamfer::Equal(mm(9.0))),
        section: Section::Chord,
    }];
    let ask_of: BTreeMap<EdgeId, usize> = rim.iter().map(|&e| (e, 0)).collect();
    let mut spans = Spans::new(&asks, &ask_of);
    let mut budget = Budget::unlimited();
    let [lo, hi] = spans.of(&body, &asks[0], &mut budget).unwrap().unwrap();
    let third = std::f64::consts::FRAC_PI_3;
    assert!(0.0 < lo && lo <= third, "lo {lo}");
    assert!(hi >= std::f64::consts::FRAC_PI_2, "hi {hi}");
    assert!(budget.used() < 1000, "spent {}", budget.used());
}

/// An ellipse's bound is at least `a / b^2`, its curvature at the ends of its long axis, for the
/// exact quotient: the rounding of the square below the line takes nothing off it.
#[test]
fn an_ellipse_s_bend_is_never_below_its_curvature() {
    use scx_num::eft::two_prod;
    for i in 1..120_u32 {
        for j in i..120 {
            let (a, b) = (f64::from(j) / 7.0, f64::from(i) / 7.0);
            let ellipse = scx_curve::Ellipse::new(
                scx_num::frame::Frame::WORLD,
                scx_num::units::Length::from_mm(a),
                scx_num::units::Length::from_mm(b),
                scx_num::frame::Sense::Forward,
            )
            .unwrap();
            let curve = Curve::Ellipse(ellipse);
            let bend = edge_bend(&curve, [0.0, 1.0], 0.0, true, Vec3::Y).unwrap();
            // the bound times b^2 against a, exactly: b^2 = h + l, and the bound times each
            let (h, l) = two_prod(b, b);
            let ((p, q), (r, s)) = (two_prod(bend.curvature, h), two_prod(bend.curvature, l));
            assert!(
                (p - a) + (q + r + s) >= 0.0,
                "{a} by {b}: {}",
                bend.curvature
            );
        }
    }
}

/// The bound over a square is at least the exact quotient and next to it, and none is stated
/// where the square is lost below the doubles (the pin's
/// `a_curvature_over_a_square_is_bounded_from_above`).
#[test]
fn a_curvature_over_a_square_is_bounded_from_above() {
    use scx_num::eft::two_prod;
    for den in (1..=200_u32).map(f64::from) {
        for num in [1.0, 2.0, 3.0, 7.0, 10.0, 0.1, 1e-3, 123.456, 1e9] {
            let bound = over_square(num, den);
            // `den^2` is an integer, so the sign of `bound den^2 - num` is exact
            let (h, l) = two_prod(bound, den * den);
            assert!((h - num) + l >= 0.0, "{num} / {den}^2 <= {bound}");
            assert!(
                bound <= num / (den * den) * (1.0 + 1e-14),
                "{num} / {den}^2"
            );
        }
    }
    assert_eq!(over_square(1e-320, 1e-160), f64::INFINITY);
    // a square past the doubles, and a quotient below them, are not 0
    let two = |e: i32| fmath::powi(2.0, e);
    assert_eq!(over_square(two(521), two(520)), f64::INFINITY);
    assert_eq!(over_square(two(-1000), two(100)), f64::INFINITY);
    assert_eq!(over_square(1.0, 1e-200), f64::INFINITY);
    assert_eq!(over_square(f64::NAN, 1.0), f64::INFINITY);
    assert_eq!(over_square(0.0, two(520)), 0.0);
}

/// A parabola leaving its vertex square to its axis: `(x, y) = (b t, a t^2)` has the curvature
/// `2 a / b^2` there, its largest, and the spline's bound is that number: never below it, for
/// the exact quotient.
#[test]
fn a_spline_s_bend_is_never_below_its_curvature() {
    use scx_num::eft::two_prod;
    let knots = || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    for i in 1..200_u32 {
        for a in [0.5, 1.5, 3.0, 40.0] {
            // the first leg is along x and `b / 2`, the second hodograph point is `2 a` long
            let b = f64::from(2 * i);
            let points = vec![[0.0; 3], [0.5 * b, 0.0, 0.0], [b, a, 0.0]];
            let c = NurbsCurve::new(knots(), points, None).unwrap();
            let (bound, far) = spline_curvature(&c, 0.0, true, Vec3::X).unwrap();
            assert_eq!(far, 1.0);
            let (h, l) = two_prod(bound, b * b);
            assert!((h - 2.0 * a) + l >= 0.0, "2 {a} / {b}^2: {bound}");
            // each hodograph point is let off by at most 11 roundings of its length: twice over
            // the lead `b`, and with the difference's own over `2 a`
            let q = fmath::hypot(b, 2.0 * a);
            let margin = 50.0 * unit_error() * (q / b + q / (2.0 * a));
            let loose = bound * (b * b) / (2.0 * a) - 1.0;
            assert!(loose < margin, "2 {a} / {b}^2: {bound}, {loose:e} above");
        }
    }
}

/// A plate 2 thick whose top outline runs along `first` into the corner at the origin and leaves it on
/// an arc of radius 40, turned `k` rad further towards the plate (away for less than 0): `first` an
/// arc of radius 50, or a line. The two top edges, the side edge and the top's vertex there.
fn corner(arc: bool, k: f64) -> (Brep, [EdgeId; 2], EdgeId, VertexId) {
    use scx_brep::op::PlainCx;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment};
    use std::f64::consts::PI;

    let p = Point2::new;
    let v = p(0.0, 0.0);
    let (c1, c2) = (p(0.0, 50.0), p(-40.0 * fmath::sin(k), 40.0 * fmath::cos(k)));
    let e = c2 + (v - c2).rotate(PI / 3.0);
    let (a, into, mid) = if arc {
        let a = c1 + (v - c1).rotate(-PI / 3.0);
        let m = c1 + (v - c1).rotate(-PI / 6.0);
        (a, Segment::arc(c1, a, v, Sense::Forward), m)
    } else {
        (
            p(-40.0, 0.0),
            Segment::line(p(-40.0, 0.0), v),
            p(-20.0, 0.0),
        )
    };
    let doc = scx_brep::Document::default();
    let segs = vec![
        into,
        Segment::arc(c2, v, e, Sense::Forward),
        Segment::line(e, p(0.0, 60.0)),
        Segment::line(p(0.0, 60.0), a),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = scx_make::extrude(
        &region,
        &Frame::WORLD,
        scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let near = |q: Point3| {
        body.edges()
            .find(|x| match x.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-6
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let out = c2 + (v - c2).rotate(PI / 6.0);
    let edges = [mid, out].map(|m| near(Point3::new(m.x, m.y, 2.0)));
    let side = near(Point3::new(0.0, 0.0, 1.0));
    let top = body
        .vertices()
        .find(|x| (x.point() - Point3::new(0.0, 0.0, 2.0)).length() < 1e-9)
        .unwrap()
        .id();
    (body, edges, side, top)
}

/// Row `PF12270`: how two equal chamfers 1 meet, by the turn and its sense, whichever comes first.
/// Their own sections part at 5e-6 rad, the first-order angle is 2e-5. Two cones join over at a corner
/// of any of these turns, on their common conic, and behind at a dent only below the first; a plane
/// and a cone join below it alone.
#[test]
fn chamfers_join_or_turn_by_their_faces_and_the_turn_s_sense() {
    use crate::size::Chamfer;
    use scx_num::units::Length;
    use scx_surface::blend::Section;

    let joins = |arc: bool, k: f64| {
        let (body, edges, side, v) = corner(arc, k);
        let asks = [BlendAsk {
            edges: edges.to_vec(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
            section: Section::Chord,
        }];
        let ask_of: BTreeMap<EdgeId, usize> = edges.iter().map(|&x| (x, 0)).collect();
        let [fore, back] = [[0, 1], [1, 0]].map(|order| {
            let mut spans = Spans::new(&asks, &ask_of);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let blended = order.map(|i: usize| (edges[i], &asks[0]));
            joins_across(&body, v, blended, side, &mut spans, &mut budget, &stop).unwrap()
        });
        assert_eq!(fore, back, "arc {arc}, {k}: the order of the links");
        fore
    };
    let (over, behind) = (Some(Across::Over), Some(Across::Behind));
    for (k, cones, plane) in [
        (2e-6, over, over),
        (1e-5, over, None),
        (6e-5, over, None),
        (-2e-6, behind, behind),
        (-1e-5, None, None),
        (-6e-5, None, None),
    ] {
        assert_eq!(joins(true, k), cones, "two cones, {k}");
        assert_eq!(joins(false, k), plane, "a plane and a cone, {k}");
    }
}

/// A net beside the side edge is told from an exact wall by its kind: however many rungs it has, and
/// though only the last leans, none is read.
#[test]
fn a_net_wall_is_passed_without_reading_its_rungs() {
    use core::sync::atomic::{AtomicU32, Ordering};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Cylinder, Plane};
    use std::sync::Arc;

    let up = Vec3::Z;
    let flat = Surface::Plane(Plane::new(
        Frame::new(scx_num::vector3d::Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap(),
    ));
    let round = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap(),
    );
    let read = AtomicU32::new(0);
    let square = |s: &Surface| {
        read.fetch_add(1, Ordering::Relaxed);
        ruling_tilt(s, up).is_some()
    };
    for rows in [64_u32, 10_000] {
        let points: Vec<[f64; 3]> = (0..rows)
            .flat_map(|i| {
                let (x, lean) = (f64::from(i), if i + 1 == rows { 0.5 } else { 0.0 });
                [[x, 0.0, 0.0], [x, lean, 1.0]]
            })
            .collect();
        let last = f64::from(rows - 1);
        let mut knots = vec![0.0];
        knots.extend((0..rows).map(f64::from));
        knots.push(last);
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(rows as usize, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let net = Surface::Nurbs(Arc::new(net));
        assert_eq!(ruling_tilt(&net, up), None, "the last rung leans");
        for walls in [[&net, &flat], [&flat, &net], [&net, &round], [&round, &net]] {
            assert_eq!(pair_of(walls, square), None, "{rows}");
        }
        assert_eq!(read.load(Ordering::Relaxed), 0, "{rows}");
    }
    assert_eq!(
        pair_of([&flat, &round], square),
        Some(ExactPair::PlaneAndCone)
    );
    assert_eq!(pair_of([&round, &round], square), Some(ExactPair::TwoCones));
    assert_eq!(read.load(Ordering::Relaxed), 4);
}
