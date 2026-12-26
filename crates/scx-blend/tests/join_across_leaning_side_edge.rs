// Written for solidcorex. Apache-2.0.
//! Row PF4403: a plain Join across a sharp side edge that does not lie in the Join's section
//! plane (SolidCraft's 708563958131 fillet; the pin's `make_join_topology`). The plate of
//! `chamfers_join_across_arcs` (two top arcs, radius 50 into radius 40 turning `k`, joined
//! across the vertical side edge at `v`) with its top cut by a plane sloping `s` along the
//! arcs: the side edge then stands at `90 - atan(s)` degrees to the chain, so the first
//! link's rail on its wall crosses the side edge off the section's plane, and the second
//! link's rail on the other wall starts a gap from it. Both links end on one section: one end
//! where the first link's rail crosses the side edge, the other at its contact on the top,
//! each moved end's gap recorded in its vertex's accuracy, and no sliver between the two
//! links' rail ends on the top. The result is Full-clean, solid, with the plate's faces, and
//! takes off no more than the two rounds' spandrels.
//!
//! Row PF4526: turning 1 and 3 degrees, the large round meets the small one's side face at a
//! grazing angle beside the side edge; under Sample the cut between them is the pin's
//! two-point trace from given end to given end (`DecisionSite::SideCutTwoPoint`), and both
//! cases build at the pin's volume.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope, Undecided};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_ssi::SsiError;
use scx_surface::blend::Section;

/// The top plane's height at `x = 0`.
const TOP: f64 = 1.5;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_cx_in(Proofs::Prove, f)
}

fn with_cx_in<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

/// The plate turning `k` degrees at `v` with its top at `z = TOP + s x`, its two top arcs,
/// and their length.
fn plate(k: f64, s: f64) -> (Brep, [EdgeId; 2], f64) {
    plate_or_mirror(k, s, false)
}

/// [`plate`], or with `mirrored` its image in the plane `x = 0`, the same solid but for the
/// hand: the top then falls along the arcs where it rose.
fn plate_or_mirror(k: f64, s: f64, mirrored: bool) -> (Brep, [EdgeId; 2], f64) {
    let k = k.to_radians();
    let hand = if mirrored { -1.0 } else { 1.0 };
    let s = hand * s;
    let p = |x: f64, y: f64| Point2::new(hand * x, y);
    let v = p(0.0, 0.0);
    let (c1, c2) = (p(0.0, 50.0), p(-40.0 * fmath::sin(k), 40.0 * fmath::cos(k)));
    let a = c1 + (v - c1).rotate(hand * -PI / 3.0);
    let e = c2 + (v - c2).rotate(hand * PI / 3.0);
    let doc = Document::default();
    let mut segs = vec![
        Segment::arc(c1, a, v, Sense::Forward),
        Segment::arc(c2, v, e, Sense::Forward),
        Segment::line(e, p(0.0, 60.0)),
        Segment::line(p(0.0, 60.0), a),
    ];
    if mirrored {
        // the loop the other way, counter-clockwise again
        segs = vec![
            Segment::arc(c2, e, v, Sense::Forward),
            Segment::arc(c1, v, a, Sense::Forward),
            Segment::line(a, p(0.0, 60.0)),
            Segment::line(p(0.0, 60.0), e),
        ];
    }
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let plate = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // the slab above the sloping top
    let q = Point3::new;
    let z = |x: f64| TOP + s * x;
    let corners = [
        q(-60.0, -10.0, z(-60.0)),
        q(60.0, -10.0, z(60.0)),
        q(60.0, 70.0, z(60.0)),
        q(-60.0, 70.0, z(-60.0)),
        q(-60.0, -10.0, 5.0),
        q(60.0, -10.0, 5.0),
        q(60.0, 70.0, 5.0),
        q(-60.0, 70.0, 5.0),
    ];
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    let body = with_cx(|cx| {
        let slab = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        boolean(&plate, &slab, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // a top arc: its middle on the sloping top and on its wall
    let top = |c: Point2, radius: f64| {
        body.edges()
            .find(|x| match x.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let m = curve.point(interval.mid());
                    (m.z - z(m.x)).abs() < 1e-6
                        && ((Point2::new(m.x, m.y) - c).length() - radius).abs() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let edges = [top(c1, 50.0), top(c2, 40.0)];
    (body, edges, 50.0 * PI / 3.0 + 40.0 * PI / 3.0)
}

#[test]
fn rounds_joined_across_a_side_edge_off_the_section_share_one_section() {
    // (k degrees, slope, radius): the top stays inside the plate's own (the slope at most
    // 0.01), so the plate keeps its 8 faces
    for (k, s, r) in [
        (0.001, 0.001, 0.3),
        (0.005, 0.003, 0.2),
        (0.005, 0.01, 0.2),
        (0.001, 0.01, 0.3),
    ] {
        let what = format!("k {k} s {s} r {r}");
        let (body, edges, along) = plate(k, s);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let out = with_cx(|cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
        assert!(found.is_clean(), "{what}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid, "{what}");
        assert_eq!(out.faces().count(), 8, "{what}");
        // the spandrels along the two arcs: square ones, less on the walls' convex curve, the
        // top's slope turning the walls' angle to it by at most 0.01
        let lost = vol(&body) - vol(&out);
        let square = (1.0 - PI / 4.0) * r * r * along;
        assert!(
            lost > 0.9 * square && lost < 1.05 * square,
            "{what}: lost {lost} of {square}"
        );
    }
}

/// The top sloping the other way: the side edge leans toward the second link, which owns the
/// section; and the walls turning the other way, either link owning it. In both pick orders.
#[test]
fn rounds_joined_across_a_side_edge_leaning_to_the_second_link_share_its_section() {
    for (k, s, r) in [
        (0.001, -0.001, 0.3),
        (0.005, -0.003, 0.2),
        (0.005, -0.01, 0.2),
        (0.001, -0.01, 0.3),
        (-0.001, -0.01, 0.3),
        (-0.005, -0.003, 0.2),
        (-0.001, 0.01, 0.3),
    ] {
        let (body, edges, along) = plate(k, s);
        let [a, b] = edges;
        for picked in [vec![a, b], vec![b, a]] {
            let what = format!("k {k} s {s} r {r} {picked:?}");
            let ask = BlendAsk {
                edges: picked,
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let out = with_cx(|cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
            assert!(found.is_clean(), "{what}: {:?}", found.list);
            assert_eq!(found.class, Class::Solid, "{what}");
            assert_eq!(out.faces().count(), 8, "{what}");
            let lost = vol(&body) - vol(&out);
            let square = (1.0 - PI / 4.0) * r * r * along;
            assert!(
                lost > 0.9 * square && lost < 1.05 * square,
                "{what}: lost {lost} of {square}"
            );
        }
    }
}

/// Row PF6129: the side edge leaning over either link of the chain. On the plate and on its
/// mirror image, with its two arcs asked in either order, the rail that crosses the side edge
/// short of the joint is the chain's first link's in one and its second link's in the other
/// (it refused `JoinUncrossed` there). The solid is the same but for its hand, so each builds
/// Full-clean, takes off what the plate as made does, and the shared section is at the same
/// station: the volumes agree within the rails' tolerance (`1e-5`) over the rounds' band
/// (`r` times a quarter turn wide).
#[test]
fn rounds_share_the_section_whichever_link_the_side_edge_leans_over() {
    for (k, s, r) in [(0.005, 0.01, 0.2), (0.001, 0.01, 0.3)] {
        let mut lost = Vec::new();
        for (mirrored, swapped) in [(false, false), (false, true), (true, false), (true, true)] {
            let what = format!("k {k} s {s} r {r} mirrored {mirrored} swapped {swapped}");
            let (body, mut edges, along) = plate_or_mirror(k, s, mirrored);
            if swapped {
                edges.reverse();
            }
            let ask = BlendAsk {
                edges: edges.to_vec(),
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let out = with_cx(|cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
            assert!(found.is_clean(), "{what}: {:?}", found.list);
            assert_eq!(found.class, Class::Solid, "{what}");
            assert_eq!(out.faces().count(), 8, "{what}");
            lost.push((what, vol(&body) - vol(&out), 1e-5 * r * PI / 2.0 * along));
        }
        let (_, first, _) = lost[0];
        for (what, l, within) in &lost {
            assert!(
                (l - first).abs() <= *within,
                "{what}: lost {l} against {first}"
            );
        }
    }
}

/// Row PF4526: the plate turning 1 and 3 degrees, its top sloping 0.01 and 0.1, rounds of 0.2.
/// The large round meets the small one's side face at the turn's grazing angle, so its cut
/// there, solved onto both surfaces from ends a sampled rail leaves a hair off the side face,
/// moves past the march's reach: under Sample the cut is the pin's two-point trace from given
/// end to given end, and both build solid at the pin's volume (solidcore 22ba5d37ce:
/// `3952.186310226`, `2855.34109012`), Full-clean. Under Prove the 3-degree case builds
/// Full-clean at the same volume by the march (the 1-degree case refuses at its mitre under
/// Prove, row PF4525).
///
/// Changed on purpose with row PF4556: at 1 degree the cut is an edge about `1.3e-4` long
/// whose given ends stand `3e-5` across the surfaces' crossing. Its trims' radius was read
/// against the speed's tolerance (the box over a parameter length below 1), and the Full
/// check's shape readings marked that one edge and nothing else. The trim test now reads the pin's
/// `bounded_radius_tol` on the mapped box (WR-560), the box over at most one parameter unit,
/// which is smaller there, so the trims pass and the body is Full-clean.
///
/// At 1 degree the mitre ends on the pin's crossing X (row PF4598), where the side rails share
/// the one vertex the pin's `SM_FV_RAIL_X_EDGEUSE` keeps (row PF4528).
#[test]
fn a_grazing_side_turn_builds_under_sample_at_the_pins_volume() {
    for (proofs, k, s, pin) in [
        (Proofs::Sample, 1.0, 0.01, 3_952.186_310_226),
        (Proofs::Sample, 3.0, 0.1, 2_855.341_090_12),
        (Proofs::Prove, 3.0, 0.1, 2_855.341_090_12),
    ] {
        let what = format!("{proofs:?} k {k} s {s}");
        let (body, edges, _) = plate(k, s);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(0.2)),
            section: Section::Circle,
        };
        let out = with_cx_in(proofs, |cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = with_cx_in(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.is_clean(), "{what}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid, "{what}");
        let v = vol(&out);
        assert!(
            (v - pin).abs() <= 1e-6 * pin,
            "{what}: {v} against the pin's {pin}"
        );
    }
}

/// Row PF4528: on a turn of a few degrees the two links' side rails leave the side edge
/// within the corner's tolerance (four times its edges' accuracy, the pin's
/// `adjust_concave_corner_topology`), so both stay on one vertex, where the first link's rail
/// crosses the side edge. Before, scx made the pin's bevel-gap patch there, its edge along
/// the side edge a few hundredths of a micron long with every pole inside the zone (a Full
/// check's `InnerPoles`). The result has the pin's 17 edges and its volume, within the zone
/// over the rounds' area.
#[test]
fn side_rails_within_the_corner_tolerance_share_one_vertex() {
    // (k degrees, slope, radius, proofs, the pin's volume)
    for (k, s, r, proofs, pin) in [
        (3.0, 0.003, 0.2, Proofs::Sample, 3_984.150_948_205),
        (0.5, 0.003, 1.0, Proofs::Sample, 4_008.180_541_753),
        (3.0, 0.003, 0.2, Proofs::Prove, 3_984.150_948_205),
    ] {
        let what = format!("k {k} s {s} r {r} {proofs:?}");
        let (body, edges, along) = plate(k, s);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let out = with_cx_in(proofs, |cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = with_cx_in(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        // under Prove the two rounds' faces stay undecided at the top vertex, as on main
        // (row PF4549)
        if proofs == Proofs::Sample {
            assert!(found.is_clean(), "{what}: {:?}", found.undecided);
        }
        assert_eq!(found.class, Class::Solid, "{what}");
        assert_eq!(out.faces().count(), 8, "{what}");
        assert_eq!(out.edges().count(), 17, "{what}");
        let area = r * PI / 2.0 * along;
        let v = vol(&out);
        assert!(
            (v - pin).abs() < 1e-5 * area,
            "{what}: volume {v}, the pin's {pin}"
        );
    }
}

/// RD96 not used (row PF4598): the turn's route is chosen up front, as the pin's
/// `section_pair` chooses it. Under Sample a round whose other face leans on the plane fails
/// the pin's upright gate (`upright_round`), so the turn takes the pin's two-point trace to its
/// X, and these cases, where scx's section mitre misses, build Full-clean at the pin's volume
/// (solidcore 22ba5d37ce). Under Prove the section mitre stays first, proved or refused, with
/// nothing tried after it.
#[test]
fn under_sample_a_leaning_turn_takes_the_pins_trace_not_the_section_mitre() {
    // (k degrees, slope, the pin's volume), rounds of 0.2
    for (k, s, pin) in [
        (0.1, 0.003, 4_034.172_128_257),
        (0.02, 0.03, 3_716.028_101_874),
        (0.5, 0.01, 3_961.550_661_200),
    ] {
        let what = format!("k {k} s {s}");
        let (body, edges, _) = plate(k, s);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(0.2)),
            section: Section::Circle,
        };
        let out = with_cx_in(Proofs::Sample, |cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = with_cx_in(Proofs::Sample, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.is_clean(), "{what}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid, "{what}");
        let v = vol(&out);
        assert!(
            (v - pin).abs() <= 1e-7 * pin,
            "{what}: {v} against the pin's {pin}"
        );
    }
}

/// The Join's section past the vertex lies in the plane of the owner's own section there. A
/// flat wall runs on, turning `0.001` degrees, into an arc wall of radius 8, under a top
/// hollowed by a cylinder of radius 20 about an axis along `y`, climbing `s` at the side edge.
/// The ball touches both walls on the vertical side edge, so its centre is known in closed
/// form: `r` in from the edge, on the circle of radius `20 + r` about the cylinder's axis. Its
/// foot on the top stands about `s r` along the chain, where the top has turned from where it
/// was at the vertex. The plane through both feet squarest to the edge's direction at the
/// vertex, which was taken before, stands off that centre by up to 1.8e-3. The other round's
/// cut by it bowed past its rails' ends, out of its box, and was refused
/// ([`scx_blend::GeomError::RibNeedsGeneral`]); the pin builds all four. On a top that
/// bulges the cut bows inward, and either plane builds.
#[test]
fn rounds_under_a_hollow_top_share_the_plane_of_the_owners_section() {
    const TOP_R: f64 = 20.0;
    const HIGH: f64 = 10.0;
    const TURN: f64 = 0.001;
    let mm = Length::from_mm;
    let p = Point2::new;
    let k = TURN.to_radians();
    // the top's slope at the side edge, the radius, and the volume the pin's rounds remove
    // (784a872481, both orders)
    for (s, r, pin) in [
        (0.3, 0.5, 1.479_459_903),
        (0.15, 0.6, 1.827_297_774),
        (0.05, 0.6, 1.677_192_798),
        (0.01, 0.7, 2.223_070_164),
    ] {
        let doc = Document::default();
        let v = p(0.0, 0.0);
        let c2 = p(-8.0 * fmath::sin(k), 8.0 * fmath::cos(k));
        let e = c2 + (v - c2).rotate(PI / 3.0);
        let segs = vec![
            Segment::line(p(-9.0, 0.0), v),
            Segment::arc(c2, v, e, Sense::Forward),
            Segment::line(e, p(e.x, 12.0)),
            Segment::line(p(e.x, 12.0), p(-9.0, 12.0)),
            Segment::line(p(-9.0, 12.0), p(-9.0, 0.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        // the top's axis, the side edge's place under it `s` steep
        let h = fmath::hypot(1.0, s);
        let (xa, za) = (-TOP_R * s / h, HIGH + TOP_R / h);
        let axis = Frame::new(
            Point3::new(xa, -5.0, za),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
        )
        .unwrap();
        let body = with_cx(|cx| {
            let plan = scx_make::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(22.0)), cx);
            let round = scx_make::cylinder(&axis, mm(TOP_R), mm(25.0), cx);
            let (plan, round) = (plan.unwrap().body, round.unwrap().body);
            boolean(&plan, &round, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        // a top edge: its middle on the top and on its wall
        let top = |on: &dyn Fn(Point3) -> bool| {
            body.edges()
                .find(|x| {
                    let EdgeShape::Curve { curve, interval } = x.shape() else {
                        return false;
                    };
                    let m = curve.point(interval.mid());
                    let off = fmath::hypot(m.x - xa, m.z - za) - TOP_R;
                    off.abs() < 1e-5 && on(m)
                })
                .unwrap()
                .id()
        };
        let a = top(&|m| m.y.abs() < 1e-5);
        let b = top(&|m| (p(m.x, m.y).distance(c2) - 8.0).abs() < 1e-5);
        // where the ball touches the wall on the side edge, `x = 0`; `up` from its centre to
        // the top's axis, `along` the way it rolls there
        let far = TOP_R + r;
        let foot = Point3::new(0.0, 0.0, za - (far * far - xa * xa).sqrt());
        let centre = foot + Vec3::new(0.0, r, 0.0);
        let up = Vec3::new(xa / far, 0.0, (za - foot.z) / far);
        let along = Vec3::new(up.z, 0.0, -up.x);
        let on_top = centre + up * r;

        for edges in [vec![a, b], vec![b, a]] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("s {s} r {r} {edges:?} {proofs:?}");
                let ask = BlendAsk {
                    edges: edges.clone(),
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let out = with_cx_in(proofs, |cx| blend(&body, &[ask], cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .done
                    .body;
                let found = with_cx_in(proofs, |cx| {
                    scx_check::check(&out, cx, Scope::Full).unwrap()
                });
                assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                assert_eq!(found.class, Class::Solid, "{what}");
                let removed = vol(&body) - vol(&out);
                assert!(
                    (removed - pin).abs() < 1e-4,
                    "{what}: {removed} against {pin}"
                );
                // the turn moves the arc wall's ball by at most `r k`, 1.2e-5 at 0.7
                let near = 3e-5;
                let rib = out
                    .edges()
                    .find(|x| {
                        let [i, j] = [x.start().point(), x.end().point()];
                        let is = |i: Point3, j: Point3| {
                            i.distance(foot) < near && j.distance(on_top) < near
                        };
                        is(i, j) || is(j, i)
                    })
                    .unwrap_or_else(|| panic!("{what}: no rib from {foot:?} to {on_top:?}"));
                // clean, but for the two steepest under Prove: there the general intersector may
                // leave one region of the two rounds open against each other beside the rib they
                // share, where they run on into each other within the turn, as it does under a
                // bulging top of those slopes
                let faces: Vec<_> = rib.fins().map(|f| f.face).collect();
                let [f, g] = faces[..] else {
                    panic!("{what}: a rib of {} fins", faces.len());
                };
                assert_ne!(f, g, "{what}: a rib inside one face");
                let one_open = matches!(
                    found.undecided[..],
                    [Undecided::SsiRefused { a, b, cause: SsiError::Unresolved { .. } }]
                        if (a, b) == (f, g) || (a, b) == (g, f)
                );
                let steep = s == 0.3 || s == 0.15;
                assert!(
                    found.is_clean() || (steep && proofs == Proofs::Prove && one_open),
                    "{what}: {:?}",
                    found.undecided
                );
                let EdgeShape::Curve { curve, interval } = rib.shape() else {
                    panic!("{what}: a collapsed rib");
                };
                for i in 1..8 {
                    let q = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                    let (ball, plane) = (q.distance(centre) - r, (q - foot).dot(along));
                    assert!(
                        ball.abs() < near && plane.abs() < near,
                        "{what}: {i}: {ball:e} off the ball, {plane:e} off the section's plane"
                    );
                }
            }
        }
    }
}
