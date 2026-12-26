// Written for solidcorex. Apache-2.0.
//! A round that has outgrown the arc beside its edge rolls on the smooth face beyond the arc
//! (row `PF9047`, the pin's `supports_past_unmet_strip`), and a refusal that names a size
//! does not call it the largest.
//!
//! The section is a square of 20 whose corner at the origin is cut by an arc r 5 about
//! `(5, 3)`, tangent to the side `x = 0` at height 3 and meeting the floor `y = 0` at
//! `(1, 0)`. Past r 4 no ball touches both the arc's cylinder, from inside, and the floor; from
//! r 3 on the round is the one of the side and the floor, `r^2 (1 - pi / 4)` off the square
//! corner less the part the arc has taken already. Closed forms, no kernel.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, Blended, Chamfer, InsertError, PlanError, Size, SizeError, TraceError, blend,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const H: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The upright prism on `segments`, 10 high.
fn upright_prism(segments: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(H));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The prism on the module's section.
fn prism() -> Brep {
    let q = Point2::new;
    upright_prism(vec![
        Segment::arc(q(5.0, 3.0), q(0.0, 3.0), q(1.0, 0.0), Sense::Forward),
        Segment::line(q(1.0, 0.0), q(20.0, 0.0)),
        Segment::line(q(20.0, 0.0), q(20.0, 20.0)),
        Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
        Segment::line(q(0.0, 20.0), q(0.0, 3.0)),
    ])
}

/// The one edge of `body` all of whose points `on` holds.
fn edge_on(body: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => [0.0, 0.3, 1.0]
            .iter()
            .all(|k| on(curve.point(interval.min() + k * interval.length()))),
        EdgeShape::Collapsed => false,
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

/// The prism's edge beside the arc.
fn upright(body: &Brep) -> EdgeId {
    edge_on(body, |p| fmath::hypot(p.x - 1.0, p.y) < 1e-6)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What the blend takes off, its body a clean solid.
fn taken(body: &Brep, edge: EdgeId, size: Size, proofs: Proofs) -> Result<f64, InsertError> {
    let out = blended(body, edge, size, proofs)?.done.body;
    Ok(vol(body) - vol(&out))
}

/// The blend, its body a clean solid.
fn blended(body: &Brep, edge: EdgeId, size: Size, proofs: Proofs) -> Result<Blended, InsertError> {
    blended_by(body, edge, size, &Settings::new().with_proofs(proofs))
}

/// [`blended`] under `settings`.
fn blended_by(
    body: &Brep,
    edge: EdgeId,
    size: Size,
    settings: &Settings,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let edges = vec![edge];
    let out = blend(
        body,
        &[BlendAsk {
            edges,
            size,
            section,
        }],
        &mut cx,
    )?;
    let report = scx_check::check(&out.done.body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    Ok(out)
}

/// The square corner's part the arc has taken: 15 the box from the side to the arc's centre, less
/// 6 the triangle under the sector and the sector.
fn corner_gone() -> f64 {
    15.0 - 6.0 - 12.5 * fmath::atan2(3.0, 4.0)
}

/// The round's area past r 3.
fn round(r: f64) -> f64 {
    r * r * (1.0 - 0.25 * PI) - corner_gone()
}

#[test]
fn a_round_past_the_arc_beside_its_edge_rolls_on_the_side_beyond() {
    let prism = prism();
    let net = scx_bodyq::nurbs_twin(&prism, &[]).unwrap().body;
    // 3.9 built before; from 4 on no ball touches both faces, and at 5 it is the arc itself
    for r in [3.9, 4.0, 4.5, 5.0, 8.0, 19.9] {
        let truth = H * round(r);
        for body in [&prism, &net] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = taken(body, upright(body), Size::Radius(mm(r)), proofs)
                    .unwrap_or_else(|e| panic!("r {r} {proofs:?}: {e:?}"));
                assert!(
                    (got - truth).abs() < 1e-5,
                    "r {r} {proofs:?}: {got}, not {truth}"
                );
            }
        }
    }
}

/// The prism with the arc's mirror image in `x = y` on the other side of the edge, the edge, and
/// its place `(t, t)`.
fn between_arcs() -> (Brep, EdgeId, f64) {
    let q = Point2::new;
    // the arcs meet where (t - 5)^2 + (t - 3)^2 = 25
    let t = 4.0 - 0.5 * 46.0_f64.sqrt();
    let segments = vec![
        Segment::arc(q(5.0, 3.0), q(0.0, 3.0), q(t, t), Sense::Forward),
        Segment::arc(q(3.0, 5.0), q(t, t), q(3.0, 0.0), Sense::Forward),
        Segment::line(q(3.0, 0.0), q(20.0, 0.0)),
        Segment::line(q(20.0, 0.0), q(20.0, 20.0)),
        Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
        Segment::line(q(0.0, 20.0), q(0.0, 3.0)),
    ];
    let body = upright_prism(segments);
    let edge = edge_on(&body, |p| fmath::hypot(p.x - t, p.y - t) < 1e-6);
    (body, edge, t)
}

/// Where the ball was read at sections, the body and the report say so in both modes; on the
/// prism's own faces the arc is proved cleared, and no section is owed. That the ball on the two
/// faces asked was not solved, so that the faces beyond were tried, is owed by itself.
#[test]
fn a_roll_read_at_sections_is_owed_and_a_proved_one_is_not() {
    let prism = prism();
    let net = scx_bodyq::nurbs_twin(&prism, &[]).unwrap().body;
    let (two, between, _) = between_arcs();
    let cases = [
        ("prism", &prism, upright(&prism), false),
        ("net", &net, upright(&net), true),
        ("two arcs", &two, between, true),
    ];
    for (name, body, edge, sampled) in cases {
        for r in [4.5, 8.0] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{name} r {r} {proofs:?}");
                let out = blended(body, edge, Size::Radius(mm(r)), proofs).unwrap();
                let noted: Vec<_> = (out.done.body.noted().iter())
                    .filter_map(Basis::owed)
                    .collect();
                let warned = |owed: Owed| {
                    (out.done.report.warnings.iter())
                        .any(|w| w.kind == WarningKind::Sampled { owed })
                };
                assert_eq!(
                    noted.contains(&Owed::RollSections),
                    sampled,
                    "{what}: {noted:?}"
                );
                assert_eq!(warned(Owed::RollSections), sampled, "{what}");
                // at 4.5 the ball on the two faces asked is not solved, at 8 there is none
                let unsolved = r < 5.0;
                assert_eq!(
                    noted.contains(&Owed::PinRetry),
                    unsolved,
                    "{what}: {noted:?}"
                );
                assert_eq!(warned(Owed::PinRetry), unsolved, "{what}");
            }
        }
    }
}

/// An arc on each side of the edge, the second the first's mirror image in `x = y`: at 3.9 a ball
/// that touches one side and the other arc's cylinder touches that past the arc, and only the
/// two sides together carry it.
#[test]
fn a_round_past_the_arcs_on_both_sides_rolls_on_both_faces_beyond() {
    let (body, edge, t) = between_arcs();
    // below x = y the second arc's: the triangle (0, 0) (3, 0) (t, t) less the segment
    let half = fmath::asin(0.1 * fmath::hypot(3.0 - t, t));
    let gone = 2.0 * (1.5 * t - 12.5 * (2.0 * half - fmath::sin(2.0 * half)));
    for r in [3.5, 3.9, 4.0, 5.0, 8.0] {
        let truth = H * (r * r * (1.0 - 0.25 * PI) - gone);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = taken(&body, edge, Size::Radius(mm(r)), proofs)
                .unwrap_or_else(|e| panic!("r {r} {proofs:?}: {e:?}"));
            assert!(
                (got - truth).abs() < 1e-5,
                "r {r} {proofs:?}: {got}, not {truth}"
            );
        }
    }
}

/// A chamfer of 17: one foot is 17 from the edge at `(1, 0)`, the other the arc's `5 asin 0.6` round
/// and then up the side from `(0, 3)`, at `y = 20 - 5 asin 0.6`. The triangle to the corner, less
/// what the arc has taken of it: 1500.862140 in all.
#[test]
fn a_chamfer_past_the_arc_beside_its_edge_stands_on_the_side_beyond() {
    let body = prism();
    let area = 0.5 * 18.0 * (20.0 - 5.0 * fmath::asin(0.6)) - corner_gone();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let size = Size::Chamfer(Chamfer::Equal(mm(17.0)));
        let got = taken(&body, upright(&body), size, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        assert!(
            (got - H * area).abs() < 1e-5,
            "{proofs:?}: {got}, not {}",
            H * area
        );
    }
}

/// A chamfer of 10 along the faces builds here and one of 25, longer than the sides, is refused,
/// naming a size that builds, not the largest, and the refusal says no more.
#[test]
fn a_size_named_builds_and_is_not_said_to_be_the_largest() {
    let body = prism();
    let edge = upright(&body);
    let chamfer = |d: f64| Size::Chamfer(Chamfer::Equal(mm(d)));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        assert!(taken(&body, edge, chamfer(10.0), proofs).is_ok());
        let refused = taken(&body, edge, chamfer(25.0), proofs).unwrap_err();
        let InsertError::TooLarge { fits, .. } = refused else {
            panic!("{proofs:?}: {refused:?}");
        };
        assert!(fits > 0.0 && fits < 10.0, "{proofs:?}: {fits}");
        assert!(taken(&body, edge, chamfer(fits), proofs).is_ok());
        let said = refused.to_string();
        assert!(said.contains("a larger size may too"), "{said}");
    }
}

/// The chamfer of `distance` at `degrees` measured on the face of `edge` through `on`.
fn angled(body: &Brep, edge: EdgeId, on: [f64; 2], distance: f64, degrees: f64) -> Size {
    angled_at(
        body,
        edge,
        Point3::new(on[0], on[1], 0.5 * H),
        distance,
        degrees,
    )
}

/// [`angled`] on the face through `p`.
fn angled_at(body: &Brep, edge: EdgeId, p: Point3, distance: f64, degrees: f64) -> Size {
    let along = body
        .edge(edge)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| {
            scx_bodyq::face_contains(body, *f, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
        })
        .unwrap();
    Size::Chamfer(Chamfer::DistanceAngle {
        distance: mm(distance),
        angle: degrees.to_radians(),
        along,
    })
}

/// Row PF9530: a distance and an angle past the arc beside the edge. The foot stands the distance
/// from the edge along the face it is asked on and on over the side beyond, and the line leaves it
/// at the angle to the face there: 6 along the floor from `(1, 0)` is `(7, 0)`, and at 40 degrees
/// the line meets the side at `7 tan 40`; 6 along the arc and up the side is `y = 9 - 5 asin 0.6`,
/// and the line meets the floor at `y tan 40`. The same numbers on the other face are another
/// chamfer.
#[test]
fn a_distance_and_an_angle_past_the_arc_are_held_on_the_side_beyond() {
    let body = prism();
    let edge = upright(&body);
    let slope = fmath::tan(40.0_f64.to_radians());
    let up = 9.0 - 5.0 * fmath::asin(0.6);
    // a point of the floor, and the arc's middle
    let half = 0.5 * fmath::asin(0.6);
    let arc = [5.0 - 5.0 * fmath::cos(half), 3.0 - 5.0 * fmath::sin(half)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (on, leg) in [([8.0, 0.0], 7.0), (arc, up)] {
            let area = 0.5 * leg * leg * slope - corner_gone();
            let got = taken(&body, edge, angled(&body, edge, on, 6.0, 40.0), proofs)
                .unwrap_or_else(|e| panic!("{proofs:?} {on:?}: {e:?}"));
            assert!(
                (got - H * area).abs() < 1e-5,
                "{proofs:?} {on:?}: {got}, not {}",
                H * area
            );
        }
    }
}

/// Two arcs of 2 about `(2, 0.8)` and `(0.8, 2)`, the edge between them: 1 along either side
/// is past its arc, 0.694 long, and at 45 degrees is the equal cut of 1. It took off
/// 426.617643 with no warning; 5.433138 is right.
#[test]
fn a_distance_and_an_angle_past_two_arcs_are_held_on_the_sides_beyond() {
    let q = Point2::new;
    // (t - 2)^2 + (t - 0.8)^2 = 4
    let t = 1.4 - 0.5 * 6.56_f64.sqrt();
    let body = upright_prism(vec![
        Segment::arc(q(2.0, 0.8), q(0.0, 0.8), q(t, t), Sense::Forward),
        Segment::arc(q(0.8, 2.0), q(t, t), q(0.8, 0.0), Sense::Forward),
        Segment::line(q(0.8, 0.0), q(20.0, 0.0)),
        Segment::line(q(20.0, 0.0), q(20.0, 20.0)),
        Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
        Segment::line(q(0.0, 20.0), q(0.0, 0.8)),
    ]);
    let edge = edge_on(&body, |p| fmath::hypot(p.x - t, p.y - t) < 1e-6);
    let turn = fmath::asin((0.8 - t) / 2.0);
    // the square corner the arcs have taken, in two halves under the diagonal: the triangle from
    // the corner to the edge and the arc's end, less the arc's segment past its chord
    let gone = 0.8 * t - 4.0 * (turn - fmath::sin(turn));
    let foot = |d: f64| 0.8 + d - 2.0 * turn;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (d, degrees) in [(1.0, 45.0), (3.0, 30.0), (3.0, 60.0)] {
            let slope = fmath::tan(f64::to_radians(degrees));
            let area = 0.5 * foot(d) * foot(d) * slope - gone;
            // a point of each arc
            let (sn, c) = fmath::sin_cos(0.5 * turn);
            let on = [2.0 - 2.0 * c, 0.8 - 2.0 * sn];
            for on in [on, [on[1], on[0]]] {
                let got = taken(&body, edge, angled(&body, edge, on, d, degrees), proofs)
                    .unwrap_or_else(|e| panic!("{proofs:?} {d} {degrees}: {e:?}"));
                assert!(
                    (got - H * area).abs() < 1e-5,
                    "{proofs:?} {d} {degrees}: {got}, not {}",
                    H * area
                );
            }
        }
    }
    assert!((H * (0.5 * foot(1.0) * foot(1.0) - gone) - 5.433_138).abs() < 1e-6);
}

/// A distance and an angle whose line runs past the end of the sides is refused with a distance
/// that builds at that angle.
#[test]
fn a_distance_too_large_at_its_angle_names_one_that_builds() {
    let body = prism();
    let edge = upright(&body);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        // the line from (16, 0) at 60 degrees meets x = 0 at 27.7, the side is 20 high
        let refused = taken(
            &body,
            edge,
            angled(&body, edge, [8.0, 0.0], 15.0, 60.0),
            proofs,
        );
        let InsertError::TooLarge { fits, .. } = refused.unwrap_err() else {
            panic!("{proofs:?}");
        };
        assert!(fits > 0.0 && fits < 15.0, "{proofs:?}: {fits}");
        assert!(
            taken(
                &body,
                edge,
                angled(&body, edge, [8.0, 0.0], fits, 60.0),
                proofs
            )
            .is_ok()
        );
    }
}

/// Rows PF9530 and PF9531: chamfers of distances past arcs of 1 and 2 that turn unequally. The edge
/// stands at `(0.15, 0.25)`, the arcs touch the sides at `(0, a)` and `(b, 0)`: a foot `d` from the
/// edge stands at `a + d` or `b + d` less its arc. Every one of these was refused, the equal ones
/// naming a size far below ones that build, and the unequal ones for the face the first distance is
/// along, which had rolled over.
#[test]
fn distances_past_unequal_arcs_are_held_on_the_sides_beyond() {
    let q = Point2::new;
    let ([x, y], [r, s]): ([f64; 2], [f64; 2]) = ([0.15, 0.25], [1.0, 2.0]);
    let a = y + (r * r - (r - x) * (r - x)).sqrt();
    let b = x + (s * s - (s - y) * (s - y)).sqrt();
    let body = upright_prism(vec![
        Segment::arc(q(r, a), q(0.0, a), q(x, y), Sense::Forward),
        Segment::arc(q(b, s), q(x, y), q(b, 0.0), Sense::Forward),
        Segment::line(q(b, 0.0), q(20.0, 0.0)),
        Segment::line(q(20.0, 0.0), q(20.0, 20.0)),
        Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
        Segment::line(q(0.0, 20.0), q(0.0, a)),
    ]);
    let edge = edge_on(&body, |p| fmath::hypot(p.x - x, p.y - y) < 1e-6);
    let (ta, tb) = (fmath::asin((a - y) / r), fmath::asin((b - x) / s));
    let bulge = |r: f64, t: f64| 0.5 * r * r * (t - fmath::sin(t));
    let gone = 0.5 * (b * y + x * a) - bulge(r, ta) - bulge(s, tb);
    // the faces of the arcs: along the floor's and along the side's
    let along = |on: [f64; 2]| match angled(&body, edge, on, 1.0, 45.0) {
        Size::Chamfer(Chamfer::DistanceAngle { along, .. }) => along,
        other => panic!("{other:?}"),
    };
    let (sn, c) = fmath::sin_cos(0.5 * tb);
    let floor = along([b - s * sn, s - s * c]);
    let (sn, c) = fmath::sin_cos(0.5 * ta);
    let side = along([r - r * c, a - r * sn]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        // along the floor and along the side
        for [u, v] in [[1.2, 1.2], [1.5, 1.5], [2.0, 2.0], [3.0, 1.5], [1.5, 4.0]] {
            let area = 0.5 * (b + u - s * tb) * (a + v - r * ta) - gone;
            let sizes = if u == v {
                vec![Chamfer::Equal(mm(u))]
            } else {
                [(u, v, floor), (v, u, side)]
                    .map(|(first, second, along)| Chamfer::Distances {
                        first: mm(first),
                        second: mm(second),
                        along,
                    })
                    .to_vec()
            };
            for size in sizes {
                let got = taken(&body, edge, Size::Chamfer(size), proofs)
                    .unwrap_or_else(|e| panic!("{proofs:?} {size:?}: {e:?}"));
                assert!(
                    (got - H * area).abs() < 1e-5,
                    "{proofs:?} {size:?}: {got}, not {}",
                    H * area
                );
            }
        }
    }
}

/// The body between `outline`, in the plane `y = 0` with `x` across and `z` up, and `y = 10`, its
/// outline's edge through `at` at `y = 0` rounded by 2.
fn rounded_wall(outline: &[[f64; 2]], at: [f64; 2]) -> Brep {
    let doc = Document::default();
    let corners: Vec<Point2> = outline.iter().map(|p| Point2::new(p[0], p[1])).collect();
    let next = corners.iter().cycle().skip(1);
    let segments = corners.iter().zip(next).map(|(p, q)| Segment::line(*p, *q));
    let region = Region::new(segments.collect(), vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let span = Span::new(mm(-H), mm(0.0));
    let body = extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let q = Point3::new(at[0], 0.0, at[1]);
    let edge = edge_through(&body, q);
    blended(&body, edge, Size::Radius(mm(2.0)), Proofs::Prove)
        .unwrap()
        .done
        .body
}

/// The edge of `body` with its middle nearest `q`.
fn edge_through(body: &Brep, q: Point3) -> EdgeId {
    let off = |e: &scx_brep::Edge| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            (curve.point(0.5 * (interval.min() + interval.max())) - q).length()
        }
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let e = body
        .edges()
        .min_by(|a, b| off(a).total_cmp(&off(b)))
        .unwrap();
    assert!(off(&e) < 1e-6);
    e.id()
}

/// A wall that turns smoothly onto a round whose section square to the edge is not the same all along
/// it: the round's axis is `(x, 2, 1 + 0.001 x)`, a thousandth off the edge's direction, or the round
/// ends at `x = 5` and the wall goes on up beside it. The foot on the wall's side is not as far from
/// the edge at every station, so no two distances are 2 at 45 degrees, asked on either face: 1.848 is
/// right at the middle of the first alone, 45.53 and 44.52 degrees at `x = -100` and `100`.
#[test]
fn an_angle_past_a_round_not_along_the_edge_is_not_held_by_one_section() {
    let top = |x: f64| 1.0 + 0.001 * x + 2.0 * 1.000_001_f64.sqrt();
    let leaning = [
        [-110.0, 0.0],
        [110.0, 0.0],
        [110.0, top(110.0)],
        [-110.0, top(-110.0)],
    ];
    let stepped = [
        [-10.0, 0.0],
        [10.0, 0.0],
        [10.0, 8.0],
        [5.0, 8.0],
        [5.0, 3.0],
        [-10.0, 3.0],
    ];
    for (outline, at) in [
        (leaning.as_slice(), [0.0, top(0.0)]),
        (stepped.as_slice(), [-2.5, 3.0]),
    ] {
        let body = rounded_wall(outline, at);
        let edge = edge_through(&body, Point3::ORIGIN);
        for on in [[0.0, 1.0, 0.0], [0.0, 0.0, 0.5]] {
            let on = Point3::new(on[0], on[1], on[2]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let size = |d: f64| angled_at(&body, edge, on, d, 45.0);
                match taken(&body, edge, size(2.0), proofs) {
                    Err(InsertError::Plan(PlanError::Read {
                        cause:
                            TraceError::Size {
                                cause: SizeError::AngleNotHeld { .. },
                                ..
                            },
                        ..
                    })) => {}
                    // one the edge's own faces hold
                    Err(InsertError::TooLarge { fits, .. }) => {
                        assert!(fits > 0.0 && fits < 1.0, "{at:?} {on:?} {proofs:?}: {fits}");
                        assert!(taken(&body, edge, size(fits), proofs).is_ok());
                    }
                    got => panic!("{at:?} {on:?} {proofs:?}: {got:?}"),
                }
            }
        }
    }
}

/// Two walls of nets, geometry promotion off, that bend one way at a square corner, each round 2: the
/// first towards the second, that one away. 1 at 20 degrees on the first is a chamfer on their circles
/// but its offsets fold, and the one of the offsets on the walls' tangents, 3.2 in all for 0.89, was
/// built with no word. It is refused with a size that builds, and 1 at 35, whose offsets are its own, takes what it takes of
/// the analytic walls.
#[test]
fn an_angle_whose_offsets_fold_on_nets_is_refused() {
    let q = Point2::new;
    let (sn, c) = fmath::sin_cos(35.0_f64.to_radians());
    let (low, left) = (2.0 * c - 2.0, 2.0 - 2.0 * c);
    let body = upright_prism(vec![
        Segment::arc(
            q(-2.0 * c, 2.0 * sn),
            q(left, 2.0 * sn),
            q(0.0, 0.0),
            Sense::Reversed,
        ),
        Segment::arc(
            q(2.0 * sn, 2.0 * c),
            q(0.0, 0.0),
            q(2.0 * sn, low),
            Sense::Forward,
        ),
        Segment::line(q(2.0 * sn, low), q(20.0, low)),
        Segment::line(q(20.0, low), q(20.0, 20.0)),
        Segment::line(q(20.0, 20.0), q(left, 20.0)),
        Segment::line(q(left, 20.0), q(left, 2.0 * sn)),
    ]);
    let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let half = 17.5_f64.to_radians();
    let on = [2.0 * (sn - fmath::sin(half)), 2.0 * (c - fmath::cos(half))];
    let size = |body: &Brep, degrees| {
        let edge = edge_on(body, |p| fmath::hypot(p.x, p.y) < 1e-6);
        (edge, angled(body, edge, on, 1.0, degrees))
    };
    let (edge, at) = size(&body, 35.0);
    let truth = taken(&body, edge, at, Proofs::Prove).unwrap();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let (edge, at) = size(&net, 35.0);
        let out = blended_by(&net, edge, at, &settings).unwrap().done.body;
        let got = vol(&net) - vol(&out);
        assert!((got - truth).abs() < 1e-5, "{proofs:?}: {got}, not {truth}");
        let (edge, at) = size(&net, 20.0);
        let refused = blended_by(&net, edge, at, &settings);
        let Err(InsertError::TooLarge { fits, .. }) = refused else {
            panic!("{proofs:?}: {refused:?}");
        };
        assert!(fits > 0.0 && fits < 1.0, "{proofs:?}: {fits}");
        let smaller = angled(&net, edge, on, fits, 20.0);
        assert!(blended_by(&net, edge, smaller, &settings).is_ok());
    }
}

/// What the chamfer of 1.1 at 45 degrees takes of `rounded_wall` with a wall 1 high under a round of
/// 2 and a right cap `x = 10 - m z`: `(20 - m z) (1.1 - z - wall(z))` over the heights, by Simpson; and how far up the wall
/// and round its other foot stands.
fn short_cap_truth(m: f64) -> [f64; 2] {
    let wall = |z: f64| {
        if z <= 1.0 {
            0.0
        } else {
            2.0 - (4.0 - (z - 1.0) * (z - 1.0)).sqrt()
        }
    };
    let gone = |z: f64| (20.0 - m * z) * (1.1 - z - wall(z)).max(0.0);
    let run = |a: f64, b: f64| {
        let n = 2000;
        let h = (b - a) / f64::from(n);
        let at = |i: i32| gone(a + h * f64::from(i));
        let mid = (1..n).fold(0.0, |s, i| s + at(i) * if i % 2 == 1 { 4.0 } else { 2.0 });
        (at(0) + mid + at(n)) * h / 3.0
    };
    // where the line meets the round: z + wall(z) = 1.1
    let (mut lo, mut hi) = (1.0, 1.1);
    for _ in 0..60 {
        let z = 0.5 * (lo + hi);
        if z + wall(z) < 1.1 {
            lo = z;
        } else {
            hi = z;
        }
    }
    [
        run(0.0, 1.0) + run(1.0, lo),
        1.0 + 2.0 * fmath::asin(0.5 * (lo - 1.0)),
    ]
}

/// Review 1319R: the round over a wall 1 high stops short of the edge's end by `m`, where the cap
/// slopes. 1.1 at 45 degrees along the floor has its other foot on the round, and took 13.642789 and
/// 13.589522 with no word for the 12.096175 and 12.054043 that are right (48.2 degrees). It is right
/// or it is refused.
#[test]
fn an_angle_past_a_round_that_stops_short_of_the_cap_is_right_or_refused() {
    assert!((short_cap_truth(0.0)[0] - 12.098_392_325).abs() < 1e-6);
    assert!((short_cap_truth(0.2)[0] - 12.054_042_927).abs() < 1e-6);
    for m in [0.0, 0.01, 0.2, -0.2] {
        let body = rounded_wall(
            &[
                [-10.0, 0.0],
                [10.0, 0.0],
                [10.0 - 3.0 * m, 3.0],
                [-10.0, 3.0],
            ],
            [-1.5 * m, 3.0],
        );
        let edge = edge_through(&body, Point3::ORIGIN);
        let size = angled_at(&body, edge, Point3::new(0.0, 1.0, 0.0), 1.1, 45.0);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match taken(&body, edge, size.clone(), proofs) {
                Ok(got) => {
                    let [truth, _] = short_cap_truth(m);
                    assert!(
                        (got - truth).abs() < 1e-5,
                        "{m} {proofs:?}: {got}, not {truth}"
                    );
                }
                Err(InsertError::Plan(PlanError::Read {
                    cause:
                        TraceError::Size {
                            cause: SizeError::AngleNotHeld { .. },
                            ..
                        },
                    ..
                })) => assert!(m > 0.0, "{m} {proofs:?}"),
                other => panic!("{m} {proofs:?}: {other:?}"),
            }
        }
        // the two distances that chamfer is (row PF9531)
        let Size::Chamfer(Chamfer::DistanceAngle { along, .. }) = size else {
            panic!("{size:?}");
        };
        let [truth, up] = short_cap_truth(m);
        let both = Size::Chamfer(Chamfer::Distances {
            first: mm(1.1),
            second: mm(up),
            along,
        });
        for proofs in [Proofs::Prove, Proofs::Sample] {
            if let Ok(got) = taken(&body, edge, both.clone(), proofs) {
                assert!(
                    (got - truth).abs() < 1e-5,
                    "{m} {proofs:?}: {got}, not {truth}"
                );
            } else {
                assert!(m > 0.0, "{m} {proofs:?}");
            }
        }
    }
}

/// Review 1319R: a wall split at `y = 1` into two faces of one plane, under a top `z = 10 - m y`, so the
/// split stops short of the edge's end. The plane goes on, and the chamfer with it:
/// `d^2 (10 - m d / 3) / 2`.
#[test]
fn an_angle_past_a_split_in_one_plane_is_held_however_short_the_split() {
    let q = Point2::new;
    let block = upright_prism(vec![
        Segment::line(q(0.0, 0.0), q(10.0, 0.0)),
        Segment::line(q(10.0, 0.0), q(10.0, 8.0)),
        Segment::line(q(10.0, 8.0), q(0.0, 8.0)),
        Segment::line(q(0.0, 8.0), q(0.0, 1.0)),
        Segment::line(q(0.0, 1.0), q(0.0, 0.0)),
    ]);
    let doc = Document::default();
    for m in [0.0, 0.01, 0.2] {
        let top = |y: f64| H - m * y;
        let over = Region::new(
            vec![
                Segment::line(q(-5.0, top(-5.0)), q(20.0, top(20.0))),
                Segment::line(q(20.0, top(20.0)), q(20.0, 30.0)),
                Segment::line(q(20.0, 30.0), q(-5.0, 30.0)),
                Segment::line(q(-5.0, 30.0), q(-5.0, top(-5.0))),
            ],
            vec![],
            doc.resolution(),
        )
        .unwrap();
        // across `y` and up `z`, along `x`
        let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let span = Span::new(mm(-5.0), mm(20.0));
        let tool = extrude(&over, &frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let body = scx_boolean::boolean(
            &block,
            &tool,
            scx_boolean::BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let edge = edge_on(&body, |p| fmath::hypot(p.x, p.y) < 1e-6);
        for d in [1.01, 1.1, 1.5, 2.0, 2.5] {
            let size = angled(&body, edge, [1.0, 0.0], d, 45.0);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = taken(&body, edge, size.clone(), proofs)
                    .unwrap_or_else(|e| panic!("{m} {d} {proofs:?}: {e:?}"));
                let truth = 0.5 * d * d * (H - m * d / 3.0);
                assert!(
                    (got - truth).abs() < 1e-6,
                    "{m} {d} {proofs:?}: {got}, not {truth}"
                );
            }
        }
    }
}

/// A round that leans along the edge, its lower edge from 0.8 to 1.2 above it: 0.95 at 45 degrees stands
/// on the wall at the middle and on the round at one end, where neither the distance nor the angle would
/// be the one asked. It is refused; 0.7, on the wall all along, takes its triangle.
#[test]
fn an_angle_whose_foot_leaves_the_wall_part_way_along_is_refused() {
    let top = |x: f64| 1.0 + 0.02 * x + 2.0 * 1.000_4_f64.sqrt();
    let outline = [
        [-10.0, 0.0],
        [10.0, 0.0],
        [10.0, top(10.0)],
        [-10.0, top(-10.0)],
    ];
    let body = rounded_wall(&outline, [0.0, top(0.0)]);
    let edge = edge_through(&body, Point3::ORIGIN);
    for on in [[0.0, 1.0, 0.0], [0.0, 0.0, 0.5]] {
        let on = Point3::new(on[0], on[1], on[2]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let size = |d: f64| angled_at(&body, edge, on, d, 45.0);
            let refused = taken(&body, edge, size(0.95), proofs);
            assert!(
                matches!(
                    refused,
                    Err(InsertError::Plan(PlanError::Read {
                        cause: TraceError::Size {
                            cause: SizeError::AngleNotHeld { .. },
                            ..
                        },
                        ..
                    }))
                ),
                "{on:?} {proofs:?}: {refused:?}"
            );
            let got = taken(&body, edge, size(0.7), proofs).unwrap();
            assert!((got - 4.9).abs() < 1e-6, "{on:?} {proofs:?}: {got}");
        }
    }
}

/// A wall 1 high that ends sharp, beside a floor that turns down into a round far from the edge: 2 at
/// 45 degrees along the floor cuts the whole wall away, on the plane through its foot.
#[test]
fn an_angle_over_a_low_wall_is_not_refused_for_a_round_far_along_the_floor() {
    let q = Point2::new;
    let body = upright_prism(vec![
        Segment::line(q(0.0, 0.0), q(8.0, 0.0)),
        Segment::arc(q(8.0, 2.0), q(8.0, 0.0), q(10.0, 2.0), Sense::Forward),
        Segment::line(q(10.0, 2.0), q(10.0, 4.0)),
        Segment::line(q(10.0, 4.0), q(4.0, 4.0)),
        Segment::line(q(4.0, 4.0), q(4.0, 1.0)),
        Segment::line(q(4.0, 1.0), q(0.0, 1.0)),
        Segment::line(q(0.0, 1.0), q(0.0, 0.0)),
    ]);
    let edge = edge_on(&body, |p| fmath::hypot(p.x, p.y) < 1e-6);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let size = angled(&body, edge, [2.0, 0.0], 2.0, 45.0);
        let got = taken(&body, edge, size, proofs).unwrap();
        // the strip 1 high from 0 to between 1 and 2
        assert!((got - 15.0).abs() < 1e-6, "{proofs:?}: {got}");
    }
}

/// A boss of rounded section standing on a floor that leans under it by 0.2, one foot edge of its flat
/// wall picked: the wall's smooth joints with the rounds beside it start at the edge's ends and lean
/// into the strip under the feet. They end the pick and are no far edge of it: 0.1 at 0.65 rad adds its
/// triangle along the edge, asked on the floor or on the wall. It was refused for them.
#[test]
fn an_angle_at_a_boss_s_foot_is_not_refused_for_the_joints_of_its_walls() {
    let q = Point2::new;
    let lean = 0.2_f64;
    let (sn, c) = fmath::sin_cos(lean);
    let doc = Document::default();
    let made = |segs: Vec<Segment>, frame: &Frame, from: f64, to: f64| {
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(from), mm(to));
        extrude(&region, frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let square = [[-30.0, -30.0], [30.0, -30.0], [30.0, 30.0], [-30.0, 30.0]].map(|[x, y]| q(x, y));
    let sides = square.iter().zip(square.iter().cycle().skip(1));
    let up = Vec3::new(c, 0.0, sn);
    let floor = Frame::new(Point3::new(20.0, 0.0, 0.0), up, Vec3::Y).unwrap();
    let block = made(
        sides.map(|(a, b)| Segment::line(*a, *b)).collect(),
        &floor,
        -30.0,
        0.0,
    );
    // 5 by 8 with corners of 1.5, its flat walls at y = 2.5 and -2.5 five long
    let arc = |o: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        Segment::arc(q(o[0], o[1]), q(a[0], a[1]), q(b[0], b[1]), Sense::Forward)
    };
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(q(a[0], a[1]), q(b[0], b[1]));
    let outline = vec![
        arc([1.0, -2.5], [1.0, -4.0], [2.5, -2.5]),
        line([2.5, -2.5], [2.5, 2.5]),
        arc([1.0, 2.5], [2.5, 2.5], [1.0, 4.0]),
        line([1.0, 4.0], [-1.0, 4.0]),
        arc([-1.0, 2.5], [-1.0, 4.0], [-2.5, 2.5]),
        line([-2.5, 2.5], [-2.5, -2.5]),
        arc([-1.0, -2.5], [-2.5, -2.5], [-1.0, -4.0]),
        line([-1.0, -4.0], [1.0, -4.0]),
    ];
    let boss = made(
        outline,
        &Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
        0.0,
        40.0,
    );
    let union = scx_boolean::BooleanOp::Union;
    let body = scx_boolean::boolean(&block, &boss, union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let edge = edge_through(&body, Point3::new(20.0, 2.5, 0.0));
    let truth = 0.5 * 0.1 * 0.1 * fmath::tan(0.65) * 5.0 / c;
    for (on, d, angle) in [
        (Point3::new(20.0, 6.0, 0.0), 0.1, 0.65_f64),
        (
            Point3::new(25.0, 2.5, 0.0),
            0.1 * fmath::tan(0.65),
            0.5 * PI - 0.65,
        ),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let size = angled_at(&body, edge, on, d, angle.to_degrees());
            let got =
                -taken(&body, edge, size, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
            assert!((got - truth).abs() < 1e-6, "{proofs:?}: {got}, not {truth}");
        }
    }
}
