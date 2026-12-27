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
    BlendAsk, Blended, Chamfer, GeomError, InsertError, PlanError, RollWhy, Size, SizeError,
    TraceError, blend,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, extrude, revolve};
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

/// The reason of a refusal these shapes are known to end in; any other fails the test.
fn reason(e: &InsertError) -> &'static str {
    match e {
        InsertError::TooLarge { .. } => "too large",
        InsertError::Unrolled {
            why: RollWhy::Rollover { .. },
            ..
        } => "rollover",
        InsertError::Geom {
            cause: GeomError::PastFace { .. },
            ..
        } => "past face",
        InsertError::Geom {
            cause: GeomError::RunOut { .. },
            ..
        } => "run out",
        InsertError::Plan(
            PlanError::Trace {
                cause:
                    TraceError::Size {
                        cause: SizeError::AngleTooLarge { .. },
                        ..
                    },
                ..
            }
            | PlanError::Read {
                cause:
                    TraceError::Size {
                        cause: SizeError::AngleTooLarge { .. },
                        ..
                    },
                ..
            },
        ) => "angle",
        other => panic!("{other:?}"),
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
/// first towards the second, that one away. The offsets of 1 at 20 degrees on the first fold, and the one
/// of the offsets on the walls' tangents, 3.2 in all for 0.89, was once built with no word. The angle is
/// held at every station now: it takes what it takes of the analytic walls, as 1 at 35 does.
#[test]
fn an_angle_whose_offsets_fold_is_held_on_nets() {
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
    for degrees in [20.0, 35.0] {
        let (edge, at) = size(&body, degrees);
        let truth = taken(&body, edge, at, Proofs::Prove).unwrap();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            let (edge, at) = size(&net, degrees);
            let out = blended_by(&net, edge, at, &settings).unwrap().done.body;
            let got = vol(&net) - vol(&out);
            assert!(
                (got - truth).abs() < 1e-5,
                "{degrees} {proofs:?}: {got}, not {truth}"
            );
        }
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
/// 13.589522 with no word for the 12.096175 and 12.054043 that are right (48.2 degrees).
#[test]
fn an_angle_past_a_round_that_stops_short_of_the_cap_is_held() {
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
            let got = taken(&body, edge, size.clone(), proofs)
                .unwrap_or_else(|e| panic!("{m} {proofs:?}: {e:?}"));
            let [truth, _] = short_cap_truth(m);
            assert!(
                (got - truth).abs() < 1e-5,
                "{m} {proofs:?}: {got}, not {truth}"
            );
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
            let got = taken(&body, edge, both.clone(), proofs)
                .unwrap_or_else(|e| panic!("{m} {proofs:?}: {e:?}"));
            assert!(
                (got - truth).abs() < 1e-5,
                "{m} {proofs:?}: {got}, not {truth}"
            );
        }
    }
}

/// Review 1319R: a wall split at `y = 1` into two faces of one plane, under a top `z = 10 - m y`, so the
/// split stops short of the edge's end. The plane goes on, and the chamfer with it:
/// `d^2 (10 - m d / 3) / 2`. Under a leaning top some of these are refused (`PastFace`), here and before
/// this test; none may be another size.
#[test]
fn an_angle_past_a_split_in_one_plane_is_right_or_refused() {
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
                let got = match taken(&body, edge, size.clone(), proofs) {
                    Ok(got) => got,
                    Err(e) => {
                        // the sizes known to build stay built
                        let builds = m == 0.0
                            || m == 0.01 && (d == 2.5 || d == 1.5 && proofs == Proofs::Sample)
                            || m == 0.2 && d == 1.01;
                        assert!(
                            !builds && reason(&e) == "past face",
                            "{m} {d} {proofs:?}: {e:?}"
                        );
                        continue;
                    }
                };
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

/// A wall from the corner at the origin: an arc of `r` that bends `bend` (1: towards the other wall,
/// -1: away from it) over `turn` degrees, 0 for none, then 25 straight. It starts at the angle `from`,
/// the other wall `side` of it (1: anticlockwise).
#[derive(Clone, Copy)]
struct Wall {
    r: f64,
    bend: f64,
    turn: f64,
    from: f64,
    side: f64,
}

impl Wall {
    fn arc(&self) -> f64 {
        self.r * self.turn.to_radians()
    }

    /// The point `s` along it.
    fn at(&self, s: f64) -> [f64; 2] {
        let k = self.bend * self.side / self.r;
        let bent = s.min(self.arc());
        let half = fmath::sin(0.5 * k * bent);
        let (x, y) = (fmath::sin(k * bent) / k, 2.0 * half * half / k);
        let (sn, c) = fmath::sin_cos(self.from);
        let (sl, cl) = fmath::sin_cos(self.from + k * bent);
        let on = s - bent;
        [x * c - y * sn + cl * on, x * sn + y * c + sl * on]
    }

    /// Out along it from the corner, its arc in `parts`.
    fn segments(&self, parts: u32, x0: f64) -> Vec<Segment> {
        let q = |p: [f64; 2]| Point2::new(p[0] + x0, p[1]);
        let mut out = Vec::new();
        if self.turn > 0.0 {
            let to = self.from + self.side * self.bend * 0.5 * PI;
            let centre = q([self.r * fmath::cos(to), self.r * fmath::sin(to)]);
            let sense = if self.bend * self.side > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let part = |i: u32| q(self.at(self.arc() * f64::from(i) / f64::from(parts)));
            out.extend((0..parts).map(|i| Segment::arc(centre, part(i), part(i + 1), sense)));
        }
        let end = self.arc();
        out.push(Segment::line(q(self.at(end)), q(self.at(end + 25.0))));
        out
    }
}

/// A chamfer at the corner of two walls: `(r, bend, turn)` of each, the corner's degrees, how many
/// faces the arcs are in, the wall the distance is on, the distance and the degrees; then how far the
/// other foot stands along its wall, and what is taken off.
struct Row {
    walls: [(f64, f64, f64); 2],
    corner: f64,
    parts: u32,
    on: usize,
    ask: (f64, f64),
    other: f64,
    takes: f64,
}

impl Row {
    fn walls(&self) -> [Wall; 2] {
        let [a, b] = self.walls;
        // the first wall's straight run lies along x
        let from = -a.1 * a.2.to_radians();
        let to = from + self.corner.to_radians();
        [(a, from, 1.0), (b, to, -1.0)].map(|((r, bend, turn), from, side)| Wall {
            r,
            bend,
            turn,
            from,
            side,
        })
    }

    /// The part between the walls, 10 high, or `turned` about the y axis 30 off; or, `hollow`, the
    /// block round that part.
    fn body(&self, turned: bool, hollow: bool) -> Brep {
        let doc = Document::default();
        let x0 = if turned { 30.0 } else { 0.0 };
        let [a, b] = self.walls();
        let [u, v] = [a, b].map(|w| w.at(w.arc() + 25.0));
        let q = |x: f64, y: f64| Point2::new(x + x0, y);
        let far = q(u[0] + v[0], u[1] + v[1]);
        let mut part = a.segments(self.parts, x0);
        part.push(Segment::line(q(u[0], u[1]), far));
        part.push(Segment::line(far, q(v[0], v[1])));
        part.extend(
            b.segments(self.parts, x0)
                .into_iter()
                .rev()
                .map(|s| s.reversed()),
        );
        let region = if hollow {
            let part = part.into_iter().rev().map(|s| s.reversed()).collect();
            let c = [
                q(-20.0, -90.0),
                q(90.0, -90.0),
                q(90.0, 90.0),
                q(-20.0, 90.0),
            ];
            let next = c.iter().cycle().skip(1);
            let block = c.iter().zip(next).map(|(p, q)| Segment::line(*p, *q));
            Region::new(block.collect(), vec![part], doc.resolution())
        } else {
            Region::new(part, vec![], doc.resolution())
        }
        .unwrap();
        let mut cx = PlainCx::new();
        if turned {
            revolve(&region, &Frame::WORLD, Turn::Full, &mut cx.cx(&doc))
                .unwrap()
                .body
        } else {
            let span = Span::new(mm(0.0), mm(H));
            extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc))
                .unwrap()
                .body
        }
    }

    /// The edge at the corner, and the chamfer: of the distance and the angle, or of the two `distances`.
    fn ask(&self, body: &Brep, turned: bool, distances: bool) -> (EdgeId, Size) {
        let edge = edge_on(body, |p| {
            if turned {
                fmath::hypot(fmath::hypot(p.x, p.z) - 30.0, p.y) < 1e-5
            } else {
                fmath::hypot(p.x, p.y) < 1e-5
            }
        });
        let [first, second] = self.walls();
        let wall = if self.on == 0 { first } else { second };
        let near = if wall.turn > 0.0 {
            0.25 * wall.arc()
        } else {
            0.5
        };
        let [x, y] = wall.at(near);
        let on = if turned {
            Point3::new(x + 30.0, y, 0.0)
        } else {
            Point3::new(x, y, 0.5 * H)
        };
        let (distance, degrees) = self.ask;
        let size = angled_at(body, edge, on, distance, degrees);
        let Size::Chamfer(Chamfer::DistanceAngle {
            distance, along, ..
        }) = size
        else {
            panic!("{size:?}");
        };
        if !distances {
            return (edge, size);
        }
        let second = mm(self.other);
        let size = Chamfer::Distances {
            first: distance,
            second,
            along,
        };
        (edge, Size::Chamfer(size))
    }
}

/// A wall without an arc.
const FLAT: (f64, f64, f64) = (1.0, 1.0, 0.0);

/// `body` and its twin of nets, each with its name and whether geometry promotion is on.
fn with_nets(body: Brep) -> [(&'static str, Brep, bool); 3] {
    let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    [
        ("analytic", body, true),
        ("nets", net.clone(), true),
        ("nets, promotion off", net, false),
    ]
}

/// The three chamfers whose foot stands past two arcs of one round and on the flat beyond.
fn past_two_arcs() -> [Row; 3] {
    let row = |arc, corner, on, ask, other, takes| Row {
        walls: [arc, FLAT],
        corner,
        parts: 2,
        on,
        ask,
        other,
        takes,
    };
    let (small, wide) = ((2.0, 1.0, 60.0), (4.0, 1.0, 40.0));
    [
        row(
            small,
            150.0,
            0,
            (2.303_834_612_633, 45.0),
            0.941_490_317_808,
            13.810_112,
        ),
        row(wide, 130.0, 1, (0.3, 70.0), 3.616_770_029_027, 13.377_343),
        row(small, 150.0, 1, (0.3, 70.0), 3.934_064_940_115, 18.179_373),
    ]
}

/// Row PF9530: a foot past a round split in two and on the flat it runs into. On nets the two
/// distances were cut on the round's net run on past its end, 13.905108 for 13.810112, 14.545670 for
/// 13.377343 and 25.875473 for 18.179373, in both proof modes and with no word of the size; so was the
/// distance and angle that is those two. Right or refused, as between the analytic faces. The amounts
/// are the sections' areas, by lines and arcs, times the height 10.
#[test]
fn a_foot_past_a_split_round_of_nets_is_right_or_refused() {
    for (i, row) in past_two_arcs().iter().enumerate() {
        for hollow in [false, true] {
            for (name, body, promotes) in with_nets(row.body(false, hollow)) {
                for distances in [false, true] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let settings = Settings::new()
                            .with_proofs(proofs)
                            .with_geometry_promotion_disabled(!promotes);
                        let (edge, size) = row.ask(&body, false, distances);
                        let out = match blended_by(&body, edge, size, &settings) {
                            Ok(out) => out,
                            Err(e) => {
                                let net = name != "analytic";
                                let known = match reason(&e) {
                                    "angle" => net && !distances,
                                    // on nets the crease reads the hollow edge's fit first in Sample
                                    "too large" => {
                                        distances && hollow && proofs == Proofs::Sample || !net
                                    }
                                    why => why == "rollover" && (distances || !net),
                                };
                                assert!(
                                    known,
                                    "{i} hollow {hollow} {name} distances {distances} {proofs:?}: {e:?}"
                                );
                                continue;
                            }
                        };
                        let got = (vol(&body) - vol(&out.done.body)).abs();
                        assert!(
                            (got - row.takes).abs() < 1e-4,
                            "{i} hollow {hollow} {name} distances {distances} {proofs:?}: {got}, not {}",
                            row.takes
                        );
                    }
                }
            }
        }
    }
}

/// The same feet asked by their distances beside a chamfer of 1 at the far corner, in one blend.
#[test]
fn a_foot_past_a_split_round_of_nets_beside_another_chamfer_is_right_or_refused() {
    for (i, row) in past_two_arcs().iter().enumerate() {
        let [a, b] = row.walls();
        let [u, v] = [a, b].map(|w| w.at(w.arc() + 25.0));
        for (name, body, _) in with_nets(row.body(false, false)) {
            let far = edge_on(&body, |p| {
                fmath::hypot(p.x - u[0] - v[0], p.y - u[1] - v[1]) < 1e-5
            });
            let equal = Size::Chamfer(Chamfer::Equal(mm(1.0)));
            let alone = taken(&body, far, equal.clone(), Proofs::Sample).unwrap();
            let (edge, size) = row.ask(&body, false, true);
            let ask = |edge, size| BlendAsk {
                edges: vec![edge],
                size,
                section: Section::Chord,
            };
            let doc = Document::default();
            let asks = [ask(far, equal), ask(edge, size)];
            let out = match blend(&body, &asks, &mut PlainCx::new().cx(&doc)) {
                Ok(out) => out,
                Err(e) => {
                    let why = reason(&e);
                    let known = why == "rollover" || name == "analytic" && why == "too large";
                    assert!(known, "{i} {name}: {e:?}");
                    continue;
                }
            };
            let got = vol(&body) - vol(&out.done.body) - alone;
            assert!(
                (got - row.takes).abs() < 1e-4,
                "{i} {name}: {got}, not {}",
                row.takes
            );
        }
    }
}

/// Chamfers of a distance and an angle at an edge turned about an axis, both feet on the edge's own faces:
/// right on the analytic faces and on nets, whose angle is held station by station. A build of
/// this row refused all of them on nets. The amounts are `2 pi` times the sections' first moments about
/// the axis.
#[test]
fn an_angle_at_a_turned_edge_of_nets_is_held() {
    turned_nets_held(false);
}

/// The same at the hollow edges, which are filled.
#[test]
fn an_angle_at_a_hollow_turned_edge_of_nets_is_held() {
    turned_nets_held(true);
}

fn turned_nets_held(hollow: bool) {
    let row = |walls, corner, on, ask, takes| Row {
        walls,
        corner,
        parts: 1,
        on,
        ask,
        other: 1.0,
        takes,
    };
    let bent = |r, turn| (r, 1.0, turn);
    let away = |r, turn| (r, -1.0, turn);
    let rows = [
        row(
            [bent(1.0, 15.0), bent(4.0, 25.0)],
            130.0,
            0,
            (0.235_619_449, 45.0),
            8.098_179_6,
        ),
        row(
            [bent(4.0, 15.0), bent(1.5, 25.0)],
            130.0,
            1,
            (0.3, 35.0),
            7.715_540_8,
        ),
        row(
            [away(2.0, 35.0), FLAT],
            65.0,
            0,
            (1.099_557_428_8, 20.0),
            61.852_576_6,
        ),
        row(
            [bent(2.0, 35.0), away(2.0, 35.0)],
            90.0,
            0,
            (0.3, 55.0),
            10.437_635_3,
        ),
        row([away(2.0, 60.0), FLAT], 40.0, 1, (1.0, 45.0), 48.736_533_7),
        row(
            [bent(2.0, 60.0), away(2.0, 60.0)],
            90.0,
            1,
            (0.3, 20.0),
            3.715_286_2,
        ),
        row(
            [bent(4.0, 35.0), away(4.0, 35.0)],
            90.0,
            1,
            (2.0, 35.0),
            441.534_841_2,
        ),
        row([bent(2.0, 80.0), FLAT], 140.0, 0, (0.3, 35.0), 13.113_235_9),
    ];
    for (i, row) in rows.iter().enumerate() {
        // promotion on and off by turns: each takes seconds
        for (name, body, promotes) in with_nets(row.body(true, hollow)) {
            if name != "analytic" && promotes == (i % 2 == 0) {
                continue;
            }
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_geometry_promotion_disabled(!promotes);
            let (edge, size) = row.ask(&body, true, false);
            let out = blended_by(&body, edge, size, &settings)
                .unwrap_or_else(|e| panic!("{i} hollow {hollow} {name}: {e:?}"));
            let got = (vol(&body) - vol(&out.done.body)).abs();
            assert!(
                (got - row.takes).abs() < 1e-5 * row.takes,
                "{i} hollow {hollow} {name}: {got}, not {}",
                row.takes
            );
        }
    }
}

/// A round of 3 at 130 degrees between a flat and an arc of 4 in two faces that runs into a flat, its foot
/// 0.43 on that flat: `3^2`'s section by lines and arcs, 11.710994 over the height 10. Nets took 14.905457.
/// 2.5 stands on the arc and is right on both.
#[test]
fn a_round_past_a_split_round_of_nets_is_right_or_refused() {
    let [_, row, _] = past_two_arcs();
    for (name, body, promotes) in with_nets(row.body(false, false)) {
        let (edge, _) = row.ask(&body, false, false);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(!promotes);
            for (r, truth, builds) in [(2.5, 5.851_386_4, true), (3.0, 11.710_994, false)] {
                let got = match blended_by(&body, edge, Size::Radius(mm(r)), &settings) {
                    Ok(out) => vol(&body) - vol(&out.done.body),
                    Err(e) => {
                        let known = !builds && reason(&e) == "rollover";
                        assert!(known, "{name} r {r} {proofs:?}: {e:?}");
                        continue;
                    }
                };
                assert!(
                    (got - truth).abs() < 1e-4,
                    "{name} r {r} {proofs:?}: {got}, not {truth}"
                );
            }
        }
    }
}

/// A foot past an edge that only splits one surface keeps its body on nets where it had one: a flat wall in two faces, and
/// a rod whose seam lies 0.3 below a slot's edge. The amounts are the sections' areas times the height.
#[test]
fn a_foot_past_a_split_of_one_surface_is_held_on_nets() {
    let q = Point2::new;
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let wall = upright_prism(vec![
        Segment::line(q(0.0, 0.0), q(10.0, 0.0)),
        Segment::line(q(10.0, 0.0), q(10.0, 8.0)),
        Segment::line(q(10.0, 8.0), q(0.0, 8.0)),
        Segment::line(q(0.0, 8.0), q(0.0, 1.0)),
        Segment::line(q(0.0, 1.0), q(0.0, 0.0)),
    ]);
    let ring = Segment::circle_seamed_at(q(0.0, 0.0), 5.0, q(5.0, 0.0), Sense::Forward).unwrap();
    let rod = Region::new(vec![ring], vec![], doc.resolution()).unwrap();
    let c = [q(3.0, 0.3), q(6.0, 0.3), q(6.0, 1.3), q(3.0, 1.3)];
    let sides = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
    let slot = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let mut tall = |region: &Region, from: f64, to: f64| {
        let span = Span::new(mm(from), mm(to));
        extrude(region, &Frame::WORLD, span, &mut cx.cx(&doc))
            .unwrap()
            .body
    };
    let (rod, slot) = (tall(&rod, 0.0, H), tall(&slot, -1.0, H + 1.0));
    let cut = scx_boolean::BooleanOp::Subtract;
    let rod = scx_boolean::boolean(&rod, &slot, cut, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let lip = [(25.0_f64 - 0.09).sqrt(), 0.3];
    let equal = |d| Size::Chamfer(Chamfer::Equal(mm(d)));
    let quarter = 1.0 - core::f64::consts::FRAC_PI_4;
    let rows = [
        (&wall, [0.0; 2], equal(1.5), 11.25),
        (&wall, [0.0; 2], Size::Radius(mm(1.5)), 22.5 * quarter),
        (&rod, lip, equal(1.0), 5.154_018_873),
    ];
    for (body, at, size, truth) in rows {
        for (name, body, promotes) in with_nets(body.clone()) {
            let edge = edge_on(&body, |p| fmath::hypot(p.x - at[0], p.y - at[1]) < 1e-6);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(!promotes);
                let out = match blended_by(&body, edge, size.clone(), &settings) {
                    Ok(out) => out,
                    Err(e) => {
                        // the split wall's chamfer is refused with promotion off (`RunOut`)
                        let known = reason(&e) == "run out"
                            && !promotes
                            && at == [0.0; 2]
                            && size.radius().is_none();
                        assert!(known, "{name} {size:?} {proofs:?}: {e:?}");
                        continue;
                    }
                };
                let got = vol(&body) - vol(&out.done.body);
                assert!(
                    (got - truth).abs() < 1e-5 * truth,
                    "{name} {size:?} {proofs:?}: {got}, not {truth}"
                );
            }
        }
    }
}

/// `row`'s part under the top `z = 10 - m x`.
fn under_leaning_top(row: &Row, m: f64) -> Brep {
    let doc = Document::default();
    let body = row.body(false, false);
    let q = Point2::new;
    let top = |x: f64| H - m * x;
    let corners = [
        q(-90.0, top(-90.0)),
        q(90.0, top(90.0)),
        q(90.0, 90.0),
        q(-90.0, 90.0),
    ];
    let sides = corners.iter().zip(corners.iter().cycle().skip(1));
    let sides = sides.map(|(p, q)| Segment::line(*p, *q)).collect();
    let over = Region::new(sides, vec![], doc.resolution()).unwrap();
    // across `x` and up `z`, along `-y`
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let span = Span::new(mm(-90.0), mm(90.0));
    let mut cx = PlainCx::new();
    let over = extrude(&over, &frame, span, &mut cx.cx(&doc)).unwrap().body;
    let cut = scx_boolean::BooleanOp::Subtract;
    scx_boolean::boolean(&body, &over, cut, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// Review 1343A: 2 at 70 degrees along the flat beside an arc r 2 of 15 degrees, at a corner of 105 under
/// a top that leans. The other foot stands 5.688 off, on the flat past the arc, too far for a contact on
/// the arc's own circle. The faces beyond are tried at the edge's ends too, where that foot is over
/// the leaning top: it was read as off them, and the size refused as too large. 1.9 at 69 has the contact.
/// By the angle and by its two distances. The amounts are the sections' areas times 10 less the
/// slope times their first moments.
#[test]
fn an_angle_far_past_an_arc_under_a_leaning_top_is_held() {
    let rows = [
        (2.0, 15.0, (2.0, 70.0), 5.688_152, [58.530_017, 56.415_765]),
        (2.0, 15.0, (1.9, 69.0), 5.133_162, [50.252_477, 48.614_359]),
        (1.0, 15.0, (2.0, 55.0), 2.907_939, [29.486_710, 28.943_184]),
        (
            4.0,
            15.0,
            (5.0, 65.0),
            11.026_745,
            [281.371_425, 261.640_057],
        ),
        (
            4.0,
            35.0,
            (3.0, 71.0),
            10.962_670,
            [195.276_808, 181.546_473],
        ),
    ];
    for (r, turn, ask, other, [little, more]) in rows {
        let row = |takes| Row {
            walls: [(r, 1.0, turn), FLAT],
            corner: 90.0 + turn,
            parts: 1,
            on: 1,
            ask,
            other,
            takes,
        };
        let mut tops = vec![(0.01, little), (0.2, more)];
        if ask == (2.0, 70.0) {
            tops.push((0.0, 58.641_294));
        }
        for (m, takes) in tops {
            let row = row(takes);
            let body = under_leaning_top(&row, m);
            for distances in [false, true] {
                let (edge, size) = row.ask(&body, false, distances);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let got = taken(&body, edge, size.clone(), proofs).unwrap_or_else(|e| {
                        panic!("{r} {ask:?} {m} {distances} {proofs:?}: {e:?}")
                    });
                    assert!(
                        (got - takes).abs() < 1e-6 * takes,
                        "{r} {ask:?} {m} {distances} {proofs:?}: {got}, not {takes}"
                    );
                }
            }
        }
    }
}

/// 1.885 at 70 degrees on an arc r 2 that bends away 60 degrees, its other foot past an arc r 2 of 60
/// the other way, under a leaning top: at the edge's end both feet are over the top, the one that
/// rolls over nothing too.
#[test]
fn an_angle_whose_feet_are_both_over_a_leaning_top_is_held() {
    let row = Row {
        walls: [(2.0, 1.0, 60.0), (2.0, -1.0, 60.0)],
        corner: 90.0,
        parts: 1,
        on: 1,
        ask: (0.6 * PI, 70.0),
        other: 6.524_292,
        takes: 0.0,
    };
    for (m, takes) in [(0.01, 74.788_625), (0.2, 71.305_057)] {
        let body = under_leaning_top(&row, m);
        let (edge, size) = row.ask(&body, false, false);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = taken(&body, edge, size.clone(), proofs)
                .unwrap_or_else(|e| panic!("{m} {proofs:?}: {e:?}"));
            assert!(
                (got - takes).abs() < 1e-5 * takes,
                "{m} {proofs:?}: {got}, not {takes}"
            );
        }
    }
}

/// 5 at 35 degrees on an arc r 4 that bends away 35 degrees, a corner of 65 under a top that leans 0.2:
/// 102.140618 is right, and held as an angle it took 638.115874 in Prove with no word. Its end does not
/// fit, and it is refused there.
#[test]
fn an_angle_on_an_arc_bending_away_under_a_leaning_top_is_never_another_size() {
    let row = Row {
        walls: [(4.0, -1.0, 35.0), FLAT],
        corner: 65.0,
        parts: 1,
        on: 0,
        ask: (5.0, 35.0),
        other: 4.772_827,
        takes: 102.140_618,
    };
    let body = under_leaning_top(&row, 0.2);
    for distances in [false, true] {
        let (edge, size) = row.ask(&body, false, distances);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match taken(&body, edge, size.clone(), proofs) {
                Ok(got) => assert!(
                    (got - row.takes).abs() < 1e-4,
                    "{distances} {proofs:?}: {got}, not {}",
                    row.takes
                ),
                Err(e) => assert!(
                    matches!(e, InsertError::EndFaces { .. }),
                    "{distances} {proofs:?}: {e:?}"
                ),
            }
        }
    }
}
