// Written for solidcorex. Apache-2.0.
//! Sizes and sections against trigonometry (row `BL17`'s truth). Between planes every chord
//! and chamfer is a plane face, so the blended body is the input less a prism: its volume
//! is the input's less `½ d1 d2 sin a` times the edge's length, for setbacks `d1`, `d2`
//! across the wedge `a`, and the new face's vertices lie at the setbacks. Each body passes
//! the check as a solid.
//!
//! - a ball's chord of radius `r` is the equal chamfer of `r cot(a/2)`: the same plane;
//! - two distances land at their faces, swapped with the face named;
//! - a distance and an angle land where the triangle of the edge and the feet puts them
//!   (the angle at the first foot read back from the feet, not from the formula);
//! - a chord width `w` sets equal setbacks `w / (2 sin(a/2))`;
//! - a chamfer that folds, an angle too large, a face off the edge and a chamfer with a
//!   round section are refused by name; a corner of chords is routed to row BL17 (a
//!   conic's edge is built since `BL17b`: tests/law.rs).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chain, Chamfer, CornerRoute, InsertError, PlanError, Size,
    SizeError, TraceError, blend, classify, plan, trace,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{Blend, NetFit, Rho, Section, Size as DefSize};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The equilateral prism of side 10 on `z = 0`, 10 high: every vertical edge a 60 degree
/// wedge.
fn prism() -> Brep {
    let doc = Document::default();
    let pts = [[0.0, 0.0], [10.0, 0.0], [5.0, 5.0 * 3.0_f64.sqrt()]];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

fn prism_volume() -> f64 {
    25.0 * 3.0_f64.sqrt() * 10.0
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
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

/// The plane face through `q` square to `n`.
fn face_on(body: &Brep, q: Point3, n: Vec3) -> FaceId {
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(pl) => {
                let z = pl.frame().z().as_vec();
                (z.dot(n).abs() > 1.0 - 1e-9) && (q - pl.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .expect("no plane face there")
        .id()
}

fn chamfer(edges: Vec<EdgeId>, size: &Size) -> BlendAsk {
    BlendAsk {
        edges,
        size: size.clone(),
        section: Section::Chord,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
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

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The blended body, sound, with its one made face's vertices.
fn chamfered(body: &Brep, ask: BlendAsk) -> (Brep, Vec<Point3>) {
    let got = run(body, &[ask]).unwrap();
    let out = got.done.body;
    sound(&out);
    assert_eq!(got.made.len(), 1);
    let face = out.face(got.made[0].face()).unwrap();
    assert!(matches!(face.surface(), Surface::Plane(_)), "{face:?}");
    let pts = out
        .vertices()
        .map(scx_brep::Vertex::point)
        .collect::<Vec<_>>();
    (out, pts)
}

fn has(pts: &[Point3], q: Point3) {
    assert!(
        pts.iter().any(|x| (*x - q).length() < 1e-9),
        "no vertex at {q:?} in {pts:?}"
    );
}

/// The block's top front edge along x (at `y = 0`, `z = 10`) and its two faces.
fn top_front(body: &Brep) -> (EdgeId, FaceId, FaceId) {
    let e = edge_at(body, p(5.0, 0.0, 10.0));
    let top = face_on(body, p(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0));
    let front = face_on(body, p(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    (e, top, front)
}

#[test]
fn a_balls_chord_is_the_equal_chamfer_of_r_cot_half_the_wedge() {
    // the block's right angle and the prism's 60 degrees
    for r in [0.5, 1.0, 2.0] {
        let body = block();
        let (e, _, _) = top_front(&body);
        let d = r / fmath::tan(0.25 * PI);
        let (round, rp) = chamfered(&body, chamfer(vec![e], &Size::Radius(mm(r))));
        let (cham, cp) = chamfered(
            &body,
            chamfer(vec![e], &Size::Chamfer(Chamfer::Equal(mm(d)))),
        );
        close(vol(&round), 1000.0 - 0.5 * d * d * 10.0);
        close(vol(&cham), vol(&round));
        for q in [p(0.0, d, 10.0), p(10.0, 0.0, 10.0 - d)] {
            has(&rp, q);
            has(&cp, q);
        }

        let body = prism();
        let e = edge_at(&body, p(0.0, 0.0, 5.0));
        let d = r / fmath::tan(0.5 * FRAC_PI_3);
        let (round, _) = chamfered(&body, chamfer(vec![e], &Size::Radius(mm(r))));
        let (cham, cp) = chamfered(
            &body,
            chamfer(vec![e], &Size::Chamfer(Chamfer::Equal(mm(d)))),
        );
        let removed = 0.5 * d * d * fmath::sin(FRAC_PI_3) * 10.0;
        close(vol(&round), prism_volume() - removed);
        close(vol(&cham), vol(&round));
        has(&cp, p(d, 0.0, 0.0));
        has(&cp, p(0.5 * d, 0.5 * d * 3.0_f64.sqrt(), 10.0));
    }
}

#[test]
fn two_distances_land_on_their_faces_and_swap_with_the_face_named() {
    let body = block();
    let (e, top, front) = top_front(&body);
    for (a, b) in [(1.0, 2.0), (2.5, 0.75)] {
        let ask = |along| {
            chamfer(
                vec![e],
                &Size::Chamfer(Chamfer::Distances {
                    first: mm(a),
                    second: mm(b),
                    along,
                }),
            )
        };
        let (out, pts) = chamfered(&body, ask(top));
        close(vol(&out), 1000.0 - 0.5 * a * b * 10.0);
        has(&pts, p(0.0, a, 10.0));
        has(&pts, p(10.0, 0.0, 10.0 - b));
        let (out, pts) = chamfered(&body, ask(front));
        close(vol(&out), 1000.0 - 0.5 * a * b * 10.0);
        has(&pts, p(0.0, b, 10.0));
        has(&pts, p(10.0, 0.0, 10.0 - a));
    }
    // across 60 degrees, on the prism's edge at the origin
    let body = prism();
    let e = edge_at(&body, p(0.0, 0.0, 5.0));
    let floor = face_on(&body, p(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let (a, b) = (2.0, 3.0);
    let ask = chamfer(
        vec![e],
        &Size::Chamfer(Chamfer::Distances {
            first: mm(a),
            second: mm(b),
            along: floor,
        }),
    );
    let (out, pts) = chamfered(&body, ask);
    close(
        vol(&out),
        prism_volume() - 0.5 * a * b * fmath::sin(FRAC_PI_3) * 10.0,
    );
    has(&pts, p(a, 0.0, 0.0));
    has(&pts, p(0.5 * b, 0.5 * b * 3.0_f64.sqrt(), 10.0));
}

#[test]
fn a_distance_and_angle_land_where_the_triangle_puts_them() {
    // the wedge, the distance, the angle: on the block's right angle and the prism's 60
    let cases = [
        (FRAC_PI_2, 2.0, PI / 6.0),
        (FRAC_PI_2, 1.5, PI / 3.0),
        (FRAC_PI_3, 2.0, 50.0_f64.to_radians()),
        (FRAC_PI_3, 1.0, FRAC_PI_3),
    ];
    for (wedge, d, angle) in cases {
        let (body, e, along, base) = if wedge == FRAC_PI_2 {
            let body = block();
            let (e, top, _) = top_front(&body);
            (body, e, top, 1000.0)
        } else {
            let body = prism();
            let e = edge_at(&body, p(0.0, 0.0, 5.0));
            let floor = face_on(&body, p(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
            (body, e, floor, prism_volume())
        };
        let ask = chamfer(
            vec![e],
            &Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(d),
                angle,
                along,
            }),
        );
        let got = run(&body, &[ask]).unwrap();
        let out = &got.done.body;
        sound(out);
        // the other setback read off the new face's vertices: the one off `along`
        let pts: Vec<Point3> = out.vertices().map(scx_brep::Vertex::point).collect();
        let (foot1, foot2) = if wedge == FRAC_PI_2 {
            has(&pts, p(0.0, d, 10.0));
            let q = pts
                .iter()
                .find(|q| q.y.abs() < 1e-9 && q.x.abs() < 1e-9 && q.z > 1e-6 && q.z < 10.0 - 1e-6)
                .unwrap();
            // in the plane square to the edge: the edge at the origin, `along` first
            ((d, 0.0), (0.0, 10.0 - q.z))
        } else {
            has(&pts, p(d, 0.0, 0.0));
            let q = pts
                .iter()
                .find(|q| q.z.abs() < 1e-9 && q.y > 1e-6 && q.y < 4.0)
                .unwrap();
            ((d, 0.0), (q.x, q.y))
        };
        // the angle at the first foot between the way back to the edge and the chamfer
        let (u, v) = ((-foot1.0, -foot1.1), (foot2.0 - foot1.0, foot2.1 - foot1.1));
        let got_angle = fmath::atan2(u.0 * v.1 - u.1 * v.0, u.0 * v.0 + u.1 * v.1).abs();
        assert!((got_angle - angle).abs() < 1e-9, "{got_angle} != {angle}");
        let d2 = fmath::hypot(foot2.0, foot2.1);
        close(vol(out), base - 0.5 * d * d2 * fmath::sin(wedge) * 10.0);
    }
}

#[test]
fn a_chord_width_sets_equal_setbacks() {
    for w in [1.0, 2.0, 3.0] {
        let body = block();
        let (e, _, _) = top_front(&body);
        let d = w / (2.0 * fmath::sin(0.25 * PI));
        let (out, pts) = chamfered(&body, chamfer(vec![e], &Size::ChordWidth(mm(w))));
        close(vol(&out), 1000.0 - 0.5 * d * d * 10.0);
        has(&pts, p(0.0, d, 10.0));
        has(&pts, p(0.0, 0.0, 10.0 - d));
    }
}

/// The unit block with its corner at `(1, 1)` cut off from `(1, 0.5)` to `(0.5, 1)`, from
/// `z = 0` to 1, and its upright edge that is either the block's square edge on `x = 1, y = 0`
/// (a wedge of 90 degrees) or the cut's obtuse edge on `x = 1, y = 0.5` (135 degrees): the
/// pin's `cut_box` (`two_offsets.rs`).
fn cut_block(obtuse: bool) -> (Brep, EdgeId) {
    let doc = Document::default();
    let pts = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 1.0]];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(1.0)), &doc)
        .unwrap()
        .body;
    let e = edge_at(&body, p(1.0, if obtuse { 0.5 } else { 0.0 }, 0.5));
    (body, e)
}

/// The trace's refusal of ask 0, by its size cause.
fn size_cause(err: InsertError) -> SizeError {
    match err {
        InsertError::Plan(PlanError::Trace {
            cause: TraceError::Size { cause, .. },
            ..
        }) => cause,
        other => panic!("not a size refusal: {other:?}"),
    }
}

#[test]
fn a_fold_a_wide_angle_and_a_face_off_the_edge_are_refused_by_name() {
    let body = prism();
    let e = edge_at(&body, p(0.0, 0.0, 5.0));
    let floor = face_on(&body, p(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let top = face_on(&body, p(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0));
    // 1 along the floor and 3 up the other face fold at 60 degrees: 1 < 3 cos 60. A chord
    // needs only its feet, which the setbacks keep apart, so it cuts the triangle of its
    // feet (row PF1864, the pin's #25564), and a conic (here the parabola tangent at both
    // feet, which leaves a third of that triangle outside it) builds between them too (row
    // PF4358, the pin's #31223); it folds where the setback is exactly the other's cosine
    let fold = Size::Chamfer(Chamfer::Distances {
        first: mm(1.0),
        second: mm(3.0),
        along: floor,
    });
    let cut = run(&body, &[chamfer(vec![e], &fold)]).unwrap().done.body;
    sound(&cut);
    close(
        vol(&cut),
        prism_volume() - 0.5 * 3.0 * fmath::sin(FRAC_PI_3) * 10.0,
    );
    let conic = BlendAsk {
        section: Section::Conic(Rho::new(0.5).unwrap()),
        ..chamfer(vec![e], &fold)
    };
    let round = run(&body, &[conic]).unwrap().done.body;
    sound(&round);
    close(
        vol(&round),
        prism_volume() - 0.5 * 3.0 * fmath::sin(FRAC_PI_3) * 10.0 / 3.0,
    );
    let zero = Size::Chamfer(Chamfer::Distances {
        first: mm(1.0),
        second: mm(2.0),
        along: floor,
    });
    let conic = BlendAsk {
        section: Section::Conic(Rho::new(0.5).unwrap()),
        ..chamfer(vec![e], &zero)
    };
    let err = run(&body, &[conic]).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Refused);
    let cause = size_cause(err);
    assert!(matches!(cause, SizeError::Folds { .. }), "{cause:?}");
    assert_eq!(cause.name(), "size_folds");

    let wide = Size::Chamfer(Chamfer::DistanceAngle {
        distance: mm(1.0),
        angle: 2.0 * FRAC_PI_3,
        along: floor,
    });
    let cause = size_cause(run(&body, &[chamfer(vec![e], &wide)]).unwrap_err());
    match cause {
        SizeError::AngleTooLarge { room, .. } => assert!((room - 2.0 * FRAC_PI_3).abs() < 1e-9),
        other => panic!("{other:?}"),
    }

    let off = Size::Chamfer(Chamfer::Distances {
        first: mm(1.0),
        second: mm(1.0),
        along: top,
    });
    let cause = size_cause(run(&body, &[chamfer(vec![e], &off)]).unwrap_err());
    assert_eq!(cause, SizeError::NotAlong { edge: e, face: top });

    let round = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Circle,
    };
    let cause = size_cause(run(&body, &[round]).unwrap_err());
    assert_eq!(
        cause,
        SizeError::ChamferNeedsChord {
            section: Section::Circle
        }
    );

    let zero = Size::Chamfer(Chamfer::Equal(mm(0.0)));
    let cause = size_cause(run(&body, &[chamfer(vec![e], &zero)]).unwrap_err());
    assert!(matches!(cause, SizeError::NotPositive { .. }), "{cause:?}");
}

/// The pin's `a_setback_an_angle_gives_below_resolution_is_refused_alike_along_either_face`
/// (#21004): a distance and an angle so small that the second setback, `d sin θ / sin(a +
/// θ)`, is far below the zone (0.001 and 1e-300: about 1.4e-303 on the obtuse 135-degree edge,
/// 1e-303 on the square one) is refused as a distance that small is, naming the edge and the
/// computed setback, alike along either face; the same distance at 22.5 degrees (setbacks
/// 0.001 and 0.0004 on the square edge) is not.
#[test]
fn a_setback_an_angle_gives_below_resolution_is_refused_alike_along_either_face() {
    for obtuse in [true, false] {
        let (body, e) = cut_block(obtuse);
        let faces: Vec<FaceId> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
        assert_eq!(faces.len(), 2);
        for along in faces {
            let sliver = Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(0.001),
                angle: 1e-300,
                along,
            });
            let err = run(&body, &[chamfer(vec![e], &sliver)]).unwrap_err();
            assert_eq!(err.kind(), ErrorKind::Refused);
            let InsertError::Plan(PlanError::Trace {
                cause: TraceError::Size { edge, cause },
                ..
            }) = err
            else {
                panic!("obtuse {obtuse}, along {along:?}: {err:?}");
            };
            assert_eq!(edge, e);
            let SizeError::BelowResolution { size, zone } = cause else {
                panic!("obtuse {obtuse}, along {along:?}: {cause:?}");
            };
            // the second setback, not the distance asked: positive, finite, a sliver
            assert!(size.mm() > 0.0 && size.mm() < 1e-302, "{size:?}");
            assert_eq!(zone, Document::default().resolution().zone());
            assert_eq!(cause.name(), "size_below_resolution");
            let good = Size::Chamfer(Chamfer::DistanceAngle {
                distance: mm(0.001),
                angle: PI / 8.0,
                along,
            });
            match run(&body, &[chamfer(vec![e], &good)]) {
                Ok(done) => sound(&done.done.body),
                Err(err) => panic!("obtuse {obtuse}, along {along:?}: {err:?}"),
            }
        }
    }
}

/// Distances, an equal chamfer and a chord width at the zone, all below eight zones, are
/// refused naming the edge and the setback, the given distance as it is (#21004).
#[test]
fn a_setback_at_the_zone_is_refused_below_resolution() {
    let body = block();
    let (e, top, _) = top_front(&body);
    let zone = Document::default().resolution().zone();
    for (size, setback) in [
        (Size::Chamfer(Chamfer::Equal(zone)), zone.mm()),
        (
            Size::Chamfer(Chamfer::Distances {
                first: mm(1.0),
                second: zone,
                along: top,
            }),
            zone.mm(),
        ),
        // equal setbacks `w / (2 sin 45°)` at the right-angled edge
        (Size::ChordWidth(zone), zone.mm() / 2.0_f64.sqrt()),
    ] {
        let cause = size_cause(run(&body, &[chamfer(vec![e], &size)]).unwrap_err());
        let SizeError::BelowResolution { size: got, zone: z } = cause else {
            panic!("{size:?}: {cause:?}");
        };
        assert!((got.mm() - setback).abs() <= 1e-15, "{size:?}: {got:?}");
        assert_eq!(z, zone);
    }
}

#[test]
fn a_corner_of_chords_mitres_at_a_turn_and_at_an_apex() {
    // two chords at a turn mitre (row BL15); three run on to their apex by default (row
    // BL22)
    let body = block();
    let corner =
        [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(&body, q));
    for (edges, kind) in [(corner.to_vec(), "apex"), (corner[..2].to_vec(), "mitre")] {
        for size in [
            Size::Radius(mm(1.0)),
            Size::Chamfer(Chamfer::Equal(mm(1.0))),
        ] {
            let asks = [chamfer(edges.clone(), &size)];
            let doc = Document::default();
            let plan = plan(
                &body,
                &asks,
                doc.resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let rows: Vec<_> = plan
                .corners()
                .iter()
                .filter_map(
                    |c| match classify(&body, &plan, &asks, c, &BlendOptions::default()) {
                        CornerRoute::Unsupported { row, .. } => Some(row),
                        _ => None,
                    },
                )
                .collect();
            assert!(rows.is_empty(), "{kind}: {rows:?}");
            assert!(run(&body, &asks).is_ok(), "{kind}");
        }
    }
}

#[test]
fn the_wedge_conversion_inverts_the_setbacks() {
    // the offsets give back the setbacks by the right triangles (module docs of `size`)
    let (e, f, g) = {
        let body = block();
        let (e, top, front) = top_front(&body);
        (e, top, front)
    };
    for wedge in [0.4, FRAC_PI_3, FRAC_PI_2, 2.0, 2.8] {
        for (a, b) in [(1.0, 1.2), (2.0, 1.5), (0.7, 0.8)] {
            let size = Size::Chamfer(Chamfer::Distances {
                first: mm(a),
                second: mm(b),
                along: g,
            });
            let Ok(at) = size.at_wedge(e, [f, g], wedge, Section::Chord) else {
                continue;
            };
            let [r1, r2] = at.offsets;
            let (s, c) = (fmath::sin(wedge), fmath::cos(wedge));
            // support 0 is `f`, so the setbacks come back swapped
            close((r2 + r1 * c) / s, b);
            close((r1 + r2 * c) / s, a);
            assert_eq!(at.setbacks, [b, a]);
        }
    }
}

/// A round bar of radius 5 about the z axis cut by a plane through (0, 0, 5) tilted 20°
/// about x: the rim is an ellipse along which the wedge between the plane and the bar runs
/// from 70° to 110°.
fn tilted_bar() -> (Brep, EdgeId, FaceId) {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(20f64.to_radians());
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, -s, c));
    let y = z.cross(x);
    let o = p(0.0, 0.0, 5.0) - x * 10.0 - y * 10.0 - z * 25.0;
    let slab = made::block(
        &Frame::new(o, z, x).unwrap(),
        [mm(20.0), mm(20.0), mm(25.0)],
        &doc,
    )
    .unwrap()
    .body;
    let bar = made::cylinder(
        &Frame::new(p(0.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap(),
        mm(5.0),
        mm(20.0),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&bar, &slab, BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body;
    // the rim on the tilted plane, above the bar's flat end
    let rim = body
        .edges()
        .find(|e| {
            let high = match e.shape() {
                EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).z > 2.0,
                EdgeShape::Collapsed => false,
            };
            let plane = e
                .fins()
                .any(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Plane(_)));
            high && plane
        })
        .unwrap()
        .id();
    let top = body
        .edge(rim)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(body.face(*f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    (body, rim, top)
}

/// Each foot's setback at `station`: its distance from where the supports' tangent planes
/// at the feet meet, in the plane of the feet's normals.
fn held_setbacks(blend: &Blend, st: &scx_surface::blend::Station) -> [f64; 2] {
    let [f1, f2] = st.feet();
    let [n1, n2] = [0, 1].map(|k| {
        let s = blend.supports()[k].surface();
        Vec3::from(s.normal(st.uv()[k], [Approach::Above; 2]).unwrap())
    });
    // X = F1 + a n1 + b n2 on both tangent planes
    let q = n1.dot(n2);
    let g = (f1 - f2).dot(n2);
    let b = -g / (1.0 - q * q);
    let x = f1 + n1 * (-b * q) + n2 * b;
    [(x - f1).length(), (x - f2).length()]
}

/// The feet of the chamfer `[plane, bar]` held at every station of the tilted bar's rim
/// (rulings D59, D70 = B), from the bar's plain values: at the rim's point `rim` in the plane
/// square to its tangent `along`, `plane` straight in over the tilted plane, and `bar` of arc
/// down the cylinder's section (64 Runge-Kutta steps of its unit tangent).
fn walked_feet(rim: Point3, along: Vec3, [plane, bar]: [f64; 2]) -> [Point3; 2] {
    let unit = |v: Vec3| v * (1.0 / v.length());
    let (s, c) = fmath::sin_cos(20f64.to_radians());
    let inward = unit(Vec3::new(0.0, -s, c).cross(along));
    let axis = Vec3::new(-rim.x, -rim.y, 0.0);
    let inward = if inward.dot(axis) > 0.0 {
        inward
    } else {
        -inward
    };
    let down = |q: Point3| {
        let t = unit(Vec3::new(q.x, q.y, 0.0).cross(along));
        if t.z < 0.0 { t } else { -t }
    };
    let h = bar / 64.0;
    let mut q = rim;
    for _ in 0..64 {
        let k1 = down(q);
        let k2 = down(q + k1 * (0.5 * h));
        let k3 = down(q + k2 * (0.5 * h));
        let k4 = down(q + k3 * h);
        q += (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0);
    }
    [rim + inward * plane, q]
}

/// The farthest a foot of `run`'s stations stands from the held chamfer's ([`walked_feet`]),
/// `asked` along the tilted plane and down the bar.
fn off_the_held_feet(run: &scx_blend::Run, top: FaceId, asked: [f64; 2]) -> f64 {
    let blend = run.blend();
    let k = usize::from(run.faces()[1] == top);
    let mut worst = 0.0_f64;
    for span in run.spans() {
        let t = span.t()[0];
        let st = blend
            .station_from(t, span.controls().map(|c| c[0]))
            .unwrap();
        let ahead = blend.spine().point(t + 1e-4) - blend.spine().point(t - 1e-4);
        let want = walked_feet(blend.spine().point(t), ahead, asked);
        worst = worst
            .max((st.feet()[k] - want[0]).length())
            .max((st.feet()[1 - k] - want[1]).length());
    }
    worst
}

/// An equal chamfer where the wedge varies stands its distance from the edge along both faces
/// at every station (row `PF1992`, rulings D59, D70 = B), so its offsets change with the
/// wedge. It kept the offsets of the rim's narrowest wedge before (rows `BL54a`, `BL54b`), and
/// its feet drew in where the wedge opens.
#[test]
fn an_equal_chamfer_holds_its_distance_along_both_faces_where_the_wedge_varies() {
    let (body, rim, top) = tilted_bar();
    let chain = Chain::new(&body, &[rim]).unwrap();
    let got = trace(
        &body,
        &chain,
        &Size::Chamfer(Chamfer::Equal(mm(1.0))),
        Section::Chord,
        mm(1e-4),
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap();
    let run = &got.runs()[0];
    assert!(run.exact().is_none());
    let size = run.blend().size();
    assert!(matches!(size, DefSize::Chords(_)), "{size:?}");
    let off = off_the_held_feet(run, top, [1.0, 1.0]);
    assert!(off < 1e-8, "{off}");
}

/// An unequal chamfer where the wedge varies holds each distance along its own face at every
/// station (row `PF1992`, rulings D59, D70 = B): no foot folds past the edge, as the offsets
/// of the rim's narrowest wedge would put the second at 110 degrees, so none has to be moved to
/// another wedge (row `BL54b`, which this replaces). Setbacks held off the feet's tangent
/// planes ([`DefSize::Setbacks`]) are still checked here on the same supports and spine.
#[test]
fn an_unequal_chamfer_holds_both_distances_where_the_wedge_varies() {
    let (body, rim, top) = tilted_bar();
    let want_along_top = [1.0, 0.6];
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(want_along_top[0]),
        second: mm(want_along_top[1]),
        along: top,
    });
    let traced = || {
        let chain = Chain::new(&body, &[rim]).unwrap();
        trace(
            &body,
            &chain,
            &size,
            Section::Chord,
            mm(1e-4),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap()
    };
    let got = traced();
    let run = &got.runs()[0];
    let blend = run.blend();
    assert!(run.exact().is_none());
    assert!(
        matches!(blend.size(), DefSize::Chords(_)),
        "{:?}",
        blend.size()
    );
    let k = usize::from(run.faces()[1] == top);
    let want = if k == 0 {
        want_along_top
    } else {
        [want_along_top[1], want_along_top[0]]
    };
    let off = off_the_held_feet(run, top, want_along_top);
    assert!(off < 1e-8, "{off}");
    // a second trace gives the same spans, bit for bit
    assert_eq!(traced().runs()[0].spans(), run.spans());
    // held setbacks on the same supports and spine hold the sizes at every station
    let held = Blend::new(
        blend.supports().clone(),
        blend.spine().clone(),
        DefSize::Setbacks(want.map(mm)),
        Section::Chord,
    )
    .unwrap();
    let mut worst = 0.0_f64;
    for span in run.spans() {
        let st = held
            .station_from(span.t()[0], span.controls().map(|c| c[0]))
            .unwrap();
        for (g, w) in held_setbacks(&held, &st).iter().zip(want) {
            worst = worst.max((g - w).abs());
        }
    }
    assert!(worst < 1e-9, "held setbacks off by {worst}");
    // the held net over the middle span is certified, its rows' ends on the held feet
    let mid = run.spans()[run.spans().len() / 2];
    let along = Extent1d::new(mid.t()[0], mid.t()[1]).unwrap();
    let net = held
        .to_nurbs(
            along,
            1e-6,
            NetFit::Exact,
            &mut Budget::new(10_000),
            &Stop::new(),
        )
        .unwrap();
    let bound = net.bound().unwrap();
    assert!(bound <= 1e-6, "{bound}");
    let st = held
        .station_from(mid.t()[0], mid.controls().map(|c| c[0]))
        .unwrap();
    for (v, foot) in [0.0, 1.0].into_iter().zip(st.feet()) {
        let [x, y, z] = net
            .net()
            .point([mid.t()[0], v], [Approach::Above; 2])
            .unwrap();
        let gap = (p(x, y, z) - foot).length();
        assert!(
            gap <= bound + st.bound() + 1e-9,
            "row end {v} is {gap} off its foot"
        );
    }
}

#[test]
fn between_planes_held_setbacks_are_the_offsets_chamfer() {
    // the wedge is the same all along: the trace keeps the offsets (and the closed form),
    // and held setbacks give the same feet to rounding
    let body = prism();
    let e = edge_at(&body, p(7.5, 2.5 * 3.0_f64.sqrt(), 10.0));
    let faces: Vec<FaceId> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(1.0),
        second: mm(1.5),
        along: faces[0],
    });
    let chain = Chain::new(&body, &[e]).unwrap();
    let got = trace(
        &body,
        &chain,
        &size,
        Section::Chord,
        mm(1e-4),
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap();
    let run = &got.runs()[0];
    let blend = run.blend();
    assert!(run.exact().is_some());
    assert!(matches!(blend.size(), DefSize::Offsets(_)));
    let k = usize::from(run.faces()[1] == faces[0]);
    let held = Blend::new(
        blend.supports().clone(),
        blend.spine().clone(),
        DefSize::Setbacks(if k == 0 {
            [mm(1.0), mm(1.5)]
        } else {
            [mm(1.5), mm(1.0)]
        }),
        Section::Chord,
    )
    .unwrap();
    for span in run.spans() {
        let seed = span.controls().map(|c| c[0]);
        let a = blend.station_from(span.t()[0], seed).unwrap();
        let b = held.station_from(span.t()[0], seed).unwrap();
        for (x, y) in a.feet().iter().zip(b.feet()) {
            assert!((*x - y).length() < 1e-12, "{x:?} {y:?}");
        }
    }
}

/// Row `PF2639`: a run's bound held at a spine parameter is over the spans that hold it
/// alone, both rails, so a loose span elsewhere on the run does not widen it; past every
/// span it is `None`. At a span's middle only that span holds `t`.
#[test]
fn a_runs_bound_held_at_t_is_the_spans_that_hold_it() {
    let (body, rim, _) = tilted_bar();
    let chain = Chain::new(&body, &[rim]).unwrap();
    let got = trace(
        &body,
        &chain,
        &Size::Chamfer(Chamfer::Equal(mm(1.0))),
        Section::Chord,
        mm(1e-4),
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap();
    let run = &got.runs()[0];
    assert!(!run.closed_form() && !run.spans().is_empty());
    for s in run.spans() {
        let [lo, hi] = s.t();
        let mid = 0.5 * (lo + hi);
        let alone = run
            .spans()
            .iter()
            .filter(|o| o.t()[0] <= mid && mid <= o.t()[1])
            .count();
        if alone == 1 {
            assert_eq!(run.bound_held(mid), Some(s.bound()[0].max(s.bound()[1])));
        }
        for t in [lo, mid, hi] {
            assert_eq!(run.bound_held(t), Some(run.bound_at(t)), "t {t}");
        }
    }
    let first = run
        .spans()
        .iter()
        .map(|s| s.t()[0])
        .fold(f64::INFINITY, f64::min);
    let last = run
        .spans()
        .iter()
        .map(|s| s.t()[1])
        .fold(f64::NEG_INFINITY, f64::max);
    assert_eq!(run.bound_held(first - 1.0), None);
    assert_eq!(run.bound_held(last + 1.0), None);
}
