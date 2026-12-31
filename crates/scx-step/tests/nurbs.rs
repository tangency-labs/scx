// Written for solidcorex. Apache-2.0.
//! B-spline curves and surfaces on read (SP5, research 74 §67). Bodies with freeform faces
//! (lofts, whose walls are B-spline surfaces and whose side edges are B-spline curves) are
//! written by the SP3 writer and read back. The truths: each B-spline curve and surface is
//! built equal to the written control net (degree, knots, points, weights); the volume is the
//! loft's closed form (the shifted squares' 800) or the original body's; every pcurve's image
//! on a B-spline face (the uv line of the wall's net, certified) lies within the zone of its
//! edge's curve, sampled independently of the certificate.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_curve::Curve;
use scx_make::loft::{Loft, LoftEnd, LoftRules, Section, loft};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_planar::Segment;
use scx_step::write::{Body, WriteOptions, Written, write_bodies};
use scx_step::{Built, Import, Note, ReadOptions, import};
use scx_surface::Surface;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The square of half-side `h` about `(cx, cy)`, counter-clockwise.
fn square(h: f64, cx: f64, cy: f64) -> Vec<Segment> {
    let p = [
        Point2::new(cx - h, cy - h),
        Point2::new(cx + h, cy - h),
        Point2::new(cx + h, cy + h),
        Point2::new(cx - h, cy + h),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn lofted(sections: &[Section], how: &Loft) -> Brep {
    loft(sections, how, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The square of side 10 at `z = 0` to the same square moved 6 in x at `z = 8`, square ends
/// of weights 1.2 and 0.6: every section is the square moved along the corner path, so the
/// volume is `100 (z(1) - z(0)) = 800` exactly (scx-make's `tests/loft.rs`). The two walls
/// across x are general cylinders over a Hermite path: B-spline surfaces no quadric fits.
fn shifted_squares() -> Brep {
    lofted(
        &[
            Section::new(level(0.0), square(5.0, 5.0, 5.0)),
            Section::new(level(8.0), square(5.0, 11.0, 5.0)),
        ],
        &Loft::new(LoftRules::as_saved()).with_ends(
            LoftEnd::Square {
                weight: 1.2,
                order: 1,
            },
            LoftEnd::Square {
                weight: 0.6,
                order: 1,
            },
        ),
    )
}

/// A square to a circle: four freeform walls, each between one side and one quarter.
fn square_to_circle() -> Brep {
    lofted(
        &[
            Section::new(level(0.0), square(5.0, 0.0, 0.0)),
            Section::new(
                level(10.0),
                vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)],
            ),
        ],
        &Loft::new(LoftRules::as_saved()),
    )
}

fn volume(b: &Brep) -> (f64, Point3) {
    run(|cx| {
        let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
        let m = mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop).unwrap();
        (m.volume, m.about + m.first / m.volume)
    })
}

fn write(body: &Brep) -> Written {
    run(|cx| {
        write_bodies(
            "part",
            &[Body::new("loft", body)],
            &WriteOptions::default().without_validation(),
            cx,
        )
    })
    .unwrap()
}

/// Writes `body`, reads it back and checks what every such round trip keeps: one body built,
/// no finding, no raise, nothing turned.
fn round_trip(body: &Brep) -> (Written, Import) {
    let w = write(body);
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let b = &imp.built[0];
    assert!(
        b.findings.list.is_empty() && b.findings.undecided.is_empty(),
        "{:?}",
        b.findings
    );
    assert!(
        imp.read.report.raised.is_empty(),
        "{:?}",
        imp.read.report.raised
    );
    let turned: Vec<_> = b
        .notes
        .iter()
        .filter(|n| {
            matches!(
                n,
                Note::TurnedFace { .. } | Note::TurnedEdge { .. } | Note::TurnedShell { .. }
            )
        })
        .collect();
    assert!(turned.is_empty(), "{turned:?}");
    (w, imp)
}

/// Each B-spline edge curve and face surface of `body` against the one built from its entity:
/// the same net, bit for bit (the writer's reals round-trip).
fn same_nets(body: &Brep, w: &Written, b: &Built) -> (usize, usize) {
    let edge_of: BTreeMap<u64, _> = b.edges.iter().copied().collect();
    let face_of: BTreeMap<u64, _> = b.faces.iter().copied().collect();
    let mut curves = 0;
    for &(e, entity) in &w.edges[0][0] {
        let EdgeShape::Curve { curve, .. } = body.edge(e).unwrap().shape() else {
            continue;
        };
        let Curve::Nurbs(want) = curve else { continue };
        let got = body_curve(&b.body, edge_of[&entity]);
        // A rational spline that is exactly a circle is read as its circle (the pin's
        // `circle_edge`, PF1123): every point of the written spline lies on it.
        if let Curve::Circle(c) = &got {
            let (f, r) = (c.frame(), c.radius().mm());
            let d = want.domain();
            for k in 0..=32 {
                let p = curve.point(d.min() + d.length() * f64::from(k) / 32.0);
                let w = p - f.origin();
                let h = w.dot(f.z().as_vec());
                let off = scx_num::fmath::hypot((w - f.z().as_vec() * h).length() - r, h);
                assert!(off <= 1e-9 * r, "#{entity}: {off} off its circle");
            }
            curves += 1;
            continue;
        }
        // A two-point degree-1 spline is read as the line it is (PF1802): both its points
        // on that line, at the spline's end parameters.
        if let Curve::Line(l) = &got {
            assert!(want.degree() == 1 && want.points().len() == 2, "#{entity}");
            let d = want.domain();
            for t in [d.min(), d.max()] {
                let off = (l.point(t) - curve.point(t)).length();
                assert!(
                    off <= 1e-12 * (1.0 + l.point(t).to_vec().length()),
                    "#{entity}: {off}"
                );
            }
            curves += 1;
            continue;
        }
        let Curve::Nurbs(got) = got else {
            panic!("edge #{entity}: {got:?}")
        };
        assert_eq!(got.knots(), want.knots(), "#{entity}");
        assert_eq!(got.points(), want.points(), "#{entity}");
        assert_eq!(got.weights(), want.weights(), "#{entity}");
        curves += 1;
    }
    let mut surfaces = 0;
    for &(f, entity) in &w.faces[0][0] {
        let Surface::Nurbs(want) = body.face(f).unwrap().surface() else {
            continue;
        };
        let got = b.body.face(face_of[&entity]).unwrap().surface();
        // A wall that is a plane is built as the plane (SP2b's recognition, noted).
        let Surface::Nurbs(got) = got else { continue };
        assert_eq!(got.as_ref(), want.as_ref(), "#{entity}");
        surfaces += 1;
    }
    (curves, surfaces)
}

fn body_curve(b: &Brep, e: scx_brep::EdgeId) -> Curve {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, .. } => curve.clone(),
        other => panic!("{other:?}"),
    }
}

/// The largest sampled distance of any pcurve's image on a B-spline face from its edge's
/// curve, and how many such uses there are.
fn worst_pcurve(b: &Brep) -> (f64, usize) {
    let mut worst: f64 = 0.0;
    let mut n = 0;
    for f in b.faces() {
        let s = f.surface();
        if !matches!(s, Surface::Nurbs(_)) {
            continue;
        }
        for u in f.uses() {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            n += 1;
            for k in 0..=64 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 64.0;
                let d = (s.point(pc.point(t)) - curve.point(t)).length();
                worst = worst.max(d);
            }
        }
    }
    (worst, n)
}

fn zone() -> f64 {
    Document::default().resolution().zone().mm()
}

#[test]
fn a_loft_of_shifted_squares_reads_back_with_its_closed_form_volume() {
    let body = shifted_squares();
    let (w, imp) = round_trip(&body);
    let b = &imp.built[0];
    assert_eq!(b.body.faces().len(), 6);
    let (v, c) = volume(&b.body);
    assert!((v - 800.0).abs() <= 1e-8 * 800.0, "{v}");
    let (_, c0) = volume(&body);
    assert!((c - c0).length() <= 1e-7, "{c:?} vs {c0:?}");
    let (curves, surfaces) = same_nets(&body, &w, b);
    assert!(curves >= 4, "{curves}");
    assert!(surfaces >= 2, "{surfaces}");
    // The walls' pcurves: the uv lines of their nets, certified within the zone (nothing
    // fitted), and sampled within it here.
    assert!(
        !b.notes.iter().any(|n| matches!(n, Note::Fitted { .. })),
        "{:?}",
        b.notes
    );
    let (worst, n) = worst_pcurve(&b.body);
    assert!(n >= 8, "{n}");
    assert!(worst <= zone(), "{worst} past {}", zone());
}

#[test]
fn a_square_to_circle_loft_round_trips_with_its_volume() {
    let body = square_to_circle();
    let (w, imp) = round_trip(&body);
    let b = &imp.built[0];
    let (v0, c0) = volume(&body);
    let (v, c) = volume(&b.body);
    assert!((v - v0).abs() <= 1e-8 * v0, "{v} vs {v0}");
    assert!((c - c0).length() <= 1e-7, "{c:?} vs {c0:?}");
    let (curves, surfaces) = same_nets(&body, &w, b);
    assert!(curves >= 4 && surfaces == 4, "{curves} {surfaces}");
    let (worst, n) = worst_pcurve(&b.body);
    assert!(n >= 16, "{n}");
    assert!(worst <= zone(), "{worst} past {}", zone());
}

/// A spheroid turned from a half ellipse: its wall is a procedural revolution, written as
/// the revolution's NURBS net (its gap within the resolution, its `uv` box past the net's
/// domain only by rounding). The file parses, its wall is a `B_SPLINE_SURFACE_WITH_KNOTS`,
/// and the net's points lie on the spheroid `x²/a² + y²/a² + z²/b² = 1`. It reads back as
/// the closed spheroid (PT29: the net's collapsed sides are the face's poles).
#[test]
fn a_turned_ellipse_writes_its_wall_as_its_net_and_reads_back() {
    let (a, b) = (3.0, 5.0);
    let doc = Document::default();
    let outer = vec![
        Segment::ellipse(
            Point2::new(0.0, 0.0),
            scx_num::vector2d::Vec2::new(0.0, b),
            a / b,
            [Point2::new(0.0, -b), Point2::new(0.0, b)],
            Sense::Forward,
        ),
        Segment::line(Point2::new(0.0, b), Point2::new(0.0, -b)),
    ];
    let region = scx_planar::Region::new(outer, vec![], doc.resolution()).unwrap();
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = scx_make::revolve(
        &region,
        &axis,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let Some(Surface::Procedural(p)) = body
        .faces()
        .map(|f| f.surface())
        .find(|s| matches!(s, Surface::Procedural(_)))
    else {
        panic!("the wall is procedural");
    };
    // PF1477: the wall's net is exact (a rational net, bound 0), within the resolution, so
    // the write lists no face's gap and owes nothing for it
    let (w, owed) = run(|cx| {
        let mark = cx.scratch.owed_mark();
        let w = write_bodies(
            "part",
            &[Body::new("loft", &body)],
            &WriteOptions::default().without_validation(),
            cx,
        )
        .unwrap();
        (w, cx.scratch.take_owed(mark))
    });
    assert!(owed.is_empty(), "{owed:?}");
    assert!(w.accuracies.is_empty(), "{:?}", w.accuracies);
    parse(&w.clone().into_parts().0.text).unwrap();
    assert!(
        w.clone()
            .into_parts()
            .0
            .text
            .contains("B_SPLINE_SURFACE_WITH_KNOTS"),
        "{}",
        w.clone().into_parts().0.text
    );
    let net = Surface::Nurbs(std::sync::Arc::new(p.net().clone()));
    let d = p.net().domain();
    for i in 0..=8 {
        for j in 0..=8 {
            let uv = Point2::new(
                d.min().x + (d.max().x - d.min().x) * f64::from(i) / 8.0,
                d.min().y + (d.max().y - d.min().y) * f64::from(j) / 8.0,
            );
            let q = net.point(uv);
            let r = (q.x * q.x + q.y * q.y) / (a * a) + q.z * q.z / (b * b);
            assert!((r - 1.0).abs() <= 1e-12, "{uv:?}: {r}");
        }
    }
    // Read back: the seam's two uses meet at the net's collapsed sides, each joined by a
    // collapsed edge along its side, and the solid keeps the spheroid's volume
    // `4/3 pi a^2 b` and its centre.
    let (_, imp) = round_trip(&body);
    let (v, c) = volume(&imp.built[0].body);
    let v0 = 4.0 / 3.0 * core::f64::consts::PI * a * a * b;
    assert!((v - v0).abs() <= 1e-8 * v0, "{v} vs {v0}");
    assert!((c - Point3::ORIGIN).length() <= 1e-7, "{c:?}");
}

/// Row PF1836: the whole build draws on one budget of the context's limit (the joins, the
/// recognition, the gaps and the fitter, the stitch and the check), not a fresh one a step.
/// The build notes its work on the context; a limit short of it refuses the build, typed, as
/// exhausted, and the work noted stays near the limit the build was given.
#[test]
fn one_budget_bounds_the_whole_build() {
    use scx_num::error::ErrorKind;
    let w = write(&square_to_circle());
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let r = scx_step::read(&ex, &ReadOptions::default().closing_gaps()).unwrap();
    let doc = Document::default();
    let mut whole = PlainCx::new();
    scx_step::build_closing_gaps(&ex, &r.bodies[0], &mut whole.cx(&doc)).unwrap();
    let spent = whole.charged();
    assert!(spent > 1000, "{spent}");
    // The check alone spends what its share leaves (undecided findings, not a refusal), so a
    // limit just short of the whole may still build; a quarter short runs out in the gaps.
    for limit in [spent * 3 / 4, spent / 2, spent / 10, 100] {
        let mut short = PlainCx::with_budget(limit);
        let e = scx_step::build_closing_gaps(&ex, &r.bodies[0], &mut short.cx(&doc))
            .map(|b| b.faces.len())
            .expect_err("a budget short of the build refuses it");
        assert_eq!(
            e.kind(),
            ErrorKind::Exhausted,
            "{limit}: {e} ({})",
            e.name()
        );
        // The charge that ran out is counted: at most one step's charge past the limit.
        assert!(
            short.charged() <= limit + limit / 4,
            "{limit}: {}",
            short.charged()
        );
    }
}

/// Row PF1836: a stop set while builds of freeform faces run ends the build under way
/// promptly (every long stretch polls it), as cancelled.
#[test]
#[allow(clippy::disallowed_types)] // the stop's lateness reads the wall clock; no result depends on it
fn a_stop_set_during_a_build_ends_it_promptly() {
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::time::{Duration, Instant};
    let w = write(&square_to_circle());
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let r = scx_step::read(&ex, &ReadOptions::default().closing_gaps()).unwrap();
    let doc = Document::default();
    let stop = Stop::new();
    let set_at = std::sync::Mutex::new(None::<Instant>);
    let done = AtomicBool::new(false);
    std::thread::scope(|s| {
        s.spawn(|| {
            std::thread::sleep(Duration::from_millis(30));
            *set_at.lock().unwrap() = Some(Instant::now());
            stop.set();
        });
        let mut ended = None;
        while ended.is_none() {
            let mut own = PlainCx::new();
            let made =
                scx_step::build_closing_gaps(&ex, &r.bodies[0], &mut own.cx_stopping(&doc, &stop));
            if stop.is_set() {
                assert!(
                    made.as_ref()
                        .is_err_and(|e| matches!(e, scx_step::BuildError::Cancelled))
                        || made.is_ok(),
                    "{:?}",
                    made.map(|b| b.faces.len())
                );
                ended = Some(Instant::now());
            }
        }
        done.store(true, Ordering::Relaxed);
        let set = set_at.lock().unwrap().expect("the stop was set");
        let late = ended.unwrap().saturating_duration_since(set);
        assert!(late < Duration::from_secs(1), "{late:?}");
    });
}

/// PF2813: an open Duffy triangle's sheet (a net quadratic across, linear along, its side
/// `u = 0` collapsed to the apex) read from STEP, which writes no pole edge: the loop of
/// three edges would jump along the collapsed side, which `finish` refuses, so the writer
/// names the joint `PoleNeedsEdge` and the reader inserts the pole's collapsed edge there.
/// The sheet builds with one collapsed edge, and every loop closes in uv.
#[test]
fn an_open_nets_pole_read_without_its_edge_gets_one() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let (apex, b, c) = ([-1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 2.0, 0.0]);
    let mid = |p: [f64; 3]| [-0.5, p[1], 0.3];
    let pts = vec![apex, apex, mid(b), mid(c), b, c];
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap();
    let on = Surface::Nurbs(std::sync::Arc::new(n.clone()));
    let loops = scx_brep::iso_face::box_loops(&n.domain()).unwrap();
    let (sheet, _) = scx_brep::iso_face::iso_sheet(
        &on,
        &n,
        loops,
        true,
        &mut scx_num::budget::Budget::unlimited(),
        Document::default(),
    )
    .unwrap();
    let w = write(&sheet);
    let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let body = &imp.built[0].body;
    let poles = body
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .count();
    assert_eq!(poles, 1);
    for face in body.faces() {
        assert_eq!(face.uses().count(), 4);
    }
}
