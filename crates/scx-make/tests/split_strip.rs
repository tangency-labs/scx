// Written for solidcorex. Apache-2.0.
//! `face` on a procedural surface with an exact NURBS image (PF2612): the strips a sketch
//! curve sweeps to as a split tool (`scx_boolean::curve_sweep::sweep`) written as sheets, as
//! the pin's Split Face writes each swept piece as its rational Bezier patch
//! (`kernel-solidcore` `splitface::extruded`), and the top of a block split along a spline
//! through five points. Judged against truth:
//!
//! - an extrusion strip's sheet carries its exact image: its corners are the curve's ends
//!   moved along the sweep by the box's heights, bit for bit at the knots;
//! - the split leaves the volume (`40 x 30 x 20`), adds one face, cuts the two sides the
//!   spline crosses and makes one edge per span across the top, every point of each on the
//!   spline at the top's height;
//! - every sheet and the split block pass the Full check (a sheet, a solid);
//! - a box past the domain is a typed refusal.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::sync::Arc;

use scx_boolean::curve_sweep::{Foot, Piece, Sample, Swept, sweep, sweep_direction};
use scx_boolean::{BooleanError, BooleanRefusal, SplitRefusal, Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve};
use scx_make::{Bound, Made, MakeError, Refusal, block, face};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Surface};

/// The default document's resolution, which every sweep here is written for.
const RES: Resolution = Resolution::DEFAULT;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The five points SolidCraft's split-face test draws its spline through, on `z = 0`.
const THROUGH: [[f64; 2]; 5] = [
    [-5.0, 10.0],
    [10.0, 20.0],
    [20.0, 8.0],
    [30.0, 22.0],
    [45.0, 15.0],
];

/// A cubic Bezier from `a` to `b` with end tangents `ta`, `tb` (Hermite form).
fn bezier(a: [f64; 2], b: [f64; 2], ta: [f64; 2], tb: [f64; 2]) -> Piece {
    let p = |x: f64, y: f64| [x, y, 0.0];
    let points = vec![
        p(a[0], a[1]),
        p(a[0] + ta[0] / 3.0, a[1] + ta[1] / 3.0),
        p(b[0] - tb[0] / 3.0, b[1] - tb[1] / 3.0),
        p(b[0], b[1]),
    ];
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
        span: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

/// A C1 chain of cubic Beziers through [`THROUGH`], one per span (Catmull-Rom tangents, the
/// ends' by one-sided differences): four pieces.
fn spline() -> Vec<Piece> {
    let n = THROUGH.len();
    let tangent = |i: usize| {
        let (a, b) = (THROUGH[i.saturating_sub(1)], THROUGH[(i + 1).min(n - 1)]);
        let k = if i == 0 || i + 1 == n { 1.0 } else { 0.5 };
        [(b[0] - a[0]) * k, (b[1] - a[1]) * k]
    };
    (0..n - 1)
        .map(|i| bezier(THROUGH[i], THROUGH[i + 1], tangent(i), tangent(i + 1)))
        .collect()
}

/// The block `[0, 40] x [0, 30] x [0, 20]`.
fn the_block(cx: &mut Cx<'_>) -> Made<scx_make::BlockFaces> {
    let mm = Length::from_mm;
    block(&Frame::WORLD, [mm(40.0), mm(30.0), mm(20.0)], cx).unwrap()
}

/// The block's box padded on every side by its diagonal plus one, as the pin's Split Face
/// pads it (`splitface::reach_of`), so every strip passes the block across the sweep.
fn reach() -> Extent3d {
    let pad = (40.0f64 * 40.0 + 30.0 * 30.0 + 20.0 * 20.0).sqrt() + 1.0;
    Extent3d::from_bounds(-pad, -pad, -pad, 40.0 + pad, 30.0 + pad, 20.0 + pad).unwrap()
}

/// A strip's sheet: its own ranges, an unbounded one (a plane's run along the sweep) closed
/// past the block's heights.
fn strip_sheet(s: &Swept, cx: &mut Cx<'_>) -> Result<Made<FaceId>, MakeError> {
    let past = Extent1d::new(-80.0, 80.0).unwrap();
    let (u, v) = (s.u.unwrap_or(past), s.v.unwrap_or(past));
    let b = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
    face(&s.surface, &Bound::Box(b), cx)
}

#[test]
fn an_extrusion_strip_is_a_sheet_on_its_exact_image() {
    let pieces = spline();
    let strips = sweep(&pieces, UnitVec3::Z, &reach(), RES).unwrap();
    assert_eq!(strips.len(), 6, "a line, four extrusions, a line");
    with_cx(|cx| {
        for (k, s) in strips.iter().enumerate().skip(1).take(4) {
            assert!(matches!(s.surface, Surface::Procedural(_)), "{k}");
            let made = strip_sheet(s, cx).unwrap();
            let f = made.body.face(made.faces).unwrap();
            assert!(
                matches!(f.surface(), Surface::Nurbs(_)),
                "the face carries the image"
            );
            // The corners: each end of the piece moved along -z by the strip's heights.
            let (u, v) = (s.u.unwrap(), s.v.unwrap());
            let curve = &pieces[k - 1].curve;
            let mut want = Vec::new();
            for t in [u.min(), u.max()] {
                for h in [v.min(), v.max()] {
                    let c = curve.point(t);
                    want.push(Point3::new(c.x, c.y, c.z - h));
                }
            }
            for p in made.body.vertices().map(scx_brep::Vertex::point) {
                assert!(
                    want.iter().any(|w| w.distance(p) <= 1e-12),
                    "{k}: corner {p:?} is not an end of the strip"
                );
            }
            assert_eq!(made.body.vertices().len(), 4, "{k}");
            assert_eq!(made.body.edges().len(), 4, "{k}");
            let found = scx_check::check(&made.body, cx, Scope::Full).unwrap();
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{k}: {found:?}"
            );
            assert_eq!(found.class, Class::Sheet);
        }
    });
}

#[test]
fn a_box_past_an_extrusions_domain_is_refused() {
    let strips = sweep(&spline(), UnitVec3::Z, &reach(), RES).unwrap();
    let s = &strips[1];
    let (u, v) = (s.u.unwrap(), s.v.unwrap());
    let b = Extent2d::from_bounds(u.min(), v.min(), u.max() + 0.5, v.max()).unwrap();
    let e = with_cx(|cx| face(&s.surface, &Bound::Box(b), cx))
        .map(|_| ())
        .unwrap_err();
    assert!(
        matches!(e, MakeError::Refused(Refusal::UvBox { .. })),
        "{e:?}"
    );
}

#[test]
fn a_block_top_splits_along_a_spline_through_five_points() {
    let pieces = spline();
    with_cx(|cx| {
        let made = the_block(cx);
        let strips = sweep(&pieces, UnitVec3::Z, &reach(), RES).unwrap();
        let sheets: Vec<Made<FaceId>> =
            strips.iter().map(|s| strip_sheet(s, cx).unwrap()).collect();
        let tools: Vec<Tool<'_>> = sheets
            .iter()
            .map(|m| Tool::Sheet {
                sheet: &m.body,
                facing: m.faces,
            })
            .collect();
        let before: Vec<_> = made.body.edges().map(scx_brep::Edge::id).collect();
        let done = split_faces(&made.body, &[made.faces.top], &tools, cx).unwrap();
        let body = &done.body;
        assert_eq!(
            body.faces().len(),
            7,
            "one spline makes two pieces of the top"
        );
        let v = vol(body);
        assert!((v - 24000.0).abs() <= 1e-9 * 24000.0, "{v}");
        // The block's 12 edges, the two sides the spline crosses cut in two, and one edge
        // for each of the spline's 4 spans across the top.
        assert_eq!(body.edges().len(), 18);
        // Every new edge that is not a piece of a block edge lies on the spline at z = 20.
        // A cut is a traced section of the strip and the top, recorded within the zone.
        let zone = Document::default().resolution().zone().mm();
        let mut across = 0;
        for e in body.edges().filter(|e| !before.contains(&e.id())) {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a collapsed cut")
            };
            if matches!(curve, Curve::Line(_)) {
                continue; // a piece of a block edge the cut parts
            }
            across += 1;
            for i in 0..=8 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                let p = curve.point(t);
                assert!((p.z - 20.0).abs() <= 1e-9, "{p:?}");
                let off = pieces
                    .iter()
                    .map(|q| off_piece(&q.curve, Point2::new(p.x, p.y)))
                    .fold(f64::INFINITY, f64::min);
                assert!(off <= zone, "{p:?} is {off} off the spline");
            }
        }
        assert_eq!(across, 4, "one cut edge per span");
        let found = scx_check::check(body, cx, Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
        assert_eq!(found.class, Class::Solid);
    });
}

/// How far `p` is from the planar piece `c` (the nearest of 65 samples, refined by golden
/// section).
fn off_piece(c: &Curve, p: Point2) -> f64 {
    let d = |t: f64| {
        let q = c.point(t);
        Point2::new(q.x, q.y).distance(p)
    };
    let mut best = (0..=64)
        .map(|i| f64::from(i) / 64.0)
        .min_by(|a, b| d(*a).total_cmp(&d(*b)))
        .unwrap();
    // golden-section refinement on the bracket round the best sample
    let (mut lo, mut hi) = ((best - 1.0 / 64.0).max(0.0), (best + 1.0 / 64.0).min(1.0));
    for _ in 0..200 {
        let (a, b) = (lo + (hi - lo) * 0.382, lo + (hi - lo) * 0.618);
        if d(a) < d(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    best = 0.5 * (lo + hi);
    d(best)
}

/// SolidCraft's curved sheet (`split_face_tests::sheet`, PF2694): the cylinder of radius 29
/// about the z axis through `(20, -21)`, from `(0, 0)` to `(40, 0)` across and `z` in
/// `[0, 30]`; its front outward. The angles of its sides about the axis.
fn curved_sheet(cx: &mut Cx<'_>) -> (Made<FaceId>, [f64; 2]) {
    let frame = Frame::new(Point3::new(20.0, -21.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let cyl = Cylinder::new(frame, Length::from_mm(29.0), Sense::Forward).unwrap();
    let (a0, a1) = (
        scx_num::fmath::atan2(21.0, 20.0),
        scx_num::fmath::atan2(21.0, -20.0),
    );
    let u = |t: f64| cyl.from_step(Point2::new(t, 0.0)).x;
    let b = Extent2d::from_bounds(u(a0), 0.0, u(a1), 30.0).unwrap();
    let made = face(&Surface::Cylinder(cyl), &Bound::Box(b), cx).unwrap();
    (made, [a0, a1])
}

/// The sheet's faces' areas, ascending.
fn face_areas(b: &Brep) -> Vec<f64> {
    let mut a: Vec<f64> = b
        .faces()
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .collect();
    a.sort_by(f64::total_cmp);
    a
}

/// SolidCraft's `split_face_by_a_3d_arc_halves_a_curved_sheet` (PF2694): the sheet's own
/// section at `z = 15`, an arc through `(0, 0)`, `(20, 8)` and `(40, 0)`, swept along the
/// sheet's mean normal there, which lies in the arc's plane. Its sweep is that plane's strip
/// across the arc's run, so it halves the sheet: two faces of half its area each (the
/// sheet's symmetry about `z = 15`), cut where the plane `z = 15` itself cuts it.
#[test]
fn a_curved_sheet_split_by_its_own_section_arc_is_halved() {
    with_cx(|cx| {
        let (made, [a0, a1]) = curved_sheet(cx);
        let whole = 29.0 * (a1 - a0) * 30.0;
        let frame = Frame::new(Point3::new(20.0, -21.0, 15.0), Vec3::Z, Vec3::X).unwrap();
        let arc = Piece {
            curve: Curve::Circle(
                Circle::new(frame, Length::from_mm(29.0), Sense::Forward).unwrap(),
            ),
            span: Extent1d::new(a0, a1).unwrap(),
        };
        // The sheet's normal at samples along the arc: their mean is the sweep.
        let samples: Vec<Sample> = (0..=8)
            .map(|i| {
                let t = a0 + (a1 - a0) * f64::from(i) / 8.0;
                let at = arc.curve.point(t);
                let normal = Vec3::new(at.x - 20.0, at.y + 21.0, 0.0);
                Sample {
                    at,
                    feet: vec![Foot { at, normal }],
                }
            })
            .collect();
        let dir = sweep_direction(&samples, None).unwrap();
        assert!(
            dir.as_vec().z.abs() < 1e-15,
            "the sweep lies in the arc's plane"
        );
        let pad = 100.0;
        let reach =
            Extent3d::from_bounds(-pad, -pad, -pad, 40.0 + pad, 8.0 + pad, 30.0 + pad).unwrap();
        let strips = sweep(std::slice::from_ref(&arc), dir, &reach, RES).unwrap();
        let sheets: Vec<Made<FaceId>> =
            strips.iter().map(|s| strip_sheet(s, cx).unwrap()).collect();
        let tools: Vec<Tool<'_>> = sheets
            .iter()
            .map(|m| Tool::Sheet {
                sheet: &m.body,
                facing: m.faces,
            })
            .collect();
        let done = split_faces(&made.body, &[made.faces], &tools, cx).unwrap();
        let halves = face_areas(&done.body);
        assert_eq!(halves.len(), 2, "{halves:?}");
        for h in &halves {
            assert!(
                (h - whole / 2.0).abs() <= 1e-9 * whole,
                "{halves:?} of {whole}"
            );
        }
        // The plane z = 15 itself cuts the sheet the same way.
        let plane = Surface::Plane(Plane::new(frame));
        let by_plane =
            split_faces(&made.body, &[made.faces], &[Tool::Surface(&plane)], cx).unwrap();
        let want = face_areas(&by_plane.body);
        for (h, w) in halves.iter().zip(&want) {
            assert!((h - w).abs() <= 1e-9 * whole, "{halves:?} vs {want:?}");
        }
        let found = scx_check::check(&done.body, cx, Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
        assert_eq!(found.class, Class::Sheet);
    });
}

// ---------------------------------------------------------------------------------------
// Folded strips stacked in one plane (PF2809, from as-review-1's probes of PF2694).
//
// A curve lying in a plane that holds the sweep folds wherever its tangent runs along the
// sweep, so its strips all lie in that plane and overlap where the fold doubles back: the
// flat sheet `z = 20` over `[0, 40] x [0, 30]` is cut by a stack of coplanar strips along
// `y = 15`. Truth: where the strips' union crosses the sheet, it is halved, `600` and `600`;
// where the union ends inside it, the cut is a slit and nothing is cut off (`ToolStopsShort`).

/// The flat sheet `z = 20` over `[0, 40] x [0, 30]`.
fn flat_sheet(cx: &mut Cx<'_>) -> Made<FaceId> {
    let frame = Frame::new(Point3::new(0.0, 0.0, 20.0), Vec3::Z, Vec3::X).unwrap();
    let b = Extent2d::from_bounds(0.0, 0.0, 40.0, 30.0).unwrap();
    face(&Surface::Plane(Plane::new(frame)), &Bound::Box(b), cx).unwrap()
}

/// An arc in the plane `y = 15` about `(c, 15, 20)`: `c + r cos t` in x, `20 - r sin t` in z.
fn flat_arc(c: f64, r: f64, t0: f64, t1: f64) -> Piece {
    let frame = Frame::new(Point3::new(c, 15.0, 20.0), Vec3::Y, Vec3::X).unwrap();
    Piece {
        curve: Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        span: Extent1d::new(t0, t1).unwrap(),
    }
}

/// An ellipse arc in the plane `y = 15` about `(c, 15, 20)`, semi-axes `a` along x, `b` along z.
fn flat_ellipse(c: f64, a: f64, b: f64, t0: f64, t1: f64) -> Piece {
    let frame = Frame::new(Point3::new(c, 15.0, 20.0), Vec3::Y, Vec3::X).unwrap();
    let mm = Length::from_mm;
    Piece {
        curve: Curve::Ellipse(
            scx_curve::Ellipse::new(frame, mm(a), mm(b), Sense::Forward).unwrap(),
        ),
        span: Extent1d::new(t0, t1).unwrap(),
    }
}

/// The line in the plane `y = 15` from `(a.x, 15, a.z)` to `(b.x, 15, b.z)`.
fn flat_line(a: [f64; 2], b: [f64; 2]) -> Piece {
    let (pa, pb) = (Point3::new(a[0], 15.0, a[1]), Point3::new(b[0], 15.0, b[1]));
    let l = (pb - pa).length();
    Piece {
        curve: Curve::Line(scx_curve::Line::new(pa, (pb - pa) * (1.0 / l)).unwrap()),
        span: Extent1d::new(0.0, l).unwrap(),
    }
}

/// The flat sheet split by the strips `pieces` sweep to along `dir`: the faces' areas
/// (ascending) of a Full-clean result, or the split's error. The strips' sheets must build.
fn split_flat(pieces: &[Piece], dir: UnitVec3) -> Result<Vec<f64>, BooleanError> {
    with_cx(|cx| {
        let made = flat_sheet(cx);
        let strips = sweep(pieces, dir, &reach(), RES).unwrap();
        let sheets: Vec<Made<FaceId>> =
            strips.iter().map(|s| strip_sheet(s, cx).unwrap()).collect();
        let tools: Vec<Tool<'_>> = sheets
            .iter()
            .map(|m| Tool::Sheet {
                sheet: &m.body,
                facing: m.faces,
            })
            .collect();
        let done = split_faces(&made.body, &[made.faces], &tools, cx)?;
        let found = scx_check::check(&done.body, cx, Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
        assert_eq!(found.class, Class::Sheet);
        Ok(face_areas(&done.body))
    })
}

/// The areas are the sheet halved along `y = 15`.
fn halved(areas: &[f64]) {
    assert_eq!(areas.len(), 2, "{areas:?}");
    assert!(
        areas.iter().all(|a| (a - 600.0).abs() <= 1e-9 * 1200.0),
        "{areas:?}"
    );
}

/// Whether the split was refused as stopping short.
fn stops_short(r: &Result<Vec<f64>, BooleanError>) -> bool {
    matches!(
        r,
        Err(BooleanError::Refused(BooleanRefusal::Split(
            SplitRefusal::ToolStopsShort { .. }
        )))
    )
}

/// as-review-1 P1: a quarter-and-more arc of radius 30 about `x = 20` folds at `x = 50`,
/// outside the sheet; its strips cross `y = 15` from side to side.
#[test]
fn an_arc_folding_outside_the_sheet_halves_it() {
    use core::f64::consts::PI;
    halved(&split_flat(&[flat_arc(20.0, 30.0, -PI / 2.0, PI / 4.0)], UnitVec3::Z).unwrap());
}

/// as-review-1 P10: two arcs joined end to end exactly at a fold (`x = 30`), the second
/// running on out past `x = 40`.
#[test]
fn arcs_joined_at_a_fold_halve_the_sheet() {
    use core::f64::consts::PI;
    let pieces = [
        flat_arc(20.0, 10.0, -PI / 2.0, 0.0),
        flat_arc(40.0, 10.0, PI, 1.5 * PI),
    ];
    halved(&split_flat(&pieces, UnitVec3::Z).unwrap());
}

/// Strips stacked three deep and more along one stretch (PF2809): every stretch they share
/// is one cut, however many strips lie on it. Each case's union crosses the sheet. On main
/// these were refused `ToolsOverlap` or failed `Defect(Trace)`.
#[test]
fn strips_stacked_along_one_stretch_halve_the_sheet() {
    use core::f64::consts::PI;
    let arc = flat_arc(20.0, 10.0, -PI / 2.0, PI);
    let fold = arc.curve.point(PI);
    let on = Piece {
        curve: Curve::Line(scx_curve::Line::new(fold, Vec3::new(1.0, 0.0, 1.0)).unwrap()),
        span: Extent1d::new(0.0, 5.0).unwrap(),
    };
    let cases: [(&str, Vec<Piece>, UnitVec3); 6] = [
        // Folds at x = 10 and 30, inside the sheet, the ends past both sides.
        (
            "two folds",
            vec![flat_arc(20.0, 10.0, -PI / 2.0, 1.5 * PI - 0.3)],
            UnitVec3::Z,
        ),
        (
            "flat ellipse",
            vec![flat_ellipse(20.0, 15.0, 0.01, -PI / 2.0, 1.5 * PI - 0.3)],
            UnitVec3::Z,
        ),
        (
            "tall ellipse",
            vec![flat_ellipse(20.0, 0.01, 15.0, -PI / 2.0, 1.5 * PI - 0.3)],
            UnitVec3::Z,
        ),
        (
            "tilted sweep",
            vec![flat_arc(20.0, 10.0, -PI / 2.0, 1.5 * PI - 0.3)],
            Vec3::new(0.0, 2e-15, 1.0).normalized().unwrap(),
        ),
        (
            "end past a fold",
            vec![flat_arc(20.0, 10.0, -PI / 2.0, PI + 1e-5)],
            UnitVec3::Z,
        ),
        ("arc to a fold, then a line", vec![arc, on], UnitVec3::Z),
    ];
    for (name, pieces, dir) in cases {
        let areas = split_flat(&pieces, dir).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        halved(&areas);
    }
}

/// Stacks whose union ends inside the sheet cut nothing off and are refused as stopping
/// short (PF2809): the five-line zigzag (`Defect(Trace)` on main, its strip `x` in `[10, 17]`
/// lying inside the one in `[10, 30]` from their shared end), an arc's two folds inside the
/// sheet with its ends short of the sides, and the same under an oblique sweep.
#[test]
fn stacks_ending_inside_the_sheet_stop_short() {
    use core::f64::consts::PI;
    let zigzag = [
        flat_line([15.0, 5.0], [20.0, 10.0]),
        flat_line([20.0, 10.0], [30.0, 20.0]),
        flat_line([30.0, 20.0], [10.0, 30.0]),
        flat_line([10.0, 30.0], [17.0, 32.0]),
        flat_line([17.0, 32.0], [25.0, 34.0]),
    ];
    let r = split_flat(&zigzag, UnitVec3::Z);
    assert!(stops_short(&r), "{r:?}");
    let r = split_flat(&[flat_arc(20.0, 10.0, -PI / 2.0, 0.9 * PI)], UnitVec3::Z);
    assert!(stops_short(&r), "{r:?}");
    // Swept along (0.6, 0, 0.8), the arc's union is x in [7.5, 32.5]: a slit.
    let d = Vec3::new(0.6, 0.0, 0.8).normalized().unwrap();
    let r = split_flat(&[flat_arc(20.0, 10.0, -PI / 2.0, 1.5 * PI - 0.3)], d);
    assert!(stops_short(&r), "{r:?}");
}

/// as-review-1's random flat arc and ellipse splits (400, fixed seed): none fails as a
/// defect (114 did on main), and each built one is Full-clean with the sheet halved, or
/// whole where the union misses it.
#[test]
fn random_flat_arc_splits_build_or_refuse_by_name() {
    use core::f64::consts::PI;
    let mut s: u64 = 0x1234_5678_9abc_def1;
    let mut f = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        #[allow(clippy::cast_precision_loss)]
        let x = (s >> 11) as f64 / (1u64 << 53) as f64;
        x
    };
    let mut built = 0;
    for case in 0..400 {
        let c = 40.0 * f();
        let r = 0.5 + 40.0 * f();
        let t0 = 2.0 * PI * f() - PI;
        let t1 = t0 + 0.05 + 2.2 * PI * f();
        let ang = 0.6 * PI * f() - 0.3 * PI;
        let d = Vec3::new(scx_num::fmath::sin(ang), 0.0, scx_num::fmath::cos(ang))
            .normalized()
            .unwrap();
        let piece = if f() < 0.4 {
            flat_ellipse(c, r, r * (0.05 + 2.0 * f()), t0, t1)
        } else {
            flat_arc(c, r, t0, t1)
        };
        match split_flat(&[piece], d) {
            Ok(areas) if areas.len() == 1 => assert!((areas[0] - 1200.0).abs() <= 1e-9, "{case}"),
            Ok(areas) => {
                halved(&areas);
                built += 1;
            }
            Err(BooleanError::Refused(_)) => {}
            Err(e) => panic!("case {case}: {e:?}"),
        }
    }
    assert!(built >= 250, "{built}");
}

/// SolidCraft's `a_spline_across_the_sheet_splits_it_in_two` (`crates/kernel-solidcore/src/
/// split_curves3d_tests.rs`, PF3018 batch B1), in [`curved_sheet`]'s placing (SolidCraft's
/// `(x, y, z)` is `(x + 20, z, y)` here): a quadratic Bezier from side to side of the sheet,
/// `(0, 0, 10)`, `(20, 16, 0)`, `(40, 0, 10)`, whose view along `y` is the parabola
/// `z = 5 + (x - 20)^2 / 80`, swept along `+y` onto the sheet. It splits the sheet in two;
/// the piece below the parabola has area `int (5 + s^2 / 80) 29 / sqrt(29^2 - s^2) ds` over
/// `s` in `[-20, 20]`, `= 29 (10 h + (29^2 h - 20 * 21) / 80)` with `h = asin(20 / 29)`
/// (about 300.448), the other the rest (1e-6).
#[test]
fn a_spline_across_the_sheet_splits_it_in_two() {
    with_cx(|cx| {
        let (made, [a0, a1]) = curved_sheet(cx);
        let whole = 29.0 * (a1 - a0) * 30.0;
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, 0.0, 10.0], [20.0, 16.0, 0.0], [40.0, 0.0, 10.0]];
        let piece = Piece {
            curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
            span: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let pad = 100.0;
        let reach =
            Extent3d::from_bounds(-pad, -pad, -pad, 40.0 + pad, 8.0 + pad, 30.0 + pad).unwrap();
        let strips = sweep(std::slice::from_ref(&piece), UnitVec3::Y, &reach, RES).unwrap();
        let sheets: Vec<Made<FaceId>> =
            strips.iter().map(|s| strip_sheet(s, cx).unwrap()).collect();
        let tools: Vec<Tool<'_>> = sheets
            .iter()
            .map(|m| Tool::Sheet {
                sheet: &m.body,
                facing: m.faces,
            })
            .collect();
        let done = split_faces(&made.body, &[made.faces], &tools, cx).unwrap();
        let a = face_areas(&done.body);
        assert_eq!(a.len(), 2, "{a:?}");
        let h = scx_num::fmath::asin(20.0 / 29.0);
        let near = 29.0 * (10.0 * h + (29.0 * 29.0 * h - 20.0 * 21.0) / 80.0);
        assert!((near - 300.448).abs() < 1e-3, "{near}");
        assert!((a[0] - near).abs() < 1e-6 * near, "{a:?} against {near}");
        let rest = whole - near;
        assert!((a[1] - rest).abs() < 1e-6 * rest, "{a:?} against {rest}");
        let found = scx_check::check(&done.body, cx, Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
    });
}

/// PF2810 (from as-review-1's probes of PF2694): an arc of radius 10 about `x = 20` run a
/// hair `eps` past its fold at `x = 10`. The part past the fold runs `10 (1 - cos eps)`
/// across the sweep, under the zone for every `eps` here, inside the band of the part before
/// the fold: it is left out, and the sheet is halved as by the arc stopped at the fold. On
/// main its strip reached `face` as a sheet with sides shorter than the resolution and failed
/// `Defect(Finish(EdgeTooShort))`.
#[test]
fn an_arc_a_hair_past_a_fold_halves_the_sheet() {
    use core::f64::consts::PI;
    for eps in [1.5e-5, 3.2e-5, 1e-4, 3e-4, 1e-3, 1.4e-3] {
        let areas = split_flat(&[flat_arc(20.0, 10.0, -PI / 2.0, PI + eps)], UnitVec3::Z)
            .unwrap_or_else(|e| panic!("eps {eps}: {e:?}"));
        halved(&areas);
    }
}

/// A face's box with a side shorter than the resolution's zone is refused by name
/// (PF2810), on a plane and on a cylinder; one the zone long is made (PF10945).
#[test]
fn a_box_thinner_than_the_resolution_is_refused() {
    let zone = Document::default().resolution().zone().mm();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let cyl = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap(),
    );
    with_cx(|cx| {
        // a cylinder's `u` runs 0.9003 of its arc there, so its box is 1.08e-5 wide on the wall
        for (s, stays) in [(&plane, zone), (&cyl, 1.2 * zone)] {
            for (du, dv) in [(0.5 * zone, 10.0), (10.0, 0.5 * zone), (0.99 * zone, 10.0)] {
                let b = Extent2d::from_bounds(0.0, 0.0, du, dv).unwrap();
                let e = face(s, &Bound::Box(b), cx).map(|_| ()).unwrap_err();
                assert!(
                    matches!(e, MakeError::Refused(Refusal::SideTooShort { .. })),
                    "{du} x {dv}: {e:?}"
                );
            }
            let b = Extent2d::from_bounds(0.0, 0.0, stays, 10.0).unwrap();
            let made = face(s, &Bound::Box(b), cx).unwrap();
            let found = scx_check::check(&made.body, cx, Scope::Full).unwrap();
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{found:?}"
            );
        }
    });
}

/// The cubic NURBS in the plane `y = 15` on the control points `(x, z)` given.
fn flat_cubic(xz: [[f64; 2]; 4]) -> Piece {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = xz.iter().map(|[x, z]| [*x, 15.0, *z]).collect();
    Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
        span: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

/// A spline in a plane that holds the sweep (PF2792): the cubic `(-5, 10)`, `(70, 25)`,
/// `(-30, 30)`, `(45, 35)` in `y = 15` folds twice inside the sheet (at `x` about 24.7 and
/// 15.3) and its ends lie past both sides, so its three stacked strips halve the sheet. On
/// main its extrusion was folded there.
#[test]
fn a_flat_spline_folding_inside_the_sheet_halves_it() {
    let s = flat_cubic([[-5.0, 10.0], [70.0, 25.0], [-30.0, 30.0], [45.0, 35.0]]);
    let strips = sweep(std::slice::from_ref(&s), UnitVec3::Z, &reach(), RES).unwrap();
    assert!(
        strips
            .iter()
            .all(|w| matches!(w.surface, Surface::Plane(_))),
        "{strips:?}"
    );
    halved(&split_flat(&[s], UnitVec3::Z).unwrap());
}

/// Random flat cubic splits (300, fixed seed) in `y = 15`, swept at up to 54 degrees off z
/// within that plane: each builds Full-clean with the sheet halved, or whole where the union
/// misses it, or is refused by name; none fails as a defect.
#[test]
fn random_flat_spline_splits_build_or_refuse_by_name() {
    let mut s: u64 = 0x0fed_cba9_8765_4321;
    let mut f = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        #[allow(clippy::cast_precision_loss)]
        let x = (s >> 11) as f64 / (1u64 << 53) as f64;
        x
    };
    let mut built = 0;
    for case in 0..300 {
        let mut xz = [[0.0; 2]; 4];
        for q in &mut xz {
            *q = [80.0 * f() - 20.0, 40.0 * f()];
        }
        let ang = 0.6 * core::f64::consts::PI * f() - 0.3 * core::f64::consts::PI;
        let d = Vec3::new(scx_num::fmath::sin(ang), 0.0, scx_num::fmath::cos(ang))
            .normalized()
            .unwrap();
        let piece = flat_cubic(xz);
        if sweep(std::slice::from_ref(&piece), d, &reach(), RES).is_err() {
            continue;
        }
        match split_flat(&[piece], d) {
            Ok(areas) if areas.len() == 1 => assert!((areas[0] - 1200.0).abs() <= 1e-9, "{case}"),
            Ok(areas) => {
                halved(&areas);
                built += 1;
            }
            Err(BooleanError::Refused(_)) => {}
            Err(e) => panic!("case {case} {xz:?} {ang}: {e:?}"),
        }
    }
    assert!(built >= 100, "{built}");
}
