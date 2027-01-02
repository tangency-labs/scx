// Written for solidcorex. Apache-2.0.
//! SolidCraft's crowned loop sheets (`crown_loop_sheet`, solidcore #34060, #37444; rows PF7307,
//! PF7806): a flat sheet raised to a dome over its own loop, on its own edges.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_make::Bound;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_repair::{Continuity, Fill, PatchCause, RepairCause, RepairError, crown_sheet};
use scx_surface::{Plane, Surface};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (d, settings, mut scratch, stop) = (
        Document::default(),
        Settings::new(),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

/// The flat sheet inside `outline`, on the plane z = 0 facing `up` (+1 or -1).
fn flat(outline: Vec<Segment>, up: f64) -> Brep {
    let d = Document::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, up),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(outline, Vec::new(), d.resolution()).unwrap();
    let plane = Surface::Plane(Plane::new(frame));
    scx_make::face(&plane, &Bound::Region(region), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

fn polygon(corners: &[[f64; 2]]) -> Vec<Segment> {
    let p = |k: usize| Point2::new(corners[k % corners.len()][0], corners[k % corners.len()][1]);
    (0..corners.len())
        .map(|k| Segment::line(p(k), p(k + 1)))
        .collect()
}

/// `sheet` with its face and edges on their NURBS forms.
fn on_nurbs(sheet: &Brep) -> Brep {
    let d = Document::default();
    let faces = scx_bodyq::nurbs_twin(sheet, &[]).unwrap().body;
    let mut t = faces.edit();
    for e in faces.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape()
            && !matches!(curve, Curve::Nurbs(_))
        {
            let n = curve.nurbs_over(*interval).unwrap();
            let interval = n.domain();
            t.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(n)),
                interval,
            };
        }
    }
    for f in faces.faces() {
        let (mut b, stop) = (Budget::unlimited(), Stop::new());
        t.write_pcurves_fitting(f.id(), &d, Proofs::Prove, &mut b, &stop)
            .unwrap();
    }
    t.finish(&d).map_err(|u| u.cause).unwrap().0
}

/// The z of the face's normal at the middle of its first edge, a little inside it would be the
/// same way: along the loop the dome keeps the plane.
fn faces_up(b: &Brep) -> f64 {
    let f = b.faces().next().unwrap();
    let u = f.uses().next().unwrap();
    let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
        panic!("a pole")
    };
    let uv = curve.point(interval.mid());
    let jet = f.surface().jet::<1>(uv, [Approach::Above; 2]);
    let n = jet.get(1, 0).unwrap().cross(jet.get(0, 1).unwrap());
    n.z / n.length()
}

/// `flat` crowned: one face on the flat sheet's own edges and curves, the check clean, facing
/// the way it did.
fn crowned(flat: &Brep, crown: f64, contact: Continuity) -> Brep {
    let made = with_cx(|cx| crown_sheet(flat, crown, contact, cx)).unwrap();
    assert_eq!(made.holes.len(), 1);
    assert_eq!(made.holes[0].fill, Fill::Dome);
    let b = made.done.body;
    assert_eq!(b.faces().len(), 1);
    let ids = |b: &Brep| b.edges().map(scx_brep::Edge::id).collect::<Vec<EdgeId>>();
    assert_eq!(ids(&b), ids(flat));
    for (e, was) in b.edges().zip(flat.edges()) {
        assert_eq!(e.shape(), was.shape());
    }
    let class = with_cx(|cx| scx_check::check(&b, cx, Scope::Import))
        .unwrap()
        .class;
    assert_eq!(class, scx_check::Class::Sheet);
    assert!(faces_up(&b) * faces_up(flat) > 0.999, "turned over");
    b
}

/// The surface's points over a 41 by 41 grid of its domain.
fn grid(b: &Brep) -> Vec<Point3> {
    let f = b.faces().next().unwrap();
    let Surface::Nurbs(n) = f.surface() else {
        panic!("no net")
    };
    let [u, v] = [
        scx_nurbs_surface::ParamAxis::U,
        scx_nurbs_surface::ParamAxis::V,
    ]
    .map(|a| n.knot_vector(a).domain());
    let at = |x: scx_num::extent1d::Extent1d, i: i32| {
        (x.min() + (x.max() - x.min()) * f64::from(i) / 40.0).clamp(x.min(), x.max())
    };
    (0..=40)
        .flat_map(|i| (0..=40).map(move |j| (i, j)))
        .map(|(i, j)| f.surface().point(Point2::new(at(u, i), at(v, j))))
        .collect()
}

/// Four quarter arcs of radius 50: the dome is `H (1 - r^2 / 50^2)^(k + 1)`,
/// `H = 0.12 x 1.02 x 100 sqrt 2`, as arcs and as NURBS edges, facing up and down. A sheet facing
/// down rises the same way: up is the plane's normal's largest component, not the face's.
#[test]
fn a_crowned_circle_of_arcs_is_a_surface_of_revolution() {
    let p = |a: f64| {
        let (s, c) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
        Point2::new(50.0 * c, 50.0 * s)
    };
    let arcs: Vec<Segment> = (0..4)
        .map(|k| {
            let from = f64::from(k) * FRAC_PI_2;
            Segment::arc(
                Point2::new(0.0, 0.0),
                p(from),
                p(from + FRAC_PI_2),
                scx_num::frame::Sense::Forward,
            )
        })
        .collect();
    let h = 0.12 * 1.02 * 100.0 * 2.0f64.sqrt();
    for up in [1.0, -1.0] {
        let own = flat(arcs.clone(), up);
        for sheet in [on_nurbs(&own), own] {
            for (contact, close) in [
                (Continuity::G0, 1e-4),
                (Continuity::G1, 1e-4),
                (Continuity::G2, 1e-3),
            ] {
                let b = crowned(&sheet, 0.12, contact);
                let mut seen = 0;
                for p in grid(&b) {
                    let within = 1.0 - (p.x * p.x + p.y * p.y) / 2500.0;
                    if within > 0.0 {
                        let k = contact.order().max(1);
                        let want = h * (0..=k).map(|_| within).product::<f64>();
                        assert!((p.z - want).abs() < close * h, "{p:?}, wanted {want} high");
                        seen += 1;
                    }
                }
                assert!(seen > 1000, "{seen} points inside the circle");
            }
        }
    }
}

/// SolidCraft's `a_crowned_loop_sheet_raises_its_middle_and_keeps_its_edges`: the 20 x 20 square's
/// size is 40.8 (its box seen along its diagonals, 1.02 times the diagonal of it), so the crest is
/// 20.4 over its centre at crown 0.5 and as far under it at -0.5; the triangle of side 20 has the
/// size 10.2 sqrt 7 and its crest over its centroid. Crown 0 is the sheet itself.
#[test]
fn a_crowned_sheet_raises_its_middle_and_keeps_its_edges() {
    let side = 20.0_f64;
    let height = side / 2.0 * 3.0f64.sqrt();
    let square = polygon(&[[0.0, 0.0], [side, 0.0], [side, side], [0.0, side]]);
    let triangle = polygon(&[[0.0, 0.0], [side, 0.0], [side / 2.0, height]]);
    for (outline, size, middle) in [
        (square, 40.8, [10.0, 10.0]),
        (triangle, 10.2 * 7.0f64.sqrt(), [10.0, height / 3.0]),
    ] {
        let own = flat(outline, 1.0);
        for sheet in [on_nurbs(&own), own] {
            let same = with_cx(|cx| crown_sheet(&sheet, 0.0, Continuity::G1, cx)).unwrap();
            assert!(same.holes.is_empty());
            for crown in [0.5, -0.5] {
                let b = crowned(&sheet, crown, Continuity::G1);
                let f = b.faces().next().unwrap();
                let crest = crown.abs() * size;
                let most = grid(&b)
                    .iter()
                    .map(|p| p.z * crown.signum())
                    .fold(0.0, f64::max);
                assert!(most <= crest * (1.0 + 1e-9), "{most} over {crest}");
                // The crest is over the middle: the surface passes through it.
                let top = Point3::new(middle[0], middle[1], crown * size);
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let found = f
                    .surface()
                    .invert(top, None, None, &mut budget, &stop)
                    .unwrap();
                let foot = found.foot();
                let off = (foot.point - top).length();
                assert!(off < 1e-4 * crest, "{off} from the crest");
            }
        }
    }
}

/// SolidCraft's `a_crowned_loop_sheet_with_an_arc_side_keeps_its_edge_and_tolerance`: a 20 x 20
/// square whose top bows out to the arc about (10, 10) through its top corners, and a 20 x 10
/// rectangle capped by a half circle. Each is symmetric about x = 10, so its crest is over it, and
/// its smallest box has a diagonal between the loop's diameter `d` and `sqrt 2 d`: with the box's
/// 2% the crest is between `0.25 x 1.02 d` and `sqrt 2` times that. No edge's reach shrinks.
#[test]
fn a_crowned_sheet_with_an_arc_side_keeps_its_edges() {
    let p = Point2::new;
    let turn = scx_num::frame::Sense::Forward;
    let bowed = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 20.0)),
        Segment::arc(p(10.0, 10.0), p(20.0, 20.0), p(0.0, 20.0), turn),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let capped = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::arc(p(10.0, 10.0), p(20.0, 10.0), p(0.0, 10.0), turn),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    for (outline, across) in [(bowed, 800.0_f64.sqrt()), (capped, 200.0_f64.sqrt() + 10.0)] {
        let own = flat(outline, 1.0);
        for sheet in [on_nurbs(&own), own] {
            let b = crowned(&sheet, 0.25, Continuity::G1);
            let top = grid(&b)
                .into_iter()
                .max_by(|p, q| p.z.total_cmp(&q.z))
                .unwrap();
            let least = 0.25 * 1.02 * across;
            // The grid is 41 points a side: half a step off the crest.
            assert!((top.x - 10.0).abs() < 0.5, "the crest is at {top:?}");
            assert!(
                top.z > 0.99 * least && top.z < 1.001 * 2.0_f64.sqrt() * least,
                "{} high, wanted {least} or up to sqrt 2 times it",
                top.z
            );
        }
    }
}

/// A strip 100 x 0.2 has no dome (no grid follows its long sides within the tolerance), so it gets
/// the crowned height field, as in the pin, and says so ([`Owed::PinRetry`], RD111). A spike 1 mm
/// wide has no room for that either, and is refused by name.
#[test]
fn a_loop_no_dome_is_found_for_takes_the_crowned_height_field() {
    let strip = flat(
        polygon(&[[0.0, 0.0], [100.0, 0.0], [100.0, 0.2], [0.0, 0.2]]),
        1.0,
    );
    let made = with_cx(|cx| crown_sheet(&strip, 0.1, Continuity::G1, cx)).unwrap();
    assert_eq!(made.holes[0].fill, Fill::Matched);
    let owed = |w: &scx_brep::op::Warning| {
        matches!(
            w.kind,
            scx_brep::op::WarningKind::Sampled {
                owed: scx_num::cert::Owed::PinRetry
            }
        )
    };
    assert!(made.done.report.warnings.iter().any(owed));
    let spike = flat(polygon(&[[0.0, 0.0], [100.0, 0.0], [0.0, 1.0]]), 1.0);
    let refused = with_cx(|cx| crown_sheet(&spike, 0.1, Continuity::G1, cx)).unwrap_err();
    assert!(
        matches!(
            refused,
            RepairError::Cause(RepairCause::Patch(PatchCause::Patch { .. }))
        ),
        "{refused}"
    );
}

/// What cannot be crowned is refused by name.
#[test]
fn a_crown_out_of_range_or_on_more_than_a_loop_is_refused() {
    let square = flat(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 9.0], [0.0, 9.0]]),
        1.0,
    );
    for crown in [f64::NAN, f64::INFINITY, 3.01, -0.91] {
        let e = with_cx(|cx| crown_sheet(&square, crown, Continuity::G1, cx)).unwrap_err();
        assert!(matches!(
            e,
            RepairError::Cause(RepairCause::Patch(PatchCause::Crown { .. }))
        ));
    }
    let d = Document::default();
    let (o, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let frame = Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let mm = scx_num::units::Length::from_mm;
    let block = scx_testkit::bodies::made::block(&frame, [mm(1.0), mm(2.0), mm(PI)], &d)
        .unwrap()
        .body;
    let e = with_cx(|cx| crown_sheet(&block, 0.2, Continuity::G1, cx)).unwrap_err();
    assert!(matches!(
        e,
        RepairError::Cause(RepairCause::Patch(PatchCause::NotOneLoop { .. }))
    ));
}

/// The polygon `corners` on the plane through `o` with normal `n` and first axis `x`, as a sheet
/// whose loop starts at corner `start`, facing along `n` or `down` against it, its edges then
/// drawn from their other ends.
fn flat_on(
    (o, n, x): (Point3, Vec3, Vec3),
    corners: &[[f64; 2]],
    start: usize,
    down: bool,
) -> Brep {
    let m = corners.len();
    let d = Document::default();
    // Facing down, the frame's second axis is turned over, and the corners run the other way.
    let side = if down { -1.0 } else { 1.0 };
    let outline: Vec<[f64; 2]> = (0..m)
        .map(|k| corners[(if down { start + m - k } else { start + k }) % m])
        .map(|[a, b]| [a, side * b])
        .collect();
    let frame = Frame::new(o, n * side, x).unwrap();
    let region = Region::new(polygon(&outline), Vec::new(), d.resolution()).unwrap();
    let plane = Surface::Plane(Plane::new(frame));
    with_cx(|cx| scx_make::face(&plane, &Bound::Region(region), cx))
        .unwrap()
        .body
}

/// The area of a sheet.
fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        scx_mass::RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The areas of a sheet's two meshes within 0.001 mm: the exact one and the one for display.
fn meshed(b: &Brep) -> [f64; 2] {
    let chord = scx_num::units::Length::from_mm(0.001);
    let spec = scx_tess::TessSpec::new(chord, b.resolution()).unwrap();
    let stop = Stop::new();
    let exact = scx_tess::tessellate(b, &spec, &mut Budget::unlimited(), &stop).unwrap();
    let (shown, _) = scx_tess::display_mesh(b, &spec, &mut Budget::unlimited(), &stop).unwrap();
    let area = |at: &[Point3], triangles: &[[u32; 3]]| {
        let one = |t: &[u32; 3]| {
            let [a, b, c] = t.map(|i| at[i as usize]);
            0.5 * (b - a).cross(c - a).length()
        };
        triangles.iter().map(one).sum::<f64>()
    };
    [
        area(&exact.positions, &exact.triangles),
        area(shown.positions(), shown.triangles()),
    ]
}

/// That sheet crowned by 0.5: the dome's area, and how far it stands off the plane along `n` where
/// it is highest.
fn crowned_on(
    plane: (Point3, Vec3, Vec3),
    corners: &[[f64; 2]],
    start: usize,
    down: bool,
    proofs: Proofs,
) -> (f64, f64) {
    let (o, n, _) = plane;
    let (fill, body) = crowned_body(plane, corners, start, down, proofs);
    assert_eq!(fill, Fill::Dome);
    let area = area(&body);
    let top = grid(&body)
        .into_iter()
        .map(|p| (p - o).dot(n))
        .fold(0.0, |a: f64, h| if h.abs() > a.abs() { h } else { a });
    (area, top)
}

/// The crowned sheet of [`crowned_on`], its check clean, and what filled it.
fn crowned_body(
    plane: (Point3, Vec3, Vec3),
    corners: &[[f64; 2]],
    start: usize,
    down: bool,
    proofs: Proofs,
) -> (Fill, Brep) {
    let sheet = flat_on(plane, corners, start, down);
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let made = crown_sheet(&sheet, 0.5, Continuity::G1, &mut cx).unwrap();
    let class = scx_check::check(&made.done.body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, scx_check::Class::Sheet);
    (made.holes[0].fill, made.done.body)
}

/// Issue #4935: on a plane at 45 degrees a crowned rectangle rises on one side, whichever line its
/// sheet starts with and whichever way it faces, under both proof modes, with the area it has on
/// the level plane. Rounding chose between the normal's two parts of one size.
#[test]
fn a_crowned_sheet_rises_on_one_side_of_a_plane_at_45_degrees() {
    let corners = [[-17.1, -21.3], [22.9, -21.3], [22.9, 26.2], [-17.1, 26.2]];
    // The loop's size is measured along the diagonal to its farthest corner and square to it.
    let diagonal = scx_num::fmath::hypot(40.0, 47.5);
    let high = 0.5 * 1.02 * scx_num::fmath::hypot(diagonal, 2.0 * 40.0 * 47.5 / diagonal);
    let level = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
    let (area, top) = crowned_on(level, &corners, 0, false, Proofs::Prove);
    assert!((top - high).abs() < 1e-3 * high, "{top} for {high}");
    let r = core::f64::consts::FRAC_1_SQRT_2;
    let mut wrong = Vec::new();
    for o in [Point3::new(3.7, -1.3, 2.9), Point3::new(41.3, 7.9, -15.1)] {
        let plane = (o, Vec3::new(r, 0.0, -r), Vec3::Y);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (start, down) in (0..4).flat_map(|k| [(k, false), (k, true)]) {
                let (a, t) = crowned_on(plane, &corners, start, down, proofs);
                if (a - area).abs() > 1e-6 * area || (t - top).abs() > 1e-6 * high {
                    wrong.push(format!(
                        "{o:?} {proofs:?} from {start}, down {down}: {a} {t}"
                    ));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{area} {top}, {} of 32: {wrong:#?}",
        wrong.len()
    );
}

/// Issue #4935: the same sheet turned over keeps its edges and runs them from their other ends, so
/// each corner is read from the other of its two edges, which may differ in the last bit. On a plane
/// at 45 degrees but for the last tilt that still counts as 45, and the first that does not, the
/// crown rises to one side all the same. Where the edges themselves are drawn from their other ends
/// every point on them is rounded anew, so those are asked a hair off that tilt on either side.
#[test]
fn a_sheet_turned_over_keeps_its_crowns_side_where_the_tie_ends() {
    let corners = [[-17.1, -21.3], [22.9, -21.3], [22.9, 26.2], [-17.1, 26.2]];
    let plane = |ox: f64, e: f64| {
        let n = Vec3::new(1.0, 0.0, -1.0 - e).normalized().unwrap();
        (Point3::new(ox, -1.3, 2.9), n.as_vec(), Vec3::Y)
    };
    let rises = |sheet: &Brep, (o, n, _): (Point3, Vec3, Vec3)| {
        let made = with_cx(|cx| crown_sheet(sheet, 0.5, Continuity::G1, cx)).unwrap();
        assert_eq!(made.holes[0].fill, Fill::Dome);
        grid(&made.done.body)
            .into_iter()
            .map(|p| (p - o).dot(n))
            .sum::<f64>()
            > 0.0
    };
    let d = Document::default();
    let mut wrong = Vec::new();
    for ox in [-66.3, 3.7, 812.9] {
        let up = |e: f64| {
            let on = plane(ox, e);
            rises(&flat_on(on, &corners, 0, false), on)
        };
        let (mut near, mut off) = (0.0, 1e-8);
        assert!(up(near) && !up(off), "{ox}");
        loop {
            let e = 0.5 * (near + off);
            if e <= near || e >= off {
                break;
            }
            if up(e) {
                near = e;
            } else {
                off = e;
            }
        }
        for (e, side) in [(near, true), (off, false)] {
            let on = plane(ox, e);
            for start in 0..4 {
                let sheet = flat_on(on, &corners, start, false);
                let mut draft = sheet.clone().edit();
                draft.reverse_sheet(&d).unwrap();
                let (over, _) = draft.finish(&d).unwrap();
                for (name, body) in [("as made", &sheet), ("turned over", &over)] {
                    if rises(body, on) != side {
                        wrong.push(format!("{ox} {e:e} from {start}, {name}"));
                    }
                }
            }
        }
        for (e, side) in [(near - 1e-14, true), (off + 1e-14, false)] {
            let on = plane(ox, e);
            for start in 0..4 {
                if rises(&flat_on(on, &corners, start, true), on) != side {
                    wrong.push(format!("{ox} {e:e} from {start}, drawn back"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// Issue #4936: a crowned sheet with a corner that points inward has one shape, whichever line it
/// starts with and whichever way it faces, level, at 40 degrees and at 45, and at 45 by samples too.
/// The area 1639.2609 is this dome's own, as recorded; rounding chose between 2234.795 and 1944.340,
/// both of the crowned height field. Its meshes have that area too.
#[test]
fn a_crowned_sheet_with_an_inward_corner_has_one_shape() {
    let corners = [[-15.0, 15.0], [10.0, 10.0], [-10.0, -25.0], [-30.0, 30.0]];
    let tilted = |degrees: f64| {
        let a = degrees.to_radians();
        let (s, c) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
        // Square to (0, 1, 0) and (s, 0, c).
        (Point3::new(3.7, -1.3, 2.9), Vec3::new(c, 0.0, -s), Vec3::Y)
    };
    let level = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
    let mut wrong = Vec::new();
    for (at, plane) in [level, tilted(40.0), tilted(45.0)].into_iter().enumerate() {
        for (start, down) in (0..4).flat_map(|k| [(k, false), (k, true)]) {
            let (fill, body) = crowned_body(plane, &corners, start, down, Proofs::Prove);
            let meshes = meshed(&body);
            if fill != Fill::Dome || meshes.iter().any(|m| (m - 1639.2609).abs() > 1.6) {
                wrong.push(format!(
                    "plane {at} from {start}, down {down}: {fill:?} {meshes:?}"
                ));
            }
            if (area(&body) - 1639.2609).abs() > 1e-3 {
                wrong.push(format!(
                    "plane {at} from {start}, down {down}: {}",
                    area(&body)
                ));
            }
            if at == 2 {
                let (sampled, _) = crowned_on(plane, &corners, start, down, Proofs::Sample);
                if (sampled - 1639.2609).abs() > 1e-3 {
                    wrong.push(format!("sampled from {start}, down {down}: {sampled}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    // The same sheet on splines.
    let sheet = flat(polygon(&corners), 1.0);
    let [plain, spline] = [sheet.clone(), on_nurbs(&sheet)].map(|s| {
        let b = crowned(&s, 0.5, Continuity::G1);
        grid(&b)
    });
    for (p, q) in plain.iter().zip(&spline) {
        assert!((*p - *q).length() < 1e-6, "{p:?} {q:?}");
    }
}

/// A loop no dome follows for its inward corner is refused by that name, without the height field's
/// bump, which cuts the middle of such a loop up: arms 2 wide and 40 long round the corner (2, 2).
#[test]
fn a_crown_an_inward_corner_does_not_allow_is_refused() {
    let slit = flat(
        polygon(&[[0.0, 0.0], [40.0, 0.0], [2.0, 2.0], [0.0, 40.0]]),
        1.0,
    );
    let refused = with_cx(|cx| crown_sheet(&slit, 0.25, Continuity::G1, cx)).unwrap_err();
    assert!(
        matches!(
            &refused,
            RepairError::Cause(RepairCause::Patch(PatchCause::Patch { cause, edges }))
                if cause.name() == "patch_inward_corner" && edges.len() == 4
        ),
        "{refused}"
    );
}
