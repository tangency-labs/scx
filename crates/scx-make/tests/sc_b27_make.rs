// Written for solidcorex. Apache-2.0.
//! PF3018 B27: SolidCraft tests whose kernel half is a made body and its mesh or edges
//! (`crates/engine/src/cmd/features_more_tests.rs`, `crates/engine/src/tests.rs`,
//! `crates/exchange/tests/topology.rs`, `crates/engine/tests/unit/display_mesh_tests.rs`),
//! restated on scx's makers: a screw sweep of a triangle against Pappus, a spline outline's
//! one free-form wall whose mesh lies on it and faces out, a micrometre fold in a drawn
//! outline, a loft's twisted ruled walls meshed to their volume, and short arc edges at their
//! exact length and sagitta. Helpers are batch B13's (`sc_b13/mod.rs`).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Screw, ScrewAxis, Span, screw};
use scx_mass::{RelAccuracy, area, edge_length};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{Mesh, MeshTolerance, TessSpec, face_index, spec_for, tessellate};

use crate::sc_b13::{
    clean, doc, frame, mm, p2, p3, poly, region, rel, v3, volume, with_cx, xy, yz,
};

fn mesh_at(b: &Brep, chord: f64) -> Mesh {
    let spec = TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap();
    tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// SolidCraft `a_triangle_coil_sweeps_its_area_about_the_axis`
/// (`crates/engine/src/cmd/features_more_tests.rs`): an equilateral triangle of side `a = 2`
/// pointing at the axis, centred across its depth `h = a sqrt 3 / 2` on the circle of radius
/// 20 ("center"), inside it or outside it, swept 3 turns at pitch 8. Pappus for a screw:
/// `V = n 2 pi (c + h / 6) sqrt 3 / 4 a^2`, the centroid `h / 6` beyond the depth's middle.
#[test]
fn a_triangle_coil_sweeps_its_area_about_the_axis() {
    let (a, big_r, n) = (2.0f64, 20.0, 3.0);
    let h = a * 3f64.sqrt() / 2.0;
    for (position, centre) in [
        ("center", big_r),
        ("inside", big_r - h / 2.0),
        ("outside", big_r + h / 2.0),
    ] {
        // On YZ: x along Y (out from the Z axis), y along Z. The apex towards the axis.
        let tri = poly(&[
            [centre - h / 2.0, 0.0],
            [centre + h / 2.0, -a / 2.0],
            [centre + h / 2.0, a / 2.0],
        ]);
        let r = region(tri, vec![]);
        let axis = ScrewAxis {
            origin: p3(0.0, 0.0, 0.0),
            direction: v3(0.0, 0.0, 1.0),
        };
        let m = Screw {
            pitch: 8.0,
            turns: n,
            law: Vec::new(),
        };
        let b = with_cx(|cx| screw(&r, &yz(), axis, &m, cx))
            .unwrap_or_else(|e| panic!("{position}: {e:?}"))
            .body;
        clean(&b, position);
        let want = n * 2.0 * PI * (centre + h / 6.0) * 3f64.sqrt() / 4.0 * a * a;
        let v = volume(&b);
        assert!(rel(v, want) < 1e-9, "{position}: {v} vs {want}");
    }
}

/// The closed uniform cubic B-spline of `controls` (wrapped) as its Bézier pieces.
fn periodic_cubic(controls: &[[f64; 2]]) -> Vec<[Point2; 4]> {
    let n = controls.len();
    let at = |i: usize| p2(controls[i % n][0], controls[i % n][1]);
    let mix = |w: [(f64, Point2); 3]| {
        let (x, y) = w
            .iter()
            .fold((0.0, 0.0), |(x, y), (k, q)| (x + k * q.x, y + k * q.y));
        p2(x, y)
    };
    (0..n)
        .map(|i| {
            let (p0, p1, p2_, p3_) = (at(i), at(i + 1), at(i + 2), at(i + 3));
            [
                mix([(1.0 / 6.0, p0), (4.0 / 6.0, p1), (1.0 / 6.0, p2_)]),
                mix([(2.0 / 3.0, p1), (1.0 / 3.0, p2_), (0.0, p0)]),
                mix([(1.0 / 3.0, p1), (2.0 / 3.0, p2_), (0.0, p0)]),
                mix([(1.0 / 6.0, p1), (4.0 / 6.0, p2_), (1.0 / 6.0, p3_)]),
            ]
        })
        .collect()
}

fn bez(c: &[Point2; 4], t: f64) -> (Point2, [f64; 2]) {
    let s = 1.0 - t;
    let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let d = [
        -3.0 * s * s,
        3.0 * s * s - 6.0 * s * t,
        6.0 * s * t - 3.0 * t * t,
        3.0 * t * t,
    ];
    let (mut p, mut v) = ([0.0; 2], [0.0; 2]);
    for k in 0..4 {
        p[0] += w[k] * c[k].x;
        p[1] += w[k] * c[k].y;
        v[0] += d[k] * c[k].x;
        v[1] += d[k] * c[k].y;
    }
    (p2(p[0], p[1]), v)
}

/// The nearest point of the pieces to `q`: distance and the curve's tangent there. Dense
/// samples, then golden section on the best one's neighbourhood.
fn nearest(pieces: &[[Point2; 4]], q: Point2) -> (f64, [f64; 2]) {
    let dist = |c: &[Point2; 4], t: f64| {
        let (p, _) = bez(c, t);
        (p.x - q.x).hypot(p.y - q.y)
    };
    let mut best = (f64::MAX, 0, 0.0);
    for (k, c) in pieces.iter().enumerate() {
        for i in 0..=400 {
            let t = f64::from(i) / 400.0;
            let d = dist(c, t);
            if d < best.0 {
                best = (d, k, t);
            }
        }
    }
    let c = &pieces[best.1];
    let (mut lo, mut hi) = (
        (best.2 - 1.0 / 400.0).max(0.0),
        (best.2 + 1.0 / 400.0).min(1.0),
    );
    let g = (5f64.sqrt() - 1.0) / 2.0;
    for _ in 0..80 {
        let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if dist(c, a) < dist(c, b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    let t = 0.5 * (lo + hi);
    (dist(c, t), bez(c, t).1)
}

/// SolidCraft `free_form_faces_are_nurbs_patches_their_mesh_lies_on`
/// (`crates/exchange/tests/topology.rs`, fixture `spline-extrude.json`): a closed cubic
/// spline outline of 8 control points, extruded 15 mm, has one free-form wall round the whole
/// outline (its pieces joined, as SolidCraft's extrusion joins a drawn curve's), closed by
/// one seam. Every mesh vertex of the wall lies on it (the outline's distance, found here
/// from the pieces, independent of the kernel), and the wall's outward normal points the way
/// its triangles do.
#[test]
fn free_form_faces_are_nurbs_patches_their_mesh_lies_on() {
    let controls = [
        [20.0, 0.0],
        [14.0, 14.0],
        [0.0, 22.0],
        [-15.0, 12.0],
        [-20.0, 0.0],
        [-12.0, -15.0],
        [0.0, -18.0],
        [16.0, -12.0],
    ];
    let pieces = periodic_cubic(&controls);
    let segs: Vec<Segment> = pieces
        .iter()
        .map(|c| Segment::cubic(c[0], c[1], c[2], c[3]))
        .collect();
    let joins = vec![(0..segs.len()).map(|i| i > 0).collect::<Vec<bool>>()];
    let d = doc();
    let r = Region::new(segs, vec![], d.resolution()).unwrap();
    let b = scx_make::extrude_joined(
        &r,
        &joins,
        &xy(),
        Span::new(mm(0.0), mm(15.0)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    clean(&b, "spline extrude");
    let walls: Vec<usize> = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| face_index(f.id()).index())
        .collect();
    assert_eq!(walls.len(), 1, "one free-form wall");
    // The two rims and the seam; no other edge.
    assert_eq!(b.edges().count(), 3);
    let tol = MeshTolerance::chord(0.01);
    let m = tessellate(
        &b,
        &spec_for(&tol, &b).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let mut seen = 0;
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        if f.index() != walls[0] {
            continue;
        }
        seen += 1;
        let [a, c, e] = t.map(|k| m.positions[k as usize]);
        for p in [a, c, e] {
            let (off, _) = nearest(&pieces, p2(p.x, p.y));
            assert!(off < 1e-6, "a vertex is {off:e} off the wall");
        }
        let centre = a + ((c - a) + (e - a)) * (1.0 / 3.0);
        let (_, tangent) = nearest(&pieces, p2(centre.x, centre.y));
        // The outline runs counter-clockwise: out is its tangent turned clockwise.
        let out = Vec3::new(tangent[1], -tangent[0], 0.0);
        assert!(
            out.dot((c - a).cross(e - a)) > 0.0,
            "the wall faces into the material"
        );
    }
    assert!(seen > 0);
}

/// SolidCraft `a_picked_region_whose_outline_folds_back_for_micrometres_extrudes`
/// (`crates/engine/src/tests.rs`, #22630): an imported outline whose curves fold back on
/// themselves for a few micrometres (a lobe 6e-6 mm wide) is one region, and extrudes; its
/// prism is 10 times its area (Cavalieri). The area is the outline's own, by Green's theorem
/// on the drawn pieces (three-point Gauss is exact on a cubic's `x y' - y x'`), not
/// SolidCraft's recorded one. (Picking the region by a point is SolidCraft's.)
#[test]
fn a_picked_region_whose_outline_folds_back_for_micrometres_extrudes() {
    let cubics = [
        [
            [-4.40374, -7.86433],
            [-4.52194, -7.73448],
            [-3.75452, -7.79009],
            [-3.6926, -7.70315],
        ],
        [
            [-3.6926, -7.70315],
            [-3.72686, -7.75118],
            [-3.68916, -7.45021],
            [-3.67333, -7.49464],
        ],
        [
            [-3.67333, -7.49464],
            [-3.78961, -7.16718],
            [-4.31691, -7.50127],
            [-4.44598, -7.18056],
        ],
    ];
    let q = |a: [f64; 2]| p2(a[0], a[1]);
    let mut segs: Vec<Segment> = cubics
        .iter()
        .map(|c| Segment::cubic(q(c[0]), q(c[1]), q(c[2]), q(c[3])))
        .collect();
    segs.push(Segment::line(q([-4.44598, -7.18056]), q([-5.5, -7.5])));
    segs.push(Segment::line(q([-5.5, -7.5]), q([-4.40374, -7.86433])));
    // Green's theorem: the area is the integral of (x y' - y x') / 2 round the loop.
    let gauss = [
        (5.0 / 18.0, 0.5 - 0.5 * (0.6f64).sqrt()),
        (8.0 / 18.0, 0.5),
        (5.0 / 18.0, 0.5 + 0.5 * (0.6f64).sqrt()),
    ];
    let mut twice = 0.0;
    for c in &cubics {
        let pts = c.map(q);
        for (w, t) in gauss {
            let (p, v) = bez(&pts, t);
            twice += w * (p.x * v[1] - p.y * v[0]);
        }
    }
    for (a, b) in [
        ([-4.44598, -7.18056], [-5.5, -7.5]),
        ([-5.5, -7.5], [-4.40374, -7.86433]),
    ] {
        twice += a[0] * b[1] - a[1] * b[0];
    }
    let area = (0.5 * twice).abs();
    let d = doc();
    // As a sketch draws it: a cubic not proved to turn less than a half turn is halved.
    let drawn = Region::drawn(segs, vec![], d.resolution()).unwrap();
    assert!(drawn.lobes().is_empty());
    let r = drawn.region().clone();
    let b = scx_make::extrude(
        &r,
        &xy(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    clean(&b, "coast");
    let v = volume(&b);
    assert!(rel(v, area * 10.0) < 1e-6, "{v} vs {}", area * 10.0);
}

/// SolidCraft `twisted_ruled_faces_are_meshed_to_the_chord_tolerance`
/// (`crates/engine/src/tests.rs`, #1666): a loft between two 18-point polylines 90.5 apart
/// has twisted (bilinear) side faces; meshed as two flat triangles each they cross the
/// surface (SolidCraft's mesh read 16 800.6 mm³ against the B-rep's 17 884). At a chord of
/// 0.05 the mesh holds the exact volume within 2e-3 and the twisted walls are divided.
#[test]
fn twisted_ruled_faces_are_meshed_to_the_chord_tolerance() {
    let bottom = [
        [-26.0, 3.0],
        [-24.76384, 3.0],
        [-16.0568, 14.97217],
        [-8.0, 4.90117],
        [0.0, 14.90117],
        [8.0, 4.90117],
        [16.0568, 14.97217],
        [24.76384, 3.0],
        [26.0, 3.0],
        [26.0, 0.0],
        [23.23616, 0.0],
        [15.9432, 10.02783],
        [8.0, 0.09883],
        [0.0, 10.09883],
        [-8.0, 0.09883],
        [-15.9432, 10.02783],
        [-23.23616, 0.0],
        [-26.0, 0.0],
    ];
    let top = [
        [-26.0, 3.0],
        [-24.0, 3.0],
        [-16.0, 3.0],
        [-8.0, 3.0],
        [0.0, 3.0],
        [8.0, 3.0],
        [16.0, 3.0],
        [24.0, 3.0],
        [26.0, 3.0],
        [26.0, 0.0],
        [24.0, 0.0],
        [16.0, 0.0],
        [8.0, 0.0],
        [0.0, 0.0],
        [-8.0, 0.0],
        [-16.0, 0.0],
        [-24.0, 0.0],
        [-26.0, 0.0],
    ];
    // SolidCraft's polylines run clockwise; a section here runs counter-clockwise.
    let ccw = |pts: &[[f64; 2]]| {
        let mut v = pts.to_vec();
        v.reverse();
        poly(&v)
    };
    let sections = [
        Section::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            ccw(&bottom),
        ),
        Section::new(
            frame([0.0, 0.0, 90.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            ccw(&top),
        ),
    ];
    let b = with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap_or_else(|e| panic!("loft: {e:?}"))
        .body;
    let exact = volume(&b);
    let m = mesh_at(&b, 0.05);
    let v: f64 = m
        .triangles
        .iter()
        .map(|t| {
            let [a, c, e] = t.map(|k| m.positions[k as usize].to_vec());
            a.dot(c.cross(e)) / 6.0
        })
        .sum();
    assert!(
        m.triangles.len() > 72,
        "the twisted faces are divided: {}",
        m.triangles.len()
    );
    assert!(rel(v.abs(), exact) < 2e-3, "mesh {v} against B-rep {exact}");
    // And within the chord's own bound: the mesh's volume gap is at most chord x area.
    let a = area(
        &b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v.abs() - exact).abs() <= 0.05 * a, "{v} vs {exact}");
}

/// Every edge of `b` shorter than `under`: its length, chord and sagitta (the distance of
/// its middle from the chord's middle).
fn short_arcs(b: &Brep, under: f64) -> Vec<(f64, f64, f64)> {
    let acc = RelAccuracy::new(1e-12).unwrap();
    b.edges()
        .filter_map(|e| {
            let len = edge_length(e, acc, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .value;
            if len >= under {
                return None;
            }
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let (s, t) = (curve.point(interval.min()), curve.point(interval.max()));
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            let half = s + (t - s) * 0.5;
            Some((len, (t - s).length(), (mid - half).length()))
        })
        .collect()
}

/// SolidCraft `short_arc_edges_report_exact_arc_length_and_midpoint`
/// (`crates/engine/tests/unit/display_mesh_tests.rs`, #25739): short arc edges on a larger
/// body report their exact length `r theta` and their middle `r (1 - cos(theta / 2))` off the
/// chord, never the chord. Case 1: a 6 mm disc with a hole, a square of half-size 3 clipped by
/// a circle of radius 3.7 with 0.1 mm rounds at its eight corners (16 short arcs, top and
/// bottom). Case 2: a 10 degree arc of radius 0.2 on a 10 mm part (2 short arcs).
#[test]
fn short_arc_edges_report_exact_arc_length_and_midpoint() {
    let (xl, xa, ya) = (
        2.133_072_900_770_154_3_f64,
        2.192_324_925_791_547_6_f64,
        2.980_555_555_555_555_6_f64,
    );
    let r_fillet = 0.1;
    let arc = |c: [f64; 2], s: [f64; 2], e: [f64; 2], sense: Sense| {
        Segment::arc(p2(c[0], c[1]), p2(s[0], s[1]), p2(e[0], e[1]), sense)
    };
    let line = |s: [f64; 2], e: [f64; 2]| Segment::line(p2(s[0], s[1]), p2(e[0], e[1]));
    let cw = Sense::Reversed;
    // SolidCraft's hole outline, clockwise as drawn.
    let hole = vec![
        line([-xl, 3.0], [xl, 3.0]),
        arc([xl, 2.9], [xl, 3.0], [xa, ya], cw),
        arc([0.0, 0.0], [xa, ya], [ya, xa], cw),
        arc([2.9, xl], [ya, xa], [3.0, xl], cw),
        line([3.0, xl], [3.0, -xl]),
        arc([2.9, -xl], [3.0, -xl], [ya, -xa], cw),
        arc([0.0, 0.0], [ya, -xa], [xa, -ya], cw),
        arc([xl, -2.9], [xa, -ya], [xl, -3.0], cw),
        line([xl, -3.0], [-xl, -3.0]),
        arc([-xl, -2.9], [-xl, -3.0], [-xa, -ya], cw),
        arc([0.0, 0.0], [-xa, -ya], [-ya, -xa], cw),
        arc([-2.9, -xl], [-ya, -xa], [-3.0, -xl], cw),
        line([-3.0, -xl], [-3.0, xl]),
        arc([-2.9, xl], [-3.0, xl], [-ya, xa], cw),
        arc([0.0, 0.0], [-ya, xa], [-xa, ya], cw),
        arc([-xl, 2.9], [-xa, ya], [-xl, 3.0], cw),
    ];
    let outer = vec![Segment::circle(p2(0.0, 0.0), 6.0, Sense::Forward)];
    let d = doc();
    let r = Region::new(outer, vec![hole], d.resolution()).unwrap();
    let b = scx_make::extrude(
        &r,
        &xy(),
        Span::new(mm(0.0), mm(3.0)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    clean(&b, "clip");
    let short = short_arcs(&b, 0.2);
    assert_eq!(short.len(), 16, "8 top + 8 bottom: {short:?}");
    for (len, chord, sag) in short {
        let theta = 2.0 * (chord / (2.0 * r_fillet)).asin();
        let (exact_len, exact_sag) = (r_fillet * theta, r_fillet * (1.0 - (theta * 0.5).cos()));
        assert!(
            (len - exact_len).abs() < 1e-6,
            "length {len} vs {exact_len}"
        );
        assert!(
            (sag - exact_sag).abs() < 1e-6,
            "sagitta {sag} vs {exact_sag}"
        );
    }

    let r = 0.2_f64;
    let theta = 10f64.to_radians();
    let a_start = [10.0 - r * (1.0 - theta.cos()), r * theta.sin()];
    let outline = vec![
        line([0.0, 0.0], [10.0, 0.0]),
        arc([10.0 - r, 0.0], [10.0, 0.0], a_start, Sense::Forward),
        line(a_start, [0.0, 10.0]),
        line([0.0, 10.0], [0.0, 0.0]),
    ];
    let reg = Region::new(outline, vec![], d.resolution()).unwrap();
    let b = scx_make::extrude(
        &reg,
        &xy(),
        Span::new(mm(0.0), mm(2.0)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    clean(&b, "tiny");
    let tiny = short_arcs(&b, 0.2);
    assert_eq!(tiny.len(), 2, "top and bottom: {tiny:?}");
    let (exact_len, exact_sag) = (r * theta, r * (1.0 - (theta * 0.5).cos()));
    for (len, _, sag) in tiny {
        assert!((len - exact_len).abs() < 1e-9, "{len} vs {exact_len}");
        assert!((sag - exact_sag).abs() < 1e-9, "{sag} vs {exact_sag}");
    }
}
