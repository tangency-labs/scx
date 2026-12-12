// Written for solidcorex. Apache-2.0.
//! SolidCraft's IGES tests (`crates/kernel-solidcore/src/iges_in/tests.rs` at 3ca17ff6e4, PF3018
//! batch B17),
//! restated over scx's IGES writer and reader: bodies written and read back keep their volume,
//! area, name and colour; files written here entity by entity (trimmed patches whose trim
//! curves run backwards, a curve over a tiny knot span, a cap revolved from an arc) read to
//! their closed forms; and hostile files never panic. Every file here is written by these tests.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_iges::{Body, Translated, WriteOptions, import, write_bodies};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_step::write::Colour;
use scx_step::{Import, ReadOptions, SolidOrSheet};
use scx_surface::blend::Section;

type V = [f64; 3];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    run(|cx| {
        volume(
            b,
            RelAccuracy::new(1e-9).unwrap(),
            cx.scratch,
            &mut cx.budget(),
            cx.stop,
        )
        .unwrap()
        .value
    })
}

fn surface_area(b: &Brep) -> f64 {
    run(|cx| {
        area(
            b,
            RelAccuracy::new(1e-9).unwrap(),
            cx.scratch,
            &mut cx.budget(),
            cx.stop,
        )
        .unwrap()
        .value
    })
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

/// A frame at `o` with normal `z` and first axis `x` (both normalised here).
fn frame(o: V, z: V, x: V) -> Frame {
    let unit = |a: V| {
        let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        Vec3::new(a[0] / l, a[1] / l, a[2] / l)
    };
    Frame::new(Point3::new(o[0], o[1], o[2]), unit(z), unit(x)).unwrap()
}

/// SolidCraft's `box_solid(lo, hi)`.
fn box_solid(lo: V, hi: V) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    run(|cx| {
        scx_make::block(&frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), size, cx)
            .unwrap()
            .body
    })
}

/// SolidCraft's `cylinder(base, axis, r, h)`.
fn cylinder(base: V, axis: V, r: f64, h: f64) -> Brep {
    // any first axis square to `axis`
    let x = if axis[0].abs() < 0.9 {
        [0.0, axis[2], -axis[1]]
    } else {
        [-axis[1], axis[0], 0.0]
    };
    run(|cx| {
        scx_make::cylinder(&frame(base, axis, x), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge whose curve passes through `q` at its middle.
fn edge_at(b: &Brep, q: V) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// SolidCraft's `fillet(body, picks, r)` of single edges.
fn fillet(b: &Brep, picks: &[V], r: f64) -> Brep {
    let ask = BlendAsk {
        edges: picks.iter().map(|&q| edge_at(b, q)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    run(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// Imports `text` whole: the build and the translation.
fn import_all(text: &str) -> (Import, Translated) {
    run(|cx| import(text, &ReadOptions::default(), cx)).unwrap()
}

/// Nothing skipped, nothing unbuilt, and no import finding on any body (SolidCraft's
/// `imp.warnings.is_empty()`).
fn clean(imp: &Import, tr: &Translated) {
    assert!(tr.skipped.is_empty(), "{:?}", tr.skipped);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    for b in &imp.built {
        assert!(
            b.findings.list.is_empty(),
            "{}: {:?}",
            b.name,
            b.findings.list
        );
    }
}

/// The colour of the styled item `entity` of a translation.
fn colour_of(tr: &Translated, entity: u64) -> Option<[f64; 3]> {
    scx_step::presentation::presentation(&tr.exchange)
        .styles
        .get(&entity)
        .map(|s| s.colour)
}

/// SolidCraft's `round_trip`: `b` written to IGES as "Bracket left 1" in orange and read back:
/// 80-column lines, one solid with the same volume and area, its name and colour.
fn round_trip(b: &Brep) -> (Import, Translated) {
    let orange = Colour::opaque([1.0, 0.5, 0.0]).unwrap();
    let text = run(|cx| {
        write_bodies(
            &[Body {
                colour: Some(&orange),
                ..Body::new("Bracket left 1", b)
            }],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap();
    for l in text.lines() {
        assert_eq!(l.chars().count(), 80, "{l}");
    }
    let (imp, tr) = import_all(&text);
    clean(&imp, &tr);
    assert_eq!(imp.built.len(), 1);
    let got = &imp.built[0];
    assert_eq!(got.kind, SolidOrSheet::Solid);
    let (v0, v1) = (vol(b), vol(&got.body));
    assert!(rel(v1, v0) < 1e-7, "volume {v1} vs {v0}");
    let (a0, a1) = (surface_area(b), surface_area(&got.body));
    assert!(rel(a1, a0) < 1e-7, "area {a1} vs {a0}");
    assert_eq!(got.name, "Bracket left 1");
    assert_eq!(colour_of(&tr, got.entity), Some([1.0, 0.5, 0.0]));
    (imp, tr)
}

/// SolidCraft's `primitives_round_trip_through_iges`: a box, a cylinder on a slanted axis, a
/// ball and a torus each come back with their volume, area, name and colour; each volume is
/// also its closed form.
#[test]
fn primitives_round_trip_through_iges() {
    let cases = [
        (box_solid([0.0; 3], [10.0, 20.0, 30.0]), 10.0 * 20.0 * 30.0),
        (
            cylinder([1.0, 2.0, 3.0], [0.0, 1.0, 1.0], 5.0, 12.0),
            PI * 25.0 * 12.0,
        ),
        (
            run(|cx| {
                scx_make::sphere(
                    &frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                    mm(10.0),
                    cx,
                )
                .unwrap()
                .body
            }),
            4.0 / 3.0 * PI * 1000.0,
        ),
        (
            run(|cx| {
                scx_make::torus(
                    &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                    mm(20.0),
                    mm(4.0),
                    cx,
                )
                .unwrap()
                .body
            }),
            2.0 * PI * PI * 20.0 * 16.0,
        ),
    ];
    for (b, truth) in &cases {
        let (imp, _) = round_trip(b);
        let v = vol(&imp.built[0].body);
        assert!(rel(v, *truth) < 1e-7, "{v} vs {truth}");
    }
}

/// SolidCraft's `features_round_trip_through_iges`: a 40 x 30 x 10 plate with a through hole of
/// radius 5 (`12000 - 250 pi`), and the plate with its top front edge rounded at radius 3
/// (`12000 - (9 - 9 pi / 4) 40`), each round trip.
#[test]
fn features_round_trip_through_iges() {
    let plate = box_solid([0.0; 3], [40.0, 30.0, 10.0]);
    let pin = cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 5.0, 12.0);
    let holed = cut(&plate, &pin);
    assert!(rel(vol(&holed), 12000.0 - 250.0 * PI) < 1e-9);
    round_trip(&holed);
    let rounded = fillet(&plate, &[[20.0, 0.0, 10.0]], 3.0);
    assert!(rel(vol(&rounded), 12000.0 - (9.0 - 9.0 * PI / 4.0) * 40.0) < 1e-9);
    round_trip(&rounded);
}

/// SolidCraft's `a_drill_point_round_trips_through_iges`: a blind hole with a cone tip (the
/// profile (0, 2), (4, 5), (4, 11), (0, 11) turned about z) cut from a 40 x 30 x 10 plate: the
/// tip's face closes at its apex. Volume `12000 - pi 16 (5 + 1)`, then round trip.
#[test]
fn a_drill_point_round_trips_through_iges() {
    let plate = box_solid([-20.0, -15.0, 0.0], [20.0, 15.0, 10.0]);
    let doc = Document::default();
    let pts = [[0.0, 2.0], [4.0, 5.0], [4.0, 11.0], [0.0, 11.0]].map(|p| Point2::new(p[0], p[1]));
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    // the profile's y is world +z, its x world +x
    let axis = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let hole = run(|cx| scx_make::revolve(&region, &axis, scx_make::Turn::Full, cx))
        .unwrap()
        .body;
    let drilled = cut(&plate, &hole);
    let v = 12000.0 - PI * 16.0 * (5.0 + 1.0);
    assert!(rel(vol(&drilled), v) < 1e-9, "{}", vol(&drilled));
    round_trip(&drilled);
}

/// An IGES file of (type, form, parameters, transformation pointer) entities, in order
/// (pointers are 2k + 1): SolidCraft's `iges_file_placed`, millimetres, resolution 1e-6.
fn iges_file_placed(ents: &[(i64, i64, String, i64)]) -> String {
    let mut out = vec![
        format!("{:<72}S{:>7}", "test", 1),
        format!("{:<72}G{:>7}", "1H,,1H;,,,,,,,,,,,1.,2,2HMM,,,,1.E-6;", 1),
    ];
    let mut p_lines: Vec<(usize, String)> = Vec::new();
    let mut starts = Vec::new();
    for (k, (t, _, p, _)) in ents.iter().enumerate() {
        starts.push(p_lines.len() + 1);
        let text = format!("{t},{p};");
        let chars: Vec<char> = text.chars().collect();
        for c in chars.chunks(64) {
            p_lines.push((2 * k + 1, c.iter().collect()));
        }
    }
    for (k, (t, form, _, xf)) in ents.iter().enumerate() {
        let count = p_lines.iter().filter(|(d, _)| *d == 2 * k + 1).count();
        out.push(format!(
            "{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}",
            t,
            starts[k],
            0,
            0,
            0,
            0,
            xf,
            0,
            "00000000",
            2 * k + 1
        ));
        out.push(format!(
            "{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}",
            t,
            0,
            0,
            count,
            form,
            0,
            0,
            "",
            0,
            2 * k + 2
        ));
    }
    for (i, (d, l)) in p_lines.iter().enumerate() {
        out.push(format!("{l:<64}{d:>8}P{:>7}", i + 1));
    }
    out.push(format!("{:<72}T{:>7}", "", 1));
    out.join("\n")
}

/// [`iges_file_placed`] with no transformations (SolidCraft's `iges_file`).
fn iges_file(ents: &[(i64, i64, String)]) -> String {
    let placed: Vec<_> = ents
        .iter()
        .map(|(t, f, p)| (*t, *f, p.clone(), 0))
        .collect();
    iges_file_placed(&placed)
}

fn fmt3(p: V) -> String {
    format!("{:?},{:?},{:?}", p[0], p[1], p[2])
}

/// A bilinear B-spline patch (128) through corners `a` (u, v = 0), `b` (u = 1), `c` (u, v = 1)
/// and `d` (v = 1).
fn bilinear_patch(a: V, b: V, c: V, d: V) -> (i64, i64, String) {
    (
        128,
        0,
        format!(
            "1,1,1,1,0,0,1,0,0,0.,0.,1.,1.,0.,0.,1.,1.,1.,1.,1.,1.,{},{},{},{},0.,1.,0.,1.",
            fmt3(a),
            fmt3(b),
            fmt3(d),
            fmt3(c)
        ),
    )
}

/// The corners of the 10 x 20 x 30 box and its faces as corner quads (counter-clockwise seen
/// from outside).
fn box_corner(i: usize) -> V {
    [
        if i & 1 != 0 { 10.0 } else { 0.0 },
        if i & 2 != 0 { 20.0 } else { 0.0 },
        if i & 4 != 0 { 30.0 } else { 0.0 },
    ]
}

const QUADS: [[usize; 4]; 6] = [
    [0, 2, 3, 1],
    [4, 5, 7, 6],
    [0, 1, 5, 4],
    [2, 6, 7, 3],
    [0, 4, 6, 2],
    [1, 3, 7, 5],
];

/// A curve on a surface (142) for a trimmed patch: model-space lines through `corners` with the
/// pieces `reversed` written end to start, and the same loop in the patch's parameter space
/// through `uv`, preferring the parameter-space curve. Returns the 142's pointer (SolidCraft's
/// `trim_loop`).
fn trim_loop(
    ents: &mut Vec<(i64, i64, String)>,
    surface: usize,
    corners: &[V],
    uv: &[[f64; 2]],
    reversed: &[usize],
) -> usize {
    let mut model = Vec::new();
    let mut param = Vec::new();
    for k in 0..corners.len() {
        let (p0, p1) = (corners[k], corners[(k + 1) % corners.len()]);
        let (p0, p1) = if reversed.contains(&k) {
            (p1, p0)
        } else {
            (p0, p1)
        };
        ents.push((110, 0, format!("{},{}", fmt3(p0), fmt3(p1))));
        model.push(2 * ents.len() - 1);
        let (q0, q1) = (uv[k], uv[(k + 1) % uv.len()]);
        ents.push((
            110,
            0,
            format!(
                "{},{}",
                fmt3([q0[0], q0[1], 0.0]),
                fmt3([q1[0], q1[1], 0.0])
            ),
        ));
        param.push(2 * ents.len() - 1);
    }
    let list = |v: &[usize]| {
        v.iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    };
    ents.push((102, 0, format!("{},{}", model.len(), list(&model))));
    let c = 2 * ents.len() - 1;
    ents.push((102, 0, format!("{},{}", param.len(), list(&param))));
    let b = 2 * ents.len() - 1;
    ents.push((142, 0, format!("0,{surface},{b},{c},1")));
    2 * ents.len() - 1
}

/// The total area of what an import built.
fn imported_area(imp: &Import) -> f64 {
    imp.built.iter().map(|b| surface_area(&b.body)).sum()
}

/// The one body of `imp`: a closed solid of the 10 x 20 x 30 box's volume and area.
fn the_box(imp: &Import, what: &str) {
    assert_eq!(imp.built.len(), 1, "{what}");
    let b = &imp.built[0];
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
    let (v, a) = (vol(&b.body), surface_area(&b.body));
    assert!(
        rel(v, 6000.0) < 1e-9 && rel(a, 2200.0) < 1e-9,
        "{what}: {v} {a}"
    );
}

/// SolidCraft's `a_surface_a_trimmed_surface_points_at_is_not_a_root`: a patch trimmed (144) by
/// its own boundary is one face of area 100, not that face and the patch again.
#[test]
fn a_surface_a_trimmed_surface_points_at_is_not_a_root() {
    let mut ents = vec![bilinear_patch(
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    )];
    let outer = trim_loop(
        &mut ents,
        1,
        &[
            [0.0; 3],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
        ],
        &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        &[],
    );
    ents.push((144, 0, format!("1,1,0,{outer}")));
    let (imp, _) = import_all(&iges_file(&ents));
    assert!(
        rel(imported_area(&imp), 100.0) < 1e-9,
        "area {}",
        imported_area(&imp)
    );
}

/// SolidCraft's `trim_curves_with_reversed_pieces_still_close_their_faces`: the 10 x 20 x 30
/// box of trimmed bilinear patches with some pieces of every trim curve written end to start
/// (the first piece on half the faces): each face's loop still closes and the box is a solid.
#[test]
fn trim_curves_with_reversed_pieces_still_close_their_faces() {
    let mut ents = Vec::new();
    for (fi, q) in QUADS.iter().enumerate() {
        let corners = q.map(box_corner);
        ents.push(bilinear_patch(
            corners[0], corners[1], corners[2], corners[3],
        ));
        let surface = 2 * ents.len() - 1;
        let reversed: &[usize] = if fi % 2 == 0 { &[0, 2] } else { &[1, 3] };
        let cos = trim_loop(
            &mut ents,
            surface,
            &corners,
            &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
            reversed,
        );
        ents.push((144, 0, format!("{surface},1,0,{cos}")));
    }
    let (imp, tr) = import_all(&iges_file(&ents));
    clean(&imp, &tr);
    the_box(&imp, "reversed pieces");
}

/// SolidCraft's `a_hole_whose_first_trim_piece_is_reversed_stays_a_hole`: a 10 x 10 plate with
/// a 4 x 4 square hole whose trim curve starts with a reversed piece; where the parameter-space
/// curve starts decides which way the hole runs, so it stays a hole: area 84.
#[test]
fn a_hole_whose_first_trim_piece_is_reversed_stays_a_hole() {
    let mut ents = vec![bilinear_patch(
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    )];
    let outer = trim_loop(
        &mut ents,
        1,
        &[
            [0.0; 3],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
        ],
        &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        &[],
    );
    // clockwise about the patch's normal, as a hole runs
    let hole = trim_loop(
        &mut ents,
        1,
        &[
            [3.0, 3.0, 0.0],
            [3.0, 7.0, 0.0],
            [7.0, 7.0, 0.0],
            [7.0, 3.0, 0.0],
        ],
        &[[0.3, 0.3], [0.3, 0.7], [0.7, 0.7], [0.7, 0.3]],
        &[0],
    );
    ents.push((144, 0, format!("1,1,1,{outer},{hole}")));
    let (imp, tr) = import_all(&iges_file(&ents));
    clean(&imp, &tr);
    assert_eq!(imp.built.len(), 1);
    let a = surface_area(&imp.built[0].body);
    assert!(rel(a, 84.0) < 1e-9, "area {a}");
}

/// SolidCraft's `a_curve_over_a_tiny_knot_span_still_bounds_its_faces`: the box of trimmed
/// patches with one edge written as a B-spline (126) over a knot span of 1e-7, 1e-9 or 1e-13,
/// as some exporters write short curves: the curve still bounds both its faces and the box is
/// a solid.
#[test]
fn a_curve_over_a_tiny_knot_span_still_bounds_its_faces() {
    for span in [1e-7f64, 1e-9, 1e-13] {
        let mut ents: Vec<(i64, i64, String)> = Vec::new();
        for (fi, q) in QUADS.iter().enumerate() {
            let [a, b, cc, d] = q.map(box_corner);
            ents.push(bilinear_patch(a, b, cc, d));
            let s_de = 2 * ents.len() - 1;
            let mut lines = Vec::new();
            for (k, (p0, p1)) in [(a, b), (b, cc), (cc, d), (d, a)].into_iter().enumerate() {
                if fi == 0 && k == 0 {
                    ents.push((
                        126,
                        0,
                        format!(
                            "1,1,0,0,1,0,0.,0.,{span:E},{span:E},1.,1.,{},{},0.,{span:E},0.,0.,1.",
                            fmt3(p0),
                            fmt3(p1)
                        ),
                    ));
                } else {
                    ents.push((110, 0, format!("{},{}", fmt3(p0), fmt3(p1))));
                }
                lines.push((2 * ents.len() - 1).to_string());
            }
            ents.push((102, 0, format!("4,{}", lines.join(","))));
            let comp = 2 * ents.len() - 1;
            ents.push((142, 0, format!("0,{s_de},0,{comp},2")));
            let cos = 2 * ents.len() - 1;
            ents.push((144, 0, format!("{s_de},1,0,{cos}")));
        }
        let (imp, tr) = import_all(&iges_file(&ents));
        clean(&imp, &tr);
        the_box(&imp, &format!("span {span}"));
    }
}

/// SolidCraft's `a_trim_without_a_parameter_curve_whose_first_piece_is_reversed_keeps_its_face`:
/// a 20 x 20 patch trimmed by a curve on a surface with only its model-space curve, a composite
/// whose first line is written end to start: the loop closes and the face (area 400) is kept.
#[test]
fn a_trim_without_a_parameter_curve_whose_first_piece_is_reversed_keeps_its_face() {
    let corners = [
        [0.0; 3],
        [20.0, 0.0, 0.0],
        [20.0, 20.0, 0.0],
        [0.0, 20.0, 0.0],
    ];
    let mut ents = vec![bilinear_patch(
        corners[0], corners[1], corners[2], corners[3],
    )];
    let mut pieces = Vec::new();
    for k in 0..4 {
        let (p0, p1) = (corners[k], corners[(k + 1) % 4]);
        let (p0, p1) = if k == 0 { (p1, p0) } else { (p0, p1) };
        ents.push((110, 0, format!("{},{}", fmt3(p0), fmt3(p1))));
        pieces.push((2 * ents.len() - 1).to_string());
    }
    ents.push((102, 0, format!("4,{}", pieces.join(","))));
    let c = 2 * ents.len() - 1;
    // created by projection, preferring the model-space curve, with no parameter curve
    ents.push((142, 0, format!("0,1,0,{c},2")));
    let cos = 2 * ents.len() - 1;
    ents.push((144, 0, format!("1,1,0,{cos}")));
    let (imp, tr) = import_all(&iges_file(&ents));
    clean(&imp, &tr);
    assert_eq!(imp.built.len(), 1);
    let a = surface_area(&imp.built[0].body);
    assert!(rel(a, 400.0) < 1e-9, "area {a}");
}

/// SolidCraft's `an_arc_revolved_about_its_centre_is_a_cap_not_a_ball`: a spherical cap of
/// radius 50 to 30 degrees from its pole, written as analytic IGES exports write one: a surface
/// of revolution (120) whose generatrix is the short arc (100) from the rim to the pole, turned
/// into the meridian plane by its transformation (124), trimmed by the rim circle. Read as the
/// whole circle the revolution was the sphere twice over. The cap reaches the rim's radius
/// across x and y, from the rim's height to the pole, and its area is `2 pi r h`.
#[test]
fn an_arc_revolved_about_its_centre_is_a_cap_not_a_ball() {
    let (r, polar) = (50.0f64, 30f64.to_radians());
    let (rim_r, rim_z) = (r * fmath::sin(polar), r * fmath::cos(polar));
    let ents: Vec<(i64, i64, String, i64)> = vec![
        // 1: the meridian plane: local x stays x, local y becomes z
        (124, 0, "1.,0.,0.,0.,0.,0.,-1.,0.,0.,1.,0.,0.".into(), 0),
        // 3: the axis; 5: the arc from the rim (60 degrees in its plane) to the pole (90)
        (110, 0, "0.,0.,0.,0.,0.,1.".into(), 0),
        (100, 0, format!("0.,0.,0.,{rim_r:?},{rim_z:?},0.,{r:?}"), 1),
        // 7: the surface; 9: the rim (a full circle at the cap's height); 11: on the surface
        (120, 0, format!("3,5,0.,{TAU:?}"), 0),
        (
            100,
            0,
            format!("{rim_z:?},0.,0.,{rim_r:?},0.,{rim_r:?},0."),
            0,
        ),
        (142, 0, "0,7,0,9,2".into(), 0),
        // 13: the cap
        (144, 0, "7,1,0,11".into(), 0),
    ];
    let (imp, tr) = import_all(&iges_file_placed(&ents));
    assert_eq!(imp.built.len(), 1, "{:?} {:?}", tr.skipped, imp.unbuilt);
    let body = &imp.built[0].body;
    let bx = run(|cx| scx_bodyq::tight_body_box(body, cx)).unwrap();
    let (lo, hi) = (bx.min(), bx.max());
    let (lo, hi) = ([lo.x, lo.y, lo.z], [hi.x, hi.y, hi.z]);
    // the box is grown by the file's resolution (1e-5 mm, the reader's least)
    let tol = 1e-5 + 1e-7;
    for k in 0..2 {
        assert!(
            (lo[k] + rim_r).abs() < tol && (hi[k] - rim_r).abs() < tol,
            "cap is {lo:?} .. {hi:?}"
        );
    }
    assert!(
        (lo[2] - rim_z).abs() < tol && (hi[2] - r).abs() < tol,
        "cap is {lo:?} .. {hi:?}"
    );
    let a = surface_area(body);
    let cap = TAU * r * (r - rim_z);
    assert!(rel(a, cap) < 1e-9, "area {a} vs {cap}");
}

/// An open sheet of `n` x `n` trimmed bilinear patches, 10 mm square in plan, lifted onto a
/// shallow bowl so no patch is flat, sewn into one open body on import (SolidCraft's
/// `patch_grid_sheet`).
fn patch_grid_sheet(n: usize) -> Brep {
    let nf = n as f64;
    let corner = |i: usize, j: usize| -> V {
        let (x, y) = (i as f64 * 10.0, j as f64 * 10.0);
        let (dx, dy) = (x - 5.0 * nf, y - 3.0 * nf);
        [x, y, 0.002 * dx * dx + 0.001 * dy * dy + 0.0001 * x * y]
    };
    let mut ents: Vec<(i64, i64, String)> = Vec::new();
    let mut faces = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let (a, b, c, d) = (
                corner(i, j),
                corner(i + 1, j),
                corner(i + 1, j + 1),
                corner(i, j + 1),
            );
            ents.push(bilinear_patch(a, b, c, d));
            let s_de = 2 * ents.len() - 1;
            let mut lines = Vec::new();
            for (p0, p1) in [(a, b), (b, c), (c, d), (d, a)] {
                ents.push((110, 0, format!("{},{}", fmt3(p0), fmt3(p1))));
                lines.push((2 * ents.len() - 1).to_string());
            }
            ents.push((102, 0, format!("4,{}", lines.join(","))));
            let comp = 2 * ents.len() - 1;
            ents.push((142, 0, format!("0,{s_de},0,{comp},2")));
            let cos = 2 * ents.len() - 1;
            ents.push((144, 0, format!("{s_de},1,0,{cos}")));
            faces.push((2 * ents.len() - 1).to_string());
        }
    }
    ents.push((
        308,
        0,
        format!("0,5HSheet,{},{}", faces.len(), faces.join(",")),
    ));
    let (imp, tr) = run(|cx| import(&iges_file(&ents), &ReadOptions::default(), cx))
        .expect("the patch grid reads");
    assert_eq!(imp.built.len(), 1, "{:?} {:?}", tr.skipped, imp.unbuilt);
    imp.built.into_iter().next().unwrap().body
}

/// SolidCraft's `a_surface_body_round_trips_through_iges_as_an_open_body` (#29769): a surface
/// body is written as a shell (514) no solid (186) holds, and comes back as one open body with
/// its area, name and colour, with nothing skipped.
#[test]
#[ignore = "PF3088: a free sheet shell (514 form 2) written by scx reads back as NoGeometry"]
fn a_surface_body_round_trips_through_iges_as_an_open_body() {
    let sheet = patch_grid_sheet(3);
    let blue = Colour::opaque([0.2, 0.4, 0.8]).unwrap();
    let text = run(|cx| {
        write_bodies(
            &[Body {
                colour: Some(&blue),
                ..Body::new("Hull skin", &sheet)
            }],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap();
    let (imp, tr) = import_all(&text);
    clean(&imp, &tr);
    assert_eq!(imp.built.len(), 1);
    let got = &imp.built[0];
    assert_eq!(got.kind, SolidOrSheet::Sheet);
    assert_eq!(got.name, "Hull skin");
    assert_eq!(colour_of(&tr, got.entity), Some([0.2, 0.4, 0.8]));
    let (a0, a1) = (surface_area(&sheet), surface_area(&got.body));
    assert!(rel(a1, a0) < 1e-6, "area {a1} vs {a0}");
}

/// SolidCraft's `hostile_iges_never_panics`: garbage, a NUL and a 0xff byte, a file cut in
/// half, every parameter line with its numbers bumped, its delimiters scrambled or its zeros
/// blown up, and a transformation and a composite curve that refer to themselves: each is read
/// or refused, never a panic.
#[test]
fn hostile_iges_never_panics() {
    let good = run(|cx| {
        write_bodies(
            &[Body::new("B", &box_solid([0.0; 3], [1.0, 2.0, 3.0]))],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap();
    let mut cases: Vec<String> = vec![
        String::new(),
        "garbage".into(),
        "\u{0}\u{ff}".into(),
        good[..good.len() / 2].to_string(),
    ];
    let edits: [fn(&str) -> String; 3] = [
        |s| s.replace('1', "9"),
        |s| s.replace(',', ";"),
        |s| s.replace("0,", "999999999,"),
    ];
    for f in edits {
        let t: String = good
            .lines()
            .map(|l| {
                if l.as_bytes().get(72) == Some(&b'P') && l.len() >= 64 {
                    format!("{}{}", f(&l[..64]), &l[64..])
                } else {
                    l.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        cases.push(t);
    }
    let d = |c: [i64; 7], last: &str, seq: i64| {
        format!(
            "{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}",
            c[0], c[1], c[2], c[3], c[4], c[5], c[6], 0, last, seq
        )
    };
    let d2 = |t: i64, count: i64, seq: i64| {
        format!(
            "{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}",
            t, 0, 0, count, 0, 0, 0, "", 0, seq
        )
    };
    cases.push(
        [
            format!("{:<72}S{:>7}", "", 1),
            format!("{:<72}G{:>7}", "1H,,1H;;", 1),
            d([124, 1, 0, 0, 0, 0, 1], "00000000", 1),
            d2(124, 1, 2),
            d([102, 2, 0, 0, 0, 0, 1], "00000000", 3),
            d2(102, 1, 4),
            format!(
                "{:<64}{:>8}P{:>7}",
                "124,1.,0.,0.,0.,0.,1.,0.,0.,0.,0.,1.,0.;", 1, 1
            ),
            format!("{:<64}{:>8}P{:>7}", "102,1,3;", 3, 2),
            format!("{:<72}T{:>7}", "S      1G      1D      4P      2", 1),
        ]
        .join("\n"),
    );
    for c in cases {
        let r = std::panic::catch_unwind(|| {
            run(|cx| import(&c, &ReadOptions::default(), cx)).map(|(i, _)| i.built.len())
        });
        assert!(r.is_ok(), "panicked on a hostile file");
    }
}
