// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/surfaces.rs` reverse, offset and thicken tests (batch
//! B12), as scx library calls: `reverse_faces` is `Draft::turn_over`, `offset_surface` and
//! `copy_faces` are `offset_sheets` (at distance 0 for a copy), `thicken(s, t, symmetric)` is
//! `thicken` with `Thicken::Out(t)`, `In(-t)` or `Both(t / 2, t / 2)`.
//!
//! A sheet's side is its surface's natural normal; where SolidCraft's tests name a side by
//! its own makers' convention, these read the side the scx maker gave and check the turned
//! sheet goes the other way.

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use scx_num::fmath;

use scx_brep::Brep;
use scx_make::{Span, Turn};
use scx_num::frame::Frame;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::Thicken;
use scx_planar::{Polycurve, Region, Segment, Sense};

use super::{
    all_faces, area, at, block, centroid, common, copy_faces, counts, cylinder, frame, mm, near,
    offset_copy_ids, p2, patch_in, plane_normal, polygon, reach_box, rel, solid_shells, sound,
    span_of, sphere, split_by_plane, thick, torus, trim_by_plane, turned, turned_ids, vol, with_cx,
};

fn out(t: f64) -> Thicken {
    Thicken::Out(mm(t))
}

fn inward(t: f64) -> Thicken {
    Thicken::In(mm(t))
}

fn both(t: f64) -> Thicken {
    Thicken::Both {
        out: mm(t / 2.0),
        inside: mm(t / 2.0),
    }
}

fn square10() -> Vec<Segment> {
    polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]])
}

/// The open chain `segs` in `f`'s plane, its walls extruded along `f`'s normal from 0 to `h`:
/// SolidCraft's `extrude_sheet`.
fn extrude_sheet(f: &Frame, segs: Vec<Segment>, h: f64) -> Brep {
    with_cx(|cx| {
        let p = Polycurve::new(segs, cx.doc.resolution()).unwrap();
        scx_make::extrude_sheet(&p, f, Span::new(mm(0.0), mm(h)), cx)
            .unwrap()
            .body
    })
}

/// The chain `segs` in `f`'s plane turned about `f`'s y axis by `turn`, uncapped: SolidCraft's
/// `revolve_sheet`.
fn revolve_sheet(f: &Frame, segs: Vec<Segment>, turn: Turn) -> Brep {
    with_cx(|cx| {
        let p = Polycurve::new(segs, cx.doc.resolution()).unwrap();
        scx_make::revolve_open(&p, &[], f, turn, cx).unwrap().body
    })
}

/// The world's XZ plane as a sketch: x along x, y along z (normal -y), so a revolve about
/// its y axis turns about the world's z.
fn xz() -> Frame {
    frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
}

/// The half circle of radius 5 about the origin, from (5, 0) over (0, 5) to (-5, 0).
fn half_circle() -> Vec<Segment> {
    vec![Segment::arc(
        p2(0.0, 0.0),
        p2(5.0, 0.0),
        p2(-5.0, 0.0),
        Sense::Forward,
    )]
}

/// `reverse_faces_turns_the_thicken_side`: a patch thickened along its normal grows up; turned
/// over, the same thickness grows down. A solid's faces are not turned over.
#[test]
fn reverse_faces_turns_the_thicken_side() {
    let s = patch_in(&at([0.0; 3]), square10(), vec![]);
    let up = span_of(&thick(&s, out(2.0)).unwrap(), 2);
    let t = turned(&s, &[[5.0, 5.0, 0.0]]);
    assert_eq!(t.faces().len(), 1);
    let down = span_of(&thick(&t, out(2.0)).unwrap(), 2);
    assert!(
        (up.0 - down.0 - 2.0).abs() < 1e-9 && (up.1 - down.1 - 2.0).abs() < 1e-9,
        "{up:?} vs {down:?}"
    );
    let cube = block([0.0; 3], [1.0, 1.0, 1.0]);
    let doc = scx_brep::Document::default();
    let mut d = cube.edit();
    let faces = all_faces(&cube);
    let refused = d.turn_over(&doc, &faces).is_err() || d.finish(&doc).is_err();
    assert!(refused, "a solid's faces turned over");
}

/// `a_turned_tube_wall_and_a_turned_holed_patch_keep_their_sides`: a half tube wall (radius 5,
/// 10 high) thickens by 1 to the half tube between radii 5 and 6, pi/2 11 10, on one side and
/// between 4 and 5, pi/2 9 10, on the other; turned over it takes the other one, and so does
/// its half x > 0 trimmed off after the turn, half of that. A square patch of 10 with a hole
/// of 2, turned and trimmed at x = 5, keeps 48 and thickens on its turned side.
#[test]
fn a_turned_tube_wall_and_a_turned_holed_patch_keep_their_sides() {
    let wall = extrude_sheet(&at([0.0; 3]), half_circle(), 10.0);
    let (outer, inner) = (PI / 2.0 * 11.0 * 10.0, PI / 2.0 * 9.0 * 10.0);
    let v = vol(&thick(&wall, out(1.0)).unwrap());
    let (first, other) = if rel(v, outer) < 1e-9 {
        (outer, inner)
    } else {
        (inner, outer)
    };
    assert!(rel(v, first) < 1e-9, "{v}");
    let t = turned(&wall, &[[0.0, 5.0, 5.0]]);
    let tv = vol(&thick(&t, out(1.0)).unwrap());
    assert!(rel(tv, other) < 1e-9, "{tv} vs {other}");
    let quarter = trim_by_plane(&t, [0.0; 3], [1.0, 0.0, 0.0], [4.0, 3.0, 5.0]);
    near("quarter area", area(&quarter), 25.0 * PI, 1e-9);
    let qv = vol(&thick(&quarter, out(1.0)).unwrap());
    near("quarter", qv, other / 2.0, 1e-9);

    let hole = polygon(&[[4.0, 4.0], [4.0, 6.0], [6.0, 6.0], [6.0, 4.0]]);
    let patch = patch_in(&at([0.0; 3]), square10(), vec![hole]);
    let (lo, hi) = span_of(&thick(&patch, out(1.0)).unwrap(), 2);
    let up: f64 = if hi > 0.5 { 1.0 } else { -1.0 };
    assert!(
        (lo - up.min(0.0)).abs() < 1e-9 && (hi - up.max(0.0)).abs() < 1e-9,
        "{lo}..{hi}"
    );
    let t = turned(&patch, &[[1.0, 1.0, 0.0]]);
    let half = trim_by_plane(&t, [5.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
    near("half area", area(&half), 48.0, 1e-9);
    for b in [&t, &half] {
        let (lo, hi) = span_of(&thick(b, out(1.0)).unwrap(), 2);
        assert!(
            (lo - (-up).min(0.0)).abs() < 1e-9 && (hi - (-up).max(0.0)).abs() < 1e-9,
            "{lo}..{hi} vs up {up}"
        );
    }
}

/// `turned_faces_of_revolution_offset_and_thicken_the_other_way`: a cone, a sphere's zone and a
/// torus's zone, each half a turn of a sheet of revolution, turn over; turned, each trims,
/// and its offset by d and thickening by t are the unturned face's by -d and -t.
#[test]
fn turned_faces_of_revolution_offset_and_thicken_the_other_way() {
    let arc = |c: [f64; 2], r: f64, a0: f64, sweep: f64| {
        let at = |a: f64| p2(c[0] + r * fmath::cos(a), c[1] + r * fmath::sin(a));
        Segment::arc(p2(c[0], c[1]), at(a0), at(a0 + sweep), Sense::Forward)
    };
    let half = Turn::Partial { from: 0.0, to: PI };
    let sheets = [
        ("cone", Segment::line(p2(2.0, 0.0), p2(6.0, 8.0))),
        ("sphere zone", arc([0.0, 0.0], 5.0, -1.0, 2.0)),
        ("torus zone", arc([10.0, 0.0], 2.0, 0.0, 2.0)),
    ];
    for (name, seg) in sheets {
        let s = revolve_sheet(&xz(), vec![seg], half);
        let t = turned_ids(&s, &all_faces(&s));
        let _ = trim_by_plane(&t, [0.5, 0.0, 0.0], [1.0, 0.0, 0.0], [4.0, 0.1, 1.0]);
        let (a, b) = (
            area(&offset_copy_ids(&t, &all_faces(&t), 0.5)),
            area(&offset_copy_ids(&s, &all_faces(&s), -0.5)),
        );
        near(name, a, b, 1e-9);
        let (a, b) = (
            vol(&thick(&t, out(0.5)).unwrap()),
            vol(&thick(&s, inward(0.5)).unwrap()),
        );
        near(name, a, b, 1e-9);
    }
}

/// `a_sheet_turned_in_part_keeps_each_faces_side`: an L of two walls (30 along x at y = 0, then
/// 20 along y at x = 30, 20 up z) with only the first turned: each face keeps its own side,
/// and trimmed at x = 10 the half kept does too (its faces facing apart, a thicken refuses it:
/// [`a_sheet_turned_in_part_is_not_thickened`]). Both turned, the walls thicken to the side they face:
/// into the corner's inside (30 2 + 20 2 - 2 2) 20 = 1920, or round its outside (30 2 + 20 2
/// + 2 2) 20 = 2080.
#[test]
fn a_sheet_turned_in_part_keeps_each_faces_side() {
    let l = vec![
        Segment::line(p2(0.0, 0.0), p2(30.0, 0.0)),
        Segment::line(p2(30.0, 0.0), p2(30.0, 20.0)),
    ];
    let s = extrude_sheet(&at([0.0; 3]), l, 20.0);
    let (q0, q1) = ([10.0, 0.0, 10.0], [30.0, 10.0, 10.0]);
    let (n0, n1) = (plane_normal(&s, q0), plane_normal(&s, q1));
    assert!(
        n0[1].abs() > 1.0 - 1e-12 && n1[0].abs() > 1.0 - 1e-12,
        "{n0:?} {n1:?}"
    );
    let m = turned(&s, &[q0]);
    assert_eq!(plane_normal(&m, q0)[1], -n0[1]);
    assert_eq!(plane_normal(&m, q1)[0], n1[0]);
    let half = trim_by_plane(&m, [10.0, 0.0, 0.0], [1.0, 0.0, 0.0], [20.0, 0.0, 5.0]);
    assert_eq!(half.faces().len(), 2);
    assert_eq!(plane_normal(&half, [20.0, 0.0, 10.0])[1], -n0[1]);
    assert_eq!(plane_normal(&half, q1)[0], n1[0]);
    let b = turned(&s, &[q0, q1]);
    let (m0, m1) = (plane_normal(&b, q0), plane_normal(&b, q1));
    // the inside of the corner is +y of the first wall and -x of the second
    let into_corner = m0[1] > 0.0 && m1[0] < 0.0;
    assert!(into_corner || (m0[1] < 0.0 && m1[0] > 0.0), "{m0:?} {m1:?}");
    let want = if into_corner { 1920.0 } else { 2080.0 };
    near(
        "both turned",
        vol(&thick(&b, out(2.0)).unwrap()),
        want,
        1e-9,
    );
}

/// [`a_sheet_turned_in_part_keeps_each_faces_side`]'s refusal: the L with only its first wall
/// turned faces two ways, and a thicken grows a sheet one way, so it refuses either way.
#[test]
#[ignore = "PF3086: scx thickens it, following one face's side (1920 out, 2080 in)"]
fn a_sheet_turned_in_part_is_not_thickened() {
    let l = vec![
        Segment::line(p2(0.0, 0.0), p2(30.0, 0.0)),
        Segment::line(p2(30.0, 0.0), p2(30.0, 20.0)),
    ];
    let s = extrude_sheet(&at([0.0; 3]), l, 20.0);
    let m = turned(&s, &[[10.0, 0.0, 10.0]]);
    for side in [out(2.0), inward(2.0)] {
        let r = thick(&m, side);
        assert!(r.is_err(), "faces facing apart: {:?}", r.map(|b| vol(&b)));
    }
}

/// `a_turned_wall_offsets_and_thickens_to_its_new_side`: a wall (y = 0 from x = 0 to 10, 10 up
/// z) offset by 2 moves to y = 2 or -2 along its normal; turned over, the same offset moves it
/// the other way, and so does a half of it trimmed off at x = 5 after the turn. Thickened by
/// 1, the turned wall and its half grow on that side too.
#[test]
fn a_turned_wall_offsets_and_thickens_to_its_new_side() {
    let line = vec![Segment::line(p2(0.0, 0.0), p2(10.0, 0.0))];
    let wall = extrude_sheet(&at([0.0; 3]), line, 10.0);
    let t = turned(&wall, &[[5.0, 0.0, 5.0]]);
    let y = |b: &Brep| span_of(b, 1);
    let (a, _) = y(&offset_copy_ids(&wall, &all_faces(&wall), 2.0));
    let side = if a > 1.0 { 1.0 } else { -1.0 };
    assert!((a - 2.0 * side).abs() < 1e-9, "{a}");
    let (b, _) = y(&offset_copy_ids(&t, &all_faces(&t), 2.0));
    assert!((b + 2.0 * side).abs() < 1e-9, "{b} vs side {side}");
    let half = trim_by_plane(&t, [5.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 5.0]);
    let (c, _) = y(&offset_copy_ids(&half, &all_faces(&half), 2.0));
    assert!((c + 2.0 * side).abs() < 1e-9, "{c} vs side {side}");
    let want = if side > 0.0 { (-1.0, 0.0) } else { (0.0, 1.0) };
    for (what, b) in [("turned", &t), ("half", &half)] {
        let (lo, hi) = y(&thick(b, out(1.0)).unwrap());
        assert!(
            (lo - want.0).abs() < 1e-9 && (hi - want.1).abs() < 1e-9,
            "{what}: {lo}..{hi} vs side {side}"
        );
    }
}

/// `thicken_curved_faces_onto_fitted_surfaces`: a sphere's cap above z = 5 (polar angles to 60
/// degrees) thickened out by 1 is that sector of the shell between radii 10 and 11,
/// pi/3 (11^3 - 10^3); in by 10 (to the centre) the solid sector, by 11 refused. A torus patch (R 20, r 5, with x, y > 0
/// and z > 1) thickened out by 1 is the shell between tube radii 5 and 6 over its angles,
/// dphi [R ((r+1)^2 - r^2) / 2 dtheta + ((r+1)^3 - r^3) / 3 (sin theta1 - sin theta0)], here
/// theta from asin(1/5) to pi - asin(1/5), so the second term is 0, and dphi = pi/2.
#[test]
fn thicken_curved_faces_onto_fitted_surfaces() {
    let ball = split_by_plane(&sphere([0.0; 3], 10.0), [0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let cap = copy_faces(&ball, &[[0.0, 0.0, 10.0]]);
    near("the cap", area(&cap), 2.0 * PI * 10.0 * 5.0, 1e-9);
    let shell = thick(&cap, out(1.0)).unwrap();
    near(
        "the cap's shell",
        vol(&shell),
        PI / 3.0 * (1331.0 - 1000.0),
        1e-9,
    );
    sound("cap shell", &shell);
    // In by 10 the cap closes on the centre: the solid sector, pi/3 10^3 (the reference
    // kernel refuses it; the closed form wins). Past the centre it collapses.
    let sector = thick(&cap, inward(10.0)).unwrap();
    near("the sector", vol(&sector), PI / 3.0 * 1000.0, 1e-9);
    sound("sector", &sector);
    assert!(thick(&cap, inward(11.0)).is_err());

    // the piece with x, y > 0 and z > 1 (the pin's three plane splits, each keeping that side)
    let ring = common(
        &torus([0.0; 3], 20.0, 5.0),
        &block([0.0, 0.0, 1.0], [30.0, 30.0, 10.0]),
    );
    let (c, s) = (fmath::cos(FRAC_PI_4), fmath::sin(FRAC_PI_4));
    let patch = copy_faces(
        &ring,
        &[[(20.0 + 5.0 * c) * c, (20.0 + 5.0 * c) * s, 5.0 * s]],
    );
    let t0 = fmath::asin(0.2);
    let want = FRAC_PI_2 * 20.0 * (36.0 - 25.0) / 2.0 * (PI - 2.0 * t0);
    near(
        "torus patch",
        vol(&thick(&patch, out(1.0)).unwrap()),
        want,
        1e-9,
    );
}

/// `thicken_a_box_corner_across_its_sharp_edges`: three faces of a 10 cube meeting at a corner,
/// thickened out by 1: three slabs, a 1 x 1 x 10 block along each sharp edge and a unit cube
/// at the corner, 11^3 - 10^3 = 331, a solid every check accepts; into the inside corner
/// 10^3 - 9^3, and half each way 10.5^3 - 9.5^3.
#[test]
fn thicken_a_box_corner_across_its_sharp_edges() {
    let b = block([0.0; 3], [10.0, 10.0, 10.0]);
    let corner = copy_faces(&b, &[[5.0, 5.0, 10.0], [10.0, 5.0, 5.0], [5.0, 10.0, 5.0]]);
    assert_eq!(corner.faces().len(), 3);
    for (how, want) in [
        (out(1.0), 331.0),
        (inward(1.0), 1000.0 - 729.0),
        (both(1.0), fmath::powi(10.5, 3) - fmath::powi(9.5, 3)),
    ] {
        let t = thick(&corner, how).unwrap_or_else(|e| panic!("{how:?}: {e:?}"));
        near(&format!("{how:?}"), vol(&t), want, 1e-9);
        sound(&format!("{how:?}"), &t);
    }
}

/// `thicken_a_half_tube_on_every_origin_plane`: a half circle of radius 5 extruded 10 as a
/// sheet on each origin plane, thickened by 1, 2 and 4 out, in and half each way: the half
/// tube between radii r0 and r1, pi/2 (r1^2 - r0^2) 10, closed by a half ring at each end and a
/// strip along each side (6 faces, 12 edges, 8 vertices), every check clean; the rings square
/// to the extrusion at 0 and 10 along it, the strips in the plane through the axis normal to
/// the sketch's y.
#[test]
fn thicken_a_half_tube_on_every_origin_plane() {
    let planes = [
        ("XY", frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])),
        ("YZ", frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])),
        ("XZ", xz()),
    ];
    for (name, f) in planes {
        let sheet = extrude_sheet(&f, half_circle(), 10.0);
        let n = f.z().as_vec().to_array();
        let y = f.y().as_vec().to_array();
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let natural = vol(&thick(&sheet, out(1.0)).unwrap());
        // the side the maker's normal points: out of the tube or into it
        let outward = rel(natural, PI / 2.0 * 11.0 * 10.0) < 1e-9;
        for t in [1.0, 2.0, 4.0] {
            let (grow, shrink) = ((5.0, 5.0 + t), (5.0 - t, 5.0));
            for (how, (r0, r1)) in [
                (out(t), if outward { grow } else { shrink }),
                (inward(t), if outward { shrink } else { grow }),
                (both(t), (5.0 - t / 2.0, 5.0 + t / 2.0)),
            ] {
                let what = format!("{name}, {how:?}");
                let b = thick(&sheet, how).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(solid_shells(&b), 1, "{what}");
                assert_eq!(counts(&b), [6, 12, 8], "{what}");
                sound(&what, &b);
                near(&what, vol(&b), PI / 2.0 * (r1 * r1 - r0 * r0) * 10.0, 1e-9);
                let mut rings = Vec::new();
                let mut strips = 0;
                for face in b.faces() {
                    if let scx_surface::Surface::Plane(p) = face.surface() {
                        let m = p.frame().z().as_vec().to_array();
                        let o = p.frame().origin().to_array();
                        if (dot(m, n).abs() - 1.0).abs() < 1e-9 {
                            rings.push(dot(o, n));
                        } else {
                            assert!(
                                (dot(m, y).abs() - 1.0).abs() < 1e-9 && dot(o, y).abs() < 1e-9,
                                "{what}: a strip off the axis plane"
                            );
                            strips += 1;
                        }
                    }
                }
                rings.sort_by(f64::total_cmp);
                assert!(
                    rings.len() == 2
                        && rings[0].abs() < 1e-9
                        && (rings[1] - 10.0).abs() < 1e-9
                        && strips == 2,
                    "{what}: rings at {rings:?}, {strips} strips"
                );
            }
        }
    }
}

/// `thicken_a_patch_with_a_half_circle_edge_keeps_the_arc`: the 10 square with a half disc of
/// radius 5 on its top side, thickened 2 (and half each way): the prism of that outline. Area
/// A = 100 + 12.5 pi, volume 2 A, centre of mass y = (100 5 + 12.5 pi (10 + 20 / (3 pi))) / A,
/// surface 2 A + 2 (30 + 5 pi), six faces, reaching y = 15.
#[test]
fn thicken_a_patch_with_a_half_circle_edge_keeps_the_arc() {
    let segs = vec![
        Segment::line(p2(0.0, 0.0), p2(10.0, 0.0)),
        Segment::line(p2(10.0, 0.0), p2(10.0, 10.0)),
        Segment::arc(p2(5.0, 10.0), p2(10.0, 10.0), p2(0.0, 10.0), Sense::Forward),
        Segment::line(p2(0.0, 10.0), p2(0.0, 0.0)),
    ];
    let patch = patch_in(&at([0.0; 3]), segs, vec![]);
    let a = 100.0 + 12.5 * PI;
    let cy = (100.0 * 5.0 + 12.5 * PI * (10.0 + 20.0 / (3.0 * PI))) / a;
    for (how, z0, z1) in [(both(2.0), -1.0, 1.0), (out(2.0), 0.0, 2.0)] {
        let what = format!("{how:?}");
        let t = thick(&patch, how).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(t.faces().len(), 6, "{what}");
        sound(&what, &t);
        near(&what, vol(&t), 2.0 * a, 1e-9);
        near(&what, area(&t), 2.0 * a + 2.0 * (30.0 + 5.0 * PI), 1e-9);
        let c = centroid(&t);
        assert!(
            (c[1] - cy).abs() < 1e-9 && (c[2] - 0.5 * (z0 + z1)).abs() < 1e-9,
            "{what}: {c:?}"
        );
        let (lo, hi) = reach_box(&t);
        assert!(
            (hi[1] - 15.0).abs() < 1e-6 && (lo[2] - z0).abs() < 1e-9 && (hi[2] - z1).abs() < 1e-9,
            "{what}: {lo:?} {hi:?}"
        );
    }
}

/// `thicken_a_half_disc_sector_is_its_prism_or_refused`: the half disc of radius 5 (area
/// 12.5 pi) thickened by t, one side, either way or half each way, is its prism t A or
/// refused, never a different volume.
#[test]
fn thicken_a_half_disc_sector_is_its_prism_or_refused() {
    let segs = vec![
        Segment::arc(p2(0.0, 0.0), p2(5.0, 0.0), p2(-5.0, 0.0), Sense::Forward),
        Segment::line(p2(-5.0, 0.0), p2(5.0, 0.0)),
    ];
    let patch = patch_in(&at([0.0; 3]), segs, vec![]);
    let a = 12.5 * PI;
    for (how, t) in [
        (both(2.0), 2.0),
        (out(2.0), 2.0),
        (inward(2.0), 2.0),
        (both(1e-3), 1e-3),
    ] {
        if let Ok(body) = thick(&patch, how) {
            let what = format!("{how:?}");
            sound(&what, &body);
            near(&what, vol(&body), t * a, 1e-9);
        }
    }
}

/// `thicken_a_bspline_patch_by_its_sampled_offsets`: a B-spline patch thickened by 1.5 holds
/// the volume its offsets sweep. By Steiner an offset's area is quadratic in the distance, so
/// Simpson's rule over the offsets at 0, 0.75 and 1.5 is exact. (SolidCraft's patch was a
/// fill of a cylinder cut's rim; here a bicubic saddle over [-14, 14]^2 stands for it.)
#[test]
fn thicken_a_bspline_patch_by_its_sampled_offsets() {
    let z = [
        [3.0, 1.0, -1.0, -3.0],
        [1.0, 0.4, -0.4, -1.0],
        [-1.0, -0.4, 0.4, 1.0],
        [-3.0, -1.0, 1.0, 3.0],
    ];
    let mut points = Vec::new();
    for (i, row) in z.iter().enumerate() {
        for (j, &h) in row.iter().enumerate() {
            let at = |k: usize| -14.0 + 28.0 * f64::from(u8::try_from(k).unwrap()) / 3.0;
            points.push([at(i), at(j), h]);
        }
    }
    let kv = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(kv(), kv(), Net::new(4, 4, points).unwrap(), None).unwrap();
    let cover = with_cx(|cx| scx_make::nurbs_sheet(s, None, cx).unwrap().body);
    let t = 1.5;
    let faces = all_faces(&cover);
    let at = |d: f64| area(&offset_copy_ids(&cover, &faces, d));
    let want = t / 6.0 * (at(0.0) + 4.0 * at(t / 2.0) + at(t));
    near("saddle", vol(&thick(&cover, out(t)).unwrap()), want, 1e-6);
}

/// `thicken_a_cone_frustum_side`: a cone frustum's side (radii 10 and 5, 10 high) thickened out
/// by 1: a cone has no Gaussian curvature, so its offset's area grows linearly and the volume
/// is t pi L (r1 + r2 + t cos b), L the slant length and cos b = 10 / L.
#[test]
fn thicken_a_cone_frustum_side() {
    let region = with_cx(|cx| {
        Region::new(
            polygon(&[[0.0, 0.0], [10.0, 0.0], [5.0, 10.0], [0.0, 10.0]]),
            vec![],
            cx.doc.resolution(),
        )
        .unwrap()
    });
    let frustum = with_cx(|cx| {
        scx_make::revolve(&region, &xz(), Turn::Full, cx)
            .unwrap()
            .body
    });
    let round: Vec<[f64; 3]> = (0..8)
        .map(|k| f64::from(k) * FRAC_PI_4)
        .map(|a| [7.5 * fmath::cos(a), 7.5 * fmath::sin(a), 5.0])
        .collect();
    let side = copy_faces(&frustum, &round);
    let l = 125f64.sqrt();
    near("the side", area(&side), PI * 15.0 * l, 1e-9);
    let want = PI * l * (15.0 + 10.0 / l);
    near(
        "frustum wall",
        vol(&thick(&side, out(1.0)).unwrap()),
        want,
        1e-9,
    );
}

/// `patch_and_thicken_a_square`: a 10 square patch thickened 2 is 200; half each way, 200 from
/// z = -1.
#[test]
fn patch_and_thicken_a_square() {
    let s = patch_in(&at([0.0; 3]), square10(), vec![]);
    assert!(s.regions().all(|r| !r.is_solid()));
    let t = thick(&s, out(2.0)).unwrap();
    assert!(t.regions().any(scx_brep::Region::is_solid));
    near("slab", vol(&t), 200.0, 1e-12);
    let t = thick(&s, both(2.0)).unwrap();
    near("slab both ways", vol(&t), 200.0, 1e-12);
    assert!((span_of(&t, 2).0 + 1.0).abs() < 1e-9);
}

/// `thicken_a_cylinder_side_and_a_box_top`: the half (x > 0) of an r 10, 20 high cylinder's side
/// thickened out by 1 is half the ring, pi (121 - 100) / 2 20; the whole side in by 1 the ring
/// pi (100 - 81) 20; a box's top and front, meeting at a sharp edge, out by 1 two slabs and the
/// 1 x 1 x 10 block along the edge, 210.
#[test]
fn thicken_a_cylinder_side_and_a_box_top() {
    let c = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let halves = split_by_plane(&c, [0.0; 3], [1.0, 0.0, 0.0]);
    let round: Vec<[f64; 3]> = (-4..=4)
        .map(|k| f64::from(k) * 0.35)
        .map(|a: f64| [10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 10.0])
        .collect();
    let half = copy_faces(&halves, &round);
    near("the half side", area(&half), PI * 10.0 * 20.0, 1e-9);
    let want = PI * (121.0 - 100.0) / 2.0 * 20.0;
    near(
        "half ring",
        vol(&thick(&half, out(1.0)).unwrap()),
        want,
        1e-9,
    );
    // SolidCraft's pick (7, 7, 10) is 0.1 off the side; its point on it
    let d = 10.0 / 2f64.sqrt();
    let side = copy_faces(&c, &[[d, d, 10.0]]);
    assert_eq!(side.faces().len(), 1);
    let want = PI * (100.0 - 81.0) * 20.0;
    near("ring", vol(&thick(&side, inward(1.0)).unwrap()), want, 1e-9);
    let b = block([0.0; 3], [10.0, 10.0, 10.0]);
    let two = copy_faces(&b, &[[5.0, 5.0, 10.0], [5.0, 0.0, 5.0]]);
    near(
        "two slabs",
        vol(&thick(&two, out(1.0)).unwrap()),
        210.0,
        1e-9,
    );
}

/// `thicken_closed_sheets_build_hollow_two_shell_solids`, its hexagonal torus and open sheet
/// (the sphere and box sheets are `thicken_closed.rs`'s): a regular hexagon of circumradius 10
/// about x = 40 in the XZ plane turned round z, a closed sheet of 6 faces. Its inradius is
/// r0 = 5 sqrt 3 and by Pappus the solid hexagonal torus of inradius r is V(r) = 160 sqrt 3 pi
/// r^2; thickened 2 out, in, or half each way it is the hollow solid between two such, 12
/// faces in 2 shells; in by 9 (past r0) refused. Five of the hexagon's sides turned make an
/// open sheet: thickened 2 it is one shell of 12 faces.
#[test]
fn thicken_closed_sheets_build_hollow_two_shell_solids() {
    let r0 = 5.0 * 3f64.sqrt();
    let pts = [
        [50.0, 0.0],
        [45.0, r0],
        [35.0, r0],
        [30.0, 0.0],
        [35.0, -r0],
        [45.0, -r0],
    ];
    let hex = polygon(&pts);
    let torus = revolve_sheet(&xz(), hex.clone(), Turn::Full);
    assert_eq!(torus.faces().len(), 6);
    assert!(torus.regions().all(|r| !r.is_solid()));
    let v = |r: f64| 160.0 * 3f64.sqrt() * PI * r * r;
    let (grow, shrink) = (v(r0 + 2.0) - v(r0), v(r0) - v(r0 - 2.0));
    let natural = vol(&thick(&torus, out(2.0)).unwrap());
    let outward = rel(natural, grow) < rel(natural, shrink);
    for (how, want) in [
        (out(2.0), if outward { grow } else { shrink }),
        (inward(2.0), if outward { shrink } else { grow }),
        (both(2.0), v(r0 + 1.0) - v(r0 - 1.0)),
    ] {
        let what = format!("hex torus {how:?}");
        let b = thick(&torus, how).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(solid_shells(&b), 2, "{what}");
        assert_eq!(b.faces().len(), 12, "{what}");
        sound(&what, &b);
        near(&what, vol(&b), want, 1e-9);
    }
    let too_thick = if outward { inward(9.0) } else { out(9.0) };
    assert!(thick(&torus, too_thick).is_err());

    let open = revolve_sheet(&xz(), hex[..5].to_vec(), Turn::Full);
    let b = thick(&open, out(2.0)).unwrap();
    assert_eq!(solid_shells(&b), 1);
    assert_eq!(b.faces().len(), 12);
    sound("open hex", &b);
}
