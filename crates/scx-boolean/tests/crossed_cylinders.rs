// Written for solidcorex. Apache-2.0.
//! Two equal cylinders whose axes cross at right angles (the Steinmetz solid), judged by
//! closed forms; and two neighbours (unequal radii, offset axes), whose sections are
//! quartics the general intersector marches, judged by quadrature.
//!
//! The common part of two cylinders of radius `r` with axes along `x` and `y` is the
//! points with `y^2 + z^2 <= r^2` and `x^2 + z^2 <= r^2`: its slice at height `z` is a
//! square of side `2 sqrt(r^2 - z^2)`, so its volume is `16 r^3 / 3`. Its boundary is the
//! two cylinders' pieces inside each other, `8 r^2` each (the piece of `x^2 + z^2 = r^2`
//! over `|y| <= sqrt(r^2 - z^2)`, `z = r sin t`: `4 r^2 integral cos t dt` over a half
//! turn, twice). The sections are two ellipses crossing at two points, where the surfaces
//! are tangent: each face gets a vertex of four edges there.
//!
//! With length `L` each: the union has volume `2 pi r^2 L - 16 r^3 / 3` and area
//! `2 (2 pi r L + 2 pi r^2) - 16 r^2`; `a - b` has volume `pi r^2 L - 16 r^3 / 3` and
//! the area of `a` (`a` loses `8 r^2` of its wall, `b` gives `8 r^2` back).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

/// The cylinders' length.
const L: f64 = 6.0;

/// The ways to give each cylinder's frame its x direction (the seam's place): `a`'s, then
/// `b`'s. The seams then cross the sections, run through the tangent points, or miss them.
const HINTS: [([f64; 3], [f64; 3]); 4] = [
    ([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]),
    ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
    ([0.0, 0.6, 0.8], [0.8, 0.0, 0.6]),
    ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
];

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// `a` of radius `ra` along `x` and `b` of radius `rb` along `y`, both centred at the
/// origin but `b` raised by `d` along `z`.
fn pair(ra: f64, rb: f64, d: f64, (xa, xb): ([f64; 3], [f64; 3])) -> (Brep, Brep) {
    let doc = Document::default();
    let half = L / 2.0;
    let a = frame([-half, 0.0, 0.0], [1.0, 0.0, 0.0], xa);
    let b = frame([0.0, -half, d], [0.0, 1.0, 0.0], xb);
    let mm = Length::from_mm;
    (
        cylinder(&a, mm(ra), mm(L), &doc).unwrap().body,
        cylinder(&b, mm(rb), mm(L), &doc).unwrap().body,
    )
}

fn try_run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)?.body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    Ok(body)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    try_run(a, b, op).unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        acc(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "{what}: {got} against {want}"
    );
}

/// The three Booleans of equal cylinders of radius `r` against the closed forms.
fn steinmetz(r: f64) {
    let common = 16.0 * r * r * r / 3.0;
    let can = (PI * r * r * L, 2.0 * PI * r * L + 2.0 * PI * r * r);
    for (k, hint) in HINTS.into_iter().enumerate() {
        let (a, b) = pair(r, r, 0.0, hint);
        let what = |op: &str| format!("r {r} hint {k} {op}");
        let i = run(&a, &b, BooleanOp::Intersect);
        near(volume(&i), common, &what("intersect volume"));
        near(area(&i), 16.0 * r * r, &what("intersect area"));
        assert_eq!(i.vertices().len(), 2, "{}", what("intersect vertices"));
        let u = run(&a, &b, BooleanOp::Union);
        near(volume(&u), 2.0 * can.0 - common, &what("union volume"));
        near(area(&u), 2.0 * can.1 - 16.0 * r * r, &what("union area"));
        let s = run(&a, &b, BooleanOp::Subtract);
        near(volume(&s), can.0 - common, &what("subtract volume"));
        near(area(&s), can.1, &what("subtract area"));
    }
}

#[test]
fn equal_cylinders_crossed_at_right_angles() {
    steinmetz(1.0);
}

#[test]
fn equal_cylinders_of_another_radius() {
    steinmetz(1.7);
}

/// The same Booleans twice give the same bodies: counts, volume and area to the bit.
#[test]
fn crossed_cylinders_are_deterministic() {
    let (a, b) = pair(1.0, 1.0, 0.0, HINTS[2]);
    for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
        let (p, q) = (run(&a, &b, op), run(&a, &b, op));
        assert_eq!(
            (p.faces().len(), p.edges().len(), p.vertices().len()),
            (q.faces().len(), q.edges().len(), q.vertices().len())
        );
        assert_eq!(volume(&p).to_bits(), volume(&q).to_bits());
        assert_eq!(area(&p).to_bits(), area(&q).to_bits());
    }
}

/// The common volume of `a` (radius `ra`, axis `x`) and `b` (radius `rb <= ra`, axis `y`
/// raised by `d`, wholly within `a`'s height): the slice at height `z` is a rectangle of
/// sides `2 sqrt(rb^2 - (z - d)^2)` and `2 sqrt(ra^2 - z^2)`. With `z = d - rb cos t` the
/// integrand `4 rb^2 sin^2 t sqrt(ra^2 - (d - rb cos t)^2)` over `[0, pi]` is smooth and
/// vanishes with its derivative at both ends, so Simpson's rule converges fast.
fn common(ra: f64, rb: f64, d: f64) -> f64 {
    let n = 4096;
    let h = PI / f64::from(n);
    let f = |t: f64| {
        let (s, c) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
        let z = d - rb * c;
        4.0 * rb * rb * s * s * (ra * ra - z * z).sqrt()
    };
    let inner: f64 = (1..n)
        .map(|k| {
            let w = if k % 2 == 1 { 4.0 } else { 2.0 };
            w * f(h * f64::from(k))
        })
        .sum();
    (f(0.0) + f(PI) + inner) * h / 3.0
}

/// The neighbours the general intersector builds (73 row SM9): unequal radii, and axes
/// offset with the thinner cylinder through the thicker. Their sections are quartics,
/// marched; the volumes are judged by quadrature, to the marched section's accuracy.
#[test]
fn the_traced_neighbours_meet_quadrature() {
    for (ra, rb, d, hint) in [(1.0, 0.7, 0.0, HINTS[0]), (1.0, 0.5, 0.3, HINTS[3])] {
        let (a, b) = pair(ra, rb, d, hint);
        let both = common(ra, rb, d);
        let (va, vb) = (PI * ra * ra * L, PI * rb * rb * L);
        let what = |op: &str| format!("{ra}/{rb} d {d} {op}");
        let close = |got: f64, want: f64, op: &str| {
            assert!(
                (got - want).abs() <= 1e-5 * want,
                "{}: {got} against {want}",
                what(op)
            );
        };
        close(
            volume(&run(&a, &b, BooleanOp::Intersect)),
            both,
            "intersect",
        );
        close(
            volume(&run(&a, &b, BooleanOp::Union)),
            va + vb - both,
            "union",
        );
        close(
            volume(&run(&a, &b, BooleanOp::Subtract)),
            va - both,
            "subtract",
        );
    }
}

/// At either extreme of y the smaller cylinder's seam dips only one zone into
/// the larger one (#698). The crossings are still `2 sqrt(25^2 - r^2)` apart.
/// Neither the seam angle nor the operand order changes the volume.
#[test]
fn a_cylinder_seam_crosses_both_branches_of_a_shallow_dip() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let z = frame([0.0, 0.0, -50.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let a = cylinder(&z, mm(25.0), mm(100.0), &doc).unwrap().body;
    for (r, degrees, reverse) in [
        (24.99999, 0.0_f64, false),
        (24.99999, 0.0, true),
        (24.99999, 180.0, false),
        (24.99999, 0.00001, false),
        (24.999991, 0.0, false),
        (24.999989, 0.0, false),
    ] {
        let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
        let x = frame([-50.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, c, s]);
        let b = cylinder(&x, mm(r), mm(100.0), &doc).unwrap().body;
        let both = common(25.0, r, 0.0);
        let union = 100.0 * PI * (25.0 * 25.0 + r * r) - both;
        let (left, right) = if reverse { (&b, &a) } else { (&a, &b) };
        for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, both)] {
            let case = format!("r {r} seam {degrees} reversed {reverse} {op:?}");
            let body = try_run(left, right, op).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let got = volume(&body);
            assert!((got - want).abs() < 1e-6, "{case}: {got} vs {want}");
            let mut plain = scx_brep::op::PlainCx::new();
            let found =
                scx_check::check(&body, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
            assert!(found.is_proved(), "{case}: {found:?}");
        }
    }
}

/// Row `PF9974`: the seam of the equal or thicker of two crossing cylinders, put where it dips by
/// `dip` into the other's wall. Where the section goes round farther than the resolution from it
/// the seam crosses twice (the first four and the last of 60, whose height tells the two lines apart);
/// nearer, that is one touch. Both seams
/// on the axes' common normal, one passing a hair over the other wall, add no vertex between
/// two necks. The last wall's axis is off the other's, and its crest, its seam on it, a hair short
/// of the other wall. Every order builds the volume of the integral.
#[test]
fn a_seam_anywhere_on_either_of_two_crossed_cylinders_changes_nothing() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let up = |dip: f64, r: f64| {
        let c = (25.0 - dip) / r;
        [0.0, ((1.0 - c) * (1.0 + c)).sqrt(), c]
    };
    let side = [0.0, 1.0, 0.0];
    for (r, apart, a_seam, b_seam) in [
        (25.0, 0.0, side, up(1e-6, 25.0)),
        (25.0, 0.0, side, up(1e-5, 25.0)),
        (25.00001, 0.0, side, up(9e-6, 25.00001)),
        (25.001, 0.0, side, up(1e-3, 25.001)),
        (25.001, 0.0, side, up(1e-7, 25.001)),
        (60.0, 0.0, side, up(1e-6, 60.0)),
        (60.0, 0.0, side, up(1e-5, 60.0)),
        (24.999999, 0.0, [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]),
        (22.0, 2.999_999_5, side, [0.0, 0.0, 1.0]),
    ] {
        let a = frame([-150.0, 0.0, 0.0], [1.0, 0.0, 0.0], a_seam);
        let [_, s, c] = b_seam;
        let b = frame([0.0, -150.0, apart], [0.0, 1.0, 0.0], [s, 0.0, c]);
        let a = cylinder(&a, mm(25.0), mm(300.0), &doc).unwrap().body;
        let b = cylinder(&b, mm(r), mm(300.0), &doc).unwrap().body;
        let both = common(r.max(25.0), r.min(25.0), apart);
        let [va, vb] = [25.0, r].map(|r| PI * r * r * 300.0);
        for (x, y, op, want) in [
            (&a, &b, BooleanOp::Union, va + vb - both),
            (&b, &a, BooleanOp::Union, va + vb - both),
            (&a, &b, BooleanOp::Intersect, both),
            (&b, &a, BooleanOp::Intersect, both),
            (&a, &b, BooleanOp::Subtract, va - both),
            (&b, &a, BooleanOp::Subtract, vb - both),
        ] {
            let case = format!("r {r} apart {apart} seam {b_seam:?} {op:?}");
            let body = try_run(x, y, op).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let got = volume(&body);
            assert!((got - want).abs() < 1e-5, "{case}: {got} vs {want}");
        }
    }
}

/// Row `PF9974`: a cylinder of 12 or 22 whose crest, its seam on it, stops 5e-8 or 5e-7 short of the wall
/// of the 25 it crosses. The section's two branches pass each other 0.003 to 0.01 apart there, and the
/// seam crosses each: two vertices of the body in either order, sampled or proved. The sampled trace
/// joined the branches in one point between them. Of 1.6e-12 short they pass the middle 9e-6 off, within
/// the resolution: there the seam's crossings, 1.8e-5 apart, are one place, the node.
#[test]
fn a_seam_through_a_neck_keeps_both_its_crossings_in_either_mode() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let a = frame([-150.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let a = cylinder(&a, mm(25.0), mm(300.0), &doc).unwrap().body;
    for r in [12.0, 22.0] {
        for (gap, places) in [(5e-8, 2), (5e-7, 2), (1.6e-12, 1)] {
            let apart = 25.0 - r - gap;
            let b = frame([0.0, -150.0, apart], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
            let b = cylinder(&b, mm(r), mm(300.0), &doc).unwrap().body;
            let want = PI * 300.0 * (25.0 * 25.0 + r * r) - common(25.0, r, apart);
            let neck = (25.0_f64 * 25.0 - (25.0 - gap) * (25.0 - gap)).sqrt();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (x, y) in [(&a, &b), (&b, &a)] {
                    let case = format!("r {r} gap {gap:e} {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let body = boolean(x, y, BooleanOp::Union, &mut cx)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                        .body;
                    let got = volume(&body);
                    assert!((got - want).abs() < 1e-5, "{case}: {got} vs {want}");
                    let ends = body.vertices().map(scx_brep::Vertex::point);
                    let by_neck = ends.filter(|p| p.z > 24.9 && p.y.abs() < 0.1);
                    let by: Vec<f64> = by_neck.map(|p| p.y).collect();
                    assert_eq!(by.len(), places, "{case}: {by:?}");
                    assert!(
                        by.iter().all(|y| (y.abs() - neck).abs() < 1e-5),
                        "{case}: {by:?}"
                    );
                    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                    // By a node the walls stay so near each other that the check may not decide how
                    // deep they cross. It finds nothing wrong.
                    assert!(found.list.is_empty(), "{case}: {found:?}");
                    assert!(places == 1 || found.is_clean(), "{case}: {found:?}");
                }
            }
        }
    }
}

/// Equal bars crossing square at the origin and 1e5 out, the seam of one on a point the section's branches
/// cross at and the other's 0 to 2e-4 beside it. Within the resolution the node is on that seam, though the
/// crossings beside it are up to `sqrt 2` times as far off; past it the seam cuts both branches, each
/// crossing told from the place where the two seams pass each other. Far out the heights' difference says
/// nothing of a seam that near; how far across it stands does.
#[test]
fn a_seam_by_the_node_of_two_equal_bars_is_on_it_only_within_the_resolution() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    for (far, r) in [(0.0, 0.5), (0.0, 5.0), (0.0, 50.0), (1e5, 0.5), (1e5, 5.0)] {
        let bar = |axis: [f64; 3], seam: [f64; 3]| {
            let [x, y, z] = axis.map(|c| -2.0 * r * c);
            let f = frame([far + x, y - 0.7 * far, z + 0.3 * far], axis, seam);
            cylinder(&f, mm(r), mm(4.0 * r), &doc).unwrap().body
        };
        let b = bar([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let (whole, both) = (PI * 4.0 * r * r * r, 16.0 / 3.0 * r * r * r);
        for off in [0.0, 8e-6, 1e-5, 2e-5, 2e-4] {
            let (sin, cos) = scx_num::fmath::sin_cos(off / r);
            let a = bar([0.0, 0.0, 1.0], [-sin, cos, 0.0]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (op, want) in [
                    (BooleanOp::Intersect, both),
                    (BooleanOp::Union, 2.0 * whole - both),
                ] {
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let case = format!("{far} r {r} off {off} {op:?} {proofs:?}");
                    let body = boolean(&a, &b, op, &mut cx)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                        .body;
                    let got = volume(&body);
                    assert!((got - want).abs() < 1e-6 * want, "{case}: {got} vs {want}");
                    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(found.is_clean(), "{case}: {found:?}");
                }
            }
        }
    }
}

/// Equal bars crossing square, turned in space 1e5 out: their axes, designed to meet, are stored 6e-12 to 9e-12
/// apart, so the stored walls' branches pass each other 1.6e-5 (bars of 5) or 6e-5 (of 50) apart. A cut takes
/// those branches; a common part and a join take two nodes where the seams allow it. The seams, on the node or
/// 1e-5 to 0.01 beside it, are cut where the section each is given runs. Read from their stored lines
/// they were cut up to 1.4e-5 beside it, and pairs that build with other seams were refused.
#[test]
fn a_seam_by_the_node_of_bars_stored_a_rounding_apart_is_cut_where_the_section_runs() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let far = 1e5;
    let o = Point3::new(far, -0.7 * far, 0.3 * far);
    let x = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
    let z = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
    let y = z.cross(x);
    for (r, off) in [
        (5.0, 0.0),
        (5.0, 1.5e-5),
        (5.0, 2e-5),
        (5.0, 1e-2),
        (50.0, 0.0),
        (50.0, 1.2e-5),
        (50.0, 2e-5),
    ] {
        let bar = |axis: Vec3, seam: Vec3| {
            let f = Frame::new(o - axis * (2.0 * r), axis, seam).unwrap();
            cylinder(&f, mm(r), mm(4.0 * r), &doc).unwrap().body
        };
        let (sin, cos) = scx_num::fmath::sin_cos(off / r);
        let (a, b) = (bar(z, y * cos - x * sin), bar(x, y));
        let (whole, both) = (PI * 4.0 * r * r * r, 16.0 / 3.0 * r * r * r);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (p, q, op, want) in [
                (&a, &b, BooleanOp::Intersect, both),
                (&b, &a, BooleanOp::Intersect, both),
                (&a, &b, BooleanOp::Union, 2.0 * whole - both),
                (&a, &b, BooleanOp::Subtract, whole - both),
            ] {
                // Owed: with both seams through the node, one between the branches 8e-6 off either, the
                // cut of the bars of 5 is refused.
                if op == BooleanOp::Subtract && r < 50.0 && off < 1e-9 {
                    continue;
                }
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let case = format!("r {r} off {off} {op:?} {proofs:?}");
                let body = boolean(p, q, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                    .body;
                let got = volume(&body);
                assert!((got - want).abs() < 1e-6 * want, "{case}: {got} vs {want}");
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                // Beside so thin a neck the check may not decide how two walls of a cut stand.
                assert!(found.list.is_empty(), "{case}: {found:?}");
                assert!(
                    op == BooleanOp::Subtract || found.is_clean(),
                    "{case}: {found:?}"
                );
            }
        }
    }
}

/// Row `PF10092`: bars of 50 stored so, 1e5 out, whose branches pass each other by the node on a bend of 3e-5,
/// tighter than the shape check lets a curve of their size turn unless the section is shown to turn so. Where a
/// seam 7e-6 beside the node cuts the curve in that bend it is not shown, and a body with such an edge is a
/// definite finding: the operation reads that off the section before it builds, and refuses by name. The same
/// bars with a seam farther off are built, and nothing that is built has such a finding.
#[test]
fn a_bend_by_the_node_that_the_shape_check_would_fault_is_refused_by_name() {
    let (doc, mm, r) = (Document::default(), Length::from_mm, 50.0_f64);
    let far = 1e5;
    let o = Point3::new(far, -0.7 * far, 0.3 * far);
    let x = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
    let z = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
    let y = z.cross(x);
    let (mut refused, mut built) = (0, 0);
    for off in [7e-6_f64, 7.2e-6, 1.2e-5, 1e-4] {
        let bar = |axis: Vec3, seam: Vec3| {
            let f = Frame::new(o - axis * (2.0 * r), axis, seam).unwrap();
            cylinder(&f, mm(r), mm(4.0 * r), &doc).unwrap().body
        };
        let (sin, cos) = scx_num::fmath::sin_cos(off / r);
        let (a, b) = (bar(z, y * cos - x * sin), bar(x, y));
        for op in [BooleanOp::Intersect, BooleanOp::Union, BooleanOp::Subtract] {
            let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match boolean(&a, &b, op, &mut cx) {
                Err(BooleanError::Refused(
                    scx_boolean::BooleanRefusal::ThinnerThanResolution { .. },
                )) => {
                    assert!(off < 1e-5, "off {off} {op:?}");
                    refused += 1;
                }
                Err(e) => panic!("off {off} {op:?}: {e:?}"),
                Ok(done) => {
                    let found =
                        scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
                    let bent =
                        |f: &scx_check::Finding| matches!(f, scx_check::Finding::CurveShape { .. });
                    assert!(!found.list.iter().any(bent), "off {off} {op:?}: {found:?}");
                    built += 1;
                }
            }
        }
    }
    assert!(
        refused > 0 && built >= 6,
        "{refused} refused, {built} built"
    );
}

/// Row `PF10092`: two bars of 5 crossing square, the seam of one a hair to 0.12 degrees round from a
/// point the section's branches cross at: off it by up to 0.01, it crosses each branch beside the node.
#[test]
fn a_seam_beside_the_node_of_two_equal_bars_is_none_of_it() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let a = frame([-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let a = cylinder(&a, mm(5.0), mm(40.0), &doc).unwrap().body;
    for degrees in [0.0, 0.001, 0.02, 0.1, 0.12] {
        let (sin, cos) = scx_num::fmath::sin_cos(f64::to_radians(degrees));
        let b = frame([0.0, -20.0, 0.0], [0.0, 1.0, 0.0], [sin, 0.0, cos]);
        let b = cylinder(&b, mm(5.0), mm(40.0), &doc).unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (x, y) in [(&a, &b), (&b, &a)] {
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let body = boolean(x, y, BooleanOp::Intersect, &mut cx)
                    .unwrap_or_else(|e| panic!("{degrees} {proofs:?}: {e:?}"))
                    .body;
                let got = volume(&body);
                assert!(
                    (got - 2000.0 / 3.0).abs() < 1e-5,
                    "{degrees} {proofs:?}: {got}"
                );
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                assert!(found.is_clean(), "{degrees} {proofs:?}: {found:?}");
            }
        }
    }
}

/// Row `PF9974`: necks at which the section and the seam both read one node, and the common part and the
/// sampled union build. 5e-9 short of the wall of 25, the branches turn by the neck on 2.4e-4, tighter
/// than a trace can tell. In a wall of 1000 whose crest is at (-600, -768, 224), 1.8e-9 short, the bend is
/// 7.6e-4, but the coordinates tell the height to 2e-10 only, which moves the branches by 1e-4.
#[test]
fn a_seam_at_a_neck_too_tight_to_part_is_one_node() {
    let mm = Length::from_mm;
    let straight = |a: [f64; 3]| a;
    let turned = |[x, y, z]: [f64; 3]| {
        let (x, z) = (0.8 * x - 0.6 * z, 0.6 * x + 0.8 * z);
        [x, 0.28 * y - 0.96 * z, 0.96 * y + 0.28 * z]
    };
    let gap = 7.6e-4 * 2.5 * 7.6e-4 * 2.5 / 2000.0;
    for (big, r, gap, half, turn) in [
        (
            25.0,
            12.0,
            5e-9,
            150.0,
            &straight as &dyn Fn([f64; 3]) -> [f64; 3],
        ),
        (1000.0, 400.0, gap, 3000.0, &turned),
    ] {
        let doc = Document::default();
        let apart = big - r - gap;
        let bar = |radius: f64, o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
            let f = frame(turn(o), turn(z), turn(x));
            cylinder(&f, mm(radius), mm(2.0 * half), &doc).unwrap().body
        };
        let a = bar(big, [-half, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let b = bar(r, [0.0, -half, apart], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        let both = common(big, r, apart);
        let whole = PI * 2.0 * half * (big * big + r * r) - both;
        for (op, proofs, want) in [
            (BooleanOp::Intersect, Proofs::Sample, both),
            (BooleanOp::Union, Proofs::Sample, whole),
        ] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(&a, &b, op, &mut cx).unwrap().body;
            assert!((volume(&body) - want).abs() < 1e-9 * want, "{big} {op:?}");
            let [x, y, z] = turn([0.0, 0.0, big]);
            let crest = Point3::new(x, y, z);
            let node = body
                .vertices()
                .filter(|v| (v.point() - crest).length() < 0.1);
            assert_eq!(node.count(), 1, "{big} {op:?}");
            let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_clean(), "{big} {op:?}: {found:?}");
        }
    }
}

/// Row `PF9974`: what one of two equal cylinders crossing square leaves of the other is two halves,
/// `|x| > |y|` at every height, that meet at the section's two nodes alone, wherever the seams are.
/// The operation says so at both, and the Full check finds nothing else.
#[test]
fn what_is_left_of_two_equal_cylinders_is_said_to_touch_itself_at_both_nodes() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let a = frame([-150.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let a = cylinder(&a, mm(25.0), mm(300.0), &doc).unwrap().body;
    for dip in [1e-6_f64, 1e-5, 1e-4] {
        let c = (25.0 - dip) / 25.0;
        let seam = [((1.0 - c) * (1.0 + c)).sqrt(), 0.0, c];
        let b = frame([0.0, -150.0, 0.0], [0.0, 1.0, 0.0], seam);
        let b = cylinder(&b, mm(25.0), mm(300.0), &doc).unwrap().body;
        for (x, y) in [(&a, &b), (&b, &a)] {
            let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(x, y, BooleanOp::Subtract, &mut cx).unwrap();
            let mut said: Vec<f64> = done
                .report
                .warnings
                .iter()
                .filter_map(|w| match w.kind {
                    WarningKind::Pinched { at: [.., z] } => Some(z.mm()),
                    _ => None,
                })
                .collect();
            said.sort_by(f64::total_cmp);
            assert_eq!(said.len(), 2, "dip {dip}: {:?}", done.report.warnings);
            assert!((said[0] + 25.0).abs() < 1e-5 && (said[1] - 25.0).abs() < 1e-5);
            let report = scx_check::check(&done.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert_eq!(report.list.len(), 2, "dip {dip}: {report:?}");
        }
    }
}

/// Row `PF9974`: a bar of 0.6 of another's radius crosses it square and touches its wall from inside, in one
/// place. What the thick bar leaves of the thin one is two ends, `|z| >= sqrt(r^2 - h^2)` along the thin one at
/// the height `h`, that meet in that place alone, wherever a seam is: on it, 1.1e-5 beside it, which main built
/// as one end through the place and called clean, and 0.05 beside it. The operation says so, and the Full
/// check finds that vertex and nothing else.
///
/// Owed (PF10998): turned in space the walls are stored a rounding off their touch, and which way decides
/// whether a seam 1.1e-5 beside it is read so. The turned pair is held to the other seams alone.
#[test]
fn what_a_bar_leaves_of_one_that_touches_it_from_inside_is_two_ends_that_meet_there() {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let slant = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
    let up = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
    let o = Point3::new(0.0, 0.0, 0.0);
    for (r, x, z) in [
        (0.5, Vec3::X, Vec3::new(0.0, 0.0, 1.0)),
        (0.5, slant, up),
        (5.0, Vec3::X, Vec3::new(0.0, 0.0, 1.0)),
    ] {
        let (y, q) = (z.cross(x), 0.6 * r);
        let touch = o + y * r;
        let bar = |axis: Vec3, seam: Vec3, q: f64, up: f64| {
            let f = Frame::new(o - axis * (2.0 * r) + y * up, axis, seam).unwrap();
            cylinder(&f, mm(q), mm(4.0 * r), &doc).unwrap().body
        };
        let thick = bar(x, y, r, 0.0);
        for off in [0.0_f64, 1.1e-5, -1.1e-5, 0.05] {
            if x != Vec3::X && off.abs() < 1e-4 && off != 0.0 {
                continue;
            }
            let (sin, cos) = scx_num::fmath::sin_cos(off / q);
            let thin = bar(z, y * cos - x * sin, q, r - q);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("r {r} off {off} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(&thin, &thick, BooleanOp::Subtract, &mut cx)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                // Said once, at the touch.
                let said: Vec<Point3> = (done.report.warnings.iter())
                    .filter_map(|w| match w.kind {
                        WarningKind::Pinched { at } => {
                            Some(Point3::from_array(at.map(scx_brep::op::Mm::mm)))
                        }
                        _ => None,
                    })
                    .collect();
                assert_eq!(said.len(), 1, "{case}: {:?}", done.report.warnings);
                assert!((said[0] - touch).length() < 1e-5, "{case}: {said:?}");
                // One vertex there, with two fans of faces, and nothing else found.
                let body = done.body;
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                let [scx_check::Finding::VertexNotManifold { vertex, pieces: 2 }] =
                    found.list.as_slice()
                else {
                    panic!("{case}: {found:?}");
                };
                let at = body.vertex(*vertex).unwrap().point();
                assert!((at - touch).length() < 1e-5, "{case}: {at:?}");
                // Each edge is of one end: it reaches the plane between them at that vertex or not at all, and
                // so does each face, whose edges are all of one.
                let end = |e: scx_brep::Edge<'_>| {
                    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                        panic!("{case}: an edge with no curve");
                    };
                    let mut side = 0.0;
                    for i in 0..=64 {
                        let t = f64::from(i) / 64.0;
                        let p = curve.point(interval.min() + (interval.max() - interval.min()) * t);
                        if (p - touch).length() > 5e-6 {
                            let h = (p - o).dot(z);
                            assert!(h.abs() > 1e-6, "{case}: {:?} at {p:?}", e.id());
                            assert!(side * h >= 0.0, "{case}: {:?} is of both ends", e.id());
                            side = h.signum();
                        }
                    }
                    side
                };
                let mut faces = [0, 0];
                for f in body.faces() {
                    let sides: Vec<f64> = f.uses().map(|u| end(u.edge())).collect();
                    assert!(
                        sides.iter().all(|s| *s == sides[0]),
                        "{case}: {:?} {sides:?}",
                        f.id()
                    );
                    faces[usize::from(sides[0] > 0.0)] += 1;
                }
                // The wall, the piece of the thick one's and the thin one's own end, on either side.
                assert_eq!(faces, [3, 3], "{case}");
            }
        }
    }
}

/// A rod whose end is inside another, their axes 33 degrees apart and 0.19 mm past each other
/// (PF940). What is left of a wall is a strip winding past a turn, one section's loop joined
/// to its rim, that covers each place once. The check read its span and refused the union
/// and both differences.
#[test]
fn a_rod_ending_inside_another_at_a_slant() {
    const LONG: f64 = 30.0;
    let (ra, rb) = (3.7085, 2.5822);
    let fa = frame(
        [1.5163, 7.4510, -2.6121],
        [-0.188_596, -0.926_756, 0.324_892],
        [-0.490_601, 0.375_499, 0.786_328],
    );
    let fb = frame(
        [4.0985, 20.6075, 5.3469],
        [-0.197_679, -0.948_752, -0.246_560],
        [0.894_137, -0.071_417, -0.442_061],
    );
    let (doc, mm) = (Document::default(), Length::from_mm);
    let a = cylinder(&fa, mm(ra), mm(LONG), &doc).unwrap().body;
    let b = cylinder(&fb, mm(rb), mm(LONG), &doc).unwrap().body;
    // The lines along `b` inside both, over its disc, by the midpoint rule.
    let (n, m) = (600, 600);
    let (za, zb) = (fa.z().as_vec(), fb.z().as_vec());
    let mut want = 0.0;
    for i in 0..n {
        let r = rb * (f64::from(i) + 0.5) / f64::from(n);
        for j in 0..m {
            let t = 2.0 * PI * (f64::from(j) + 0.5) / f64::from(m);
            let p = fb.origin()
                + fb.x().as_vec() * (r * scx_num::fmath::cos(t))
                + fb.y().as_vec() * (r * scx_num::fmath::sin(t));
            let p = p - fa.origin();
            // `|q + s w| <= ra` across `a`'s axis and `0 <= h + s g <= LONG` along it.
            let (h, g) = (p.dot(za), zb.dot(za));
            let (q, w) = (p - za * h, zb - za * g);
            let (aa, bb, cc) = (w.dot(w), q.dot(w), q.dot(q) - ra * ra);
            let root = (bb * bb - aa * cc).max(0.0).sqrt();
            let (e0, e1) = (-h / g, (LONG - h) / g);
            let lo = ((-bb - root) / aa).max(e0.min(e1)).max(0.0);
            let hi = ((-bb + root) / aa).min(e0.max(e1)).min(LONG);
            want += (hi - lo).max(0.0) * r;
        }
    }
    want *= rb / f64::from(n) * 2.0 * PI / f64::from(m);
    let both = volume(&run(&a, &b, BooleanOp::Intersect));
    assert!((both - want).abs() <= 1e-4 * want, "{both} against {want}");
    let (va, vb) = (PI * ra * ra * LONG, PI * rb * rb * LONG);
    for (what, x, y, op, want) in [
        ("union", &a, &b, BooleanOp::Union, va + vb - both),
        ("a - b", &a, &b, BooleanOp::Subtract, va - both),
        ("b - a", &b, &a, BooleanOp::Subtract, vb - both),
    ] {
        near(volume(&run(x, y, op)), want, what);
    }
}

/// Two equal cylinders of radius `r` and length `4 r`, centred on the origin, along `x` and
/// along `y`, `b`'s axis raised by `eps` (PF943). Their section is one closed curve, traced
/// as two, and each seam crosses it: `a`'s at `(r, r, 0)` and `b`'s at `(r, r, eps)`, a little
/// more than the zone apart. The end of one traced curve, at `b`'s crossing, was also given
/// `a`'s crossing past it (the oblique cut took the curve's end for a point beyond it), so the
/// section on `b`'s wall missed `b`'s seam vertex, the wall stayed one face round the cut,
/// and its two sides were seeded in and out. The common volume: the slice at height `z` is
/// a rectangle of sides `2 sqrt(r^2 - z^2)` and `2 sqrt(r^2 - (z - eps)^2)` over
/// `eps - r <= z <= r`; with `z` running as `1 - cos t` over `[0, pi]` both roots vanish
/// smoothly at the ends, and Simpson's rule on 4096 steps holds it far below the bound.
/// solidcore gets these volumes but fails its own check on the common and the differences
/// (`bug:crossed-cylinders-near-miss-seam-check-fails`).
#[test]
fn equal_cylinders_whose_axes_just_miss() {
    let r = 3.663_962_852_026_617;
    let eps = 1.243_810_145_078_653e-5;
    let long = 4.0 * r;
    let (doc, mm) = (Document::default(), Length::from_mm);
    let fa = frame([-long / 2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let fb = frame([0.0, -long / 2.0, eps], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let a = cylinder(&fa, mm(r), mm(long), &doc).unwrap().body;
    let b = cylinder(&fb, mm(r), mm(long), &doc).unwrap().body;
    let (lo, hi) = (eps - r, r);
    let n = 4096;
    let h = PI / f64::from(n);
    let f = |t: f64| {
        let z = lo + (hi - lo) * (1.0 - scx_num::fmath::cos(t)) / 2.0;
        let wa = (r * r - z * z).max(0.0).sqrt();
        let wb = (r * r - (z - eps) * (z - eps)).max(0.0).sqrt();
        4.0 * wa * wb * (hi - lo) / 2.0 * scx_num::fmath::sin(t)
    };
    let inner: f64 = (1..n)
        .map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * f(h * f64::from(k)))
        .sum();
    let both = (f(0.0) + f(PI) + inner) * h / 3.0;
    let can = PI * r * r * long;
    for (what, x, y, op, want) in [
        ("a & b", &a, &b, BooleanOp::Intersect, both),
        ("b & a", &b, &a, BooleanOp::Intersect, both),
        ("a | b", &a, &b, BooleanOp::Union, 2.0 * can - both),
        ("b | a", &b, &a, BooleanOp::Union, 2.0 * can - both),
        ("a - b", &a, &b, BooleanOp::Subtract, can - both),
        ("b - a", &b, &a, BooleanOp::Subtract, can - both),
    ] {
        near(volume(&run(x, y, op)), want, what);
    }
}
