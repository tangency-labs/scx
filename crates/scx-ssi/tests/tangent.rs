// Written for solidcorex. Apache-2.0.
//! Row `SM6b` (research 73 §38): tangent contacts, against their closed forms.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use common::{Side, cylinder, frame, p, plane_side, sphere, torus, v};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{Contact, Intersection};
use scx_ssi::general::{Branch, CurveBound, Ends, NodeKind, Traced};
use scx_ssi::{Answer, SsiError, intersect};
use scx_surface::Surface;

/// The tolerance: the coincidence of both surfaces.
const TOL: f64 = 1e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(TOL)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

fn nurbs(s: &Side) -> Nb {
    (
        Surface::Nurbs(Arc::new(s.surface.to_nurbs(&s.extent).unwrap())),
        s.extent,
    )
}

/// The forms one case is asked in: a closed form against the other's B-spline (each way
/// round, and with the operands swapped), so the field path meets both as the implicit.
fn forms<'a>(a: &'a Side, an: &'a Nb, b: &'a Side, bn: &'a Nb) -> [Form<'a>; 3] {
    [
        ("field", (&a.surface, a.extent), (&bn.0, bn.1)),
        ("net", (&an.0, an.1), (&b.surface, b.extent)),
        ("swapped", (&b.surface, b.extent), (&an.0, an.1)),
    ]
}

type Nb = (Surface, Extent2d);
type Form<'a> = (
    &'static str,
    (&'a Surface, Extent2d),
    (&'a Surface, Extent2d),
);

fn ask(f: &Form<'_>) -> (Result<Answer, SsiError>, u64) {
    let (_, (sa, ea), (sb, eb)) = f;
    let mut budget = Budget::new(2_000_000);
    let r = intersect(
        sa,
        ea,
        sb,
        eb,
        acc(),
        res(),
        scx_num::units::coincident(res(), acc()[0], acc()[1]),
        &mut budget,
        &Stop::new(),
    );
    (r, budget.used())
}

/// Asks every form, checks a second run answers the same bits, and hands each answer on.
fn each(name: &str, a: &Side, b: &Side, check: impl Fn(&str, &Traced)) {
    let (an, bn) = (nurbs(a), nurbs(b));
    for f in forms(a, &an, b, &bn) {
        let (r, used) = ask(&f);
        let (again, _) = ask(&f);
        assert_eq!(
            format!("{r:?}"),
            format!("{again:?}"),
            "{name} {}: not deterministic",
            f.0
        );
        println!("{name} {}: {used} units", f.0);
        match r {
            Ok(Answer::Traced(t)) => check(f.0, &t),
            other => panic!("{name} {}: {other:?}", f.0),
        }
    }
}

/// The vertices of a branch (its curve is of degree 1).
fn verts(b: &Branch) -> Vec<Point3> {
    b.curve
        .points()
        .iter()
        .map(|q| p(q[0], q[1], q[2]))
        .collect()
}

/// A tangent branch's vertices lie within its claim of the truth curve `off` (a distance),
/// and its claim, of the two surfaces and not of their intersection, is within the tolerance
/// and its own rounding.
fn on_truth(name: &str, b: &Branch, off: impl Fn(Point3) -> f64) {
    assert_eq!(b.contact(), Contact::Tangent, "{name}");
    let CurveBound::ToSurfaces(claim) = b.certificate.curve else {
        panic!("{name}: {:?}", b.certificate)
    };
    let claim = claim.mm();
    assert!(claim <= 2.0 * TOL, "{name}: claim {claim}");
    let worst = verts(b).iter().map(|q| off(*q)).fold(0.0_f64, f64::max);
    assert!(
        worst <= claim,
        "{name}: a vertex {worst} from the truth, claim {claim}"
    );
}

fn length(b: &Branch) -> f64 {
    verts(b).windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

/// Sphere r = 2 on the plane z = 2: a touch at the pole.
#[test]
fn sphere_touches_a_plane_at_a_point() {
    let s = sphere(
        common::world(),
        2.0,
        Sense::Forward,
        [0.0, TAU],
        [-PI / 2.0, PI / 2.0],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 2.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-3.0, 3.0],
        [-3.0, 3.0],
    );
    each("sphere", &s, &pl, |f, t| {
        assert!(t.branches.is_empty() && t.nodes.is_empty(), "{f}: {t:?}");
        let [touch] = t.touches.as_slice() else {
            panic!("{f}: {:?}", t.touches)
        };
        let d = (touch.point - p(0.0, 0.0, 2.0)).length();
        assert!(d <= 1e-3, "{f}: touch {:?} off by {d}", touch.point);
    });
}

/// Cylinder r = 1 about x on the plane z = -1: a tangent line along the cylinder's length.
/// With the cylinder's `x` along `y` the line is on a knot line of its B-spline (a quarter
/// arc's end), so the `net` and `swapped` forms meet a floor along an edge shared by two
/// pieces; with it along `-z` the line is on the seam, the B-spline's two rims, and is
/// answered once.
#[test]
fn cylinder_is_tangent_to_a_plane_along_a_line() {
    let pl = plane_side(
        frame(p(0.0, 0.0, -1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-2.0, 2.0],
        [-2.0, 2.0],
    );
    for (name, x) in [("cylinder", v(0.0, 1.0, 0.0)), ("seam", v(0.0, 0.0, -1.0))] {
        let c = cylinder(
            frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), x),
            1.0,
            Sense::Forward,
            [0.0, TAU],
            [-0.7, 1.3],
        );
        // A B-spline cylinder or plane is an extrusion along the axis, so the swept closed
        // form answers it ([`scx_ssi::analytic`]): one exact tangent line. The general method
        // answers the other forms.
        let (an, bn) = (nurbs(&c), nurbs(&pl));
        for f in forms(&c, &an, &pl, &bn) {
            let (r, _) = ask(&f);
            let f = f.0;
            match r {
                Ok(Answer::Closed(Intersection::Pieces { curves, points })) => {
                    let [k] = curves.as_slice() else {
                        panic!("{name} {f}: {curves:?}")
                    };
                    assert!(
                        points.is_empty() && k.contact == Contact::Tangent,
                        "{f}: {k:?}"
                    );
                    let ends = [k.span.min(), k.span.max()].map(|t| k.curve.point(t));
                    for q in ends {
                        assert!(hypot(q.y, q.z + 1.0) <= 1e-12, "{name} {f}: {q:?}");
                    }
                    let (lo, hi) = (ends[0].x.min(ends[1].x), ends[0].x.max(ends[1].x));
                    assert!(
                        (lo + 0.7).abs() <= 1e-9 && (hi - 1.3).abs() <= 1e-9,
                        "{name} {f}: [{lo}, {hi}]"
                    );
                }
                Ok(Answer::Traced(t)) => {
                    let [b] = t.branches.as_slice() else {
                        panic!("{name} {f}: {t:?}")
                    };
                    assert!(t.touches.is_empty() && t.nodes.is_empty(), "{f}: {t:?}");
                    on_truth(f, b, |q| hypot(q.y, q.z + 1.0));
                    let xs: Vec<f64> = verts(b).iter().map(|q| q.x).collect();
                    let (lo, hi) = xs
                        .iter()
                        .fold((f64::MAX, f64::MIN), |(a, z), &x| (a.min(x), z.max(x)));
                    assert!(
                        (lo + 0.7).abs() <= 1e-9 && (hi - 1.3).abs() <= 1e-9,
                        "{name} {f}: [{lo}, {hi}]"
                    );
                    assert!(matches!(b.ends, Ends::Open { .. }), "{name} {f}");
                }
                other => panic!("{name} {f}: {other:?}"),
            }
        }
    }
}

/// Cylinder r = 1 about x on the plane `z = -1 + a x`, `a` = 5e-10: the plane leans off the
/// generator by less than the tolerance over the whole length (-3.5e-10 to 6.5e-10), so the
/// closed form answers one tangent line, as for `a` = 0 (row PF839). The half-widths of the
/// true section, `sqrt(2 depth)`, spread by 2e-5 over that length, past the tolerance: read
/// from them, the pair was not answered in closed form. Rounding leans a round's cylinder on
/// its wall by about this much 1e6 mm from the origin.
#[test]
fn cylinder_on_a_plane_leaning_within_the_tolerance_is_one_tangent_line() {
    let a = 5e-10;
    for a in [a, -a] {
        let pl = plane_side(
            frame(p(0.0, 0.0, -1.0), v(-a, 0.0, 1.0), v(1.0, 0.0, a)),
            [-2.0, 2.0],
            [-2.0, 2.0],
        );
        let c = cylinder(
            frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
            1.0,
            Sense::Forward,
            [0.0, TAU],
            [-0.7, 1.3],
        );
        for (f, x, y) in [("closed", &c, &pl), ("swapped", &pl, &c)] {
            let form = (f, (&x.surface, x.extent), (&y.surface, y.extent));
            let (r, _) = ask(&form);
            let Ok(Answer::Closed(Intersection::Pieces { curves, points })) = r else {
                panic!("{a} {f}: {r:?}")
            };
            let [k] = curves.as_slice() else {
                panic!("{a} {f}: {curves:?}")
            };
            assert!(
                points.is_empty() && k.contact == Contact::Tangent,
                "{a} {f}: {k:?}"
            );
            let ends = [k.span.min(), k.span.max()].map(|t| k.curve.point(t));
            for q in ends {
                assert!(hypot(q.y, q.z + 1.0) <= TOL, "{a} {f}: {q:?}");
            }
            let (lo, hi) = (ends[0].x.min(ends[1].x), ends[0].x.max(ends[1].x));
            assert!(
                (lo + 0.7).abs() <= 1e-9 && (hi - 1.3).abs() <= 1e-9,
                "{a} {f}: [{lo}, {hi}]"
            );
        }
    }
}

/// Cylinder r = 1 about x under a plane face 4 wide that leans off it, `z = -1 - g - a x`:
/// the plane misses the cylinder by `0.2 TOL` at x = -2 and `1.5 TOL` at x = 2, past the
/// tolerance at that end. Nowhere is the plane within the tolerance of the generator from end
/// to end, so there is no tangent line (the depth rule holds only over the whole height), and
/// the plane misses the cylinder everywhere: no section. Before PF3259 the pair read one
/// tangent line over the whole face, `1.5 TOL` off the plane at its far end (a hole leaning
/// 1e-6 away from a block's side built `Defect(LooseSection)`). The plane leaning the other
/// way passes into the cylinder, which is not this test's.
#[test]
fn cylinder_under_a_plane_that_leans_off_it_past_the_tolerance_misses_it() {
    let (g, a) = (0.85 * TOL, -0.325 * TOL);
    let pl = plane_side(
        frame(p(0.0, 0.0, -1.0 - g), v(-a, 0.0, 1.0), v(1.0, 0.0, a)),
        [-2.0, 2.0],
        [-2.0, 2.0],
    );
    let c = cylinder(
        frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [-2.0, 2.0],
    );
    for (f, x, y) in [("closed", &c, &pl), ("swapped", &pl, &c)] {
        let form = (f, (&x.surface, x.extent), (&y.surface, y.extent));
        let (r, _) = ask(&form);
        assert!(
            matches!(r, Ok(Answer::Closed(Intersection::Empty))),
            "{f}: {r:?}"
        );
    }
}

/// Cylinder r = 1 about x under a plane face 4 wide, `z = -1 - g + a x`, tangent to it at
/// x = -2 to within rounding (`g = -2a`, moved by a few ulps of the plane's height either way,
/// or dipping 2e-13 into the cylinder, a chord of 6e-7 under the tolerance) and leaning off it
/// to `1.6 TOL` at x = 2. Nowhere is the plane within the tolerance of the generator from end
/// to end, and nowhere does it cut the cylinder by a chord wider than the tolerance: no
/// section, whichever side of tangency the near end falls. Each end is judged by its chord
/// (PF3288): judged by whether it passes the radius, an end a hair inside the cylinder fell to
/// the half-widths and read one tangent line over the whole face, `1.6 TOL` off the plane at
/// its far end (the pivot-0 tilted holes, `Defect(LooseSection)`). Dipping `0.5 TOL` in at
/// x = -2, a chord of 2e-3, the plane cuts a mouth, and there is a section.
#[test]
fn cylinder_under_a_plane_tangent_within_rounding_at_one_end_misses_it() {
    let c = cylinder(
        frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [-2.0, 2.0],
    );
    let near = (-4..=4).map(|k| f64::from(k) * 1e-16).chain([2e-13]);
    for (dip, empty) in near.map(|d| (d, true)).chain([(0.5 * TOL, false)]) {
        let (g, a) = (0.8 * TOL - dip, -0.4 * TOL);
        let pl = plane_side(
            frame(p(0.0, 0.0, -1.0 - g), v(-a, 0.0, 1.0), v(1.0, 0.0, a)),
            [-2.0, 2.0],
            [-2.0, 2.0],
        );
        for (f, x, y) in [("closed", &c, &pl), ("swapped", &pl, &c)] {
            let form = (f, (&x.surface, x.extent), (&y.surface, y.extent));
            let (r, _) = ask(&form);
            assert_eq!(
                matches!(r, Ok(Answer::Closed(Intersection::Empty))),
                empty,
                "dip {dip:e} {f}: {r:?}"
            );
        }
    }
}

/// Cylinder r = 1 about x, 20 long, on a plane face 4 wide, `z = -1 + a x` for x in -2 to 2,
/// `a` = 2e-7: over the plane face the plane stands within 4e-7 of the generator, under the
/// tolerance, so the depth rule answers one tangent line there, though over the cylinder's
/// whole length it would lean off it by 2e-6, past the tolerance. The lean and the depth are
/// read over the heights where both faces lie (PF2938: a hole taller than the wall it is
/// tilted through); read over the cylinder's own height the pair was a near-tangent ellipse
/// crossing the plane face twice.
#[test]
fn cylinder_longer_than_a_plane_face_is_read_where_the_face_is() {
    let a = 2e-7;
    for a in [a, -a] {
        let pl = plane_side(
            frame(p(0.0, 0.0, -1.0), v(-a, 0.0, 1.0), v(1.0, 0.0, a)),
            [-2.0, 2.0],
            [-2.0, 2.0],
        );
        let c = cylinder(
            frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
            1.0,
            Sense::Forward,
            [0.0, TAU],
            [-10.0, 10.0],
        );
        for (f, x, y) in [("closed", &c, &pl), ("swapped", &pl, &c)] {
            let form = (f, (&x.surface, x.extent), (&y.surface, y.extent));
            let (r, _) = ask(&form);
            let Ok(Answer::Closed(Intersection::Pieces { curves, points })) = r else {
                panic!("{a} {f}: {r:?}")
            };
            let [k] = curves.as_slice() else {
                panic!("{a} {f}: {curves:?}")
            };
            assert!(
                points.is_empty() && k.contact == Contact::Tangent,
                "{a} {f}: {k:?}"
            );
            let ends = [k.span.min(), k.span.max()].map(|t| k.curve.point(t));
            for q in ends {
                assert!(hypot(q.y, q.z + 1.0) <= TOL, "{a} {f}: {q:?}");
            }
            let (lo, hi) = (ends[0].x.min(ends[1].x), ends[0].x.max(ends[1].x));
            assert!(
                (lo + 2.0).abs() <= 1e-6 && (hi - 2.0).abs() <= 1e-6,
                "{a} {f}: [{lo}, {hi}]"
            );
        }
    }
}

/// Torus R 3, r 1 on its tangent plane z = 1: the circle of radius 3, whole.
#[test]
fn torus_is_tangent_to_a_plane_along_a_circle() {
    let t = torus(
        common::world(),
        3.0,
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    each("torus", &t, &pl, |f, tr| {
        assert!(
            !tr.branches.is_empty() && tr.touches.is_empty(),
            "{f}: {tr:?}"
        );
        let mut total = 0.0;
        for b in &tr.branches {
            on_truth(f, b, |q| hypot(hypot(q.x, q.y) - 3.0, q.z - 1.0));
            total += length(b);
        }
        // The chords of a circle are short of it by at most their sag over the radius.
        assert!((total - 6.0 * PI).abs() <= 1e-4, "{f}: length {total}");
    });
}

/// A ring swept along an arc whose start is at the ring's centre (case 3897): the torus R 3,
/// r 2.5 over its first eighth turn, and the cylinder r 2.5 under its start, below the plane
/// z = 0. They touch along the start circle, the rim of both extents. Past the rim the torus
/// crosses the cylinder's surface, at z > 0, where the cylinder's extent is not: that crossing
/// is no part of the answer, and the circle is answered whole as tangent branches (cut at
/// the cylinder's seam).
#[test]
fn a_torus_touches_a_cylinder_along_their_common_rim() {
    let t = torus(
        frame(p(3.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(-1.0, 0.0, 0.0)),
        3.0,
        2.5,
        Sense::Forward,
        [0.0, PI / 8.0],
        [0.0, TAU],
    );
    let c = cylinder(
        common::world(),
        2.5,
        Sense::Forward,
        [0.0, TAU],
        [-0.4, 0.0],
    );
    each("rim", &t, &c, |f, tr| {
        assert!(
            !tr.branches.is_empty() && tr.nodes.iter().all(|n| n.kind == NodeKind::Seam),
            "{f}: {tr:?}"
        );
        let mut total = 0.0;
        for b in &tr.branches {
            on_truth(f, b, |q| hypot(hypot(q.x, q.y) - 2.5, q.z));
            total += length(b);
        }
        assert!((total - 5.0 * PI).abs() <= 1e-4, "{f}: length {total}");
    });
    // A half-circle branch's chord runs along the common normal at its ends, so the
    // refit halves it rather than refusing (row PT13g).
    let (tn, cn) = (nurbs(&t), nurbs(&c));
    for f in forms(&t, &tn, &c, &cn) {
        let Ok(Answer::Traced(tr)) = ask(&f).0 else {
            panic!("{}: not traced", f.0)
        };
        for b in &tr.branches {
            let out = scx_ssi::general::refit(
                &b.curve,
                &b.pcurves,
                b.contact(),
                [f.1.0, f.2.0],
                TOL,
                &mut Budget::new(2_000_000),
                &Stop::new(),
            );
            let Ok(Some((_, _, taken))) = out else {
                panic!("{}: refit {out:?}", f.0)
            };
            assert_eq!(taken.owed, Owed::TangentContact, "{}", f.0);
        }
    }
}

/// The refit places its span ends on a whole line of contact (row PF692): the crossing it
/// solves elsewhere is a double root there, so it solves the contact. Torus R 3, r 1 on its
/// tangent plane z = 1 and inside the cylinder r 4 about its axis: the refitted curve is
/// within its deviation of the circle, and owes the tangent proof.
#[test]
fn a_contact_line_is_refitted() {
    let t = torus(
        common::world(),
        3.0,
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let pl = plane_side(
        frame(p(0.1, 0.2, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    let c = cylinder(
        common::world(),
        4.0,
        Sense::Forward,
        [0.0, TAU],
        [-0.4, 0.5],
    );
    for (name, o, r, z) in [("plane", &pl, 3.0, 1.0), ("cylinder", &c, 4.0, 0.0)] {
        let (tn, on) = (nurbs(&t), nurbs(o));
        for f in forms(&t, &tn, o, &on) {
            // The trace itself: the ring's net and the cylinder on its axis have a closed form.
            let tr = scx_ssi::general::intersect(
                f.1.0,
                &f.1.1,
                f.2.0,
                &f.2.1,
                acc(),
                res(),
                scx_num::units::coincident(res(), acc()[0], acc()[1]),
                &mut Budget::new(2_000_000),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{name} {}: {e}", f.0));
            assert!(!tr.branches.is_empty(), "{name} {}", f.0);
            for b in &tr.branches {
                let out = scx_ssi::general::refit(
                    &b.curve,
                    &b.pcurves,
                    b.contact(),
                    [f.1.0, f.2.0],
                    TOL,
                    &mut Budget::new(2_000_000),
                    &Stop::new(),
                );
                let Ok(Some((curve, _, taken))) = out else {
                    panic!("{name} {}: refit {out:?}", f.0)
                };
                assert_eq!(taken.owed, Owed::TangentContact, "{name} {}", f.0);
                let d = curve.domain();
                let off = (0..=1000)
                    .map(|i| {
                        let t = d.min() + (d.max() - d.min()) * f64::from(i) / 1000.0;
                        let [x, y, w] = curve.point(t, Approach::Above).unwrap();
                        hypot(hypot(x, y) - r, w - z)
                    })
                    .fold(0.0_f64, f64::max);
                println!(
                    "{name} {}: {} spans, off {off}",
                    f.0,
                    (curve.points().len() - 1) / 3
                );
                assert!(off <= 2.0 * TOL, "{name} {}: {off} from the circle", f.0);
            }
        }
    }
}

/// Two equal cylinders with crossing axes meet in two ellipses through two nodes, and the
/// torus's bitangent plane in two Villarceau circles through two. The field path leaves a
/// node open (research 73 §38); its relative second fundamental form is certified
/// indefinite, so it is a crossing, and the march traces the branches through it, the same
/// way on a second run (row PF1102, 12-05 ruling): every node is a crossing node of the
/// answer. Before, each refused `Unresolved` where it lies. The analytic torus against the
/// plane's net refused there too until row PF1165: its march started from a seed at the
/// torus's corner of both seams, (4, 0, 0), off the extent by rounding, and stalled there.
/// The circles (centres (+-1, 0, 0), radius 3, in the plane) hold every traced point.
#[test]
fn crossing_nodes_are_traced_through() {
    let c1 = cylinder(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(0.955, 0.296, 0.0)),
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [-2.9, 3.3],
    );
    let c2 = cylinder(
        frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 0.389, 0.921)),
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [-3.1, 2.7],
    );
    let ring = torus(
        common::world(),
        3.0,
        1.0,
        Sense::Forward,
        [0.0, TAU],
        [0.0, TAU],
    );
    let sa = 1.0 / 3.0_f64;
    let n = v(0.0, -sa, (1.0 - sa * sa).sqrt());
    let pl = plane_side(
        frame(p(0.0, 0.0, 0.0), n, v(1.0, 0.0, 0.0)),
        [-5.0, 5.0],
        [-5.0, 5.0],
    );
    // The nodes: (0, +-1, 0) on both cylinders; (0, +-8/3, +-2 sqrt2 / 3) on the torus.
    let cases: [(&Side, &Side, &[Point3]); 2] = [
        (&c1, &c2, &[p(0.0, 1.0, 0.0), p(0.0, -1.0, 0.0)]),
        (
            &ring,
            &pl,
            &[
                p(0.0, 8.0 / 3.0, 8.0_f64.sqrt() / 3.0),
                p(0.0, -8.0 / 3.0, -(8.0_f64.sqrt()) / 3.0),
            ],
        ),
    ];
    for (a, b, nodes) in cases {
        let (an, bn) = (nurbs(a), nurbs(b));
        for f in forms(a, &an, b, &bn) {
            let (r, _) = ask(&f);
            let (again, _) = ask(&f);
            assert_eq!(format!("{r:?}"), format!("{again:?}"), "{}", f.0);
            let Ok(Answer::Traced(t)) = r else {
                panic!("{}: {r:?}", f.0)
            };
            assert!(!t.branches.is_empty(), "{}", f.0);
            if core::ptr::eq(a, &raw const ring) {
                for br in &t.branches {
                    let d = br.curve.domain();
                    for i in 0..=64 {
                        let s = d.min() + d.length() * f64::from(i) / 64.0;
                        let [x, y, z] = br.curve.point(s, Approach::Above).unwrap();
                        let q = p(x, y, z);
                        let off = [-1.0, 1.0]
                            .map(|c| ((q - p(c, 0.0, 0.0)).length() - 3.0).abs())
                            .into_iter()
                            .fold(f64::MAX, f64::min)
                            .max(n.dot(q - p(0.0, 0.0, 0.0)).abs());
                        assert!(off <= TOL, "{}: {q:?} {off} off the circles", f.0);
                    }
                }
            }
            for q in nodes {
                let d = t
                    .nodes
                    .iter()
                    .filter(|n| n.kind == NodeKind::Crossing)
                    .map(|n| (n.point - *q).length())
                    .fold(f64::MAX, f64::min);
                assert!(d <= TOL, "{}: no crossing node at {q:?} ({d})", f.0);
            }
        }
    }
}

/// A ball of radius 2 on its exact net, without its poles, and a post of radius 1 that
/// touches it inside at (2, 0, 0), a corner of four of the net's pieces: two branches cross
/// there, and the answer holds one node with four arms, beside the origin and 1000 mm out
/// (row PF7503).
#[test]
fn a_node_at_a_corner_of_a_net_s_pieces_is_one_node() {
    let (zero, tol) = (Accuracy::ZERO, Resolution::DEFAULT);
    for far in [0.0, 1000.0] {
        let at = |x: f64, y: f64, z: f64| p(x + far, y + far, z + far);
        let ball = sphere(
            frame(at(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(0.0, 1.0, 0.0)),
            2.0,
            Sense::Forward,
            [0.0, TAU],
            [-1.2, 1.2],
        );
        let post = cylinder(
            frame(at(1.0, 0.0, -3.0), v(0.0, 0.0, 1.0), v(0.6, 0.8, 0.0)),
            1.0,
            Sense::Forward,
            [0.0, TAU],
            [0.0, 6.0],
        );
        let (net, e) = nurbs(&ball);
        let r = intersect(
            &net,
            &e,
            &post.surface,
            &post.extent,
            [zero; 2],
            tol,
            scx_num::units::coincident(tol, zero, zero),
            &mut Budget::new(2_000_000),
            &Stop::new(),
        );
        let Ok(Answer::Traced(t)) = r else {
            panic!("at {far}: {r:?}")
        };
        let crossings: Vec<Point3> = (t.nodes.iter())
            .filter(|n| n.kind == NodeKind::Crossing)
            .map(|n| n.point)
            .collect();
        let [node] = crossings.as_slice() else {
            panic!("at {far}: crossing nodes {crossings:?}")
        };
        let bar = tol.zone().mm();
        assert!((*node - at(2.0, 0.0, 0.0)).length() <= bar, "{node:?}");
        // Four arms end at the node, and every point is on both surfaces.
        let mut arms = 0;
        for br in &t.branches {
            let d = br.curve.domain();
            for i in 0..=64 {
                let s = d.min() + d.length() * f64::from(i) / 64.0;
                let [x, y, z] = br.curve.point(s, Approach::Above).unwrap();
                let q = p(x, y, z) - at(0.0, 0.0, 0.0);
                let off = (q.length() - 2.0)
                    .abs()
                    .max((hypot(q.x - 1.0, q.y) - 1.0).abs());
                assert!(off <= bar, "at {far}: {q:?} is {off} off");
                let end = i == 0 || i == 64;
                arms += usize::from(end && (q - v(2.0, 0.0, 0.0)).length() <= 2.0 * bar);
            }
        }
        assert_eq!(arms, 4, "at {far}");
    }
}

/// A wall tangent to the cylinder r 10 about z along the line x = 10, y = 0 inside its
/// patch, moved along x by `dx`: the parabola `x = 10 + bend y^2` extruded along z, over
/// `y = -3 + width u - 1.3 v` and `z = 20 v`, so the line is slanted in uv and on no square's
/// edge. Three pieces along v, the middle one touching no rim. The control points are the
/// polar form of `y^2`.
fn wall(bend: f64, width: f64, dx: f64) -> Nb {
    wall_by(bend, width, |_| dx)
}

/// [`wall`] moved along x by a quadratic in v, `dx` its polar form.
fn wall_by(bend: f64, width: f64, dx: impl Fn([f64; 2]) -> f64) -> Nb {
    let y = |u: f64, v: f64| -3.0 + width * u - 1.3 * v;
    let (s, t) = (1.0 / 3.0, 2.0 / 3.0);
    let knots = |inner: &[f64]| {
        let k = [&[0.0; 3][..], inner, &[1.0; 3][..]].concat();
        scx_nurbs::KnotVector::new(2, k).unwrap()
    };
    let along = [[0.0, 0.0], [0.0, s], [s, t], [t, 1.0], [1.0, 1.0]];
    let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
        .iter()
        .flat_map(|&[a, b]| {
            along.map(|[c, d]| {
                let square = 0.5 * (y(a, c) * y(b, d) + y(a, d) * y(b, c));
                let (u, v) = (0.5 * (a + b), 0.5 * (c + d));
                [10.0 + dx([c, d]) + bend * square, y(u, v), 20.0 * v]
            })
        })
        .collect();
    let net = scx_nurbs_surface::Net::new(3, 5, points).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(&[]), knots(&[s, t]), net, None).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// The wall outside the cylinder (`bend`, `width`).
const OUTSIDE: (f64, f64) = (0.1, 7.1);

/// The wall inside it.
const INSIDE: (f64, f64) = (-0.1, 7.1);

/// The wall inside it, wide enough to cross the whole cylinder again at y = 10, outside the
/// window of [`bar`].
const INSIDE_WIDE: (f64, f64) = (-0.1, 15.0);

/// A flat wall.
const FLAT: (f64, f64) = (0.0, 7.1);

/// The cylinder the walls touch, one radian to each side of the line.
fn bar() -> Side {
    cylinder(
        common::world(),
        10.0,
        Sense::Forward,
        [-1.0, 1.0],
        [-1.0, 21.0],
    )
}

/// The branches of a wall and [`bar`], and the units they took.
fn walled(name: &'static str, w: &Nb) -> (Result<Vec<Branch>, SsiError>, u64) {
    let c = bar();
    let (r, used) = ask(&(name, (&w.0, w.1), (&c.surface, c.extent)));
    let r = r.map(|a| match a {
        Answer::Traced(t) => {
            assert!(t.touches.is_empty() && t.nodes.is_empty(), "{name}: {t:?}");
            t.branches
        }
        other @ Answer::Closed(_) => panic!("{name}: {other:?}"),
    });
    (r, used)
}

/// The one branch is a tangency on the line x = 10, y = 0.
fn on_the_line(name: &str, r: &Result<Vec<Branch>, SsiError>) {
    let Ok([b]) = r.as_deref() else {
        panic!("{name}: {r:?}")
    };
    on_truth(name, b, |q: Point3| hypot(q.x - 10.0, q.y));
    assert!((length(b) - 20.0).abs() <= 1e-6, "{name}: {}", length(b));
}

/// Two crossings along z, `y` to each side of the line.
fn crosses_at(name: &str, r: &Result<Vec<Branch>, SsiError>, y: f64) {
    let Ok([a, b]) = r.as_deref() else {
        panic!("{name}: {r:?}")
    };
    let mut sides = [a, b].map(|b| {
        assert_eq!(b.contact(), Contact::Transversal, "{name}");
        assert!((length(b) - 20.0).abs() <= 1e-4, "{name}: {}", length(b));
        let vs = verts(b);
        for q in &vs {
            let d = (q.y.abs() - y).abs();
            assert!(d <= 2.0 * TOL, "{name}: a vertex {d} from its line");
        }
        vs[0].y.signum()
    });
    sides.sort_by(f64::total_cmp);
    assert_eq!(sides, [-1.0, 1.0], "{name}");
}

/// Walls touching a cylinder along a line inside their patches (row PF692): one tangent
/// branch, on the line.
#[test]
fn a_wall_touches_a_cylinder_along_a_line() {
    for (name, (bend, width)) in [("outside", OUTSIDE), ("inside", INSIDE), ("flat", FLAT)] {
        on_the_line(name, &walled(name, &wall(bend, width, 0.0)).0);
    }
    // Row PF815: a net piece of the wide wall also crosses the whole cylinder, outside the
    // cylinder's window. Its squares there are split until their boxes leave the window, and
    // the answer is the same line.
    on_the_line(
        "wide",
        &walled("wide", &wall(INSIDE_WIDE.0, INSIDE_WIDE.1, 0.0)).0,
    );
}

/// Row PF815, the other side of its rule: with the cylinder's window two radians to each side,
/// the wide wall's second crossing (at y = 10, a quarter turn round) lies inside the face, so
/// the deep squares there are not split away. The answer never leaves that crossing out: it
/// is refused, or it holds a crossing as well as the tangency.
#[test]
fn a_wide_wall_crossing_inside_the_window_is_not_left_out() {
    let c = cylinder(
        common::world(),
        10.0,
        Sense::Forward,
        [-2.0, 2.0],
        [-1.0, 21.0],
    );
    let w = wall(INSIDE_WIDE.0, INSIDE_WIDE.1, 0.0);
    let (r, _) = ask(&("wide window", (&w.0, w.1), (&c.surface, c.extent)));
    match r {
        Err(SsiError::Unresolved { .. }) => {}
        Ok(Answer::Traced(t)) => assert!(
            t.branches
                .iter()
                .any(|b| b.contact() == Contact::Transversal),
            "{t:?}"
        ),
        other => panic!("{other:?}"),
    }
}

/// The wall moved five tolerances: clear of the cylinder it does not meet it, and pushed in
/// it crosses it in two lines, neither a tangency.
#[test]
fn a_wall_moved_off_its_tangency_is_clear_or_crosses_twice() {
    let out = 5.0 * TOL;
    let (clear, _) = walled("clear", &wall(INSIDE_WIDE.0, INSIDE_WIDE.1, -out));
    assert!(matches!(clear.as_deref(), Ok([])), "{clear:?}");
    let (deep, _) = walled("deep", &wall(INSIDE_WIDE.0, INSIDE_WIDE.1, out));
    // (10 + out - y^2 / 10)^2 + y^2 = 100, by the quadratic in y^2.
    let (b, k) = (0.2 * (10.0 + out) - 1.0, out * (out + 20.0));
    let y = (2.0 * k / (b + (b * b - 0.04 * k).sqrt())).sqrt();
    crosses_at("deep", &deep, y);
}

/// A flat wall dipping into the cylinder by one depth: a contact just under the tolerance,
/// and just over it two crossings 9.4e-3 apart, never a contact.
#[test]
fn a_dip_is_a_contact_only_within_the_tolerance() {
    let dip = |k: f64| walled("dip", &wall(FLAT.0, FLAT.1, -k * TOL)).0;
    let under = dip(0.99);
    on_the_line("under", &under);
    // The contact is within its bound of both surfaces. Their intersection, the two lines
    // where the wall crosses, is thousands of times further off (row PF816).
    let b = &under.unwrap()[0];
    let bound = b.certificate.curve.to_surfaces().mm();
    let d = 0.99 * TOL;
    let crossing = (d * (20.0 - d)).sqrt();
    for q in verts(b) {
        let on_wall = (q.x - (10.0 - d)).abs();
        let on_bar = (hypot(q.x, q.y) - 10.0).abs();
        assert!(on_wall.max(on_bar) <= bound, "{on_wall} {on_bar} {bound}");
        let off = hypot(q.x - (10.0 - d), q.y.abs() - crossing);
        assert!(off >= 1000.0 * bound, "{off} {bound}");
    }
    let just = dip(1.01);
    assert!(
        just.iter()
            .flatten()
            .all(|b| b.contact() != Contact::Tangent),
        "{just:?}"
    );
    let d = 1.1 * TOL;
    crosses_at("over", &dip(1.1), (d * (20.0 - d)).sqrt());
}

/// A flat wall whose dip grows from nothing at both ends of the line, so its two crossings
/// close there (row PF692): the trace follows them a long way and is refused at the ends,
/// after 26,000 to 103,000 units. Within the tolerance the floors answer it early; past it
/// they never do.
#[test]
fn a_dip_closing_at_its_ends_is_a_contact_found_early() {
    // `4 v (1 - v)`, deepest 1 at the middle.
    let dip = |k: f64| {
        let bow = |[c, d]: [f64; 2]| -k * TOL * (2.0 * (c + d) - 4.0 * c * d);
        walled("bow", &wall_by(FLAT.0, FLAT.1, bow))
    };
    for k in [0.01, 0.5, 0.99] {
        let (r, used) = dip(k);
        let Ok([b]) = r.as_deref() else {
            panic!("{k}: {r:?}")
        };
        assert_eq!(b.contact(), Contact::Tangent, "{k}");
        assert!((length(b) - 20.0).abs() <= 1e-6, "{k}: {}", length(b));
        // On both surfaces within the tolerance, and no further from the line than the
        // crossings are at the deepest point.
        let band = (20.0 * k * TOL).sqrt();
        for q in verts(b) {
            let v = q.z / 20.0;
            let on_wall = (q.x - (10.0 - k * TOL * 4.0 * v * (1.0 - v))).abs();
            let on_bar = (hypot(q.x, q.y) - 10.0).abs();
            assert!(on_wall.max(on_bar) <= 1.01 * TOL, "{k}: {on_wall} {on_bar}");
            assert!(q.y.abs() <= band, "{k}: {} from the line", q.y);
        }
        assert!(used <= 15_000, "{k}: {used} units");
    }
    for k in [1.01, 1.1, 2.0] {
        let (r, _) = dip(k);
        assert!(
            r.iter().flatten().all(|b| b.contact() != Contact::Tangent),
            "{k}: {r:?}"
        );
    }
}

/// A sheet on the plane z = 0 of `f` along its rim `v = 0`, meeting it there to the third
/// order: `x = 10 u`, `y = 4 v`, `z = c (1 + u / 2) v^3` in `f` (Bezier, cubic in v; no
/// extrusion), as a curvature section's net meets its support along its rail.
fn cubic_lip(f: &Frame, c: f64) -> Nb {
    let points = [0.0, 1.0]
        .iter()
        .flat_map(|&a| {
            let lift = c * (1.0 + 0.5 * a);
            [[0.0, 0.0], [4.0 / 3.0, 0.0], [8.0 / 3.0, 0.0], [4.0, lift]].map(|[y, z]| {
                let q = f.origin() + *f.x() * (10.0 * a) + *f.y() * y + *f.z() * z;
                [q.x, q.y, q.z]
            })
        })
        .collect();
    let knots = |p: usize| {
        let k = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        scx_nurbs::KnotVector::new(p, k).unwrap()
    };
    let net = scx_nurbs_surface::Net::new(2, 4, points).unwrap();
    let n = scx_nurbs_surface::NurbsSurface::new(knots(1), knots(3), net, None).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// Row PF1753: the sheet of [`cubic_lip`] above and below the plane, turned so that its
/// rim's control points are on the plane only within their rounding (as a fitted net's
/// are, and no closed form takes them). On its rim `g_dd` is zero, so no square there is a
/// valley square; the rim contact answers it: one tangent branch on the rim's line, 10 long,
/// either way the operands are asked.
#[test]
fn a_sheet_meeting_a_plane_to_the_third_order_along_its_rim_is_one_tangent_curve() {
    let f = frame(p(1.0, -2.0, 0.5), v(0.3, -0.2, 1.0), v(1.0, 0.4, 0.1));
    let floor = plane_side(f, [-1.0, 11.0], [-1.0, 5.0]);
    let off = |q: Point3| {
        let d = q - f.origin();
        hypot(d.dot(*f.y()), d.dot(*f.z()))
    };
    for c in [2.0, -2.0] {
        let sheet = cubic_lip(&f, c);
        for (form, a, b) in [
            (
                "plane first",
                (&floor.surface, floor.extent),
                (&sheet.0, sheet.1),
            ),
            (
                "sheet first",
                (&sheet.0, sheet.1),
                (&floor.surface, floor.extent),
            ),
        ] {
            let name = format!("{c} {form}");
            let (r, used) = ask(&("rim", a, b));
            println!("{name}: {used} units");
            let t = match r {
                Ok(Answer::Traced(t)) => t,
                other => panic!("{name}: {other:?}"),
            };
            let [b] = t.branches.as_slice() else {
                panic!("{name}: {t:?}")
            };
            on_truth(&name, b, off);
            // The rim's far end is stored a rounding under the plane. The sheet that rises from it
            // comes up through the plane once more, some tolerances in from the rim: the answer
            // says that it may. The one that falls is under it from there on.
            let want = (c > 0.0).then_some(Owed::BesideTangent);
            assert_eq!(t.owed, want, "{name}");
            assert!((length(b) - 10.0).abs() <= 1e-6, "{name}: {}", length(b));
        }
    }
}

/// A wall tangent to the cylinder along a line and crossing it along another, in one answer:
/// the wide wall of [`INSIDE_WIDE`] (`x = 10 - y^2 / 10`, over y from -4.3 to 12) against the
/// cylinder r 10 with its window two radians to each side. The wall meets the cylinder where
/// `(10 - y^2 / 10)^2 + y^2 = 100`, that is at `y^2 (y^2 - 100) = 0`: touching along `y = 0`
/// (the line x = 10) and crossing along `y = 10` (the line x = 0, a quarter turn round, in
/// the window; the other crossing, y = -10, is past the wall). Both are 20 long.
///
/// (Row PF815's test of the same pair, `a_wide_wall_crossing_inside_the_window_is_not_left_out`,
/// accepts a refusal; this one is the closed form: a tangent branch and a crossing branch, with
/// no node between them, or a typed refusal that names no wrong curve.)
#[test]
fn a_tangent_line_beside_a_crossing_line_is_traced_as_both() {
    let c = cylinder(
        common::world(),
        10.0,
        Sense::Forward,
        [-2.0, 2.0],
        [-1.0, 21.0],
    );
    let w = wall(INSIDE_WIDE.0, INSIDE_WIDE.1, 0.0);
    let (r, used) = ask(&(
        "tangent beside crossing",
        (&w.0, w.1),
        (&c.surface, c.extent),
    ));
    println!("tangent beside crossing: {used} units");
    let t = match r {
        Ok(Answer::Traced(t)) => t,
        other => panic!("{other:?}"),
    };
    assert!(t.touches.is_empty() && t.nodes.is_empty(), "{t:?}");
    let [a, b] = t.branches.as_slice() else {
        panic!("{t:?}")
    };
    let (tangent, crossing) = if a.contact() == Contact::Tangent {
        (a, b)
    } else {
        (b, a)
    };
    on_truth("tangent beside crossing", tangent, |q: Point3| {
        hypot(q.x - 10.0, q.y)
    });
    assert!(
        (length(tangent) - 20.0).abs() <= 1e-6,
        "{}",
        length(tangent)
    );
    assert_eq!(crossing.contact(), Contact::Transversal);
    assert!(
        (length(crossing) - 20.0).abs() <= 1e-4,
        "{}",
        length(crossing)
    );
    for q in verts(crossing) {
        assert!(hypot(q.x, q.y - 10.0) <= 2.0 * TOL, "{q:?}");
    }
}

/// A sheet meeting its plane along its rim `v = 0` and along an interior line `v = 1/2`: the
/// plane `z = 0` of `f` and the sheet `x = 10 u`, `y = 4 v`, `z = c v^3 (v - 1/2)^2` in `f` (a
/// Bezier quintic in v, no extrusion). The height is zero to the third order on the rim and
/// to the second at `v = 1/2`, where it does not change sign: so the contact is two tangent
/// lines, `y = 0` (the sheet's rim) and `y = 2` (its inside), each 10 long, and the sheet is
/// clear of the plane elsewhere. After [`a_sheet_meeting_a_plane_to_the_third_order_along_its_rim_is_one_tangent_curve`],
/// with a second contact inside.
#[test]
fn a_rim_contact_and_an_interior_contact_are_two_tangent_curves() {
    let f = frame(p(1.0, -2.0, 0.5), v(0.3, -0.2, 1.0), v(1.0, 0.4, 0.1));
    let floor = plane_side(f, [-1.0, 11.0], [-1.0, 5.0]);
    // Power coefficients of z / c in v: v^5 - v^4 + v^3 / 4. Its Bezier ordinates are
    // `b_i = sum_j C(i, j) / C(5, j) a_j`.
    let a = [0.0, 0.0, 0.0, 0.25, -1.0, 1.0];
    let choose = |n: usize, k: usize| -> f64 {
        (1..=k).fold(1.0, |acc, j| acc * (n + 1 - j) as f64 / j as f64)
    };
    let ordinate = |i: usize| -> f64 {
        (0..=i.min(5))
            .map(|j| choose(i, j) / choose(5, j) * a[j])
            .sum()
    };
    let sheet = |c: f64| -> Nb {
        let points = [0.0, 1.0]
            .iter()
            .flat_map(|&s| {
                (0..=5).map(move |i| {
                    let lift = c * ordinate(i);
                    let q = f.origin()
                        + *f.x() * (10.0 * s)
                        + *f.y() * (4.0 * i as f64 / 5.0)
                        + *f.z() * lift;
                    [q.x, q.y, q.z]
                })
            })
            .collect();
        let knots = |p: usize| {
            let k = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            scx_nurbs::KnotVector::new(p, k).unwrap()
        };
        let net = scx_nurbs_surface::Net::new(2, 6, points).unwrap();
        let n = scx_nurbs_surface::NurbsSurface::new(knots(1), knots(5), net, None).unwrap();
        let e = n.domain();
        (Surface::Nurbs(Arc::new(n)), e)
    };
    // The two lines of contact, as distances from a point: y = 0 and y = 2 in `f`.
    let off = |q: Point3| {
        let d = q - f.origin();
        let z = d.dot(*f.z());
        [0.0, 2.0]
            .map(|y| hypot(d.dot(*f.y()) - y, z))
            .into_iter()
            .fold(f64::MAX, f64::min)
    };
    for c in [20.0, 200.0] {
        let s = sheet(c);
        for (form, x, y) in [
            ("plane first", (&floor.surface, floor.extent), (&s.0, s.1)),
            ("sheet first", (&s.0, s.1), (&floor.surface, floor.extent)),
        ] {
            let name = format!("{c} {form}");
            let (r, used) = ask(&("rim and inside", x, y));
            println!("{name}: {used} units");
            // Each contact as its two ends (a closed-form answer: a tangent line over its span;
            // a traced one: the first and last vertex of its branch), 10 long on y = 0 and y = 2.
            let ends: Vec<[Point3; 2]> = match r {
                Ok(Answer::Closed(Intersection::Pieces { curves, points })) => {
                    assert!(points.is_empty(), "{name}: {points:?}");
                    curves
                        .iter()
                        .map(|k| {
                            assert_eq!(k.contact, Contact::Tangent, "{name}");
                            [k.span.min(), k.span.max()].map(|t| k.curve.point(t))
                        })
                        .collect()
                }
                Ok(Answer::Traced(t)) => {
                    assert!(t.touches.is_empty() && t.nodes.is_empty(), "{name}: {t:?}");
                    // third order on the rim: under its rounding for five tolerances beside it
                    assert_eq!(t.owed, Some(Owed::BesideTangent), "{name}");
                    t.branches
                        .iter()
                        .map(|b| {
                            on_truth(&name, b, off);
                            let vs = verts(b);
                            [vs[0], vs[vs.len() - 1]]
                        })
                        .collect()
                }
                other => panic!("{name}: {other:?}"),
            };
            assert_eq!(ends.len(), 2, "{name}: {ends:?}");
            for [a, z] in &ends {
                assert!(off(*a) <= 1e-9 && off(*z) <= 1e-9, "{name}: {a:?} {z:?}");
                assert!(
                    ((*z - *a).length() - 10.0).abs() <= 1e-6,
                    "{name}: {a:?} {z:?}"
                );
            }
            let mut ys: Vec<f64> = ends
                .iter()
                .map(|[a, _]| (*a - f.origin()).dot(*f.y()))
                .collect();
            ys.sort_by(f64::total_cmp);
            assert!(
                ys[0].abs() <= 1e-6 && (ys[1] - 2.0).abs() <= 1e-6,
                "{name}: {ys:?}"
            );
        }
    }
}

/// A wall against [`bar`] along the line x = 10, y = 0: `x = 10 + dx + p(y) + v q(y)` with
/// `p` and `q` of power coefficients `a` and `b` in `y` (one length), over `y = -3 + 7.1 u` and
/// `z = 20 v` (a Bezier of their degree in `u`, linear in `v`). The line is the parameter
/// line `u = 3 / 7.1`, on no square's edge; with `q` the wall is no extrusion along the
/// cylinder's axis.
fn wall_of(a: &[f64], b: &[f64], dx: f64) -> Nb {
    let n = a.len() - 1;
    // The power coefficients in `u` of `p(-3 + 7.1 u)`, by Horner's rule on polynomials.
    let in_u = |a: &[f64]| {
        let mut x = vec![0.0; n + 1];
        for &c in a.iter().rev() {
            let mut next = vec![0.0; n + 1];
            for (k, &xk) in x.iter().enumerate() {
                next[k] += -3.0 * xk;
                if k < n {
                    next[k + 1] += 7.1 * xk;
                }
            }
            next[0] += c;
            x = next;
        }
        x
    };
    let choose = |n: usize, k: usize| -> f64 {
        (1..=k).fold(1.0, |acc, j| acc * (n + 1 - j) as f64 / j as f64)
    };
    let ordinates = |x: Vec<f64>| -> Vec<f64> {
        (0..=n)
            .map(|i| (0..=i).map(|j| choose(i, j) / choose(n, j) * x[j]).sum())
            .collect()
    };
    let (pa, pb) = (ordinates(in_u(a)), ordinates(in_u(b)));
    let points = (0..=n)
        .flat_map(|i| {
            let y = -3.0 + 7.1 * i as f64 / n as f64;
            [
                [10.0 + dx + pa[i], y, 0.0],
                [10.0 + dx + pa[i] + pb[i], y, 20.0],
            ]
        })
        .collect();
    let knots = |p: usize| {
        let k = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        scx_nurbs::KnotVector::new(p, k).unwrap()
    };
    let net = scx_nurbs_surface::Net::new(n + 1, 2, points).unwrap();
    let s = scx_nurbs_surface::NurbsSurface::new(knots(n), knots(1), net, None).unwrap();
    let e = s.domain();
    (Surface::Nurbs(Arc::new(s)), e)
}

/// Row `SM12` (the pin's `trace2d::contact_curve`): the wall `x = 10 - y^2 / 20 + c (1 + v / 2)
/// y^3` against the cylinder r 10, `x^2 + y^2 - 100 = 20 c (1 + v / 2) y^3 + O(y^4)` on it: it
/// crosses the cylinder along the line with its normal parallel to the cylinder's there, a
/// contact of the third order. `g_uu` changes sign on the line, so no square on it is a
/// valley square either way; `g_uuu` is of one sign, and the zero set of `g_uu` is the contact
/// curve: one tangent curve on the line, 20 long.
#[test]
fn a_wall_crossing_a_cylinder_to_the_third_order_is_one_tangent_curve() {
    for c in [0.01, -0.01] {
        let name = format!("cubic {c}");
        let w = wall_of(&[0.0, 0.0, -0.05, c], &[0.0, 0.0, 0.0, 0.5 * c], 0.0);
        on_the_line(&name, &walled("cubic", &w).0);
    }
}

/// The wall `x = 10 + p(y)` (`p` of power coefficients `a`) over `y = -3 + 7.1 u - 1.3 v` and
/// `z = 20 v`: a Bezier of `p`'s degree in each parameter, so the line x = 10, y = 0 is slanted
/// in uv (from `u = 3 / 7.1` at `v = 0` to `u = 4.3 / 7.1` at `v = 1`) and leaves squares
/// through their corners as well as their sides.
fn slanted_wall(a: &[f64], slant: f64) -> Nb {
    let n = a.len() - 1;
    // Power coefficients in (u, v), `c[i][j]` of `u^i v^j`, of a polynomial in `y`.
    let product = |x: &[Vec<f64>], y: &[Vec<f64>]| {
        let mut out = vec![vec![0.0; n + 1]; n + 1];
        for (i, xi) in x.iter().enumerate() {
            for (j, &xij) in xi.iter().enumerate() {
                for (k, yk) in y.iter().enumerate() {
                    for (l, &ykl) in yk.iter().enumerate() {
                        if i + k <= n && j + l <= n {
                            out[i + k][j + l] += xij * ykl;
                        }
                    }
                }
            }
        }
        out
    };
    let mut y = vec![vec![0.0; n + 1]; n + 1];
    y[0][0] = -3.0;
    y[1][0] = 7.1;
    y[0][1] = -slant;
    let mut z = vec![vec![0.0; n + 1]; n + 1];
    z[0][1] = 20.0;
    // Horner's rule in `y`.
    let mut x = vec![vec![0.0; n + 1]; n + 1];
    for &c in a.iter().rev() {
        x = product(&x, &y);
        x[0][0] += c;
    }
    x[0][0] += 10.0;
    let choose = |n: usize, k: usize| -> f64 {
        (1..=k).fold(1.0, |acc, j| acc * (n + 1 - j) as f64 / j as f64)
    };
    let ordinates = |c: &[Vec<f64>]| -> Vec<Vec<f64>> {
        (0..=n)
            .map(|i| {
                (0..=n)
                    .map(|j| {
                        let mut s = 0.0;
                        for (k, ck) in c.iter().enumerate().take(i + 1) {
                            for (l, &ckl) in ck.iter().enumerate().take(j + 1) {
                                s +=
                                    choose(i, k) / choose(n, k) * choose(j, l) / choose(n, l) * ckl;
                            }
                        }
                        s
                    })
                    .collect()
            })
            .collect()
    };
    let (bx, by, bz) = (ordinates(&x), ordinates(&y), ordinates(&z));
    let points = (0..=n)
        .flat_map(|i| (0..=n).map(move |j| (i, j)))
        .map(|(i, j)| [bx[i][j], by[i][j], bz[i][j]])
        .collect();
    let knots = || {
        let k = [vec![0.0; n + 1], vec![1.0; n + 1]].concat();
        scx_nurbs::KnotVector::new(n, k).unwrap()
    };
    let net = scx_nurbs_surface::Net::new(n + 1, n + 1, points).unwrap();
    let s = scx_nurbs_surface::NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let e = s.domain();
    (Surface::Nurbs(Arc::new(s)), e)
}

/// Row PF2035: the wall `x = 10 - y^2 / 20 + c y^3` over the slanted [`slanted_wall`] against
/// the cylinder r 10 crosses it to the third order along the line x = 10, y = 0 (as
/// [`a_wall_crossing_a_cylinder_to_the_third_order_is_one_tangent_curve`]), but the contact
/// curve runs slanted across the squares: those it leaves through an edge as well as a side
/// are crossed along part of their columns only. Slanted by 1.3 the line also runs exactly
/// through the grid vertex u = 17 / 32, v = 19 / 32, leaving four squares at their corners.
/// Both refused `Unresolved` on main. One tangent curve on the line, 20 long.
#[test]
fn a_slanted_third_order_crossing_of_a_cylinder_is_one_tangent_curve() {
    for c in [-0.01, 0.01] {
        let name = format!("slanted cubic {c}");
        for slant in [1.37, 1.3] {
            let w = slanted_wall(&[0.0, 0.0, -0.05, c], slant);
            on_the_line(&format!("{name} {slant}"), &walled("slanted cubic", &w).0);
        }
    }
}

/// Row `SM12`: the wall `x = 10 + dx - y^2 / 20 + c (1 + v / 2) y^4` against the cylinder
/// r 10, `x^2 + y^2 - 100 = (1 / 400 + 20 c (1 + v / 2)) y^4 + O(y^6)` on it at `dx = 0`: a
/// contact of the fourth order along the line, `g_uu` zero on it: one tangent curve. Moved
/// along x, never a tangency: the curve's band is the pin's resolution (2.8e-4 here), and a
/// wall moved by half the tolerance has its zeros, or its least gap, 0.15 from the line (the
/// pin's Taylor proof does not hold; it is refused, as on main); past the tolerance it is
/// clear or crosses twice.
#[test]
fn a_wall_touching_a_cylinder_to_the_fourth_order_is_a_contact_to_the_resolution() {
    let c = 1e-3;
    let wall = |dx: f64| {
        wall_of(
            &[0.0, 0.0, -0.05, 0.0, c],
            &[0.0, 0.0, 0.0, 0.0, 0.5 * c],
            dx,
        )
    };
    on_the_line("fourth", &walled("fourth", &wall(0.0)).0);
    for dx in [0.5 * TOL, -0.5 * TOL, 5.0 * TOL, -5.0 * TOL] {
        let (r, _) = walled("fourth off", &wall(dx));
        assert!(
            r.iter().flatten().all(|b| b.contact() != Contact::Tangent),
            "{dx}: {r:?}"
        );
    }
}

/// Row PF2036: the walls `x = 10 - y^2 / 20 + c y^3` (an order-3 crossing) and `x = 10 - y^2
/// / 20 - y^4 / 8000 + c y^5` (order 5) extruded along the cylinder r 10's axis go to the
/// closed extrusion route. The truth is the line x = 10, y = 0, where the normals are
/// parallel: one tangent line, 20 long. The route's root of the distance alone stood
/// anywhere where `c y^3` is below the rounding (2.6e-5 off, `Transversal`); the pin's
/// (303f928276) is `Tangent` up to 7e-5 off, and twice in one order
/// (`bug:odd-order-crossing-line-off-and-doubled`). With `c < 0` a near piece of the profile
/// stood apart from the band (the cylinder's lower bound is loose on a wide piece), so the
/// route fell through: the cubic was traced on the field path, the quintic refused there.
/// Row PF2049: such a piece is halved until its enclosure is within half the tolerance, and
/// both go to the route.
#[test]
fn a_wall_extruded_along_a_cylinder_crossing_it_to_an_odd_order_is_one_tangent_line() {
    let c = bar();
    for (name, a) in [
        ("cubic", vec![0.0, 0.0, -0.05, 0.01]),
        ("cubic -", vec![0.0, 0.0, -0.05, -0.01]),
        ("quintic", vec![0.0, 0.0, -0.05, 0.0, -1.0 / 8000.0, 0.01]),
        (
            "quintic -",
            vec![0.0, 0.0, -0.05, 0.0, -1.0 / 8000.0, -0.01],
        ),
    ] {
        let flat = vec![0.0; a.len()];
        let w = wall_of(&a, &flat, 0.0);
        for (order, f) in [
            ("wall first", (name, (&w.0, w.1), (&c.surface, c.extent))),
            (
                "cylinder first",
                (name, (&c.surface, c.extent), (&w.0, w.1)),
            ),
        ] {
            let (r, _) = ask(&f);
            let Ok(Answer::Closed(Intersection::Pieces { curves, points })) = &r else {
                panic!("{name} {order}: {r:?}")
            };
            let [curve] = curves.as_slice() else {
                panic!("{name} {order}: {curves:?}")
            };
            assert!(points.is_empty(), "{name} {order}: {points:?}");
            assert_eq!(curve.contact, Contact::Tangent, "{name} {order}");
            assert!(
                (curve.span.max() - curve.span.min() - 20.0).abs() <= 1e-9,
                "{name} {order}: {:?}",
                curve.span
            );
            for t in [curve.span.min(), curve.span.max()] {
                let q = curve.curve.point(t);
                assert!(
                    (q.x - 10.0).abs() <= 1e-12 && q.y.abs() <= 1e-12,
                    "{name} {order}: {q:?}"
                );
            }
        }
    }
}

/// Two rods (r 3 along x, r 2 along a direction `deg` degrees off it) crossing one above the
/// other, the upper dipping `1e-6` into the lower (row PF2874): the overlap is a lens far
/// thinner than the coincidence, one touch at the top of the lower rod, however the rods
/// cross. At 30 to 60 degrees the field path traced the lens's loop, and the graph squares
/// around it each claimed a touch at their side; the scattered claims refused it
/// `Unresolved`, where square on it was one touch.
#[test]
fn rods_crossing_at_a_slant_a_hair_into_each_other_touch_once() {
    let (ra, rb, h) = (3.0, 2.0, 1e-6);
    let res = Resolution::default();
    let rod = |o: Point3, along: scx_num::vector3d::Vec3, r: f64| {
        let side = along.cross(v(0.0, 0.0, 1.0));
        let c =
            scx_surface::Cylinder::new(frame(o, along, side), Length::from_mm(r), Sense::Forward)
                .unwrap();
        let s = Surface::Cylinder(c);
        // `u` runs along the circle by length: the whole of it is one period.
        let round = s.domain().u.period().unwrap();
        let e = Extent2d::from_bounds(0.0, 0.0, round, 20.0).unwrap();
        (s, e)
    };
    for deg in [30.0_f64, 45.0, 60.0, 90.0] {
        let t = deg.to_radians();
        let along = v(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.0);
        let a = rod(p(-10.0, 0.0, 0.0), v(1.0, 0.0, 0.0), ra);
        let b = rod(p(-10.0 * along.x, -10.0 * along.y, ra + rb - h), along, rb);
        for (x, y, way) in [(&a, &b, "ab"), (&b, &a, "ba")] {
            let got = scx_ssi::general::intersect(
                &x.0,
                &x.1,
                &y.0,
                &y.1,
                [Accuracy::ZERO; 2],
                res,
                res.approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{deg} {way}: {e:?}"));
            assert!(
                got.branches.is_empty() && got.nodes.is_empty(),
                "{deg} {way}: {got:?}"
            );
            let [touch] = got.touches.as_slice() else {
                panic!("{deg} {way}: {:?}", got.touches)
            };
            let d = (touch.point - p(0.0, 0.0, ra - 0.5 * h)).length();
            assert!(d <= TOL, "{deg} {way}: touch {:?} off by {d}", touch.point);
        }
    }
}
