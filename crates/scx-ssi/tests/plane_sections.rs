// Written for solidcorex. Apache-2.0.
//! The plane sections (research 63 SS5) against the exact sections (testkit T5,
//! `scx_testkit::ssi`): every answer's curves and points lie on both surfaces and inside
//! both extents, their kinds are the truth's, every truth point inside both extents lies on
//! an answer's piece (so an empty answer is checked, not trusted), a crossing curve runs
//! along `n_s x n_plane`, and `General` comes only where the truth has no closed form. A
//! cone's parabola, which the exact truth never reaches, is checked against the cone's
//! generators met with the plane, and so is every cone answer. Each answer also comes
//! through `intersect` both ways (63 SS2): the surface first the same, the plane first the
//! same pieces run the other way.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

mod common;

use common::*;
use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_base::hash::Rng;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_surface::{Closed, Surface};
use scx_testkit::curve_surface as cs;
use scx_testkit::dd::Dd;
use scx_testkit::ssi::{self, Section};

/// What the truth owes: its pieces' sample points inside both extents.
fn owed(s: &Side, pl: &Side, truth: &[ssi::Piece]) -> Vec<Point3> {
    let mut out = Vec::new();
    for piece in truth {
        let pts: Vec<Point3> = match piece.curve {
            ssi::Curve::Point(q) => vec![tpoint(q)],
            ssi::Curve::Line { origin, direction } => {
                let (o, d) = (tpoint(origin), tvec(direction));
                let t0 = -(o - pl_origin(pl)).dot(d) / d.dot(d);
                let span = 200.0 / d.length();
                (0..=1000)
                    .map(|i| o + d * (t0 - span + 2.0 * span * f64::from(i) / 1000.0))
                    .collect()
            }
            // A branch runs both ways from its vertex.
            ssi::Curve::Hyperbola { .. } => (0..=4000)
                .map(|i| {
                    tpoint(
                        piece
                            .curve
                            .point(Dd::new(-10.0 + 20.0 * f64::from(i) / 4000.0)),
                    )
                })
                .collect(),
            _ => (0..720)
                .map(|i| tpoint(piece.curve.point(Dd::new(TAU * f64::from(i) / 720.0))))
                .collect(),
        };
        out.extend(
            pts.into_iter()
                .filter(|&q| inside(s, q, -MARGIN) && inside(pl, q, -MARGIN)),
        );
    }
    out
}

/// What a cone's section owes, from the cone alone: each of `n` generators met with the
/// plane (one division each, so to a few units of the last place), where that lies inside
/// both extents. Empty for another kind.
fn generators_owed(s: &Side, pl: &Side, n: u32) -> Vec<Point3> {
    let Surface::Cone(k) = &s.surface else {
        return Vec::new();
    };
    let (o, x, y, z) = axes_of(&s.surface).unwrap();
    let kk = fmath::tan(k.half_angle());
    let apex = o + z * (-k.radius().mm() / kk);
    let nv = n_of(pl);
    let delta = nv.dot(pl_origin(pl) - apex);
    (0..n)
        .filter_map(|i| {
            let (sn, cs) = fmath::sin_cos(TAU * f64::from(i) / f64::from(n));
            let dir = (x * cs + y * sn) * kk + z;
            let lambda = delta / nv.dot(dir);
            (lambda.is_finite() && lambda * kk >= 0.0).then(|| apex + dir * lambda)
        })
        .filter(|&q| inside(s, q, -MARGIN) && inside(pl, q, -MARGIN))
        .collect()
}

fn n_of(pl: &Side) -> Vec3 {
    match &pl.surface {
        Surface::Plane(k) => *k.frame().z(),
        _ => unreachable!(),
    }
}

fn pl_origin(pl: &Side) -> Point3 {
    match &pl.surface {
        Surface::Plane(k) => k.frame().origin(),
        _ => unreachable!(),
    }
}

/// What an expected answer is, beyond the truth's checks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Expect {
    /// Checked against the truth only.
    Truth,
    /// `General`.
    General,
    /// Torus meridians: the truth has no closed form; on both surfaces and inside only.
    Meridians(usize),
    /// A cone section the truth has no closed form for (a parabola): `General`, or pieces
    /// checked against the generators.
    Generators,
}

/// `back`, the plane-first answer, is `got` seen from the plane: the same kinds of piece in
/// the same order, each between the same ends run the other way (a tangent curve either
/// way, as `n_a x n_b` vanishes along it; a whole turn by its kind only), the same touch
/// points, and a coincidence's pieces as many (each judged against the sides).
fn reversed(name: &str, got: &Closed<Intersection>, back: &Closed<Intersection>) {
    let near = |p: Point3, q: Point3| p.distance(q) <= 1e-9 * (1.0 + p.to_vec().length());
    match (got.as_solved(), back.as_solved()) {
        (None, None) => {}
        (Some(Intersection::Empty), Some(Intersection::Empty)) => {}
        (Some(Intersection::Coincident(p)), Some(Intersection::Coincident(bp))) => {
            assert_eq!(p.len(), bp.len(), "{name}: coincident pieces {p:?} {bp:?}")
        }
        (
            Some(Intersection::Pieces { curves, points }),
            Some(Intersection::Pieces {
                curves: bc,
                points: bp,
            }),
        ) => {
            assert_eq!(curves.len(), bc.len(), "{name}: pieces {got:?} {back:?}");
            for (a, b) in curves.iter().zip(bc) {
                assert_eq!(
                    core::mem::discriminant(&a.curve),
                    core::mem::discriminant(&b.curve),
                    "{name}: kinds {a:?} {b:?}"
                );
                assert_eq!(a.contact, b.contact, "{name}: contact");
                let ends = |c: &analytic::IntersectionCurve| {
                    (c.curve.point(c.span.min()), c.curve.point(c.span.max()))
                };
                let ((a0, a1), (b0, b1)) = (ends(a), ends(b));
                let (la, lb) = (a.span.max() - a.span.min(), b.span.max() - b.span.min());
                let whole = la >= TAU - 1e-12 && lb >= TAU - 1e-12;
                assert!(
                    whole
                        || (near(a0, b1) && near(a1, b0))
                        || (a.contact == Contact::Tangent && near(a0, b0) && near(a1, b1)),
                    "{name}: ends {a0:?} {a1:?} against {b1:?} {b0:?}"
                );
            }
            assert_eq!(points.len(), bp.len(), "{name}: points");
            for (p, q) in points.iter().zip(bp) {
                assert!(near(p.point, q.point), "{name}: point {p:?} {q:?}");
            }
        }
        _ => panic!("{name}: {got:?} against plane-first {back:?}"),
    }
}

/// Checks the section of `s` by `pl` and returns it.
fn check(name: &str, s: &Side, pl: &Side, expect: Expect) -> Closed<Intersection> {
    let Surface::Plane(plane) = &pl.surface else {
        unreachable!()
    };
    let got = analytic::section_by_plane(
        &s.surface,
        &s.extent,
        plane,
        &pl.extent,
        Resolution::new(Length::from_mm(TOL)).unwrap(),
    );
    // Through `intersect` both ways, the same answer (the extents swap for coincident).
    let acc = Accuracy::new(Length::from_mm(TOL)).unwrap();
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    let via = analytic::intersect(
        &s.surface,
        &s.extent,
        &pl.surface,
        &pl.extent,
        [acc, acc],
        res,
    );
    assert_eq!(via, got, "{name}: intersect differs from section_by_plane");
    let back = analytic::intersect(
        &pl.surface,
        &pl.extent,
        &s.surface,
        &s.extent,
        [acc, acc],
        res,
    );
    reversed(name, &got, &back);
    let truth = ssi::intersect(&s.kind, &pl.kind);
    // A cylinder or cone wholly off the plane is empty even where its section has no
    // closed form: the truth's samples check it below.
    let off = matches!(got.as_solved(), Some(Intersection::Empty))
        && matches!(s.surface, Surface::Cylinder(_) | Surface::Cone(_));
    if expect == Expect::Generators && got.is_general() {
        return got;
    }
    if expect == Expect::General && !off {
        if let (Some(Intersection::Empty), Surface::Torus(k)) = (got.as_solved(), &s.surface) {
            // Past the torus's extent along the normal (the core circle's `major s` and the
            // tube's `minor`), where the truth has no closed form.
            let n = n_of(pl);
            let d = n.dot(pl_origin(pl) - k.frame().origin());
            let s = n.cross(*k.frame().z()).length();
            assert!(
                d.abs() > s * k.major().mm() + k.minor().mm(),
                "{name}: torus empty inside the bound"
            );
            return got;
        }
        assert!(got.is_general(), "{name}: expected General, got {got:?}");
        match &truth {
            Err(ssi::Error::NoClosedForm | ssi::Error::Undecided) => {}
            Ok(Section::Curves(t)) => assert!(
                t.iter().any(|q| truth_class(&q.curve) == Class::Other),
                "{name}: General where the truth is closed: {t:?}"
            ),
            other => panic!("{name}: General against truth {other:?}"),
        }
        return got;
    }
    let Some(answer) = got.as_solved() else {
        panic!("{name}: General, truth {truth:?}");
    };
    let n_p = *plane.frame().z();
    let (curves, points) = match answer {
        Intersection::Coincident(p) => {
            assert_eq!(truth, Ok(Section::Coincident), "{name}");
            judge_overlap(name, s, pl, p);
            if let Some(Intersection::Coincident(bp)) = back.as_solved() {
                judge_overlap(&format!("{name} (plane first)"), pl, s, bp);
            }
            return got;
        }
        Intersection::Empty => (&[][..], &[][..]),
        Intersection::Pieces { curves, points } => (&curves[..], &points[..]),
        _ => unreachable!(),
    };
    let tpieces: Vec<ssi::Piece> = match (&truth, expect) {
        (_, Expect::Meridians(n)) => {
            assert_eq!(curves.len(), n, "{name}: meridians {answer:?}");
            Vec::new()
        }
        (_, Expect::Generators) => Vec::new(),
        (Ok(Section::Curves(t)), _) => t.clone(),
        (Ok(Section::Empty), _) => Vec::new(),
        (other, _) => panic!("{name}: truth {other:?}"),
    };
    // On both surfaces: a crossing to rounding, a touch within the tolerance (63 SS4).
    let on = |q: Point3, contact: Contact| {
        let (a, b) = (
            cs::distance(&s.kind, arr(q)).unwrap(),
            cs::distance(&pl.kind, arr(q)).unwrap(),
        );
        let tol = match contact {
            Contact::Transversal => ON * (1.0 + q.to_vec().length()),
            Contact::Tangent => touch_tol(q),
        };
        assert!(
            a <= tol && b <= tol,
            "{name}: {q:?} off the surfaces by {a:e}, {b:e}"
        );
        assert!(
            inside(s, q, 1e-7) && inside(pl, q, 1e-7),
            "{name}: {q:?} outside an extent"
        );
    };
    for c in curves {
        let (t0, t1) = (c.span.min(), c.span.max());
        for i in 0..=32 {
            on(
                c.curve.point(t0 + (t1 - t0) * f64::from(i) / 32.0),
                c.contact,
            );
        }
        // A touch may stand for crossings within the tolerance (the owed points judge it).
        if expect == Expect::Truth && c.contact == Contact::Transversal {
            let k = class(&c.curve);
            assert!(
                tpieces
                    .iter()
                    .any(|q| truth_class(&q.curve) == k && contact(q.contact) == c.contact),
                "{name}: no truth piece of kind {k:?} contact {:?}: {tpieces:?}",
                c.contact
            );
        }
        if c.contact == Contact::Transversal {
            let tm = 0.5 * (t0 + t1);
            let q = c.curve.point(tm);
            let h = 1e-6 * (1.0 + (t1 - t0));
            let tangent = c.curve.point(tm + h) - c.curve.point(tm - h);
            if let Some(n_s) = normal_at(s, q) {
                let want = n_s.cross(n_p);
                if want.length() > 1e-6 {
                    assert!(tangent.dot(want) > 0.0, "{name}: runs against n_s x n_p");
                }
            }
        }
    }
    let tiny = |t: &ssi::Piece| match t.curve {
        ssi::Curve::Point(_) => true,
        ssi::Curve::Circle { a, b, .. } | ssi::Curve::Ellipse { a, b, .. } => {
            tvec(a).length().max(tvec(b).length()) <= TOL
        }
        _ => false,
    };
    for q in points {
        on(q.point, q.contact);
        if expect == Expect::Truth && q.contact == Contact::Transversal {
            assert!(
                tpieces
                    .iter()
                    .any(|t| contact(t.contact) == q.contact || tiny(t)),
                "{name}: point {q:?} against {tpieces:?}"
            );
        }
    }
    for q in owed(s, pl, &tpieces)
        .into_iter()
        .chain(generators_owed(s, pl, 2000))
    {
        let near_curve = curves
            .iter()
            .map(|c| distance_to(&c.curve, c.span.min(), c.span.max(), q))
            .fold(f64::INFINITY, f64::min);
        let near_point = points
            .iter()
            .map(|x| x.point.distance(q))
            .fold(f64::INFINITY, f64::min);
        assert!(
            near_curve.min(near_point) <= 1e-7 * (1.0 + q.to_vec().length())
                || absorbed(s, pl, curves, points, q),
            "{name}: truth point {q:?} missed by {}; got {got:?}; truth {tpieces:?}; extent {:?} step {:?}",
            near_curve.min(near_point),
            s.extent,
            s.step
        );
    }
    judge_depth(name, s, pl, curves);
    got
}

fn counts(got: &Closed<Intersection>) -> (usize, usize) {
    match got.as_solved() {
        Some(Intersection::Pieces { curves, points }) => (curves.len(), points.len()),
        _ => (0, 0),
    }
}

fn kinds(got: &Closed<Intersection>) -> Vec<(Class, Contact)> {
    match got.as_solved() {
        Some(Intersection::Pieces { curves, .. }) => curves
            .iter()
            .map(|c| (class(&c.curve), c.contact))
            .collect(),
        _ => Vec::new(),
    }
}

fn big_plane(o: Point3, n: Vec3, x: Vec3) -> Side {
    plane_side(frame(o, n, x), [-50.0, 50.0], [-50.0, 50.0])
}

// ---------------------------------------------------------------- planes

#[test]
fn plane_plane() {
    let a = plane_side(world(), [-2.0, 3.0], [-1.0, 4.0]);
    let tilted = big_plane(p(0.5, 0.0, 0.0), v(1.0, 0.0, 0.3), v(0.0, 1.0, 0.0));
    let got = check("oblique", &a, &tilted, Expect::Truth);
    assert_eq!(kinds(&got), vec![(Class::Line, Contact::Transversal)]);
    let above = big_plane(p(0.0, 0.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    assert_eq!(
        check("parallel", &a, &above, Expect::Truth).solved(),
        Some(Intersection::Empty)
    );
    let same = plane_side(
        frame(p(1.0, 1.0, 0.0), v(0.0, 0.0, -1.0), v(0.0, 1.0, 0.0)),
        [-1.0, 1.0],
        [-1.0, 1.0],
    );
    assert!(matches!(
        check("coincident", &a, &same, Expect::Truth).solved(),
        Some(Intersection::Coincident(_))
    ));
    let far = plane_side(
        frame(p(40.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-1.0, 1.0],
        [-1.0, 1.0],
    );
    // Coincident planes whose extents miss: the truth (complete planes) says coincident;
    // the extents make it empty.
    let got = analytic::section_by_plane(
        &far.surface,
        &far.extent,
        match &a.surface {
            Surface::Plane(k) => k,
            _ => unreachable!(),
        },
        &a.extent,
        Resolution::new(Length::from_mm(TOL)).unwrap(),
    );
    assert_eq!(got.solved(), Some(Intersection::Empty));
    judge_overlap("far", &far, &a, &[]);
    // Turned a little and moved: a polygon, judged by samples of each plane's extent.
    for (n, turn) in [0.3_f64, 1.0, 2.5, -0.7].into_iter().enumerate() {
        let (sn, cs) = fmath::sin_cos(turn);
        let b = plane_side(
            frame(
                p(2.0, 2.5, 0.0),
                v(0.0, 0.0, if n % 2 == 0 { 1.0 } else { -1.0 }),
                v(cs, sn, 0.0),
            ),
            [-1.5, 2.0],
            [-1.0, 1.25],
        );
        let got = check(&format!("turned {n}"), &a, &b, Expect::Truth);
        assert!(matches!(got.solved(), Some(Intersection::Coincident(pc)) if pc.len() == 1));
    }
    // Edge to edge: a piece of no width.
    let next = plane_side(
        frame(p(4.0, 0.0, 0.0), v(0.0, 0.0, -1.0), v(-1.0, 0.0, 0.0)),
        [-1.0, 1.0],
        [-1.0, 1.0],
    );
    let got = check("edge to edge", &a, &next, Expect::Truth);
    let Some(Intersection::Coincident(pc)) = got.as_solved() else {
        panic!("edge to edge: {got:?}")
    };
    assert!(
        pc.len() == 1 && pc[0].on_a.iter().all(|q| q.x == 3.0),
        "{pc:?}"
    );
    // A plane crossing the plane outside the extent: empty, checked.
    let off = big_plane(p(10.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    assert_eq!(
        check("off", &a, &off, Expect::Truth).solved(),
        Some(Intersection::Empty)
    );
}

// ---------------------------------------------------------------- cylinders

#[test]
fn cylinder_sections() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let c = cylinder(world(), 2.0, sense, TURN, [-3.0, 3.0]);
        let across = big_plane(p(0.0, 0.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        assert_eq!(
            kinds(&check("circle", &c, &across, Expect::Truth)),
            vec![(Class::Circle, Contact::Transversal)]
        );
        let oblique = big_plane(p(0.0, 0.0, 0.5), v(0.3, 0.2, 1.0), v(1.0, 0.0, -0.3));
        assert_eq!(
            kinds(&check("ellipse", &c, &oblique, Expect::Truth)),
            vec![(Class::Ellipse, Contact::Transversal)]
        );
        let steep = big_plane(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.6), v(0.0, 1.0, 0.0));
        let got = check("clipped ellipse", &c, &steep, Expect::Truth);
        assert_eq!(counts(&got), (2, 0));
        let along = big_plane(p(1.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        assert_eq!(
            kinds(&check("two lines", &c, &along, Expect::Truth)),
            vec![(Class::Line, Contact::Transversal); 2]
        );
        let touching = big_plane(p(2.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        assert_eq!(
            kinds(&check("tangent line", &c, &touching, Expect::Truth)),
            vec![(Class::Line, Contact::Tangent)]
        );
        let apart = big_plane(p(2.5, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        assert_eq!(
            check("apart", &c, &apart, Expect::Truth).solved(),
            Some(Intersection::Empty)
        );
        let above = big_plane(p(0.0, 0.0, 4.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        assert_eq!(
            check("above", &c, &above, Expect::Truth).solved(),
            Some(Intersection::Empty)
        );
    }
    // Half a cylinder: the circle's arc, the lines on one side only.
    let half = cylinder(world(), 2.0, Sense::Forward, [0.0, PI], [-3.0, 3.0]);
    let across = big_plane(p(0.0, 0.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    assert_eq!(
        counts(&check("half circle", &half, &across, Expect::Truth)),
        (1, 0)
    );
    let along = big_plane(p(0.0, 1.0, 0.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0));
    assert_eq!(
        counts(&check("half lines", &half, &along, Expect::Truth)),
        (2, 0)
    );
    let below = big_plane(p(0.0, -1.0, 0.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0));
    assert_eq!(
        check("half empty", &half, &below, Expect::Truth).solved(),
        Some(Intersection::Empty)
    );
    // A small plane extent clips the circle to an arc.
    let small = plane_side(
        frame(p(2.0, 0.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-0.5, 0.5],
        [-0.5, 0.5],
    );
    let full = cylinder(world(), 2.0, Sense::Forward, TURN, [-3.0, 3.0]);
    assert_eq!(counts(&check("arc", &full, &small, Expect::Truth)), (1, 0));
}

/// The plane spans less than two zones along the axis. Its section
/// has equal half-chords at opposite ends. In the first case the
/// arc crosses hundreds of zones. In the second it stays close to
/// the generator but the clipped generator leaves the plane.
#[test]
fn a_narrow_plane_strip_across_a_cylinder_keeps_its_arcs() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let c = cylinder(world(), 2.0, sense, TURN, [-3.0, 3.0]);
        for (slope, width) in [(-0.006, 2e-6), (0.006, 2e-6), (-0.6, TOL), (0.6, TOL)] {
            let strip = plane_side(
                frame(p(0.0, 0.0, 0.0), v(slope, 0.0, 1.0), Vec3::Y),
                [-2.5, 2.5],
                [-width, width],
            );
            let got = check("narrow strip", &c, &strip, Expect::Truth);
            assert_eq!(kinds(&got), vec![(Class::Ellipse, Contact::Transversal); 2]);
        }
    }
}

/// The same narrow strips beside the cylinder's side (PF7630), where the plane passes the
/// generator nearest it by less than the tolerance only because it is nearly square to it: the
/// strip inside the wall holds two arcs, each `2e-3` long and no touch, and the strip whose middle
/// misses the wall by `1e-6` still cuts the one arc that joins them. Clear of the wall it has none.
#[test]
fn a_narrow_plane_strip_at_a_cylinders_side_is_no_touch() {
    let ellipse = (Class::Ellipse, Contact::Transversal);
    for sense in [Sense::Forward, Sense::Reversed] {
        let c = cylinder(world(), 2.0, sense, [-3.0, 3.0], [-3.0, 3.0]);
        for slope in [-0.006, 0.006] {
            for (at, width, arcs) in [
                (2.0 - 1.1e-6, 1e-6, 2),
                (2.0 + 1e-6, 2e-6, 1),
                (2.0 + 4e-6, 1e-6, 0),
            ] {
                let strip = plane_side(
                    frame(p(at, 0.0, 0.0), v(slope, 0.0, 1.0), Vec3::Y),
                    [-2.5, 2.5],
                    [-width, width],
                );
                let got = check(&format!("strip at {at}"), &c, &strip, Expect::Truth);
                assert_eq!(kinds(&got), vec![ellipse; arcs], "{sense:?} {slope} {at}");
            }
        }
    }
}

/// A strip nearly square to the axis whose plane passes the wall's nearest generator by `0.9`
/// tolerances (PF7630). That generator lies within the tolerance over the heights the two share,
/// but the plane face clips a line by its foot, which the stand-off moves along the axis: the
/// line it leaves ends `2.6` tolerances off the plane. The section is the ellipse's arcs. The
/// ellipse passes the generator `0.9 / 0.8` tolerances from the strip's middle: `0.325` past the
/// side of a strip `0.8` to either side, so its two arcs join there within the tolerance, and
/// more than one past the side of a strip of `0.1`, whose two arcs stay apart. A wall that
/// itself ends within the tolerance of the plane has one arc: its own end line, `0.5` off,
/// would run `2.5` off. On a strip so narrow that the arcs are points it is those two, not
/// one touch beside them.
#[test]
fn a_strip_beside_a_generator_it_clips_off_centre_is_no_touch() {
    let ellipse = (Class::Ellipse, Contact::Transversal);
    for sense in [Sense::Forward, Sense::Reversed] {
        for slope in [-0.6, 0.6] {
            let strip = |width: f64| {
                plane_side(
                    frame(p(2.0 - 0.9 * TOL, 0.0, 0.0), v(slope, 0.0, 0.8), Vec3::Y),
                    [-2.5, 2.5],
                    [-width, width],
                )
            };
            let whole = cylinder(world(), 2.0, sense, TURN, [-3.0, 3.0]);
            let got = check("joined arcs", &whole, &strip(0.8 * TOL), Expect::Truth);
            assert_eq!(kinds(&got), vec![ellipse], "{sense:?} {slope}");
            // The strip's far side stands at `x = 2 - 1.54 TOL`: the arc ends there on both sides.
            let x = 2.0 - 1.54 * TOL;
            let y = ((2.0 - x) * (2.0 + x)).sqrt();
            if let Some(Intersection::Pieces { curves, .. }) = got.as_solved() {
                let mut ends = [curves[0].span.min(), curves[0].span.max()]
                    .map(|t| curves[0].curve.point(t).y);
                ends.sort_by(f64::total_cmp);
                assert!(
                    (ends[0] + y).abs() <= 1e-10 && (ends[1] - y).abs() <= 1e-10,
                    "{sense:?} {slope}: {ends:?} against {y}"
                );
            }
            let got = check("two arcs", &whole, &strip(0.1 * TOL), Expect::Truth);
            assert_eq!(kinds(&got), vec![ellipse; 2], "{sense:?} {slope}");
            let got = check("two points", &whole, &strip(1e-12), Expect::Truth);
            assert_eq!(counts(&got), (0, 2), "{sense:?} {slope}: {got:?}");
            for u in [[1e-4, 3.0], [-3.0, -1e-4]] {
                let part = cylinder(world(), 2.0, sense, u, [-3.0, 3.0]);
                let got = check("ending wall", &part, &strip(0.8 * TOL), Expect::Truth);
                assert_eq!(kinds(&got), vec![ellipse], "{sense:?} {slope} {u:?}");
            }
        }
    }
}

/// A strip across the cylinder's middle and one just inside its side, on the NURBS forms: the
/// traced arcs lie on both exact surfaces and end where the strip's sides cut the wall (PF7630).
#[test]
fn a_narrow_plane_strip_across_a_nurbs_cylinder_keeps_its_arcs() {
    let slope: f64 = 0.006;
    let c = cylinder(world(), 2.0, Sense::Forward, TURN, [-3.0, 3.0]);
    let f = frame(p(0.7, 0.0, 0.0), v(slope, 0.0, 1.0), Vec3::Y);
    let width = 1e-3;
    let strip = plane_side(f, [-2.5, 2.5], [-width, width]);
    let ends = [-width, width]
        .map(|w| {
            let q = p(0.7, 0.0, 0.0) + *f.y() * w;
            let y = (4.0 - q.x * q.x).sqrt();
            [p(q.x, y, q.z), p(q.x, -y, q.z)]
        })
        .concat();
    let n = *f.z();
    let on = |q: Point3| {
        [
            n.dot(q - f.origin()).abs(),
            (fmath::hypot(q.x, q.y) - 2.0).abs(),
        ]
    };
    planar_net("strip", &strip, &c, 2, on, &ends);
}

/// A plane square to a cylinder's axis only within the tolerance (PF2776): the circle of the
/// cylinder's radius about the axis's point in the plane, written in the plane, its points on
/// the plane to rounding and within `r s^2 / 2` of the cylinder. Square to the axis instead it
/// would stand `r s` off the plane.
#[test]
fn a_plane_a_hair_off_square_cuts_its_circle_in_the_plane() {
    let r = 2.5;
    for sense in [Sense::Forward, Sense::Reversed] {
        for s in [1e-9, 5e-9] {
            let c = cylinder(world(), r, sense, TURN, [-3.0, 3.0]);
            let n = v(s * fmath::cos(0.7), s * fmath::sin(0.7), 1.0);
            let x = v(1.0, 0.0, -s * fmath::cos(0.7));
            let pl = big_plane(p(0.3, -0.2, 1.0), n, x);
            let got = check("near square", &c, &pl, Expect::Truth);
            let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                panic!("{got:?}")
            };
            let [piece] = curves.as_slice() else {
                panic!("{curves:?}")
            };
            let scx_curve::Curve::Circle(k) = &piece.curve else {
                panic!("{:?}", piece.curve)
            };
            assert_eq!(k.radius().mm(), r);
            let (nu, o) = (n_of(&pl), pl_origin(&pl));
            assert!(k.frame().z().cross(nu).length() <= 1e-15, "s {s}");
            for i in 0..16 {
                let q = piece.curve.point(i as f64 * TAU / 16.0);
                assert!(nu.dot(q - o).abs() <= 1e-15 * 8.0, "s {s}: off the plane");
                let off = r - fmath::hypot(q.x, q.y);
                assert!(
                    (-1e-15..=0.5 * r * s * s + 1e-15 * 8.0).contains(&off),
                    "s {s}: {off} off the cylinder"
                );
            }
        }
    }
}

// ---------------------------------------------------------------- cones

/// The plane ends just past the apex. The middle of the extra length is within
/// the tolerance, but the generator ends at the apex (issue 4164).
#[test]
fn a_generator_stops_at_the_apex() {
    for sense in [Sense::Forward, Sense::Reversed] {
        for sign in [-1.0, 1.0] {
            let along = v(0.0, 0.0, sign * sense.sign());
            let heights = if sign > 0.0 { [0.0, 4.0] } else { [-4.0, 0.0] };
            let wall = cone(world(), 0.0, sign * 0.4, sense, TURN, heights);
            let cut = plane_side(
                frame(Point3::ORIGIN, Vec3::X, along),
                [-1.5 * TOL, 3.0],
                [-3.0, 3.0],
            );
            let Some(Intersection::Pieces { curves, points }) = analytic_empty(&wall, &cut) else {
                panic!("expected two generators")
            };
            assert!(points.is_empty());
            assert_eq!(curves.len(), 2);
            for c in curves {
                assert_eq!(
                    (class(&c.curve), c.contact),
                    (Class::Line, Contact::Transversal)
                );
                let [a, b] =
                    [c.span.min(), c.span.max()].map(|t| c.curve.point(t).to_vec().dot(along));
                assert!(
                    a.min(b).abs() <= ON && (a.max(b) - 3.0).abs() <= ON,
                    "{a}, {b}"
                );
            }
        }
    }
}

#[test]
fn cone_sections() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let c = cone(world(), 1.0, 0.4, sense, TURN, [-1.5, 3.0]);
        let across = big_plane(p(0.0, 0.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        assert_eq!(
            kinds(&check("circle", &c, &across, Expect::Truth)),
            vec![(Class::Circle, Contact::Transversal)]
        );
        let oblique = big_plane(p(0.0, 0.0, 1.0), v(0.2, 0.1, 1.0), v(1.0, 0.0, -0.2));
        assert_eq!(
            kinds(&check("ellipse", &c, &oblique, Expect::Truth)),
            vec![(Class::Ellipse, Contact::Transversal)]
        );
        // The apex's height along the axis, and in the world (the axis is z times the sense).
        let apex_z = -1.0 / fmath::tan(0.4);
        let apex_w = apex_z * sense.sign();
        let low = cone(world(), 1.0, 0.4, sense, TURN, [apex_z, 3.0]);
        let shallow = big_plane(p(0.0, 0.0, apex_w), v(0.1, 0.0, 1.0), v(1.0, 0.0, -0.1));
        let got = check("apex", &low, &shallow, Expect::Truth);
        assert_eq!(counts(&got), (0, 1));
        let steep = big_plane(p(0.0, 0.0, apex_w), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        assert_eq!(
            kinds(&check("generators", &low, &steep, Expect::Truth)),
            vec![(Class::Line, Contact::Transversal); 2]
        );
        // Along the axis off it: the branch on the nappe, its vertex below the extent's
        // height, so in two pieces.
        let hyperbola = big_plane(p(0.3, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        assert_eq!(
            kinds(&check("hyperbola", &c, &hyperbola, Expect::Truth)),
            vec![(Class::Hyperbola, Contact::Transversal); 2]
        );
        let tilted = big_plane(p(0.5, 0.2, 1.0), v(1.0, 0.1, 0.15), v(0.0, 1.0, 0.0));
        assert_eq!(
            kinds(&check("hyperbola tilted", &c, &tilted, Expect::Truth)),
            vec![(Class::Hyperbola, Contact::Transversal)]
        );
        // Parallel to a generator (square to it turned into the plane): a parabola, one
        // piece inside it, and outside it (the other nappe) nothing.
        for (h, pieces) in [(-1.5, 1), (1.5, 0)] {
            let (sn, cs) = fmath::sin_cos(0.4);
            let normal = v(cs, 0.0, -sn * sense.sign());
            let on = p(1.0 + h * cs, 0.0, -h * sn * sense.sign());
            let par = big_plane(on, normal, v(0.0, 1.0, 0.0));
            let got = check("parabola", &c, &par, Expect::Generators);
            assert_eq!(
                kinds(&got),
                vec![(Class::Parabola, Contact::Transversal); pieces],
                "parabola at {h}"
            );
        }
        // Square to the axis past the apex: only the other nappe, outside the domain.
        let beyond = big_plane(
            p(0.0, 0.0, (apex_z - 1.0) * sense.sign()),
            v(0.0, 0.0, 1.0),
            v(1.0, 0.0, 0.0),
        );
        let wide = cone(world(), 1.0, 0.4, sense, TURN, [apex_z - 2.0, 3.0]);
        assert_eq!(analytic_empty(&wide, &beyond), Some(Intersection::Empty));
    }
}

/// The answer without the truth's completeness (the truth's cone has both nappes; the
/// kind has one).
fn analytic_empty(s: &Side, pl: &Side) -> Option<Intersection> {
    let Surface::Plane(plane) = &pl.surface else {
        unreachable!()
    };
    analytic::section_by_plane(
        &s.surface,
        &s.extent,
        plane,
        &pl.extent,
        Resolution::new(Length::from_mm(TOL)).unwrap(),
    )
    .solved()
}

// ---------------------------------------------------------------- spheres

#[test]
fn sphere_sections() {
    for sense in [Sense::Forward, Sense::Reversed] {
        // Axis-aligned: a rounded frame is exactly a slight ellipsoid to the truth.
        let s = sphere(
            frame(p(1.0, -2.0, 0.5), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            3.0,
            sense,
            TURN,
            [-FRAC_PI_2, FRAC_PI_2],
        );
        let cut = big_plane(p(1.0, -2.0, 1.5), v(0.2, 0.0, 1.0), v(1.0, 0.0, -0.2));
        assert_eq!(
            kinds(&check("circle", &s, &cut, Expect::Truth)),
            vec![(Class::Circle, Contact::Transversal)]
        );
        let top = big_plane(p(1.0, -2.0, 3.5), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        assert_eq!(counts(&check("touch", &s, &top, Expect::Truth)), (0, 1));
        let miss = big_plane(p(1.0, -2.0, 3.6), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        assert_eq!(
            check("miss", &s, &miss, Expect::Truth).solved(),
            Some(Intersection::Empty)
        );
    }
    // A cap: latitudes clip a meridian plane's circle.
    let cap = sphere(world(), 2.0, Sense::Forward, TURN, [0.5, FRAC_PI_2]);
    let meridian = big_plane(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    assert_eq!(
        counts(&check("cap meridian", &cap, &meridian, Expect::Truth)),
        (1, 0)
    );
    let band = sphere(world(), 2.0, Sense::Forward, [0.5, 4.0], [-0.5, 0.7]);
    let oblique = big_plane(p(0.0, 0.0, 0.3), v(0.4, -0.3, 1.0), v(1.0, 0.0, -0.4));
    check("band", &band, &oblique, Expect::Truth);
}

// ---------------------------------------------------------------- tori

/// The depth rule (63 SS4): a plane within the tolerance of a surface's top, inside or
/// out, touches it once at the deepest point; past the tolerance it crosses (inside) or
/// misses (outside). Each answer is checked against the truth, whose crossings a touch
/// stands for when the run between them stays within the tolerance.
#[test]
fn depth_rule() {
    // (depth inside the surface, the answer's kinds)
    let cases = |touch: Vec<(Class, Contact)>, cross: Vec<(Class, Contact)>| {
        [
            (0.5 * TOL, touch.clone()),
            (0.0, touch.clone()),
            (-0.5 * TOL, touch),
            (4.0 * TOL, cross),
            (-4.0 * TOL, Vec::new()),
        ]
    };
    let s = sphere(world(), 2.0, Sense::Forward, TURN, [-FRAC_PI_2, FRAC_PI_2]);
    for (n, (d, want)) in cases(vec![], vec![(Class::Circle, Contact::Transversal)])
        .into_iter()
        .enumerate()
    {
        let pl = big_plane(p(0.0, 0.0, 2.0 - d), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        let got = check(&format!("sphere {n}"), &s, &pl, Expect::Truth);
        assert_eq!(kinds(&got), want, "sphere {n}: {got:?}");
        assert_eq!(counts(&got).1, usize::from(n < 3), "sphere {n}: {got:?}");
    }
    let c = cylinder(world(), 1.0, Sense::Forward, TURN, [-2.0, 2.0]);
    let lines = vec![
        (Class::Line, Contact::Transversal),
        (Class::Line, Contact::Transversal),
    ];
    for (n, (d, want)) in cases(vec![(Class::Line, Contact::Tangent)], lines)
        .into_iter()
        .enumerate()
    {
        let pl = big_plane(p(1.0 - d, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
        let got = check(&format!("cylinder {n}"), &c, &pl, Expect::Truth);
        assert_eq!(kinds(&got), want, "cylinder {n}: {got:?}");
    }
    let t = torus(world(), 2.0, 0.5, Sense::Forward, TURN, TURN);
    let rings = vec![
        (Class::Circle, Contact::Transversal),
        (Class::Circle, Contact::Transversal),
    ];
    for (n, (d, want)) in cases(vec![(Class::Circle, Contact::Tangent)], rings)
        .into_iter()
        .enumerate()
    {
        let pl = big_plane(p(0.0, 0.0, 0.5 - d), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        let got = check(&format!("torus {n}"), &t, &pl, Expect::Truth);
        assert_eq!(kinds(&got), want, "torus {n}: {got:?}");
    }
    // A cone's tangent plane along a generator, turned about the apex across it: within
    // the tolerance over the extent, one touch; turned further, two generators.
    let k = cone(world(), 1.0, 0.5, Sense::Forward, TURN, [-1.0, 1.0]);
    let (sa, ca) = fmath::sin_cos(0.5);
    let apex = p(0.0, 0.0, -1.0 / fmath::tan(0.5));
    let along = v(sa, 0.0, ca);
    for (n, (tilt, want)) in [
        (1e-12, vec![(Class::Line, Contact::Tangent)]),
        (
            1e-3,
            vec![
                (Class::Line, Contact::Transversal),
                (Class::Line, Contact::Transversal),
            ],
        ),
    ]
    .into_iter()
    .enumerate()
    {
        // The tangent plane's normal, turned about the generator's square in the plane.
        let nrm = v(ca, 0.0, -sa) * fmath::cos(tilt) + along * fmath::sin(tilt);
        let pl = big_plane(apex, nrm, v(0.0, 1.0, 0.0));
        // The apex is not exact in doubles, so the truth meets a slight hyperbola: the
        // pieces are checked against the generators instead.
        let got = check(&format!("cone {n}"), &k, &pl, Expect::Generators);
        assert_eq!(kinds(&got), want, "cone {n}: {got:?}");
    }
}

/// The depth rule on a cone, for a plane a hair less steep than the generators: the exact
/// section is an ellipse (a needle about one generator, or a point at the apex) where a
/// steeper plane's is a pair of generators. With the plane turned by `lean` about the apex in
/// the generator's meridian and moved `off` from it, the generator leaves the plane by at most
/// `off + L sin lean` over the extent, `L` its length from the apex: within the tolerance the
/// answer is the tangent generator, as it is on the steeper side.
///
/// A plane meant to be tangent has a `lean` of rounding only. `e = nz^2 - k^2 s^2` is then at
/// most `16 u (nz^2 + k^2 s^2)`, `u = 2^-53` (the frames' unit vectors, `tan` and the products
/// are each a few `u`): a strip of 1e-14 of the length, far under the tolerance.
#[test]
fn a_cone_and_a_plane_a_hair_less_steep_than_its_generators() {
    let line = vec![(Class::Line, Contact::Tangent)];
    let ellipse = vec![(Class::Ellipse, Contact::Transversal)];
    let half = 0.5;
    let (sa, ca) = fmath::sin_cos(half);
    let apex_z = -1.0 / fmath::tan(half);
    let (v0, v1) = (-1.0, 1.0);
    let length = (v1 - apex_z) / ca;
    for sense in [Sense::Forward, Sense::Reversed] {
        let k = cone(world(), 1.0, half, sense, TURN, [v0, v1]);
        // The same cone down to its apex, where a short ellipse lies.
        let whole = cone(world(), 1.0, half, sense, TURN, [apex_z, v1]);
        let up = sense.sign();
        let apex = p(0.0, 0.0, apex_z * up);
        // (the cone, lean, offset into the cone, the answer)
        for (n, (body, lean, off, want)) in [
            // Rounding alone, either way.
            (&k, 1e-16, 0.0, line.clone()),
            (&k, 4e-16, 1e-16, line.clone()),
            (&k, 4e-16, -1e-16, line.clone()),
            // Just inside the tolerance, by the lean, the offset and both.
            (&k, 0.9 * TOL / length, 0.0, line.clone()),
            (&k, 0.45 * TOL / length, 0.45 * TOL, line.clone()),
            (&k, 0.45 * TOL / length, -0.45 * TOL, line.clone()),
            // Just outside it, through the apex: only the apex is met, off the extent.
            (&k, 4.0 * TOL / length, 0.0, Vec::new()),
            // Just outside it, a true needle 4 TOL deep: `e = 2 k lean`, so its
            // semi-axes are `off / (2 lean) = 0.5` and `sqrt(off k / 2)`, about 1e-4.
            (&whole, 4.0 * TOL, 4.0 * TOL, ellipse.clone()),
        ]
        .into_iter()
        .enumerate()
        {
            let (sl, cl) = fmath::sin_cos(lean);
            // The outward normal at the generator of angle 0, leaned toward the axis's base:
            // the plane stands off every generator but at the apex.
            let tangent = v(ca, 0.0, -sa * up);
            let along = v(sa, 0.0, ca * up);
            let nrm = tangent * cl - along * sl;
            let pl = big_plane(apex - nrm * off, nrm, v(0.0, 1.0, 0.0));
            let got = check(&format!("{sense:?} {n}"), body, &pl, Expect::Generators);
            assert_eq!(kinds(&got), want, "{sense:?} {n}: {got:?}");
        }
    }
}

/// A plane tangent to a cone along a generator is met along that one line at every half angle, as a
/// drafted wall meets its corner's cone. The plane's lean and the cone's slope are each rounded, and
/// so are `|nz| - s k` and `nz^2 - k^2 s^2`, which are zero in truth: at 9 and 13 degrees and many
/// others the first came out at or below zero and the second above it, and the section was the apex
/// alone (row `PF12068`). Stated every tenth of a degree, in both senses.
#[test]
fn a_plane_tangent_to_a_cone_meets_it_along_one_line_at_every_half_angle() {
    for tenths in 1..=300 {
        let half = f64::from(tenths) / 10.0 * (PI / 180.0);
        let (sa, ca) = fmath::sin_cos(half);
        for sense in [Sense::Forward, Sense::Reversed] {
            let up = sense.sign();
            let k = cone(world(), 3.0, half, sense, TURN, [0.0, 4.0]);
            // the outward normal at the generator of angle 0, and a point on it
            let wall = big_plane(p(3.0, 0.0, 0.0), v(ca, 0.0, -sa * up), v(0.0, 1.0, 0.0));
            let got = check(
                &format!("{tenths} {sense:?}"),
                &k,
                &wall,
                Expect::Generators,
            );
            let line = vec![(Class::Line, Contact::Tangent)];
            assert_eq!(kinds(&got), line, "{tenths} {sense:?}: {got:?}");
        }
    }
}

/// The tangent plane's lean and the cone's slope are each a rounding out, which says nothing of the
/// kind of their section. Over a metre the generator is the touch whichever way they round. Over a
/// million kilometres the plane may leave it by more than the tolerance, so no line is given. The first angle is one whose two readings of the sign differ.
#[test]
fn a_tangent_plane_s_rounding_counts_over_the_cone_s_length() {
    let angles = (1..=300).map(|tenths| f64::from(tenths) / 10.0 * (PI / 180.0));
    for half in core::iter::once(0.71492).chain(angles) {
        let (sa, ca) = fmath::sin_cos(half);
        for sense in [Sense::Forward, Sense::Reversed] {
            let up = sense.sign();
            let section = |long: f64| {
                let k = cone(world(), 3.0, half, sense, TURN, [0.0, long]);
                let at = frame(p(3.0, 0.0, 0.0), v(ca, 0.0, -sa * up), v(0.0, 1.0, 0.0));
                let wall = plane_side(at, [-2.0 * long, 2.0 * long], [-2.0 * long, 2.0 * long]);
                let Surface::Plane(plane) = &wall.surface else {
                    unreachable!()
                };
                let res = Resolution::new(Length::from_mm(TOL)).unwrap();
                analytic::section_by_plane(&k.surface, &k.extent, plane, &wall.extent, res)
            };
            let near = section(1.0e3);
            let line = vec![(Class::Line, Contact::Tangent)];
            assert_eq!(kinds(&near), line, "{half} {sense:?}: {near:?}");
            let far = section(1.0e12);
            assert!(kinds(&far).is_empty(), "{half} {sense:?}: {far:?}");
            assert!(half != 0.71492 || far.is_general(), "{sense:?}: {far:?}");
        }
    }
}

/// Two planes that a rounded difference says touch a cone of radius 3 and that stand off it by more
/// than the tolerance: one tangent within a unit of the last place over a cone five million
/// kilometres long (the generator is 1.34e-5 off at its end), and one whose origin lies 2^40 up its
/// slope, so that its stored normal puts it 1.247e-5 off over the whole 10 mm. Neither gets a line.
/// The same planes over a short cone, their origin near it, touch it.
#[test]
fn a_tangent_line_is_held_to_the_plane_as_stored() {
    let section = |half: f64, up: f64, long: f64| {
        let (sh, ch) = fmath::sin_cos(half);
        let k = cone(world(), 3.0, half, Sense::Forward, TURN, [0.0, long]);
        let at = p(3.0 + up * fmath::tan(half), 0.0, up);
        let at = frame(at, v(ch, 0.0, -sh), v(0.0, 1.0, 0.0));
        let wide = 2.0 * (long + up);
        let wall = plane_side(at, [-wide, wide], [-wide, wide]);
        let Surface::Plane(plane) = &wall.surface else {
            unreachable!()
        };
        let res = Resolution::new(Length::from_mm(TOL)).unwrap();
        analytic::section_by_plane(&k.surface, &k.extent, plane, &wall.extent, res)
    };
    let far_up = fmath::exp2(40.0);
    for (half, up, long) in [(0.009, 0.0, 5_418_731_071_652.181), (0.107, far_up, 10.0)] {
        let got = section(half, up, long);
        assert!(got.is_general(), "{half} {up} {long}: {got:?}");
    }
    // Nor does an origin that far up say that the plane misses the cone.
    for tenths in 1..=300 {
        let half = f64::from(tenths) / 10.0 * (PI / 180.0);
        assert!(section(half, far_up, 10.0).is_general(), "{half}");
    }
    let line = vec![(Class::Line, Contact::Tangent)];
    for half in [0.009, 0.107] {
        for (up, long) in [(0.0, 10.0), (4.0, 10.0), (0.0, 1.0e3), (1.0e6, 10.0)] {
            let got = section(half, up, long);
            assert_eq!(kinds(&got), line, "{half} {up} {long}: {got:?}");
        }
    }
}

#[test]
fn torus_sections() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let t = torus(world(), 3.0, 1.0, sense, TURN, TURN);
        let across = big_plane(p(0.0, 0.0, 0.5), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        assert_eq!(
            kinds(&check("two circles", &t, &across, Expect::Truth)),
            vec![(Class::Circle, Contact::Transversal); 2]
        );
        let top = big_plane(p(0.0, 0.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        assert_eq!(
            kinds(&check("top circle", &t, &top, Expect::Truth)),
            vec![(Class::Circle, Contact::Tangent)]
        );
        let miss = big_plane(p(0.0, 0.0, 1.2), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
        assert_eq!(
            check("miss", &t, &miss, Expect::Truth).solved(),
            Some(Intersection::Empty)
        );
        let meridian = big_plane(p(0.0, 0.0, 0.0), v(1.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
        check("meridians", &t, &meridian, Expect::Meridians(2));
        let oblique = big_plane(p(0.0, 0.0, 0.2), v(0.3, 0.0, 1.0), v(1.0, 0.0, -0.3));
        check("spiric", &t, &oblique, Expect::General);
    }
    // The outer half of the tube: each meridian loses its inner half; across the axis the
    // inner circle goes.
    let outer = torus(
        world(),
        3.0,
        1.0,
        Sense::Forward,
        TURN,
        [-FRAC_PI_2, FRAC_PI_2],
    );
    let meridian = big_plane(p(0.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0));
    let got = check("outer meridians", &outer, &meridian, Expect::Meridians(2));
    if let Some(Intersection::Pieces { curves, .. }) = got.as_solved() {
        for c in curves {
            assert!(
                (c.span.max() - c.span.min() - PI).abs() < 1e-9,
                "{:?}",
                c.span
            );
        }
    }
    let across = big_plane(p(0.0, 0.0, 0.5), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    assert_eq!(
        counts(&check("outer circle", &outer, &across, Expect::Truth)),
        (1, 0)
    );
}

// ---------------------------------------------------------------- random

fn unit(rng: &mut Rng) -> Vec3 {
    loop {
        let q = v(
            rng.next_signed_unit(),
            rng.next_signed_unit(),
            rng.next_signed_unit(),
        );
        if q.length() > 0.2 && q.length() <= 1.0 {
            return *q.normalized().unwrap();
        }
    }
}

fn random_frame(rng: &mut Rng, spread: f64) -> Frame {
    let o = p(
        spread * rng.next_signed_unit(),
        spread * rng.next_signed_unit(),
        spread * rng.next_signed_unit(),
    );
    loop {
        let (z, x) = (unit(rng), unit(rng));
        if z.cross(x).length() > 0.3 {
            return frame(o, z, x);
        }
    }
}

fn random_plane_near(rng: &mut Rng, at: Point3, reach: f64) -> Side {
    let q = at + unit(rng) * (reach * rng.next_f64());
    let n = unit(rng);
    let mut x = unit(rng);
    while n.cross(x).length() < 0.3 {
        x = unit(rng);
    }
    plane_side(
        frame(q, n, x),
        [-30.0 * rng.next_f64() - 1.0, 30.0 * rng.next_f64() + 1.0],
        [-30.0 * rng.next_f64() - 1.0, 30.0 * rng.next_f64() + 1.0],
    )
}

fn random_angles(rng: &mut Rng) -> [f64; 2] {
    if rng.next_f64() < 0.5 {
        TURN
    } else {
        let a = TAU * rng.next_f64();
        [a, a + 0.3 + 5.5 * rng.next_f64()]
    }
}

fn sense_of(rng: &mut Rng) -> Sense {
    if rng.next_f64() < 0.5 {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

/// Random kinds and planes: each answer checked against the truth; `General` only where
/// the truth is a hyperbola or parabola, or has no closed form.
#[test]
fn random_sections() {
    let mut rng = Rng::new(0x5ec7_1011);
    let mut tally = [0usize; 3];
    let mut branches = 0;
    for i in 0..400 {
        let f = random_frame(&mut rng, 5.0);
        let sense = sense_of(&mut rng);
        let u = random_angles(&mut rng);
        let side = match i % 5 {
            0 => plane_side(f, [-3.0, 4.0], [-2.0, 2.5]),
            1 => cylinder(
                f,
                0.5 + 3.0 * rng.next_f64(),
                sense,
                u,
                [-4.0, 2.0 + 3.0 * rng.next_f64()],
            ),
            2 => {
                let a = 0.1 + 1.2 * rng.next_f64();
                let r = 0.2 + 2.0 * rng.next_f64();
                let apex = -r / fmath::tan(a);
                cone(
                    f,
                    r,
                    a,
                    sense,
                    u,
                    [apex.max(-3.0), 1.0 + 3.0 * rng.next_f64()],
                )
            }
            3 => {
                let a = -FRAC_PI_2 + 1.5 * rng.next_f64();
                sphere(
                    f,
                    0.5 + 3.0 * rng.next_f64(),
                    sense,
                    u,
                    [a, (a + 0.5 + 2.0 * rng.next_f64()).min(FRAC_PI_2)],
                )
            }
            _ => {
                let small = 0.3 + 1.0 * rng.next_f64();
                torus(f, small + 0.5 + 2.0 * rng.next_f64(), small, sense, u, TURN)
            }
        };
        let pl = random_plane_near(&mut rng, f.origin(), 3.0);
        let truth = ssi::intersect(&side.kind, &pl.kind);
        let expect = match (&truth, &side.surface) {
            (Err(_), Surface::Cone(_)) => Expect::Generators,
            (Err(_), _) => Expect::General,
            _ => Expect::Truth,
        };
        let name = format!("random {i}");
        if matches!(side.surface, Surface::Cone(_)) && expect == Expect::Truth {
            // Owed points on the other nappe are outside the kind's domain ("inside" checks
            // `r + k v >= 0`), so the full check applies.
        }
        let got = check(&name, &side, &pl, expect);
        branches += kinds(&got)
            .iter()
            .filter(|k| k.0 == Class::Hyperbola)
            .count();
        tally[match got.as_solved() {
            None => 0,
            Some(Intersection::Empty) => 1,
            _ => 2,
        }] += 1;
    }
    // The mix exercises every outcome.
    assert!(tally.iter().all(|&n| n > 10), "{tally:?}");
    assert!(branches > 15, "{branches} hyperbola pieces");
}

/// Ported from the pin (81 §9): a radius-3 wall cut by the plane `x = 3 - 1e-6`, which
/// crosses it at `+-acos(1 - 1e-6 / 3)` (0.0468 degrees). A wall swept from 0.04 degrees
/// (to 0.06 or to 80) holds the crossing at `(d, +sqrt(9 - d^2))` and not the tangent line
/// at 0, which lies outside it; its mirror holds the other crossing.
#[test]
fn a_narrow_wall_past_the_tangent_line_keeps_its_crossing() {
    let d: f64 = 3.0 - 1e-6;
    let y = (9.0 - d * d).sqrt();
    let pl = big_plane(p(d, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    for (from, to, sign) in [(0.04, 0.06, 1.0), (0.04, 80.0, 1.0), (-80.0, -0.04, -1.0)] {
        let u = [f64::to_radians(from), f64::to_radians(to)];
        let c = cylinder(world(), 3.0, Sense::Forward, u, [0.0, 12.0]);
        let name = format!("wall {from} {to}");
        let got = check(&name, &c, &pl, Expect::Truth);
        assert_eq!(
            kinds(&got),
            vec![(Class::Line, Contact::Transversal)],
            "{name}"
        );
        let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
            panic!("{name}");
        };
        let q = curves[0].curve.point(curves[0].span.min());
        assert!(
            (q.x - d).abs() <= 1e-9 && (q.y - sign * y).abs() <= 1e-9,
            "{name}: {q:?}"
        );
    }
}

/// The cone `rho = 1 + z / 8` over the heights 0 to 8 and a plane along its generator at angle 0,
/// `0.5` tolerances inside it at the bottom and `0.9` clear of it at the top (row PF7624): the
/// distance over that slope, the cone's half angle and the plane's normal and point. A cone of
/// reversed sense runs down, `up` -1, and the plane with it.
fn cone_along_a_plane(up: f64) -> (f64, f64, Vec3, Point3) {
    let unit = TOL * fmath::hypot(1.0, 0.125);
    let slope = 0.125 + 1.4 * unit / 8.0;
    (
        unit,
        fmath::atan2(1.0, 8.0),
        v(1.0, 0.0, -slope * up),
        p(1.0 - 0.5 * unit, 0.0, 0.0),
    )
}

/// The one crossing of `got`, its two ends the one nearer the cone's narrow rim first.
fn one_crossing(name: &str, up: f64, got: &Closed<Intersection>) -> [Point3; 2] {
    let Some(Intersection::Pieces { curves, points }) = got.as_solved() else {
        panic!("{name}: {got:?}");
    };
    assert_eq!((curves.len(), points.len()), (1, 0), "{name}: {got:?}");
    let c = &curves[0];
    assert_eq!(c.contact, Contact::Transversal, "{name}: {got:?}");
    let mut ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
    ends.sort_by(|a, b| (up * a.z).total_cmp(&(up * b.z)));
    ends
}

/// A cone's wall that begins a hair past the generator a plane lies along: the generator is
/// within the tolerance of the plane from end to end, but it is not on the wall, nor is either
/// side of the wall within it all the way up. The plane crosses the wall from its bottom rim to
/// its side, and that is the answer, not a miss (row PF7624).
#[test]
fn a_cone_s_wall_past_the_touch_line_keeps_its_crossing() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let up = sense.sign();
        let (unit, half, n, o) = cone_along_a_plane(up);
        let pl = big_plane(o, n, Vec3::Y);
        let from = (0.3 * unit).sqrt();
        for (u, side) in [([from, 0.1], 1.0), ([-0.1, -from], -1.0)] {
            let k = cone(world(), 1.0, half, sense, u, [0.0, 8.0]);
            let name = format!("{sense:?} {u:?}");
            let got = check(&name, &k, &pl, Expect::Generators);
            let [low, high] = one_crossing(&name, up, &got);
            // At the rim the chord half a tolerance deep; at the side the wall's own angle.
            let y = side * (unit * (1.0 - 0.25 * unit)).sqrt();
            assert!(low.z.abs() <= 1e-9, "{name}: {low:?}");
            assert!((low.y - y).abs() <= 1e-9, "{name}: {low:?} not {y}");
            let at = fmath::atan2(high.y, high.x);
            assert!((at - side * from).abs() <= 1e-9, "{name}: {high:?}");
        }
        // The wall that holds the generator touches along it, all the way up.
        for u in [TURN, [-0.1, 0.1]] {
            let k = cone(world(), 1.0, half, sense, u, [0.0, 8.0]);
            let got = check("whole", &k, &pl, Expect::Generators);
            assert_eq!(kinds(&got), vec![(Class::Line, Contact::Tangent)], "{u:?}");
        }
    }
}

/// The whole cone, the plane a face that keeps the flank and not the generator: beside it, or
/// cut off skew to it so that the touch line would end short of the meeting (row PF7624).
#[test]
fn a_plane_face_beside_a_cone_s_touch_line_keeps_its_crossing() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let up = sense.sign();
        let (unit, half, n, o) = cone_along_a_plane(up);
        let from = (0.3 * unit).sqrt();
        // Up the wall in the plane.
        let w = *v(-up * n.z, 0.0, up).normalized().unwrap();
        let k = cone(world(), 1.0, half, sense, TURN, [0.0, 8.0]);
        for side in [1.0, -1.0] {
            // The plane face's `y` runs up the wall, its `x` away from the generator.
            let x = Vec3::Y * side;
            let toward = if x.cross(w).dot(n) > 0.0 { n } else { -n };
            let pl = plane_side(frame(o, toward, x), [from, 9.0], [-9.0, 9.0]);
            let name = format!("{sense:?} side {side}");
            let got = check(&name, &k, &pl, Expect::Generators);
            let [low, high] = one_crossing(&name, up, &got);
            let y = side * (unit * (1.0 - 0.25 * unit)).sqrt();
            assert!(low.z.abs() <= 1e-9, "{name}: {low:?}");
            assert!((low.y - y).abs() <= 1e-9, "{name}: {low:?} not {y}");
            assert!((high.y - side * from).abs() <= 1e-9, "{name}: {high:?}");
        }
        // A plane face whose side leaves the generator at 45 degrees, 2 up the wall: the crossing
        // on one flank runs `1.2e-4` past where the generator leaves the face.
        let (sn, cs) = fmath::sin_cos(0.25 * PI);
        let x = w * cs + Vec3::Y * sn;
        let pl = plane_side(frame(o + w * 2.0, n, x), [0.0, 30.0], [-30.0, 30.0]);
        let got = check("skew", &k, &pl, Expect::Generators);
        assert!(
            kinds(&got).iter().all(|k| k.1 == Contact::Transversal) && counts(&got).0 > 0,
            "{sense:?}: {got:?}"
        );
        // Cut square to it the line stands for all there is.
        let pl = plane_side(frame(o, n, w), [2.0, 5.0], [-9.0, 9.0]);
        let got = check("square", &k, &pl, Expect::Generators);
        assert_eq!(kinds(&got), vec![(Class::Line, Contact::Tangent)]);
    }
}

/// A plane face with one side nearly along the touch line, 0.45 tolerances off it for each unit
/// of height: by its middle the line's upper half is on the face, `0.9` tolerances out, but from the
/// height 7.2, where the plane first reaches the cone, to the rim it is `1.4` to `1.8` out. The
/// crossing on the flank is on the face, and is the answer (row PF7624).
#[test]
fn a_plane_side_nearly_along_a_cone_s_touch_line_keeps_the_crossing() {
    let m = 0.125 - 0.125 * TOL;
    for sense in [Sense::Forward, Sense::Reversed] {
        let up = sense.sign();
        let k = cone(
            world(),
            1.0,
            fmath::atan2(1.0, 8.0),
            sense,
            TURN,
            [0.0, 8.0],
        );
        let n = v(1.0, 0.0, -m * up);
        // The side runs through (1.5, 0, 4) put on the plane, the face on its `y` side.
        let over = (1.5 - 4.0 * m - 1.0 - 0.9 * TOL) / (1.0 + m * m);
        let o = p(1.5 - over, 0.0, up * (4.0 + over * m));
        for side in [1.0, -1.0] {
            let lean = 0.45 * TOL / (1.0 + m / 8.0);
            let inward = v(-lean * m, side, -lean * up);
            let pl = plane_side(frame(o, n, inward), [0.0, 50.0], [-50.0, 50.0]);
            let name = format!("{sense:?} side {side}");
            let got = check(&name, &k, &pl, Expect::Generators);
            let [low, high] = one_crossing(&name, up, &got);
            assert!((up * low.z - 7.2).abs() < 1e-3, "{name}: {low:?}");
            assert!((up * high.z - 8.0).abs() <= 1e-9, "{name}: {high:?}");
            let y = side * (0.4 * TOL - 0.01 * TOL * TOL).sqrt();
            assert!((high.y - y).abs() <= 1e-9, "{name}: {high:?} not {y}");
        }
    }
}

/// The crossings of `a` and `b` within `tol` in both orders: each curve's ends, the lower first,
/// the curves by their lower end's `y`. No touch, no point, nothing unresolved.
fn crossings(name: &str, a: &Side, b: &Side, tol: f64) -> Vec<[Point3; 2]> {
    let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
    let res = Resolution::new(Length::from_mm(tol)).unwrap();
    let [one, other] = [(a, b), (b, a)].map(|(x, y)| {
        let got = analytic::intersect(
            &x.surface,
            &x.extent,
            &y.surface,
            &y.extent,
            [acc, acc],
            res,
        );
        let mut out = Vec::new();
        match got.as_solved() {
            Some(Intersection::Empty) => {}
            Some(Intersection::Pieces { curves, points }) => {
                assert!(points.is_empty(), "{name}: {got:?}");
                for c in curves {
                    let mut ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
                    ends.sort_by(|p, q| p.z.total_cmp(&q.z));
                    out.push(ends);
                }
            }
            _ => panic!("{name}: {got:?}"),
        }
        out.sort_by(|p, q| p[0].y.total_cmp(&q[0].y));
        out
    });
    assert_eq!(one.len(), other.len(), "{name}: {one:?} {other:?}");
    for (p, q) in one.iter().flatten().zip(other.iter().flatten()) {
        assert!(p.distance(*q) <= 1e-9, "{name}: {one:?} {other:?}");
    }
    one
}

/// A wall of radius `1 + z k` over the heights 0 to 8 and a plane along its generator at angle 0,
/// half a tolerance inside it: the plane crosses the wall at `y^2 = 2 rho e - e^2`, `e` its
/// distance from the generator square to the axis, and the generator between the two stands for
/// both. A plane face beginning beside the generator holds one of them, for as far up as it is
/// past the face's side, and that is the answer, not a miss (row PF8112).
#[test]
fn a_plane_face_beside_a_touch_line_keeps_the_side_it_crosses() {
    for (tol, k) in [(TOL, 0.125), (1e-5, 0.125), (TOL, 0.0), (1e-5, 0.0)] {
        let e = 0.5 * tol * fmath::hypot(1.0, k);
        let y = |z: f64| (2.0 * (1.0 + k * z) * e - e * e).sqrt();
        for sense in [Sense::Forward, Sense::Reversed] {
            let up = sense.sign();
            let wall = if k == 0.0 {
                cylinder(world(), 1.0, sense, TURN, [0.0, 8.0])
            } else {
                cone(world(), 1.0, fmath::atan2(k, 1.0), sense, TURN, [0.0, 8.0])
            };
            for (side, facing) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                let n = v(1.0, 0.0, -k * up) * facing;
                let f = frame(p(1.0 - e, 0.0, 0.0), n, Vec3::Y * side);
                let name = format!("k {k} tol {tol} {sense:?} side {side} facing {facing}");
                let beside = |from: f64| {
                    let pl = plane_side(f, [from, 9.0], [-20.0, 20.0]);
                    if tol == TOL {
                        check(&name, &wall, &pl, Expect::Generators);
                    }
                    crossings(&name, &wall, &pl, tol)
                };
                // Clear of the generator, inside the crossing all the way up.
                let got = beside(0.4 * y(0.0));
                let [ends] = got.as_slice() else {
                    panic!("{name}: {got:?}");
                };
                for q in ends {
                    let at = y(up * q.z) * side;
                    assert!((q.y - at).abs() <= 1e-9, "{name}: {q:?} not {at}");
                }
                assert!((ends[1].z - ends[0].z - 8.0).abs() <= 1e-9, "{name}");
                // Past the crossing's far end: they do not meet.
                assert!(beside(1.2 * y(8.0)).is_empty(), "{name}");
                if k > 0.0 {
                    // The side crossed half way up: the crossing from there to the wide rim.
                    let got = beside(y(4.0));
                    let [ends] = got.as_slice() else {
                        panic!("{name}: {got:?}");
                    };
                    let mut z = ends.map(|q| up * q.z);
                    z.sort_by(f64::total_cmp);
                    assert!((z[0] - 4.0).abs() <= 1e-6, "{name}: {ends:?}");
                    assert!((z[1] - 8.0).abs() <= 1e-9, "{name}: {ends:?}");
                }
            }
        }
    }
}

/// The plane clear of the generator by half a tolerance: there is no crossing, whichever part of
/// the plane the face keeps, and a face beside the generator meets nothing (row PF8112).
#[test]
fn a_plane_face_beside_a_generator_it_clears_is_a_miss() {
    for k in [0.125, 0.0] {
        let e = 0.5 * TOL * fmath::hypot(1.0, k);
        let wall = if k == 0.0 {
            cylinder(world(), 1.0, Sense::Forward, TURN, [0.0, 8.0])
        } else {
            let half = fmath::atan2(k, 1.0);
            cone(world(), 1.0, half, Sense::Forward, TURN, [0.0, 8.0])
        };
        let f = frame(p(1.0 + e, 0.0, 0.0), v(1.0, 0.0, -k), Vec3::Y);
        let pl = plane_side(f, [0.4 * e.sqrt(), 9.0], [-20.0, 20.0]);
        let got = check("clear", &wall, &pl, Expect::Generators);
        assert_eq!(got.as_solved(), Some(&Intersection::Empty), "{k}");
    }
}

/// The cone `rho = 1 + z / 8` and a plane 0.9 tolerances from its apex, a little steeper than
/// its generators: read as the two generators beside it, at `y = +-rho sin a`, though it crosses the
/// cone at `y^2 = rho^2 - (rho cos a - e)^2`, up to `0.4 sqrt(tol)` farther out. A plane face beginning
/// between the two at the wide rim keeps the crossing's end there (row PF8112).
#[test]
fn a_plane_face_beside_a_generator_near_the_apex_keeps_the_crossing() {
    for tol in [TOL, 1e-5] {
        let (cos, e) = (1.0 - 2.0 * tol, 0.9 * tol);
        let y = |z: f64| {
            let rho = 1.0 + 0.125 * z;
            ((rho * (1.0 - cos) + e) * (rho * (1.0 + cos) - e)).sqrt()
        };
        for sense in [Sense::Forward, Sense::Reversed] {
            let up = sense.sign();
            let k = cone(
                world(),
                1.0,
                fmath::atan2(0.125, 1.0),
                sense,
                TURN,
                [0.0, 8.0],
            );
            for side in [1.0, -1.0] {
                let n = v(1.0, 0.0, -0.125 * cos * up);
                let f = frame(p(cos - e, 0.0, 0.0), n, Vec3::Y * side);
                let name = format!("tol {tol} {sense:?} side {side}");
                let pl = plane_side(f, [4.1 * tol.sqrt(), 9.0], [-20.0, 20.0]);
                let got = crossings(&name, &k, &pl, tol);
                let [ends] = got.as_slice() else {
                    panic!("{name}: {got:?}");
                };
                let mut ends = *ends;
                ends.sort_by(|a, b| (up * a.z).total_cmp(&(up * b.z)));
                for q in ends {
                    let at = side * y(up * q.z);
                    assert!((q.y - at).abs() <= 1e-9, "{name}: {q:?} not {at}");
                }
                // It enters the face where `2 rho (2 rho + 0.9)` is `4.1^2`.
                let z = 8.0 * ((272.2_f64.sqrt() - 1.8) / 8.0 - 1.0);
                assert!((up * ends[0].z - z).abs() <= 1e-3, "{name}: {ends:?}");
                assert!((up * ends[1].z - 8.0).abs() <= 1e-9, "{name}: {ends:?}");
            }
        }
    }
}

/// The cylinder of [`a_plane_face_beside_a_touch_line_keeps_the_side_it_crosses`] as a net ruled
/// along its axis, and with that direction raised to degree 2: the same crossing, on the plane
/// and the cylinder (row PF8112).
#[test]
fn a_plane_face_beside_a_nurbs_cylinder_s_touch_line_keeps_the_side_it_crosses() {
    use scx_nurbs_surface::ParamAxis;
    for tol in [TOL, 1e-5] {
        let e = 0.5 * tol;
        let y = (2.0 * e - e * e).sqrt();
        // The generator inside a span of the net, and at its seam.
        for turned in [0.3, 0.0] {
            let (sn, cs) = fmath::sin_cos(turned);
            let base = frame(Point3::ORIGIN, Vec3::Z, v(cs, -sn, 0.0));
            let mut wall = cylinder(base, 1.0, Sense::Forward, TURN, [0.0, 8.0]);
            let Surface::Nurbs(ruled) = net(&wall) else {
                unreachable!()
            };
            let raised = [ParamAxis::U, ParamAxis::V]
                .into_iter()
                .find(|&a| ruled.degree(a) == 1)
                .map(|a| ruled.elevate(a, 1).unwrap())
                .unwrap();
            for (what, n) in [("ruled", (*ruled).clone()), ("raised", raised)] {
                wall.surface = Surface::Nurbs(std::sync::Arc::new(n));
                for side in [1.0, -1.0] {
                    let f = frame(p(1.0 - e, 0.0, 0.0), Vec3::X, Vec3::Y * side);
                    let name = format!("{what} tol {tol} turned {turned} side {side}");
                    let pl = plane_side(f, [0.4 * y, 9.0], [-20.0, 20.0]);
                    if what == "raised" {
                        let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
                        let res = Resolution::new(Length::from_mm(tol)).unwrap();
                        let (w, q) = (&wall, &pl);
                        let got = analytic::intersect(
                            &w.surface,
                            &w.extent,
                            &q.surface,
                            &q.extent,
                            [acc, acc],
                            res,
                        );
                        // A dip wider than one place is the general method's; at the net's own
                        // seam each side of it is found alone.
                        if got.as_solved().is_none() {
                            continue;
                        }
                    }
                    let got = crossings(&name, &wall, &pl, tol);
                    let [ends] = got.as_slice() else {
                        panic!("{name}: {got:?}");
                    };
                    for q in ends {
                        // On the wall to rounding, within the tolerance of the plane, and on
                        // this flank: near a touch a height within the tolerance leaves `y` free
                        // by far more.
                        let off = (fmath::hypot(q.x, q.y) - 1.0).abs();
                        assert!(off <= 1e-12, "{name}: {q:?} off by {off}");
                        assert!((q.x - 1.0 + e).abs() <= tol, "{name}: {q:?}");
                        assert!(side * q.y > 0.4 * y, "{name}: {q:?} not {y}");
                    }
                    assert!((ends[1].z - ends[0].z - 8.0).abs() <= 1e-9, "{name}");
                    let pl = plane_side(f, [2.0 * y, 9.0], [-20.0, 20.0]);
                    assert!(crossings(&name, &wall, &pl, tol).is_empty(), "{name}");
                    let pl = plane_side(f, [-9.0, 9.0], [-20.0, 20.0]);
                    // Holding both sides it is one touch, or both where they are told apart.
                    let whole = crossings(&name, &wall, &pl, tol).len();
                    assert!((1..=2).contains(&whole), "{name}: {whole}");
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------------------
// Planar nets (row PF2068): a plane cut along a knot line or rim of a NURBS net.

/// The NURBS form of a side over its extent.
fn net(s: &Side) -> Surface {
    Surface::Nurbs(std::sync::Arc::new(s.surface.to_nurbs(&s.extent).unwrap()))
}

/// `general::intersect` and `general::intersect_sampled` on the NURBS forms of `a` and `b`,
/// both orders, the same answer: on the planar net's proved plane, taken up front (row
/// PF2114; before, `intersect` refused where the survey saw a piece's edge lie in the other
/// surface), owing nothing, with as many branches as `branches`; every branch's
/// samples lie on both exact surfaces (`on`: the distance of a point from each, closed
/// form) within its certificate's bound, and every branch end lies within the coincidence
/// of one of `ends` (the closed forms' answer on the analytic kinds).
fn planar_net(
    name: &str,
    a: &Side,
    b: &Side,
    branches: usize,
    on: impl Fn(Point3) -> [f64; 2],
    ends: &[Point3],
) {
    use scx_num::budget::{Budget, Stop};
    use scx_num::units::coincident;
    use scx_nurbs::Approach;
    use scx_ssi::general;
    let tol = 1e-6;
    let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-9)).unwrap();
    let zone = coincident(res, acc, acc);
    let (na, nb) = (net(a), net(b));
    for (x, xe, y, ye, ord) in [
        (&na, &a.extent, &nb, &b.extent, "ab"),
        (&nb, &b.extent, &na, &a.extent, "ba"),
    ] {
        let (b, s) = (&mut Budget::unlimited(), &Stop::new());
        let proved = general::intersect(x, xe, y, ye, [acc, acc], res, zone, b, s);
        {
            let (b, s) = (&mut Budget::unlimited(), &Stop::new());
            let (t, owed) = general::intersect_sampled(x, xe, y, ye, [acc, acc], res, zone, b, s)
                .unwrap_or_else(|e| panic!("{name} {ord}: {e:?}"));
            assert_eq!(owed, None, "{name} {ord}");
            // The same answer, up front (row PF2114).
            assert_eq!(proved.as_ref().ok(), Some(&t), "{name} {ord}");
            assert_eq!(t.branches.len(), branches, "{name} {ord}");
            for br in &t.branches {
                let bound = br.certificate.curve.to_surfaces().mm().max(zone.mm());
                let d = br.curve.domain();
                for k in 0..=32 {
                    let at = d.min() + (d.max() - d.min()) * f64::from(k) / 32.0;
                    let p = Point3::from(br.curve.point(at, Approach::Above).unwrap());
                    let [da, db] = on(p);
                    assert!(
                        da <= bound && db <= bound,
                        "{name} {ord} {p:?}: {da} {db} > {bound}"
                    );
                }
                for end in [d.min(), d.max()] {
                    let p = Point3::from(br.curve.point(end, Approach::Above).unwrap());
                    assert!(
                        ends.iter().any(|e| e.distance(p) <= tol),
                        "{name} {ord}: end {p:?} not in {ends:?}"
                    );
                }
            }
        }
    }
}

/// The distances of `p` from the sphere of radius `r` about the origin and the plane `z = 0`.
fn sphere_and_floor(r: f64) -> impl Fn(Point3) -> [f64; 2] {
    move |p: Point3| {
        [
            ((p.x * p.x + p.y * p.y + p.z * p.z).sqrt() - r).abs(),
            p.z.abs(),
        ]
    }
}

/// A plane strip `z = 0` across a rational sphere's equator, which is the knot line `v = 0`
/// of its NURBS form: the two short arcs of the equator inside the strip, as the closed
/// forms give them (the NURBS pair refused Unresolved before).
#[test]
fn a_strip_along_a_spheres_equator_knot_line() {
    let s10 = sphere(world(), 10.0, Sense::Forward, TURN, [-FRAC_PI_2, FRAC_PI_2]);
    let strip = plane_side(world(), [3.713, 3.723], [-12.0, 12.0]);
    let y = |x: f64| (100.0 - x * x).sqrt();
    let ends = [3.713, 3.723]
        .map(|x| [p(x, y(x), 0.0), p(x, -y(x), 0.0)])
        .concat();
    planar_net("strip", &strip, &s10, 2, sphere_and_floor(10.0), &ends);
}

/// A plane `z = 0` that leaves a 0.283 mm gap at `y < -9.999`: the equator but the gap's
/// arc, cut at the sphere's seam (the NURBS form's rim `u = 0`) into two branches.
#[test]
fn a_plane_with_a_gap_along_a_spheres_equator_knot_line() {
    let s10 = sphere(world(), 10.0, Sense::Forward, TURN, [-FRAC_PI_2, FRAC_PI_2]);
    let gap = plane_side(world(), [-12.0, 12.0], [-9.999, 12.0]);
    let x = (100.0_f64 - 9.999 * 9.999).sqrt();
    let ends = [p(10.0, 0.0, 0.0), p(x, -9.999, 0.0), p(-x, -9.999, 0.0)];
    planar_net("gap", &gap, &s10, 2, sphere_and_floor(10.0), &ends);
}

/// The plane `z = 0` over `x <= 1` holds a unit sphere's whole equator, touching its own
/// rim at `(1, 0, 0)`: one closed branch.
#[test]
fn a_plane_holding_a_spheres_equator_to_its_rim() {
    let s1 = sphere(world(), 1.0, Sense::Forward, TURN, [-FRAC_PI_2, FRAC_PI_2]);
    let tan_in = plane_side(world(), [-5.0, 1.0], [-5.0, 5.0]);
    planar_net(
        "tan-in",
        &tan_in,
        &s1,
        1,
        sphere_and_floor(1.0),
        &[p(1.0, 0.0, 0.0)],
    );
}

/// The plane `x = 0` across the upper outer quarter tube of a torus (R 10, r 2): its two
/// meridian quarters lie along the knot lines `u = pi/2`, `3 pi/2` of the NURBS form and end
/// on its rims `v = 0` (at `(0, +-12, 0)`) and `v = pi/2`.
#[test]
fn a_plane_along_a_torus_knot_line() {
    let tor = torus(world(), 10.0, 2.0, Sense::Forward, TURN, [0.0, FRAC_PI_2]);
    let xp = plane_side(
        frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        [-100.0, 100.0],
        [-100.0, 100.0],
    );
    let on = |q: Point3| {
        let rho = (q.x * q.x + q.y * q.y).sqrt() - 10.0;
        [((rho * rho + q.z * q.z).sqrt() - 2.0).abs(), q.x.abs()]
    };
    let ends = [
        p(0.0, 12.0, 0.0),
        p(0.0, 10.0, 2.0),
        p(0.0, -12.0, 0.0),
        p(0.0, -10.0, 2.0),
    ];
    planar_net("torus-ridge", &tor, &xp, 2, on, &ends);
}

/// A face parted by a seam between the touch line and the crossing beside it (row PF8112): told that
/// its surface goes on over the seam into a piece that holds the line, the pair past the seam meets
/// nothing, the touch of the other pair standing for both: the two pieces answer together what the
/// face in one piece does, one touch or, on a net that tells them apart, both crossings. A piece that ends in a corner before the
/// line is no such piece, and the crossing stands. Every kind the line is read on, the plane parted
/// and the wall, in both orders.
#[test]
fn a_seam_beside_a_touch_line_parts_the_touch_and_not_the_crossing() {
    let read = |tol: f64, a: &Side, b: &Side, on_b: &Side| {
        let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
        let res = Resolution::new(Length::from_mm(tol)).unwrap();
        let on = [(&on_b.surface, on_b.extent)];
        let beyond = analytic::Beyond([&(), &on]);
        let [one, other] = [(a, b, beyond), (b, a, beyond.swapped())].map(|(x, y, beyond)| {
            let got = analytic::intersect_lens(
                &x.surface,
                &x.extent,
                &y.surface,
                &y.extent,
                [acc, acc],
                res,
                analytic::Rims::default(),
                analytic::ThinLens::Touch,
                analytic::Places::AsStored,
                beyond,
            );
            match got.as_solved() {
                Some(Intersection::Empty) => 0,
                Some(Intersection::Pieces { curves, points }) => {
                    assert!(points.is_empty(), "{got:?}");
                    curves.len()
                }
                _ => panic!("{got:?}"),
            }
        });
        assert_eq!(one, other);
        one
    };
    // Its own seam off the generator, which a net's would part there.
    let (sn, cs) = fmath::sin_cos(0.3);
    let turned = frame(Point3::ORIGIN, Vec3::Z, v(cs, -sn, 0.0));
    let straight = cylinder(turned, 1.0, Sense::Forward, TURN, [0.0, 8.0]);
    let half = fmath::atan2(0.125, 1.0);
    let leaning = cone(world(), 1.0, half, Sense::Forward, TURN, [0.0, 8.0]);
    let as_net = |s: &Side| {
        let mut out = s.clone();
        out.surface = net(s);
        out
    };
    let walls = [
        ("cone", 0.125, leaning),
        ("cylinder", 0.0, straight.clone()),
        ("ruled", 0.0, as_net(&straight)),
    ];
    for tol in [TOL, 1e-5] {
        let e = 0.5 * tol;
        let y = (2.0 * e).sqrt();
        for (name, k, wall) in &walls {
            let f = frame(p(1.0 - e, 0.0, 0.0), v(1.0, 0.0, -k), Vec3::Y);
            let part = |from: f64, to: f64| plane_side(f, [from, to], [-20.0, 20.0]);
            let (past, over) = (part(0.4 * y, 9.0), part(-9.0, 0.4 * y));
            let short = part(0.2 * y, 0.4 * y);
            let whole = read(tol, wall, &part(-9.0, 9.0), &short);
            let two = [read(tol, wall, &past, &over), read(tol, wall, &over, &past)];
            // A net's touch line may stand to either side of the deepest place.
            assert_eq!(two[0] + two[1], whole, "{name} {tol}: over a seam {two:?}");
            if *name != "ruled" {
                assert_eq!(two, [0, 1], "{name} {tol}: one touch");
            }
            let corner = read(tol, wall, &past, &short);
            assert_eq!(corner, 1, "{name} {tol}: a corner");
        }
        let f = frame(p(1.0 - e, 0.0, 0.0), Vec3::X, Vec3::Y);
        let flat = plane_side(f, [-3.0, 3.0], [-20.0, 20.0]);
        let round = |u: [f64; 2]| cylinder(world(), 1.0, Sense::Forward, u, [0.0, 8.0]);
        // A flat net is read as swept along its first direction: the cylinder's axis here.
        let f = frame(p(1.0 - e, 0.0, 0.0), Vec3::X, Vec3::Z);
        let flat_net = as_net(&plane_side(f, [-20.0, 20.0], [-3.0, 3.0]));
        for (name, flat) in [("plane", flat), ("flat net", flat_net)] {
            let past = round([0.4 * y, 2.0]);
            let over = round([TAU - 2.0, TAU + 0.4 * y]);
            let short = round([0.2 * y, 0.4 * y]);
            let whole = read(tol, &flat, &round([TAU - 2.0, TAU + 2.0]), &short);
            let two = [
                read(tol, &flat, &past, &over),
                read(tol, &flat, &over, &past),
            ];
            if name == "plane" {
                // A wall that ends within the tolerance of a plane touches it along that end (the
                // depth rule): each piece along the seam, the one line of both.
                assert_eq!((two, whole), ([1, 1], 1), "{name} {tol}: the wall's seam");
            } else {
                let sum = two[0] + two[1];
                assert_eq!(sum, whole, "{name} {tol}: the wall's seam {two:?}");
            }
            let corner = read(tol, &flat, &past, &short);
            assert_eq!(corner, 1, "{name} {tol}: the wall's corner");
        }
    }
}

/// The plane's side goes on over its seam into two pieces that hold the touch line and leave a gap
/// between them: over the gap nothing reads the touch, so the crossing beside it is the answer,
/// though the line is held beside both its ends. With the gap filled the line stands for it.
#[test]
fn a_gap_past_a_seam_leaves_the_crossing() {
    let acc = Accuracy::new(Length::from_mm(1e-5)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let f = frame(p(1.0 - 5e-6, 0.0, 0.0), Vec3::X, Vec3::Y);
    // Its own seam off the generator, which a net's would part there.
    let (sn, cs) = fmath::sin_cos(0.3);
    let turned = frame(Point3::ORIGIN, Vec3::Z, v(cs, -sn, 0.0));
    let straight = cylinder(turned, 1.0, Sense::Forward, TURN, [-20.0, 20.0]);
    let as_net = || {
        let mut out = straight.clone();
        out.surface = net(&straight);
        out
    };
    let y = (5e-6_f64 * (2.0 - 5e-6)).sqrt();
    for (name, wall, side) in [("cylinder", straight.clone()), ("ruled", as_net())]
        .iter()
        .flat_map(|w| [1.0, -1.0].map(|side| (w.0, &w.1, side)))
    {
        // The face to one side of the seam, the pieces it goes on into to the other.
        let part = |[from, to]: [f64; 2], z: [f64; 2]| {
            let (from, to) = (side * from, side * to);
            plane_side(f, [from.min(to), from.max(to)], z)
        };
        let main = part([1e-3, 1.0], [-20.0, 20.0]);
        let low = part([-1.0, 1e-3], [-20.0, 11.0]);
        let high = part([-1.0, 1e-3], [14.0, 20.0]);
        let filled = part([-1.0, 1e-3], [11.0, 14.0]);
        let read = |mates: &dyn analytic::Pieces, plane_first: bool| {
            let beyond = analytic::Beyond([mates, &()]);
            let (a, b, beyond) = if plane_first {
                (&main, wall, beyond)
            } else {
                (wall, &main, beyond.swapped())
            };
            let got = analytic::intersect_lens(
                &a.surface,
                &a.extent,
                &b.surface,
                &b.extent,
                [acc, acc],
                res,
                analytic::Rims::default(),
                analytic::ThinLens::Touch,
                analytic::Places::AsStored,
                beyond,
            );
            match got.as_solved() {
                Some(Intersection::Empty) => Vec::new(),
                Some(Intersection::Pieces { curves, .. }) => curves.clone(),
                _ => panic!("{name}: {got:?}"),
            }
        };
        let gap = [(&low.surface, low.extent), (&high.surface, high.extent)];
        let whole = [gap[0], gap[1], (&filled.surface, filled.extent)];
        for plane_first in [true, false] {
            let curves = read(&gap, plane_first);
            assert_eq!(curves.len(), 1, "{name} {plane_first}: over the gap");
            let c = &curves[0];
            let ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
            // A net's touch line may stand to either side of the deepest place, and then runs on
            // the face itself: it is held to the face, the cylinder's crossing to its place.
            let crossing = c.contact == Contact::Transversal;
            assert!(crossing || name != "cylinder", "{name} {side}");
            for q in ends {
                let y0 = q.y * side;
                let on = if crossing {
                    (y0 - y).abs() < 1e-5
                } else {
                    (1e-3 - 1e-5..y + 1e-5).contains(&y0)
                };
                assert!(on, "{name} {side}: {q:?}, the crossing at {y}");
            }
            let long = (ends[1].z - ends[0].z).abs();
            assert!((long - 40.0).abs() < 1e-9, "{name}: {long}");
            if name == "cylinder" {
                let none = read(&whole, plane_first);
                assert!(none.is_empty(), "{name} {plane_first}: filled {none:?}");
            } else {
                // A net's touch line may stand to either side of the deepest place.
                let one = part([-1.0, 1e-3], [-20.0, 20.0]);
                assert_eq!(
                    read(&whole, plane_first).len(),
                    read(&[(&one.surface, one.extent)], plane_first).len(),
                    "{name} {plane_first}: filled as in one piece"
                );
            }
        }
    }
}

/// A plane 2^-30 inside a wall of radius 1024, its face beginning a hundred tolerances past the
/// generator, crosses the wall 0.00138 to that side, and does so wherever the pair stands square to
/// what the depth is read along, 2^20 out too: along a cylinder, across a cone. That far out along the
/// normal the depth is within the rounding of the places: a touch as well as a crossing, but the face
/// does not hold the touch, so the crossing is the answer there too, never a miss (row PF8112).
#[test]
fn a_plane_far_out_keeps_the_side_it_crosses() {
    let (tol, depth) = (1e-5, 1.0 / 1_073_741_824.0);
    let far = 1_048_576.0;
    for (out, normal) in [(0.0, false), (far, false), (far, true)] {
        for (side, k) in [(1.0, 0.0), (-1.0, 0.0), (1.0, 0.125), (-1.0, 0.125)] {
            let at = if normal {
                p(out, 0.0, 0.0)
            } else if k == 0.0 {
                p(0.0, 0.0, out)
            } else {
                p(0.0, out, 0.0)
            };
            let base = frame(at, Vec3::Z, Vec3::Y);
            let wall = if k == 0.0 {
                cylinder(base, 1024.0, Sense::Forward, TURN, [-20.0, 20.0])
            } else {
                let half = fmath::atan2(k, 1.0);
                cone(base, 1024.0, half, Sense::Forward, TURN, [-20.0, 20.0])
            };
            let f = frame(
                at + Vec3::X * (1024.0 - depth),
                v(1.0, 0.0, -k),
                Vec3::Y * side,
            );
            let flat = plane_side(f, [1e-3, 1.0], [-30.0, 30.0]);
            let name = format!("out {out} {normal} side {side} k {k}");
            let got = crossings(&name, &wall, &flat, tol);
            let [ends] = got.as_slice() else {
                panic!("{name}: {got:?}");
            };
            for q in ends {
                let rho = 1024.0 + k * (q.z - at.z);
                let y = (2.0 * rho * depth - depth * depth).sqrt();
                let got = (q.y - at.y) * side;
                assert!((got - y).abs() <= 1e-6, "{name}: {got} not {y}");
            }
            assert!((ends[1].z - ends[0].z - 40.0).abs() <= 1e-6, "{name}");
        }
    }
}

/// A plane's face with a hole over these heights, 0.0005 to either side of the touch line.
#[derive(Debug)]
struct Holed([f64; 2]);

impl analytic::Pieces for Holed {
    fn pieces(&self) -> Vec<(&Surface, scx_num::extent2d::Extent2d)> {
        Vec::new()
    }

    fn held(&self, _: Option<usize>, (o, d): (Point3, Vec3), run: [f64; 2]) -> Vec<[f64; 2]> {
        if o.y.abs() > 5e-4 {
            return vec![run];
        }
        let mut hole = self.0.map(|z| (z - o.z) / d.z);
        hole.sort_by(f64::total_cmp);
        [[run[0], hole[0]], [hole[1], run[1]]]
            .into_iter()
            .filter(|r| r[0] < r[1])
            .collect()
    }
}

/// A plane 2^-36 inside a wall, its face 0.0005 to either side of the generator and both sides it
/// crosses 5e-6 from it. The wall's sweep ends 0.002 past the generator, within the tolerance of the
/// plane, and the touch is read at that end, off the plane's face: still the pair meets, all along
/// (row PF8112).
#[test]
fn a_narrow_chord_is_met_though_the_line_is_read_at_the_sweep_s_end() {
    let depth = 1.0 / 68_719_476_736.0;
    for k in [0.0, 0.125] {
        let base = frame(Point3::ORIGIN, Vec3::Z, -Vec3::Y);
        let sweep = [0.0, FRAC_PI_2 + 0.002];
        let wall = if k == 0.0 {
            cylinder(base, 1.0, Sense::Forward, sweep, [0.0, 8.0])
        } else {
            let half = fmath::atan2(k, 1.0);
            cone(base, 1.0, half, Sense::Forward, sweep, [0.0, 8.0])
        };
        let f = frame(p(1.0 - depth, 0.0, 0.0), v(1.0, 0.0, -k), Vec3::Y);
        let flat = plane_side(f, [-5e-4, 5e-4], [-1.0, 9.0]);
        let acc = Accuracy::new(Length::from_mm(1e-5)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        for (a, b) in [(&wall, &flat), (&flat, &wall)] {
            let got = analytic::intersect(
                &a.surface,
                &a.extent,
                &b.surface,
                &b.extent,
                [acc, acc],
                res,
            );
            let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                panic!("{k}: {got:?}");
            };
            assert!(!curves.is_empty(), "{k}");
            for c in curves {
                let ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
                assert!(ends.iter().all(|q| q.y.abs() <= 1e-5), "{k}: {ends:?}");
                assert!(
                    ((ends[1].z - ends[0].z).abs() - 8.0).abs() <= 1e-6,
                    "{k}: {ends:?}"
                );
            }
        }
    }
}

/// A hole on the touch line, the face all round it and its extent whole: the line does not stand
/// for the two sides the plane crosses, on a cone as on a cylinder, nor 2^20 out along the normal,
/// where the depth is within the rounding of the places (row PF8112).
#[test]
fn a_hole_on_a_touch_line_leaves_both_crossings() {
    let tol = Length::from_mm(1e-5);
    let (acc, res) = (Accuracy::new(tol).unwrap(), Resolution::new(tol).unwrap());
    let far = 1_048_576.0;
    for (k, size, out) in [
        (0.0, 1.0, 0.0),
        (0.125, 1.0, 0.0),
        (0.0, 1024.0, 0.0),
        (0.0, 1024.0, far),
        (0.125, 1024.0, 0.0),
        (0.125, 1024.0, far),
    ] {
        let depth = if size == 1.0 {
            5e-6
        } else {
            1.0 / 1_073_741_824.0
        };
        let (at, base) = (format!("{k} {size} {out}"), p(out, 0.0, 0.0));
        let base = frame(base, Vec3::Z, Vec3::X);
        let wall = if k == 0.0 {
            cylinder(base, size, Sense::Forward, TURN, [0.0, 8.0])
        } else {
            let half = fmath::atan2(k, 1.0);
            cone(base, size, half, Sense::Forward, TURN, [0.0, 8.0])
        };
        let f = frame(p(out + size - depth, 0.0, 0.0), v(1.0, 0.0, -k), Vec3::Y);
        let flat = plane_side(f, [-1.0, 1.0], [-20.0, 20.0]);
        let read = |on: &dyn analytic::Pieces| {
            let beyond = analytic::Beyond([&(), on]);
            let got =
                [(&wall, &flat, beyond), (&flat, &wall, beyond.swapped())].map(|(a, b, beyond)| {
                    let got = analytic::intersect_lens(
                        &a.surface,
                        &a.extent,
                        &b.surface,
                        &b.extent,
                        [acc, acc],
                        res,
                        analytic::Rims::default(),
                        analytic::ThinLens::Touch,
                        analytic::Places::AsStored,
                        beyond,
                    );
                    match got.as_solved() {
                        Some(Intersection::Pieces { curves, .. }) => {
                            curves.iter().map(|c| c.contact).collect::<Vec<_>>()
                        }
                        _ => panic!("{at}: {got:?}"),
                    }
                });
            assert_eq!(got[0], got[1], "{at}");
            got[0].clone()
        };
        assert_eq!(read(&()), [Contact::Tangent], "{at}: whole");
        // Inside the face, and a notch open to its end.
        for hole in [[3.0, 4.0], [3.0, 30.0]] {
            let got = read(&Holed(hole));
            assert_eq!(got, [Contact::Transversal; 2], "{at}: holed {hole:?}");
        }
    }
}

/// A plane's face up to a step at `z` 2, 4 and 6 across the touch line, 0.0005 to either side of it,
/// and a hole beside the line on the high side.
#[derive(Debug)]
struct Stepped;

impl analytic::Pieces for Stepped {
    fn pieces(&self) -> Vec<(&Surface, scx_num::extent2d::Extent2d)> {
        Vec::new()
    }

    fn held(&self, _: Option<usize>, (o, d): (Point3, Vec3), run: [f64; 2]) -> Vec<[f64; 2]> {
        let parts: &[[f64; 2]] = match o.y {
            y if y < -5e-4 => &[[-20.0, 2.0]],
            y if y <= 5e-4 => &[[-20.0, 4.0]],
            y if 8e-4 < y && y < 0.01 => &[[-20.0, 4.5], [5.5, 6.0]],
            _ => &[[-20.0, 6.0]],
        };
        parts
            .iter()
            .map(|part| {
                let mut at = part.map(|z| (z - o.z) / d.z);
                at.sort_by(f64::total_cmp);
                [at[0].max(run[0]), at[1].min(run[1])]
            })
            .filter(|r| r[0] < r[1])
            .collect()
    }
}

/// The face's ends at the touch line and at both crossings are in line, but no one rim makes them:
/// the piece above the hole holds a crossing the line has no part beside. Far out along the normal,
/// where the depth is within the rounding of the places (row PF8112).
#[test]
fn a_step_across_a_touch_line_leaves_both_crossings() {
    let tol = Length::from_mm(1e-5);
    let (acc, res) = (Accuracy::new(tol).unwrap(), Resolution::new(tol).unwrap());
    for out in [0.0, 1_048_576.0] {
        let base = frame(p(out, 0.0, 0.0), Vec3::Z, Vec3::X);
        let wall = cylinder(base, 1024.0, Sense::Forward, TURN, [0.0, 8.0]);
        let x = out + 1024.0 - 1.0 / 1_073_741_824.0;
        let f = frame(p(x, 0.0, 0.0), Vec3::X, Vec3::Y);
        let flat = plane_side(f, [-1.0, 1.0], [-20.0, 20.0]);
        let beyond = analytic::Beyond([&(), &Stepped]);
        for (a, b, beyond) in [(&wall, &flat, beyond), (&flat, &wall, beyond.swapped())] {
            let got = analytic::intersect_lens(
                &a.surface,
                &a.extent,
                &b.surface,
                &b.extent,
                [acc, acc],
                res,
                analytic::Rims::default(),
                analytic::ThinLens::Touch,
                analytic::Places::AsStored,
                beyond,
            );
            let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                panic!("{out}: {got:?}");
            };
            let mut at: Vec<f64> = curves
                .iter()
                .map(|c| {
                    assert_eq!(c.contact, Contact::Transversal, "{out}");
                    assert!((c.span.max() - c.span.min() - 8.0).abs() < 1e-6, "{out}");
                    c.curve.point(c.span.min()).y
                })
                .collect();
            at.sort_by(f64::total_cmp);
            let near = |y: &f64, want: f64| (y - want).abs() < 1e-5;
            assert!(
                matches!(&at[..], [lo, hi] if near(lo, -0.001_381) && near(hi, 0.001_381)),
                "{out}: {at:?}"
            );
        }
    }
}

/// A cone of half angle 45 degrees and a plane 8e-6 off its apex, steeper than its generators by a
/// hair: each of the two is within the tolerance of a plane that touches it, together the wall is
/// 1.22e-5 to 1.65e-5 deep in the plane. The plane crosses it, on both flanks, 5.9e-3 to 9.7e-3 to
/// either side of the generator, also for a caller that does not tell of its faces' seams: a face
/// with one flank has one crossing. Half as deep it is a touch to that caller, wherever the face is
/// (row PF8112).
#[test]
fn two_errors_within_the_tolerance_do_not_hide_a_deeper_crossing() {
    let tol = Length::from_mm(1e-5);
    let (acc, res) = (Accuracy::ZERO, Resolution::new(tol).unwrap());
    let wall = cone(world(), 1.0, 0.25 * PI, Sense::Forward, TURN, [0.0, 1.0]);
    for (off, slope, deep) in [(8e-6, 0.999_994, true), (4e-6, 0.999_998, false)] {
        let n = *v(1.0, 0.0, -slope).normalized().unwrap();
        let base = frame(p(0.0, 0.0, -1.0) - n * off, n, Vec3::Y);
        for (across, flanks) in [([-5.0, 5.0], 2), ([1e-3, 2e-2], 1), ([-2e-2, -1e-3], 1)] {
            let flat = plane_side(base, across, [-5.0, 5.0]);
            for (a, b) in [(&wall, &flat), (&flat, &wall)] {
                let read = |beyond| {
                    let got = analytic::intersect_lens(
                        &a.surface,
                        &a.extent,
                        &b.surface,
                        &b.extent,
                        [acc, acc],
                        res,
                        analytic::Rims::default(),
                        analytic::ThinLens::Touch,
                        analytic::Places::AsStored,
                        beyond,
                    );
                    match got.as_solved() {
                        Some(Intersection::Empty) => Vec::new(),
                        Some(Intersection::Pieces { curves, points }) => {
                            assert!(points.is_empty(), "{got:?}");
                            curves.clone()
                        }
                        _ => panic!("{got:?}"),
                    }
                };
                let told = read(analytic::Beyond::default());
                let untold = read(analytic::Beyond::untold());
                if !deep {
                    let touches = untold.iter().all(|c| c.contact == Contact::Tangent);
                    assert!(
                        touches && untold.len() == flanks - 1,
                        "{across:?}: {untold:?}"
                    );
                    continue;
                }
                for curves in [told, untold] {
                    assert_eq!(curves.len(), flanks, "{across:?}: {curves:?}");
                    for c in curves {
                        assert_eq!(c.contact, Contact::Transversal);
                        for t in [c.span.min(), c.span.max()] {
                            let q = c.curve.point(t);
                            let h = 1.0 + q.z;
                            let x = slope * h - off / n.x;
                            let y = (h * h - x * x).sqrt();
                            assert!((q.x - x).abs() < 1e-8, "{q:?}");
                            assert!((q.y.abs() - y).abs() < 1e-7, "{q:?} not {y}");
                        }
                    }
                }
            }
        }
    }
}
