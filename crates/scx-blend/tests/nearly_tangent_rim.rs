// Written for solidcorex. Apache-2.0.
//! The top rim of a plate whose outline runs from lines into arcs at joints that are only nearly
//! tangent (rows `PF12264` and `PF12270`): an outline drawn with its points rounded to a few
//! decimals, as any drawing or DXF holds it. Each joint turns by some 1e-6 to 1e-2 rad, too much to
//! be one smooth edge, so two rounds meet there in a mitre where it is asked. Its closed form was
//! read as the difference of two squares that agree but for the turn's square, and its fit's
//! certificate did not end. Two chamfers shared the first one's section there, which is no curve of
//! the second one's face.
//!
//! The volume is in closed form: at the depth `z` a round of radius `r` stands
//! `d = r - sqrt(r^2 - (r - z)^2)` in from the outline, and an outline moved in by `d` has the
//! area `A - L d + C d^2`, `C` half the turning of its arcs and `tan(a / 2)` for each joint.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const HEIGHT: f64 = 4.0;

/// A side of an outline, to the next one's start: straight, or the arc through a point.
#[derive(Debug, Clone, Copy)]
enum Side {
    Line([f64; 2]),
    Arc([f64; 2], [f64; 2]),
}

/// An arc's centre, radius and signed sweep.
fn arc(a: [f64; 2], m: [f64; 2], b: [f64; 2]) -> ([f64; 2], f64, f64) {
    let (bx, by, cx, cy) = (m[0] - a[0], m[1] - a[1], b[0] - a[0], b[1] - a[1]);
    let d = 2.0 * (bx * cy - by * cx);
    let (m2, b2) = (bx * bx + by * by, cx * cx + cy * cy);
    let (x, y) = ((cy * m2 - by * b2) / d, (bx * b2 - cx * m2) / d);
    // the turn about the centre from `p` to `q`, less than half
    let turn = |p: [f64; 2], q: [f64; 2]| {
        let (p, q) = ([p[0] - x, p[1] - y], [q[0] - x, q[1] - y]);
        fmath::atan2(p[0] * q[1] - p[1] * q[0], p[0] * q[0] + p[1] * q[1])
    };
    let sweep = turn([0.0, 0.0], [bx, by]) + turn([bx, by], [cx, cy]);
    ([a[0] + x, a[1] + y], fmath::hypot(x, y), sweep)
}

/// The direction from `c` to `p`, a quarter turned the way `sweep` runs.
fn along(c: [f64; 2], p: [f64; 2], sweep: f64) -> f64 {
    fmath::atan2(p[1] - c[1], p[0] - c[0]) + sweep.signum() * FRAC_PI_2
}

/// The plate, the middle of each side of its top rim, and its volume once that rim is rounded or
/// chamfered `r`.
fn plate(sides: &[Side], r: f64, section: Section) -> (Brep, Vec<Point3>, f64) {
    let doc = Document::default();
    let start = |i: usize| match sides[i % sides.len()] {
        Side::Line(p) | Side::Arc(p, _) => p,
    };
    let q = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let (mut segments, mut mids, mut runs) = (Vec::new(), Vec::new(), Vec::new());
    let (mut area, mut length, mut turning) = (0.0, 0.0, 0.0);
    for (i, side) in sides.iter().enumerate() {
        let (a, b) = (start(i), start(i + 1));
        area += 0.5 * (a[0] * b[1] - a[1] * b[0]);
        match *side {
            Side::Line(_) => {
                let d = [b[0] - a[0], b[1] - a[1]];
                let way = fmath::atan2(d[1], d[0]);
                length += fmath::hypot(d[0], d[1]);
                runs.push([way, way]);
                mids.push(Point3::new(
                    0.5 * (a[0] + b[0]),
                    0.5 * (a[1] + b[1]),
                    HEIGHT,
                ));
                segments.push(made::Segment::line(q(a), q(b)));
            }
            Side::Arc(_, m) => {
                let (c, radius, sweep) = arc(a, m, b);
                area += 0.5 * radius * radius * (sweep - fmath::sin(sweep));
                length += radius * sweep.abs();
                turning += 0.5 * sweep;
                runs.push([along(c, a, sweep), along(c, b, sweep)]);
                mids.push(Point3::new(m[0], m[1], HEIGHT));
                segments.push(made::Segment::Arc {
                    centre: q(c),
                    start: q(a),
                    end: q(b),
                    sense: if sweep > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                });
            }
        }
    }
    for (i, run) in runs.iter().enumerate() {
        let turn = runs[(i + 1) % runs.len()][0] - run[1];
        turning += fmath::tan(0.5 * ((turn + PI).rem_euclid(2.0 * PI) - PI));
    }
    let region = made::Region::new(segments, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT));
    let body = made::extrude(&region, &frame, span, &doc).unwrap().body;
    // the integrals of `d` and `d^2` over the depth
    let [one, two] = if section == Section::Chord {
        [0.5, 1.0 / 3.0]
    } else {
        [1.0 - FRAC_PI_4, 5.0 / 3.0 - FRAC_PI_2]
    };
    let left = area * HEIGHT - length * r * r * one + turning * r * r * r * two;
    (body, mids, left)
}

fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|x, y| far(x.shape()).total_cmp(&far(y.shape())))
        .unwrap()
        .id()
}

/// Blends the whole top rim by `r` in both modes, its turns mitred first: a sound, clean solid of the
/// right volume with one new face for each side.
fn blends(case: &str, sides: &[Side], r: f64, section: Section) {
    let (b, mids, truth) = plate(sides, r, section);
    let size = if section == Section::Chord {
        Size::Chamfer(Chamfer::Equal(Length::from_mm(r)))
    } else {
        Size::Radius(Length::from_mm(r))
    };
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: mids.iter().map(|&p| edge_at(&b, p)).collect(),
            size: size.clone(),
            section,
        };
        let out = blend_with(&b, &[ask], &opts, &mut cx)
            .unwrap_or_else(|e| panic!("{case} {r} {proofs:?}: {e}"))
            .done
            .body;
        let report = scx_check::check(&out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{case} {r} {proofs:?}");
        assert!(report.is_clean(), "{case} {r} {proofs:?}: {report:?}");
        assert_eq!(
            out.faces().count(),
            b.faces().count() + sides.len(),
            "{case} {r} {proofs:?}"
        );
        let got = volume(
            &out,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (got - truth).abs() <= 2e-5,
            "{case} {r} {proofs:?}: {got}, not {truth}"
        );
    }
}

/// `p` with its coordinates rounded to `digits` decimals.
fn drawn(p: [f64; 2], digits: i32) -> [f64; 2] {
    let k = fmath::powi(10.0, digits);
    p.map(|x| (x * k).round() / k)
}

/// A plate `w` by `h`, its corners rounded by `c`, drawn to `digits` decimals.
fn rounded_plate([w, h]: [f64; 2], c: f64, digits: i32) -> Vec<Side> {
    let e = c * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    [
        ([c, 0.0], [w - c, 0.0], [w - e, e]),
        ([w, c], [w, h - c], [w - e, h - e]),
        ([w - c, h], [c, h], [e, h - e]),
        ([0.0, h - c], [0.0, c], [e, e]),
    ]
    .into_iter()
    .flat_map(|(a, b, m)| {
        [
            Side::Line(drawn(a, digits)),
            Side::Arc(drawn(b, digits), drawn(m, digits)),
        ]
    })
    .collect()
}

/// A slot `2 c` wide and `l` between its ends' centres, leaning 30 degrees.
fn slot(l: f64, c: f64, digits: i32) -> Vec<Side> {
    let (sin, cos) = (0.5, fmath::cos(PI / 6.0));
    let at = |x: f64, y: f64| drawn([cos * x - sin * y, sin * x + cos * y], digits);
    vec![
        Side::Line(at(0.0, -c)),
        Side::Arc(at(l, -c), at(l + c, 0.0)),
        Side::Line(at(l, c)),
        Side::Arc(at(0.0, c), at(-c, 0.0)),
    ]
}

/// An L of arms 14 wide, its corners rounded by 3, the inner one too.
fn ell(digits: i32) -> Vec<Side> {
    let c = 3.0;
    let e = c * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    [
        ([c, 0.0], [41.0 - c, 0.0], [41.0 - e, e]),
        ([41.0, c], [41.0, 14.0 - c], [41.0 - e, 14.0 - e]),
        ([41.0 - c, 14.0], [14.0 + c, 14.0], [14.0 + e, 14.0 + e]),
        ([14.0, 14.0 + c], [14.0, 33.0 - c], [14.0 - e, 33.0 - e]),
        ([14.0 - c, 33.0], [c, 33.0], [e, 33.0 - e]),
        ([0.0, 33.0 - c], [0.0, c], [e, e]),
    ]
    .into_iter()
    .flat_map(|(a, b, m)| {
        [
            Side::Line(drawn(a, digits)),
            Side::Arc(drawn(b, digits), drawn(m, digits)),
        ]
    })
    .collect()
}

/// An oval of four arcs: two of radius 30, and two of some 3.3 between them.
fn oval(digits: i32) -> Vec<Side> {
    let (big, half, h) = (30.0, 0.4, 3.0);
    let (x, small) = (big * fmath::sin(half), h / fmath::cos(half));
    let (low, far) = (
        big * (1.0 - fmath::cos(half)),
        x + small * (1.0 - fmath::sin(half)),
    );
    let at = |x: f64, y: f64| drawn([x, y], digits);
    vec![
        Side::Arc(at(-x, -h), at(0.0, -h - low)),
        Side::Arc(at(x, -h), at(far, 0.0)),
        Side::Arc(at(x, h), at(0.0, h + low)),
        Side::Arc(at(-x, h), at(-far, 0.0)),
    ]
}

/// The outlines drawn to 2, 3 and 4 decimals, and with all digits.
fn outlines() -> Vec<(String, Vec<Side>)> {
    [2, 3, 4, 12]
        .into_iter()
        .flat_map(|n| {
            [
                (format!("plate {n}"), rounded_plate([37.0, 23.0], 4.0, n)),
                (format!("slot {n}"), slot(17.0, 6.0, n)),
                (format!("ell {n}"), ell(n)),
            ]
        })
        .collect()
}

/// Row `PF12264`: the rounded rim. The mitre's fit at a slight dent did not end.
#[test]
fn a_rim_drawn_to_a_few_decimals_is_rounded() {
    for (case, sides) in outlines() {
        blends(&case, &sides, 0.7, Section::Circle);
    }
}

/// Row `PF12270`: the chamfered rim, refused at a slight corner ("a rib at the vertex ends at no
/// rail's end").
#[test]
fn a_rim_drawn_to_a_few_decimals_is_chamfered() {
    for (case, sides) in outlines() {
        blends(&case, &sides, 0.7, Section::Chord);
    }
    // two cones at each joint, one whose radius is within five times the chamfer
    for n in [2, 3, 4, 12] {
        blends(&format!("oval {n}"), &oval(n), 0.7, Section::Chord);
    }
}

/// Row `PF12270`: an oval of two arcs of radius 30 and two between them, `h` its half height, every
/// joint turned by `k`: a corner over 0, a dent below it.
fn turned_oval(h: f64, k: f64) -> Vec<Side> {
    let half = 0.4;
    let x = 30.0 * fmath::sin(half);
    let at = [[-x, -h], [x, -h], [x, h], [-x, h]];
    let sweeps = [2.0 * (half - k), PI - 2.0 * half];
    (0..4)
        .map(|i| {
            let (p, q) = (at[i], at[(i + 1) % 4]);
            let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
            let bow = 0.5 * fmath::tan(0.25 * sweeps[i % 2]);
            let mid = [
                0.5 * (p[0] + q[0]) + bow * dy,
                0.5 * (p[1] + q[1]) - bow * dx,
            ];
            Side::Arc(p, mid)
        })
        .collect()
}

/// Two cones at each joint, beside a small arc and between wide ones, at a corner and at a dent, where
/// their sections are one within the tolerance and where they have parted.
#[test]
fn arcs_that_nearly_run_on_are_chamfered_at_a_corner_and_at_a_dent() {
    for h in [3.0, 18.0] {
        for k in [3e-6, 5e-5, -3e-6, -5e-5] {
            blends(
                &format!("oval {h}, {k}"),
                &turned_oval(h, k),
                0.7,
                Section::Chord,
            );
        }
    }
}
