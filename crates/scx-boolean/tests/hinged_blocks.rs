// Written for solidcorex. Apache-2.0.
//! Two blocks meeting along a hinge (#640). The end walls cross inside a strip
//! bounded by two different rims. Their common volume comes from the section
//! normal to the hinge, independently of the Boolean and its mass properties.
#![allow(clippy::unwrap_used, clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, block, extrude};

const ANGLES: [f64; 7] = [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.5];

fn slab(at: Point3, angle: f64, size: [f64; 3]) -> Brep {
    let (s, c) = angle.sin_cos();
    let f = Frame::new(at, Vec3::new(s, 0.0, c), Vec3::new(c, 0.0, -s)).unwrap();
    block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn read(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<f64, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let solids = body.regions().filter(|r| r.is_solid()).count();
    if solids != 1 {
        return Err(format!("{solids} solids"));
    }
    scx_check::contract(&body, &mut cx, Contacts::Refused).map_err(|e| format!("{e:?}"))?;
    let report = scx_check::check(&body, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    if !report.is_clean() || !report.undecided.is_empty() {
        return Err(format!("{report:?}").chars().take(400).collect());
    }
    let v = scx_mass::volume(
        &body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut scratch,
        &mut Budget::new(1 << 30),
        &stop,
    )
    .map_err(|e| format!("{e:?}"))?;
    Ok(v.value)
}

#[test]
fn the_end_walls_cross_between_the_two_rims() {
    let mut failures = Vec::new();
    let a = slab(Point3::new(-10.0, -10.0, 0.0), 0.0, [20.0; 3]);
    for angle in ANGLES {
        let b = slab(Point3::new(-10.0, -10.0, 20.0), angle, [20.0; 3]);
        // The bisector divides the common quadrilateral into two right
        // triangles of base L and height L tan(angle/2), extruded by L.
        let common = 8000.0 * (angle / 2.0).tan();
        for (op, want) in [
            (BooleanOp::Union, 16000.0 - common),
            (BooleanOp::Subtract, 8000.0 - common),
            (BooleanOp::Intersect, common),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let left = read(&a, &b, op, proofs);
                let right = read(&b, &a, op, proofs);
                if let (Ok(x), Ok(y)) = (&left, &right)
                    && (x - want).abs() <= 1e-6
                    && (y - want).abs() <= 1e-6
                    && (x - y).abs() <= 1e-6
                {
                    continue;
                }
                failures.push(format!(
                    "{angle:e} {op:?} {proofs:?} want {want}, got {left:?} and {right:?}"
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn a_rim_inside_or_beyond_the_lower_block() {
    let a = slab(Point3::new(-10.0, -10.0, 0.0), 0.0, [20.0; 3]);
    for angle in ANGLES {
        for (x, y, w) in [
            (-5.0, -5.0, 10.0),
            (-10.0, -5.0, 10.0),
            (-10.0, -15.0, 30.0),
        ] {
            let b = slab(Point3::new(x, y, 20.0), angle, [w, w, 20.0]);
            // Below the top the triangle ends on the tool's end wall for
            // the small tools and on the cube's end wall for the large one.
            let side = w.min(20.0);
            let want = 8000.0 + 20.0 * w * w - 0.5 * side * side * side * angle.tan();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = read(&a, &b, BooleanOp::Union, proofs).unwrap();
                assert!(
                    (got - want).abs() <= 1e-6,
                    "{angle:e} {x} {w} {got} vs {want}"
                );
            }
        }
    }
}

#[test]
fn the_same_angle_with_and_without_nearby_end_walls() {
    let a = slab(Point3::ORIGIN, 0.0, [20.0; 3]);
    for degrees in [0.0001_f64, 0.001, 0.01] {
        let angle = degrees.to_radians();
        let b = slab(Point3::new(0.0, 0.0, 20.0), angle, [20.0; 3]);
        let want = 8000.0 * (1.0 - (angle / 2.0).tan());
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = read(&a, &b, BooleanOp::Subtract, proofs).unwrap();
            assert!((got - want).abs() <= 1e-6, "{degrees} {got} vs {want}");
        }
    }

    // The oversized cutter leaves z <= x tan(angle) across the entire cube.
    let a = slab(Point3::ORIGIN, 0.0, [100.0; 3]);
    let angle = 0.001_f64.to_radians();
    let start = Point3::new(-50.0, -50.0, -50.0 * angle.tan());
    let b = slab(start, -angle, [200.0; 3]);
    let want = 500_000.0 * angle.tan();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = read(&a, &b, BooleanOp::Subtract, proofs).unwrap();
        assert!((got - want).abs() <= 1e-9, "{got} vs {want}");
    }
}

/// The section `points` (x, then z), extruded over `y`, moved by `at`.
fn prism(points: &[[f64; 2]], y: [f64; 2], at: Vec3) -> Brep {
    let doc = Document::default();
    let q = |&[x, z]: &[f64; 2]| Point2::new(x, z);
    let next = points.iter().cycle().skip(1);
    let sides = (points.iter().zip(next))
        .map(|(a, b)| Segment::line(q(a), q(b)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let f = Frame::new(
        Point3::ORIGIN + at,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(-y[1]), Length::from_mm(-y[0]));
    extrude(&region, &f, span, &doc).unwrap().body
}

/// How deep the sunk block of [`sunk`] stands in the cube.
const DEPTH: f64 = 2.0;

/// A block standing [`DEPTH`] deep in the cube's top, the cube's end wall x = 10 crossed by
/// its own: `lo` inside it at the block's foot, `hi` outside it at the cube's top.
fn sunk(lo: f64, hi: f64, at: Vec3) -> Brep {
    let foot = 20.0 - DEPTH;
    let top = 10.0 + hi + (lo + hi) / DEPTH * 20.0;
    prism(
        &[[-5.0, foot], [10.0 - lo, foot], [top, 40.0], [-5.0, 40.0]],
        [-10.0, 10.0],
        at,
    )
}

/// The volumes of the cube, the sunk block and their common part. The block's wall is a line in
/// the section, `lo` inside x = 10 at the foot and `-hi` at the top of the strip, so what it
/// leaves of the strip's rectangle is a triangle or a trapezoid.
fn volumes(lo: f64, hi: f64) -> [f64; 3] {
    let left = |h: f64, a: f64, b: f64| match (a > 0.0, b > 0.0) {
        (true, true) => 0.5 * h * (a + b),
        (true, false) => 0.5 * h * a * a / (a - b),
        (false, true) => 0.5 * h * b * b / (b - a),
        (false, false) => 0.0,
    };
    let height = 20.0 + DEPTH;
    let out = hi + (lo + hi) / DEPTH * 20.0;
    let block = 20.0 * (15.0 * height + 0.5 * height * (out - lo));
    [8000.0, block, 20.0 * (15.0 * DEPTH - left(DEPTH, lo, -hi))]
}

/// All six results of `a` and `b` against the volumes `[va, vb, common]`, to `tol` beside
/// what the result names and records as gone.
fn named(a: &Brep, b: &Brep, [va, vb, c]: [f64; 3], tol: f64, what: &str) -> Vec<String> {
    let mut failures = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (x, y, op, want) in [
            (a, b, BooleanOp::Union, va + vb - c),
            (b, a, BooleanOp::Union, va + vb - c),
            (a, b, BooleanOp::Subtract, va - c),
            (b, a, BooleanOp::Subtract, vb - c),
            (a, b, BooleanOp::Intersect, c),
            (b, a, BooleanOp::Intersect, c),
        ] {
            let first = core::ptr::eq(x, a);
            let got = read(x, y, op, proofs);
            let (gone, warned) = left_out(x, y, op, proofs);
            match got {
                Ok(v) if (v - want).abs() <= tol => {}
                Ok(v) if warned && (v - want).abs() <= tol + gone => {}
                got => failures.push(format!(
                    "{what} {op:?} {proofs:?} a first {first}: want {want}, got {got:?}, \
                     recorded {gone:e}, warned {warned}"
                )),
            }
        }
    }
    failures
}

/// The volume bound the result records for what it leaves out, and whether it warns of it.
fn left_out(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> (f64, bool) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map_or((0.0, false), |done| {
        (
            done.body.removed().iter().map(|r| r.bound).sum(),
            (done.report.warnings.iter())
                .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. })),
        )
    })
}

fn cube(at: Vec3) -> Brep {
    prism(
        &[[-10.0, 0.0], [10.0, 0.0], [10.0, 20.0], [-10.0, 20.0]],
        [-10.0, 10.0],
        at,
    )
}

/// Walls that cross anywhere in a strip 2 mm high, or at a rim of it: the wedges on either side
/// of the crossing are up to 20 mm x 2 mm x 9e-6 mm. One that goes is named and recorded, and
/// neither the order of the operands nor a rim 1e-13 off the crossing changes that (PF9846).
#[test]
fn what_goes_beside_the_crossing_is_named() {
    let mut failures = Vec::new();
    let a = cube(Vec3::ZERO);
    for (lo, hi) in [
        (4e-6, 4e-6),
        (9e-6, 9e-6),
        (9e-6, 1e-6),
        (1e-6, 9e-6),
        (0.0, 9e-6),
        (1e-13, 9e-6),
        (9e-6, 0.0),
        (9e-6, 1e-13),
    ] {
        for (lo, hi) in [(lo, hi), (-lo, -hi)] {
            let b = sunk(lo, hi, Vec3::ZERO);
            failures.extend(named(
                &a,
                &b,
                volumes(lo, hi),
                1e-9,
                &format!("{lo:e} {hi:e}"),
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// 1.3e5 mm out a coordinate's last digit is 1.5e-11 mm, and the rounding of a distance passes
/// both the 1e-9 mm by which the end walls cross at 1e-5 rad and what 1e-3 rad leaves of the
/// resolution (PF9846).
#[test]
fn the_end_walls_cross_far_from_the_origin() {
    let mut failures = Vec::new();
    let at = Vec3::new(1e5, -7e4, 4e4);
    let a = cube(at);
    for angle in ANGLES {
        let (s, c) = angle.sin_cos();
        let q = |u: f64, v: f64| [-10.0 + u * c + v * s, 20.0 - u * s + v * c];
        let b = prism(
            &[q(0.0, 0.0), q(20.0, 0.0), q(20.0, 20.0), q(0.0, 20.0)],
            [-10.0, 10.0],
            at,
        );
        let v = [8000.0, 8000.0, 8000.0 * (angle / 2.0).tan()];
        failures.extend(named(&a, &b, v, 2e-5, &format!("{angle:e}")));
    }
    let b = sunk(9e-6, 1e-9, at);
    failures.extend(named(&a, &b, volumes(9e-6, 1e-9), 2e-5, "a rim 1e-9 off"));
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A notch through both blocks at the cube's top edge leaves a strip of eight corners. The notch
/// is 6 mm x 0.7 mm of the strip, and the walls cross below it.
#[test]
fn a_strip_with_a_notch_in_it() {
    let cut = |b: &Brep| {
        let tool = prism(
            &[[5.0, 19.3], [25.0, 19.3], [25.0, 45.0], [5.0, 45.0]],
            [-3.0, 3.0],
            Vec3::ZERO,
        );
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(b, &tool, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body
    };
    let (lo, hi) = (4e-6, 4e-6);
    let [va, vb, c] = volumes(lo, hi);
    // The block's wall over the notch, from z = 19.3 to the block's top at 40.
    let wall = |z: f64| 5.0 - lo + (lo + hi) / DEPTH * (z - 18.0);
    let gone = [
        6.0 * 5.0 * 0.7,
        6.0 * 0.5 * (wall(19.3) + wall(40.0)) * 20.7,
        6.0 * 5.0 * 0.7,
    ];
    let v = [va - gone[0], vb - gone[1], c - gone[2]];
    let failures = named(
        &cut(&cube(Vec3::ZERO)),
        &cut(&sunk(lo, hi, Vec3::ZERO)),
        v,
        1e-9,
        "notch",
    );
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The upper block 20.000001 wide, turned 1e-6 into the cube: less the cube it keeps both walls of
/// the strip beside x = 10, one of which no witness tells (PF9846). All six results are right,
/// whichever block comes first.
#[test]
fn a_block_wider_by_a_tenth_of_the_resolution() {
    let (angle, w) = (1e-6_f64, 20.000_001);
    let (s, c) = angle.sin_cos();
    let q = |u: f64, v: f64| [-10.0 + u * c + v * s, 20.0 - u * s + v * c];
    let a = cube(Vec3::ZERO);
    let b = prism(
        &[q(0.0, 0.0), q(w, 0.0), q(w, 20.0), q(0.0, 20.0)],
        [-10.0, 10.0],
        Vec3::ZERO,
    );
    // The foot reaches past x = 10, so the common section is the cube's top over the slope: a
    // triangle 20 wide and 20 tan(angle) deep.
    let common = 20.0 * 0.5 * 20.0 * 20.0 * angle.tan();
    let v = [8000.0, 20.0 * w * 20.0, common];
    let failures = named(&a, &b, v, 1e-8, "wide");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    // Right to the rounding, not only within what is recorded.
    for (x, y, op, want) in [
        (&a, &b, BooleanOp::Union, v[0] + v[1] - common),
        (&b, &a, BooleanOp::Union, v[0] + v[1] - common),
        (&a, &b, BooleanOp::Subtract, v[0] - common),
        (&b, &a, BooleanOp::Subtract, v[1] - common),
        (&a, &b, BooleanOp::Intersect, common),
        (&b, &a, BooleanOp::Intersect, common),
    ] {
        let got = read(x, y, op, Proofs::Prove).unwrap();
        assert!((got - want).abs() <= 1e-8, "{op:?} {got} vs {want}");
    }
}
