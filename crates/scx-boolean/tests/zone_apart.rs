// Written for solidcorex. Apache-2.0.
//! Features about one zone (the document's resolution, 1e-5 mm) apart, swept over the gap at
//! and beside half a zone, one and two, each body turned in space and the operands taken both
//! ways round (PF740; research 88 "PF740 as built").
//!
//! Each row must give a body that meets the whole contract (`scx_check::contract`) and has
//! either the closed-form volume or, at most one zone apart, a volume no further from it than
//! the gap over the area the two features share. The rows still open are named where they are.
#![allow(
    clippy::disallowed_methods, // the closed forms are the tests' own reference, not kernel arithmetic
    clippy::unwrap_used
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude, sphere};

const ZONE: f64 = 1e-5;

/// The gaps, in zones: at and beside 0.5, 1 and 2.
fn zones() -> Vec<f64> {
    [0.5, 1.0, 2.0]
        .into_iter()
        .flat_map(|k| {
            [
                0.0, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2,
            ]
            .into_iter()
            .flat_map(move |e| [k - e, k + e])
        })
        .collect()
}

/// Where a case stands: the axes of its own frame, and its origin.
struct Turn {
    origin: Vec3,
    axes: [Vec3; 3],
}

impl Turn {
    /// As it is written, and turned about a skew axis and moved.
    fn all() -> [Self; 2] {
        let z = Vec3::new(0.36, -0.48, 0.8);
        let x = Vec3::new(0.8, 0.6, 0.0);
        [
            Self {
                origin: Vec3::new(0.0, 0.0, 0.0),
                axes: [
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                ],
            },
            Self {
                origin: Vec3::new(3.0, -7.0, 2.0),
                axes: [x, z.cross(x), z],
            },
        ]
    }

    fn at(&self, o: [f64; 3]) -> Frame {
        let [x, y, z] = self.axes;
        let p = self.origin + x * o[0] + y * o[1] + z * o[2];
        Frame::new(Point3::new(p.x, p.y, p.z), z, x).unwrap()
    }

    fn block(&self, o: [f64; 3], size: [f64; 3]) -> Brep {
        let doc = scx_brep::Document::default();
        block(&self.at(o), size.map(Length::from_mm), &doc)
            .unwrap()
            .body
    }

    fn ball(&self, o: [f64; 3], r: f64) -> Brep {
        let doc = scx_brep::Document::default();
        sphere(&self.at(o), Length::from_mm(r), &doc).unwrap().body
    }

    fn cylinder(&self, o: [f64; 3], r: f64, h: f64) -> Brep {
        let doc = scx_brep::Document::default();
        cylinder(&self.at(o), Length::from_mm(r), Length::from_mm(h), &doc)
            .unwrap()
            .body
    }
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, String> {
    let doc = scx_brep::Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// The union, `swap` taking `b` first.
fn union(a: &Brep, b: &Brep, swap: bool) -> Result<Brep, String> {
    let (a, b) = if swap { (b, a) } else { (a, b) };
    run(a, b, BooleanOp::Union)
}

/// What is wrong with `made`, its volume to be `want`, or within `slack` of it, beyond what it
/// records it removed (a crevice under a zone between two solids closed, PF2957: at most the
/// recorded bound more).
fn fault(made: &Result<Brep, String>, want: f64, slack: f64) -> Option<String> {
    let body = match made {
        Ok(b) => b,
        Err(e) => return Some(e.clone()),
    };
    let doc = scx_brep::Document::default();
    if let Err(e) = scx_check::contract(body, &mut PlainCx::new().cx(&doc), Contacts::Radial) {
        return Some(format!("{e:?}"));
    }
    let v = scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let bound: f64 = body.removed().iter().map(|r| r.bound).sum();
    let off = if v > want {
        (v - want - bound).max(0.0)
    } else {
        want - v
    };
    (off > 1e-12 * want + slack).then(|| format!("{v} against {want}, off {off:e}"))
}

/// #2667: the second fold crosses the upright prism's edge at (0, 8). The first
/// crosses the wall beside it, one resolution inside. Neither end of the strip may
/// disappear. The issue leaves the extrusion spans open. Here both caps of the
/// folded prism stand clear of the upright one.
#[test]
fn a_strip_between_two_folds_survives_the_intersection() {
    let doc = scx_brep::Document::default();
    let prism = |points: &[[f64; 2]], frame: Frame, lo, hi| {
        let points = points.iter().map(|&[x, y]| Point2::new(x, y));
        let edges = points
            .clone()
            .zip(points.cycle().skip(1))
            .map(|(a, b)| Segment::line(a, b))
            .collect();
        let region = Region::new(edges, vec![], doc.resolution()).unwrap();
        extrude(
            &region,
            &frame,
            Span::new(Length::from_mm(lo), Length::from_mm(hi)),
            &doc,
        )
        .unwrap()
        .body
    };
    for turn in Turn::all() {
        let frame = turn.at([0.0; 3]);
        let side = Frame::new(frame.origin(), -*frame.y(), *frame.x()).unwrap();
        let a = prism(
            &[[-12., 0.], [10., 0.], [10., 5.], [0., 8.], [-12., 8.]],
            frame,
            0.,
            20.,
        );
        for (left, right, w) in [
            (-14., 12., ZONE),
            (-12., 10., ZONE),
            (-14., 12., 10. * ZONE),
        ] {
            let top = 10. + 0.2 * w;
            let b = prism(
                &[
                    [left, -2.],
                    [right, -2.],
                    [right, top + 0.4 * right],
                    [0., top],
                    [-w, 10.],
                    [left, 10.],
                ],
                side,
                -10.,
                2.,
            );
            // A is 8 wide up to x = 0, then 8 - 0.3x. Its area is 96 + 65.
            // Above height 10 the ramp on [-w, 0] adds 8 * w * (0.2w) / 2.
            // On [0, 10] the lift is 0.2w over area 65 plus the integral of
            // 0.4x (8 - 0.3x), which is 120.
            let want = 1730. + 13. * w + 0.8 * w * w;
            for (p, q) in [(&a, &b), (&b, &a)] {
                let made =
                    boolean(p, q, BooleanOp::Intersect, &mut PlainCx::new().cx(&doc)).unwrap();
                let body = &made.body;
                let check =
                    scx_check::check(body, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full)
                        .unwrap();
                assert!(check.is_proved(), "{check:?}");
                assert_eq!(check.class, scx_check::Class::Solid);
                assert_eq!(body.faces().len(), 9);
                assert!(body.removed().is_empty() && made.report.raised.is_empty());
                let corners = [(-w, 0., 10.), (-w, 8., 10.), (0., 0., top), (0., 8., top)]
                    .map(|(x, y, z)| frame.to_world(Point3::new(x, y, z)));
                let strips = body.faces().filter(|face| {
                    face.uses().count() == 4
                        && corners.iter().all(|&corner| {
                            face.uses()
                                .any(|u| u.start().point().distance(corner) < 1e-10)
                        })
                });
                assert_eq!(strips.count(), 1);
                let v = scx_mass::volume(
                    body,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut scx_brep::op::Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                assert!((v - want).abs() < 1e-11, "{v} against {want}");
            }
        }
    }
}

/// The area two circles of radius `r`, `c` apart, share.
fn lens(r: f64, c: f64) -> f64 {
    if c >= 2.0 * r {
        return 0.0;
    }
    // By the half angle's sine: its cosine is 1 to the last bits here.
    let s = ((2.0 * r - c) * (2.0 * r + c)).sqrt() / (2.0 * r);
    let a = s.asin();
    // a - sin a cos a, by its series where the two agree.
    let rest = if a < 0.05 {
        let a2 = a * a;
        a * a2 * (2.0 / 3.0 - a2 * (2.0 / 15.0 - a2 * 4.0 / 315.0))
    } else {
        a - s * a.cos()
    };
    2.0 * r * r * rest
}

/// PF740: two pins under a plate, their walls overlapping by the gap or standing clear by it.
/// Their rims lie in one plane, within a zone of each other for a few degrees about the
/// nearest place and 0.14 apart beyond it: what the uv window cuts off past the crossing is on
/// the other rim by the bound over that piece, not over the circles
/// (`faceface::circle_on_arc`).
#[test]
fn two_pins_a_zone_apart_join_a_plate() {
    let mut fails = Vec::new();
    let r = 0.07;
    for (k, turn) in Turn::all().iter().enumerate() {
        let plate = turn.block([-2.0, -2.0, 0.0], [4.0, 4.0, 1.0]);
        for z in zones() {
            for d in [z * ZONE, -z * ZONE] {
                // The pins' axes `2 r - d` apart.
                let y = r - 0.5 * d;
                let pin = |y: f64| turn.cylinder([1.5, y, -2.0 * r], r, 2.0 * r);
                let shared = 2.0 * r * lens(r, 2.0 * y);
                let want = 16.0 + 4.0 * PI * r * r * r - shared;
                // Walls that meet in a zone keep what they share in both pins.
                let slack = if z < 1.0 + 1e-3 { shared } else { 0.0 };
                for swap in [false, true] {
                    let made = union(&plate, &pin(-y), swap).and_then(|b| union(&b, &pin(y), swap));
                    // Once open (PF605, PF1022): the overlap a few units in its last places
                    // off a zone, the turned pins one way round, the loops' writer read an
                    // edge off a face past the zone and refused it. The edge's ends are merged
                    // points, so it now lies on the face within their gap (PF1156).
                    if let Some(f) = fault(&made, want, slack) {
                        fails.push(format!("turn {k}, overlap {d:e}, swap {swap}: {f}"));
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{} {fails:#?}", fails.len());
}

/// PF605, PF740: two bosses side by side on a block, one higher by the gap. Up to one zone
/// their tops join, and the joined top's edges up to a zone off its plane have no exact
/// pcurve; its straight runs still lose the vertices the two bosses met at, as they do where
/// every edge is on the plane. Over one zone both tops stay, with a riser.
///
/// The solid is measured unturned only: how much leaks from a joined top's volume depends on
/// the turn (PF783).
#[test]
fn a_step_by_about_the_zone_keeps_no_vertex_inside_a_straight_run() {
    let mut fails = Vec::new();
    for (k, turn) in Turn::all().iter().enumerate() {
        let slab = turn.block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
        let low = turn.block([-1.0, 0.0, 10.0], [2.0, 2.0, 2.0]);
        for z in zones() {
            let s = z * ZONE;
            let high = turn.block([-1.0, -2.0, 10.0], [2.0, 2.0, 2.0 + s]);
            for (order, first, then) in [("high first", &high, &low), ("low first", &low, &high)] {
                for swap in [false, true] {
                    let made = union(&slab, first, swap).and_then(|b| union(&b, then, swap));
                    let case = format!("turn {k}, step {z} zones, {order}, swap {swap}");
                    // The tie: the step within the rounding of copies at the case's size
                    // of one zone, the one allowance past the tolerance every site reads
                    // (`rounding_of_copies`, PF1179). Either answer is right there, joined
                    // or apart, never a top joined in part; each run of the two tops' rims
                    // reads one verdict (PF605 step 1), so every order builds.
                    let tie =
                        (s - ZONE).abs() <= rounding_of_copies(size_of(&[&slab, &low, &high])).mm();
                    let slack = match (k, z < 1.0 || tie) {
                        (_, false) => 0.0,
                        (0, true) => 4.0 * s,
                        (_, true) => f64::INFINITY,
                    };
                    if let Some(f) = fault(&made, 4016.0 + 4.0 * s, slack) {
                        fails.push(format!("{case}: {f}"));
                        continue;
                    }
                    let Ok(b) = made else { continue };
                    let got = [b.faces().count(), b.edges().count(), b.vertices().count()];
                    let (joined, apart) = ([11, 24, 16], [13, 30, 20]);
                    let ok = if tie {
                        got == joined || got == apart
                    } else if z < 1.0 {
                        got == joined
                    } else {
                        got == apart
                    };
                    if !ok {
                        fails.push(format!("{case}: {got:?}"));
                    }
                }
            }
        }
    }
    assert!(fails.is_empty(), "{} {fails:#?}", fails.len());
}

/// The largest coordinate any of `bodies` reaches: the size the rounding of copies is read
/// at, as the boolean reads it over both operands.
fn size_of(bodies: &[&Brep]) -> f64 {
    bodies
        .iter()
        .filter_map(|b| b.bounding_box())
        .flat_map(|e| [e.min(), e.max()])
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()))
}

/// PF605 step 1: #22458's shelf (`pf48_49`'s `a_shifted_shelf_joins_across_the_coincidence_window`)
/// at exactly d = 1e-5, upright and turned, both orders. Each shelf corner on the pocket's
/// rim reads the verdict of the straight run it ends (the shelf's rim along the wall's, the
/// shelf's edge along the wall's plane), so the corners of one run answer alike; the pin
/// builds all four joined (3968, 16 faces). Turned, the corners once read apart and the
/// union refused `NearWithoutBoundary`.
#[test]
fn a_shelf_at_the_resolution_joins_upright_and_turned() {
    let d = 1e-5;
    for (k, turn) in Turn::all().iter().enumerate() {
        let doc = scx_brep::Document::default();
        let pocketed = boolean(
            &turn.block([0.0; 3], [20.0; 3]),
            &turn.block([2.0; 3], [16.0, 16.0, 18.0]),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let shelf = turn.block([2.0 - d, 8.0, 2.0], [16.0, 2.0, 18.0]);
        for swap in [false, true] {
            let made = union(&pocketed, &shelf, swap);
            let case = format!("turn {k}, swap {swap}");
            assert_eq!(fault(&made, 3968.0, 36.0 * d), None, "{case}");
            let b = made.unwrap();
            let got = [b.faces().count(), b.edges().count(), b.vertices().count()];
            assert_eq!(got, [16, 36, 24], "{case}");
        }
    }
}

/// The area two circles of radii `a` and `b`, centres `d` apart, share.
fn circles_common(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b).powi(2);
    }
    let ta = ((d * d + a * a - b * b) / (2.0 * d * a)).acos();
    let tb = ((d * d + b * b - a * a) / (2.0 * d * b)).acos();
    a * a * ta + b * b * tb - 0.5 * ((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b)).sqrt()
}

/// PF605 step 3, PF786: `ops_cases`' drill grazing the seam vertex of a cut ball's rim, its
/// wall `k` zones past the vertex, swept over the tie at one zone (1 - 1e-9 ... 1 + 1e-9),
/// upright and turned: the ball first (cut, union, common, as the pin builds them) and the
/// drill first (cut). Each row is one valid solid of the closed-form volume.
#[test]
fn a_drill_a_zone_past_a_cut_balls_seam_vertex_cuts_it() {
    let (big, r, flat, bottom): (f64, f64, f64, f64) = (2.0, 0.19, 1.2, -0.4);
    let vertex = [(big * big - flat * flat).sqrt(), 0.0];
    let (ux, uy): (f64, f64) = (-0.011_280_0, 0.189_655_0);
    let n = ux.hypot(uy);
    let (ux, uy) = (ux / n, uy / n);
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        let n = 20_000;
        let h = (b - a) / f64::from(n);
        let mut s = f(a) + f(b);
        for i in 1..n {
            s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        s * h / 3.0
    };
    let cap = PI * (big - flat).powi(2) * (3.0 * big - (big - flat)) / 3.0;
    let kept = 4.0 / 3.0 * PI * big.powi(3) - cap;
    let tall = PI * r * r * (flat - bottom);
    let mut fails = Vec::new();
    for (t, turn) in Turn::all().iter().enumerate() {
        let doc = scx_brep::Document::default();
        let clipped = boolean(
            &turn.ball([0.0; 3], big),
            &turn.block([-3.0, -3.0, flat], [6.0, 6.0, 2.0]),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        for e in [
            0.0, 1e-12, -1e-12, 1e-11, -1e-11, 1e-10, -1e-10, 1e-9, -1e-9,
        ] {
            let d = ZONE * (1.0 + e);
            let axis = [vertex[0] + (r - d) * ux, vertex[1] + (r - d) * uy];
            let rho = axis[0].hypot(axis[1]);
            let section = |z: f64| circles_common(r, (big * big - z * z).sqrt(), rho);
            let z0 = (big * big - (rho + r).powi(2)).sqrt();
            let common = PI * r * r * (z0 - bottom) + simpson(&section, z0, flat);
            let drill = turn.cylinder([axis[0], axis[1], bottom], r, flat - bottom);
            for (what, a, b, op, want) in [
                ("cut", &clipped, &drill, BooleanOp::Subtract, kept - common),
                (
                    "union",
                    &clipped,
                    &drill,
                    BooleanOp::Union,
                    kept + tall - common,
                ),
                ("common", &clipped, &drill, BooleanOp::Intersect, common),
                (
                    "drill first cut",
                    &drill,
                    &clipped,
                    BooleanOp::Subtract,
                    tall - common,
                ),
            ] {
                let made = run(a, b, op);
                if let Some(f) = fault(&made, want, 1e-7 * want) {
                    fails.push(format!("turn {t}, 1{e:+e} zones, {what}: {f}"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{} {fails:#?}", fails.len());
}

/// The area of `body`, to 1e-12 of itself.
fn area(body: &Brep) -> f64 {
    scx_mass::area(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// PF5309: a step past the resolution is a feature, so it keeps its riser. The pin reads two
/// faces as one within the sum of its operands' tolerances (1e-5 each by default), so up to two
/// zones it joins the tops and leaves out the riser, as it fills the shelf's crevice
/// (`pf48_49`; docs/12 `shelf-gap-merged-past-tolerance`); scx reads the document's
/// resolution once, and nothing at or above it is removed.
///
/// Closed forms, the step `s`: the slab 20 x 20 x 10 with the bosses 2 x 2 x 2 and
/// 2 x 2 x (2 + s) side by side on it has the volume `4016 + 4 s` and the area `1624 + 8 s`:
/// the high boss's three free walls `6 s` higher than the low one's and the riser `2 s`
/// (joined, as the pin builds it: `1624 + 6 s`). The two bosses alone: `16 + 4 s`, area
/// `40 + 8 s`. Areas to 1e-10 of the total, under a tenth of the riser.
#[test]
fn a_step_past_the_zone_keeps_its_riser() {
    let mut fails = Vec::new();
    for (k, turn) in Turn::all().iter().enumerate() {
        let slab = turn.block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
        let low = turn.block([-1.0, 0.0, 10.0], [2.0, 2.0, 2.0]);
        for z in [1.5, 1.99, 2.0] {
            let s = z * ZONE;
            let high = turn.block([-1.0, -2.0, 10.0], [2.0, 2.0, 2.0 + s]);
            let mut cases = vec![(
                "bosses alone".to_owned(),
                run(&low, &high, BooleanOp::Union),
                16.0 + 4.0 * s,
                40.0 + 8.0 * s,
                [8, 18, 12],
            )];
            for (order, first, then) in [("high first", &high, &low), ("low first", &low, &high)] {
                cases.push((
                    format!("on the slab, {order}"),
                    union(&slab, first, false).and_then(|b| union(&b, then, false)),
                    4016.0 + 4.0 * s,
                    1624.0 + 8.0 * s,
                    [13, 30, 20],
                ));
            }
            for (what, made, volume, want, counts) in cases {
                let case = format!("turn {k}, step {z} zones, {what}");
                if let Some(f) = fault(&made, volume, 0.0) {
                    fails.push(format!("{case}: {f}"));
                    continue;
                }
                let Ok(b) = made else { continue };
                let got = [b.faces().count(), b.edges().count(), b.vertices().count()];
                let a = area(&b);
                if got != counts || (a - want).abs() > 1e-10 * want {
                    fails.push(format!("{case}: {got:?}, area {a} against {want}"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{} {fails:#?}", fails.len());
}
