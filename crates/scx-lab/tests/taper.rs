// Written for solidcorex. Apache-2.0.
//! The tapered extrusion primitive (PF5979): a drafted disc is the frustum, a drafted
//! rectangle the frustum of a pyramid, and the case
//! `tapered_stadium` the tapered stadium (with its bosses), by their closed-form volumes.

use scx_lab::case::Value;
use scx_lab::run::{Mode, ModeReport, run, shown_body};
use scx_lab::taper::{Piece, Profile};
use scx_lab::{Point, load};
use scx_num::{Basis, Claim, Owed, fmath};

const CASE: &str = include_str!("../cases/tapered_stadium.rhai");
const PI: f64 = core::f64::consts::PI;

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

/// `source` at `point` under Sample: the shown body's report.
fn sample(source: &str, point: &Point) -> ModeReport {
    let case = load(source, point).unwrap_or_default();
    let r = run(&case, &[Mode::Sample]);
    r.modes.into_iter().next().unwrap_or_else(|| unreachable!())
}

/// A frustum of a cone, base radius `r0`, top `r1`, height `h`.
fn frustum(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

fn volume_near(m: &ModeReport, want: f64) {
    assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
    let v = m.volume.map_or(f64::NAN, |(v, _)| v);
    // the lab integrates to 1e-10 relative
    assert!(
        (v - want).abs() <= 1e-8 * want,
        "volume {v}, closed form {want}: {m:?}"
    );
}

#[test]
fn a_drafted_disc_is_the_frustum() {
    let script = r#"
        describe("frustum", "a disc drafted");
        let d = param("draft", 5.0, #{ min: 0.0, max: 30.0, unit: "deg" });
        let f = frame([1.0, 2.0, 3.0], [0.0, 1.0, 1.0]);
        let c = tapered(f, disc([0.5, -0.5], 4.0), 6.0, d);
        expect(c, #{ check: "clean", faces: 3 });
        show(c);
    "#;
    for draft in [5.0, 20.0] {
        let m = sample(script, &at(&[("draft", Value::Num(draft))]));
        let r1 = 4.0 - 6.0 * fmath::tan(draft * PI / 180.0);
        volume_near(&m, frustum(4.0, r1, 6.0));
        assert_eq!(m.surfaces.get("cone"), Some(&1), "{m:?}");
        assert_eq!(m.surfaces.get("plane"), Some(&2), "{m:?}");
    }
}

#[test]
fn a_disc_broken_in_two_arcs_drafted_is_the_frustum_in_two_cone_faces() {
    // PF6036: SolidCraft sweeps a boss's circle as the two arcs the sketch's lines break it
    // into, so its cone is two faces; the same frustum
    let script = r#"
        describe("frustum", "a disc in two arcs drafted");
        let c = tapered(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), disc([30.0, 0.0], 10.0, [-90.0, 90.0]), 20.0, 5.0);
        expect(c, #{ check: "clean", faces: 4 });
        show(c);
    "#;
    let m = sample(script, &Point::new());
    let r1 = 10.0 - 20.0 * fmath::tan(5.0 * PI / 180.0);
    volume_near(&m, frustum(10.0, r1, 20.0));
    assert_eq!(m.surfaces.get("cone"), Some(&2), "{m:?}");
    assert_eq!(m.surfaces.get("plane"), Some(&2), "{m:?}");
    // the breaks in order and less than a turn apart; else no profile
    for bad in ["[90.0, -90.0]", "[0.0, 360.0]"] {
        let s = script.replace("[-90.0, 90.0]", bad);
        assert!(load(&s, &Point::new()).is_err(), "{bad}");
    }
}

#[test]
fn the_tapered_stadium_and_its_bosses_have_their_closed_form_volumes() {
    let (r0, l, h) = (10.0, 30.0, 10.0);
    let t = fmath::tan(5.0 * PI / 180.0);
    let r1 = r0 - h * t;
    // the section at height z is a disc of radius rho and a 2 rho x L rectangle
    let stadium = frustum(r0, r1, h) + l * h * (r0 + r1);
    let boss = |rise: f64| frustum(r1, r1 - rise * t, rise);
    for (rise, cones) in [
        (0.0, "through"),
        (10.0, "through"),
        (10.0, "above"),
        (20.0, "above"),
    ] {
        let m = sample(
            CASE,
            &at(&[
                ("rise", Value::Num(rise)),
                ("cones", Value::Text(cones.into())),
            ]),
        );
        volume_near(&m, stadium + 2.0 * boss(rise));
    }
}

/// PF6094: the stadium built from its three profiles each drafted on its own is the waist
/// and the two bosses touching only along the bottom arcs (the waist's arc walls flare to
/// R + z t, the cones narrow to R - z t), so 12 faces: the waist's bottom, top and two side
/// walls (planes) and two arc walls (cones), each boss's bottom and cap (planes) and cone.
#[test]
fn the_stadium_in_pieces_is_the_waist_and_the_bosses_apart() {
    let (r0, l, h): (f64, f64, f64) = (10.0, 30.0, 10.0);
    let t = fmath::tan(5.0 * PI / 180.0);
    // the waist's section at height z: the 2 w x L strip less both discs' parts in it,
    // w = R - z t, rho = R + z t; midpoint rule over s = sqrt z, where it is smooth
    let section = |z: f64| {
        let (w, rho) = (r0 - z * t, r0 + z * t);
        let disc = w * (rho * rho - w * w).max(0.0).sqrt() + rho * rho * fmath::asin(w / rho);
        2.0 * w * l - 2.0 * disc
    };
    let n = 20_000;
    let ds = h.sqrt() / f64::from(n);
    let waist: f64 = (0..n)
        .map(|i| {
            let s = (f64::from(i) + 0.5) * ds;
            section(s * s) * 2.0 * s * ds
        })
        .sum();
    for rise in [0.0, 10.0] {
        let m = sample(
            CASE,
            &at(&[
                ("rise", Value::Num(rise)),
                ("construction", Value::Text("pieces".into())),
            ]),
        );
        let boss = frustum(r0, r0 - (h + rise) * t, h + rise);
        volume_near(&m, waist + 2.0 * boss);
        assert_eq!(m.counts.map(|c| c[0]), Some(12), "{m:?}");
        assert_eq!(m.surfaces.get("plane"), Some(&8), "{m:?}");
        assert_eq!(m.surfaces.get("cone"), Some(&4), "{m:?}");
    }
}

#[test]
fn a_stadium_offset_starts_its_line_on_the_circle() {
    let p = Profile::Stadium {
        ends: [[0.0, 0.0], [30.0, 0.0]],
        radius: 10.0,
        offset: 1e-3,
    };
    let pieces = p.pieces().unwrap_or_default();
    assert_eq!(pieces.len(), 4);
    let Some(&Piece::Line { start, end }) = pieces.first() else {
        unreachable!("{pieces:?}")
    };
    assert_eq!(end, [30.0, -10.0]);
    assert_eq!(start[0], 1e-3);
    assert!(
        (fmath::hypot(start[0], start[1]) - 10.0).abs() < 1e-14,
        "{start:?}"
    );
    // the arc about a closes the loop at the line's start, more than half way round
    let Some(&Piece::Arc { end, from, to, .. }) = pieces.last() else {
        unreachable!("{pieces:?}")
    };
    assert_eq!(end, start);
    assert!(to - from > PI && to - from < PI + 1e-3, "{from} {to}");
    let none = Profile::Stadium {
        ends: [[0.0, 0.0], [30.0, 0.0]],
        radius: 10.0,
        offset: 10.0,
    };
    assert!(none.pieces().is_none());
}

/// A rectangle drafted along a frame's x axis (either sense of corners): the section
/// `(a - 2 t z)(b - 2 t z)`, so `V = a b h - t (a + b) h^2 + 4 t^2 h^3 / 3`; 6 planes.
#[test]
fn a_drafted_rectangle_along_x_is_the_frustum_of_a_pyramid() {
    let script = r#"
        describe("block", "a rectangle drafted");
        let turn = choice("turn", "ccw", ["ccw", "cw"]);
        let f = frame([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]];
        if turn == "cw" { corners.reverse(); }
        let b = tapered(f, polygon(corners), 2.0, 10.0);
        expect(b, #{ check: "clean", faces: 6 });
        show(b);
    "#;
    let (a, b, h) = (4.0, 3.0, 2.0);
    let t = fmath::tan(10.0 * PI / 180.0);
    let want = a * b * h - t * (a + b) * h * h + 4.0 * t * t * h * h * h / 3.0;
    for turn in ["ccw", "cw"] {
        let m = sample(script, &at(&[("turn", Value::Text(turn.into()))]));
        volume_near(&m, want);
        assert_eq!(m.surfaces.get("plane"), Some(&6), "{m:?}");
    }
    assert!(
        Profile::Polygon(vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]])
            .pieces()
            .is_none()
    );
}

/// The waist (PF5990), the stadium without its discs: bounded by the lines and by both
/// circles' arcs from outside, those arcs clockwise. Undrafted it is the `2 R L - pi R^2`
/// prism; drafted, the arcs' walls lean away from the circles' centres.
#[test]
fn the_waist_is_the_stadium_without_its_discs() {
    let script = r#"
        describe("block", "the waist undrafted");
        let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let w = tapered(f, waist([0.0, 0.0], [30.0, 0.0], 10.0), 4.0, 0.0);
        expect(w, #{ check: "clean", faces: 6 });
        show(w);
    "#;
    let m = sample(script, &Point::new());
    volume_near(&m, (2.0 * 10.0 * 30.0 - PI * 100.0) * 4.0);
    let w = Profile::Waist {
        ends: [[0.0, 0.0], [30.0, 0.0]],
        radius: 10.0,
        offset: 0.0,
    };
    let pieces = w.pieces().unwrap();
    for p in &pieces {
        if let &Piece::Arc {
            from,
            to,
            clockwise,
            ..
        } = p
        {
            assert!(clockwise && to < from && to >= from - 2.0 * PI, "{p:?}");
        }
    }
    // circles that touch leave no waist
    let touching = Profile::Waist {
        ends: [[0.0, 0.0], [20.0, 0.0]],
        radius: 10.0,
        offset: 0.0,
    };
    assert!(touching.pieces().is_none());
}

/// PF6094 (t2, 1220zzLZ): merged, cones above, halves: circle a's top break is where the
/// drafted right-hand line meets the top's circle, not `offset` along. With u from
/// P = (o, -sqrt(R^2 - o^2)) to (L, -R), n its left normal, c = n.P, s0 = u.P and d = H tan:
/// Q = (c + d) n + s u, s = s0 sqrt(1 - 2 d / (R - c)), x = 0.000955255305 at o = 1e-3 and
/// 5 degrees. At that offset and at 7.46e-5 and 15 degrees, before Fillet1: the break's
/// generator runs up the boss from Q, both its ends on Q's generator to 1e-7 mm, and only one
/// vertex lies within 1e-3 of Q (no stray break beside the joint). After Fillet1 the generator, extended down to the round, on Q's to the zone, and
/// no stray vertex at Q. The face gates met.
#[test]
fn the_raised_halves_break_where_the_drafted_line_meets_the_top() {
    let (r0, l, h): (f64, f64, f64) = (10.0, 30.0, 10.0);
    for (o, draft) in [(1e-3_f64, 5.0_f64), (0.000_074_612_531_254_136_48, 15.0)] {
        let d = h * fmath::tan(draft * PI / 180.0);
        // the line from P = (o, -sqrt(R^2 - o^2)) to (L, -R): its unit u, left normal n
        let un = |o: f64| {
            let p = [o, -((r0 - o) * (r0 + o)).sqrt()];
            let (ux, uy) = (l - p[0], -r0 - p[1]);
            let ul = fmath::hypot(ux, uy);
            let u = [ux / ul, uy / ul];
            (p, u, [-u[1], u[0]])
        };
        let c_at = |o: f64| {
            let (p, _, n) = un(o);
            n[0] * p[0] + n[1] * p[1]
        };
        let s0_at = |o: f64| {
            let (p, u, _) = un(o);
            u[0] * p[0] + u[1] * p[1]
        };
        let q_at = |o: f64, s: f64| {
            let (_, u, n) = un(o);
            let c = c_at(o);
            [(c + d) * n[0] + s * u[0], (c + d) * n[1] + s * u[1], h]
        };
        if o == 1e-3 {
            let s = s0_at(o) * (1.0 - 2.0 * d / (r0 - c_at(o))).sqrt();
            let q = q_at(o, s);
            assert!((q[0] - 0.000_955_255_305).abs() < 1e-12, "{q:?}");
        }
        for fillet1 in ["none", "on"] {
            let s = s0_at(o) * (1.0 - 2.0 * d / (r0 - c_at(o))).sqrt();
            let q = q_at(o, s);
            let point = at(&[
                ("rise", Value::Num(10.0)),
                ("offset", Value::Num(o)),
                ("draft", Value::Num(draft)),
                ("cones", Value::Text("above".into())),
                ("discs", Value::Text("halves".into())),
                ("fillet1", Value::Text(fillet1.into())),
            ]);
            let case = load(CASE, &point).unwrap_or_default();
            let m = sample(CASE, &point);
            assert!(
                m.not_made.is_none() && m.unmet.is_empty(),
                "{o} {fillet1}: {m:?}"
            );
            let body = shown_body(&case, Mode::Sample).unwrap();
            let gap = |v: scx_num::vector3d::Point3| {
                let e = [v.x - q[0], v.y - q[1], v.z - q[2]];
                (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt()
            };
            let near = body.vertices().filter(|v| gap(v.point()) < 1e-3).count();
            let angle = |v: scx_num::vector3d::Point3| fmath::atan2(v.y, v.x);
            let want = fmath::atan2(q[1], q[0]);
            // the break's generator: the edge from the boss's cap (z = H + rise) down the
            // cone near Q's angle, both its ends on Q's generator
            let up = body.edges().find(|e| {
                let (a, b) = (e.start().point(), e.end().point());
                let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
                (hi.z - (h + 10.0)).abs() < 1e-6
                    && lo.z < h + 1e-3
                    && (angle(hi) - want).abs() < 1e-3
                    && fmath::hypot(hi.x, hi.y) < r0
            });
            let up = up.unwrap_or_else(|| panic!("{o} {draft} {fillet1}: no break up the boss"));
            let ends = [up.start().point(), up.end().point()];
            // before the round to 1e-7 mm; after it the round extends the generator down the
            // stadium's end cone to its own end, placed to the zone (1e-5 mm)
            let allow = if fillet1 == "none" { 1e-7 } else { 1e-5 };
            for e in ends {
                assert!(
                    (angle(e) - want).abs() * fmath::hypot(e.x, e.y) < allow,
                    "{o} {draft} {fillet1}: break end {e:?} off Q's generator ({want})"
                );
            }
            if fillet1 == "none" {
                // the joint itself: one vertex near Q, at Q, the break's foot
                assert_eq!(near, 1, "{o} {draft}: vertices near Q");
                let foot = if ends[0].z < ends[1].z {
                    ends[0]
                } else {
                    ends[1]
                };
                assert!(gap(foot) < 1e-7, "{o} {draft}: foot {foot:?}, Q {q:?}");
            } else {
                // the round takes the top's corner at Q: no stray vertex left beside it
                assert!(near <= 1, "{o} {draft}: {near} vertices near Q");
            }
        }
    }
}

/// PF6164: Fillet1 (radius 3) on the merged body with raised halves. The round takes the
/// break's foot Q, so the break's generator runs on down the end cone to the round. At the
/// round's lower end A it passes beside A on the cone, `h` off the wall's plane, and there the
/// round is tangent to the wall and leaves it by `s^2 / 2r`: generator and round cross at
/// `s = sqrt(2 r h)` up the wall, 8.824e-5 mm in height at `o = 1e-3` and 5 degrees, 1.040e-4
/// at 7. At every offset and draft, in both modes: a clean body of 11 faces (the unrounded
/// body's 10 and the round), and the generator ends at that crossing, on Q's generator. Only
/// where it passes A within the blend's tolerance (5e-6; 3.8e-6 at `o = 3e-4` and 5 degrees) it
/// ends at A. So too with the body 2000 along x, where the round's cut turns at its knee just
/// past its first station and not at it (PF7001).
/// Before, it ended at A up to four tolerances off, and wherever `h` was under 1e-9: the body
/// crossed itself at 5 degrees from `o = 8.2e-4`, at 15 from 5e-4.
#[test]
fn fillet1_on_the_raised_halves_keeps_the_break_on_its_generator_at_any_offset() {
    let (r0, l, h): (f64, f64, f64) = (10.0, 30.0, 10.0);
    let points = [
        (3e-4_f64, 5.0, 0.0),
        (5e-4, 5.0, 0.0),
        (8e-4, 5.0, 0.0),
        (8.2e-4, 5.0, 0.0),
        (8.5e-4, 5.0, 0.0),
        (9e-4, 5.0, 0.0),
        (1e-3, 5.0, 0.0),
        (1e-3, 7.0, 0.0),
        (5e-4, 15.0, 0.0),
        (1e-3, 15.0, 0.0),
        (3e-4, 7.0, 0.0),
        (8e-4, 5.0, 2000.0),
        (1e-3, 5.0, 2000.0),
        (1e-3, 7.0, 2000.0),
        (8e-4, 15.0, 2000.0),
    ];
    // the case with every part moved by 2000 along x
    let far = CASE
        .replace("frame([0.0, 0.0, 0.0]", "frame([2000.0, 0.0, 0.0]")
        .replace("frame([0.0, 0.0, H]", "frame([2000.0, 0.0, H]")
        .replace("meeting(body, [L,", "meeting(body, [2000.0 + L,");
    for ((o, draft, x), mode) in points
        .into_iter()
        .flat_map(|p| [Mode::Prove, Mode::Sample].map(|m| (p, m)))
    {
        let d = h * fmath::tan(draft * PI / 180.0);
        let p = [o, -((r0 - o) * (r0 + o)).sqrt()];
        let (ux, uy) = (l - p[0], -r0 - p[1]);
        let ul = fmath::hypot(ux, uy);
        let u = [ux / ul, uy / ul];
        let n = [-u[1], u[0]];
        let c = n[0] * p[0] + n[1] * p[1];
        let s = (u[0] * p[0] + u[1] * p[1]) * (1.0 - 2.0 * d / (r0 - c)).sqrt();
        let q = [(c + d) * n[0] + s * u[0], (c + d) * n[1] + s * u[1]];
        let want = fmath::atan2(q[1], q[0]);
        let point = at(&[
            ("rise", Value::Num(10.0)),
            ("offset", Value::Num(o)),
            ("draft", Value::Num(draft)),
            ("cones", Value::Text("above".into())),
            ("discs", Value::Text("halves".into())),
            ("fillet1", Value::Text("on".into())),
        ]);
        let source = if x == 0.0 { CASE } else { far.as_str() };
        let case = load(source, &point).unwrap_or_default();
        let m = run(&case, &[mode]).modes.into_iter().next().unwrap();
        assert!(
            m.not_made.is_none() && m.unmet.is_empty(),
            "{o} {draft} {x}: {m:?}"
        );
        let body = shown_body(&case, mode).unwrap();
        assert_eq!(body.faces().count(), 11, "{o} {draft} {x}");
        let angle = |v: scx_num::vector3d::Point3| fmath::atan2(v.y, v.x - x);
        // A's height, and the generator's point there off the wall
        let radius = 3.0;
        let (sin, cos) = (
            fmath::sin(draft * PI / 180.0),
            fmath::cos(draft * PI / 180.0),
        );
        let foot = h - radius * cos * cos / (1.0 + sin);
        let slope = sin / cos;
        let rho = r0 - foot * slope;
        let off_wall =
            (rho * (n[0] * fmath::cos(want) + n[1] * fmath::sin(want)) - (c + foot * slope)).abs()
                * cos;
        let crossing = foot + (2.0 * radius * off_wall).sqrt() * cos;
        let up = body
            .edges()
            .find(|e| {
                let (a, b) = (e.start().point(), e.end().point());
                let hi = if a.z > b.z { a } else { b };
                (hi.z - (h + 10.0)).abs() < 1e-6
                    && (angle(hi) - want).abs() < 1e-3
                    && fmath::hypot(hi.x - x, hi.y) < r0
            })
            .unwrap_or_else(|| panic!("{o} {draft} {x}: no break up the boss"));
        let (a, b) = (up.start().point(), up.end().point());
        let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
        let off =
            |e: scx_num::vector3d::Point3| (angle(e) - want).abs() * fmath::hypot(e.x - x, e.y);
        assert!(off(hi) < 1e-7, "{o} {draft} {x}: top {hi:?}");
        if (o, draft) == (3e-4, 5.0) {
            assert!(
                off(lo) < 5.1e-6 && (lo.z - foot).abs() < 1e-6,
                "{o} {draft} {x} {mode:?}: end {lo:?}, {} off Q's generator, A at {foot}",
                off(lo)
            );
        } else {
            assert!(
                off(lo) < 1e-7 && (lo.z - crossing).abs() < 1e-6,
                "{o} {draft} {x} {mode:?}: end {lo:?}, {} off Q's generator, crossing at {crossing}",
                off(lo)
            );
            // the cut from A to that crossing, a chord where the cut bows no farther from it
            // than the tolerance: on both surfaces, proved so in Prove and owed so in Sample
            let chord = body
                .edges()
                .filter(|e| e.id() != up.id())
                .find(|e| {
                    let ends = [e.start().point(), e.end().point()];
                    ends.contains(&lo) && ends.iter().any(|p| (p.z - foot).abs() < 1e-6)
                })
                .unwrap_or_else(|| panic!("{o} {draft} {x}: no cut from A"));
            let basis = chord.accuracy().map(|r| r.basis);
            let as_owed = match (mode, basis) {
                (Mode::Prove, Some(Basis::Certified(c))) => c.claim == Claim::CurveOnSurfaces,
                (_, Some(Basis::Deferred { owed })) => owed == Owed::RibOnSurfaces,
                _ => false,
            };
            assert!(as_owed, "{o} {draft} {x} {mode:?}: {basis:?}");
        }
    }
}

/// The arc polygon (`cylinder_out_of_nowhere`'s one-face nose): lines closed by a three-point
/// arc. The D of a 30 x 40 rectangle and a half disc r 10 on its left side, its area
/// `1200 + 50 pi`, both as given and run backwards; the arc one piece, counter-clockwise on a
/// bulge (convex) and clockwise on a bite (concave); three points on a line make no region.
#[test]
fn an_arc_polygon_closes_its_lines_with_a_three_point_arc() {
    let script = r#"
        describe("block", "a D extruded");
        let turn = choice("turn", "ccw", ["ccw", "cw", "bite"]);
        let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let p = if turn == "ccw" {
            arc_polygon([[10.0, 0.0], [40.0, 0.0], [40.0, 40.0], [10.0, 40.0], [10.0, 20.0]], [0.0, 10.0])
        } else if turn == "cw" {
            arc_polygon([[10.0, 20.0], [10.0, 40.0], [40.0, 40.0], [40.0, 0.0], [10.0, 0.0]], [0.0, 10.0])
        } else {
            arc_polygon([[10.0, 0.0], [40.0, 0.0], [40.0, 40.0], [10.0, 40.0], [10.0, 20.0]], [20.0, 10.0])
        };
        let d = tapered(f, p, 2.0, 0.0);
        expect(d, #{ check: "clean" });
        show(d);
    "#;
    for (turn, area) in [
        ("ccw", 1200.0 + 50.0 * PI),
        ("cw", 1200.0 + 50.0 * PI),
        ("bite", 1200.0 - 50.0 * PI),
    ] {
        let m = sample(script, &at(&[("turn", Value::Text(turn.into()))]));
        volume_near(&m, area * 2.0);
        assert_eq!(m.surfaces.get("cylinder"), Some(&1), "{turn}: {m:?}");
    }
    let d = Profile::ArcPolygon {
        corners: vec![
            [10.0, 0.0],
            [40.0, 0.0],
            [40.0, 40.0],
            [10.0, 40.0],
            [10.0, 20.0],
        ],
        through: [0.0, 10.0],
    };
    let pieces = d.pieces().unwrap();
    assert_eq!(pieces.len(), 5);
    let Some(&Piece::Arc {
        centre,
        radius,
        from,
        to,
        clockwise,
        ..
    }) = pieces.last()
    else {
        panic!("{pieces:?}");
    };
    assert!(!clockwise && (to - from - PI).abs() < 1e-12, "{from} {to}");
    assert!((centre[0] - 10.0).abs() < 1e-12 && (centre[1] - 10.0).abs() < 1e-12);
    assert!((radius - 10.0).abs() < 1e-12);
    let straight = Profile::ArcPolygon {
        corners: vec![[10.0, 0.0], [40.0, 0.0], [40.0, 40.0], [10.0, 40.0]],
        through: [10.0, 20.0],
    };
    assert!(straight.pieces().is_none());
}

/// The arc polygon's circle does not depend on where the sketch's origin is (t2 zzMQ): the D
/// translated by (3e7, 3e7) keeps its semicircle, centre and radius; run backwards it is the
/// same outline; and three points near (1e6, 1e6) give an arc whose ends both lie on the
/// circle its centre, radius and angles describe (the pin rebuilds the arc from those).
#[test]
fn an_arc_polygon_is_the_same_wherever_it_is_drawn() {
    let arc_of = |p: &Profile| -> ([f64; 2], f64, f64, f64, [f64; 2], [f64; 2]) {
        let pieces = p.pieces().unwrap();
        let arcs: Vec<_> = pieces
            .iter()
            .filter_map(|q| match *q {
                Piece::Arc {
                    centre,
                    radius,
                    from,
                    to,
                    start,
                    end,
                    ..
                } => Some((centre, radius, from, to, start, end)),
                _ => None,
            })
            .collect();
        assert_eq!(arcs.len(), 1, "{pieces:?}");
        arcs[0]
    };
    let d = |o: f64, reversed: bool| {
        let mut corners = vec![
            [10.0, 0.0],
            [40.0, 0.0],
            [40.0, 40.0],
            [10.0, 40.0],
            [10.0, 20.0],
        ];
        let through = [0.0 + o, 10.0 + o];
        if reversed {
            // the same outline from the arc's other end: corners backwards, the arc 0 -> 20
            corners.reverse();
        }
        for c in &mut corners {
            *c = [c[0] + o, c[1] + o];
        }
        Profile::ArcPolygon { corners, through }
    };
    for o in [0.0, 30_000_000.0] {
        for reversed in [false, true] {
            let (centre, radius, from, to, start, end) = arc_of(&d(o, reversed));
            assert!(
                (centre[0] - (10.0 + o)).abs() < 1e-6 && (centre[1] - (10.0 + o)).abs() < 1e-6,
                "{o} {reversed}: {centre:?}"
            );
            assert!((radius - 10.0).abs() < 1e-6, "{o} {reversed}: {radius}");
            assert!(
                ((to - from).abs() - PI).abs() < 1e-6,
                "{o} {reversed}: {from} {to}"
            );
            for q in [start, end] {
                let r = fmath::hypot(q[0] - centre[0], q[1] - centre[1]);
                assert!((r - radius).abs() < 1e-6, "{o} {reversed}: {q:?} {r}");
            }
        }
    }
    let near = Profile::ArcPolygon {
        corners: vec![[1_000_001.1, 1_000_000.0], [1_000_001.1, 1_000_002.2]],
        through: [1_000_000.0, 1_000_001.1],
    };
    let (centre, radius, from, to, start, end) = arc_of(&near);
    // the arc runs from the last corner to the first; the pin's ends, rebuilt from the
    // centre, radius and angles, are scx's ends to well inside a zone (1e-5)
    for (t, q) in [(from, start), (to, end)] {
        let r = fmath::hypot(q[0] - centre[0], q[1] - centre[1]);
        assert!((r - radius).abs() < 1e-9, "{q:?}: {r} against {radius}");
        let p = [
            centre[0] + radius * fmath::cos(t),
            centre[1] + radius * fmath::sin(t),
        ];
        let gap = fmath::hypot(p[0] - q[0], p[1] - q[1]);
        assert!(gap < 1e-9, "{t}: {p:?} against {q:?}");
    }
}

/// Twice the signed area `profile`'s pieces enclose (lines and cubics only): `∮ x dy - y dx`,
/// on a cubic a polynomial of degree 5 in its parameter, so three Gauss points give it exactly.
fn twice_area(pieces: &[Piece]) -> f64 {
    let gauss = [
        (0.5 - 0.5 * f64::sqrt(0.6), 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + 0.5 * f64::sqrt(0.6), 5.0 / 18.0),
    ];
    pieces
        .iter()
        .map(|p| match *p {
            Piece::Line { start: a, end: b } => a[0] * b[1] - b[0] * a[1],
            Piece::Cubic { start, c1, c2, end } => gauss
                .iter()
                .map(|&(s, w)| {
                    let r = 1.0 - s;
                    let (b0, b1, b2, b3) = (r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s);
                    let (d0, d1, d2) = (3.0 * r * r, 6.0 * r * s, 3.0 * s * s);
                    let at = |i: usize| b0 * start[i] + b1 * c1[i] + b2 * c2[i] + b3 * end[i];
                    let rate = |i: usize| {
                        d0 * (c1[i] - start[i]) + d1 * (c2[i] - c1[i]) + d2 * (end[i] - c2[i])
                    };
                    w * (at(0) * rate(1) - at(1) * rate(0))
                })
                .sum(),
            _ => panic!("{p:?}"),
        })
        .sum()
}

/// The spline polygon (`cylinder_out_of_nowhere`'s fitted-spline nose): lines closed by the
/// natural cubic spline through the points. Through three points of a half disc r 10 on the
/// D's left side: one cubic per gap, from the last corner to the first; run backwards the
/// same outline; the extruded volume is the pieces' own area (Green's theorem) times the
/// height; no point to pass through makes no region.
#[test]
fn a_spline_polygon_closes_its_lines_with_a_fitted_spline() {
    let script = r#"
        describe("block", "a spline D extruded");
        let turn = choice("turn", "ccw", ["ccw", "cw"]);
        let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let r = sqrt(50.0);
        let pts = [[10.0 - r, 10.0 + r], [0.0, 10.0], [10.0 - r, 10.0 - r]];
        let p = if turn == "ccw" {
            spline_polygon([[10.0, 0.0], [40.0, 0.0], [40.0, 40.0], [10.0, 40.0], [10.0, 20.0]], pts)
        } else {
            spline_polygon([[10.0, 20.0], [10.0, 40.0], [40.0, 40.0], [40.0, 0.0], [10.0, 0.0]],
                           [pts[2], pts[1], pts[0]])
        };
        let d = tapered(f, p, 2.0, 0.0);
        expect(d, #{ check: "clean" });
        show(d);
    "#;
    let r = f64::sqrt(50.0);
    let pts = vec![[10.0 - r, 10.0 + r], [0.0, 10.0], [10.0 - r, 10.0 - r]];
    let d = Profile::SplinePolygon {
        corners: vec![
            [10.0, 0.0],
            [40.0, 0.0],
            [40.0, 40.0],
            [10.0, 40.0],
            [10.0, 20.0],
        ],
        through: pts.clone(),
    };
    let pieces = d.pieces().unwrap();
    assert_eq!(pieces.len(), 4 + 4, "{pieces:?}");
    let Some(&Piece::Cubic { start, .. }) = pieces.get(4) else {
        panic!("{pieces:?}");
    };
    let Some(&Piece::Cubic { end, .. }) = pieces.last() else {
        panic!("{pieces:?}");
    };
    assert_eq!((start, end), ([10.0, 20.0], [10.0, 0.0]));
    let area = twice_area(&pieces) / 2.0;
    // the independent target (t2 1221zzOJ): the five points have equal chords, so in unit
    // span coordinates the natural second derivatives solve M0 = M4 = 0,
    // M(i-1) + 4 Mi + M(i+1) = 6 (P(i-1) - 2 Pi + P(i+1)); x dy integrated about (10, 10) with
    // the rectangle gives 1354.361548887079 mm2
    let expected = (15_970.0 + 2_115.0 * f64::sqrt(2.0)) / 14.0;
    assert!((area - expected).abs() < 1e-9, "area {area}");
    // sanity only: a little inside the D of the arc polygon (1200 + 50 pi), never equal to it
    let d_area = 1200.0 + 50.0 * PI;
    assert!(area < d_area && area > 0.99 * d_area, "area {area}");
    for turn in ["ccw", "cw"] {
        let m = sample(script, &at(&[("turn", Value::Text(turn.into()))]));
        volume_near(&m, area * 2.0);
    }
    let backwards = Profile::SplinePolygon {
        corners: vec![
            [10.0, 20.0],
            [10.0, 40.0],
            [40.0, 40.0],
            [40.0, 0.0],
            [10.0, 0.0],
        ],
        through: pts.into_iter().rev().collect(),
    };
    let back = backwards.pieces().unwrap();
    let back_area = twice_area(&back) / 2.0;
    assert!(
        (back_area - expected).abs() < 1e-9,
        "reversed area {back_area}"
    );
    let bare = Profile::SplinePolygon {
        corners: vec![[10.0, 0.0], [40.0, 0.0], [40.0, 40.0], [10.0, 40.0]],
        through: vec![],
    };
    assert!(bare.pieces().is_none());
}

/// The closed spline (PF7687, `acid_2_spline_tray`'s outline): one cubic a span, the same solid
/// whichever way the points run, points on one line making no region.
#[test]
fn a_closed_spline_is_the_smooth_loop_through_its_points() {
    let script = r#"
        describe("tray", "a closed spline extruded");
        let turn = choice("turn", "ccw", ["ccw", "cw"]);
        let p = [[60.0, 0.0], [42.0, 30.0], [0.0, 40.0], [-42.0, 30.0],
                 [-60.0, 0.0], [-42.0, -28.0], [0.0, -35.0], [42.0, -28.0]];
        if turn == "cw" { p.reverse(); }
        let d = tapered(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), closed_spline(p), 2.0, 0.0);
        expect(d, #{ check: "clean" });
        show(d);
    "#;
    // the outline's area worked out apart from the kernel: the periodic second derivatives over
    // the chord lengths solved, x dy - y dx integrated along the eight spans by Simpson's rule
    let area = 7_371.152_744_127_4;
    for turn in ["ccw", "cw"] {
        let m = sample(script, &at(&[("turn", Value::Text(turn.into()))]));
        volume_near(&m, area * 2.0);
        // the caps and one wall: the spans are one curve
        assert_eq!(m.counts.map(|c| c[0]), Some(3));
    }
    let through = vec![[60.0, 0.0], [42.0, 30.0], [0.0, 40.0], [-42.0, 30.0]];
    assert_eq!(
        Profile::ClosedSpline { through }.pieces().map(|p| p.len()),
        Some(4)
    );
    let through = vec![[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]];
    assert!(Profile::ClosedSpline { through }.pieces().is_none());
}

/// The loop of one Bezier curve (PF9589, `edge_of_one_face`'s outlines): three faces, one wall that
/// closes on itself at a corner, the area the curve's own integral, either way round; and what is
/// no such loop is refused by the script.
#[test]
fn a_bezier_loop_is_one_wall_that_meets_itself_at_a_corner() {
    let script = |control: &str| {
        format!(
            r#"
            describe("loop", "one Bezier curve extruded");
            let d = extruded(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), bezier_loop({control}), 2.0);
            expect(d, #{{ check: "clean", faces: 3, edges: 3, vertices: 2 }});
            show(d);
        "#
        )
    };
    // half the integral of x dy - y dx: 400 / 7 for the quartic lobe, 9 for the cubic
    // (3/20 of its two inner controls' cross product)
    for (control, area) in [
        (
            "[[0, 0], [0, -10], [30, 30], [-10, 0], [0, 0]]",
            400.0 / 7.0,
        ),
        (
            "[[0, 0], [-10, 0], [30, 30], [0, -10], [0, 0]]",
            400.0 / 7.0,
        ),
        ("[[0, 0], [10, -3], [10, 3], [0, 0]]", 9.0),
    ] {
        let m = sample(&script(control), &at(&[]));
        volume_near(&m, area * 2.0);
        assert_eq!(m.counts.map(|c| c[0]), Some(3), "{control}");
    }
    // cut at its middle: two walls, the same solid
    let cut = script("[[0, 0], [10, -3], [10, 3], [0, 0]], [0.5]").replace(
        "faces: 3, edges: 3, vertices: 2",
        "faces: 4, edges: 6, vertices: 4",
    );
    let m = sample(&cut, &at(&[]));
    volume_near(&m, 18.0);
    assert_eq!(m.counts.map(|c| c[0]), Some(4));
    for bad in [
        "[[0, 0], [10, 0], [0, 0]]",
        "[[0, 0], [10, -3], [10, 3], [0, 1]]",
        "[[0, 0], [10, -3, 1], [10, 3], [0, 0]]",
        "[[0, 0], [10, -3], [10, 3], [0, 0]], [0.5, 0.5]",
        "[[0, 0], [10, -3], [10, 3], [0, 0]], [1.0]",
    ] {
        assert!(load(&script(bad), &at(&[])).is_err(), "{bad}");
    }
    // the cubic written in higher degrees, cut: the same solid at nine, the most a profile's curve
    // has, and refused by the script at ten
    let mut row = vec![[0.0, 0.0], [10.0, -3.0], [10.0, 3.0], [0.0, 0.0]];
    while row.len() < 11 {
        let n = row.len() as f64;
        let mut up = vec![[0.0, 0.0]];
        for (i, w) in row.windows(2).enumerate() {
            let ([a, b], t) = ([w[0], w[1]], (i + 1) as f64 / n);
            up.push([0, 1].map(|k| a[k] * t + b[k] * (1.0 - t)));
        }
        up.push([0.0, 0.0]);
        row = up;
        let cut = cut.replace("[[0, 0], [10, -3], [10, 3], [0, 0]]", &format!("{row:?}"));
        match row.len() {
            10 => volume_near(&sample(&cut, &at(&[])), 18.0),
            11 => {
                let e = load(&cut, &at(&[])).err().map(|e| e.to_string());
                assert!(e.is_some_and(|e| e.contains("4 to 10 points")));
            }
            _ => {}
        }
    }
}

/// PF7162: Fillet1 on the NURBS twin of the body with raised halves (every surface its net). The
/// end faces' nets end at the break, so the round's cut at the far end runs on the net
/// continued past its side, from a tangent end: taken from a trace it kept a knee tighter than
/// the check allows, or stalled there and was refused. The twin has the exact body's faces and
/// volume in both modes, with nothing found by the full check.
#[test]
fn fillet1_on_the_nurbs_twin_is_the_exact_body() {
    let points = [
        (5e-4, 5.0, true),
        (1e-3, 5.0, true),
        (1e-3, 7.0, true),
        (5e-4, 15.0, true),
        // the check leaves the round undecided against the end faces beside it there
        (3e-4, 5.0, false),
    ];
    for ((o, draft, decided), mode) in points
        .into_iter()
        .flat_map(|p| [Mode::Prove, Mode::Sample].map(|m| (p, m)))
    {
        let made = |nurbs: &str| {
            let point = at(&[
                ("rise", Value::Num(10.0)),
                ("offset", Value::Num(o)),
                ("draft", Value::Num(draft)),
                ("cones", Value::Text("above".into())),
                ("discs", Value::Text("halves".into())),
                ("fillet1", Value::Text("on".into())),
                ("nurbs", Value::Text(nurbs.into())),
            ]);
            let case = load(CASE, &point).unwrap_or_default();
            run(&case, &[mode]).modes.into_iter().next().unwrap()
        };
        let (exact, twin) = (made("off"), made("on"));
        let what = format!("{o} {draft} {mode:?}: {twin:?}");
        assert!(twin.not_made.is_none(), "{what}");
        assert!(twin.findings.is_empty(), "{what}");
        assert!(!decided || twin.undecided == 0, "{what}");
        assert_eq!(twin.counts.map(|c| c[0]), Some(11), "{what}");
        let volume = |m: &ModeReport| m.volume.map_or(f64::NAN, |(v, _)| v);
        let (v, want) = (volume(&twin), volume(&exact));
        assert!((v - want).abs() <= 1e-8 * want, "{want}, {what}");
    }
}
