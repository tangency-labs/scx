// Written for solidcorex. Apache-2.0.
//! The lab's sweeps (PF6366, `scx_lab::swept`) on the case `twisted_star_sweeps` (Brett's user
//! case 19): the star section's area in closed form; the straight and arc sweeps against
//! `V = A L (1 + s + s^2)/3` and Pappus; `sweep_edges` and its filters picking the design's 16
//! edges along the path (4 tips, 8 roots, 4 hole corners) and 16 on each cap; and the rounds on
//! the edges along a twisted straight path against the screw-invariant slice derivation below.

#![allow(clippy::disallowed_methods)] // the closed forms are the test's own reference

use scx_lab::case::{Node, Value};
use scx_lab::run::{Mode, ModeReport, blend_targets, run, run_mode_body};
use scx_lab::{Point, load};
use scx_num::vector3d::Point3;

const CASE: &str = include_str!("../cases/twisted_star_sweeps.rhai");
const PI: f64 = core::f64::consts::PI;

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

fn num(x: f64) -> Value {
    Value::Num(x)
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// `CASE` at `point` under Sample: the shown body's report.
fn sample(point: &Point) -> ModeReport {
    let case = load(CASE, point).unwrap_or_default();
    let r = run(&case, &[Mode::Sample]);
    r.modes.into_iter().next().unwrap_or_else(|| unreachable!())
}

fn volume(m: &ModeReport) -> f64 {
    m.volume.map_or(f64::NAN, |(v, _)| v)
}

/// The design's star (t 10, w 2, rc 6): the lens arcs' radius `R` and centre offset `c`, the
/// root `(yi, -xi)` and the hole corner `(sg, sg)`.
struct Star {
    t: f64,
    rc: f64,
    big: f64,
    c: f64,
    xi: f64,
    yi: f64,
    sg: f64,
}

fn star(t: f64, w: f64, rc: f64) -> Star {
    let big = (t * t + w * w) / (2.0 * w);
    let c = big - w;
    let xi = (c * c + rc * rc - big * big) / (2.0 * c);
    Star {
        t,
        rc,
        big,
        c,
        xi,
        yi: (rc * rc - xi * xi).sqrt(),
        sg: (-c + (2.0 * big * big - c * c).sqrt()) / 2.0,
    }
}

/// The area of the minor segment of a circle of radius `r` over a chord `chord`.
fn segment(r: f64, chord: f64) -> f64 {
    let th = 2.0 * (chord / (2.0 * r)).asin();
    r * r * (th - th.sin()) / 2.0
}

/// The section's area: the disc, four spikes beyond it (the triangle tip / root / root with the
/// two lens segments added and the disc's segment taken off), less the middle hole (a square of
/// side 2 sg with four lens segments).
fn section_area(s: &Star) -> f64 {
    let (tip, up, lo) = ([s.t, 0.0], [s.yi, -s.xi], [s.yi, s.xi]);
    let tri =
        ((up[0] - tip[0]) * (lo[1] - tip[1]) - (lo[0] - tip[0]) * (up[1] - tip[1])).abs() / 2.0;
    let side = (up[0] - tip[0]).hypot(up[1] - tip[1]);
    let spike = tri + 2.0 * segment(s.big, side) - segment(s.rc, 2.0 * s.xi.abs());
    let middle = (2.0 * s.sg).powi(2) + 4.0 * segment(s.big, 2.0 * s.sg);
    PI * s.rc * s.rc + 4.0 * spike - middle
}

#[test]
fn the_star_section_area_is_the_closed_form() {
    let s = star(10.0, 2.0, 6.0);
    let a = section_area(&s);
    // the root lies on both the disc and the lens arc about (0, -c); the hole corner on two
    // lens arcs; the tip on both lens arcs
    assert!((s.yi.hypot(s.xi) - 6.0).abs() < 1e-12);
    assert!((s.yi.hypot(-s.xi + s.c) - s.big).abs() < 1e-12);
    assert!((s.sg.hypot(s.sg + s.c) - s.big).abs() < 1e-12);
    assert!((10f64.hypot(s.c) - s.big).abs() < 1e-12);
    assert!((a - 120.677_966_735).abs() < 1e-8, "{a}");
}

#[test]
fn a_straight_sweep_is_a_l_at_any_twist_and_scaled_by_the_frustum_law() {
    let a = section_area(&star(10.0, 2.0, 6.0));
    for (twist, scale) in [(0.0, 2.0), (90.0, 1.0)] {
        let m = sample(&at(&[
            ("edges", text("none")),
            ("twist", num(twist)),
            ("scale", num(scale)),
        ]));
        let want = a * 10.0 * (1.0 + scale + scale * scale) / 3.0;
        let v = volume(&m);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "twist {twist} scale {scale}: {v} against {want} ({:?})",
            m.not_made
        );
        assert_eq!(
            m.counts.map(|c| c[0]),
            Some(18),
            "twist {twist} scale {scale}"
        );
        assert!(m.unmet.is_empty(), "{:?}", m.unmet);
    }
}

#[test]
fn an_arc_sweep_is_pappus() {
    let a = section_area(&star(10.0, 2.0, 6.0));
    for (rp, twist) in [(30.0, 0.0), (15.0, 90.0)] {
        let m = sample(&at(&[
            ("edges", text("none")),
            ("path", text("arc")),
            ("rp", num(rp)),
            ("twist", num(twist)),
        ]));
        let want = a * rp * PI / 2.0;
        let v = volume(&m);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "rp {rp} twist {twist}: {v} against {want} ({:?})",
            m.not_made
        );
    }
}

/// A tip on the bend's axis (rp 10, PF6370): its two walls close to one vertex there, so the
/// body has an edge and a vertex less than the clear bend's, Pappus's volume, and no finding,
/// proved and sampled.
/// The pin counts 47 edges: here each of the tip's two walls also has its side closed to the
/// pole, an edge of no length.
#[test]
fn a_tip_on_the_arcs_axis_turns_in_place() {
    let want = section_area(&star(10.0, 2.0, 6.0)) * 10.0 * PI / 2.0;
    let point = at(&[
        ("edges", text("none")),
        ("path", text("arc")),
        ("rp", num(10.0)),
    ]);
    let r = run(
        &load(CASE, &point).unwrap_or_default(),
        &[Mode::Sample, Mode::Prove],
    );
    assert_eq!(r.modes.len(), 2);
    for m in &r.modes {
        let v = volume(m);
        assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}: {m:?}");
        assert_eq!(m.counts, Some([18, 49, 31]), "{m:?}");
        assert!(
            m.unmet.is_empty() && m.findings.is_empty() && m.undecided == 0,
            "{m:?}"
        );
    }
}

/// One lens leaning on the bow (R19d, PF6369): it reaches 10 where the bow bends to a radius of
/// 6.25, so its sections turn back at the tip, but its walls keep clear of each other. The body
/// is what they enclose, V = A L cos(lean) = 538.918367, as the pin's. One wall a side, as the
/// pin's (4 faces): its two arcs are one curve (PF7381), and none is cut half way, where the
/// bow's curvature does not jump.
#[test]
fn a_lens_that_turns_back_on_the_bow_builds() {
    for nurbs in ["off", "on"] {
        let point = at(&[
            ("edges", text("none")),
            ("path", text("spline")),
            ("section", text("lens")),
            ("nurbs", text(nurbs)),
        ]);
        let r = run(
            &load(CASE, &point).unwrap_or_default(),
            &[Mode::Sample, Mode::Prove],
        );
        assert_eq!(r.modes.len(), 2);
        for m in &r.modes {
            let v = volume(m);
            assert!((v - 538.918_367).abs() <= 1e-4, "{v}: {m:?}");
            assert_eq!(m.counts, Some([4, 6, 4]), "{m:?}");
            assert!(
                m.unmet.is_empty() && m.findings.is_empty() && m.undecided == 0,
                "{m:?}"
            );
        }
    }
}

/// Past the bend's axis (rp 9 under tips at 10) the untwisted sweep is the swept set, the tip's
/// far part on the axis's other side, not the plain Pappus figure (docs/12
/// `controlled-sweep-past-arc-axis`); twisted, the walls cross and scx refuses.
#[test]
fn a_section_past_the_arcs_axis_is_the_swept_set_or_refused() {
    let s = star(10.0, 2.0, 6.0);
    let n = 2000;
    let h = 1.0 / f64::from(n);
    // the first moment of the tip past the axis, by Simpson
    let f = |i: i32| {
        let x = 9.0 + h * f64::from(i);
        (x - 9.0) * 2.0 * ((s.big * s.big - x * x).sqrt() - s.c)
    };
    let m = h / 3.0
        * (0..=n)
            .map(|i| {
                f(i) * if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                }
            })
            .sum::<f64>();
    let want = section_area(&s) * 9.0 * PI / 2.0 + PI * m;
    let arc = |twist: f64| {
        sample(&at(&[
            ("edges", text("none")),
            ("path", text("arc")),
            ("rp", num(9.0)),
            ("twist", num(twist)),
        ]))
    };
    let flat = arc(0.0);
    let v = volume(&flat);
    assert!((v - want).abs() <= 1e-6, "{v} against {want}");
    assert!(flat.unmet.is_empty(), "{:?}", flat.unmet);
    let twisted = arc(90.0);
    let name = twisted.not_made.map(|e| e.name);
    assert_eq!(name.as_deref(), Some("tight_arc"));
}

/// The helix as the drawn 3D spline through its points (PF6371): the spline leaves the origin
/// along its first chord, 1.79 degrees off the profile's normal, and the profile is carried
/// rigidly from where it lies, so V = A L cos(lean). Its walls turn by about 0.06 degrees at
/// the fit points between, no edge; at the first and the last inner one, beside the end spans
/// that bend up to twice as hard, they crease by degrees: 3 walls a side and 2 caps, not a wall a
/// span. An eighth of a turn, 12 spans, and the one lens of four arcs, which meets the hard end
/// spans as the design's half turn of the whole star does (50 faces, 770 before): that is the
/// point `helix_fitted`.
#[test]
fn a_fitted_helix_is_cut_only_where_its_walls_crease() {
    let (rh, c) = (20.0_f64, 40.0 / (2.0 * PI));
    let s = rh.hypot(c);
    let n = 12_u32;
    let fit: Vec<_> = (0..=n)
        .map(|i| {
            let th = 0.25 * PI * f64::from(i) / f64::from(n);
            Point3::new(
                rh * th.cos() - rh,
                (c * rh * th.sin() - rh * c * th) / s,
                (rh * rh * th.sin() + c * c * th) / s,
            )
        })
        .collect();
    // the drawn spline's length by fine chords, its lean by its first chord
    let length: f64 = scx_paths::catmull_rom::beziers(&fit)
        .unwrap_or_default()
        .into_iter()
        .filter_map(scx_paths::SpaceBezier::cubic)
        .map(|b| {
            let m = 4000_u32;
            let at = |k: u32| b.point(f64::from(k) / f64::from(m));
            (0..m)
                .filter_map(|k| Some(at(k)?.distance(at(k + 1)?)))
                .sum::<f64>()
        })
        .sum();
    let first = fit[1] - fit[0];
    // the lens: two caps of the circle of radius 26 through its tips, 10 out and 2 up
    let half = (10.0_f64 / 26.0).asin();
    let area = 2.0 * 26.0 * 26.0 * (half - half.sin() * half.cos());
    let want = area * length * first.z / first.length();
    for nurbs in ["off", "on"] {
        let point = at(&[
            ("edges", text("none")),
            ("path", text("helix_fit")),
            ("turns", num(0.125)),
            ("section", text("lens")),
            ("nurbs", text(nurbs)),
        ]);
        let r = run(
            &load(CASE, &point).unwrap_or_default(),
            &[Mode::Sample, Mode::Prove],
        );
        assert_eq!(r.modes.len(), 2);
        for m in &r.modes {
            let v = volume(m);
            assert!((v - want).abs() <= 3e-4, "{v} against {want}: {m:?}");
            assert_eq!(m.counts.map(|c| c[0]), Some(8), "{m:?}");
            assert!(
                m.unmet.is_empty() && m.findings.is_empty() && m.undecided == 0,
                "{m:?}"
            );
        }
    }
}

/// The node the case shows when it rounds: its last.
fn blend_node(point: &Point) -> (scx_lab::Case, usize) {
    let case = load(CASE, point).unwrap_or_default();
    let n = case.nodes.len() - 1;
    assert!(matches!(case.nodes.get(n), Some(Node::Blend { .. })));
    (case, n)
}

#[test]
fn sweep_edges_pick_the_tips_roots_hole_corners_and_caps() {
    for (edges, count) in [
        ("tips", 4),
        ("roots", 8),
        ("holes", 4),
        ("along", 16),
        ("cap1", 16),
        ("caps", 32),
        ("root_vertex", 3),
        ("hole_vertex", 3),
        ("all", 48),
    ] {
        let (case, n) = blend_node(&at(&[("edges", text(edges)), ("twist", num(90.0))]));
        let (body, picked) =
            blend_targets(&case, n, Mode::Sample).unwrap_or_else(|e| panic!("{edges}: {e:?}"));
        assert_eq!(picked.len(), count, "{edges}");
        for e in picked {
            let mid = scx_bodyq::edge_middle(&body, e).unwrap_or_else(|| unreachable!());
            let r = mid.x.hypot(mid.y);
            let z = mid.z;
            match edges {
                // a tip at r 10, a root at rc 6, a hole corner at r 2.727 (all at mid-height)
                "tips" => assert!((r - 10.0).abs() < 1e-6 && (z - 5.0).abs() < 1e-6, "{mid:?}"),
                "roots" => assert!((r - 6.0).abs() < 1e-6, "{mid:?}"),
                "holes" => assert!(
                    (r - 2.0 * star(10.0, 2.0, 6.0).sg.abs() / 2f64.sqrt()).abs() < 1e-6,
                    "{mid:?}"
                ),
                "cap1" => assert!((z - 10.0).abs() < 1e-6, "{mid:?}"),
                _ => {}
            }
        }
    }
}

/// Which edges each selection takes where the section reaches the bend's axis (PF7090): every
/// corner still sweeps its one edge, the tip past the axis (rp 9) on the other side of it, but
/// the tip on the axis (rp 10), which turns in place. The caps' two rims past the axis are cut
/// there: the two walls at the tip each have an edge more on each cap, and the edge between the
/// two caps along the axis is neither cap's.
#[test]
fn sweep_edges_are_named_past_the_bends_axis() {
    for (rp, tips, cap) in [(9.0, 4, 18), (10.0, 3, 16), (12.0, 4, 16), (30.0, 4, 16)] {
        for (edges, count) in [
            ("tips", tips),
            ("roots", 8),
            ("holes", 4),
            ("along", 12 + tips),
            ("cap1", cap),
            ("caps", 2 * cap),
            ("root_vertex", 3),
            ("hole_vertex", 3),
            ("all", 12 + tips + 2 * cap),
        ] {
            let (case, n) = blend_node(&at(&[
                ("edges", text(edges)),
                ("path", text("arc")),
                ("rp", num(rp)),
            ]));
            let (body, picked) = blend_targets(&case, n, Mode::Sample)
                .unwrap_or_else(|e| panic!("rp {rp} {edges}: {e:?}"));
            assert_eq!(picked.len(), count, "rp {rp} {edges}");
            for e in picked {
                // the bend's axis is the line x = rp, z = 0; halfway round, a corner at x stands
                // rp - x from it on the diagonal of the first quarter
                let mid = scx_bodyq::edge_middle(&body, e).unwrap_or_else(|| unreachable!());
                let (x, z) = (rp - mid.x, mid.z);
                match edges {
                    "tips" | "roots" | "holes" | "along" => {
                        assert!((x - z).abs() < 1e-6, "rp {rp} {edges}: {mid:?}");
                        let r = (rp - x.signum() * x.hypot(z)).hypot(mid.y);
                        let want = match edges {
                            "tips" => 10.0,
                            "roots" => 6.0,
                            "holes" => star(10.0, 2.0, 6.0).sg.abs() * 2f64.sqrt(),
                            _ => continue,
                        };
                        assert!((r - want).abs() < 1e-6, "rp {rp} {edges}: {mid:?}");
                    }
                    // the end section, a quarter round: the plane x = rp
                    "cap1" => assert!(x.abs() < 1e-6, "rp {rp}: {mid:?}"),
                    _ => {}
                }
            }
        }
    }
}

/// A half turn lays the end section in the start's plane, on the far side of the bend's axis
/// x = rp (PF7090): clear of the axis (rp 12), and with the tip on it (rp 10), a corner of both
/// sections that names neither cap.
#[test]
fn a_half_turn_s_caps_are_told_apart_by_the_corners_that_move() {
    for (rp, along) in [(10.0, 15), (12.0, 16)] {
        for (edges, count) in [
            ("cap1", 16),
            ("caps", 32),
            ("along", along),
            ("root_vertex", 3),
            ("hole_vertex", 3),
        ] {
            let (case, n) = blend_node(&at(&[
                ("edges", text(edges)),
                ("path", text("arc")),
                ("rp", num(rp)),
                ("ang", num(180.0)),
            ]));
            let (body, picked) = blend_targets(&case, n, Mode::Sample)
                .unwrap_or_else(|e| panic!("rp {rp} {edges}: {e:?}"));
            assert_eq!(picked.len(), count, "rp {rp} {edges}");
            let mids: Vec<_> = picked
                .iter()
                .map(|&e| scx_bodyq::edge_middle(&body, e).unwrap_or_else(|| unreachable!()))
                .collect();
            // both caps lie in z = 0, the start's at x < rp and the end's at x > rp
            let (rims, paths): (Vec<Point3>, Vec<Point3>) =
                mids.into_iter().partition(|m| m.z.abs() < 1e-6);
            let past = rims.iter().filter(|m| m.x > rp).count();
            let want = match edges {
                "cap1" => (16, 16, 0),
                "caps" => (32, 16, 0),
                "along" => (0, 0, along),
                _ => (2, 2, 1),
            };
            assert_eq!((rims.len(), past, paths.len()), want, "rp {rp} {edges}");
            // halfway round, a corner's edge stands on x = rp
            assert!(
                paths.iter().all(|m| (m.x - rp).abs() < 1e-6),
                "rp {rp} {edges}: {paths:?}"
            );
        }
    }
}

/// At rp 9 the tip starts past the axis, at x = 10, and its half turn ends at x = 8, against the
/// other corners' way (PF7090): each of the two faces in the caps' plane holds rims of both
/// sections, so one name for a whole face cannot tell them, and every pick that asks which cap an
/// edge is on is refused by name. The corners are not counted against each other.
#[test]
fn a_half_turn_whose_caps_hold_rims_of_both_sections_is_unread() {
    for edges in ["cap1", "caps", "along", "root_vertex", "hole_vertex"] {
        let (case, n) = blend_node(&at(&[
            ("edges", text(edges)),
            ("path", text("arc")),
            ("rp", num(9.0)),
            ("ang", num(180.0)),
        ]));
        let got = blend_targets(&case, n, Mode::Sample).map(|(_, picked)| picked.len());
        assert_eq!(
            got.map_err(|e| e.name),
            Err("lab_swept_unread".into()),
            "{edges}"
        );
    }
}

/// Without a corner that moves nothing tells a half turn's caps apart, and a path that comes back
/// to its start has none to read (PF7090): both are refused by name. A quarter turn of the same
/// disc is read by its planes.
#[test]
fn caps_that_nothing_tells_apart_are_unread() {
    for (deg, want) in [
        (90.0, Ok(1)),
        (180.0, Err("lab_swept_unread".to_string())),
        (360.0, Err("lab_swept_unread".to_string())),
    ] {
        let source = format!(
            r#"describe("t", "t");
            let b = swept(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), disc([0.0, 0.0], 5.0), arc_path(20.0, {deg:?}));
            show(round(b, sweep_edges(b, "end"), 0.2));"#
        );
        let case = load(&source, &Point::new()).unwrap_or_else(|e| panic!("{e:?}"));
        let got = blend_targets(&case, case.nodes.len() - 1, Mode::Sample)
            .map(|(_, e)| e.len())
            .map_err(|e| e.name);
        assert_eq!(got, want, "{deg}");
    }
}

/// How many edges `part` takes at `corner` of a four-cornered plate swept round an arc of
/// `radius`, `deg` degrees; its corner `[10, 0]` is on the axis of the arc of radius 10.
fn plate_edges(radius: f64, deg: f64, part: &str, corner: &str) -> Result<usize, String> {
    let source = format!(
        r#"describe("t", "t");
        let p = arcs([[10.0, 0.0], [0.0, 3.0], [-10.0, 0.0], [0.0, -3.0]], [0.0, 0.0, 0.0, 0.0]);
        let b = swept(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), p, arc_path({radius:?}, {deg:?}));
        show(round(b, at_corner(sweep_edges(b, "{part}"), {corner}), 0.2));"#
    );
    let case = load(&source, &Point::new()).unwrap_or_else(|e| panic!("{e:?}"));
    blend_targets(&case, case.nodes.len() - 1, Mode::Sample)
        .map(|(_, e)| e.len())
        .map_err(|e| e.name)
}

/// A corner on the axis sweeps no edge, but both caps have their two edges there (PF7090), a
/// quarter and a half turn round.
#[test]
fn a_corner_on_the_axis_keeps_its_cap_edges() {
    for deg in [90.0, 180.0] {
        for (part, want) in [
            ("start", Ok(2)),
            ("end", Ok(2)),
            ("along", Err("lab_swept_corner_gone".to_string())),
        ] {
            assert_eq!(
                plate_edges(10.0, deg, part, "[10.0, 0.0]"),
                want,
                "{deg} {part}"
            );
        }
        assert_eq!(plate_edges(10.0, deg, "end", "[0.0, 3.0]"), Ok(2), "{deg}");
    }
}

/// A selection with nothing to take says why (PF7090): the tip on the axis sweeps no edge, and
/// a point that is no corner of the profile is named as such.
#[test]
fn a_corner_that_sweeps_no_edge_is_refused_by_name() {
    for (corner, name) in [
        ("[10.0, 0.0]", "lab_swept_corner_gone"),
        ("[9.0, 0.0]", "lab_swept_no_corner"),
    ] {
        let got = plate_edges(10.0, 90.0, "along", corner);
        assert_eq!(got, Err(name.to_string()), "{corner}");
    }
}

/// The edges along an arc rounded (PF7090): each runs on a circle about the bend's axis, so its
/// round is a torus and the body a turned section, V = th times the integral of |x - rp| over the
/// section with a plain fillet in each corner. The tip past the axis (rp 9) counts on its far
/// side as well; the tip on it (rp 10) sweeps no edge. The walls in their own form and as their
/// NURBS images (PF7160).
/// The allowance is the bands' fit: at rp 12 those of the roots stand up to 4.7e-6 mm off the
/// exact tori, inside the body's 1e-5 resolution, 3.1e-5 of volume in all.
#[test]
fn rounds_along_an_arc_are_tori_about_its_axis() {
    let s = star(10.0, 2.0, 6.0);
    // each corner of the first quarter: its two circles, whether the ball is inside them or
    // outside (-1, 1), and whether its round takes material or adds it (-1, 1)
    let (up, down, disc) = (
        ([0.0, -s.c], s.big),
        ([0.0, s.c], s.big),
        ([0.0, 0.0], s.rc),
    );
    let corners = [
        ([s.t, 0.0], up, down, -1.0, -1.0),
        ([s.yi, -s.xi], up, disc, 1.0, 1.0),
        ([s.yi, s.xi], down, disc, 1.0, 1.0),
        ([s.sg, s.sg], ([-s.c, 0.0], s.big), up, -1.0, 1.0),
    ];
    // each corner's signed area and its centroid's x, at its four quarter turns
    let mut pieces = Vec::new();
    for (q, a, b, ball, sign) in corners {
        let near = |(c, r): Circ| ((c[0], c[1]), r + ball * 0.2);
        let m = meet(near(a), near(b), q);
        let (pa, pb) = (foot(m, a), foot(m, b));
        let mut ring = arc(a, q, pa, 2000);
        ring.extend(arc((m, 0.2), pa, pb, 2000));
        ring.extend(arc(b, pb, q, 2000));
        let (mut area, mut mx, mut my) = (0.0, 0.0, 0.0);
        for (p, n) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let w = p[0] * n[1] - n[0] * p[1];
            area += 0.5 * w;
            mx += w * (p[0] + n[0]) / 6.0;
            my += w * (p[1] + n[1]) / 6.0;
        }
        let (x, y) = (mx / area, my / area);
        pieces.extend([x, -y, -x, y].map(|x| (sign * area.abs(), x)));
    }
    // each selection's own corners, among the pieces
    let picks = [
        ("tips", 0..4),
        ("roots", 4..12),
        ("holes", 12..16),
        ("along", 0..16),
    ];
    for rp in [9.0, 10.0, 12.0, 30.0] {
        let at_rp = |edges: &str, nurbs: &str| {
            sample(&at(&[
                ("edges", text(edges)),
                ("nurbs", text(nurbs)),
                ("path", text("arc")),
                ("rp", num(rp)),
            ]))
        };
        let plain = volume(&at_rp("none", "off"));
        for (edges, corners) in &picks {
            // on the axis the tip itself (x 9.7) sweeps no edge
            let added: f64 = pieces
                .iter()
                .enumerate()
                .filter(|(i, _)| corners.contains(i))
                .filter(|(_, (_, x))| rp != 10.0 || *x < 9.4)
                .map(|(_, (a, x))| a * (x - rp).abs())
                .sum();
            let want = plain + 0.5 * PI * added;
            for nurbs in ["off", "on"] {
                let m = at_rp(edges, nurbs);
                let v = volume(&m);
                assert!(
                    (v - want).abs() <= 1e-4,
                    "rp {rp} {edges} nurbs {nurbs}: {v} against {want}: {m:?}"
                );
                assert!(
                    m.unmet.is_empty() && m.findings.is_empty() && m.undecided == 0,
                    "rp {rp} {edges} nurbs {nurbs}: {m:?}"
                );
            }
        }
    }
}

// ---- the rounds along a straight twisted path (screw-invariant slices) ----
//
// The swept body is screw-invariant: its slice at height z is the section turned k z (k the
// twist per mm). A round of radius r on an edge along the path is too: its spine (the ball
// centre at distance r from both faces) is a helix, and its ball at height zeta cuts the slice
// z = 0 in the disc of radius sqrt(r^2 - zeta^2) about the spine point turned k zeta. The round's
// slice is the envelope of those discs: at zeta the point m + rho (cos a sgn k T + s sin a N) of
// the disc (m the turned spine point, T, N its tangential and radial units, cos a = zeta /
// (rho k |m|)). The area the round takes (a convex edge) or adds (concave) in the slice is that
// bounded by the two faces' arcs from the corner to the contacts and the envelope between them;
// every slice the same, so V = L (A - 4 dA_tip + 8 dA_root + 4 dA_hole) while the rounds run out
// through the caps and do not meet.

type P2 = [f64; 2];

fn rot(p: P2, a: f64) -> P2 {
    let (s, c) = a.sin_cos();
    [p[0] * c - p[1] * s, p[0] * s + p[1] * c]
}

/// A circle: centre and radius.
type Circ = (P2, f64);

fn cdist(p: P2, (c, r): Circ) -> f64 {
    ((p[0] - c[0]).hypot(p[1] - c[1]) - r).abs()
}

fn golden(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64, it: usize) -> (f64, f64) {
    let g = (5f64.sqrt() - 1.0) / 2.0;
    for _ in 0..it {
        let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if f(a) <= f(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    let x = 0.5 * (lo + hi);
    (x, f(x))
}

/// The distance from `(p, 0)` to the helicoid the circle sweeps under twist rate `k`.
fn surf_dist(p: P2, circ: Circ, k: f64, r: f64) -> f64 {
    if k == 0.0 {
        return cdist(p, circ);
    }
    let f = |z: f64| cdist(rot(p, -k * z), circ).powi(2) + z * z;
    let h = 3.0 * r / 300.0;
    let z0 = (0..=300)
        .map(|i| -1.5 * r + h * f64::from(i))
        .min_by(|a, b| f(*a).total_cmp(&f(*b)))
        .unwrap_or(0.0);
    golden(f, z0 - h, z0 + h, 100).1.sqrt()
}

/// The spine point at z = 0: at distance r from both helicoids, by Newton from `guess`.
fn spine(c1: Circ, c2: Circ, k: f64, r: f64, guess: P2) -> P2 {
    let mut p = guess;
    let g = |q: P2| [surf_dist(q, c1, k, r) - r, surf_dist(q, c2, k, r) - r];
    for _ in 0..60 {
        let f = g(p);
        if f[0].abs().max(f[1].abs()) < 1e-14 {
            break;
        }
        let h = 1e-7;
        let fx = g([p[0] + h, p[1]]);
        let fy = g([p[0], p[1] + h]);
        let (a, b) = ((fx[0] - f[0]) / h, (fy[0] - f[0]) / h);
        let (c, d) = ((fx[1] - f[1]) / h, (fy[1] - f[1]) / h);
        let det = a * d - b * c;
        p = [
            p[0] - (d * f[0] - b * f[1]) / det,
            p[1] - (-c * f[0] + a * f[1]) / det,
        ];
    }
    p
}

/// The meeting of two circles nearest `near`.
fn meet(((x1, y1), r1): ((f64, f64), f64), ((x2, y2), r2): ((f64, f64), f64), near: P2) -> P2 {
    let d = (x2 - x1).hypot(y2 - y1);
    let a = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
    let h = (r1 * r1 - a * a).max(0.0).sqrt();
    let (xm, ym) = (x1 + a * (x2 - x1) / d, y1 + a * (y2 - y1) / d);
    let p = [xm + h * (y2 - y1) / d, ym - h * (x2 - x1) / d];
    let q = [xm - h * (y2 - y1) / d, ym + h * (x2 - x1) / d];
    let dist = |u: P2| (u[0] - near[0]).hypot(u[1] - near[1]);
    if dist(p) <= dist(q) { p } else { q }
}

fn foot(p: P2, ([cx, cy], r): Circ) -> P2 {
    let d = (p[0] - cx).hypot(p[1] - cy);
    [cx + r * (p[0] - cx) / d, cy + r * (p[1] - cy) / d]
}

/// Points along the circle from `a` to `b` the short way.
fn arc(([cx, cy], r): Circ, a: P2, b: P2, n: usize) -> Vec<P2> {
    let ta = (a[1] - cy).atan2(a[0] - cx);
    let tb = (b[1] - cy).atan2(b[0] - cx);
    let d = (tb - ta + PI).rem_euclid(2.0 * PI) - PI;
    (0..=n)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let t = ta + d * i as f64 / n as f64;
            [cx + r * t.cos(), cy + r * t.sin()]
        })
        .collect()
}

/// The slice area the round of radius `r` takes or adds at the corner `q` of the faces on
/// circles `c1`, `c2` (each offset by `side * r` towards the spine), twist rate `k`.
fn corner_area(c1: Circ, c2: Circ, q: P2, side: [f64; 2], k: f64, r: f64) -> f64 {
    let o = |(c, rr): Circ, s: f64| ((c[0], c[1]), rr + s * r);
    let p0 = spine(c1, c2, k, r, meet(o(c1, side[0]), o(c2, side[1]), q));
    let s = if (q[0] - p0[0]) * p0[0] + (q[1] - p0[1]) * p0[1] > 0.0 {
        1.0
    } else {
        -1.0
    };
    let n = 20_000;
    let env: Vec<P2> = if k == 0.0 {
        let (f1, f2) = (foot(p0, c1), foot(p0, c2));
        arc((p0, r), f1, f2, n)
    } else {
        let m0 = p0[0].hypot(p0[1]);
        let point = |z: f64| -> P2 {
            let m = rot(p0, k * z);
            let mm = m[0].hypot(m[1]);
            let (nr, tt) = ([m[0] / mm, m[1] / mm], [-m[1] / mm, m[0] / mm]);
            let rho = (r * r - z * z).max(0.0).sqrt();
            let ca = (z / (rho * k.abs() * mm)).clamp(-1.0, 1.0);
            let sa = (1.0 - ca * ca).sqrt();
            let sg = k.signum();
            [
                m[0] + rho * (ca * sg * tt[0] + s * sa * nr[0]),
                m[1] + rho * (ca * sg * tt[1] + s * sa * nr[1]),
            ]
        };
        let zl = r * k.abs() * m0 / (1.0 + (k * m0).powi(2)).sqrt() * (1.0 - 1e-12);
        let contact = |c: Circ| {
            let a = golden(|z| cdist(point(z), c), -zl, 0.0, 200);
            let b = golden(|z| cdist(point(z), c), 0.0, zl, 200);
            if a.1 <= b.1 { a } else { b }
        };
        let (z1, z2) = (contact(c1), contact(c2));
        assert!(z1.1 < 1e-9 && z2.1 < 1e-9, "{z1:?} {z2:?}");
        (0..=n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let z = z1.0 + (z2.0 - z1.0) * i as f64 / n as f64;
                point(z)
            })
            .collect()
    };
    let (f1, f2) = (
        foot(*env.first().unwrap_or(&p0), c1),
        foot(*env.last().unwrap_or(&p0), c2),
    );
    let mut poly = env;
    poly.extend(arc(c2, f2, q, 4000).into_iter().skip(1));
    poly.extend(arc(c1, q, f1, 4000).into_iter().skip(1));
    let mut area = 0.0;
    for (a, b) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        area += a[0] * b[1] - b[0] * a[1];
    }
    area.abs() / 2.0
}

/// The volume of the design's body (L 10) with the edges along the path rounded at `r` under
/// `twist` degrees: `[tips, roots, holes, all 16]` alone.
fn along_volumes(twist: f64, r: f64) -> [f64; 4] {
    let s = star(10.0, 2.0, 6.0);
    let a = section_area(&s);
    let k = twist.to_radians() / 10.0;
    let lens_lo = ([0.0, -s.c], s.big);
    let tip = corner_area(lens_lo, ([0.0, s.c], s.big), [s.t, 0.0], [-1.0, -1.0], k, r);
    let root = corner_area(lens_lo, ([0.0, 0.0], s.rc), [s.yi, -s.xi], [1.0, 1.0], k, r);
    let hole = corner_area(
        lens_lo,
        ([-s.c, 0.0], s.big),
        [s.sg, s.sg],
        [-1.0, -1.0],
        k,
        r,
    );
    [
        10.0 * (a - 4.0 * tip),
        10.0 * (a + 8.0 * root),
        10.0 * (a + 4.0 * hole),
        10.0 * (a - 4.0 * tip + 8.0 * root + 4.0 * hole),
    ]
}

#[test]
fn the_screw_derivation_is_the_plain_fillet_untwisted_and_gives_the_points_truths() {
    // untwisted, the tip's slice loss is the 2D fillet's between two arcs; twisted, the
    // figures the points file's truths quote
    let v0 = along_volumes(0.0, 0.2);
    assert!((v0[3] - 1_205.150_093).abs() < 2e-6, "{v0:?}");
    let v90 = along_volumes(90.0, 0.2);
    assert!((v90[0] - 1_198.094_726).abs() < 2e-6, "{v90:?}");
    assert!((v90[1] - 1_207.178_085).abs() < 2e-6, "{v90:?}");
    assert!((v90[2] - 1_207.091_343).abs() < 2e-6, "{v90:?}");
    assert!((v90[3] - 1_198.804_820).abs() < 2e-6, "{v90:?}");
    let v360 = along_volumes(360.0, 0.2);
    assert!((v360[3] - 1_117.540_970).abs() < 2e-6, "{v360:?}");
}

#[test]
fn rounds_along_a_twisted_path_meet_the_screw_derivation() {
    for (edges, i) in [("tips", 0), ("along", 3)] {
        let want = along_volumes(90.0, 0.2)[i];
        let m = sample(&at(&[
            ("edges", text(edges)),
            ("twist", num(90.0)),
            ("r", num(0.2)),
        ]));
        let v = volume(&m);
        assert!(
            (v - want).abs() <= 1e-4,
            "{edges}: {v} against {want} ({:?})",
            m.not_made
        );
    }
}

/// Row PF6367, Brett's user case 19: every edge of the twisted star rounded. The volume is an
/// integral over level slices, made apart from the kernel: each slice's outline is the section
/// with its corners rounded by the balls that roll up them (their area is
/// [`along_volumes`]'), and within a cap round the outline of the balls of radius `r` under the
/// cap that touch that rounded wall, `sqrt(r^2 - (z - L + r)^2)` out from their centres'
/// curve. Halving the step four times over moves it by less than 1e-5. The pin's body at 90
/// degrees is 1196.452022, 2.1e-3 under.
#[test]
fn the_twisted_star_with_every_edge_rounded_is_the_rolled_balls_body() {
    for (twist, want) in [(90.0, 1_196.454_102), (-30.0, 1_203.026_439)] {
        let m = sample(&at(&[
            ("edges", text("all")),
            ("twist", num(twist)),
            ("r", num(0.2)),
        ]));
        let v = volume(&m);
        assert!(
            (v - want).abs() <= 1e-4,
            "{twist}: {v} against {want} ({:?})",
            m.not_made
        );
        assert!(m.findings.is_empty() && m.undecided == 0, "{twist}: {m:?}");
    }
}

/// A scale for how far the volume of `b` lies from the exact one: each round's area times the
/// distance its net states from the rolled ball's face. That distance is sampled, so this is an
/// estimate and no bound.
fn nets_state(b: &scx_brep::Brep) -> f64 {
    use scx_surface::{Definition, Surface};
    let stop = scx_num::budget::Stop::new();
    let accuracy = scx_mass::RelAccuracy::new(1e-6).unwrap_or_else(|_| unreachable!());
    let mut scratch = scx_brep::op::Scratch::new();
    let mut sum = 0.0;
    for f in b.faces() {
        let Surface::Procedural(p) = f.surface() else {
            continue;
        };
        let Definition::Blend(net) = p.definition() else {
            continue;
        };
        let Some(off) = net.base().sampled() else {
            continue;
        };
        let mut budget = scx_num::budget::Budget::unlimited();
        let area = scx_mass::face_area(f, accuracy, &mut scratch, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{:?}: {e:?}", f.id()));
        sum += area.value * off;
    }
    sum
}

/// Rounds that take in a cap of the star swept round a bend whose axis its walls' circles reach
/// past (PF7124): a wall revolved so is a band of a spindle torus, and with that read, the rounds
/// along the path on it are the exact tori they are and the cap rounds end on them. Volumes by
/// slices parallel to the cap, no kernel in them, the same to 1e-6 at two step sizes; at 10 the
/// tip lies on the axis, and the material past the ball's contact is counted out by a second
/// integral over the cap. With geometry promotion disabled no wall is read so and the general
/// route decides: it builds the same bodies (row PF8340), which the check at Full under Sample finds
/// sound (under Prove it leaves pairs open). With every edge rounded at 12 its nets are the coarsest
/// here, and the volume is held to what they state, a sampled estimate, and to 5e-5. A body reads
/// back from its record with the same surfaces.
#[test]
fn cap_rounds_on_walls_past_the_bend_s_axis_are_the_derived_bodies() {
    use scx_blend::{BlendAsk, Size};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    let doc = scx_brep::Document::default();
    let stop = scx_num::budget::Stop::new();
    let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap_or_else(|_| unreachable!());
    for (edges, rp, want) in [
        ("root_vertex", 10.0, 1895.532342),
        ("root_vertex", 12.0, 2274.658714),
        ("root_vertex", 30.0, 5686.817946),
        ("all", 12.0, 2270.376137),
        ("all", 30.0, 5677.852553),
        ("hole_vertex", 9.0, 1706.469017),
        ("hole_vertex", 10.0, 1895.615725),
        ("hole_vertex", 12.0, 2274.756336),
        ("hole_vertex", 30.0, 5687.020021),
    ] {
        let (case, n) = blend_node(&at(&[
            ("edges", text(edges)),
            ("path", text("arc")),
            ("rp", num(rp)),
        ]));
        let (body, picked) =
            blend_targets(&case, n, Mode::Sample).unwrap_or_else(|e| panic!("{edges} {rp}: {e:?}"));
        let ask = BlendAsk {
            edges: picked,
            size: Size::Radius(scx_num::units::Length::from_mm(0.2)),
            section: scx_surface::blend::Section::Circle,
        };
        for disabled in [false, true] {
            let at = format!("{edges} {rp}, promotion disabled {disabled}");
            let set = Settings::new()
                .with_proofs(Mode::Sample.proofs())
                .with_geometry_promotion_disabled(disabled);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
            let made = scx_blend::blend(&body, std::slice::from_ref(&ask), &mut cx);
            let made = made.unwrap_or_else(|e| panic!("{at}: {e:?}"));
            let out = &made.done.body;
            let mut budget = scx_num::budget::Budget::unlimited();
            let v = scx_mass::volume(out, accuracy, &mut scratch, &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                .value;
            let coarse = disabled && edges == "all" && rp < 20.0;
            let within = if coarse {
                nets_state(out).min(5e-5)
            } else {
                2e-5
            };
            assert!((v - want).abs() < within, "{at}: {v} against {want}");
            if coarse {
                // today's answer (row PF8371): four of them are strips 1.1e-3 wide where a root
                // corner's cap round begins, that the body with promotion, of 98 faces, has not
                assert_eq!(out.faces().count(), 102, "{at}");
            }
            if disabled {
                let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
                let f = scx_check::check(out, &mut cx, scx_check::Scope::Full)
                    .unwrap_or_else(|e| panic!("{at}: {}", e.name()));
                assert!(f.list.is_empty(), "{at}: {:?}", f.list);
                assert!(
                    f.undecided.is_empty(),
                    "{at}: {} left open",
                    f.undecided.len()
                );
            }
            let bytes = scx_record::encode(out).unwrap_or_else(|e| panic!("{at}: {e:?}"));
            let back = scx_record::decode(&bytes, &doc, scx_record::Limits::default())
                .unwrap_or_else(|e| panic!("{at}: {e:?}"));
            assert_eq!(back.faces().count(), out.faces().count(), "{at}");
            for (a, b) in back.faces().zip(out.faces()) {
                assert_eq!(a.surface(), b.surface(), "{at}: face {:?}", b.id());
            }
        }
    }
}

/// A hole that is a segment of a circle of radius 10, swept a quarter turn round an axis 2 from the circle's
/// centre, and the edge its flat wall ends at on the end cap rounded (PF7310, the star's hole
/// corner reduced). The round runs past the ends of the two walls beside it, and the walls go on by
/// their own arc or line there, the solids' and their exact nets' alike (PF7530). What it takes off is the section between cap, wall and ball,
/// its width between those two walls carried on, integrated with no kernel.
#[test]
fn a_round_past_the_end_of_an_arc_wall_keeps_to_its_arc() {
    const SEGMENT: &str = r#"
describe("segment_hole", "a segment of a circle as a hole swept round an axis, its chord's cap edge rounded");
let half = param("half", 30.0, #{ min: 10.0, max: 80.0, unit: "deg" });
let r = param("r", 0.2, #{ min: 0.01, max: 2.0, unit: "mm" });
let x = -10.0 * cos_deg(half);
let y = 10.0 * sin_deg(half);
let q = [10.0 * cos_deg(190.0 - half), -10.0 * sin_deg(190.0 - half)];
let outer = arcs([[-12.0, -11.0], [1.0, -11.0], [1.0, 11.0], [-12.0, 11.0]], [0.0, 0.0, 0.0, 0.0]);
let hole = arcs([[x, -y], [x, y], q], [0.0, -(10.0 - 10.0 * cos_deg(half - 5.0)), 0.0]);
let body = swept(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), holed(outer, [hole]), arc_path(2.0, 90.0));
let near = on_side(sweep_edges(body, "end"), [0.0, 0.0, 2.0 - x + 0.01], [0.0, 0.0, -1.0]);
show(round(body, on_side(near, [0.0, 0.0, 2.0 - x - 0.01], [0.0, 0.0, 1.0]), r));
"#;
    let stop = scx_num::budget::Stop::new();
    let accuracy = scx_mass::RelAccuracy::new(1e-12).unwrap_or_else(|_| unreachable!());
    let shapes = [
        (30.0, 0.089948522),
        (44.0, 0.124332377),
        (50.0, 0.137280021),
        (60.0, 0.156092262),
        (75.0, 0.178110319),
        (78.0, 0.181954873),
    ];
    for ((half, off), nurbs) in shapes.into_iter().flat_map(|s| [(s, "off"), (s, "on")]) {
        let point: Point = [("half", num(half)), ("nurbs", text(nurbs))]
            .map(|(k, v)| (k.to_string(), v))
            .into_iter()
            .collect();
        let case = load(SEGMENT, &point).unwrap_or_else(|e| panic!("{half}: {e:?}"));
        let n = case.nodes.len() - 1;
        for mode in Mode::BOTH {
            let at = format!("half angle {half}, nurbs {nurbs}, {}", mode.name());
            let (body, picked) =
                blend_targets(&case, n, mode).unwrap_or_else(|e| panic!("{at}: {e:?}"));
            assert_eq!(picked.len(), 1, "{at}");
            let (m, made) = run_mode_body(&case, mode);
            let made = made.unwrap_or_else(|| panic!("{at}: {m:?}"));
            // the full check leaves one test of this net open: a proof owed, no finding
            let open = usize::from(half < 40.0 && nurbs == "on" && mode == Mode::Prove);
            assert!(m.findings.is_empty() && m.undecided <= open, "{at}: {m:?}");
            let mut scratch = scx_brep::op::Scratch::new();
            let [v0, v1] = [&body, &made].map(|b| {
                let mut budget = scx_num::budget::Budget::unlimited();
                scx_mass::volume(b, accuracy, &mut scratch, &mut budget, &stop)
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                    .value
            });
            assert!(
                (v0 - v1 - off).abs() < 1e-6,
                "{at}: {} against {off}",
                v0 - v1
            );
        }
    }
}
