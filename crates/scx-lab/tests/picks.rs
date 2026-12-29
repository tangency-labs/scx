// Written for solidcorex. Apache-2.0.
//! Brett's picked cases of 12-20 (PF5978): each runs on scx at its default point and gives
//! what its points file records. The pin's answers are in the points files (taken by
//! `scx-lab-pin points add`); tests/points.rs judges every point against them.

use scx_lab::case::Value;
use scx_lab::run::{Mode, blend_targets, run};
use scx_lab::{Point, load};
use scx_num::fmath;

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

/// `torus_groove_rim` with the design's sphere (rs 10), no rim blend, and `more`.
fn sphere_values<'a>(more: &[(&'a str, Value)]) -> Vec<(&'a str, Value)> {
    let mut v = vec![("rs", Value::Num(10.0)), ("blend", text("none"))];
    v.extend(more.iter().cloned());
    v
}

fn text(s: &str) -> Value {
    Value::Text(s.to_string())
}

/// The case `name` at `values`, run in Sample: its one mode's report.
fn sample(name: &str, values: &[(&str, Value)]) -> scx_lab::run::ModeReport {
    let path = format!("{}/cases/{name}.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let case = load(&source, &at(values)).unwrap_or_default();
    assert_eq!(case.name, name);
    let r = run(&case, &[Mode::Sample]);
    r.modes
        .into_iter()
        .next()
        .unwrap_or_else(|| panic!("{name}: no mode"))
}

/// Each picked case is published and has its points file beside it.
#[test]
fn the_picked_cases_are_published_with_points() {
    let dir = format!("{}/cases", env!("CARGO_MANIFEST_DIR"));
    let published = std::fs::read_to_string(format!("{dir}/published.txt")).unwrap_or_default();
    for name in [
        "post_cross_cut_seam",
        "crossed_bores",
        "wedge_dimple_notch",
        "groove_tip_in_sphere",
        "hole_tangent_wall",
        "two_rotated_boxes",
    ] {
        assert!(published.lines().any(|l| l.trim() == name), "{name}");
        assert!(
            std::path::Path::new(&format!("{dir}/{name}.points")).exists(),
            "{name}"
        );
    }
}

/// The unblended bodies: each made, with the faces its shapes give.
#[test]
fn the_picked_cases_bodies_are_made_clean() {
    // post: its wall, top and bottom, and the cut's wall
    let m = sample("post_cross_cut_seam", &[("blend", text("none"))]);
    assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
    assert_eq!(m.counts.map(|c| c[0]), Some(4), "{m:?}");
    // cube: six planes (at rb 5.5 the bores' crossing is traced sampled: rank 3, owed)
    let m = sample("crossed_bores", &[("blend", text("none"))]);
    assert!(m.outcome.rank >= 3 && m.unmet.is_empty(), "{m:?}");
    assert_eq!(m.surfaces.get("plane"), Some(&6), "{m:?}");
    // the sphere's two walls and the ball (expected 3 faces by the case itself)
    let m = sample("groove_tip_in_sphere", &[("blend", text("none"))]);
    assert_eq!(m.outcome.rank, 4, "{m:?}");
    assert!(m.unmet.is_empty(), "{m:?}");
    let m = sample("wedge_dimple_notch", &[("blend", text("none"))]);
    assert_eq!(m.outcome.rank, 4, "{m:?}");
    assert_eq!(m.surfaces.get("sphere"), Some(&1), "{m:?}");
}

/// The default points: each blended and made (the viewer shows them). The equal crossed
/// bores, rounded 0.5, build since PF5982 (merge 998e428a61: vanishing rounds' rails proved
/// apart by a separating plane; before it scx refused `blend_via_setback`, the pin refuses
/// `CornerUnsupported`): Sample's body is Full clean and warned only for its sampled sites
/// (owed `BandSectionSolve`, `PointClass`, `SampledTrace`), 14 faces, and its volume is the
/// ideal rolling ball's, 4626.491997435 by an independent flux quadrature (scx-blend
/// `tests/crossed_bores.rs`), within the body's reach: its area times the 1e-5 mm resolution
/// (2873 mm2, so 0.029 mm3; the body gives 4626.492013, 1.6e-5 off), and within docs/12's
/// first-order estimate.
#[test]
fn the_picked_cases_default_points() {
    for name in [
        "post_cross_cut_seam",
        "crossed_bores",
        "wedge_dimple_notch",
        "groove_tip_in_sphere",
    ] {
        let m = sample(name, &[]);
        assert!(m.not_made.is_none(), "{name}: {m:?}");
        assert!(m.outcome.rank >= 3, "{name}: {m:?}");
    }
    let m = sample(
        "crossed_bores",
        &[("rb", Value::Num(6.0)), ("r", Value::Num(0.5))],
    );
    assert!(m.not_made.is_none(), "{m:?}");
    assert_eq!(m.outcome.name, "warned", "{m:?}");
    assert!(m.findings.is_empty() && m.unmet.is_empty(), "{m:?}");
    assert!(!m.owed.is_empty(), "warned for its sampled sites: {m:?}");
    assert_eq!(m.counts.map(|c| c[0]), Some(14), "{m:?}");
    let (Some(volume), Some(area)) = (m.volume.map(|v| v.0), m.area.map(|a| a.0)) else {
        panic!("not measured: {m:?}");
    };
    assert!(
        (volume - 4_626.491_997_435).abs() <= area * 1e-5,
        "{volume}, not the rolling ball's 4626.491997435 within {}",
        area * 1e-5
    );
    // and docs/12's first-order estimate, 4626.484133 +- 0.3605 (lab-nurbs-2's check)
    assert!((volume - 4_626.484_133).abs() <= 0.3605, "{volume}");
}

/// PF5460: the post's seam ending on the cut's curved edge once split that edge's round in
/// two. At every seam the curve's round is one face (the one procedural face; the straight
/// edge across the top is rounded by a cylinder), the body has 6 faces, and its volume is
/// the same.
#[test]
fn the_post_cut_round_is_one_face_at_every_seam() {
    let mut first = None;
    for k in 0..8_i32 {
        let seam = 45.0 * f64::from(k);
        let m = sample("post_cross_cut_seam", &[("seam", Value::Num(seam))]);
        assert!(m.not_made.is_none() && m.unmet.is_empty(), "{seam}: {m:?}");
        assert_eq!(m.counts.map(|c| c[0]), Some(6), "{seam}: {m:?}");
        assert_eq!(m.surfaces.get("procedural"), Some(&1), "{seam}: {m:?}");
        assert_eq!(m.surfaces.get("cylinder"), Some(&3), "{seam}: {m:?}");
        let v = m.volume.map_or(f64::NAN, |v| v.0);
        let v0 = *first.get_or_insert(v);
        assert!((v - v0).abs() <= 1e-9 * v0, "{seam}: {v} against {v0}");
    }
}

/// The two turned cubes joined (PF5991). At the exact turn the cubes' common part, clipped
/// exactly (coordinates in Q(sqrt2)), is 8000 sqrt2 - 16000/3, so the join is
/// 64000/3 - 8000 sqrt2; 40 plane faces, 64 edges, 26 vertices. Turned 1e-3 deg further, 4
/// crossings miss by 8e-5 mm: 32 faces, 60 edges, 30 vertices, and the volume (second order
/// in the turn) 10019.624834023 (the same clipping in floating point).
#[test]
fn two_rotated_boxes_join_meets_the_clipped_volume() {
    let exact = 64000.0 / 3.0 - 8000.0 * 2.0_f64.sqrt();
    for (off, faces, edges, vertices, volume, tol) in [
        (0.0, 40, 64, 26, exact, 1e-9),
        (1e-3, 32, 60, 30, 10_019.624_834_023, 5e-9),
        (-1e-3, 32, 60, 30, 10_019.624_834_023, 5e-9),
    ] {
        let m = sample("two_rotated_boxes", &[("off", Value::Num(off))]);
        assert!(m.not_made.is_none() && m.unmet.is_empty(), "{off}: {m:?}");
        assert_eq!(m.counts, Some([faces, edges, vertices]), "{off}: {m:?}");
        assert_eq!(m.surfaces.get("plane"), Some(&faces), "{off}: {m:?}");
        let v = m.volume.map_or(f64::NAN, |v| v.0);
        assert!((v - volume).abs() <= tol, "{off}: {v} against {volume}");
    }
}

/// The crossing edges rounded 1: the volume is continuous in the turn, off 0 the reference
/// (the pin refuses every blend). Turning one cube by t rad moves no point more than
/// 10 sqrt3 t, so the join's volume moves by at most its area (2400) times that; the round's
/// is held to the same bound. Turned 1e-6 deg and to the typed angle (-2.96e-5) the round is
/// made (its check refuses `InnerPoles` there, PF5992).
#[test]
fn two_rotated_boxes_round_is_continuous_in_the_turn() {
    let round = |off: f64| {
        sample(
            "two_rotated_boxes",
            &[("blend", text("round")), ("off", Value::Num(off))],
        )
    };
    let m = round(0.0);
    assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
    let v0 = m.volume.map_or(f64::NAN, |v| v.0);
    // above the join: the rounds fill the crossing edges' inside corners
    assert!(v0 > 64000.0 / 3.0 - 8000.0 * 2.0_f64.sqrt(), "{v0}");
    for off in [1e-6, -2.96e-5] {
        let m = round(off);
        assert!(m.not_made.is_none(), "{off}: {m:?}");
        let v = m.volume.map_or(f64::NAN, |v| v.0);
        let bound = 2400.0 * 10.0 * 3.0_f64.sqrt() * off.abs() * core::f64::consts::PI / 180.0;
        assert!((v - v0).abs() <= bound, "{off}: {v} against {v0}");
    }
}

/// The `edges` choice (lab-rotate-edges-1) takes, from the join at the exact turn (40 faces,
/// 64 edges): `concave` the 20 crossing edges, which `concave(body)` finds alike (every edge
/// between the two cubes' faces is an inside corner, and no cube edge is: each is the
/// cube's own 90 degree outside corner or a part of one); `convex` the other 44; `both` all
/// 64. The same in Prove and Sample, and with the NURBS switch on (the selection reads the
/// converted body). Turned 1e-3 deg (60 edges) the two still part the join's edges and
/// `concave(body)` is still `between(a, b)`. The convex round:
/// bug:rotated-cubes-outside-rounds-refused.
#[test]
fn two_rotated_boxes_edges_choice_takes_concave_convex_or_all() {
    let path = format!(
        "{}/cases/two_rotated_boxes.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let took = |edges: &str, nurbs: &str, mode: Mode| {
        let case = load(
            &source,
            &at(&[
                ("blend", text("round")),
                ("edges", text(edges)),
                ("nurbs", text(nurbs)),
            ]),
        )
        .unwrap_or_else(|e| panic!("{e}"));
        let node = case
            .nodes
            .iter()
            .position(|n| matches!(n, scx_lab::case::Node::Blend { .. }))
            .unwrap_or_else(|| panic!("no blend"));
        let (_, took) = blend_targets(&case, node, mode).unwrap_or_else(|x| panic!("{x:?}"));
        took
    };
    for mode in [Mode::Sample, Mode::Prove] {
        for nurbs in ["off", "on"] {
            let concave = took("concave", nurbs, mode);
            let convex = took("convex", nurbs, mode);
            let both = took("both", nurbs, mode);
            assert_eq!(
                (concave.len(), convex.len(), both.len()),
                (20, 44, 64),
                "{mode:?} nurbs {nurbs}"
            );
            assert!(
                concave.iter().all(|e| !convex.contains(e)),
                "{mode:?} {nurbs}"
            );
            assert!(
                concave.iter().chain(&convex).all(|e| both.contains(e)),
                "{mode:?} {nurbs}"
            );
        }
    }
    // concave(body) is between(a, b) here, at the exact turn and turned 1e-3 deg (the crossings
    // apart: 32 faces, 60 edges), where convex and concave still part the join's edges
    let by_bend = source.replace(
        "between(a, b)\n    } else if",
        "concave(body)\n    } else if",
    );
    assert_ne!(by_bend, source, "the concave branch was not replaced");
    for off in [0.0, 1e-3] {
        let edges_of = |src: &str, edges: &str| {
            let case = load(
                src,
                &at(&[
                    ("blend", text("round")),
                    ("edges", text(edges)),
                    ("off", Value::Num(off)),
                ]),
            )
            .unwrap_or_else(|e| panic!("{e}"));
            let (body, t) =
                blend_targets(&case, 3, Mode::Sample).unwrap_or_else(|x| panic!("{off}: {x:?}"));
            (body.edges().count(), t)
        };
        let (count, between) = edges_of(&source, "concave");
        let (_, concave) = edges_of(&by_bend, "concave");
        let (_, convex) = edges_of(&source, "convex");
        let (_, both) = edges_of(&source, "both");
        assert_eq!(concave, between, "{off}");
        assert_eq!(count, if off == 0.0 { 64 } else { 60 }, "{off}");
        assert_eq!(concave.len() + convex.len(), count, "{off}");
        assert!(concave.iter().all(|e| !convex.contains(e)), "{off}");
        assert_eq!(both.len(), count, "{off}");
    }
}

/// Gauss-Legendre nodes and weights on [-1, 1] (Newton on the Legendre polynomial).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let nf = n as f64;
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(core::f64::consts::PI * (i as f64 - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = k as f64;
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The integral of `f` over [lo, hi], with rho = lo + (hi - lo) u^2, so the square-root
/// onset of a cut-off at `lo` is smooth in u; 200 panels of 20-point Gauss-Legendre.
fn integral(f: &dyn Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    let rule = gauss_legendre(20);
    let (w, panels) = (hi - lo, 200_i32);
    let mut sum = 0.0;
    for j in 0..panels {
        let (u0, u1) = (
            f64::from(j) / f64::from(panels),
            f64::from(j + 1) / f64::from(panels),
        );
        for &(x, wt) in &rule {
            let u = 0.5 * (u0 + u1) + 0.5 * (u1 - u0) * x;
            sum += wt * 0.5 * (u1 - u0) * f(lo + w * u * u) * 2.0 * w * u;
        }
    }
    sum
}

/// `hole_tangent_wall`'s removed volume by the IW2 rule (the case's header): the blend's
/// depth h(rho) over the plate's top, around the hole's axis, less the arcs each wall cuts
/// off; `walls` are (distance from the axis to the wall's foot, the wall's direction). The
/// arcs are merged, so overlapping cut-offs count once.
fn removed(a: f64, s: f64, walls: &[(f64, f64)], round: bool) -> f64 {
    let pi = core::f64::consts::PI;
    let kept = |rho: f64| {
        let mut arcs: Vec<(f64, f64)> = walls
            .iter()
            .filter(|&&(d, _)| rho > d)
            .map(|&(d, at)| {
                let w = fmath::acos(d / rho);
                (at - w, at + w)
            })
            .collect();
        arcs.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut cut = 0.0;
        let mut open: Option<(f64, f64)> = None;
        for (lo, hi) in arcs {
            open = match open {
                Some((l, h)) if lo <= h => Some((l, h.max(hi))),
                Some((l, h)) => {
                    cut += h - l;
                    Some((lo, hi))
                }
                None => Some((lo, hi)),
            };
        }
        cut += open.map_or(0.0, |(l, h)| h - l);
        2.0 * pi - cut
    };
    let h = |rho: f64| {
        if round {
            s - (s * s - fmath::powi(a + s - rho, 2)).max(0.0).sqrt()
        } else {
            a + s - rho
        }
    };
    let mut breaks = vec![a, a + s];
    for (i, &(d, _)) in walls.iter().enumerate() {
        breaks.push(d);
        for &(e, _) in &walls[i + 1..] {
            breaks.push(fmath::hypot(d, e));
        }
    }
    breaks.retain(|&b| b >= a && b <= a + s);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    breaks
        .windows(2)
        .map(|w| integral(&|rho| h(rho) * rho * kept(rho), w[0], w[1]))
        .sum()
}

/// `hole_tangent_wall` at the given values: the volume by the closed form and the faces the
/// case's own count gives, against scx's build.
#[test]
fn hole_tangent_wall_meets_the_closed_form() {
    let pi = core::f64::consts::PI;
    let n = |x: f64| Value::Num(x);
    // (walls, gap, side_gap, s, round, faces)
    let cases = [
        ("back", 0.0, 0.0, 1.0, false, 11),
        ("back", 0.0, 0.0, 2.0, false, 11),
        ("back", 0.0, 0.0, 2.0, true, 11),
        ("back", 0.0, 0.0, 4.0, false, 11),
        ("back", 1.0, 0.0, 3.0, false, 11),
        // the default: the blend stops short of the wall (the whole ring)
        ("back", 1.0, 0.0, 0.5, false, 11),
        // the corner: the cut-offs apart (a + s = 7 < 5 sqrt 2), then overlapping (9 > 5 sqrt 2)
        ("back+side", 0.0, 0.0, 2.0, false, 14),
        ("back+side", 0.0, 0.0, 4.0, false, 13),
        ("back+side", 0.0, 1.0, 3.0, false, 12),
        ("back+side", 0.5, 0.5, 1.0, false, 13),
        ("back+sides", 1.0, 0.5, 2.5, true, 15),
        // the rim touching all three walls' feet (PF5983): each touch parts the blend
        ("back+sides", 0.0, 0.0, 2.0, false, 17),
        ("back+sides", 0.0, 0.0, 2.0, true, 17),
        ("back+sides", 0.0, 0.0, 4.0, false, 15),
        // touching the side walls' alone, the band past the back wall's foot
        ("back+sides", 0.1, 0.0, 2.0, false, 16),
    ];
    let a = 5.0;
    for (walls, gap, side_gap, s, round, faces) in cases {
        let blend = if round { "round" } else { "chamfer" };
        let m = sample(
            "hole_tangent_wall",
            &[
                ("walls", text(walls)),
                ("gap", n(gap)),
                ("side_gap", n(side_gap)),
                ("s", n(s)),
                ("blend", text(blend)),
            ],
        );
        let at = format!("{walls} gap {gap} side_gap {side_gap} s {s} {blend}");
        // the plate and back wall less the hole, plus each side wall's part in front of the
        // back wall (y 0..20)
        let mut body = 40.0 * 30.0 * 10.0 + 40.0 * 10.0 * 10.0 - pi * a * a * 5.0;
        let mut cut = vec![(a + gap, pi / 2.0)];
        if walls != "back" {
            body += (20.0 - a - side_gap) * 20.0 * 10.0;
            cut.push((a + side_gap, 0.0));
        }
        if walls == "back+sides" {
            body += (20.0 - a - side_gap) * 20.0 * 10.0;
            cut.push((a + side_gap, pi));
        }
        let truth = body - removed(a, s, &cut, round);
        let v = m.volume.map_or(f64::NAN, |v| v.0);
        // scx's volume integrates to about 1e-10 relative; the quadrature is better than 1e-11
        assert!(
            (v - truth).abs() <= 1e-8 * truth,
            "{at}: {v} against {truth}"
        );
        assert_eq!(m.counts.map(|c| c[0]), Some(faces), "{at}: {m:?}");
        assert!(m.unmet.is_empty(), "{at}: {m:?}");
    }
}

/// The closed form's own checks: the draft's back-wall values, and with no wall in reach the
/// whole ring (chamfer: pi s^2 (a + s/3)).
#[test]
fn the_iw2_closed_form_holds_its_known_values() {
    let pi = core::f64::consts::PI;
    let back = [(5.0, pi / 2.0)];
    let v = 16000.0 - pi * 125.0;
    for (s, round, want) in [
        (1.0, false, 15592.314391792),
        (2.0, false, 15546.538019442),
        (4.0, false, 15352.727014971),
        (1.0, true, 15600.857051143),
        (2.0, true, 15581.424948297),
        (4.0, true, 15501.154560427),
    ] {
        let got = v - removed(5.0, s, &back, round);
        assert!((got - want).abs() < 2e-9, "s {s} round {round}: {got}");
    }
    let ring = removed(5.0, 2.0, &[(50.0, 0.0)], false);
    let want = pi * 4.0 * (5.0 + 2.0 / 3.0);
    assert!((ring - want).abs() < 1e-11 * want, "{ring} {want}");
}

/// `box_sphere_cap`'s `edges` choice (row PF6403) near the touch at R = 10 sqrt 2: `all` picks
/// the 24 arcs and every piece of a cube edge in the body, however short. The cube edges are
/// found here apart from the pick, by their ends: both on one line where two coordinates are 10
/// in size. Centred there are 12 while R > 10 sqrt 2 (2 sqrt(R^2 - 200) long: 0.0075 mm at 5e-7
/// above) and none at or below it, where the circles touch. Off centre the edges left are those
/// nearer the ball's centre than R: moved 6 along x, 4 round +x (10.8) and 4 along x (14.1);
/// moved 6 along x and y, +x +y (5.7) and 2 more on each of +x and +y (10.8). The unblended body
/// is as the case expects it at each of them.
#[test]
fn box_sphere_cap_all_takes_every_cube_edge_left_beside_the_touch() {
    let path = format!("{}/cases/box_sphere_cap.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let touch = 200.0_f64.sqrt();
    let on_cube_edge = |a: [f64; 3], b: [f64; 3]| {
        let same = |i: usize| (a[i].abs() - 10.0).abs() <= 1e-6 && (a[i] - b[i]).abs() <= 1e-6;
        (0..3).filter(|&i| same(i)).count() == 2
    };
    for (r, x, y, cube_edges) in [
        (15.0, 0.0, 0.0, 12),
        (touch + 5e-6, 0.0, 0.0, 12),
        (touch + 5e-7, 0.0, 0.0, 12),
        (touch, 0.0, 0.0, 0),
        (touch - 5e-7, 0.0, 0.0, 0),
        (touch - 5e-6, 0.0, 0.0, 0),
        (12.0, 0.0, 0.0, 0),
        (15.0, 6.0, 0.0, 8),
        (15.0, 6.0, 6.0, 5),
    ] {
        let place = [
            ("R", Value::Num(r)),
            ("x", Value::Num(x)),
            ("y", Value::Num(y)),
        ];
        let mut plain = place.to_vec();
        plain.push(("blend", text("none")));
        let m = sample("box_sphere_cap", &plain);
        assert!(m.outcome.rank >= 3 && m.unmet.is_empty(), "R {r}: {m:?}");
        for nurbs in ["off", "on"] {
            let took = |edges: &str| {
                let mut point = place.to_vec();
                point.extend([("edges", text(edges)), ("nurbs", text(nurbs))]);
                let case = load(&source, &at(&point)).unwrap_or_else(|e| panic!("{e}"));
                let node = case
                    .nodes
                    .iter()
                    .position(|n| matches!(n, scx_lab::case::Node::Blend { .. }))
                    .unwrap_or_else(|| panic!("no blend"));
                blend_targets(&case, node, Mode::Sample).unwrap_or_else(|x| panic!("{x:?}"))
            };
            let (body, all) = took("all");
            let (_, arcs) = took("arcs");
            let left: Vec<_> = body
                .edges()
                .filter(|e| on_cube_edge(e.start().point().to_array(), e.end().point().to_array()))
                .map(scx_brep::Edge::id)
                .collect();
            let at = format!("R {r} at ({x}, {y}), nurbs {nurbs}");
            assert_eq!(left.len(), cube_edges, "{at}");
            assert!(left.iter().all(|e| !arcs.contains(e)), "{at}");
            assert!(left.iter().chain(&arcs).all(|e| all.contains(e)), "{at}");
            assert_eq!(all.len(), left.len() + arcs.len(), "{at}");
        }
    }
}

/// `torus_groove_rim`'s sphere (PF6361): the profile's integrals over arcs in the (rho, z)
/// half plane by Green's theorem, an arc of the circle about `(cr, cz)` of radius `r` from
/// angle `a0` to `a1`: (the area's line integral, the moment rho's), each with the sign of
/// the boundary's sense.
fn arc_integrals(cr: f64, cz: f64, r: f64, a0: f64, a1: f64) -> (f64, f64) {
    let (h, m) = (0.5 * (a1 - a0), 0.5 * (a1 + a0));
    let mut out = (0.0, 0.0);
    for (x, w) in gauss_legendre(64) {
        let t = m + h * x;
        let (rho, z) = (cr + r * fmath::cos(t), cz + r * fmath::sin(t));
        let (dr, dz) = (-r * fmath::sin(t), r * fmath::cos(t));
        out.0 += w * h * 0.5 * (rho * dz - z * dr);
        out.1 += w * h * 0.5 * rho * rho * dz;
    }
    out
}

/// The same for the straight segment from `p` to `q`.
fn segment_integrals(p: (f64, f64), q: (f64, f64)) -> (f64, f64) {
    let (dr, dz) = (q.0 - p.0, q.1 - p.1);
    let mut out = (0.0, 0.0);
    for (x, w) in gauss_legendre(64) {
        let s = 0.5 * (x + 1.0);
        let (rho, z) = (p.0 + s * dr, p.1 + s * dz);
        out.0 += w * 0.5 * 0.5 * (rho * dz - z * dr);
        out.1 += w * 0.5 * 0.5 * rho * rho * dz;
    }
    out
}

/// The volume swept about the axis by the region a closed boundary of pieces bounds (Pappus).
fn swept(pieces: &[(f64, f64)]) -> f64 {
    (2.0 * core::f64::consts::PI * pieces.iter().map(|p| p.1).sum::<f64>()).abs()
}

/// `torus_groove_rim` at rs 10: the sphere fills the groove's floor, meeting the torus (12, 5)
/// in two circles at rho 219/24; the volume added to the groove is the lens sphere n tube, two
/// circular segments in closed form; the junction round of radius r on one circle adds the
/// region between the two arcs and its ball's (outside the sphere by r, inside the tube by r),
/// and the junction chamfer d (D59, d along each face's arc) the region between the arcs and
/// the chord. Every pick by side takes one circle or one rim, the two sides apart.
#[test]
fn torus_groove_rim_sphere_junctions_meet_the_closed_forms() {
    use core::f64::consts::PI;
    let name = "torus_groove_rim";
    let (rs, rt, c) = (10.0_f64, 5.0_f64, 12.0_f64);
    let rho_j = (rs * rs - rt * rt + c * c) / (2.0 * c);
    assert!((rho_j - 219.0 / 24.0).abs() < 1e-15);
    let z_j = (rs * rs - rho_j * rho_j).sqrt();
    let (on_sphere, on_tube) = (fmath::atan2(z_j, rho_j), fmath::atan2(z_j, rho_j - c));
    // the lens: the sphere's segment beyond rho_j and the tube's short of it
    let seg = |r: f64, h: f64| r * r * fmath::acos(h / r) - h * (r * r - h * h).sqrt();
    let moment = |r: f64, h: f64| 2.0 / 3.0 * fmath::powf(r * r - h * h, 1.5);
    let lens = 2.0 * PI * (moment(rs, rho_j) + c * seg(rt, c - rho_j) - moment(rt, c - rho_j));
    let groove = 5_626.283_252_893_34; // the case without the sphere: points `unblended`, both kernels
    let base = groove + lens;
    assert!((base - 6_545.677_824).abs() < 1e-6, "{base}");
    let round_adds = |r: f64| {
        let (a, b) = (rs + r, rt - r);
        let cr = (a * a - b * b + c * c) / (2.0 * c);
        let cz = (a * a - cr * cr).sqrt();
        let (ts, tt) = (fmath::atan2(cz, cr), fmath::atan2(cz, cr - c));
        let p1 = (rs * fmath::cos(ts), rs * fmath::sin(ts));
        let p2 = (c + rt * fmath::cos(tt), rt * fmath::sin(tt));
        let b1 = fmath::atan2(p1.1 - cz, p1.0 - cr);
        let mut b2 = fmath::atan2(p2.1 - cz, p2.0 - cr);
        if b2 - b1 > PI {
            b2 -= 2.0 * PI;
        } else if b1 - b2 > PI {
            b2 += 2.0 * PI;
        }
        swept(&[
            arc_integrals(0.0, 0.0, rs, on_sphere, ts),
            arc_integrals(cr, cz, r, b1, b2),
            arc_integrals(c, 0.0, rt, tt, on_tube),
        ])
    };
    let chamfer_adds = |d: f64| {
        let (ts, tt) = (on_sphere - d / rs, on_tube - d / rt);
        let q1 = (rs * fmath::cos(ts), rs * fmath::sin(ts));
        let q2 = (c + rt * fmath::cos(tt), rt * fmath::sin(tt));
        swept(&[
            arc_integrals(0.0, 0.0, rs, on_sphere, ts),
            segment_integrals(q1, q2),
            arc_integrals(c, 0.0, rt, tt, on_tube),
        ])
    };
    assert!((round_adds(1.0) - 9.465_827).abs() < 1e-6);
    assert!((chamfer_adds(1.0) - 30.109_640).abs() < 1e-6);
    for (more, want) in [
        (vec![], base),
        (vec![("jblend", text("round"))], base + round_adds(1.0)),
        (
            vec![
                ("jblend", text("round")),
                ("junction", text("both")),
                ("rj", Value::Num(0.5)),
            ],
            base + 2.0 * round_adds(0.5),
        ),
        (
            vec![("jblend", text("chamfer")), ("junction", text("lower"))],
            base + chamfer_adds(1.0),
        ),
    ] {
        let m = sample(name, &sphere_values(&more));
        let (Some(volume), Some(area)) = (m.volume.map(|v| v.0), m.area.map(|a| a.0)) else {
            panic!("{more:?}: not made: {:?}", m.not_made);
        };
        assert!(m.outcome.rank >= 3, "{more:?}: {}", m.outcome.name);
        assert!(
            (volume - want).abs() <= area * 1e-5,
            "{more:?}: {volume}, not {want} within {}",
            area * 1e-5
        );
    }
    // the picks by side: the junction circles one each, the rims apart and together all
    let path = format!("{}/cases/{name}.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let took = |more: &[(&str, Value)]| {
        let case = load(&source, &at(&sphere_values(more))).unwrap_or_else(|e| panic!("{e}"));
        let node = case
            .nodes
            .iter()
            .rposition(|n| matches!(n, scx_lab::case::Node::Blend { .. }))
            .unwrap_or_else(|| panic!("no blend"));
        let (body, took) =
            blend_targets(&case, node, Mode::Sample).unwrap_or_else(|x| panic!("{x:?}"));
        let z: Vec<f64> = took
            .iter()
            .map(|&e| {
                body.edge(e)
                    .map_or(0.0, |e| e.start().point().to_array()[2])
            })
            .collect();
        (took, z)
    };
    let (upper, zu) = took(&[("jblend", text("round"))]);
    let (lower, zl) = took(&[("jblend", text("round")), ("junction", text("lower"))]);
    let (both, _) = took(&[("jblend", text("round")), ("junction", text("both"))]);
    assert_eq!((upper.len(), lower.len(), both.len()), (1, 1, 2));
    assert!(zu.iter().all(|z| (z - z_j).abs() < 1e-6), "{zu:?}");
    assert!(zl.iter().all(|z| (z + z_j).abs() < 1e-6), "{zl:?}");
    let rim = |side: &str| took(&[("blend", text("round")), ("rim_side", text(side))]);
    let ((up, zu), (down, zd), (all, _)) = (rim("upper"), rim("lower"), rim("both"));
    assert!(
        !up.is_empty() && up.len() == down.len(),
        "{} {}",
        up.len(),
        down.len()
    );
    assert!(zu.iter().all(|&z| z > 4.0) && zd.iter().all(|&z| z < -4.0));
    assert!(up.iter().chain(&down).all(|e| all.contains(e)));
    assert_eq!(up.len() + down.len(), all.len());
}

/// `disc_rim_overflow` with bites 23 degrees apart (Brett's report 47f0895c, row PF8550): the
/// sliver between the bites is a second body, and `between(cyl, top)` takes the top rim of both,
/// every circle of radius 50 at the top and nothing else. These are the edges the viewer marks.
#[test]
fn the_disc_s_top_rim_is_taken_on_the_sliver_between_its_bites_too() {
    let path = format!(
        "{}/cases/disc_rim_overflow.rhai",
        env!("CARGO_MANIFEST_DIR")
    );
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let values = at(&[
        ("at", Value::Num(-85.0)),
        ("turn2", Value::Num(23.0)),
        ("r", Value::Num(10.0)),
    ]);
    let case = load(&source, &values).unwrap_or_else(|e| panic!("{e}"));
    let node = case
        .nodes
        .iter()
        .position(|n| matches!(n, scx_lab::case::Node::Blend { .. }))
        .unwrap_or_else(|| panic!("no blend"));
    let (body, mut took) =
        blend_targets(&case, node, Mode::Sample).unwrap_or_else(|x| panic!("{x:?}"));
    assert_eq!(body.lumps().count(), 2);
    let mut rims: Vec<scx_brep::EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => {
                (c.radius().mm() - 50.0).abs() < 1e-9
                    && [e.start(), e.end()]
                        .iter()
                        .all(|v| (v.point().z - 20.0).abs() < 1e-9)
            }
            _ => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    rims.sort_unstable();
    took.sort_unstable();
    assert_eq!(took, rims);
    // the sliver's arc is the one 0.04 long
    let short = rims
        .iter()
        .filter_map(|e| body.edge(*e))
        .filter(|e| e.start().point().distance(e.end().point()) < 0.1)
        .count();
    assert_eq!(short, 1);
}

/// #2383. The lips in the end face lie on circles about (d, 0) of radii 10 and 14.
/// Measure the angle selected on each circle, adding the pieces across a seam.
/// At angle t the squared distance to the flange axis is d² + r² + 2 d r cos(t).
/// The inner lip stays outside radius 9 and the outer one inside radius 18.
#[test]
fn the_seal_groove_lips_end_first_at_the_bore_then_at_the_outer_wall() {
    use scx_lab::case::{BlendKind, Node};
    use scx_num::vector3d::Point3;

    let source = include_str!("../cases/eccentric_seal_groove.rhai");
    for d in [0.5, 2.0, 4.5] {
        let recipe = |rim| {
            let values = at(&[("d", Value::Num(d)), ("rim", text(rim))]);
            load(source, &values).unwrap_or_else(|e| panic!("{e}"))
        };
        let round = recipe("round");
        let chamfer = recipe("chamfer");
        let pick = |case: &scx_lab::Case, op| {
            let node = case.shown().unwrap_or_else(|| panic!("no result"));
            let Some(Node::Blend {
                kind, size, from, ..
            }) = case.nodes.get(node)
            else {
                panic!("no rim blend");
            };
            assert_eq!((*kind, *size), (op, 0.3));
            (node, from.clone())
        };
        let selection = pick(&round, BlendKind::Round);
        assert_eq!(selection, pick(&chamfer, BlendKind::Chamfer));
        let (body, edges) = blend_targets(&round, selection.0, Mode::Sample)
            .unwrap_or_else(|e| panic!("d={d}: {e:?}"));
        let (mut inner, mut outer) = (0.0, 0.0);
        for id in edges {
            let e = body.edge(id).unwrap_or_else(|| panic!("no edge {id}"));
            let scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                interval,
            } = e.shape()
            else {
                panic!("d={d}: picked a wall curve");
            };
            assert!(c.frame().origin().distance(Point3::new(d, 0.0, 8.0)) < 1e-8);
            let r = c.radius().mm();
            if (r - 10.0).abs() < 1e-8 {
                inner += interval.length();
            } else {
                assert!((r - 14.0).abs() < 1e-8, "d={d}, r={r}");
                outer += interval.length();
            }
        }
        let arc = |cos: f64| 2.0 * fmath::acos(cos.clamp(-1.0, 1.0));
        let inside = arc((9.0 * 9.0 - d * d - 10.0 * 10.0) / (20.0 * d));
        let outside = arc((14.0 * 14.0 + d * d - 18.0 * 18.0) / (28.0 * d));
        assert!((inner - inside).abs() < 1e-6, "d={d}: {inner} vs {inside}");
        assert!(
            (outer - outside).abs() < 1e-6,
            "d={d}: {outer} vs {outside}"
        );
    }
}
