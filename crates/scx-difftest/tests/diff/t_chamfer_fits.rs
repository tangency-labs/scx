// Written for solidcorex. Apache-2.0.
//! Equal chamfers refused as too large name the distance that fits, on the pin's own input
//! bodies, as its tests captured them (rows PF1979, PF1980), and are judged passing over
//! their end faces as rounds are (rows PF1989, PF1990, PF1991).
//!
//! An equal chamfer of distance `d` is, in the pin, the chord of one constant ball, its radius
//! read at the wedge of the edge's middle (`prepare_sized_offsets`), and a radius that fits is
//! named as the distance it has there (`chamfer_fit`). In scx each foot stands `d` along its
//! face from the edge at every station (rulings D59, D70 = B), so the distance that fits is the
//! length along the face from the edge to the point the rail may not pass, and the chamfer
//! builds at the distance named.

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_blend::{GeomError, InsertError};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::units::{Length, Resolution};

/// The body `key` of the captured record `path` (under the pin cases' directory), opened as
/// the rig opens it.
fn opened(path: &str, key: &str) -> scx_import_sc::Opened {
    let gz = std::fs::File::open(super::pin_cases::pin_tests().join("..").join(path)).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let doc = Document::default();
    scx_rig::record::open(&tree(&all[key]).unwrap(), &mut PlainCx::new().cx(&doc)).unwrap()
}

/// The blend of `kind` and `size` on the record edges `picks` of `o`, as the rig maps the
/// app's call, or its refusal.
fn blended(
    o: &scx_import_sc::Opened,
    picks: &[u64],
    kind: &str,
    size: f64,
) -> Result<Brep, InsertError> {
    blended_at(
        &Settings::new(),
        &Document::default(),
        &o.body,
        o,
        picks,
        kind,
        size,
    )
}

/// [`blended`] on `body`, `o`'s at `doc`'s resolution, under `settings`.
fn blended_at(
    settings: &Settings,
    doc: &Document,
    body: &Brep,
    o: &scx_import_sc::Opened,
    picks: &[u64],
    kind: &str,
    size: f64,
) -> Result<Brep, InsertError> {
    let picked: Vec<Json> = picks
        .iter()
        .map(|i| serde_json::json!({ "index": i }))
        .collect();
    let p = serde_json::json!({
        "edges": { "kind": "edge", "picked": picked },
        "kind": kind,
        "sizes": [size],
        "turn": "mitre",
    });
    let (asks, opts) = {
        let mut plain = PlainCx::new();
        let cx = plain.cx(doc);
        scx_rig::blend::asks(
            "blend_dropping",
            &tree(&p).unwrap(),
            scx_rig::Operand::opened(body, &o.index),
            &cx,
        )
        .map_err(|l| format!("{l:?}"))
        .unwrap()
    };
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(doc, settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, &asks, &opts, &mut cx).map(|b| b.done.body)
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(body: &Brep) -> bool {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class
        == Class::Solid
}

/// The cause and fit of an End's too-large refusal, `None` for any other refusal.
fn end_fit(e: &InsertError) -> Option<(&'static str, f64)> {
    match e {
        InsertError::Geom {
            cause:
                cause @ (GeomError::PastSideEdge { fits, .. }
                | GeomError::OverflowsSideEdge { fits, .. }
                | GeomError::PassesOverEndFace { fits, .. }),
            ..
        } => Some((cause.name(), *fits)),
        _ => None,
    }
}

/// Ten of the part's zone, what a held chamfer's fit keeps short of its bound.
fn zone(o: &scx_import_sc::Opened) -> f64 {
    10.0 * o.body.resolution().zone().mm()
}

/// The pin's test `open_sloped_boss_end_refusals_name_the_interior_peak_that_fits` (boss
/// 2..2.6, its record): r 3 cylinder, top cut by the plane through (0, 0, 8) turned 30
/// degrees about x, a slot x in [2, 2.6]. The rim edge from the cylinder's seam at 90 degrees
/// runs round to the slot at `360 - acos(2 / 3)` degrees. The rail on the top is held the
/// distance from the edge along the top (rulings D59, D70 = B), so it still ends on the slot's
/// wall up to the length from the rim to the wall's farthest point from it, the peak: the wall
/// `x = 2` is 1 from the rim at 0 degrees, where the rim runs along y and the section is the
/// plane y = 0. A chamfer over 1 is refused naming 1 less ten of the part's zones, and builds there.
/// The pin rolls a ball scaled at the edge's middle, refuses 1 and names 0.8324581. The volumes
/// are the moving-plane integral of the held section along the rim, run on past the slot to 0
/// degrees and clipped by the wall (adaptive Gauss-Legendre, 40 and 80 steps to a foot's walk
/// agreeing to 1e-10): 1.3898030671 off at 0.5, 5.2690210480 at 0.99.
#[test]
fn a_sloped_boss_chamfer_names_the_length_from_its_edge_to_the_slots_wall() {
    let boss = opened(
        "pin_tests/fillets/bodies/05e7fb6d8168c499.bodies.json.gz",
        "b0",
    );
    for d in [1.001, 1.01, 1.5] {
        let e = blended(&boss, &[4], "chamfer", d).unwrap_err();
        let (cause, named) =
            end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
        assert_eq!(cause, "geom_past_side_edge", "chamfer {d}");
        assert!(
            (named - (1.0 - zone(&boss))).abs() < 1e-9,
            "chamfer {d}: {named}"
        );
        let made = blended(&boss, &[4], "chamfer", named).expect("the size named builds");
        assert!(solid(&made), "chamfer {named}");
    }
    // a traced net is owed to the accuracy asked times its area: the chord between the feet
    // times the edge's speed, from 90 to 311.81 degrees. The miss is the trace's alone where it
    // falls with the accuracy: at the finest at most a quarter of the worst at the two coarsest
    for (d, off, net) in [
        (0.5, 1.389_803_067_1, 8.946_3),
        (0.99, 5.269_021_048_0, 17.627_1),
    ] {
        let misses = [1e-5, 5e-6, 1e-6, 2e-7].map(|acc| {
            let doc = Document::with_resolution(Resolution::new(Length::from_mm(acc)).unwrap());
            let body = boss.body.edit().finish(&doc).unwrap().0;
            let made =
                blended_at(&Settings::new(), &doc, &body, &boss, &[4], "chamfer", d).unwrap();
            assert!(solid(&made), "chamfer {d} to {acc}");
            let miss = volume(&body) - volume(&made) - off;
            assert!(
                miss.abs() <= acc * net,
                "chamfer {d} to {acc}: off {miss:e}"
            );
            miss.abs()
        });
        assert!(
            misses[3] <= 0.25 * misses[0].max(misses[1]),
            "chamfer {d}: the misses do not fall: {misses:?}"
        );
    }
}

/// The same edge chamfered by two distances, 1.5 along the top and 2 down the wall: the top's
/// rail may stand 1 from the rim (above), so the chamfer is refused naming its larger distance
/// at the two in their ratio, `4 / 3`, less ten zones in that ratio, and builds there.
#[test]
fn a_two_distance_chamfer_names_its_larger_distance_with_both_in_their_ratio() {
    let boss = opened(
        "pin_tests/fillets/bodies/05e7fb6d8168c499.bodies.json.gz",
        "b0",
    );
    let doc = Document::default();
    let edge = boss.body.edges().nth(4).unwrap();
    let top = (edge.fins().map(|f| f.face))
        .find(|f| {
            let face = boss.body.face(*f).unwrap();
            matches!(face.surface(), scx_surface::Surface::Plane(_))
        })
        .expect("the top is a plane");
    let of = |largest: f64| {
        let ask = scx_blend::BlendAsk {
            edges: vec![edge.id()],
            size: scx_blend::Size::Chamfer(scx_blend::Chamfer::Distances {
                first: Length::from_mm(0.75 * largest),
                second: Length::from_mm(largest),
                along: top,
            }),
            section: scx_surface::blend::Section::Chord,
        };
        scx_blend::blend(&boss.body, &[ask], &mut PlainCx::new().cx(&doc)).map(|b| b.done.body)
    };
    let e = of(2.0).unwrap_err();
    let (cause, named) = end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
    assert_eq!(cause, "geom_past_side_edge");
    let limit = (1.0 - zone(&boss)) / 0.75;
    assert!((named - limit).abs() < 1e-9, "{named} {limit}");
    assert!(solid(&of(named).expect("the size named builds")));
}

/// The kernel case `cov-junction-boss-tilt-20-root-round`: an R 6 boss on the axis along
/// (sin 20, 0, cos 20) joined into the plate z = 0, its root (two edges) chamfered. Its rail
/// on the wall runs over the boss's cap rim, an edge of the other convexity, past the longest
/// length from the root to the rim along the wall: in the plane y = 0, up the wall's ruling from
/// the plate at `6 tan 20` along the axis to the cap at 2. A chamfer of 1.5 or 0.5, held its
/// distance along the wall (rulings D59, D70 = B), is refused naming that length less the part's
/// zone. The pin names its ball's radius
/// `r* = (6 sin 20 - 2 cos 20) / (1 - sin 20)` scaled at the chain's narrowest middle wedge,
/// 0.31100896285333424 (row PF1980), over that length: its own law's.
#[test]
fn a_chamfer_over_a_side_edge_of_the_other_convexity_names_its_distance() {
    let root = opened(
        "kernel_cases/fillets/cov-junction-boss-tilt-20-root-round.bodies.json.gz",
        "b12",
    );
    let (s, c) = (
        fmath::sin(20_f64.to_radians()),
        fmath::cos(20_f64.to_radians()),
    );
    let r_star = (6.0 * s - 2.0 * c) / (1.0 - s) - 1e-5;
    // this rail's fit is read to one zone
    let limit = 6.0 * s / c - 2.0 - 0.1 * zone(&root);
    for d in [1.5, 0.5, 0.2] {
        let e = blended(&root, &[5, 6], "chamfer", d).unwrap_err();
        let (cause, named) =
            end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
        assert_eq!(cause, "geom_overflows_side_edge", "chamfer {d}");
        assert!((named - limit).abs() < 1e-9, "chamfer {d}: {named} {limit}");
    }
    // a round names the radius itself
    let e = blended(&root, &[5, 6], "round", 1.5).unwrap_err();
    let (_, fits) = end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
    assert!((fits - r_star).abs() < 1e-9);
}

/// The largest ball's rail meeting end face `F` on a box with a crowned top: the tile chain
/// (record edges 22, 23, 21) is the concave edge where a boss's front wall (y = 3, its corners
/// rounded r 1) meets the top's cylinder (axis along x, r 5). Its End at (3.29, 3.29) is on
/// the hip into the other cylinder `F` (axis along y). Up to a ball of about 0.47 the wall
/// rail comes down onto `F` on the corner's cylinder; past it the rail stays above `F` round
/// the whole corner (at a chamfer of 0.5 it reaches the next wall at z 10.64, over `F`'s
/// 9.58 there), so the blend passes over `F`. The pin refuses every larger size, round or
/// chamfer, naming that ball less the margin: 0.46 for a round, 0.3174873 for the chamfer
/// (its distance at the chain's middle wedge). A chamfer held its distance along the wall
/// (rulings D59, D70 = B) ends on `F` up to the longest length on the corner's cylinder from
/// the edge to `F`, at the corner's end x = 4, y = 3: `F` at `5 + sqrt(24)` over the edge at
/// `5 + sqrt(21)`, less ten of the part's zones.
#[test]
fn a_tile_chamfer_passing_over_its_end_face_is_refused_as_a_round_is() {
    let o = opened(
        "pin_tests/fillets/bodies/76736a981347dfb3.bodies.json.gz",
        "b0",
    );
    let chain = [22, 23, 21];
    // below the fit: the wall rail ends on the end face, on the corner's cylinder
    let built = blended(&o, &chain, "chamfer", 0.3).expect("a chamfer under the fit");
    assert!(solid(&built));
    let on_f = built
        .faces()
        .flat_map(|f| f.uses().map(|u| u.edge()))
        .any(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 1.0].into_iter().any(|t| {
                let p = curve.point(interval.evaluate(t));
                let (fx, fz) = (p.x - 5.0, p.z - 5.0);
                let f = (fx * fx + fz * fz).sqrt() - 5.0;
                let (cx, cy) = (p.x - 4.0, p.y - 4.0);
                let corner = (cx * cx + cy * cy).sqrt() - 1.0;
                p.x < 4.0 - 1e-3 && p.y < 4.0 - 1e-3 && f.abs() < 1e-6 && corner.abs() < 1e-6
            })
        });
    assert!(on_f, "the wall rail ends on the end face");
    let limit = 24_f64.sqrt() - 21_f64.sqrt() - zone(&o);
    // the size named is the largest: it and a hair under it build, a hair over its margin does not
    for size in [limit - 1e-6, limit] {
        let built = blended(&o, &chain, "chamfer", size).expect("a chamfer at the fit");
        assert!(solid(&built), "chamfer {size}");
    }
    for size in [limit + 1.1 * zone(&o), 0.33, 0.38, 0.5, 1.0] {
        let e = blended(&o, &chain, "chamfer", size).expect_err("a chamfer over the fit");
        let (cause, named) =
            end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
        assert_eq!(cause, "geom_passes_over_end_face", "chamfer {size}");
        assert!(
            (named - limit).abs() < 1e-9,
            "chamfer {size}: {named} {limit}"
        );
    }
    // a ball of radius r on the wall y = 3 and the top stands at z = 5 + sqrt(21 + 6 r), which is
    // `F`'s 5 + sqrt(24) at the corner's end where r = 0.5. The size named is the pin's fit margin
    // (a thousand of the edge's tolerances, 0.04) under it, and the rounds between build too
    for size in [0.46, 0.499] {
        let built = blended(&o, &chain, "round", size).expect("a round at the fit");
        assert!(solid(&built), "round {size}");
    }
    for size in [0.501, 0.6, 1.0] {
        let e = blended(&o, &chain, "round", size).expect_err("a round over the fit");
        let (cause, named) =
            end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
        assert_eq!(cause, "geom_passes_over_end_face", "round {size}");
        assert!((named - 0.46).abs() < 1e-9, "round {size}: {named}");
    }
}

/// The ridge chain (record edge 27) ends on a face its rail passes over. A round so large
/// that its rail also runs past its side edge's far end is still named by the ball that ends
/// on the face, 0.65667, the pin's judgement replacing the side edge's (PF1989: scx named the
/// side edge's 1.5). A chamfer is held its distance along both faces (rulings D59, D70 = B) and
/// judged by it: it names a distance that builds, between 0.41 and 0.42. The pin (all fixes)
/// builds 0.41 and fails 0.42 to 1 at its vertices without a fit (it named 0.4298892 when both
/// offsets were the distance, PF1991).
#[test]
fn a_ridge_blend_passing_over_its_end_face_names_the_ball_that_ends_on_it() {
    let o = opened(
        "pin_tests/fillets/bodies/e3719a18c317241a.bodies.json.gz",
        "b0",
    );
    assert!(blended(&o, &[27], "chamfer", 0.41).is_ok());
    for size in [0.42, 0.5, 1.0] {
        let e = blended(&o, &[27], "chamfer", size).expect_err("a chamfer over the fit");
        let (cause, named) =
            end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
        assert_eq!(cause, "geom_passes_over_end_face", "chamfer {size}");
        assert!(0.41 < named && named < 0.42, "chamfer {size}: {named}");
    }
    for size in [1.0, 1.527_522] {
        let e = blended(&o, &[27], "round", size).expect_err("a round over the fit");
        let (cause, named) =
            end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
        assert_eq!(cause, "geom_passes_over_end_face", "round {size}");
        assert!((named - 0.656_67).abs() < 1e-5, "round {size}: {named}");
    }
}

/// The root of a boss leaning 20 degrees on a plate, its bottom disc lifting off the plate
/// along a chord (edges 5 and 6, from the chord's one end to its other), chamfered a little:
/// the rails run on past the chord's ends and meet the disc's rim, which leaves the root at a
/// shallow angle. Both sizes build a solid of one face more. The volumes are derived from the
/// plate, the cylinder and the disc alone (row PF1992): the plate's top cuts the cylinder in
/// an ellipse, and past the plate and the cylinder each section square to it, `s` outwards,
/// adds `1 + k s` over the region between the two feet's chord and the faces, each foot the
/// distance along its face, as far as the disc's plane, the sections run on past the chord's
/// ends until both feet are across it.
#[test]
fn the_leaning_boss_s_root_is_chamfered_past_its_chord_s_ends() {
    let o = opened(
        "kernel_cases/fillets/cov-junction-boss-tilt-20-root-round.bodies.json.gz",
        "b12",
    );
    // a traced net is owed to the accuracy asked times its area: the chord between the feet
    // times the edge's speed, out to where the later foot meets the disc's plane. The miss is
    // the trace's alone where it falls with the accuracy: at 1e-6 at most a quarter of the
    // one at 1e-5
    for (d, truth, net) in [
        (0.05, 38_601.159_581_765, 2.385_5),
        (0.1, 38_601.285_825_882, 4.916_4),
    ] {
        let misses = [1e-5, 5e-6, 1e-6, 2e-7].map(|acc| {
            let doc = Document::with_resolution(Resolution::new(Length::from_mm(acc)).unwrap());
            let body = o.body.edit().finish(&doc).unwrap().0;
            let b = blended_at(&Settings::new(), &doc, &body, &o, &[5, 6], "chamfer", d)
                .unwrap_or_else(|e| panic!("{d} to {acc}: {e:?}"));
            assert!(solid(&b), "{d} to {acc}");
            assert_eq!(b.faces().count(), 10, "{d} to {acc}");
            volume(&b) - truth
        });
        for (acc, miss) in [1e-5, 5e-6, 1e-6, 2e-7].into_iter().zip(misses) {
            assert!(miss.abs() <= acc * net, "{d} to {acc}: {misses:?}");
        }
        assert!(
            misses[2].abs() <= 0.25 * misses[0].abs(),
            "{d}: the misses do not fall: {misses:?}"
        );
    }
}

/// The limits the three tests above find a held chamfer named by are read from the geometry,
/// not tried: the root's, the tile's and the ridge's each build, a solid, at the size named,
/// and at sizes below it.
#[test]
fn a_held_chamfer_builds_at_the_limit_it_is_named() {
    let mut failed = Vec::new();
    for (what, path, key, picks, over, below) in [
        (
            "root",
            "kernel_cases/fillets/cov-junction-boss-tilt-20-root-round.bodies.json.gz",
            "b12",
            &[5_u64, 6][..],
            0.5,
            [0.05, 0.1],
        ),
        (
            "tile",
            "pin_tests/fillets/bodies/76736a981347dfb3.bodies.json.gz",
            "b0",
            &[22, 23, 21],
            0.5,
            [0.1, 0.3],
        ),
        (
            "ridge",
            "pin_tests/fillets/bodies/e3719a18c317241a.bodies.json.gz",
            "b0",
            &[27],
            0.5,
            [0.1, 0.41],
        ),
    ] {
        let o = opened(path, key);
        let e = blended(&o, picks, "chamfer", over).expect_err("a chamfer over the limit");
        let (_, named) = end_fit(&e).unwrap_or_else(|| panic!("no End's too-large refusal: {e:?}"));
        for d in [below[0], below[1], named] {
            match blended(&o, picks, "chamfer", d) {
                Ok(b) if solid(&b) => {}
                Ok(_) => failed.push(format!("{what} {d}: not a solid")),
                Err(e) => failed.push(format!("{what} {d}: {e:?}")),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Asks a chamfer of `d` on the edges `picks` of a case's body, under Prove and under Sample, and
/// checks the volume it removes, that the full check finds nothing and that the body still says
/// each proof it `owes` in that mode.
fn removes(
    path: &str,
    key: &str,
    picks: &[u64],
    d: f64,
    truth: [f64; 2],
    owes: [(Proofs, &[Owed]); 2],
) {
    let o = opened(path, key);
    let doc = Document::default();
    for (proofs, owes) in owes {
        let set = Settings::new().with_proofs(proofs);
        let b = blended_at(&set, &doc, &o.body, &o, picks, "chamfer", d).unwrap();
        assert!(solid(&b), "{key} {proofs:?}: not a solid");
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&b, &mut cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{key} {proofs:?}: {:?}", found.list);
        let took = volume(&o.body) - volume(&b);
        let owed: std::collections::BTreeSet<Owed> = scx_brep::op::sampled_warnings(&b)
            .into_iter()
            .filter_map(|w| match w.kind {
                scx_brep::op::WarningKind::Sampled { owed } => Some(owed),
                _ => None,
            })
            .collect();
        println!("{key} {proofs:?} removes {took:.6}, owes {owed:?}");
        assert!(
            (truth[0]..=truth[1]).contains(&took),
            "{key} {proofs:?} removes {took}, the truth in {truth:?}"
        );
        for w in owes {
            assert!(
                owed.contains(w),
                "{key} {proofs:?} owes {owed:?}, not {w:?}"
            );
        }
    }
}

/// The two edges of a bore tangent to a revolved cut (#14283), chamfered 1 at their distances all
/// along (rows PF1992, PF8076): 47.42434 removed, within 5e-6, by two integrals that share no
/// code. Both take the narrowing into the tangent ends as ruled (D75), so they check the
/// arithmetic and not that rule. The body built before the held law removed 17.47.
///
/// The chamfer's net is owed to the accuracy asked, 1e-5, times its area: the chord between the
/// feet times the edge's speed, 269.42 by the same sections. It is read at
/// that one accuracy: the file's edge stands 9.6e-6 beside the two faces' own meeting at one end, so
/// finer than that the chamfer is refused there. Its construction is sampled in both modes
/// (`ChamferAlong`), and Sample's own retry is said beside that, not in its place (t2 1285P).
#[test]
fn a_held_chamfer_narrows_into_both_ends_of_a_bore_tangent_to_a_revolved_cut() {
    removes(
        "kernel_cases/fillets/14283-chamfer-tangent-bore-edges.bodies.json.gz",
        "b12",
        &[18, 17],
        1.0,
        [47.424_34 - 2.694e-3, 47.424_34 + 2.694e-3],
        [
            (Proofs::Prove, &[Owed::ChamferAlong]),
            (Proofs::Sample, &[Owed::ChamferAlong, Owed::PinRetry]),
        ],
    );
}

/// Row PF8797. The S-shaped chain of a round cut across a wall (#7073), chamfered 3 at its distances all along
/// (row PF1992), is not built yet (row PF8076): refused by name, with no size, where the body
/// built before removed 442.6. The held chamfer removes between 492 and 556, the case's own bound
/// from 400 sections; a later slice builds it and asserts its volume here.
#[test]
fn a_held_chamfer_along_an_s_wall_is_refused_without_a_size() {
    let o = opened(
        "kernel_cases/fillets/t7073-chamfer-holds-its-setback-along-a-cut-across-an-s-wall.bodies.json.gz",
        "b73",
    );
    match blended(&o, &[23, 24, 25, 26, 27], "chamfer", 3.0) {
        Err(InsertError::Geom {
            cause: GeomError::RunOut { .. },
            ..
        }) => {}
        Err(e) => panic!("refused otherwise: {e:?}"),
        Ok(b) => panic!(
            "it builds (solid: {}) and removes {}: assert that",
            solid(&b),
            volume(&o.body) - volume(&b),
        ),
    }
}
