// Written for solidcorex. Apache-2.0.
//! A torus less a box through its tube (row `PF5935`, case lab `torus_box_corner`): the box's
//! upright edges and the curves its faces cut on the torus, rounded.

#![allow(clippy::unwrap_used)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::{block, cut, edges_at, frame, mm, vol, with_cx};

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The torus (major 20, minor 5, about z) less the 32 x 32 box about its axis.
fn body() -> Brep {
    body_of(16.0)
}

/// The torus less the box `|x|, |y| < half`.
fn body_of(half: f64) -> Brep {
    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(20.0),
            mm(5.0),
            cx,
        )
        .unwrap()
        .body
    });
    let side = 2.0 * half;
    cut(&torus, &block([-half, -half, -10.0], [side, side, 20.0]))
}

/// A point on each of the four cut curves meeting at the box's upright edge at `(-16, 16)`
/// (`x` or `y` at 16, the other at 13.5, on the tube), and on that edge (`z` 0).
fn picks() -> Vec<[f64; 3]> {
    let (a, z) = (13.508_954_444_559_343, 4.910_748_522_530_022);
    vec![
        [-16.0, 16.0, 0.0],
        [-16.0, a, -z],
        [-a, 16.0, -z],
        [-16.0, a, z],
        [-a, 16.0, z],
    ]
}

/// The rounded corner at `(-16, 16)`, Sample, against the pin's (040be9a512's repro of one
/// corner, SolidCraft's): the concave N x N fill there takes the net rounds' sections, each
/// two rational arcs with a weight-derivative jump at the join, and before row `PF5935` its
/// homogeneous blend carried that jump into the patch as a crease (`Flaw::Crease` across
/// `v = 0.5`). Now Full-check clean, a solid of 12 faces, the volume the pin's within 1e-4.
fn corner(r: f64, pin: f64) {
    let b = body();
    let edges = edges_at(&b, &picks());
    let done = with_proofs(Proofs::Sample, |cx| {
        scx_blend::blend_with(
            &b,
            &[scx_blend::BlendAsk {
                edges: edges.clone(),
                size: scx_blend::Size::Radius(mm(r)),
                section: scx_surface::blend::Section::Circle,
            }],
            &scx_blend::BlendOptions::default(),
            cx,
        )
    })
    .unwrap();
    let body = done.done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    assert_eq!(body.faces().count(), 12);
    // rounding a concave corner takes material away: below the unrounded body's volume
    let v = vol(&body);
    assert!(v < vol(&b), "{v}");
    assert!((v - pin).abs() < 1e-4 * pin, "{v} against the pin's {pin}");
}

#[test]
fn a_torus_box_corner_rounded_half_has_no_crease() {
    corner(0.5, 7_583.869_055);
}

#[test]
fn a_torus_box_corner_rounded_one_has_no_crease() {
    corner(1.0, 7_566.045_733);
}

/// A point on each of the sixteen cut curves, and one on each of the four upright edges.
fn every_pick() -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    picks_of(16.0)
}

/// [`every_pick`] of [`body_of`] `half`.
fn picks_of(half: f64) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let a = 13.508_954_444_559_343_f64;
    let out = (half * half + a * a).sqrt() - 20.0;
    let z = (25.0 - out * out).sqrt();
    let (mut curves, mut uprights) = (Vec::new(), Vec::new());
    for s in [-1.0, 1.0] {
        for t in [-1.0, 1.0] {
            uprights.push([half * s, half * t, 0.0]);
            for sz in [-1.0, 1.0] {
                curves.push([half * s, a * t, z * sz]);
                curves.push([a * t, half * s, z * sz]);
            }
        }
    }
    (curves, uprights)
}

/// Every cut curve rounded `r` and every upright edge `k` in one blend, against the rolling
/// ball's volume `truth`: row `PF6158`. The ball of `r` inside the torus rolls along the flat
/// walls and round the upright rounds' cylinders, its centre on the torus of tube `5 - r` and
/// `r` off the walls (at a corner on the cylinder of radius `k + r` about the upright round's
/// axis); the volume is `2 z dx^dy` integrated over the torus outside its contact and over
/// the band of arcs between its two contacts (Gauss-Legendre, 24 to 96 points agreeing to
/// 1e-9). The corner's face before that row cut the upright round at a constant height,
/// 1.2 mm3 above the ball's at `r` 1.
fn every_edge(proofs: Proofs, r: f64, k: f64, truth: f64) {
    let b = body();
    let (curves, uprights) = every_pick();
    let ask = |pts: &[[f64; 3]], size: f64| scx_blend::BlendAsk {
        edges: edges_at(&b, pts),
        size: scx_blend::Size::Radius(mm(size)),
        section: scx_surface::blend::Section::Circle,
    };
    let asks = [ask(&curves, r), ask(&uprights, k)];
    assert_eq!((asks[0].edges.len(), asks[1].edges.len()), (16, 4));
    let done = with_proofs(proofs, |cx| {
        scx_blend::blend_with(&b, &asks, &scx_blend::BlendOptions::default(), cx)
    })
    .unwrap();
    let body = done.done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    let v = vol(&body);
    assert!(
        (v - truth).abs() < 1e-8 * truth,
        "{v} against the ball's {truth}, {} faces",
        body.faces().count()
    );
}

/// The pin gives 7545.050634 (case lab point `corner_1`).
#[test]
fn every_edge_of_a_torus_box_rounded_one_is_the_rolling_ball_s() {
    every_edge(Proofs::Sample, 1.0, 1.0, 7_545.050_625_303);
}

/// The pin gives 7579.967353 (case lab point `corner_half`).
#[test]
fn every_edge_of_a_torus_box_rounded_half_is_the_rolling_ball_s() {
    every_edge(Proofs::Sample, 0.5, 0.5, 7_579.967_341_953);
}

/// The proving mode builds the same body.
#[test]
fn every_edge_of_a_torus_box_rounded_one_is_the_rolling_ball_s_proving() {
    every_edge(Proofs::Prove, 1.0, 1.0, 7_545.050_625_303);
}

/// The upright rounds of another radius than the curves': the ball rolls round them all the
/// same. The pin gives 7556.377992 and 7585.899937 for the larger uprights and refuses the
/// smaller (`NotSolidBecause`), where the ball still fits.
#[test]
fn every_edge_of_a_torus_box_with_other_uprights_is_the_rolling_ball_s() {
    every_edge(Proofs::Sample, 1.0, 1.5, 7_556.378_010_283);
    every_edge(Proofs::Sample, 0.5, 1.0, 7_585.899_909_972);
    every_edge(Proofs::Sample, 1.0, 0.9, 7_543.340_989_579);
}

/// The upright rounds half the ball's radius: a ball standing on the torus at the edge has its
/// centre past the axis of the upright's cylinder, and the band check read the ball across
/// that cylinder, which takes all of the part there, as the band's: refused `TooLarge` at
/// 0.4898, though the ball fits (its centre curve is defined all round the corner and bends
/// less than `1 / r`). The pin refuses it too.
#[test]
fn a_ball_twice_the_upright_round_is_the_rolling_ball_s() {
    every_edge(Proofs::Sample, 0.5, 0.25, 7_578.508_844_199);
}

/// The proving mode builds the other sizes too.
#[test]
fn every_edge_of_a_torus_box_at_the_plain_sizes_is_the_rolling_ball_s_proving() {
    every_edge(Proofs::Prove, 0.5, 0.5, 7_579.967_341_953);
    every_edge(Proofs::Prove, 1.0, 1.5, 7_556.378_010_283);
    every_edge(Proofs::Prove, 1.0, 0.9, 7_543.340_989_579);
}

/// The proving mode's bodies at the sizes whose sections or whose shared arc's speed the
/// sampled mode misread.
#[test]
fn every_edge_of_a_torus_box_with_other_uprights_is_the_rolling_ball_s_proving() {
    every_edge(Proofs::Prove, 0.5, 1.0, 7_585.899_909_972);
    every_edge(Proofs::Prove, 0.5, 0.25, 7_578.508_844_199);
}

/// A ball of 1.5 cannot pass the corner at all: it touches the torus from inside, so its centre
/// is at most `20 + 5 - r` from the torus's axis, and rolling round an upright of `k` its
/// centre passes `sqrt(2) (16 - k) + k + r` from it on the diagonal. That needs
/// `2 r <= 25 - 16 sqrt(2) + k (sqrt(2) - 1)`: `r` 1.4970 at `k` 1.5, 1.3934 at `k` 1. Its
/// round folds before that ([`largest_that_rolls`]: 1.3245 and 1.1390). At uprights 1 the
/// refusal names that size, and it builds. So it does at uprights 1.5, where every pick has
/// the one size asked: the size named is the curves' own, beside uprights as asked (taken
/// down with them, the ball's limit falls too and it folds again). The pin refuses both.
#[test]
fn a_ball_with_no_room_at_the_corner_is_refused_with_one_that_builds() {
    let b = body();
    let (curves, uprights) = every_pick();
    let ask = |pts: &[[f64; 3]], size: f64| scx_blend::BlendAsk {
        edges: edges_at(&b, pts),
        size: scx_blend::Size::Radius(mm(size)),
        section: scx_surface::blend::Section::Circle,
    };
    // the asks in either order: the passes round the uprights first whatever the order, so the
    // curves are ask 0 of their pass and, asked last, ask 1 of the request
    let blend = |r: f64, k: f64, curves_first: bool| {
        let (c, u) = (ask(&curves, r), ask(&uprights, k));
        let asks = if curves_first { [c, u] } else { [u, c] };
        with_proofs(Proofs::Sample, |cx| {
            scx_blend::blend_with(&b, &asks, &scx_blend::BlendOptions::default(), cx)
        })
    };
    for (k, curves_first) in [(1.5, true), (1.0, true), (1.0, false)] {
        let at = format!("{k}, curves first {curves_first}");
        let (named, radius, fits) = match blend(1.5, k, curves_first).unwrap_err() {
            scx_blend::InsertError::Plan(scx_blend::PlanError::Trace {
                ask,
                cause: scx_blend::TraceError::BallFolds { radius, fits, .. },
            }) => (ask, radius, fits),
            other => panic!("{at}: {other:?}"),
        };
        // the curves' ask, at the size it was asked
        assert_eq!(named, usize::from(!curves_first), "{at}");
        assert!((radius - 1.5).abs() < 1e-12, "{at}: {radius}");
        let fits = fits.unwrap_or_else(|| panic!("{at}: no size named"));
        let truth = largest_that_rolls(16.0, k);
        assert!(
            fits <= truth && truth - fits < 2e-2,
            "{at}: {fits} against {truth}"
        );
        // that ask alone at the size named, the other as asked
        let built = blend(fits, k, curves_first).unwrap_or_else(|e| panic!("{at}: {fits}: {e:?}"));
        let report = with_cx(|cx| scx_check::check(&built.done.body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{at}: {fits}: {report:?}");
    }
}

/// The largest ball that rolls round the corner past an upright of `k` without its round
/// folding, in closed form on the corner's diagonal. There the centre is `rho = D + q` from
/// the torus's axis (`D = sqrt(2) (half - k)`, `q = k + r`), `h = rho - 20` out and
/// `z = sqrt((5 - r)^2 - h^2)` up, its path level, and its curvature vector is `1 / q` toward
/// the upright's axis and `h D / (q rho z)` up: a direction inside the round's own arc, which
/// runs from the upright's foot up to the torus's. The rolling ball's envelope is a surface
/// only where `r` times that curvature is under 1.
fn largest_that_rolls(half: f64, k: f64) -> f64 {
    let bends = |r: f64| {
        let (d, q) = (2f64.sqrt() * (half - k), k + r);
        let h = d + q - 20.0;
        let z = ((5.0 - r) * (5.0 - r) - h * h).sqrt();
        let (across, up) = (1.0 / q, h * d / (q * (d + q) * z));
        r * (across * across + up * up).sqrt()
    };
    let (mut lo, mut hi) = (0.01, 2.0);
    for _ in 0..60 {
        let r = 0.5 * (lo + hi);
        // no height at all (not a number) is no room for the centre
        if bends(r) < 1.0 { lo = r } else { hi = r }
    }
    lo
}

/// A ball that folds again at the first size named is on the operation's one budget (row
/// `PF4948`): on a unit less than the whole search takes, spent past its second fold, the
/// budget is said spent and no size is named.
#[test]
fn a_ball_folding_twice_stays_on_the_operation_s_budget() {
    use scx_blend::{BlendAsk, BlendOptions, InsertError, NamedFit, PlanError, TraceError};
    let b = body_of(16.0);
    let (curves, uprights) = picks_of(16.0);
    let mut edges = edges_at(&b, &curves);
    edges.extend(edges_at(&b, &uprights));
    let doc = Document::default();
    let ask = [BlendAsk {
        edges,
        size: scx_blend::Size::Radius(mm(1.5)),
        section: scx_surface::blend::Section::Circle,
    }];
    let at = |limit: u64, named_fit: NamedFit| {
        let opts = BlendOptions {
            named_fit,
            ..BlendOptions::default()
        };
        let mut own = scx_brep::op::PlainCx::with_budget(limit);
        let e = scx_blend::blend_with(&b, &ask, &opts, &mut own.cx(&doc)).unwrap_err();
        (e, own.charged())
    };
    let fits = |e: &InsertError| match e {
        InsertError::Plan(PlanError::Trace {
            cause: TraceError::BallFolds { fits, .. },
            ..
        }) => fits.unwrap(),
        e => panic!("{e:?}"),
    };
    let (first, _) = at(u64::MAX, NamedFit::Estimated);
    let (named, whole) = at(u64::MAX, NamedFit::Built);
    // the first size folded again: the one named is of a later build
    assert!(fits(&named) < fits(&first), "{named:?} {first:?}");
    match at(whole - 1, NamedFit::Built).0 {
        InsertError::Exhausted(x) | InsertError::Plan(PlanError::Exhausted(x)) => {
            assert_eq!(x.limit, whole - 1);
        }
        e => panic!("{whole}: {e:?}"),
    }
}

/// Every edge of the corner in one ask of 1.5 (row `PF7081`, a user's design: a wall of
/// `25 - 16.5 sqrt(2)`, 1.665, on the corner's diagonal). No ball of 1.5 stands there: its centre needs
/// `r (3 - sqrt(2)) <= 25 - sqrt(2) half`, 1.050 at 16.5. Before that row the rounds of the
/// top ran through those of the bottom, a body with crossing loops. It is refused `BallFolds`,
/// and the size named is the ask's own, the uprights taken down with the curves; it builds, Full
/// clean. Proving, it is within 0.3 % under the largest that rolls beside uprights of its own
/// size. Sampling, a round that folds a little is cut along its crease (row `PF7108`), and the
/// size named is over that one, and under the largest ball that stands there.
#[test]
fn one_size_with_no_room_at_the_corner_names_the_one_that_fits_every_edge() {
    for (half, proofs) in [
        (16.0, Proofs::Sample),
        (16.5, Proofs::Sample),
        (16.5, Proofs::Prove),
    ] {
        let at = format!("{half} {proofs:?}");
        let b = body_of(half);
        let (curves, uprights) = picks_of(half);
        let mut edges = edges_at(&b, &curves);
        edges.extend(edges_at(&b, &uprights));
        let blend = |r: f64| {
            let ask = scx_blend::BlendAsk {
                edges: edges.clone(),
                size: scx_blend::Size::Radius(mm(r)),
                section: scx_surface::blend::Section::Circle,
            };
            with_proofs(proofs, |cx| {
                scx_blend::blend_with(&b, &[ask], &scx_blend::BlendOptions::default(), cx)
            })
        };
        let (radius, fits) = match blend(1.5).unwrap_err() {
            scx_blend::InsertError::Plan(scx_blend::PlanError::Trace {
                cause: scx_blend::TraceError::BallFolds { radius, fits, .. },
                ..
            }) => (radius, fits),
            other => panic!("{at}: {other:?}"),
        };
        assert!((radius - 1.5).abs() < 1e-12, "{at}: {radius}");
        let fits = fits.unwrap_or_else(|| panic!("{at}: no size named"));
        // the largest `r` with `r = largest_that_rolls(half, r)`, from above: the limit grows
        // with the uprights
        let truth = (0..60).fold(1.5, |r, _| largest_that_rolls(half, r));
        let stands = (25.0 - 2f64.sqrt() * half) / (3.0 - 2f64.sqrt());
        let [low, high] = match proofs {
            Proofs::Prove => [0.997 * truth, truth],
            _ => [truth, stands],
        };
        assert!(
            low < fits && fits <= high,
            "{at}: {fits} against {low} to {high}"
        );
        let built = blend(fits).unwrap_or_else(|e| panic!("{at}: {fits}: {e:?}"));
        let report = with_cx(|cx| scx_check::check(&built.done.body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{at}: {fits}: {report:?}");
        assert_eq!(report.class, Class::Solid, "{at}");
    }
}

/// Above a half of `(20 + 5 sqrt(3) / 2) / sqrt(2)`, 17.204, no one size rolls round the
/// corner without folding, however small (row `PF7081`): with uprights of the ball's own size `r` times the
/// curvature of its centre's path tends to `sqrt(1 / 4 + (h / 2 z)^2)` as `r` falls to 0, `h` and
/// `z` the sharp corner's place on the tube ([`largest_that_rolls`]). Refused, and no size named:
/// scx builds no round there, which does not say that none exists.
#[test]
fn a_corner_no_one_size_rolls_round_names_none() {
    let b = body_of(17.5);
    let (curves, uprights) = picks_of(17.5);
    let mut edges = edges_at(&b, &curves);
    edges.extend(edges_at(&b, &uprights));
    let ask = scx_blend::BlendAsk {
        edges,
        size: scx_blend::Size::Radius(mm(0.25)),
        section: scx_surface::blend::Section::Circle,
    };
    let refused = with_proofs(Proofs::Sample, |cx| {
        scx_blend::blend_with(&b, &[ask], &scx_blend::BlendOptions::default(), cx)
    })
    .unwrap_err();
    assert!(
        matches!(
            refused,
            scx_blend::InsertError::Plan(scx_blend::PlanError::Trace {
                cause: scx_blend::TraceError::BallFolds { fits: None, .. },
                ..
            })
        ),
        "{refused:?}"
    );
}

/// Round a small upright the ball's centre turns tighter than the ball
/// ([`largest_that_rolls`]: 0.8608 at uprights 0.5), so a ball of 1 folds there. Proving, it is
/// refused by name with the radius that fits; the pin refuses it too. Sampling, it is cut along
/// its crease ([`creased`]), as at one size.
#[test]
fn a_ball_too_large_to_turn_round_the_upright_is_refused_with_the_one_that_fits() {
    let refused = rounded(16.0, 1.0, 0.5, Proofs::Prove).unwrap_err();
    let scx_blend::InsertError::Plan(scx_blend::PlanError::Trace {
        cause:
            scx_blend::TraceError::BallFolds {
                radius,
                fits: Some(fits),
                ..
            },
        ..
    }) = refused
    else {
        panic!("{refused:?}");
    };
    assert!((radius - 1.0).abs() < 1e-12, "{radius}");
    let truth = largest_that_rolls(16.0, 0.5);
    assert!((fits - truth).abs() < 2e-3, "{fits} against {truth}");
}

/// The ball of 1 round uprights of 0.5: a crease where the two sizes differ.
#[test]
fn a_ball_that_folds_round_a_small_upright_leaves_a_crease() {
    creased(16.0, 1.0, 0.5, 7538.41642);
}

/// The sixteen cut curves of [`body`] `b`.
fn cut_curves(b: &Brep) -> Vec<EdgeId> {
    let (a, z) = (13.508_954_444_559_343, 4.910_748_522_530_022);
    let mut pts = Vec::new();
    for s in [-1.0, 1.0] {
        for sz in [-1.0, 1.0] {
            for t in [-a, a] {
                pts.push([16.0 * s, t, z * sz]);
                pts.push([t, 16.0 * s, z * sz]);
            }
        }
    }
    let edges = edges_at(b, &pts);
    assert_eq!(edges.len(), 16);
    edges
}

/// `edges` of `b` rounded 0.5 under Sample: Full-check clean, a solid of 13 faces (the pin's
/// 15, less the two rounds it splits at the torus's seam: row PF7705, docs/12
/// `seam-split-blend-face`), the pin's volume within 1e-6.
fn all_curves(b: &Brep, edges: Vec<EdgeId>) {
    let done = with_proofs(Proofs::Sample, |cx| {
        scx_blend::blend_with(
            b,
            &[scx_blend::BlendAsk {
                edges,
                size: scx_blend::Size::Radius(mm(0.5)),
                section: scx_surface::blend::Section::Circle,
            }],
            &scx_blend::BlendOptions::default(),
            cx,
        )
    })
    .unwrap();
    let body = done.done.body;
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    assert_eq!(body.faces().count(), 13);
    let (v, pin) = (vol(&body), 7_578.000_837);
    assert!((v - pin).abs() < 1e-6 * pin, "{v} against the pin's {pin}");
}

/// All sixteen cut curves rounded 0.5, Sample (case lab `torus_box_corner` point `curves`):
/// before row `PF5935` the mitre at `(-16, 16, -3.37)` was refused as untraced, its rib's end
/// on the shared row `2.3e-15` short of it where the mirror-image corners' reach it. Now
/// Full-check clean, a solid of 13 faces, the volume the pin's (7578.000837) within 1e-6 and
/// the rolling ball's (7578.02, integrated) within 1e-5.
#[test]
fn a_torus_box_with_all_cut_curves_rounded_builds() {
    let b = body();
    let edges = cut_curves(&b);
    all_curves(&b, edges);
}

/// All sixteen cut curves rounded, the uprights left sharp, over the sizes: row `PF11522`. Two
/// rounds meet past the upright between them, in the plane at 45 degrees, where one ball touches
/// the torus and both walls. Their traces ran short of it where the tangents' estimate fell just
/// inside the trace's reach (15.25 to 15.7 at 0.5), and where the rails turn along each other by
/// the largest size with a mitre, `(25 - r) / sqrt 2 - r` (16.8 of 16.824). The rib between them
/// leaves the upright toward the torus; a march set off along the chord went the other way where
/// the rib ends lower than it starts (at 0.5 from 16 on). The volumes are an integral of the ball
/// rolled along one wall as far as that plane, sixteen times over.
fn at_every_size(proofs: Proofs, sizes: &[(f64, f64, f64)]) {
    for &(half, r, truth) in sizes {
        let b = body_of(half);
        let edges = edges_at(&b, &picks_of(half).0);
        assert_eq!(edges.len(), 16);
        let ask = scx_blend::BlendAsk {
            edges,
            size: scx_blend::Size::Radius(mm(r)),
            section: scx_surface::blend::Section::Circle,
        };
        let done = with_proofs(proofs, |cx| {
            scx_blend::blend_with(&b, &[ask], &scx_blend::BlendOptions::default(), cx)
        });
        let body = done
            .map_err(|e| format!("half {half}, r {r}: {e}"))
            .unwrap()
            .done
            .body;
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "half {half}, r {r}: {report:?}");
        assert_eq!(report.class, Class::Solid);
        let v = vol(&body);
        assert!(
            (v - truth).abs() < 2e-8 * truth,
            "half {half}, r {r}: {v} against {truth}"
        );
    }
}

#[test]
fn a_torus_box_s_cut_curves_round_at_every_size_with_a_mitre() {
    let sizes = [
        (15.25, 0.5, 8_329.913_189),
        (15.4, 0.25, 8_196.306_867),
        (15.4, 0.5, 8_190.848_912),
        (15.5, 1.0, 8_065.802_674),
        (15.7, 0.5, 7_894.699_335),
        (16.35, 0.75, 7_166.405_652),
        (16.8, 0.5, 6_655.562_698),
        (16.81, 0.5, 6_643.447_436),
    ];
    at_every_size(Proofs::Sample, &sizes);
}

#[test]
fn a_torus_box_s_cut_curves_round_at_every_size_with_proofs() {
    let sizes = [
        (15.4, 0.5, 8_190.848_912),
        (16.55, 0.25, 6_966.045_113),
        (16.81, 0.5, 6_643.447_436),
    ];
    at_every_size(Proofs::Prove, &sizes);
}

/// The two upper cut curves of the upright at `(-half, half)` alone, rounded 0.25 (row `PF11522`):
/// the two cut curves beyond, not asked for, run on past their old ends to the rounds. Each ends
/// a few units in the last place off the last knot of its own curve, and the curve joined there
/// kept a span of that length: no tangent, or a kink, at the old vertex (13 of these sizes had it
/// before the row under Sample, 15.3 to 15.7 built with it since). Clean, with no such span in
/// any edge.
fn two_curves(proofs: Proofs, halves: &[f64]) {
    for &half in halves {
        let b = body_of(half);
        let mut picks = picks_of(half).0;
        picks.retain(|p| {
            p[2] > 0.0 && ((p[0] == -half && p[1] > 0.0) || (p[1] == half && p[0] < 0.0))
        });
        assert_eq!(picks.len(), 2);
        let ask = scx_blend::BlendAsk {
            edges: edges_at(&b, &picks),
            size: scx_blend::Size::Radius(mm(0.25)),
            section: scx_surface::blend::Section::Circle,
        };
        let done = with_proofs(proofs, |cx| {
            scx_blend::blend_with(&b, &[ask], &scx_blend::BlendOptions::default(), cx)
        });
        let body = done
            .map_err(|e| format!("half {half}: {e}"))
            .unwrap()
            .done
            .body;
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "half {half}: {report:?}");
        assert_eq!(report.class, Class::Solid);
        for e in body.edges() {
            if let scx_brep::EdgeShape::Curve { curve, .. } = e.shape()
                && let scx_curve::Curve::Nurbs(n) = curve
            {
                let spans = n
                    .knots()
                    .iter()
                    .zip(n.knots().iter().skip(1))
                    .map(|(a, b)| b - a);
                let least = spans.filter(|&w| w > 0.0).fold(f64::INFINITY, f64::min);
                assert!(least > 1e-9, "half {half}, {}: {least:e}", e.id());
            }
        }
        if half == 15.4 {
            // solidcore's
            assert!((vol(&body) - 8_197.546_618).abs() < 1e-4, "{}", vol(&body));
        }
    }
}

#[test]
fn two_cut_curves_of_a_torus_box_round_with_no_fault_where_the_others_run_on() {
    two_curves(Proofs::Sample, &[15.4, 15.7, 16.0, 17.0]);
}

#[test]
fn two_cut_curves_of_a_torus_box_round_with_no_fault_where_the_others_run_on_proving() {
    two_curves(Proofs::Prove, &[15.5, 17.0]);
}

/// The same in a mirror, its curves asked for in the other order: every rib's rounds change
/// sides and each turn's branch may be read from its other end. The rib leaves its side point
/// 90.6 degrees off the chord to the rails' crossing (89.4 the other way), so its way there is
/// the branch's, from the order of its two ends along it, and never the chord's.
#[test]
fn a_mirrored_torus_box_with_all_cut_curves_rounded_builds() {
    let b = body();
    let edges = cut_curves(&b).into_iter().rev().collect();
    let mirror = Affine::reflection(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.3, 1.0, 0.2));
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(&mirror.unwrap(), &doc).unwrap();
    all_curves(&d.finish(&doc).unwrap().0, edges);
}

/// `edges` of the NURBS twin of [`body`] moved `x` along the x axis, rounded `r`: Full-check
/// clean, a solid of `faces` faces, the volume `truth` within 1e-8 (row `PF6938`). Geometry
/// promotion is off for the blend and the check, so no net is read back as its torus or plane.
fn on_twin(proofs: Proofs, x: f64, picks: &[[f64; 3]], r: f64, faces: usize, truth: f64) {
    let report = twin_report(proofs, x, picks, r, faces, truth).0;
    assert!(report.is_clean(), "r {r} at x {x}, {proofs:?}: {report:?}");
}

/// [`on_twin`], a pair of faces the Full check cannot decide left to the caller: its report, which
/// has no finding, and the faces the blend made.
fn twin_report(
    proofs: Proofs,
    x: f64,
    picks: &[[f64; 3]],
    r: f64,
    faces: usize,
    truth: f64,
) -> (scx_check::Findings, Vec<FaceId>) {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut d = body().edit();
    d.transform(&Affine::translation(Vec3::new(x, 0.0, 0.0)), &doc)
        .unwrap();
    let moved = d.finish(&doc).unwrap().0;
    let twin = scx_bodyq::nurbs_twin(&moved, &[]).unwrap().body;
    let at: Vec<[f64; 3]> = picks.iter().map(|p| [p[0] + x, p[1], p[2]]).collect();
    let ask = scx_blend::BlendAsk {
        edges: edges_at(&twin, &at),
        size: scx_blend::Size::Radius(mm(r)),
        section: scx_surface::blend::Section::Circle,
    };
    assert_eq!(ask.edges.len(), picks.len());
    let what = format!("r {r} at x {x}, {proofs:?}");
    let done = scx_blend::blend_with(&twin, &[ask], &scx_blend::BlendOptions::default(), &mut cx)
        .map_err(|e| format!("{what}: {e:?}"))
        .unwrap();
    let made = done.made.iter().map(scx_blend::MadeFace::face).collect();
    let out = done.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{what}: {report:?}");
    assert_eq!(report.class, Class::Solid, "{what}");
    assert_eq!(out.faces().count(), faces, "{what}");
    let v = vol(&out);
    assert!(
        (v - truth).abs() < 1e-8 * truth,
        "{what}: {v} against {truth}"
    );
    (report, made)
}

/// The upright edges of the NURBS twin rounded 1, in both modes, in place and far off: before
/// row `PF6943` the check read a thin strip of a net as the plane across it and named two
/// crossings of faces 3 mm apart. The volume is `2 z` over the torus outside the rounded
/// square (Gauss-Legendre, 48 and 96 points agreeing to 1e-10); the pin gives 7596.117233065.
#[test]
fn the_uprights_of_a_torus_box_s_twin_round_clean() {
    let (_, uprights) = every_pick();
    for x in [0.0, 2000.0] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            on_twin(proofs, x, &uprights, 1.0, 9, 7_596.117_233_065_54);
        }
    }
}

/// Row `PF7282`: every edge of the NURBS twin at 1 and at 0.5, the uprights first and the cut
/// curves then rolled round them, against [`every_edge`]'s truths. Before that row the two
/// passes were kept to walls stored as planes, and the one pass sent the ball on from a cut
/// curve onto the upright's round, where no asked edge runs on (`trace_roll_on`). The pin gives
/// 7545.050633 and 7579.967353 on its nets.
/// It is row `PF7176`'s negative control too: with the crossing onto the upright's round dropped as
/// past an End's cap, the one pass built both sizes as clean solids of 27 faces, 3.26 and 0.27 mm3
/// too large.
/// The faces: the body's 5, one round an edge (12) and one patch a corner (8). The torus's own seam
/// crosses two of the cut curves and parts neither round (row `PF7073`).
#[test]
fn every_edge_of_a_torus_box_s_twin_is_the_rolling_ball_s() {
    let (mut picks, uprights) = every_pick();
    picks.extend(uprights);
    // the twin's faces keep their ids, and so does the torus under the blend
    let before = body();
    let is_torus = |f: FaceId| {
        before
            .face(f)
            .is_some_and(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
    };
    // the pairs the check may leave open under Prove: at 0.5 seven, five of which were proved
    // before the rails' rates were the stations' own (row PF6126): row PF8872 is to prove them again
    for (r, truth, open) in [(1.0, 7_545.050_625_303, 2), (0.5, 7_579.967_341_953, 7)] {
        on_twin(Proofs::Sample, 0.0, &picks, r, 25, truth);
        // the same solid under Prove, whose Full check finds nothing wrong and leaves a few pairs
        // undecided, each the torus and a round of this blend where the intersector cannot tell
        // whether the two nearly touching faces meet (row PF8538)
        let (report, made) = twin_report(Proofs::Prove, 0.0, &picks, r, 25, truth);
        assert!(report.undecided.len() <= open, "r {r}: {report:?}");
        for u in &report.undecided {
            let scx_check::Undecided::SsiRefused {
                a,
                b,
                cause: scx_ssi::SsiError::Unresolved { .. },
            } = u
            else {
                panic!("r {r}: {u:?}");
            };
            assert!(
                (is_torus(*a) && made.contains(b)) || (is_torus(*b) && made.contains(a)),
                "r {r}: {u:?}, made {made:?}"
            );
        }
    }
}

/// The torus less the upright prism between four cylinders of one radius about axes `m` from
/// its own, their arcs meeting at `(+-16, +-16)`: [`body`] with bulging walls.
fn bulging(m: f64) -> Brep {
    let radius = scx_num::fmath::hypot(16.0 + m, 16.0);
    let wall = |d: [f64; 2]| {
        with_cx(|cx| {
            // the seam stands on the far side, off the prism
            let f = frame(
                [-m * d[0], -m * d[1], -10.0],
                [0.0, 0.0, 1.0],
                [-d[0], -d[1], 0.0],
            );
            scx_make::cylinder(&f, mm(radius), mm(20.0), cx)
                .unwrap()
                .body
        })
    };
    let [a, b, c, d] = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]].map(wall);
    let tool = crate::sc::common(&crate::sc::common(&a, &c), &crate::sc::common(&b, &d));
    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(20.0),
            mm(5.0),
            cx,
        )
        .unwrap()
        .body
    });
    cut(&torus, &tool)
}

/// Row `PF7282`: the odd edge's walls need not be planes. Every edge of the torus cut by
/// bulging walls ([`bulging`], axes 40 off) rounded 1, on the analytic body and on its NURBS
/// twin with geometry promotion off, is the rolled ball's. The truth is [`every_edge`]'s integral
/// with the walls' arcs for its lines (24, 48 and 96 points agree to 1e-10); the same integral
/// gives the flat walls' two truths. The faces are 25 as in
/// [`every_edge_of_a_torus_box_s_twin_is_the_rolling_ball_s`].
#[test]
fn every_edge_of_a_torus_cut_by_bulging_walls_is_the_rolling_ball_s() {
    let truth = 5_774.620_559_589;
    let b = bulging(40.0);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    // the walls' edges, seams (one face on both sides) left out
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let fs: Vec<_> = e.fins().map(|f| f.face).collect();
            let wall = |f: &FaceId| {
                matches!(
                    b.face(*f).unwrap().surface(),
                    scx_surface::Surface::Cylinder(_)
                )
            };
            fs.first() != fs.last() && fs.iter().any(wall)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let runs = [
        ("analytic", &b, Proofs::Sample),
        ("analytic", &b, Proofs::Prove),
        ("nets", &twin, Proofs::Sample),
    ];
    for (form, on, proofs) in runs {
        let what = format!("{form}, {proofs:?}");
        let doc = Document::default();
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = scx_blend::BlendAsk {
            edges: edges.clone(),
            size: scx_blend::Size::Radius(mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let out = scx_blend::blend_with(on, &[ask], &scx_blend::BlendOptions::default(), &mut cx)
            .map_err(|e| format!("{what}: {e:?}"))
            .unwrap()
            .done
            .body;
        let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
        assert!(report.is_clean(), "{what}: {report:?}");
        assert_eq!(report.class, Class::Solid, "{what}");
        assert_eq!(out.faces().count(), 25, "{what}");
        let v = vol(&out);
        assert!(
            (v - truth).abs() < 1e-8 * truth,
            "{what}: {v} against {truth}"
        );
    }
}

/// The upright at `(-16, 16)` and the cut curve of `x = -16` above it rounded `r` in one blend
/// under Sample, on [`body`] or (`nets`) its NURBS twin.
fn one_curve(nets: bool, r: f64) -> Result<(Brep, scx_check::Findings), scx_blend::InsertError> {
    let mut b = body();
    if nets {
        b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    }
    let picks = [
        [-16.0, 16.0, 0.0],
        [-16.0, 13.508_954_444_559_343, 4.910_748_522_530_022],
    ];
    let ask = scx_blend::BlendAsk {
        edges: edges_at(&b, &picks),
        size: scx_blend::Size::Radius(mm(r)),
        section: scx_surface::blend::Section::Circle,
    };
    with_proofs(Proofs::Sample, |cx| {
        let done = scx_blend::blend_with(&b, &[ask], &scx_blend::BlendOptions::default(), cx)?;
        let found = scx_check::check(&done.done.body, cx, Scope::Full).unwrap();
        Ok((done.done.body, found))
    })
}

/// The least cosine between the normals of neighbours on an even grid inside `s`, a patch over
/// the unit square.
fn least_turn(s: &scx_surface::Surface) -> f64 {
    let n = 100;
    let at = |i: i32, j: i32| {
        let mid = |k: i32| (f64::from(k) + 0.5) / f64::from(n);
        let uv = scx_num::vector2d::Point2::new(mid(i), mid(j));
        let n = s.normal(uv, [scx_nurbs::Approach::Above; 2]);
        Vec3::from(n.unwrap())
    };
    let mut least = 1.0_f64;
    for i in 0..n - 1 {
        for j in 0..n - 1 {
            for (k, l) in [(i + 1, j), (i, j + 1)] {
                least = least.min(at(i, j).dot(at(k, l)));
            }
        }
    }
    least
}

/// [`least_turn`] of the fitted patches at the corner: the NURBS faces whose middle lies by it.
fn corner_turns(b: &Brep) -> Vec<f64> {
    let middle = scx_num::vector2d::Point2::new(0.5, 0.5);
    b.faces()
        .map(|f| f.surface().clone())
        .filter(|s| {
            matches!(s, scx_surface::Surface::Nurbs(_))
                && s.point(middle).distance(Point3::new(-16.0, 16.0, 4.25)) < 2.0
        })
        .map(|s| least_turn(&s))
        .collect()
}

/// Row `PF7352`: one upright and one of the cut curves at its end, the third edge there left
/// sharp. The extended round's rib is the straight line in the round's parameters, as the
/// pin's; scx cut the round by a plane instead, up to 0.02 mm off, and the patch folded. The
/// nets also needed the torus face carried on past its side for the round's rail to meet. The
/// corner's patch is a fill with no closed form, so the volumes are the pin's (no true one is
/// known), and that no patch turns over is read on its own normals.
#[test]
fn one_upright_and_one_cut_curve_of_a_torus_box_round_together() {
    for (r, pin) in [(0.5, 7_587.729_961_440), (0.25, 7_588.332_200_178)] {
        for nets in [false, true] {
            let (b, found) = one_curve(nets, r).unwrap_or_else(|e| panic!("{r} {nets}: {e:?}"));
            assert_eq!(found.class, Class::Solid, "{r} {nets}");
            assert!(found.list.is_empty(), "{r} {nets}: {:?}", found.list);
            // what the check leaves undecided: on the nets a crossing at the cut curve's other
            // end, rounded alone too. The search for a fold in the corner's patch ends on both
            // (row `PF7199`; on the analytic body at 0.25 it ran out of work beside the point side)
            let open: Vec<bool> = found
                .undecided
                .iter()
                .map(|u| match u {
                    scx_check::Undecided::LoopsCross { near, .. } => nets && near.y < -15.0,
                    _ => false,
                })
                .collect();
            assert!(
                open.iter().all(|&known| known),
                "{r} {nets}: {:?}",
                found.undecided
            );
            assert!(open.len() <= 1, "{r} {nets}: {:?}", found.undecided);
            assert!(
                !found
                    .unchecked
                    .iter()
                    .any(|(_, o)| *o == scx_num::cert::Owed::BlendFaceFold),
                "{r} {nets}: {:?}",
                found.unchecked
            );
            assert_eq!(b.faces().count(), 8, "{r} {nets}");
            let v = vol(&b);
            assert!((v - pin).abs() < 1e-4, "{r} {nets}: {v} against {pin}");
            let patches = corner_turns(&b);
            assert_eq!(patches.len(), 1, "{r} {nets}");
            assert!(patches.iter().all(|&c| c > 0.0), "{r} {nets}: {patches:?}");
        }
    }
}

/// Row `PF7352`: at 1 the corner is refused by name in both forms and at 0.75 on the analytic
/// body: its patch turns over against the cut curve's round. The pin builds all of them turned
/// over (docs/12 `pin-torus-box-one-curve-folded-patch`). The nets' patch turns later: at 0.75
/// it keeps one sense along each side (below), and at 0.765 two of its sides meet in one line.
#[test]
fn a_folded_corner_of_a_torus_box_is_refused_by_name() {
    for (r, nets) in [(0.75, false), (1.0, false), (1.0, true)] {
        let e = one_curve(nets, r).err().map(|e| format!("{e:?}"));
        assert!(
            e.as_ref().is_some_and(|e| e.contains("Folded { side: 0 }")),
            "{r} {nets}: {e:?}"
        );
    }
    let e = one_curve(true, 0.765).err().map(|e| format!("{e:?}"));
    assert!(
        e.as_ref().is_some_and(|e| e.contains("FlatCorner")),
        "{e:?}"
    );
}

/// Row `PF7352`: at 0.75 the nets' patch goes into itself along the extended round's rib at a
/// twelfth of its largest rate, which is no fold: the body builds, no finding against it, and
/// no neighbouring normals of the patch are a quarter turn apart. No true volume is known.
#[test]
fn a_patch_near_its_fold_on_the_nets_of_a_torus_box_builds() {
    let (b, found) = one_curve(true, 0.75).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert_eq!(b.faces().count(), 8);
    let patches = corner_turns(&b);
    assert_eq!(patches.len(), 1);
    assert!(patches.iter().all(|&c| c > 0.0), "{patches:?}");
}

/// Every edge of [`body_of`] `half` in one body: the curves at `r`, the uprights at `k`.
fn rounded(half: f64, r: f64, k: f64, proofs: Proofs) -> Result<Brep, scx_blend::InsertError> {
    let b = body_of(half);
    let (curves, uprights) = picks_of(half);
    let ask = |pts: &[[f64; 3]], size: f64| scx_blend::BlendAsk {
        edges: edges_at(&b, pts),
        size: scx_blend::Size::Radius(mm(size)),
        section: scx_surface::blend::Section::Circle,
    };
    let asks = [ask(&curves, r), ask(&uprights, k)];
    with_proofs(proofs, |cx| {
        scx_blend::blend_with(&b, &asks, &scx_blend::BlendOptions::default(), cx)
    })
    .map(|d| d.done.body)
}

/// Past [`largest_that_rolls`] the round of each corner crosses itself, on the corner's diagonal
/// plane by symmetry, and is cut there (row `PF7108`, a user's report): `truth` is the volume a
/// ball of the size covers inside the part, by a search over all its places and by an integral
/// over the round cut at the plane, agreeing within 5e-5. The eight cut lines lie in the
/// diagonal planes, each half of the round on its own side of one, to the edge's own bound.
fn creased(half: f64, r: f64, k: f64, truth: f64) {
    let at = format!("{half} {r} {k}");
    let body = rounded(half, r, k, Proofs::Sample)
        .map_err(|e| format!("{at}: {e:?}"))
        .unwrap();
    let v = vol(&body);
    assert!((v - truth).abs() < 1e-4, "{at}: {v} against {truth}");
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{at}: {report:?}");
    assert_eq!(report.class, Class::Solid, "{at}");
    assert!(owes_the_cover(&body), "{at}");
    // off the plane |x| = |y|, signed
    let off = |p: Point3| (p.x.abs() - p.y.abs()) / 2f64.sqrt();
    let mut cut = 0;
    for e in body.edges() {
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let on = |x: f64| curve.point(interval.min() + interval.length() * x);
        if !(1..8).all(|i| off(on(f64::from(i) / 8.0)).abs() < 1e-5) {
            continue;
        }
        cut += 1;
        let mut sides = Vec::new();
        for f in e.fins() {
            let face = body.face(f.face).unwrap();
            let far = face
                .uses()
                .filter_map(|u| match u.edge().shape() {
                    scx_brep::EdgeShape::Curve { curve, interval } => {
                        Some(off(curve.point(interval.mid())))
                    }
                    scx_brep::EdgeShape::Collapsed => None,
                })
                .fold(0.0_f64, |a, x| if x.abs() > a.abs() { x } else { a });
            sides.push(far > 0.0);
        }
        sides.sort_unstable();
        assert_eq!(sides, [false, true], "{at}");
    }
    assert_eq!(
        cut,
        8 * 3,
        "{at}: a cut is the crease and a ball's circle at each end"
    );
}

#[test]
fn a_ball_that_folds_a_little_at_the_corner_leaves_a_crease() {
    for (half, r, truth) in [
        (15.75, 1.5, 7747.77620),
        (16.0, 1.25, 7509.27786),
        (16.25, 1.0, 7257.93830),
        (16.5, 0.75, 6993.98375),
        (16.75, 0.5, 6717.47510),
        (17.0, 0.25, 6428.37325),
    ] {
        creased(half, r, r, truth);
    }
}

/// The two where the folded round holds more than the ball leaves: 6121.0648 and 6412.2400.
#[test]
fn a_ball_that_folds_far_at_the_corner_leaves_a_crease() {
    creased(17.25, 0.25, 0.25, 6121.06323);
    creased(17.0, 0.5, 0.5, 6412.22471);
}

/// The full check asks the creased round's faces for folds and leaves some open: their nets turn
/// back just past the crease (row `PF7199`). Each is owed (`Owed::BlendFaceFold`) in every mode,
/// so the body is clean and not proved.
#[test]
fn a_creased_round_s_face_left_open_is_owed() {
    let body = rounded(16.5, 0.75, 0.75, Proofs::Sample).unwrap();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let report = with_proofs(proofs, |cx| {
            scx_check::check(&body, cx, Scope::Full).unwrap()
        });
        assert!(report.is_clean() && !report.is_proved(), "{report:?}");
        let owed: Vec<_> = report
            .unchecked
            .iter()
            .filter(|(_, o)| *o == scx_num::cert::Owed::BlendFaceFold)
            .collect();
        assert!(!owed.is_empty(), "{:?}", report.unchecked);
        for (at, _) in owed {
            let scx_brep::Entity::Face(f) = at else {
                panic!("{at:?}");
            };
            let face = body.face(*f).unwrap();
            assert!(
                matches!(face.surface(), scx_surface::Surface::Procedural(_)),
                "{f:?}"
            );
        }
    }
}

/// The debt outlives an edit elsewhere (row `PF9283`): a check of the edit does not search the
/// creased round's faces again, and still lists each of those the full check leaves open, so
/// the body never reads proved for having been edited.
#[test]
fn a_creased_round_s_face_left_open_is_owed_after_an_edit_elsewhere() {
    use scx_num::cert::{Basis, Owed, Recorded};
    use scx_num::units::{Accuracy, Length};
    let base = rounded(16.5, 0.75, 0.75, Proofs::Sample).unwrap();
    let open = |found: &scx_check::Findings| -> Vec<scx_brep::Entity> {
        let owed = found.unchecked.iter();
        owed.filter(|x| x.1 == Owed::BlendFaceFold)
            .map(|x| x.0)
            .collect()
    };
    // A vertex off one of the faces left open: the edit there leaves that face as it was.
    let before = with_proofs(Proofs::Sample, |cx| {
        scx_check::check(&base, cx, Scope::Feature).unwrap()
    });
    let left = open(&before);
    let clear = |v: &scx_brep::Vertex<'_>, f: &scx_brep::Entity| {
        v.edges()
            .all(|e| e.fins().all(|fin| scx_brep::Entity::Face(fin.face) != *f))
    };
    let away = base
        .vertices()
        .find(|v| left.iter().any(|f| clear(v, f)))
        .unwrap()
        .id();
    let mut d = base.clone().into_draft();
    d.vertex_mut(away).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(3.0 * base.resolution().zone().mm())).unwrap(),
        basis: Basis::Measured,
    }));
    let doc = Document::with_resolution(base.resolution());
    let edited = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let [whole, edit, since] = with_proofs(proofs, |cx| {
            [
                scx_check::check(&edited, cx, Scope::Feature).unwrap(),
                scx_check::check_edit(&edited, &base, None, cx, Scope::Feature).unwrap(),
                scx_check::check_since(&edited, &base, None, &[], cx, Scope::Feature).unwrap(),
            ]
        });
        let left = open(&whole);
        assert!(!left.is_empty(), "{proofs:?}");
        for found in [&edit, &since] {
            let listed = open(found);
            assert!(
                left.iter().all(|f| listed.contains(f)),
                "{proofs:?}: {left:?} {listed:?}"
            );
            assert!(!found.is_proved(), "{proofs:?}");
        }
        assert!(edit.spent.work < whole.spent.work, "{proofs:?}");
    }
}

/// Prove refuses the fold as before: that no other ball covers the round is not proved.
#[test]
fn a_creased_corner_is_refused_proving() {
    let e = rounded(16.5, 0.75, 0.75, Proofs::Prove).unwrap_err();
    assert!(format!("{e:?}").contains("BallFolds"), "{e:?}");
}

/// Whether `body` records the crease's sampled decision (`Owed::BallsCover`).
fn owes_the_cover(body: &Brep) -> bool {
    body.noted()
        .iter()
        .any(|n| n.owes() == Some(scx_num::cert::Owed::BallsCover))
}

/// Every edge of [`body_of`] `half` at the one size `r`, sampling: refused `BallFolds` at one of
/// those edges and at that size, with a size named that is smaller, no larger than the largest
/// ball that stands at the corner, and builds, Full clean.
fn refused_with_a_size_that_builds(half: f64, r: f64) {
    let at = format!("{half} {r}");
    let b = body_of(half);
    let (curves, uprights) = picks_of(half);
    let mut edges = edges_at(&b, &curves);
    edges.extend(edges_at(&b, &uprights));
    let blend = |r: f64| {
        let ask = scx_blend::BlendAsk {
            edges: edges.clone(),
            size: scx_blend::Size::Radius(mm(r)),
            section: scx_surface::blend::Section::Circle,
        };
        with_proofs(Proofs::Sample, |cx| {
            scx_blend::blend_with(&b, &[ask], &scx_blend::BlendOptions::default(), cx)
        })
    };
    let (edge, radius, fits) = match blend(r).map(|_| ()).unwrap_err() {
        scx_blend::InsertError::Plan(scx_blend::PlanError::Trace {
            cause:
                scx_blend::TraceError::BallFolds {
                    edge, radius, fits, ..
                },
            ..
        }) => Ok((edge, radius, fits)),
        other => Err(format!("{at}: {other:?}")),
    }
    .unwrap();
    assert!(edges.contains(&edge), "{at}: {edge:?}");
    assert!((radius - r).abs() < 1e-12, "{at}: {radius}");
    let fits = fits.ok_or_else(|| format!("{at}: no size named")).unwrap();
    let stands = (25.0 - 2f64.sqrt() * half) / (3.0 - 2f64.sqrt());
    assert!(0.0 < fits && fits < r && fits <= stands, "{at}: {fits}");
    let built = blend(fits)
        .map_err(|e| format!("{at}: {fits}: {e:?}"))
        .unwrap();
    let report = with_cx(|cx| scx_check::check(&built.done.body, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{at}: {fits}: {report:?}");
    assert_eq!(report.class, Class::Solid, "{at}: {fits}");
}

/// Either side of the size the ball folds at, 1.2312 at half 16. Under it the round is whole and
/// owes nothing for a crease; over it, once the crease is longer than its two opened ends, it is
/// cut, and the volume goes on along the same line; between, it is refused by name. The volumes
/// are a search's over every place a ball of the size stands inside the part.
#[test]
fn the_crease_is_born_where_the_ball_first_folds() {
    let largest = (0..60).fold(1.5, |r, _| largest_that_rolls(16.0, r));
    assert!(1.23 < largest && largest < 1.2313, "{largest}");
    let whole = rounded(16.0, 1.23, 1.23, Proofs::Sample).unwrap();
    let (v, truth) = (vol(&whole), 7512.83515);
    assert!((v - truth).abs() < 1e-4, "{v} against {truth}");
    assert!(!owes_the_cover(&whole));
    refused_with_a_size_that_builds(16.0, 1.2313);
    creased(16.0, 1.2315, 1.2315, 7512.57335);
}

/// Toward the largest ball that stands at the corner, 1.0503 at half 16.5 and 1.2732 at 16.25
/// (`(25 - sqrt 2 half) / (3 - sqrt 2)`), the centre bends ever more sharply on the diagonal and
/// the crease reaches almost from foot to foot (row `PF8731`). Read through too few stations, or
/// with another ball's cover told by a derivative's sign, sound creases were refused from 0.95 on.
/// The volumes are the integral's over the round cut at the plane.
#[test]
fn a_crease_near_the_largest_ball_that_stands_is_cut() {
    for (half, r, truth) in [
        (16.25, 1.2, 7221.19446),
        (16.25, 1.24, 7211.48211),
        (16.25, 1.26, 7206.19467),
        (16.5, 0.9, 6974.11928),
        (16.5, 0.95, 6965.73200),
        (16.5, 1.04, 6947.52899),
    ] {
        creased(half, r, r, truth);
    }
}

/// Just under that size the crease is not on the net to the tolerance; past it no ball stands on
/// the diagonal and the rounds of the two sides meet round a neck (row `PF7132`). Both are refused
/// by name, with a smaller size that builds.
#[test]
fn a_ball_at_or_past_the_largest_that_stands_is_refused_with_a_size_that_builds() {
    refused_with_a_size_that_builds(16.25, 1.27);
    refused_with_a_size_that_builds(16.25, 1.3);
}

/// The march that traces the round at 1.25 meets the joint of the cut edge's spine with an upright
/// round's curve a sliver off its own vertex. Its first span there, 2.0e-5 mm long, took the whole
/// move that joins the two, bent 95 per mm, and the round was refused (row `PF8731`) until such a
/// vertex gave way to the joint's (row `PF8847`). The volume is an integral's over the places a ball
/// stands, which gives those at 1.24 and 1.26 to 5e-5.
#[test]
fn a_crease_is_cut_where_the_march_meets_a_joint_a_sliver_off_its_vertex() {
    creased(16.25, 1.25, 1.25, 7208.87912);
}
