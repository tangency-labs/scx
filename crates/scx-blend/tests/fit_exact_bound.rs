// Written for solidcorex. Apache-2.0.
//! Row `PF6138`: a round too large for a face it uses up exactly is refused naming the bound
//! itself, which builds; a bound reached at a point stays open and is named a margin under it.
//!
//! The faces' fit (`fit::largest_size_on_its_faces`, the pin's) is the least size at which a
//! rail reaches its face's boundary. Where the ball rolls between two planes about a straight
//! edge and the face's every edge sized is a line parallel to it at one distance, the rail at
//! that size lies along the face's whole far boundary at once: the face is used up and the
//! blend is the one just under the bound with that face gone (`fit::Bound::UsedUp`). Where the
//! rail reaches the boundary at a point, a piece of the face would be pinched there: the bound
//! is open and the size named is the pin's fit margin under it (`plan::FIT_MARGIN`, 1000 zones,
//! 0.01 mm here).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::fit_search::{FIT_CANDIDATES, FitRefusal, candidate_under, largest_that_fits};
use scx_blend::{BlendAsk, BlendOptions, InsertError, NamedFit, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::sc::{
    block, cut, edges_at, extrude_xy, mm, polygon, refused, round, sound, union, vol, with_cx,
};

/// The size a too-large refusal names.
fn fits(e: &InsertError) -> f64 {
    match e {
        InsertError::TooLarge { fits, .. } => *fits,
        other => panic!("not refused as too large: {other:?}"),
    }
}

/// The removal of a convex round of a right-angled edge, per mm and radius squared.
const K: f64 = 1.0 - PI / 4.0;

/// Brett's `cylinder_out_of_nowhere` block: 100 x 40 x 40, less a notch y 0..10, z 20..40
/// along its whole length, leaving a lip y 0..10, z 0..20 at the front (volume 140000).
fn lip_block() -> Brep {
    cut(
        &block([0.0; 3], [100.0, 40.0, 40.0]),
        &block([-1.0, -1.0, 20.0], [102.0, 11.0, 21.0]),
    )
}

/// The design's Fillet1: the lip's two outer edges, (y 0, z 0) and (y 0, z 20).
fn lip_edges(b: &Brep) -> Vec<EdgeId> {
    edges_at(b, &[[50.0, 0.0, 0.0], [50.0, 0.0, 20.0]])
}

/// `cylinder_out_of_nowhere`'s Fillet1 past the lip: the lip's top face is 10 wide, so a
/// round of its top edge uses it up at 10 (min(t, h/2), the half-round nose). Every size past
/// it was refused naming 9.99 (the bound less the fit margin), though 10 builds; it now names
/// 10, which builds Full-clean with the nose's closed-form volume (each round removes
/// `k r^2` per mm over the 100 mm), and a hair past 10 is refused naming 10 again.
#[test]
fn a_lip_rounded_past_its_top_face_names_the_face_used_up() {
    let b = lip_block();
    assert!((vol(&b) - 140_000.0).abs() < 1e-6, "{}", vol(&b));
    let lip = lip_edges(&b);
    for r in [10.001, 10.01, 10.5, 12.0] {
        let named = fits(&refused(round(&b, &lip, r)));
        assert!((named - 10.0).abs() < 1e-9, "r {r}: names {named}");
    }
    let named = fits(&refused(round(&b, &lip, 10.5)));
    let nose = round(&b, &lip, named).unwrap_or_else(|e| panic!("at {named}: {e:?}"));
    sound("nose", &nose);
    let want = 140_000.0 - 2.0 * K * 100.0 * 100.0;
    assert!((vol(&nose) - want).abs() < 1e-6, "{} vs {want}", vol(&nose));
}

/// The drag limit SolidCraft caps a fillet's drag at is the size the refusal names
/// (`PreviewState::note_fit`), and its "reduce to fit" the search over built sizes
/// (`fit_search::largest_that_fits`, the refusal's size leading): both stop at 10 on the lip,
/// the face used up, not at 9.99; the search's next grid size up, 10.01, is refused. The pin's
/// next candidate under a bound (`candidate_under`) has none to offer under a bound the refusal
/// names itself.
#[test]
fn the_lip_s_drag_limit_is_its_top_face_used_up() {
    let b = lip_block();
    let lip = lip_edges(&b);
    let asked = 10.5;
    let named = fits(&refused(round(&b, &lip, asked)));
    assert_eq!(candidate_under(named, asked, named), None, "{named}");
    let opts = BlendOptions {
        named_fit: NamedFit::Estimated,
        ..BlendOptions::default()
    };
    let ask = |r: f64| BlendAsk {
        edges: lip.clone(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let search = largest_that_fits(
        asked,
        Some(named),
        FIT_CANDIDATES,
        |r| with_cx(|cx| blend_with(&b, &[ask(r)], &opts, cx)).map(|m| m.done.body),
        FitRefusal::of,
    )
    .unwrap();
    let (r, nose) = search.found.unwrap();
    assert!((r - 10.0).abs() < 1e-9, "{r} in {} tries", search.tried);
    sound("reduced", &nose);
    let past = with_cx(|cx| blend_with(&b, &[ask(10.01)], &opts, cx));
    assert!(
        (fits(&past.unwrap_err()) - 10.0).abs() < 1e-9,
        "past the drag limit"
    );
}

/// The lip with the notch's wall bent in to a ridge at x = 50, 10 from the front there and
/// `ends` at the ends of the notch (x = -1 and 101), its two outer edges rounded as the
/// design's.
fn ridge_lip(ends: f64) -> (Brep, Vec<EdgeId>) {
    let notch = extrude_xy(
        polygon(&[
            [-1.0, -1.0],
            [101.0, -1.0],
            [101.0, ends],
            [50.0, 10.0],
            [-1.0, ends],
        ]),
        vec![],
        20.0,
        41.0,
    );
    let b = cut(&block([0.0; 3], [100.0, 40.0, 40.0]), &notch);
    let top = edges_at(&b, &[[25.0, 0.0, 0.0], [25.0, 0.0, 20.0]]);
    (b, top)
}

/// `edges` of `b` rounded at `r` under `proofs`, the refusal's size confirmed built
/// ([`NamedFit::Built`], the default) or named unbuilt ([`NamedFit::Estimated`]).
fn round_in(
    b: &Brep,
    edges: &[EdgeId],
    r: f64,
    proofs: Proofs,
    named_fit: NamedFit,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        named_fit,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx).map(|m| m.done.body)
}

/// The ridge 15 from the front at the ends: the round of the lip's top edge reaches the
/// wall's ridge vertex at 10, a point, leaving the top face pinched there. The bound is open:
/// every size past it is still refused naming the fit margin under it, 9.99, which builds.
#[test]
fn a_lip_whose_top_face_narrows_to_a_point_names_the_open_bound_less_the_margin() {
    let (b, top) = ridge_lip(15.1);
    for r in [10.5, 12.0] {
        let named = fits(&refused(round(&b, &top, r)));
        assert!((named - 9.99).abs() < 1e-9, "r {r}: names {named}");
    }
    let built = round(&b, &top, 9.99).unwrap_or_else(|e| panic!("at 9.99: {e:?}"));
    sound("under the ridge", &built);
}

/// t2's 1221zzMO reproducer: the ridge only 9e-6 (and 5e-6) off straight, at 10.000009 at
/// the ends, so its two edges lie within the zone of the rail at 10 along their whole length
/// though they meet at a vertex. A round at 10 there left an edge along the two-edge chain
/// (`EdgeAlongChain`, 8.8e-6 apart): the far boundary is two edges, not one line the rail
/// lies on, so the bound is open and the refusal names 9.99, clean under the full check,
/// under Prove and Sample, with the size named confirmed built or not.
#[test]
fn a_lip_under_a_shallow_ridge_names_the_open_bound_less_the_margin() {
    for ends in [10.000_009, 10.000_005] {
        let (b, top) = ridge_lip(ends);
        sound("the shallow ridge", &b);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for named_fit in [NamedFit::Built, NamedFit::Estimated] {
                let case = format!("{ends} {proofs:?} {named_fit:?}");
                let named = fits(&refused(round_in(&b, &top, 10.5, proofs, named_fit)));
                assert!((named - 9.99).abs() < 1e-9, "{case}: names {named}");
                let built = round_in(&b, &top, named, proofs, named_fit)
                    .unwrap_or_else(|e| panic!("{case} at {named}: {e:?}"));
                sound(&case, &built);
            }
        }
    }
}

/// The lip on a lower step: past the lip's top face (10 wide, z 20) the part drops to z 15 at
/// y 10, a convex far edge. The lip's two outer edges rounded as the design's: the round of
/// its top edge uses the face up at 10, then meeting the step's wall at that edge at a right
/// angle; it is named, and builds. (One edge alone rolls past the face and is not refused.)
#[test]
fn a_lip_over_a_step_rounded_past_its_top_face_names_the_face_used_up() {
    let b = union(
        &block([0.0; 3], [100.0, 40.0, 15.0]),
        &block([0.0; 3], [100.0, 10.0, 20.0]),
    );
    let top = edges_at(&b, &[[50.0, 0.0, 0.0], [50.0, 0.0, 20.0]]);
    let named = fits(&refused(round(&b, &top, 10.5)));
    assert!((named - 10.0).abs() < 1e-9, "names {named}");
    let built = round(&b, &top, named).unwrap_or_else(|e| panic!("at {named}: {e:?}"));
    sound("over the step", &built);
    let want = 100.0 * (40.0 * 15.0 + 10.0 * 5.0) - 2.0 * K * 100.0 * 100.0;
    assert!(
        (vol(&built) - want).abs() < 1e-6,
        "{} vs {want}",
        vol(&built)
    );
}

/// The 25,000,000 mm length of t2's 1221zzNE strips.
const LONG: f64 = 25_000_000.0;

/// t2's 1221zzNE strip: the lip's profile in (y, z), [(0, 0), (40, 0), (40, 40), (w, 40),
/// (w, 20), (0, 20)], its top face `w0` wide at x = 0 and `w1` at x = `long`, the two rings
/// joined corner to corner, then turned about z by the angle of cosine `c` and sine `s`; with
/// the lip's two outer edges.
fn long_strip(w0: f64, w1: f64, long: f64, [c, s]: [f64; 2]) -> (Brep, Vec<EdgeId>) {
    let turn = |x: f64, y: f64, z: f64| [c * x - s * y, s * x + c * y, z];
    let ring = |w: f64| {
        [
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 40.0],
            [w, 40.0],
            [w, 20.0],
            [0.0, 20.0],
        ]
    };
    let corners: Vec<Point3> = [(0.0, w0), (long, w1)]
        .iter()
        .flat_map(|&(x, w)| {
            ring(w).map(|[y, z]| {
                let [x, y, z] = turn(x, y, z);
                Point3::new(x, y, z)
            })
        })
        .collect();
    let mut rings: Vec<Vec<usize>> = vec![(0..6).rev().collect(), (6..12).collect()];
    rings.extend((0..6).map(|i| vec![i, (i + 1) % 6, (i + 1) % 6 + 6, i + 6]));
    let b = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let top = edges_at(
        &b,
        &[turn(long / 2.0, 0.0, 0.0), turn(long / 2.0, 0.0, 20.0)],
    );
    (b, top)
}

/// The lip's two outer edges of `b` rounded at 10.5 under Prove refused naming `want` (to
/// 1e-9, or any size if `None`), the size named confirmed built or not, each building clean
/// under the full check.
fn names_and_builds(case: &str, b: &Brep, top: &[EdgeId], want: Option<f64>) -> f64 {
    sound(case, b);
    let mut named = f64::NAN;
    for named_fit in [NamedFit::Built, NamedFit::Estimated] {
        let case = format!("{case} {named_fit:?}");
        named = fits(&refused(round_in(b, top, 10.5, Proofs::Prove, named_fit)));
        if let Some(want) = want {
            assert!((named - want).abs() < 1e-9, "{case}: names {named}");
        }
        let built = round_in(b, top, named, Proofs::Prove, named_fit)
            .unwrap_or_else(|e| panic!("{case} at {named}: {e:?}"));
        sound(&case, &built);
    }
    named
}

/// t2's 1221zzNE and 1221zzNU reproducers: the lip 25,000,000 mm long (and 1,000,000,000 mm),
/// its top face 10 wide at one end and wider at the other, by 0.00002 (two zones) or by a
/// drift under the arithmetic's rounding of the length (2e-8, and 1e-6 over the longer strip).
/// The stored directions agree to their rounding, but the far edge is not the blended edge
/// translated: its ends show no constant width (`fit::translated`), the bound is open and the
/// refusal names 9.99, which builds clean (the end face decides even the smallest drift: named
/// 10.000000000000004, the size was refused past it). The control: the same strip held 10
/// wide is used up and named 10, which builds clean.
#[test]
fn a_long_lip_whose_top_face_drifts_names_the_open_bound_less_the_margin() {
    let along = [1.0, 0.0];
    for (w1, long, want) in [
        (10.000_020, LONG, 9.99),
        (10.000_000_020, LONG, 9.99),
        (10.000_001, 1_000_000_000.0, 9.99),
        (10.0, LONG, 10.0),
    ] {
        let (b, top) = long_strip(10.0, w1, long, along);
        names_and_builds(&format!("{w1} over {long}"), &b, &top, Some(want));
    }
}

/// Rotated constant-width controls: the long lip of constant width turned off the axes. Turned
/// by the 3-4-5 angle its corners stay exact, the far edge is the blended edge exactly
/// translated, and the face is used up at 10. Turned by 30 degrees its corners are rounded:
/// whichever bound its ends show, the size named builds clean.
#[test]
fn a_long_lip_turned_off_the_axes_names_a_size_that_builds() {
    let (b, top) = long_strip(10.0, 10.0, LONG, [0.6, 0.8]);
    names_and_builds("turned 3-4-5", &b, &top, Some(10.0));
    let t = PI / 6.0;
    let (c, s) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let (b, top) = long_strip(10.0, 10.0, LONG, [c, s]);
    let named = names_and_builds("turned 30", &b, &top, None);
    assert!(named <= 10.0 + 1e-9, "turned 30: names {named}");
}
