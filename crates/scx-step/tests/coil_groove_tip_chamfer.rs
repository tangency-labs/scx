// Written for solidcorex. Apache-2.0.
//! Row PF5768 (Brett's user case 32, via SolidCraft): a sphere of radius 10 cut by a
//! triangle-section coil groove (axis z, base z -16, diameter 20, pitch 8, 4 turns, side 3),
//! both groove rims chamfered by 0.3.
//!
//! `data/coil_groove_sphere_g1066.step` is SolidCraft g1066's body before the chamfer, written
//! by SolidCraft (scx 6275ee1dfc): the sphere and the two flanks, the rims split at the
//! sphere's seam and where the coil's outer side touches the equator, so each rim is three
//! edges and the two meet at the groove's two tips (an acute turn on the sphere).
//!
//! The truth (ruling D59): each rim's chamfer stands off both faces by its distance measured
//! along each face's section curve, constant along the rim, and the two bevels meet at the
//! first crossing past each tip (t2's review 1218zzET). The removal is an integral made without
//! the kernel: along each rim its square section between the sphere, the flank and the chord of the
//! two feet, less what the rim's own curvature takes, 7.522936 at 0.3 and 0.208744 at 0.05; and at
//! each tip, the sphere and the flanks taken flat, -0.346099 d^3 for the two chamfers ending in
//! each other: 7.504246 and 0.208657, right to d^4. The pin tapers the setback along each rim (docs/12
//! `coil-groove-rim-chamfer-tapered-setback`), removing 5.60 at 0.3.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, CornerError, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// SolidCraft's volume of the body before the chamfer.
const V0: f64 = 3985.359534850086;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_clean(b: &Brep, what: &str) {
    assert_clean_under(b, what, Settings::new());
}

fn assert_clean_under(b: &Brep, what: &str, settings: Settings) {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{what}: {:?} undecided {:?}",
        found.list,
        found.undecided
    );
    assert_eq!(found.class, Class::Solid, "{what}");
}

/// The body before the chamfer, as SolidCraft wrote it.
fn body() -> Brep {
    let text = include_str!("data/coil_groove_sphere_g1066.step");
    let ex = scx_p21::parse(text).unwrap().exchange;
    let doc = Document::default();
    let got = scx_step::import(
        &ex,
        &scx_step::ReadOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    assert_eq!(got.built.len(), 1);
    assert!(got.built[0].findings.list.is_empty());
    got.built[0].body.clone()
}

/// Each rim's edges (those between the sphere and one flank), by flank.
fn rims(body: &Brep) -> Vec<Vec<EdgeId>> {
    let sphere = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
    };
    let mut by: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for e in body.edges() {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if fs.len() == 2 && sphere(fs[0]) != sphere(fs[1]) {
            let flank = if sphere(fs[0]) { fs[1] } else { fs[0] };
            by.entry(flank).or_default().push(e.id());
        }
    }
    by.into_values().collect()
}

/// The removal of the rim edges `edges` chamfered by `d`, asked in that order; the result
/// checked Full.
fn removal(body: &Brep, edges: Vec<EdgeId>, d: f64) -> f64 {
    let out = chamfered(body, edges, d);
    assert_clean(&out, &format!("d {d}"));
    V0 - vol(&out)
}

/// The rim edges `edges` chamfered by `d`, asked in that order.
fn chamfered(body: &Brep, edges: Vec<EdgeId>, d: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    blend_with(body, &ask, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("d {d}: {e}"))
        .done
        .body
}

/// Both rims, in rim order A B and B A, each rim's edges forward and reversed.
fn orders(body: &Brep) -> Vec<Vec<EdgeId>> {
    let r = rims(body);
    let (a, b) = (r[0].clone(), r[1].clone());
    let rev = |v: &[EdgeId]| v.iter().rev().copied().collect::<Vec<_>>();
    vec![
        [a.clone(), b.clone()].concat(),
        [b.clone(), a.clone()].concat(),
        [rev(&a), rev(&b)].concat(),
    ]
}

#[test]
fn the_g1066_body_imports_as_solidcraft_wrote_it() {
    let b = body();
    assert!((vol(&b) - V0).abs() < 1e-6, "{}", vol(&b));
    assert_eq!(
        (b.faces().count(), b.edges().count(), b.vertices().count()),
        (3, 11, 8)
    );
    let r = rims(&b);
    assert_eq!(r.iter().map(Vec::len).collect::<Vec<_>>(), [3, 3]);
    assert_clean(&b, "imported");
}

/// The integral's removal at 0.3 and 0.05 (module docs), within `d^4 / 2` for what it leaves out.
#[test]
fn both_rims_chamfered_by_0_3_take_the_d59_volume() {
    let b = body();
    for edges in orders(&b) {
        let r = removal(&b, edges, 0.3);
        assert!((r - 7.504_246).abs() < 0.5 * 0.0081, "removal {r}");
    }
}

/// At 0.05 the Full check under Prove leaves one pair open: the two flanks, nets, in a cell of
/// 9e-6 where a chamfer's foot meets the crease along the groove's bottom. Under Sample it finds
/// nothing and leaves nothing undecided. The first order is checked, all take the same.
#[test]
fn both_rims_chamfered_by_0_05_take_the_d59_removal() {
    let b = body();
    for (i, edges) in orders(&b).into_iter().enumerate() {
        let out = chamfered(&b, edges, 0.05);
        if i == 0 {
            assert_clean_under(&out, "d 0.05", Settings::new().with_proofs(Proofs::Sample));
        }
        let r = V0 - vol(&out);
        assert!(
            (r - 0.208_657_183).abs() < 0.5 * 6.25e-6 + 1e-6,
            "order {i}: removal {r}"
        );
    }
}

/// Row PF9477: at 0.8 a rail on the sphere ends short of the other blend's past a tip. The refusal
/// names that rail and how far short it is, not a contact that no intersector looked for.
#[test]
fn a_rail_that_ends_short_of_the_other_is_refused_as_that() {
    let b = body();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let edges = rims(&b).concat();
    let ask = [BlendAsk {
        edges: edges.clone(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.8))),
        section: Section::Chord,
    }];
    let refused = blend_with(&b, &ask, &BlendOptions::default(), &mut cx).unwrap_err();
    let InsertError::CornerSolve {
        cause: CornerError::RailShort { edge, short, .. },
        ..
    } = refused
    else {
        panic!("{refused}");
    };
    assert!(edges.contains(&edge));
    assert!((1.0..3.0).contains(&short), "{short}");
}

/// One rim's edges `edges` chamfered by `d`, its removal. The result, built in Prove mode, is
/// checked Full in both proof modes, and is clean in both with no debt on the flanks' pair
/// (row PF5823: the flanks' corner where the chamfer's foot meets the groove's bottom edge is
/// proved; before, Prove left that corner's cell `Unresolved` and Sample moved the pair to
/// `unchecked` owing `Owed::CrossPairs`).
fn one_rim_removal(body: &Brep, edges: Vec<EdgeId>, d: f64) -> f64 {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    let out = blend_with(body, &ask, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("d {d}: {e}"))
        .done
        .body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
        assert!(
            found.is_clean(),
            "d {d} {proofs:?}: {:?} undecided {:?}",
            found.list,
            found.undecided
        );
        assert_eq!(found.class, Class::Solid, "d {d} {proofs:?}");
        assert!(
            !found
                .unchecked
                .iter()
                .any(|(_, owed)| *owed == Owed::CrossPairs),
            "d {d} {proofs:?}: {:?}",
            found.unchecked
        );
    }
    V0 - vol(&out)
}

/// Row PF5802 under ruling D59 (each foot its distance along its face's section at every
/// station): each rim alone removes `41.7373 d^2` plus its tips' `d^3` closures, the integral
/// of `d^2 sin(alpha) / 2` along it (coord derivation `rim_laws.py`, the drop's
/// `alpha_check.py` geometry), half of PF5768's both-rim estimate. Each builds a solid with no
/// fault ([`one_rim_removal`]): the rail on the sphere is split at the sphere's seam and ends
/// short of both tips, and the sphere's loop is ordered across those two gaps. The pin takes
/// 2.8002 at 0.3 and refuses 0.05 (docs/12 `coil-groove-rim-chamfer-tapered-setback`).
#[test]
fn each_rim_alone_takes_the_d59_removal() {
    let b = body();
    for (d, want) in [(0.3, 3.7564), (0.05, 0.10434)] {
        let mut asks = rims(&b);
        if d < 0.1 {
            let turned = asks.iter().map(|r| r.iter().rev().copied().collect());
            asks.extend(turned.collect::<Vec<_>>());
        }
        let got: Vec<f64> = asks
            .into_iter()
            .map(|rim| one_rim_removal(&b, rim, d))
            .collect();
        // the two rims are mirror images, and the ask's order changes nothing
        for r in &got {
            assert!((r - want).abs() <= 6.0 * d * d * d, "d {d}: removal {r}");
            assert!((r - got[0]).abs() < 1e-6 * got[0], "d {d}: {got:?}");
        }
    }
}
