// Written for solidcorex. Apache-2.0.
//! The Boolean's crossing proof of its result (research 101, row `PF2597`): what
//! `boolean_proved` hands the check, and that the check takes it without changing a verdict.
//!
//! Each case is a union whose result is checked as an edit of operand `a`
//! (`scx_check::check_since` under `Scope::Feature`): with the proof, the pairs the Boolean's
//! stages answered are taken (`Met` for pieces of two operands' faces, `Inherited` for two
//! pieces of one operand's), the rest asked, and the findings are those without it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean, boolean_all, boolean_all_proved, boolean_proved};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, CrossProof, CrossWhy, Document, FaceId};
use scx_check::{Findings, Scope, Taken};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A hub (a cylinder of radius 3 along `z`, 8 long) and a blade through its wall (a
/// cylinder of radius 1 along `x`, from the axis out to 6): the hub-and-blade join of the
/// rig's 1107, whose check cost sits in the hub's wall against each blade's.
fn hub_and_blade() -> (Brep, Brep) {
    let doc = Document::default();
    let hub = cylinder(
        &frame([0.0, 0.0, -4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(3.0),
        mm(8.0),
        &doc,
    )
    .unwrap()
    .body;
    let blade = cylinder(
        &frame([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        mm(1.0),
        mm(6.0),
        &doc,
    )
    .unwrap()
    .body;
    (hub, blade)
}

/// Two blocks, the second standing half out of the first's top.
fn two_blocks() -> (Brep, Brep) {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| frame([x, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let a = block(&at(0.0, 0.0, 0.0), [mm(10.0); 3], &doc).unwrap().body;
    let b = block(&at(3.0, 3.0, 8.0), [mm(4.0); 3], &doc).unwrap().body;
    (a, b)
}

fn proved(a: &Brep, b: &Brep) -> (Brep, CrossProof) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (done, proof) = boolean_proved(a, b, BooleanOp::Union, &mut cx).unwrap();
    let plain = boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body;
    assert_eq!(done.body.faces().count(), plain.faces().count());
    assert_eq!(done.body.edges().count(), plain.edges().count());
    (done.body, proof)
}

fn check(b: &Brep, base: Option<(&Brep, &[CrossProof])>, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match base {
        Some((base, cross)) => scx_check::check_since(b, base, None, cross, &mut cx, scope),
        None => scx_check::check(b, &mut cx, scope),
    }
    .unwrap()
}

/// The pairs taken by each why, and the pairs asked.
fn census(b: &Brep, base: &Brep, cross: &[CrossProof]) -> (usize, usize, usize, usize) {
    let (asked, taken) = scx_check::pairs_taken(b, base, cross);
    let n = |w: Taken| taken.iter().filter(|(_, t)| *t == w).count();
    (
        n(Taken::Proof(CrossWhy::Met)),
        n(Taken::Proof(CrossWhy::Inherited)),
        n(Taken::Tube),
        asked.len(),
    )
}

/// The hub's wall against the blade's: stage 4 intersected the two cylinders with a
/// certified answer, so every result pair of a hub piece and a blade piece it answered is
/// `Met`, and the pairs of the hub's own pieces `Inherited`. Feature with the proof finds
/// what it finds without (nothing), as Full does.
#[test]
fn a_join_s_answered_pairs_are_taken_from_its_proof() {
    for (name, (a, b)) in [("hub", hub_and_blade()), ("blocks", two_blocks())] {
        let (body, proof) = proved(&a, &b);
        let (met, inherited, tube, asked) = census(&body, &a, std::slice::from_ref(&proof));
        let (_, _, tube0, asked0) = census(&body, &a, &[]);
        assert!(met > 0, "{name}: {met} {inherited} {tube} {asked}");
        assert_eq!(met + inherited + tube + asked, tube0 + asked0, "{name}");
        assert!(asked < asked0, "{name}: {asked} of {asked0}");
        let with = check(
            &body,
            Some((&a, std::slice::from_ref(&proof))),
            Scope::Feature,
        );
        let without = check(&body, Some((&a, &[])), Scope::Feature);
        assert_eq!(with.list, without.list, "{name}");
        assert!(with.list.is_empty(), "{name}: {:?}", with.list);
        assert!(check(&body, None, Scope::Full).list.is_empty(), "{name}");
    }
}

/// A proof kept past an edit of its body proves nothing for the faces the edit touched: an
/// edge between a hub piece and a blade piece recorded anew after the proof puts every pair
/// with a face at that edge back to be asked, though the proof names them `Met`.
#[test]
fn a_proof_kept_past_an_edit_is_not_taken_for_the_faces_it_touched() {
    let (a, b) = hub_and_blade();
    let (body, proof) = proved(&a, &b);
    let (_, taken) = scx_check::pairs_taken(&body, &a, std::slice::from_ref(&proof));
    let &((f, g), _) = taken
        .iter()
        .find(|(_, w)| *w == Taken::Proof(CrossWhy::Met))
        .unwrap();
    let edge = body
        .face(f)
        .unwrap()
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .find(|&e| body.edge(e).unwrap().fins().any(|x| x.face == g))
        .unwrap_or_else(|| {
            body.face(f)
                .unwrap()
                .loops()
                .next()
                .unwrap()
                .uses()
                .next()
                .unwrap()
                .edge()
                .id()
        });
    let at: BTreeSet<FaceId> = body.edge(edge).unwrap().fins().map(|x| x.face).collect();
    let mut d = body.edit();
    d.edge_mut(edge).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(2e-5)).unwrap(),
        basis: Basis::Measured,
    }));
    let after = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let (_, taken) = scx_check::pairs_taken(&after, &a, std::slice::from_ref(&proof));
    assert!(at.contains(&f));
    for ((x, y), w) in &taken {
        if let Taken::Proof(_) = w {
            assert!(!at.contains(x) && !at.contains(y), "{x:?} {y:?} {w:?}");
        }
    }
}

/// A hub with three blades apart from each other (`boolean_all_proved`, the rig's 1107 join
/// of a hub and nine blades): the blades are added in one step, whose proof takes the hub's
/// pieces against each blade's (`Met`) and the blades' own pairs (`Inherited`: operands
/// the caller passed, their boxes apart). The body is `boolean_all`'s, and Feature with the
/// proof finds what it finds without.
#[test]
fn a_join_of_blades_apart_is_proved_in_its_one_step() {
    let doc = Document::default();
    let (hub, _) = hub_and_blade();
    let blades: Vec<Brep> = [
        [1.0, 0.0],
        [-0.5, 0.866_025_403_784_438_6],
        [-0.5, -0.866_025_403_784_438_6],
    ]
    .into_iter()
    .map(|[x, y]| {
        cylinder(
            &frame([2.0 * x, 2.0 * y, 0.0], [x, y, 0.0], [0.0, 0.0, 1.0]),
            mm(0.8),
            mm(4.0),
            &doc,
        )
        .unwrap()
        .body
    })
    .collect();
    let rest: Vec<&Brep> = blades.iter().collect();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (done, proof) = boolean_all_proved(&hub, &rest, BooleanOp::Union, &mut cx).unwrap();
    let plain = boolean_all(&hub, &rest, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let body = done.body;
    assert_eq!(body.faces().count(), plain.faces().count());
    let (met, inherited, tube, asked) = census(&body, &hub, std::slice::from_ref(&proof));
    let (_, _, tube0, asked0) = census(&body, &hub, &[]);
    assert!(met >= 3, "{met} {inherited} {tube} {asked}");
    assert_eq!(met + inherited + tube + asked, tube0 + asked0);
    assert!(asked < asked0, "{asked} of {asked0}");
    let with = check(
        &body,
        Some((&hub, std::slice::from_ref(&proof))),
        Scope::Feature,
    );
    let without = check(&body, Some((&hub, &[])), Scope::Feature);
    assert_eq!(with.list, without.list);
    assert!(check(&body, None, Scope::Full).list.is_empty());
}
