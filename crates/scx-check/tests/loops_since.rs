// Written for solidcorex. Apache-2.0.
//! The pairs of a face's own edges after an edit (issue #2468): `check_edit` and `check_since` under
//! `Scope::Feature` ask two edges whether they cross only where one is in a loop the edit made or changed.
//! Each body is a sheet of plane faces, a loop added at each step.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexRecord,
};
use scx_check::{Finding, Findings, Scope};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::gaps_since::finish;
use crate::loops_cross::{flat, looped, plane};

fn with_cx<T>(b: &Brep, proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn whole(b: &Brep) -> Findings {
    with_cx(b, Proofs::Prove, |cx| {
        scx_check::check(b, cx, Scope::Feature).unwrap()
    })
}

fn edit(b: &Brep, base: &Brep) -> Findings {
    with_cx(b, Proofs::Prove, |cx| {
        scx_check::check_edit(b, base, None, cx, Scope::Feature).unwrap()
    })
}

fn since(b: &Brep, base: &Brep) -> Findings {
    with_cx(b, Proofs::Prove, |cx| {
        scx_check::check_since(b, base, None, &[], cx, Scope::Feature).unwrap()
    })
}

/// The findings about a face's own edges, in the check's order.
fn own(f: &Findings) -> Vec<Finding> {
    let of = |x: &&Finding| matches!(x, Finding::LoopsCross { .. } | Finding::EdgesOverlap { .. });
    f.list.iter().filter(of).cloned().collect()
}

/// The pairs of edges [`own`] names.
fn pairs(f: &Findings) -> BTreeSet<(EdgeId, EdgeId)> {
    let of = |x: Finding| match x {
        Finding::LoopsCross { a, b, .. } | Finding::EdgesOverlap { a, b, .. } => Some((a, b)),
        _ => None,
    };
    own(f).into_iter().filter_map(of).collect()
}

fn square([x, y]: [f64; 2], side: f64) -> Vec<[f64; 2]> {
    let h = 0.5 * side;
    vec![
        [x - h, y - h],
        [x - h, y + h],
        [x + h, y + h],
        [x + h, y - h],
    ]
}

/// A plate 40 by 20 with no hole, and a small face far off: no edit of the plate moves how far out the body stands.
fn plate() -> Brep {
    let plate = flat(&[[0.0, 0.0], [40.0, 0.0], [40.0, 20.0], [0.0, 20.0]]);
    let plate = plate.polygons(&[&[0, 1, 2, 3]]);
    with_ring(&plate, None, &square([60.0, 60.0], 2.0), 20.0)
}

fn only_face(b: &Brep) -> FaceId {
    b.faces().next().unwrap().id()
}

/// `b` with a polygon at height `z` as one more loop of `face`, or as the outline of a face of its own.
fn with_ring(b: &Brep, face: Option<FaceId>, ring: &[[f64; 2]], z: f64) -> Brep {
    let doc = Document::default();
    let mut d = b.clone().into_draft();
    let at: Vec<Point3> = ring.iter().map(|&[x, y]| Point3::new(x, y, z)).collect();
    let v: Vec<_> = at
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let uses: Vec<(EdgeId, Sense)> = (0..at.len())
        .map(|i| {
            let j = (i + 1) % at.len();
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(at[i], at[j] - at[i]).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let e = d.add_edge(EdgeGeom::new(shape, [v[i], v[j]])).unwrap();
            (e, Sense::Forward)
        })
        .collect();
    if let Some(f) = face {
        let loops = d.exact_loops(&plane(), &[uses], &doc).unwrap();
        d.edit_face(f, |r| r.loops.extend(loops)).unwrap();
    } else {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let on = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&on, &[uses], &doc).unwrap();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        d.add_face(FaceRecord::new(on, [shell, shell], loops))
            .unwrap();
    }
    finish(d)
}

fn holed(b: &Brep, ring: &[[f64; 2]]) -> Brep {
    with_ring(b, Some(only_face(b)), ring, 0.0)
}

/// The scoped checks list what the whole check does, less the pairs the base had: at every step of a plate
/// with clean holes, one through the outline, one through an older hole, one that crosses itself, one with a
/// side on the outline and one inside another.
#[test]
fn a_step_lists_its_own_pairs_and_no_others() {
    let bow = vec![[30.0, 14.0], [34.0, 18.0], [34.0, 14.0], [30.0, 17.0]];
    let on_side = vec![[20.0, 0.0], [20.0, 2.0], [23.0, 2.0], [23.0, 0.0]];
    let steps = [
        (square([5.0, 5.0], 3.0), 0),
        (square([12.0, 5.0], 3.0), 0),
        (square([40.0, 5.0], 3.0), 2),
        (square([13.0, 6.0], 3.0), 2),
        (square([25.0, 10.0], 3.0), 0),
        (bow, 1),
        (on_side, 1),
        (square([25.0, 10.0], 1.0), 0),
        (square([5.0, 15.0], 3.0), 0),
    ];
    let mut base = plate();
    assert!(own(&whole(&base)).is_empty());
    for (k, (ring, new)) in steps.iter().enumerate() {
        let b = holed(&base, ring);
        let (all, had) = (whole(&b), pairs(&whole(&base)));
        let of_step: Vec<Finding> = own(&all)
            .into_iter()
            .filter(|x| match x {
                Finding::LoopsCross { a, b, .. } | Finding::EdgesOverlap { a, b, .. } => {
                    !had.contains(&(*a, *b))
                }
                _ => false,
            })
            .collect();
        assert_eq!(pairs(&all).len(), had.len() + new, "step {k}");
        assert_eq!(own(&edit(&b, &base)), of_step, "step {k}");
        assert_eq!(own(&since(&b, &base)), of_step, "step {k}");
        base = b;
    }
}

/// The same steps with each result handed on to the check of the next: what is wrong then, before the step and by it,
/// is what the whole check finds, in every mode, and no step is proved that is not.
#[test]
fn a_result_handed_on_keeps_what_was_wrong_before() {
    let bow = vec![[30.0, 14.0], [34.0, 18.0], [34.0, 14.0], [30.0, 17.0]];
    let steps = [
        square([5.0, 5.0], 3.0),
        square([40.0, 5.0], 3.0),
        square([13.0, 6.0], 3.0),
        square([14.0, 7.0], 3.0),
        bow,
        square([25.0, 10.0], 4.0),
        square([25.0, 10.0], 1.0),
        square([5.0, 15.0], 3.0),
    ];
    let told = |f: &Findings| -> BTreeSet<String> {
        let all = f.list.iter().chain(&f.carried);
        all.map(|x| format!("{x:?}")).collect()
    };
    let nests = |f: &Findings| {
        let all = f.list.iter().chain(&f.carried);
        all.filter(|x| matches!(x, Finding::LoopNotNested { .. }))
            .count()
    };
    for proofs in Proofs::ALL {
        let full = |b: &Brep| {
            with_cx(b, proofs, |cx| {
                scx_check::check(b, cx, Scope::Feature).unwrap()
            })
        };
        let mut base = plate();
        let mut earlier = [full(&base), full(&base)];
        for (k, ring) in steps.iter().enumerate() {
            let b = holed(&base, ring);
            let all = full(&b);
            let [e, s] = &earlier;
            let next = [
                with_cx(&b, proofs, |cx| {
                    scx_check::check_edit(&b, &base, Some(e), cx, Scope::Feature).unwrap()
                }),
                with_cx(&b, proofs, |cx| {
                    scx_check::check_since(&b, &base, Some(s), &[], cx, Scope::Feature).unwrap()
                }),
            ];
            assert!(told(&next[1]).is_superset(&told(&all)), "{proofs:?} {k}");
            assert_eq!(told(&next[0]), told(&all), "{proofs:?} {k}");
            assert_eq!(next[0].undecided, all.undecided, "{proofs:?} {k}");
            assert_eq!(nests(&next[0]), nests(&all), "{proofs:?} {k}");
            for f in &next {
                assert!(!f.is_proved() || all.is_proved(), "{proofs:?} {k}");
            }
            (base, earlier) = (b, next);
        }
        assert!(pairs(&full(&base)).len() > 4 && nests(&full(&base)) > 0);
    }
}

/// A body of loose sheets has no edge that owes its order. Without the earlier result it says in every mode that it
/// was not handed over, and with one that says so itself it says it again.
#[test]
fn a_loose_sheet_is_not_proved_without_the_earlier_result() {
    use scx_brep::Entity;
    use scx_num::cert::Owed;
    let base = plate();
    let b = holed(&base, &square([10.0, 10.0], 3.0));
    for proofs in Proofs::ALL {
        let ask = |earlier: Option<&Findings>| {
            with_cx(&b, proofs, |cx| {
                scx_check::check_edit(&b, &base, earlier, cx, Scope::Feature).unwrap()
            })
        };
        let owes = |f: &Findings| {
            let at = f.unchecked.iter().find(|x| x.1 == Owed::BaseOrdersNotGiven);
            at.is_some_and(
                |x| matches!(x.0, Entity::Region(r) if b.region(r).unwrap().is_outside()),
            )
        };
        let without = ask(None);
        assert!(owes(&without) && !without.is_proved(), "{proofs:?}");
        assert!(owes(&ask(Some(&without))), "{proofs:?}");
        let before = with_cx(&base, proofs, |cx| {
            scx_check::check(&base, cx, Scope::Feature).unwrap()
        });
        let with = ask(Some(&before));
        assert!(!owes(&with), "{proofs:?}");
        assert_eq!(with.is_proved(), before.is_proved(), "{proofs:?}");
    }
}

/// A grant too short for the looks round the changed loops leaves no pair out in silence: each is listed as open, or
/// the check ends by name.
#[test]
fn a_short_grant_passes_over_no_pair() {
    let base = holed(&plate(), &square([5.0, 5.0], 3.0));
    let b = holed(&base, &square([40.0, 5.0], 3.0));
    let doc = Document::default();
    let free = edit(&b, &base);
    assert_eq!(pairs(&free).len(), 2);
    let (mut ended, mut open) = (0, 0);
    for grant in (0..=free.spent.work).step_by(3) {
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match scx_check::check_edit(&b, &base, None, &mut cx, Scope::Feature) {
            Ok(f) if pairs(&f).len() == 2 => {}
            Ok(f) => {
                assert!(f.ran_short(), "{grant}");
                open += 1;
            }
            Err(e) => {
                assert!(
                    matches!(e, scx_check::CheckError::Exhausted { .. }),
                    "{e:?}"
                );
                ended += 1;
            }
        }
    }
    assert!(ended > 0 && open > 0, "{ended} {open}");
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let stopped = scx_check::check_edit(&b, &base, Some(&free), &mut cx, Scope::Feature);
    assert!(matches!(stopped, Err(scx_check::CheckError::Cancelled)));
}

/// A crossing the body had before is told under every grant the check ends under: as found before, as found again, or
/// by a question left open.
#[test]
fn a_short_grant_loses_nothing_that_was_wrong_before() {
    let base = holed(&plate(), &square([40.0, 5.0], 3.0));
    let b = holed(&base, &square([10.0, 10.0], 3.0));
    let doc = Document::default();
    let before = whole(&base);
    assert_eq!(pairs(&before).len(), 2);
    let run = |grant: Option<u64>| {
        let settings = grant.map_or_else(Settings::new, |g| Settings::new().with_budget(g));
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_check::check_edit(&b, &base, Some(&before), &mut cx, Scope::Feature)
    };
    let free = run(None).unwrap();
    let crosses = |x: &&Finding| matches!(x, Finding::LoopsCross { .. });
    assert_eq!(free.carried.iter().filter(crosses).count(), 2);
    let mut told = 0;
    for grant in 0..=free.spent.work + 8 {
        match run(Some(grant)) {
            Ok(f) => {
                let found = f.list.iter().chain(&f.carried).filter(crosses).count();
                let is_open = (f.undecided.iter())
                    .any(|u| matches!(u, scx_check::Undecided::LoopsCross { .. }));
                assert!(found == 2 || is_open, "{grant}: {f:?}");
                assert!(!f.is_proved(), "{grant}");
                told += 1;
            }
            Err(e) => assert!(
                matches!(e, scx_check::CheckError::Exhausted { .. }),
                "{e:?}"
            ),
        }
    }
    assert!(told > 8, "{told}");
}

/// A crossing of two loops the edit left as they were is the base's to report, and is not searched again.
/// Against a body with none of its records it is the plain check.
#[test]
fn a_crossing_the_edit_left_as_it_was_is_not_asked_again() {
    let base = holed(&plate(), &square([40.0, 5.0], 3.0));
    let b = holed(&base, &square([10.0, 10.0], 3.0));
    let (all, scoped) = (whole(&b), edit(&b, &base));
    assert_eq!(pairs(&all).len(), 2);
    assert!(own(&scoped).is_empty());
    assert!(
        scoped.spent.work < all.spent.work,
        "{} vs {}",
        scoped.spent.work,
        all.spent.work
    );
    let nothing = finish(scx_brep::Draft::new());
    assert_eq!(own(&edit(&b, &nothing)), own(&all));
}

/// A changed end asks the pairs of its loop again, with the loops left as they were too.
#[test]
fn a_changed_vertex_asks_its_loop_again() {
    let base = holed(&plate(), &square([40.0, 5.0], 3.0));
    let v = base.vertices().next().unwrap().id();
    let mut d = base.clone().into_draft();
    d.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(3.0 * base.resolution().zone().mm())).unwrap(),
        basis: Basis::Measured,
    }));
    let b = finish(d);
    assert_eq!(pairs(&whole(&b)).len(), 2);
    assert_eq!(own(&edit(&b, &base)), own(&whole(&b)));
}

/// Loops that only changed places in the face's list are the ones they were; an edge the edit took out of a
/// loop leaves none of it behind.
#[test]
fn loops_are_told_by_their_uses_and_not_by_their_place() {
    let one = holed(&plate(), &square([40.0, 5.0], 3.0));
    let base = holed(&one, &square([10.0, 10.0], 3.0));
    let f = only_face(&base);
    let mut d = base.clone().into_draft();
    d.face_mut(f).unwrap().loops.swap(1, 2);
    let b = finish(d);
    assert_eq!(pairs(&whole(&b)).len(), 2);
    assert!(own(&edit(&b, &base)).is_empty());
    // begun at another edge, a loop is asked again
    let mut d = base.clone().into_draft();
    d.face_mut(f).unwrap().loops[1].uses.rotate_left(1);
    let b = finish(d);
    assert_eq!(own(&edit(&b, &base)), own(&whole(&b)));
}

/// A face the edit did not touch is not asked, one that came with it is.
#[test]
fn a_new_face_is_asked_and_an_old_one_is_not() {
    let base = holed(&plate(), &square([40.0, 5.0], 3.0));
    let bow = [[0.0, 3.0], [4.0, 0.0], [4.0, 4.0], [0.0, 0.0]];
    let b = with_ring(&base, None, &bow, 9.0);
    let (all, scoped) = (whole(&b), edit(&b, &base));
    assert_eq!(pairs(&all).len(), 3);
    let new = pairs(&scoped);
    assert_eq!(new.len(), 1);
    assert!(new.is_disjoint(&pairs(&whole(&base))));
}

/// An edit that moves how far out the body stands, out or back in, asks every pair again: what counts as rounding
/// hangs on it.
#[test]
fn every_pair_is_asked_where_the_extent_moves() {
    let base = holed(&plate(), &square([40.0, 5.0], 3.0));
    let ring = square([60.0, 60.0], 2.0);
    for (z, moves) in [(10.0, false), (20.0, false), (20.5, true), (-30.0, true)] {
        let b = with_ring(&base, None, &ring, z);
        for (b, base) in [(&b, &base), (&base, &b)] {
            let (all, scoped) = (own(&whole(b)), own(&edit(b, base)));
            assert_eq!(all.len(), 2);
            assert_eq!(scoped, if moves { all } else { vec![] }, "{z}");
        }
    }
}

/// A spline is asked against itself on every face, as what a body owes is listed whole.
#[test]
fn a_spline_is_asked_against_itself_at_every_step() {
    let base = looped([9.0, -5.0]);
    let b = holed(&base, &square([3.0, -2.0], 0.5));
    let all = whole(&b);
    assert_eq!(pairs(&all).len(), 1);
    assert_eq!(own(&edit(&b, &base)), own(&all));
    // and where the edit is on another face
    let b = with_ring(&base, None, &square([10.0, 10.0], 2.0), 9.0);
    assert_eq!(own(&edit(&b, &base)), own(&whole(&b)));
}

/// The owed list of `check_feature` is the whole body's, so it asks every pair.
#[test]
fn a_feature_check_asks_every_pair() {
    let base = holed(&plate(), &square([40.0, 5.0], 3.0));
    let b = holed(&base, &square([10.0, 10.0], 3.0));
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let found = with_cx(&b, proofs, |cx| {
            scx_check::check_feature(&b, &base, &[], cx).unwrap()
        });
        assert_eq!(pairs(&found).len(), 2, "{proofs:?}");
    }
}

/// A new loop beside an old one, nearer than the two reaches together, is still read against it.
#[test]
fn a_hole_against_an_older_one_is_not_passed_over() {
    let zone = plate().resolution().zone().mm();
    let base = holed(&plate(), &square([10.0, 10.0], 4.0));
    for off in [-0.5, 0.0, 0.5, 0.9, 1.5, 3.0, 100.0] {
        // its left side beside the right side of the older one, shorter than it
        let x = 12.0 + off * zone;
        let ring = [[x, 9.0], [x, 11.0], [x + 2.0, 11.0], [x + 2.0, 9.0]];
        let b = holed(&base, &ring);
        let (all, scoped) = (whole(&b), edit(&b, &base));
        assert_eq!(own(&scoped), own(&all), "{off}");
        let open = |f: &Findings| format!("{:?}", f.undecided);
        assert_eq!(open(&scoped), open(&all), "{off}");
    }
}

/// Two loops a full check could not prove apart: the doubt is handed on by a step that leaves both as they were, whose
/// own check does not ask it.
#[test]
fn a_contact_of_two_loops_left_open_stays_open_past_an_edit() {
    let [x, y] = [5e-6, 8.0];
    let tip = [[x, y], [x + 2.0, y + 2.0], [x + 4.0, y], [x + 2.0, y - 2.0]];
    let base = holed(&plate(), &tip);
    let b = holed(&base, &square([30.0, 5.0], 3.0));
    let contacts = |f: &Findings| -> Vec<scx_check::Undecided> {
        let open = f.undecided.iter().copied();
        open.filter(|u| matches!(u, scx_check::Undecided::LoopContact { .. }))
            .collect()
    };
    for proofs in Proofs::ALL {
        let before = with_cx(&base, proofs, |cx| {
            scx_check::check(&base, cx, Scope::Full).unwrap()
        });
        let was = contacts(&before);
        assert!(!was.is_empty(), "{proofs:?}: {before:?}");
        let after = with_cx(&b, proofs, |cx| {
            scx_check::check_edit(&b, &base, Some(&before), cx, Scope::Feature).unwrap()
        });
        assert_eq!(contacts(&after), was, "{proofs:?}");
    }
}
