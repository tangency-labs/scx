// Written for solidcorex. Apache-2.0.
//! PF2274 (pin #27115): a mitred elbow's joint cut where its tubes are tangent, each half
//! rounded on its own or with the other in one blend, is one face a half, wherever the
//! tubes' seams cut the joint (the pin's `seam_pieces::tip_turns`, `across_seams`).
//!
//! The elbow is `crate::mitre_elbow::elbow` at a right bend: two tubes of radius 10 mitred on
//! the plane `x + z = 0`, the joint an ellipse tangent between the tubes at `(0, +-10, 0)`.
//! It is cut there as SolidCraft cuts it, where the crease turns over
//! ([`scx_bodyq::crease_turns`], `scx_local::split_edge`). The inner half (x > 0) is concave,
//! the outer half convex.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::blend::Section;

use crate::mitre_elbow::{Tube, elbow_of, joint, truth_halves};

const R: f64 = 10.0;
const BEND: f64 = FRAC_PI_2;
const SMOOTH: f64 = 0.5 * PI / 180.0;

/// The elbow with its tubes made as `tube` says and their seams at `seams` (turns about each
/// axis, as [`elbow_of`] takes them), its joint cut where the crease turns over.
fn cut_elbow((tube, seams): (Tube, [f64; 2])) -> Brep {
    let mut b = elbow_of(tube, R, BEND, seams[0], seams[1]);
    loop {
        let mut cut = None;
        for e in joint(&b, BEND) {
            let turns =
                scx_bodyq::crease_turns(&b, e, SMOOTH, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            if let Some(&(t, _)) = turns.turns.first() {
                cut = Some((e, t));
                break;
            }
        }
        let Some((e, t)) = cut else { break };
        b = scx_local::split_edge(&b, e, t, &mut PlainCx::new().cx(&Document::default()))
            .unwrap()
            .done
            .body;
    }
    b
}

/// The joint's pieces on the inner (`sign` 1) or outer (-1) half: middles with `sign x > 0`.
fn half(b: &Brep, sign: f64) -> Vec<EdgeId> {
    joint(b, BEND)
        .into_iter()
        .filter(|&e| match b.edge(e).unwrap().shape() {
            EdgeShape::Curve { curve, interval } => {
                sign * curve.point(interval.evaluate(0.5)).x > 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .collect()
}

/// The layouts: both seams at the inner half's middle (they end together there), at the
/// tangent points, and apart inside the halves (one inside the inner half, one inside the
/// outer); and the pin's revolved tubes (PF2276), each a rectangle turned about its axis, their
/// seams in the rectangles' planes at the tangent points as the pin's test turns them.
const LAYOUTS: [(&str, (Tube, [f64; 2])); 4] = [
    ("seams together", (Tube::Made, [0.0, 0.0])),
    (
        "seams at the tangent points",
        (Tube::Made, [FRAC_PI_2, -FRAC_PI_2]),
    ),
    ("seams apart", (Tube::Made, [0.5, -1.1])),
    ("revolved tubes", (Tube::Revolved, [FRAC_PI_2, -FRAC_PI_2])),
];

/// The halves asked: inner (concave), outer (convex), both in one ask; as `truth_halves`
/// takes them (convex, concave).
const ASKED: [(&str, [bool; 2]); 3] = [
    ("inner", [false, true]),
    ("outer", [true, false]),
    ("both", [true, true]),
];

/// The blend of the halves `asked` of the elbow of `layout` at `size` and `section`: the
/// body, and the made faces, one a half, checked Full-clean (nothing found, the class
/// solid), and its count of findings left undecided. Those where the round vanishes at the
/// tangent points are row PF2295's.
fn halves(b: &Brep, asked: [bool; 2], size: Size, section: Section, what: &str) -> (Brep, usize) {
    let doc = Document::default();
    let mut edges = Vec::new();
    let mut sides = Vec::new();
    if asked[1] {
        sides.push(half(b, 1.0));
    }
    if asked[0] {
        sides.push(half(b, -1.0));
    }
    edges.extend(sides.iter().flatten().copied());
    let ask = BlendAsk {
        edges: edges.clone(),
        size,
        section,
    };
    let done =
        blend(b, &[ask], &mut PlainCx::new().cx(&doc)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let mut faces: Vec<_> = done.made.iter().map(scx_blend::MadeFace::face).collect();
    faces.sort_unstable();
    faces.dedup();
    let wanted = asked.iter().filter(|&&a| a).count();
    assert_eq!(faces.len(), wanted, "{what}: made {faces:?}");
    // History (PF2276): each made face is a blend of every piece of one half, the seams' turns
    // and the pieces' joins composed away (a blend of an edge joined from pieces is a blend of
    // each piece, as the pin's history says).
    for &f in &faces {
        let from: Vec<EdgeId> = done
            .done
            .changes
            .faces
            .origins(f)
            .unwrap_or_else(|| panic!("{what}: no origins of {f:?}"))
            .iter()
            .filter_map(|o| match o {
                scx_brep::Origin::Edge(e) => Some(*e),
                _ => None,
            })
            .collect();
        assert!(
            sides.iter().any(|s| {
                let mut a = s.clone();
                let mut b = from.clone();
                a.sort_unstable();
                b.sort_unstable();
                a == b
            }),
            "{what}: {f:?} from {from:?}, the halves {sides:?}"
        );
    }
    let report =
        scx_check::check(&done.done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    (done.done.body, report.undecided.len())
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The same halves chamfered (the pin's test chamfers at half the round's size): one face a
/// half, checked Full-clean, the volume on the right side of the elbow's (a chamfer cuts a
/// convex edge's lens off and fills a concave edge's).
fn chamfers_as_one_face(layout: usize) {
    let (name, tubes) = LAYOUTS[layout];
    let b = cut_elbow(tubes);
    let elbow = truth_halves(R, BEND, 1.0, [false, false]);
    for (asked, which) in ASKED {
        let what = format!("{name}, {asked} chamfer");
        let (done, _) = halves(
            &b,
            which,
            Size::Chamfer(Chamfer::Equal(Length::from_mm(0.5))),
            Section::Chord,
            &what,
        );
        let v = volume(&done);
        match which {
            [true, false] => assert!(v < elbow, "{what}: volume {v}"),
            [false, true] => assert!(v > elbow, "{what}: volume {v}"),
            _ => assert!(v.is_finite(), "{what}: volume {v}"),
        }
    }
}

#[test]
fn a_half_chamfers_as_one_face_with_the_seams_together() {
    chamfers_as_one_face(0);
}

#[test]
fn a_half_chamfers_as_one_face_with_the_seams_at_the_tangent_points() {
    chamfers_as_one_face(1);
}

#[test]
fn a_half_chamfers_as_one_face_with_the_seams_apart() {
    chamfers_as_one_face(2);
}

/// Pin #27115 (`a_mitred_elbows_halves_are_blended_and_deleted_as_one_face_each`), on the
/// elbow of `LAYOUTS[layout]`. Its rounds: each half of the cut joint, rounded alone or with
/// the other, is one face, and the volume is the truth's (`mitre_elbow::truth_halves`: the
/// elbow less the convex half's lens, plus the concave half's). Its deletions (the pin's
/// `fillet_removal::chain::lens_plan`): each round deleted alone closes along the tubes'
/// meeting from tip to tip, Full-clean, the volume the truth's with only the other half
/// rounded; both deleted together (the two rounds meet only at the tips: each taken off in
/// turn) give back the elbow. One test a layout: each blend is built and Full-checked once
/// for both (the check is most of the cost).
fn rounds_and_deletes(layout: usize) {
    let rho = 1.0;
    let (name, tubes) = LAYOUTS[layout];
    let b = cut_elbow(tubes);
    let doc = Document::default();
    for (asked, which) in ASKED {
        let what = format!("{name}, {asked}");
        let (done, undecided) = halves(
            &b,
            which,
            Size::Radius(Length::from_mm(rho)),
            Section::Circle,
            &what,
        );
        // Row PF2295: the inner half's round alone leaves nothing undecided where it vanishes
        // at the tangent points: the tubes' runs there are graded to within the round's
        // `sqrt(2 rho allowed)` (scx-check `corner`, "A face vanishing at the vertex"). The
        // outer half's, and the two rounds meeting there, still may.
        if which == [false, true] {
            assert_eq!(undecided, 0, "{what}: undecided");
        }
        let (v, t) = (volume(&done), truth_halves(R, BEND, rho, which));
        assert!((v - t).abs() < 1e-7, "{what}: volume {v} against {t}");
        // the made faces, the inner (concave) half's first
        let mut made: Vec<(f64, scx_brep::FaceId)> = done
            .faces()
            .filter(|f| b.face(f.id()).is_none())
            .map(|f| {
                let x = f
                    .uses()
                    .map(|u| match u.edge().geometry().shape.clone() {
                        EdgeShape::Curve { curve, interval } => {
                            curve.point(interval.evaluate(0.5)).x
                        }
                        EdgeShape::Collapsed => 0.0,
                    })
                    .sum::<f64>();
                (-x, f.id())
            })
            .collect();
        made.sort_by(|a, b| a.0.total_cmp(&b.0));
        let rounded: Vec<[bool; 2]> = match which {
            [true, true] => vec![[false, true], [true, false]],
            w => vec![w],
        };
        assert_eq!(made.len(), rounded.len(), "{what}: {made:?}");
        let mut all = Vec::new();
        for (&(_, f), r) in made.iter().zip(&rounded) {
            all.push(f);
            let left = [which[0] && !r[0], which[1] && !r[1]];
            let at = format!("{what}, deleting {f:?}");
            let gone = scx_local::delete_faces(&done, &[f], &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                .body;
            let report =
                scx_check::check(&gone, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{at}: {report:?}");
            assert!(report.list.is_empty(), "{at}: {:?}", report.list);
            // Row PF2295: with a round deleted, nothing is left undecided at the tangent
            // points, the other half's round kept or not.
            assert!(report.undecided.is_empty(), "{at}: {:?}", report.undecided);
            let (v, t) = (volume(&gone), truth_halves(R, BEND, rho, left));
            assert!((v - t).abs() < 1e-7, "{at}: volume {v} against {t}");
        }
        if all.len() > 1 {
            let at = format!("{what}, deleting both");
            let gone = scx_local::delete_faces(&done, &all, &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                .body;
            let report =
                scx_check::check(&gone, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{at}: {report:?}");
            assert!(report.list.is_empty(), "{at}: {:?}", report.list);
            let (v, t) = (volume(&gone), truth_halves(R, BEND, rho, [false, false]));
            assert!((v - t).abs() < 1e-7, "{at}: volume {v} against {t}");
        }
    }
}

#[test]
fn a_half_rounds_as_one_face_and_deletes_with_the_seams_together() {
    rounds_and_deletes(0);
}

#[test]
fn a_half_rounds_as_one_face_and_deletes_with_the_seams_at_the_tangent_points() {
    rounds_and_deletes(1);
}

#[test]
fn a_half_rounds_as_one_face_and_deletes_with_the_seams_apart() {
    rounds_and_deletes(2);
}

#[test]
fn a_half_of_revolved_tubes_chamfers_as_one_face() {
    chamfers_as_one_face(3);
}

#[test]
fn a_half_of_revolved_tubes_rounds_as_one_face_and_deletes() {
    rounds_and_deletes(3);
}
