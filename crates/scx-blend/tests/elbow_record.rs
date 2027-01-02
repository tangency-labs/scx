// Written for solidcorex. Apache-2.0.
//! Row PF3145: SolidCraft's mitred elbow (its gate-753 capture, `data/mitred_elbow_753.txt`):
//! two tubes of radius 40 mitred on the plane `x + z = 80`, the joint cut where the crease
//! turns over ([`scx_bodyq::crease_turns`], `scx_local::split_edge`, as SolidCraft's adapter
//! cuts it), at `(0, +-40, 80)` (vertices 12 and 13). Its inner (concave) half, edges 14 and
//! 20, meets the outer half's edges 19 and 16 there; tube A's seam ends between 14 and 20.
//! SolidCraft rounds that half r 5 (turn Mitre) and chamfers it 2.5 (turn Auto), as the pin's
//! `a_mitred_elbows_halves_are_blended_and_deleted_as_one_face_each` does on its own elbow:
//! one face, Full-clean, the round's volume the truth's (`mitre_elbow::truth_halves`, the
//! elbow plus the concave half's lens). Before PF3145 both refused `Trim { edge 16, vertex
//! 13 }`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, ChamferCorner, EdgeTurn, InsertError, MixedChamfers, Size,
    TurnChoice, blend_with,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, NoClosure};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::{NetFit, Section};

use crate::elbow_halves;
use crate::mitre_elbow::{self, Fill};

/// SolidCraft's operand (its capture, in scx record text).
fn body() -> Brep {
    let text = include_str!("data/mitred_elbow_753.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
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

/// SolidCraft's call on the inner half (edges 14 and 20) at `size`, `section` and `turn`:
/// `count` made faces, Full-clean; the body and those faces.
fn inner_half(
    size: Size,
    section: Section,
    turn: TurnChoice,
    count: usize,
    what: &str,
) -> (Brep, Vec<FaceId>) {
    let doc = Document::default();
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(14), EdgeId::from_raw(20)],
        size,
        section,
    };
    let opts = BlendOptions {
        setbacks: vec![],
        fit: NetFit::Exact,
        chamfer_corner: ChamferCorner::Mitre,
        turn,
        edge_turns: vec![],
        ..BlendOptions::default()
    };
    let done = blend_with(&body(), &[ask], &opts, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let mut faces: Vec<_> = done.made.iter().map(scx_blend::MadeFace::face).collect();
    faces.sort_unstable();
    faces.dedup();
    assert_eq!(faces.len(), count, "{what}: made {faces:?}");
    let report =
        scx_check::check(&done.done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    (done.done.body, faces)
}

/// The concave lens between the capture's faces and the `fill` of an r `rho` round on its
/// joint (the same elbow as `mitre_elbow`'s at `r` 40 and a right bend, up to a rigid motion).
fn lens(rho: f64, fill: Fill) -> f64 {
    mitre_elbow::lens(40.0, FRAC_PI_2, rho, fill, -1.0)
}

#[test]
fn the_inner_half_of_solidcrafts_elbow_rounds_as_one_face() {
    let elbow = volume(&body());
    let (done, _) = inner_half(
        Size::Radius(Length::from_mm(5.0)),
        Section::Circle,
        TurnChoice::Mitre,
        1,
        "r 5 round",
    );
    // 2e-14 of the volume on 12-12 (1.9e-8 mm^3)
    let (v, t) = (volume(&done), elbow + lens(5.0, Fill::Round));
    assert!((v - t).abs() < 1e-12 * t, "volume {v} against {t}");
}

/// The held chamfer's added volume against its quadrature, relative: its run is sampled
/// (`Owed::ChamferAlong`, the sections' lengths read by Gauss-Legendre in `f64`) and its nets
/// fitted, as `held_every_station`'s rims (1.9e-5 over on the slanted rim); 1.1e-5 under on
/// `chamfer_angle`'s crossed pipes, the same half at 0.5.
const TAPER_REL: f64 = 2e-5;

/// The chamfer 2.5 of the inner half (row PF5703, Brett's ruling D75): each foot 2.5 along its
/// tube's section square to the joint (D59/D70), limited by the wedge where the tubes turn
/// tangent, closing at the tangent points. The capture is `elbow_halves`' elbow at four times
/// the size (radius 40, a right bend, up to a rigid motion), so it adds 64 times that elbow's
/// inner half chamfered 0.625: 5.1693447228 by the same quadrature (`elbow_halves::TAPERED_HALF`
/// for the method; the taper from 1.52662 of the joint's angle from its middle), 330.838062.
/// The pin keeps the offsets read at the middle (#27115's test; pin probe 12-12: 166.666666666
/// added, its feet `2.5 |cos t|` down each tube). Every rail point on tube A lies within 2.5 of
/// the joint's plane's trace on it along the section, so within 2.5 of the joint, and the
/// middle's at 2.5 along it. Its rails turn a corner where it starts to narrow, so an edge
/// stands there towards either end: three faces.
#[test]
fn the_inner_half_of_solidcrafts_elbow_chamfers_as_one_face_up_to_where_it_narrows() {
    let elbow = volume(&body());
    let (done, faces) = inner_half(
        Size::Chamfer(Chamfer::Equal(Length::from_mm(2.5))),
        Section::Chord,
        TurnChoice::Auto,
        3,
        "2.5 chamfer",
    );
    let want = 64.0 * 5.169_344_722_8;
    let v = volume(&done) - elbow;
    assert!(
        (v - want).abs() < TAPER_REL * want,
        "added {v} against {want}"
    );
    // the pin's constant offsets (the ball of radius 2.5 at a right bend) hold 2.5 only at
    // the middle: its chord's lens is the smaller
    let pin = lens(2.5, Fill::Chord);
    assert!(v > 1.9 * pin, "added {v}, the pin's {pin}");
    // the rail on tube A (axis z through the origin, radius 40; the joint on the mitre
    // x + z = 80 at (40 cos t, 40 sin t, 80 - 40 cos t)): no farther than 2.5 from the joint
    let mut seen = 0;
    let mut far = 0.0_f64;
    for u in faces.iter().flat_map(|&f| done.face(f).unwrap().uses()) {
        let EdgeShape::Curve { curve, interval } = u.edge().geometry().shape.clone() else {
            continue;
        };
        for i in 0..=20 {
            let q = curve.point(interval.evaluate(f64::from(i) / 20.0));
            let on_a = (fmath::hypot(q.x, q.y) - 40.0).abs() < 1e-6;
            if !on_a || (q.x + q.z - 80.0).abs() < 1e-6 {
                continue;
            }
            // the nearest joint point: the joint's angle nearest the rail point's
            let t = fmath::atan2(q.y, q.x);
            let near = (0..=2000)
                .map(|k| t - 0.2 + 0.4 * f64::from(k) / 2000.0)
                .map(|s| {
                    let p = [
                        40.0 * fmath::cos(s),
                        40.0 * fmath::sin(s),
                        80.0 - 40.0 * fmath::cos(s),
                    ];
                    fmath::hypot(fmath::hypot(q.x - p[0], q.y - p[1]), q.z - p[2])
                })
                .fold(f64::INFINITY, f64::min);
            assert!(near <= 2.5 + 1e-6, "at {q:?}: {near} from the joint");
            far = far.max(near);
            seen += 1;
        }
    }
    assert!(seen > 10, "{seen} points on the rail on A");
    assert!(far > 2.45, "the rail's farthest point {far} from the joint");
}

/// What a chamfer held along both tubes adds on the capture's inner half and takes off its outer
/// one: size, inner, outer. Each station's region between the two sections and the chord (area `A`
/// and first moment `M` about the joint, the sections stepped by fourth-order Runge-Kutta along
/// their length), swept along the joint by Pappus-Guldin, `int |P'| (A - kappa N . M) dphi` by
/// Gauss-Legendre on either side of where the inner half starts to narrow (1.561957607,
/// 1.526616539 and 1.464929181 of the joint's angle from its middle); the inner half's foot is
/// limited to the tube's ruling at `y = +-40` past there, the outer's nowhere. 400 and 800 steps,
/// extrapolated (they differ by 1.4e-7 of the value at most).
const HALVES: [(f64, f64, f64); 3] = [
    (0.5, 13.313_134_433, 13.353_258_734),
    (2.5, 330.838_043_108, 335.657_651_860),
    (6.0, 1_886.230_609_860, 1_948.089_279_240),
];

/// Row `PF9400`: one chamfer of all four of the joint's edges, both halves, is what each half's
/// alone adds and takes off, proved and sampled, with a turn rule on each edge or none. Tube A's seam
/// ends inside the inner half and B's inside the outer. The outer half goes first and moves both, so
/// the inner half's two edges are one by its turn: its ask named the one that was gone, and
/// was refused.
#[test]
fn both_halves_of_solidcrafts_elbow_chamfer_in_one_ask() {
    let doc = Document::default();
    let elbow = body();
    let edges: Vec<_> = [14, 20, 19, 16].map(EdgeId::from_raw).to_vec();
    let ruled = |&edge| EdgeTurn::new(edge, TurnChoice::Auto, 0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for (d, adds, takes) in HALVES {
            // the rules once: they change nothing here but how they are carried
            let mut rules = vec![Vec::new()];
            if d == 2.5 && proofs == Proofs::Sample {
                rules.push(edges.iter().map(ruled).collect());
            }
            for edge_turns in rules {
                let what = format!("{proofs:?}, {d}, {} rules", edge_turns.len());
                let ask = BlendAsk {
                    edges: edges.clone(),
                    size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
                    section: Section::Chord,
                };
                let opts = BlendOptions {
                    edge_turns,
                    ..BlendOptions::default()
                };
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = blend_with(&elbow, &[ask], &opts, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let report = scx_check::check(&done.done.body, &mut cx, Scope::Full).unwrap();
                assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
                assert!(report.list.is_empty(), "{what}: {:?}", report.list);
                let v = volume(&done.done.body) - volume(&elbow);
                assert!(
                    (v - (adds - takes)).abs() < TAPER_REL * (adds + takes),
                    "{what}: added {v} against {adds} - {takes}"
                );
                // each made face is of an edge that was asked
                assert!(
                    done.made.iter().all(|m| edges.contains(&m.edge())),
                    "{what}"
                );
            }
        }
    }
}

/// Row `PF9744`: the same with one flat face asked where a filled chamfer and a cut one meet
/// ([`MixedChamfers::Flat`], as SolidCraft asks of every chamfer), wherever the tubes' seams cut the
/// joint. The option takes out the vertices that only part one curve, so it joined the two halves where the
/// tubes are tangent and the crease turns over, and the one edge was refused `LeavesWedge`. No
/// face of the body but the tubes meets the joint there: there is no corner to be flat, and none is
/// reported missing.
#[test]
fn both_halves_chamfer_in_one_ask_with_a_flat_corner_asked() {
    let doc = Document::default();
    let opts = BlendOptions {
        mixed_chamfers: MixedChamfers::Flat,
        ..BlendOptions::default()
    };
    for (seams, sizes) in [
        // each seam ends off its half's middle, near (32, 24, -32) and (-24, -32, 24)
        ([0.65, -2.2], &HALVES[..]),
        ([FRAC_PI_2, -FRAC_PI_2], &HALVES[1..2]),
        // a seam 0.43 and 1.03 mm short of a tangent point, where the inner chamfer has begun to
        // narrow into it: the rails turn a corner on the piece the seam parts from the tip
        ([1.56, 2.0], &HALVES[1..2]),
        ([2.0, -1.545], &HALVES[1..2]),
    ] {
        let b = elbow_halves::cut_joint(
            mitre_elbow::elbow(40.0, FRAC_PI_2, seams[0], seams[1]),
            FRAC_PI_2,
        );
        let [inner, outer] = [1.0, -1.0].map(|sign| elbow_halves::half_at(&b, FRAC_PI_2, sign));
        for &(d, adds, takes) in sizes {
            // either order; the second at the middle size alone, for time
            let orders = if d == 2.5 { 2 } else { 1 };
            for edges in [
                [inner.clone(), outer.clone()].concat(),
                [outer.clone(), inner.clone()].concat(),
            ]
            .into_iter()
            .take(orders)
            {
                let what = format!("{seams:?}, {d}, {edges:?}");
                let ask = BlendAsk {
                    edges,
                    size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
                    section: Section::Chord,
                };
                let done = blend_with(&b, &[ask], &opts, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .done;
                let missed = |w: &scx_brep::op::Warning| {
                    matches!(w.kind, scx_brep::op::WarningKind::PickNotHonoured { .. })
                };
                assert!(!done.report.warnings.iter().any(missed), "{what}");
                // three faces a half
                assert_eq!(done.body.faces().len(), b.faces().len() + 6, "{what}");
                let report =
                    scx_check::check(&done.body, &mut PlainCx::new().cx(&doc), Scope::Full)
                        .unwrap();
                assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
                assert!(report.list.is_empty(), "{what}: {:?}", report.list);
                let v = volume(&done.body) - volume(&b);
                assert!(
                    (v - (adds - takes)).abs() < TAPER_REL * (adds + takes),
                    "{what}: added {v} against {adds} - {takes}"
                );
            }
        }
    }
}

/// Row `PF9400`: the outer half with one of the inner half's two edges. Only tube A's seam parts the
/// inner two, so a chamfer of either runs on into the other (pin #2864), and by the inner
/// half's turn they are one edge under one of their two ids. Either pick is both halves' chamfer,
/// not that of the surviving id alone. Asked by itself at another size, the inner edge runs on just
/// so. With the second inner edge asked at a third size nothing runs on: the one edge would take
/// one of the two sizes, and it is refused, in either order of the asks.
#[test]
fn a_part_of_the_inner_half_beside_the_outer_is_decided_as_on_the_elbow() {
    let doc = Document::default();
    let elbow = body();
    let ask = |ids: &[u32], d: f64| BlendAsk {
        edges: ids.iter().map(|&i| EdgeId::from_raw(i)).collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    };
    let opts = BlendOptions::default();
    let built = |asks: &[BlendAsk]| blend_with(&elbow, asks, &opts, &mut PlainCx::new().cx(&doc));
    let [(small, thin, _), (d, adds, takes), _] = HALVES;
    for (asks, want) in [
        (vec![ask(&[19, 16], d)], -takes),
        (vec![ask(&[19, 16, 14], d)], adds - takes),
        (vec![ask(&[19, 16, 20], d)], adds - takes),
        (vec![ask(&[19, 16, 14, 20], d)], adds - takes),
        (vec![ask(&[19, 16], d), ask(&[14], small)], thin - takes),
        (vec![ask(&[19, 16], d), ask(&[20], small)], thin - takes),
    ] {
        let what = format!("{:?}", asks.iter().map(|a| &a.edges).collect::<Vec<_>>());
        let done = built(&asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let v = volume(&done.done.body) - volume(&elbow);
        assert!(
            (v - want).abs() < TAPER_REL * (adds + takes),
            "{what}: added {v} against {want}"
        );
        // each made face is of an edge that was asked
        let named = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
        assert!(done.made.iter().all(|m| named(m.edge())), "{what}");
    }
    for ids in [[14, 20], [20, 14]] {
        let asks = [ask(&[19, 16], d), ask(&[ids[0]], d), ask(&[ids[1]], small)];
        let e = built(&asks).map(|_| ()).unwrap_err();
        // the edge picked is named, by its own ask, whether or not its id is the one kept
        let edge = EdgeId::from_raw(ids[0]);
        let cause = scx_blend::TraceError::NoEdge { edge };
        let want = InsertError::Plan(scx_blend::PlanError::Trace { ask: 1, cause });
        assert_eq!(e, want, "{ids:?}");
    }
}

/// Row `PF9401`: every face a chamfer of the elbow's joint made, deleted at once, gives the elbow back:
/// the inner half's three (the held one and a tip at each tangent point), the outer half's, and
/// both halves'. The tubes' meeting is read across the held face of a half: within a tip of the
/// inner half's chamfer they lie less than two degrees from each other, and it was taken for no
/// meeting at all.
#[test]
fn a_chamfer_of_solidcrafts_elbow_deletes_with_all_its_faces() {
    let doc = Document::default();
    let elbow = body();
    let whole = volume(&elbow);
    for d in [0.5, 2.5, 6.0] {
        for asked in [vec![14, 20], vec![19, 16], vec![14, 20, 19, 16]] {
            let what = format!("{d} on {asked:?}");
            let ask = BlendAsk {
                edges: asked.iter().map(|&e| EdgeId::from_raw(e)).collect(),
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
                section: Section::Chord,
            };
            let opts = BlendOptions::default();
            let cut = blend_with(&elbow, &[ask], &opts, &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            let made: Vec<_> = cut
                .faces()
                .map(scx_brep::Face::id)
                .filter(|&f| elbow.face(f).is_none())
                .collect();
            // a half is three faces: the outer's chamfer and its cap at either end
            let count = 3 * asked.len() / 2;
            assert_eq!(made.len(), count, "{what}: made {made:?}");
            let back = scx_local::delete_faces(&cut, &made, &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|e| panic!("{what}, {made:?} deleted: {e:?}"))
                .body;
            let report =
                scx_check::check(&back, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
            assert!(report.list.is_empty(), "{what}: {:?}", report.list);
            assert_eq!(back.faces().len(), elbow.faces().len(), "{what}");
            let v = volume(&back);
            assert!(
                (v - whole).abs() < 1e-12 * whole,
                "{what}: {v} against {whole}"
            );
        }
    }
}

/// Row `PF9744`: the outer half's chamfer deleted by its one face gives the elbow back, and so do both
/// halves'. Its flat caps at the tangent points go with it, and each one not picked is said at its
/// own tip.
#[test]
fn the_outer_halfs_chamfer_deletes_by_its_one_face() {
    let doc = Document::default();
    let elbow = body();
    let whole = volume(&elbow);
    for d in [0.5, 2.5, 6.0] {
        for (asked, count) in [(vec![19, 16], 1), (vec![14, 20, 19, 16], 4)] {
            let ask = BlendAsk {
                edges: asked.iter().map(|&e| EdgeId::from_raw(e)).collect(),
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
                section: Section::Chord,
            };
            let opts = BlendOptions::default();
            let cut = blend_with(&elbow, &[ask], &opts, &mut PlainCx::new().cx(&doc))
                .unwrap_or_else(|e| panic!("{d} on {asked:?}: {e:?}"))
                .done
                .body;
            let (caps, chamfer): (Vec<FaceId>, Vec<FaceId>) = (cut.faces())
                .map(scx_brep::Face::id)
                .filter(|&f| elbow.face(f).is_none())
                .partition(|&f| {
                    let of = cut.face(f).map(scx_brep::Face::surface);
                    matches!(of, Some(scx_surface::Surface::Plane(_)))
                });
            assert_eq!((chamfer.len(), caps.len()), (count, 2), "{d} on {asked:?}");
            // the chamfer alone, with either cap, with both
            for with in [&caps[..0], &caps[..1], &caps[1..], &caps[..]] {
                let picked = [&chamfer[..], with].concat();
                let what = format!("{d} on {asked:?}, {picked:?} deleted");
                let done = scx_local::delete_faces(&cut, &picked, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let mut said = Vec::new();
                let used = |w: &&scx_brep::op::Warning| {
                    matches!(w.kind, scx_brep::op::WarningKind::FaceUsedUp { .. })
                };
                for w in done.report.warnings.iter().filter(used) {
                    let scx_brep::op::WarningKind::FaceUsedUp {
                        at,
                        after: None,
                        clear: Some(clear),
                        others: 0,
                    } = w.kind
                    else {
                        panic!("{what}: {w:?}")
                    };
                    // a tangent point, 40 to either side of the bend, on the cap's own plane
                    let [x, y, z] = at.map(scx_brep::op::Mm::mm);
                    assert!(x.abs() < 1e-5 && (z - 80.0).abs() < 1e-5, "{what}: {w:?}");
                    assert!((y.abs() - 40.0).abs() < 1e-5 && clear.mm() < 1e-5, "{what}");
                    said.push((w.entity, y > 0.0));
                }
                let left = caps.iter().filter(|c| !with.contains(c));
                let left: Vec<_> = left.map(|&c| scx_brep::Entity::Face(c)).collect();
                assert_eq!(said.iter().map(|s| s.0).collect::<Vec<_>>(), left, "{what}");
                if let [a, b] = said.as_slice() {
                    assert_ne!(a.1, b.1, "{what}: one tip each");
                }
                for c in &caps {
                    assert!(done.changes.faces.kept(*c).is_empty(), "{what}: {c:?}");
                }
                let back = done.body;
                let report =
                    scx_check::check(&back, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
                assert!(report.list.is_empty(), "{what}: {:?}", report.list);
                assert_eq!(back.faces().len(), elbow.faces().len(), "{what}");
                let v = volume(&back);
                assert!(
                    (v - whole).abs() < 1e-12 * whole,
                    "{what}: {v} against {whole}"
                );
            }
        }
    }
}

/// Row `PF9744`: the same where no tube's seam ends at a tangent point: with the outer half's chamfer
/// alone deleted, the sharp edge runs through that point as one curve and no vertex is left there.
#[test]
fn a_chamfer_deletes_by_its_one_face_with_no_seam_at_its_tips() {
    let doc = Document::default();
    let b = elbow_halves::cut_joint(mitre_elbow::elbow(40.0, FRAC_PI_2, 0.0, 0.0), FRAC_PI_2);
    let whole = volume(&b);
    let ask = BlendAsk {
        edges: elbow_halves::half_at(&b, FRAC_PI_2, -1.0),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(2.5))),
        section: Section::Chord,
    };
    let opts = BlendOptions::default();
    let cut = blend_with(&b, &[ask], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    let cut = cut.done.body;
    let picked: Vec<_> = (cut.faces())
        .filter(|f| {
            b.face(f.id()).is_none() && !matches!(f.surface(), scx_surface::Surface::Plane(_))
        })
        .map(scx_brep::Face::id)
        .collect();
    let caps: Vec<_> = (cut.faces())
        .map(scx_brep::Face::id)
        .filter(|&f| b.face(f).is_none() && !picked.contains(&f))
        .map(scx_brep::Entity::Face)
        .collect();
    // the kernel's own Delete Face, and the one that looks for a later round first
    for past in [false, true] {
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let done = if past {
            scx_blend::delete_faces_past_later_round(&cut, &picked, &mut cx)
        } else {
            scx_local::delete_faces(&cut, &picked, &mut cx)
        }
        .unwrap();
        let said: Vec<_> = (done.report.warnings.iter())
            .filter(|w| matches!(w.kind, scx_brep::op::WarningKind::FaceUsedUp { .. }))
            .map(|w| w.entity)
            .collect();
        assert_eq!(said, caps, "{past}");
        assert_eq!(done.body.faces().len(), b.faces().len());
        assert!((volume(&done.body) - whole).abs() < 1e-12 * whole);
    }
}

/// Row `PF9744`: an operation that deletes as one of its steps deletes what it picked and no more. On
/// the chamfered elbow the caps are faces the elbow, which a history of the two operations starts from,
/// has no ids for: the step leaves them, says nothing of them and is refused as ever.
#[test]
fn a_deletion_that_is_a_step_takes_no_cap() {
    let doc = Document::default();
    let elbow = body();
    for d in [0.5, 2.5, 6.0] {
        let ask = BlendAsk {
            edges: [19, 16].map(EdgeId::from_raw).to_vec(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        };
        let opts = BlendOptions::default();
        let cut = blend_with(&elbow, &[ask], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
        let cut = cut.done.body;
        let picked: Vec<_> = (cut.faces())
            .filter(|f| {
                let flat = matches!(f.surface(), scx_surface::Surface::Plane(_));
                elbow.face(f.id()).is_none() && !flat
            })
            .map(scx_brep::Face::id)
            .collect();
        let e = scx_local::delete_picks_alone(&cut, &picked, &mut PlainCx::new().cx(&doc))
            .expect_err("the caps stay");
        assert!(
            matches!(&e, LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                faces, why: NoClosure::NoMeet, ..
            })) if *faces == picked),
            "{d}, {picked:?}: {e:?}"
        );
    }
}

/// Face `to` of `b` put on exactly the plane of face `from`, its loops' parameter curves written again
/// there.
fn on_plane_of(b: &Brep, from: FaceId, to: FaceId) -> Brep {
    let doc = Document::default();
    let plane = b.face(from).unwrap().surface().clone();
    let mut draft = b.edit();
    let uses: Vec<Vec<_>> = (b.face(to).unwrap().record().loops.iter())
        .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
        .collect();
    let loops = draft.exact_loops(&plane, &uses, &doc).unwrap();
    draft
        .edit_face(to, |f| (f.surface, f.loops) = (plane, loops))
        .unwrap();
    draft.finish(&doc).unwrap().0
}

/// #4903: the chamfer's two flat ends stand square to the sharp edge and lie in one plane, here exactly.
/// They are no two pieces of one flat face: joined, they cut the elbow off along that plane, and 633581.053
/// of its 804247.719 was left with no error. The chamfer alone is refused as with the planes a rounding
/// apart ([`a_deletion_that_is_a_step_takes_no_cap`]), and with its ends it gives the elbow back.
#[test]
fn a_chamfers_ends_in_exactly_one_plane_are_not_joined() {
    let doc = Document::default();
    let elbow = body();
    // two tubes of radius 40, each 80 long along its axis
    let whole = 2.0 * core::f64::consts::PI * 40.0 * 40.0 * 80.0;
    for d in [0.5, 2.5, 6.0] {
        let ask = BlendAsk {
            edges: [19, 16].map(EdgeId::from_raw).to_vec(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        };
        let opts = BlendOptions::default();
        let cut = blend_with(&elbow, &[ask], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
        let cut = cut.done.body;
        let (ends, chamfer): (Vec<FaceId>, Vec<FaceId>) = (cut.faces())
            .map(scx_brep::Face::id)
            .filter(|&f| elbow.face(f).is_none())
            .partition(|&f| {
                let of = cut.face(f).map(scx_brep::Face::surface);
                matches!(of, Some(scx_surface::Surface::Plane(_)))
            });
        let &[a, b] = ends.as_slice() else {
            panic!("{d}: ends {ends:?}")
        };
        for (from, to) in [(a, b), (b, a)] {
            let cut = on_plane_of(&cut, from, to);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{d}, {to:?} on the plane of {from:?}, {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let e = scx_local::delete_picks_alone(&cut, &chamfer, &mut cx)
                    .map(|d| volume(&d.body))
                    .expect_err(&what);
                assert!(
                    matches!(&e, LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                        faces, why: NoClosure::NoMeet, ..
                    })) if *faces == chamfer),
                    "{what}: {e:?}"
                );
                let back = scx_local::delete_faces(&cut, &chamfer, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let v = volume(&back);
                assert!(
                    (v - whole).abs() < 1e-12 * whole,
                    "{what}: {v} against {whole}"
                );
            }
        }
    }
}

/// Row `PF9744`: a cap with something of its own is not taken with the chamfer: a pocket in it, a block
/// standing on it, a notch in its rim. The deletion of the chamfer alone is refused and names it.
#[test]
fn a_cap_with_a_feature_is_not_taken_with_its_chamfer() {
    let doc = Document::default();
    let elbow = body();
    let ask = BlendAsk {
        edges: [19, 16].map(EdgeId::from_raw).to_vec(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(6.0))),
        section: Section::Chord,
    };
    let opts = BlendOptions::default();
    let cut = blend_with(&elbow, &[ask], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    let cut = cut.done.body;
    let (cap, plane) = (cut.faces())
        .filter(|f| elbow.face(f.id()).is_none())
        .find_map(|f| match f.surface() {
            scx_surface::Surface::Plane(p) => Some((f, p)),
            _ => None,
        })
        .unwrap();
    // the middle of the cap's corners, and a block about it
    let corners: Vec<_> = cap.uses().flat_map(|u| u.edge().ends()).collect();
    let sum = corners.iter().fold([0.0; 3], |a, &v| {
        let p = cut.vertex(v).unwrap().point();
        [a[0] + p.x, a[1] + p.y, a[2] + p.z]
    });
    let [x, y, z] = sum.map(|c| c / f64::from(u32::try_from(corners.len()).unwrap()));
    let mid = scx_num::vector3d::Point3::new(x, y, z);
    let rim = (cap.uses())
        .find_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } if !matches!(curve, scx_curve::Curve::Line(_)) => {
                Some(curve.point(interval.mid()))
            }
            _ => None,
        })
        .unwrap();
    let n = plane.frame().z().as_vec();
    let side = 0.2;
    for (at, op) in [
        (mid, scx_boolean::BooleanOp::Subtract),
        (mid, scx_boolean::BooleanOp::Union),
        (rim, scx_boolean::BooleanOp::Subtract),
    ] {
        let what = format!("{op:?} at {at:?}");
        let o = at - n * (0.5 * side);
        let frame = scx_num::frame::Frame::new(o, n, plane.frame().x().as_vec()).unwrap();
        let size = [side; 3].map(Length::from_mm);
        let block = scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc)).unwrap();
        let with = scx_boolean::boolean(&cut, &block.body, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        assert!(with.faces().len() > cut.faces().len(), "{what}");
        let chamfer: Vec<_> = (with.faces())
            .filter(|f| elbow.face(f.id()).is_none())
            .filter(|f| {
                !matches!(
                    f.surface(),
                    scx_surface::Surface::Plane(_) | scx_surface::Surface::Cylinder(_)
                )
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(chamfer.len(), 1, "{what}");
        let e = scx_local::delete_faces(&with, &chamfer, &mut PlainCx::new().cx(&doc))
            .map(|d| d.report.warnings)
            .unwrap_err();
        let LocalError::Unsupported(scx_local::LocalCause::Delete(
            scx_local::DeleteUnsupported::BevelEndStays { face, by },
        )) = e
        else {
            panic!("{what}: {e:?}")
        };
        assert_eq!(by, chamfer[0], "{what}");
        // the cap by its plane: the Boolean may give it a new id
        let scx_surface::Surface::Plane(p) = with.face(face).unwrap().surface() else {
            panic!("{what}: {face:?}")
        };
        assert!((p.frame().origin() - mid).dot(n).abs() < 1e-5, "{what}");
        assert!(p.frame().z().as_vec().cross(n).length() < 1e-9, "{what}");
    }
}
