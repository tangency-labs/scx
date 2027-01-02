// Written for solidcorex. Apache-2.0.
//! PF2274 (pin #27115): a mitred elbow's joint cut where its tubes are tangent, each half
//! rounded on its own or with the other in one blend, is one face a half, wherever the
//! tubes' seams cut the joint (the pin's `seam_pieces::tip_turns`, `across_seams`).
//!
//! The elbow is `crate::mitre_elbow::elbow` at a right bend: two tubes of radius 10 mitred on
//! the plane `x + z = 0`, the joint an ellipse tangent between the tubes at `(0, +-10, 0)`.
//! It is cut there as SolidCraft cuts it, where the crease turns over
//! ([`scx_bodyq::crease_turns`], `scx_local::split_edge`). The inner half (x > 0) is concave,
//! the outer half convex. The chamfer of the inner half has an edge where it starts to narrow into each
//! tangent point, so it is three faces (row PF1992, [`creases`]).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::BodyqError;
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::mitre_elbow::{Tube, elbow_of, joint, truth_halves};

const R: f64 = 10.0;
const BEND: f64 = FRAC_PI_2;
const SMOOTH: f64 = 0.5 * PI / 180.0;

/// The elbow with its tubes made as `tube` says and their seams at `seams` (turns about each
/// axis, as [`elbow_of`] takes them), its joint cut where the crease turns over.
fn cut_elbow((tube, seams): (Tube, [f64; 2])) -> Brep {
    cut_joint(elbow_of(tube, R, BEND, seams[0], seams[1]), BEND)
}

/// The elbow `b` of bend `bend` with its joint cut where the crease turns over.
pub(crate) fn cut_joint(mut b: Brep, bend: f64) -> Brep {
    loop {
        let mut cut = None;
        for e in joint(&b, bend) {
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
    half_at(b, BEND, sign)
}

/// [`half`] on an elbow of bend `bend`.
pub(crate) fn half_at(b: &Brep, bend: f64, sign: f64) -> Vec<EdgeId> {
    joint(b, bend)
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
/// tangent points, apart inside the inner half, and one inside each half (B's inside the outer: a
/// chamfer of both halves takes the outer first, which moves both seams, row `PF9400`); and the
/// pin's revolved tubes (PF2276), each a rectangle turned about its axis, their
/// seams in the rectangles' planes at the tangent points as the pin's test turns them.
const LAYOUTS: [(&str, (Tube, [f64; 2])); 5] = [
    ("seams together", (Tube::Made, [0.0, 0.0])),
    (
        "seams at the tangent points",
        (Tube::Made, [FRAC_PI_2, -FRAC_PI_2]),
    ),
    ("seams apart", (Tube::Made, [0.5, -1.1])),
    ("revolved tubes", (Tube::Revolved, [FRAC_PI_2, -FRAC_PI_2])),
    ("a seam in each half", (Tube::Made, [0.5, 2.0])),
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
    halves_by(b, asked, size, section, Proofs::Prove, what)
}

/// [`halves`] proved or sampled as `proofs` says.
fn halves_by(
    b: &Brep,
    asked: [bool; 2],
    size: Size,
    section: Section,
    proofs: Proofs,
    what: &str,
) -> (Brep, usize) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = plain.cx(&doc);
    let settings = cx.settings.with_proofs(proofs);
    let cx = &mut Cx::new(&doc, &settings, cx.scratch, cx.stop, cx.trace);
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
    let done = blend(b, &[ask], cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let mut faces: Vec<_> = done.made.iter().map(scx_blend::MadeFace::face).collect();
    faces.sort_unstable();
    faces.dedup();
    // a chamfer of the inner half is three faces, the held one and a tip at each tangent point
    // ([`creases`]); everything else is one face a half
    let inner = if section == Section::Chord { 3 } else { 1 };
    let wanted = usize::from(asked[0]) + if asked[1] { inner } else { 0 };
    assert_eq!(faces.len(), wanted, "{what}: made {faces:?}");
    if section == Section::Chord && asked[1] {
        creases(&done.done.body, &faces, what);
    }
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

/// The chord's width where the inner half's chamfer 0.5 starts to narrow ([`creases`]):
/// `sqrt(2) R cos phi (1 + sin phi) / sin phi` at the `phi` where 0.5 along the tube is its ruling.
const WIDE: f64 = 0.999_895_879;

/// Where the inner half's chamfer 0.5 starts to narrow, and that only its rails turn there.
///
/// The section of a tube square to the joint at `phi`, `P = R (cos phi, sin phi, -cos phi)`, is an
/// ellipse. From `P` round to the tube's ruling at `y = +-R` it is
/// `R int_0^(pi/2 - phi) sqrt(1 + cos^2 u / sin^2 phi) du` long, an elliptic integral. That is the
/// distance asked, 0.5 on each tube, at `phi` 1.5354483534. The foot is there at
/// `(0, +-R, -h)`, `h = R cos phi (1 + sin phi) / sin phi`, the other tube's is its mirror image in
/// the joint's plane, and the chord between them is `sqrt(2) h` = 0.999895879 wide. So 0.5 is
/// held along each face to the full and the width is under `2 d` only as a chord is under its bent
/// faces: by `d^2 / (24 R^2)` of it to leading order, 1.04e-4 ([`WIDE`] is the exact form).
///
/// There the chord first lies in the tube's tangent plane; past it the foot stays on that ruling.
/// The chord is one from both sides and only the rail turns, by 45.0179 degrees from the held
/// feet's curve into the ruling (the foot's curve differenced to 1e-5 in `phi`). The crease is an
/// edge between two of the chamfer's faces: the pin's one face a half has none.
fn creases(b: &Brep, made: &[scx_brep::FaceId], what: &str) {
    let on_made = |e: scx_brep::Edge<'_>| e.fins().filter(|f| made.contains(&f.face)).count();
    let mut seen = 0;
    for e in b.edges().filter(|&e| on_made(e) == 2) {
        // the two halves' tips meet in the tangent points only: an edge between two made faces is a
        // crease
        seen += 1;
        let [p, q] = [e.start().point(), e.end().point()];
        let wide = (p - q).length();
        assert!((wide - WIDE).abs() < 2e-5, "{what}: {wide} wide");
        // each end is a foot 0.5 along its tube, on the ruling `y = +-R`
        let h = WIDE / core::f64::consts::SQRT_2;
        for v in [p, q] {
            let off = (v.x.abs() + v.z.abs() - h).abs();
            assert!(
                (v.y.abs() - R).abs() < 2e-5 && off < 2e-5 && v.x.abs().min(v.z.abs()) < 2e-5,
                "{what}: a foot at {v:?}"
            );
        }
        for v in [e.start(), e.end()] {
            let rails: Vec<_> = v
                .edges()
                .filter(|&r| on_made(r) == 1)
                .map(|r| {
                    let EdgeShape::Curve { curve, interval } = r.geometry().shape.clone() else {
                        panic!("{what}: a rail with no curve")
                    };
                    let (t, away) = if r.start().id() == v.id() {
                        (interval.min(), 1.0)
                    } else {
                        (interval.max(), -1.0)
                    };
                    let d = curve.jet::<1>(t, scx_nurbs::Approach::Above).d[0];
                    d * (away / d.length())
                })
                .collect();
            let [a, b] = rails[..] else {
                panic!("{what}: {} rails at a crease's end", rails.len())
            };
            let turn = scx_num::fmath::atan2(a.cross(b).length(), -a.dot(b)).to_degrees();
            assert!(
                (turn - 45.0179).abs() < 0.05,
                "{what}: the rail turns {turn}"
            );
        }
    }
    assert_eq!(seen, 2, "{what}: a crease near each tangent point");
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

/// What the inner half's chamfer 0.5 adds (row PF5703, Brett's ruling D75): each foot 0.5
/// along its face's section square to the joint (D59/D70), limited by the wedge where the tubes
/// turn tangent, the chord on the tangent plane of a foot's face (from `phi` 1.535448 on, of
/// the joint `(10 cos phi, 10 sin phi, -10 cos phi)`), closing at the tangent points. By
/// quadrature independent of the kernel: each station's region between the sections and the
/// chord (area and first moment, the sections by fourth-order steps of 1/400 of the foot's
/// length), swept along the joint by Pappus-Guldin, `int |P'| (A - kappa N . M) dphi` with
/// Gauss-Legendre on each smooth piece: 3.31331176 at 400 steps, 3.31331165 at 800 (the held
/// part 3.31279, the taper 0.00052). The pin keeps the offsets read at the middle (feet
/// `0.5 cos phi`, 1.666436).
const TAPERED_HALF: f64 = 3.313_311_6;

/// What the outer half's chamfer 0.5 takes off, each foot 0.5 along its tube's section square to
/// the joint up to the tangent points, and ended there in the plane square to the joint: the same
/// quadrature (3.352260954, its error below 1e-9).
const CUT_HALF: f64 = 3.352_260_954;

/// The added volume's slack: the held chamfer's run is sampled (`Owed::ChamferAlong`) and its
/// nets fitted, 2e-5 of it (`chamfer_angle`'s crossed pipes, the same half, 1.1e-5 under).
const TAPER_SLACK: f64 = 2e-5 * TAPERED_HALF;

/// The same halves chamfered (the pin's test chamfers at half the round's size): one face a
/// half, checked Full-clean, the volume on the right side of the elbow's (a chamfer cuts a
/// convex edge's lens off and fills a concave edge's), the inner half's what the tapered held
/// chamfer adds ([`TAPERED_HALF`]), the outer half's what the held one cuts ([`CUT_HALF`]).
fn chamfers_as_one_face(layout: usize) {
    let (name, tubes) = LAYOUTS[layout];
    chamfers(name, &cut_elbow(tubes), Proofs::Prove);
}

/// [`chamfers_as_one_face`] of the cut elbow `b`, proved or sampled as `proofs` says.
fn chamfers(name: &str, b: &Brep, proofs: Proofs) {
    let elbow = truth_halves(R, BEND, 1.0, [false, false]);
    for (asked, which) in ASKED {
        let what = format!("{name}, {asked} chamfer");
        let (done, _) = halves_by(
            b,
            which,
            Size::Chamfer(Chamfer::Equal(Length::from_mm(0.5))),
            Section::Chord,
            proofs,
            &what,
        );
        let adds = volume(&done) - elbow;
        let want =
            if which[1] { TAPERED_HALF } else { 0.0 } - if which[0] { CUT_HALF } else { 0.0 };
        assert!(
            (adds - want).abs() < TAPER_SLACK * if which == [true, true] { 2.0 } else { 1.0 },
            "{what}: added {adds} against {want}"
        );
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

/// Degrees from a tangent point to a tube's seam, round the tube: under 0.35 of them the tubes
/// part by less than [`SMOOTH`] all the way from the tangent point to the seam (issue #1378).
const BESIDE: [f64; 5] = [0.0, 0.1, 0.25, 0.5, 1.0];

/// The elbow whose first tube, or each, has its seam `off` degrees past a tangent point, each
/// its own.
fn seams_beside(off: f64, both: bool) -> Brep {
    let off = off.to_radians();
    let other = if both { -FRAC_PI_2 + off } else { 0.5 };
    elbow_of(Tube::Made, R, BEND, FRAC_PI_2 + off, other)
}

/// Each tangent point is found however close the seam that cuts the joint beside it, once, and
/// not where the seam goes through it: `crease_turns` places a turn there and none on the pieces
/// of the cut joint. The nearest seams are a tenth and a hundredth of a degree off, 0.0175 and
/// 0.0017 along the joint.
#[test]
fn the_joint_turns_over_beside_a_seam_however_near() {
    let turns = |b: &Brep| -> Vec<Point3> {
        let of = |e| {
            let (mut w, stop) = (Budget::unlimited(), Stop::new());
            scx_bodyq::crease_turns(b, e, SMOOTH, &mut w, &stop).unwrap()
        };
        joint(b, BEND)
            .into_iter()
            .flat_map(|e| of(e).turns.into_iter().map(|(_, p)| p))
            .collect()
    };
    for off in [&BESIDE[..], &[0.01, 0.02, 0.05]].concat() {
        for (off, both) in [(off, false), (-off, false), (off, true), (-off, true)] {
            let b = seams_beside(off, both);
            let mut at = turns(&b);
            at.sort_by(|p, q| p.y.total_cmp(&q.y));
            let mut want = vec![Point3::new(0.0, -R, 0.0), Point3::new(0.0, R, 0.0)];
            // a seam through a tangent point ends an edge there
            if off == 0.0 {
                want.truncate(usize::from(!both));
            }
            assert_eq!(at.len(), want.len(), "{off}, both {both}: {at:?}");
            for (p, q) in at.iter().zip(&want) {
                assert!(p.distance(*q) < 1e-9, "{off}, both {both}: {p:?}");
            }
            assert_eq!(turns(&cut_joint(b, BEND)), [], "{off}, both {both}: cut");
        }
    }
}

/// How far the tubes are known is read over all their uses. That is paid for once, and only on an
/// edge of the joint with a turn close to an end. Holes through the first tube, far from the joint,
/// are more uses and change nothing else of the work. A search with less work than it needs says so.
#[test]
fn the_tubes_uses_are_paid_for_only_where_a_turn_is_close_to_an_end() {
    let doc = Document::default();
    let bored = |b: &Brep, holes: u32| {
        (0..holes).fold(b.clone(), |b, k| {
            let o = Point3::new(0.0, -2.0 * R, -1.5 * R - f64::from(k));
            let f = Frame::new(o, Vec3::Y, Vec3::X).unwrap();
            let [r, long] = [0.3, 4.0 * R].map(Length::from_mm);
            let rod = scx_make::cylinder(&f, r, long, &mut PlainCx::new().cx(&doc)).unwrap();
            let mut plain = PlainCx::new();
            scx_boolean::boolean(
                &b,
                &rod.body,
                scx_boolean::BooleanOp::Subtract,
                &mut plain.cx(&doc),
            )
            .unwrap()
            .body
        })
    };
    let ask = |b: &Brep, e: EdgeId, limit: u64| {
        let mut w = Budget::new(limit);
        let got = scx_bodyq::crease_turns(b, e, SMOOTH, &mut w, &Stop::new());
        (got, w.used())
    };
    // each edge of the joint from its lower end to its upper, its work and its faces' uses
    let read = |b: &Brep| {
        let mut all: Vec<([Point3; 2], u64, u64)> = joint(b, BEND)
            .into_iter()
            .map(|e| {
                let edge = b.edge(e).unwrap();
                let (got, work) = ask(b, e, u64::MAX);
                got.unwrap();
                for limit in 0..work {
                    let got = ask(b, e, limit).0;
                    assert!(
                        matches!(got, Err(BodyqError::Exhausted { limit: l }) if l == limit),
                        "{limit} of {work}: {got:?}"
                    );
                }
                let uses = edge.uses().map(|u| u.face().uses().count() as u64).sum();
                ([edge.start().point(), edge.end().point()], work, uses)
            })
            .collect();
        all.sort_by(|a, b| {
            let key = |x: &[Point3; 2]| x.map(|p| [p.y, p.x]);
            key(&a.0).partial_cmp(&key(&b.0)).unwrap()
        });
        all
    };
    for (off, near) in [(0.1, true), (-0.1, true), (30.0, false)] {
        let b = seams_beside(off, false);
        let (few, many) = (read(&b), read(&bored(&b, 3)));
        assert_eq!(few.len(), many.len(), "{off}");
        let mut asked = 0;
        for (a, z) in few.iter().zip(&many) {
            assert!(a.0[0].distance(z.0[0]) + a.0[1].distance(z.0[1]) < 1e-9);
            let holes = z.2 - a.2;
            // three holes, two rims each
            assert!(holes >= 6, "{off}: {holes}");
            let more = z.1 - a.1;
            assert!(more == 0 || more == holes, "{off}: {more}");
            asked += usize::from(more > 0);
        }
        assert_eq!(asked > 0, near, "{off}: {asked} of {}", few.len());
    }
}

/// The halves chamfered with a seam `off` degrees beside a tangent point, before it and past it,
/// on one tube and on both: the body of any other seams, proved and sampled.
fn chamfers_beside(off: f64) {
    for off in [off, -off] {
        for (both, proofs) in [
            (true, Proofs::Prove),
            (true, Proofs::Sample),
            (false, Proofs::Prove),
        ] {
            let b = cut_joint(seams_beside(off, both), BEND);
            chamfers(
                &format!("{off} beside, both {both}, {proofs:?}"),
                &b,
                proofs,
            );
        }
    }
}

#[test]
fn a_half_chamfers_as_one_face_with_a_seam_a_tenth_of_a_degree_beside_its_end() {
    chamfers_beside(BESIDE[1]);
}

#[test]
fn a_half_chamfers_as_one_face_with_a_seam_a_quarter_of_a_degree_beside_its_end() {
    chamfers_beside(BESIDE[2]);
}

#[test]
fn a_half_chamfers_as_one_face_with_a_seam_half_a_degree_beside_its_end() {
    chamfers_beside(BESIDE[3]);
}

#[test]
fn a_half_chamfers_as_one_face_with_a_seam_a_degree_beside_its_end() {
    chamfers_beside(BESIDE[4]);
}

/// One tube's seam through a tangent point and the other's far off, proved and sampled.
#[test]
fn a_half_chamfers_as_one_face_with_a_seam_at_one_of_its_ends() {
    let b = cut_joint(seams_beside(BESIDE[0], false), BEND);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        chamfers(&format!("at one end, {proofs:?}"), &b, proofs);
    }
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

/// Row `PF9400`: refused before, the outer half's chamfer having joined the inner's two pieces.
#[test]
fn a_half_chamfers_as_one_face_with_a_seam_in_each_half() {
    chamfers_as_one_face(4);
}

#[test]
fn a_half_rounds_as_one_face_and_deletes_with_a_seam_in_each_half() {
    rounds_and_deletes(4);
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

/// Whether an edge of `b` owes the spans of a net its certificate left at the bisection floor.
fn says_floor(b: &Brep) -> usize {
    scx_brep::op::sampled_warnings(b)
        .iter()
        .filter(|w| {
            let owed = Owed::NetSpanFloor;
            w.kind == scx_brep::op::WarningKind::Sampled { owed }
        })
        .count()
}

/// Row `PF8087`: the round of the inner half ends in tips where its net's spans stop at the
/// bisection floor, while both its rails have a closed form. Its rails' uses on it say so and
/// nothing else does; the same body with those marks taken off gives the same full check, the
/// same volume and the same solid cut by a block through the round, and the round deleted takes
/// the marks with it.
#[test]
fn a_net_left_at_the_floor_says_so_and_changes_no_later_answer() {
    let doc = Document::default();
    let b = cut_elbow(LAYOUTS[0].1);
    let ask = BlendAsk {
        edges: half(&b, 1.0),
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    };
    let done = blend(&b, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
    let marked = &done.done.body;
    let round = done.made[0].face();
    assert!(done.made.iter().all(|m| m.face() == round));

    let owing: Vec<_> = marked
        .faces()
        .flat_map(|f| f.uses().map(move |u| (f.id(), u)))
        .filter_map(|(f, u)| Some((f, *u.bound()?, u)))
        .filter(|(_, r, _)| r.basis.owed() == Some(Owed::NetSpanFloor))
        .collect();
    assert_eq!(owing.len(), 2, "{owing:?}");
    for (f, r, u) in &owing {
        assert_eq!(*f, round);
        assert!(r.stated().is_none(), "{r:?}");
        assert!(u.edge().accuracy().is_none(), "{u:?}");
    }
    assert_eq!(says_floor(marked), 2);

    let mut draft = marked.edit();
    draft
        .edit_face(round, |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                if (u.bound.as_ref()).is_some_and(|r| r.basis.owed() == Some(Owed::NetSpanFloor)) {
                    u.bound = None;
                }
            }
        })
        .unwrap();
    let bare = draft.finish(&doc).unwrap().0;
    assert_eq!(says_floor(&bare), 0);

    let full = |b: &Brep| {
        let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        (r.class, r.list, r.undecided)
    };
    let (class, list, undecided) = full(marked);
    assert_eq!(class, Class::Solid);
    assert!(list.is_empty() && undecided.is_empty());
    assert_eq!((class, list, undecided), full(&bare));
    assert_eq!(volume(marked).to_bits(), volume(&bare).to_bits());

    // the half space y > 3, across the round and clear of the tubes' seams
    let at = Frame::new(
        Point3::new(-100.0, 3.0, -100.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [200.0, 50.0, 200.0].map(Length::from_mm);
    let tool = scx_make::block(&at, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let cut = |b: &Brep| {
        scx_boolean::boolean(
            b,
            &tool,
            scx_boolean::BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let (a, c) = (cut(marked), cut(&bare));
    let counts = |b: &Brep| (b.faces().len(), b.edges().len(), b.vertices().len());
    assert_eq!(counts(&a), counts(&c));
    assert_eq!(volume(&a).to_bits(), volume(&c).to_bits());
    assert_eq!(full(&a), full(&c));
    assert!(volume(&a) < volume(marked));
    assert_eq!(says_floor(&a), 2);

    let gone = scx_local::delete_faces(marked, &[round], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    assert_eq!(says_floor(&gone), 0);
}

/// Row `PF9401`: the faces a chamfer made, deleted at once, give the elbow back where the tubes' own
/// seams run through the tangent points: the inner half's, the outer's and both, on tubes of radius
/// 40 each turned from a rectangle, as SolidCraft's. A tip of the inner half's chamfer has its feet
/// on the rulings the seams lie on, so it takes the seams' ends with it. At a bend of 135 degrees the
/// tips are wider than the held face between them, whose feet stand in a wedge of 45: the meeting is
/// still read there.
#[test]
fn a_chamfer_deletes_with_the_seams_at_the_tangent_points() {
    let doc = Document::default();
    // both seams at one tangent point, one at each, and tubes as SolidCraft makes them
    for (tube, bend, seams, sizes) in [
        (Tube::Made, BEND, [-FRAC_PI_2, -FRAC_PI_2], [2.5, 6.0]),
        (Tube::Made, BEND, [FRAC_PI_2, -FRAC_PI_2], [2.5, 6.0]),
        (Tube::Revolved, BEND, [FRAC_PI_2, -FRAC_PI_2], [2.5, 6.0]),
        (Tube::Made, 0.75 * PI, [0.5, 2.0], [0.5, 2.5]),
    ] {
        let b = cut_joint(elbow_of(tube, 40.0, bend, seams[0], seams[1]), bend);
        let whole = volume(&b);
        let [inner, outer] = [1.0, -1.0].map(|sign| half_at(&b, bend, sign));
        for d in sizes {
            for (asked, edges) in [
                ("inner", inner.clone()),
                ("outer", outer.clone()),
                ("both", [inner.clone(), outer.clone()].concat()),
            ] {
                let what = format!("{tube:?} {bend} {seams:?}, {asked}, {d}");
                let ask = BlendAsk {
                    edges,
                    size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
                    section: Section::Chord,
                };
                let cut = blend(&b, &[ask], &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .done
                    .body;
                let made: Vec<_> = (cut.faces().map(scx_brep::Face::id))
                    .filter(|&f| b.face(f).is_none())
                    .collect();
                let back = scx_local::delete_faces(&cut, &made, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}, {made:?} deleted: {e:?}"))
                    .body;
                let report =
                    scx_check::check(&back, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
                assert!(report.list.is_empty(), "{what}: {:?}", report.list);
                assert_eq!(back.faces().len(), b.faces().len(), "{what}");
                let v = volume(&back);
                assert!(
                    (v - whole).abs() < 1e-12 * whole,
                    "{what}: {v} against {whole}"
                );
            }
        }
    }
}

/// Row `PF9400`: chamfers of 0.1 on tubes of radius 40 narrow into the tangent points over the last
/// 0.1 mm, and are what the held distance adds and takes off, with nothing found: bend in degrees,
/// seams, proofs, the halves asked, and the volume. Volumes as `elbow_record`'s of the two halves
/// (quadrature of the sections swept by Pappus-Guldin, 400 and 800 steps extrapolated).
#[test]
fn small_chamfers_narrow_into_the_tangent_points_cleanly() {
    use scx_brep::op::{Cx, NoTrace, Proofs, Settings};
    let doc = Document::default();
    for (bend, seams, proofs, signs, want) in [
        (
            45.0,
            [2.6, 0.61],
            Proofs::Sample,
            &[1.0, -1.0][..],
            0.299_009_286 - 0.299_028_160,
        ),
        (45.0, [0.5, 2.0], Proofs::Sample, &[1.0], 0.299_009_286),
        (
            60.0,
            [0.5, 2.0],
            Proofs::Prove,
            &[1.0, -1.0],
            0.384_869_836 - 0.384_930_367,
        ),
        (
            120.0,
            [0.5, 2.0],
            Proofs::Prove,
            &[1.0, -1.0],
            0.692_239_961 - 0.693_399_836,
        ),
    ] {
        let what = format!("{bend} {seams:?} {proofs:?} {signs:?}");
        let turn = f64::to_radians(bend);
        let b = cut_joint(elbow_of(Tube::Made, 40.0, turn, seams[0], seams[1]), turn);
        let ask = BlendAsk {
            edges: (signs.iter().flat_map(|&sign| half_at(&b, turn, sign))).collect(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.1))),
            section: Section::Chord,
        };
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = blend(&b, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        assert!(report.list.is_empty(), "{what}: {:?}", report.list);
        // three faces a half
        assert_eq!(
            done.faces().len(),
            b.faces().len() + 3 * signs.len(),
            "{what}"
        );
        // a half's faces, 0.2 wide and up to 194 long, off by a millionth of a millimetre
        let slack = 0.2 * 194.0 * 1e-6;
        let v = volume(&done) - volume(&b);
        assert!((v - want).abs() < slack, "{what}: {v} against {want}");
    }
}
