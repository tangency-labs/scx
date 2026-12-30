// Written for solidcorex. Apache-2.0.
//! A side with a round over its top edge drafted twice from where it stands is the side drafted
//! once by the sum, the round following each time (row `PF12203`), held to its section by hand.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::DraftAngle::{self, FromFace, FromPull};
use scx_local::Drafted;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, blend::Section};

const DEG: f64 = PI / 180.0;

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The volume of `b`, which is sound.
fn sound(b: &Brep, at: &str) -> f64 {
    let report = run(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    let clean = report.is_clean() && report.class == Class::Solid;
    assert!(clean, "{at}: {report:?}");
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The block 24 x 14 x `h` at `o`, the edge over its side x = 24 rounded 2, and its sides y = 0,
/// x = 24, y = 14 and x = 0.
fn rounded(o: Point3, h: f64, proofs: Proofs) -> (Brep, [FaceId; 4]) {
    let mm = Length::from_mm;
    run(proofs, |cx| {
        let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&frame, [mm(24.0), mm(14.0), mm(h)], cx).unwrap();
        let [e] = block
            .body
            .edges()
            .filter(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let d = v.point() - o;
                    (d.x - 24.0).abs() < 1e-6 && (d.z - h).abs() < 1e-6
                })
            })
            .map(scx_brep::Edge::id)
            .collect::<Vec<_>>()[..]
        else {
            panic!("one edge")
        };
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let body = scx_blend::blend(&block.body, &[ask], cx).unwrap().done.body;
        (body, block.faces.sides)
    })
}

/// The section across y is the block's, less the wedge the side leans by about its foot, less
/// what the round takes of the corner of `90 + t` degrees: `r^2 (cot(c / 2) - (pi - c) / 2)`.
#[test]
fn a_round_follows_a_side_drafted_twice() {
    let (a, b, h, r) = (24.0, 14.0, 10.0, 2.0);
    for o in [Point3::ORIGIN, Point3::new(1e4, -1e4, 0.0)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (body, [_, side, ..]) = rounded(o, h, proofs);
            let foot = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let draft = |body: &Brep, angle: DraftAngle| {
                run(proofs, |cx| {
                    scx_offset::draft_faces(body, &[side], &Plane::new(foot), foot.z(), angle, cx)
                })
                .unwrap()
            };
            for [first, second] in [[4.0, 2.5], [4.0, -6.5], [-5.0, 2.0], [-2.0, -3.5]] {
                let t = (first + second) * DEG;
                let corner = FRAC_PI_2 + t;
                let cut = r * r * (1.0 / fmath::tan(corner / 2.0) - (PI - corner) / 2.0);
                let want = b * (a * h - h * h * fmath::tan(t) / 2.0 - cut);
                let one = draft(&body, FromFace(first * DEG)).body;
                for angle in [FromFace(second * DEG), FromPull(t)] {
                    let say = format!("{o:?} {proofs:?} {first} {angle:?}");
                    let got = sound(&draft(&one, angle).body, &say);
                    assert!((got - want).abs() < 1e-9 * want, "{say}: {got} != {want}");
                }
                // a zero moves nothing from the face, and sets the side upright from the pull
                let still = draft(&one, FromFace(0.0));
                assert_eq!(
                    scx_record::encode(&still.body).unwrap(),
                    scx_record::encode(&one).unwrap()
                );
                let named = |k| matches!(k, WarningKind::DraftStraightened { .. });
                assert!(!still.report.warnings.iter().any(|w| named(w.kind)));
                let upright = draft(&one, FromPull(0.0));
                let want = b * (a * h - r * r * (1.0 - PI / 4.0));
                let got = sound(&upright.body, "upright");
                assert!((got - want).abs() < 1e-9 * want, "{first}: {got} != {want}");
                assert!(upright.report.warnings.iter().any(|w| named(w.kind)));
            }
        }
    }
}

/// A zero from the pull takes away a lean of either sign too small to see by the angle, 8e-7 on a
/// side 600 high, and the round follows; an upright side asked with it is not named. The other
/// side leans too, by an angle no one would miss.
#[test]
fn a_zero_from_the_pull_straightens_the_smallest_lean() {
    let (a, b, h, r) = (24.0, 14.0, 600.0, 2.0);
    let foot = Frame::WORLD;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (body, [front, side, _, other]) = rounded(Point3::ORIGIN, h, proofs);
        for t in [8e-7, -8e-7, 3e-8] {
            let say = format!("{proofs:?} {t}");
            let draft = |body: &Brep, faces: &[FaceId], angle: DraftAngle| {
                run(proofs, |cx| {
                    scx_offset::draft_faces(body, faces, &Plane::new(foot), foot.z(), angle, cx)
                })
                .unwrap_or_else(|e| panic!("{say}: {e}"))
            };
            let named = |d: &Done<Drafted>| -> Vec<(Entity, f64)> {
                let of = |w: &Warning| match w.kind {
                    WarningKind::DraftStraightened { tilt } => Some((w.entity, tilt.rad())),
                    _ => None,
                };
                d.report.warnings.iter().filter_map(of).collect()
            };
            let want = b * (a * h - r * r * (1.0 - PI / 4.0));
            let one = draft(&body, &[side], FromFace(t)).body;
            let done = draft(&one, &[front, side], FromPull(0.0));
            let got = sound(&done.body, &say);
            assert!((got - want).abs() < 1e-11 * want, "{say}: {got} != {want}");
            let names = named(&done);
            assert_eq!(names.len(), 1, "{say}: {names:?}");
            assert!(names[0].0 == Entity::Face(side) && (names[0].1 - t).abs() < 1e-14);
            // beside a side that leans by a degree
            let both = draft(&one, &[other], FromFace(DEG)).body;
            let done = draft(&both, &[other, front, side], FromPull(0.0));
            let got = sound(&done.body, &say);
            assert!((got - want).abs() < 1e-11 * want, "{say}: {got} != {want}");
            assert_eq!(named(&done).len(), 2, "{say}");
        }
    }
}

/// A post r 8, 12 high, its top edge rounded 1.5: its side a cone after the first draft. A zero
/// from the pull sets the cone upright again, the round with it.
#[test]
fn a_round_follows_a_post_drafted_twice() {
    let mm = Length::from_mm;
    let z = Frame::WORLD;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let post = run(proofs, |cx| {
            let post = scx_make::cylinder(&z, mm(8.0), mm(12.0), cx).unwrap();
            let top = post.body.edges().find(|e| {
                let [p, q] = [e.start(), e.end()].map(scx_brep::Vertex::point);
                p.z > 11.0 && q.z > 11.0
            });
            let ask = BlendAsk {
                edges: vec![top.unwrap().id()],
                size: Size::Radius(mm(1.5)),
                section: Section::Circle,
            };
            scx_blend::blend(&post.body, &[ask], cx).unwrap().done.body
        });
        let draft = |b: &Brep, angle: DraftAngle| {
            let round = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Cone(_));
            let sides: Vec<FaceId> = b
                .faces()
                .filter(|f| round(f.surface()))
                .map(scx_brep::Face::id)
                .collect();
            let done = run(proofs, |cx| {
                scx_offset::draft_faces(b, &sides, &Plane::new(z), z.z(), angle, cx)
            });
            done.unwrap().body
        };
        for [first, second] in [[4.0, 2.5], [4.0, -6.5], [-5.0, 2.0]] {
            let say = format!("{proofs:?} {first} {second}");
            let once = sound(&draft(&post, FromFace((first + second) * DEG)), &say);
            let one = draft(&post, FromFace(first * DEG));
            for angle in [FromFace(second * DEG), FromPull((first + second) * DEG)] {
                let got = sound(&draft(&one, angle), &say);
                assert!((got - once).abs() < 1e-9 * once, "{say}: {got} != {once}");
            }
            let (got, want) = (sound(&draft(&one, FromPull(0.0)), &say), sound(&post, &say));
            assert!((got - want).abs() < 1e-9 * want, "{say}: {got} != {want}");
        }
    }
}
