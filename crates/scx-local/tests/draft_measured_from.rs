// Written for solidcorex. Apache-2.0.
//! What a draft's angle is measured from (row `PF12203`): from the pull it is the lean the face is
//! to have, from the face the lean it gains. Both are held to closed forms for flat and round
//! sides, alone and in a rounded outline: two drafts from the face one after the other are one of
//! their sum, about square and oblique neutral planes, both ways, far out and at other sizes.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;

use common::{class, doc, mm};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_check::Class;
use scx_local::{
    DraftAngle, DraftRefusal, Drafted, LocalError, LocalRefusal, draft_faces, draft_surfaces,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

use DraftAngle::{FromFace, FromPull};

const DEG: f64 = PI / 180.0;
const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// Two drafts one after the other, degrees.
const TWICE: [[f64; 2]; 6] = [
    [4.0, 2.5],
    [4.0, -6.5],
    [-5.0, 2.0],
    [-2.0, -3.5],
    [6.0, -6.0],
    [5e-5, 3.0],
];

fn draft(
    b: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    angle: DraftAngle,
    proofs: Proofs,
) -> Result<Done<Drafted>, LocalError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    draft_faces(b, faces, neutral, UnitVec3::Z, angle, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// Sound and of the volume `want`, to `rel` of it.
fn holds(b: &Brep, want: f64, rel: f64, at: &str) {
    assert_eq!(class(b), Class::Solid, "{at}");
    let got = vol(b);
    assert!((got - want).abs() <= rel * want, "{at}: {got} != {want}");
}

fn refusal(r: Result<Done<Drafted>, LocalError>) -> DraftRefusal {
    match r {
        Err(LocalError::Refused(LocalRefusal::Draft(d))) => d,
        other => panic!("not a draft refusal: {:?}", other.map(|d| d.report.work)),
    }
}

/// The plane through `o` with normal `n`.
fn neutral(o: [f64; 3], n: [f64; 3]) -> Plane {
    let n = Vec3::new(n[0], n[1], n[2]);
    Plane::new(Frame::new(Point3::new(o[0], o[1], o[2]), n, Vec3::X).unwrap())
}

/// `outline` extruded `h` up from `o`: the body and its sides.
fn raised(
    outline: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    o: [f64; 3],
    h: f64,
) -> (Brep, Vec<Vec<FaceId>>) {
    let region = Region::new(outline, holes, doc().resolution()).unwrap();
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    let made = common::with_cx(|cx| {
        scx_make::extrude(&region, &frame, Span::new(mm(0.0), mm(h)), cx).unwrap()
    });
    (made.body, made.faces.walls)
}

/// The rectangle `[0, a] x [0, b]`: its sides are y = 0, x = a, y = b, x = 0.
fn rectangle(a: f64, b: f64) -> Vec<Segment> {
    let p = Point2::new;
    let at = [p(0.0, 0.0), p(a, 0.0), p(a, b), p(0.0, b)];
    (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect()
}

/// [`rectangle`] with its corners rounded by `r`.
fn rounded(a: f64, b: f64, r: f64) -> Vec<Segment> {
    let p = Point2::new;
    let arc = |x, y, from, to| Segment::arc(p(x, y), from, to, Sense::Forward);
    vec![
        Segment::line(p(r, 0.0), p(a - r, 0.0)),
        arc(a - r, r, p(a - r, 0.0), p(a, r)),
        Segment::line(p(a, r), p(a, b - r)),
        arc(a - r, b - r, p(a, b - r), p(a - r, b)),
        Segment::line(p(a - r, b), p(r, b)),
        arc(r, b - r, p(r, b), p(0.0, b - r)),
        Segment::line(p(0.0, b - r), p(0.0, r)),
        arc(r, r, p(0.0, r), p(r, 0.0)),
    ]
}

/// The outward normal of the flat face `f`, its lean read from it: `sin lean = n . pull`.
fn lean(b: &Brep, f: FaceId) -> f64 {
    let Surface::Plane(p) = b.face(f).unwrap().surface() else {
        panic!("not a plane")
    };
    let n = p.frame().z().as_vec();
    // the side at x = a faces +x
    fmath::asin(n.z * n.x.signum())
}

/// The side x = 16 s of the block 16 x 12 x 10 (times `s`) at `o`, drafted twice about the plane
/// through its middle height whose normal leans by `tilt` in y: a wedge about the hinge. The
/// lean `t` turns the normal by `phi` about the hinge, `sin phi = sin t / cos tilt`, and at `d`
/// from the hinge, across it in the side, the side has moved by `d tan phi`: over the
/// rectangle b x h centred on the hinge the wedges cancel, so the hinge is put at a quarter of the height.
#[test]
fn a_flat_side_drafted_twice_leans_by_the_sum() {
    for (s, o) in [
        (1.0, [0.0; 3]),
        (1.0, [1e5, -1e5, 1e5]),
        (0.01, [0.0; 3]),
        (1000.0, [0.0; 3]),
    ] {
        let [a, b, h] = [16.0 * s, 12.0 * s, 10.0 * s];
        let (block, walls) = raised(rectangle(a, b), vec![], o, h);
        let side = walls[0][1];
        for tilt in [0.0_f64, 0.3, -0.6] {
            let (sn, cs) = fmath::sin_cos(tilt);
            let at = [o[0], o[1] + b / 2.0, o[2] + h / 4.0];
            let plane = neutral(at, [0.0, sn, cs]);
            for [first, second] in TWICE {
                let total = (first + second) * DEG;
                // the middle of the side is h / 4 over the hinge, cos tilt of it across
                let tan = fmath::tan(fmath::asin(fmath::sin(total) / cs));
                let want = a * b * h - b * h * (h / 4.0 * cs) * tan;
                for proofs in PROOFS {
                    let say = format!("{s} {o:?} {tilt} {first} {second} {proofs:?}");
                    let of = |body: &Brep, angle| draft(body, &[side], &plane, angle, proofs);
                    let one = of(&block, FromFace(first * DEG)).unwrap().body;
                    let two = of(&one, FromFace(second * DEG)).unwrap();
                    assert!(two.report.warnings.is_empty(), "{say}");
                    let far = if o[0] == 0.0 { 1e-11 } else { 1e-9 };
                    holds(&two.body, want, far, &say);
                    assert!((lean(&two.body, side) - total).abs() < 1e-13, "{say}");
                    // from the pull the first draft is of no account
                    let set = of(&one, FromPull(total)).unwrap().body;
                    holds(&set, want, far, &say);
                    // and where the side holds the pull the two are one, to the bit
                    let upright = [FromPull, FromFace].map(|f| of(&block, f(first * DEG)).unwrap());
                    let [x, y] = upright.map(|d| scx_record::encode(&d.body).unwrap());
                    assert_eq!(x, y, "{say}");
                }
            }
        }
    }
}

/// A post r 6 and a plate's hole r 6, 10 high, the plane 3 over the foot. A lean of `t` takes
/// the radius `6 - (z - 3) tan t` (the post) or `6 + (z - 3) tan t` (the hole).
#[test]
fn a_round_wall_drafted_twice_leans_by_the_sum() {
    let (r, h, at) = (6.0, 10.0, 3.0);
    // the integral of pi (r + k (z - at))^2 over the height
    let under = |k: f64| {
        let f = |z: f64| {
            let u = z - at;
            r * r * u + r * k * u * u + k * k * u * u * u / 3.0
        };
        PI * (f(h) - f(0.0))
    };
    for turn in [0.0, 0.6131, PI / 2.0, PI] {
        for o in [[0.0; 3], [1e5, 1e5, -1e5]] {
            let ring = |c: [f64; 2], sense| {
                let (s, k) = fmath::sin_cos(turn);
                let p = Point2::new;
                let (e, w) = (p(c[0] + r * k, c[1] + r * s), p(c[0] - r * k, c[1] - r * s));
                let c = p(c[0], c[1]);
                vec![Segment::arc(c, e, w, sense), Segment::arc(c, w, e, sense)]
            };
            let post = raised(ring([0.0; 2], Sense::Forward), vec![], o, h);
            let hole = vec![ring([15.0, 15.0], Sense::Reversed)];
            let plate = raised(rectangle(30.0, 30.0), hole, o, h);
            let plane = neutral([o[0], o[1], o[2] + at], [0.0, 0.0, 1.0]);
            for (body, walls, pin) in [(post.0, &post.1[0], true), (plate.0, &plate.1[1], false)] {
                for [first, second] in TWICE {
                    let k = fmath::tan((first + second) * DEG);
                    let want = if pin { under(-k) } else { 9000.0 - under(k) };
                    for proofs in PROOFS {
                        let say = format!("{turn} {o:?} pin {pin} {first} {second} {proofs:?}");
                        let one = draft(&body, walls, &plane, FromFace(first * DEG), proofs);
                        let one = one.unwrap();
                        let wall: Vec<FaceId> = one
                            .body
                            .faces()
                            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
                            .map(scx_brep::Face::id)
                            .collect();
                        for angle in [FromFace(second * DEG), FromPull((first + second) * DEG)] {
                            let two = draft(&one.body, &wall, &plane, angle, proofs).unwrap();
                            holds(&two.body, want, 1e-9, &format!("{say} {angle:?}"));
                        }
                    }
                }
            }
        }
    }
}

/// A block 30 x 20 x 8 with corners rounded 5, all round: flat sides smooth with round ones, which
/// have no crossing to trace. Moved in by `d` the outline's area is `A - P d + pi d^2`, so with
/// `k = tan t` from the foot the volume is `A h - P k h^2 / 2 + pi k^2 h^3 / 3`.
#[test]
fn a_rounded_outline_drafted_twice_leans_by_the_sum() {
    let (a, b, r, h) = (30.0, 20.0, 5.0, 8.0);
    let area = a * b - (4.0 - PI) * r * r;
    let round = 2.0 * (a + b) - 8.0 * r + 2.0 * PI * r;
    for o in [[0.0; 3], [1e5, 3e4, 0.0]] {
        let (block, walls) = raised(rounded(a, b, r), vec![], o, h);
        let sides = &walls[0];
        let plane = neutral(o, [0.0, 0.0, 1.0]);
        for [first, second] in TWICE {
            let k = fmath::tan((first + second) * DEG);
            let want = area * h - round * k * h * h / 2.0 + PI * k * k * h * h * h / 3.0;
            for proofs in PROOFS {
                let one = draft(&block, sides, &plane, FromFace(first * DEG), proofs).unwrap();
                for angle in [FromFace(second * DEG), FromPull((first + second) * DEG)] {
                    let say = format!("{o:?} {first} {second} {proofs:?} {angle:?}");
                    let two = draft(&one.body, sides, &plane, angle, proofs);
                    let two = two.unwrap_or_else(|e| panic!("{say}: {e}"));
                    holds(&two.body, want, 1e-9, &say);
                }
            }
        }
    }
}

/// A zero from where the faces stand gives the body back to the bit and names nothing; from the
/// pull it sets the leaning flat and round sides upright, each named with its lean before.
#[test]
fn a_zero_moves_nothing_from_the_face_and_straightens_from_the_pull() {
    let (block, walls) = raised(rounded(30.0, 20.0, 5.0), vec![], [0.0; 3], 8.0);
    let sides = &walls[0];
    let foot = neutral([0.0; 3], [0.0, 0.0, 1.0]);
    let leaning = draft(&block, sides, &foot, FromFace(4.0 * DEG), Proofs::Prove).unwrap();
    let leaning = leaning.body;
    let still = draft(&leaning, sides, &foot, FromFace(0.0), Proofs::Prove).unwrap();
    assert_eq!(
        scx_record::encode(&still.body).unwrap(),
        scx_record::encode(&leaning).unwrap()
    );
    assert!(still.report.warnings.is_empty());
    for (f, s) in draft_surfaces(&leaning, sides, &foot, UnitVec3::Z, FromFace(0.0)).unwrap() {
        assert_eq!(&s, leaning.face(f).unwrap().surface());
    }
    let upright = draft(&leaning, sides, &foot, FromPull(0.0), Proofs::Prove).unwrap();
    holds(&upright.body, vol(&block), 1e-11, "upright");
    let named: Vec<FaceId> = upright
        .report
        .warnings
        .iter()
        .map(|w| match (w.entity, w.kind) {
            (Entity::Face(f), WarningKind::DraftStraightened { tilt }) => {
                assert!((tilt.rad() - 4.0 * DEG).abs() < 1e-14, "{tilt:?}");
                f
            }
            other => panic!("{other:?}"),
        })
        .collect();
    let mut asked = sides.clone();
    asked.sort();
    assert_eq!(named, asked);
}

/// A zero from the pull takes away a lean of any size, of either sign, and names it: on a side
/// 800 high 8e-7 is 64 resolutions at the top. An upright side asked with them is not named, and
/// a second zero moves nothing.
#[test]
fn a_zero_from_the_pull_straightens_the_smallest_lean() {
    let (a, b, h) = (30.0, 14.0, 800.0);
    let (block, walls) = raised(rectangle(a, b), vec![], [0.0; 3], h);
    let [front, right, _, left] = walls[0][..] else {
        panic!("four sides")
    };
    for tilt in [0.0_f64, 0.3] {
        let foot = neutral([0.0; 3], [0.0, fmath::sin(tilt), fmath::cos(tilt)]);
        for t in [8e-7, -8e-7, 3e-8, -3e-8, 1.1e-6, -1.1e-6] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let say = format!("{tilt} {t} {proofs:?}");
                let of = |b: &Brep, faces: &[FaceId], angle| {
                    draft(b, faces, &foot, angle, proofs).unwrap_or_else(|e| panic!("{say}: {e}"))
                };
                let one = of(&block, &[right], FromFace(t)).body;
                assert!((lean(&one, right) - t).abs() < 1e-14, "{say}");
                if tilt == 0.0 {
                    holds(
                        &one,
                        a * b * h - b * h * h * fmath::tan(t) / 2.0,
                        1e-12,
                        &say,
                    );
                }
                // the left side the other way, in steps past the old threshold and under it
                let two = of(&one, &[left], FromFace(-2.0 * t)).body;
                let done = of(&two, &[left, front, right], FromPull(0.0));
                holds(&done.body, a * b * h, 1e-12, &say);
                let mut named: Vec<(FaceId, f64)> = done
                    .report
                    .warnings
                    .iter()
                    .map(|w| match (w.entity, w.kind) {
                        (Entity::Face(f), WarningKind::DraftStraightened { tilt }) => {
                            (f, tilt.rad())
                        }
                        other => panic!("{say}: {other:?}"),
                    })
                    .collect();
                named.sort_by_key(|n| n.0);
                let mut want = [(right, t), (left, -2.0 * t)];
                want.sort_by_key(|n| n.0);
                assert_eq!(named.len(), 2, "{say}: {named:?}");
                for (n, w) in named.iter().zip(want) {
                    assert!(n.0 == w.0 && (n.1 - w.1).abs() < 1e-14, "{say}: {named:?}");
                }
                let again = of(&done.body, &[left, front, right], FromPull(0.0));
                assert!(again.report.warnings.is_empty(), "{say}");
                assert_eq!(
                    scx_record::encode(&again.body).unwrap(),
                    scx_record::encode(&done.body).unwrap(),
                    "{say}"
                );
                // from where it stands a zero is still nothing
                let still = of(&one, &[right], FromFace(0.0));
                assert!(still.report.warnings.is_empty(), "{say}");
                assert_eq!(
                    scx_record::encode(&still.body).unwrap(),
                    scx_record::encode(&one).unwrap(),
                    "{say}"
                );
            }
        }
    }
}

/// About a plane leaning 60 degrees along the side, a side can lean by 30 at most. One at 20
/// has 10 left one way and 50 the other, and one drafted past a quarter turn is no draft, though
/// the sine of the sum is one a side can have.
#[test]
fn a_side_too_steep_is_refused_with_what_is_left() {
    let (block, walls) = raised(rectangle(40.0, 4.0), vec![], [0.0; 3], 4.0);
    let side = walls[0][1];
    let (s, c) = fmath::sin_cos(60.0 * DEG);
    let steep = neutral([0.0, 2.0, 2.0], [0.0, s, c]);
    let of = |b: &Brep, n: &Plane, a: f64| draft(b, &[side], n, FromFace(a * DEG), Proofs::Prove);
    let leaning = of(&block, &steep, 20.0).unwrap().body;
    for (asked, left) in [(12.0, 10.0), (-52.0, 50.0)] {
        let DraftRefusal::AngleTooSteep { face, clear } = refusal(of(&leaning, &steep, asked))
        else {
            panic!("not too steep")
        };
        assert_eq!(face, side);
        let clear = clear.unwrap() / DEG;
        assert!(clear <= left && clear > left - 1e-9, "{asked}: {clear}");
    }
    let level = neutral([0.0; 3], [0.0, 0.0, 1.0]);
    let leaning = of(&block, &level, 70.0).unwrap().body;
    let DraftRefusal::AngleTooSteep { clear, .. } = refusal(of(&leaning, &level, 30.0)) else {
        panic!("not too steep")
    };
    let clear = clear.unwrap() / DEG;
    assert!(clear <= 20.0 && clear > 20.0 - 1e-5, "{clear}");
}

/// A plate 60 x 60 x 2 with a hole r 10 in its middle, one r 1 whose wall is 2 from that and one
/// r 1 whose wall is 2 from the side x = 60: with the hinge 1 under the foot the side and the big
/// hole's wall reach theirs at the top, `tan t = 2 / 3`. From a lean of its own the bound given
/// is of what is left to that: all but all of it for the flat side, for the round wall less, as
/// it takes the hole for a ball about its box. The draft just under it builds.
#[test]
fn the_clear_angle_is_measured_as_the_one_asked() {
    let hole = |x, r| {
        let c = Point2::new(x, 30.0);
        vec![Segment::circle(c, r, Sense::Reversed)]
    };
    let truth = fmath::atan(2.0 / 3.0) / DEG;
    let under = neutral([0.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
    // past the whole of the top rim and short of the bottom one
    let past = fmath::atan(1.5) / DEG;
    let holes = vec![hole(30.0, 10.0), hole(43.0, 1.0), hole(57.0, 1.0)];
    let (plate, walls) = raised(rectangle(60.0, 60.0), holes, [0.0; 3], 2.0);
    for (faces, near, short) in [
        (&walls[0][1..2], &walls[3], 1e-3),
        (&walls[1][..], &walls[2], 12.0),
    ] {
        for first in [3.0, -4.0] {
            let of = |b: &Brep, a: f64| draft(b, faces, &under, FromFace(a * DEG), Proofs::Prove);
            let one = of(&plate, first).unwrap().body;
            let left = truth - first;
            let DraftRefusal::BreaksThrough { hole, clear, .. } = refusal(of(&one, past - first))
            else {
                panic!("not a break-through: {near:?} {first}")
            };
            assert!(near.contains(&hole));
            let clear = clear.unwrap() / DEG;
            assert!(
                clear <= left && clear > left - short,
                "{near:?} {first}: {clear} {left}"
            );
            assert!(of(&one, clear - 1e-3).is_ok(), "{near:?} {first}");
        }
    }
}

/// A wall swept along the pull from a spline holds the pull, so its draft is one whatever it is
/// measured from; drafted once it is no such sweep, and is refused as that both ways.
#[test]
fn a_swept_wall_holds_the_pull() {
    let p = Point2::new;
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(12.0, 0.0)),
        Segment::cubic(p(12.0, 0.0), p(14.0, 0.0), p(16.0, 2.0), p(16.0, 4.5)),
        Segment::cubic(p(16.0, 4.5), p(16.0, 7.0), p(14.0, 9.0), p(12.0, 9.0)),
        Segment::line(p(12.0, 9.0), p(0.0, 9.0)),
        Segment::line(p(0.0, 9.0), p(0.0, 0.0)),
    ];
    let (body, walls) = raised(outline, vec![], [0.0; 3], 6.0);
    let sides = &walls[0];
    let foot = neutral([0.0; 3], [0.0, 0.0, 1.0]);
    let [x, y] = [FromPull, FromFace]
        .map(|f| draft(&body, sides, &foot, f(3.0 * DEG), Proofs::Prove).unwrap());
    assert_eq!(
        scx_record::encode(&x.body).unwrap(),
        scx_record::encode(&y.body).unwrap()
    );
    let wall = sides[1];
    for angle in [FromPull(2.0 * DEG), FromFace(2.0 * DEG)] {
        assert_eq!(
            refusal(draft(&x.body, &[wall], &foot, angle, Proofs::Prove)),
            DraftRefusal::NotSweptAlongPull { face: wall }
        );
    }
}
