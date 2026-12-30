// Written for solidcorex. Apache-2.0.

//! Issue 2585: two rims of one ball that touch at one point, rounded in one blend or one after
//! the other.
//!
//! The part is a ball about the origin and a block in common, of whose faces two cut the ball:
//! `z = 10` and `y = 10` with a ball of radius `10 sqrt 2`, whose rims touch at `(0, 10, 10)`.
//! One rim rounded alone is a body turned about its circle's axis, and the right body is what
//! the two of them have in common.
//!
//! Truth: the solid is star-shaped about the ball's centre, its reach along a direction the
//! least of the two rounded rims' alone (each a line, a circle and the ball in the plane of the
//! axis). The volume is the closed form of each rim alone and one integral of the cube of that
//! reach for what they share, by three-point Gauss over 2000 and 1000 bands, apart from any
//! kernel. The two agree to 1e-5.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;

use scx_base::error::ErrorKind;
use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, PlanError, Size, blend};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// The rounds' radii with the volume of both rims rounded, and of one of them.
const ROUNDS: [(f64, f64, f64); 2] = [
    (1.0, 10_469.137_914, 10_470.537_641),
    (0.25, 10_471.805_737, 10_471.890_085),
];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    promoting(proofs, true, f)
}

fn promoting<T>(proofs: Proofs, on: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!on);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A ball about the origin, its pole along `pole` and its seam in the half plane of `seam`, in
/// common with the block up to `y` and `z`.
struct Part {
    radius: f64,
    y: f64,
    z: f64,
    pole: Vec3,
    seam: Vec3,
}

impl Part {
    /// The two rims that touch at `(0, 10, 10)`.
    fn touching([pole, seam]: [Vec3; 2]) -> Self {
        Self {
            radius: 200.0_f64.sqrt(),
            y: 10.0,
            z: 10.0,
            pole,
            seam,
        }
    }

    fn body(&self) -> Brep {
        under(Proofs::Sample, |cx| {
            let at = Frame::new(Point3::new(-20.0, -20.0, -20.0), Vec3::Z, Vec3::X).unwrap();
            let sides = [40.0, 20.0 + self.y, 20.0 + self.z].map(mm);
            let block = scx_make::block(&at, sides, cx).unwrap().body;
            let at = Frame::new(ORIGIN, self.pole, self.seam).unwrap();
            let ball = scx_make::sphere(&at, mm(self.radius), cx).unwrap().body;
            boolean(&block, &ball, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        })
    }

    /// What `b` still has of the rims on `z` and on `y`.
    fn rims(&self, b: &Brep) -> [Vec<EdgeId>; 2] {
        [(Vec3::Z, self.z), (Vec3::Y, self.y)].map(|(n, h)| rim(b, self.radius, n, h))
    }
}

/// The edges of `b` on the ball of radius `radius` about the origin and at `height` along `n`.
fn rim(b: &Brep, radius: f64, n: Vec3, height: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            matches!(curve, Curve::Circle(_))
                && (0..=6).all(|k| {
                    let p = curve.point(interval.evaluate(f64::from(k) / 6.0)) - ORIGIN;
                    (p.dot(n) - height).abs() < 1e-9 && (p.length() - radius).abs() < 1e-9
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Where the ball's poles and seam lie: its seam clear of both rims, over the one, over the
/// other, over both, through the touch, ending at the touch from its pole there, a pole on a
/// rim, and past the touch by a thousandth.
fn seams() -> [(&'static str, [Vec3; 2]); 11] {
    let v = Vec3::new;
    [
        ("clear", [Vec3::X, -Vec3::Z]),
        ("over the z rim", [Vec3::Z, Vec3::X]),
        ("over the z rim, far side", [Vec3::Z, -Vec3::Y]),
        ("over the y rim", [Vec3::Y, Vec3::X]),
        ("over both", [v(0.0, 1.0, -1.0), v(0.9, 0.5, 0.3)]),
        ("through the touch, along z", [Vec3::Z, Vec3::Y]),
        ("through the touch, across", [Vec3::X, v(0.0, 1.0, 1.0)]),
        ("pole at the touch", [v(0.0, 1.0, 1.0), Vec3::X]),
        ("pole on the z rim", [v(1.0, 0.0, 1.0), -Vec3::Y]),
        ("aslant", [v(0.3, 0.2, 1.0), v(0.9, 0.3, 0.0)]),
        ("just past the touch", [Vec3::X, v(0.0, 1.0, 1.001)]),
    ]
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Blended, InsertError> {
    under(proofs, |cx| blend(b, asks, cx))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `got`'s body: one clean solid of `faces` faces at `truth`, nothing left unproved under
/// [`Proofs::Prove`], and each of `picked` with a face of its own.
fn holds(
    got: Result<Blended, InsertError>,
    truth: f64,
    faces: usize,
    picked: &[EdgeId],
    proofs: Proofs,
    what: &str,
) -> Brep {
    let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
    for e in picked {
        assert!(
            got.made.iter().any(|m| m.edge() == *e),
            "{what}: no face for {e:?}"
        );
    }
    let b = got.done.body;
    let checked = under(proofs, |cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(checked.is_clean(), "{what}: {:?}", checked.list);
    assert_eq!(checked.class, Class::Solid, "{what}");
    if proofs == Proofs::Prove {
        assert_eq!(checked.unchecked, vec![], "{what}");
    }
    let v = vol(&b);
    assert!((v - truth).abs() < 1e-4, "{what}: {v} is not {truth}");
    assert_eq!(b.faces().count(), faces, "{what}");
    b
}

/// Both rims of `part` in one blend, and the one after the other in both orders, all at `truth`.
fn every_way(part: &Part, r: [f64; 2], truth: f64, proofs: Proofs, what: &str) {
    let b = part.body();
    let [on_z, on_y] = part.rims(&b);
    let all = [on_z.clone(), on_y.clone()].concat();
    let [z, y] = r;
    let asks = [round(on_z.clone(), z), round(on_y.clone(), y)];
    let both = blended(&b, &asks, proofs);
    holds(both, truth, 5, &all, proofs, &format!("{what}, both"));
    for (z_first, first) in [(true, round(on_z, z)), (false, round(on_y, y))] {
        let what = format!("{what}, z first {z_first}");
        let one = blended(&b, &[first], proofs)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done
            .body;
        let [on_z, on_y] = part.rims(&one);
        let (left, size) = if z_first { (on_y, y) } else { (on_z, z) };
        let got = blended(&one, &[round(left.clone(), size)], proofs);
        holds(got, truth, 5, &left, proofs, &what);
    }
}

/// Every place of the ball's seam, both sizes: in one blend, and the one rim after the other.
#[test]
fn two_rims_that_touch_are_rounded_the_same_every_way() {
    for (name, seam) in seams() {
        for (r, truth, _) in ROUNDS {
            let what = format!("{name}, round {r}");
            every_way(&Part::touching(seam), [r; 2], truth, Proofs::Sample, &what);
        }
    }
}

#[test]
fn two_rims_that_touch_are_proved_every_way() {
    for (name, seam) in seams() {
        for (r, truth, _) in ROUNDS {
            let what = format!("{name}, round {r}, proved");
            every_way(&Part::touching(seam), [r; 2], truth, Proofs::Prove, &what);
        }
    }
}

/// One rim alone is rounded whole through the touch, wherever the seam splits it.
#[test]
fn one_rim_alone_is_rounded_through_the_touch() {
    for (name, seam) in seams() {
        let part = Part::touching(seam);
        let b = part.body();
        for (r, _, truth) in ROUNDS {
            for rim in part.rims(&b) {
                let what = format!("{name}, round {r}, {} arcs", rim.len());
                let got = blended(&b, &[round(rim.clone(), r)], Proofs::Prove);
                holds(got, truth, 4, &rim, Proofs::Prove, &what);
            }
        }
    }
}

/// Rounds of two sizes: the wider or the narrower one first.
#[test]
fn rounds_of_two_sizes_that_touch_are_the_same_every_way() {
    for (name, seam) in seams() {
        for (r, truth) in [
            ([1.0, 0.25], 10_470.456_953),
            ([0.25, 1.0], 10_470.456_953),
            ([2.0, 0.5], 10_465.447_118),
        ] {
            let what = format!("{name}, rounds {r:?}");
            every_way(&Part::touching(seam), r, truth, Proofs::Sample, &what);
        }
    }
}

/// Two circles of unequal radius: a ball of radius 10 cut at 8 and at 6 touches at `(0, 6, 8)`.
#[test]
fn unequal_rims_that_touch_are_rounded_the_same_every_way() {
    let touch = Vec3::new(0.0, 0.6, 0.8);
    let at_the_touch = [
        ("the seam through their touch", [Vec3::X, touch]),
        ("the pole at their touch", [touch, Vec3::X]),
    ];
    for (name, [pole, seam]) in seams().into_iter().chain(at_the_touch) {
        let part = Part {
            radius: 10.0,
            y: 6.0,
            z: 8.0,
            pole,
            seam,
        };
        for (r, truth) in [(1.0, 3_633.407_433), (0.25, 3_635.726_543)] {
            let what = format!("{name}, unequal, round {r}");
            every_way(&part, [r; 2], truth, Proofs::Prove, &what);
        }
    }
}

/// The body runs through the touch without a jump: rims that stand a little apart, or cross a
/// little, are rounded to the volume of their own planes.
#[test]
fn rims_that_nearly_touch_are_rounded_to_their_own_volume() {
    for seam in [[Vec3::X, -Vec3::Z], [Vec3::Z, Vec3::X]] {
        for (off, r, truth) in [
            (1e-2, 1.0, 10_472.278_628),
            (1e-3, 1.0, 10_469.452_260),
            (1e-5, 1.0, 10_469.141_058),
            (-1e-3, 1.0, 10_468.823_508),
            (-1e-2, 1.0, 10_465.991_113),
            (1e-2, 0.25, 10_474.944_076),
            (1e-3, 0.25, 10_472.119_850),
            (1e-5, 0.25, 10_471.808_879),
            (-1e-3, 0.25, 10_471.491_563),
            (-1e-2, 0.25, 10_468.661_216),
        ] {
            let part = Part {
                y: 10.0 + off,
                ..Part::touching(seam)
            };
            let b = part.body();
            let all = part.rims(&b).concat();
            let got = blended(&b, &[round(all.clone(), r)], Proofs::Prove);
            let what = format!("off by {off}, round {r}");
            holds(got, truth, 5, &all, Proofs::Prove, &what);
        }
    }
}

/// The cube whose six rims all touch each other (`arcs_used_up`), one rim after another: the
/// volume of all six in one blend.
#[test]
fn six_rims_one_after_another_are_the_six_together() {
    let radius = 200.0_f64.sqrt();
    let sides = [Vec3::Z, Vec3::Y, Vec3::X, -Vec3::Z, -Vec3::Y, -Vec3::X];
    for (r, truth) in [(1.0, 7_712.815_612), (0.25, 7_720.063_542)] {
        let mut b = under(Proofs::Sample, |cx| {
            let at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
            let cube = scx_make::block(&at, [mm(20.0); 3], cx).unwrap().body;
            let at = Frame::new(ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let ball = scx_make::sphere(&at, mm(radius), cx).unwrap().body;
            boolean(&cube, &ball, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        });
        for n in sides {
            let left = rim(&b, radius, n, 10.0);
            assert!(!left.is_empty());
            b = blended(&b, &[round(left, r)], Proofs::Sample)
                .unwrap_or_else(|e| panic!("round {r}, side {n:?}: {e}"))
                .done
                .body;
        }
        let v = vol(&b);
        assert!((v - truth).abs() < 1e-4, "round {r}: {v} is not {truth}");
        let checked = under(Proofs::Prove, |cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
        assert!(checked.is_clean(), "round {r}: {:?}", checked.list);
    }
}

/// The planes, or one of them, written as nets on the ball as it is: the same body where geometry
/// is promoted, and where it is not that or a refusal by name, never the smaller body with a ball
/// rolled between the planes.
#[test]
fn planes_written_as_nets_are_never_rolled_between() {
    let r = ROUNDS[0];
    for (name, seam) in seams() {
        let part = Part::touching(seam);
        let plain = part.body();
        let planes: Vec<FaceId> = plain
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        for nets in [&planes[..], &planes[..1]] {
            let b = nurbs_twin_of(&plain, nets).unwrap().body;
            let all = part.rims(&b).concat();
            assert_eq!(all.len(), part.rims(&plain).concat().len());
            let asks = [round(all.clone(), r.0)];
            let what = format!("{name}, {} planes as nets", nets.len());
            let got = promoting(Proofs::Sample, true, |cx| blend(&b, &asks, cx));
            holds(got, r.1, 5, &all, Proofs::Sample, &what);
            // refused, or the same body
            if let Ok(got) = promoting(Proofs::Sample, false, |cx| blend(&b, &asks, cx)) {
                let v = vol(&got.done.body);
                assert!((v - r.1).abs() < 1e-4, "{what}, not promoted: {v}");
            }
        }
    }
}

/// What the second round cannot take safely is refused by name, not built: a pin or a hole that
/// stands in its ring, and a chamfer on either rim. The pin and the hole clear of the ring stay.
#[test]
fn what_the_second_round_would_cut_into_is_refused_by_name() {
    let part = Part::touching([Vec3::X, -Vec3::Z]);
    let b = part.body();
    let first = |ask: BlendAsk| blended(&b, &[ask], Proofs::Sample).unwrap().done.body;
    let one = first(round(part.rims(&b)[0].clone(), 1.0));
    // a pin of radius 0.3 square to the y plane, at `x` from the rim's axis, 3 above the plane
    // and 2 below it
    let size = PI * 0.09;
    for (x, truth) in [(8.0, Some([3.0 * size, -2.0 * size])), (9.5, None)] {
        let pin = under(Proofs::Sample, |cx| {
            let at = Frame::new(Point3::new(x, 8.0, 0.0), Vec3::Y, Vec3::X).unwrap();
            scx_make::cylinder(&at, mm(0.3), mm(5.0), cx).unwrap().body
        });
        for (k, op) in [BooleanOp::Union, BooleanOp::Subtract]
            .into_iter()
            .enumerate()
        {
            let with = under(Proofs::Sample, |cx| boolean(&one, &pin, op, cx))
                .unwrap()
                .body;
            let left = part.rims(&with)[1].clone();
            let got = blended(&with, &[round(left.clone(), 1.0)], Proofs::Sample);
            let what = format!("{op:?} at {x}");
            match truth {
                Some(more) => {
                    holds(got, ROUNDS[0].1 + more[k], 7, &left, Proofs::Sample, &what);
                }
                None => assert!(
                    matches!(got, Err(InsertError::TooLarge { .. })),
                    "{what}: {got:?}"
                ),
            }
        }
    }
    let chamfer = |edges| BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    let after = part.rims(&one)[1].clone();
    assert!(blended(&one, &[chamfer(after)], Proofs::Sample).is_err());
    let one = first(chamfer(part.rims(&b)[0].clone()));
    let after = part.rims(&one)[1].clone();
    assert!(blended(&one, &[round(after, 1.0)], Proofs::Sample).is_err());
}

/// `b` blended by `asks` on a grant of `limit` units.
fn granted(
    b: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
    limit: u64,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs).with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    blend(
        b,
        asks,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// The cube with the ball whose six rims all touch, the rim on `z` rounded.
fn cube_with_a_round() -> Brep {
    let b = under(Proofs::Sample, |cx| {
        let at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let cube = scx_make::block(&at, [mm(20.0); 3], cx).unwrap().body;
        let at = Frame::new(ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let ball = scx_make::sphere(&at, mm(200.0_f64.sqrt()), cx)
            .unwrap()
            .body;
        boolean(&cube, &ball, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    let on_z = rim(&b, 200.0_f64.sqrt(), Vec3::Z, 10.0);
    blended(&b, &[round(on_z, 1.0)], Proofs::Sample)
        .unwrap()
        .done
        .body
}

/// The second round, and two more rims after it in one blend, stay within what they are granted: what
/// they report is enough and never more than the grant, and on every grant tried the body is the same
/// or the blend ends as out of budget.
#[test]
fn the_rounds_after_another_stay_within_their_grant() {
    let part = Part::touching([Vec3::X, -Vec3::Z]);
    let b = part.body();
    let one = blended(&b, &[round(part.rims(&b)[0].clone(), 1.0)], Proofs::Sample)
        .unwrap()
        .done
        .body;
    let second = vec![round(part.rims(&one)[1].clone(), 1.0)];
    let cube = cube_with_a_round();
    let two = [Vec3::Y, Vec3::X].map(|n| round(rim(&cube, 200.0_f64.sqrt(), n, 10.0), 1.0));
    let sample = [Proofs::Sample];
    for (what, b, asks, modes) in [
        ("one", &one, second, &[Proofs::Sample, Proofs::Prove][..]),
        ("two", &cube, two.to_vec(), &sample[..]),
    ] {
        for &proofs in modes {
            let whole = blended(b, &asks, proofs).unwrap();
            let work = whole.done.report.work;
            let truth = vol(&whole.done.body);
            // a step of the cuts may take a share of what is left, so less is done on less
            let run = |grant: u64| {
                let got = granted(b, &asks, proofs, grant);
                match got {
                    Ok(got) => {
                        let said = got.done.report.work;
                        assert!(said <= grant, "{what}, {proofs:?}: {said} on {grant}");
                        assert!((vol(&got.done.body) - truth).abs() < 1e-9, "{grant}");
                        true
                    }
                    Err(e) => {
                        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {work}: {e}");
                        false
                    }
                }
            };
            assert!(run(work), "{what}, {proofs:?}: not on the {work} it took");
            // halving ends at a grant that is short beside one that is enough: not the least of all, as
            // more than one may stand so
            let (mut short, mut enough) = (0, work);
            while enough - short > 1 {
                let grant = short.midpoint(enough);
                if run(grant) {
                    enough = grant;
                } else {
                    short = grant;
                }
            }
            // the report less one, and what the second round was once built on while it told of one more:
            // built within the grant, or out of budget
            run(work - 1);
            run(18_654);
            for grant in (0..6).map(|k| short * k / 6).chain([1, 2, 10]) {
                assert!(!run(grant), "{what}, {proofs:?}: built on {grant}");
            }
        }
    }
}

/// An ask that names no edge is refused beside one that is good, before or after it.
#[test]
fn an_ask_with_no_edge_beside_the_second_round_is_refused() {
    let part = Part::touching([Vec3::X, -Vec3::Z]);
    let b = part.body();
    let one = blended(&b, &[round(part.rims(&b)[0].clone(), 1.0)], Proofs::Sample)
        .unwrap()
        .done
        .body;
    let good = round(part.rims(&one)[1].clone(), 1.0);
    let none = round(Vec::new(), 0.6);
    for (ask, asks) in [[none.clone(), good.clone()], [good, none]]
        .iter()
        .enumerate()
    {
        let got = blended(&one, asks, Proofs::Sample);
        assert!(
            matches!(got, Err(InsertError::Plan(PlanError::NoEdges { ask: a })) if a == ask),
            "{ask}: {:?}",
            got.map(|b| b.made.len())
        );
    }
}

/// A second rim in many short arcs is the same body, and each arc is paid for.
#[test]
fn a_second_rim_in_many_arcs_is_rounded_the_same() {
    let part = Part::touching([Vec3::X, -Vec3::Z]);
    let b = part.body();
    let mut one = blended(&b, &[round(part.rims(&b)[0].clone(), 1.0)], Proofs::Sample)
        .unwrap()
        .done
        .body;
    let whole = part.rims(&one)[1].clone();
    let before = blended(&one, &[round(whole, 1.0)], Proofs::Sample).unwrap();
    for _ in 0..5 {
        for e in part.rims(&one)[1].clone() {
            let EdgeShape::Curve { interval, .. } = one.edge(e).unwrap().shape() else {
                panic!("{e:?}")
            };
            let middle = interval.mid();
            one = under(Proofs::Sample, |cx| {
                scx_local::split_edge(&one, e, middle, cx)
            })
            .unwrap()
            .done
            .body;
        }
    }
    let arcs = part.rims(&one)[1].clone();
    assert!(arcs.len() >= 32, "{}", arcs.len());
    let got = blended(&one, &[round(arcs.clone(), 1.0)], Proofs::Sample);
    let spent = got.as_ref().map_or(0, |g| g.done.report.work);
    assert!(spent > before.done.report.work + 3 * arcs.len() as u64);
    holds(got, ROUNDS[0].1, 5, &arcs, Proofs::Sample, "many arcs");
}
