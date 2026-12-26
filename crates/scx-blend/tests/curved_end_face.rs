// Written for solidcorex. Apache-2.0.
//! A round that ends on a curved end face (row `FC10-1`; the pin's `finish_nx1_end`). A slab
//! `0 <= y <= 6` whose right side is the arc of radius `sqrt 18` about `(c, 3)` from `(10, 0)` to
//! `(10, 6)`: bulging out (`c = 7`) or in (`c = 13`). The front top edge `y = 0, z = 4` is rounded
//! `r`, and the round ends on the arc's cylinder.
//!
//! - **Plain:** the slab alone, height 4: the end's other edges bend as the round's.
//! - **Cliff:** a low block `0 <= x <= 15` of height 4 and, right of the arc, a tall part of
//!   height 8: the round ends against the tall part's curved wall.
//! - **Two end faces:** the tall part also stands out in front, its left side the plane `x = 10`
//!   for `-2 <= y <= 0`. The round's end then has two end faces, the cylinder and that plane,
//!   with the edge between them, and both side edges are cliffs. The cylinder holds the plane's
//!   side edge (the line `x = 10, y = 0` lies on it), so the pin closes the round on the cylinder
//!   (`face_holds_edge`), not on a free cap square to the edge: a free cap at `x = 10` left the
//!   sliver between that plane and the bulging cylinder (rel. 5e-5 at `r = 1`).
//!
//! - **Leaning:** as two end faces, but the low block's front leans back, from `y = -1` at its
//!   foot to `y = 0` at the top (row `FC10-2`). Its side edge now runs down the plane `x = 10`,
//!   off the cylinder, and the cylinder's side edge (on the top) is off the plane: neither end
//!   face holds the other side edge. The pin then picks one end face (`edge_leaves_in_face`,
//!   `squarest_end_face`) and closes the round on it: its body fails its own check and takes
//!   off 3.2e-4 too little at `r = 0.5`, 1 and 2 (`docs/12-solidcore-bugs.md`,
//!   `leaning-two-end-face-round-invalid`). The truth is the cut by both end faces, which scx
//!   builds.
//!
//! The truth: each section of the round, at height `y` above the front, takes off
//! `h(y) = r - sqrt(r^2 - (r - y)^2)` from `x = 0` to the wall, so the volume taken off is
//! `int_0^r x_wall(y) h(y) dy`, with `x_wall = c -+ sqrt(18 - (y - 3)^2)`. With
//! `y = r (1 - cos phi)` the integrand is smooth on `[0, pi/2]`: composite Simpson. The pin
//! builds all six bodies at each `r` to this truth within 1e-13.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    under(Proofs::Prove, f)
}

/// [`with_cx`] under `proofs`.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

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

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The arc from `(10, 0)` to `(10, 6)` about `(c, 3)`, bulging out for `c < 10`.
fn wall(c: f64) -> Segment {
    let sense = if c < 10.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(q(c, 3.0), q(10.0, 0.0), q(10.0, 6.0), sense)
}

fn prism(outline: Vec<Segment>, height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(height)), &doc)
        .unwrap()
        .body
}

#[derive(Clone, Copy, Debug)]
enum End {
    Plain,
    Cliff,
    TwoEndFaces,
    Leaning,
}

fn body(c: f64, end: End) -> Brep {
    let slab = || {
        let outline = vec![
            Segment::line(q(0.0, 0.0), q(10.0, 0.0)),
            wall(c),
            Segment::line(q(10.0, 6.0), q(0.0, 6.0)),
            Segment::line(q(0.0, 6.0), q(0.0, 0.0)),
        ];
        prism(outline, 4.0)
    };
    let front = match end {
        End::Plain => return slab(),
        End::Cliff => 0.0,
        End::TwoEndFaces | End::Leaning => -2.0,
    };
    let low = if matches!(end, End::Leaning) {
        // the section in the plane x = 0, (y, z), run 15 along x
        let doc = Document::default();
        let yz = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let outline = vec![
            Segment::line(q(-LEAN * 4.0, 0.0), q(6.0, 0.0)),
            Segment::line(q(6.0, 0.0), q(6.0, 4.0)),
            Segment::line(q(6.0, 4.0), q(0.0, 4.0)),
            Segment::line(q(0.0, 4.0), q(-LEAN * 4.0, 0.0)),
        ];
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        made::extrude(&region, &yz, Span::new(mm(0.0), mm(15.0)), &doc)
            .unwrap()
            .body
    } else {
        prism(
            vec![
                Segment::line(q(0.0, 0.0), q(15.0, 0.0)),
                Segment::line(q(15.0, 0.0), q(15.0, 6.0)),
                Segment::line(q(15.0, 6.0), q(0.0, 6.0)),
                Segment::line(q(0.0, 6.0), q(0.0, 0.0)),
            ],
            4.0,
        )
    };
    let mut tall = vec![
        wall(c),
        Segment::line(q(10.0, 6.0), q(20.0, 6.0)),
        Segment::line(q(20.0, 6.0), q(20.0, front)),
        Segment::line(q(20.0, front), q(10.0, front)),
    ];
    if front < 0.0 {
        tall.push(Segment::line(q(10.0, front), q(10.0, 0.0)));
    }
    let tall = prism(tall, 8.0);
    with_cx(|cx| boolean(&low, &tall, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The front top edge, through `(5, 0, 4)`.
fn front_top(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.x - 5.0).abs() < 1e-9 && m.y.abs() < 1e-9 && (m.z - 4.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .expect("the front top edge")
        .id()
}

/// The volume the round `r` takes off, the wall about `(c, 3)`.
fn taken_off(c: f64, r: f64) -> f64 {
    let x_wall = |y: f64| {
        let s = (18.0 - (y - 3.0) * (y - 3.0)).sqrt();
        if c < 10.0 { c + s } else { c - s }
    };
    let f = |phi: f64| {
        let y = r * (1.0 - fmath::cos(phi));
        x_wall(y) * (r - r * fmath::sin(phi)) * r * fmath::sin(phi)
    };
    let n = 20_000;
    let step = FRAC_PI_2 / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(f64::from(i) * step)
        })
        .sum();
    sum * step / 3.0
}

/// How far the leaning front runs back per unit of height.
const LEAN: f64 = 0.25;

/// The volume the round `r` takes off the leaning body, the wall about `(c, 3)`. The round's
/// axis is at `z = 4 - r`, `y = r (sqrt(1 + k^2) - k)`, `k = LEAN`; at the angle `t` from the
/// top its section `z = 4 - r + r sin t` runs in `y` from the front `-k (4 - z)` to the arc
/// `y_c - r cos t`, and in `x` from 0 to the end faces: `x = 10` in front of `y = 0`, the
/// cylinder behind. The inner integral in `y` is closed; the outer one, over `t`, Simpson.
fn taken_off_leaning(c: f64, r: f64) -> f64 {
    let k = LEAN;
    let disc = |u: f64| {
        // int sqrt(18 - u^2) du
        let w = (18.0 - u * u).max(0.0);
        0.5 * (u * w.sqrt() + 18.0 * fmath::asin((u / 18f64.sqrt()).clamp(-1.0, 1.0)))
    };
    let across = |y0: f64, y1: f64| {
        let mut s = 0.0;
        let mut y0 = y0;
        if y0 < 0.0 {
            s += 10.0 * (y1.min(0.0) - y0);
            y0 = 0.0;
        }
        if y1 > y0 {
            let bulge = if c < 10.0 { 1.0 } else { -1.0 };
            s += c * (y1 - y0) + bulge * (disc(y1 - 3.0) - disc(y0 - 3.0));
        }
        s
    };
    let q1 = (1.0 + k * k).sqrt();
    let (zc, yc) = (4.0 - r, r * (q1 - k));
    let t0 = fmath::asin(k / q1);
    let f = |t: f64| {
        let z = zc + r * fmath::sin(t);
        across(-k * (4.0 - z), yc - r * fmath::cos(t)) * r * fmath::cos(t)
    };
    let n = 200_000;
    let step = (FRAC_PI_2 - t0) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(t0 + f64::from(i) * step)
        })
        .sum();
    sum * step / 3.0
}

/// The round `r` of `body(c, end)`, a solid, against the truth to `rel`.
fn rounds_to_truth(c: f64, end: End, r: f64, rel: f64) {
    let b = body(c, end);
    let asks = [BlendAsk {
        edges: vec![front_top(&b)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let out = with_cx(|cx| blend(&b, &asks, cx)).unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert_eq!(
        report.class,
        Class::Solid,
        "{end:?} c {c} r {r}: {report:?}"
    );
    let off = if matches!(end, End::Leaning) {
        taken_off_leaning(c, r)
    } else {
        taken_off(c, r)
    };
    let want = vol(&b) - off;
    let got = vol(&out);
    assert!(
        (got - want).abs() <= rel * want,
        "{end:?} c {c} r {r}: {got} vs {want}"
    );
}

/// The round `r` of `body(c, end)` whose cut by the end face's cylinder is a traced (fitted)
/// rib (rows `PF1568`, `PF1556`): the rib's edge records its certificate's bound (Certified,
/// or marched owing [`Owed::RibTrace`]) and lies on the round and on the cylinder within it,
/// and the body holds the truth within 1e-12, the pin's bar. Built under `proofs`; under
/// [`Proofs::Sample`] the rib may also be the march's sampled arm's, recorded
/// `Decided { MarchCert }` (row PF3784). Returns the rib's basis, the leading debt of several.
fn rounds_to_truth_on_its_rib(c: f64, end: End, r: f64, proofs: Proofs) -> Basis {
    let b = body(c, end);
    let asks = [BlendAsk {
        edges: vec![front_top(&b)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let out = under(proofs, |cx| blend(&b, &asks, cx)).unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert_eq!(
        report.class,
        Class::Solid,
        "{end:?} c {c} r {r}: {report:?}"
    );
    let wall = 18.0_f64.sqrt();
    let mut ribs = Vec::new();
    for e in out.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let n = 400;
        let at =
            |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n));
        let (mut on_round, mut on_wall) = (0.0_f64, 0.0_f64);
        for i in 0..=n {
            let p = at(i);
            on_round = on_round.max((fmath::hypot(p.y - r, p.z - (4.0 - r)) - r).abs());
            on_wall = on_wall.max((fmath::hypot(p.x - c, p.y - 3.0) - wall).abs());
        }
        if !(on_round < 1e-3 && on_wall < 1e-3) {
            continue;
        }
        let rec = e.accuracy();
        assert!(
            rec.is_some(),
            "{end:?} c {c} r {r}: the fitted rib {:?} claims exact",
            e.id()
        );
        let Some(rec) = rec else { continue };
        // traced and certified, or marched where the certified trace refuses (the END RIB
        // ROUTE ruling, RD63: the pin marches every end rib), sampled owing the march's proof
        assert!(
            matches!(rec.basis, Basis::Certified(cert) if cert.claim == Claim::CurveToIntersection
                || cert.claim == Claim::CurveOnSurfaces)
                || matches!(
                    rec.basis,
                    Basis::Sampled {
                        owed: Owed::RibTrace
                    }
                )
                || (proofs.samples()
                    && rec.basis.lead()
                        == Basis::Decided {
                            owed: Owed::MarchCert
                        }
                    // beside the march, its margin alone (row PF7569)
                    && rec.basis.debts().sampled().all(|o| o == Owed::TraceMargin)
                    && rec.basis.debts().deferred().next().is_none()),
            "{end:?} c {c} r {r}: {rec:?}"
        );
        ribs.push(rec.basis.lead());
        let delta = rec.acc.length().mm();
        assert!(
            on_round <= delta && on_wall <= delta,
            "{end:?} c {c} r {r}: rib off the round {on_round:e}, the wall {on_wall:e}, bound {delta:e}"
        );
    }
    assert_eq!(
        ribs.len(),
        1,
        "{end:?} c {c} r {r}: one rib on the cylinder"
    );
    let want = vol(&b) - taken_off(c, r);
    let got = vol(&out);
    assert!(
        (got - want).abs() <= 1e-12 * want,
        "{end:?} c {c} r {r}: {got} vs {want}"
    );
    ribs.first().copied().expect("the rib")
}

/// At `r = 1` the cut by the cylinder is a fitted rib (traced and certified, or marched),
/// held to the bound it records (row `PF1568`); at every `r` the body holds the truth within
/// 1e-12, the pin's bar (row `PF1556`).
#[test]
fn a_round_on_two_end_faces_closes_on_the_cylinder_that_holds_the_other_side_edge() {
    for c in [7.0, 13.0] {
        for r in [0.5, 1.0, 2.0] {
            if r == 1.0 {
                rounds_to_truth_on_its_rib(c, End::TwoEndFaces, r, Proofs::Prove);
            } else {
                rounds_to_truth(c, End::TwoEndFaces, r, 1e-12);
            }
        }
    }
}

/// As for two end faces: at `r = 1` the rib is fitted and held to the bound it records, and
/// the body holds the truth within 1e-12.
#[test]
fn a_round_against_a_curved_cliff_ends_on_its_cylinder() {
    for c in [7.0, 13.0] {
        for r in [0.5, 1.0, 2.0] {
            if r == 1.0 {
                rounds_to_truth_on_its_rib(c, End::Cliff, r, Proofs::Prove);
            } else {
                rounds_to_truth(c, End::Cliff, r, 1e-12);
            }
        }
    }
}

/// scx's cut by the cylinder is a fitted rib here: it holds the truth to 1e-9 (5.7e-10 at
/// `r = 2`), where the pin's is within 1e-13.
#[test]
fn a_round_ending_on_a_curved_side_ends_on_its_cylinder() {
    for c in [7.0, 13.0] {
        for r in [0.5, 1.0, 2.0] {
            rounds_to_truth(c, End::Plain, r, 1e-9);
        }
    }
}

/// Neither end face holds the other side edge: scx cuts the round by both (row `FC10-2`). The
/// cut by the cylinder is fitted, as for the plain end: within 1e-10 of the body (4e-11 at
/// `r = 2`), where the pin's body fails its check.
#[test]
fn a_round_on_two_end_faces_neither_holding_the_other_side_edge_is_cut_by_both() {
    for c in [7.0, 13.0] {
        for r in [0.5, 1.0, 2.0] {
            rounds_to_truth(c, End::Leaning, r, 1e-10);
        }
    }
}

/// Row PF3784: the decision site `MarchCert` at the round's cut by its end face. Under
/// `Proofs::Sample` the traced rib's spans are taken by the pin's span test, as the pin's
/// marcher takes them (`SurfaceIntersector::trace_curve`, no span proved), and the rib records
/// `Decided { MarchCert }`; it still lies on both surfaces within the bound it records and the
/// body holds the truth within 1e-12. Under Prove and Defer the rib is traced and proved as
/// before (`Certified`).
#[test]
fn a_sampled_rib_cut_is_decided_by_the_march_and_holds_the_truth() {
    for c in [7.0, 13.0] {
        for end in [End::TwoEndFaces, End::Cliff] {
            let decided = Basis::Decided {
                owed: Owed::MarchCert,
            };
            assert_eq!(
                rounds_to_truth_on_its_rib(c, end, 1.0, Proofs::Sample),
                decided,
                "{end:?} c {c}"
            );
            for proofs in [Proofs::Prove, Proofs::Defer] {
                let basis = rounds_to_truth_on_its_rib(c, end, 1.0, proofs);
                assert!(
                    matches!(basis, Basis::Certified(_)),
                    "{end:?} c {c} {proofs:?}: {basis:?}"
                );
            }
        }
    }
}
