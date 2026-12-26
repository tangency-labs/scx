// Written for solidcorex. Apache-2.0.
//! Row `PF6026`: a round as wide as the face it rolls off, or wider, on a body all of whose
//! faces are nets (the case lab's `hole_rim_over_round` `rounded_nurbs`, geometry promotion
//! disabled). The round is cut where it meets the body's other faces: its band runs on past
//! the end faces, which are nets too and cut it themselves, as the pin's
//! `bound_open_fillet_ends` cuts its sheet by the end faces' surfaces.
//!
//! The block is 50 x 50 x 10, its top edge along `y` at `x = 0` rounded. The volume taken is
//! 50 times the section's area: for a radius `r >= 10` the corner square's part outside the
//! circle about `(r, 10 - r)`, `int_0^10 r - sqrt(r^2 - (z - 10 + r)^2) dz`. A round wider
//! than the wall is asked to roll past its far edge ([`EdgeOverflow::RollPast`]): by default it
//! keeps that edge on nets too (row `PF7782`, `net_walls_sized`). One as wide is asked by default.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, MadeFace, Size, blend_with};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const LONG: f64 = 50.0;
const HIGH: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, geometry promotion disabled as the case lab runs a twin.
fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::Z, Vec3::X).unwrap()
}

/// The block, with a hole of radius 5 through it at (10, 25) where asked, every face a net.
fn nets(holed: bool) -> Brep {
    nets_at(Vec3::ZERO, holed)
}

/// [`nets`] moved by `by`.
fn nets_at(by: Vec3, holed: bool) -> Brep {
    let doc = Document::default();
    let size = [mm(LONG), mm(LONG), mm(HIGH)];
    let mut body = made::block(&up(Point3::ORIGIN + by), size, &doc)
        .unwrap()
        .body;
    if holed {
        let at = up(Point3::new(10.0, 25.0, -1.0) + by);
        let hole = made::cylinder(&at, mm(5.0), mm(HIGH + 2.0), &doc)
            .unwrap()
            .body;
        body = within(Proofs::Prove, |cx| {
            boolean(&body, &hole, BooleanOp::Subtract, cx)
        })
        .unwrap()
        .body;
    }
    all_nets(&body)
}

fn all_nets(body: &Brep) -> Brep {
    let twin = nurbs_twin(body, &[]).unwrap().body;
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    twin
}

/// The top edge along `y` at `x = 0`, on the block moved by `by`.
fn edge_at(body: &Brep, by: Vec3) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].into_iter().all(|t| {
                    let q = curve.point(t) - by;
                    q.x.abs() < 1e-9 && (q.z - HIGH).abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = *found.as_slice() else {
        panic!("{found:?}");
    };
    e
}

/// Simpson's rule for `f` over `[a, b]`.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let h = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(a + h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// The body rounded `r`, clean under a full check, its faces counted; its volume `want`.
fn rounds_to(body: &Brep, r: f64, faces: usize, want: f64) {
    rounds_at(body, Vec3::ZERO, r, faces, want);
}

/// [`rounds_to`] on a body moved by `by`; each edge of the round stands off each of its faces
/// by no more than its records say, and a rail on a sampled net says what it owes.
fn rounds_at(body: &Brep, by: Vec3, r: f64, faces: usize, want: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let name = format!("r {r} {proofs:?}");
        let ask = BlendAsk {
            edges: vec![edge_at(body, by)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        // the size wanted of a wider round is the one rolled past the wall's far edge
        let mut opts = BlendOptions::default();
        if r > HIGH {
            opts.edge_overflow = EdgeOverflow::RollPast;
        }
        let built = within(proofs, |cx| blend_with(body, &[ask], &opts, cx))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let rounds: Vec<FaceId> = built.made.iter().map(MadeFace::face).collect();
        let got = built.done.body;
        rails_hold(&got, &rounds, by, r, proofs, &name);
        let report = within(proofs, |cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
        assert!(report.is_clean(), "{name}: {report:?}");
        assert_eq!(got.faces().count(), faces, "{name}");
        let v = volume(
            &got,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((v - want).abs() <= 1e-4, "{name}: {v}, want {want}");
    }
}

/// The rail on the top face, `x = r`, of the body returned: read at 200 stations it stands off
/// the top and the round by no more than the use and the edge record, and under Sample its use
/// on the top owes a proof.
fn rails_hold(got: &Brep, rounds: &[FaceId], by: Vec3, r: f64, proofs: Proofs, name: &str) {
    let mut rails = 0;
    for e in got.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let at = |k: u32| interval.min() + interval.length() * f64::from(k) / 200.0;
        let on_rail = [0, 100, 200].into_iter().all(|k| {
            let q = curve.point(at(k)) - by;
            (q.x - r).abs() < 1e-4 && (q.z - HIGH).abs() < 1e-4
        });
        if !on_rail || !e.fins().any(|f| rounds.contains(&f.face)) {
            continue;
        }
        rails += 1;
        for u in e.uses() {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                panic!("{name}: a rail at a point");
            };
            let gap = (0..=200)
                .map(|k| (u.face().surface().point(pc.point(at(k))) - curve.point(at(k))).length())
                .fold(0.0, f64::max);
            let says = u.bound().map_or(0.0, |b| b.acc.length().mm())
                + e.accuracy().map_or(0.0, |b| b.acc.length().mm());
            assert!(gap <= says + 1e-12, "{name}: {gap} off, {says} recorded");
            if !rounds.contains(&u.face().id()) && proofs == Proofs::Sample {
                let owes = [u.bound(), e.accuracy()]
                    .into_iter()
                    .flatten()
                    .any(|b| b.basis.owes().is_some());
                assert!(owes, "{name}: {:?}, the edge {:?}", u.bound(), e.accuracy());
            }
        }
    }
    assert!(rails > 0, "{name}: no rail");
}

/// The section's area taken at radius `r >= 10`, in closed form: the circle's part between the
/// heights `a = r - 10` and `r` off its centre.
fn taken(r: f64) -> f64 {
    let half = |y: f64| 0.5 * (y * (r * r - y * y).sqrt() + r * r * fmath::asin(y / r));
    r * HIGH - (half(r) - half(r - HIGH))
}

/// As wide as the wall: the wall is used up. Wider: the round ends on the bottom face.
#[test]
fn a_round_as_wide_as_its_wall_or_wider_ends_on_net_end_faces() {
    let body = nets(false);
    for r in [10.0, 12.0] {
        rounds_to(&body, r, 6, LONG * (LONG * HIGH - taken(r)));
    }
}

/// The lab's body: the round crosses the hole, whose centre lies under its tangent line. The
/// hole takes the half disc at `x >= 10` to the full height, and at `x < 10` the round's
/// height `sqrt(100 - (10 - x)^2)` over the chord there.
#[test]
fn a_round_as_wide_as_its_wall_crosses_a_net_hole() {
    // t = 5 sin a: the chord's half length is 5 cos a, and so is dt
    let under = simpson(0.0, 0.5 * core::f64::consts::PI, |a| {
        let (t, c) = (5.0 * fmath::sin(a), 5.0 * fmath::cos(a));
        2.0 * c * c * (100.0 - t * t).sqrt()
    });
    let hole = 0.5 * core::f64::consts::PI * 25.0 * HIGH + under;
    let want = LONG * (LONG * HIGH - taken(10.0)) - hole;
    assert!((want - 23_154.281_738_245).abs() < 1e-6, "{want}");
    rounds_to(&nets(true), 10.0, 7, want);
}

/// Moved, the end faces' and walls' nets are continued with other roundings: each rail's record
/// is of the net as written.
#[test]
fn a_round_as_wide_as_its_wall_ends_on_net_end_faces_away_from_the_origin() {
    let by = Vec3::new(1234.567, -987.654, 321.123);
    rounds_at(
        &nets_at(by, false),
        by,
        12.0,
        6,
        LONG * (LONG * HIGH - taken(12.0)),
    );
}

/// An end face bowed out over the end: a cylinder of radius 50 about the line `y = 0, z = 5`
/// along x, 50 at its middle height and 49.75 at the edge's end. Whatever route builds it, the
/// body is the true one: over the height `z` it is `sqrt(2500 - (z - 5)^2)` long and
/// `40 + sqrt(100 - z^2)` wide.
#[test]
fn a_round_as_wide_as_its_wall_ends_on_an_end_face_bowed_out_past_the_end() {
    let doc = Document::default();
    let size = [mm(LONG), mm(LONG), mm(HIGH)];
    let block = made::block(&up(Point3::ORIGIN), size, &doc).unwrap().body;
    let along = Frame::new(Point3::new(-1.0, 0.0, 0.5 * HIGH), Vec3::X, Vec3::Y).unwrap();
    let bow = made::cylinder(&along, mm(LONG), mm(LONG + 2.0), &doc)
        .unwrap()
        .body;
    let body = within(Proofs::Prove, |cx| {
        boolean(&block, &bow, BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let body = all_nets(&body);
    // z = 10 sin a
    let want = simpson(0.0, 0.5 * core::f64::consts::PI, |a| {
        let (z, c) = (HIGH * fmath::sin(a), HIGH * fmath::cos(a));
        (LONG * LONG - (z - 5.0) * (z - 5.0)).sqrt() * (40.0 + c) * c
    });
    assert!((want - 23_887.662_246_912).abs() < 1e-6, "{want}");
    rounds_to(&body, 10.0, 6, want);
}
