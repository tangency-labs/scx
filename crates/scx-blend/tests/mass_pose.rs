// Written for solidcorex. Apache-2.0.
//! A rounded body's volume does not follow its pose (row PF6670): a use standing off its edge
//! inside the zone records it, so the volume closes the faces onto the edge, and what the
//! volume states holds what is left.
//!
//! **The leak.** A volume is a flux about a point. Where two faces' trims miss each other by
//! `g` along an edge of length `L`, up to `g L h` passes between them for a point `h` away, and
//! it changes with the pose. The crossing of two rounds of 1 at the corner of a disc of radius
//! 10 less a flat runs 1.7e-6 off both, inside the zone of 1e-5: unrecorded, it moved the
//! volume by 3.0e-7 mm^3 over the poses here, against 3.4e-9 stated.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeLaw, SetBack, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::SurfaceKind;
use scx_surface::blend::{LawRound, Measure, Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn at(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn block(o: Point3, s: [f64; 3]) -> Brep {
    cx(|c| scx_make::block(&at(o, Z, X), s.map(mm), c))
        .unwrap()
        .body
}

fn cylinder(o: Point3, z: Vec3, x: Vec3, r: f64, h: f64) -> Brep {
    cx(|c| scx_make::cylinder(&at(o, z, x), mm(r), mm(h), c))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    cx(|c| boolean(a, b, o, c)).unwrap().body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=2000 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 2000.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    best.1.unwrap()
}

/// `body` with the edges at the points rounded, each set back `d` at the vertex `v`.
fn round(proofs: Proofs, body: &Brep, edges: &[(Point3, f64)], v: Option<(Point3, f64)>) -> Brep {
    let ids: Vec<EdgeId> = edges.iter().map(|e| edge_at(body, e.0)).collect();
    let asks: Vec<BlendAsk> = ids
        .iter()
        .zip(edges)
        .map(|(&e, x)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(x.1)),
            section: Section::Circle,
        })
        .collect();
    let mut opts = BlendOptions::default();
    if let Some((v, d)) = v {
        let vertex = body
            .vertices()
            .min_by(|a, b| {
                (a.point() - v)
                    .length()
                    .total_cmp(&(b.point() - v).length())
            })
            .unwrap()
            .id();
        opts.setbacks = ids
            .iter()
            .map(|&edge| SetBack {
                edge,
                vertex: Some(vertex),
                distance: mm(d),
            })
            .collect();
    }
    under(proofs, |c| blend_with(body, &asks, &opts, c))
        .unwrap()
        .done
        .body
}

/// The volume and its stated error, about the body's own point or `about`.
fn vol(b: &Brep, about: Option<Point3>) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    let spec = match about {
        Some(o) => spec.with_about(o),
        None => spec,
    };
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.error.volume)
}

fn moved(b: &Brep, a: &Affine) -> Brep {
    let mut d = b.edit();
    d.transform(a, &Document::default()).unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A disc of radius 10, 10 high, less `x > 4`.
fn flat_disc() -> Brep {
    let disc = cylinder(p(0.0, 0.0, 0.0), Z, X, 10.0, 10.0);
    let off = block(p(4.0, -50.0, -50.0), [50.0, 100.0, 100.0]);
    op(&disc, &off, BooleanOp::Subtract)
}

/// [`flat_disc`]'s corner on the top, set back 3 in rounds of 1. The chord's and the arc's
/// rounds cross at its other end.
fn disc_corner(proofs: Proofs) -> Brep {
    let y = 84.0_f64.sqrt();
    let edges = [p(4.0, 0.0, 10.0), p(4.0, y, 5.0), p(-10.0, 0.0, 10.0)].map(|q| (q, 1.0));
    round(proofs, &flat_disc(), &edges, Some((p(4.0, y, 10.0), 3.0)))
}

/// A post of radius 5 with an arm of radius 3 on it.
fn tee() -> Brep {
    let post = cylinder(p(0.0, 0.0, -10.0), Z, X, 5.0, 20.0);
    let arm = cylinder(p(0.0, 0.0, 0.0), X, Z, 3.0, 14.0);
    op(&post, &arm, BooleanOp::Union)
}

/// [`tee`]'s crossing rounded 1, on fitted nets.
fn tee_round(proofs: Proofs) -> Brep {
    round(proofs, &tee(), &[(p(4.0, 3.0, 0.0), 1.0)], None)
}

/// The D prism: [`flat_disc`]'s corner in rounds of three radii, a fitted fill between them.
fn d_prism(proofs: Proofs) -> Brep {
    let y = 84.0_f64.sqrt();
    let edges = [
        (p(4.0, 0.0, 10.0), 2.0),
        (p(4.0, y, 5.0), 2.5),
        (p(-10.0, 0.0, 10.0), 3.0),
    ];
    round(proofs, &flat_disc(), &edges, None)
}

/// A rod of radius 10 along x with a V-groove cut across its top, its walls at 45 degrees and
/// its root 8 up, both rims chamfered `s`: the chamfers meet in a short mitre at each of the
/// groove's two tips.
fn grooved_rod(proofs: Proofs, s: f64) -> Brep {
    let rod = cylinder(p(-40.0, 0.0, 0.0), X, Y, 10.0, 80.0);
    let h = core::f64::consts::FRAC_1_SQRT_2;
    // the square prism standing on its edge, the root
    let frame = at(p(0.0, -15.0, 8.0), Vec3::new(h, 0.0, h), Y);
    let prism = cx(|c| scx_make::block(&frame, [30.0, 40.0, 40.0].map(mm), c))
        .unwrap()
        .body;
    let body = op(&rod, &prism, BooleanOp::Subtract);
    // each rim at the top of the rod, on y = 0
    let ids: Vec<EdgeId> = [1.0, -1.0]
        .iter()
        .map(|&side| edge_at(&body, p(2.0 * side, 0.0, 10.0)))
        .collect();
    assert_ne!(ids[0], ids[1]);
    let ask = BlendAsk {
        edges: ids,
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    };
    under(proofs, |c| {
        blend_with(&body, &[ask], &BlendOptions::default(), c)
    })
    .unwrap()
    .done
    .body
}

/// The largest error stated over 24 poses of `b`, each pose's volume held to the first's within
/// the errors the two state, and so about points 1000 mm off.
fn held(b: &Brep, what: &str) -> f64 {
    let (v, e) = vol(b, None);
    let mut most = e;
    for i in 0..24_u32 {
        let f = f64::from(i);
        let axis = Vec3::new(
            fmath::sin(1.7 * f + 0.3),
            fmath::sin(2.9 * f + 1.1),
            fmath::cos(0.7 * f + 2.0),
        );
        let turn = Affine::rotation(p(0.0, 0.0, 0.0), axis, 0.4 + 0.77 * f).unwrap();
        let shift = Affine::translation(Vec3::new(3.0 * f, 5.0 * f - 20.0, 7.0 - 2.0 * f));
        let (w, d) = vol(&moved(b, &(shift * turn)), None);
        assert!(
            (w - v).abs() <= d + e,
            "{what}, pose {i}: {:e} from the first, stated {d:e} and {e:e}",
            w - v
        );
        most = most.max(d);
    }
    // the volume's flux is along z: a point moved along x or y reads the same sums, so each
    // axis in turn is put on z and the point moved along that
    for (k, axes) in [[X, Y, Z], [Y, Z, X], [Z, X, Y]].into_iter().enumerate() {
        let [x, y, z] = axes;
        let turned = moved(b, &Affine::from_axes(x, y, z, p(0.0, 0.0, 0.0)));
        for h in [-1e3, 1e3] {
            let (w, d) = vol(&turned, Some(p(0.0, 0.0, h)));
            assert!(
                (w - v).abs() <= d + e,
                "{what}, turn {k}, about {h}: {:e} from its own point's, stated {d:e} and {e:e}",
                w - v
            );
        }
    }
    most
}

#[test]
fn a_rounded_body_s_volume_holds_over_its_poses() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (what, b) in [
            ("disc corner", disc_corner(proofs)),
            ("tee round", tee_round(proofs)),
            ("D prism", d_prism(proofs)),
            ("grooved rod", grooved_rod(proofs, 0.3)),
        ] {
            held(&b, &format!("{what}, {proofs:?}"));
        }
    }
}

/// Bodies of exact forms state no more than their integrals' errors: 1e-8 is three times the
/// most over these poses (3.8e-10 and 2.1e-9), and no gap is recorded on them.
#[test]
fn an_exact_body_s_volume_states_no_gap() {
    let y = 84.0_f64.sqrt();
    let exact = 10.0 * (100.0 * (core::f64::consts::PI - fmath::acos(0.4)) + 4.0 * y);
    let b = flat_disc();
    let (v, e) = vol(&b, None);
    assert!((v - exact).abs() <= e, "{v} is not {exact} within {e:e}");
    for (what, b) in [("flat disc", b), ("tee", tee())] {
        let most = held(&b, what);
        assert!(most <= 1e-8, "{what} states {most:e}");
    }
}

/// Each of the tee round's rails, on its own support: the use says itself how far it stands
/// off, no other use or the edge speaking for it, and the figure is an estimate under Sample
/// and a proof under Prove (row PF6788).
#[test]
fn the_tee_round_s_rails_record_their_gaps_on_their_own_supports() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let b = tee_round(proofs);
        // a proved net is the finer: 1e-10 off, where rounding is under 1e-13
        let shows = if matches!(proofs, Proofs::Prove) {
            1e-11
        } else {
            1e-8
        };
        let mut rails = 0;
        for e in b.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let on = |u: &scx_brep::Use<'_>| SurfaceKind::of(u.face().surface());
            if !e.uses().any(|u| on(&u) == SurfaceKind::Procedural) {
                continue;
            }
            for u in e.uses().filter(|u| on(u) == SurfaceKind::Cylinder) {
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    panic!("{proofs:?}: {:?} has no pcurve", e.id());
                };
                let surface = u.face().surface();
                let far = (0..=997_u32)
                    .map(|i| interval.min() + interval.length() * f64::from(i) / 997.0)
                    .map(|t| (surface.point(pc.point(t)) - curve.point(t)).length())
                    .fold(0.0, f64::max);
                let rec = u.bound().unwrap();
                let what = format!("{proofs:?}: {:?} on {:?}", e.id(), u.face().id());
                assert!(
                    far > shows,
                    "{what} stands {far:e} off, which tests nothing"
                );
                assert!(
                    far <= rec.acc.length().mm(),
                    "{what} stands {far:e} off, {rec:?}"
                );
                let certified = matches!(rec.basis, Basis::Certified(_));
                assert_eq!(
                    certified,
                    matches!(proofs, Proofs::Prove),
                    "{what}: {rec:?}"
                );
                rails += 1;
            }
        }
        assert_eq!(rails, 4, "{proofs:?}");
    }
}

/// Every edge of a rounded body that a use stands off by more than rounding has a record, so
/// the volume closes it, and the record is at least what the use stands off by. Under Sample
/// the tee's four rails, their nets' rows 1.2e-7 and 2.0e-7 off the cylinders, recorded the
/// rounding of a closed form (1.1e-15), which every reader but the volume trusts (row PF6788).
#[test]
fn a_rounded_body_s_edges_record_their_gaps() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (what, b) in [
            ("disc corner", disc_corner(proofs)),
            ("tee round", tee_round(proofs)),
            ("D prism", d_prism(proofs)),
            ("grooved rod", grooved_rod(proofs, 0.3)),
        ] {
            for e in b.edges() {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                for u in e.uses() {
                    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                        continue;
                    };
                    let surface = u.face().surface();
                    let far = (0..=997_u32)
                        .map(|i| {
                            interval.min()
                                + (interval.max() - interval.min()) * f64::from(i) / 997.0
                        })
                        .map(|t| (surface.point(pc.point(t)) - curve.point(t)).length())
                        .fold(0.0, f64::max);
                    let rec = e
                        .uses()
                        .filter_map(scx_brep::Use::bound)
                        .chain(e.accuracy())
                        .map(|r| r.acc.length().mm())
                        .reduce(f64::max);
                    let holds = far <= 1e-12 || rec.is_some_and(|r| far <= r);
                    assert!(
                        holds,
                        "{what}, {proofs:?}: {:?} on {:?} stands {far:e} off, {rec:?} recorded",
                        e.id(),
                        u.face().id()
                    );
                }
            }
        }
    }
}

/// A 70 x 70 x 20 block with a 50 x 50 pocket 10 deep, the pocket's four floor edges rounded one
/// after another at a radius that grows from 4 at the corners to 6 half way along.
fn pocket(proofs: Proofs) -> Brep {
    let b = block(p(-35.0, -35.0, 0.0), [70.0, 70.0, 20.0]);
    let b = op(
        &b,
        &block(p(-25.0, -25.0, 10.0), [50.0, 50.0, 20.0]),
        BooleanOp::Subtract,
    );
    [
        p(0.0, 25.0, 10.0),
        p(-25.0, 0.0, 10.0),
        p(0.0, -25.0, 10.0),
        p(25.0, 0.0, 10.0),
    ]
    .iter()
    .fold(b, |b, &q| {
        let e = edge_at(&b, q);
        let from = b.edge(e).unwrap().start().id();
        // Bernstein values: 6 at the middle
        let r = [4.0, 8.0, 4.0].map(mm);
        let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &r, from).unwrap();
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::law(law),
            section: Section::Circle,
        };
        under(proofs, |c| {
            blend_with(&b, &[ask], &BlendOptions::default(), c)
        })
        .unwrap()
        .done
        .body
    })
}

/// An edge's record stays on it when its body is turned or scaled, at any size (row PF8011): the
/// volume closes the faces onto an edge only where a record says there is a gap. A turn makes a
/// certificate on a varying round's face a plain length, and one inside the zone was then
/// dropped: the volume of such a body moved by up to 3.9e-3 mm^3 for a point 1000 mm away, against
/// 8e-7 stated.
#[test]
fn a_turned_or_scaled_body_keeps_its_edges_records() {
    let turn = Affine::rotation(p(3.0, -2.0, 1.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let scale = |k: f64| Affine::uniform_scaling(Point3::ORIGIN, k).unwrap();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut unproved = 0;
        for (what, b) in [("pocket", pocket(proofs)), ("tee round", tee_round(proofs))] {
            for (k, a) in [(1.0, turn), (0.5, scale(0.5)), (0.5, scale(0.5) * turn)] {
                let m = moved(&b, &a);
                for e in b.edges() {
                    let Some(had) = e.accuracy() else { continue };
                    let has = m.edge(e.id()).unwrap().accuracy();
                    let least = had.acc.length().mm() * k * (1.0 - 1e-12);
                    assert!(
                        has.is_some_and(|r| r.acc.length().mm() >= least),
                        "{what}, {proofs:?}, x{k}: {:?} had {had:?}, has {has:?}",
                        e.id()
                    );
                    unproved += usize::from(
                        matches!(had.basis, Basis::Certified(_))
                            && has.is_some_and(|r| matches!(r.basis, Basis::Unproven(_))),
                    );
                }
                held(&m, &format!("{what}, {proofs:?}, x{k}"));
            }
        }
        assert!(
            proofs != Proofs::Prove || unproved > 0,
            "no certificate the turn does not follow: the case is lost"
        );
    }
}
