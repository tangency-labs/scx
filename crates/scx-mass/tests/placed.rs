// Written for solidcorex. Apache-2.0.
//! A stored copy's mass from its source's ([`Placement`], [`Mass::placed`], PF7112): within
//! the stated errors of the copy's own integration, declined where the records do not
//! correspond or the bound is no longer of use.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, Draft, EdgeShape, FaceId};
use scx_curve::{Curve, Line};
use scx_mass::{Mass, MassSpec, Placement, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::torus_seat;
use scx_testkit::bodies::{Kind, generate, loose};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const SKEW: Vec3 = Vec3::new(1.0, 2.0, 3.0);

fn accuracy(x: f64) -> RelAccuracy {
    RelAccuracy::new(x).unwrap()
}

fn measured(b: &Brep, about: Option<Point3>) -> Mass {
    let mut spec = MassSpec::new(accuracy(1e-9));
    if let Some(p) = about {
        spec = spec.with_about(p);
    }
    let mut budget = Budget::new(1 << 32);
    mass(b, &spec, &mut Scratch::new(), &mut budget, &Stop::new()).unwrap()
}

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn moved(b: &Brep, a: &Affine) -> Brep {
    let mut d = b.edit();
    d.transform(a, &Document::default()).unwrap();
    finish(d)
}

fn turn(angle: f64, shift: Vec3) -> Affine {
    Affine::translation(shift) * Affine::rotation(ORIGIN, SKEW, angle).unwrap()
}

/// `b` with every face of a curved kind on its exact rational net.
fn on_nets(b: Brep) -> Brep {
    swapped_for_nets(b, curved)
}

fn curved(s: &Surface) -> bool {
    !matches!(s, Surface::Plane(_))
}

fn swapped_for_nets(b: Brep, which: fn(&Surface) -> bool) -> Brep {
    // The box is widened by its roundings, past a cone's apex: a short binary end is taken back.
    let end = |x: f64| {
        let short = (x * 1024.0).round() / 1024.0;
        if (x - short).abs() < 1e-12 { short } else { x }
    };
    let nets: Vec<(FaceId, NurbsSurface<3>)> = b
        .faces()
        .filter(|f| which(f.surface()))
        .map(|f| {
            let wide = f.uv_box().unwrap();
            let uv = Extent2d::from_bounds(
                end(wide.x_min()),
                end(wide.y_min()),
                end(wide.x_max()),
                end(wide.y_max()),
            )
            .unwrap();
            (f.id(), f.surface().to_nurbs(&uv).unwrap())
        })
        .collect();
    assert!(!nets.is_empty());
    let mut d = b.into_draft();
    for (id, net) in nets {
        d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    finish(d)
}

fn body(kind: Kind) -> Brep {
    finish(generate(kind, 0, 1).unwrap().draft)
}

fn sources() -> Vec<(String, Brep)> {
    let mm = Length::from_mm;
    let doc = Document::default();
    let seat = torus_seat(&Frame::WORLD, mm(10.0), [mm(2.0), mm(3.0)], &doc).unwrap();
    let mut all: Vec<(String, Brep)> = Kind::ALL
        .into_iter()
        .map(|k| (format!("{k:?}"), body(k)))
        .collect();
    all.push(("torus seat".into(), seat.body));
    for k in [Kind::Cylinder, Kind::Cone, Kind::Torus] {
        all.push((
            format!("{k:?} on nets"),
            on_nets(finish(generate(k, 0, 3).unwrap().draft)),
        ));
    }
    for k in [Kind::Block, Kind::Cylinder] {
        all.push((
            format!("{k:?}, loose"),
            finish(loose(k, 0, 1, 1e-4).unwrap()),
        ));
    }
    for (k, how, which) in [
        (Kind::Cylinder, "wall", curved as fn(&Surface) -> bool),
        (Kind::Block, "whole", |_| true),
    ] {
        let b = finish(loose(k, 0, 1, 1e-4).unwrap());
        all.push((
            format!("{k:?}, loose, {how} on nets"),
            swapped_for_nets(b, which),
        ));
    }
    all
}

/// Each integral of `m`: its name, value and stated error.
fn integrals(m: &Mass) -> [(&'static str, f64, f64); 14] {
    let (f, s, a, e) = (m.first, m.second, m.area_first, &m.error);
    [
        ("volume", m.volume, e.volume),
        ("area", m.area, e.area),
        ("first x", f.x, e.first.x),
        ("first y", f.y, e.first.y),
        ("first z", f.z, e.first.z),
        ("second xx", s.xx, e.second.xx),
        ("second yy", s.yy, e.second.yy),
        ("second zz", s.zz, e.second.zz),
        ("second yz", s.yz, e.second.yz),
        ("second zx", s.zx, e.second.zx),
        ("second xy", s.xy, e.second.xy),
        ("area first x", a.x, e.area_first.x),
        ("area first y", a.y, e.area_first.y),
        ("area first z", a.z, e.area_first.z),
    ]
}

/// Checks the mass read from the source against the copy's own.
fn agrees(what: &str, from: &Mass, copy: &Brep) {
    let direct = measured(copy, Some(from.about));
    for ((name, x, ex), (_, y, ey)) in integrals(from).into_iter().zip(integrals(&direct)) {
        assert!(
            (x - y).abs() <= ex + ey,
            "{what}: {name} {x} +- {ex:e} against {y} +- {ey:e}"
        );
    }
}

/// Every rigid copy reads its source's mass, however it is turned: the transform keeps every size and
/// pcurve to the bit.
#[test]
fn a_copy_s_mass_from_its_source_s_is_its_own() {
    let quarter = std::f64::consts::FRAC_PI_2;
    let moves = [
        ("shift", Affine::translation(Vec3::new(70.0, 50.0, 30.0))),
        (
            "quarter turn",
            Affine::rotation(ORIGIN, Vec3::Z, quarter).unwrap(),
        ),
        ("skew turn", turn(0.7, Vec3::ZERO)),
        (
            "shift far out",
            Affine::translation(Vec3::new(2000.1, -300.3, 7.7)),
        ),
        ("skew turn far out", turn(2.1, Vec3::new(2000.1, 0.0, 0.0))),
    ];
    for (name, b) in sources() {
        let own = measured(&b, None);
        for (how, a) in &moves {
            let what = format!("{name}, {how}");
            let copy = moved(&b, a);
            let m = Placement::between(&b, &copy, a)
                .and_then(|at| own.placed(&at, accuracy(1e-9)))
                .unwrap_or_else(|| panic!("{what}: declined"));
            assert_eq!(m.volume.to_bits(), own.volume.to_bits());
            assert_eq!(m.area.to_bits(), own.area.to_bits());
            assert_eq!(m.area_edges.to_bits(), own.area_edges.to_bits());
            agrees(&what, &m, &copy);
        }
    }
}

/// A turn is no scaling, however its sines round: every size and every uv stays the source's to
/// the bit, so every turned copy corresponds, and none is measured for a radius a rounding off.
#[test]
fn every_turn_keeps_the_sizes() {
    for b in &[Kind::Cylinder, Kind::Cone, Kind::Sphere, Kind::Torus].map(body) {
        for i in 0..100 {
            let t = f64::from(i);
            let axis = Vec3::new(
                fmath::sin(1.7 * t),
                fmath::cos(2.3 * t),
                fmath::sin(0.9 * t) + 0.2,
            );
            let a = Affine::rotation(ORIGIN, axis, 0.063 * t + 0.1).unwrap();
            assert!(
                Placement::between(b, &moved(b, &a), &a).is_some(),
                "turn {i}"
            );
        }
    }
}

/// The pin's coil wire: two pcurves at its start run 1.2e-6 below the first knot of the tube's net,
/// farther than a trim is read past an end, so its copy measures itself.
#[test]
fn a_coil_wire_trimmed_past_its_net_is_declined() {
    let text = include_str!("data/pf1779/coil-wire-control.txt");
    let b = scx_record::read_text(text, &Document::default(), scx_record::Limits::DEFAULT).unwrap();
    let a = Affine::translation(Vec3::new(70.0, 50.0, 30.0));
    assert!(Placement::between(&b, &moved(&b, &a), &a).is_none());
}

/// The map to the bit: nothing is off, so nothing past the rounding of the reading is added.
#[test]
fn an_exact_copy_adds_nothing() {
    let b = body(Kind::Torus);
    let at = Placement::between(&b, &b, &Affine::IDENTITY).unwrap();
    assert!(at.drift() < 1e-25, "{:e}", at.drift());
    let own = measured(&b, None);
    // The move's arithmetic alone is a few roundings, over a share of 1e-15.
    let from = own.placed(&at, accuracy(1e-13)).unwrap();
    let ideal = own.moved(at.motion()).unwrap();
    let (v, a) = (from.error.volume, from.error.area);
    assert!((v - ideal.error.volume).abs() < 1e-25 + f64::EPSILON * v);
    assert!((a - ideal.error.area).abs() < 1e-25 + f64::EPSILON * a);
}

/// Copies off their images by far more than a rounding, so that the integration's own error
/// hides nothing: what is seen stays within what is stated, for a plane off along its normal
/// and tilted, and for a rational net with a control point moved.
#[test]
fn the_bounds_hold_a_copy_well_off_its_image() {
    let off = 1e-7;
    let plane = |b: &Brep, tilt: f64| {
        let f = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
            .unwrap();
        let id = f.id();
        let Surface::Plane(p) = f.surface().clone() else {
            panic!("a plane")
        };
        let (z, x) = (p.frame().z().as_vec(), p.frame().x().as_vec());
        let frame = Frame::new(p.frame().origin() + z * off, z + x * tilt, x).unwrap();
        let mut d = b.edit();
        d.face_mut(id).unwrap().surface = Surface::Plane(Plane::new(frame));
        finish(d)
    };
    let net = |b: &Brep| {
        let f = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let id = f.id();
        let Surface::Nurbs(n) = f.surface().clone() else {
            panic!("a net")
        };
        let mut i = 0;
        let points: Net<[f64; 3]> = n.points().map(|&[x, y, z]| {
            i += 1;
            let by = if i % 2 == 0 { off } else { -0.3 * off };
            [x + by, y - by, z + by]
        });
        let made = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            points,
            n.weights().cloned(),
        )
        .unwrap();
        let mut d = b.edit();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(made));
        finish(d)
    };
    let block = body(Kind::Block);
    let ball = on_nets(finish(generate(Kind::Torus, 0, 3).unwrap().draft));
    let cases = [
        ("a plane along its normal", &block, plane(&block, 0.0)),
        ("a plane tilted", &block, plane(&block, off)),
        ("a rational net", &ball, net(&ball)),
    ];
    for (what, source, copy) in &cases {
        let own = measured(source, None);
        let at = Placement::between(source, copy, &Affine::IDENTITY).unwrap();
        assert!(at.drift() >= off, "{what}: {at:?}");
        let from = own.placed(&at, accuracy(1.0)).unwrap();
        agrees(what, &from, copy);
        // Of use: within a few hundred times the size of the difference made.
        let most = 300.0 * off * own.area * (1.0 + own.reach);
        assert!(from.error.volume <= most, "{what}: {:e}", from.error.volume);
        // Over the accuracy asked: measured itself.
        assert!(own.placed(&at, accuracy(1e-9)).is_none(), "{what}");
    }
}

/// A copy whose faces are its source's to the bit and whose edge is not (PF7143): the face the edge
/// moved in ends at it, so the area changes though no patch did. The strips' share alone holds it,
/// on planes and on nets, and with a corner moved too.
#[test]
fn a_strip_s_area_is_in_the_errors() {
    let off = 1e-7;
    // loose enough for strips, and so little that the corners' own stated error hides nothing
    let block = finish(loose(Kind::Block, 0, 1, 1e-6).unwrap());
    let nets = swapped_for_nets(block.clone(), |_| true);
    for (what, source) in [("on planes", &block), ("on nets", &nets)] {
        for corner in [false, true] {
            let e = block.edges().next().unwrap();
            let face = e.uses().next().unwrap().face();
            let Surface::Plane(p) = face.surface() else {
                panic!("a plane")
            };
            let mut d = source.edit();
            let EdgeShape::Curve { curve, interval } = &mut d.edge_mut(e.id()).unwrap().shape
            else {
                panic!("a curve")
            };
            let Curve::Line(l) = &*curve else {
                panic!("a line")
            };
            let (at, along) = (l.origin(), l.direction());
            let length = along.length() * (interval.max() - interval.min());
            let side = p.frame().z().as_vec().cross(along) * (off / along.length());
            *curve = Curve::Line(Line::new(at + side, along).unwrap());
            if corner {
                let v = e.start().id();
                d.vertex_mut(v).unwrap().point += side;
            }
            let copy = finish(d);
            let own = measured(source, None);
            let direct = measured(&copy, Some(own.about));
            let moved = (direct.area - own.area).abs();
            assert!(moved > 0.9 * off * length, "{what}: {moved:e}");
            assert!(moved > 2.0 * (own.error.area + direct.error.area), "{what}");
            let at = Placement::between(source, &copy, &Affine::IDENTITY).unwrap();
            let from = own.placed(&at, accuracy(1.0)).unwrap();
            agrees(what, &from, &copy);
            let most = 300.0 * off * (length + own.reach);
            assert!(from.error.area <= most, "{what}: {:e}", from.error.area);
            assert!(own.placed(&at, accuracy(1e-10)).is_none(), "{what}");
        }
    }
}

/// Inertia is judged by the tensor's own size: a copy whose volume may be read from its source
/// may still have to measure its own moments, and one that may not is said so.
#[test]
fn inertia_has_its_own_share() {
    let b = body(Kind::Cylinder);
    let own = measured(&b, None);
    let a = Affine::translation(Vec3::new(2000.1, -300.3, 7.7));
    let at = Placement::between(&b, &moved(&b, &a), &a).unwrap();
    let ideal = own.moved(at.motion()).unwrap();
    let from = own.placed(&at, accuracy(1.0)).unwrap();
    let i = from.inertia().unwrap();
    let share = 2.0 * (from.error.second.xx - ideal.error.second.xx) / (i.xx + i.yy + i.zz);
    assert!(
        own.placed_for_inertia(&at, accuracy(100.0 * share))
            .is_some()
    );
    assert!(own.placed_for_inertia(&at, accuracy(0.5 * share)).is_none());
}

/// Copies of copies: each certified against the one before, the bounds added.
#[test]
fn a_chain_of_copies_keeps_its_bounds() {
    let source = on_nets(finish(generate(Kind::Torus, 0, 3).unwrap().draft));
    let own = measured(&source, None);
    let mut copy = source.clone();
    let mut whole: Option<Placement> = None;
    for i in 0..12 {
        let far = if i % 2 == 0 { 900.1 } else { -899.7 };
        let a = turn(0.3 + 0.1 * f64::from(i), Vec3::new(far, 3.3, 0.7));
        let next = moved(&copy, &a);
        let step = Placement::between(&copy, &next, &a).unwrap();
        whole = Some(whole.map_or(step, |w| w.then(&step)));
        copy = next;
    }
    let from = own.placed(&whole.unwrap(), accuracy(1e-9)).unwrap();
    agrees("twelve moves", &from, &copy);
}

#[test]
fn a_copy_that_does_not_correspond_is_declined() {
    let a = Affine::translation(Vec3::new(70.0, 0.0, 0.0));
    let b = body(Kind::Block);
    let mirror = Affine::reflection(ORIGIN, Vec3::X).unwrap();
    assert!(Placement::between(&b, &moved(&b, &mirror), &mirror).is_none());
    let grow = Affine::uniform_scaling(ORIGIN, 2.0).unwrap();
    assert!(Placement::between(&b, &moved(&b, &grow), &grow).is_none());
    // Another body.
    let other = body(Kind::Prism);
    assert!(Placement::between(&b, &moved(&other, &a), &a).is_none());
    // The same faces with one use's record gone, and with all: other strips are closed.
    let loose = finish(loose(Kind::Cylinder, 0, 1, 1e-7).unwrap());
    let copy = moved(&loose, &a);
    assert!(Placement::between(&loose, &copy, &a).is_some());
    let faces: Vec<FaceId> = copy.faces().map(|f| f.id()).collect();
    let mut d = copy.into_draft();
    for f in faces {
        for lp in &mut d.face_mut(f).unwrap().loops {
            for u in &mut lp.uses {
                u.bound = None;
            }
        }
    }
    assert!(Placement::between(&loose, &finish(d), &a).is_none());
}

/// The guard of a body with a cavity leaves no more room than the cavity's own volume, and a
/// copy whose shells may stand off by more is measured itself.
#[test]
fn a_cavity_s_reading_is_not_lost_in_the_outer_volume() {
    let b = body(Kind::Cavity);
    let own = measured(&b, None);
    assert!(own.guard > 0.0 && own.guard < own.volume, "{}", own.guard);
    let a = Affine::translation(Vec3::new(2000.1, -300.3, 7.7));
    let at = Placement::between(&b, &moved(&b, &a), &a).unwrap();
    assert!(own.placed(&at, accuracy(1e-9)).is_some());
    let small = Mass {
        guard: 1e-20,
        ..own
    };
    assert!(small.placed(&at, accuracy(1e-9)).is_none());
}

/// t2's body (1222wG): a block all on nets, its copy the exact image under a stretch of
/// `1 + 2^-22` along `x`. The map passes for a move and no record is off, yet the volume is off by
/// that stretch: over 1e-9 the copy measures itself, and at 1e-5 the stated error holds it.
#[test]
fn a_stretch_that_passes_for_a_move_is_in_the_errors() {
    let b = swapped_for_nets(body(Kind::Block), |_| true);
    let k = 1.0 + 1.0 / f64::from(1 << 22);
    let a = Affine::from_axes(Vec3::new(k, 0.0, 0.0), Vec3::Y, Vec3::Z, ORIGIN);
    let mut d = b.edit();
    let ids: Vec<FaceId> = b.faces().map(|f| f.id()).collect();
    for id in ids {
        let f = d.face_mut(id).unwrap();
        let Surface::Nurbs(n) = f.surface.clone() else {
            panic!("a net")
        };
        let made = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            n.points().map(|&[x, y, z]| [x * k, y, z]),
            n.weights().cloned(),
        )
        .unwrap();
        f.surface = Surface::Nurbs(Arc::new(made));
    }
    let copy = finish(d);
    let own = measured(&b, None);
    let at = Placement::between(&b, &copy, &a).unwrap();
    assert!(own.placed(&at, accuracy(1e-9)).is_none());
    assert!(own.placed_for_inertia(&at, accuracy(1e-9)).is_none());
    let from = own.placed(&at, accuracy(1e-5)).unwrap();
    agrees("a stretch", &from, &copy);
    let direct = measured(&copy, None);
    assert!((direct.volume - own.volume).abs() > 2.3e-7 * own.volume);
}
