// Written for solidcorex. Apache-2.0.
//! PF7300: a long wall leaning a hair over a block's top touches it, to the resolution, over a
//! part of its length only. The Boolean builds the two as standing apart, which is right to the
//! resolution, and says the contact it did not join.
//!
//! Truth in closed form: the block's top is `y = 0` and the wall's lowest ruling stands
//! `gap + tilt z` over it, so the two are within the resolution `R` where `gap + tilt z <= R`, and
//! nowhere else. A valley `y = x^2` over `|x| <= 1`, closed by the line over it, has the area
//! 4/3, a rod of radius 2 the area `4 pi`; the block apart, a union's volume is the sum.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, NoTrace, Report, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, Face, UseGeom};
use scx_curve::{Curve2, Line2};
use scx_make::{Span, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder};

const LONG: f64 = 1000.0;
/// The resolution.
const R: f64 = 1e-5;
/// `2^30`.
const FAR: f64 = 1_073_741_824.0;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The frame at the wall's low end, its axis leaning by `tilt` in `y`.
fn leaning(y: f64, tilt: f64) -> Frame {
    let axis = Vec3::new(0.0, tilt, 1.0);
    Frame::new(Point3::new(0.0, y, 0.0), axis, Vec3::X).unwrap()
}

/// The solid over the valley `y = x^2 + gap`, its wall a net.
fn valley(gap: f64, tilt: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y + gap);
    // the parabola through (-1, 1), (0, 0) and (1, 1) as a cubic
    let wall = Segment::Cubic {
        start: p(-1.0, 1.0),
        c1: p(-1.0 / 3.0, -1.0 / 3.0),
        c2: p(1.0 / 3.0, -1.0 / 3.0),
        end: p(1.0, 1.0),
    };
    let lid = Segment::line(p(1.0, 1.0), p(-1.0, 1.0));
    let region = Region::new(vec![wall, lid], vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(LONG));
    let made = under(Proofs::Prove, |cx| {
        extrude(&region, &leaning(0.0, tilt), span, cx)
    });
    made.unwrap().body
}

/// The rod of radius 2.
fn rod(gap: f64, tilt: f64) -> Brep {
    let (r, h) = (Length::from_mm(2.0), Length::from_mm(LONG));
    cylinder(&leaning(gap + 2.0, tilt), r, h, &Document::default())
        .unwrap()
        .body
}

/// The block under `y = 0`, 6 wide and 1 deep, from `z0` to `z1`.
fn base([z0, z1]: [f64; 2]) -> Brep {
    let at = Frame::new(Point3::new(-3.0, -1.0, z0), Vec3::Z, Vec3::X).unwrap();
    let size = [6.0, 1.0, z1 - z0].map(Length::from_mm);
    block(&at, size, &Document::default()).unwrap().body
}

fn volume(b: &Brep) -> f64 {
    let (acc, stop) = (RelAccuracy::new(1e-12).unwrap(), Stop::new());
    let v = scx_mass::volume(b, acc, &mut Scratch::new(), &mut Budget::unlimited(), &stop);
    v.unwrap().value
}

/// Every union and difference of the block `z` and the wall, in both orders and modes, each body on
/// its own surfaces and on nets: the volumes are those of solids apart, and the contact is said
/// once where `near` (the `z` between which it is) says there is one, else not at all.
fn said(gap: f64, tilt: f64, z: [f64; 2], near: Option<[f64; 2]>) {
    let blocks = 6.0 * (z[1] - z[0]);
    let twin = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
    for (kind, wall, walls) in [
        ("valley", valley(gap, tilt), LONG * 4.0 / 3.0),
        ("rod", rod(gap, tilt), LONG * 4.0 * PI),
    ] {
        let own = [base(z), wall];
        let nets = own.each_ref().map(twin);
        for (on, [b, w]) in [("own", &own), ("nets", &nets)] {
            for (name, x, y, op, want) in [
                ("block + wall", b, w, BooleanOp::Union, blocks + walls),
                ("wall + block", w, b, BooleanOp::Union, blocks + walls),
                ("block - wall", b, w, BooleanOp::Subtract, blocks),
                ("wall - block", w, b, BooleanOp::Subtract, walls),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{kind} on {on}, {name}, {proofs:?}, gap {gap} tilt {tilt}");
                    let done = under(proofs, |cx| boolean(x, y, op, cx))
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let v = volume(&done.body);
                    assert!((v - want).abs() < 1e-9 * want, "{what}: {v}, not {want}");
                    let mut told = 0;
                    for w in &done.report.warnings {
                        let WarningKind::TouchNotJoined {
                            at,
                            gap: off,
                            bound,
                            within,
                            proved,
                        } = w.kind
                        else {
                            continue;
                        };
                        told += 1;
                        let at = at.map(|x| x.mm());
                        let [z0, z1] = near.unwrap_or_else(|| panic!("{what}: said at {at:?}"));
                        assert!(proved, "{what}: {w:?}");
                        assert!(z0 <= at[2] && at[2] <= z1, "{what}: {at:?}");
                        // the place is on the wall, its height over the top the distance said
                        let (off, bound) = (off.mm(), bound.unwrap().mm());
                        // the resolution: neither face records more
                        assert!((within.mm() - R).abs() < 1e-9, "{what}: {within:?}");
                        assert!(
                            (off - at[1].abs()).abs() <= bound,
                            "{what}: {off} at {at:?}"
                        );
                        assert!(off + bound <= R && bound < 1e-8, "{what}: {off} +- {bound}");
                        let low = gap + tilt * at[2];
                        assert!(at[1] >= low - 1e-9, "{what}: {at:?} under {low}");
                        assert!(
                            matches!(w.entity, Entity::Face(f) if done.body.face(f).is_some()),
                            "{what}: {w:?}"
                        );
                    }
                    assert_eq!(told, usize::from(near.is_some()), "{what}");
                }
            }
        }
    }
}

const WHOLE: [f64; 2] = [-1.0, LONG + 1.0];

/// Low at its near end, from touching to nearly the resolution off, and low at its far end.
#[test]
fn a_wall_leaning_off_a_block_says_the_touch_it_does_not_join() {
    said(0.0, 3e-8, WHOLE, Some([0.0, R / 3e-8]));
    said(5e-6, 3e-8, WHOLE, Some([0.0, 5e-6 / 3e-8]));
    said(9e-6, 1e-8, WHOLE, Some([0.0, 1e-6 / 1e-8]));
    said(3e-5, -3e-8, WHOLE, Some([2e-5 / 3e-8, LONG]));
}

/// Only where both faces are: a block from 300 on holds the contact's last 33, and one from 400
/// on none of it.
#[test]
fn the_touch_is_said_only_where_both_faces_are() {
    said(0.0, 3e-8, [300.0, LONG + 1.0], Some([300.0, R / 3e-8]));
    said(0.0, 3e-8, [400.0, LONG + 1.0], None);
}

/// Nothing is said of a wall more than the resolution off the block all along.
#[test]
fn a_wall_clear_of_the_block_says_nothing() {
    said(1.2e-5, 3e-8, WHOLE, None);
    said(1e-3, 0.0, WHOLE, None);
}

/// A wall within the resolution all along is joined, as before, so nothing is said of it.
#[test]
fn a_wall_touching_all_along_is_joined_and_says_nothing() {
    for wall in [valley(5e-6, 0.0), rod(5e-6, 0.0)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = base(WHOLE);
            let done = under(proofs, |cx| boolean(&b, &wall, BooleanOp::Union, cx)).unwrap();
            let four = |e: scx_brep::Edge<'_>| e.uses().count() == 4;
            assert_eq!(done.body.edges().filter(|&e| four(e)).count(), 1);
            let told = |k: &WarningKind| matches!(k, WarningKind::TouchNotJoined { .. });
            assert!(!done.report.warnings.iter().any(|w| told(&w.kind)));
        }
    }
}

/// The one touch `done` says: its height over the top `y = 0`, the gap, its bound, the distance
/// held to and whether it is proved.
fn the_touch<C: core::fmt::Debug>(done: &Report<C>) -> (f64, f64, Option<f64>, f64, bool) {
    let said: Vec<_> = (done.warnings.iter())
        .filter_map(|w| match w.kind {
            WarningKind::TouchNotJoined {
                at,
                gap,
                bound,
                within,
                proved,
            } => Some((at[1].mm(), gap.mm(), bound.map(Mm::mm), within.mm(), proved)),
            _ => None,
        })
        .collect();
    assert_eq!(said.len(), 1, "{:?}", done.warnings);
    said[0]
}

/// The block `|x| <= 3` under `y = 0`, turned about the z axis so that `up` is its top's normal, the
/// top's plane stored with its origin [`FAR`] back along its own x.
fn base_from_afar(up: Vec3) -> Brep {
    // x of the sketch is the block's x, its y is -z
    let x = Vec3::new(up.y, -up.x, 0.0);
    let at = Frame::new(Point3::ORIGIN, up, x).unwrap();
    let c =
        [(-3.0, -501.0), (3.0, -501.0), (3.0, 1.0), (-3.0, 1.0)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(Length::from_mm(-1.0), Length::from_mm(0.0));
    let near = under(Proofs::Prove, |cx| extrude(&region, &at, span, cx))
        .unwrap()
        .body;

    let on_top = |f: &Face<'_>| {
        let p = f.surface().point(f.uv_box().unwrap().mid());
        p.to_vec().dot(up).abs() < 1e-9
    };
    let top = near.faces().find(on_top).unwrap().id();
    let mut d = near.edit();
    let face = d.face_mut(top).unwrap();
    let Surface::Plane(plane) = &face.surface else {
        panic!("a cap is a plane")
    };
    let f = *plane.frame();
    let far = Frame::from_axes(f.origin() - *f.x() * FAR, *f.x(), *f.z()).unwrap();
    face.surface = Surface::Plane(Plane::new(far));
    face.made_over = None;
    for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
        let UseGeom::Pcurve {
            curve: Curve2::Line(l),
            ..
        } = &mut u.geom
        else {
            panic!("a straight side's image is a line")
        };
        let o = l.origin();
        *l = Line2::new(Point2::new(o.x + FAR, o.y), l.direction()).unwrap();
    }
    d.finish(&Document::default()).unwrap().0
}

/// A plane whose origin is `2^30` away along itself, and a lowest ruling at `x = 2^-23`, which the
/// plane's own `u` cannot hold: the point its foot gives is `2^-23` beside the nearest one and its
/// distance 1.4e-9 too long at a gap of 5e-6. The gap said is the height, within its bound.
#[test]
fn the_gap_over_a_plane_with_a_far_origin_is_the_height() {
    let axis = Vec3::new(0.0, 3e-8, 1.0);
    let beside = Frame::new(Point3::new(1.0 / 8_388_608.0, 2.0, 0.0), axis, Vec3::X).unwrap();
    let [r, h] = [2.0, LONG].map(Length::from_mm);
    let rod = cylinder(&beside, r, h, &Document::default()).unwrap().body;
    let b = base_from_afar(Vec3::Y);
    let volumes = 6.0 * 502.0 + LONG * 4.0 * PI;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let done = under(proofs, |cx| boolean(&b, &rod, BooleanOp::Union, cx)).unwrap();
        assert!((volume(&done.body) - volumes).abs() < 1e-9 * volumes);
        let (y, gap, bound, _, proved) = the_touch(&done.report);
        let bound = bound.unwrap();
        assert!(proved && bound < 1e-11, "{gap} +- {bound}");
        assert!((gap - y).abs() <= bound, "{gap} +- {bound}, not {y}");
    }
}

/// The same plane turned, so that its height itself rounds by up to about 1e-7 so far from its
/// origin, and a rod whose nearest place is 1e-7 short of the resolution off it: neither a touch
/// nor clearance is proved, and the warning says so. Its bound still holds.
#[test]
fn a_touch_nearer_the_resolution_than_its_bound_is_not_proved() {
    let up = Vec3::new(-0.6, 0.8, 0.0);
    let gap = R - 1e-7;
    let at = Point3::ORIGIN + up * (2.0 + gap);
    let leaning = Frame::new(at, Vec3::Z + up * 3e-8, Vec3::X).unwrap();
    let [r, h] = [2.0, LONG].map(Length::from_mm);
    let rod = cylinder(&leaning, r, h, &Document::default()).unwrap().body;
    let b = base_from_afar(up);
    let volumes = 6.0 * 502.0 + LONG * 4.0 * PI;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let done = under(proofs, |cx| boolean(&b, &rod, BooleanOp::Union, cx)).unwrap();
        assert!((volume(&done.body) - volumes).abs() < 1e-9 * volumes);
        let (_, said, bound, within, proved) = the_touch(&done.report);
        let bound = bound.unwrap();
        assert!(!proved, "{said} +- {bound}");
        assert!(
            said - bound <= within && within < said + bound,
            "{said} +- {bound}"
        );
        // from `gap` at the rod's end to the resolution, on the plane as it is stored
        assert!(
            (said - R).abs() < 1e-7 + bound && bound < 1e-6,
            "{said} +- {bound}"
        );
    }
}

/// A top recorded as good to 2e-5 only, and a rod 1.5e-5 off it and more: past the resolution and
/// within that record, so the touch is one of the faces' accuracy, and the warning says which
/// distance it was held to.
#[test]
fn a_touch_within_a_faces_larger_accuracy_names_that_accuracy() {
    let own = base(WHOLE);
    let loose = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(2e-5)).unwrap(),
        basis: Basis::Measured,
    });
    let top = own
        .faces()
        .find(|f| f.surface().point(f.uv_box().unwrap().mid()).y == 0.0)
        .unwrap()
        .id();
    let mut d = own.edit();
    for u in d
        .face_mut(top)
        .unwrap()
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
    {
        u.bound = Some(loose.clone());
    }
    let b = d.finish(&Document::default()).unwrap().0;
    let wall = rod(1.5e-5, 3e-8);
    let volumes = 6.0 * (LONG + 2.0) + LONG * 4.0 * PI;
    for (body, touches) in [(&own, false), (&b, true)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = under(proofs, |cx| boolean(body, &wall, BooleanOp::Union, cx)).unwrap();
            assert!((volume(&done.body) - volumes).abs() < 1e-9 * volumes);
            if !touches {
                let told = |k: &WarningKind| matches!(k, WarningKind::TouchNotJoined { .. });
                assert!(!done.report.warnings.iter().any(|w| told(&w.kind)));
                continue;
            }
            let (y, gap, bound, within, proved) = the_touch(&done.report);
            assert!(proved && (within - 2e-5).abs() < 1e-9, "within {within}");
            assert!(gap > R && (gap - y).abs() <= bound.unwrap(), "{gap} at {y}");
        }
    }
}
