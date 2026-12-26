// Written for solidcorex. Apache-2.0.
//! A side of a block moved, alone or with its round, keeps the corner its rounds make (rows PF9431
//! and PF9433). One upright edge
//! is rounded, then the two straight top edges beside it and not the arc between them: the two
//! rim rounds stop at the upright one, and nothing rounds the corner.
#![allow(clippy::unwrap_used)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, EdgeId,
    op::{Cx, PlainCx},
};
use scx_local::Motion;
use scx_num::{
    budget::{Budget, Stop},
    fmath,
    frame::Frame,
    math::Affine,
    units::Length,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_surface::{Surface, blend::Section};

const PI: f64 = core::f64::consts::PI;

fn simpson(f: impl Fn(f64) -> f64) -> f64 {
    let n = 4000_u32;
    let h = PI / 2. / f64::from(n);
    let at = |i: u32| {
        let w = match i {
            0 => 1.,
            i if i == n => 1.,
            i if i % 2 == 1 => 4.,
            _ => 2.,
        };
        w * f(h * f64::from(i))
    };
    (0..=n).map(at).sum::<f64>() * h / 3.
}

/// What the corner of a level loses, both sides set in by `s`: the square of side `big - s`
/// outside the upright round's circle, about the square's far corner. No rim follows the arc.
fn corner(big: f64, s: f64) -> f64 {
    let a = big - s;
    if a * a * 2. <= big * big {
        return 0.;
    }
    let x0 = (big * big - a * a).sqrt();
    let under = |x: f64| {
        0.5 * (x * (big * big - x * x).max(0.).sqrt() + big * big * fmath::asin((x / big).min(1.)))
    };
    a * (a - x0) - (under(a) - under(x0))
}

/// The volume of the block `wx` by `wy` by 20: its levels integrated over the height.
fn volume(big: f64, r: f64, wx: f64, wy: f64) -> f64 {
    let level = |s: f64| (wx - s) * (wy - s) - corner(big, s);
    level(0.) * (20. - r) + simpson(|t| level(r - r * fmath::sin(t)) * r * fmath::sin(t))
}

fn edge_at(b: &Brep, middle: P) -> EdgeId {
    b.edges()
        .find(|e| {
            let m = e.start().point() + (e.end().point() - e.start().point()) * 0.5;
            (m - middle).length() < 1e-6
        })
        .unwrap()
        .id()
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64, cx: &mut Cx<'_>) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let made = scx_blend::blend(b, &[ask], cx).unwrap();
    made.done.body.compact().0
}

/// The block, its upright edge rounded `big`, then the straight edges with these middles `r`.
fn block_with(big: f64, r: f64, rims: [P; 2], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
    let b = scx_make::block(&at, [Length::from_mm(20.); 3], cx)
        .unwrap()
        .body;
    let upright = edge_at(&b, P::new(-10., -10., 0.));
    let b = rounded(&b, vec![upright], big, cx);
    let rims = rims.map(|p| edge_at(&b, p)).to_vec();
    rounded(&b, rims, r, cx)
}

fn block(big: f64, r: f64, cx: &mut Cx<'_>) -> Brep {
    let rims = [P::new(big / 2., -10., 10.), P::new(-10., big / 2., 10.)];
    block_with(big, r, rims, cx)
}

fn side(b: &Brep) -> scx_brep::FaceId {
    let low = |f: scx_brep::Face<'_>| f.bounding_box().is_some_and(|x| x.max().y < 0.);
    b.faces()
        .find(|&f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(V::Y) < -0.5)
                && low(f)
        })
        .unwrap()
        .id()
}

fn holds(b: &Brep, want: f64, what: &str, cx: &mut Cx<'_>) {
    let full = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(
        full.is_clean() && full.class == scx_check::Class::Solid,
        "{what}: {full:?}"
    );
    let v = scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() < 1e-5, "{what}: {v}, not {want}");
    assert_eq!(b.faces().count(), 9, "{what}: a face nobody asked for");
}

/// Each size has the rim rounds meet inside the upright one (`r` over `big (1 - 1/sqrt 2)`): there
/// the side moved alone came back with a tenth face, a torus round the corner.
#[test]
fn a_side_moved_alone_adds_no_round_at_the_corner() {
    for (big, r) in [(2., 1.25), (3., 1.25), (3., 2.), (5., 2.)] {
        for d in [-1., 0.3] {
            let mut plain = PlainCx::new();
            let doc = scx_brep::Document::default();
            let cx = &mut plain.cx(&doc);
            let b = block(big, r, cx);
            let what = format!("upright {big}, rim {r}, out {d}");
            holds(&b, volume(big, r, 20., 20.), &what, cx);
            let by = Motion::Translate(V::Y * -d);
            let out = scx_offset::direct::move_faces(&b, &[side(&b)], by, cx).unwrap();
            holds(&out.body, volume(big, r, 20., 20. + d), &what, cx);
        }
    }
}

/// The lid or the side moves with the rim round between them, in either order of the picks. The two
/// rim rounds come off the upright one and go back on it (row PF9433).
#[test]
fn a_rim_round_moves_with_either_support() {
    for (big, r) in [(3., 1.25), (3., 2.), (5., 2.)] {
        for (lid, d) in [(true, -1.), (true, 0.3), (false, -1.), (false, 0.3)] {
            let mut plain = PlainCx::new();
            let doc = scx_brep::Document::default();
            let cx = &mut plain.cx(&doc);
            let b = block(big, r, cx);
            let round = b.faces().find(|f| {
                matches!(f.surface(), Surface::Cylinder(c)
                    if c.frame().z().as_vec().cross(V::X).length() < 1e-9)
            });
            let top = b.faces().find(|f| {
                let ends = |u: scx_brep::Use<'_>| u.edge().start().point().z;
                f.uses().all(|u| (ends(u) - 10.).abs() < 1e-9)
            });
            let (plane, by) = if lid {
                (top.unwrap().id(), V::Z * d)
            } else {
                (side(&b), V::Y * -d)
            };
            let to = Affine::translation(by);
            let moved = |id| {
                (
                    id,
                    b.face(id).unwrap().surface().transformed(&to).unwrap().0,
                )
            };
            let mut with = [plane, round.unwrap().id()].map(moved);
            let want = if lid {
                // the block is taller under the same rounds
                let level = 400. - corner(big, 0.);
                volume(big, r, 20., 20.) + d * level
            } else {
                volume(big, r, 20., 20. + d)
            };
            for _ in 0..2 {
                let what = format!("upright {big}, rim {r}, lid {lid}, by {d}");
                let out = scx_offset::direct::replace_faces(&b, &with, cx).unwrap();
                holds(&out.body, want, &what, cx);
                // the same edit, asked as a motion and as a drag
                let (picks, motion) = (with.each_ref().map(|w| w.0), Motion::Translate(by));
                let out = scx_offset::direct::move_faces(&b, &picks, motion, cx).unwrap();
                holds(&out.body, want, &what, cx);
                let drag = scx_offset::direct::prepare(&b, &picks, cx).unwrap();
                holds(&drag.apply(motion, cx).unwrap().body, want, &what, cx);
                with.reverse();
            }
        }
    }
}

/// The control: the third round is at the upright one's OTHER end, on the far side's lower edge.
/// The edge beside the top rim is sharp, so rim and upright round are mitred there and nothing
/// stops at anything. Each end's levels are set in from one side alone.
#[test]
fn a_third_round_at_the_other_end_is_no_part_of_the_corner() {
    // What a level set in by `s` from one side loses at the corner, beyond the strip itself.
    let clipped = |big: f64, s: f64| {
        let a = (big - s).max(0.);
        let under = 0.5 * (a * (big * big - a * a).sqrt() + big * big * fmath::asin(a / big));
        big * a - under
    };
    let volume = |big: f64, r: f64, wy: f64| {
        let end = |along: f64, across: f64| {
            let level = |s: f64| along * (across - s) - clipped(big, s);
            simpson(|t| level(r - r * fmath::sin(t)) * r * fmath::sin(t))
        };
        (20. * wy - clipped(big, 0.)) * (20. - 2. * r) + end(20., wy) + end(wy, 20.)
    };
    for (big, r) in [(2., 1.25), (3., 1.25), (3., 2.), (5., 2.)] {
        for d in [-1., 0.3] {
            let mut plain = PlainCx::new();
            let doc = scx_brep::Document::default();
            let cx = &mut plain.cx(&doc);
            let rims = [P::new(big / 2., -10., 10.), P::new(-10., big / 2., -10.)];
            let b = block_with(big, r, rims, cx);
            let what = format!("other end: upright {big}, rim {r}, out {d}");
            holds(&b, volume(big, r, 20.), &what, cx);
            let by = Motion::Translate(V::Y * -d);
            let out = scx_offset::direct::move_faces(&b, &[side(&b)], by, cx).unwrap();
            holds(&out.body, volume(big, r, 20. + d), &what, cx);
        }
    }
}
