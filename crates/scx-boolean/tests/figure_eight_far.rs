// Written for solidcorex. Apache-2.0.
//! Cuts whose section crosses itself at one point answer the same wherever they stand (row
//! PF7496): beside the origin, 1000 mm and 16384 mm out along each axis.
//!
//! On nets the section comes back in one of two forms. Beside the origin four branches meet in
//! a crossing node; 2^14 mm out a net's stored numerators `w P` round by about 1e-12 mm, which
//! can open the touch, and the section is two whole loops that pass it (at 1.8e-6 mm for
//! Viviani's curve, 7.4e-7 mm for the torus's figure eight). Both are the section within its
//! stated bound, so the body may not tell them apart: these are its volume, its faces and what
//! the Full check finds and leaves undecided.
//!
//! Viviani's pair with both bodies on nets 1000 mm out is not held to that: the four branches
//! may end further than the coincidence from one another about the touch, and the pair is then
//! refused by name ([`vivianis_solid_on_two_nets_is_right_or_refused_by_name`], row PF4788).
//!
//! - Viviani: a ball of radius 2 and a post of radius 1 touching its inside at `(2, 0, 0)`; the
//!   common part is `(2 / 3) 2^3 (pi - 4 / 3)` (`nodal_mass.rs`).
//! - The torus of radii 3 and 1 about `z` by the box `y >= 2`, whose side touches its hole at
//!   `(0, 2, 0)`. The part past the side, over the heights `z = sin t`, is
//!   `int_{-pi/2}^{pi/2} (S(3 + cos t) - S(3 - cos t)) cos t dt`, with
//!   `S(p) = p^2 acos(2 / p) - 2 sqrt(p^2 - 4)` a disk's segment past 2: 15.576944636371 by
//!   Simpson's rule on 800 and 1600 steps, of the torus's `6 pi^2`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

const FAR: [f64; 3] = [0.0, 1000.0, 16384.0];

fn frame(o: [f64; 3], x: [f64; 3], far: f64) -> Frame {
    let [ox, oy, oz] = o.map(|c| c + far);
    let [x, y, z] = x;
    Frame::new(
        Point3::new(ox, oy, oz),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x, y, z),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `body` with each curved face on the exact net of its surface.
fn net(body: &Brep) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(|f| {
            let b = f.uv_box().unwrap();
            let snap = |x: f64| {
                if (x - x.round()).abs() < 1e-12 {
                    x.round()
                } else {
                    x
                }
            };
            let (u, v) = (b.x_interval(), b.y_interval());
            let over =
                Extent2d::from_bounds(snap(u.min()), snap(v.min()), snap(u.max()), snap(v.max()))
                    .unwrap();
            let image = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    let (body, ..) = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap();
    body
}

/// The ball and its post, seams away from the touch.
fn viviani(far: f64) -> [Brep; 2] {
    viviani_from([-1.0, 0.0, 0.0], far)
}

/// The ball and its post, the post's seam towards `x` from its axis.
fn viviani_from(x: [f64; 3], far: f64) -> [Brep; 2] {
    let doc = Document::default();
    let ball = made::sphere(&frame([0.0; 3], [0.0, 1.0, 0.0], far), mm(2.0), &doc);
    let post = made::cylinder(&frame([1.0, 0.0, -3.0], x, far), mm(1.0), mm(6.0), &doc);
    [ball.unwrap().body, post.unwrap().body]
}

/// The torus and the box past `y = 2`, the torus's seams away from the touch.
fn torus(far: f64) -> [Brep; 2] {
    let doc = Document::default();
    let ring = made::torus(
        &frame([0.0; 3], [0.0, -1.0, 0.0], far),
        mm(3.0),
        mm(1.0),
        &doc,
    );
    let block = made::block(
        &frame([-6.0, 2.0, -3.0], [1.0, 0.0, 0.0], far),
        [mm(12.0), mm(6.0), mm(6.0)],
        &doc,
    );
    [ring.unwrap().body, block.unwrap().body]
}

/// `a op b` on the surfaces as they are given (no net read as the quadric it may be).
fn cut(pair: &[Brep; 2], op: BooleanOp, proofs: Proofs, label: &str) -> Brep {
    try_cut(pair, op, proofs).unwrap_or_else(|e| panic!("{label}: {e:?}"))
}

/// [`cut`], or why there is none.
fn try_cut([a, b]: &[Brep; 2], op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    Ok(boolean(a, b, op, &mut cx)?.body)
}

/// The volume of `body` and its faces.
fn size(body: &Brep) -> (f64, usize) {
    let volume = scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::new(u64::MAX),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (volume, body.faces().count())
}

/// What the Full check finds of `body`, and what it leaves undecided.
fn findings(body: &Brep, proofs: Proofs) -> [String; 2] {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
    // the name alone: what one carries (its ids, its place) moves with the body
    let names = |all: Vec<String>| {
        let mut names: Vec<&str> = (all.iter())
            .map(|s| s.split(['{', '(']).next().unwrap_or_default().trim())
            .collect();
        names.sort_unstable();
        names.join(", ")
    };
    let open = found.undecided.iter().map(|u| format!("{u:?}")).collect();
    let found = found.list.iter().map(|f| format!("{f:?}")).collect();
    [names(found), names(open)]
}

/// The volume of `a op b`, its faces and what the Full check finds of it ([`cut`]).
fn answer(
    pair: &[Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    label: &str,
) -> (f64, usize, [String; 2]) {
    let body = cut(pair, op, proofs, label);
    let (volume, faces) = size(&body);
    (volume, faces, findings(&body, proofs))
}

/// `pair` cut and intersected at each distance: `common` of `whole` by volume, and the faces
/// and findings it has beside the origin. `open` names what the check leaves undecided there,
/// or is `None` for a cut not asked.
fn the_same_everywhere(
    name: &str,
    pair: impl Fn(f64) -> [Brep; 2],
    [common, whole]: [f64; 2],
    open: impl Fn(BooleanOp, Proofs, f64) -> Option<&'static str>,
) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (op, want) in [
            (BooleanOp::Intersect, common),
            (BooleanOp::Subtract, whole - common),
        ] {
            let mut near = None;
            for far in FAR {
                let Some(open) = open(op, proofs, far) else {
                    continue;
                };
                let label = format!("{name} {op:?} {proofs:?} at {far}");
                let (volume, faces, [found, undecided]) = answer(&pair(far), op, proofs, &label);
                assert!(
                    (volume - want).abs() <= 1e-7 * want,
                    "{label}: {volume} against {want}"
                );
                assert_eq!(undecided, open, "{label}");
                let (f, n) = near.get_or_insert_with(|| (faces, found.clone()));
                assert_eq!((faces, &found), (*f, &*n), "{label}");
            }
        }
    }
}

const TORUS: f64 = 15.576_944_636_371;

#[test]
fn vivianis_solid_is_the_same_far_from_the_origin() {
    let volumes = [16.0 / 3.0 * (PI - 4.0 / 3.0), 32.0 / 3.0 * PI];
    the_same_everywhere("quadrics", viviani, volumes, |_, _, _| Some(""));
}

#[test]
fn a_torus_touched_in_its_hole_is_the_same_far_from_the_origin() {
    the_same_everywhere("torus", torus, [TORUS, 6.0 * PI * PI], |_, _, _| Some(""));
}

#[test]
fn a_torus_net_touched_in_its_hole_is_the_same_far_from_the_origin() {
    let pair = |far| {
        let [a, b] = torus(far);
        [net(&a), b]
    };
    // Not asked at 16384 mm: under Sample the Full check of the common part takes two minutes,
    // against half a second nearer. Under Prove the cut that touches itself had two pairs of
    // faces undecided from 1000 mm out (row PF7509) while the net's section was traced there: off the
    // touch by a rounding, it is the torus's own, which states its distance (row PF7179).
    // At 16384 mm Prove leaves one pair of the cut's faces undecided: a net's numerators have no
    // digits left there to be moved exactly nearer the origin, and the pair is proved where it
    // stands (row PF8343).
    let open = |op, proofs, far: f64| match (op, proofs) {
        (BooleanOp::Intersect, Proofs::Sample) if far > 1000.0 => None,
        (BooleanOp::Subtract, Proofs::Prove) if far > 1000.0 => Some("FacesCross"),
        _ => Some(""),
    };
    the_same_everywhere("torus on a net", pair, [TORUS, 6.0 * PI * PI], open);
    // that pair and no other
    let proofs = Proofs::Prove;
    let body = cut(&pair(16384.0), BooleanOp::Subtract, proofs, "PF8343");
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let left = scx_check::check(&body, &mut cx, scx_check::Scope::Full)
        .unwrap()
        .undecided;
    let left: Vec<String> = left.iter().map(|u| format!("{u:?}")).collect();
    let [one] = left.as_slice() else {
        panic!("{left:?}");
    };
    assert!(
        one.starts_with("FacesCross { a: FaceId(2), b: FaceId(8),"),
        "{one}"
    );
}

/// Viviani with the post on its exact net, whose knot line `u = pi` runs through the touch
/// (row PF7503): the arcs either side of it end at one crossing node, proved there. The common
/// part is the solid itself, clean; what is left of the ball touches itself at that point,
/// which is no manifold vertex. Prove leaves a crossing of the cut's faces undecided there.
/// Every body is measured. Beside the origin, where the node is what builds it, each kind is
/// checked as well.
#[test]
fn vivianis_post_on_a_net_is_cut_through_the_touch_on_its_knot_line() {
    let (common, whole) = (16.0 / 3.0 * (PI - 4.0 / 3.0), 32.0 / 3.0 * PI);
    for far in FAR {
        let [ball, post] = viviani(far);
        let pair = [ball, net(&post)];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (op, want, faces, finds) in [
                (BooleanOp::Intersect, common, 4, ""),
                (BooleanOp::Subtract, whole - common, 3, "VertexNotManifold"),
            ] {
                let label = format!("post on a net {op:?} {proofs:?} at {far}");
                let body = cut(&pair, op, proofs, &label);
                let (volume, n) = size(&body);
                assert!(
                    (volume - want).abs() <= 1e-7 * want,
                    "{label}: {volume} against {want}"
                );
                assert_eq!(n, faces, "{label}");
                let left = op == BooleanOp::Subtract;
                // Prove's check covers what is left of the ball; Sample's of it adds only time.
                if far != 0.0 || (left && proofs == Proofs::Sample) {
                    continue;
                }
                let [found, undecided] = findings(&body, proofs);
                assert_eq!(found, finds, "{label}");
                assert!(
                    undecided.is_empty()
                        || (left && undecided.replace("FacesCross", "").len() <= 2),
                    "{label}: undecided {undecided}"
                );
            }
        }
    }
}

/// The same post turned so that the touch lies inside a piece of its net, 1000 mm out (row
/// PF7503): the field's rounding there leaves the squares about the node within the tolerance
/// and the ring its branches are read on past it, and the node proved in the ring's box takes
/// them.
#[test]
fn vivianis_node_is_read_on_a_ring_wider_than_the_tolerance() {
    let (common, whole) = (16.0 / 3.0 * (PI - 4.0 / 3.0), 32.0 / 3.0 * PI);
    let [ball, post] = viviani_from([0.6, 0.8, 0.0], 1000.0);
    let pair = [ball, net(&post)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (op, want, faces) in [
            (BooleanOp::Intersect, common, 4),
            (BooleanOp::Subtract, whole - common, 3),
        ] {
            let label = format!("{op:?} {proofs:?}");
            let body = cut(&pair, op, proofs, &label);
            let (volume, n) = size(&body);
            assert!(
                (volume - want).abs() <= 1e-7 * want,
                "{label}: {volume} against {want}"
            );
            assert_eq!(n, faces, "{label}");
            if op == BooleanOp::Intersect {
                assert_eq!(findings(&body, proofs), ["", ""], "{label}");
            }
        }
    }
}

/// Viviani's pair with both bodies on nets, 1000 mm out, the post's seam through the ball's poles,
/// off everything, and through the touch: the body at its closed volume, or the pair refused by
/// name, never a section left with a loose end. The ball is centred on the post's wall with its seam
/// tangent to it, so the curves leave its poles along the seam.
#[test]
fn vivianis_solid_on_two_nets_is_right_or_refused_by_name() {
    let doc = Document::default();
    let far = 1000.0;
    let common = 16.0 / 3.0 * (PI - 4.0 / 3.0);
    let mut wrong = Vec::new();
    for x in [[-1.0, 0.0, 0.0], [0.6, 0.8, 0.0], [1.0, 0.0, 0.0]] {
        let ball = made::sphere(&frame([0.0; 3], [0.0, 1.0, 0.0], far), mm(2.0), &doc);
        let post = made::cylinder(&frame([1.0, 0.0, -3.0], x, far), mm(1.0), mm(6.0), &doc);
        let pair = [net(&ball.unwrap().body), net(&post.unwrap().body)];
        for (op, proofs, want) in [
            (BooleanOp::Intersect, Proofs::Prove, common),
            (BooleanOp::Intersect, Proofs::Sample, common),
            (BooleanOp::Subtract, Proofs::Prove, 32.0 * PI / 3.0 - common),
        ] {
            match try_cut(&pair, op, proofs).map(|body| size(&body)) {
                Ok((volume, _)) if (volume - want).abs() <= 1e-8 => {}
                Err(BooleanError::Unsupported(_)) => {}
                other => wrong.push(format!(
                    "post's seam at {x:?}, {op:?} {proofs:?}: {other:?}"
                )),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
