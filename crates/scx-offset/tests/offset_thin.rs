// Written for solidcorex. Apache-2.0.
//! Thin pins left solid, a disc shelled open at the end its collapsing round meets, and a
//! half ball shelled open at a flat through its poles (research 80 `OF8`, `OF11`; the PR2
//! offset replay's cases, 81 §61). Each result is held to its closed-form volume, the check
//! (`Solid`) and equal record bytes on a second run; a pin on a curved face keeps the
//! wall's refusal. Research 80 `OF13`: a frustum, a boss of planes that is not
//! convex and a tilted pin, each no wider than twice the wall, stay solid; a pin on an open
//! face, and (for now) a cone to its apex, keep the wall's refusal.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}
fn doc() -> Document {
    Document::default()
}
fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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
fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}
fn cyl(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(&at(o), mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}
fn bx(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(&at(o), s.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}
fn cone(o: [f64; 3], radii: [f64; 2], h: f64) -> Brep {
    scx_make::cone(&at(o), radii.map(mm), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}
fn ball(r: f64) -> Brep {
    scx_make::sphere(&at([0.0; 3]), mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}
fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| scx_boolean::boolean(a, b, o, cx))
        .unwrap()
        .body
}
fn plane(b: &Brep, n: [f64; 3], h: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
                (n[0] * z.x + n[1] * z.y + n[2] * z.z).abs() > 1.0 - 1e-9
                    && (n[0] * o.x + n[1] * o.y + n[2] * o.z - h).abs() < 1e-6
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}
fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, open, mm(t), Join::Extend, cx)).map(|d| d.body)
}

/// Holds a shell to its volume (relative `1e-9`), the check and a second run's bytes.
fn held(b: &Brep, open: &[FaceId], t: f64, want: f64) {
    let out = shelled(b, open, t).unwrap();
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let again = shelled(b, open, t).unwrap();
    assert_eq!(
        scx_record::encode(&out).unwrap(),
        scx_record::encode(&again).unwrap()
    );
}

#[test]
fn a_pin_on_a_cylinder_thinner_than_the_wall_stays_solid() {
    // A pin r 0.15 on a cylinder r 1.5 h 4, shelled 0.18 closed: the cavity is the cylinder's
    // (r 1.32, 0.18 in from both ends); the pin keeps its volume.
    let b = op(
        &cyl([0.0; 3], 1.5, 4.0),
        &cyl([0.0, 0.0, 4.0], 0.15, 1.2),
        BooleanOp::Union,
    );
    let want = PI * 2.25 * 4.0 + PI * 0.0225 * 1.2 - PI * 1.32 * 1.32 * 3.64;
    held(&b, &[], -0.18, want);
}

#[test]
fn three_pins_as_thin_as_the_wall_come_off_together_and_stay_solid() {
    // Pins r 0.5 on a 30 x 20 x 10 block, shelled 0.5: each pin's inset is a line.
    let mut b = bx([0.0; 3], [30.0, 20.0, 10.0]);
    for x in [8.0, 15.0, 22.0] {
        b = op(&b, &cyl([x, 10.0, 10.0], 0.5, 2.0), BooleanOp::Union);
    }
    let want = 6000.0 + 3.0 * PI * 0.25 * 2.0 - 29.0 * 19.0 * 9.0;
    held(&b, &[], -0.5, want);
}

#[test]
fn a_thin_pin_on_a_cut_balls_cap_stays_solid() {
    // A ball r 50 cut at z = 30, a pin r 2 h 10 on the cut, shelled 3 closed: the cavity is
    // the ball r 47 cut at z = 27 (Pappus: the segment below a plane).
    let cut = op(
        &ball(50.0),
        &bx([-60.0, -60.0, 30.0], [120.0, 120.0, 40.0]),
        BooleanOp::Subtract,
    );
    let b = op(&cut, &cyl([0.0, 0.0, 30.0], 2.0, 10.0), BooleanOp::Union);
    let below = |r: f64, z: f64| PI * (z + r) * (z + r) * (3.0 * r - (z + r)) / 3.0;
    let want = below(50.0, 30.0) + PI * 4.0 * 10.0 - below(47.0, 27.0);
    held(&b, &[], -3.0, want);
}

#[test]
fn a_pin_on_a_curved_face_keeps_the_walls_refusal() {
    // A pin r 0.15 on a ball r 10, at its pole: the footprint is on the sphere, so the pin is
    // not certified (module docs of `thin`) and the wall's refusal stands.
    let b = op(
        &ball(10.0),
        &cyl([0.0, 0.0, 9.0], 0.15, 3.0),
        BooleanOp::Union,
    );
    let e = shelled(&b, &[], -0.18).unwrap_err();
    assert!(
        matches!(e, OffsetError::WallTooThin { face: Some(_), .. }),
        "{e:?}"
    );
}

/// A disc r 15 and 5 thick (z from -5 to 0), its rim at `edge_z` rounded 1.5.
fn rounded_disc(edge_z: f64) -> Brep {
    let disc = cyl([0.0, 0.0, -5.0], 15.0, 5.0);
    let e = disc
        .edges()
        .find(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                // its middle: the seam starts on the rim too
                let q = curve.point(interval.mid());
                (q.z - edge_z).abs() < 1e-9 && ((q.x * q.x + q.y * q.y).sqrt() - 15.0).abs() < 1e-9
            }
            scx_brep::EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = scx_blend::BlendAsk {
        edges: vec![e],
        size: scx_blend::Size::Radius(mm(1.5)),
        section: scx_surface::blend::Section::Circle,
    };
    with_cx(|cx| scx_blend::blend_with(&disc, &[ask], &scx_blend::BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

#[test]
fn a_disc_shelled_open_at_its_rounded_end_drops_the_round() {
    // A wall past the round's radius turns it inside out: the cavity is the disc's mitred
    // one, r 15 - t from the open face up to t under the top. The round removes a corner of
    // area r^2 (1 - pi/4) whose centroid is (10 - 3 pi)/(3 (4 - pi)) r inside the wall
    // (Pappus). Open at the rounded end (the new case) and at the other (as before).
    let (rd, h, r) = (15.0_f64, 5.0_f64, 1.5_f64);
    let corner =
        r * r * (1.0 - PI / 4.0) * 2.0 * PI * (rd - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)));
    for (edge_z, open_z) in [(-5.0, -5.0), (0.0, 0.0), (-5.0, 0.0)] {
        let b = rounded_disc(edge_z);
        let open = plane(&b, [0.0, 0.0, 1.0], open_z);
        for t in [1.6, 2.0] {
            let want = PI * rd * rd * h - corner - PI * (rd - t) * (rd - t) * (h - t);
            held(&b, &[open], -t, want);
        }
    }
}

#[test]
fn a_half_ball_shells_open_at_a_flat_through_its_poles() {
    // The ball r 10 halved by x = 0 (its poles on the flat's rim) and by z = 0 (one pole
    // inside the face), shelled 1 each way open at the flat: half a spherical shell.
    for (lo, n) in [
        ([0.0, -20.0, -20.0], [1.0, 0.0, 0.0]),
        ([-20.0, -20.0, 0.0], [0.0, 0.0, 1.0]),
    ] {
        let half = op(
            &ball(10.0),
            &bx(lo, [40.0, 40.0, 40.0]),
            BooleanOp::Intersect,
        );
        let flat = plane(&half, n, 0.0);
        for (t, outer, inner) in [(1.0, 11.0_f64, 10.0_f64), (-1.0, 10.0, 9.0)] {
            held(
                &half,
                &[flat],
                t,
                2.0 / 3.0 * PI * (outer * outer * outer - inner * inner * inner),
            );
        }
    }
}

/// The 20 x 20 x 10 block with `feature` on its top, shelled closed by `t`: the cavity is the
/// block's, `t` in from every face, and the feature (of volume `above` over the top) keeps
/// its volume (research 80 `OF13`).
fn feature_held(feature: &Brep, above: f64, t: f64) {
    let b = op(&bx([0.0; 3], [20.0, 20.0, 10.0]), feature, BooleanOp::Union);
    let s = 2.0 * t;
    let want = 4000.0 + above - (20.0 - s) * (20.0 - s) * (10.0 - s);
    held(&b, &[], -t, want);
}

#[test]
fn a_frustum_no_wider_than_twice_the_wall_stays_solid() {
    // Radii 1.2 to 0.6 over 3: 2.4 across at its foot, the wall 1.3.
    let (r0, r1, h) = (1.2_f64, 0.6_f64, 3.0_f64);
    let f = cone([10.0, 10.0, 10.0], [r0, r1], h);
    feature_held(&f, PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1), 1.3);
}

#[test]
fn a_cone_to_its_apex_stays_solid() {
    // The cone r 1 h 3 is certified thin for the wall 1.1; `delete_faces` takes its face off
    // with its apex, a collapsed edge only that face uses (research 80 `PM1-3ac as built`):
    // the block's cavity, the cone's pi r^2 h / 3 kept.
    feature_held(&cone([10.0, 10.0, 10.0], [1.0, 0.0], 3.0), PI, 1.1);
}

#[test]
fn an_l_shaped_boss_stays_solid() {
    // An L of two arms 1 wide, 3 x 3 over all and 2 high: 3 across both ways, the wall 1.6.
    let foot = [
        [8.0, 8.0],
        [11.0, 8.0],
        [11.0, 9.0],
        [9.0, 9.0],
        [9.0, 11.0],
        [8.0, 11.0],
    ];
    let mut corners: Vec<Point3> = foot.iter().map(|p| Point3::new(p[0], p[1], 9.0)).collect();
    corners.extend(foot.iter().map(|p| Point3::new(p[0], p[1], 12.0)));
    let mut rings: Vec<Vec<usize>> = vec![(0..6).rev().collect(), (6..12).collect()];
    for i in 0..6 {
        let j = (i + 1) % 6;
        rings.push(vec![i, j, j + 6, i + 6]);
    }
    let f = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    feature_held(&f, 5.0 * 2.0, 1.6);
}

#[test]
fn a_tilted_pin_stays_solid() {
    // A pin r 1 tilted 30 degrees from upright, its axis through the top at (10, 10, 10) and
    // its top cap square to it: the part above the top is r^2 pi times the axis's length
    // above it (a slanted cut of a cylinder holds what a square one does at its centre).
    let (s, c) = (0.5_f64, 0.75_f64.sqrt());
    let axis = Vec3::new(s, 0.0, c);
    let foot = Point3::new(10.0 - s * 2.0 / c, 10.0, 8.0);
    let frame = Frame::new(foot, axis, Vec3::new(c, 0.0, -s)).unwrap();
    let pin = scx_make::cylinder(&frame, mm(1.0), mm(6.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    feature_held(&pin, PI * (6.0 - 2.0 / c), 1.1);
}

#[test]
fn a_pin_on_an_open_face_keeps_the_walls_refusal() {
    // The face a pin stands on is open: the pin is not a feature of the shell (module docs
    // of `thin`), so the wall's refusal stands.
    let b = op(
        &bx([0.0; 3], [20.0, 20.0, 10.0]),
        &cyl([10.0, 10.0, 10.0], 0.5, 2.0),
        BooleanOp::Union,
    );
    let top = plane(&b, [0.0, 0.0, 1.0], 10.0);
    let e = shelled(&b, &[top], -0.6).unwrap_err();
    assert!(
        matches!(e, OffsetError::WallTooThin { face: Some(_), .. }),
        "{e:?}"
    );
}

// ---------------------------------------------------------------------------------------
// TG3 (PF44, the pin's #23953): a thin NURBS neck, certified through its control net's hull.

/// A neck lofted through circles `(z, r)`, a section of them each, on a cylinder `r 6`, `h 10`.
fn neck_on_cylinder(secs: &[(f64, f64)]) -> Brep {
    use scx_make::loft::{Loft, LoftRules, Section, loft};
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_planar::Segment;
    let secs: Vec<Section> = secs
        .iter()
        .map(|&(z, r)| {
            Section::new(
                at([0.0, 0.0, z]),
                vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
            )
        })
        .collect();
    let neck = with_cx(|cx| loft(&secs, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body;
    op(&cyl([0.0; 3], 6.0, 10.0), &neck, BooleanOp::Union)
}

/// The shell of `b` by the wall `t` with the neck left solid: the body less the cavity of the
/// cylinder alone, `r 6 - t` wide and `10 - 2 t` high (the neck's footprint drops from the cap).
fn neck_held(b: &Brep, t: f64) {
    let cavity = PI * (6.0 - t) * (6.0 - t) * (10.0 - 2.0 * t);
    held(b, &[], -t, vol(b) - cavity);
}

/// A neck whose net is no wider than twice the wall along an axis stays solid at the first cut.
#[test]
fn a_thin_lofted_neck_stays_solid() {
    neck_held(&neck_on_cylinder(&[(10.0, 0.4), (13.0, 0.3)]), 0.5);
}

/// A waisted neck (radii 0.45, 0.3, 0.45, 0.3) bulges its net: the net's width along an axis is
/// 1.6 whole, 1.1 in 2 pieces, 0.93125 in 4 and 0.9297 in 8. The wall 0.6 (width 1.2) is met at 2
/// pieces and the wall 0.5 (width 1.0) only at 4. The wall 0.45 (width 0.9) is not met at 8, so
/// the neck keeps the wall's refusal: the certificate never claims what the net cannot show.
#[test]
fn a_neck_whose_net_bulges_certifies_only_on_a_finer_cut() {
    let b = neck_on_cylinder(&[(10.0, 0.45), (11.0, 0.3), (12.0, 0.45), (13.0, 0.3)]);
    neck_held(&b, 0.6);
    neck_held(&b, 0.5);
    assert!(matches!(
        shelled(&b, &[], -0.45),
        Err(OffsetError::WallTooThin { .. })
    ));
}
