// Written for solidcorex. Apache-2.0.
//! A step's wall or floor drafted beside the round or the chamfer of the corner between them,
//! the blend's face on its own surface or on a net of it (rows `PF8493`, `PF8518`).
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{LocalError, LocalRefusal, ReplaceRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{OffsetError, OffsetUnsupported};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface, blend::Section};

/// Under both proof modes, with geometry promotion on and off.
fn in_each(f: impl Fn(&mut Cx<'_>, bool)) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for off in [false, true] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(off);
            let (doc, stop) = (Document::default(), Stop::new());
            let mut scratch = Scratch::new();
            f(
                &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
                off,
            );
        }
    }
}

/// The step in the frame `at`: 20 long in x, its floor z = 8 past y = 8, its wall y = 8 from
/// there to the top z = 20.
struct Step {
    body: Brep,
    blend: FaceId,
    floor: FaceId,
    wall: FaceId,
    at: Frame,
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `(x, y, z)` in `at`.
fn point(at: &Frame, [x, y, z]: [f64; 3]) -> Point3 {
    at.origin() + at.x().as_vec() * x + at.y().as_vec() * y + at.z().as_vec() * z
}

fn plane(b: &Brep, normal: Vec3, at: Point3) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if {
                let n = p.frame().z().as_vec();
                n.dot(normal).abs() > 0.99 && (at - p.frame().origin()).dot(n).abs() < 1e-7
            })
        })
        .unwrap()
        .id()
}

/// The step in `at` with the corner between its floor and wall blended by `size`.
fn step(at: Frame, (size, section): (Size, Section), cx: &mut Cx<'_>) -> Step {
    let cube = scx_make::block(&at, [mm(20.); 3], cx).unwrap().body;
    let corner = Frame::new(point(&at, [-5., 8., 8.]), at.z().as_vec(), at.x().as_vec()).unwrap();
    let tool = scx_make::block(&corner, [mm(35.); 3], cx).unwrap().body;
    let stock = boolean(&cube, &tool, BooleanOp::Subtract, cx).unwrap().body;
    let floor = plane(&stock, at.z().as_vec(), point(&at, [1., 9., 8.]));
    let wall = plane(&stock, at.y().as_vec(), point(&at, [1., 8., 9.]));
    let edge = stock
        .edges()
        .find(|e| [floor, wall].iter().all(|&f| e.fins().any(|n| n.face == f)))
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    let made = scx_blend::blend(&stock, &[ask], cx).unwrap();
    let kept = |f| *made.done.changes.faces.kept(f).first().unwrap();
    Step {
        blend: made.made.first().unwrap().face(),
        floor: kept(floor),
        wall: kept(wall),
        body: made.done.body,
        at,
    }
}

/// `f` on the net of its surface, over its own box widened by `past` of its length each way.
fn on_net(b: &Brep, f: FaceId, past: f64, cx: &Cx<'_>) -> Brep {
    let mut draft = b.edit();
    let face = b.face(f).unwrap();
    let over = face.uv_box().unwrap();
    let (u, v) = (over.x_interval(), over.y_interval());
    let (a, h) = (u.length() * past, v.length() * past);
    let over = Extent2d::from_bounds(u.min() - a, v.min() - h, u.max() + a, v.max() + h).unwrap();
    let net = face.surface().to_nurbs(&over).unwrap();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    draft
        .write_pcurves_fitting(
            f,
            cx.doc,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    draft.finish(cx.doc).unwrap().0
}

/// The wall drafted by `angle` about its line on the top, or the floor about its line on the
/// step's outer side.
fn drafted(
    s: &Step,
    body: &Brep,
    wall: bool,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, OffsetError> {
    let (y, z) = (s.at.y(), s.at.z());
    let (face, at, pull) = if wall {
        (s.wall, point(&s.at, [0., 0., 20.]), z)
    } else {
        (s.floor, point(&s.at, [0., 20., 0.]), y)
    };
    let neutral = Plane::new(Frame::new(at, pull.as_vec(), s.at.x().as_vec()).unwrap());
    scx_offset::draft_faces(
        body,
        &[face],
        &neutral,
        pull,
        scx_local::DraftAngle::FromPull(angle),
        cx,
    )
    .map(|d| d.body)
}

/// The volume of `b`, a valid solid.
fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The volume of the sharp step with the wall or the floor drafted by the angle whose tangent
/// is `t`: 20 long, the drafted side 12 deep.
fn sharp(t: f64) -> f64 {
    5120. + 20. * 72. * t
}

/// What a unit round adds to the drafted step where it follows: `cot(h / 2) - (pi - h) / 2`
/// of section, `h = pi / 2 + angle` the corner's opening.
fn followed(angle: f64) -> f64 {
    let h = PI / 2. + angle;
    sharp(fmath::tan(angle)) + 20. * (1. / fmath::tan(h / 2.) - (PI - h) / 2.)
}

/// The step as it was joined with the wedge the drafted side adds (`angle > 0`): left of the
/// old round is the triangle from the new corner to the round's floor rail and to where the
/// new side meets its circle, less the circle's segment.
fn cut(angle: f64) -> f64 {
    let t = fmath::tan(angle);
    let from = fmath::atan(t) + fmath::acos((1. - 11. * t) / (1. + t * t).sqrt());
    let turn = PI / 2. - from;
    let triangle = (1. - 12. * t) * (1. - fmath::sin(from)) / 2.;
    sharp(t) + 20. * (triangle - (turn - fmath::sin(turn)) / 2.)
}

/// Frames to build in: the world's, and one turned off every axis.
fn frames() -> [Frame; 2] {
    let turned = Frame::new(
        Point3::new(3., -2., 5.),
        Vec3::new(0.3, 0.5, 0.8),
        Vec3::new(0.8, 0.0, -0.3),
    );
    [Frame::WORLD, turned.unwrap()]
}

const ANGLES: [f64; 4] = [0.01, -0.01, 0.05, -0.05];

/// A side drafted away from the round between it and the other one never takes the step with
/// it. On a cylinder the round follows. On a net it follows, or stays and the drafted side
/// cuts it, or the draft is refused naming it. Leaning away from the net by 0.01 it gave
/// 3159.998667 for 5109.992563: the round, smooth with the wall and wholly past the drafted
/// one, was read as cut into it and taken off with the floor and the side beyond.
#[test]
fn a_side_drafted_beside_a_round_keeps_the_rest_of_the_step() {
    in_each(|cx, off| {
        for at in frames() {
            let s = step(at, (Size::Radius(mm(1.)), Section::Circle), cx);
            for past in [None, Some(0.), Some(0.1)] {
                let body =
                    past.map_or_else(|| s.body.clone(), |past| on_net(&s.body, s.blend, past, cx));
                for (wall, angle) in [true, false]
                    .into_iter()
                    .flat_map(|w| ANGLES.map(|a| (w, a)))
                {
                    let said = format!("off {off} net {past:?} wall {wall} {angle}");
                    let near = |v: f64, want: f64| (v - want).abs() < 1e-6;
                    match drafted(&s, &body, wall, angle, cx) {
                        Ok(made) => {
                            let v = volume(&made, cx);
                            assert_eq!(made.faces().len(), 9, "{said}");
                            let follows = near(v, followed(angle));
                            // With promotion off a net is no round.
                            let stays = past.is_some() && angle > 0. && near(v, cut(angle));
                            assert!(
                                stays || (follows && !(off && past.is_some())),
                                "{said}: {v}"
                            );
                        }
                        Err(e) => {
                            assert!(past.is_some() && (angle < 0. || !off), "{said}: {e:?}");
                            let named = match &e {
                                OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                                    ReplaceRefusal::GapDoesNotClose { faces, .. },
                                ))) => faces.contains(&s.blend),
                                OffsetError::Unsupported(OffsetUnsupported::Blend {
                                    face, ..
                                }) => *face == s.blend,
                                _ => false,
                            };
                            assert!(named, "{said}: {e:?}");
                        }
                    }
                }
            }
        }
    });
}

/// A chamfer meets both sides at an angle, on its plane and on a net alike: it stays, and the
/// drafted side runs on to its plane, up or down. The corner it fills is the triangle between
/// the new corner, its floor edge and where the drafted side meets it.
#[test]
fn a_side_drafted_beside_a_chamfer_runs_on_to_it() {
    in_each(|cx, off| {
        for at in frames() {
            let size = Size::Chamfer(Chamfer::Equal(mm(1.)));
            let s = step(at, (size, Section::Chord), cx);
            for past in [None, Some(0.), Some(0.1)] {
                let body =
                    past.map_or_else(|| s.body.clone(), |past| on_net(&s.body, s.blend, past, cx));
                for (wall, angle) in [true, false]
                    .into_iter()
                    .flat_map(|w| ANGLES.map(|a| (w, a)))
                {
                    let t = fmath::tan(angle);
                    let height = (9. - 20. * t) / (1. - t) - 8.;
                    let want = sharp(t) + 20. * (1. - 12. * t) * height / 2.;
                    let v = volume(&drafted(&s, &body, wall, angle, cx).unwrap(), cx);
                    assert!(
                        (v - want).abs() < 1e-6,
                        "off {off} net {past:?} wall {wall} {angle}: {v} for {want}"
                    );
                }
            }
        }
    });
}

/// A round on the wall's top edge bends into the material. The wall leaning in past all of it
/// (by 1.1 at its lower rail) takes it off where a net is no round: the sharp step, drafted, `5120 - 20 (72) (0.1)`.
#[test]
fn a_round_that_bends_into_the_wall_still_comes_off_with_it() {
    in_each(|cx, off| {
        let s = step(Frame::WORLD, (Size::Radius(mm(1.)), Section::Circle), cx);
        let corner = scx_local::delete_faces(&s.body, &[s.blend], cx).unwrap();
        let wall = corner.changes.faces.kept(s.wall)[0];
        let top = plane(&corner.body, Vec3::Z, Point3::new(1., 1., 20.));
        let edge = corner
            .body
            .edges()
            .find(|e| [top, wall].iter().all(|&f| e.fins().any(|n| n.face == f)))
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(1.)),
            section: Section::Circle,
        };
        let made = scx_blend::blend(&corner.body, &[ask], cx).unwrap();
        let round = made.made.first().unwrap().face();
        let wall = made.done.changes.faces.kept(wall)[0];
        let body = on_net(&made.done.body, round, 0., cx);
        let neutral = Plane::new(Frame::new(Point3::new(0., 0., 8.), Vec3::Z, Vec3::X).unwrap());
        let angle = fmath::atan(0.1);
        let pull = Frame::WORLD.z();
        let out = scx_offset::draft_faces(
            &body,
            &[wall],
            &neutral,
            pull,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
        .unwrap();
        let v = volume(&out.body, cx);
        let near = |want: f64| (v - want).abs() < 1e-6;
        // Read as a round, which only promotion may, it follows onto the new edge instead.
        let h = PI / 2. + angle;
        let round = 20. * (1. / fmath::tan(h / 2.) - (PI - h) / 2.);
        assert!(
            near(4976.) || (!off && near(4976. - round)),
            "off {off}: {v}"
        );
    });
}

/// A block 20 long and 10 deep, its side `y = 10` flat to z = 10 and running on smoothly to
/// z = 11 on a cubic `y = 10 + h`, `h` of Bernstein coefficients 0, 0, `rise[0]`, `rise[1]`;
/// cut off flat at z = `top`. Its volume with the side drafted in by `lean` (a slope) about z = 0
/// and nothing of the cubic left.
fn lipped(rise: [f64; 2], top: f64, lean: f64, cx: &mut Cx<'_>) -> (Brep, f64) {
    let p = Point2::new;
    let profile = vec![
        Segment::line(p(0., 0.), p(10., 0.)),
        Segment::line(p(10., 0.), p(10., 10.)),
        Segment::Cubic {
            start: p(10., 10.),
            c1: p(10., 10. + 1. / 3.),
            c2: p(10. + rise[0], 10. + 2. / 3.),
            end: p(10. + rise[1], 11.),
        },
        Segment::line(p(10. + rise[1], 11.), p(0., 11.)),
        Segment::line(p(0., 11.), p(0., 0.)),
    ];
    let region = Region::new(profile, vec![], cx.doc.resolution()).unwrap();
    let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = scx_make::Span::new(mm(0.), mm(20.));
    let mut body = scx_make::extrude(&region, &at, span, cx).unwrap().body;
    if top < 11. {
        let over = Frame::new(Point3::new(-5., -5., top), Vec3::Z, Vec3::X).unwrap();
        let tool = scx_make::block(&over, [mm(30.); 3], cx).unwrap().body;
        body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    (body, 20. * (10. * top - lean * top * top / 2.))
}

/// A lip that swells out of the side by 0.00185 a third of the way up, where no edge and no
/// middle of it shows, stands out: `h = 0.1 t^2 (1 / 2 - t)`. The side drafted in past all of
/// it is refused, never made without it. One that only bends in, and one whose swelling was
/// cut off with the top (`h = 0.1 t^2 (t - 1 / 2)`, cut at t = 0.4), are taken off whole.
#[test]
fn a_smooth_lip_comes_off_only_where_none_of_it_stands_out() {
    in_each(|cx, off| {
        let lean = 0.02;
        let neutral = Plane::new(Frame::WORLD);
        let pull = Frame::WORLD.z();
        let mut draft = |rise, top| {
            let (body, want) = lipped(rise, top, lean, cx);
            let side = plane(&body, Vec3::Y, Point3::new(1., 10., 1.));
            let angle = fmath::atan(lean);
            let made = scx_offset::draft_faces(
                &body,
                &[side],
                &neutral,
                pull,
                scx_local::DraftAngle::FromPull(angle),
                cx,
            );
            (made.map(|m| volume(&m.body, cx)), want)
        };
        let (made, _) = draft([0.05 / 3., -0.05], 11.);
        assert!(
            matches!(made, Err(OffsetError::Local(_))),
            "{off}: {made:?}"
        );
        for (rise, top) in [([-0.05 / 3., -0.05], 11.), ([-0.05 / 3., 0.05], 10.4)] {
            let (made, want) = draft(rise, top);
            let v = made.unwrap();
            assert!((v - want).abs() < 1e-6, "{off} {top}: {v} for {want}");
        }
    });
}

/// `body` of [`lipped`] with its flat lip, z = 10 to 11, on a net that runs to `end` there (1 the
/// lip's end), its uses those of the flat lip, recorded to 0.05 as a read file's may be. The net is flat to 0.969; from
/// there it swells out between the lip's two sides, to `out` at the lip's end, as a square.
fn on_short_net(body: &Brep, end: f64, out: f64, cx: &Cx<'_>) -> Brep {
    let bend = 0.969;
    let net = |end: f64, out: f64| {
        let far = (end - bend) / (1. - bend);
        let last = 2. * out * far * far;
        let up = [
            (0., 0.),
            (0.5 * bend, 0.),
            (0.5 * (bend + end), 0.),
            (end, last),
        ];
        let points = up.iter().flat_map(|&(z, h)| {
            [(0., 0.), (10., h), (20., 0.)].map(|(x, h)| [x, 10. + h, 10. + z])
        });
        let u = KnotVector::new(2, vec![0., 0., 0., bend, end, end, end]).unwrap();
        let v = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(4, 3, points.collect()).unwrap(), None);
        Surface::Nurbs(Arc::new(net.unwrap()))
    };
    let lip = body
        .faces()
        .find(|f| {
            f.uses()
                .all(|u| u.start().point().y > 9.999 && u.start().point().z > 9.999)
        })
        .unwrap()
        .id();
    let mut draft = body.edit();
    draft.face_mut(lip).unwrap().surface = net(1., 0.);
    let mut budget = Budget::unlimited();
    draft
        .write_pcurves_fitting(lip, cx.doc, Proofs::Prove, &mut budget, &Stop::new())
        .unwrap();
    let face = draft.face_mut(lip).unwrap();
    face.surface = net(end, out);
    for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
        u.bound = Some(Arc::new(Recorded {
            acc: Accuracy::new(mm(0.05)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    draft.finish(cx.doc).map_err(|u| u.cause).unwrap().0
}

/// One lip on a net that ends past it, at its end, or 0.03 short of it with a last span 0.001
/// long: the net's own parameters then show under a thousandth of what stands out. The answer is
/// the same on all three: taken off whole where it stands out by less than the zone, 1e-5, or
/// bends in, and never where it stands out by more.
#[test]
fn a_lip_past_the_end_of_its_net_stays_as_on_a_longer_net() {
    in_each(|cx, off| {
        let lean = 0.02;
        let neutral = Plane::new(Frame::WORLD);
        let pull = Frame::WORLD.z();
        let (body, want) = lipped([0., 0.], 11., lean, cx);
        for out in [-1e-3, 0., 2e-6, 5e-5, 1e-3] {
            for end in [1.1, 1., 0.97] {
                let body = on_short_net(&body, end, out, cx);
                let side = plane(&body, Vec3::Y, Point3::new(1., 10., 1.));
                let angle = fmath::atan(lean);
                let made = scx_offset::draft_faces(
                    &body,
                    &[side],
                    &neutral,
                    pull,
                    scx_local::DraftAngle::FromPull(angle),
                    cx,
                )
                .map(|m| volume(&m.body, cx));
                let said = format!("off {off} out {out} end {end}: {made:?} for {want}");
                if out > 1e-5 {
                    assert!(matches!(made, Err(OffsetError::Local(_))), "{said}");
                } else {
                    assert!((made.unwrap() - want).abs() < 1e-6, "{said}");
                }
            }
        }
    });
}
