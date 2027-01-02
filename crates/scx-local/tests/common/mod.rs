// Written for solidcorex. Apache-2.0.
//! Bodies and measures the tests share.
#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

pub fn doc() -> Document {
    Document::default()
}

pub fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

pub fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// Runs `f` with a context over the default document.
pub fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

pub fn total_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

pub fn one_area(b: &Brep, f: FaceId) -> f64 {
    face_area(
        b.face(f).unwrap(),
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` and its images in a mirror across its axis's plane and in one square to it (`z`), its ids
/// kept: a mirror turns the sense of every round surface.
pub fn and_mirrored(b: &Brep) -> [Brep; 3] {
    let image = |n: Vec3| {
        let mut draft = b.edit();
        let mirror = scx_num::math::Affine::reflection(Point3::ORIGIN, n).unwrap();
        draft.transform(&mirror, &doc()).unwrap();
        draft.finish(&doc()).unwrap().0
    };
    [b.clone(), image(Vec3::Y), image(Vec3::Z)]
}

/// The check's class of the body, after the check reports no finding it counts as an error.
pub fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The step where two faces carried a seam on by different lengths (D108): one vertex at `near`,
/// where the edge both faces use ends, and one edge of one face alone goes on from it to `far`, along
/// the same tangent, the two used one after the other by that face; the sheet Full clean.
pub fn stepped(b: &Brep, near: [f64; 3], far: [f64; 3]) {
    use scx_nurbs::Approach;
    let at = |p: [f64; 3]| {
        let p = Point3::new(p[0], p[1], p[2]);
        let mut found = b.vertices().filter(|v| v.point().distance(p) < 1e-6);
        let v = found.next().unwrap_or_else(|| panic!("no vertex at {p:?}"));
        assert!(found.next().is_none(), "one vertex at {p:?}");
        v
    };
    let (near, far) = (at(near), at(far));
    let rest = near.edges().find(|e| e.ends().contains(&far.id())).unwrap();
    assert_eq!(rest.fins().len(), 1, "one face's alone");
    let shared: Vec<_> = near.edges().filter(|e| e.fins().len() == 2).collect();
    assert_eq!(shared.len(), 1, "one seam ends at the step");
    assert_eq!(
        near.edges().count(),
        3,
        "the seam, its rest, the short face's edge"
    );
    assert_eq!(far.edges().count(), 2, "the rest and the long face's edge");
    let face = rest.fins().next().unwrap().face;
    let senses: Vec<_> = shared[0].fins().map(|f| f.sense).collect();
    assert_ne!(senses[0], senses[1], "the seam's uses are opposite");
    let beside = b.face(face).unwrap().uses().any(|u| {
        u.record().edge == rest.id()
            && [u.prev(), u.next()]
                .iter()
                .any(|n| n.record().edge == shared[0].id())
    });
    assert!(beside, "the rest follows the seam round its face");
    let leaves = |e: &scx_brep::Edge<'_>| {
        let scx_brep::EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            panic!("a curve");
        };
        let d = if e.ends()[0] == near.id() {
            curve.jet::<1>(interval.min(), Approach::Above).d[0]
        } else {
            curve.jet::<1>(interval.max(), Approach::Below).d[0] * -1.0
        };
        d.normalized().unwrap()
    };
    assert!(
        leaves(&rest).dot(leaves(&shared[0]).as_vec()) < -1.0 + 1e-9,
        "one curve"
    );
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{:?}",
        found.list
    );
}

/// `body` with face `f`'s surface (a plane, cylinder or other kind with a NURBS image) given
/// as that image over exactly the box its edges' ends span, its pcurves fitted.
pub fn with_nurbs_image(body: &Brep, f: FaceId) -> Brep {
    with_nurbs_image_over(body, f, 0.0)
}

/// [`with_nurbs_image`] over that box widened by `pad` in each parameter (a trimmed patch).
pub fn with_nurbs_image_over(body: &Brep, f: FaceId, pad: f64) -> Brep {
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    let face = body.face(f).unwrap();
    let s = face.surface().clone();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let uvs: Vec<_> = face
        .uses()
        .map(|u| {
            s.invert(u.start().point(), None, None, &mut budget, &stop)
                .unwrap()
                .foot()
                .at
        })
        .collect();
    let over = Extent2d::from_intervals(
        Extent1d::hull(uvs.iter().map(|q| q.x)).unwrap(),
        Extent1d::hull(uvs.iter().map(|q| q.y)).unwrap(),
    );
    let over = if pad > 0.0 {
        over.expanded(pad).unwrap()
    } else {
        over
    };
    let n = Surface::Nurbs(std::sync::Arc::new(s.to_nurbs(&over).unwrap()));
    let doc = doc();
    let mut d = body.edit();
    d.face_mut(f).unwrap().surface = n;
    d.write_pcurves_fitting(f, &doc, scx_brep::op::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The edge whose curve passes through `p` within its interval.
pub fn edge_through(b: &Brep, p: [f64; 3]) -> scx_brep::EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .find(|e| {
            let scx_brep::EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                return false;
            };
            let Ok(inv) = curve.invert_within(p, None, &mut Budget::unlimited(), &Stop::new())
            else {
                return false;
            };
            let f = inv.foot();
            if f.distance > 1e-7 {
                return false;
            }
            let mut t = f.at;
            if let Some(per) = curve.domain().period() {
                while t < interval.min() - 1e-9 {
                    t += per;
                }
                while t > interval.max() + 1e-9 {
                    t -= per;
                }
            }
            t >= interval.min() - 1e-9 && t <= interval.max() + 1e-9
        })
        .unwrap_or_else(|| panic!("no edge through {p:?}"))
        .id()
}

/// A plate (radius 8, z -2..0) and a ball (radius 3 about z = 1) joined by a bevel cone from
/// (4, 0) to the ball's equator (3, 1), turned about z (the pin's `beveled_ball_on_plate`,
/// `issue_3218_defeature_limits.rs`, #20656), less a cavity ball of radius `r` about `at`
/// with its poles on `poles` when `cavity` is given; and the bevel's face.
pub fn beveled_ball_on_plate(cavity: Option<([f64; 3], f64, Vec3)>) -> (Brep, FaceId) {
    use scx_brep::op::PlainCx;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let p = Point2::new;
    let region = Region::new(
        vec![
            Segment::line(p(0.0, -2.0), p(8.0, -2.0)),
            Segment::line(p(8.0, -2.0), p(8.0, 0.0)),
            Segment::line(p(8.0, 0.0), p(4.0, 0.0)),
            Segment::line(p(4.0, 0.0), p(3.0, 1.0)),
            Segment::arc(p(0.0, 1.0), p(3.0, 1.0), p(0.0, 4.0), Sense::Forward),
            Segment::line(p(0.0, 4.0), p(0.0, -2.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let scx_make::Wall::Face(cone) = m.faces.walls[0][3] else {
        panic!("{:?}", m.faces.walls[0][3]);
    };
    let Some((at, r, poles)) = cavity else {
        return (m.body, cone);
    };
    let x = if poles.z.abs() > 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), poles, x).unwrap();
    let ball = scx_make::sphere(&frame, mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let body =
        with_cx(|cx| scx_boolean::boolean(&m.body, &ball, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    (body, cone)
}

/// The sheet of the parabola `y = x^2`, `x` in `[0, 1]` along u, extruded along z over
/// `[0, 1]` in v (the pin's `parabola` surface), as one NURBS face, trimmed at `u = u1` (its
/// surface still running to `u = 1`).
pub fn parabola_sheet_to(u1: f64) -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let points = [[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let trim =
        scx_make::Bound::Box(scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, u1, 1.0).unwrap());
    let trim = (u1 < 1.0).then_some(&trim);
    with_cx(|cx| scx_make::nurbs_sheet(n, trim, cx))
        .unwrap()
        .body
}

/// The parabola's arc length from `x = 0` to `x`.
pub fn parabola_arc(x: f64) -> f64 {
    let t = 2.0 * x;
    0.5 * x * (1.0 + t * t).sqrt() + 0.25 * scx_num::fmath::ln(t + (t * t + 1.0).sqrt())
}

/// The one face of procedural surface `s` over its box `bx`.
/// Its edges lie on the surface's NURBS form over the box: the exact one, or an offset's
/// fitted net within its bound.
pub fn procedural_sheet(s: &Surface, bx: scx_num::extent2d::Extent2d) -> Brep {
    let net = s.to_nurbs(&bx).unwrap_or_else(|_| {
        let Surface::Procedural(p) = s else {
            panic!("not procedural");
        };
        p.net_over(&bx)
            .unwrap_or_else(|| panic!("no net over the box"))
            .0
            .as_ref()
            .clone()
    });
    scx_brep::iso_face::iso_sheet(
        s,
        &net,
        scx_brep::iso_face::box_loops(&bx).unwrap(),
        true,
        &mut Budget::unlimited(),
        doc(),
    )
    .unwrap()
    .0
}

/// A procedural surface's box: its definition's range in each bounded direction, `[0, 1/4]`
/// (a quarter turn) in a closed one.
pub fn procedural_box(s: &Surface) -> scx_num::extent2d::Extent2d {
    let Surface::Procedural(p) = s else {
        panic!("not procedural");
    };
    let d = p.domain();
    let pick = |x: scx_num::domain::ParamDomain| match x {
        scx_num::domain::ParamDomain::Bounded(e) => e,
        _ => scx_num::extent1d::Extent1d::new(0.0, 0.25).unwrap(),
    };
    scx_num::extent2d::Extent2d::from_intervals(pick(d.u), pick(d.v))
}

/// The round of radius `r` between `z = 0` and `y = 0` on the straight spine through
/// `(0, r, r)` along x, as a blend surface over spine run `[0, len]` (a quarter cylinder of
/// radius `r`), and its net's box.
pub fn round_blend(r: f64, len: f64) -> (Surface, scx_num::extent2d::Extent2d) {
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_surface::blend::{Blend, NetFit, Section, Side, Size, Support};
    use scx_surface::{BlendSurface, Plane, Procedural};
    use std::sync::Arc;
    let rail = || Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let plane = |z: Vec3, hint: Vec3| {
        Arc::new(Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, z, hint).unwrap(),
        )))
    };
    let b = Blend::new(
        [
            Support::new(
                plane(Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)),
                Side::Front,
                rail(),
            ),
            Support::new(
                plane(Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
                Side::Front,
                rail(),
            ),
        ],
        Curve::Line(Line::new(Point3::new(0.0, r, r), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    let n = b
        .to_nurbs(
            Extent1d::new(0.0, len).unwrap(),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let dom = n.net().domain();
    (
        Surface::Procedural(Arc::new(Procedural::new(BlendSurface::from(n)).unwrap())),
        dom,
    )
}

/// Where `done`'s report says the body touches itself at a point alone
/// ([`Pinched`](scx_brep::op::WarningKind::Pinched)), each on a vertex the body has there.
pub fn pinches<C>(done: &scx_brep::op::Done<C>) -> Vec<[f64; 3]> {
    use scx_brep::Entity;
    use scx_brep::op::{Mm, WarningKind};
    let mut out = Vec::new();
    for w in &done.report.warnings {
        if let WarningKind::Pinched { at } = w.kind {
            let Entity::Vertex(v) = w.entity else {
                panic!("{w:?}")
            };
            let p = done.body.vertex(v).unwrap().point();
            assert_eq!([p.x, p.y, p.z], at.map(Mm::mm));
            out.push([p.x, p.y, p.z]);
        }
    }
    out
}

/// `done` says one touch, at `p`.
pub fn pinched_at<C>(done: &scx_brep::op::Done<C>, p: [f64; 3]) {
    let said = pinches(done);
    assert_eq!(said.len(), 1, "{said:?}, {:?}", done.report.warnings);
    let off = (0..3)
        .map(|i| (said[0][i] - p[i]).abs())
        .fold(0.0, f64::max);
    assert!(off <= 1e-6, "{said:?}");
}

/// How often `done`'s report says a film under the resolution was opened
/// ([`FeatureRemoved`](scx_brep::op::WarningKind::FeatureRemoved)). The face it names is one of
/// the Boolean's own, gone with the film, and not one of the result.
pub fn films_opened<C>(done: &scx_brep::op::Done<C>) -> usize {
    let how = scx_brep::op::Removal::Opened;
    let named = scx_brep::op::WarningKind::FeatureRemoved { how };
    let said = done.report.warnings.iter();
    said.filter(|w| w.kind == named).count()
}

/// `done` opened one film: its body records it and its report says it once.
pub fn film_opened<C>(done: &scx_brep::op::Done<C>) {
    let kept: Vec<_> = done.body.removed().iter().map(|r| r.how).collect();
    assert_eq!(kept, [scx_brep::op::Removal::Opened]);
    assert_eq!(films_opened(done), 1, "{:?}", done.report.warnings);
}

/// The plain move with the chamfers beside the faces left in their planes, as it made them before row `PF13486`.
pub fn move_in_plane(
    b: &scx_brep::Brep,
    faces: &[scx_brep::FaceId],
    by: scx_local::Motion,
    cx: &mut scx_brep::op::Cx<'_>,
) -> Result<scx_brep::op::Done<scx_local::Moved>, scx_local::LocalError> {
    scx_local::move_faces_with(b, faces, by, scx_local::MovedChamfers::KeepPlane, cx)
}
