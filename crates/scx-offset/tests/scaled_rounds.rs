// Written for solidcorex. Apache-2.0.
//! A rolled round on a body scaled after it was rounded, then edited (row `PF8767`). The round
//! keeps its definition in the lengths it was made in and a placement beside it; what an edit
//! makes again is a round of the size the body shows.
//!
//! The body: the frustum of radius 5 at `z = 10` to 15 at `z = 30` (its apex at the origin),
//! its half `y >= 0`, the straight edge at `x > 0` rounded 1: a ball rolling between the cone
//! and the plane `y = 0`, no closed form. The volumes come from the input alone: each section
//! at a height integrated from the ball's centre line, by a program that calls no kernel
//! (converged to `3e-7`). They are held to `1e-4`: the round's net keeps within `1e-5` of the
//! ball's surface, over some 30 mm².
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::blend::{Recognised, identify};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

use crate::sc_b11::{mm, vol, with_cx};

/// The rounded body, and offset with its round, cone side and plane by 0.2, 0.8 and -0.8.
const UNMOVED: f64 = 3_397.704_507;
const OUT_02: f64 = 3_619.191_666;
const OUT_08: f64 = 4_321.523_507;
const IN_08: f64 = 2_575.337_807;
const NEAR: f64 = 1e-4;

/// The half frustum made `k` times the size, its edge not yet rounded.
fn sharp(k: f64) -> Brep {
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(Point3::new(k * x, k * y, k * z), Vec3::Z, Vec3::X).unwrap()
    };
    with_cx(|cx| {
        let whole = scx_make::cone(&at(0., 0., 10.), [mm(5. * k), mm(15. * k)], mm(20. * k), cx)
            .unwrap()
            .body;
        let size = [80. * k, 40. * k, 60. * k].map(mm);
        let half = scx_make::block(&at(-40., -40., -5.), size, cx)
            .unwrap()
            .body;
        boolean(&whole, &half, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// [`sharp`] with the edge through `(10, 0, 20) k` blended.
fn made(k: f64, size: Size, section: Section) -> Brep {
    let mid = Point3::new(10. * k, 0., 20. * k);
    blended(&sharp(k), mid, k, size, section)
}

/// `b` with its edge whose ends have the middle `mid` blended, `k` the size of its lengths.
fn blended(b: &Brep, mid: Point3, k: f64, size: Size, section: Section) -> Brep {
    let edge = b
        .edges()
        .find(|e| {
            let [p, q] = [e.start().point(), e.end().point()];
            (p + (q - p) * 0.5).distance(mid) < 1e-6 * k
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The frustum's part past the plane `y = c z`, which holds its apex and so cuts its side in two
/// straight edges, at 30 degrees for `c^2 = 3 / 17`; the edge at `x > 0` rounded 0.125.
fn wedge() -> Brep {
    let c = (3.0_f64 / 17.0).sqrt();
    let b = with_cx(|cx| {
        let base = Frame::new(Point3::new(0., 0., 10.), Vec3::Z, Vec3::X).unwrap();
        let whole = scx_make::cone(&base, [mm(5.), mm(15.)], mm(20.), cx)
            .unwrap()
            .body;
        // from the plane towards `-y`, its own `y` up the plane from below the frustum
        let up = Vec3::new(0., c, 1.) * (1.0 + c * c).sqrt().recip();
        let corner = Point3::ORIGIN - Vec3::X * 40.0 - up * 5.0;
        let at = Frame::new(corner, Vec3::new(0., -1., c), Vec3::X).unwrap();
        let away = scx_make::block(&at, [80., 60., 40.].map(mm), cx)
            .unwrap()
            .body;
        boolean(&whole, &away, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let mid = Point3::new(20.0 * (0.25 - c * c).sqrt(), 20.0 * c, 20.0);
    blended(&b, mid, 1.0, Size::Radius(mm(0.125)), Section::Circle)
}

fn round(k: f64) -> Brep {
    made(k, Size::Radius(mm(k)), Section::Circle)
}

fn mapped(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn scaled(b: &Brep, k: f64, about: [f64; 3]) -> Brep {
    let o = Point3::new(about[0], about[1], about[2]);
    mapped(b, &Affine::uniform_scaling(o, k).unwrap())
}

/// The round, the cone side and the plane it rolls on.
fn three(b: &Brep) -> [FaceId; 3] {
    let one = |is: &dyn Fn(&Surface) -> bool| {
        let mut f = b.faces().filter(|f| is(f.surface()));
        let id = f.next().unwrap().id();
        assert!(f.next().is_none());
        id
    };
    let rolled = one(&|s| matches!(s, Surface::Procedural(_)));
    let cone = one(&|s| matches!(s, Surface::Cone(_)));
    let beside = |f: FaceId| {
        let face = b.face(rolled).unwrap();
        face.uses().any(|u| u.edge().fins().any(|n| n.face == f))
    };
    // the caps are cut square to the cone's axis, the plane holds it
    let Surface::Cone(c) = b.face(cone).unwrap().surface() else {
        panic!("no cone")
    };
    let axis = c.frame().z().as_vec();
    let plane = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(axis).abs() < 0.5)
                && beside(f.id())
        })
        .unwrap()
        .id();
    [rolled, cone, plane]
}

fn offset(b: &Brep, faces: &[FaceId], d: f64) -> Result<Brep, OffsetError> {
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|d| d.body)
}

/// The radius the one rolled round of `b` shows, by its definition where it stands.
fn shown(b: &Brep) -> f64 {
    let [f, ..] = three(b);
    let Recognised::Found(chain) = with_cx(|cx| identify(b, f, cx)).unwrap() else {
        panic!("not read as a round")
    };
    chain.circles()[0].unwrap()
}

/// What is wrong with `b`, if anything: a solid with nothing found, of volume `want` in lengths
/// `k` times as small, its round of radius `r` in them.
fn wrong(b: &Brep, k: f64, want: f64, r: f64) -> Option<String> {
    let k = k.abs();
    let (v, got) = (vol(b) / (k * k * k), shown(b) / k);
    if (v - want).abs() >= NEAR || (got - r).abs() >= 1e-9 {
        return Some(format!("volume {v} for {want}, radius {got} for {r}"));
    }
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    (!report.list.is_empty() || report.class != Class::Solid).then(|| format!("{report:?}"))
}

/// Every case, each its name and what is wrong with it, so that one run names them all.
fn all_right(cases: Vec<(String, Option<String>)>) {
    let bad: Vec<String> = cases
        .into_iter()
        .filter_map(|(what, w)| w.map(|w| format!("{what}: {w}")))
        .collect();
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// [`wrong`] of what an edit gave, or its refusal.
fn told(made: Result<Brep, OffsetError>, k: f64, want: f64, r: f64) -> Option<String> {
    made.map_or_else(|e| Some(format!("{e:?}")), |b| wrong(&b, k, want, r))
}

/// The round and its two faces offset after the scale, by distances that are 0.2, 0.8 and -0.8
/// before it: on main 3626.247286, 4333.603761 and 2575.583453 at a scale of 4.
#[test]
fn a_scaled_round_is_offset_at_the_size_it_shows() {
    let b = round(1.0);
    let mut cases = vec![("as made".to_string(), wrong(&b, 1.0, UNMOVED, 1.0))];
    for k in [0.25, 0.5, 4.0, 40.0, -1.0, -4.0] {
        let s = scaled(&b, k, [0.0; 3]);
        cases.push((format!("scaled {k}"), wrong(&s, k, UNMOVED, 1.0)));
        for (d, want) in [(0.2, OUT_02), (0.8, OUT_08), (-0.8, IN_08)] {
            let made = offset(&s, &three(&s), d * k.abs());
            cases.push((
                format!("scaled {k}, offset {d}"),
                told(made, k, want, 1.0 + d),
            ));
        }
    }
    all_right(cases);
}

/// A mirrored frustum's side moved out by 1: its radii grow by `1 / cos` of the half-angle. It was
/// refused as past the cone's apex, whose height was read against the mirrored cone's sense.
#[test]
fn a_mirrored_cones_side_moves_as_the_cones_own() {
    let whole = with_cx(|cx| {
        let at = Frame::new(Point3::new(0., 0., 10.), Vec3::Z, Vec3::X).unwrap();
        scx_make::cone(&at, [mm(5.), mm(15.)], mm(20.), cx).unwrap()
    })
    .body;
    let grown = 1.25_f64.sqrt();
    let [a, b] = [5.0 + grown, 15.0 + grown];
    let want = core::f64::consts::PI * 20.0 / 3.0 * (a * a + a * b + b * b);
    for k in [1.0, -1.0] {
        let s = scaled(&whole, k, [0.0; 3]);
        let side = s
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap()
            .id();
        let v = vol(&offset(&s, &[side], 1.0).unwrap_or_else(|e| panic!("{k}: {e:?}")));
        assert!((v - want).abs() < 1e-8, "{k}: {v} for {want}");
    }
}

/// About a centre off the cone's apex and the plane, and turned as well, neither support stays
/// where it was.
#[test]
fn a_round_scaled_about_any_centre_or_turned_is_still_its_faces_round() {
    let b = round(1.0);
    let turn =
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, -2.0, 0.5), 0.7).unwrap();
    let mut cases: Vec<(String, f64, Brep)> = [[3., 0., 0.], [0., 5., 0.], [2., 3., 4.]]
        .map(|o| (format!("scaled 4 about {o:?}"), 4.0, scaled(&b, 4.0, o)))
        .into();
    let turned = mapped(&b, &turn);
    cases.push((
        "turned and scaled 4".into(),
        4.0,
        scaled(&turned, 4.0, [2., 3., 4.]),
    ));
    cases.push(("turned".into(), 1.0, turned));
    let mut found = Vec::new();
    for (what, k, s) in cases {
        for (d, want) in [(0.2, OUT_02), (-0.8, IN_08)] {
            let made = offset(&s, &three(&s), d * k);
            found.push((format!("{what}, offset {d}"), told(made, k, want, 1.0 + d)));
        }
    }
    all_right(found);
}

/// What is wrong with `made` as the body with its edge left sharp, of volume `want` in lengths
/// `k` times as small.
fn not_sharp(made: Result<Brep, OffsetError>, k: f64, want: f64) -> Option<String> {
    let o = match made {
        Err(e) => return Some(format!("{e:?}")),
        Ok(o) => o,
    };
    let v = vol(&o) / (k * k * k);
    let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
    let round = |s: &Surface| matches!(s, Surface::Procedural(_));
    let left = o.faces().filter(|f| round(f.surface())).count();
    let ok = (v - want).abs() < 1e-6 && left == 0 && report.list.is_empty();
    (!ok).then(|| format!("volume {v}, {left} rounds, {report:?}"))
}

/// A wall of the very radius the round shows leaves its edge sharp. Where the scale is composed
/// with a turn it is known only to its rounding (1281Q): there that wall is refused by name, and
/// one a part in 10^12 thicker leaves the edge sharp. Nothing is taken for sharp because little
/// could be left (1284J): on the wedge of 30 degrees the edge is 2.86 radii past the round. The
/// volumes are the frustum's part inside its two moved faces, a circle's segment integrated
/// over the height.
#[test]
fn a_wall_of_the_scaled_rounds_radius_leaves_a_sharp_edge() {
    // the half frustum, rounded 1; the wedge ([`wedge`]), rounded 0.125
    // (a radius whose product with each scale is a double: the wall is it exactly)
    let bodies = [
        ("half", round(1.0), 1.0, 2_385.754_433_657),
        ("wedge", wedge(), 0.125, 196.132_163_898),
    ];
    let turn =
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, -2.0, 0.5), 0.7).unwrap();
    let mut found = Vec::new();
    for (name, b, r, want) in &bodies {
        for k in [1.0, 1.4] {
            let s = scaled(b, k, [2., 3., 4.]);
            let bad = not_sharp(offset(&s, &three(&s), -(k * r)), k, *want);
            found.push((format!("{name} {k}"), bad));
        }
        let turned = mapped(b, &turn);
        for k in [1.4, 1.1, -1.4] {
            let s = scaled(&turned, k, [2., 3., 4.]);
            let (faces, k) = (three(&s), k.abs());
            let bad = match offset(&s, &faces, -(k * r)) {
                Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                    face,
                    why: BlendWhy::NotExact,
                })) if face == faces[0] => None,
                other => Some(format!("{:?}", other.map(|o| vol(&o)))),
            };
            found.push((format!("{name} turned, {k}"), bad));
            let past = offset(&s, &faces, -(k * r) * (1.0 + 1e-12));
            found.push((
                format!("{name} turned, {k}, a hair past"),
                not_sharp(past, k, *want),
            ));
        }
    }
    all_right(found);
}

/// The scaled body against the same body made at that size: the plane alone moved (the round
/// follows at its own radius), and the round alone (made again at the new one).
#[test]
fn a_scaled_round_is_edited_as_one_made_at_that_size() {
    let b = round(1.0);
    let mut found = Vec::new();
    for k in [0.25, 4.0] {
        let (s, own) = (scaled(&b, k, [0.0; 3]), round(k));
        for (which, d, r) in [(2, 0.5, 1.0), (1, 0.5, 1.0), (0, 0.4, 0.6), (0, -0.5, 1.5)] {
            let go = |x: &Brep| offset(x, &[three(x)[which]], d * k);
            let bad = match go(&own) {
                Ok(o) => told(go(&s), k, vol(&o) / (k * k * k), r),
                Err(e) => Some(format!("made at that size: {e:?}")),
            };
            found.push((format!("scale {k}, face {which} by {d}"), bad));
        }
    }
    all_right(found);
}

/// A chamfer's width, and one held a distance along both faces, follow the scale too.
#[test]
fn a_scaled_chamfer_is_made_again_at_the_size_it_shows() {
    let k = 4.0;
    for size in [(|k| Size::ChordWidth(mm(k))) as fn(f64) -> Size, |k| {
        Size::Chamfer(Chamfer::Equal(mm(k)))
    }] {
        let [s, own] = [
            scaled(&made(1.0, size(1.0), Section::Chord), k, [0.0; 3]),
            made(k, size(k), Section::Chord),
        ];
        let [got, want] = [&s, &own].map(|x| {
            let plane = three(x)[2];
            vol(&offset(x, &[plane], 0.5 * k).unwrap()) / (k * k * k)
        });
        assert!(
            (got - want).abs() < NEAR,
            "{:?}: {got} for {want}",
            size(1.0)
        );
    }
}

/// Under a map that stretches one way more than another the round is no ball's: it has no scale,
/// and no radius is read from it.
#[test]
fn a_round_stretched_unevenly_has_no_scale() {
    let b = round(1.0);
    let [f, ..] = three(&b);
    let Surface::Procedural(p) = b.face(f).unwrap().surface() else {
        panic!("not a rolled round")
    };
    let Definition::Blend(as_made) = p.definition() else {
        panic!("not a blend")
    };
    let under = |a: &Affine| {
        let (s, _) = Surface::Procedural(p.clone()).transformed(a).unwrap();
        let Surface::Procedural(q) = s else {
            panic!("another kind")
        };
        let Definition::Blend(b) = q.definition() else {
            panic!("another kind")
        };
        b.scale()
    };
    let axes = |x: f64, y: f64, z: f64| {
        Affine::from_axes(Vec3::X * x, Vec3::Y * y, Vec3::Z * z, Point3::ORIGIN)
    };
    assert_eq!(as_made.scale(), Some(1.0));
    assert_eq!(under(&axes(4.0, 4.0, 4.0)), Some(4.0));
    assert_eq!(under(&axes(4.0, 4.0, -4.0)), Some(4.0));
    assert_eq!(under(&axes(4.0, 4.0, 5.0)), None);
    // a part in 2^32 off is a real stretch, not a rounding
    let off = 0.5 + 1.0 / 4_294_967_296.0;
    assert_eq!(under(&axes(0.5, off, off)), None);
}
