// Written for solidcorex. Apache-2.0.
//! `offset_faces` with blends (research 80 `OF6`, §6g) against closed forms.
//!
//! The block `[0, 10]^3` has its top front edge (the planes `z = 10` and `y = 0`, a right
//! angle) blended at radius `r = 2`. A section in the plane square to the edge takes from each
//! cross-section the region between it and the corner: a ball `r^2 (1 - π/4)`, as does a
//! Smooth section of `EqualArea` fullness (its definition), and the parabola (`ρ = 1/2`) a
//! third of its control triangle, `r^2 / 6`.
//!
//! - **One support moved** (the top by `d`): the blend is made again at its recorded size and
//!   section, so the result is the block `10 × 10 × (10 + d)` less that area along the edge;
//!   a G2 round stays G2 and meets both planes with contact of order 3 (between planes the
//!   distance off the plane falls as the fourth power of the distance along it, as `BL17b`'s
//!   test reads it), on a net with a certified bound; a conic keeps its `ρ`.
//! - **An end moved** (the face `x = 10`): the blend runs on along the longer edge.
//! - **Both supports moved by `d`** (an exact circle), the round asked too: the round's
//!   offset, radius `r + d`, on the block grown by `d` at the top and front. The round not
//!   asked keeps its radius `r`, put back on the moved supports, inward past it too (the pin's
//!   answer, row `PF4163`). Any other round is moved in place, against Steiner's formula, or
//!   refused where it folds.
//!
//! Every result checks as `Class::Solid` and encodes to the same bytes on a second run.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::FRAC_PI_4;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, edge_length, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{
    BlendWhy, Join, Offset, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
    Part, offset_faces,
};
use scx_surface::blend::{Fullness, Rho, Section, Size, SmoothOrder};
use scx_surface::{Definition, NetProof, Surface};

const R: f64 = 2.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn g2() -> Section {
    Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    }
}

/// The block with its top front edge blended at `R` with `section`.
fn blended(section: Section) -> Brep {
    let body = scx_make::block(
        &Frame::WORLD,
        [mm(10.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let q = Point3::new(5.0, 0.0, 10.0);
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![e],
        size: AskSize::Radius(mm(R)),
        section,
    };
    with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body
}

/// The plane face through `p` square to `n`.
fn face(b: &Brep, p: Point3, n: Vec3) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let z = s.frame().z().as_vec();
                z.dot(n).abs() > 1.0 - 1e-12 && (p - s.frame().origin()).dot(z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

fn top(b: &Brep) -> FaceId {
    face(b, Point3::new(5.0, 5.0, 10.0), Vec3::new(0.0, 0.0, 1.0))
}

fn front(b: &Brep) -> FaceId {
    face(b, Point3::new(5.0, 0.0, 5.0), Vec3::new(0.0, 1.0, 0.0))
}

fn end(b: &Brep) -> FaceId {
    face(b, Point3::new(10.0, 5.0, 5.0), Vec3::new(1.0, 0.0, 0.0))
}

/// The one face that is not a plane.
fn round(b: &Brep) -> FaceId {
    let mut it = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)));
    let f = it.next().unwrap().id();
    assert!(it.next().is_none());
    f
}

fn offset(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn length(e: scx_brep::Edge<'_>) -> f64 {
    edge_length(
        e,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Offsets, then holds the result to its volume within `tol`, the check and a second run's
/// bytes and work.
fn offset_to(b: &Brep, asks: &[(FaceId, f64)], want: f64, tol: f64) -> Brep {
    let done = offset(b, asks).unwrap();
    let got = vol(&done.body);
    assert!((got - want).abs() <= tol, "volume {got} != {want}");
    let class = with_cx(|cx| {
        scx_check::check(&done.body, cx, Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, Class::Solid);
    let again = offset(b, asks).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    assert_eq!(done.report.work, again.report.work);
    done.body
}

/// The blend definition of the result's one procedural face, and its net's certified bound.
fn definition(b: &Brep) -> (scx_surface::blend::Blend, f64) {
    let f = b.face(round(b)).unwrap();
    let Surface::Procedural(p) = f.surface() else {
        panic!("not procedural")
    };
    let Definition::Blend(s) = p.definition() else {
        panic!("not a blend")
    };
    let NetProof::Certified { bound } = p.proof() else {
        panic!("the net is certified: {:?}", p.proof())
    };
    (s.base().blend().clone(), bound)
}

/// The order of contact the round face makes with each plane at both rails, read at the
/// section through `x = 5`: the slope of log(off the plane) against log(along it) near
/// each foot, where the top is `z = top_z` and the front `y = front_y`.
fn contact_slopes(b: &Brep, top_z: f64, front_y: f64) -> [f64; 2] {
    let f = b.face(round(b)).unwrap();
    let s = f.surface().clone();
    let uv = f.uv_box().unwrap();
    let (u0, u1) = (uv.x_interval().min(), uv.x_interval().max());
    let (v0, v1) = (uv.y_interval().min(), uv.y_interval().max());
    let vm = 0.5 * (v0 + v1);
    let (mut a, mut c) = (u0, u1);
    let rising = s.point(Point2::new(c, vm)).x > s.point(Point2::new(a, vm)).x;
    for _ in 0..80 {
        let m = 0.5 * (a + c);
        if (s.point(Point2::new(m, vm)).x < 5.0) == rising {
            a = m;
        } else {
            c = m;
        }
    }
    let u = 0.5 * (a + c);
    let at = |v: f64| s.point(Point2::new(u, v));
    let mut out = [0.0; 2];
    for (k, (e, o)) in [(v0, v1), (v1, v0)].into_iter().enumerate() {
        let foot = at(e);
        let split = |q: Point3| {
            if (foot.z - top_z).abs() < 1e-7 {
                ((q.y - foot.y).abs(), (q.z - top_z).abs())
            } else {
                assert!(
                    (foot.y - front_y).abs() < 1e-7,
                    "a foot off both planes: {foot:?}"
                );
                ((q.z - foot.z).abs(), (q.y - front_y).abs())
            }
        };
        let pt = |tau: f64| split(at(e + (o - e) * tau));
        let (s1, d1) = pt(0.01);
        let (s2, d2) = pt(0.02);
        out[k] = fmath::ln(d2 / d1) / fmath::ln(s2 / s1);
    }
    out
}

fn circle_area(r: f64) -> f64 {
    r * r * (1.0 - FRAC_PI_4)
}

#[test]
fn a_g2_round_with_one_support_moved_is_reblended_g2_with_contact_of_order_3() {
    let b = blended(g2());
    let (t, d) = (top(&b), 1.5);
    let out = offset_to(
        &b,
        &[(t, d)],
        1000.0 + 100.0 * d - 10.0 * circle_area(R),
        1e-6,
    );
    let (def, bound) = definition(&out);
    assert_eq!(def.section(), g2());
    assert_eq!(*def.size(), Size::Constant(mm(R)));
    assert!(bound.is_finite() && bound < 1e-3, "{bound}");
    for slope in contact_slopes(&out, 10.0 + d, 0.0) {
        assert!((slope - 4.0).abs() < 0.15, "off ~ along^{slope}");
    }
    // The other support, inward.
    let f = front(&b);
    let out = offset_to(&b, &[(f, -1.0)], 900.0 - 10.0 * circle_area(R), 1e-6);
    for slope in contact_slopes(&out, 10.0, 1.0) {
        assert!((slope - 4.0).abs() < 0.15, "off ~ along^{slope}");
    }
}

#[test]
fn a_conic_round_with_one_support_moved_keeps_its_rho() {
    let rho = Rho::new(0.5).unwrap();
    let b = blended(Section::Conic(rho));
    let out = offset_to(&b, &[(top(&b), 1.0)], 1100.0 - 10.0 * R * R / 6.0, 1e-6);
    let (def, _) = definition(&out);
    assert_eq!(def.section(), Section::Conic(rho));
    assert_eq!(*def.size(), Size::Constant(mm(R)));
}

#[test]
fn a_g2_round_runs_on_when_its_end_face_moves() {
    let b = blended(g2());
    let out = offset_to(&b, &[(end(&b), 1.0)], 11.0 * (100.0 - circle_area(R)), 1e-6);
    assert_eq!(definition(&out).0.section(), g2());
}

#[test]
fn a_circular_round_with_one_support_moved_is_reblended_at_its_radius() {
    let b = blended(Section::Circle);
    assert!(matches!(
        b.face(round(&b)).unwrap().surface(),
        Surface::Cylinder(_)
    ));
    let out = offset_to(&b, &[(top(&b), 1.0)], 1100.0 - 10.0 * circle_area(R), 1e-9);
    let Surface::Cylinder(c) = out.face(round(&out)).unwrap().surface() else {
        panic!()
    };
    assert!((c.radius().mm() - R).abs() < 1e-12);
}

#[test]
fn a_circular_round_with_both_supports_moved_is_its_exact_offset() {
    let b = blended(Section::Circle);
    let (t, f, rf) = (top(&b), front(&b), round(&b));
    // asked too, the round is offset with its supports to R + d; not asked, it keeps its
    // radius R, put back on the moved supports, inward past R too (the pin's answer, row
    // PF4163: d 1 is 1201.416, d -3 is 481.416)
    for (d, ask_round) in [(1.0, false), (1.0, true), (-1.0, true), (-3.0, false)] {
        let mut asks = vec![(t, d), (f, d)];
        if ask_round {
            asks.push((rf, d));
        }
        let s = 10.0 + d;
        let r = if ask_round { R + d } else { R };
        let out = offset_to(&b, &asks, 10.0 * (s * s - circle_area(r)), 1e-9);
        let Surface::Cylinder(c) = out.face(round(&out)).unwrap().surface() else {
            panic!()
        };
        assert!((c.radius().mm() - r).abs() < 1e-12);
    }
}

/// A round that is no constant circle, both its supports moved by `d`, is moved in place (row
/// `PF742`). The block's profile from the back edge over the top, round the corner and down the
/// front is one smooth convex line of length `l` that turns a right angle, so a slab of
/// thickness `d` on it has the area `l d + π d² / 4` (Steiner), inward too while `d` is under the
/// round's least radius.
#[test]
fn a_round_that_is_no_circle_moves_in_place_with_both_its_supports() {
    let b = blended(Section::Conic(Rho::new(0.5).unwrap()));
    let (rf, t, f) = (round(&b), top(&b), front(&b));
    let arc = b
        .face(end(&b))
        .unwrap()
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|n| n.face == rf))
        .unwrap();
    let ends = arc.ends().map(|v| b.vertex(v).unwrap().point());
    let flats: f64 = ends
        .iter()
        .map(|p| if p.y > 1e-9 { 10.0 - p.y } else { p.z })
        .sum();
    let l = flats + length(arc);
    for d in [1.0, -0.8] {
        let want = vol(&b) + 10.0 * (l * d + FRAC_PI_4 * d * d);
        let out = offset_to(&b, &[(t, d), (f, d)], want, 2e-5);
        // asked by name with its supports, it is the same body
        let by_name = offset_to(&b, &[(rf, d), (t, d), (f, d)], want, 2e-5);
        assert!((vol(&out) - vol(&by_name)).abs() < 1e-9);
        let moved = out.face(rf).unwrap();
        assert!(matches!(moved.surface(), Surface::Nurbs(_)));
        let zone = out.resolution().zone().mm();
        for u in moved.uses() {
            let e = u.edge();
            let r = e.accuracy().unwrap();
            assert!(
                matches!(
                    r.basis,
                    Basis::Sampled {
                        owed: Owed::MovedRound
                    }
                ),
                "{r:?}"
            );
            // a rail (along a moved support) stands at what the fit achieved there, never
            // under its aim (a tenth of the zone); the round's ends within the zone (PF2850)
            let rail = e.fins().any(|n| n.face == t || n.face == f);
            let acc = r.acc.length().mm();
            if rail {
                assert!(acc >= 0.1 * zone && acc < zone, "{:?}: {acc}", e.id());
            } else {
                assert!(acc >= zone, "{:?}: {acc}", e.id());
            }
        }
        // the whole check finds nothing wrong with the body and its records
        let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
        assert!(found.list.is_empty(), "{d}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "{d}: {:?}", found.undecided);
    }
}

/// A round moved inward past its least radius of curvature folds. The parabola of the control
/// triangle with legs of 2 has the least radius `√2`, at its middle.
#[test]
fn a_round_too_tight_for_the_move_is_refused_as_a_fold() {
    let b = blended(Section::Conic(Rho::new(0.5).unwrap()));
    let (rf, t, f) = (round(&b), top(&b), front(&b));
    for d in [-1.45, -3.0] {
        let got = offset(&b, &[(t, d), (f, d)]).unwrap_err();
        let OffsetError::Faces(OffsetFacesError::Face {
            face,
            cause:
                OffsetSurfaceError::Collapses {
                    part: Part::Fold { .. },
                    radius,
                    at,
                },
        }) = got
        else {
            panic!("{got:?}")
        };
        assert_eq!(face, rf);
        // the fold is read where the fit is judged: at a radius between the least and the move
        assert!(radius < 0.0 && (radius + d.abs() - at.abs()).abs() < 1e-12);
        assert!(at.abs() > 2.0_f64.sqrt() - 1e-6 && at.abs() < d.abs());
    }
}

#[test]
fn a_blend_asked_apart_from_its_supports_is_typed() {
    let b = blended(g2());
    let rf = round(&b);
    let blend_refused = |asks: &[(FaceId, f64)], want: BlendWhy| {
        let got = offset(&b, asks).unwrap_err();
        assert_eq!(
            got,
            OffsetError::Unsupported(OffsetUnsupported::Blend {
                face: rf,
                why: want
            })
        );
    };
    blend_refused(&[(rf, 1.0)], BlendWhy::Distance);
    blend_refused(&[(rf, 1.0), (top(&b), 1.0)], BlendWhy::Distance);
    // a smooth round with both its supports is not moved in place (PF918); the pin refuses it too
    for d in [1.0, -0.8] {
        blend_refused(&[(top(&b), d), (front(&b), d)], BlendWhy::NotExact);
    }
}

/// Row `PF3892` (the pin's `a_round_a_moved_face_makes_too_big_rolls_past_when_it_is_rolled_again`,
/// #30466): the reblend rolls a round it moves again past a face's far edge, as the pin's
/// session nobody asks to keep it does. #30466's 40 x 30 x 10 box with its top front edge
/// rounded r 8, which fits the 10 mm front, then the top offset by -4: the round follows the
/// top and is now bigger than the 6 mm front, so it rolls past on the front continued,
/// swallowing the bottom edge: the 40 x 30 x 6 box less the continued wall's section at t = 6
/// over the 40.
#[test]
fn a_round_a_moved_face_makes_too_big_rolls_past_when_it_is_rolled_again() {
    let r = 8.0_f64;
    let body = scx_make::block(
        &Frame::WORLD,
        [mm(40.0), mm(30.0), mm(10.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let q = Point3::new(20.0, 0.0, 10.0);
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![e],
        size: AskSize::Radius(mm(r)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    let top = face(
        &rounded,
        Point3::new(20.0, 15.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let moved = offset(&rounded, &[(top, -4.0)]).unwrap().body;
    let quarter = |u: f64| (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r)) / 2.0;
    let t = 6.0;
    let xm = r - (r * r - (r - t) * (r - t)).sqrt();
    let lost = t * xm + r * (r - xm) - quarter(r - xm);
    let want = 7200.0 - 40.0 * lost;
    let v = volume(
        &moved,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
    assert_eq!(moved.faces().count(), 6);
    let class = with_cx(|cx| scx_check::check(&moved, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}
