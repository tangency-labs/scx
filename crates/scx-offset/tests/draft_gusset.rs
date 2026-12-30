// Written for solidcorex. Apache-2.0.
//! The pin's #26102 bracket drafted (solidcore-ops `offset/tests.rs`,
//! `gusset_bracket_with_root_rounds_drafts_all_configurations`; SolidCraft's
//! `draft_gusset_bracket_with_root_rounds_builds_all_cases`, row `PF2680`): a base
//! 120 x 80 x 10, an end wall 10 thick and 80 high on it at x = -60, and a triangular gusset
//! 8 thick between them, its R 4 root rounds where it meets the base and the wall. Its
//! upright walls (and, in the third case, the upright wall root round as a cone) draft
//! 1.5 degrees about z = 0, pulled along +z.
//!
//! **Truth.** Each result is held to the body made the other way round, as the pin holds it:
//! the rounds the draft makes again are left off, the bracket drafted, and those rounds made on
//! the drafted edges. The two must agree in face count and volume (1e-9), and check as
//! `Class::Solid`. Each also matches the pin's face count and volume (its probe at pin
//! ba1011fe0d, 1e-9): 12 faces and 157270.8672838885 for the base root round alone, 13 and
//! 157509.3798288742 with both rounds and the planar walls drafted, 13 and 157677.48629716164
//! with the wall round drafted too (SolidCraft's 157677.486297).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap().class)
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&f, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// The sharp bracket (module docs).
fn bracket() -> Brep {
    let base = block([-60.0, -40.0, 0.0], [120.0, 80.0, 10.0]);
    let wall = block([-60.0, -40.0, 10.0], [10.0, 80.0, 80.0]);
    let doc = Document::default();
    let tri = [[-50.0, 10.0], [20.0, 10.0], [-50.0, 80.0]];
    let segs = (0..3)
        .map(|i| {
            let (a, b) = (tri[i], tri[(i + 1) % 3]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the section's plane: x along x, y up z, extruded along -y from y = 4 to y = -4
    let xz = Frame::new(Point3::new(0.0, 4.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let gusset = made::extrude(&region, &xz, made::Span::new(mm(0.0), mm(8.0)), &doc)
        .unwrap()
        .body;
    op(
        &op(&base, &wall, BooleanOp::Union),
        &gusset,
        BooleanOp::Union,
    )
}

/// The edge of `b` whose middle is nearest `q`.
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - q).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// `b` with `edges` rounded R 4.
fn rounded(b: &Brep, edges: Vec<EdgeId>) -> Brep {
    rounded_at(b, vec![(edges, 4.0)])
}

/// `b` with each ask's edges rounded at its radius, the asks in one blend.
fn rounded_at(b: &Brep, asks: Vec<(Vec<EdgeId>, f64)>) -> Brep {
    let asks: Vec<BlendAsk> = asks
        .into_iter()
        .map(|(edges, r)| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let out = with_cx(|cx| blend(b, &asks, cx)).unwrap().done.body;
    assert_eq!(class(&out), Class::Solid);
    out
}

/// The heights the edges of face `f` reach.
fn heights(b: &Brep, f: FaceId) -> (f64, f64) {
    let face = b.face(f).unwrap();
    let mut lo_hi = (f64::INFINITY, f64::NEG_INFINITY);
    for u in face.uses() {
        if let EdgeShape::Curve { curve, interval } = b.edge(u.record().edge).unwrap().shape() {
            for t in [interval.min(), interval.mid(), interval.max()] {
                let z = curve.point(t).z;
                lo_hi = (lo_hi.0.min(z), lo_hi.1.max(z));
            }
        }
    }
    lo_hi
}

/// The pin's pick: every upright plane, and with `wall_round` every curved face more than 30
/// high (the round where the gusset meets the wall).
fn upright(b: &Brep, wall_round: bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            if let Surface::Plane(p) = f.surface() {
                p.frame().z().as_vec().z.abs() < 1e-6
            } else {
                let (lo, hi) = heights(b, f.id());
                wall_round && hi - lo > 30.0
            }
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// `b` with its upright faces drafted 1.5 degrees about z = 0.
fn drafted(b: &Brep, wall_round: bool) -> Brep {
    let faces = upright(b, wall_round);
    let neutral = Plane::new(Frame::WORLD);
    let done = with_cx(|cx| {
        scx_offset::draft_faces(
            b,
            &faces,
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(1.5 * PI / 180.0),
            cx,
        )
    })
    .unwrap_or_else(|e| panic!("draft of {faces:?}: {e:?}"));
    assert_eq!(class(&done.body), Class::Solid);
    done.body
}

/// `got` against the body made the other way round, `want`, and against the pin's face count
/// and volume.
fn same(got: &Brep, want: &Brep, (faces, pin): (usize, f64), label: &str) {
    assert_eq!(got.faces().count(), want.faces().count(), "{label}: faces");
    assert_eq!(got.faces().count(), faces, "{label}: the pin's faces");
    let (g, w) = (vol(got), vol(want));
    for (v, of) in [(w, "the other way round"), (pin, "the pin")] {
        assert!(
            (g - v).abs() <= 1e-9 * v,
            "{label}: {g} vs {of} {v} ({:e})",
            (g - v).abs() / v
        );
    }
}

const BASE_ROOT: [f64; 3] = [-15.0, 4.0, 10.0];
const WALL_ROOT: [f64; 3] = [-50.0, 4.0, 45.0];

/// Where the drafted bracket's root edges are: the gusset's +y side leans in by `z tan`.
fn post(at: [f64; 3], wall: bool) -> [f64; 3] {
    let t = fmath::tan(1.5 * PI / 180.0);
    let x = if wall { at[0] - at[2] * t } else { at[0] };
    [x, at[1] - at[2] * t, at[2]]
}

/// Case 1, the base root round only: drafted with the walls, the round follows.
#[test]
fn a_gusset_bracket_with_its_base_root_round_drafts() {
    let sharp = bracket();
    let got = drafted(&rounded(&sharp, vec![edge_at(&sharp, BASE_ROOT)]), false);
    let d = drafted(&sharp, false);
    let want = rounded(&d, vec![edge_at(&d, post(BASE_ROOT, false))]);
    same(&got, &want, (12, 157_270.867_283_888_5), "base only");
}

/// Case 2, both root rounds, only the planar walls drafted: both rounds follow.
#[test]
fn a_gusset_bracket_with_both_root_rounds_drafts_its_planar_walls() {
    let sharp = bracket();
    let both = vec![edge_at(&sharp, BASE_ROOT), edge_at(&sharp, WALL_ROOT)];
    let got = drafted(&rounded(&sharp, both), false);
    let d = drafted(&sharp, false);
    let want = rounded(
        &d,
        vec![
            edge_at(&d, post(BASE_ROOT, false)),
            edge_at(&d, post(WALL_ROOT, true)),
        ],
    );
    same(&got, &want, (13, 157_509.379_828_874_2), "both, planar");
}

/// Case 3, the exact #26102 script: both root rounds, the walls drafted with the upright wall
/// root round (a cone after): the base root round follows, the wall root round is drafted.
#[test]
fn a_gusset_bracket_with_both_root_rounds_drafts_with_its_wall_round() {
    let sharp = bracket();
    let both = vec![edge_at(&sharp, BASE_ROOT), edge_at(&sharp, WALL_ROOT)];
    let got = drafted(&rounded(&sharp, both), true);
    let walled = rounded(&sharp, vec![edge_at(&sharp, WALL_ROOT)]);
    let d = drafted(&walled, true);
    let want = rounded(&d, vec![edge_at(&d, post(BASE_ROOT, false))]);
    same(
        &got,
        &want,
        (13, 157_677.486_297_161_64),
        "both, with the wall round",
    );
}

/// Case 2 with root rounds of unequal radii (row `PF2807`), each its own ask: both rounds
/// follow the planar walls, each made again at its own radius on the drafted edges. The pin
/// builds each (its probe at pin ba1011fe0d: 13 faces, volumes below, 1e-9).
#[test]
fn a_gusset_bracket_with_unequal_root_rounds_drafts_its_planar_walls() {
    let sharp = bracket();
    let (be, we) = (edge_at(&sharp, BASE_ROOT), edge_at(&sharp, WALL_ROOT));
    let d = drafted(&sharp, false);
    let (bd, wd) = (
        edge_at(&d, post(BASE_ROOT, false)),
        edge_at(&d, post(WALL_ROOT, true)),
    );
    for (rb, rw, pin) in [
        (6.0, 2.0, 157_606.245_681_241_9),
        (2.0, 6.0, 157_646.131_509_365_0),
        (3.0, 4.0, 157_413.788_650_427_4),
        (4.0, 3.5, 157_453.476_758_134_4),
    ] {
        let got = drafted(
            &rounded_at(&sharp, vec![(vec![be], rb), (vec![we], rw)]),
            false,
        );
        let want = rounded_at(&d, vec![(vec![bd], rb), (vec![wd], rw)]);
        same(&got, &want, (13, pin), &format!("rb {rb} rw {rw}"));
    }
}

/// #647. Keep the round upright when just the neighbouring plane is drafted.
mod fixed_round {
    use super::*;
    use scx_brep::op::Proofs;

    /// Integrate the removed strip and circular segments over the height.
    /// x is the chord's distance to the centre, x = r - (z + below) tan(a).
    /// The primitive below differentiates to r² acos(x/r) - x sqrt(r² - x²).
    fn removed(flat: f64, r: f64, segments: f64, below: f64, angle: f64) -> f64 {
        let t = fmath::tan(angle);
        let primitive = |x: f64| {
            let y = ((r - x) * (r + x)).sqrt();
            r * r * (x * fmath::acos(x / r) - y) + y * y * y / 3.0
        };
        flat * t * (50.0 + 10.0 * below)
            + segments * (primitive(r - below * t) - primitive(r - (10.0 + below) * t)) / t
    }

    fn check(b: &Brep, y: f64, below: f64, angle: f64, want: f64) {
        let wall = b
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().y.abs()>0.999_999 && (p.frame().origin().y-y).abs()<1e-9)
            })
            .unwrap()
            .id();
        let plane =
            Plane::new(Frame::new(Point3::new(0.0, 0.0, -below), Vec3::Z, Vec3::X).unwrap());
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let doc = Document::default();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = scx_local::draft_faces(
                b,
                &[wall],
                &plane,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(angle),
                &mut cx,
            )
            .unwrap()
            .body;
            assert_eq!(class(&body), Class::Solid);
            assert_eq!(body.faces().len(), b.faces().len());
            let got = vol(&body);
            assert!(
                (got - want).abs() <= 1e-6,
                "{proofs:?}, angle {angle}, below {below}: {got} vs {want}"
            );
        }
    }

    #[test]
    fn one_rounded_corner_and_a_level_or_lower_hinge() {
        let stock = block([0.; 3], [20., 20., 10.]);
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    (p.x - 20.).abs() < 1e-9 && (p.y - 20.).abs() < 1e-9
                })
            })
            .unwrap()
            .id();
        let b = rounded_at(&stock, vec![(vec![edge], 2.)]);
        assert_eq!(b.faces().len(), 7);
        for deg in [0.5, 2., 5.] {
            let angle = deg * PI / 180.;
            for below in [0., 0.001, 0.1, 2.] {
                let want = 3960. + 10. * PI - removed(18., 2., 0.5, below, angle);
                check(&b, 20., below, angle, want);
            }
        }
    }

    #[test]
    fn one_straight_wall_between_two_half_cylinders() {
        for seam in [0., 37., 90., 180.] {
            let (s, c) = fmath::sin_cos(seam * PI / 180.);
            let mut b = block([-10., -5., 0.], [20., 10., 10.]);
            for x in [10., -10.] {
                let frame =
                    Frame::new(Point3::new(x, 0., 0.), Vec3::Z, Vec3::new(c, s, 0.)).unwrap();
                let end = made::cylinder(&frame, mm(5.), mm(10.), &Document::default())
                    .unwrap()
                    .body;
                b = op(&b, &end, BooleanOp::Union);
            }
            for deg in [0.5, 5.] {
                let angle = deg * PI / 180.;
                check(
                    &b,
                    5.,
                    0.,
                    angle,
                    2000. + 250. * PI - removed(20., 5., 1., 0., angle),
                );
            }
        }
    }
}
