// Written for solidcorex. Apache-2.0.
//! An edit beside the rounds of a post that stands on a band (#4654). The edit takes the rounds off and
//! puts them back, and in between the post's sharp corners lie past the band's rounded ones. Only the
//! body that comes out is held to the band's outline.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_local::{DeleteRefusal, LocalError, LocalRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::acos;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::direct::delete_faces;
use scx_offset::{Join, OffsetError, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The post's sides, its height and the radius of its upright rounds.
const X: f64 = 53.0;
const Y: f64 = 37.0;
const Z: f64 = 20.0;
const R: f64 = 6.0;
/// The band's foot and top, how far it stands out, and its corners' radius.
const BAND: [f64; 2] = [8.5, 11.5];
const OUT: f64 = 1.5;
const BAND_R: f64 = 7.5;
fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (d, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The rectangle `lo` to `hi` with corners rounded by `r` (chamfered where `flat`), from `z[0]` to `z[1]`.
fn slab((lo, hi): ([f64; 2], [f64; 2]), (r, flat): (f64, bool), z: [f64; 2]) -> Brep {
    let p = Point2::new;
    let corners = [
        (p(lo[0], lo[1]), p(1.0, 0.0), p(0.0, 1.0)),
        (p(hi[0], lo[1]), p(0.0, 1.0), p(-1.0, 0.0)),
        (p(hi[0], hi[1]), p(-1.0, 0.0), p(0.0, -1.0)),
        (p(lo[0], hi[1]), p(0.0, -1.0), p(1.0, 0.0)),
    ];
    let along = |c: Point2, d: Point2| p(c.x + r * d.x, c.y + r * d.y);
    let mut sides = Vec::new();
    for i in 0..4 {
        let ((c, on, back), (n, _, n_back)) = (corners[i], corners[(i + 1) % 4]);
        let (from, to) = (along(c, back), along(c, on));
        sides.push(if flat {
            Segment::line(from, to)
        } else {
            Segment::arc(along(to, back), from, to, Sense::Forward)
        });
        sides.push(Segment::line(to, along(n, n_back)));
    }
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let span = scx_make::Span::new(mm(z[0]), mm(z[1]));
    with_cx(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx))
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The post with the band round its middle, its corners rounded by [`R`], or chamfered so far.
fn banded(flat: bool) -> Brep {
    let post = slab(([0.0, 0.0], [X, Y]), (R, flat), [0.0, Z]);
    let band = ([-OUT, -OUT], [X + OUT, Y + OUT]);
    both(&post, &slab(band, (BAND_R, false), BAND), BooleanOp::Union)
}

/// The face nearest `p` among those that face or stand as `n` (any other, round, where `n` is zero).
fn face_at(b: &Brep, p: [f64; 3], n: [f64; 3]) -> FaceId {
    let (p, n) = (Point3::new(p[0], p[1], p[2]), Vec3::new(n[0], n[1], n[2]));
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(pl) => {
                n.length() > 0.5 && pl.frame().z().as_vec().cross(n).length() < 1e-9
            }
            _ => n.length() < 0.5,
        })
        .map(|f| ((f.bounding_box().unwrap().mid() - p).length(), f.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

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

/// A body of `want` mm3 that passes the full check.
fn holds(made: Result<Brep, OffsetError>, want: f64, why: &str) {
    let made = made.unwrap_or_else(|e| panic!("{why}: {e:?}"));
    let got = vol(&made);
    assert!((got - want).abs() <= 1e-9 * want, "{why}: {got} for {want}");
    let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{why}: {found:?}");
}

fn offset(b: &Brep, f: FaceId, by: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| offset_faces(b, &[(f, mm(by))], Join::Extend, cx)).map(|d| d.body)
}

/// A round of the post made larger or smaller alone.
#[test]
fn a_round_over_the_band_changes_its_radius() {
    let b = banded(false);
    let round = face_at(&b, [3.0, 3.0, 15.75], [0.0; 3]);
    for d in [1.0, -1.0, 1.4] {
        // it moves out towards the corner, and stays tangent to the walls
        let r = R - d;
        let left_out = |r: f64| (1.0 - PI / 4.0) * r * r * (Z - BAND[1]);
        let want = vol(&b) + left_out(R) - left_out(r);
        holds(offset(&b, round, d), want, &format!("by {d}"));
    }
}

/// A wall of the post with chamfered corners moved: the chamfers stay on their planes, so a cut `t`
/// into the wall takes `(Y - 2 R) t + t^2` of the section.
#[test]
fn a_wall_between_two_chamfers_over_the_band_moves() {
    let b = banded(true);
    let wall = face_at(&b, [0.0, Y / 2.0, 15.75], [1.0, 0.0, 0.0]);
    for d in [0.5, -1.0, -5.0] {
        let t = -d;
        let want = vol(&b) - ((Y - 2.0 * R) * t + t * t) * (Z - BAND[1]);
        holds(offset(&b, wall, d), want, &format!("by {d}"));
    }
}

/// A flat cut 7 from the axis of a round post of radius 10, on a plate whose side is 7.5 from it, so that
/// the whole post would hang over, or 12: the flat moves as if nothing were near.
#[test]
fn a_flat_on_a_round_post_moves_beside_a_plates_side() {
    for plate in [7.5, 12.0] {
        let post = with_cx(|cx| scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(Z), cx));
        let cut = slab(([7.0, -30.0], [30.0, 30.0]), (1.0, false), [-1.0, Z + 1.0]);
        let post = both(&post.unwrap().body, &cut, BooleanOp::Subtract);
        let foot = slab(([-20.0, -20.0], [plate, 20.0]), (1.0, false), [-3.0, 0.0]);
        let b = both(&post, &foot, BooleanOp::Union);
        let flat = face_at(&b, [7.0, 0.0, 10.0], [1.0, 0.0, 0.0]);
        // what a flat `h` from the axis cuts off the section
        let off = |h: f64| 100.0 * acos(h / 10.0) - h * (100.0 - h * h).sqrt();
        for d in [-1.0, 0.25, -7.5, 2.0] {
            let want = vol(&b) + (off(7.0) - off(7.0 + d)) * Z;
            holds(offset(&b, flat, d), want, &format!("side {plate}, by {d}"));
        }
    }
}

/// An upright round taken off after the post's top edge was rounded over it: the band's top would be left
/// with loops that cross, and the deletion names it.
#[test]
fn an_upright_round_under_a_later_one_is_refused_past_the_band() {
    let b = banded(false);
    let ask = BlendAsk {
        edges: vec![edge_at(&b, [0.0, Y / 2.0, Z])],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let topped = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    let round = face_at(&topped, [3.0, 3.0, 15.0], [0.0; 3]);
    match with_cx(|cx| delete_faces(&topped, &[round], cx)) {
        Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
            DeleteRefusal::PastOutline { face },
        )))) => {
            let m = topped.face(face).unwrap().bounding_box().unwrap().mid();
            assert!((m.z - BAND[1]).abs() < 1e-9, "{m:?}");
        }
        made => panic!("{:?}", made.map(|d| vol(&d.body))),
    }
}
