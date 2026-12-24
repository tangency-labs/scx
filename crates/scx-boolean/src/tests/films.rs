// Written for solidcorex. Apache-2.0.
//! PF6815: which pieces of two nets are matched by their rims, and that a film is proved
//! against the partner's trimmed piece, not its surface ([`crate::film`]). The pieces are the
//! tops of slabs whose tops are nets; the Boolean is `scx-make`'s `tests/refit_wall_notch.rs`.

use scx_bodyq::nurbs_twin_of;
use scx_brep::{Brep, Document, Draft, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use crate::BooleanError;
use crate::film::{apart, rim};

fn rectangle(x: [f64; 2], y: [f64; 2]) -> Vec<Segment> {
    let p = [(x[0], y[0]), (x[1], y[0]), (x[1], y[1]), (x[0], y[1])];
    let at = |i: usize| Point2::new(p[i % 4].0, p[i % 4].1);
    (0..4).map(|i| Segment::line(at(i), at(i + 1))).collect()
}

/// The slab `width` by 1 with the rectangular `holes`, its top a net at height `z`, with the
/// top's id.
fn slab(width: f64, z: f64, holes: Vec<Vec<Segment>>) -> (Brep, FaceId) {
    let doc = Document::default();
    let outer = rectangle([0.0, width], [0.0, 1.0]);
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(z - 1.0), Length::from_mm(z));
    let body = extrude(&region, &frame, span, &doc).unwrap().body;
    let top = body
        .faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| u.start().point().z == z)
        })
        .unwrap()
        .id();
    (nurbs_twin_of(&body, &[top]).unwrap().body, top)
}

fn film(a: &(Draft, FaceId), b: &(Draft, FaceId)) -> Result<Option<f64>, BooleanError> {
    let pieces = [a, b].map(|(d, f)| (d.face(*f).unwrap(), *f));
    apart(pieces, 1e-5, &mut Budget::unlimited(), &Stop::new())
}

fn drafted((body, top): (Brep, FaceId)) -> (Draft, FaceId) {
    (body.edit(), top)
}

#[test]
fn a_film_is_proved_up_to_the_resolution() {
    let base = drafted(slab(1.0, 1.0, vec![]));
    let under = film(&base, &drafted(slab(1.0, 1.0 + 9.9e-6, vec![]))).unwrap();
    assert!((9.899e-6..=1e-5).contains(&under.unwrap()), "{under:?}");
    let over = film(&base, &drafted(slab(1.0, 1.0 + 1.01e-5, vec![]))).unwrap();
    assert_eq!(over, None);
}

/// Two equal planes, a small hole in one: every point of each is on the other's plane, and only
/// the trim tells that over the hole there is no partner.
#[test]
fn a_hole_the_partner_lacks_is_no_film_and_no_match() {
    let hole = rectangle([0.4, 0.41], [0.7, 0.71]);
    let whole = drafted(slab(1.0, 1.0, vec![]));
    let holed = drafted(slab(1.0, 1.0, vec![hole]));
    assert_eq!(film(&whole, &holed).unwrap(), None);
    assert_eq!(film(&holed, &whole).unwrap(), None);
    let rims = [&whole, &holed].map(|(d, f)| rim(d.face(*f).unwrap(), false).unwrap());
    assert_eq!(rims.each_ref().map(Vec::len), [1, 2]);
}

/// The same hole in both, square to the parameters or slanted: a film in truth, but a rim away
/// from the piece's outer sides asks for more boxes than a cover has. None is claimed and no
/// box is read.
#[test]
fn a_hole_both_have_is_declined_before_a_box_is_read() {
    let slanted = || {
        let p = [(0.5, 0.4), (0.6, 0.5), (0.5, 0.6), (0.4, 0.5)].map(|(x, y)| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect()
    };
    for hole in [rectangle([0.4, 0.5], [0.6, 0.7]), slanted()] {
        let [a, b] = [1.0, 1.0 + 1e-6].map(|z| drafted(slab(1.0, z, vec![hole.clone()])));

        let pieces = [&a, &b].map(|(d, f)| (d.face(*f).unwrap(), *f));
        let mut budget = Budget::unlimited();
        assert_eq!(
            apart(pieces, 1e-5, &mut budget, &Stop::new()).unwrap(),
            None
        );
        assert_eq!(budget.used(), 0);
    }
}

#[test]
fn an_overhang_on_the_same_plane_is_no_film() {
    let short = drafted(slab(1.0, 1.0, vec![]));
    let long = drafted(slab(1.0 + 1e-3, 1.0, vec![]));
    assert_eq!(film(&short, &long).unwrap(), None);
    assert_eq!(film(&long, &short).unwrap(), None);
}

/// A rim read from the other side runs backwards with every edge turned over, so a piece is
/// never matched with what lies past its own rim.
#[test]
fn a_rim_tells_its_piece_from_the_other_side_of_its_edges() {
    let (d, f) = drafted(slab(1.0, 1.0, vec![]));
    let face = d.face(f).unwrap();
    let (own, turned) = (rim(face, false).unwrap(), rim(face, true).unwrap());
    assert_ne!(own, turned);
    let mut back = own[0].clone();
    back.reverse();
    let first = back
        .iter()
        .enumerate()
        .min_by_key(|(_, (e, _))| *e)
        .unwrap()
        .0;
    back.rotate_left(first);
    let back: Vec<_> = back.into_iter().map(|(e, s)| (e, !s)).collect();
    assert_eq!(turned, vec![back]);
}

/// A closed wall uses its seam twice: its rim does not tell its piece alone.
#[test]
fn a_closed_wall_is_not_matched_by_its_rim() {
    let doc = Document::default();
    let rod = scx_testkit::bodies::made::cylinder(
        &Frame::WORLD,
        Length::from_mm(1.0),
        Length::from_mm(2.0),
        &doc,
    )
    .unwrap()
    .body;
    let wall = rod
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let twin = nurbs_twin_of(&rod, &[wall]).unwrap().body.edit();
    assert_eq!(rim(twin.face(wall).unwrap(), false), None);
}
