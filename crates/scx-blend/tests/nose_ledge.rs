// Written for solidcorex. Apache-2.0.
//! PF6133, PF6134: a round that ends on a half-round nose's top line ends on the nose's tangent
//! plane there, a flat ledge, not on the nose's cylinder carried on into the block.
//!
//! **The body.** A block `x` 0..100, `y` 0..40, `z` 0..40, less a notch `y` 0..10, `z` 20..40,
//! leaves a lip `y` 0..10, `z` 0..20 at the front. The first round, `r1`, rounds the lip's two
//! outer edges (`y` 0 at `z` 0 and at `z` 20). The second, `r2`, rounds the vertical edge
//! between the end cap `x = 100` and the notch wall `y = 10`, which ends at `z = 20` on the lip.
//!
//! **Truth.** The second round's section is the quarter-round corner of area `k r2²`
//! (`k = 1 - π/4`), swept along its edge from `z = 20` to `z = 40`, and its end is the plane
//! `z = 20`: the lip's top face with a strip left (`r1 < 10`), and the nose's tangent plane
//! along its top line where the first round uses the top up (`r1 = 10`). Below `z = 20`
//! there is no face of the body in the round's footprint (`y > 10`), so nothing ends the round
//! lower. Each first round takes `k r1²` from the lip's 100-long edges. So the volume is
//! `140000 - 200 k r1² - 20 k r2²` up to `r2 = 30`, the end cap's width past the wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_bodyq::PointClass;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, RegionId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `1 - π/4`: a quarter-round corner's section over the radius squared.
const K: f64 = 1.0 - PI / 4.0;

/// The notched block: its `(y, z)` outline swept along `x` from 0 to 100, the lip `t` thick
/// and `h` tall.
fn notched(t: f64, h: f64) -> Brep {
    let pts = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 40.0],
        [t, 40.0],
        [t, h],
        [0.0, h],
    ];
    let p = |k: usize| Point2::new(pts[k % pts.len()][0], pts[k % pts.len()][1]);
    swept(
        (0..pts.len())
            .map(|k| Segment::line(p(k), p(k + 1)))
            .collect(),
    )
}

/// The 10 by 20 lip drawn with its nose as one half-round arc about `(y, z) = (10, 10)`: the
/// same solid as [`notched`] with both outer edges rounded 10, its nose one face.
fn arc_nosed() -> Brep {
    let p = |y: f64, z: f64| Point2::new(y, z);
    swept(vec![
        Segment::line(p(10.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 40.0)),
        Segment::line(p(40.0, 40.0), p(10.0, 40.0)),
        Segment::line(p(10.0, 40.0), p(10.0, 20.0)),
        Segment::arc(p(10.0, 10.0), p(10.0, 20.0), p(10.0, 0.0), Sense::Forward),
    ])
}

/// The nose of one face (a sketch arc, row PF6137's control) ends on the same ledge: the same
/// solid as the two-face nose, the same end. Its r2 = 9 is PF6137's seam split.
#[test]
fn a_one_face_nose_ends_on_the_same_ledge() {
    let out = end_round(&arc_nosed(), 10.0, 20.0, 3.0).unwrap();
    assert_solid(&out, ledge(10.0, 20.0, 10.0, 3.0), REL, "arc nose r2 3");
}

/// The `(y, z)` outline `segs` swept along `x` from 0 to 100.
fn swept(segs: Vec<Segment>) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &frame, Span::new(mm(0.0), mm(100.0)), cx)
            .unwrap()
            .body
    })
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.min() + 0.5 * interval.length()) - p).length()
                }
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|m| m.done.body)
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

/// The lip `t` by `h` with its outer edges rounded by `r1` (none at 0).
fn lip(t: f64, h: f64, r1: f64) -> Brep {
    let b = notched(t, h);
    if r1 == 0.0 {
        return b;
    }
    let edges = [edge_at(&b, [50.0, 0.0, 0.0]), edge_at(&b, [50.0, 0.0, h])];
    round(&b, &edges, r1).unwrap_or_else(|e| panic!("r1 {r1}: {e}"))
}

/// The second round, of the end cap's edge on the notch wall `y = t`.
fn end_round(b: &Brep, t: f64, h: f64, r2: f64) -> Result<Brep, InsertError> {
    let e = edge_at(b, [100.0, t, 0.5 * (h + 40.0)]);
    round(b, &[e], r2)
}

/// Asserts `b` a clean solid at `Scope::Full` whose volume is `want` within `rel`.
fn assert_solid(b: &Brep, want: f64, rel: f64, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
    let v = vol(b);
    assert!(
        (v - want).abs() <= rel * want,
        "{what}: volume {v:.9} against {want:.9} ({:+.3e})",
        v - want
    );
}

/// The volume with a flat end at the lip's top: the notched block less `k r1²` along each of
/// the lip's two 100-long edges and `k r2²` along the end edge, `40 - h` long.
fn ledge(t: f64, h: f64, r1: f64, r2: f64) -> f64 {
    100.0 * (1600.0 - t * (40.0 - h)) - 200.0 * K * r1 * r1 - (40.0 - h) * K * r2 * r2
}

/// The relative volume tolerance: the bodies are analytic and their volume exact to rounding.
const REL: f64 = 1e-11;

/// The design, and sizes of the end round up to the end cap's width past the wall: the
/// ledge's volume, not the continued cylinder's (r2 9: 135353.911907, 6.396 mm³ less), and
/// built where the cylinder's end refused (r2 >= 10, row PF6134). The width itself, r2 = 30,
/// where the rail lands on the end cap's far edge, goes to the crease trim (row `BL36c`), which
/// reads its end faces as planes and still refuses the nose there (row PF6165).
#[test]
fn the_round_on_a_full_nose_ends_on_its_tangent_plane() {
    let nose = lip(10.0, 20.0, 10.0);
    for r2 in [3.0, 9.0, 9.99, 10.0, 12.0, 20.0, 25.0, 29.99] {
        let out = end_round(&nose, 10.0, 20.0, r2).unwrap_or_else(|e| panic!("r2 {r2}: {e}"));
        assert_solid(&out, ledge(10.0, 20.0, 10.0, r2), REL, &format!("r2 {r2}"));
    }
    // t2 1220zzLT's numbers for the design and the row's two gates
    assert!((ledge(10.0, 20.0, 10.0, 9.0) - 135_360.308_292_653).abs() < 1e-6);
    assert!((ledge(10.0, 20.0, 10.0, 12.0) - 135_089.909_979).abs() < 1e-6);
    assert!((ledge(10.0, 20.0, 10.0, 20.0) - 133_991.148_575).abs() < 1e-6);
}

/// The local check the volume alone could miss: at `y = 14` the round reaches `x ≈ 98.48`,
/// and the cylinder run on would have dipped to `z ≈ 19.17` there. Just under the ledge is
/// stock, just over it the round took.
#[test]
fn stock_under_the_ledge_is_kept() {
    let out = end_round(&lip(10.0, 20.0, 10.0), 10.0, 20.0, 9.0).unwrap();
    let class = |p: Point3| {
        scx_bodyq::classify_point(&out, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let solid = |c: PointClass| matches!(c, PointClass::In(r) if r != RegionId::OUTSIDE);
    assert!(
        solid(class(Point3::new(99.0, 14.0, 19.5))),
        "under the ledge"
    );
    assert!(
        !solid(class(Point3::new(99.0, 14.0, 20.5))),
        "over the ledge"
    );
}

/// One law either side of the full round: a lip rounded 9.99 keeps a strip of its top on the
/// plane `z = 20` and the round ends on it (both kernels), the full round ends on the same
/// plane; a first round past `h/2` does not fit the lip.
#[test]
fn the_same_end_either_side_of_the_full_round() {
    for r1 in [9.99, 10.0] {
        let out = end_round(&lip(10.0, 20.0, r1), 10.0, 20.0, 9.0).unwrap();
        assert_solid(&out, ledge(10.0, 20.0, r1, 9.0), REL, &format!("r1 {r1}"));
    }
    let b = notched(10.0, 20.0);
    let edges = [
        edge_at(&b, [50.0, 0.0, 0.0]),
        edge_at(&b, [50.0, 0.0, 20.0]),
    ];
    assert!(round(&b, &edges, 10.001).is_err(), "r1 10.001 fits");
}

/// Controls, each the ledge's law. A lip whose top the first round uses up while a strip of its
/// front is left (`r1 = t < h/2`): the round ends on the top round's tangent plane `z = h`. A
/// full front round under a strip of the top (`r1 = h/2 < t`): the cut by that strip, as
/// before. No first round: the cut by the lip's top, as before.
#[test]
fn controls_end_on_the_lip_s_top_plane() {
    for (t, h, r1) in [(10.0, 30.0, 10.0), (15.0, 20.0, 10.0), (10.0, 20.0, 0.0)] {
        let base = lip(t, h, r1);
        let sizes: &[f64] = if r1 == 0.0 {
            &[3.0, 9.0, 12.0, 20.0, 30.0]
        } else {
            &[3.0, 9.0]
        };
        for &r2 in sizes {
            let out = end_round(&base, t, h, r2)
                .unwrap_or_else(|e| panic!("t {t} h {h} r1 {r1} r2 {r2}: {e}"));
            let what = format!("t {t} h {h} r1 {r1} r2 {r2}");
            assert_solid(&out, ledge(t, h, r1, r2), REL, &what);
        }
    }
}
