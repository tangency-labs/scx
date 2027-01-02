// Written for solidcorex. Apache-2.0.
//! A boss or a cut standing in a round's band is kept (row `PT202`, the pin's
//! `keep_features.rs`, the SolidCraft fork's WR-703): the pin's
//! `fork_eb883ad_keep_features.rs` and `issue_2370_keep_features_band_clear_of_boss.rs`, on
//! their closed forms.
//!
//! A 40 x 30 x 20 block, its front top edge (y = 0, z = 20) rounded r 8, with a feature about
//! (20, 4) on the top: the round's band on the top runs y 0..8, so a footprint 2..6 lies in it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, InsertError, KeepError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, RegionId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// How far a volume may lie from its closed form, relative: the pin's `CLOSED_FORM_REL`.
const CLOSED_FORM_REL: f64 = 1e-9;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o` with z along `z`.
fn at(o: [f64; 3], z: [f64; 3]) -> Frame {
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = if z.x.abs() < 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(&at(o, UP), size.map(mm), &doc).unwrap().body
}

fn cylinder(o: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let doc = Document::default();
    made::cylinder(&at(o, axis), mm(r), mm(h), &doc)
        .unwrap()
        .body
}

fn cone(o: [f64; 3], r0: f64, r1: f64, h: f64) -> Brep {
    let doc = Document::default();
    made::cone(&at(o, UP), [mm(r0), mm(r1)], mm(h), &doc)
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    boolean(a, b, op, &mut plain.cx(&doc)).unwrap().body
}

/// The 40 x 30 x 20 block.
fn the_block() -> Brep {
    block([0.0; 3], [40.0, 30.0, 20.0])
}

/// The edge whose middle is `q`, within 0.1.
fn pick(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()) - q).length() < 0.1
        })
        .expect("an edge there")
        .id()
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut plain.cx(&doc))
}

fn volume_of(b: &Brep) -> f64 {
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

/// `b` is a solid that checks clean.
fn sound(b: &Brep) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

/// The front top edge of `body` rounded r: one sound solid, the same twice; its volume and
/// face count.
fn rounded(body: &Brep, r: f64) -> Result<(f64, usize), InsertError> {
    let e = pick(body, [20.0, 0.0, 20.0]);
    let out = round(body, vec![e], r)?.done.body;
    sound(&out);
    let again = round(body, vec![e], r).unwrap().done.body;
    assert_eq!(
        format!(
            "{:?}",
            again
                .faces()
                .map(scx_brep::Face::surface)
                .collect::<Vec<_>>()
        ),
        format!(
            "{:?}",
            out.faces().map(scx_brep::Face::surface).collect::<Vec<_>>()
        ),
        "not deterministic"
    );
    Ok((volume_of(&out), out.faces().count()))
}

fn assert_near_closed_form(v: f64, want: f64) {
    assert!(
        (v - want).abs() <= CLOSED_FORM_REL * want,
        "volume {v:.17}, closed form {want:.17}"
    );
}

pub(crate) fn spandrel(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

/// The block less its round r, with the cylinder boss's 20 pi on it or the hole's 20 pi out.
fn featured_rounded(boss: bool, r: f64) -> f64 {
    24000.0 - 40.0 * spandrel(r) + if boss { 20.0 * PI } else { -20.0 * PI }
}

/// The block less its round r 8, with no feature.
fn rounded_r8() -> f64 {
    24000.0 - 40.0 * spandrel(8.0)
}

/// The column between the top and the round r 8 under the footprint r 2 about (20, 4): the
/// round's surface is z = 12 + sqrt(64 - (8 - y)^2), so the column's depth at y is
/// 8 - sqrt(64 - (8 - y)^2); with y = 4 + 2 sin t the chord's width is 4 cos t. Simpson's rule
/// over t, 4000 spans (the pin's figure).
fn column_under_footprint() -> f64 {
    let f = |t: f64| {
        let y = 4.0 + 2.0 * fmath::sin(t);
        8.0 * fmath::cos(t) * fmath::cos(t) * (8.0 - (64.0 - (8.0 - y) * (8.0 - y)).sqrt())
    };
    simpson(f, -PI / 2.0, PI / 2.0, 4000)
}

/// What the round r 8 would take from inside a cone boss's own side carried on below its foot, a
/// circle of r 2 about y 4, the side `slope` wider for each 1 down (row `PF6778`, Brett D113).
fn cone_below_footprint(slope: f64) -> f64 {
    crate::sc::kept_below(true, 8.0, |t, y| {
        let r = (2.0 + slope * t).max(1e-12);
        crate::sc::ellipse_within(4.0, [r, r], y)
    })
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, spans: u32) -> f64 {
    let h = (b - a) / f64::from(spans);
    let inner: f64 = (1..spans)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// The round r 8's surface over the prisms' footprint 2 <= y <= 6: with u = 8 - y,
/// `[u sqrt(64 - u^2) / 2 + 32 asin(u / 8)]` from 2 to 6, the area between z = 12 and the
/// round, less 4 x 12.
fn round_over_prism() -> f64 {
    let f = |u: f64| 0.5 * u * (64.0 - u * u).sqrt() + 32.0 * fmath::asin(u / 8.0);
    48.0 + f(6.0) - f(2.0)
}

fn frustum(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

/// The cone pit's void left under the round r 8 (the pin's `cone_pit_void`): its slice at
/// height z (radius 1 + (z - 15) / 5.5 about y = 4) holds void only for
/// y <= 8 - sqrt(64 - (z - 12)^2), a circular segment, integrated over z, split where that
/// line enters and leaves the disc.
fn cone_pit_void() -> f64 {
    let radius = |z: f64| 1.0 + (z - 15.0) / 5.5;
    let front = |z: f64| 8.0 - (64.0 - (z - 12.0) * (z - 12.0)).max(0.0).sqrt();
    let segment = |z: f64| {
        let (r, d) = (radius(z), front(z) - 4.0);
        if d <= -r {
            PI * r * r
        } else if d >= r {
            0.0
        } else {
            r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
        }
    };
    let crossing = |g: &dyn Fn(f64) -> f64| {
        let (mut lo, mut hi) = (15.0, 20.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (g(mid) > 0.0) == (g(lo) > 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let enters = crossing(&|z| front(z) - 4.0 + radius(z));
    let leaves = crossing(&|z| front(z) - 4.0 - radius(z));
    simpson(segment, 15.0, enters, 20000) + simpson(segment, enters, leaves, 20000)
}

fn with(feature: &Brep, how: BooleanOp) -> Brep {
    op(&the_block(), feature, how)
}

fn cylinder_boss() -> Brep {
    with(&cylinder([20.0, 4.0, 20.0], UP, 2.0, 5.0), BooleanOp::Union)
}

fn cylinder_hole() -> Brep {
    with(
        &cylinder([20.0, 4.0, 15.0], UP, 2.0, 6.0),
        BooleanOp::Subtract,
    )
}

#[test]
fn the_boss_in_the_band_is_kept() {
    let (v, n) = rounded(&cylinder_boss(), 8.0).unwrap();
    assert_near_closed_form(v, featured_rounded(true, 8.0) + column_under_footprint());
    assert_eq!(n, 9);
}

/// The pin's `the_boss_under_the_block_in_the_band_is_kept` (#33974, solidcore#3741): the boss
/// in the band mirrored under the block, whose bottom face's plane normal may point into it.
#[test]
fn the_boss_under_the_block_in_the_band_is_kept() {
    let body = with(&cylinder([20.0, 4.0, -5.0], UP, 2.0, 5.0), BooleanOp::Union);
    let e = pick(&body, [20.0, 0.0, 0.0]);
    let out = round(&body, vec![e], 8.0).unwrap().done.body;
    sound(&out);
    assert_near_closed_form(
        volume_of(&out),
        featured_rounded(true, 8.0) + column_under_footprint(),
    );
    assert_eq!(out.faces().count(), 9);
}

#[test]
fn the_hole_in_the_band_is_kept() {
    let (v, n) = rounded(&cylinder_hole(), 8.0).unwrap();
    assert_near_closed_form(v, featured_rounded(false, 8.0) + column_under_footprint());
    assert_eq!(n, 9);
}

/// Row `PF8157`: the boss and the hole in the band are kept on the block's NURBS twin as on its
/// planes, whatever the section: a net proved a plane is read as that.
#[test]
fn a_feature_in_the_band_is_kept_on_the_nets_of_the_block() {
    let curvature = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    for (boss, body) in [(true, cylinder_boss()), (false, cylinder_hole())] {
        let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for section in [Section::Circle, Section::Chord, curvature] {
            let [plane, net] = [&body, &net].map(|b| {
                let doc = Document::default();
                let mut plain = PlainCx::new();
                let ask = BlendAsk {
                    edges: vec![pick(b, [20.0, 0.0, 20.0])],
                    size: Size::Radius(mm(8.0)),
                    section,
                };
                let out = blend(b, &[ask], &mut plain.cx(&doc))
                    .unwrap_or_else(|e| panic!("boss {boss}, {section}: {e:?}"))
                    .done
                    .body;
                sound(&out);
                volume_of(&out)
            });
            assert!(
                (plane - net).abs() < 1e-5,
                "boss {boss}, {section}: {net} on nets, {plane} on planes"
            );
            if matches!(section, Section::Circle) {
                let want = featured_rounded(boss, 8.0) + column_under_footprint();
                assert!((net - want).abs() < 1e-5, "boss {boss}: {net} for {want}");
            }
        }
    }
}

#[test]
fn a_band_short_of_the_feature_leaves_it() {
    for (boss, body) in [(true, cylinder_boss()), (false, cylinder_hole())] {
        let (v, n) = rounded(&body, 1.9).unwrap();
        assert_near_closed_form(v, featured_rounded(boss, 1.9));
        assert_eq!(n, 9);
    }
}

#[test]
fn prisms_are_kept() {
    let under = round_over_prism();
    let boss = with(&block([18.0, 2.0, 20.0], [4.0, 4.0, 5.0]), BooleanOp::Union);
    let (v, n) = rounded(&boss, 8.0).unwrap();
    assert_near_closed_form(v, rounded_r8() + 4.0 * (25.0 * 4.0 - under));
    assert_eq!(n, 12);
    let pocket = with(
        &block([18.0, 2.0, 15.0], [4.0, 4.0, 6.0]),
        BooleanOp::Subtract,
    );
    let (v, n) = rounded(&pocket, 8.0).unwrap();
    assert_near_closed_form(v, rounded_r8() - 4.0 * (under - 15.0 * 4.0));
    assert_eq!(n, 12);
}

#[test]
fn cones_are_kept() {
    let boss = with(&cone([20.0, 4.0, 20.0], 2.0, 1.0, 5.0), BooleanOp::Union);
    let (v, n) = rounded(&boss, 8.0).unwrap();
    assert_near_closed_form(
        v,
        rounded_r8() + frustum(2.0, 1.0, 5.0) + cone_below_footprint(0.2),
    );
    // row PF6778: the cone goes on below its foot as one face (the pin goes straight down there:
    // 11 faces, and 14.714 left for 18.62)
    assert_eq!(n, 9);
    let pit = with(&cone([20.0, 4.0, 15.0], 1.0, 2.0, 5.5), BooleanOp::Subtract);
    let (v, n) = rounded(&pit, 8.0).unwrap();
    assert_near_closed_form(v, rounded_r8() - cone_pit_void());
    assert_eq!(n, 9);
}

/// A boss leaning 19, 30 and 45 degrees: each kept, its own side carried on down to the round
/// and, where it widens past the block's front, clipped there (row PF6778). The pin keeps 19 on
/// its footprint's column (14.714 left for 25.46) and refuses 30 and 45, past its fillet's
/// angular tolerance.
#[test]
fn a_leaning_boss_is_kept_at_any_lean() {
    for h in [2.9, 1.732, 1.0] {
        let boss = with(&cone([20.0, 4.0, 20.0], 2.0, 1.0, h), BooleanOp::Union);
        let (v, n) = rounded(&boss, 8.0).unwrap();
        assert_near_closed_form(
            v,
            rounded_r8() + frustum(2.0, 1.0, h) + cone_below_footprint(1.0 / h),
        );
        assert_eq!(n, 9, "lean of height {h}");
    }
}

/// A boss widening away from the top (a cone r 2 at its foot, 2.5, 3 and 4.5 at its top 5
/// up: walls leaning out 5.7, 11.3 and 26.6 degrees) is kept whole, its own side carried on
/// down to the round (row PF6778: 13.37, 12.25 and 9.77 left). The pin keeps 2.5 and 3 on the
/// column straight under the footprint (14.714 left: pin probe 23545.182453612 and
/// 23564.817407697, 11 faces) and refuses 4.5 (`WallsNotUpright`), past its fillet's angular
/// tolerance.
#[test]
fn a_widening_boss_is_kept_whole_on_its_own_side() {
    for top in [2.5, 3.0, 4.5] {
        let boss = with(&cone([20.0, 4.0, 20.0], 2.0, top, 5.0), BooleanOp::Union);
        let (v, n) = rounded(&boss, 8.0).unwrap();
        assert_near_closed_form(
            v,
            rounded_r8() + frustum(2.0, top, 5.0) + cone_below_footprint((2.0 - top) / 5.0),
        );
        assert_eq!(n, 9, "top {top}");
    }
}

/// A box boss astride the round's contact line (y 6..10, the band 0..8) is kept as a boss in
/// the band is: whole on the column under its footprint, its front wall carried down to the
/// round (12 faces): the block less its round, the boss's 80, and the column between the
/// round and the top over y 6..8, `4 int_0^2 (8 - sqrt(64 - u^2)) du` (row PF5551, t2's
/// review 1218zl; supersedes the 12-06 PF1559 ruling, which left the boss standing over the
/// round with 0.673 under its footprint taken off, 13 faces, and only where the boss covered
/// the edge's middle). The pin at 6ead6f50ca builds the same (23531.292358869618, 12 faces,
/// at the boss's every position; it refused it earlier, `TooLarge` 5.99, docs/12
/// `cliff-overflow-round-into-wall-refused`).
#[test]
fn a_boss_astride_the_contact_line_stands_whole_on_its_column() {
    let boss = with(&block([18.0, 6.0, 20.0], [4.0, 4.0, 5.0]), BooleanOp::Union);
    let (v, n) = rounded(&boss, 8.0).unwrap();
    let f = |u: f64| 0.5 * u * (64.0 - u * u).sqrt() + 32.0 * fmath::asin(u / 8.0);
    assert_near_closed_form(v, rounded_r8() + 80.0 + 4.0 * (16.0 - f(2.0)));
    assert_eq!(n, 12);
}

/// A pocket astride the contact line: the blend as it was builds the pin's figure (its cliff
/// overflow, 23371.292358869621, 12 faces).
#[test]
fn a_pocket_astride_the_contact_line_matches_the_pin() {
    let pocket = with(
        &block([18.0, 6.0, 15.0], [4.0, 4.0, 6.0]),
        BooleanOp::Subtract,
    );
    let (v, n) = rounded(&pocket, 8.0).unwrap();
    assert!((v - 23371.292358869621).abs() <= 1e-9 * v, "volume {v:.17}");
    assert_eq!(n, 12);
}

/// A pocket and a boss in one round's band, each as `prisms_are_kept` keeps it alone:
/// together they keep the same volumes (the pin's `walls_are_read_from_one_copy_per_body`).
#[test]
fn a_pocket_and_a_boss_in_one_band_are_kept() {
    let pocket = block([8.0, 2.0, 15.0], [4.0, 4.0, 6.0]);
    let b = op(&the_block(), &pocket, BooleanOp::Subtract);
    let boss = block([28.0, 2.0, 20.0], [4.0, 4.0, 5.0]);
    let b = op(&b, &boss, BooleanOp::Union);
    let (v, n) = rounded(&b, 8.0).unwrap();
    let under = round_over_prism();
    let want = rounded_r8() + 4.0 * (25.0 * 4.0 - under) - 4.0 * (under - 15.0 * 4.0);
    assert_near_closed_form(v, want);
    assert_eq!(n, 17);
}

/// A 20 x 10 cylinder, its top rim rounded r 1.5, with a boss on the top (the pin's
/// `rounded_rim_with_boss`): one sound solid of 6 faces, 8 edges, 5 vertices; its volume and
/// the round's take (the spandrel revolved about its centroid, Pappus).
fn rounded_rim_with_boss(boss: &Brep) -> (f64, f64) {
    let b = op(&cylinder([0.0; 3], UP, 20.0, 10.0), boss, BooleanOp::Union);
    let e = pick_on_rim(&b, 20.0, 10.0);
    let out = round(&b, vec![e], 1.5).unwrap().done.body;
    sound(&out);
    assert_eq!(
        (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ),
        (6, 8, 5)
    );
    let r = 1.5;
    let centroid = 20.0 - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    (volume_of(&out), 2.0 * PI * centroid * spandrel(r))
}

/// The circular edge of radius `r` about the z axis at height `z`.
fn pick_on_rim(b: &Brep, r: f64, z: f64) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            ((p.x * p.x + p.y * p.y).sqrt() - r).abs() < 1e-6 && (p.z - z).abs() < 1e-6
        })
        .expect("the rim")
        .id()
}

#[test]
fn a_leaning_boss_clear_of_a_rim_round_is_left_alone() {
    let (v, taken) = rounded_rim_with_boss(&cone([8.0, 0.0, 10.0], 3.0, 1.5, 4.0));
    let want = PI * 400.0 * 10.0 + frustum(3.0, 1.5, 4.0) - taken;
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

#[test]
fn an_upright_boss_clear_of_a_rim_round_is_left_alone() {
    let (v, taken) = rounded_rim_with_boss(&cylinder([8.0, 0.0, 10.0], UP, 3.0, 4.0));
    let want = PI * 400.0 * 10.0 + PI * 9.0 * 4.0 - taken;
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

/// A leaning boss standing partly on a rim round's band (the ring r 18.5 to 20; the boss's
/// base r 2 about (17, 0), out to 19): the rail on the top leaves it across the boss's foot,
/// an edge concave there, into the boss (the pin's `RoundIntoMaterial`, PF1375). Refused as the
/// pin refuses it, naming the largest radius whose rail stays on the top: the ball touching
/// the rim's cylinder and the top at the foot's farthest point (19, 0), radius 1, less the fit
/// margin. At that size the round passes the boss by: a sound solid of 6 faces, the cylinder
/// less its round plus the frustum. (Before PF1375 the round was built r 1.5 as if the boss
/// were not there, the boss's foot left hanging over it: not the round asked.)
#[test]
fn a_leaning_boss_on_a_rim_round_is_refused_naming_the_fit() {
    let b = op(
        &cylinder([0.0; 3], UP, 20.0, 10.0),
        &cone([17.0, 0.0, 10.0], 2.0, 1.0, 4.0),
        BooleanOp::Union,
    );
    let e = pick_on_rim(&b, 20.0, 10.0);
    let Err(InsertError::TooLarge { edge, fits, .. }) = round(&b, vec![e], 1.5) else {
        panic!("not refused as too large");
    };
    assert_eq!(edge, e);
    assert!(fits > 0.98 && fits < 1.0, "{fits}");
    let out = round(&b, vec![e], fits).unwrap().done.body;
    sound(&out);
    assert_eq!(out.faces().count(), 6);
    let r = fits;
    let centroid = 20.0 - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = PI * 400.0 * 10.0 + frustum(2.0, 1.0, 4.0) - 2.0 * PI * centroid * spandrel(r);
    let v = volume_of(&out);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

/// One round r 1 on two chains that share no face (pin #22144): the block's front top edge,
/// clear of a boss r 2 at (20, 15), and the bottom rim of a blind hole r 1.5 under that boss.
/// The boss is in neither band; the one round is the two closed forms.
fn assert_two_chains_on_their_closed_forms(boss: &Brep, boss_volume: f64) {
    let b = op(&the_block(), boss, BooleanOp::Union);
    let hole = cylinder([20.0, 15.0, -1.0], UP, 1.5, 7.0);
    let b = op(&b, &hole, BooleanOp::Subtract);
    let edges = vec![
        pick(&b, [20.0, 0.0, 20.0]),
        pick_on_rim_about(&b, [20.0, 15.0], 1.5, 0.0),
    ];
    let out = round(&b, edges, 1.0)
        .expect("two chains clear of each other and of the boss")
        .done
        .body;
    sound(&out);
    assert_eq!(out.faces().count(), 12);
    let (a, r) = (1.5, 1.0);
    let centroid = a + r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want =
        24000.0 + boss_volume - 13.5 * PI - 40.0 * spandrel(r) - 2.0 * PI * centroid * spandrel(r);
    let v = volume_of(&out);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

/// The circular edge of radius `r` about the vertical through `c` at height `z`.
fn pick_on_rim_about(b: &Brep, c: [f64; 2], r: f64, z: f64) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (fmath::hypot(p.x - c[0], p.y - c[1]) - r).abs() < 1e-6 && (p.z - z).abs() < 1e-6
        })
        .expect("the rim")
        .id()
}

#[test]
fn a_boss_beside_one_chain_is_not_reached_by_another_chain_s_round() {
    assert_two_chains_on_their_closed_forms(&cylinder([20.0, 15.0, 20.0], UP, 2.0, 5.0), 20.0 * PI);
}

#[test]
fn a_leaning_boss_beside_one_chain_is_not_reached_by_another_chain_s_round() {
    assert_two_chains_on_their_closed_forms(
        &cone([20.0, 15.0, 20.0], 2.0, 1.0, 1.0),
        frustum(2.0, 1.0, 1.0),
    );
}

/// A hole r 5 drilled across a cylinder r 20, 60 tall, at mid-height, one rim rounded r 2.
/// The other rim is an inner loop of the face the round rolls on, a cut whose wall the round
/// rolls on too: the body is a sound solid of 5 faces and the pin's volume (SolidCraft's
/// measured 72235.52478404697, to 1e-6).
#[test]
fn a_cut_whose_wall_the_round_rolls_on_is_left_alone() {
    let body = cylinder([0.0; 3], UP, 20.0, 60.0);
    let drill = cylinder([0.0, -25.0, 30.0], [0.0, 1.0, 0.0], 5.0, 50.0);
    let b = op(&body, &drill, BooleanOp::Subtract);
    let e = b
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            p.y > 0.0 && (fmath::hypot(p.x, p.z - 30.0) - 5.0).abs() < 1e-6
        })
        .expect("the near rim")
        .id();
    let out = round(&b, vec![e], 2.0).unwrap().done.body;
    sound(&out);
    let v = volume_of(&out);
    let want = 72235.52478404697;
    assert!((v - want).abs() <= 1e-6 * want, "volume {v}, want {want}");
    assert_eq!(out.faces().count(), 5);
}

/// #2370: a 30 x 20 x 8 block with a boss r 6 about (10, 10) standing to z 20, its front top
/// edge rounded r 3: the band runs y 0..3, the boss's footprint y 4..16. With and without a
/// through hole r 2.5 about (20, 10). One sound solid of the closed form's volume.
#[test]
fn a_band_clear_of_a_boss_leaves_it() {
    for hole in [false, true] {
        let b = op(
            &block([0.0; 3], [30.0, 20.0, 8.0]),
            &cylinder([10.0, 10.0, 0.0], UP, 6.0, 20.0),
            BooleanOp::Union,
        );
        let b = if hole {
            op(
                &b,
                &cylinder([20.0, 10.0, -1.0], UP, 2.5, 10.0),
                BooleanOp::Subtract,
            )
        } else {
            b
        };
        let e = pick(&b, [15.0, 0.0, 8.0]);
        let out = round(&b, vec![e], 3.0).unwrap().done.body;
        sound(&out);
        let bore = if hole { PI * 6.25 * 8.0 } else { 0.0 };
        let want = 4800.0 - spandrel(3.0) * 30.0 + PI * 36.0 * 12.0 - bore;
        let v = volume_of(&out);
        assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
    }
}

/// A 20 x 10 cylinder, its top rim rounded r 3, with a feature on the top inside the ring
/// r 17..20 the round takes (PF1076, a rim round; the pin keeps a hole there but loses its
/// void, `bug:kept-hole-in-rim-band-loses-void`, and refuses a boss as `RoundNotSewn`): one
/// sound solid, the same twice; its volume and face count.
fn rim_rounded_with(feature: &Brep, how: BooleanOp) -> (f64, usize) {
    let b = op(&cylinder([0.0; 3], UP, 20.0, 10.0), feature, how);
    let e = pick_on_rim(&b, 20.0, 10.0);
    let out = round(&b, vec![e], 3.0).unwrap().done.body;
    sound(&out);
    let again = round(&b, vec![e], 3.0).unwrap().done.body;
    assert_eq!(volume_of(&again), volume_of(&out));
    (volume_of(&out), out.faces().count())
}

/// The cylinder less its rim round r 3: the spandrel revolved about its centroid (Pappus).
fn rim_rounded_r3() -> f64 {
    let r = 3.0;
    let centroid = 20.0 - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    PI * 400.0 * 10.0 - 2.0 * PI * centroid * spandrel(r)
}

/// The depth of the rim round r 3 below the top at distance `rho` from the axis: the round's
/// surface is z = 7 + sqrt(9 - (rho - 17)^2).
fn rim_depth(rho: f64) -> f64 {
    3.0 - (9.0 - (rho - 17.0) * (rho - 17.0)).sqrt()
}

/// The column between the top and the rim round under the disc r 0.5 about (18.5, 0), in the
/// disc's polar coordinates, Simpson's rule 400 x 400 spans.
fn rim_column_under_disc() -> f64 {
    simpson(
        |s| {
            s * simpson(
                |t| {
                    let (x, y) = (18.5 + s * fmath::cos(t), s * fmath::sin(t));
                    rim_depth((x * x + y * y).sqrt())
                },
                0.0,
                2.0 * PI,
                400,
            )
        },
        0.0,
        0.5,
        400,
    )
}

/// What the rim round r 3 would take from inside the cone boss on that disc carried on below it,
/// 1 in 8 wider for each 1 down (row PF6778): at each depth the cone's disc about 18.5 less the
/// part of it within the round's circle there, the lens of two circles.
fn rim_cone_below_disc() -> f64 {
    let past = |t: f64, big: f64| {
        let (c, r) = (18.5, 0.5 + t / 8.0);
        if big <= c - r {
            return PI * r * r;
        }
        if big >= c + r {
            return 0.0;
        }
        let near = (c * c + r * r - big * big) / (2.0 * c);
        let far = c - near;
        let part = |r: f64, d: f64| r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt();
        PI * r * r - part(r, near) - part(big, far)
    };
    simpson(
        |s| {
            let t = 3.0 * (1.0 - fmath::cos(s));
            3.0 * fmath::sin(s) * past(t, 17.0 + 3.0 * fmath::sin(s))
        },
        0.0,
        PI / 2.0,
        40_000,
    )
}

/// The same column under the square 18..19 x -0.5..0.5.
fn rim_column_under_square() -> f64 {
    simpson(
        |x| simpson(|y| rim_depth((x * x + y * y).sqrt()), -0.5, 0.5, 400),
        18.0,
        19.0,
        400,
    )
}

#[test]
fn a_hole_in_a_rim_round_s_band_is_kept() {
    let hole = cylinder([18.5, 0.0, 8.0], UP, 0.5, 3.0);
    let (v, faces) = rim_rounded_with(&hole, BooleanOp::Subtract);
    println!("rim hole: volume {v:.17}, faces {faces}");
    // the hole 2 deep less the column the round takes over it
    assert_near_closed_form(
        v,
        rim_rounded_r3() - (PI * 0.25 * 2.0 - rim_column_under_disc()),
    );
    assert_eq!(faces, 6);
}

#[test]
fn bosses_in_a_rim_round_s_band_are_kept() {
    let boss = cylinder([18.5, 0.0, 10.0], UP, 0.5, 2.0);
    let (v, faces) = rim_rounded_with(&boss, BooleanOp::Union);
    println!("rim boss: volume {v:.17}, faces {faces}");
    assert_near_closed_form(
        v,
        rim_rounded_r3() + PI * 0.25 * 2.0 + rim_column_under_disc(),
    );
    assert_eq!(faces, 6);
    let boss = cone([18.5, 0.0, 10.0], 0.5, 0.25, 2.0);
    let (v, faces) = rim_rounded_with(&boss, BooleanOp::Union);
    println!("rim cone boss: volume {v:.17}, faces {faces}");
    assert_near_closed_form(
        v,
        rim_rounded_r3() + frustum(0.5, 0.25, 2.0) + rim_cone_below_disc(),
    );
    assert_eq!(faces, 6);
    let boss = block([18.0, -0.5, 10.0], [1.0, 1.0, 2.0]);
    let (v, faces) = rim_rounded_with(&boss, BooleanOp::Union);
    println!("rim box boss: volume {v:.17}, faces {faces}");
    assert_near_closed_form(v, rim_rounded_r3() + 2.0 + rim_column_under_square());
    assert_eq!(faces, 9);
}

/// The 40 x 30 x 20 block with a step 40 x 10 x 10 on its front half, the concave edge at its
/// foot (y = 10, z = 20) rounded r 3 with a feature on the top inside the strip y 10..13 the
/// round fills (PF1076, a concave edge): its volume and face count, or the refusal.
fn step_rounded_with(feature: &Brep, how: BooleanOp) -> Result<(f64, usize), InsertError> {
    let step = op(
        &the_block(),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 10.0]),
        BooleanOp::Union,
    );
    let b = op(&step, feature, how);
    let e = pick(&b, [20.0, 10.0, 20.0]);
    let out = round(&b, vec![e], 3.0)?.done.body;
    sound(&out);
    let again = round(&b, vec![e], 3.0).unwrap().done.body;
    assert_eq!(volume_of(&again), volume_of(&out));
    Ok((volume_of(&out), out.faces().count()))
}

/// The concave round r 3's material over the disc r 0.5 about (20, 12): the round's surface
/// is z = 23 - sqrt(9 - (13 - y)^2), in the disc's polar coordinates, Simpson's rule.
pub(crate) fn fill_over_disc() -> f64 {
    simpson(
        |s| {
            s * simpson(
                |t| {
                    let u = 13.0 - (12.0 + s * fmath::sin(t));
                    3.0 - (9.0 - u * u).sqrt()
                },
                0.0,
                2.0 * PI,
                400,
            )
        },
        0.0,
        0.5,
        400,
    )
}

/// A boss in a concave round's band stands through the round: the step, the round's fill and
/// the boss above it. The pin's figure is the step and its fill alone (the boss is lost; a
/// concave round only adds material; `bug:concave-band-boss-lost`).
#[test]
fn a_boss_in_a_concave_round_s_band_stands_through_it() {
    let boss = cylinder([20.0, 12.0, 20.0], UP, 0.5, 2.0);
    let (v, faces) = step_rounded_with(&boss, BooleanOp::Union).unwrap();
    println!("concave boss: volume {v:.17}, faces {faces}");
    let want = 28000.0 + 40.0 * spandrel(3.0) + PI * 0.25 * 2.0 - fill_over_disc();
    assert_near_closed_form(v, want);
    assert_eq!(faces, 11);
}

/// The concave round r 3's material inside the column of height `top` over the disc r 0.5
/// about (20, `c`): with the fill's height over the top `h(y) = 3 - sqrt(9 - (13 - y)^2)`,
/// the integral of `min(top, h)` over the disc. With `y = c + 0.5 sin(phi)` the disc's chord
/// is `cos(phi)` and the integrand `0.5 cos(phi)^2 min(top, h(y))` is smooth on each side of
/// the kink where `h = top`, so Simpson's rule on each side is exact to rounding.
fn fill_in_column(c: f64, top: f64) -> f64 {
    let g = |phi: f64| {
        let y = c + 0.5 * fmath::sin(phi);
        let u = 13.0 - y;
        let h = 3.0 - (9.0 - u * u).sqrt();
        0.5 * fmath::cos(phi) * fmath::cos(phi) * h.min(top)
    };
    let (lo, hi) = (-PI / 2.0, PI / 2.0);
    let kink = 13.0 - (9.0 - (3.0 - top) * (3.0 - top)).sqrt();
    let s = (kink - c) / 0.5;
    if top < 3.0 && s.abs() < 1.0 {
        let k = fmath::asin(s);
        simpson(g, lo, k, 2000) + simpson(g, k, hi, 2000)
    } else {
        simpson(g, lo, hi, 2000)
    }
}

/// A blind hole under a concave round's fill stays open up through it, as a hole through the body
/// does (row `PF7469`; until then refused as sealed, ruled 12-05): the step, its fill less the
/// fill over the hole's disc, and the hole's 2 of depth. Solidcore's kernel fills it in
/// (`bug:concave-fill-hole-filled`).
#[test]
fn a_blind_hole_in_a_concave_round_s_band_stays_open_through_the_fill() {
    let hole = cylinder([20.0, 12.0, 18.0], UP, 0.5, 3.0);
    let (v, faces) = step_rounded_with(&hole, BooleanOp::Subtract).unwrap();
    let want = 28000.0 + 40.0 * spandrel(3.0) - PI * 0.25 * 2.0 - fill_over_disc();
    assert_near_closed_form(v, want);
    assert_eq!(faces, 11);
}

/// A drilled hole, its point a cone below its upright side, stays open the same way: the void is
/// the hole's own, the point included.
#[test]
fn a_drilled_hole_in_a_concave_round_s_band_keeps_its_point() {
    let drill = op(
        &cylinder([20.0, 12.0, 18.0], UP, 0.5, 3.0),
        &cone([20.0, 12.0, 17.5], 0.0, 0.5, 0.5),
        BooleanOp::Union,
    );
    let (v, faces) = step_rounded_with(&drill, BooleanOp::Subtract).unwrap();
    let void = PI * 0.25 * 2.0 + PI * 0.25 * 0.5 / 3.0;
    let want = 28000.0 + 40.0 * spandrel(3.0) - void - fill_over_disc();
    assert_near_closed_form(v, want);
    assert_eq!(faces, 11);
}

/// A hole wider below its mouth (radius 0.5 for 1, then 0.9 for 1) keeps all of its void.
#[test]
fn an_undercut_hole_in_a_concave_round_s_band_keeps_its_void() {
    let hole = op(
        &cylinder([20.0, 12.0, 18.0], UP, 0.5, 3.0),
        &cylinder([20.0, 12.0, 18.0], UP, 0.9, 1.0),
        BooleanOp::Union,
    );
    let (v, faces) = step_rounded_with(&hole, BooleanOp::Subtract).unwrap();
    let void = PI * 0.25 + PI * 0.81;
    let want = 28000.0 + 40.0 * spandrel(3.0) - void - fill_over_disc();
    assert_near_closed_form(v, want);
    assert_eq!(faces, 13);
}

/// A drilled hole and an undercut one under the same fill, whichever comes first along the edge
/// and whichever was cut first, each keep all of their void.
#[test]
fn a_drilled_hole_beside_an_undercut_one_in_a_concave_round_s_band_both_keep_their_voids() {
    let drill = |x: f64| {
        op(
            &cylinder([x, 12.0, 18.0], UP, 0.5, 3.0),
            &cone([x, 12.0, 17.5], 0.0, 0.5, 0.5),
            BooleanOp::Union,
        )
    };
    let undercut = |x: f64| {
        op(
            &cylinder([x, 12.0, 18.0], UP, 0.5, 3.0),
            &cylinder([x, 12.0, 18.0], UP, 0.9, 1.0),
            BooleanOp::Union,
        )
    };
    let void = PI * 0.25 * 2.0 + PI * 0.25 * 0.5 / 3.0 + PI * 0.25 + PI * 0.81;
    // `fill_over_disc` is the same all along the edge
    let want = 28000.0 + 40.0 * spandrel(3.0) - void - 2.0 * fill_over_disc();
    for both in [
        op(&drill(18.0), &undercut(22.0), BooleanOp::Union),
        op(&undercut(18.0), &drill(22.0), BooleanOp::Union),
        op(&undercut(22.0), &drill(18.0), BooleanOp::Union),
    ] {
        let (v, faces) = step_rounded_with(&both, BooleanOp::Subtract).unwrap();
        assert_near_closed_form(v, want);
        // the round's 9, the drill's side and point, the undercut's two sides, ledge and floor
        assert_eq!(faces, 15);
    }
}

/// A blind hole that tapers below its mouth (radius 0.5 there, 0.3 at its floor 2 down) goes
/// straight up from the mouth through the fill, not on along its own walls.
#[test]
fn a_tapered_hole_in_a_concave_round_s_band_goes_straight_up_from_its_mouth() {
    let hole = cone([20.0, 12.0, 18.0], 0.3, 0.6, 3.0);
    let (v, faces) = step_rounded_with(&hole, BooleanOp::Subtract).unwrap();
    let want = 28000.0 + 40.0 * spandrel(3.0) - frustum(0.5, 0.3, 2.0) - fill_over_disc();
    assert_near_closed_form(v, want);
    // the round's 9, the hole's side and floor, and the wall over its mouth
    assert_eq!(faces, 12);
}

/// A blind cut under a concave round's fill goes on straight up from its mouth through the fill
/// (PF7800), as a hole through the body does: the step and its fill, less the cut and the fill
/// over its mouth. The pin's fillet fills a hole here (`bug:concave-fill-hole-filled`), its Offset
/// Face keeps it (#37081). A plain hole, one that widens below its mouth, a countersink alone, one
/// over a narrower hole.
#[test]
fn a_blind_cut_in_a_concave_round_s_band_stays_open_through_the_fill() {
    let rounded = 28000.0 + 40.0 * spandrel(3.0) - fill_over_disc();
    let hole = |z: f64, r: f64, h: f64| cylinder([20.0, 12.0, z], UP, r, h);
    let sink = |z: f64| {
        op(
            &cone([20.0, 12.0, z], 0.1, 0.5, 20.0 - z),
            &hole(20.0, 0.5, 1.0),
            BooleanOp::Union,
        )
    };
    for (name, cut, void, count) in [
        ("plain", hole(18.0, 0.5, 3.0), PI * 0.5, 11),
        (
            "wider below",
            op(
                &hole(19.0, 0.5, 2.0),
                &hole(17.0, 1.5, 2.0),
                BooleanOp::Union,
            ),
            PI * (0.25 + 4.5),
            13,
        ),
        ("countersink", sink(19.7), frustum(0.5, 0.1, 0.3), 12),
        (
            "countersunk hole",
            op(&sink(19.7), &hole(18.0, 0.1, 1.8), BooleanOp::Union),
            frustum(0.5, 0.1, 0.3) + PI * 0.01 * 1.7,
            13,
        ),
    ] {
        let (v, faces) = step_rounded_with(&cut, BooleanOp::Subtract)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        println!("concave blind cut, {name}: volume {v:.17}, faces {faces}");
        assert_near_closed_form(v, rounded - void);
        assert_eq!(faces, count, "{name}");
    }
}

/// A blind hole leaning along the edge goes on along the top's normal, not along its own walls
/// (PF7800, as the pin's Offset Face): over its elliptic mouth, `1 / cos` as long along the edge as
/// the disc, the fill is as high at each distance from the wall, so `1 / cos` of the disc's fill is
/// open. Below the mouth the leaning cylinder is `pi r^2` times its axis's length.
#[test]
fn a_leaning_blind_hole_in_a_concave_round_s_band_goes_straight_up_from_its_mouth() {
    let (sin, cos) = (0.28, 0.96);
    let depth = 2.0;
    let foot = [20.0 - depth * sin, 12.0, 20.0 - depth * cos];
    let hole = cylinder(foot, [sin, 0.0, cos], 0.5, depth + 1.0);
    let (v, faces) = step_rounded_with(&hole, BooleanOp::Subtract).unwrap();
    println!("concave leaning blind hole: volume {v:.17}, faces {faces}");
    let want = 28000.0 + 40.0 * spandrel(3.0) - fill_over_disc() / cos - PI * 0.25 * depth;
    assert_near_closed_form(v, want);
    // the step's 8, the round, the hole's wall and bottom, and the wall over its mouth, whose
    // ellipse is two halves
    assert_eq!(faces, 13);
}

/// A blind hole and a boss astride the concave round's contact line (y 13), their near sides under
/// the fill: each stands through what of the fill lies over it.
#[test]
fn a_blind_hole_and_a_boss_astride_a_concave_round_s_contact_line_are_kept() {
    // the fill over the disc r 0.5 about (20, 12.8): over its chord at y = 12.8 + 0.5 sin(phi)
    let g = |phi: f64| {
        let u = 13.0 - (12.8 + 0.5 * fmath::sin(phi));
        0.5 * fmath::cos(phi) * fmath::cos(phi) * (3.0 - (9.0 - u * u).sqrt())
    };
    let over = simpson(g, -PI / 2.0, fmath::asin(0.4), 2000);
    let rounded = 28000.0 + 40.0 * spandrel(3.0) - over;
    let hole = cylinder([20.0, 12.8, 18.0], UP, 0.5, 3.0);
    let (v, _) = step_rounded_with(&hole, BooleanOp::Subtract).unwrap();
    assert_near_closed_form(v, rounded - PI * 0.5);
    let boss = cylinder([20.0, 12.8, 20.0], UP, 0.5, 2.0);
    let (v, _) = step_rounded_with(&boss, BooleanOp::Union).unwrap();
    assert_near_closed_form(v, rounded + PI * 0.5);
}

/// A blind hole in a curved support, whole under a concave round's fill: a bar x -5..5 along a rod
/// r 20, the edge where its side meets the rod (x 5) rounded 3, a hole r 0.4 and 3 deep square to
/// the rod about x 6. The fill reaches from x 5 to 160 / 23 = 6.957. No straight prism runs from
/// the mouth, and the fill would seal it: refused, naming the asked edge and the hole's wall and
/// floor (ruled 12-05).
#[test]
fn a_blind_hole_in_a_curved_support_under_a_concave_fill_is_refused_by_name() {
    let rod = cylinder([0.0; 3], [0.0, 1.0, 0.0], 20.0, 40.0);
    let bar = block([-5.0, 0.0, 10.0], [10.0, 40.0, 20.0]);
    let (sin, cos) = (0.3, (1.0_f64 - 0.09).sqrt());
    let hole = cylinder([17.0 * sin, 20.0, 17.0 * cos], [sin, 0.0, cos], 0.4, 4.0);
    let b = op(
        &op(&rod, &bar, BooleanOp::Union),
        &hole,
        BooleanOp::Subtract,
    );
    let e = pick(&b, [5.0, 20.0, 375.0_f64.sqrt()]);
    let refused = round(&b, vec![e], 3.0).unwrap_err();
    let InsertError::Kept {
        cause: KeepError::SealedCut { edge, cut },
        ..
    } = &refused
    else {
        panic!("{refused:?}");
    };
    assert_eq!(*edge, e);
    assert_eq!(cut.len(), 2, "{refused:?}");
    assert_eq!(refused.kind(), ErrorKind::Refused);
}

/// A hole through the body under a concave round's fill runs on through the fill (row
/// `PF2614`, the pin's `keep_features_in_bands`, which sections the round by a cut's walls
/// whatever lies past them): the step, its fill less the fill over the hole's disc, and the
/// hole through the block.
#[test]
fn a_hole_through_the_body_in_a_concave_round_s_band_runs_through_the_fill() {
    let hole = cylinder([20.0, 12.0, -1.0], UP, 0.5, 22.0);
    let (v, faces) = step_rounded_with(&hole, BooleanOp::Subtract).unwrap();
    println!("concave through hole: volume {v:.17}, faces {faces}");
    let want = 28000.0 + 40.0 * spandrel(3.0) - PI * 0.25 * 20.0 - fill_over_disc();
    assert_near_closed_form(v, want);
}

/// A hole of several parts through the body runs through the fill as a plain one does (PF7986): a
/// counterbore, one wider at its foot, a countersink, a counterbore whose bore another hole
/// crosses from side to side, and one that ends in the wall of a tunnel, which is no part of it.
/// The pin's Offset Face keeps the counterbore, its fillet refuses it.
#[test]
fn a_stepped_hole_through_the_body_runs_through_the_fill() {
    let hole = |z: f64, r: f64, h: f64| cylinder([20.0, 12.0, z], UP, r, h);
    let bore = |r: f64| hole(-1.0, r, 20.0);
    let join = |a: &Brep, b: &Brep| op(a, b, BooleanOp::Union);
    let (big, small) = (PI * 0.25, PI * 0.04);
    let counterbore = join(&bore(0.2), &hole(17.0, 0.5, 4.0));
    let crossing = cylinder([-1.0, 12.0, 8.0], [1.0, 0.0, 0.0], 0.1, 42.0);
    // two cylinders r 0.2 and 0.1 whose axes cross square: twice the chord of the larger over
    // the smaller's disc
    let shared = simpson(
        |t| {
            4.0 * 0.01
                * fmath::cos(t)
                * fmath::cos(t)
                * (0.04 - 0.01 * fmath::powi(fmath::sin(t), 2)).sqrt()
        },
        -PI / 2.0,
        PI / 2.0,
        400,
    );
    // the bore r 0.2 from the axis of a tunnel r 2 up to its wall
    let in_tunnel = simpson(
        |t| {
            let (c, y) = (0.2 * fmath::cos(t), 0.2 * fmath::sin(t));
            2.0 * c * c * (4.0 - y * y).sqrt()
        },
        -PI / 2.0,
        PI / 2.0,
        400,
    );
    for (name, cut, void) in [
        ("counterbore", counterbore.clone(), 3.0 * big + 17.0 * small),
        (
            "wider at its foot",
            join(&hole(-1.0, 0.8, 5.0), &hole(3.0, 0.5, 18.0)),
            4.0 * PI * 0.64 + 16.0 * big,
        ),
        (
            "countersink",
            join(
                &bore(0.2),
                &join(
                    &cone([20.0, 12.0, 19.0], 0.2, 0.5, 1.0),
                    &hole(20.0, 0.5, 1.0),
                ),
            ),
            19.0 * small + frustum(0.2, 0.5, 1.0),
        ),
        (
            "crossed counterbore",
            join(&counterbore, &crossing),
            3.0 * big + 17.0 * small + 40.0 * PI * 0.01 - shared,
        ),
        (
            "counterbore into a tunnel",
            join(
                &join(&hole(8.0, 0.2, 13.0), &hole(17.0, 0.5, 4.0)),
                &cylinder([-1.0, 12.0, 8.0], [1.0, 0.0, 0.0], 2.0, 42.0),
            ),
            3.0 * big + 9.0 * small - in_tunnel + 160.0 * PI,
        ),
    ] {
        let (v, faces) = step_rounded_with(&cut, BooleanOp::Subtract)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        println!("concave through hole, {name}: volume {v:.17}, faces {faces}");
        assert_near_closed_form(v, 28000.0 + 40.0 * spandrel(3.0) - fill_over_disc() - void);
    }
}

/// The counterbore with its far mouth rounded in the same step is refused by name, as without the
/// rule: its walls go alone, and the edge asked for is not deleted first.
#[test]
fn a_counterbore_whose_far_mouth_is_asked_too_is_refused_by_name() {
    let step = op(
        &the_block(),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 10.0]),
        BooleanOp::Union,
    );
    let hole = |z: f64, r: f64, h: f64| cylinder([20.0, 12.0, z], UP, r, h);
    let tool = op(
        &hole(-1.0, 0.2, 20.0),
        &hole(17.0, 0.5, 4.0),
        BooleanOp::Union,
    );
    let b = op(&step, &tool, BooleanOp::Subtract);
    let ask = |at: [f64; 3], r: f64| BlendAsk {
        edges: vec![pick(&b, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [ask([20.0, 10.0, 20.0], 3.0), ask([19.8, 12.0, 0.0], 0.05)];
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let made = blend(&b, &asks, &mut plain.cx(&doc));
    let why = made
        .map(|m| volume_of(&m.done.body))
        .map_err(|e| format!("{e:?}"));
    assert!(
        matches!(&why, Err(e) if e.contains("GapDoesNotClose")),
        "{why:?}"
    );
}

/// A hole through the body that leans or tapers goes straight up from its mouth through the fill,
/// as a blind one does (PF7800, and as solidcore's Offset Face carries one): the fill over the mouth
/// is open, whatever the walls do below it. A lean along the edge or off it by `asin 0.28`, and a cone
/// wider or narrower towards the top. Off the edge the mouth is `1 / cos` as long across it.
#[test]
fn a_leaning_or_tapered_hole_through_the_body_goes_straight_up_from_its_mouth() {
    let (sin, cos) = (0.28, 0.96);
    // the fill over an ellipse about y = 12 with half axes `along` the edge and `off` it
    let over = |along: f64, off: f64| {
        simpson(
            |phi| {
                let u = 1.0 - off * fmath::sin(phi);
                2.0 * along * off * fmath::cos(phi) * fmath::cos(phi) * (3.0 - (9.0 - u * u).sqrt())
            },
            -PI / 2.0,
            PI / 2.0,
            2000,
        )
    };
    let lean = |x: f64, y: f64| {
        let l = 21.0;
        cylinder(
            [20.0 - l * x, 12.0 - l * y, 20.0 - l * cos],
            [x, y, cos],
            0.5,
            l + 1.0,
        )
    };
    let slanted = PI * 0.25 / cos * 20.0;
    // the cone's radius changes by `k` a millimetre, 0.5 at the top
    let taper = |k: f64| cone([20.0, 12.0, -1.0], 0.5 - 21.0 * k, 0.5 + k, 22.0);
    let tapered = |k: f64| frustum(0.5 - 20.0 * k, 0.5, 20.0);
    for (name, hole, void, open) in [
        (
            "along the edge",
            lean(sin, 0.0),
            slanted,
            over(0.5 / cos, 0.5),
        ),
        (
            "away from the wall",
            lean(0.0, sin),
            slanted,
            over(0.5, 0.5 / cos),
        ),
        (
            "to the wall",
            lean(0.0, -sin),
            slanted,
            over(0.5, 0.5 / cos),
        ),
        (
            "wider to the top",
            taper(0.015),
            tapered(0.015),
            over(0.5, 0.5),
        ),
        (
            "narrower to the top",
            taper(-0.03),
            tapered(-0.03),
            over(0.5, 0.5),
        ),
    ] {
        let (v, faces) = step_rounded_with(&hole, BooleanOp::Subtract)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        println!("concave through hole, {name}: volume {v:.17}, faces {faces}");
        assert_near_closed_form(v, 28000.0 + 40.0 * spandrel(3.0) - void - open);
    }
}

/// A pocket or a hole 1 square at its mouth, two of its walls leaning by 5e-6: over 100 of
/// depth it goes out of its mouth's prism by 5e-4, 50 zones. Nothing of it is filled, whichever
/// way it leans, blind or through, alone or beside a hole that leans more. Told by its floor's
/// corners and by a point in the sliver, 0.025 mm3 of 142000.
#[test]
fn a_deep_cut_leaning_by_a_hair_is_not_filled_at_its_foot() {
    const LOW: f64 = -100.0;
    let step = op(
        &block([0.0, 0.0, LOW], [40.0, 30.0, 20.0 - LOW]),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 10.0]),
        BooleanOp::Union,
    );
    // the fill between 1.5 and 2.5 from the wall, 1 wide
    let under = |t: f64| t / 2.0 * (9.0 - t * t).sqrt() + 4.5 * fmath::asin(t / 3.0);
    let fill = 3.0 - (under(1.5) - under(0.5));
    let beside = cylinder(
        [5.0 + 0.28 * 5.0, 12.0, 20.0 - 0.96 * 5.0],
        [-0.28, 0.0, 0.96],
        0.5,
        9.0,
    );
    let other = op(&step, &beside, BooleanOp::Subtract);
    let rounded = |b: &Brep| {
        round(b, vec![pick(b, [20.0, 10.0, 20.0])], 3.0)
            .unwrap()
            .done
            .body
    };
    let open = volume_of(&rounded(&other)) - volume_of(&rounded(&step));
    for lean in [5e-6, -5e-6] {
        for depth in [100.0, 130.0] {
            for two in [false, true] {
                let at_depth = |h: f64| 20.0 + lean * h;
                let (top, foot) = (at_depth(-5.0), at_depth(depth));
                let y = Frame::new(
                    Point3::new(0.0, 12.5, 20.0),
                    Vec3::new(0.0, -1.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                let outline = [
                    [foot - 0.5, -depth],
                    [foot + 0.5, -depth],
                    [top + 0.5, 5.0],
                    [top - 0.5, 5.0],
                ]
                .map(|[x, z]| Point2::new(x, z));
                let sides = (0..4)
                    .map(|i| Segment::line(outline[i], outline[(i + 1) % 4]))
                    .collect();
                let doc = Document::default();
                let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
                let tool = made::extrude(&region, &y, Span::new(mm(0.0), mm(1.0)), &doc)
                    .unwrap()
                    .body;
                let what = format!("lean {lean}, tool {depth} deep, beside another {two}");
                let b = op(if two { &other } else { &step }, &tool, BooleanOp::Subtract);
                let out = rounded(&b);
                sound(&out);
                let deep = depth.min(20.0 - LOW);
                let want = 1200.0 * (20.0 - LOW) + 4000.0 + 40.0 * spandrel(3.0) - deep - fill
                    + if two { open } else { 0.0 };
                let v = volume_of(&out);
                assert!((v - want).abs() < 1e-3, "{what}: {v} against {want}");
                for side in [-0.5, 0.5] {
                    for depth_at in [0.0, deep] {
                        let corner = Point3::new(at_depth(depth_at) + side, 12.5, 20.0 - depth_at);
                        let near = out
                            .vertices()
                            .map(|x| (x.point() - corner).length())
                            .fold(f64::INFINITY, f64::min);
                        // the mouth's corners are gone up through the fill
                        assert!(
                            depth_at == 0.0 || near < 1e-6,
                            "{what}: {near} from {corner:?}"
                        );
                    }
                }
                // between the prism's wall and the leaning one, 1 above the foot
                let sliver = 20.0 + lean.signum() * 0.5 + lean * (deep - 1.0) * 0.6;
                let p = Point3::new(sliver, 12.0, 21.0 - deep);
                let class =
                    scx_bodyq::classify_point(&out, p, &mut Budget::unlimited(), &Stop::new())
                        .unwrap();
                assert_eq!(
                    class,
                    scx_bodyq::PointClass::In(RegionId::OUTSIDE),
                    "{what}"
                );
            }
        }
    }
}

/// A step undercut by a pocket, with a hole up from it through the lower tread that widens by 1.5e-5 a
/// millimetre: its exit is on the pocket's sloping side. `seam` turns the cone's seam.
pub(crate) fn hole_widening_by_a_hair(seam: f64) -> Brep {
    let step = op(
        &the_block(),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 10.0]),
        BooleanOp::Union,
    );
    let across = Frame::new(
        Point3::new(20.0, 12.8, 20.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let outline = [
        [-1.5, -21.0],
        [1.5, -21.0],
        [1.5, -5.7],
        [0.54, -5.7],
        [-0.54, -0.3],
        [-1.5, -0.3],
    ]
    .map(|[x, z]| Point2::new(x, z));
    let sides = (0..6)
        .map(|i| Segment::line(outline[i], outline[(i + 1) % 6]))
        .collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let under = made::extrude(&region, &across, Span::new(mm(0.0), mm(1.6)), &doc)
        .unwrap()
        .body;
    let plate = op(&step, &under, BooleanOp::Subtract);
    let foot = Frame::new(
        Point3::new(20.0, 12.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(seam, 0.0, 0.0),
    )
    .unwrap();
    let radii = [0.500_15, 0.499_925].map(mm);
    let tool = made::cone(&foot, radii, mm(15.0), &doc).unwrap().body;
    op(&plate, &tool, BooleanOp::Subtract)
}

/// A hole of 0.5 through the body whose walls widen by 1.5e-5 for each unit down, out through a
/// sloping underside, its exit one closed edge 0.5 deep at one side and 5.5 at the other: nothing of
/// what lies outside the mouth's prism is filled, whichever side the exit's one vertex is on. Told
/// by the volume (2e-4 lies out there) and by a point 4 deep between the prism and the wall.
#[test]
fn a_hole_widening_by_a_hair_is_not_filled_at_its_sloping_exit() {
    for seam in [-1.0, 1.0] {
        let b = hole_widening_by_a_hair(seam);
        let out = round(&b, vec![pick(&b, [20.0, 10.0, 20.0])], 3.0)
            .unwrap()
            .done
            .body;
        sound(&out);
        let want = volume_of(&b) + 40.0 * spandrel(3.0) - fill_over_disc();
        let v = volume_of(&out);
        assert!((v - want).abs() < 5e-5, "seam {seam}: {v} against {want}");
        let p = Point3::new(20.500_03, 12.0, 16.0);
        let class =
            scx_bodyq::classify_point(&out, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(
            class,
            scx_bodyq::PointClass::In(RegionId::OUTSIDE),
            "seam {seam}"
        );
    }
}

/// A slot 1.2 x 1.5 through the body with a tongue left in its end, half a cone of 0.5 that narrows by
/// 1.5e-5 for each unit down, out through an underside that slopes from 0.5 to 12.5 deep: the slot widens
/// round the tongue, and nothing of that is filled. Told by the volume (1.9e-4 lies out there) and by a
/// point 4 deep there, alone and beside a leaning hole, for which all that the deletion filled is taken
/// away.
#[test]
fn a_slot_round_a_narrowing_tongue_is_not_filled_there() {
    let step = op(
        &the_block(),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 10.0]),
        BooleanOp::Union,
    );
    let across = Frame::new(
        Point3::new(20.0, 13.0, 20.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let outline = [
        [-1.5, -20.5],
        [2.5, -20.5],
        [2.5, -13.5],
        [1.3, -13.5],
        [-0.03, -0.2],
        [-1.5, -0.2],
    ]
    .map(|[x, z]| Point2::new(x, z));
    let sides = (0..6)
        .map(|i| Segment::line(outline[i], outline[(i + 1) % 6]))
        .collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let under = made::extrude(&region, &across, Span::new(mm(0.0), mm(2.0)), &doc)
        .unwrap()
        .body;
    let foot = Frame::new(
        Point3::new(20.0, 12.0, 6.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    let radii = [0.499_79, 0.500_015].map(mm);
    let tongue = made::cone(&foot, radii, mm(15.0), &doc).unwrap().body;
    let slot = block([20.0, 11.25, 6.0], [1.2, 1.5, 15.0]);
    let tool = op(&slot, &tongue, BooleanOp::Subtract);
    let beside = cylinder(
        [5.0 + 0.28 * 5.0, 12.0, 20.0 - 0.96 * 5.0],
        [-0.28, 0.0, 0.96],
        0.5,
        9.0,
    );
    let other = op(&step, &beside, BooleanOp::Subtract);
    let rounded = |b: &Brep| {
        round(b, vec![pick(b, [20.0, 10.0, 20.0])], 3.0)
            .unwrap()
            .done
            .body
    };
    let fill =
        1.2 * simpson(|u| 3.0 - (9.0 - u * u).sqrt(), 0.25, 1.75, 400) - fill_over_disc() / 2.0;
    for plain in [&step, &other] {
        let plate = op(plain, &under, BooleanOp::Subtract);
        let b = op(&plate, &tool, BooleanOp::Subtract);
        let out = rounded(&b);
        sound(&out);
        let added = volume_of(&rounded(plain)) - volume_of(plain);
        let (v, want) = (volume_of(&out), volume_of(&b) + added - fill);
        assert!((v - want).abs() < 5e-5, "{v} against {want}");
        let p = Point3::new(20.499_97, 12.0, 16.0);
        let class =
            scx_bodyq::classify_point(&out, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(class, scx_bodyq::PointClass::In(RegionId::OUTSIDE));
    }
}

/// A boss the concave round's fill covers in part stands through it as a boss clear of the
/// fill does (ruled 12-05: one re-apply rule for every kept boss): the step, its fill, and
/// the boss's part above the fill. Where the fill covers the boss's foot, it meets the boss's
/// wall in a sharp edge. The pin loses the boss (`bug:concave-band-boss-lost`).
#[test]
fn a_boss_the_concave_fill_covers_in_part_stands_through_it() {
    // the top z 22 above the fill everywhere over the disc, but under the chord the
    // up-front test of slice 1 read
    let boss = cylinder([20.0, 10.8, 20.0], UP, 0.5, 2.0);
    let (v, faces) = step_rounded_with(&boss, BooleanOp::Union).unwrap();
    println!("concave boss near the wall: volume {v:.17}, faces {faces}");
    let want = 28000.0 + 40.0 * spandrel(3.0) + PI * 0.25 * 2.0 - fill_in_column(10.8, 2.0);
    assert_near_closed_form(v, want);
    assert_eq!(faces, 11);
    // the top z 21 under the fill on the wall's side of y = 13 - sqrt 5: the boss's top
    // face is cut by the fill
    let boss = cylinder([20.0, 10.6, 20.0], UP, 0.5, 1.0);
    let (v, faces) = step_rounded_with(&boss, BooleanOp::Union).unwrap();
    println!("concave boss under the fill: volume {v:.17}, faces {faces}");
    let want = 28000.0 + 40.0 * spandrel(3.0) + PI * 0.25 - fill_in_column(10.6, 1.0);
    assert_near_closed_form(v, want);
    assert_eq!(faces, 11);
}

/// The elliptic prism about (20, 4) from z = `z0`, `h` high, semi-axes 3 along x and 2 along
/// y: its whole ellipse, or (`half`) the half towards y > 4 closed by its chord.
fn elliptic_prism(z0: f64, h: f64, half: bool) -> Brep {
    use scx_num::frame::Sense;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let arc = |start: Point2, end: Point2| Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: Vec2::new(3.0, 0.0),
        ratio: 2.0 / 3.0,
        start,
        end,
        sense: Sense::Forward,
    };
    let (e, w) = (Point2::new(3.0, 0.0), Point2::new(-3.0, 0.0));
    let segs = if half {
        vec![arc(e, w), Segment::line(w, e)]
    } else {
        vec![arc(e, w), arc(w, e)]
    };
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let mut plain = PlainCx::new();
    scx_make::extrude(
        &region,
        &at([20.0, 4.0, z0], UP),
        scx_make::Span::new(mm(0.0), mm(h)),
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body
}

/// The column between the top and the round r 8 under the elliptic footprint (semi-axes 3
/// along x, 2 along y, about (20, 4)) between `t0` and `t1`: with y = 4 + 2 sin t the
/// chord's width is 6 cos t, so 12 cos² t times the column's depth (as
/// [`column_under_footprint`]). Simpson's rule, 4000 spans.
fn column_under_ellipse(t0: f64, t1: f64) -> f64 {
    let f = |t: f64| {
        let y = 4.0 + 2.0 * fmath::sin(t);
        12.0 * fmath::cos(t) * fmath::cos(t) * (8.0 - (64.0 - (8.0 - y) * (8.0 - y)).sqrt())
    };
    simpson(f, t0, t1, 4000)
}

#[test]
fn an_elliptic_boss_and_hole_in_the_band_are_kept() {
    let base = rounded_r8();
    for half in [false, true] {
        let (feature, t0) = if half {
            (15.0 * PI, 0.0)
        } else {
            (30.0 * PI, -PI / 2.0)
        };
        let column = column_under_ellipse(t0, PI / 2.0);
        let boss = with(&elliptic_prism(20.0, 5.0, half), BooleanOp::Union);
        let (v, _) = rounded(&boss, 8.0).unwrap();
        assert_near_closed_form(v, base + feature + column);
        let hole = with(&elliptic_prism(15.0, 6.0, half), BooleanOp::Subtract);
        let (v, _) = rounded(&hole, 8.0).unwrap();
        assert_near_closed_form(v, base - feature + column);
    }
}

#[test]
fn an_elliptic_footprint_past_the_band_takes_the_blend_as_it_is() {
    // the band of a round r 5 runs y 0..5: the ellipse's y 2..6 crosses its contact line
    for boss in [
        with(&elliptic_prism(20.0, 5.0, false), BooleanOp::Union),
        with(&elliptic_prism(15.0, 6.0, false), BooleanOp::Subtract),
    ] {
        assert!(!matches!(
            rounded(&boss, 5.0),
            Err(InsertError::Kept { .. })
        ));
    }
}

/// #2064. Cut the cube first, then replace the top and right side by the quarter
/// cylinder about x = z = -10. Either end now has a rim with two distinct vertices.
fn quarter_with_cut(tool: &Brep) -> Brep {
    let b = op(&block([-10.0; 3], [20.0; 3]), tool, BooleanOp::Subtract);
    round(&b, vec![pick(&b, [10.0, 0.0, 10.0])], 20.0)
        .unwrap()
        .done
        .body
}

fn dimple(r: f64, z: f64) -> Brep {
    made::sphere(&at([0.0, 0.0, z], UP), mm(r), &Document::default())
        .unwrap()
        .body
}

/// Volumes by sections along y. The section radius at distance d from the rounded
/// end is 20 - r + sqrt(r² - (r - d)²) up to d = r, then 20. Subtract the lens
/// with the ball's disc of radius sqrt(100 - y²), centres sqrt(829) apart.
#[test]
fn either_quarter_rim_keeps_the_dimple_until_the_round_removes_it() {
    use scx_brep::op::{Cx, NoTrace, Proofs, Settings};
    let b = quarter_with_cut(&dimple(10.0, 17.0));
    let doc = Document::default();
    for (y, r, want, faces, proofs) in [
        (-10.0, 14.77, 5_044.599_187, 7, Proofs::Prove),
        (-10.0, 15.0, 5_011.071_822, 7, Proofs::Prove),
        (10.0, 15.0, 5_011.071_822, 7, Proofs::Prove),
        (-10.0, 15.0, 5_011.071_822, 7, Proofs::Sample),
        (-10.0, 17.0, 4_703.173_329, 7, Proofs::Prove),
        (-10.0, 19.0, 4_365.811_731, 6, Proofs::Prove),
    ] {
        let ask = BlendAsk {
            edges: vec![pick(&b, [4.142_136, y, 4.142_136])],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend(&b, &[ask], &mut cx).unwrap().done.body;
        sound(&out);
        assert_eq!(out.faces().count(), faces, "y {y}, r {r}, {proofs:?}");
        assert_near_closed_form(volume_of(&out), want);
    }
}

/// The other balls in #2064, 0.1 mm past their respective limits. The same
/// sections give the volumes with centre distance hypot(10, z + 10).
#[test]
fn the_rim_round_follows_the_mouth_as_the_ball_gets_smaller() {
    for (r, z, want) in [
        (9.0, 16.0, 5_087.902_379),
        (8.0, 15.0, 5_145.619_221),
        (6.0, 13.0, 5_263.438_498),
        (4.0, 11.5, 5_494.269_087),
    ] {
        let b = quarter_with_cut(&dimple(r, z));
        let edge = pick(&b, [4.142_136, -10.0, 4.142_136]);
        let gap = fmath::hypot(10.0, z + 10.0) - 20.0;
        let limit = 10.0 + (r * r - gap * gap).sqrt();
        let out = round(&b, vec![edge], limit + 0.1).unwrap().done.body;
        sound(&out);
        assert_near_closed_form(volume_of(&out), want);
    }
}

/// The chamfer clears the ball altogether. The remaining quarter frustum runs
/// from radius 5 to 20 in 15 mm, followed by 5 mm of the original cylinder.
#[test]
fn a_quarter_rim_chamfer_can_take_the_whole_dimple() {
    let b = quarter_with_cut(&dimple(10.0, 17.0));
    let ask = BlendAsk {
        edges: vec![pick(&b, [4.142_136, -10.0, 4.142_136])],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(15.0))),
        section: Section::Chord,
    };
    let out = blend(&b, &[ask], &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .done
        .body;
    sound(&out);
    assert_near_closed_form(volume_of(&out), PI * (2625.0 + 2000.0) / 4.0);
}

/// A blind drill r 4 from z = 2 through the top. Its mouth ends at y = 4,
/// 14 mm from the rim. Integrate the wall height above the floor over the drill disc.
#[test]
fn a_quarter_rim_keeps_a_drilled_hole() {
    let tool = cylinder([0.0, 0.0, 2.0], UP, 4.0, 12.0);
    let b = quarter_with_cut(&tool);
    let edge = pick(&b, [4.142_136, -10.0, 4.142_136]);
    for (r, want) in [(14.01, 4_952.158_604), (15.0, 4_821.833_372)] {
        let out = round(&b, vec![edge], r).unwrap().done.body;
        sound(&out);
        assert_near_closed_form(volume_of(&out), want);
    }
}

/// Trim a drum to three different sweeps without a first round. The extra quarters
/// each add the same volume and never touch the ball. Also cut the ball last.
#[test]
fn a_quarter_half_and_three_quarter_rim_keep_the_same_dimple() {
    let drum = cylinder([-10.0; 3], [0.0, 1.0, 0.0], 20.0, 20.0);
    let ball = dimple(10.0, 17.0);
    for (corner, size, op_kind, quarters, want) in [
        (
            [-10.0, -15.0, -10.0],
            [25.0, 30.0, 25.0],
            BooleanOp::Intersect,
            1,
            5_011.071_822,
        ),
        (
            [-35.0, -15.0, -10.0],
            [50.0, 30.0, 25.0],
            BooleanOp::Intersect,
            2,
            10_031.451_447,
        ),
        (
            [-10.0, -15.0, -35.0],
            [25.0, 30.0, 25.0],
            BooleanOp::Subtract,
            3,
            15_051.831_071,
        ),
    ] {
        let piece = op(&drum, &block(corner, size), op_kind);
        let mid = f64::from(quarters) * PI / 4.0;
        let roll = |b: &Brep| {
            let edge = pick(
                b,
                [
                    20.0 * fmath::cos(mid) - 10.0,
                    -10.0,
                    20.0 * fmath::sin(mid) - 10.0,
                ],
            );
            round(b, vec![edge], 15.0).unwrap().done.body
        };
        let first = roll(&op(&piece, &ball, BooleanOp::Subtract));
        let last = op(&roll(&piece), &ball, BooleanOp::Subtract);
        sound(&first);
        sound(&last);
        assert_near_closed_form(volume_of(&first), want);
        assert_near_closed_form(volume_of(&last), want);
    }
}

/// #2064. The round's rail on the drum crosses the ball's mouth. Two vertices
/// must join the piece of the mouth still on the cylinder to the new section
/// on the round. Check the two curves themselves as well as their ends.
fn crossing_mouth(body: &Brep, roll: scx_brep::FaceId, r: f64, end: f64) {
    use scx_surface::Surface;
    use std::collections::BTreeSet;

    let tol = body.resolution().zone().mm();
    let ball = Point3::new(0.0, 0.0, 17.0);
    let at = |p: Point3| (p.y - end).abs() - r;
    let rho = |p: Point3| Vec3::new(p.x + 10.0, 0.0, p.z + 10.0).length();
    let mut on_wall = BTreeSet::new();
    let mut on_roll = BTreeSet::new();
    for e in body.edges() {
        let faces = || e.fins().filter_map(|fin| body.face(fin.face));
        if !faces().any(|f| matches!(f.surface(), Surface::Sphere(_))) {
            continue;
        }
        let rolled = faces().any(|f| f.id() == roll);
        if rolled {
            on_roll.extend(e.ends());
        } else if faces().any(|f| matches!(f.surface(), Surface::Cylinder(_))) {
            on_wall.extend(e.ends());
        } else {
            // A seam of the ball is not a section.
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("expected a curve along the dimple")
        };
        for i in 1..8 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
            assert!((p.distance(ball) - 10.0).abs() <= tol, "{p:?}");
            if rolled {
                assert!(at(p) <= tol, "{p:?}");
                let q = Vec3::new(rho(p) - (20.0 - r), at(p), 0.0);
                assert!((q.length() - r).abs() <= tol, "{p:?}");
            } else {
                assert!(at(p) >= -tol && (rho(p) - 20.0).abs() <= tol, "{p:?}");
            }
        }
    }
    let joins: Vec<_> = on_wall
        .intersection(&on_roll)
        .map(|&v| body.vertex(v).unwrap().point())
        .collect();
    assert_eq!(joins.len(), 2, "{joins:?}");
    // At the contact height the cylinder and the ball cut the plane in
    // circles of radii 20 and sqrt(100 - y²), their centres sqrt(829) apart.
    let y = end - end.signum() * r;
    let d = 829.0_f64.sqrt();
    let along = (400.0 + 829.0 - (100.0 - y * y)) / (2.0 * d);
    let across = (400.0 - along * along).sqrt();
    for h in [-across, across] {
        let p = Point3::new(
            -10.0 + (10.0 * along - 27.0 * h) / d,
            y,
            -10.0 + (27.0 * along + 10.0 * h) / d,
        );
        assert!(
            joins.iter().any(|q| p.distance(*q) <= tol),
            "{p:?} {joins:?}"
        );
    }
}

/// Volumes by independent slices normal to y. At distance s from the rim
/// the disc radius is 20 - r + sqrt(s(2r - s)) until s = r, then 20.
/// Remove its lens with the ball's disc (centres sqrt(829) apart).
#[test]
fn the_contact_circle_crosses_a_drums_dimple_twice() {
    use scx_brep::op::{Cx, NoTrace, Proofs, Settings};

    let doc = Document::default();
    let ball = dimple(10.0, 17.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for (r, end, seam, want) in [
            (12.0, -10.0, 0.0, 21_745.993_272_415),
            (13.0, -10.0, 0.0, 21_217.660_265_069),
            (14.7, -10.0, 0.0, 20_251.244_385_403),
            (14.76, -10.0, 0.0, 20_215.635_876_006),
            (13.0, 10.0, crate::sc::SEAM_ANGLE, 21_217.660_265_069),
        ] {
            let x = Vec3::X * fmath::cos(seam) - Vec3::Z * fmath::sin(seam);
            let f = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Y, x).unwrap();
            let drum = scx_make::cylinder(&f, mm(20.0), mm(20.0), &mut cx)
                .unwrap()
                .body;
            let roll = |b: &Brep, cx: &mut Cx<'_>| {
                let edge = crate::sc::edge_at(b, [2.0, end, 6.0]);
                let ask = BlendAsk {
                    edges: vec![edge],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let out =
                    blend(b, &[ask], cx).unwrap_or_else(|e| panic!("{r} {end} {proofs:?}: {e}"));
                assert_eq!(out.made.len(), 1);
                assert_eq!(out.made[0].edge(), edge);
                out
            };
            let cut = |b: &Brep, cx: &mut Cx<'_>| {
                boolean(b, &ball, BooleanOp::Subtract, cx).unwrap().body
            };
            let first = roll(&cut(&drum, &mut cx), &mut cx);
            let last = cut(&roll(&drum, &mut cx).done.body, &mut cx);
            for b in [&first.done.body, &last] {
                let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
                assert_eq!(report.class, Class::Solid);
                assert!(report.is_clean(), "{r} {end} {proofs:?}: {report:?}");
                assert_near_closed_form(volume_of(b), want);
            }
            crossing_mouth(&first.done.body, first.made[0].face(), r, end);
        }
    }
}

/// A 20 x 10 cylinder with a blind radial hole r `r` along +y at height `zc`, from y 17 out
/// through the side, its top rim rounded r 3.
fn ring_with_radial_hole(zc: f64, r: f64) -> Result<Blended, InsertError> {
    let b = op(
        &cylinder([0.0; 3], UP, 20.0, 10.0),
        &cylinder([0.0, 17.0, zc], [0.0, 1.0, 0.0], r, 8.0),
        BooleanOp::Subtract,
    );
    let e = pick_on_rim(&b, 20.0, 10.0);
    round(&b, vec![e], 3.0)
}

/// A 40 x 30 x 30 block under a cylinder r 40 about the line y 15, z -20 along x, so its top
/// is that cylinder, meeting the front (y 0) along z0 = sqrt(1375) - 20; a hole r `r` about
/// (20, `yc`) from z 10 up through the top; the front top edge rounded r `rr`.
fn vault_with_hole(yc: f64, r: f64, rr: f64) -> Result<Blended, InsertError> {
    let b = op(
        &block([0.0; 3], [40.0, 30.0, 30.0]),
        &cylinder([-10.0, 15.0, -20.0], [1.0, 0.0, 0.0], 40.0, 60.0),
        BooleanOp::Intersect,
    );
    let b = op(
        &b,
        &cylinder([20.0, yc, 10.0], UP, r, 30.0),
        BooleanOp::Subtract,
    );
    let e = pick(&b, [20.0, 0.0, 1375f64.sqrt() - 20.0]);
    round(&b, vec![e], rr)
}

/// The rim round r 3's surface at height `z` on the wall: its distance from the axis,
/// 17 + sqrt(9 - (z - 7)^2) above z 7, the wall's 20 below.
fn rim_wall_radius(z: f64) -> f64 {
    if z <= 7.0 {
        20.0
    } else {
        17.0 + (9.0 - (z - 7.0) * (z - 7.0)).max(0.0).sqrt()
    }
}

/// The void of the radial hole r 1 about z `zc` from y 17 out to the rounded wall: over the
/// disc x = sin t, z from zc - cos t to zc + cos t, the depth sqrt(rho(z)^2 - x^2) - 17,
/// Simpson's rule 400 x 400 spans, the inner one split at z 7 where the wall meets the round.
fn radial_void(zc: f64) -> f64 {
    simpson(
        |t| {
            let (x, c) = (fmath::sin(t), fmath::cos(t));
            let depth = |z: f64| {
                let rho = rim_wall_radius(z);
                (rho * rho - x * x).sqrt() - 17.0
            };
            let (lo, hi) = (zc - c, zc + c);
            let kink = 7.0_f64.clamp(lo, hi);
            c * (simpson(depth, lo, kink, 400) + simpson(depth, kink, hi, 400))
        },
        -PI / 2.0,
        PI / 2.0,
        400,
    )
}

/// PF1076, a cut on a curved support: a radial hole in the wall inside the band the rim round
/// takes there (z 7..10) is kept, its walls running on to the round, as the pin keeps it
/// (pin probe 12323.864886827649). One sound solid of 6 faces, the same twice, the cylinder
/// less its round less the hole's void under the round.
#[test]
fn a_radial_hole_in_a_rim_round_s_band_on_the_wall_is_kept() {
    let out = ring_with_radial_hole(8.5, 1.0).unwrap().done.body;
    sound(&out);
    let again = ring_with_radial_hole(8.5, 1.0).unwrap().done.body;
    assert_eq!(volume_of(&again), volume_of(&out));
    let v = volume_of(&out);
    println!("radial hole in the band: volume {v:.17}");
    assert_near_closed_form(v, rim_rounded_r3() - radial_void(8.5));
    assert_eq!(out.faces().count(), 6);
}

/// The same hole below the band (z 4..6) takes the round as it is: the cylinder less its
/// round less the hole to the wall.
#[test]
fn a_radial_hole_below_a_rim_round_s_band_leaves_it() {
    let out = ring_with_radial_hole(5.0, 1.0).unwrap().done.body;
    sound(&out);
    assert_near_closed_form(volume_of(&out), rim_rounded_r3() - radial_void(5.0));
    assert_eq!(out.faces().count(), 6);
}

/// The same hole astride the contact circle (z 6.2..8.2) takes the round as it is and keeps
/// its void wherever the round leaves the wall, as the pin (pin probe 12322.512386731265).
#[test]
fn a_radial_hole_astride_a_rim_round_s_contact_takes_the_round_as_it_is() {
    let out = ring_with_radial_hole(7.2, 1.0).unwrap().done.body;
    assert_near_closed_form(volume_of(&out), rim_rounded_r3() - radial_void(7.2));
    assert_eq!(out.faces().count(), 6);
}

/// A radial boss on the wall inside the band is not kept (a boss's walls are continued along
/// a plane's normal only): the blend takes it as it is and refuses it as consumed, as the pin
/// refuses it (`WallsNotUpright`).
#[test]
fn a_radial_boss_in_a_rim_round_s_band_on_the_wall_is_refused() {
    let b = op(
        &cylinder([0.0; 3], UP, 20.0, 10.0),
        &cylinder([0.0, 19.0, 8.5], [0.0, 1.0, 0.0], 1.0, 3.0),
        BooleanOp::Union,
    );
    let e = pick_on_rim(&b, 20.0, 10.0);
    let Err(err) = round(&b, vec![e], 3.0) else {
        panic!("built")
    };
    assert!(matches!(err, InsertError::Consumed { .. }), "{err:?}");
}

/// The section of the vault's front top edge rounded r 4: the round's centre (4, zc) lies 36
/// from the vault's axis (15, -20), its contact on the top at y 15 - 11 x 40 / 36.
fn vault_round() -> (f64, f64) {
    (-20.0 + 1175f64.sqrt(), 15.0 - 11.0 * 40.0 / 36.0)
}

/// The round's height over y in 0..contact.
fn vault_round_z(y: f64) -> f64 {
    vault_round().0 + (16.0 - (y - 4.0) * (y - 4.0)).max(0.0).sqrt()
}

/// The vault's top over y.
fn vault_top(y: f64) -> f64 {
    -20.0 + (1600.0 - (y - 15.0) * (y - 15.0)).sqrt()
}

/// The vault less its round r 4, by Simpson's rule: 40 x (the section under the top less the
/// round's take), the round's own part with y = 4 - 4 cos p.
fn vault_rounded_r4() -> f64 {
    let (zc, contact) = vault_round();
    let p1 = fmath::acos((4.0 - contact) / 4.0);
    let under_round =
        zc * contact + simpson(|p| 16.0 * fmath::sin(p) * fmath::sin(p), 0.0, p1, 2000);
    let take = simpson(vault_top, 0.0, contact, 2000) - under_round;
    40.0 * (simpson(vault_top, 0.0, 30.0, 2000) - take)
}

/// The void of the hole r 0.8 about (20, 1.35) from z 10 to the round over it.
fn vault_void() -> f64 {
    simpson(
        |t| {
            let c = fmath::cos(t);
            2.0 * 0.64 * c * c * (vault_round_z(1.35 + 0.8 * fmath::sin(t)) - 10.0)
        },
        -PI / 2.0,
        PI / 2.0,
        2000,
    )
}

/// PF1076, a cut on a curved support along a straight round: the vault's top is a cylinder
/// about a line along its front top edge, so the round is the same in every section and its
/// band on the top is the arc from the edge to the contact ruling. A hole there is kept, as
/// the pin keeps it (pin probe 22776.198936147419). One sound solid of 9 faces.
#[test]
fn a_hole_in_a_straight_round_s_band_on_a_cylinder_is_kept() {
    let out = vault_with_hole(1.35, 0.8, 4.0).unwrap().done.body;
    sound(&out);
    let v = volume_of(&out);
    println!("vault hole in the band: volume {v:.17}");
    assert_near_closed_form(v, vault_rounded_r4() - vault_void());
    assert_eq!(out.faces().count(), 9);
}

/// A smooth convex loop of four polynomial cubic Bezier spans through (18, 4), (20, 2),
/// (22, 4) and (20, 6), counter-clockwise from (18, 4), in plane coordinates about the block's
/// top: each span a quarter turn, the loop G1 at its joints.
fn spline_loop() -> [[[f64; 2]; 4]; 4] {
    [
        [[18.0, 4.0], [18.0, 3.0], [19.0, 2.0], [20.0, 2.0]],
        [[20.0, 2.0], [21.0, 2.0], [22.0, 3.0], [22.0, 4.0]],
        [[22.0, 4.0], [22.0, 5.0], [21.0, 6.0], [20.0, 6.0]],
        [[20.0, 6.0], [19.0, 6.0], [18.0, 5.0], [18.0, 4.0]],
    ]
}

/// The prism on [`spline_loop`] from z `z0`, `h` tall.
fn spline_prism(z0: f64, h: f64) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let p = |c: [f64; 2]| Point2::new(c[0], c[1]);
    let segs = spline_loop()
        .into_iter()
        .map(|[a, b, c, d]| Segment::cubic(p(a), p(b), p(c), p(d)))
        .collect();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let mut plain = PlainCx::new();
    scx_make::extrude(
        &region,
        &at([0.0, 0.0, z0], UP),
        scx_make::Span::new(mm(0.0), mm(h)),
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body
}

/// The integral over the spline loop's area of `f(y)`, by Green's theorem: the loop integral
/// of -G(y) dx with G' = f, each span by Simpson's rule (smooth polynomials), 2000 spans.
fn over_spline(g: impl Fn(f64) -> f64) -> f64 {
    spline_loop()
        .iter()
        .map(|[a, b, c, d]| {
            let y = |s: f64| {
                let t = 1.0 - s;
                t * t * t * a[1]
                    + 3.0 * t * t * s * b[1]
                    + 3.0 * t * s * s * c[1]
                    + s * s * s * d[1]
            };
            let dx = |s: f64| {
                let t = 1.0 - s;
                3.0 * (t * t * (b[0] - a[0]) + 2.0 * t * s * (c[0] - b[0]) + s * s * (d[0] - c[0]))
            };
            simpson(|s| -g(y(s)) * dx(s), 0.0, 1.0, 2000)
        })
        .sum()
}

/// G(y) = the integral from 0 of the round r 8's depth below the top over y, 8 - sqrt(64 -
/// (8 - y)^2) (w = 8 - y: the antiderivative of sqrt(64 - w^2) is w sqrt(64 - w^2) / 2 + 32
/// asin(w / 8)).
fn round_r8_depth_integral(y: f64) -> f64 {
    let s = |w: f64| w * (64.0 - w * w).max(0.0).sqrt() / 2.0 + 32.0 * fmath::asin(w / 8.0);
    8.0 * y + s(8.0 - y) - s(8.0)
}

/// PF1076, a polynomial NURBS footprint: a hole on [`spline_loop`] 6 deep from z 15 in the
/// round r 8's band is kept, as a cylinder hole is. One sound solid, the rounded block less
/// the hole down to the round (its area times 5 less the depth the round takes over it).
#[test]
fn a_spline_hole_in_the_band_is_kept() {
    let body = op(&the_block(), &spline_prism(15.0, 6.0), BooleanOp::Subtract);
    let (v, faces) = rounded(&body, 8.0).unwrap();
    let area = over_spline(|y| y);
    let taken = over_spline(round_r8_depth_integral);
    println!("spline hole: volume {v:.17}, faces {faces}, area {area}, taken {taken}");
    assert_near_closed_form(v, rounded_r8() - (5.0 * area - taken));
}

/// The same loop as a boss 5 tall on the top is kept (PF1076): its column is read from the
/// footprint's Bezier spans. The closed form is the rounded block plus the boss's area x 5
/// and the column between the top and the round under the footprint, by Green's theorem
/// along the spans as for the hole.
#[test]
fn a_spline_boss_in_the_band_is_kept() {
    let body = op(&the_block(), &spline_prism(20.0, 5.0), BooleanOp::Union);
    let (v, _) = rounded(&body, 8.0).unwrap();
    let area = over_spline(|y| y);
    let taken = over_spline(round_r8_depth_integral);
    assert_near_closed_form(v, rounded_r8() + 5.0 * area + taken);
}

/// The volume of the cylinder `x0, y0` radius 2 from z = 15 up under the block's front top
/// edge rounded at the constant radius `r` (independent quadrature over the disc, 400 x 400
/// midpoints): the round's top at depth `y < r` is `20 - r + sqrt(r^2 - (r - y)^2)`.
fn cylinder_under_round(r: f64) -> f64 {
    let n = 400;
    let h = 4.0 / f64::from(n);
    let mut v = 0.0;
    for i in 0..n {
        for j in 0..n {
            let (dx, dy) = (
                -2.0 + (f64::from(i) + 0.5) * h,
                -2.0 + (f64::from(j) + 0.5) * h,
            );
            if dx * dx + dy * dy > 4.0 {
                continue;
            }
            let y = 4.0 + dy;
            let top = if y >= r {
                20.0
            } else {
                20.0 - r + (r * r - (r - y) * (r - y)).sqrt()
            };
            v += (top - 15.0) * h * h;
        }
    }
    v
}

/// `PF1281`: the block's front top edge law-rounded 7 -> 9 (R0), against a body with a hole or
/// a boss: the block's top-left edge (x = 0, z = 20) is tangent to the round's end arc at the
/// arc's corner vertex and within coincidence of it for 0.012 mm, a piece that runs along the
/// arc (the pin's `classify_edge_interval` on the face's edges at that vertex), not a loose
/// span. Every op builds; the three of each pair agree (`|A| = |A n B| + |A - B|`,
/// `|A u B| = |A| + |B| - |A n B|`), and the hole's cut lies between the closed forms for the
/// constant radii at the hole's ends (the law is 7 + x / 20, x in [18, 22]).
#[test]
fn a_law_round_meets_a_hole_and_a_boss_where_an_edge_grazes_its_end_arc() {
    use scx_blend::EdgeLaw;
    use scx_surface::blend::{LawRound, Measure};
    let b = the_block();
    let e = pick(&b, [20.0, 0.0, 20.0]);
    let from = b
        .edge(e)
        .unwrap()
        .ends()
        .into_iter()
        .find(|&v| b.vertex(v).unwrap().point().x.abs() < 1e-9)
        .unwrap();
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[mm(7.0), mm(9.0)],
        from,
    )
    .unwrap();
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::law(law),
        section: Section::Circle,
    };
    let r0 = blend(&b, &[ask], &mut plain.cx(&doc)).unwrap().done.body;
    let a = volume_of(&r0);
    for tool in [cylinder_hole(), cylinder_boss()] {
        let tv = volume_of(&tool);
        let [i, s, u] = [BooleanOp::Intersect, BooleanOp::Subtract, BooleanOp::Union].map(|how| {
            let mut plain = PlainCx::new();
            let r = boolean(&r0, &tool, how, &mut plain.cx(&doc)).expect("builds");
            volume_of(&r.body)
        });
        assert!((i + s - a).abs() < 1e-6 * a, "{i} + {s} vs {a}");
        assert!(
            (u - (a + tv - i)).abs() < 1e-6 * a,
            "{u} vs {a} + {tv} - {i}"
        );
    }
    let mut plain = PlainCx::new();
    let cut = volume_of(
        &boolean(
            &r0,
            &cylinder_hole(),
            BooleanOp::Subtract,
            &mut plain.cx(&doc),
        )
        .unwrap()
        .body,
    );
    let (lo, hi) = (cylinder_under_round(8.1), cylinder_under_round(7.9));
    assert!(lo - 1e-3 < cut && cut < hi + 1e-3, "{lo} < {cut} < {hi}");
}

/// `PF1282`: a spline boss (four cubic Bezier spans, z 20..25) against a longer column of the
/// same footprint (z 10..40): the coincident walls meet span against span, and each column
/// side line at a span joint runs along the boss's wall over the boss's height only (read in
/// the cross-section, `nurbs_hits::extruded`). The intersections are the boss and the block's
/// slice of the column (closed forms by the footprint's area); the round block united with the
/// latter (the case the feature path asks for) agrees with its intersection and difference.
#[test]
fn a_spline_boss_meets_a_longer_column_of_its_footprint() {
    let doc = Document::default();
    let area = over_spline(|y| y);
    let column = spline_prism(10.0, 30.0);
    let mut plain = PlainCx::new();
    let boss = boolean(
        &spline_prism(20.0, 5.0),
        &column,
        BooleanOp::Intersect,
        &mut plain.cx(&doc),
    )
    .expect("boss n column builds");
    assert_near_closed_form(volume_of(&boss.body), 5.0 * area);
    let body = op(&the_block(), &spline_prism(20.0, 5.0), BooleanOp::Union);
    let tool = boolean(&body, &column, BooleanOp::Intersect, &mut plain.cx(&doc))
        .expect("body n column builds")
        .body;
    assert_near_closed_form(volume_of(&tool), 15.0 * area);
    let r = round(
        &the_block(),
        vec![pick(&the_block(), [20.0, 0.0, 20.0])],
        8.0,
    )
    .unwrap()
    .done
    .body;
    let (a, b) = (volume_of(&r), volume_of(&tool));
    let [i, s, u] = [BooleanOp::Intersect, BooleanOp::Subtract, BooleanOp::Union].map(|how| {
        volume_of(
            &boolean(&r, &tool, how, &mut plain.cx(&doc))
                .expect("builds")
                .body,
        )
    });
    assert!((i + s - a).abs() < 1e-6 * a, "{i} + {s} vs {a}");
    assert!((u - (a + b - i)).abs() < 1e-6 * a, "{u} vs {a} + {b} - {i}");
}

/// The front top edge of `b` rounded by the cross-section law `r0 -> r1` from its end at
/// `x = 0`: one sound solid; its volume and face count.
fn law_rounded(b: &Brep, [r0, r1]: [f64; 2]) -> Result<(f64, usize), InsertError> {
    use scx_blend::EdgeLaw;
    use scx_surface::blend::{LawRound, Measure};
    let e = pick(b, [20.0, 0.0, 20.0]);
    let from = b
        .edge(e)
        .unwrap()
        .ends()
        .into_iter()
        .find(|&v| b.vertex(v).unwrap().point().x.abs() < 1e-9)
        .unwrap();
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[mm(r0), mm(r1)],
        from,
    )
    .unwrap();
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = blend(b, &[ask], &mut plain.cx(&doc))?.done.body;
    sound(&out);
    Ok((volume_of(&out), out.faces().count()))
}

/// The block less the law round 7 -> 9 along its 40: its sections square to the edge are
/// circles of radius `r(x) = 7 + x / 20`, so it takes `(1 - pi / 4) int r^2 dx = (1 - pi / 4)
/// 20 (9^3 - 7^3) / 3`.
fn law_rounded_7_9() -> f64 {
    24000.0 - (1.0 - PI / 4.0) * 20.0 * (729.0 - 343.0) / 3.0
}

/// The column between the top and the law round 7 -> 9 under the footprint r 2 about
/// (20, 4): at `(x, y)` the round lies `r - sqrt(r^2 - (r - y)^2)` below the top, `r = 7 + x /
/// 20`. Simpson's rule over the disc, `x = 20 + 2 sin u`, `y = 4 + 2 cos u sin v`.
fn column_under_law() -> f64 {
    let inner = |u: f64| {
        let (x, h) = (20.0 + 2.0 * fmath::sin(u), 2.0 * fmath::cos(u));
        let r = 7.0 + x / 20.0;
        let depth = |v: f64| {
            let y = 4.0 + h * fmath::sin(v);
            (r - (r * r - (r - y) * (r - y)).sqrt()) * h * fmath::cos(v)
        };
        simpson(depth, -PI / 2.0, PI / 2.0, 2000) * 2.0 * fmath::cos(u)
    };
    simpson(inner, -PI / 2.0, PI / 2.0, 2000)
}

/// A hole and a boss in the band of a law round (7 -> 9 along the edge; at the footprint,
/// 18 <= x <= 22, the band is at least 7.9 wide, the footprint reaches 6): kept as under a
/// constant round, the law's least width over the footprint read from its certified range
/// (the pin trims its sheet whatever the size). The closed form is the law round's with the
/// hole's 20 pi out or the boss's in, and the column between the top and the round under the
/// footprint.
#[test]
fn features_in_a_law_round_s_band_are_kept() {
    for (boss, body) in [(true, cylinder_boss()), (false, cylinder_hole())] {
        let (v, n) = law_rounded(&body, [7.0, 9.0]).unwrap();
        let feature = if boss { 20.0 * PI } else { -20.0 * PI };
        assert_near_closed_form(v, law_rounded_7_9() + feature + column_under_law());
        assert_eq!(n, 9, "boss {boss}");
    }
}

/// A law round whose band falls short of the hole (1.5 -> 1.9: the footprint starts at
/// y = 2) leaves it as it is.
#[test]
fn a_law_band_short_of_the_feature_leaves_it() {
    let (v, n) = law_rounded(&cylinder_hole(), [1.5, 1.9]).unwrap();
    let taken = (1.0 - PI / 4.0) * 40.0 / 0.4 * (1.9f64 * 1.9 * 1.9 - 1.5f64 * 1.5 * 1.5) / 3.0;
    assert_near_closed_form(v, 24000.0 - taken - 20.0 * PI);
    assert_eq!(n, 9);
}

/// The block less the law round `r0 -> r0 + 40 k` along its 40: `(1 - pi / 4) int r^2 dx`
/// over circles of radius `r(x) = r0 + k x` (as [`law_rounded_7_9`]).
fn law_rounded_linear(r0: f64, k: f64) -> f64 {
    let r1 = r0 + 40.0 * k;
    24000.0 - (1.0 - PI / 4.0) * (r1 * r1 * r1 - r0 * r0 * r0) / (3.0 * k)
}

/// The column between the top and the law round `r(x) = r0 + k x` under the footprint r 2
/// about (20, 4), where the round takes the top (y < r): as [`column_under_law`], the disc's
/// chord at each `x` cut at the contact line `y = r`, so each piece is smooth.
fn column_under_law_to_contact(r0: f64, k: f64) -> f64 {
    let inner = |u: f64| {
        let (x, h) = (20.0 + 2.0 * fmath::sin(u), 2.0 * fmath::cos(u));
        let r = r0 + k * x;
        if h <= 0.0 || r <= 4.0 - h {
            return 0.0;
        }
        let top = fmath::asin(((r - 4.0) / h).min(1.0));
        let depth = |v: f64| {
            let y = 4.0 + h * fmath::sin(v);
            (r - (r * r - (r - y) * (r - y)).sqrt()) * h * fmath::cos(v)
        };
        simpson(depth, -PI / 2.0, top, 2000) * 2.0 * fmath::cos(u)
    };
    simpson(inner, -PI / 2.0, PI / 2.0, 2000)
}

/// A hole and a boss astride a law round's contact line (0.2 -> 12.2: 5.6 wide at x = 18,
/// 6.8 at x = 22, and the footprint reaches y = 2..6) are kept, as the pin keeps them (its
/// sections, whatever the size; pin probe: hole 23522.549173862, boss 23648.212880006, both
/// 9 faces; the pin's law round alone is 23579.309882559, its sections not the cross-section
/// circles asked here). The closed form is the law round's with the hole's 20 pi out or the
/// boss's in, and the column between the top and the round under the footprint, up to the
/// contact line. Before PF1076's astride slice the round as it is refused the hole it would
/// swallow in part (`Consumed`).
#[test]
fn features_astride_a_law_round_s_contact_line_are_kept() {
    for (boss, body) in [(true, cylinder_boss()), (false, cylinder_hole())] {
        let (v, n) = law_rounded(&body, [0.2, 12.2]).unwrap();
        let feature = if boss { 20.0 * PI } else { -20.0 * PI };
        assert_near_closed_form(
            v,
            law_rounded_linear(0.2, 0.3) + feature + column_under_law_to_contact(0.2, 0.3),
        );
        assert_eq!(n, 9, "boss {boss}");
    }
}

/// The column to the contact line, with the contact line past the whole footprint, is
/// [`column_under_law`]'s (the two quadratures checked against each other).
#[test]
fn the_column_to_the_contact_line_is_the_whole_column_inside_the_band() {
    let (a, b) = (column_under_law_to_contact(7.0, 0.05), column_under_law());
    assert!((a - b).abs() <= 1e-12 * b, "{a} vs {b}");
}

/// The cylinder r 20 x 10 with `feature` (`None`: none), its top rim rounded by the cross-section
/// radius law of Bezier values `values` from the rim's vertex, at angle 0 (PF1076, a law on a
/// rim): one sound solid; its volume and face count, or the refusal.
fn rim_law_rounded(
    feature: Option<(&Brep, BooleanOp)>,
    values: &[f64],
) -> Result<(f64, usize), InsertError> {
    use scx_blend::EdgeLaw;
    use scx_surface::blend::{LawRound, Measure};
    let c = cylinder([0.0; 3], UP, 20.0, 10.0);
    let b = match feature {
        Some((f, how)) => op(&c, f, how),
        None => c,
    };
    let e = pick_on_rim(&b, 20.0, 10.0);
    let from = b.edge(e).unwrap().ends()[0];
    assert!((b.vertex(from).unwrap().point() - Point3::new(20.0, 0.0, 10.0)).length() < 1e-9);
    let values: Vec<Length> = values.iter().map(|&v| mm(v)).collect();
    let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &values, from).unwrap();
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = blend(&b, &[ask], &mut plain.cx(&doc))?.done.body;
    sound(&out);
    Ok((volume_of(&out), out.faces().count()))
}

/// The law 3 -> 4 -> 3 (Bezier) round the rim, at angle `t` about the axis: `3 + 2 u (1 - u)`,
/// `u = t / 2 pi`.
fn rim_law(t: f64) -> f64 {
    let u = t.rem_euclid(2.0 * PI) / (2.0 * PI);
    3.0 + 2.0 * u * (1.0 - u)
}

/// The cylinder less its rim law round 3 -> 4 -> 3: its sections square to the rim lie in the
/// planes through the axis, each the spandrel of the law's radius there, so each turns about
/// the axis at its centroid (Pappus, angle by angle). Simpson's rule, 2000 spans.
fn rim_law_rounded_343() -> f64 {
    let taken = |t: f64| {
        let r = rim_law(t);
        let centroid = 20.0 - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
        spandrel(r) * centroid
    };
    PI * 400.0 * 10.0 - simpson(taken, 0.0, 2.0 * PI, 2000)
}

/// The column between the top and the rim law round under the disc r 0.5 about (0, 18): at
/// distance `rho` from the axis and angle `t` the round lies `r - sqrt(r^2 - (rho - 20 +
/// r)^2)` below the top, `r` the law there. Simpson's rule in the disc's polar coordinates.
fn rim_law_column_under_disc() -> f64 {
    let depth = |x: f64, y: f64| {
        let r = rim_law(fmath::atan2(y, x));
        let d = (x * x + y * y).sqrt() - (20.0 - r);
        if d > 0.0 {
            r - (r * r - d * d).sqrt()
        } else {
            0.0
        }
    };
    simpson(
        |s| {
            s * simpson(
                |t| depth(s * fmath::cos(t), 18.0 + s * fmath::sin(t)),
                0.0,
                2.0 * PI,
                400,
            )
        },
        0.0,
        0.5,
        400,
    )
}

/// PF1076, a law on a rim: a hole r 0.5 about (0, 18) in the band of the rim's law round
/// 3 -> 4 -> 3 (at the footprint's angles the law is about 3.37, its band 16.6 .. 20; the
/// footprint spans 17.5 .. 18.5) is kept, read against the band of the law's greatest value
/// over the footprint's span of angle (main refused it as `Consumed`). The closed form is the
/// law round's with the hole's 2 deep out and the column between the top and the round under
/// the footprint back. The pin builds no valid body for this law round, with or without a
/// feature (`law-round-on-closed-rim-invalid`).
#[test]
fn a_hole_in_a_rim_law_round_s_band_is_kept() {
    let hole = cylinder([0.0, 18.0, 8.0], UP, 0.5, 3.0);
    let (v, n) = rim_law_rounded(Some((&hole, BooleanOp::Subtract)), &[3.0, 4.0, 3.0]).unwrap();
    println!("rim law hole: volume {v:.17}, faces {n}");
    assert_near_closed_form(
        v,
        rim_law_rounded_343() - (PI * 0.25 * 2.0 - rim_law_column_under_disc()),
    );
    assert_eq!(n, 6);
}

/// A boss r 0.5 about (0, 18) in the same band, kept as the hole is: the law round's closed
/// form with the boss and the column under it.
#[test]
fn a_boss_in_a_rim_law_round_s_band_is_kept() {
    let boss = cylinder([0.0, 18.0, 10.0], UP, 0.5, 2.0);
    let (v, n) = rim_law_rounded(Some((&boss, BooleanOp::Union)), &[3.0, 4.0, 3.0]).unwrap();
    println!("rim law boss: volume {v:.17}, faces {n}");
    assert_near_closed_form(
        v,
        rim_law_rounded_343() + PI * 0.25 * 2.0 + rim_law_column_under_disc(),
    );
    assert_eq!(n, 6);
}

/// A hole r 0.5 about (16, 0), across the rim's seam, short of the rim law round's band
/// (the law there is 3 at most past the seam's rounding: the band starts at 17, the footprint
/// ends at 16.5): its span of angle wraps past the seam into both ends of the edge's
/// parameter, the law's greatest value is read over both, and the hole is left as it is. The
/// law round alone first, on its closed form.
#[test]
fn a_rim_law_band_short_of_the_feature_leaves_it() {
    let rounded = rim_law_rounded(None, &[3.0, 4.0, 3.0]).unwrap();
    assert_near_closed_form(rounded.0, rim_law_rounded_343());
    let hole = cylinder([16.0, 0.0, 8.0], UP, 0.5, 3.0);
    let (v, n) = rim_law_rounded(Some((&hole, BooleanOp::Subtract)), &[3.0, 4.0, 3.0]).unwrap();
    assert_near_closed_form(v, rim_law_rounded_343() - PI * 0.25 * 2.0);
    assert_eq!(n, 6);
}

/// The vault ([`vault_with_hole`]'s body), with the hole r 0.8 about (20, 1.35) where `hole`,
/// its front top edge rounded by the cross-section radius law 3 -> 5 from x 0: one sound
/// solid; its volume and face count, or the refusal.
fn vault_law_rounded(hole: bool) -> Result<(f64, usize), InsertError> {
    use scx_blend::EdgeLaw;
    use scx_surface::blend::{LawRound, Measure};
    let mut b = op(
        &block([0.0; 3], [40.0, 30.0, 30.0]),
        &cylinder([-10.0, 15.0, -20.0], [1.0, 0.0, 0.0], 40.0, 60.0),
        BooleanOp::Intersect,
    );
    if hole {
        b = op(
            &b,
            &cylinder([20.0, 1.35, 10.0], UP, 0.8, 30.0),
            BooleanOp::Subtract,
        );
    }
    let e = pick(&b, [20.0, 0.0, 1375f64.sqrt() - 20.0]);
    let from = b
        .edge(e)
        .unwrap()
        .ends()
        .into_iter()
        .find(|&v| b.vertex(v).unwrap().point().x.abs() < 1e-9)
        .unwrap();
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[mm(3.0), mm(5.0)],
        from,
    )
    .unwrap();
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = blend(&b, &[ask], &mut plain.cx(&doc))?.done.body;
    sound(&out);
    Ok((volume_of(&out), out.faces().count()))
}

/// The vault's round of radius `r` in its section: the round's centre height (its centre `r`
/// from the front and `40 - r` from the vault's axis) and its contact on the top.
fn vault_round_of(r: f64) -> (f64, f64) {
    let zc = -20.0 + ((40.0 - r) * (40.0 - r) - (15.0 - r) * (15.0 - r)).sqrt();
    (zc, 15.0 - (15.0 - r) * 40.0 / (40.0 - r))
}

/// What the vault's round of radius `r` takes from its section ([`vault_rounded_r4`]'s, at
/// any radius).
fn vault_take(r: f64) -> f64 {
    let (zc, contact) = vault_round_of(r);
    let p1 = fmath::acos((r - contact) / r);
    let under = zc * contact + simpson(|p| r * r * fmath::sin(p) * fmath::sin(p), 0.0, p1, 400);
    simpson(vault_top, 0.0, contact, 400) - under
}

/// The vault less its law round 3 -> 5: the section at x takes [`vault_take`] of `3 + x / 20`.
fn vault_law_rounded_3_5() -> f64 {
    40.0 * simpson(vault_top, 0.0, 30.0, 2000)
        - simpson(|x| vault_take(3.0 + x / 20.0), 0.0, 40.0, 400)
}

/// The void of the hole r 0.8 about (20, 1.35) from z 10 to the law round over it (the round
/// covers it: its contact at the hole's x is past y 2.7, the hole ends at 2.15).
fn vault_law_void() -> f64 {
    let z = |x: f64, y: f64| {
        let r = 3.0 + x / 20.0;
        vault_round_of(r).0 + (r * r - (y - r) * (y - r)).sqrt()
    };
    simpson(
        |s| {
            s * simpson(
                |t| z(20.0 + s * fmath::cos(t), 1.35 + s * fmath::sin(t)) - 10.0,
                0.0,
                2.0 * PI,
                400,
            )
        },
        0.0,
        0.8,
        400,
    )
}

/// PF1076, a law on a curved support: a hole in the band of the vault's front top edge
/// law-rounded 3 -> 5, on the vault's cylindrical top, is kept, read against the arc of the
/// law's greatest value over the footprint's span along the edge (main refused it as
/// `Consumed`). The pin keeps it too, at 22774.618578291 (22789.145001928 without the hole):
/// both off the closed form by its law round's own miss (`variable-round-law`).
#[test]
fn a_hole_in_a_law_round_s_band_on_a_cylinder_is_kept() {
    let (v, n) = vault_law_rounded(false).unwrap();
    assert_near_closed_form(v, vault_law_rounded_3_5());
    assert_eq!(n, 7);
    let (v, n) = vault_law_rounded(true).unwrap();
    println!("vault law hole: volume {v:.17}, faces {n}");
    assert_near_closed_form(v, vault_law_rounded_3_5() - vault_law_void());
    assert_eq!(n, 9);
}

/// The block with a hook on its top (a post 18..22 x 3..5 up to z 25, an arm over to y -4 at
/// z 23..25, a drop y -4..-2 down to z `floor`, clear of the front by 2), its front top edge
/// rounded r 8: the post's footprint lies in the round's band (y 0..8).
fn hooked(floor: f64) -> Result<(f64, usize), InsertError> {
    let mut b = the_block();
    for (o, s) in [
        ([18.0, 3.0, 20.0], [4.0, 2.0, 5.0]),
        ([18.0, -4.0, 23.0], [4.0, 7.5, 2.0]),
        ([18.0, -4.0, floor], [4.0, 2.0, 23.5 - floor]),
    ] {
        b = op(&b, &block(o, s), BooleanOp::Union);
    }
    rounded(&b, 8.0)
}

/// The block less its round r 8, with a boss of `boss` on it and the column between the top and
/// the round under the post's footprint 18..22 x 3..5.
fn hooked_closed_form(boss: f64) -> f64 {
    let w = |a: f64| a / 2.0 * (64.0 - a * a).sqrt() + 32.0 * fmath::asin(a / 8.0);
    let column = 4.0 * (16.0 - (w(5.0) - w(3.0)));
    24000.0 - 40.0 * spandrel(8.0) + boss + column
}

/// PF1076: a hook whose post stands in the band and whose arm and drop overhang the front,
/// all above the top's plane, is kept whole on its footprint's column (`Column::over`), at
/// the closed form; the pin gives the same (23571.452460155542, 16 faces).
#[test]
fn an_overhanging_hook_is_kept_whole() {
    let (v, n) = hooked(21.0).unwrap();
    assert_near_closed_form(v, hooked_closed_form(112.0));
    assert_eq!(n, 16);
}

/// PF1076: the same hook with its drop reaching below the top's plane (to z 15, in front of
/// the front face) takes the blend as it is, which refuses the footprint in the band as
/// `Consumed`. The truth keeps it (`hooked_closed_form(160.0)`, 23619.452460155560); the pin
/// builds the rounded block without the hook at all (`kept-boss-below-support-plane-lost`), so
/// scx refuses rather than port a lost feature.
#[test]
fn a_hook_reaching_below_its_support_s_plane_is_refused_not_lost() {
    assert!(matches!(hooked(15.0), Err(InsertError::Consumed { .. })));
}
