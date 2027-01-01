// Written for solidcorex. Apache-2.0.
//! A round that ends over a strip narrower than it is, where the end goes on past the strip as a
//! slope.
//!
//! The block is a profile in x and z, over y in [0, 11.83]. Its back is x = 0. From z = 0 its end
//! is a level strip 0.043 wide, then a floor that falls away to x = 16.3. The back's edge on the
//! side y = 0 is rounded by 1.37, so on that side the round ends past the strip.
//!
//! Asked to run on ([`EndStyle::RunOn`]) the round goes down to the floor, in one piece or in two, and
//! says how far. Asked to stop ([`EndStyle::Square`]) it ends on the strip's plane and says what it
//! leaves. Under the rule before ([`EndStyle::AsBefore`]) a floor that turns back short of the rail
//! does not cut the round.
//!
//! **Truth.** At the depth `x` from the back the round takes `r - sqrt(r^2 - (r - x)^2)` off the
//! side, from the top down to the end there: the strip's plane, or where the floor cuts it too the
//! floor. [`taken`] sums that over `x`.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, EndStyle, Size, blend_with};
use scx_brep::op::{Cx, LeftUnderRise, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::tan;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const TOP: f64 = 14.37;
const STRIP: f64 = 0.043;
const LENGTH: f64 = 16.3;
const WIDTH: f64 = 11.83;
const R: f64 = 1.37;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

/// The block, its floor falling by `slope` a unit, in two pieces that part at `parted`.
fn block(slope: f64, parted: Option<f64>) -> Brep {
    let floor = |x: f64| [x, -(x - STRIP) * slope];
    let mut profile = vec![[0.0, TOP], [0.0, 0.0], floor(STRIP)];
    profile.extend(parted.map(floor));
    profile.extend([floor(LENGTH), [LENGTH, TOP]]);
    let n = profile.len();
    let corners: Vec<Point3> = [0.0, WIDTH]
        .iter()
        .flat_map(|y| profile.iter().map(|[x, z]| Point3::new(*x, *y, *z)))
        .collect();
    let mut rings: Vec<Vec<usize>> = (0..n)
        .map(|i| vec![i, i + n, (i + 1) % n + n, (i + 1) % n])
        .collect();
    rings.push((0..n).collect());
    rings.push((n..2 * n).rev().collect());
    let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body
}

/// The radius of the half round that is the floor of [`notched`], less than the round's.
const NOTCH: f64 = 0.58;

/// The block with a half round notch for its floor: from the strip it starts level, and comes back
/// short of the rail, under the strip, where a foot of the block stands.
fn notched() -> Brep {
    let p = |x: f64, z: f64| Point2::new(x, z);
    let (from, back) = (p(STRIP, 0.0), p(STRIP, -2.0 * NOTCH));
    let deep = -3.0 * NOTCH;
    let outline = vec![
        Segment::line(p(0.0, TOP), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), from),
        Segment::arc(p(STRIP, -NOTCH), from, back, Sense::Reversed),
        Segment::line(back, p(STRIP, deep)),
        Segment::line(p(STRIP, deep), p(LENGTH, deep)),
        Segment::line(p(LENGTH, deep), p(LENGTH, TOP)),
        Segment::line(p(LENGTH, TOP), p(0.0, TOP)),
    ];
    let outline = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    // the outline's x and z are the block's, and it is drawn from y = WIDTH back to y = 0
    let at = Frame::new(Point3::new(0.0, WIDTH, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let deep = Span::new(Length::from_mm(0.0), Length::from_mm(WIDTH));
    with_cx(|cx| extrude(&outline, &at, deep, cx)).unwrap().body
}

/// What the round takes, ended at the depth `below(x)` under the strip's plane.
fn taken(below: impl Fn(f64) -> f64) -> f64 {
    // midpoints in s, x = R s^2, for the round is upright at the back
    let n = 200_000;
    (0..n)
        .map(|i| {
            let s = (f64::from(i) + 0.5) / f64::from(n);
            let x = R * s * s;
            let off = R - (R * R - (R - x) * (R - x)).sqrt();
            off * (TOP + below(x)) * 2.0 * R * s / f64::from(n)
        })
        .sum()
}

/// How far the floor that falls by `slope` is under the strip's plane.
fn fallen(slope: f64) -> impl Fn(f64) -> f64 {
    move |x| (x - STRIP).max(0.0) * slope
}

/// Rounds the back's edge on the side y = 0 of `body`, its ends by `ends`, and holds what that takes to
/// `want` and the result to a clean solid. What the round says.
fn holds(body: &Brep, ends: EndStyle, want: f64) -> Vec<WarningKind> {
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    let corners = [TOP, 0.0].map(|z| {
        let p = Point3::new(0.0, 0.0, z);
        let v = body.vertices().find(|v| v.point().distance(p) < 1e-9);
        v.unwrap().id()
    });
    let edge = body
        .edges()
        .find(|e| corners.iter().all(|v| e.ends().contains(v)));
    let ask = BlendAsk {
        edges: vec![edge.unwrap().id()],
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let done = with_cx(|cx| blend_with(body, &[ask], &opts, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done;
    let got = done.body;
    let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid);
    assert!(report.list.is_empty(), "{:?}", report.list);
    let took = vol(body) - vol(&got);
    assert!((took - want).abs() < 1e-6, "took {took}, not {want}");
    done.report.warnings.iter().map(|w| w.kind).collect()
}

fn slope(degrees: f64) -> f64 {
    tan(degrees.to_radians())
}

/// Whether the round says that it ran on, and nothing else.
fn ran_on(said: &[WarningKind]) -> bool {
    matches!(said, [WarningKind::BlendRanPastEnd { by: Some(_), .. }])
}

/// The floor falling by 5 degrees: strip and floor both cut the round that runs on.
#[test]
fn a_round_past_a_strip_is_cut_by_the_slope_it_runs_on_into() {
    let s = slope(5.0);
    let said = holds(&block(s, None), EndStyle::RunOn, taken(fallen(s)));
    assert!(ran_on(&said), "{said:?}");
}

/// The same floor in two pieces, the rail landing on the second.
#[test]
fn a_round_past_a_strip_is_cut_by_every_piece_of_the_slope() {
    let s = slope(5.0);
    let said = holds(&block(s, Some(0.58)), EndStyle::RunOn, taken(fallen(s)));
    assert!(ran_on(&said), "{said:?}");
}

/// A floor that runs on level from the strip and turns back short of the rail: the round ends on
/// the strip's plane, and the foot below is whole.
#[test]
fn a_round_past_a_strip_is_not_cut_by_a_floor_that_turns_back_short_of_it() {
    let said = holds(&notched(), EndStyle::AsBefore, taken(|_| 0.0));
    assert!(said.is_empty(), "{said:?}");
}

/// Asked to stop, the round ends on the strip's plane, before a gentle slope and a steeper one, and
/// says that it leaves a lip over the floor.
#[test]
fn a_round_that_stops_past_a_strip_ends_on_its_plane_and_says_so() {
    for degrees in [5.0, 12.0] {
        let body = block(slope(degrees), None);
        let said = holds(&body, EndStyle::Square, taken(|_| 0.0));
        assert!(
            matches!(
                said[..],
                [WarningKind::BlendStoppedUnderRise {
                    left: LeftUnderRise::Lip,
                    ..
                }]
            ),
            "{said:?}"
        );
    }
}
