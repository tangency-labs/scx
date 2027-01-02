// Written for solidcorex. Apache-2.0.
//! Rounds of a blade's foot on a round hub, the blade's outline a curve that closes on itself at an
//! angle (issue 3695): at that sharp edge, the tip, each wall goes straight on past its end under
//! [`EndStyle::Square`] and [`EndStyle::RunOn`], and the two bands of the foot meet on it.
//!
//! The volumes are worked out without the kernel, from the outline, the hub and the radius. A ball
//! of radius `r` on the hub (radius `R` about z) and on a wall has its centre over the point `q` of
//! the outline's offset by `r`, in the plane of y and z, at `x = ((R + r)^2 - q.y^2)^(1/2)`. Over a
//! place `p` of that plane the band's surface is at the least of `x - (r^2 - |q - p|^2)^(1/2)` over
//! `q`, from the wall out to where the ball touches the hub, at `y = q.y R / (R + r)`. Of the two
//! bands at a tip the lower one bounds the body, each wall carried on straight along its tangent.
//! The volume added is the integral of that height over the hub's, `(R^2 - p.y^2)^(1/2)`, by Gauss's
//! rule along the wall and across each band. The kernel fits the crease of the two bands and their
//! edges within 1e-5, which the bounds below leave room for.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerError, EndStyle, InsertError, Size, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_check::{Class, Scope, Undecided};
use scx_make::{Span, cylinder, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A cubic of an outline, in the plane of y and z.
type Cubic = [Point2; 4];

/// The spline with free ends through twelve places of an oval, spaced evenly in angle, from the
/// place `from` round to itself.
fn oval(half: [f64; 2], from: u32) -> Vec<Cubic> {
    let place = |i: u32| {
        let t = f64::from((i + from) % 12) * core::f64::consts::TAU / 12.0;
        Point2::new(half[0] * fmath::cos(t), half[1] * fmath::sin(t))
    };
    let round: Vec<Point2> = (0..=12).map(place).collect();
    fit_beziers(&round, Closure::Open).unwrap()
}

/// Two cubics from tip to tip that bend strongly into both: 1.7 the radius at one end, where a ball
/// of 1 to 2 rolls.
fn bent() -> Vec<Cubic> {
    let side = [(0.0, 8.0), (-1.5, 6.0), (-3.0, -5.0), (0.0, -8.0)];
    let there = side.map(|(y, z)| Point2::new(y, z));
    let mut back = side.map(|(y, z)| Point2::new(-y, z));
    back.reverse();
    vec![there, back]
}

/// The hub about z with the blade along x on it, the wall in two faces: from the outline's start,
/// its sharp edge, and from the start of its cubic `n / 2`. The hub's seam is at the back.
fn body(hub: f64, outline: &[Cubic]) -> Brep {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let n = outline.len();
    let joins = (0..n).map(|i| i != 0 && i != n / 2).collect();
    let cubics = outline
        .iter()
        .map(|&[start, c1, c2, end]| Segment::Cubic { start, c1, c2, end });
    let region = Region::new(cubics.collect(), Vec::new(), doc.resolution()).unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let across = Frame::new(origin, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let long = Span::new(mm(0.0), mm(2.5 * hub));
    let blade = extrude_joined(&region, &[joins], &across.unwrap(), long, &mut cx.cx(&doc));
    let low = Point3::new(0.0, 0.0, -2.0 * hub);
    let up = Frame::new(low, Vec3::new(0.0, 0.0, 1.0), Vec3::new(-1.0, 0.0, 0.0));
    let hub = cylinder(&up.unwrap(), mm(hub), mm(4.0 * hub), &mut cx.cx(&doc));
    let (hub, blade) = (hub.unwrap().body, blade.unwrap().body);
    let made = boolean(&hub, &blade, BooleanOp::Union, &mut cx.cx(&doc));
    made.unwrap().body
}

/// The edges where the blade meets the hub.
fn foot(body: &Brep, hub: f64) -> Vec<EdgeId> {
    let on = |e: &Edge| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        [0.0, 0.3, 0.7, 1.0].iter().all(|s| {
            let p = curve.point(interval.min() + interval.length() * s);
            let off = fmath::hypot(p.x, p.y) - hub;
            off.abs() < 1e-3 && p.x > 0.0 && p.z.abs() < 0.9 * hub
        })
    };
    body.edges().filter(|e| on(e)).map(Edge::id).collect()
}

/// With proofs and with samples: the crease at a tip is found another way in each.
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// `work` under `proofs`.
fn under<T>(proofs: Proofs, work: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    work(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The volume of `body`, a solid the full check finds nothing in. With proofs it may leave open whether
/// the two bands of a foot meet past their crease, where they run on nearly tangent to each other.
fn measure(body: &Brep, proofs: Proofs) -> f64 {
    let found = under(proofs, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid);
    let (list, open) = (&found.list, &found.undecided);
    assert!(
        list.is_empty() && found.carried.is_empty(),
        "{proofs:?}: {list:?}"
    );
    let pair = |u: &Undecided| matches!(u, Undecided::SsiRefused { .. });
    let left = open.iter().all(|u| proofs == Proofs::Prove && pair(u));
    assert!(left, "{proofs:?}: {open:?}");
    let read = volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    read.unwrap().value
}

/// The volume a round of `r` adds at the foot under `ends`.
fn added(
    hub: f64,
    outline: &[Cubic],
    r: f64,
    ends: EndStyle,
    proofs: Proofs,
) -> Result<f64, InsertError> {
    let body = body(hub, outline);
    let edges = foot(&body, hub);
    let round = (Size::Radius(mm(r)), Section::Circle);
    blended(&body, edges, round, ends, proofs)
}

/// The volume a blend of `edges`, the two of a foot, adds to `body` under `ends`.
fn blended(
    body: &Brep,
    edges: Vec<EdgeId>,
    (size, section): (Size, Section),
    ends: EndStyle,
    proofs: Proofs,
) -> Result<f64, InsertError> {
    assert_eq!(edges.len(), 2);
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    let made = under(proofs, |cx| blend_with(body, &asks, &opts, cx))?;
    Ok(measure(&made.done.body, proofs) - measure(body, proofs))
}

/// Each radius of `want` under `ends` adds its volume within `near`, and with samples, whose crease and
/// rails are fits of the approximation tolerance, within 5e-5 more.
fn holds(hub: f64, outline: &[Cubic], ends: EndStyle, want: &[(f64, f64)], near: f64) {
    for &(r, want) in want {
        for proofs in BOTH {
            let got = added(hub, outline, r, ends, proofs)
                .unwrap_or_else(|e| panic!("{r} {proofs:?}: {e}"));
            let off = (got - want).abs();
            let near = near + if proofs == Proofs::Sample { 5e-5 } else { 0.0 };
            assert!(off < near, "{r} {proofs:?}: {got} against {want}");
        }
    }
}

/// The part of the issue. From 3.4 on the bands never crossed at the tip while each wall went on by
/// its own curve; the volumes run on through that size with no step.
#[test]
fn rounds_of_the_issue_s_foot_meet_at_its_tip() {
    let want = [
        (3.0, 79.739_23),
        (3.3, 96.493_24),
        (3.4, 102.432_41),
        (3.5, 108.548_76),
        (4.0, 141.786_95),
    ];
    holds(20.0, &oval([12.0, 5.0], 0), EndStyle::Square, &want, 3e-5);
    holds(
        20.0,
        &oval([12.0, 5.0], 0),
        EndStyle::RunOn,
        &want[3..4],
        3e-5,
    );
}

/// The same outline begun one place on, so that the two sides of the tip are not alike: each band is
/// cut by the other wall's run past the tip, which is straight there too.
#[test]
fn rounds_meet_at_a_tip_with_two_unlike_sides() {
    let want = [(1.0, 8.856_52), (2.0, 35.448_67), (3.5, 108.595_44)];
    holds(20.0, &oval([12.0, 5.0], 1), EndStyle::Square, &want, 3e-5);
}

/// The 7.146 x 6.854 blade on a hub of 17.131, rounded 1.106.
#[test]
fn a_round_meets_at_the_tip_of_a_small_blade() {
    let want = [(1.106, 4.700_170)];
    holds(
        17.131,
        &oval([3.573, 3.427], 0),
        EndStyle::Square,
        &want,
        1e-5,
    );
}

/// Walls that bend strongly at the tip, where going on by the wall's own curve and going on straight
/// part at once. With samples each round's rail on a wall is trimmed beside its joint at the tip, and keeps no
/// corner there for the full check to find. With proofs the crease of the round of 2, which runs along that
/// joint and back over it, is found turning sharply there, and is refused by name.
#[test]
fn rounds_meet_at_a_tip_whose_walls_bend_strongly() {
    let want = [(1.0, 5.731_976), (1.05, 6.310_203), (1.35, 10.341_158)];
    holds(15.0, &bent(), EndStyle::Square, &want, 2e-5);
    let two = |proofs| added(15.0, &bent(), 2.0, EndStyle::Square, proofs);
    let got = two(Proofs::Sample).unwrap();
    assert!((got - 22.295_37).abs() < 6e-5, "{got}");
    let refused = two(Proofs::Prove).unwrap_err();
    let InsertError::CornerSolve { cause, .. } = &refused else {
        panic!("{refused:?}");
    };
    assert!(matches!(cause, CornerError::SharpCrease { .. }), "{cause}");
}

/// The style before keeps each wall's own curve past the tip and refuses where the bands then do not
/// cross, and its message names the two styles that carry the walls straight on. No other style is
/// tried in its place.
#[test]
fn the_style_before_refuses_and_names_the_two_that_close_the_tip() {
    let outline = oval([12.0, 5.0], 0);
    for (r, proofs) in [3.5, 4.0].into_iter().flat_map(|r| BOTH.map(|p| (r, p))) {
        let e = added(20.0, &outline, r, EndStyle::AsBefore, proofs).unwrap_err();
        assert!(matches!(e, InsertError::TipAsBefore { .. }), "{r}: {e:?}");
        assert_eq!(e.name(), "blend_tip_as_before");
        let told = e.to_string();
        assert!(told.contains("Square") && told.contains("RunOn"), "{told}");
    }
    // whichever edge of the foot is picked first
    let body = body(20.0, &outline);
    let mut edges = foot(&body, 20.0);
    edges.reverse();
    let round = (Size::Radius(mm(3.5)), Section::Circle);
    let e = blended(&body, edges, round, EndStyle::AsBefore, Proofs::Prove).unwrap_err();
    assert!(matches!(e, InsertError::TipAsBefore { .. }), "{e:?}");
}

/// Chamfers at the strongly bent tip: under the styles asked by name the walls go on straight, whichever
/// edge is picked first, and the style before keeps the body it had.
#[test]
fn chamfers_meet_at_a_tip_on_straight_walls() {
    let body = body(15.0, &bent());
    for (ends, want) in [
        (EndStyle::Square, [17.569_89, 74.095_87]),
        (EndStyle::RunOn, [17.569_89, 74.095_87]),
        (EndStyle::AsBefore, [17.486_05, 73.166_57]),
    ] {
        for (d, want) in [1.0, 2.0].into_iter().zip(want) {
            for (turned, proofs) in [(false, BOTH[0]), (true, BOTH[0]), (false, BOTH[1])] {
                let mut edges = foot(&body, 15.0);
                if turned {
                    edges.reverse();
                }
                let chamfer = (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
                let got = blended(&body, edges, chamfer, ends, proofs).unwrap();
                assert!((got - want).abs() < 3e-5, "{ends:?} {d}: {got} for {want}");
            }
        }
    }
}

/// A blade between two arcs, 16 long and 8 wide: its walls are cylinders and go on round themselves past
/// the tips under every style, and so do their copies on exact nets.
#[test]
fn a_blade_of_cylinders_and_its_copy_are_rounded_alike_under_every_style() {
    let hub = 20.0;
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let ends = [Point2::new(0.0, 8.0), Point2::new(0.0, -8.0)];
    let arc = |from: usize, x: f64| Segment::Arc {
        centre: Point2::new(x, 0.0),
        start: ends[from],
        end: ends[1 - from],
        sense: Sense::Forward,
    };
    let region = Region::new(
        vec![arc(0, 6.0), arc(1, -6.0)],
        Vec::new(),
        doc.resolution(),
    );
    let origin = Point3::new(0.0, 0.0, 0.0);
    let across = Frame::new(origin, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let long = Span::new(mm(0.0), mm(50.0));
    let (region, across) = (region.unwrap(), across.unwrap());
    let blade = extrude_joined(&region, &[], &across, long, &mut cx.cx(&doc));
    let low = Point3::new(0.0, 0.0, -40.0);
    let up = Frame::new(low, Vec3::new(0.0, 0.0, 1.0), Vec3::new(-1.0, 0.0, 0.0));
    let rod = cylinder(&up.unwrap(), mm(hub), mm(80.0), &mut cx.cx(&doc));
    let (rod, blade) = (rod.unwrap().body, blade.unwrap().body);
    let own = boolean(&rod, &blade, BooleanOp::Union, &mut cx.cx(&doc));
    let own = own.unwrap().body;
    let copy = scx_bodyq::nurbs_twin(&own, &[]).unwrap().body;
    for ends in [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn] {
        let [a, b] = [&own, &copy].map(|body| {
            let round = (Size::Radius(mm(2.0)), Section::Circle);
            blended(body, foot(body, hub), round, ends, Proofs::Prove).unwrap()
        });
        assert!(
            (a - 23.753_72).abs() < 3e-5 && (a - b).abs() < 3e-5,
            "{ends:?}: {a} {b}"
        );
    }
}
