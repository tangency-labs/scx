// Written for solidcorex. Apache-2.0.
//! FR5 (research 86 §4): section corners, judged against closed forms.
//!
//! The reach of a member's end past a box or round bars ports the pin's kernel tests
//! (`query::section_corners`, #23490). The rest are truths: the exterior angles of a rectilinear outline (`convex - inside = 4`),
//! the turning identity (`joint turns + arc sweeps = 2 pi` for a simple closed curve), the
//! turn of a given kink (`-2 atan(h / half)`), and a line's passage through a box (slab
//! arithmetic on a box with known sides, rotated and scaled). Where an outline turns straight back,
//! the turn is known from the shape: `pi` at a horn's tip, `-pi` at a notch's.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_frames::corners::{CornersError, RoundBar, SectionBox, corners, reach_through_rounds};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_planar::{PlanarError, Region, Segment};

fn res() -> Resolution {
    Resolution::DEFAULT
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect()
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, vec![], res()).unwrap()
}

fn polygon(pts: &[(f64, f64)]) -> Region {
    region(poly(pts))
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-12 * (1.0 + b.abs())
}

/// Convex and inside joint counts of a rectilinear outline: every turn is `+-pi/2`.
fn rectilinear_counts(r: &Region) -> (usize, usize) {
    let c = corners(r).unwrap();
    let convex = c
        .turns()
        .iter()
        .filter(|t| near(t.angle, FRAC_PI_2))
        .count();
    let inside = c
        .turns()
        .iter()
        .filter(|t| near(t.angle, -FRAC_PI_2))
        .count();
    assert_eq!(
        convex + inside,
        c.turns().len(),
        "every joint is a right angle"
    );
    (convex, inside)
}

const L: [(f64, f64); 6] = [
    (0., 0.),
    (50., 0.),
    (50., 5.),
    (5., 5.),
    (5., 50.),
    (0., 50.),
];
const CHANNEL: [(f64, f64); 8] = [
    (0., 0.),
    (40., 0.),
    (40., 50.),
    (35., 50.),
    (35., 5.),
    (5., 5.),
    (5., 50.),
    (0., 50.),
];
const TEE: [(f64, f64); 8] = [
    (0., 0.),
    (50., 0.),
    (50., 5.),
    (27.5, 5.),
    (27.5, 50.),
    (22.5, 50.),
    (22.5, 5.),
    (0., 5.),
];
const BEAM: [(f64, f64); 12] = [
    (0., 0.),
    (60., 0.),
    (60., 5.),
    (33., 5.),
    (33., 95.),
    (60., 95.),
    (60., 100.),
    (0., 100.),
    (0., 95.),
    (27., 95.),
    (27., 5.),
    (0., 5.),
];

#[test]
fn a_rectangle_has_four_convex_corners_and_is_closed() {
    let r = polygon(&[(0., 0.), (30., 0.), (30., 20.), (0., 20.)]);
    let c = corners(&r).unwrap();
    assert_eq!(c.turns().len(), 4);
    assert!(
        c.turns()
            .iter()
            .all(|t| near(t.angle, FRAC_PI_2) && !t.inside)
    );
    assert!(!c.is_open());
    assert!(c.sharpest().is_none());
    assert_eq!(c.inside_joints().count(), 0);
    assert!(near(c.total_turning(), TAU));
}

#[test]
fn a_rectangle_drawn_clockwise_measures_the_same() {
    // The region reverses it, so the corners are of the counter-clockwise outline.
    let ccw = polygon(&[(0., 0.), (30., 0.), (30., 20.), (0., 20.)]);
    let cw = polygon(&[(0., 0.), (0., 20.), (30., 20.), (30., 0.)]);
    assert!(cw.outer_reversed());
    let (a, b) = (corners(&ccw).unwrap(), corners(&cw).unwrap());
    assert_eq!(a.turns().len(), b.turns().len());
    assert!(!b.is_open());
    assert!(near(b.total_turning(), TAU));
}

#[test]
fn open_sections_have_the_inside_corners_their_shape_has() {
    // Rectilinear simple polygon: convex - inside = 4, and the inside count is the shape's.
    for (name, pts, inside) in [
        ("angle", &L[..], 1),
        ("channel", &CHANNEL[..], 2),
        ("tee", &TEE[..], 2),
        ("beam", &BEAM[..], 4),
    ] {
        let r = polygon(pts);
        let (convex, ins) = rectilinear_counts(&r);
        assert_eq!(ins, inside, "{name}");
        assert_eq!(convex - ins, 4, "{name}");
        let c = corners(&r).unwrap();
        assert!(c.is_open(), "{name}");
        assert_eq!(c.inside_joints().count(), inside, "{name}");
        assert!(near(c.total_turning(), TAU), "{name}");
    }
}

#[test]
fn the_angles_inside_corner_is_at_its_root() {
    let c = corners(&polygon(&L)).unwrap();
    let t = c.sharpest().unwrap();
    assert!(near(t.angle, -FRAC_PI_2));
    assert!(t.inside);
    assert_eq!((t.at.x, t.at.y), (5.0, 5.0));
    assert_eq!(t.joint, 3, "the segment leaving (5, 5) is the fourth");
}

/// The angle `L` with a 3 mm fillet in its root: centre (8, 8), (8, 5) to (5, 8), clockwise.
fn filleted_angle() -> Vec<Segment> {
    vec![
        Segment::line(p2(0., 0.), p2(50., 0.)),
        Segment::line(p2(50., 0.), p2(50., 5.)),
        Segment::line(p2(50., 5.), p2(8., 5.)),
        Segment::arc(p2(8., 8.), p2(8., 5.), p2(5., 8.), Sense::Reversed),
        Segment::line(p2(5., 8.), p2(5., 50.)),
        Segment::line(p2(5., 50.), p2(0., 50.)),
        Segment::line(p2(0., 50.), p2(0., 0.)),
    ]
}

#[test]
fn a_filleted_root_is_an_inward_arc_and_its_joints_are_smooth() {
    let c = corners(&region(filleted_angle())).unwrap();
    let flags = c.inward_arcs();
    assert_eq!(flags.iter().filter(|f| **f).count(), 1);
    assert!(flags[3], "the arc is the fourth segment");
    assert!(c.is_open());
    assert_eq!(
        c.inside_joints().count(),
        0,
        "the fillet leaves no sharp inside joint"
    );
    for t in c.turns().iter().filter(|t| t.joint == 3 || t.joint == 4) {
        assert!(t.angle.abs() < 1e-12, "tangent joint, got {}", t.angle);
    }
    // Four convex right angles and the arc's -pi/2 sweep: one full turn.
    assert!(near(c.total_turning(), TAU));
    assert!(c.sharpest().is_none() || c.sharpest().unwrap().angle.abs() < 1e-12);
}

#[test]
fn the_same_section_with_a_square_root_differs_only_there() {
    let filleted = corners(&region(filleted_angle())).unwrap();
    let square = corners(&polygon(&L)).unwrap();
    assert!(filleted.is_open() && square.is_open());
    assert!(filleted.inside_joints().next().is_none());
    assert!(square.inside_joints().next().is_some());
}

#[test]
fn rounded_outside_corners_and_a_stadium_are_closed() {
    // A 40 x 20 slot: two semicircles of radius 10 joined by lines, all counter-clockwise.
    let stadium = region(vec![
        Segment::line(p2(10., 0.), p2(30., 0.)),
        Segment::arc(p2(30., 10.), p2(30., 0.), p2(30., 20.), Sense::Forward),
        Segment::line(p2(30., 20.), p2(10., 20.)),
        Segment::arc(p2(10., 10.), p2(10., 20.), p2(10., 0.), Sense::Forward),
    ]);
    let c = corners(&stadium).unwrap();
    assert!(!c.is_open());
    assert!(c.inward_arcs().iter().all(|f| !f));
    assert!(
        c.turns().iter().all(|t| t.angle.abs() < 1e-12),
        "all joints tangent"
    );
    assert!(near(c.total_turning(), TAU));
}

#[test]
fn a_tube_is_closed_and_a_lone_circle_has_no_joints() {
    let tube = Region::new(
        vec![Segment::circle(p2(0., 0.), 20., Sense::Forward)],
        vec![vec![Segment::circle(p2(0., 0.), 16., Sense::Reversed)]],
        res(),
    )
    .unwrap();
    let c = corners(&tube).unwrap();
    assert!(c.turns().is_empty());
    assert!(!c.is_open());
    assert!(near(c.total_turning(), TAU));
    // A circle drawn clockwise is reversed by the region: the same closed section.
    let cw = region(vec![Segment::circle(p2(3., 4.), 7., Sense::Reversed)]);
    assert!(!corners(&cw).unwrap().is_open());
}

#[test]
fn a_hairpin_of_arcs_is_judged_by_sense_not_by_chord_area() {
    // A crescent-like outline made mostly of arcs: a half disc (radius 20, centre (0, 0))
    // with a smaller half disc (radius 10, centre (0, 0)) cut into its flat side, which
    // reverses against the loop. A chord polygon of its four vertices has the wrong sign;
    // the turning identity holds here.
    let r = region(vec![
        Segment::line(p2(-20., 0.), p2(-10., 0.)),
        Segment::arc(p2(0., 0.), p2(-10., 0.), p2(10., 0.), Sense::Reversed),
        Segment::line(p2(10., 0.), p2(20., 0.)),
        Segment::arc(p2(0., 0.), p2(20., 0.), p2(-20., 0.), Sense::Forward),
    ]);
    let c = corners(&r).unwrap();
    assert_eq!(c.inward_arcs(), &[false, true, false, false]);
    assert!(c.is_open());
    // Joints: line-arc at (-10, 0) turns the line's +x into the arc's tangent (0, -1)...
    assert!(near(c.total_turning(), TAU));
}

#[test]
fn a_kink_is_an_inside_corner_only_when_its_deviation_exceeds_the_zone() {
    // A 100 long bar whose bottom side rises by `h` over 50 and falls again: a right turn at
    // the kink of -2 atan(h / 50), whose deviation over the 50 mm sides is |angle| x 50 (about 2h).
    let zone = res().zone().mm();
    let bar = |h: f64| polygon(&[(0., 0.), (50., h), (100., 0.), (100., 30.), (0., 30.)]);
    for (h, inside) in [
        (0.1 * zone, false),
        (0.45 * zone, false),
        (0.55 * zone, true),
        (10.0 * zone, true),
        (-3.0, false),
    ] {
        let c = corners(&bar(h)).unwrap();
        let kink = c.turns().iter().find(|t| t.joint == 1).unwrap();
        let angle = -2.0 * fmath::atan(h / 50.0);
        assert!(
            (kink.angle - angle).abs() < 1e-12,
            "h {h}: {} vs {angle}",
            kink.angle
        );
        assert_eq!(kink.inside, inside, "h {h}");
        // The deviation is |angle| times the shorter adjacent chord, `hypot(50, h)`: about 2h,
        // one side continued straight past the kink.
        let chord = fmath::hypot(50.0, h);
        assert!((kink.reach - angle.abs() * chord).abs() < 1e-12 * (1.0 + kink.reach));
        assert_eq!(c.is_open(), inside, "h {h}");
    }
}

#[test]
fn the_sharpest_turn_is_the_most_inward_and_is_scale_free() {
    // A channel scaled up tenfold has the same angles: the pin's cross-product measure grew
    // a hundredfold with it.
    let scaled: Vec<(f64, f64)> = CHANNEL.iter().map(|p| (p.0 * 10.0, p.1 * 10.0)).collect();
    let a = corners(&polygon(&CHANNEL)).unwrap();
    let b = corners(&polygon(&scaled)).unwrap();
    assert!(near(
        a.sharpest().unwrap().angle,
        b.sharpest().unwrap().angle
    ));
    assert!(near(a.sharpest().unwrap().angle, -FRAC_PI_2));
    // A V notch is sharper than a right-angle one: apex (20, 5) between (40, 40) and
    // (0, 40) turns by -2 atan(35 / 20), more negative than -pi/2.
    let v = polygon(&[(0., 0.), (40., 0.), (40., 40.), (20., 5.), (0., 40.)]);
    let s = corners(&v).unwrap();
    let apex = s.sharpest().unwrap();
    assert!(near(apex.angle, -2.0 * fmath::atan(35.0 / 20.0)));
    assert!(apex.angle < -FRAC_PI_2);
    assert_eq!((apex.at.x, apex.at.y), (20.0, 5.0));
    assert!(apex.inside);
    assert!(near(s.total_turning(), TAU));
}

#[test]
fn a_cubic_outline_is_refused_by_name() {
    let r = region(vec![
        Segment::line(p2(0., 0.), p2(10., 0.)),
        Segment::cubic(p2(10., 0.), p2(14., 3.), p2(14., 7.), p2(10., 10.)),
        Segment::line(p2(10., 10.), p2(0., 10.)),
        Segment::line(p2(0., 10.), p2(0., 0.)),
    ]);
    let e = corners(&r).unwrap_err();
    assert_eq!(e, CornersError::General { segment: 1 });
    assert_eq!(e.name(), "general");
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported);
}

#[test]
fn a_hyperbola_or_bezier_outline_is_refused_by_name() {
    let rest = |mid: Segment| {
        region(vec![
            Segment::line(p2(0., 0.), p2(10., 0.)),
            mid,
            Segment::line(p2(10., 10.), p2(0., 10.)),
            Segment::line(p2(0., 10.), p2(0., 0.)),
        ])
    };
    let h = Segment::rational(p2(10., 0.), p2(14., 5.), p2(10., 10.), 2.0).unwrap();
    assert_eq!(
        corners(&rest(h)).unwrap_err(),
        CornersError::General { segment: 1 }
    );
    let b = Segment::bezier(&[
        p2(10., 0.),
        p2(13., 2.),
        p2(14., 5.),
        p2(13., 8.),
        p2(10., 10.),
    ])
    .unwrap();
    assert_eq!(
        corners(&rest(b)).unwrap_err(),
        CornersError::General { segment: 1 }
    );
}

// Tips: an outline that turns straight back at the origin, between two sides that leave it along +x.

/// One side of a tip, out to `x`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    /// Along the x axis.
    Line { x: f64 },
    /// On the circle about `(0, r)`: it bends up for `r > 0` and down for `r < 0`.
    Round { r: f64, x: f64 },
    /// On the ellipse of semi-axes 2 and 1 about `(0, 1)`, which bends up by `1 / 4` at the tip.
    Flat { x: f64 },
}

impl Side {
    /// Its curvature at the tip, positive where it bends up.
    fn bend(self) -> f64 {
        match self {
            Self::Line { .. } => 0.0,
            Self::Round { r, .. } => 1.0 / r,
            Self::Flat { .. } => 0.25,
        }
    }

    fn x(self) -> f64 {
        match self {
            Self::Line { x } | Self::Round { x, .. } | Self::Flat { x } => x,
        }
    }

    /// The side from the tip out, each point set down by `put`, which `mirrors` or doesn't.
    fn drawn(self, put: &dyn Fn(f64, f64) -> Point2, mirrors: bool) -> Segment {
        let tip = put(0.0, 0.0);
        let up = if mirrors {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        match self {
            Self::Line { x } => Segment::line(tip, put(x, 0.0)),
            Self::Round { r, x } => {
                let y = r - r.signum() * (r * r - x * x).sqrt();
                let sense = if r > 0.0 { up } else { up.reversed() };
                Segment::arc(put(0.0, r), tip, put(x, y), sense)
            }
            Self::Flat { x } => {
                let y = 1.0 - (1.0 - 0.25 * x * x).sqrt();
                let centre = put(0.0, 1.0);
                let major = put(2.0, 1.0) - centre;
                Segment::ellipse(centre, major, 0.5, [tip, put(x, y)], up)
            }
        }
    }
}

/// What lies between the two sides.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Between {
    /// The material: a horn.
    Horn,
    /// A notch in a block of material.
    Notch,
}

impl Between {
    const BOTH: [Self; 2] = [Self::Horn, Self::Notch];

    fn turn(self) -> f64 {
        match self {
            Self::Horn => PI,
            Self::Notch => -PI,
        }
    }

    /// Whether `turn` is the one of its tip, straight back but for rounding.
    fn is_read(self, turn: f64) -> bool {
        near(turn, self.turn())
    }

    /// The outline whose tip the two sides make, `lower` and `upper` from the tip out. `block` sets
    /// down the block's corners.
    fn outline(
        self,
        lower: Segment,
        upper: Segment,
        xs: [f64; 2],
        block: &dyn Fn(f64, f64) -> Point2,
    ) -> Vec<Segment> {
        let corners = match self {
            Self::Horn => vec![lower.end(), upper.end()],
            Self::Notch => vec![
                upper.end(),
                block(xs[1], 3.0),
                block(-3.0, 3.0),
                block(-3.0, -3.0),
                block(xs[0], -3.0),
                lower.end(),
            ],
        };
        let closing = corners
            .windows(2)
            .filter(|w| w[0] != w[1])
            .map(|w| Segment::line(w[0], w[1]));
        let (first, last) = match self {
            Self::Horn => (lower, upper),
            Self::Notch => (upper, lower),
        };
        [first]
            .into_iter()
            .chain(closing)
            .chain([last.reversed()])
            .collect()
    }
}

/// The sides, each above the one before it beside the tip, with curvatures -1, -1/2, 0, 1/4, 1/2, 1.
const SIDES: [Side; 6] = [
    Side::Round { r: -1.0, x: 0.6 },
    Side::Round { r: -2.0, x: 1.2 },
    Side::Line { x: 0.9 },
    Side::Flat { x: 1.2 },
    Side::Round { r: 2.0, x: 1.2 },
    Side::Round { r: 1.0, x: 0.6 },
];

/// Every pair of [`SIDES`], the lower one first.
fn pairs() -> impl Iterator<Item = [Side; 2]> {
    (0..SIDES.len()).flat_map(|i| (i + 1..SIDES.len()).map(move |j| [SIDES[i], SIDES[j]]))
}

fn tip_outline(
    between: Between,
    [lower, upper]: [Side; 2],
    put: &dyn Fn(f64, f64) -> Point2,
    mirrors: bool,
) -> Vec<Segment> {
    let xs = [lower, upper].map(Side::x);
    let drawn = |s: Side| s.drawn(put, mirrors);
    between.outline(drawn(lower), drawn(upper), xs, put)
}

/// `p` a quarter turn on `quarters` times, mirrored first or not, each zero given as `zero`.
fn quartered(quarters: usize, mirrors: bool, zero: f64) -> impl Fn(f64, f64) -> Point2 {
    move |x, y| {
        let mut p = [if mirrors { -x } else { x }, y];
        for _ in 0..quarters {
            p = [-p[1], p[0]];
        }
        let [x, y] = p.map(|v| if v == 0.0 { zero } else { v });
        p2(x, y)
    }
}

/// [`tip_outline`] with the upper side turned about the tip by `open`, up for more than 0 and into
/// the lower one for less.
fn opened(
    between: Between,
    [lower, upper]: [Side; 2],
    open: f64,
    put: &dyn Fn(f64, f64) -> Point2,
    mirrors: bool,
) -> Vec<Segment> {
    let (sin, cos) = fmath::sin_cos(open);
    let turned = |x: f64, y: f64| p2(x * cos - y * sin, x * sin + y * cos);
    let high = |x: f64, y: f64| {
        let p = turned(x, y);
        put(p.x, p.y)
    };
    let end = upper.drawn(&turned, false).end();
    between.outline(
        lower.drawn(put, mirrors),
        upper.drawn(&high, mirrors),
        [lower.x(), end.x],
        put,
    )
}

/// The turn at `tip` and the outline's whole turning, at the resolution `res`.
fn measured(outline: Vec<Segment>, tip: Point2, res: Resolution, case: &str) -> [f64; 2] {
    let r = Region::new(outline, vec![], res).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let c = corners(&r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let turn = c.turns().iter().find(|t| t.at == tip).unwrap();
    assert_eq!(turn.inside, turn.angle < 0.0, "{case}");
    assert_eq!(
        c.inside_joints().any(|t| t.at == tip),
        turn.inside,
        "{case}"
    );
    [turn.angle, c.total_turning()]
}

/// An ellipse's own turning is not summed, so only without one is the whole turning asked.
fn has_ellipse(outline: &[Segment]) -> bool {
    outline.iter().any(|s| matches!(s, Segment::Ellipse { .. }))
}

/// The turn at `tip` of an outline that turns once in all.
fn turn_at(outline: Vec<Segment>, tip: Point2, case: &str) -> f64 {
    let flat = has_ellipse(&outline);
    let [turn, whole] = measured(outline, tip, res(), case);
    assert!(flat || near(whole, TAU), "{case}: {whole}");
    turn
}

/// Every pair of sides, in four directions and mirrored, with either zero in the coordinates, drawn
/// either way round and from every segment on.
#[test]
fn a_horn_is_convex_and_a_notch_an_inside_corner_whatever_the_zeros() {
    for quarters in 0..4 {
        for (mirrors, zero) in [(false, 0.0), (false, -0.0), (true, 0.0), (true, -0.0)] {
            let put = quartered(quarters, mirrors, zero);
            for (sides, between) in pairs().flat_map(|s| Between::BOTH.map(|b| (s, b))) {
                let drawn = tip_outline(between, sides, &put, mirrors);
                let back: Vec<Segment> = drawn.iter().rev().map(Segment::reversed).collect();
                for (way, outline) in [drawn, back].into_iter().enumerate() {
                    for first in 0..outline.len() {
                        let mut from = outline.clone();
                        from.rotate_left(first);
                        let case = format!(
                            "{between:?} of {sides:?}, {quarters} quarters, mirrored {mirrors}, \
                             zero {zero:?}, way {way}, from {first}"
                        );
                        let turn = turn_at(from, put(0.0, 0.0), &case);
                        assert!(between.is_read(turn), "{case}: {turn}");
                    }
                }
            }
        }
    }
}

/// Turned by any angle and moved, the tangents at the tip are opposite only to a rounding.
#[test]
fn a_tip_that_rounding_opens_or_closes_is_still_a_tip() {
    for degrees in (0..360_u32).step_by(5) {
        let (sin, cos) = fmath::sin_cos(f64::from(degrees).to_radians());
        let put = |x: f64, y: f64| p2(137.3 + x * cos - y * sin, -55.1 + x * sin + y * cos);
        for (sides, between) in pairs().flat_map(|s| Between::BOTH.map(|b| (s, b))) {
            let case = format!("{between:?} of {sides:?} at {degrees} degrees");
            let outline = tip_outline(between, sides, &put, false);
            let turn = turn_at(outline, put(0.0, 0.0), &case);
            assert!(between.is_read(turn), "{case}: {turn}");
        }
    }
}

/// The upper side turned away from the lower one by `open`: the turn is the angle that is left.
#[test]
fn a_tip_opened_by_a_little_turns_by_what_is_left() {
    let turned = |sides: [Side; 2], between: Between, open: f64| {
        let case = format!("{between:?} of {sides:?}, opened by {open:e}");
        turn_at(
            opened(between, sides, open, &p2, false),
            p2(0.0, 0.0),
            &case,
        )
    };
    for (sides, between) in pairs().flat_map(|s| Between::BOTH.map(|b| (s, b))) {
        for open in [0.0, 1e-16, -1e-16, 1e-15, -1e-15] {
            let turn = turned(sides, between, open);
            assert!(between.is_read(turn), "{sides:?} {open:e}: {turn}");
        }
        for open in [1e-12, 1e-9, 1e-6, 1e-3] {
            let (turn, tip) = (turned(sides, between, open), between.turn());
            let left = tip - open * tip.signum();
            assert!((turn - left).abs() < 2e-14, "{sides:?} {open:e}: {turn}");
            assert!(turn.abs() < PI, "{sides:?} {open:e}");
        }
    }
    // Bends that lean together don't matter to a tip that is open: a lens's end.
    let lens = [Side::Round { r: 1.0, x: 0.28 }, Side::Line { x: 0.28 }];
    assert!(near(turned(lens, Between::Horn, 0.3), PI - 0.3));
    assert!(near(turned(lens, Between::Notch, 0.3), 0.3 - PI));
}

/// Turned into the lower side instead, the upper one crosses it a little way on. Between the tip and
/// the crossing two circles of curvatures `u` and `l` are `t` apart at most where the angle `g`
/// between them has `4 sin^2(g / 2) = 2 t |u - l| + t^2 u l`, by their centres' distance. Below the
/// resolution that is not there and the tip stays what it is, above it the angle decides: at two
/// resolutions, for every pair, in four directions, mirrored, and drawn both ways round.
#[test]
fn a_lens_thinner_than_the_resolution_is_not_there() {
    for (zone, part) in [(1e-5, 0.9), (1e-5, 1.1), (1e-3, 0.9), (1e-3, 1.1)] {
        let res = Resolution::new(Length::from_mm(zone)).unwrap();
        for (sides, between) in pairs().flat_map(|s| Between::BOTH.map(|b| (s, b))) {
            let ([l, u], thick) = (sides.map(Side::bend), part * zone);
            let square = 2.0 * thick * (u - l).abs() + thick * thick * u * l;
            let into = 2.0 * fmath::asin(0.5 * square.sqrt());
            let (turn, whole) = if part < 1.0 {
                (between.turn(), TAU)
            } else {
                let angle = (into - PI) * between.turn().signum();
                (angle, TAU - 2.0 * between.turn())
            };
            for (quarters, mirrors) in (0..4).flat_map(|q| [(q, false), (q, true)]) {
                let put = quartered(quarters, mirrors, 0.0);
                let drawn = opened(between, sides, -into, &put, mirrors);
                let back: Vec<Segment> = drawn.iter().rev().map(Segment::reversed).collect();
                for (way, outline) in [drawn, back].into_iter().enumerate() {
                    let case = format!(
                        "{between:?} of {sides:?}, {part} of {zone}, {quarters} quarters, \
                         mirrored {mirrors}, way {way}"
                    );
                    let flat = has_ellipse(&outline);
                    let [got, all] = measured(outline, put(0.0, 0.0), res, &case);
                    assert!(near(got, turn), "{case}: {got}, expected {turn}");
                    // a tip that is read as straight back is so by `into` too much or too little
                    let slack = if part < 1.0 { 1.01 * into } else { 1e-11 };
                    assert!(flat || (all - whole).abs() < slack, "{case}: {all}");
                }
            }
        }
    }
}

/// The unit circle and a line turned into it, a chord: their lens is `1 - cos` of the angle thick. At
/// 1e-9 that is 5e-19, and a millionth of the resolution below and above it the limit holds too.
#[test]
fn a_line_turned_into_an_arc_by_a_hair_leaves_the_tip_as_it_is() {
    let zone = res().zone().mm();
    let at = |part: f64| 2.0 * fmath::asin((0.5 * part * zone).sqrt());
    let sides = [Side::Round { r: -1.0, x: 0.6 }, Side::Line { x: 0.9 }];
    for (into, there) in [
        (1e-12, false),
        (1e-9, false),
        (1e-6, false),
        (at(1.0 - 1e-6), false),
        (at(1.0 + 1e-6), true),
        (at(1.2), true),
    ] {
        for (between, mirrors) in Between::BOTH
            .into_iter()
            .flat_map(|b| [(b, false), (b, true)])
        {
            let case = format!("{between:?}, {into:e}, mirrored {mirrors}");
            let put = quartered(0, mirrors, 0.0);
            let outline = opened(between, sides, -into, &put, mirrors);
            let [turn, whole] = measured(outline, p2(0.0, 0.0), res(), &case);
            let tip = between.turn();
            let (want, all) = if there {
                ((into - PI) * tip.signum(), TAU - 2.0 * tip)
            } else {
                (tip, TAU)
            };
            assert!((turn - want).abs() < 1e-13, "{case}: {turn}");
            assert!((all - whole).abs() <= into + 1e-11, "{case}: {whole}");
        }
    }
}

/// A circle's arc and its chord that are less than the resolution apart are no region, so their
/// corners are never asked for.
#[test]
fn an_arc_and_its_chord_thinner_than_the_resolution_are_no_region() {
    let (sin, cos) = fmath::sin_cos(3e-3);
    let (from, to) = (p2(-sin, -cos), p2(sin, -cos));
    let arc = Segment::arc(p2(0.0, 0.0), from, to, Sense::Forward);
    let e = Region::new(vec![arc, Segment::line(to, from)], vec![], res()).unwrap_err();
    assert!(matches!(e, PlanarError::Touching { .. }), "{e:?}");
}

/// An ellipse's arc and its chord are a region however thin, `1 - cos` of half the arc's angle here,
/// and all of it is the lens between them. Both ends are convex, with the chord in one piece or two.
#[test]
fn a_thin_lens_of_an_ellipse_keeps_its_corners() {
    for half in [1e-3, 3e-3] {
        let (sin, cos) = fmath::sin_cos(half);
        assert!(1.0 - cos < res().zone().mm());
        // the ellipse's tangent at its arc's ends, against the chord
        let left = fmath::atan(0.5 * sin / cos);
        for quarters in 0..4 {
            let put = quartered(quarters, false, 0.0);
            let [from, middle, to] = [-2.0 * sin, 0.0, 2.0 * sin].map(|x| put(x, 1.0 - cos));
            let centre = put(0.0, 1.0);
            let major = put(2.0, 1.0) - centre;
            let arc = Segment::ellipse(centre, major, 0.5, [from, to], Sense::Forward);
            let whole = vec![arc, Segment::line(to, from)];
            let halved = vec![arc, Segment::line(to, middle), Segment::line(middle, from)];
            for (outline, tip) in [whole, halved].iter().flat_map(|o| [(o, from), (o, to)]) {
                let case = format!("{half}, {quarters} quarters, {} segments", outline.len());
                let [turn, _] = measured(outline.clone(), tip, res(), &case);
                assert!((turn - (PI - left)).abs() < 1e-12, "{case}: {turn}");
            }
        }
    }
}

/// What runs from one corner of a [`Cut`] to the next.
#[derive(Debug, Clone, Copy)]
enum Edge {
    Line,
    Arc {
        centre: (f64, f64),
        sense: Sense,
    },
    /// The longer semi-axis, the first, is along x.
    Ellipse {
        centre: (f64, f64),
        semi_axes: [f64; 2],
        sense: Sense,
    },
}

impl Edge {
    /// The same edge run from its other end.
    fn back(mut self) -> Self {
        if let Self::Arc { sense, .. } | Self::Ellipse { sense, .. } = &mut self {
            *sense = sense.reversed();
        }
        self
    }

    /// The edge between two corners, each point set down by `put`, which `mirrors` or doesn't.
    fn drawn(
        self,
        [from, to]: [Point2; 2],
        put: &dyn Fn(f64, f64) -> Point2,
        mirrors: bool,
    ) -> Segment {
        let seen = |sense: Sense| if mirrors { sense.reversed() } else { sense };
        match self {
            Self::Line => Segment::line(from, to),
            Self::Arc {
                centre: (x, y),
                sense,
            } => Segment::arc(put(x, y), from, to, seen(sense)),
            Self::Ellipse {
                centre: (x, y),
                semi_axes: [long, short],
                sense,
            } => {
                let centre = put(x, y);
                let major = put(x + long, y) - centre;
                Segment::ellipse(centre, major, short / long, [from, to], seen(sense))
            }
        }
    }
}

/// A counter-clockwise outline: each corner and the edge that leaves it.
struct Cut {
    name: &'static str,
    outline: Vec<((f64, f64), Edge)>,
    /// The corners asked about, and the turn at each of them.
    tips: Vec<usize>,
    turn: f64,
    /// Resolutions past the thickness of the lens of the two circles that the edges bend as there.
    zones: [f64; 2],
}

/// The cap of an ellipse of semi-axes 2 and 1, 0.122 deep, under a line, an arc of radius 10 and an arc
/// of another ellipse, which both sag into it. The ellipse meets them a fifth farther on than its
/// circle of curvature does, or more.
fn caps() -> Vec<Cut> {
    let (sin, cos) = fmath::sin_cos(0.5);
    let (x, y) = (2.0 * sin, 1.0 - cos);
    let below = Edge::Ellipse {
        centre: (0.0, 1.0),
        semi_axes: [2.0, 1.0],
        sense: Sense::Forward,
    };
    // the tangents' slants at the ends, by the circle's and the ellipse's parameter there
    let steep = fmath::atan(0.5 * sin / cos);
    let (round, flat) = (fmath::asin(x / 10.0), fmath::asin(x / 3.0));
    let arc = Edge::Arc {
        centre: (0.0, y + 10.0 * fmath::cos(round)),
        sense: Sense::Reversed,
    };
    let ellipse = Edge::Ellipse {
        centre: (0.0, y + 0.5 * fmath::cos(flat)),
        semi_axes: [3.0, 0.5],
        sense: Sense::Reversed,
    };
    let bent = fmath::atan(fmath::tan(flat) / 6.0);
    [
        ("a cap and its chord", Edge::Line, 0.0, [0.11, 0.13]),
        ("a cap under an arc", arc, round, [0.07, 0.11]),
        ("a cap under an ellipse", ellipse, bent, [0.09, 0.11]),
    ]
    .map(|(name, above, slant, zones)| Cut {
        name,
        outline: vec![((-x, y), below), ((x, y), above)],
        tips: vec![0, 1],
        turn: PI - (steep - slant),
        zones,
    })
    .into()
}

/// A slim piece from the sharp end of an ellipse of semi-axes 50 and 0.2, its other side a line, an arc
/// of radius 5000 or an arc of another ellipse, which doesn't meet the first again; and the same shape
/// as a notch in a block.
fn slim_pieces() -> Vec<Cut> {
    let tip = (50.0, 0.0);
    let (high, low) = ((0.0, 0.2), (0.0, 0.1));
    let over = Edge::Ellipse {
        centre: (0.0, 0.0),
        semi_axes: [50.0, 0.2],
        sense: Sense::Forward,
    };
    // the arc's centre, under the middle of its chord and square to it
    let chord = fmath::hypot(50.0, 0.1);
    let off = (5000.0 * 5000.0 - 0.25 * chord * chord).sqrt() / chord;
    let centre = (25.0 - 0.1 * off, 0.05 - 50.0 * off);
    let arc = Edge::Arc {
        centre,
        sense: Sense::Reversed,
    };
    // `x^2 / 3333.3 + (y + 0.1)^2 / 0.04 = 1` at both ends
    let ellipse = Edge::Ellipse {
        centre: (0.0, -0.1),
        semi_axes: [(2500.0_f64 / 0.75).sqrt(), 0.2],
        sense: Sense::Reversed,
    };
    // each with how much it rises from the tip, a unit to the left
    let sides = [
        (["a slim piece", "a slim notch"], Edge::Line, 0.1 / 50.0),
        (
            ["a slim piece over an arc", "a slim notch over an arc"],
            arc,
            (50.0 - centre.0) / -centre.1,
        ),
        (
            [
                "a slim piece over an ellipse",
                "a slim notch over an ellipse",
            ],
            ellipse,
            50.0 * 0.75 / 2500.0 * 0.04 / 0.1,
        ),
    ];
    let cuts = |([piece, notch], under, rise): ([&'static str; 2], Edge, f64)| {
        // the ellipse leaves the tip square to its long axis
        let turn = FRAC_PI_2 + fmath::atan(rise);
        let zones = [1e-3, 2e-3];
        let block = [low, (0.0, -3.0), (60.0, -3.0), (60.0, 3.0), (0.0, 3.0)];
        [
            Cut {
                name: piece,
                outline: vec![(tip, over), (high, Edge::Line), (low, under)],
                tips: vec![0],
                turn,
                zones,
            },
            Cut {
                name: notch,
                outline: [(high, over.back()), (tip, under.back())]
                    .into_iter()
                    .chain(block.map(|corner| (corner, Edge::Line)))
                    .collect(),
                tips: vec![1],
                turn: -turn,
                zones,
            },
        ]
    };
    sides.into_iter().flat_map(cuts).collect()
}

/// An ellipse leaves the circle it bends as at a corner, and the corner is as convex, or as much an
/// inside one, as its angle says, though the circles of the two edges cross there with less than the
/// resolution between them.
#[test]
fn an_ellipse_that_leaves_its_circle_keeps_its_corners() {
    for cut in caps().into_iter().chain(slim_pieces()) {
        for (quarters, mirrors) in (0..4).flat_map(|q| [(q, false), (q, true)]) {
            let put = quartered(quarters, mirrors, 0.0);
            let corners: Vec<Point2> = cut.outline.iter().map(|&((x, y), _)| put(x, y)).collect();
            let ends = corners.iter().zip(corners.iter().cycle().skip(1));
            let outline: Vec<Segment> = ends
                .zip(&cut.outline)
                .map(|((&from, &to), (_, edge))| edge.drawn([from, to], &put, mirrors))
                .collect();
            let back: Vec<Segment> = outline.iter().rev().map(Segment::reversed).collect();
            for (way, outline) in [outline, back].into_iter().enumerate() {
                for (&tip, zone) in cut.tips.iter().flat_map(|t| cut.zones.map(|z| (t, z))) {
                    let case = format!(
                        "{}, corner {tip}, resolution {zone}, {quarters} quarters, mirrored \
                         {mirrors}, way {way}",
                        cut.name
                    );
                    let res = Resolution::new(Length::from_mm(zone)).unwrap();
                    let [turn, _] = measured(outline.clone(), corners[tip], res, &case);
                    let want = cut.turn;
                    assert!((turn - want).abs() < 1e-9, "{case}: {turn}, not {want}");
                }
            }
        }
    }
}

/// A region takes an arc whose ends aren't equally far from its centre, here 0.608 and 0.666 at a
/// resolution of 0.1. With its chord both corners are convex: by the chord and the square to the radius
/// at each end.
#[test]
fn an_arc_whose_ends_are_not_equally_far_from_its_centre_keeps_its_corners() {
    let corners = [(0.6331, 0.0286), (0.1624, 0.6126)];
    let turns = [2.577_009_370_191, 2.450_107_995_011];
    for (quarters, mirrors) in (0..4).flat_map(|q| [(q, false), (q, true)]) {
        let put = quartered(quarters, mirrors, 0.0);
        let [from, to] = corners.map(|(x, y)| put(x, y));
        let sense = if mirrors {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let arc = Segment::arc(put(0.0294, -0.0404), from, to, sense);
        let outline = vec![arc, Segment::line(to, from)];
        let back: Vec<Segment> = outline.iter().rev().map(Segment::reversed).collect();
        for (way, outline) in [outline, back].into_iter().enumerate() {
            for (tip, want) in [from, to].into_iter().zip(turns) {
                let case = format!("{tip:?}, {quarters} quarters, mirrored {mirrors}, way {way}");
                let res = Resolution::new(Length::from_mm(0.1)).unwrap();
                let [turn, _] = measured(outline.clone(), tip, res, &case);
                assert!((turn - want).abs() < 1e-9, "{case}: {turn}, not {want}");
            }
        }
    }
}

/// An arc of the ellipse and one of the circle of radius 2.5 about `(0, 2.5)` touch at the origin
/// and meet at `(2, 1)`: a closed outline of two segments, a horn.
#[test]
fn an_outline_of_two_segments_has_a_tip_too() {
    let sides = [Side::Flat { x: 2.0 }, Side::Round { r: 2.5, x: 2.0 }];
    for quarters in 0..4 {
        for zero in [0.0, -0.0] {
            let put = quartered(quarters, false, zero);
            let outline = tip_outline(Between::Horn, sides, &put, false);
            assert_eq!(outline.len(), 2);
            let swapped = vec![outline[1], outline[0]];
            let back: Vec<Segment> = outline.iter().rev().map(Segment::reversed).collect();
            for outline in [outline, swapped, back] {
                let case = format!("{quarters} quarters, zero {zero:?}");
                let turn = turn_at(outline, put(0.0, 0.0), &case);
                assert!(Between::Horn.is_read(turn), "{case}: {turn}");
            }
        }
    }
}

/// The circle of radius 4 bends as the ellipse does at the tip and leaves it by `3 x^4 / 512` only,
/// so a region has the two beside each other only at a coarse resolution.
#[test]
fn a_tip_between_equal_bends_is_refused_by_name() {
    let coarse = Resolution::new(Length::from_mm(0.05)).unwrap();
    let asked =
        |r: f64, open: f64, between: Between, (quarters, zero, back): (usize, f64, bool)| {
            let put = quartered(quarters, false, zero);
            let sides = [Side::Round { r, x: 1.92 }, Side::Flat { x: 1.92 }];
            let mut outline = opened(between, sides, open, &put, false);
            if back {
                outline = outline.iter().rev().map(Segment::reversed).collect();
            }
            let region = Region::new(outline, vec![], coarse).unwrap();
            let tip = put(0.0, 0.0);
            let starts = |s: &Segment| s.start() == tip;
            let joint = region.outer().segments().iter().position(starts).unwrap();
            let turn =
                corners(&region).map(|c| c.turns().iter().find(|t| t.at == tip).unwrap().angle);
            (joint, turn)
        };
    for quarters in 0..4 {
        for (zero, back) in [(0.0, false), (-0.0, false), (0.0, true), (-0.0, true)] {
            for between in Between::BOTH {
                let drawn = (quarters, zero, back);
                // Turned a little either way the two are still less than the resolution apart as
                // far as they bend alike: by their length of 2 times the angle at most.
                for open in [0.0, 1e-9, -1e-9, 0.01, -0.01] {
                    let (joint, turn) = asked(4.0, open, between, drawn);
                    let e = turn.unwrap_err();
                    assert_eq!(e, CornersError::EqualBends { joint }, "{open}");
                    assert_eq!(e.name(), "equal_bends");
                    assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported);
                    assert!(e.to_string().contains("equal bends"));
                }
                // by more than that, or with bends that are all but equal, they tell
                let (_, turn) = asked(4.0, 0.03, between, drawn);
                let left = between.turn() - 0.03 * between.turn().signum();
                assert!(near(turn.unwrap(), left), "{between:?} {quarters}");
                let (_, turn) = asked(4.001, 0.0, between, drawn);
                assert!(between.is_read(turn.unwrap()), "{between:?} {quarters}");
            }
        }
    }
}

// The box: a 4 x 2 rectangle in the z = 0 plane, corners at (0,0), (4,0), (4,2), (0,2).
fn rect(scale: f64) -> [Point3; 4] {
    [(0., 0.), (4., 0.), (4., 2.), (0., 2.)].map(|(x, y)| Point3::new(x * scale, y * scale, 0.0))
}

fn the_box() -> SectionBox {
    SectionBox::new(rect(1.0), res()).unwrap()
}

#[test]
fn a_line_leaves_the_box_at_the_nearer_slab() {
    let b = the_box();
    // From the centre (2, 1) along +x: the x slab ends 2 away, the y slab is never met.
    let p = b
        .passage(Point3::new(2., 1., 0.), Vec3::new(5., 0., 0.))
        .unwrap();
    assert_eq!(p.exit(), Some(2.0));
    assert_eq!(p.enter, -2.0);
    // Along +y: 1 away.
    assert_eq!(
        b.passage(Point3::new(2., 1., 0.), Vec3::new(0., 1., 0.))
            .unwrap()
            .exit(),
        Some(1.0)
    );
    // Along the diagonal (1, 1)/sqrt 2 from the centre: the y slab at distance sqrt 2.
    let d = b
        .passage(Point3::new(2., 1., 0.), Vec3::new(1., 1., 0.))
        .unwrap();
    assert!(near(d.exit().unwrap(), 2f64.sqrt()));
    // Backwards along -x is the same slab seen from behind: exit is still the far side of
    // the line's interval, 2 along -x is the start of the interval, so exit is +2 along +x.
    let back = b
        .passage(Point3::new(2., 1., 0.), Vec3::new(-1., 0., 0.))
        .unwrap();
    assert_eq!(back.exit(), Some(2.0));
    // A direction with a z part leaves through the same slabs: the box is without end.
    let up = b
        .passage(Point3::new(2., 1., 7.), Vec3::new(1., 0., 100.))
        .unwrap();
    let k = 1.0 / (1.0f64 + 100.0 * 100.0).sqrt();
    assert!(near(up.exit().unwrap(), 2.0 / k));
}

#[test]
fn a_line_along_a_slab_never_leaves_it_and_along_both_never_leaves() {
    let b = the_box();
    // Along z through the box: inside both slabs forever.
    let z = b
        .passage(Point3::new(1., 1., 0.), Vec3::new(0., 0., 3.))
        .unwrap();
    assert_eq!((z.enter, z.exit), (f64::NEG_INFINITY, f64::INFINITY));
    assert!(z.hits());
    assert_eq!(z.exit(), None);
    // Along z outside the box: it misses (the pin read this as "never leaves").
    let miss = b
        .passage(Point3::new(9., 1., 0.), Vec3::new(0., 0., 3.))
        .unwrap();
    assert!(!miss.hits());
    assert_eq!(miss.exit(), None);
    // Along +x but outside the y slab: misses too.
    assert!(
        !b.passage(Point3::new(1., 5., 0.), Vec3::new(1., 0., 0.))
            .unwrap()
            .hits()
    );
}

#[test]
fn a_nearly_parallel_line_has_a_far_crossing_not_a_snap() {
    let b = the_box();
    // 1e-12 off the x axis: the y slab is crossed 1e12 away, the x slab 2 away: exit 2.
    let p = b
        .passage(Point3::new(2., 1., 0.), Vec3::new(1.0, 1e-12, 0.0))
        .unwrap();
    assert!(near(p.exit().unwrap(), 2.0));
    // A box that is thin in x and long in y, line nearly along y: the far crossing is real.
    let thin = SectionBox::new(
        [(0., 0.), (1., 0.), (1., 1000.), (0., 1000.)].map(|(x, y)| Point3::new(x, y, 0.0)),
        res(),
    )
    .unwrap();
    let q = thin
        .passage(Point3::new(0.5, 500.0, 0.0), Vec3::new(1e-9, 1.0, 0.0))
        .unwrap();
    assert!(near(q.exit().unwrap(), 500.0));
    let r = thin
        .passage(Point3::new(0.5, 500.0, 0.0), Vec3::new(1.0, 1e-9, 0.0))
        .unwrap();
    assert!((r.exit().unwrap() - 0.5).abs() < 1e-9);
}

#[test]
fn the_passage_is_covariant_with_a_rotation_and_a_scale() {
    // Rotate the box and the line together about z by 0.7 rad and scale by 3: exits scale.
    let (s, c) = (fmath::sin(0.7), fmath::cos(0.7));
    let rot = |p: Point3| {
        Point3::new(
            3.0 * (c * p.x - s * p.y),
            3.0 * (s * p.x + c * p.y),
            3.0 * p.z,
        )
    };
    let rotv = |v: Vec3| Vec3::new(c * v.x - s * v.y, s * v.x + c * v.y, v.z);
    let base = the_box();
    let moved = SectionBox::new(rect(1.0).map(rot), res()).unwrap();
    for (end, dir) in [
        (Point3::new(2., 1., 0.), Vec3::new(1., 0.3, 0.)),
        (Point3::new(0.5, 1.5, 2.0), Vec3::new(-0.4, 1., 0.9)),
        (Point3::new(3.9, 0.1, 0.0), Vec3::new(-1., -0.2, 0.)),
    ] {
        let a = base.passage(end, dir).unwrap();
        let b = moved.passage(rot(end), rotv(dir)).unwrap();
        assert!(
            near(3.0 * a.exit, b.exit) && near(3.0 * a.enter, b.enter),
            "{a:?} {b:?}"
        );
    }
}

#[test]
fn exit_point_lies_on_a_side_of_the_box() {
    let b = the_box();
    let end = Point3::new(1.0, 0.5, 4.0);
    let dir = Vec3::new(0.6, 0.8, 0.3);
    let x = b.passage(end, dir).unwrap().exit().unwrap();
    let u = dir.normalized().unwrap().as_vec();
    let q = Point3::new(end.x + x * u.x, end.y + x * u.y, end.z + x * u.z);
    // On a side (x = 0 or 4, or y = 0 or 2) and inside the other slab.
    let on_x = q.x.abs() < 1e-12 || (q.x - 4.0).abs() < 1e-12;
    let on_y = q.y.abs() < 1e-12 || (q.y - 2.0).abs() < 1e-12;
    assert!(on_x || on_y);
    assert!((-1e-12..=4.0 + 1e-12).contains(&q.x) && (-1e-12..=2.0 + 1e-12).contains(&q.y));
}

#[test]
fn a_box_and_a_direction_are_checked() {
    let z = Resolution::new(Length::from_mm(0.01)).unwrap();
    let mut flat = rect(1.0);
    flat[1] = flat[0];
    assert_eq!(
        SectionBox::new(flat, z).unwrap_err(),
        CornersError::DegenerateBox { side: 0 }
    );
    let mut thin = rect(1.0);
    thin[3] = Point3::new(0.0, 0.005, 0.0);
    thin[2] = Point3::new(4.0, 0.005, 0.0);
    assert_eq!(
        SectionBox::new(thin, z).unwrap_err(),
        CornersError::DegenerateBox { side: 1 }
    );
    let mut skew = rect(1.0);
    skew[3] = Point3::new(0.5, 2.0, 0.0);
    skew[2] = Point3::new(4.5, 2.0, 0.0);
    match SectionBox::new(skew, z).unwrap_err() {
        CornersError::NotRectangle { deviation } => assert!(near(deviation, 0.5)),
        e => panic!("{e:?}"),
    }
    let mut open = rect(1.0);
    open[2] = Point3::new(4.0, 2.5, 0.0);
    assert!(matches!(
        SectionBox::new(open, z).unwrap_err(),
        CornersError::NotRectangle { deviation } if near(deviation, 0.5)
    ));
    let mut nan = rect(1.0);
    nan[0].x = f64::NAN;
    assert_eq!(
        SectionBox::new(nan, z).unwrap_err(),
        CornersError::NotFinite
    );

    let b = the_box();
    let o = Point3::new(1., 1., 0.);
    assert_eq!(
        b.passage(o, Vec3::new(0., 0., 0.)).unwrap_err(),
        CornersError::ZeroDirection
    );
    assert_eq!(
        b.passage(o, Vec3::new(f64::NAN, 0., 1.)).unwrap_err(),
        CornersError::NotFinite
    );
    assert_eq!(
        b.passage(Point3::new(f64::INFINITY, 0., 0.), Vec3::X)
            .unwrap_err(),
        CornersError::NotFinite
    );
    for e in [
        CornersError::NotFinite,
        CornersError::ZeroDirection,
        CornersError::DegenerateBox { side: 0 },
        CornersError::NotRectangle { deviation: 1.0 },
    ] {
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
        assert!(!e.name().is_empty() && !e.to_string().is_empty());
    }
}

fn bar(a: (f64, f64, f64), b: (f64, f64, f64), radius: f64) -> RoundBar {
    RoundBar {
        a: Point3::new(a.0, a.1, a.2),
        b: Point3::new(b.0, b.1, b.2),
        radius,
    }
}

/// The pin's `a_line_leaves_a_round_bar_at_its_far_side`: the bar of radius 10 about the X
/// axis. From the axis straight up: out at 10; from 30 below at 45 degrees across it: out where
/// it meets z = 10 on the far side, 40 sqrt 2 along. Along it and past it: none. A zero
/// direction, a bad radius and a non-finite start or axis are refused.
#[test]
fn a_line_leaves_a_round_bar_at_its_far_side() {
    let x = bar((0.0, 0.0, 0.0), (100.0, 0.0, 0.0), 10.0);
    let up = x
        .exit(Point3::new(5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 2.0))
        .unwrap();
    assert!((up.unwrap() - 10.0).abs() < 1e-12, "{up:?}");
    let across = x
        .exit(Point3::new(0.0, 0.0, -30.0), Vec3::new(1.0, 0.0, 1.0))
        .unwrap();
    assert!(
        (across.unwrap() - 40.0 * sqrt(2.0)).abs() < 1e-9,
        "{across:?}"
    );
    assert_eq!(
        x.exit(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        None
    );
    assert_eq!(
        x.exit(Point3::new(0.0, 0.0, 20.0), Vec3::new(0.0, 1.0, 0.0))
            .unwrap(),
        None
    );
    assert_eq!(
        x.exit(Point3::ORIGIN, Vec3::new(0.0, 0.0, 0.0)),
        Err(CornersError::ZeroDirection)
    );
    let nan = bar((0.0, 0.0, 0.0), (100.0, 0.0, 0.0), f64::NAN);
    assert!(matches!(
        nan.exit(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
        Err(CornersError::Radius { .. })
    ));
    assert_eq!(
        x.exit(Point3::new(0.0, f64::NAN, 0.0), Vec3::new(0.0, 0.0, 1.0)),
        Err(CornersError::NotFinite)
    );
    let inf = bar((0.0, 0.0, 0.0), (f64::INFINITY, 0.0, 0.0), 10.0);
    assert_eq!(
        inf.exit(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
        Err(CornersError::NotFinite)
    );
}

/// The pin's `an_end_reaches_past_the_bars_it_lies_in_by_its_farthest_point`: an end on the X
/// axis heading up, its section 10 across X and Y (z = -3 to 2 on a slant). The bar of radius
/// 10 about the X axis is left where y^2 + z^2 = 100; along the slanted edge
/// z = -0.5 + 0.5 y the exit is sqrt(100 - y^2) + 0.5 - 0.5 y, greatest at y = -sqrt 20:
/// 5 sqrt 5 + 0.5, past the lowest corners' sqrt 75 + 3. The bar 100 off is not met.
#[test]
fn an_end_reaches_past_the_bars_it_lies_in_by_its_farthest_point() {
    let end = Point3::new(50.0, 0.0, 0.0);
    let rect = [
        Point3::new(45.0, -5.0, -3.0),
        Point3::new(55.0, -5.0, -3.0),
        Point3::new(55.0, 5.0, 2.0),
        Point3::new(45.0, 5.0, 2.0),
    ];
    let near_bar = bar((0.0, 0.0, 0.0), (100.0, 0.0, 0.0), 10.0);
    let far_bar = bar((0.0, 100.0, 0.0), (100.0, 100.0, 0.0), 10.0);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let reach = reach_through_rounds(end, up, &[rect], &[near_bar, far_bar], 1000.0).unwrap();
    assert!((reach - (5.0 * sqrt(5.0) + 0.5)).abs() < 1e-9, "{reach}");
    assert_eq!(
        reach_through_rounds(end, up, &[rect], &[far_bar], 1000.0).unwrap(),
        0.0
    );
    assert_eq!(
        reach_through_rounds(end, up, &[rect], &[near_bar], 4.0).unwrap(),
        4.0
    );
    assert_eq!(
        reach_through_rounds(end, up, &[rect], &[near_bar], f64::NAN),
        Err(CornersError::NotFinite)
    );
    assert!(matches!(
        reach_through_rounds(end, up, &[rect], &[near_bar], -1.0),
        Err(CornersError::Most { .. })
    ));
    assert_eq!(
        reach_through_rounds(end, Vec3::new(0.0, 0.0, 0.0), &[rect], &[near_bar], 1.0),
        Err(CornersError::ZeroDirection)
    );
    let bad = [rect[0], rect[1], rect[2], Point3::new(f64::NAN, 0.0, 0.0)];
    assert_eq!(
        reach_through_rounds(end, up, &[bad], &[near_bar], 1.0),
        Err(CornersError::NotFinite)
    );
}

/// The pin's `a_point_along_an_edge_can_leave_a_bar_later_than_every_corner`: the bar of
/// radius 10 about the X axis, an end at the origin heading (1, 0, 1)/sqrt 2 and a section 10
/// across along (1, 0, -1)/sqrt 2 and 4 along Y. The edge's middle leaves later than its ends;
/// the reach matches a fine sweep of the whole rectangle and beats the corners'.
#[test]
fn a_point_along_an_edge_can_leave_a_bar_later_than_every_corner() {
    let end = Point3::ORIGIN;
    let r2 = core::f64::consts::FRAC_1_SQRT_2;
    let (u, v) = (Vec3::new(r2, 0.0, -r2), Vec3::new(0.0, 1.0, 0.0));
    let corner = |a: f64, b: f64| end + u * a + v * b;
    let rect = [
        corner(-5.0, -2.0),
        corner(5.0, -2.0),
        corner(5.0, 2.0),
        corner(-5.0, 2.0),
    ];
    let x = bar((-100.0, 0.0, 0.0), (100.0, 0.0, 0.0), 10.0);
    let toward = Vec3::new(r2, 0.0, r2);
    let reach = reach_through_rounds(end, toward, &[rect], &[x], 1000.0).unwrap();
    let exit = |p: Point3| x.exit(p, toward).unwrap().unwrap_or(0.0);
    let corners = rect.iter().map(|p| exit(*p)).fold(0.0, f64::max);
    let n = 400;
    let mut swept = 0.0_f64;
    for i in 0..=n {
        for j in 0..=n {
            let (a, b) = (
                -5.0 + 10.0 * f64::from(i) / f64::from(n),
                -2.0 + 4.0 * f64::from(j) / f64::from(n),
            );
            swept = swept.max(exit(corner(a, b)));
        }
    }
    assert!(reach > corners + 0.1, "edge {reach} vs corners {corners}");
    assert!(
        reach >= swept - 1e-9 && reach - swept < 1e-3,
        "{reach} vs swept {swept}"
    );
}

/// The pin's `an_edge_whose_middle_leaves_a_bar_last_reaches_its_full_radius`: the bar of
/// radius 10 about the line y = 0.5, z = 0, an end at the origin heading +Z and a section
/// x in [-1, 1], y in [-9.4, 2.1]: the points at y = 0.5 leave at z = 10. Along the x = +-1
/// edges the exit's turning point is a double root, whose discriminant rounds below 0.
#[test]
fn an_edge_whose_middle_leaves_a_bar_last_reaches_its_full_radius() {
    let rect = [
        Point3::new(-1.0, -9.4, 0.0),
        Point3::new(1.0, -9.4, 0.0),
        Point3::new(1.0, 2.1, 0.0),
        Point3::new(-1.0, 2.1, 0.0),
    ];
    let x = bar((-100.0, 0.5, 0.0), (100.0, 0.5, 0.0), 10.0);
    let reach = reach_through_rounds(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        &[rect],
        &[x],
        1000.0,
    )
    .unwrap();
    assert!((reach - 10.0).abs() < 1e-12, "{reach}");
}

/// The pin's `an_end_heading_into_a_box_corner_reaches_farthest_between_its_corners`: the box
/// x < 10, y < 16 (along Z without end), an end at the origin heading (1, 1, 0)/sqrt 2 and a
/// section 16 sqrt 2 across along (1, -1, 0) and 2 along Z. A point's exit is the nearer of
/// (10 - x) sqrt 2 and (16 - y) sqrt 2: equal at (-3, 3), 13 sqrt 2, where the edge crosses
/// y = x + 6. The corners leave at 8 sqrt 2 and 2 sqrt 2, the end at 10 sqrt 2. Along the box,
/// nothing; a zero direction and a non-finite point are refused.
#[test]
fn an_end_heading_into_a_box_corner_reaches_farthest_between_its_corners() {
    let end = Point3::ORIGIN;
    let r2 = sqrt(2.0);
    let rect = [
        Point3::new(-100.0, -100.0, 0.0),
        Point3::new(10.0, -100.0, 0.0),
        Point3::new(10.0, 16.0, 0.0),
        Point3::new(-100.0, 16.0, 0.0),
    ];
    let b = SectionBox::new(rect, res()).unwrap();
    let section = [
        Point3::new(-8.0, 8.0, -1.0),
        Point3::new(8.0, -8.0, -1.0),
        Point3::new(8.0, -8.0, 1.0),
        Point3::new(-8.0, 8.0, 1.0),
    ];
    let toward = Vec3::new(1.0, 1.0, 0.0);
    let reach = b.reach(end, toward, &[section]).unwrap().unwrap();
    assert!((reach - 13.0 * r2).abs() < 1e-9, "{reach}");
    let corners = section
        .iter()
        .filter_map(|p| b.passage(*p, toward).unwrap().exit())
        .fold(f64::NEG_INFINITY, f64::max);
    assert!((corners - 8.0 * r2).abs() < 1e-9, "{corners}");
    let alone = b.reach(end, toward, &[]).unwrap().unwrap();
    assert!((alone - 10.0 * r2).abs() < 1e-9, "{alone}");
    assert_eq!(
        b.reach(end, Vec3::new(0.0, 0.0, 1.0), &[section]).unwrap(),
        None
    );
    assert_eq!(
        b.reach(end, Vec3::new(0.0, 0.0, 0.0), &[section]),
        Err(CornersError::ZeroDirection)
    );
    let far = Point3::new(f64::INFINITY, 0.0, 0.0);
    assert_eq!(b.reach(far, toward, &[]), Err(CornersError::NotFinite));
    let bad = [section[0], section[1], section[2], far];
    assert_eq!(b.reach(end, toward, &[bad]), Err(CornersError::NotFinite));
}
