// Written for solidcorex. Apache-2.0.
//! Lofts whose two end faces would go through each other (issue #639): the planes of the end
//! sections meet in a line that runs through the inside of both. No solid has such ends, so the
//! loft is refused by name, also where the sections are as wide as each other and cross exactly
//! from edge to edge, so that no point of the one's outline is inside the other.
//!
//! **Truth.** The upper section is centred `h` above the lower and tilted by `a` about the line
//! through its middle, so the two planes meet at the distance `h / tan a` from the axis: they
//! cross inside a square of side 10 where the upper one's low side, `5 sin a` below its middle,
//! is under the lower plane. Above that the point `(x, y)` of the one section runs straight to
//! `(x cos a, y, h - x sin a)` on a section like it, and the Jacobian of that, over the way and the
//! section, is the volume `area h (1 + cos a) / 2 - m sin a`, `m` the integral of `x` over the
//! section (0 where it is the same on both sides). No number here is read from a kernel.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftError, LoftRefusal, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The closed polygon through `p`.
fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    (0..p.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect()
}

/// The corners of the rectangle `w` by `d` about the origin.
const fn corners(w: f64, d: f64) -> [[f64; 2]; 4] {
    let (x, y) = (0.5 * w, 0.5 * d);
    [[-x, -y], [x, -y], [x, y], [-x, y]]
}

fn rectangle(w: f64, d: f64) -> Vec<Segment> {
    polygon(&corners(w, d))
}

/// Where a loft is made.
#[derive(Clone, Copy)]
struct Place(Frame);

impl Place {
    fn plain() -> Self {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        Self(Frame::new(Point3::ORIGIN, z, x).unwrap())
    }

    /// Off the origin, its z axis along (2, 3, 6) / 7.
    fn turned() -> Self {
        let (z, x) = (Vec3::new(2.0, 3.0, 6.0), Vec3::new(3.0, -2.0, 0.0));
        Self(Frame::new(Point3::new(40.0, -7.0, 12.0), z, x).unwrap())
    }

    fn vector(&self, [x, y, z]: [f64; 3]) -> Vec3 {
        *self.0.x() * x + *self.0.y() * y + *self.0.z() * z
    }

    /// The plane here through `at`, `tilt` from level about its y axis, whose x axis is level at
    /// `round` from this place's x axis.
    fn plane(&self, at: [f64; 3], tilt: f64, round: f64) -> Frame {
        let (sin, cos) = fmath::sin_cos(tilt);
        let (s, c) = fmath::sin_cos(round);
        Frame::new(
            self.0.origin() + self.vector(at),
            self.vector([sin * c, sin * s, cos]),
            self.vector([cos * c, cos * s, -sin]),
        )
        .unwrap()
    }
}

fn lofted(sections: &[Section]) -> Result<Brep, MakeError> {
    let cx = &mut PlainCx::new();
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut cx.cx(&Document::default()),
    )
    .map(|m| m.body)
}

/// The loft of two sections of outlines `low` and `high`, the second centred `h` up and tilted
/// by 45 degrees, both turned by `round` about the axis.
fn tilted(
    place: Place,
    round: f64,
    [low, high]: [Vec<Segment>; 2],
    h: f64,
) -> Result<Brep, MakeError> {
    lofted(&[
        Section::new(place.plane([0.0; 3], 0.0, round), low),
        Section::new(place.plane([0.0, 0.0, h], FRAC_PI_4, round), high),
    ])
}

/// The two ends go through each other: refused as a section back on a cap.
#[track_caller]
fn crosses(made: &Result<Brep, MakeError>, what: &str) {
    assert!(
        matches!(
            made,
            Err(MakeError::Loft(LoftError::Refused(
                LoftRefusal::BackOnCap { .. }
            )))
        ),
        "{what}: {made:?}"
    );
}

/// A solid of the volume `want` that the full check finds nothing wrong with.
#[track_caller]
fn holds(made: Result<Brep, MakeError>, want: f64) {
    let b = made.unwrap();
    clean(&b);
    let got = volume(
        &b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

#[track_caller]
fn clean(b: &Brep) {
    let cx = &mut PlainCx::new();
    let found = scx_check::check(b, &mut cx.cx(&Document::default()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
}

/// The places and the turns about the axis the table is read in: by 90 degrees the squares cross
/// along their other direction, by 30 along neither of the place's axes.
fn ways() -> impl Iterator<Item = (Place, f64)> {
    [Place::plain(), Place::turned()]
        .into_iter()
        .flat_map(|p| [0.0, 90.0, 30.0].map(|r: f64| (p, r.to_radians())))
}

/// The height up to which squares of side 10 cross.
const LIMIT: f64 = 5.0 * FRAC_1_SQRT_2;

/// The first rows of issue #639's table: equal squares cross from edge to edge at every height
/// under the limit, touch along a side at it, and loft to a solid over it.
#[test]
fn equal_squares_whose_planes_cross_inside_them_are_refused() {
    let squares = || [rectangle(10.0, 10.0), rectangle(10.0, 10.0)];
    for (place, round) in ways() {
        for h in [0.5, 1.0, 2.0, 3.0, 3.4, LIMIT - 1e-3, LIMIT] {
            crosses(&tilted(place, round, squares(), h), &format!("{round} {h}"));
        }
        for h in [LIMIT + 1e-3, 5.0] {
            let want = 100.0 * h * (1.0 + FRAC_1_SQRT_2) / 2.0;
            holds(tilted(place, round, squares(), h), want);
        }
    }
}

/// The rest of the table: a second section wider or narrower than the first along the line the
/// planes share, by a hair or by much, and two circles.
#[test]
fn sections_of_other_widths_whose_planes_cross_inside_them_are_refused() {
    let disc = || {
        let o = Point2::new(0.0, 0.0);
        vec![Segment::circle(o, 5.0, Sense::Forward)]
    };
    for (place, round) in ways() {
        for d in [9.9998, 10.0002, 8.0, 12.0] {
            let sections = [rectangle(10.0, 10.0), rectangle(10.0, d)];
            crosses(
                &tilted(place, round, sections, 1.0),
                &format!("{round} {d}"),
            );
        }
        crosses(&tilted(place, round, [disc(), disc()], 1.0), "circles");
    }
}

/// The corner a square is drawn from, and the way round it is, change nothing.
#[test]
fn equal_squares_cross_however_they_are_drawn() {
    for from in 0..4 {
        for back in [false, true] {
            let mut high = corners(10.0, 10.0);
            high.rotate_left(from);
            if back {
                high.reverse();
            }
            let sections = || [rectangle(10.0, 10.0), polygon(&high)];
            crosses(
                &tilted(Place::plain(), 0.0, sections(), 1.0),
                &format!("{from} {back}"),
            );
            let want = 100.0 * 5.0 * (1.0 + FRAC_1_SQRT_2) / 2.0;
            holds(tilted(Place::plain(), 0.0, sections(), 5.0), want);
        }
    }
}

/// Equal sections with a slot between two prongs: the planes meet at `x = h`, across both
/// prongs for `h = 1` (each crossed from edge to edge, the slot between) and across the web
/// behind the slot for `h = -2`.
#[test]
fn equal_slotted_sections_cross_in_each_prong() {
    let fork = || {
        polygon(&[
            [-5.0, -5.0],
            [5.0, -5.0],
            [5.0, -2.0],
            [-1.0, -2.0],
            [-1.0, 2.0],
            [5.0, 2.0],
            [5.0, 5.0],
            [-5.0, 5.0],
        ])
    };
    for h in [1.0, -2.0] {
        let made = tilted(Place::plain(), 0.0, [fork(), fork()], h);
        crosses(&made, &format!("{h}"));
    }
    // 100 less the slot of 6 by 4, whose middle is at x = 2
    let want = 76.0 * 5.0 * (1.0 + FRAC_1_SQRT_2) / 2.0 + 48.0 * FRAC_1_SQRT_2;
    holds(tilted(Place::plain(), 0.0, [fork(), fork()], 5.0), want);
}

/// Two squares that share a side: the planes meet along it, on both outlines and inside neither.
/// The loft is the wedge `10 (10^2 sin a) / 2`, at any angle between the two.
#[test]
fn squares_that_share_a_side_still_make_a_wedge() {
    for (place, round) in ways() {
        for a in [10.0_f64, 45.0, 90.0, 150.0] {
            let a = a.to_radians();
            let (sin, cos) = fmath::sin_cos(round);
            // from the side at x = 5 of the first, turned up about it
            let (s, c) = fmath::sin_cos(a);
            let on = |x: f64, z: f64| [x * cos, x * sin, z];
            let made = lofted(&[
                Section::new(place.plane([0.0; 3], 0.0, round), rectangle(10.0, 10.0)),
                Section::new(
                    place.plane(on(5.0 - 5.0 * c, 5.0 * s), a, round),
                    rectangle(10.0, 10.0),
                ),
            ]);
            holds(made, 500.0 * s);
        }
    }
}

/// A horseshoe whose two ends stand side by side: the line their planes meet in runs through the
/// one end and then through the other, and neither is on the other.
#[test]
fn ends_side_by_side_on_the_line_their_planes_share_are_no_crossing() {
    let place = Place::plain();
    let up = Frame::new(
        Point3::new(0.0, 10.0, 15.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let square = || rectangle(10.0, 10.0);
    let made = lofted(&[
        Section::new(place.plane([0.0; 3], 0.0, 0.0), square()),
        Section::new(up, square()),
        Section::new(
            place.plane([0.0, 20.0, 0.0], 20_f64.to_radians(), 0.0),
            square(),
        ),
    ]);
    clean(&made.unwrap());
}

/// Four squares round the axis through (-20, y, 0), the last centred 1 over the first and 20
/// degrees short of its plane: the ring's two ends cross from edge to edge.
#[test]
fn the_ends_of_a_ring_that_cross_from_edge_to_edge_are_refused() {
    let place = Place::plain();
    let round = |a: f64| {
        let (sin, cos) = fmath::sin_cos(a.to_radians());
        // the section at the angle `a` round the ring, square to it
        place.plane([-20.0 + 20.0 * cos, 0.0, 20.0 * sin], -a.to_radians(), 0.0)
    };
    let square = || rectangle(10.0, 10.0);
    let made = lofted(&[
        Section::new(round(0.0), square()),
        Section::new(round(120.0), square()),
        Section::new(round(240.0), square()),
        Section::new(
            place.plane([0.0, 0.0, 1.0], 20_f64.to_radians(), 0.0),
            square(),
        ),
    ]);
    crosses(&made, "ring");
}
