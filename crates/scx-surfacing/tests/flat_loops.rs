// Written for solidcorex. Apache-2.0.
//! Boundary surfaces through four curves in one plane, held to the area inside them
//! (`scx_surfacing::bridge::boundary_surface`, scx#2715). The areas come from Green's theorem
//! over the curves as they are written here, without a kernel.
//!
//! Beside a corner that points into the loop the four-sided patch lies over itself: over the
//! lines through (0, 0), (20, 0), (6, 6) and (0, 20) its area is 137.415, the region's 120.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve};
use scx_make::{EndOrder, PatchSide};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_surfacing::bridge::{
    BoundaryCurve, BoundaryFace, BridgeError, CurveSource, boundary_surface,
};

type P = [f64; 2];

/// One side of a loop, drawn in the plane.
#[derive(Clone, Copy, Debug)]
enum Side {
    Line(P, P),
    Cubic([P; 4]),
    /// The same, with a knot in the middle: a spline of two spans.
    Divided([P; 4]),
    /// About a centre with a radius, from an angle on by a sweep (negative: clockwise).
    Arc(P, f64, f64, f64),
    /// The apex of a loop of three sides.
    Apex(P),
}

/// Where the plane of a loop lies: its origin and its two axes.
#[derive(Clone, Copy, Debug)]
struct Place {
    o: Point3,
    x: Vec3,
    y: Vec3,
}

/// The XY plane; turned by 37 degrees in itself and moved; tilted and far from the origin.
fn places() -> [Place; 3] {
    let at = |o: Point3, z: Vec3, x: Vec3| {
        let f = Frame::new(o, z, x).unwrap();
        Place {
            o,
            x: f.x().as_vec(),
            y: f.y().as_vec(),
        }
    };
    let a = 37.0_f64.to_radians();
    [
        at(Point3::ORIGIN, Vec3::Z, Vec3::X),
        at(
            Point3::new(-31.0, 12.5, 4.0),
            Vec3::Z,
            Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
        ),
        at(
            Point3::new(410.0, -230.0, 95.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, 0.0, -1.0),
        ),
    ]
}

impl Place {
    fn at(&self, p: P) -> Point3 {
        self.o + self.x * p[0] + self.y * p[1]
    }

    fn curve(&self, side: &Side) -> BoundaryCurve {
        let over = |c: Curve, lo: f64, hi: f64| {
            CurveSource::Side(PatchSide::new(c, Extent1d::new(lo, hi).unwrap()))
        };
        let source = match *side {
            Side::Line(a, b) => CurveSource::Points(vec![self.at(a), self.at(b)]),
            Side::Cubic(c) => {
                let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
                let points = c.map(|q| self.at(q).to_array()).to_vec();
                let c = NurbsCurve::<3>::new(knots.unwrap(), points, None).unwrap();
                over(Curve::Nurbs(Arc::new(c)), 0.0, 1.0)
            }
            Side::Divided([a, b, c, d]) => {
                let half = |p: P, q: P| [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])];
                let (ab, bc, cd) = (half(a, b), half(b, c), half(c, d));
                let (abc, bcd) = (half(ab, bc), half(bc, cd));
                let points = [a, ab, abc, half(abc, bcd), bcd, cd, d];
                let knots = [vec![0.0; 4], vec![0.5; 3], vec![1.0; 4]].concat();
                let c = NurbsCurve::<3>::new(
                    KnotVector::new(3, knots).unwrap(),
                    points.map(|q| self.at(q).to_array()).to_vec(),
                    None,
                )
                .unwrap();
                over(Curve::Nurbs(Arc::new(c)), 0.0, 1.0)
            }
            Side::Arc(c, r, from, sweep) => {
                // clockwise: the circle seen from below, where the angle `t` is `-t` here
                let z = self.x.cross(self.y) * sweep.signum();
                let f = Frame::new(self.at(c), z, self.x).unwrap();
                let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
                let from = from * sweep.signum();
                over(Curve::Circle(c), from, from + sweep.abs())
            }
            Side::Apex(p) => CurveSource::Point(self.at(p)),
        };
        BoundaryCurve {
            source,
            order: EndOrder::G0,
            strength: 1.0,
        }
    }
}

/// The same side run the other way.
fn back(side: Side) -> Side {
    match side {
        Side::Line(a, b) => Side::Line(b, a),
        Side::Cubic([a, b, c, d]) => Side::Cubic([d, c, b, a]),
        Side::Divided([a, b, c, d]) => Side::Divided([d, c, b, a]),
        Side::Arc(c, r, from, sweep) => Side::Arc(c, r, from + sweep, -sweep),
        Side::Apex(p) => Side::Apex(p),
    }
}

/// The loop of lines through `corners`.
fn lines(c: [P; 4]) -> [Side; 4] {
    core::array::from_fn(|k| Side::Line(c[k], c[(k + 1) % 4]))
}

/// The loop's four sides as a boundary surface: the first and the third across from each other.
fn through(sides: &[Side; 4], place: &Place) -> Result<(Brep, FaceId), BridgeError> {
    let [a, b, c, d] = sides.each_ref().map(|s| place.curve(s));
    let made = boundary_surface(
        &[a, c],
        &[d, b],
        &mut PlainCx::new().cx(&Document::default()),
    )?;
    let BoundaryFace { face, basis } = made.faces;
    assert_eq!(basis, None, "nothing owed");
    Ok((made.body, face))
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Every way the loop can be given: in each place, begun at each side, run either way, its
/// curves run with the loop or every other one against it. Last, whether the normal its drawing
/// gives points down: `u x v`, `v` the way the first of the v-curves runs and `u` the way the
/// u-curve it starts on runs, the other of its direction standing for an apex.
fn every_way(sides: &[Side; 4]) -> Vec<(String, Place, [Side; 4], bool)> {
    let mut out = Vec::new();
    for (n, place) in places().into_iter().enumerate() {
        for start in 0..4 {
            for (over, against) in [(false, false), (false, true), (true, false), (true, true)] {
                let mut s: [Side; 4] = core::array::from_fn(|k| sides[(start + k) % 4]);
                if over {
                    s.reverse();
                    s = s.map(back);
                }
                if against {
                    s[1] = back(s[1]);
                    s[2] = back(s[2]);
                }
                let what = format!("place {n}, from side {start}, over {over}, against {against}");
                // whether side `k` runs the way the list goes round, and which of `k` and the one
                // across from it is no apex
                let on = |k: usize| !(against && (k == 1 || k == 2));
                let drawn = |k: usize| match s[k] {
                    Side::Apex(_) => (k + 2) % 4,
                    _ => k,
                };
                let v = drawn(3);
                let u = drawn(if on(v) { (v + 3) % 4 } else { (v + 1) % 4 });
                // round a loop that turns left: u to the right on side 0, v up on side 1
                let right = on(u) == (u == 0);
                let up = on(v) == (v == 1);
                out.push((what, place, s, (right != up) != over));
            }
        }
    }
    out
}

/// The loop, run counter-clockwise as drawn, is one clean face of the area `want` on its
/// plane with one edge a curve, however it is given. Its normal is the one its drawing gives, as the
/// four-sided patch of a loop has. Whether it lies on the plane
/// (`Surface::Plane`) or on the four-sided patch is `plane`.
fn is_its_region(sides: &[Side; 4], want: f64, within: f64, plane: bool) {
    let curves = sides.iter().filter(|s| !matches!(s, Side::Apex(_))).count();
    for (what, place, sides, down) in every_way(sides) {
        let (b, f) = through(&sides, &place).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let got = area_of(&b);
        assert!((got - want).abs() < within, "{what}: area {got} vs {want}");
        assert_eq!(b.faces().len(), 1, "{what}");
        let edges = b
            .edges()
            .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed))
            .count();
        assert_eq!(edges, curves, "{what}: one edge a curve");
        let face = b.face(f).unwrap();
        let on_plane = matches!(face.surface(), Surface::Plane(_));
        assert_eq!(on_plane, plane, "{what}: {:?}", face.surface());
        let uv = face.uv_box().unwrap();
        let mid = Point2::new(
            0.5 * (uv.min().x + uv.max().x),
            0.5 * (uv.min().y + uv.max().y),
        );
        let n = face.surface().normal(mid, [Approach::Above; 2]).unwrap();
        let up = place.x.cross(place.y) * if down { -1.0 } else { 1.0 };
        assert!(
            n.as_vec().dot(up) > 1.0 - 1e-9,
            "{what}: {n:?} against {up:?}"
        );
        let r = scx_check::check(
            &b,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Full,
        )
        .unwrap();
        assert!(r.is_clean() && r.class != Class::Solid, "{what}: {r:?}");
    }
}

/// Four lines, the corner (6, 6) pointing in. By the shoelace formula the area is
/// `(20 * 6 + 6 * 20) / 2 = 120`.
#[test]
fn four_lines_with_an_inward_corner_are_the_face_inside_them() {
    let corners = [[0.0, 0.0], [20.0, 0.0], [6.0, 6.0], [0.0, 20.0]];
    is_its_region(&lines(corners), 120.0, 1e-9, true);
}

/// The same corners with a spline of two spans in place of the first line: it stays one edge. The
/// spline bulges out of the loop by an area of 51 past its chord.
#[test]
fn a_spline_beside_an_inward_corner_stays_one_edge() {
    let mut sides = lines([[0.0, 0.0], [20.0, 0.0], [6.0, 6.0], [0.0, 20.0]]);
    sides[0] = Side::Divided([[0.0, 0.0], [6.0, -5.0], [14.0, -5.0], [20.0, 0.0]]);
    is_its_region(&sides, 171.0, 1e-9, true);
}

/// The loop of scx#2715: a line, a cubic, an arc and a line, the corner between the cubic and
/// the arc pointing in by 55 degrees. The area is 390.612324 for the four corners, 11.822158
/// between the cubic and its chord and 72.468077 between the arc and its chord.
#[test]
fn a_loop_of_lines_a_cubic_and_an_arc_with_an_inward_corner_is_the_face_inside_it() {
    let top = [7.558057485, 19.682832836];
    let (first, last) = ([12.835583882, -6.427340681], [0.2055171, -2.411136203]);
    let centre = [-6.522992428, 8.327664270];
    let end = [-18.737267875, 4.950364848];
    let angle = |p: P| fmath::atan2(p[1] - centre[1], p[0] - centre[0]);
    let sweep = angle(end) - angle(last);
    assert!((sweep.to_degrees() + 106.613).abs() < 1e-3, "{sweep}");
    // drawn clockwise: given the other way round it runs counter-clockwise
    let drawn = [
        Side::Line(top, first),
        Side::Cubic([
            first,
            [7.708259154, -8.119100554],
            [4.374300663, -4.171123836],
            last,
        ]),
        Side::Arc(centre, 12.6725955, angle(last), sweep),
        Side::Line(end, top),
    ];
    let mut sides = drawn.map(back);
    sides.reverse();
    is_its_region(&sides, 474.902_559_450, 1e-6, true);
}

/// Four arcs of more than half a turn over the sides of the square of side 10, bulging out of
/// it: every corner points in, so the corners all turn alike, against the loop. The area is the
/// square's and four segments', `r^2 (t - sin t) / 2` each.
#[test]
fn a_loop_whose_corners_all_point_in_is_the_face_inside_it() {
    let (half, off) = (5.0, 2.0);
    let r = fmath::hypot(half, off);
    let open = fmath::atan2(half, off);
    let sweep = 2.0 * PI - 2.0 * open;
    let sides = core::array::from_fn(|k: usize| {
        let out = [
            [0.0, -half - off],
            [half + off, 0.0],
            [0.0, half + off],
            [-half - off, 0.0],
        ][k];
        // from the angle of the way into the square, on by `open`
        let inward = [0.5 * PI, PI, 1.5 * PI, 2.0 * PI][k];
        Side::Arc(out, r, inward + open, sweep)
    });
    let want = 100.0 + 2.0 * r * r * (sweep - fmath::sin(sweep));
    is_its_region(&sides, want, 1e-8, true);
}

/// Three sides and an apex: a cubic that leaves the corner (0, 0) away from the loop, so the
/// corner points in, and two lines. The area is the triangle's 200 and the 120 between the cubic
/// and its chord.
#[test]
fn a_loop_of_three_sides_with_an_inward_corner_is_the_face_inside_it() {
    let sides = [
        Side::Cubic([[0.0, 0.0], [-6.0, -10.0], [14.0, -10.0], [20.0, 0.0]]),
        Side::Line([20.0, 0.0], [0.0, 20.0]),
        Side::Apex([0.0, 20.0]),
        Side::Line([0.0, 20.0], [0.0, 0.0]),
    ];
    is_its_region(&sides, 320.0, 1e-9, true);
}

/// Loops whose corners all point out keep the four-sided patch they had: four lines of area
/// `(20 * 14 + 14 * 20) / 2 = 280`, and with an arc of 60 degrees in place of the first line,
/// bulging into the loop, less its segment `r^2 (t - sin t) / 2`, `r = 20`.
#[test]
fn loops_whose_corners_point_out_keep_their_patch() {
    let corners = [[0.0, 0.0], [20.0, 0.0], [14.0, 14.0], [0.0, 20.0]];
    let mut sides = lines(corners);
    is_its_region(&sides, 280.0, 1e-9, false);
    let t = PI / 3.0;
    let centre = [10.0, -20.0 * fmath::cos(0.5 * t)];
    sides[0] = Side::Arc(centre, 20.0, 0.5 * PI + 0.5 * t, -t);
    is_its_region(&sides, 280.0 - 200.0 * (t - fmath::sin(t)), 1e-6, false);
}

/// A corner that points in by less than the resolution is straight, and the loop keeps its
/// patch. The side before the corner is 5e-4 long, so over its length it leaves the line of the
/// next one by 0.7e-5 or 1.3e-5, either side of the zone of 1e-5, at an angle (0.8 or 1.5 degrees)
/// past the half a degree of a flat corner.
#[test]
fn a_corner_straight_to_the_resolution_keeps_its_patch() {
    for (off, plane) in [(0.7e-5, false), (1.3e-5, true)] {
        let (long, d) = (5.0e-4, 0.5_f64.sqrt());
        // from (10, 10) towards (0, 0), and off that line into the loop
        let near = [10.0 - long * d + off * d, 10.0 - long * d - off * d];
        let sides = lines([[0.0, 0.0], [20.0, 0.0], [10.0, 10.0], near]);
        for place in places() {
            let (b, f) = through(&sides, &place).unwrap();
            let on_plane = matches!(b.face(f).unwrap().surface(), Surface::Plane(_));
            assert_eq!(on_plane, plane, "off by {off}");
            // less the sliver between the line and the corner, 7.1 mm by `off`
            let got = area_of(&b);
            assert!((got - 100.0).abs() < 2e-4, "off by {off}: {got}");
        }
    }
}

/// A loop that touches itself at a corner bounds two regions and is no one face: two lobes, each
/// a line out from the origin and a cubic back to it.
#[test]
fn a_flat_loop_that_touches_itself_at_a_corner_is_refused() {
    let lobe = |s: f64| {
        let out = [10.0 * s, 0.0];
        [
            Side::Line([0.0, 0.0], out),
            Side::Cubic([out, [10.0 * s, 8.0 * s], [4.0 * s, 8.0 * s], [0.0, 0.0]]),
        ]
    };
    let ([a, b], [c, d]) = (lobe(1.0), lobe(-1.0));
    for (what, place, sides, _) in every_way(&[a, b, c, d]) {
        let e = through(&sides, &place).expect_err(&what);
        assert_eq!(e, BridgeError::Regions(2), "{what}");
    }
}

/// A loop that crosses itself has no region inside it: refused, naming the loop. The two
/// lobes of the first are alike, so its area vector is zero; those of the second are not.
#[test]
fn a_flat_loop_that_crosses_itself_is_refused() {
    for corners in [
        [[0.0, 0.0], [10.0, 0.0], [0.0, 8.0], [10.0, 8.0]],
        [[0.0, 0.0], [10.0, 0.0], [2.0, 8.0], [6.0, 8.0]],
    ] {
        for (what, place, sides, _) in every_way(&lines(corners)) {
            let e = through(&sides, &place).expect_err(&what);
            assert!(
                matches!(
                    e,
                    BridgeError::Region(scx_planar::CurveRegionsError::Loop { .. })
                ),
                "{what}: {e:?}"
            );
        }
    }
}

/// The square of side 10 whose right side is the cubic from (10, 0) by `second` and (8, 5) to
/// (10, 10), one span or two.
fn square_beside(second: P) -> [[Side; 4]; 2] {
    let c = [[10.0, 0.0], second, [8.0, 5.0], [10.0, 10.0]];
    [Side::Cubic(c), Side::Divided(c)].map(|right| {
        let mut sides = lines([[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
        sides[1] = right;
        sides
    })
}

/// The square is refused, naming the crossing, one span or two and in every way it can be given.
fn is_refused_as_crossed(second: P) {
    for sides in square_beside(second) {
        for (what, place, sides, _) in every_way(&sides) {
            let e = through(&sides, &place).expect_err(&what);
            let BridgeError::Region(scx_planar::CurveRegionsError::Loop { cause, .. }) = e else {
                panic!("{second:?}, {what}: {e:?}");
            };
            assert!(
                matches!(
                    cause,
                    scx_planar::PlanarError::Crossing { .. }
                        | scx_planar::PlanarError::Touching { .. }
                ),
                "{second:?}, {what}: {cause:?}"
            );
        }
    }
}

/// Neighbours that cross once more beside the corner they share bound no region: refused, naming
/// the crossing, as one further off is. By (9, -0.012) the cubic is `x = 10 - 3 t + 3 t^3`,
/// `y = t (-0.036 + 15.072 t - 5.036 t^2)`: it leaves (10, 0) below the bottom side and is back on
/// it at `t = 0.00239044`, `x = 9.992829`, 0.007 from the corner; by (9, -0.1) 0.06 from it.
#[test]
fn neighbours_that_cross_again_beside_their_corner_are_refused() {
    is_refused_as_crossed([9.0, -0.012]);
    is_refused_as_crossed([9.0, -0.1]);
}

/// The same where the second crossing is so near the corner that all of the bottom side between
/// the two lies near one of them: by this pole the cubic is back on it 1.7e-5 from the corner, and
/// up to 6e-5 below it on the way. The answer does not turn on the side the loop starts with.
#[test]
fn neighbours_that_cross_again_within_two_resolutions_of_their_corner_are_refused() {
    is_refused_as_crossed([10.006541277357988, -0.02]);
    is_refused_as_crossed([10.006033923593202, -0.02]);
}

/// A strip thinner than the resolution between the corner and the second crossing is none: by
/// (9.5, -0.006) the cubic is 5.4e-6 below the bottom side at most, and the area is the integral
/// of `x dy`, 92.8732. By (9.5, -0.01) it is 1.5e-5 below, and refused.
#[test]
fn a_second_crossing_counts_from_the_resolution_on() {
    for sides in square_beside([9.5, -0.006]) {
        is_its_region(&sides, 92.8732, 1e-7, true);
    }
    is_refused_as_crossed([9.5, -0.01]);
}

/// The same where the two leave their corner nearly along each other, a corner the patch has no
/// normal at: by (8, -0.02) the cubic is 6e-5 below
/// the bottom side at most.
#[test]
fn neighbours_that_cross_again_beside_a_tangent_corner_are_refused() {
    is_refused_as_crossed([8.0, -0.02]);
}

/// By (11, -0.1) the cubic dips under the bottom's line past the bottom's end, so nothing crosses:
/// `x = 10 + 3 t - 12 t^2 + 9 t^3`, `y = -0.3 t + 15.6 t^2 - 5.3 t^3`, and the area is the
/// integral of `x dy`, 96.22.
#[test]
fn a_side_that_dips_past_the_end_of_its_neighbour_keeps_its_face() {
    for sides in square_beside([11.0, -0.1]) {
        is_its_region(&sides, 96.22, 1e-9, true);
    }
}

/// Four lines round the corner (6, 6) that points in, the last one ending `gap` short of the
/// first one's start. The gap runs along the last line, so the area inside is 120 with any gap.
fn open_at_the_last_join(gap: f64) -> [Side; 4] {
    let mut sides = lines([[0.0, 0.0], [20.0, 0.0], [6.0, 6.0], [0.0, 20.0]]);
    sides[3] = Side::Line([0.0, 20.0], [0.0, gap]);
    sides
}

/// The loop, which has a gap at the join of its last side and its first only, is refused for the
/// last and the first curve not meeting, with the gap: in each place, whichever way round the
/// loop and each of its curves is given.
fn misses_at_the_last_join(sides: &[Side; 4], want: f64) {
    for place in places() {
        for over in [false, true] {
            let mut run = *sides;
            if over {
                run.reverse();
                run = run.map(back);
            }
            for turned in 0..16 {
                let given = core::array::from_fn(|k| {
                    if turned >> k & 1 == 1 {
                        back(run[k])
                    } else {
                        run[k]
                    }
                });
                let what = format!("{place:?}, over {over}, turned {turned:04b}");
                let e = through(&given, &place).map(|(_, f)| f).expect_err(&what);
                // the last side is the first v-curve (2), the first side the first u-curve (0)
                let BridgeError::Miss { a: 2, b: 0, gap } = e else {
                    panic!("{what}: {e:?}");
                };
                assert!((gap.mm() - want).abs() < 1e-9, "{what}: {gap:?}");
            }
        }
    }
}

/// A gap at the one join between the last side and the first is refused as any other gap is,
/// also in a loop with a corner that points in: no region is read from an open loop.
#[test]
fn a_flat_loop_open_only_at_its_last_join_names_the_two_curves_and_the_gap() {
    misses_at_the_last_join(&open_at_the_last_join(1.0), 1.0);
}

/// The same with a tangent corner, at (20, 0) between the first line and a cubic, in place of
/// one that points in.
#[test]
fn a_loop_with_a_tangent_corner_open_only_at_its_last_join_names_the_two_curves_and_the_gap() {
    let sides = [
        Side::Line([0.0, 0.0], [20.0, 0.0]),
        Side::Cubic([[20.0, 0.0], [30.0, 0.0], [20.0, 14.0], [14.0, 14.0]]),
        Side::Line([14.0, 14.0], [0.0, 20.0]),
        Side::Line([0.0, 20.0], [0.0, 1.0]),
    ];
    misses_at_the_last_join(&sides, 1.0);
}

/// A gap at the last join within the resolution's zone of 1e-5 is none: the loop is the face
/// inside it. One past the zone is refused.
#[test]
fn a_gap_at_the_last_join_within_the_resolution_is_closed() {
    is_its_region(&open_at_the_last_join(0.7e-5), 120.0, 2e-4, true);
    misses_at_the_last_join(&open_at_the_last_join(1.3e-5), 1.3e-5);
}

/// Reading the loop costs more the more numbers its curves store, before anything is built, and a
/// short grant or a stop ends it there.
#[test]
fn reading_a_flat_loop_is_paid_for_by_what_its_curves_store() {
    let run = |spans: usize, inward: f64, grant: u64, stopped: bool| {
        let place = places()[0];
        let [_, b, c, d] = lines([[0.0, 0.0], [20.0, 0.0], [inward, inward], [0.0, 20.0]])
            .map(|s| place.curve(&s));
        // the first line as a cubic spline of many spans
        let knots = core::iter::repeat_n(0.0, 3)
            .chain((0..=spans).map(|k| k as f64))
            .chain(core::iter::repeat_n(spans as f64, 3))
            .collect();
        let knots = KnotVector::new(3, knots).unwrap();
        let points = (0..spans + 3)
            .map(|k| {
                let at: f64 = (k + 1..k + 4).map(|i| knots.knots()[i]).sum();
                [20.0 * at / (3.0 * spans as f64), 0.0, 0.0]
            })
            .collect();
        let line = NurbsCurve::<3>::new(knots, points, None).unwrap();
        let over = Extent1d::new(0.0, spans as f64).unwrap();
        let a = BoundaryCurve {
            source: CurveSource::Side(PatchSide::new(Curve::Nurbs(Arc::new(line)), over)),
            order: EndOrder::G0,
            strength: 1.0,
        };
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        if stopped {
            stop.set();
        }
        let settings = Settings::new().with_budget(grant);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = boundary_surface(&[a, c], &[d, b], &mut cx);
        (got.map(|m| area_of(&m.body)), scratch.charged())
    };
    let (few, some) = run(100, 6.0, u64::MAX, false);
    let (many, more) = run(1000, 6.0, u64::MAX, false);
    for area in [few, many] {
        assert!((area.unwrap() - 120.0).abs() < 1e-9);
    }
    assert!(more - some >= 2 * 900, "{some} {more}");
    for inward in [6.0, 14.0] {
        // no more than the numbers are asked for before the loop is known to be flat
        let (got, used) = run(1000, inward, 1500, false);
        assert!(matches!(got, Err(BridgeError::Exhausted(_))), "{got:?}");
        assert!(used <= 2100, "{used}");
        let (got, _) = run(1000, inward, u64::MAX, true);
        assert!(matches!(got, Err(BridgeError::Stopped(_))), "{got:?}");
    }
}
