// Written for solidcorex. Apache-2.0.
//! Boundary surfaces through four curves in one plane, held to the area inside them
//! (`scx_surfacing::bridge::boundary_surface`, scx#2715). The areas come from Green's theorem
//! over the curves as they are written here, without a kernel.
//!
//! Beside a corner that points into the loop the four-sided patch lies over itself: over the
//! lines through (0, 0), (20, 0), (6, 6) and (0, 20) its area is 137.415, the region's 120. The
//! patch folds in other flat loops too, which their corners do not show, and with a third curve
//! inside or a side held to a face (scx#3379, scx#3384): that is read from the finished patch.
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
use scx_make::{Bound, EndOrder, PatchError, PatchRefusal, PatchSide};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface};
use scx_surfacing::bridge::{
    BoundaryCurve, BoundaryFace, BridgeError, CurveSource, boundary_join, boundary_surface,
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
            strength: None,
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
    let BoundaryFace { face, basis, .. } = made.faces;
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
        let up = place.x.cross(place.y) * if down { -1.0 } else { 1.0 };
        is_the_face(&what, (&b, f), (want, within), curves, up, plane);
    }
}

/// `b` is one clean face `f` of the area `want`, to `within`, with `edges` edges, its normal
/// `up`; on the plane (`Surface::Plane`) or on a patch as `plane` says.
fn is_the_face(
    what: &str,
    (b, f): (&Brep, FaceId),
    (want, within): (f64, f64),
    edges: usize,
    up: Vec3,
    plane: bool,
) {
    let got = area_of(b);
    assert!((got - want).abs() < within, "{what}: area {got} vs {want}");
    assert_eq!(b.faces().len(), 1, "{what}");
    let found = b
        .edges()
        .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed))
        .count();
    assert_eq!(found, edges, "{what}: one edge a curve");
    let face = b.face(f).unwrap();
    let on_plane = matches!(face.surface(), Surface::Plane(_));
    assert_eq!(on_plane, plane, "{what}: {:?}", face.surface());
    let uv = face.uv_box().unwrap();
    let mid = Point2::new(
        0.5 * (uv.min().x + uv.max().x),
        0.5 * (uv.min().y + uv.max().y),
    );
    let n = face.surface().normal(mid, [Approach::Above; 2]).unwrap();
    assert!(
        n.as_vec().dot(up) > 1.0 - 1e-9,
        "{what}: {n:?} against {up:?}"
    );
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(r.is_clean() && r.class != Class::Solid, "{what}: {r:?}");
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
    // The arc runs by its length, a fit within an eighth of the zone of 1e-5: along its 20.9 mm
    // that is at most 2.7e-5 of area.
    is_its_region(&sides, 280.0 - 200.0 * (t - fmath::sin(t)), 2.7e-5, false);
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
            strength: None,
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
        // no more than the numbers, 2010 of the long side, and a fifth more for the reading before
        // are asked for before the loop is known to be flat
        let (got, used) = run(1000, inward, 1500, false);
        assert!(matches!(got, Err(BridgeError::Exhausted(_))), "{got:?}");
        assert!(used <= 2450, "{used}");
        let (got, _) = run(1000, inward, u64::MAX, true);
        assert!(matches!(got, Err(BridgeError::Stopped(_))), "{got:?}");
    }
}

/// Where a side starts and where it ends.
fn ends(side: &Side) -> [P; 2] {
    match *side {
        Side::Line(a, b) | Side::Cubic([a, .., b]) | Side::Divided([a, .., b]) => [a, b],
        Side::Arc(c, r, from, sweep) => {
            [from, from + sweep].map(|t| [c[0] + r * fmath::cos(t), c[1] + r * fmath::sin(t)])
        }
        Side::Apex(p) => [p, p],
    }
}

/// The side of the drawing a sheet through `u` and `v` faces, 1 up and -1 down, its loop
/// counter-clockwise `drawn`: by the right-hand rule about the loop, run as the curve of `u` is
/// drawn that the first of `v` starts on (`boundary_surface`, "Its side"). The other curve of its
/// direction stands for an apex.
fn faces(drawn: &[Side; 4], u: &[Side], v: &[Side]) -> f64 {
    let at = |a: P, b: P| fmath::hypot(a[0] - b[0], a[1] - b[1]) < 1e-3;
    let runs = |s: &&Side| !matches!(s, Side::Apex(_));
    let with = |s: &Side| {
        let [a, b] = ends(s);
        let same = |[p, q]: [P; 2]| at(a, p) && at(b, q);
        if drawn.iter().map(ends).any(same) {
            1.0
        } else {
            -1.0
        }
    };
    let [from, _] = ends(v.iter().find(runs).unwrap());
    let outer = [&u[0], &u[u.len() - 1]];
    let on = |s: &Side| ends(s).into_iter().any(|p| at(p, from));
    let k = usize::from(!on(outer[0]));
    match outer[k] {
        Side::Apex(_) => -with(outer[1 - k]),
        s => with(s),
    }
}

/// A side that comes back on itself, every corner pointing out: a cubic from (0, 0) to (20, 6)
/// under the lines x = 0, y = 16 and x = 20. The patch over it covers 278.587; the area between
/// the cubic and the top line is 260.
fn overhanging() -> [Side; 4] {
    [
        Side::Cubic([[0.0, 0.0], [30.0, 0.5], [-10.0, 5.5], [20.0, 6.0]]),
        Side::Line([20.0, 6.0], [20.0, 16.0]),
        Side::Line([20.0, 16.0], [0.0, 16.0]),
        Side::Line([0.0, 16.0], [0.0, 0.0]),
    ]
}

#[test]
fn a_side_that_comes_back_on_itself_is_the_face_inside_the_loop() {
    is_its_region(&overhanging(), 260.0, 1e-9, true);
}

/// A loop that crosses itself with every corner pointing out: the cubic reaches y = 12 and
/// crosses the line y = 10 twice. No area is inside it, so it is refused, naming the loop.
#[test]
fn a_flat_loop_that_crosses_itself_with_its_corners_out_is_refused() {
    let sides = [
        Side::Cubic([[0.0, 0.0], [5.0, 16.0], [15.0, 16.0], [20.0, 0.0]]),
        Side::Line([20.0, 0.0], [20.0, 10.0]),
        Side::Line([20.0, 10.0], [0.0, 10.0]),
        Side::Line([0.0, 10.0], [0.0, 0.0]),
    ];
    for (what, place, sides, _) in every_way(&sides) {
        let e = through(&sides, &place).map(|(_, f)| f).expect_err(&what);
        assert!(
            matches!(
                e,
                BridgeError::Region(scx_planar::CurveRegionsError::Loop { .. })
            ),
            "{what}: {e:?}"
        );
    }
}

/// The four lines round the corner (6, 6), which points in: 120 inside them.
const INWARD: [P; 4] = [[0.0, 0.0], [20.0, 0.0], [6.0, 6.0], [0.0, 20.0]];
/// The same with (14, 14), which points out: 280 inside them.
const OUTWARD: [P; 4] = [[0.0, 0.0], [20.0, 0.0], [14.0, 14.0], [0.0, 20.0]];

/// The curves of a network one way, then the other.
type Ways = [Vec<BoundaryCurve>; 2];

/// Every way a loop with a third curve `inner` from its last side to its second can be given: in
/// each place, each direction's curves from either end, either direction first, the curves run
/// as drawn or every other one back. With the way the face looks and the third curve's index.
fn every_network(sides: &[Side; 4], inner: Side) -> Vec<(String, Place, Ways, Vec3, usize)> {
    let mut out = Vec::new();
    for (n, place) in places().into_iter().enumerate() {
        for turned in 0..16 {
            let [flip_u, flip_v, swap, against] = [1, 2, 4, 8].map(|bit| turned & bit != 0);
            let [a, b, c, d] = *sides;
            let mut u = vec![a, inner, c];
            let mut v = vec![d, b];
            if against {
                u[1] = back(u[1]);
                u[2] = back(u[2]);
                v[0] = back(v[0]);
            }
            if flip_u {
                u.reverse();
            }
            if flip_v {
                v.reverse();
            }
            let give = |s: &[Side]| s.iter().map(|s| place.curve(s)).collect::<Vec<_>>();
            let (ways, third) = if swap {
                ([give(&v), give(&u)], 3)
            } else {
                ([give(&u), give(&v)], 1)
            };
            let side = if swap {
                faces(sides, &v, &u)
            } else {
                faces(sides, &u, &v)
            };
            let up = place.x.cross(place.y) * side;
            out.push((
                format!("place {n}, turned {turned:04b}"),
                place,
                ways,
                up,
                third,
            ));
        }
    }
    out
}

fn network([u, v]: &Ways) -> Result<(Brep, BoundaryFace), BridgeError> {
    let made = boundary_surface(u, v, &mut PlainCx::new().cx(&Document::default()))?;
    Ok((made.body, made.faces))
}

/// The loop with the third curve `inner` is one clean face of the area `want` with its four
/// sides as edges, however it is given: on the plane, or on the patch it has always had. A
/// network with cubic sides is fitted, which takes long, so one in seven ways to give it is asked.
fn is_the_region_of(sides: &[Side; 4], inner: Side, want: f64, plane: bool) {
    is_the_region_owing(sides, inner, want, plane, None);
}

/// [`is_the_region_of`], its face owing `owed`.
fn is_the_region_owing(sides: &[Side; 4], inner: Side, want: f64, plane: bool, owed: Option<Owed>) {
    let basis = owed.map(|owed| Basis::Sampled { owed });
    let fitted = matches!(sides[1], Side::Cubic(_));
    let ways = every_network(sides, inner).into_iter();
    for (what, _, ways, up, _) in ways.step_by(if fitted { 7 } else { 1 }) {
        let (b, made) = network(&ways).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(made.basis, basis, "{what}: what is owed");
        is_the_face(&what, (&b, made.face), (want, 1e-6), 4, up, plane);
    }
}

/// The third curve is refused by name in the loop, however it is given.
fn is_outside(sides: &[Side; 4], inner: Side) {
    for (what, _, ways, _, third) in every_network(sides, inner) {
        let e = network(&ways).map(|(_, f)| f).expect_err(&what);
        assert!(
            matches!(e, BridgeError::OutsideLoop { curve, .. } if curve == third),
            "{what}: {e:?}"
        );
    }
}

/// The lines through `corners`, the second and the fourth as cubics on the same points. A third
/// curve that crosses those two at different shares of their length is not fitted between lines.
fn between_cubics(corners: [P; 4]) -> [Side; 4] {
    let cubic = |side: Side| {
        let Side::Line(a, b) = side else {
            return side;
        };
        let at = |t: f64| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
        Side::Cubic([a, at(1.0 / 3.0), at(2.0 / 3.0), b])
    };
    let [a, b, c, d] = lines(corners);
    [a, cubic(b), c, cubic(d)]
}

/// Third curves that stay inside the loop, one 0.24 mm and one 2.45 mm under the corner (6, 6):
/// the face inside the loop holds them.
#[test]
fn a_third_curve_inside_a_loop_with_an_inward_corner_is_on_the_face_inside_it() {
    let near = Side::Line([0.0, 8.0], [14.4, 2.4]);
    is_the_region_of(&lines(INWARD), near, 120.0, true);
    let far = Side::Line([0.0, 4.0], [13.0, 3.0]);
    is_the_region_of(&between_cubics(INWARD), far, 120.0, true);
}

/// Where the corner points out the network keeps its patch.
#[test]
fn a_third_curve_inside_a_loop_with_its_corners_out_keeps_its_patch() {
    let half = Side::Line([0.0, 10.0], [17.0, 7.0]);
    is_the_region_of(&lines(OUTWARD), half, 280.0, false);
    let low = Side::Line([0.0, 4.0], [17.0, 7.0]);
    is_the_region_of(&between_cubics(OUTWARD), low, 280.0, false);
}

/// A third curve that passes the corner (6, 6) by 0.68 mm on the outside is not on the face
/// inside the loop: refused, naming the curve.
#[test]
fn a_third_curve_that_leaves_the_loop_is_refused_by_name() {
    is_outside(&lines(INWARD), Side::Line([0.0, 10.0], [13.0, 3.0]));
}

/// The cubic `y = c0 + c1 x + c2 x^2 + c3 x^3` from x = 0 to `end`.
fn graph(c: [f64; 4], end: f64) -> Side {
    let [a0, a1, a2, a3] = [c[0], c[1] * end, c[2] * end * end, c[3] * end * end * end];
    Side::Cubic([
        [0.0, a0],
        [end / 3.0, a0 + a1 / 3.0],
        [2.0 * end / 3.0, a0 + 2.0 * a1 / 3.0 + a2 / 3.0],
        [end, a0 + a1 + a2 + a3],
    ])
}

/// `y = (x - 10)^2 (p + q x) - off` from (0, 8) to (14.4, 2.4): `off` below the loop's first side
/// at (10, 0) and inside the loop everywhere else.
fn down_to_the_first_side(off: f64) -> Side {
    let p = (8.0 + off) / 100.0;
    let q = ((2.4 + off) / (4.4 * 4.4) - p) / 14.4;
    graph(
        [100.0 * p - off, 100.0 * q - 20.0 * p, p - 20.0 * q, q],
        14.4,
    )
}

/// A third curve that only touches a side of the loop is inside it. So is one that passes the
/// side by less than the resolution; one that passes it by more is outside.
#[test]
fn a_third_curve_that_touches_a_side_of_the_loop_is_inside_to_the_resolution() {
    for off in [-4.0e-5, 0.0, 0.7e-5] {
        is_the_region_of(&lines(INWARD), down_to_the_first_side(off), 120.0, true);
    }
    is_outside(&lines(INWARD), down_to_the_first_side(4.0e-5));
}

/// The parabola `y = 6 + off - (x - 6) + c (x - 6)^2` from x = 0 to (13, 3). It passes `off` over
/// the corner (6, 6) and is under both sides everywhere else.
fn round_the_corner(off: f64) -> Side {
    let c = (4.0 - off) / 49.0;
    graph([12.0 + off + 36.0 * c, -1.0 - 12.0 * c, c, 0.0], 13.0)
}

/// A third curve that touches the loop at the corner (6, 6), within the resolution, meets the
/// side it ends on twice, there and at its end: no patch is made through such a network, and it is
/// refused for that whichever side of the corner rounding puts it on. One that passes under the
/// corner by more than the resolution is on the face inside the loop.
#[test]
fn a_third_curve_that_touches_the_loop_at_its_corner_crosses_a_side_twice() {
    let sides = between_cubics(INWARD);
    is_the_region_of(&sides, round_the_corner(-4.0e-5), 120.0, true);
    for off in [-0.7e-5, 0.0, 0.7e-5] {
        for (what, _, ways, _, _) in every_network(&sides, round_the_corner(off)) {
            let e = network(&ways).map(|(_, f)| f).expect_err(&what);
            assert!(
                matches!(
                    e,
                    BridgeError::Patch(PatchError::Refused(PatchRefusal::Crossings {
                        count: 2,
                        ..
                    }))
                ),
                "off by {off}, {what}: {e:?}"
            );
        }
    }
}

/// A flat sheet in the plane of `place`, over `x` and `y`, and its edge along `side`, a line, held
/// in the `order`. With the line the way that edge is drawn.
fn sheet_beside(
    place: &Place,
    [x, y]: [[f64; 2]; 2],
    side: Side,
    order: EndOrder,
) -> (Brep, BoundaryCurve, Side) {
    let over = |[a, b]: [f64; 2]| Extent1d::new(0.0, b - a).unwrap();
    let f = Frame::new(place.at([x[0], y[0]]), place.x.cross(place.y), place.x).unwrap();
    let b = scx_make::face(
        &Surface::Plane(Plane::new(f)),
        &Bound::Box(Extent2d::from_intervals(over(x), over(y))),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let [from, to] = ends(&side).map(|p| place.at(p));
    let (edge, drawn) = b
        .edges()
        .find_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
            let runs = |a: Point3, b: Point3| p.distance(a) < 1e-9 && q.distance(b) < 1e-9;
            if runs(from, to) {
                Some((e.id(), side))
            } else {
                runs(to, from).then(|| (e.id(), back(side)))
            }
        })
        .unwrap();
    let source = CurveSource::Edge {
        body: b.clone(),
        edge,
    };
    let curve = BoundaryCurve {
        source,
        order,
        strength: None,
    };
    (b, curve, drawn)
}

/// The loop with its first side held to the flat sheet `beside` it: the sheet, the result, the
/// way its face looks. The held direction is given first, then second, and the first curve across
/// it, the loop's last side, is drawn with the loop, then against it: the patch starts at the side
/// across from the held one, then at the held one.
#[allow(clippy::type_complexity)]
fn held(
    sides: &[Side; 4],
    y: [f64; 2],
    order: EndOrder,
) -> Vec<(
    String,
    Brep,
    Vec3,
    Result<(Brep, BoundaryFace), BridgeError>,
)> {
    let mut out = Vec::new();
    for (n, place) in places().into_iter().enumerate() {
        let (sheet, a, drawn) = sheet_beside(&place, [[0.0, 20.0], y], sides[0], order);
        for against in [false, true] {
            let [_, b, c, mut d] = *sides;
            if against {
                d = back(d);
            }
            let up = place.x.cross(place.y) * faces(sides, &[drawn, c], &[d, b]);
            let [b, c, d] = [b, c, d].map(|s| place.curve(&s));
            for (swap, ways) in [
                (
                    false,
                    [vec![a.clone(), c.clone()], vec![d.clone(), b.clone()]],
                ),
                (true, [vec![d, b], vec![a.clone(), c]]),
            ] {
                // held only the second way, the ways are taken the other way round
                let what = format!("place {n}, {order:?}, against {against}, swapped {swap}");
                out.push((what, sheet.clone(), up, network(&ways)));
            }
        }
    }
    out
}

/// The first line held to a flat sheet on its other side. The flat face goes on from the sheet
/// in one plane, so it is held; it joins the sheet along that line, 200 and the area inside.
/// Where the corner points in the patch covers 131.283.
#[test]
fn a_loop_held_to_a_flat_sheet_is_the_face_inside_it() {
    for (corners, want, plane) in [(INWARD, 120.0, true), (OUTWARD, 280.0, false)] {
        for order in [EndOrder::G1, EndOrder::G2] {
            for (what, sheet, up, made) in held(&lines(corners), [-10.0, 0.0], order) {
                let (b, made) = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let owed = Some(Basis::Sampled {
                    owed: Owed::BoundaryContinuity,
                });
                assert_eq!(made.basis, owed, "{what}");
                is_the_face(&what, (&b, made.face), (want, 1e-6), 4, up, plane);
                let doc = Document::default();
                let joined = boundary_join(&sheet, &b, &mut PlainCx::new().cx(&doc)).unwrap();
                let got = area_of(&joined);
                assert!((got - want - 200.0).abs() < 1e-6, "{what}: joined {got}");
            }
        }
    }
}

/// Four lines round the corner (3, 3), which points in, the first and the last each held to a flat
/// sheet of 200 on its other side, so that a curve is held both ways: the face inside them, by the
/// shoelace formula `(20 * 3 + 3 * 20) / 2 = 60`, and 460 joined to both sheets. The other two are
/// drawn either way and either direction is given first, from either end, so each held curve comes
/// first in the patch and last. The corner is so far in that the patch is turned over at the
/// middle of the sides across from the held ones: only at the held ones does it face as the loop.
#[test]
fn a_loop_held_to_flat_sheets_both_ways_is_the_face_inside_it() {
    let sides = lines([[0.0, 0.0], [20.0, 0.0], [3.0, 3.0], [0.0, 20.0]]);
    for (n, place) in places().into_iter().enumerate() {
        let below = [[0.0, 20.0], [-10.0, 0.0]];
        let left = [[-10.0, 0.0], [0.0, 20.0]];
        let (under, a, a_drawn) = sheet_beside(&place, below, sides[0], EndOrder::G1);
        let (beside, d, d_drawn) = sheet_beside(&place, left, sides[3], EndOrder::G1);
        for turned in 0..16 {
            let [back_b, back_c, flip, swap] = [1, 2, 4, 8].map(|bit| turned & bit != 0);
            let what = format!("place {n}, turned {turned:04b}");
            let run = |s: Side, turn: bool| {
                let s = if turn { back(s) } else { s };
                (s, place.curve(&s))
            };
            let mut u = vec![(a_drawn, a.clone()), run(sides[2], back_c)];
            let mut v = vec![(d_drawn, d.clone()), run(sides[1], back_b)];
            if swap {
                core::mem::swap(&mut u, &mut v);
            }
            if flip {
                v.reverse();
            }
            let ([u_drawn, v_drawn], ways): ([Vec<Side>; 2], Ways) = {
                let ((us, u), (vs, v)) = (u.into_iter().unzip(), v.into_iter().unzip());
                ([us, vs], [u, v])
            };
            let up = place.x.cross(place.y) * faces(&sides, &u_drawn, &v_drawn);
            let (b, made) = network(&ways).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            is_the_face(&what, (&b, made.face), (60.0, 1e-6), 4, up, true);
            let doc = Document::default();
            let mut joined = b;
            for sheet in [&under, &beside] {
                joined = boundary_join(sheet, &joined, &mut PlainCx::new().cx(&doc)).unwrap();
            }
            let got = area_of(&joined);
            assert!((got - 460.0).abs() < 1e-6, "{what}: joined {got}");
        }
    }
}

/// The inside of the loop lies over the sheet: its sides leave the sheet and come back round it.
/// The flat face would turn back over the sheet at the held line, so the fold is refused.
#[test]
fn a_loop_held_to_a_flat_sheet_inside_it_is_refused() {
    let sides = [
        Side::Line([0.0, 0.0], [20.0, 0.0]),
        Side::Cubic([[20.0, 0.0], [25.0, -20.0], [40.0, 0.0], [20.0, 20.0]]),
        Side::Line([20.0, 20.0], [0.0, 20.0]),
        Side::Cubic([[0.0, 20.0], [-20.0, 0.0], [-5.0, -20.0], [0.0, 0.0]]),
    ];
    for (what, _, _, made) in held(&sides, [0.0, 10.0], EndOrder::G1) {
        let e = made.map(|(_, f)| f).expect_err(&what);
        assert!(matches!(e, BridgeError::Folds { .. }), "{what}: {e:?}");
    }
}

/// A line as a spline of `degree`: its control points stand evenly on it. From degree 29 on its
/// part of the loop's area is not read.
fn raised(place: &Place, a: P, b: P, degree: usize) -> BoundaryCurve {
    let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
    let points = (0..=degree)
        .map(|k| {
            let t = k as f64 / degree as f64;
            let p = [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
            place.at(p).to_array()
        })
        .collect();
    let c = NurbsCurve::<3>::new(KnotVector::new(degree, knots).unwrap(), points, None).unwrap();
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(
            Curve::Nurbs(Arc::new(c)),
            Extent1d::new(0.0, 1.0).unwrap(),
        )),
        order: EndOrder::G0,
        strength: None,
    }
}

/// Beside a side whose area is not read the corners tell nothing, and the finished patch is
/// asked: it folds at the corner that points in, and a region takes no spline of that degree. The
/// loop is refused with that reason; with the corner out it keeps its patch.
#[test]
fn a_side_whose_area_is_not_read_does_not_hide_a_fold() {
    for degree in [28, 29, 31] {
        for place in places() {
            let with = |c: [P; 4]| {
                let [_, b, top, d] = lines(c).map(|s| place.curve(&s));
                network(&[vec![raised(&place, c[0], c[1], degree), top], vec![d, b]])
            };
            let e = with(INWARD).map(|(_, f)| f).expect_err("it folds");
            assert!(
                matches!(
                    e,
                    BridgeError::Region(scx_planar::CurveRegionsError::Spans { .. })
                ),
                "degree {degree}: {e:?}"
            );
            let (b, made) = with(OUTWARD).unwrap();
            let up = place.x.cross(place.y);
            is_the_face("corner out", (&b, made.face), (280.0, 1e-9), 4, up, false);
        }
    }
}

/// The asking counts against the caller's budget: of rising grants, the first that reads the loop
/// and makes the patch over the side that comes back on itself doesn't tell whether it folds.
#[test]
fn asking_whether_the_patch_folds_is_charged_to_the_budget() {
    let place = places()[0];
    let [a, b, c, d] = overhanging().map(|s| place.curve(&s));
    let mut grant = 0;
    loop {
        grant += grant / 16 + 1;
        let mut cx = PlainCx::with_budget(grant);
        let e = boundary_surface(
            &[a.clone(), c.clone()],
            &[d.clone(), b.clone()],
            &mut cx.cx(&Document::default()),
        )
        .map(|m| m.faces)
        .expect_err("no grant ends between the patch and the answer");
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
        if matches!(e, BridgeError::Fold(_)) {
            break;
        }
    }
}

/// The area inside a loop of cubics by Green's theorem: Gauss's rule of four points a side is exact
/// to degree 7, and `x y' - y x'` has degree 5.
fn inside(sides: &[Side; 4]) -> f64 {
    let gauss = [
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
        (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
    ];
    let mut twice = 0.0;
    for side in sides {
        let Side::Cubic(c) = *side else {
            panic!("cubics only: {side:?}");
        };
        for (x, w) in gauss {
            for t in [0.5 - 0.5 * x, 0.5 + 0.5 * x] {
                let s = 1.0 - t;
                let at = |k: usize| {
                    s * s * s * c[0][k]
                        + 3.0 * s * t * (s * c[1][k] + t * c[2][k])
                        + t * t * t * c[3][k]
                };
                let by = |k: usize| {
                    3.0 * (s * s * (c[1][k] - c[0][k])
                        + 2.0 * s * t * (c[2][k] - c[1][k])
                        + t * t * (c[3][k] - c[2][k]))
                };
                twice += 0.5 * w * (at(0) * by(1) - at(1) * by(0));
            }
        }
    }
    0.5 * twice
}

/// Loops of cubics with every corner pointing out, whose patches the fold search
/// (`NurbsSurface::planar_fold`) leaves undecided. The first patch folds and was given as it was,
/// its area too large; the region inside the loop stands in for all of them.
#[test]
fn a_loop_whose_fold_is_not_decided_is_the_face_inside_it() {
    let folds = [
        [[-0.26, 9.03], [5.12, 3.34], [18.48, -1.02], [29.63, -11.32]],
        [
            [29.63, -11.32],
            [26.72, -1.11],
            [24.11, 5.26],
            [15.31, 11.67],
        ],
        [[15.31, 11.67], [8.38, 14.49], [0.63, 27.93], [-8.99, 28.96]],
        [
            [-8.99, 28.96],
            [-5.72, 21.45],
            [-2.29, 18.06],
            [-0.26, 9.03],
        ],
    ];
    let thin = [
        [[-10.1, 10.8], [-1.9, 2.3], [12.3, 4.6], [10.3, -1.6]],
        [[10.3, -1.6], [14.0, -4.7], [22.4, -1.3], [29.1, 11.7]],
        [[29.1, 11.7], [23.7, 9.3], [11.4, 18.4], [9.3, 29.9]],
        [[9.3, 29.9], [-6.3, 20.1], [4.2, 14.7], [-10.1, 10.8]],
    ];
    let drawn_in = [
        [[10.3, -3.0], [16.0, -2.7], [17.2, 10.1], [22.3, 10.7]],
        [[22.3, 10.7], [21.3, 12.6], [29.2, 21.0], [30.4, 21.6]],
        [[30.4, 21.6], [21.6, 18.0], [3.6, 15.4], [-8.8, 8.2]],
        [[-8.8, 8.2], [-5.8, 8.1], [8.3, -0.1], [10.3, -3.0]],
    ];
    for l in [folds, thin] {
        let sides = l.map(Side::Cubic);
        is_its_region(&sides, inside(&sides), 1e-6, true);
    }
    // With its sides run by their lengths this one's patch is told not to fold, and is kept: its
    // edges are refits within an eighth of the zone of 1e-5, 1.3e-4 of area along 100 mm. A patch
    // that lay over itself would have more area than the loop.
    let sides = drawn_in.map(Side::Cubic);
    let want = inside(&sides);
    // one start in five, which still has every side first, and both ways round
    for (what, place, sides, down) in every_way(&sides).into_iter().step_by(5) {
        let (b, f) = through(&sides, &place).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let up = place.x.cross(place.y) * if down { -1.0 } else { 1.0 };
        is_the_face(&what, (&b, f), (want, 1.3e-4), 4, up, false);
    }
}

/// A third curve that leaves the last side along it: the search for the places where the two meet
/// does not prove that it gives them all, so the face says what it owes. One that leaves the side
/// at a clear angle owes nothing.
#[test]
fn a_third_curve_that_leaves_a_side_along_it_is_on_a_face_that_owes_a_proof() {
    let sides = between_cubics(INWARD);
    let from = |x: f64| Side::Cubic([[0.0, 8.0], [x, 6.0], [8.0, 3.0], [14.4, 2.4]]);
    is_the_region_owing(&sides, from(0.0), 120.0, true, Some(Owed::InnerMeetings));
    is_the_region_of(&sides, from(1.0), 120.0, true);
}

/// A flat boundary surface costs no more than its grant, whatever it is made of: a corner that
/// points in, a third curve, one each way, a side that comes back, a side held to a sheet, a patch
/// that stays, and a loop whose fold the first search is cut off over. What it charges without a
/// limit is enough; one unit less is not, nor is any of the smaller grants tried.
#[test]
fn a_flat_boundary_surface_costs_no_more_than_its_grant() {
    let place = places()[0];
    let line = |a: P, b: P| place.curve(&Side::Line(a, b));
    let lay = |s: [Side; 4]| s.map(|s| place.curve(&s));
    let [a, b, c, d] = lay(lines(INWARD));
    let fifth = line([0.0, 8.0], [14.4, 2.4]);
    let across = line([6.0, 0.0], [1.8, 15.8]);
    let [oa, ob, oc, od] = lay(lines(OUTWARD));
    let [ha, hb, hc, hd] = lay(overhanging());
    let [ca, cb, cc, cd] = lay([
        [[-0.26, 9.03], [5.12, 3.34], [18.48, -1.02], [29.63, -11.32]],
        [
            [29.63, -11.32],
            [26.72, -1.11],
            [24.11, 5.26],
            [15.31, 11.67],
        ],
        [[15.31, 11.67], [8.38, 14.49], [0.63, 27.93], [-8.99, 28.96]],
        [
            [-8.99, 28.96],
            [-5.72, 21.45],
            [-2.29, 18.06],
            [-0.26, 9.03],
        ],
    ]
    .map(Side::Cubic));
    let beside = [[0.0, 20.0], [-10.0, 0.0]];
    let (_, first, _) = sheet_beside(&place, beside, lines(INWARD)[0], EndOrder::G1);
    let held = [vec![first, c.clone()], vec![d.clone(), b.clone()]];
    let cases: [(&str, Ways, bool); 7] = [
        (
            "third",
            [
                vec![a.clone(), fifth.clone(), c.clone()],
                vec![d.clone(), b.clone()],
            ],
            true,
        ),
        (
            "each way",
            [
                vec![a.clone(), fifth, c.clone()],
                vec![d.clone(), across, b.clone()],
            ],
            true,
        ),
        ("corner", [vec![a, c], vec![d, b]], true),
        ("comes back", [vec![ha, hc], vec![hd, hb]], true),
        ("patch", [vec![oa, oc], vec![od, ob]], false),
        ("undecided", [vec![ca, cc], vec![cd, cb]], true),
        ("held", held, true),
    ];
    let doc = Document::default();
    for (what, [u, v], plane) in cases {
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = boundary_surface(&u, &v, &mut own.cx(&doc));
            (made, own.charged())
        };
        let (made, whole) = run(u64::MAX);
        let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let face = made.body.face(made.faces.face).unwrap();
        assert_eq!(matches!(face.surface(), Surface::Plane(_)), plane, "{what}");
        let (again, used) = run(whole);
        let again = again.unwrap_or_else(|e| panic!("{what}, exact: {e:?}"));
        assert_eq!(used, whole, "{what}");
        assert_eq!(area_of(&again.body), area_of(&made.body), "{what}");
        // the grants between are spread out; 200 and 256 answered at 329 for the third curve
        let few = (0..32).map(|k| whole * k / 32);
        for grant in few.chain([200, 256, whole - 1]).filter(|g| *g < whole) {
            let (made, _) = run(grant);
            let e = made.map(|m| m.faces).expect_err(what);
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{what}, {grant}: {e:?}");
        }
    }
}
