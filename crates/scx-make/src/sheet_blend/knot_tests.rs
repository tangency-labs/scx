// Written for solidcorex. Apache-2.0.
//! The side of a trimmed edge a sheet blend reads, on sheets whose spans are known polynomials.

use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::{Chart, ChartKind, Curve, Curve2, Line, Line2, OnChart};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{KeptSide, NoSide, Surface};

use super::side::{BLOCK, half_angle};
use super::uses::Work;
use crate::sheet_blend::{
    BlendSide, ChainLine, Leave, SheetBlendError, SheetBlendRefusal, blend_edges, section_frames,
    section_frames_across, section_frames_outward,
};
use crate::{Bound, EndOrder, SectionFrame, face};

/// The bend's size: `z = BEND (u - 1)^q` past the knot `u = 1`.
const BEND: f64 = 3.0;

fn doc() -> Document {
    Document::default()
}

/// A bicubic sheet over `u, v in [0, 2]`, each with a knot of multiplicity `times` at 1:
/// `x = 10 u + skew v`, `y = 10 v` and `z` the sum of `BEND (u - 1)^q` past `u = 1` and the same
/// in `v`, `q = 4 - times` the first power that such a knot lets past it. The part `u, v <= 1`
/// is flat. `rational` gives the net weights, the flat part flat still.
fn sheet(times: usize, skew: f64, rational: bool) -> Surface {
    sheet_over([1.0; 2], times, skew, rational)
}

/// [`sheet`] with its parameters from 0 to twice `wide`, the knots at `wide`.
fn sheet_over(wide: [f64; 2], times: usize, skew: f64, rational: bool) -> Surface {
    let mut knots = vec![0.0; 4];
    knots.extend(vec![1.0; times]);
    knots.extend(vec![2.0; 4]);
    let n = knots.len() - 4;
    // the control values are the blossoms at three knots in a row
    let three = |i: usize| [knots[i + 1], knots[i + 2], knots[i + 3]];
    let at: Vec<f64> = (0..n).map(|i| three(i).iter().sum::<f64>() / 3.0).collect();
    let past: Vec<f64> = (0..n)
        .map(|i| {
            let [a, b, c] = three(i).map(|k| k - 1.0);
            if knots[i + 1] < 1.0 {
                return 0.0;
            }
            match times {
                1 => a * b * c,
                2 => (a * b + b * c + c * a) / 3.0,
                _ => (a + b + c) / 3.0,
            }
        })
        .collect();
    let mut points = Vec::new();
    for (u, zu) in at.iter().zip(&past) {
        for (v, zv) in at.iter().zip(&past) {
            points.push([10.0 * u + skew * v, 10.0 * v, BEND * (zu + zv)]);
        }
    }
    let weights = rational.then(|| {
        let w = (0..n * n).map(|i| [1.0, 1.25, 1.5][i % 3]).collect();
        Net::new(n, n, w).unwrap()
    });
    let k = |wide: f64| KnotVector::new(3, knots.iter().map(|k| k * wide).collect()).unwrap();
    let net = Net::new(n, n, points).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(wide[0]), k(wide[1]), net, weights).unwrap(),
    ))
}

/// The face of `s` inside the straight loop through `outer`, less those through `holes`.
fn trimmed(s: &Surface, outer: &[[f64; 2]], holes: &[&[[f64; 2]]]) -> Brep {
    let lines = |c: &[[f64; 2]]| -> Vec<Segment> {
        let at = |i: usize| Point2::from_array(c[i % c.len()]);
        (0..c.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect()
    };
    let holes = holes.iter().map(|h| lines(h)).collect();
    let r = Region::new(lines(outer), holes, doc().resolution()).unwrap();
    face(s, &Bound::Region(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The edge whose middle is the point of `s` at `uv`.
fn edge(body: &Brep, s: &Surface, uv: [f64; 2]) -> EdgeId {
    let at = s.point(Point2::from_array(uv));
    let near = |e: &EdgeShape| match e {
        EdgeShape::Curve { curve, interval } => curve
            .point(0.5 * (interval.min() + interval.max()))
            .distance(at),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let e = body
        .edges()
        .min_by(|a, b| near(a.shape()).total_cmp(&near(b.shape())))
        .unwrap();
    assert!(near(e.shape()) < 0.2, "no edge at {uv:?}");
    e.id()
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// The frames of an edge read each way: square out of the face, along `out` and against it.
fn all_ways(b: &Brep, e: &[EdgeId], out: Vec3) -> Vec<SectionFrame> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut f = section_frames_outward(b, e, out, 7).unwrap();
    f.extend(section_frames(b, e, out, 7, 0.1).unwrap());
    f.extend(section_frames(b, e, -out, 7, 0.1).unwrap());
    f.extend(section_frames_across(b, e, out, 7, 0.1, &mut budget, &stop).unwrap());
    f.extend(section_frames_across(b, e, -out, 7, 0.1, &mut budget, &stop).unwrap());
    f
}

/// The frames leave in the plane `z = 0` and do not bend off it.
fn is_flat(frames: &[SectionFrame], what: &str) {
    for (i, f) in frames.iter().enumerate() {
        let off = [f.leave.z, f.bend.z, f.bend_change.z];
        assert!(
            off.iter().all(|z| z.abs() < 1e-12),
            "{what}, frame {i}: leaves, bends and changes its bend off the plane by {off:?}"
        );
    }
}

/// The flat quarter keeps its own plane, bend and change of bend past the knots at 1 in `u` and
/// `v` that it is trimmed at, whatever their multiplicity (a crease at 3), for a trim on the
/// knot, a rounding short of it or half the resolution short of it, both directions of the net
/// and rational nets; its corner on both knots included.
#[test]
fn a_trim_on_a_knot_is_read_on_the_face_s_side() {
    let half = 0.5 * doc().resolution().zone().mm() / 10.0;
    for times in 1..=3 {
        for rational in [false, true] {
            for skew in [0.0, -5.0, 5.0] {
                for off in [0.0, -f64::EPSILON, -half] {
                    let s = sheet(times, skew, rational);
                    let k = 1.0 + off;
                    let b = trimmed(&s, &[[0.0, 0.0], [k, 0.0], [k, k], [0.0, k]], &[]);
                    let what =
                        format!("times {times}, rational {rational}, skew {skew}, off {off:e}");
                    let on_u = edge(&b, &s, [1.0, 0.5]);
                    is_flat(&all_ways(&b, &[on_u], v(1.0, 0.0, 0.0)), &what);
                    let on_v = edge(&b, &s, [0.5, 1.0]);
                    is_flat(&all_ways(&b, &[on_v], v(0.0, 1.0, 0.0)), &what);
                }
            }
        }
    }
}

/// The bent part beside the same knot keeps its bend: `2 BEND / 100` a mm for a double knot, where
/// the sheet runs level into it.
#[test]
fn the_part_past_the_knot_keeps_its_bend() {
    let s = sheet(2, 0.0, false);
    let b = trimmed(&s, &[[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]], &[]);
    let e = edge(&b, &s, [1.0, 0.5]);
    for f in all_ways(&b, &[e], v(-1.0, 0.0, 0.0)) {
        assert!(
            (f.bend - v(0.0, 0.0, 2.0 * BEND / 100.0)).length() < 1e-12,
            "{f:?}"
        );
    }
}

/// A strip of the bent part wider than the resolution is the face's, and what a blend goes on
/// from.
#[test]
fn a_trim_past_the_resolution_reads_its_own_strip() {
    let s = sheet(2, 0.0, false);
    let k = 1.0 + 3.0 * doc().resolution().zone().mm() / 10.0;
    let b = trimmed(&s, &[[0.0, 0.0], [k, 0.0], [k, 1.0], [0.0, 1.0]], &[]);
    let e = edge(&b, &s, [1.0, 0.5]);
    for f in section_frames_outward(&b, &[e], v(1.0, 0.0, 0.0), 5).unwrap() {
        assert!((f.bend.length() - 2.0 * BEND / 100.0).abs() < 1e-6, "{f:?}");
    }
}

/// A hole's edges on the knots, and a corner of the face that turns inward there.
#[test]
fn a_hole_and_an_inward_corner_are_read_on_the_face_s_side() {
    for times in 1..=3 {
        let s = sheet(times, 0.0, false);
        // the hole's right and top edges lie on the bent parts' sides of the knots
        let hole: &[[f64; 2]] = &[[1.0, 0.25], [1.0, 0.75], [1.5, 0.75], [1.5, 0.25]];
        let b = trimmed(
            &s,
            &[[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]],
            &[hole],
        );
        let e = edge(&b, &s, [1.0, 0.5]);
        is_flat(&all_ways(&b, &[e], v(1.0, 0.0, 0.0)), "hole");
        // an L about the bent quarter: along u = 1, v in [0.5, 1] it is flat to the left
        let l = [
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 0.5],
            [1.0, 0.5],
            [1.0, 1.0],
            [0.0, 1.0],
        ];
        let b = trimmed(&s, &l, &[]);
        let e = edge(&b, &s, [1.0, 0.75]);
        let f = section_frames_outward(&b, &[e], v(1.0, 0.0, 0.0), 5).unwrap();
        is_flat(&f, "inward corner");
    }
}

/// Edges that touch the knot line at one end, and a chain that runs along it for a part and
/// slants off it: the flat part throughout, walked either way.
#[test]
fn slanting_edges_that_meet_the_knot_are_read_on_the_face_s_side() {
    for times in 1..=3 {
        let s = sheet(times, 3.0, false);
        let b = trimmed(&s, &[[0.0, 0.0], [1.0, 0.5], [0.0, 1.0]], &[]);
        for uv in [[0.5, 0.25], [0.5, 0.75]] {
            let e = edge(&b, &s, uv);
            is_flat(&all_ways(&b, &[e], v(1.0, 0.0, 0.0)), "one end on the knot");
        }
        let b = trimmed(
            &s,
            &[[0.0, 0.0], [1.0, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 1.0]],
            &[],
        );
        let e = [edge(&b, &s, [1.0, 0.25]), edge(&b, &s, [0.75, 0.75])];
        is_flat(&all_ways(&b, &e, v(1.0, 0.0, 0.0)), "a part on the knot");
        is_flat(
            &all_ways(&b, &[e[1], e[0]], v(1.0, 0.0, 0.0)),
            "the same backwards",
        );
    }
}

/// A frame that runs over the face, but from its corner out past the trim beside the edge.
#[test]
fn a_frame_from_a_corner_past_the_next_trim_reads_the_face() {
    for times in 1..=3 {
        let s = sheet(times, 0.0, false);
        let b = trimmed(&s, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[]);
        let e = edge(&b, &s, [1.0, 0.5]);
        let f = section_frames(&b, &[e], v(-2.0, 1.0, 0.0), 5, 0.1).unwrap();
        is_flat(&f, "over the face and past v = 1");
    }
}

/// An edge whose curve starts at rest has no direction there; its frames are still read.
#[test]
fn an_edge_at_rest_at_its_end_is_read() {
    let at = |x, y| Point2::new(x, y);
    let start = at(0.0, 0.0);
    let r = Region::new(
        vec![
            Segment::cubic(start, start, at(6.0, -2.0), at(10.0, 0.0)),
            Segment::line(at(10.0, 0.0), at(10.0, 10.0)),
            Segment::line(at(10.0, 10.0), at(0.0, 10.0)),
            Segment::line(at(0.0, 10.0), start),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    let b = face(&plane, &Bound::Region(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let e = b
        .edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if curve.point(interval.max()).distance(Point3::new(10.0, 0.0, 0.0)) < 1e-9
                && curve.point(interval.min()).distance(Point3::new(0.0, 0.0, 0.0)) < 1e-9)
        })
        .unwrap()
        .id();
    let f = section_frames(&b, &[e], v(0.0, -1.0, 0.0), 5, 0.1).unwrap();
    is_flat(&f, "an edge at rest");
}

/// The reversed sheet: its natural normal and its loops the other way round.
#[test]
fn a_reversed_face_is_read_on_its_own_side() {
    for times in 1..=3 {
        let s = sheet(times, -5.0, false);
        let b = trimmed(&s, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[]);
        let mut d = b.edit();
        d.reverse_sheet(&doc()).unwrap();
        let (b, _) = d.finish(&doc()).unwrap();
        let e = edge(&b, &s, [1.0, 0.5]);
        is_flat(&all_ways(&b, &[e], v(1.0, 0.0, 0.0)), "u = 1 reversed");
        let e = edge(&b, &s, [0.5, 1.0]);
        is_flat(&all_ways(&b, &[e], v(0.0, 1.0, 0.0)), "v = 1 reversed");
    }
}

/// The face of the sheet whose uv is its `x, y` in mm (knots at 10), inside `outer`: made on the
/// plane and laid on the sheet, so its curved edges are exact where the sheet is flat.
fn curved(s: &Surface, outer: Vec<Segment>) -> Brep {
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    let r = Region::new(outer, vec![], doc().resolution()).unwrap();
    let made = face(&plane, &Bound::Region(r), &mut PlainCx::new().cx(&doc())).unwrap();
    let mut d = made.body.edit();
    d.edit_face(made.faces, |f| f.surface = s.clone()).unwrap();
    d.finish(&doc()).unwrap().0
}

/// A curved edge that touches the knot line at its middle, and an arc that runs on from a part on
/// it.
#[test]
fn curved_edges_that_touch_the_knot_are_read_on_the_face_s_side() {
    let at = |x, y| Point2::new(x, y);
    for times in 1..=3 {
        let s = sheet_over([10.0; 2], times, 0.0, false);
        // x = 5 + 5 * 4 t (1 - t): on the knot at t = 1/2 alone
        let far = 5.0 + 20.0 / 3.0;
        let b = curved(
            &s,
            vec![
                Segment::cubic(at(5.0, 0.0), at(far, 3.0), at(far, 7.0), at(5.0, 10.0)),
                Segment::line(at(5.0, 10.0), at(0.0, 5.0)),
                Segment::line(at(0.0, 5.0), at(5.0, 0.0)),
            ],
        );
        let e = edge(&b, &s, [10.0, 5.0]);
        is_flat(
            &all_ways(&b, &[e], v(1.0, 0.0, 0.0)),
            "touching at the middle",
        );

        let b = curved(
            &s,
            vec![
                Segment::line(at(0.0, 0.0), at(10.0, 0.0)),
                Segment::line(at(10.0, 0.0), at(10.0, 5.0)),
                Segment::arc(at(5.0, 5.0), at(10.0, 5.0), at(5.0, 10.0), Sense::Forward),
                Segment::line(at(5.0, 10.0), at(0.0, 0.0)),
            ],
        );
        let on = edge(&b, &s, [10.0, 2.5]);
        let h = 5.0 + 12.5_f64.sqrt();
        let arc = edge(&b, &s, [h, h]);
        for chain in [vec![on], vec![arc], vec![on, arc], vec![arc, on]] {
            is_flat(
                &all_ways(&b, &chain, v(1.0, 0.5, 0.0)),
                "an arc off the knot",
            );
        }
    }
}

/// A tube closed along `u`, a flat strip `z = 0, x in [0, 10]` first or last on its net and two
/// bent spans, 10 high. Cut at the strip's sides, one of which is the seam: the strip leaves flat
/// either way, and the seam's far side is a bent span.
#[test]
fn a_strip_beside_the_seam_does_not_read_across_it() {
    let strip = [[0.0, 0.0], [10.0, 0.0], [20.0, 0.0]];
    let bent = [[30.0, 0.0], [40.0, 0.0], [40.0, 20.0]];
    let back = [[15.0, 20.0], [-10.0, 20.0], [-10.0, 0.0]];
    for (first, spans) in [(0.0, [strip, bent, back]), (2.0, [bent, back, strip])] {
        let mut ring: Vec<[f64; 2]> = spans.concat();
        ring.push(ring[0]);
        let points = ring
            .iter()
            .flat_map(|p| [[p[0], 0.0, p[1]], [p[0], 10.0, p[1]]])
            .collect();
        let u = KnotVector::new(
            3,
            [[0.0; 4].as_slice(), &[1.0; 3], &[2.0; 3], &[3.0; 4]].concat(),
        )
        .unwrap();
        let w = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(10, 2, points).unwrap();
        let n = NurbsSurface::new(u, w, net, None)
            .and_then(|n| n.with_period(ParamAxis::U))
            .unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let last = first + 1.0;
        let b = trimmed(
            &s,
            &[[first, 0.0], [last, 0.0], [last, 1.0], [first, 1.0]],
            &[],
        );
        for (u, out) in [(first, -1.0), (last, 1.0)] {
            let e = edge(&b, &s, [u, 0.5]);
            is_flat(&all_ways(&b, &[e], v(out, 0.0, 0.0)), "a side of the strip");
        }
    }
}

/// The side does not hang on the scale of a parameter: the same corner on the knot, and the same
/// trim, with either parameter stretched ten thousand million times.
#[test]
fn a_stretched_parameter_is_read_on_the_face_s_side() {
    for times in 1..=3 {
        for wide in [[1e-3, 1e7], [1e7, 1e-3]] {
            let s = sheet_over(wide, times, 3.0, false);
            let at = |u: f64, v: f64| [u * wide[0], v * wide[1]];
            let b = trimmed(&s, &[at(0.0, 0.0), at(1.0, 0.5), at(0.0, 1.0)], &[]);
            for uv in [at(0.5, 0.25), at(0.5, 0.75)] {
                let e = edge(&b, &s, uv);
                is_flat(
                    &all_ways(&b, &[e], v(1.0, 0.0, 0.0)),
                    "a corner on the knot",
                );
            }
            let b = trimmed(
                &s,
                &[at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)],
                &[],
            );
            let e = edge(&b, &s, at(1.0, 0.5));
            is_flat(&all_ways(&b, &[e], v(1.0, 0.0, 0.0)), "a trim on the knot");
        }
    }
}

/// Trimmed at a crease, the face meets a tangent blend to a face level with it in its own plane:
/// the angle told at the seam is none, not the crease's.
#[test]
fn a_blend_from_a_face_trimmed_at_a_crease_meets_it_level() {
    let s = sheet(3, 0.0, false);
    let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let b = trimmed(&s, &square, &[]);
    let level = sheet(1, 0.0, false);
    let mut far = trimmed(&level, &square, &[]).edit();
    let moved = scx_num::math::Affine::translation(v(30.0, 0.0, 0.0));
    far.transform(&moved, &doc()).unwrap();
    let (far, _) = far.finish(&doc()).unwrap();
    let to = far
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let mid = curve.point(0.5 * (interval.min() + interval.max()));
                mid.distance(Point3::new(30.0, 5.0, 0.0)) < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let side = |body, edge| BlendSide {
        body,
        edge,
        order: EndOrder::G1,
    };
    let made = blend_edges(
        side(&b, edge(&b, &s, [1.0, 0.5])),
        side(&far, to),
        5,
        [0.0; 2],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    for seam in made.seams {
        assert!(seam.angle_at_stations < 1e-7, "{seam:?}");
    }
}

/// An edge whose curve turns off at the end of its interval: the last station leaves square to
/// the edge as it arrives, not to the way its curve goes on past it.
#[test]
fn an_edge_s_end_is_read_from_inside_it() {
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let made = trimmed(&plane, &square, &[]);
    let f = made.faces().next().unwrap().id();
    let e = edge(&made, &plane, [5.0, 0.0]);
    // on to (10, 5) past the corner at parameter 1
    let turns = |forward: bool| {
        let at = [0.0, 1.0, 2.0];
        let k = KnotVector::new(1, [[0.0].as_slice(), &at, &[2.0]].concat()).unwrap();
        let from = if forward { [0.0, 10.0] } else { [10.0, 0.0] };
        (k, [[from[0], 0.0], [from[1], 0.0], [from[1], 5.0]])
    };
    let forward = {
        let EdgeShape::Curve { curve, interval } = made.edge(e).unwrap().shape() else {
            panic!("no curve")
        };
        curve.point(interval.min()).x < 5.0
    };
    let (k, points) = turns(forward);
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let in_space = points.map(|[x, y]| [x, y, 0.0]).to_vec();
    let mut d = made.edit();
    d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: NurbsCurve::new(k.clone(), in_space, None).unwrap().into(),
        interval: over,
    };
    d.edit_face(f, |f| {
        for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge == e {
                u.geom = UseGeom::Pcurve {
                    curve: NurbsCurve::new(k.clone(), points.to_vec(), None)
                        .unwrap()
                        .into(),
                    interval: over,
                };
            }
        }
    })
    .unwrap();
    let (b, _) = d.finish(&doc()).unwrap();
    for f in section_frames_outward(&b, &[e], v(0.0, -1.0, 0.0), 5).unwrap() {
        assert!((f.leave - v(0.0, -1.0, 0.0)).length() < 1e-12, "{f:?}");
    }
}

/// A sheet of degree 3 across its rows and 1 along them, from its rows' `x, z` at `y = -1` and 1,
/// knots `[-1, 0, 0, 0, 1]`.
fn rows(points: Vec<[f64; 3]>, along_v: bool) -> Surface {
    let long = KnotVector::new(3, [[-1.0; 4].as_slice(), &[0.0; 3], &[1.0; 4]].concat()).unwrap();
    let (short, n) = if along_v {
        ([0.0, 0.0, 1.0, 1.0], [2, 7])
    } else {
        ([-1.0, -1.0, 1.0, 1.0], [7, 2])
    };
    let short = KnotVector::new(1, short.to_vec()).unwrap();
    let net = Net::new(n[0], n[1], points).unwrap();
    let (u, w) = if along_v {
        (short, long)
    } else {
        (long, short)
    };
    Surface::Nurbs(Arc::new(NurbsSurface::new(u, w, net, None).unwrap()))
}

/// The pin's `outward_frames_read_material_span_at_interior_knot_on_trimmed_face`: `z = x^2 + x^3`
/// kept for `x` in `[0, 1]` beside a flat part cut away; the fold `z = |x|` kept there; and the sheet
/// `(u + v, v, v^2 + v^3)` over the unit square, whose sheared corner leaves past the flat part cut
/// away below `v = 0`.
#[test]
fn the_pin_s_outward_frames_beside_a_part_cut_away() {
    let bend = [
        [-1.0, 0.0],
        [-2.0 / 3.0, 0.0],
        [-1.0 / 3.0, 0.0],
        [0.0, 0.0],
        [1.0 / 3.0, 0.0],
        [2.0 / 3.0, 1.0 / 3.0],
        [1.0, 2.0],
    ];
    let square = |lo: f64| [[0.0, lo], [1.0, lo], [1.0, 1.0], [0.0, 1.0]];
    let s = rows(
        bend.iter()
            .flat_map(|&[x, z]| [[x, -1.0, z], [x, 1.0, z]])
            .collect(),
        false,
    );
    let b = trimmed(&s, &square(-1.0), &[]);
    let e = edge(&b, &s, [0.0, 0.0]);
    for f in section_frames_outward(&b, &[e], v(-1.0, 0.0, 0.0), 3).unwrap() {
        assert!((f.leave - v(-1.0, 0.0, 0.0)).length() < 1e-12, "{f:?}");
        assert!((f.bend.z - 2.0).abs() < 1e-9, "{f:?}");
        assert!((f.bend_change.z + 6.0).abs() < 1e-9, "{f:?}");
    }

    let k = |t: &[f64]| KnotVector::new(1, t.to_vec()).unwrap();
    let points = [-1.0_f64, 0.0, 1.0]
        .iter()
        .flat_map(|&x| [[x, -1.0, x.abs()], [x, 1.0, x.abs()]])
        .collect();
    let fold = NurbsSurface::new(
        k(&[-1.0, -1.0, 0.0, 1.0, 1.0]),
        k(&[-1.0, -1.0, 1.0, 1.0]),
        Net::new(3, 2, points).unwrap(),
        None,
    );
    let s = Surface::Nurbs(Arc::new(fold.unwrap()));
    let b = trimmed(&s, &square(-1.0), &[]);
    let e = edge(&b, &s, [0.0, 0.0]);
    let down = v(-1.0, 0.0, -1.0) * 0.5_f64.sqrt();
    for f in section_frames_outward(&b, &[e], v(-1.0, 0.0, 0.0), 3).unwrap() {
        assert!((f.leave - down).length() < 1e-12, "{f:?}");
        assert!(
            f.bend.length() < 1e-9 && f.bend_change.length() < 1e-9,
            "{f:?}"
        );
    }

    let s = rows(
        [0.0, 1.0]
            .iter()
            .flat_map(|u| bend.map(|[v, z]| [u + v, v, z]))
            .collect(),
        true,
    );
    let b = trimmed(&s, &square(0.0), &[]);
    let e = edge(&b, &s, [0.0, 0.5]);
    let frames = section_frames_outward(&b, &[e], v(-1.0, 1.0, 0.0), 3).unwrap();
    let corner = frames
        .iter()
        .find(|f| f.p.distance(Point3::new(0.0, 0.0, 0.0)) < 1e-9)
        .unwrap();
    let leave = v(-1.0, 1.0, 0.0) * 0.5_f64.sqrt();
    assert!((corner.leave - leave).length() < 1e-12, "{corner:?}");
    assert!((corner.bend.z - 1.0).abs() < 1e-9, "{corner:?}");
    assert!(
        (corner.bend_change.z - 3.0 * 0.5_f64.sqrt()).abs() < 1e-9,
        "{corner:?}"
    );
}

/// An edge that ends at rest on the knot: its way there is that of its second derivative, and the
/// flat part is read.
#[test]
fn an_edge_at_rest_on_the_knot_is_read_on_the_face_s_side() {
    let at = |x, y| Point2::new(x, y);
    for times in 1..=3 {
        let s = sheet_over([10.0; 2], times, 0.0, false);
        let tip = at(10.0, 5.0);
        let b = curved(
            &s,
            vec![
                Segment::cubic(at(0.0, 0.0), at(6.0, 1.0), tip, tip),
                Segment::cubic(tip, tip, at(6.0, 9.0), at(0.0, 10.0)),
                Segment::line(at(0.0, 10.0), at(0.0, 0.0)),
            ],
        );
        for e in b.edges().filter(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve, interval }
                if [interval.min(), interval.max()]
                    .iter()
                    .any(|&t| curve.point(t).distance(Point3::new(10.0, 5.0, 0.0)) < 1e-9))
        }) {
            let f = section_frames(&b, &[e.id()], v(1.0, 0.0, 0.0), 5, 0.1).unwrap();
            is_flat(&f, "at rest on the knot");
        }
    }
}

/// A station a few resolutions from where a slanting edge leaves the knot is read where it is,
/// not on the knot from the other side.
#[test]
fn a_slanting_edge_beside_the_knot_is_read_where_it_is() {
    let zone = doc().resolution().zone().mm();
    for times in 1..=3 {
        let s = sheet_over([10.0; 2], times, 0.0, false);
        let b = trimmed(&s, &[[0.0, 0.0], [10.0, 5.0], [0.0, 10.0]], &[]);
        for uv in [[5.0, 2.5], [5.0, 7.5]] {
            let e = edge(&b, &s, uv);
            let line = ChainLine::new(
                &b,
                &[e],
                false,
                v(1.0, 0.0, 0.0),
                Leave::Across,
                0.1,
                EndOrder::G3,
                doc().resolution(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            for off in [0.5, 0.9, 1.05, 1.1, 2.0, 10.0].map(|n| n * zone) {
                for along in [off, line.length() - off] {
                    let f = line.frame_of(&line.at(along).unwrap()).unwrap();
                    is_flat(&[f], "beside the knot");
                }
            }
        }
    }
}

/// Edges that stay on the flat side, near the knot: one that ends a hundredth of the resolution
/// short of it, leaning towards it, and one that touches it just after its start and turns back.
#[test]
fn edges_just_short_of_the_knot_read_the_flat_side() {
    for times in 1..=3 {
        let s = sheet(times, 0.0, false);
        for [low, high] in [[3e-7, 1e-7], [1e-7, 3e-7]] {
            let outer = [[0.0, 0.0], [1.0 - low, 0.0], [1.0 - high, 0.8], [0.0, 0.8]];
            let b = trimmed(&s, &outer, &[]);
            let e = edge(&b, &s, [1.0, 0.4]);
            let f = section_frames_outward(&b, &[e], v(1.0, 0.0, 0.0), 5).unwrap();
            is_flat(&f, "leaning towards the knot");
        }
        let s = sheet_over([10.0; 2], times, 0.0, false);
        for a in [0.001, 0.0025] {
            let at = |t: f64| 10.0 - 2.0 * (t - a) * (t - a);
            let p = |x, y| Point2::new(x, y);
            let [first, last] = [p(at(0.0), 1.0), p(at(1.0), 9.0)];
            let mid = at(0.0) + 4.0 * a / 3.0;
            let next = at(0.0) + 8.0 * a / 3.0 - 2.0 / 3.0;
            let b = curved(
                &s,
                vec![
                    Segment::cubic(first, p(mid, 3.0), p(next, 7.0), last),
                    Segment::line(last, p(0.0, 5.0)),
                    Segment::line(p(0.0, 5.0), first),
                ],
            );
            let e = edge(&b, &s, [at(0.5), 5.0]);
            let f = section_frames_outward(&b, &[e], v(1.0, 0.0, 0.0), 5).unwrap();
            is_flat(&f, "touching the knot and turning back");
        }
    }
}

/// A trim well past a fold, on a panel whose parameter all but stands still at the trim: the
/// panel is left along itself, as it is where the parameter runs evenly.
#[test]
fn a_slow_parameter_past_a_fold_reads_its_own_panel() {
    let u = KnotVector::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
    )
    .unwrap();
    let even = [0.0, 0.160_001 / 3.0, 0.320_002 / 3.0, 0.160_001];
    // (t - 0.4)^3 + 0.064 + 1e-6 t
    let slow = [
        0.0,
        0.160_000_333_333_333_33,
        -0.079_999_333_333_333_33,
        0.280_001,
    ];
    let want = v(1.0, 0.0, 1.0) * 0.5_f64.sqrt();
    for past in [even, slow] {
        let flat = [-1.0, -2.0 / 3.0, -1.0 / 3.0].map(|x| [x, 0.0]);
        let points = (flat.into_iter().chain(past.map(|x| [x, x])))
            .flat_map(|[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let w = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(u.clone(), w, Net::new(7, 2, points).unwrap(), None).unwrap();
        let s = Surface::Nurbs(Arc::new(s));
        let b = trimmed(&s, &[[0.0, 0.0], [1.4, 0.0], [1.4, 1.0], [0.0, 1.0]], &[]);
        let e = edge(&b, &s, [1.4, 0.5]);
        for f in section_frames_outward(&b, &[e], want, 5).unwrap() {
            assert!((f.leave - want).length() < 1e-9, "{past:?}: {f:?}");
        }
    }
}

/// A pcurve that stands still at `at`.
fn still(at: [f64; 2]) -> Curve2 {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(k, vec![at; 3], None).unwrap()))
}

/// The side at the start of an edge whose pcurve stands still at `at`, for `order`.
fn told(s: &Surface, at: [f64; 2], order: EndOrder) -> Result<KeptSide, NoSide> {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    KeptSide::at(
        s,
        &still(at),
        over,
        Sense::Forward,
        0.0,
        order.conditions() - 1,
    )
}

/// A curve that stands still has no way. That is refused by name on a knot past which the surface
/// is another, and only there.
#[test]
fn a_curve_that_stands_still_is_refused_on_a_knot() {
    for times in 1..=3 {
        let s = sheet(times, 0.0, false);
        for on in [[1.0, 0.3], [0.3, 1.0], [1.0, 1.0]] {
            assert!(told(&s, on, EndOrder::G3).is_err(), "{on:?}");
        }
        for off in [[0.0, 0.3], [0.3, 0.7], [1.5, 2.0]] {
            let none = told(&s, off, EndOrder::G3).unwrap();
            assert_eq!(none.sides([1.0; 2]), [None; 2], "{off:?}");
        }
    }
}

/// `x` moved by `n` steps of the doubles.
fn ulps(mut x: f64, n: i64) -> f64 {
    for _ in 0..n.abs() {
        x = if n > 0 { x.next_up() } else { x.next_down() };
    }
    x
}

/// t2's cubic (1347D): its first derivative is two or four roundings long and leads away from the
/// knot, its second is far longer and points past it. The curve stays on the flat side all along.
/// Read along a given direction, as the edge's tangent in space rounds to nothing there.
#[test]
fn a_first_derivative_of_a_few_roundings_keeps_its_way() {
    let at = |x, y| Point2::new(x, y);
    for times in 1..=3 {
        let s = sheet_over([10.0; 2], times, 0.0, false);
        for short in [1, 2] {
            let (near, past) = (ulps(10.0, -short), 10.0 + 1e-8);
            let ends = [
                [
                    at(10.0, 2.0),
                    at(near, 2.0_f64.next_up()),
                    at(past, 5.0),
                    at(9.0, 8.0),
                ],
                [
                    at(9.0, 2.0),
                    at(past, 5.0),
                    at(near, 8.0_f64.next_down()),
                    at(10.0, 8.0),
                ],
            ];
            for [p0, p1, p2, p3] in ends {
                let b = curved(
                    &s,
                    vec![
                        Segment::line(at(0.0, 2.0), p0),
                        Segment::cubic(p0, p1, p2, p3),
                        Segment::line(p3, at(0.0, 8.0)),
                        Segment::line(at(0.0, 8.0), at(0.0, 2.0)),
                    ],
                );
                let middle = 0.125 * (p0.y + 3.0 * p1.y + 3.0 * p2.y + p3.y);
                let e = edge(&b, &s, [9.875, middle]);
                let f = section_frames(&b, &[e], v(1.0, 0.0, 0.0), 5, 0.1).unwrap();
                is_flat(&f, "a first derivative of a few roundings");
            }
        }
    }
}

/// `body`, whose flat face `face` lies in `z = 0`, with that face on the sheet `s` (its `u, v` there
/// `x, y`) and the pcurve of `edge` standing still at `at`, its middle, for a ten-millionth of its
/// length to either side. That is within what an edge and its pcurve may be apart.
fn standing_still(body: &Brep, face: FaceId, edge: EdgeId, s: &Surface, at: [f64; 2]) -> Brep {
    let mut d = body.edit();
    d.edit_face(face, |f| {
        f.surface = s.clone();
        for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let EdgeShape::Curve {
                curve: space,
                interval: over,
            } = body.edge(u.edge).unwrap().shape()
            else {
                continue;
            };
            let (a, b) = (over.min(), over.max());
            let [from, to] = [a, b].map(|t| space.point(t)).map(|p| [p.x, p.y]);
            let (mut knots, mut poles) = (vec![a, a, b, b], vec![from, to]);
            if u.edge == edge {
                let inner = [-1e-7, 1e-7].map(|k| 0.5 * (a + b) + k * (b - a));
                knots.splice(2..2, inner);
                poles.splice(1..1, [at, at]);
            }
            let k = KnotVector::new(1, knots).unwrap();
            let c = NurbsCurve::<2>::new(k, poles, None).unwrap();
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(c)),
                interval: *over,
            };
        }
    })
    .unwrap();
    d.finish(&doc()).unwrap().0
}

/// The edge whose middle is at `mid`.
fn edge_mid(b: &Brep, mid: Point3) -> EdgeId {
    let near = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let middle = curve.point(0.5 * (interval.min() + interval.max()));
            middle.distance(mid) < 1e-9
        }
        EdgeShape::Collapsed => false,
    };
    b.edges().find(near).unwrap().id()
}

/// The edge whose middle is at `(x, y, 0)`.
fn edge_at(b: &Brep, [x, y]: [f64; 2]) -> EdgeId {
    edge_mid(b, Point3::new(x, y, 0.0))
}

/// A flat square sheet up to the knot, its edge on the knot standing still at its middle; and that
/// edge.
fn still_sheet(times: usize) -> (Brep, EdgeId) {
    let at = |x, y| Point2::new(x, y);
    let s = sheet_over([10.0; 2], times, 0.0, false);
    let corners = [at(0.0, 0.0), at(10.0, 0.0), at(10.0, 10.0), at(0.0, 10.0)];
    let sides = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
    let b = curved(&s, sides.collect());
    let e = edge(&b, &s, [10.0, 5.0]);
    let f = b.faces().next().unwrap().id();
    (standing_still(&b, f, e, &s, [10.0, 5.0]), e)
}

/// A box under the square of side 10 in `z = 0`.
fn flat_box() -> Brep {
    let size = [10.0; 3].map(scx_num::units::Length::from_mm);
    let below = Frame::new(
        Point3::new(0.0, 0.0, -10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let made = crate::block(&below, size, &mut PlainCx::new().cx(&doc())).unwrap();
    made.body
}

/// As [`still_sheet`], the top of a box.
fn still_box(times: usize) -> (Brep, EdgeId) {
    let s = sheet_over([10.0; 2], times, 0.0, false);
    let b = flat_box();
    let e = edge_at(&b, [10.0, 5.0]);
    let top = b
        .edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| {
            let normal = b
                .face(*f)
                .unwrap()
                .surface()
                .normal(Point2::new(0.5, 0.5), [Approach::Above; 2]);
            Vec3::from(normal.unwrap()).z.abs() > 0.5
        })
        .unwrap();
    (standing_still(&b, top, e, &s, [10.0, 5.0]), e)
}

/// Where the way of the first edge is not determined at its middle, on a knot, no support face is
/// chosen, and that is said by its own name: not that there is no face, and not by taking the
/// other face of the edge.
#[test]
fn a_support_face_is_not_chosen_past_an_undetermined_way() {
    let no_way = |r: Result<Vec<SectionFrame>, SheetBlendError>, what: &str| {
        assert!(
            matches!(r, Err(SheetBlendError::Refused(SheetBlendRefusal::NoWay))),
            "{what}: {r:?}"
        );
    };
    let ask = |b: &Brep, e: EdgeId, to: Vec3, what: &str| {
        no_way(section_frames(b, &[e], to, 5, 0.1), what);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let across = section_frames_across(b, &[e], to, 5, 0.1, &mut budget, &stop);
        no_way(across, what);
        no_way(section_frames_outward(b, &[e], to, 5), what);
        for leave in [Leave::Along, Leave::Across] {
            let line = ChainLine::new(
                b,
                &[e],
                false,
                to,
                leave,
                0.1,
                EndOrder::G3,
                doc().resolution(),
                &mut budget,
                &stop,
            );
            assert!(
                matches!(
                    line,
                    Err(SheetBlendError::Refused(SheetBlendRefusal::NoWay))
                ),
                "{what}: a chain"
            );
        }
    };
    for times in 1..=3 {
        let (sheet, e) = still_sheet(times);
        ask(&sheet, e, v(1.0, 0.0, 0.0), "one face");
        // the wall beside the top is a plane, and keeps all of the way asked
        let (block, e) = still_box(times);
        for to in [v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)] {
            ask(&block, e, to, "a box");
        }

        // no face bounds all three, and no station falls on the middle one: it still has a say in
        // the side the chain is left on, but none in frames that leave it as they are told
        let plain = flat_box();
        let upright = edge_mid(&plain, Point3::new(10.0, 0.0, -5.0));
        let chain = [upright, e, edge_at(&plain, [5.0, 10.0])];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let to = v(1.0, 0.0, 1.0);
        section_frames(&block, &chain, to, 2, 0.1).unwrap();
        let mut across =
            |b: &Brep| section_frames_across(b, &chain, to, 2, 0.1, &mut budget, &stop);
        across(&plain).unwrap();
        no_way(across(&block), "an edge without a station");
    }
}

/// Where the way of an edge is not determined on a knot, a blend that holds no more than the
/// surface keeps across the knot is made, the same as from the edge whose curve runs evenly; one
/// that holds more is refused.
#[test]
fn an_undetermined_way_is_refused_only_above_what_the_knot_keeps() {
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let mut far = trimmed(&sheet_over([10.0; 2], 1, 0.0, false), &square, &[]).edit();
    let moved = scx_num::math::Affine::translation(v(30.0, 0.0, 0.0));
    far.transform(&moved, &doc()).unwrap();
    let (far, _) = far.finish(&doc()).unwrap();
    let to = edge_at(&far, [30.0, 5.0]);
    for times in 1..=3 {
        let even = trimmed(&sheet_over([10.0; 2], times, 0.0, false), &square, &[]);
        let even = (edge_at(&even, [10.0, 5.0]), even);
        for (still, e) in [still_sheet(times), still_box(times)] {
            // at four stations none is the middle, where the face is chosen
            for stations in [4, 5] {
                let orders = [EndOrder::G0, EndOrder::G1, EndOrder::G2, EndOrder::G3];
                for (held, order) in orders.into_iter().enumerate() {
                    let side = |body, edge| BlendSide { body, edge, order };
                    let blend = |b, e| {
                        let mut cx = PlainCx::new();
                        let made = blend_edges(
                            side(b, e),
                            side(&far, to),
                            stations,
                            [0.0; 2],
                            &mut cx.cx(&doc()),
                        )?;
                        let face = made.made.body.face(made.made.faces).unwrap();
                        let Surface::Nurbs(s) = face.surface() else {
                            panic!("a blend's surface");
                        };
                        Ok::<_, SheetBlendError>((
                            s.points().clone().into_points(),
                            made.seams[0].angle_at_stations,
                        ))
                    };
                    let got = blend(&still, e);
                    let what = format!("{times} times, {order:?}, {stations} stations");
                    if held + times > 3 {
                        let no =
                            matches!(got, Err(SheetBlendError::Refused(SheetBlendRefusal::NoWay)));
                        assert!(no, "{what}: {got:?}");
                    } else {
                        let ((got, angle), (want, _)) =
                            (got.unwrap(), blend(&even.1, even.0).unwrap());
                        assert_eq!(got.len(), want.len(), "{what}");
                        for (p, q) in got.iter().zip(&want) {
                            assert!(p[2].abs() < 1e-12, "{what}: {p:?}");
                            let off = p.iter().zip(q).map(|(a, b)| (a - b).abs());
                            assert!(off.fold(0.0, f64::max) < 1e-9, "{what}: {p:?} {q:?}");
                        }
                        // at a crease no tangent plane is told
                        assert_eq!(angle.is_nan(), times == 3 && stations == 5, "{what}");
                    }
                    // a chain is told the order as well
                    let line = ChainLine::new(
                        &still,
                        &[e],
                        false,
                        v(1.0, 0.0, 0.0),
                        Leave::Across,
                        0.1,
                        order,
                        doc().resolution(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    let line = line.and_then(|l| l.frame_of(&l.at(0.5 * l.length())?));
                    assert_eq!(line.is_ok(), held + times <= 3, "{what}: {line:?}");
                }
            }
        }
    }
}

/// A square tube of side `wide` that repeats round `axis`, of degree 1 with a crease at each
/// corner. Its first side is flat in `z = 0` with the parameters `x, y`, up to the knot at `wide`;
/// its knots round the tube are moved by `shift`.
fn tube(axis: ParamAxis, wide: f64, shift: f64) -> Surface {
    let round = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0].map(|k| k * wide + shift);
    let about = KnotVector::new(1, knots.to_vec()).unwrap();
    let along = KnotVector::new(1, vec![0.0, 0.0, wide, wide]).unwrap();
    let at = |[r, z]: [f64; 2], l: f64| match axis {
        ParamAxis::U => [r * wide, l * wide, z * wide],
        ParamAxis::V => [l * wide, r * wide, z * wide],
    };
    let ends = [0.0, 1.0];
    let s = match axis {
        ParamAxis::U => {
            let p = round.iter().flat_map(|r| ends.map(|l| at(*r, l)));
            NurbsSurface::new(about, along, Net::new(5, 2, p.collect()).unwrap(), None)
        }
        ParamAxis::V => {
            let p = ends.iter().flat_map(|l| round.map(|r| at(r, *l)));
            NurbsSurface::new(along, about, Net::new(2, 5, p.collect()).unwrap(), None)
        }
    };
    Surface::Nurbs(Arc::new(s.unwrap().with_period(axis).unwrap()))
}

/// [`still_sheet`]`(1)` moved by `by`, and the edge whose middle is at `mid`.
fn moved_sheet(by: &scx_num::math::Affine, mid: Point3) -> (Brep, EdgeId) {
    let mut d = still_sheet(1).0.edit();
    d.transform(by, &doc()).unwrap();
    let (b, _) = d.finish(&doc()).unwrap();
    let e = edge_mid(&b, mid);
    (b, e)
}

/// The blend of `order` from one edge to another at five stations.
fn blended(
    from: (&Brep, EdgeId),
    to: (&Brep, EdgeId),
    order: EndOrder,
) -> Result<crate::sheet_blend::EdgeBlend, SheetBlendError> {
    let side = |(body, edge)| BlendSide { body, edge, order };
    let mut cx = PlainCx::new();
    blend_edges(side(from), side(to), 5, [0.0; 2], &mut cx.cx(&doc()))
}

/// A crease is found where the surface reads the station: also a period on, and at the period's
/// cut, where its two sides are read at two ends of the knots. Else the two panels were taken for
/// one, and a G1 blend of the flat face went 0.83 mm off its plane.
#[test]
fn a_crease_is_found_a_period_on_and_at_the_cut() {
    let no_way =
        |r: &SheetBlendError| matches!(r, SheetBlendError::Refused(SheetBlendRefusal::NoWay));
    for axis in [ParamAxis::U, ParamAxis::V] {
        for shift in [-40.0, 0.0, 40.0] {
            let s = tube(axis, 10.0, shift);
            let (flat, _) = still_sheet(1);
            let f = flat.faces().next().unwrap().id();
            let (mid, by) = match axis {
                ParamAxis::U => ([10.0, 5.0], v(30.0, 0.0, 0.0)),
                ParamAxis::V => ([5.0, 10.0], v(0.0, 30.0, 0.0)),
            };
            let e = edge_at(&flat, mid);
            let still = standing_still(&flat, f, e, &s, mid);
            let middle = match axis {
                ParamAxis::U => Point3::new(30.0, 5.0, 0.0),
                ParamAxis::V => Point3::new(5.0, 30.0, 0.0),
            };
            let (far, to) = moved_sheet(&scx_num::math::Affine::translation(by), middle);
            let what = format!("{axis:?} moved {shift}");
            let made = blended((&still, e), (&far, to), EndOrder::G0).unwrap();
            assert!(made.seams[0].angle_at_stations.is_nan(), "{what}");
            let made = blended((&still, e), (&far, to), EndOrder::G1);
            assert!(made.as_ref().is_err_and(no_way), "{what}: {made:?}");
        }
        let s = tube(axis, 1.0, 0.0);
        for round in [0.0, 4.0, 8.0, -4.0] {
            let uv = match axis {
                ParamAxis::U => [round, 0.5],
                ParamAxis::V => [0.5, round],
            };
            assert!(told(&s, uv, EndOrder::G0).is_ok(), "{axis:?} {round}");
            assert!(told(&s, uv, EndOrder::G1).is_err(), "{axis:?} {round}");
        }
    }
}

/// The angle at a seam is that to the face the blend leaves, not to the other face of the edge:
/// upwards from a box's top edge it goes on from the wall, whatever the top is.
#[test]
fn a_seam_s_angle_is_to_the_face_the_blend_leaves() {
    // the sheet stands above the wall, its edge ten over the box's
    let up = scx_num::math::Affine::from_axes(
        v(0.0, 0.0, -1.0),
        v(0.0, 1.0, 0.0),
        v(1.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 30.0),
    );
    let (far, to) = moved_sheet(&up, Point3::new(10.0, 5.0, 20.0));
    for (times, order) in [(1, EndOrder::G0), (1, EndOrder::G1), (3, EndOrder::G0)] {
        let (block, e) = still_box(times);
        let made = blended((&block, e), (&far, to), order).unwrap();
        let angle = made.seams[0].angle_at_stations;
        assert!(angle.abs() < 1e-7, "{times} times, {order:?}: {angle}");
    }
}

/// The side a chain is left on reads the face's normals over a net's patches: each is charged,
/// also under an edge that has no knots of its own.
#[test]
fn the_patches_under_an_edge_are_charged_with_its_side() {
    let at = |i: u32| f64::from(i) * 0.25;
    let mut knots: Vec<f64> = (0..=40).map(at).collect();
    knots.insert(0, 0.0);
    knots.push(10.0);
    let k = KnotVector::new(1, knots).unwrap();
    let points = (0..=40).flat_map(|i| (0..=40).map(move |j| [at(i), at(j), 0.0]));
    let net = Net::new(41, 41, points.collect()).unwrap();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(k.clone(), k, net, None).unwrap(),
    ));
    let corners = [[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]].map(Point2::from_array);
    let sides = (0..3).map(|i| Segment::line(corners[i], corners[(i + 1) % 3]));
    let b = curved(&s, sides.collect());
    let e = edge(&b, &s, [5.0, 5.0]);
    // eight pieces, each across five patches each way and at most one more at either end
    paid(&b, &[e], v(1.0, 1.0, 0.0), 200..600);
}

/// What the side of `chain` costs lies in `about`; no smaller grant does, and none is overdrawn by
/// more than a block and its piece: the stop, polled with each charge, is never further off.
fn paid(b: &Brep, chain: &[EdgeId], toward: Vec3, about: std::ops::Range<u64>) {
    let ask = |budget: &mut Budget| {
        section_frames_across(b, chain, toward, 5, 0.1, budget, &Stop::new()).map(|_| ())
    };
    let mut spent = Budget::unlimited();
    ask(&mut spent).unwrap();
    let all = spent.used();
    assert!(about.contains(&all), "{all}");
    ask(&mut Budget::new(all)).unwrap();
    for limit in (0..all).step_by(7).chain([all - 1]) {
        let mut short = Budget::new(limit);
        assert!(matches!(
            ask(&mut short),
            Err(SheetBlendError::Surface(
                scx_surface::SurfaceError::Exhausted(_)
            ))
        ));
        assert!(short.used() - limit <= BLOCK as u64, "{limit}");
    }
}

/// So is each patch of a blend's own net, which its normals are read from: here a chamfer of 200
/// spans that is the plane `z = 0` with the parameters `x, y`, cut along its diagonal.
#[test]
fn the_patches_of_a_blend_under_an_edge_are_charged_with_its_side() {
    use scx_surface::blend::{Blend, NetFit, Section, Side, Size, Support};
    use scx_surface::{BlendSurface, Definition, Plane, Procedural};
    let along = v(1.0, 0.0, 0.0);
    let support = |y: f64, z: Vec3| {
        let f = Frame::new(Point3::new(0.0, y, 0.0), z, along).unwrap();
        let rail = Line2::new(
            Point2::new(0.0, 0.0),
            scx_num::vector2d::Vec2::new(1.0, 0.0),
        );
        Support::new(
            Arc::new(Surface::Plane(Plane::new(f))),
            Side::Front,
            Curve2::Line(rail.unwrap()),
        )
    };
    let blend = Blend::new(
        [
            support(0.0, v(0.0, 1.0, -1.0)),
            support(1.0, v(0.0, -1.0, -1.0)),
        ],
        Curve::Line(Line::new(Point3::new(0.0, 0.5, -0.5), along).unwrap()),
        Size::ChordWidth(scx_num::units::Length::from_mm(1.0)),
        Section::Chord,
    )
    .unwrap();
    let stations: Vec<f64> = (1..200).map(f64::from).collect();
    let net = blend
        .to_nurbs_sampled(
            Extent1d::new(0.0, 200.0).unwrap(),
            &[],
            &stations,
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let s = Surface::Procedural(Arc::new(
        Procedural::new(Definition::Blend(BlendSurface::from(net))).unwrap(),
    ));
    let at = s.point(Point2::new(50.0, 0.25));
    assert!(at.distance(Point3::new(50.0, 0.25, 0.0)) < 1e-9, "{at:?}");
    let corners = [[0.0, 0.0], [200.0, 0.0], [200.0, 1.0]].map(Point2::from_array);
    let sides = (0..3).map(|i| Segment::line(corners[i], corners[(i + 1) % 3]));
    let b = curved(&s, sides.collect());
    let e = edge(&b, &s, [100.0, 0.5]);
    paid(&b, &[e], v(0.0, 1.0, 0.0), 200..300);
}

/// The cone of the normals under `geom` from a grant of `limit`, and what was charged.
fn cone_paid(
    s: &Surface,
    geom: &UseGeom,
    ends: [f64; 2],
    limit: u64,
) -> (Result<Option<f64>, SheetBlendError>, u64) {
    let (mut budget, stop) = (Budget::new(limit), Stop::new());
    let mut work = Work {
        budget: &mut budget,
        stop: &stop,
    };
    let got = half_angle(s, geom, ends, &mut work);
    (got, budget.used())
}

/// A wall swept along a path of many legs is charged for the legs under a piece and the spans of
/// its profile, however few patches its net has; a short piece meets few of them.
#[test]
fn the_legs_of_a_path_under_an_edge_are_charged() {
    use scx_surface::frames::{Path, Piece};
    use scx_surface::{PathMotion, Procedural, Sweep};
    let res = scx_num::units::Resolution::new(scx_num::units::Length::from_mm(1e-3)).unwrap();
    let at = |i: u32| Point3::new(0.0, 0.0, f64::from(i));
    let legs: Vec<Piece> = (0..300)
        .map(|i| Piece::Line {
            from: at(i),
            to: at(i + 1),
        })
        .collect();
    let path = Path::new(&legs, res).unwrap();
    let motion = PathMotion::new(path, 0.0, 1.0, res).unwrap();
    // a straight profile of ten spans
    let mut knots: Vec<f64> = (0..=10).map(f64::from).collect();
    knots.insert(0, 0.0);
    knots.push(10.0);
    let points = (0..=10).map(|i| [f64::from(i), 0.0, 0.0]).collect();
    let profile = NurbsCurve::<3>::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    let over = Extent1d::new(0.0, 10.0).unwrap();
    let swept = Sweep::new(&Curve::Nurbs(Arc::new(profile)), over, motion).unwrap();
    let s = Surface::from(Procedural::new(swept).unwrap());
    let ruling = |v0: f64, slope: f64| UseGeom::Pcurve {
        curve: Curve2::Line(
            Line2::new(
                Point2::new(0.0, v0),
                scx_num::vector2d::Vec2::new(1.0, slope),
            )
            .unwrap(),
        ),
        interval: Extent1d::new(0.0, 300.0).unwrap(),
    };
    // a unit pays for the first piece: the legs, and the profile's spans past it
    for (geom, ends, paid) in [
        (ruling(5.5, 0.0), [150.25, 150.75], 1..3),
        (ruling(5.5, 0.0), [150.5, 190.5], 41..43),
        (ruling(0.5, 0.2), [0.5, 40.5], 49..51),
    ] {
        let (got, used) = cone_paid(&s, &geom, ends, u64::MAX);
        assert!(got.unwrap().is_some_and(|h| h < 1e-6), "{ends:?}");
        assert!(paid.contains(&used), "{ends:?}: {used}");
        assert!(cone_paid(&s, &geom, ends, used - 1).0.is_err());
    }
    // more than is read at once: not asked for, and not paid
    let (got, used) = cone_paid(&s, &ruling(5.5, 0.0), [0.0, 300.0], u64::MAX);
    assert_eq!((got.unwrap(), used), (None, 0));
}

/// A pcurve that is a curve in space seen through its surface's chart is charged for the spans of
/// that curve; over more than a block of them none is read.
#[test]
fn the_spans_of_a_curve_on_a_chart_are_charged() {
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    for spans in [1, 40, BLOCK, BLOCK + 1] {
        let at = |i: usize| i as f64;
        let mut knots: Vec<f64> = (0..=spans).map(at).collect();
        knots.insert(0, 0.0);
        knots.push(at(spans));
        let line = NurbsCurve::<3>::new(
            KnotVector::new(1, knots).unwrap(),
            (0..=spans).map(|i| [at(i), 2.0, 0.0]).collect(),
            None,
        );
        let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
        let ends = [0.0, at(spans)];
        let on = OnChart::new(
            Curve::Nurbs(Arc::new(line.unwrap())),
            chart,
            Extent1d::new(ends[0], ends[1]).unwrap(),
            ends.map(|x| Point2::new(x, 2.0)),
        );
        let geom = UseGeom::Pcurve {
            curve: Curve2::OnChart(Arc::new(on.unwrap())),
            interval: Extent1d::new(ends[0], ends[1]).unwrap(),
        };
        let ask = |limit| cone_paid(&plane, &geom, ends, limit);
        let (got, used) = ask(u64::MAX);
        let read = spans <= BLOCK;
        assert_eq!(got.unwrap().is_some(), read, "{spans}");
        assert_eq!(used, if read { spans as u64 - 1 } else { 0 }, "{spans}");
        if used > 0 {
            assert!(ask(used - 1).0.is_err(), "{spans}");
        }
    }
}

/// An edge's use is found by a look through its face, which is charged use by use, once for all
/// the edges of a chain.
#[test]
fn the_uses_of_a_face_are_looked_through_once_and_charged() {
    let n = 400_u32;
    let at = |i: u32| {
        let a = f64::from(i % n) * std::f64::consts::TAU / f64::from(n);
        Point2::new(
            100.0 * scx_num::fmath::cos(a),
            100.0 * scx_num::fmath::sin(a),
        )
    };
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1)));
    let b = curved(&plane, sides.collect());
    let rim: Vec<EdgeId> = (b.faces().next().unwrap().uses())
        .map(|u| u.record().edge)
        .collect();
    let toward = v(1.0, 0.0, 0.0);
    let n = u64::from(n);
    // the last edge of the loop alone, with its five stations
    paid(&b, &rim[rim.len() - 1..], toward, n..n + 20);
    // the whole rim: the face once, then a few units an edge
    paid(&b, &rim, toward, 6 * n..7 * n);
}

/// An edge that leaves the knot for the flat side with a very short first derivative keeps that
/// way, though its second derivative is long and points past the knot; run either way.
#[test]
fn a_short_first_derivative_at_the_knot_keeps_its_way() {
    let at = |x, y| Point2::new(x, y);
    for times in 1..=3 {
        let s = sheet_over([10.0; 2], times, 0.0, false);
        for d in [1e-12, 3e-10, 1e-9, 1e-6] {
            let near = at(10.0 * (1.0 - d), 5.0 * d);
            let (first, past, last) = (at(10.0, 0.0), at(10.0, 4.0), at(10.0, 8.0));
            let b = curved(
                &s,
                vec![
                    Segment::line(at(0.0, 0.0), first),
                    Segment::cubic(first, near, past, last),
                    Segment::line(last, at(0.0, 8.0)),
                    Segment::line(at(0.0, 8.0), at(0.0, 0.0)),
                ],
            );
            let e = edge(&b, &s, [10.0, 2.5]);
            let f = section_frames_outward(&b, &[e], v(1.0, 0.0, 0.0), 5).unwrap();
            is_flat(&f, "a short first derivative");
            // the same face below the line y = 8, its edge running to the knot's end
            let turn = |q: Point2| at(q.x, 8.0 - q.y);
            let b = curved(
                &s,
                vec![
                    Segment::line(at(0.0, 0.0), turn(last)),
                    Segment::cubic(turn(last), turn(past), turn(near), turn(first)),
                    Segment::line(turn(first), at(0.0, 8.0)),
                    Segment::line(at(0.0, 8.0), at(0.0, 0.0)),
                ],
            );
            let e = edge(&b, &s, [10.0, 5.5]);
            let f = section_frames_outward(&b, &[e], v(1.0, 0.0, 0.0), 5).unwrap();
            is_flat(&f, "a short last derivative");
        }
    }
}
