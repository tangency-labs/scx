// Written for solidcorex. Apache-2.0.
//! [`scx_planar::boolean`] on the pin's planar-region cases (research 81, TP-make-a): round-off
//! at shared joints, a ledge under the resolution, a taper a hair off a corner, many small
//! cut-outs, edges a hair from parallel, a tool smaller than a display chord's sagitta, arcs
//! tangent to the edges they end on, a bent edge crossing its neighbour by their corner,
//! circles drawn as two arcs, and operand order. Every expected value is a closed form (the
//! shoelace formula, a circle's area, an exact polygon clip), never a recorded output.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_4, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionOp, Segment, boolean};

const RES: f64 = 1e-7;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(RES)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn dist(a: Point2, b: Point2) -> f64 {
    a.distance(b)
}

/// The closed polygon through `pts`, as line segments.
fn poly(pts: &[Point2]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, res()).unwrap()
}

fn rect(a: Point2, b: Point2) -> Region {
    region(poly(&[a, p(b.x, a.y), b, p(a.x, b.y)]), vec![])
}

fn on_circle(c: Point2, r: f64, deg: f64) -> Point2 {
    let a = deg.to_radians();
    p(c.x + r * fmath::cos(a), c.y + r * fmath::sin(a))
}

/// The circle about `c` of radius `r` as two counter-clockwise arcs meeting at `a` and `b`
/// degrees.
fn circle_as_two_arcs(c: Point2, r: f64, a: f64, b: f64) -> Vec<Segment> {
    let (pa, pb) = (on_circle(c, r, a), on_circle(c, r, b));
    vec![
        Segment::arc(c, pa, pb, Sense::Forward),
        Segment::arc(c, pb, pa, Sense::Forward),
    ]
}

fn run(a: &[&Region], b: &[&Region], op: RegionOp) -> Vec<Region> {
    boolean(a, b, op, res(), &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{op:?}: {e}"))
        .into_iter()
        .map(|piece| piece.region)
        .collect()
}

/// [`run`], naming the case in the panic.
fn run_case(a: &[&Region], b: &[&Region], op: RegionOp, case: &str) -> Vec<Region> {
    boolean(a, b, op, res(), &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{case} {op:?}: {e}"))
        .into_iter()
        .map(|piece| piece.region)
        .collect()
}

fn refs(v: &[Region]) -> Vec<&Region> {
    v.iter().collect()
}

/// The turn of an arc from its start to its end, in `(0, 2π]`.
fn sweep(centre: Point2, start: Point2, end: Point2, sense: Sense) -> f64 {
    let a0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
    let a1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
    let ccw = (a1 - a0).rem_euclid(TAU);
    let turn = match sense {
        Sense::Forward => ccw,
        Sense::Reversed => (TAU - ccw).rem_euclid(TAU),
    };
    if turn == 0.0 { TAU } else { turn }
}

fn length(s: &Segment) -> f64 {
    match *s {
        Segment::Line { start, end } => dist(start, end),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => dist(centre, start) * sweep(centre, start, end, sense),
        Segment::Circle { radius, .. } => TAU * radius,
        _ => panic!("{s:?}"),
    }
}

fn is_arc(s: &Segment) -> bool {
    matches!(s, Segment::Arc { .. } | Segment::Circle { .. })
}

/// Each segment ends where the next starts, within `tol`.
fn closed(l: &[Segment], tol: f64) -> bool {
    (0..l.len()).all(|i| dist(l[i].end(), l[(i + 1) % l.len()].start()) <= tol)
}

fn shortest(l: &[Segment]) -> f64 {
    l.iter().map(length).fold(f64::MAX, f64::min)
}

/// A polygon's signed area by the shoelace formula, positive counter-clockwise.
fn polygon_area(q: &[Point2]) -> f64 {
    let n = q.len();
    (0..n)
        .map(|i| q[i].x * q[(i + 1) % n].y - q[(i + 1) % n].x * q[i].y)
        .sum::<f64>()
        / 2.0
}

/// Two regions bounded by the same segments, whatever the loop's first segment or the order
/// of the holes: every segment of one has a segment of the other of the same kind with the
/// same ends (and centre) within `tol`.
fn same_region(a: &Region, b: &Region, tol: f64) -> bool {
    let near = |x: Point2, y: Point2| dist(x, y) <= tol;
    let seg = |s: &Segment, t: &Segment| match (*s, *t) {
        (Segment::Line { start, end }, Segment::Line { start: s2, end: e2 }) => {
            near(start, s2) && near(end, e2)
        }
        (
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            },
            Segment::Arc {
                centre: c2,
                start: s2,
                end: e2,
                sense: n2,
            },
        ) => near(centre, c2) && near(start, s2) && near(end, e2) && sense == n2,
        (
            Segment::Circle {
                centre,
                radius,
                sense,
                ..
            },
            Segment::Circle {
                centre: c2,
                radius: r2,
                sense: n2,
                ..
            },
        ) => near(centre, c2) && (radius - r2).abs() <= tol && sense == n2,
        _ => false,
    };
    let lp = |l: &[Segment], m: &[Segment]| {
        l.len() == m.len() && l.iter().all(|s| m.iter().any(|t| seg(s, t)))
    };
    lp(a.outer().segments(), b.outer().segments())
        && a.holes().len() == b.holes().len()
        && a.holes()
            .iter()
            .all(|h| b.holes().iter().any(|g| lp(h.segments(), g.segments())))
}

/// The same regions in any order.
fn same_regions(a: &[Region], b: &[Region], tol: f64) -> bool {
    a.len() == b.len() && a.iter().all(|r| b.iter().any(|q| same_region(r, q, tol)))
}

/// A union of two regions whose line and arc share joints only to rounding (4e-14 apart)
/// stays one closed region, of the operands' summed area: they touch along a line only.
#[test]
fn shared_arc_line_endpoint_roundoff_does_not_open_a_union() {
    let a = rect(p(-2.0, 0.0), p(2.0, 2.0));
    for eps in [-4e-14, 4e-14] {
        let outer = vec![
            Segment::line(p(1.15, eps), p(-1.15, -eps)),
            Segment::arc(
                p(-1.35, eps),
                p(-1.15, eps),
                p(-1.35, eps - 0.2),
                Sense::Reversed,
            ),
            Segment::line(p(-1.35, -0.2), p(-2.4, -0.2)),
            Segment::line(p(-2.4, -0.2), p(-2.4, -1.0)),
            Segment::line(p(-2.4, -1.0), p(2.4, -1.0)),
            Segment::line(p(2.4, -1.0), p(2.4, -0.2)),
            Segment::line(p(2.4, -0.2), p(1.35, -0.2)),
            Segment::arc(
                p(1.35, -eps),
                p(1.35, -0.2 - eps),
                p(1.15, -eps),
                Sense::Reversed,
            ),
        ];
        let b = region(outer, vec![]);
        // b: the 4.8 x 0.8 bar, the 2.3 x 0.2 strip above it, and at each end of the strip a
        // 0.2 square less the quarter disc the arc cuts from it
        let want_b = 4.8 * 0.8 + 2.3 * 0.2 + 2.0 * (0.04 - PI * 0.04 / 4.0);
        assert!((b.area() - want_b).abs() < 1e-9, "{eps}: {}", b.area());
        let out = run_case(&[&a], &[&b], RegionOp::Union, &format!("{eps}"));
        assert_eq!(out.len(), 1, "{eps}: {out:?}");
        assert!(closed(out[0].outer().segments(), RES), "{eps}");
        assert!(out[0].holes().is_empty(), "{eps}");
        assert!((out[0].area() - 8.0 - want_b).abs() < 1e-9, "{eps}");
    }
}

/// A plate with a 1e-4 ledge, 3 above a strip: their union is the two of them apart, and the
/// plate keeps its six edges and area. The ledge is a thousand resolutions tall, so it is an
/// edge, not a sliver.
#[test]
fn a_ledge_reads_back_as_part_of_its_region() {
    let pts = [
        p(100.0, 3.0),
        p(100.0, 3.0001),
        p(97.0, 3.0001),
        p(97.0, 60.0),
        p(0.0, 60.0),
        p(0.0, 3.0),
    ];
    let ledged = region(poly(&pts), vec![]);
    let below = rect(p(0.0, -12.0), p(100.0, 0.0));
    let want = polygon_area(&pts);
    for (a, b) in [(&ledged, &below), (&below, &ledged)] {
        let out = run(&[a], &[b], RegionOp::Union);
        assert_eq!(out.len(), 2, "{out:?}");
        let top = out.iter().find(|r| r.area() > 1500.0).unwrap();
        assert_eq!(top.outer().segments().len(), 6, "{top:?}");
        assert!(closed(top.outer().segments(), RES));
        assert!((top.area() - want).abs() < 1e-9, "{}", top.area());
        assert!(shortest(top.outer().segments()) > 1e-4 - 1e-9);
    }
}

/// The flange of the pin's cut test (its corner V = (left, top)).
fn flange_outline() -> ([Point2; 4], Point2) {
    let x0 = 4.0 - 0.398_229_715_025_710_36;
    let (left, right, top) = (x0 - 30.0, x0 - 4.0, 98.0 - 2f64.sqrt());
    (
        [p(right, top), p(left, top), p(left, 0.0), p(right, 0.0)],
        p(left, top),
    )
}

/// The cut whose taper runs from a foot on the flange's bottom edge to a head: on the
/// flange's side line `d` above the corner when `along`, else 1 above the top with the taper
/// passing the corner `d` to its left. Counter-clockwise, foot first, head second.
fn flange_cut(d: f64, along: bool) -> [Point2; 5] {
    let x0 = 4.0 - 0.398_229_715_025_710_36;
    let c = 98.0 - 2f64.sqrt();
    let at = |y: f64, z: f64| p(x0 - z, y);
    let (y, z) = if along {
        (c + d, 30.0)
    } else {
        (c + 1.0, 10.0 + (c + 1.0) * (20.0 + d) / c)
    };
    [
        at(0.0, 10.0),
        at(y, z),
        at(y, 35.0),
        at(-5.0, 35.0),
        at(-5.0, 10.0),
    ]
}

/// The part of polygon `q` left of the directed line through `a` and `b` (one
/// Sutherland-Hodgman clip edge), points within 1e-12 of the last dropped.
fn clip_left(q: &[Point2], a: Point2, b: Point2) -> Vec<Point2> {
    let side = |r: Point2| (b.x - a.x) * (r.y - a.y) - (b.y - a.y) * (r.x - a.x);
    let mut out: Vec<Point2> = Vec::new();
    let mut push = |r: Point2| {
        if out.last().is_none_or(|&l| dist(l, r) > 1e-12) {
            out.push(r);
        }
    };
    for i in 0..q.len() {
        let (r, s) = (q[i], q[(i + 1) % q.len()]);
        let (sr, ss) = (side(r), side(s));
        if sr >= 0.0 {
            push(r);
        }
        if (sr >= 0.0) != (ss >= 0.0) {
            let t = sr / (sr - ss);
            push(p(r.x + t * (s.x - r.x), r.y + t * (s.y - r.y)));
        }
    }
    if out.len() > 1 && dist(out[0], *out.last().unwrap()) <= 1e-12 {
        out.pop();
    }
    out
}

/// Where the line through `a` and `b` meets the line through `q` with direction `u`.
fn meet(a: Point2, b: Point2, q: Point2, u: [f64; 2]) -> Point2 {
    let w = [b.x - a.x, b.y - a.y];
    let t = ((q.x - a.x) * u[1] - (q.y - a.y) * u[0]) / (w[0] * u[1] - w[1] * u[0]);
    p(a.x + t * w[0], a.y + t * w[1])
}

/// The exact intersection, flange minus cut, and union, as polygons. Both are convex and
/// the taper is the cut's only edge inside the flange.
fn flange_cut_exact(flange: &[Point2; 4], cut: &[Point2; 5]) -> [Vec<Point2>; 3] {
    let (foot, head) = (cut[0], cut[1]);
    let mut inter = cut.to_vec();
    for i in 0..4 {
        inter = clip_left(&inter, flange[i], flange[(i + 1) % 4]);
    }
    let mut rest = clip_left(flange, head, foot);
    let at_foot = rest.iter().position(|&q| dist(q, foot) <= 1e-12).unwrap();
    rest.rotate_left(at_foot);
    let mut union = rest.clone();
    if dist(*union.last().unwrap(), head) > 1e-12 {
        union.push(head);
    }
    union.extend_from_slice(&cut[2..]);
    [inter, rest, union]
}

/// How far a result's area may stand from the exact polygon's when the taper passes within
/// `tx` of the corner V: the exact vertices near V that `tx` cannot tell apart may merge
/// into one anywhere among them, so each exact vertex within their diameter δ of V moves
/// at most δ, changing the area by at most `δ |p_(i+1) - p_(i-1)| / 2`.
fn sliver_bound(exact: &[Point2], corner: Point2, foot: Point2, head: Point2, tx: f64) -> f64 {
    let w = [head.x - foot.x, head.y - foot.y];
    let len = fmath::hypot(w[0], w[1]);
    let off = ((corner.x - foot.x) * w[1] - (corner.y - foot.y) * w[0]).abs() / len;
    if off > tx {
        return 0.0;
    }
    let mut near = vec![corner];
    for (u, q) in [
        ([0.0, 1.0], meet(foot, head, corner, [0.0, 1.0])),
        ([1.0, 0.0], meet(foot, head, corner, [1.0, 0.0])),
        ([0.0, 0.0], head),
    ] {
        let sine = if u == [0.0, 0.0] {
            1.0
        } else {
            (w[0] * u[1] - w[1] * u[0]).abs() / len
        };
        if dist(q, corner) <= tx / sine {
            near.push(q);
        }
    }
    let delta = near
        .iter()
        .flat_map(|&a| near.iter().map(move |&b| dist(a, b)))
        .fold(0.0, f64::max);
    let n = exact.len();
    (0..n)
        .filter(|&i| dist(exact[i], corner) <= delta)
        .map(|i| delta * dist(exact[(i + 1) % n], exact[(i + n - 1) % n]) / 2.0)
        .sum()
}

/// The flange and a cut whose taper's head moves `d` along the flange's side or past its
/// corner (11 offsets, both ways, the three operations). Each answer is one region of line
/// segments, and its area is the exact polygon clip's. When the taper passes the corner
/// within the section tolerance, the answer may differ only by the sliver that tolerance
/// cannot resolve.
#[test]
fn a_taper_near_a_flange_corner_cuts_to_the_exact_area_or_within_its_sliver() {
    let tx = res().xsect().mm();
    let (flange_pts, corner) = flange_outline();
    let flange = region(poly(&flange_pts), vec![]);
    let mut failures = Vec::new();
    for d in [
        0.0, 1e-5, -1e-5, 3e-5, -3e-5, 1e-4, -1e-4, 1.2e-4, -1.2e-4, 1e-3, -1e-3, 1e-7, -1e-7,
    ] {
        for along in [true, false] {
            let cut_pts = flange_cut(d, along);
            let cut = region(poly(&cut_pts), vec![]);
            let exact = flange_cut_exact(&flange_pts, &cut_pts);
            for (op, exact) in [RegionOp::Intersect, RegionOp::Subtract, RegionOp::Union]
                .into_iter()
                .zip(exact)
            {
                let want = polygon_area(&exact);
                let bound = sliver_bound(&exact, corner, cut_pts[0], cut_pts[1], tx) + 1e-9;
                let out = match boolean(
                    &[&flange],
                    &[&cut],
                    op,
                    res(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                ) {
                    Ok(out) => out,
                    Err(e) => {
                        failures.push(format!("d {d:e} along {along} {op:?}: {e}"));
                        continue;
                    }
                };
                let ok = out.len() == 1
                    && out[0].region.holes().is_empty()
                    && out[0]
                        .region
                        .outer()
                        .segments()
                        .iter()
                        .all(|s| matches!(s, Segment::Line { .. }))
                    && (out[0].region.area() - want).abs() <= bound;
                if !ok {
                    failures.push(format!(
                        "d {d:e} along {along} {op:?}: {} regions, area {:?}, exact {want}, bound {bound:e}",
                        out.len(),
                        out.iter().map(|r| r.region.area()).collect::<Vec<_>>()
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The taper passing 9.8e-6 off the corner, two orders of magnitude past the resolution:
/// the intersection is the one triangle under the taper, its apex where the taper crosses
/// the flange's side (4.8e-5 below the corner), with that triangle's area.
#[test]
fn a_taper_passing_a_hair_off_a_corner_intersects_to_one_triangle() {
    let ([_, _, left_bottom, _], corner) = flange_outline();
    let flange = region(poly(&flange_outline().0), vec![]);
    let cut_pts = flange_cut(1e-5, false);
    let (foot, head) = (cut_pts[0], cut_pts[1]);
    let cut = region(poly(&cut_pts), vec![]);
    let apex = meet(foot, head, corner, [0.0, 1.0]);
    assert!(apex.y < corner.y && corner.y - apex.y < 5e-5, "{apex:?}");
    let out = run(&[&flange], &[&cut], RegionOp::Intersect);
    assert_eq!(out.len(), 1, "{out:?}");
    let tri = out[0].outer().segments();
    assert!(out[0].holes().is_empty() && tri.len() == 3, "{out:?}");
    for want in [foot, left_bottom, apex] {
        assert!(
            tri.iter().any(|s| dist(s.start(), want) <= 1e-9),
            "{want:?} {tri:?}"
        );
    }
    let half_base = (foot.x - corner.x) / 2.0;
    assert!(
        (out[0].area() - half_base * apex.y).abs() < 1e-9,
        "{}",
        out[0].area()
    );
}

/// A 2000 x 20 plate less 400 round holes 5 apart: one region with 400 holes, of area
/// 40000 - 400 π 1.8².
#[test]
fn many_small_cut_outs_far_apart_cut_out() {
    let plate = rect(p(0.0, 0.0), p(2000.0, 20.0));
    let holes: Vec<Region> = (0..400)
        .map(|i| {
            region(
                vec![Segment::circle(
                    p(2.5 + 5.0 * f64::from(i), 10.0),
                    1.8,
                    Sense::Forward,
                )],
                vec![],
            )
        })
        .collect();
    let refs: Vec<&Region> = holes.iter().collect();
    let out = run(&[&plate], &refs, RegionOp::Subtract);
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].holes().len(), 400);
    let want = 40_000.0 - 400.0 * PI * 1.8 * 1.8;
    assert!((out[0].area() - want).abs() < 1e-6, "{}", out[0].area());
}

/// A square whose left side has a 1e-13 gap at (0, 5), level with the top of a neighbour
/// outside it: the region closes the gap at the resolution, and the union is the square and
/// the neighbour, area 100 + 12.
#[test]
fn a_gap_under_the_resolution_closes_and_a_neighbour_joins() {
    let gap = 1e-13;
    let square = region(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
            Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 5.0 + gap)),
            Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let side = rect(p(-4.0, 2.0), p(0.0, 5.0));
    let out = run(&[&square], &[&side], RegionOp::Union);
    assert_eq!(out.len(), 1, "{out:?}");
    assert!((out[0].area() - 112.0).abs() < 1e-9, "{}", out[0].area());
}

/// A quad whose top edge lies along the square's bottom edge within 1e-8 (a slope of 1e-9),
/// meeting it near a corner or in the middle: the square less the quad below is the square
/// (four edges of 10), and the square with the quad inside it is an L of six edges.
#[test]
fn overlapping_lines_a_hair_from_parallel_do_not_cross() {
    let square = rect(p(0.0, 0.0), p(10.0, 10.0));
    let quad = |meet: f64, far: f64| {
        let on = |x: f64| p(x, (meet - x) * 1e-9);
        let mut corners = [on(4.0), on(14.0), p(14.0, far), p(4.0, far)];
        if far < 0.0 {
            corners.reverse();
        }
        region(poly(&corners), vec![])
    };
    let lengths = |r: &Region| {
        let mut all: Vec<f64> = r.outer().segments().iter().map(length).collect();
        all.sort_by(f64::total_cmp);
        all
    };
    let same = |got: &[f64], want: &[f64]| {
        got.len() == want.len() && got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-6)
    };
    for meet in [10.0 - 5e-8, 7.0] {
        let cut = run_case(
            &[&square],
            &[&quad(meet, -5.0)],
            RegionOp::Subtract,
            &format!("{meet}"),
        );
        assert_eq!(cut.len(), 1, "{meet}");
        assert!(
            same(&lengths(&cut[0]), &[10.0; 4]),
            "{meet}: {:?}",
            lengths(&cut[0])
        );
        assert!((cut[0].area() - 100.0).abs() < 1e-6, "{meet}");
        let union = run_case(
            &[&square],
            &[&quad(meet, 5.0)],
            RegionOp::Union,
            &format!("{meet}"),
        );
        assert_eq!(union.len(), 1, "{meet}");
        assert!(
            same(&lengths(&union[0]), &[4.0, 5.0, 5.0, 10.0, 10.0, 14.0]),
            "{meet}: {:?}",
            lengths(&union[0])
        );
        assert!((union[0].area() - 120.0).abs() < 1e-6, "{meet}");
    }
}

/// A 5e-5 square lying between a circle of radius 10 and the chord of 1e-3 sagitta a display
/// would draw: the Boolean reads the circle exactly, so the square is cut as a hole of area
/// 2.5e-9 and kept as the intersection.
#[test]
fn a_tool_inside_a_display_chords_sagitta_is_not_lost() {
    let disc = region(
        vec![Segment::circle(p(0.0, 0.0), 10.0, Sense::Forward)],
        vec![],
    );
    let half_angle = (2.0 * 10.0 * 1e-3_f64).sqrt() / 10.0;
    let at = p(
        fmath::cos(half_angle) * 9.9998,
        fmath::sin(half_angle) * 9.9998,
    );
    let h = 0.000_025;
    let square = rect(p(at.x - h, at.y - h), p(at.x + h, at.y + h));
    assert!(9.9998 + h * 2f64.sqrt() < 10.0);
    assert!(
        9.9998 - h * 2f64.sqrt() > 10.0 * fmath::cos(half_angle),
        "outside the chord"
    );
    let want = (2.0 * h) * (2.0 * h);
    let cut = run(&[&disc], &[&square], RegionOp::Subtract);
    assert_eq!(cut.len(), 1);
    assert_eq!(cut[0].holes().len(), 1);
    assert!((cut[0].holes()[0].signed_area().abs() - want).abs() < 1e-13);
    assert!((cut[0].area() - (100.0 * PI - want)).abs() < 1e-9);
    let kept = run(&[&disc], &[&square], RegionOp::Intersect);
    assert_eq!(kept.len(), 1);
    assert!((kept[0].area() - want).abs() < 1e-13, "{}", kept[0].area());
}

/// A 200 x 37 plate turned by `theta`, and the fillet region at one corner: an arc of radius
/// `r` tangent to both edges, closed by two lines meeting `reach` out past the corner.
fn plate_and_corner_fillet(theta: f64, r: f64, reach: f64) -> (Region, Region) {
    let (sn, cs) = fmath::sin_cos(theta);
    let rot = |x: f64, y: f64| p(x * cs - y * sn, x * sn + y * cs);
    let (w, lo, hi) = (200.0, -40.25, -3.25);
    let plate = region(
        poly(&[rot(0.0, hi), rot(0.0, lo), rot(w, lo), rot(w, hi)]),
        vec![],
    );
    // the arc from the right edge's tangent point clockwise to the bottom edge's
    let (from, to) = (rot(w, lo + r), rot(w - r, lo));
    let out = rot(w + reach, lo - reach);
    let fillet = region(
        vec![
            Segment::arc(rot(w - r, lo + r), from, to, Sense::Reversed),
            Segment::line(to, out),
            Segment::line(out, from),
        ],
        vec![],
    );
    (plate, fillet)
}

/// A fillet arc meets the edges it is tangent to at one point each: the cut leaves five
/// edges (one arc) with none short, and the area is the plate less the corner's
/// `r² (1 - π/4)`. The fillet is taken off by Subtract and kept by Intersect.
fn arc_tangent_case(k: u32, r: f64) {
    let theta = f64::from(k).to_radians();
    let (plate, fillet) = plate_and_corner_fillet(theta, r, 0.4);
    let corner = r * r * (1.0 - FRAC_PI_4);
    let case = format!("{k} r {r}");
    let out = run_case(&[&plate], &[&fillet], RegionOp::Subtract, &case);
    assert_eq!(out.len(), 1, "{case}");
    let lp = out[0].outer().segments();
    let arcs = lp.iter().filter(|s| is_arc(s)).count();
    assert!(
        out[0].holes().is_empty() && lp.len() == 5 && arcs == 1 && shortest(lp) > 0.5,
        "{case}: {} edges, shortest {:e}",
        lp.len(),
        shortest(lp)
    );
    assert!(
        (out[0].area() - (200.0 * 37.0 - corner)).abs() < 1e-9,
        "{case}"
    );
    let taken = run_case(&[&plate], &[&fillet], RegionOp::Intersect, &case);
    assert!(
        taken.len() == 1 && taken[0].outer().segments().len() == 3,
        "{case}: {taken:?}"
    );
    assert!((taken[0].area() - corner).abs() < 1e-9, "{case}");
}

/// [`arc_tangent_case`] with the plate square to the axes, where the tangent points are
/// exact.
#[test]
fn an_arc_tangent_to_the_edges_it_ends_on_leaves_no_hairline_edges() {
    for k in [0, 90, 180, 270, 360] {
        for r in [2.0, 0.5, 25.0] {
            arc_tangent_case(k, r);
        }
    }
}

/// [`arc_tangent_case`] with the plate turned every 5 degrees, as the pin swept it. The
/// arc's ends lie a rounding off the turned edges it is tangent to, so it crosses each about
/// `2e-7` before its end: every case is decided, with no hairline edge.
#[test]
fn an_arc_tangent_to_turned_edges_it_ends_on_leaves_no_hairline_edges() {
    for k in (0..=360).step_by(5) {
        for r in [2.0, 0.5, 25.0] {
            arc_tangent_case(k, r);
        }
    }
}

/// A plate whose bottom edge bends up by `slope` over its last 5, and a strip below its
/// straight 50 whose top corners are rounded to the nanometre and moved by `off`; both
/// turned by `theta`.
fn plate_and_strip_by_a_bent_edge(theta: f64, slope: f64, off: [f64; 2]) -> (Region, Region) {
    let (sn, cs) = fmath::sin_cos(theta);
    let rot = |x: f64, y: f64| p(x * cs - y * sn, x * sn + y * cs);
    let nm = |q: Point2| {
        p(
            (q.x * 1e9).round() / 1e9 + off[0],
            (q.y * 1e9).round() / 1e9 + off[1],
        )
    };
    let plate = [
        rot(95.0, 50.0 + 5.0 * slope),
        rot(100.0, 50.0),
        rot(150.0, 50.0),
        rot(150.0, 80.0),
        rot(95.0, 80.0),
    ];
    let strip = [
        nm(rot(100.0, 50.0)),
        rot(100.0, 47.0),
        rot(150.0, 47.0),
        nm(rot(150.0, 50.0)),
    ];
    (region(poly(&plate), vec![]), region(poly(&strip), vec![]))
}

/// The bent piece of the plate's edge passes the strip's corner within rounding: the union
/// is the plate and the strip whole, six edges, no sliver, in both operand orders.
#[test]
fn a_bent_edge_crossing_its_neighbour_by_their_corner_leaves_no_sliver() {
    let whole = |(plate, strip): (Region, Region), what: &str| {
        let want = plate.area() + strip.area();
        for (a, b) in [(&plate, &strip), (&strip, &plate)] {
            let out = run(&[a], &[b], RegionOp::Union);
            assert_eq!(out.len(), 1, "{what}: {out:?}");
            let lp = out[0].outer().segments();
            assert!(
                out[0].holes().is_empty() && lp.len() == 6 && shortest(lp) > 2.9,
                "{what}: {} edges, shortest {:e}",
                lp.len(),
                shortest(lp)
            );
            assert!((out[0].area() - want).abs() < 1e-6, "{what}");
        }
    };
    for k in (0..360).step_by(9) {
        for slope in [0.01, 0.001] {
            whole(
                plate_and_strip_by_a_bent_edge(f64::from(k).to_radians(), slope, [0.0, 0.0]),
                &format!("{k} slope {slope}"),
            );
        }
    }
    for k in 0..16 {
        for d in [1e-9, 4e-9] {
            let a = f64::from(k) * TAU / 16.0;
            let off = [fmath::cos(a) * d, fmath::sin(a) * d];
            whole(
                plate_and_strip_by_a_bent_edge(0.0, 0.01, off),
                &format!("off {off:?}"),
            );
        }
    }
}

/// A circle cut from a plate as two arcs comes back as the circle, wherever the arcs meet:
/// the two pieces of one curve are joined (the pin kept both meeting points as vertices;
/// scx joins pieces of one curve, 81 §10), the hole clockwise, area 6000 - 25π.
#[test]
fn a_hole_drawn_as_two_arcs_comes_back_as_its_circle() {
    let plate = rect(p(0.0, 0.0), p(100.0, 60.0));
    let c = p(40.0, 30.0);
    for (a, b) in [
        (30.0, 120.0),
        (-100.0, 10.0),
        (170.0, 260.0),
        (38.287, 218.287),
    ] {
        let hole = Region::new(circle_as_two_arcs(c, 5.0, a, b), vec![], res())
            .unwrap_or_else(|e| panic!("{a} {b}: {e:?} {:?}", circle_as_two_arcs(c, 5.0, a, b)));
        let out = run(&[&plate], &[&hole], RegionOp::Subtract);
        assert_eq!(out.len(), 1, "{a} {b}: {out:?}");
        assert_eq!(out[0].outer().segments().len(), 4, "{a} {b}: {out:?}");
        assert_eq!(out[0].holes().len(), 1);
        let h = out[0].holes()[0].segments();
        assert!(on_its_circle(h, c, 5.0), "{a} {b}: {h:?}");
        assert!(
            out[0].holes()[0].signed_area() < 0.0,
            "a hole runs clockwise"
        );
        assert!((out[0].area() - (6000.0 - 25.0 * PI)).abs() < 1e-9);
    }
}

/// Every segment of `l` is an arc or circle about `c` of radius `r`, and they close.
fn on_its_circle(l: &[Segment], c: Point2, r: f64) -> bool {
    let round = |s: &Segment| match *s {
        Segment::Circle { centre, radius, .. } => {
            dist(centre, c) <= 1e-9 && (radius - r).abs() <= 1e-9
        }
        Segment::Arc { centre, start, .. } => {
            dist(centre, c) <= 1e-9 && (dist(start, c) - r).abs() <= 1e-9
        }
        _ => false,
    };
    !l.is_empty() && l.iter().all(round) && closed(l, 1e-9)
}

/// A strip with four small holes (radii 5, 2, 1 and 0.5), each two clockwise half circles,
/// intersected with itself drawn from another corner: the strip as it was, each hole its
/// circle (the halves joined, 81 §10), area 99000 - π Σ r².
#[test]
fn a_strip_with_small_holes_intersects_to_itself() {
    let holes = [
        (p(198.0, 50.0), 5.000_000_000_000_001, 6.896_185_307_179_585),
        (
            p(395.999_999_999_999_9, 49.999_999_999_999_87),
            2.000_000_000_000_154,
            6.896_185_307_179_607,
        ),
        (
            p(594.0, 50.0),
            1.000_000_000_000_058_2,
            6.896_185_307_179_572,
        ),
        (
            p(792.000_000_000_000_1, 50.000_000_000_000_05),
            0.499_999_999_999_815_15,
            6.896_185_307_179_681,
        ),
    ];
    let at = |c: Point2, r: f64, a: f64| p(c.x + r * fmath::cos(a), c.y + r * fmath::sin(a));
    let loops = || -> Vec<Vec<Segment>> {
        holes
            .iter()
            .map(|&(c, r, s)| {
                let (u, w) = (at(c, r, s), at(c, r, s - PI));
                vec![
                    Segment::arc(c, u, w, Sense::Reversed),
                    Segment::arc(c, w, u, Sense::Reversed),
                ]
            })
            .collect()
    };
    let corners = [p(0.0, 0.0), p(990.0, 0.0), p(990.0, 100.0), p(0.0, 100.0)];
    let a = region(poly(&corners), loops());
    let b = region(
        poly(&[corners[3], corners[0], corners[1], corners[2]]),
        loops(),
    );
    let want = 99_000.0 - PI * holes.iter().map(|h| h.1 * h.1).sum::<f64>();
    let out = run(&[&a], &[&b], RegionOp::Intersect);
    assert_eq!(out.len(), 1, "{out:?}");
    assert_eq!(out[0].holes().len(), 4, "{out:?}");
    for &(c, r, _) in &holes {
        assert!(
            out[0]
                .holes()
                .iter()
                .any(|h| on_its_circle(h.segments(), c, r)),
            "no hole about {c:?}: {out:?}"
        );
    }
    assert!(
        (out[0].area() - want).abs() <= 1e-9 * want,
        "{}",
        out[0].area()
    );
}

/// A round notch over a plate's top edge, its circle drawn as two arcs meeting at -120° and
/// -60° (inside the plate): the outline takes the circle's lower half from 180° to 0° as one
/// arc (the pieces of one curve joined, 81 §10) between five lines, area 6000 - 32π.
#[test]
fn a_round_notch_drawn_as_two_arcs_is_one_half_circle_on_its_outline() {
    let plate = rect(p(0.0, 0.0), p(100.0, 60.0));
    let c = p(50.0, 60.0);
    let notch = region(circle_as_two_arcs(c, 8.0, -120.0, -60.0), vec![]);
    let out = run(&[&plate], &[&notch], RegionOp::Subtract);
    assert_eq!(out.len(), 1, "{out:?}");
    assert!(out[0].holes().is_empty());
    let outer = out[0].outer().segments();
    let arcs: Vec<&Segment> = outer.iter().filter(|s| is_arc(s)).collect();
    assert_eq!(arcs.len(), 1, "{outer:?}");
    assert_eq!(outer.len(), 6, "{outer:?}");
    let Segment::Arc {
        centre, start, end, ..
    } = *arcs[0]
    else {
        panic!("{:?}", arcs[0])
    };
    assert!(dist(centre, c) <= 1e-9);
    let (left, right) = (p(42.0, 60.0), p(58.0, 60.0));
    assert!(
        (dist(start, left) <= 1e-9 && dist(end, right) <= 1e-9)
            || (dist(start, right) <= 1e-9 && dist(end, left) <= 1e-9),
        "{:?}",
        arcs[0]
    );
    assert!((length(arcs[0]) - 8.0 * PI).abs() <= 1e-9, "{:?}", arcs[0]);
    assert!(closed(outer, 1e-9));
    let want = 6000.0 - PI * 64.0 / 2.0;
    assert!(
        (out[0].area() - want).abs() <= 1e-9 * want,
        "{}",
        out[0].area()
    );
}

/// The same operands in another order (regions reversed, each loop started elsewhere, holes
/// swapped) give the same regions, for each operation; union and intersection also with the
/// operands swapped. `boolean` promises a deterministic order, not one canonical order, so
/// the regions are compared as a set and each loop as a set of segments.
#[test]
fn shuffled_operands_give_the_same_regions() {
    let circle = |c: Point2, r: f64, start: f64| {
        let (u, w) = (
            p(c.x + r * fmath::cos(start), c.y + r * fmath::sin(start)),
            p(c.x - r * fmath::cos(start), c.y - r * fmath::sin(start)),
        );
        vec![
            Segment::arc(c, u, w, Sense::Forward),
            Segment::arc(c, w, u, Sense::Forward),
        ]
    };
    let rect_loop = |a: Point2, b: Point2| poly(&[a, p(b.x, a.y), b, p(a.x, b.y)]);
    let turned = |l: &[Segment], n: usize| {
        let mut segs = l.to_vec();
        let len = segs.len();
        segs.rotate_left(n % len);
        segs
    };
    let loops: Vec<(Vec<Segment>, Vec<Vec<Segment>>)> = vec![
        (
            rect_loop(p(0.0, 0.0), p(20.0, 20.0)),
            vec![
                circle(p(6.0, 6.0), 2.0, PI),
                circle(p(14.0, 14.0), 3.0, 0.5),
            ],
        ),
        (rect_loop(p(30.0, 0.0), p(40.0, 10.0)), vec![]),
        (circle(p(60.0, 5.0), 5.0, -PI), vec![]),
    ];
    let a: Vec<Region> = loops
        .iter()
        .map(|(o, h)| region(o.clone(), h.clone()))
        .collect();
    let shuffled: Vec<Region> = loops
        .iter()
        .rev()
        .map(|(o, h)| region(turned(o, 1), h.iter().rev().map(|l| turned(l, 1)).collect()))
        .collect();
    let b = [rect(p(15.0, -5.0), p(65.0, 3.0))];
    for op in [RegionOp::Union, RegionOp::Subtract, RegionOp::Intersect] {
        let one = run(&refs(&a), &refs(&b), op);
        let two = run(&refs(&shuffled), &refs(&b), op);
        assert!(!one.is_empty());
        assert!(same_regions(&one, &two, 1e-12), "{op:?}: {one:?} {two:?}");
        if op != RegionOp::Subtract {
            let three = run(&refs(&b), &refs(&shuffled), op);
            assert!(
                same_regions(&one, &three, 1e-12),
                "{op:?}: {one:?} {three:?}"
            );
        }
        let total: f64 = one.iter().map(Region::area).sum();
        let total_two: f64 = two.iter().map(Region::area).sum();
        assert!((total - total_two).abs() < 1e-9, "{op:?}");
    }
}

/// Two regions whose leftmost edges sit at x values a rounding apart (one ulp, or straddling
/// 0 by 1e-15), one way round and then the other, give the same regions: the x values are
/// one place at the resolution.
#[test]
fn leftmost_points_a_rounding_apart_give_the_same_regions() {
    let variant = |lo: f64, hi: f64| {
        let lower = region(
            poly(&[p(lo, 0.0), p(5.0, 0.0), p(5.0, 4.0), p(hi, 4.0)]),
            vec![],
        );
        let upper = region(
            poly(&[p(hi, 10.0), p(5.0, 10.0), p(5.0, 14.0), p(lo, 14.0)]),
            vec![],
        );
        let far = rect(p(100.0, 0.0), p(110.0, 10.0));
        run(&[&upper, &lower], &[&far], RegionOp::Union)
    };
    let ulp = f64::EPSILON;
    // each small region is a 4 x (5 - x0) quad, x0 the leftmost x to rounding
    for (one, two, small) in [
        (variant(1.0 + ulp, 1.0), variant(1.0, 1.0 + ulp), 16.0),
        (variant(-1e-15, 1e-15), variant(1e-15, -1e-15), 20.0),
    ] {
        assert_eq!(one.len(), 3);
        assert!(same_regions(&one, &two, 1e-12), "{one:?} {two:?}");
        let mut areas: Vec<f64> = one.iter().map(Region::area).collect();
        areas.sort_by(f64::total_cmp);
        assert!(
            areas[..2].iter().all(|a| (a - small).abs() < 1e-9),
            "{areas:?}"
        );
        assert!((areas[2] - 100.0).abs() < 1e-9, "{areas:?}");
    }
}

/// Regions of one operand may overlap: a piece of one region's boundary inside another
/// region of the same operand is inside that operand, so it is not kept as boundary.
#[test]
fn overlapping_regions_of_one_operand_cover_each_other() {
    let s = rect(p(0.0, 0.0), p(2.0, 2.0));
    let t = rect(p(1.0, 1.0), p(3.0, 3.0));
    // The union: 4 + 4 - 1, one region, eight corners.
    let out = run(&[&s, &t], &[], RegionOp::Union);
    assert_eq!(out.len(), 1);
    assert!((out[0].area() - 7.0).abs() < 1e-12, "{}", out[0].area());
    assert_eq!(out[0].outer().segments().len(), 8);
    // Less a square straddling only the overlap: 7 - 0.25.
    let hole = rect(p(1.25, 1.25), p(1.75, 1.75));
    let out = run(&[&s, &t], &[&hole], RegionOp::Subtract);
    assert_eq!(out.len(), 1);
    assert!((out[0].area() - 6.75).abs() < 1e-12, "{}", out[0].area());
    // A square wholly inside another of its operand adds nothing.
    let inner = rect(p(0.5, 0.5), p(1.5, 1.5));
    let out = run(&[&s, &inner], &[], RegionOp::Union);
    assert_eq!(out.len(), 1);
    assert!((out[0].area() - 4.0).abs() < 1e-12, "{}", out[0].area());
}

/// A rectangle with a vertex in line with its right edge a hair beside a strip's edge, the strip
/// cut out of it (a sheet-metal fold's bend zone; the pin's #23420): the band is one closed
/// region of the plate's width, and what is left of the plate once the band is taken out has the
/// closed-form area, at the resolution the fold reads its band at and at a finer one. The bound
/// on the area is the hair's own size times the plate's width.
#[test]
fn a_vertex_a_hair_beside_a_strip_edge_leaves_its_band_closed() {
    let (edge, width) = (26.952_655_126_018, 6.094_689_747_964);
    // The plate's size over a billion, then a finer resolution for what is left of the plate.
    let coarse = Resolution::new(Length::from_mm(fmath::hypot(100.0, 200.0) * 1e-9)).unwrap();
    let fine = Resolution::new(Length::from_mm(1e-9)).unwrap();
    for d in [2e-7, -2e-7, 1e-6, -1e-6, 1e-5, -1e-5] {
        let plate = Region::new(
            poly(&[
                p(0.0, 0.0),
                p(200.0, 0.0),
                p(200.0, edge + d),
                p(200.0, 100.0),
                p(0.0, 100.0),
            ]),
            vec![],
            coarse,
        )
        .unwrap();
        let strip = Region::new(
            poly(&[
                p(-1000.0, edge),
                p(1000.0, edge),
                p(1000.0, edge + width),
                p(-1000.0, edge + width),
            ]),
            vec![],
            coarse,
        )
        .unwrap();
        let band: Vec<Region> = boolean(
            &[&plate],
            &[&strip],
            RegionOp::Intersect,
            coarse,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{d:e}: {e}"))
        .into_iter()
        .map(|piece| piece.region)
        .collect();
        assert_eq!(band.len(), 1, "{d:e}");
        let area = |r: &Region| r.area();
        assert!(
            (area(&band[0]) - 200.0 * width).abs() < 200.0 * d.abs() + 1e-9,
            "{d:e}: {}",
            area(&band[0])
        );
        let left: Vec<Region> = boolean(
            &[&plate],
            &[&band[0]],
            RegionOp::Subtract,
            fine,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{d:e} left: {e}"))
        .into_iter()
        .map(|piece| piece.region)
        .collect();
        let kept: f64 = left.iter().map(area).sum();
        assert!(
            (kept - 200.0 * (100.0 - width)).abs() < 200.0 * d.abs() + 1e-6,
            "{d:e}: {kept}"
        );
    }
}

/// The pin's #23741 made a loop's area independent of where it lies when a join was left open
/// within its tolerance (a line welded onto a neighbouring arc only within the line's own
/// tolerance). A scx region holds only closed loops, so there is no open join to count a chord
/// for; the truth that stays is that a closed loop's area is the same wherever it lies.
#[test]
fn a_closed_loops_area_does_not_depend_on_where_it_lies() {
    // A half disc of radius 5: an arc and the chord under it.
    let half = |shift: f64| {
        let (a, b) = (p(5.0 + shift, shift), p(-5.0 + shift, shift));
        let centre = p(shift, shift);
        region(
            vec![
                Segment::arc(centre, a, b, Sense::Forward),
                Segment::line(b, a),
            ],
            vec![],
        )
    };
    let want = PI * 25.0 / 2.0;
    for shift in [0.0, 1.0e3, -1.0e5, 1.0e6] {
        let r = half(shift);
        assert!(
            (r.area() - want).abs() < 1e-6 * (1.0 + shift.abs() * 1e-3),
            "{shift}: {}",
            r.area()
        );
    }
}

/// #2753. Two rectangles of height 2 overlap from x = 0 to x = w.
/// The two ends of the strip must survive both construction and the Boolean.
#[test]
fn a_strip_at_the_length_limit_keeps_both_ends() {
    let r = Resolution::DEFAULT;
    let limit = 0.00001_f64;
    let rectangle =
        |a, b| Region::new(poly(&[p(a, 0.), p(b, 0.), p(b, 2.), p(a, 2.)]), vec![], r).unwrap();
    let right = rectangle(0., 2.);
    let cover = rectangle(-2., 0.);
    let run = |a: &Region, b: &Region, op| {
        boolean(&[a], &[b], op, r, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    for w in [limit * (1. - 1e-12), limit, limit.next_up()] {
        let left = rectangle(-2., w);
        for out in [
            run(&left, &right, RegionOp::Intersect),
            run(&right, &left, RegionOp::Intersect),
            run(&left, &cover, RegionOp::Subtract),
        ] {
            if w < limit {
                assert!(out.is_empty());
                continue;
            }
            assert_eq!(out.len(), 1);
            let strip = &out[0].region;
            assert_eq!(strip.area(), 2. * w);
            assert_eq!(strip.outer().segments().len(), 4);
            assert_eq!(shortest(strip.outer().segments()), w);
            let joined = run(strip, &cover, RegionOp::Union);
            assert_eq!(joined.len(), 1);
            assert_eq!(joined[0].region.area(), 4. + 2. * w);
        }
    }
    // The public point test still includes the limit in its boundary band.
    assert_eq!(
        cover.classify(p(limit, 1.)).unwrap(),
        scx_planar::Place::Boundary
    );
}

/// The same strip far out and turned by 30 degrees: its width is stored a rounding of its
/// place over or under 0.00001, and it stays; one a thousandth narrower goes. So does a gap that
/// wide between two that are united.
#[test]
fn a_strip_at_the_length_limit_stays_wherever_it_lies() {
    let r = Resolution::DEFAULT;
    let limit = 0.00001_f64;
    for far in [0., 1e3, 1e5] {
        for k in 0..8 {
            let x = far + 7.3 * f64::from(k);
            for [c, s] in [[1., 0.], [0.75_f64.sqrt(), 0.5]] {
                let at = |a: f64, b: f64| p(x + (a * c - b * s), x + (a * s + b * c));
                let rectangle = |a, b| {
                    let corners = [at(a, 0.), at(b, 0.), at(b, 2.), at(a, 2.)];
                    Region::new(poly(&corners), vec![], r).unwrap()
                };
                let right = rectangle(0., 2.);
                let cover = rectangle(-2., 0.);
                for w in [0.999 * limit, limit] {
                    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                    let rest = rectangle(w, 2.);
                    let out = boolean(&[&cover], &[&rest], RegionOp::Union, r, budget, stop);
                    let area: f64 = out.unwrap().iter().map(|p| p.region.area()).sum();
                    let want = if w < limit { 8. } else { 8. - 2. * w };
                    assert!((area - want).abs() < 1e-9, "{x} {c} {w} gap: {area}");
                    // Turned about the origin itself, the strip is still refused (`Undecided`).
                    if x == 0. && s != 0. {
                        continue;
                    }
                    let left = rectangle(-2., w);
                    for (b, op) in [(&right, RegionOp::Intersect), (&cover, RegionOp::Subtract)] {
                        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                        let out = boolean(&[&left], &[b], op, r, budget, stop).unwrap();
                        let area: f64 = out.iter().map(|p| p.region.area()).sum();
                        let want = if w < limit { 0. } else { 2. * w };
                        assert!((area - want).abs() < 1e-9, "{x} {c} {w} {op:?}: {area}");
                    }
                }
            }
        }
    }
}

/// The pin's `a_strip_no_wider_than_the_tolerance_reads_back_whole` (SolidCraft #24489): a
/// 10 x 1 block with a strip `w` wide standing on one end up to y = 30, united and intersected
/// with itself from each of its starts. `Region::new` refuses a strip narrower than the
/// resolution (its end is a segment shorter than it); the reader of a sheet,
/// `Region::new_collapsing`, merges that end away, so a strip of every width reads back: whole
/// at `10 + 29 w` where it is at least the resolution wide and, where it is not, as the block alone:
/// the strip, narrower than the resolution, is a sliver within the resolution of its own side
/// that the reader drops (`without_short`), which moves the area by `29 w` at most and no
/// boundary point by more than the resolution.
#[test]
fn a_strip_of_any_width_reads_back() {
    let mut collapsed = 0;
    for w in [0.0002, 0.0005, 0.001] {
        for tol in [1e-4, 2.6e-4, 1e-3] {
            let r = Resolution::new(Length::from_mm(tol)).unwrap();
            let corners = [
                p(0.0, 0.0),
                p(10.0, 0.0),
                p(10.0, 1.0),
                p(w, 1.0),
                p(w, 30.0),
                p(0.0, 30.0),
            ];
            let narrow = Region::new(poly(&corners), vec![], r).is_err();
            assert_eq!(narrow, w < tol, "strip {w}, resolution {tol}");
            collapsed += usize::from(narrow);
            let a = Region::new_collapsing(poly(&corners), vec![], r).unwrap();
            for s in 0..corners.len() {
                let mut turned = corners.to_vec();
                turned.rotate_left(s);
                let b = Region::new_collapsing(poly(&turned), vec![], r).unwrap();
                for op in [RegionOp::Intersect, RegionOp::Union] {
                    let out = boolean(&[&a], &[&b], op, r, &mut Budget::unlimited(), &Stop::new())
                        .unwrap_or_else(|e| panic!("w {w} tol {tol} start {s} {op:?}: {e}"));
                    assert_eq!(out.len(), 1, "w {w} tol {tol} {op:?}");
                    let (got, want) = (out[0].region.area(), 10.0 + 29.0 * w);
                    let allowed = if narrow { 29.0 * w * 1.0001 } else { 1e-9 };
                    assert!(
                        (got - want).abs() <= allowed,
                        "w {w} tol {tol} start {s} {op:?}: {got} for {want}"
                    );
                }
            }
        }
    }
    assert!(
        collapsed > 0,
        "some strips are narrower than the resolution"
    );
}

/// A chain of short segments goes whole, and a loop of none comes back as it was.
#[test]
fn short_segments_go_whole_and_others_stay() {
    use scx_planar::{is_short, without_short};
    let square = poly(&[p(0.0, 0.0), p(5.0, 0.0), p(5.0, 5.0), p(0.0, 5.0)]);
    assert_eq!(without_short(square.clone(), 1e-3), square);
    let nicked = poly(&[
        p(0.0, 0.0),
        p(5.0, 0.0),
        p(5.0, 5.0),
        p(0.0003, 5.0),
        p(0.0002, 5.0),
        p(0.0, 5.0),
    ]);
    let kept = without_short(nicked.clone(), 1.5e-4);
    assert_eq!(kept.len(), 5, "only the 1e-4 step is short at 1.5e-4");
    let kept = without_short(nicked, 4e-4);
    assert_eq!(kept.len(), 4, "the chain of 1e-4 and 2e-4 steps goes whole");
    // an arc turning less than half a turn is short by its end, a whole circle never
    let tiny = Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1e-5), Sense::Forward);
    assert!(is_short(&tiny, 2e-5) && !is_short(&tiny, 5e-6));
    assert!(!is_short(
        &Segment::circle(p(0.0, 0.0), 1e-9, Sense::Forward),
        1.0
    ));
}

/// A whole circle the Boolean keeps whole keeps its seam (PF1043): a disc seamed at 37
/// degrees with a square apart from it, and a square with that disc as its hole.
#[test]
fn a_whole_circle_kept_keeps_its_seam() {
    let a = 37f64.to_radians();
    let seam = scx_num::vector2d::Vec2::new(fmath::cos(a), fmath::sin(a))
        .normalized()
        .unwrap();
    let disc = |sense| Segment::circle_from(p(0.0, 0.0), 1.0, seam, sense);
    let square = |x0: f64, s: f64| {
        let q = [p(x0, -s), p(x0 + 2.0 * s, -s), p(x0 + 2.0 * s, s), p(x0, s)];
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let seamed = |out: &[Region]| {
        out.iter()
            .flat_map(|r| core::iter::once(r.outer()).chain(r.holes()))
            .flat_map(scx_planar::Loop::segments)
            .filter(|s| matches!(s, Segment::Circle { .. }))
            .map(Segment::start)
            .collect::<Vec<_>>()
    };
    let want = on_circle(p(0.0, 0.0), 1.0, 37.0);
    let d = Region::new(vec![disc(Sense::Forward)], vec![], res()).unwrap();
    let far = Region::new(square(5.0, 1.0), vec![], res()).unwrap();
    let got = seamed(&run(&[&d], &[&far], RegionOp::Union));
    assert_eq!(got.len(), 1);
    assert!(dist(got[0], want) <= 1e-12, "{got:?}");
    let big = Region::new(square(-3.0, 3.0), vec![], res()).unwrap();
    let got = seamed(&run(&[&big], &[&d], RegionOp::Subtract));
    assert_eq!(got.len(), 1);
    assert!(dist(got[0], want) <= 1e-12, "{got:?}");
}
