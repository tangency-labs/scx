// Written for solidcorex. Apache-2.0.
//! Row `BL16u`: a link traced on a smooth-seam neighbour of its own face, and roll-on pieces
//! that roll on again, on a part made here whose feet are known in closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chain, Chamfer, FaceEnd, Run, Size, blend_with, faces,
    plan_across_seams, trace_across_seams,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{NetFit, Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The groove block's profile in `(y, z)`, its material below: the top `z = 0` from `y = 0`
/// to [`TOP`], a convex round of radius 1, a concave groove of radius 3, a convex round of
/// radius 1 and the top again to `y = BACK`. The rounds turn through `alpha` each.
#[derive(Clone, Copy)]
struct Groove {
    alpha: f64,
}

const TOP: f64 = 4.0;
const BACK: f64 = 12.0;
const DEPTH: f64 = 3.0;

/// The first round's centre (the round below the slope's top, radius 1).
const ROUND1: Point2 = Point2::new(TOP, -1.0);

impl Groove {
    fn groove(self) -> Point2 {
        let (s, c) = fmath::sin_cos(self.alpha);
        Point2::new(TOP + 4.0 * s, -1.0 + 4.0 * c)
    }
    fn round2(self) -> Point2 {
        Point2::new(2.0 * self.groove().x - TOP, -1.0)
    }
    fn p1(self) -> Point2 {
        let (s, c) = fmath::sin_cos(self.alpha);
        Point2::new(TOP + s, -1.0 + c)
    }
    fn p2(self) -> Point2 {
        let p = self.p1();
        Point2::new(2.0 * self.groove().x - p.x, p.y)
    }
}

fn arc(c: Point2, a: Point2, b: Point2) -> Segment {
    let (u, w) = (a - c, b - c);
    let sense = if u.x * w.y - u.y * w.x > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(c, a, b, sense)
}

/// The groove block, `x` from -5 to 30, less the half-space past the wall
/// `x cos(phi) - y sin(phi) = 0` (vertical, oblique in plan).
fn block(g: Groove, phi: f64) -> Brep {
    let doc = Document::default();
    let p = |y: f64, z: f64| Point2::new(y, z);
    let yb = g.round2().x;
    let segs = vec![
        Segment::line(p(0.0, -DEPTH), p(BACK, -DEPTH)),
        Segment::line(p(BACK, -DEPTH), p(BACK, 0.0)),
        Segment::line(p(BACK, 0.0), p(yb, 0.0)),
        arc(g.round2(), p(yb, 0.0), g.p2()),
        arc(g.groove(), g.p2(), g.p1()),
        arc(ROUND1, g.p1(), p(TOP, 0.0)),
        Segment::line(p(TOP, 0.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(0.0, -DEPTH)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // local (u, v) = (y, z), extruded along x
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let prism = extrude(
        &region,
        &frame,
        Span::new(mm(-5.0), mm(30.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // the half-space past the wall, as a prism in plan
    let (s, c) = fmath::sin_cos(phi);
    let d = Vec3::new(s, c, 0.0);
    let n = Vec3::new(c, -s, 0.0);
    let a = Point3::new(0.0, 0.0, 0.0) - d * 10.0;
    let b = Point3::new(0.0, 0.0, 0.0) + d * 40.0;
    let corners = [a, b, b + n * 60.0, a + n * 60.0];
    let segs = (0..4)
        .map(|i| {
            let (u, w) = (corners[i], corners[(i + 1) % 4]);
            Segment::line(Point2::new(u.x, u.y), Point2::new(w.x, w.y))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let cut = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(-10.0), mm(5.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&prism, &cut, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The wall's edges with the top, the rounds and the groove, in order along `y`.
fn wall_edges(body: &Brep, phi: f64) -> Vec<EdgeId> {
    let (s, c) = fmath::sin_cos(phi);
    let mut out: Vec<(f64, EdgeId)> = body
        .edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let m = curve.point(interval.mid());
            let on_wall = (m.x * c - m.y * s).abs() < 1e-6;
            (on_wall && m.z > -1.5 && m.y > 0.0 && m.y < BACK).then_some((m.y, e.id()))
        })
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|x| x.1).collect()
}

/// Where a point of the profile's plane `(y, z)` lies against the profile: the profile's
/// nearest point, the unit normal into the material there and the distance, over the pieces
/// whose span holds the nearest point.
fn nearest(g: Groove, q: Point2) -> (Point2, Point2, f64) {
    let mut best = (q, Point2::new(0.0, -1.0), f64::INFINITY);
    let mut offer = |foot: Point2, n: Point2| {
        let d = fmath::hypot(q.x - foot.x, q.y - foot.y);
        if d < best.2 {
            best = (foot, n, d);
        }
    };
    let yb = g.round2().x;
    // the tops run on past the part, as their planes do
    if q.x <= TOP {
        offer(Point2::new(q.x, 0.0), Point2::new(0.0, -1.0));
    }
    if q.x >= yb {
        offer(Point2::new(q.x, 0.0), Point2::new(0.0, -1.0));
    }
    // the arcs: centre, radius, convex (material toward the centre), the y span of the arc
    let arcs = [
        (ROUND1, 1.0, true, [TOP, g.p1().x]),
        (g.groove(), 3.0, false, [g.p1().x, g.p2().x]),
        (g.round2(), 1.0, true, [g.p2().x, yb]),
    ];
    for (c, rad, convex, [y0, y1]) in arcs {
        let (dx, dz) = (q.x - c.x, q.y - c.y);
        let l = (dx * dx + dz * dz).sqrt();
        let u = Point2::new(dx / l, dz / l);
        let foot = Point2::new(c.x + rad * u.x, c.y + rad * u.y);
        // the arcs face up (rounds) and down (groove): the span by y and the right half
        let up = if convex { u.y > 0.0 } else { u.y < 0.0 };
        if up && foot.x >= y0 - 1e-12 && foot.x <= y1 + 1e-12 {
            let n = if convex { Point2::new(-u.x, -u.y) } else { u };
            offer(foot, n);
        }
    }
    best
}

/// The profile's height and slope at `y`.
fn height(g: Groove, y: f64) -> (f64, f64) {
    let on = |c: Point2, rad: f64, up: f64| {
        let q = (rad * rad - (y - c.x) * (y - c.x)).sqrt();
        (c.y + up * q, -up * (y - c.x) / q)
    };
    if y <= TOP || y >= g.round2().x {
        (0.0, 0.0)
    } else if y < g.p1().x {
        on(ROUND1, 1.0, 1.0)
    } else if y <= g.p2().x {
        on(g.groove(), 3.0, -1.0)
    } else {
        on(g.round2(), 1.0, 1.0)
    }
}

/// The feet of the chamfer `r` held at every station (rulings D59, D70 = B), the wall's first,
/// at the edge's point over `y`: `r` straight along the wall square to the edge, and `r` of arc
/// along the profile's section in that plane, over its smooth seams (stepped by its slope at
/// each step's middle, 2000 steps: 1e-7 at a seam).
fn held_feet(g: Groove, phi: f64, r: f64, y: f64) -> [Point3; 2] {
    let (s, c) = fmath::sin_cos(phi);
    let (z, dz) = height(g, y);
    let p = Point3::new(y * s / c, y, z);
    let along = Vec3::new(s / c, 1.0, dz).normalized().unwrap().as_vec();
    let out = Vec3::new(c, -s, 0.0);
    let down = along.cross(out).normalized().unwrap().as_vec();
    let down = if down.z < 0.0 { down } else { -down };
    let ahead = |q: Point3| {
        let (_, dz) = height(g, q.y);
        let t = Vec3::new(0.0, -dz, 1.0).cross(along);
        let t = t.normalized().unwrap().as_vec();
        if t.dot(out) < 0.0 { t } else { -t }
    };
    let h = r / 2000.0;
    let mut q = p;
    for _ in 0..2000 {
        let half = q + ahead(q) * (0.5 * h);
        q += ahead(half) * h;
    }
    [p + down * r, q]
}

/// The miss of the held chamfer at point `p` of a rail: its distance from the foot
/// ([`held_feet`]) at the station whose plane, square to the edge, holds it. The wall's slot
/// first.
fn miss_at(g: Groove, phi: f64, r: f64, p: Point3) -> [f64; 2] {
    let (s, c) = fmath::sin_cos(phi);
    let past = |y: f64| {
        let (z, dz) = height(g, y);
        Vec3::new(s / c, 1.0, dz).dot(p - Point3::new(y * s / c, y, z))
    };
    let (mut lo, mut hi) = (p.y - 1.5 * r, p.y + 1.5 * r);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if past(mid) > 0.0 { lo = mid } else { hi = mid }
    }
    let [wall, profile] = held_feet(g, phi, r, 0.5 * (lo + hi));
    if Vec3::new(c, -s, 0.0).dot(p - Point3::ORIGIN).abs() < 1e-7 {
        [(p - wall).length(), 0.0]
    } else {
        [0.0, (p - profile).length()]
    }
}

/// The largest miss of the closed form ([`miss_at`]) over `samples` points of each rail of
/// `run`.
fn miss(g: Groove, phi: f64, r: f64, run: &Run, samples: usize) -> [f64; 2] {
    let mut worst = [0.0f64; 2];
    for (j, support) in run.blend().supports().iter().enumerate() {
        let [lo, hi] = run.rails()[j];
        for i in 0..=samples {
            let t = lo + (hi - lo) * (i as f64) / (samples as f64);
            let p = support.surface().point(support.rail().point(t));
            let m = miss_at(g, phi, r, p);
            worst = [worst[0].max(m[0]), worst[1].max(m[1])];
        }
    }
    worst
}

fn groove_trace(
    alpha_deg: f64,
    phi_deg: f64,
    d: f64,
    tol: f64,
) -> (Groove, f64, Brep, Vec<EdgeId>, scx_blend::Trace) {
    let g = Groove {
        alpha: alpha_deg.to_radians(),
    };
    let phi = phi_deg.to_radians();
    let body = block(g, phi);
    let edges = wall_edges(&body, phi);
    let chain = Chain::new(&body, &edges).unwrap();
    let mut budget = Budget::new(100_000_000);
    let t = trace_across_seams(
        &body,
        &chain,
        &Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
        mm(tol),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    (g, phi, body, edges, t)
}

/// The wall face and each wall edge's other face (its piece of the profile).
fn faces_of(body: &Brep, edges: &[EdgeId]) -> (FaceId, Vec<FaceId>) {
    let fins =
        |e: EdgeId| -> Vec<FaceId> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let (a, b) = (fins(edges[0]), fins(edges[1]));
    let wall = *a.iter().find(|f| b.contains(f)).unwrap();
    let profile = edges
        .iter()
        .map(|&e| *fins(e).iter().find(|f| **f != wall).unwrap())
        .collect();
    (wall, profile)
}

/// Row `BL16u`: an equal chamfer 0.5 along the wall steps right over each convex round of the
/// groove block (it turns through `alpha` at radius 1, and spans 0.342 or 0.208 of `y` where
/// the foot 0.5 on is 0.43 further), so the round's link runs with its
/// foot on the face across the round's far seam, the groove past the first round and the top
/// past the second, the whole length of the link, its feet the closed form's. Main refused
/// such a link as off its face from the start. Traced to 1e-4 and to 1e-6, its feet are within
/// each of the closed form's (the held foot's rail is no line on the neighbour).
#[test]
fn a_link_whose_ball_misses_its_round_runs_on_the_neighbour_to_the_closed_form() {
    for (alpha, tol) in [(20.0, 1e-4), (20.0, 1e-6), (12.0, 1e-4), (12.0, 1e-6)] {
        let (g, phi, body, edges, t) = groove_trace(alpha, 60.0, 0.5, tol);
        let [_, r1, _, r2, _] = edges[..] else {
            panic!("{edges:?}");
        };
        let (wall, profile) = faces_of(&body, &edges);
        for (link, on) in [(r1, profile[2]), (r2, profile[4])] {
            let run = t.runs().iter().find(|r| r.covers(link)).unwrap();
            let mut faces = run.faces();
            faces.sort();
            let mut want = [on, wall];
            want.sort();
            assert_eq!(faces, want, "alpha {alpha}: link {link:?}");
            let m = miss(g, phi, 0.5, run, 200);
            assert!(
                m[0] < tol && m[1] < tol,
                "alpha {alpha} traced to {tol}: link {link:?} misses {m:?}"
            );
        }
    }
}

/// Row `BL16u`: the groove's link's rail on the profile leaves the groove across its seam
/// with the second round and rolls on there, and that piece leaves the round across its seam
/// with the top and rolls on again, to the join with the second round's link (run on the top,
/// above); the first top's link the same way across the first round onto the groove. Each
/// piece is traced by the march and its feet are the closed form's.
#[test]
fn a_roll_on_piece_rolls_on_again_across_the_next_seam_to_the_closed_form() {
    let (g, phi, body, edges, _) = groove_trace(20.0, 60.0, 0.5, 1e-4);
    let [s1, _, gr, _, _] = edges[..] else {
        panic!("{edges:?}");
    };
    let (wall, profile) = faces_of(&body, &edges);
    let ask = BlendAsk {
        edges: edges.clone(),
        size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
        section: Section::Chord,
    };
    for tol in [1e-4, 1e-6] {
        let mut budget = Budget::new(400_000_000);
        let p = plan_across_seams(
            &body,
            std::slice::from_ref(&ask),
            mm(tol),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(p.overflows().is_empty(), "{:?}", p.overflows());
        assert!(p.on_neighbours());
        let got = faces(
            &body,
            &p,
            0,
            mm(tol),
            NetFit::Exact,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        for (link, over) in [
            (gr, [profile[2], profile[3], profile[4]]),
            (s1, [profile[0], profile[1], profile[2]]),
        ] {
            let mine: Vec<_> = got.iter().filter(|f| f.covers(link)).collect();
            assert_eq!(mine.len(), 3, "link {link:?}");
            let mut on: Vec<FaceId> = mine
                .iter()
                .flat_map(|f| f.rails().iter().map(scx_blend::FaceRail::face))
                .filter(|f| *f != wall)
                .collect();
            on.sort();
            let mut want = over.to_vec();
            want.sort();
            assert_eq!(on, want, "link {link:?}");
            let seams = mine
                .iter()
                .flat_map(|f| f.ends().iter())
                .filter(|e| matches!(e, FaceEnd::Seam { .. }))
                .count();
            assert_eq!(seams, 4, "link {link:?}: two seams, each end of each");
            for f in &mine {
                for r in f.rails() {
                    let over = r.over();
                    for i in 0..=100 {
                        let t = over.min() + (over.max() - over.min()) * f64::from(i) / 100.0;
                        let m = miss_at(g, phi, 0.5, r.curve().point(t));
                        assert!(
                            m[0] < tol && m[1] < tol,
                            "to {tol}: link {link:?} at {t}: {m:?}"
                        );
                    }
                }
            }
        }
    }
}

/// The turn of the held chamfer `d` at each joint of the groove block's edge, in order: the angle
/// between its normals on the two sides, at its foot on the profile where it is most, with that
/// foot and the wall's. With no kernel: the foot on the profile stands `d` of arc along the
/// profile's section in the plane square to the edge, that length by Simpson's rule on each of the
/// profile's arcs; the faces run on in the direction the feet set off in, by differences of the
/// second order.
fn turns(g: Groove, phi: f64, d: f64) -> [(f64, Point3, Point3); 4] {
    let (s, c) = fmath::sin_cos(phi);
    let a = g.alpha;
    // the joints by the profile's arc length, and its point and direction there
    let joints = [0.0, a, 7.0 * a, 8.0 * a];
    let profile = |x: f64| -> (Point2, Point2) {
        if x <= joints[0] {
            (Point2::new(TOP + x, 0.0), Point2::new(1.0, 0.0))
        } else if x <= joints[1] {
            let (u, w) = fmath::sin_cos(x);
            (Point2::new(TOP + u, w - 1.0), Point2::new(w, -u))
        } else if x <= joints[2] {
            let (u, w) = fmath::sin_cos((x - joints[1]) / 3.0 - a);
            let o = g.groove();
            (Point2::new(o.x + 3.0 * u, o.y - 3.0 * w), Point2::new(w, u))
        } else if x <= joints[3] {
            let (u, w) = fmath::sin_cos(joints[3] - x);
            (Point2::new(g.round2().x - u, w - 1.0), Point2::new(w, u))
        } else {
            let y = g.round2().x + x - joints[3];
            (Point2::new(y, 0.0), Point2::new(1.0, 0.0))
        }
    };
    let out = Vec3::new(c, -s, 0.0);
    let feet = |x: f64| -> [Point3; 2] {
        let (p, t) = profile(x);
        let edge = Vec3::new(t.x * s / c, t.x, t.y)
            .normalized()
            .unwrap()
            .as_vec();
        let down = edge.cross(out);
        let down = if down.z < 0.0 { down } else { -down };
        // along the section, the slope of the block's own direction by the profile's arc length
        let slope = |x: f64| {
            let t = profile(x).1;
            -(t.x * edge.y + t.y * edge.z) / edge.x
        };
        let t = profile(x).1;
        let way = if Vec3::new(slope(x), t.x, t.y).dot(out) < 0.0 {
            1.0
        } else {
            -1.0
        };
        let rate = |x: f64| fmath::hypot(slope(x), 1.0);
        let length = |to: f64| {
            let (lo, hi) = (x.min(to), x.max(to));
            let mut cuts = vec![lo, hi];
            cuts.extend(joints.into_iter().filter(|&j| j > lo && j < hi));
            cuts.sort_by(f64::total_cmp);
            let part = |a: f64, b: f64| {
                let h = (b - a) / 40.0;
                let sum = (0..=40).map(|k| {
                    let w = if k == 0 || k == 40 {
                        1.0
                    } else {
                        2.0 + 2.0 * f64::from(k % 2)
                    };
                    // the arc's own side at its two ends
                    let e = 1e-13 * f64::from(i32::from(k == 0) - i32::from(k == 40));
                    w * rate(a + h * f64::from(k) + e)
                });
                sum.sum::<f64>() * h / 3.0
            };
            cuts.windows(2).map(|w| part(w[0], w[1])).sum::<f64>()
        };
        let mut to = x + way * d / rate(x);
        for _ in 0..30 {
            to += way * (d - length(to)) / rate(to);
        }
        let q = profile(to).0;
        let on = p.x * s / c - ((q.x - p.x) * edge.y + (q.y - p.y) * edge.z) / edge.x;
        [
            Point3::new(on, q.x, q.y),
            Point3::new(p.x * s / c, p.x, p.y) + down * d,
        ]
    };
    joints.map(|joint| {
        let [at, wall] = feet(joint);
        let normal = |h: f64| {
            let off = |x: f64| feet(joint + x)[0] - at;
            let v = (off(h) * 4.0 - off(2.0 * h)) * (0.5 / h);
            v.cross(wall - at).normalized().unwrap().as_vec()
        };
        let turn = normal(-3e-4).cross(normal(3e-4)).length();
        (turn, at, wall)
    })
}

/// Rows `BL16u`, `PF2489`: the groove block's blend is built on the plan across seams. Each link
/// whose ball misses its round runs on the neighbour, and the roll-on pieces that roll on again
/// fill the wall's gaps end to end with the run's rails beside them. The pin builds it (chamfer
/// 0.5 on the five wall edges, alpha 20, phi 60): 15 faces, 35 edges, 22 vertices, volume
/// 545.563648 from 548.598494 at its fixed offsets. The faces on one pair of supports share one
/// net and are one face (row PF2489), but where the chamfer turns between them. The chamfer on each
/// top is a plane along its straight link (`Blend::exact`, row PF2540); on the second top a net
/// runs on from it, so 19 faces here. The
/// body is Full-clean, and every point of a rail on the wall or the profile is the closed form's
/// ([`miss_at`]).
#[test]
fn the_groove_blocks_blend_builds_to_the_closed_form_as_the_pin() {
    let (g, phi, body, edges, _) = groove_trace(20.0, 60.0, 0.5, 1e-4);
    assert_eq!(edges, wall_edges(&body, phi));
    assert_eq!(counts(&body), [10, 24, 16]);
    let before = vol(&body);
    assert!((before - 548.598494).abs() < 1e-5, "{before}");
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
        section: Section::Chord,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(&body, &[ask], &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body;
    let after = vol(&out);
    // the pin's [15, 35, 22] and four faces more, one at each of the groove's joints, each with an
    // edge across, one more piece of either rail and two vertices (its one fillet geometry per
    // smooth sequence is split by support; row PF2489: scx's faces on one pair of supports share
    // one net and merge across their Joins). At three of them the chamfer turns by more than one
    // face may hold ([`turns`]): the edge's bend jumps there, and the foot on the curved side sets
    // off another way. At the last, where the second round ends on the top, it does not turn: the
    // top's chamfer is a plane along its straight edge and a net where the round's edge reaches
    // onto that top, one normal all along the line they meet in. Too much for one face to bend over
    // at any of the three (row PF7141)
    let most = doc.resolution().approx().mm();
    let turned = turns(g, phi, 0.5);
    for (k, &(turn, at, wall)) in turned.iter().enumerate() {
        let built = scx_testkit::relations::turn_at(&out, at, wall, 2e-5)
            .unwrap_or_else(|| panic!("joint {k}: no edge from {at:?} to {wall:?}"));
        assert!(
            (built - turn).abs() <= 2e-6,
            "joint {k}: {built} for {turn}"
        );
        assert_eq!(
            turn * (wall - at).length() > most,
            k < 3,
            "joint {k}: {turn}"
        );
    }
    assert_eq!(counts(&out), [19, 47, 30]);
    let planes = |b: &Brep| {
        b.faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
            .count()
    };
    // the first top's link one plane face, and the second top's last run its own exact plane
    assert_eq!(
        planes(&out),
        planes(&body) + 2,
        "the tops' chamfers plane faces"
    );
    // what the held chamfer takes, apart from both kernels: the moving-plane integral
    // `|P'| A - M . N'` of the sections between [`held_feet`], clipped by `y = 0` and
    // `y = BACK` (two orders agree to 1e-10); the pin's fixed offsets take 3.034846
    let taken = before - after;
    assert!((taken - 2.992_137_881).abs() < 1e-5, "{taken}");
    let r = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid);
    assert!(r.list.is_empty(), "{:?}", r.list);
    // the rails: each new edge's points on the wall or on the profile
    let old: Vec<Point3> = body.vertices().map(scx_brep::Vertex::point).collect();
    let new_v = |p: Point3| old.iter().all(|q| (p - *q).length() > 1e-6);
    let mut worst = [0.0f64; 2];
    let mut rails = 0;
    for e in out.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let ends = e.ends().map(|v| out.vertex(v).unwrap().point());
        if !ends.iter().all(|p| new_v(*p)) {
            continue;
        }
        let (s, c) = fmath::sin_cos(phi);
        let on = |p: Point3| {
            let wall = (p.x * c - p.y * s).abs() < 1e-7;
            wall || nearest(g, Point2::new(p.y, p.z)).2 < 1e-4
        };
        let pts: Vec<Point3> = (0..=50)
            .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / 50.0))
            .collect();
        if !pts.iter().all(|p| on(*p)) {
            continue;
        }
        rails += 1;
        for p in pts {
            let m = miss_at(g, phi, 0.5, p);
            worst = [worst[0].max(m[0]), worst[1].max(m[1])];
        }
    }
    // two rails a face of the 9 the blend makes: the 6 of a chamfer smooth at every joint, and one
    // more at each of the three joints it turns at (row PF7141); the merged faces' rails joined across the
    // removed Joins (on one curve with the faces' pcurves running on, where the loops are
    // not written again; the plane face's rails are one line each)
    assert_eq!(rails, 2 * (6 + 3), "rails");
    // the rails are fitted to their stations within the resolution (4.6e-6 and 4.0e-6 off);
    // the volume above is held to 1e-5
    let zone = out.resolution().zone().mm();
    assert!(worst.iter().all(|w| *w <= zone), "{worst:?}");
}

/// Faces, edges with a curve, vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [
        b.faces().count(),
        b.edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
            .count(),
        b.vertices().count(),
    ]
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
