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

/// The miss of the closed form at point `p` of a rail: a foot on the wall lies `r` along
/// the wall's normal from a centre `r` off the profile, and a foot on the profile has `x`
/// where the ball `r` into the material there touches the wall. The wall's slot first.
fn miss_at(g: Groove, phi: f64, r: f64, p: Point3) -> [f64; 2] {
    let (s, c) = fmath::sin_cos(phi);
    let nw = Vec3::new(c, -s, 0.0);
    if nw.dot(p - Point3::ORIGIN).abs() < 1e-7 {
        let cen = p - nw * r;
        let (_, _, d) = nearest(g, Point2::new(cen.y, cen.z));
        [(d - r).abs(), 0.0]
    } else {
        let (foot, n, d) = nearest(g, Point2::new(p.y, p.z));
        let qy = foot.x + r * n.x;
        let xc = (-r + s * qy) / c;
        [0.0, d.max((p.x - xc).abs())]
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
        mm(1e-4),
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

/// Row `BL16u`: the ball of an equal chamfer 0.5 along the wall misses each convex round of
/// the groove block (it turns through `alpha` at radius 1), so the round's link runs with its
/// foot on the face across the round's far seam, the groove past the first round and the top
/// past the second, the whole length of the link, its feet the closed form's. Main refused
/// such a link as off its face from the start.
#[test]
fn a_link_whose_ball_misses_its_round_runs_on_the_neighbour_to_the_closed_form() {
    for alpha in [20.0, 12.0] {
        let (g, phi, body, edges, t) = groove_trace(alpha, 60.0, 0.5);
        let [_, r1, _, r2, _] = edges[..] else {
            panic!("{edges:?}");
        };
        let (wall, profile) = faces_of(&body, &edges);
        for (link, on) in [(r1, profile[2]), (r2, profile[4])] {
            let run = t.runs().iter().find(|r| r.edge() == link).unwrap();
            let mut faces = run.faces();
            faces.sort();
            let mut want = [on, wall];
            want.sort();
            assert_eq!(faces, want, "alpha {alpha}: link {link:?}");
            let m = miss(g, phi, 0.5, run, 200);
            assert!(
                m[0] < 1e-6 && m[1] < 1e-6,
                "alpha {alpha}: link {link:?} misses {m:?}"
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
    let (g, phi, body, edges, _) = groove_trace(20.0, 60.0, 0.5);
    let [s1, _, gr, _, _] = edges[..] else {
        panic!("{edges:?}");
    };
    let (wall, profile) = faces_of(&body, &edges);
    let ask = BlendAsk {
        edges: edges.clone(),
        size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
        section: Section::Chord,
    };
    let mut budget = Budget::new(100_000_000);
    let p = plan_across_seams(&body, &[ask], mm(1e-4), &mut budget, &Stop::new()).unwrap();
    assert!(p.overflows().is_empty(), "{:?}", p.overflows());
    assert!(p.on_neighbours());
    let got = faces(
        &body,
        &p,
        0,
        mm(1e-4),
        NetFit::Exact,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    for (link, over) in [
        (gr, [profile[2], profile[3], profile[4]]),
        (s1, [profile[0], profile[1], profile[2]]),
    ] {
        let mine: Vec<_> = got.iter().filter(|f| f.edge() == link).collect();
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
                    assert!(m[0] < 1e-6 && m[1] < 1e-6, "link {link:?} at {t}: {m:?}");
                }
            }
        }
    }
}

/// Rows `BL16u`, `PF2489`: the groove block's blend is built on the plan across seams. Each
/// link whose ball misses its round runs on the neighbour, and the roll-on pieces that roll on
/// again fill the wall's gaps end to end with the run's rails beside them. The pin builds it
/// (chamfer 0.5 on the five wall edges, alpha 20, phi 60): 15 faces, 35 edges, 22 vertices,
/// volume 545.563648 from 548.598494. The faces on one pair of supports share one net and
/// are one face (row PF2489). The first top's chamfer is a plane along all three of its
/// links (`Blend::exact`, row PF2540): one exact plane face, the pin's 15 faces (the pin's
/// face there is a B-spline). The body is Full-clean, and every point of a rail on
/// the wall or the profile is the closed form's ([`miss_at`]).
#[test]
fn the_groove_blocks_blend_builds_to_the_closed_form_as_the_pin() {
    let (g, phi, body, edges, _) = groove_trace(20.0, 60.0, 0.5);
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
    // the pin's [15, 35, 22]: its one fillet geometry per smooth sequence split by support
    // (row PF2489: scx's faces on one pair of supports share one net and merge across their
    // Joins); the first top's group is one exact plane (row PF2540)
    assert_eq!(counts(&out), [15, 35, 22]);
    let planes = |b: &Brep| {
        b.faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
            .count()
    };
    // the first top's group one plane face, and the second top's last run its own exact plane
    assert_eq!(
        planes(&out),
        planes(&body) + 2,
        "the tops' chamfers plane faces"
    );
    assert!((after - 545.563648).abs() < 1e-5, "{after}");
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
    // two rails a face of the 5 the blend makes, the merged faces' rails joined across the
    // removed Joins (on one curve with the faces' pcurves running on, where the loops are
    // not written again; the plane face's rails are one line each)
    assert_eq!(rails, 10, "rails");
    assert!(worst[0] < 1e-6 && worst[1] < 1e-6, "{worst:?}");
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
