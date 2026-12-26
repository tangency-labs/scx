// Written for solidcorex. Apache-2.0.
//! Law rounds at a turn (row `PF712`): two rounds at a vertex of a 10 mm block whose third
//! edge stays sharp mitre each other, as the pin's two-fillet mitre does for its variable
//! rounds.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::rolling_corner::RollingBallWhy;
use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerAt, CornerChoice, EdgeLaw, FillError, InsertError, Size,
    blend, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block() -> Brep {
    made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

/// The edge whose middle is `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - p).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The vertex at `p`.
fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - p).length() < 1e-9)
        .unwrap()
        .id()
}

fn removed(before: &Brep, after: &Brep) -> f64 {
    let [a, b] = [before, after].map(|x| {
        volume(
            x,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    });
    a - b
}

fn class(body: &Brep) -> Class {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(body, &mut cx, Scope::Import).unwrap();
    let _ = scx_check::contract(body, &mut cx, Contacts::Refused);
    report.class
}

/// The rolling-ball law `values` from `from`, or one radius where it is constant.
fn sized(values: [f64; 2], from: VertexId, round: LawRound) -> Size {
    Size::law(EdgeLaw::new(Measure::Radius, round, &values.map(mm), from).unwrap())
}

/// The block's vertex `(0, 0, 10)` and its three edges there: along x, along y, down z.
fn corner(body: &Brep) -> (VertexId, [EdgeId; 3]) {
    let v0 = vertex_at(body, Point3::new(0.0, 0.0, 10.0));
    let edges = [(5.0, 0.0, 10.0), (0.0, 5.0, 10.0), (0.0, 0.0, 5.0)]
        .map(|(x, y, z)| edge_at(body, Point3::new(x, y, z)));
    (v0, edges)
}

/// The block with the edges along x and y from `(0, 0, 10)` rounded by `laws` from that
/// vertex (and the edge down z by the third, if given).
fn rounded(laws: &[[f64; 2]], round: LawRound) -> (Brep, Result<Blended, InsertError>) {
    let body = block();
    let (v0, edges) = corner(&body);
    let asks: Vec<BlendAsk> = laws
        .iter()
        .zip(edges)
        .map(|(&l, e)| BlendAsk {
            edges: vec![e],
            size: sized(l, v0, round),
            section: Section::Circle,
        })
        .collect();
    let out = run(&body, &asks);
    (body, out)
}

/// Two rolling-ball laws at a turn are mitred where their cones cross, as the pin's
/// two-fillet mitre meets its variable fillets: a solid of the block's six faces and the two
/// rounds, removing the pin's volume (its rounds are B-spline and procedural fillet
/// surfaces, here the exact cones; held to 1e-4 relative, as SolidCraft holds the pin's
/// variable rounds). A round that runs to zero at the vertex ends on it, beside a round of
/// some width there (the side turn: their rails reach the sharp edge apart).
#[test]
fn rolling_ball_laws_at_a_turn_mitre_as_the_pin_does() {
    // (laws along x and y from the vertex, the pin's volume removed: its
    // `FilletSession::prepare_variable_radius_edges` with `FilletLaw::linear`, all fixes)
    for (laws, pin) in [
        ([[1.0, 2.0], [1.0, 2.0]], 9.878_564_574),
        ([[2.0, 1.0], [2.0, 1.0]], 9.272_291_350),
        ([[1.0, 2.0], [2.0, 3.0]], 18.255_038_582),
        ([[0.0, 2.0], [1.0, 2.0]], 7.813_919_401),
        ([[0.0, 2.0], [2.0, 2.0]], 11.397_499_941),
        ([[0.0, 2.0], [1.0, 1.0]], 4.969_011_295),
        ([[1.0, 1.0], [1.0, 1.0]], 4.196_166_392),
    ] {
        let (body, out) = rounded(&laws, LawRound::RollingBall);
        let out = out.unwrap_or_else(|e| panic!("{laws:?}: {e:?}")).done.body;
        assert_eq!(class(&out), Class::Solid, "{laws:?}");
        assert_eq!(out.faces().count(), 8, "{laws:?}");
        let got = removed(&body, &out);
        assert!(
            (got - pin).abs() <= 1e-4 * pin,
            "{laws:?}: removed {got}, the pin {pin}"
        );
    }
}

/// The cross-section round of the same laws (scx's own round, a circle of the law's radius
/// in each plane across the edge, and a little larger than the ball's) mitres as two nets met
/// by their intersection, whether its side rails leave the sharp edge at one point or apart
/// (row `PF6661`: the deeper round's then cut by the other's side face). A zero end is refused
/// by the law before any trace (`size_law_not_positive`, as beside the radius).
///
/// The volumes are the integral over the top face of the deeper of the two rounds' cuts, apart
/// from the kernel: `(x, y)` from the vertex, the round along x cuts to the depth
/// `a - sqrt(a^2 - (a - y)^2)` where `y < a = a(x)`, the round along y to the same of `b(y)`
/// and `x` (Gauss, settled to 1e-9; the same integral of the balls' cones gives the pin's
/// figures above to every digit).
#[test]
fn cross_section_laws_at_a_turn_mitre_as_their_union() {
    for (laws, want) in [
        ([[1.0, 2.0], [1.0, 2.0]], 9.910_933_970),
        ([[2.0, 1.0], [2.0, 1.0]], 9.301_825_427),
        ([[1.0, 2.0], [2.0, 3.0]], 18.314_741_794),
    ] {
        let (body, out) = rounded(&laws, LawRound::CrossSection);
        let out = out.unwrap_or_else(|e| panic!("{laws:?}: {e:?}")).done.body;
        assert_eq!(class(&out), Class::Solid, "{laws:?}");
        assert_eq!(out.faces().count(), 8, "{laws:?}");
        let got = removed(&body, &out);
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "{laws:?}: removed {got}, the integral {want}"
        );
    }
    for (laws, name) in [
        ([[0.0, 2.0], [1.0, 2.0]], "trace_size"),
        ([[0.0, 2.0], [2.0, 2.0]], "trace_size"),
    ] {
        let (_, out) = rounded(&laws, LawRound::CrossSection);
        let err = out.unwrap_err();
        assert_eq!(err.name(), name, "{laws:?}: {err:?}");
    }
}

/// Three constant rolling-ball laws at the block's corner are three rounds of radius 1
/// (`Size::law` reads a constant radius law as its radius, row `PF1244`), so they meet in the
/// radius's corner: the same body as the three radius asks, a solid of the block's six faces,
/// the three rounds and the corner's ball. The pin builds them with its Coons patch
/// (`MakeAnalyticCornerSurface` returns false for a variable-radius solver; 10 faces,
/// removing 6.291339894); the ball's corner removes the closed form
/// `3 (10 - 1)(1 - pi/4) + 1 - pi/6` (each round's section `1 - pi/4` along the 9 mm past the
/// corner's cube, and the unit cube less its ball's eighth), about 0.3% less.
#[test]
fn three_constant_laws_at_a_corner_are_the_radius_corner() {
    let (body, out) = rounded(&[[1.0, 1.0]; 3], LawRound::RollingBall);
    let out = out.unwrap().done.body;
    let (_, by_radius) = {
        let body = block();
        let (_, edges) = corner(&body);
        let asks: Vec<BlendAsk> = edges
            .iter()
            .map(|&e| BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            })
            .collect();
        let out = run(&body, &asks);
        (body, out)
    };
    let by_radius = by_radius.unwrap().done.body;
    assert_eq!(class(&out), Class::Solid);
    assert_eq!(out.faces().count(), by_radius.faces().count());
    let [got, radius] = [&out, &by_radius].map(|b| removed(&body, b));
    assert!((got - radius).abs() <= 1e-9 * radius, "{got} {radius}");
    let pi = core::f64::consts::PI;
    let ball = 27.0 * (1.0 - pi / 4.0) + 1.0 - pi / 6.0;
    assert!(
        (got - ball).abs() <= 1e-6 * ball,
        "removed {got}, the ball corner {ball}"
    );
}

/// A zero end beside two rounds of some width at the corner is refused by the law before
/// any trace (`trace_size`, the law not positive), as the pin refuses it (`NoCenterLineTraced`).
#[test]
fn a_zero_end_beside_two_law_rounds_at_a_corner_is_refused_by_name() {
    let (_, out) = rounded(&[[0.0, 2.0], [1.0, 2.0], [1.0, 2.0]], LawRound::RollingBall);
    let err = out.unwrap_err();
    assert_eq!(err.name(), "trace_size", "{err:?}");
}

/// The volume three rolling-ball laws `laws` (along x, y and down z from the block's corner
/// `(0, 0, 10)`, each linear from the vertex) take from the corner when they end on one ball
/// of radius `big` (the truth for `three_variable_laws_ending_on_one_ball_are_its_sphere`,
/// independent of the blend): a point of the block is removed where it lies in a round's
/// box between its edge and its rails at its own station past the ball (or in the ball's
/// cube at the corner) and in none of the balls past the corner's stations nor the corner
/// ball. Round `i`'s ball at `t` along its edge has centre on the spine
/// `t e_i + r(t) (f_i + g_i)` from the vertex, `f_i`, `g_i` its supports' inward normals, radius `r(t)`; past
/// the station `big` the squared distance less `r^2` is a quadratic in `t`, so whether any
/// ball of the round holds a point is its least over `[big, 10]`, in closed form. Midpoint
/// rule on cells of `h`.
fn corner_truth(laws: &[[f64; 2]; 3], big: f64, h: f64) -> f64 {
    // (edge direction, the supports' inward normals) for x, y and down z, from (0, 0, 10)
    let frames: [([f64; 3], [f64; 3], [f64; 3]); 3] = [
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]),
        ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]),
        ([0.0, 0.0, -1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ];
    let reach = laws.iter().flatten().fold(big, |m, &r| m.max(r));
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let n = (10.0 / h).round() as usize;
    let mut cells = 0usize;
    let covered = |p: [f64; 3], i: usize| -> bool {
        let (e, f, g) = frames[i];
        let [a, b] = laws[i];
        let k = (b - a) / 10.0;
        // centre(t) = t e + (a + k t)(f + g), radius a + k t
        let fg = [f[0] + g[0], f[1] + g[1], f[2] + g[2]];
        let d = [e[0] + k * fg[0], e[1] + k * fg[1], e[2] + k * fg[2]];
        let w = [p[0] - a * fg[0], p[1] - a * fg[1], p[2] - a * fg[2]];
        // |w - t d|^2 - (a + k t)^2 = A t^2 + B t + C
        let qa = dot(d, d) - k * k;
        let qb = -2.0 * dot(w, d) - 2.0 * a * k;
        let qc = dot(w, w) - a * a;
        let q = |t: f64| (qa * t + qb) * t + qc;
        let mut least = q(big).min(q(10.0));
        if qa > 0.0 {
            let t = -qb / (2.0 * qa);
            if t > big && t < 10.0 {
                least = least.min(q(t));
            }
        }
        least < 0.0
    };
    for ix in 0..n {
        let x = (ix as f64 + 0.5) * h;
        for iy in 0..n {
            let y = (iy as f64 + 0.5) * h;
            if x > reach && y > reach {
                continue;
            }
            for iz in 0..n {
                let depth = (iz as f64 + 0.5) * h;
                if (x > reach || y > reach) && depth > reach {
                    continue;
                }
                // in a round's box past the ball, or the corner cube
                let r = |i: usize, t: f64| laws[i][0] + (laws[i][1] - laws[i][0]) * t / 10.0;
                let boxed = (x >= big && y < r(0, x) && depth < r(0, x))
                    || (y >= big && x < r(1, y) && depth < r(1, y))
                    || (depth >= big && x < r(2, depth) && y < r(2, depth))
                    || (x < big && y < big && depth < big);
                if !boxed {
                    continue;
                }
                // from the vertex
                let p = [x, y, -depth];
                let in_corner = {
                    let c = [big - x, big - y, big - depth];
                    dot(c, c) < big * big
                };
                if in_corner || (0..3).any(|i| covered(p, i)) {
                    continue;
                }
                cells += 1;
            }
        }
    }
    cells as f64 * h * h * h
}

/// Three rolling-ball laws at the block's corner that end on one ball (row `PF1244`, ruled
/// 12-06: each round keeps the law as asked up to its trim): the laws `[1, 2]` meet a ball of
/// radius `10/9` (`r(t) = 1 + t/10 = t`) and `[2, 1]` one of `20/11`, each cone touching its
/// sphere along a parallel; `[1, 6], [1, 6]` beside a constant `2` meet the ball of radius 2,
/// the constant round's cylinder touching it along a circle (the pin, holding the vertex
/// radii 1, 1, 2, removes 53.103340948 with a Coons patch). A solid of the block's six faces, the three cones and the
/// sphere, removing the truth ([`corner_truth`], a point quadrature of the asked laws' balls
/// independent of the blend; its midpoint rule on cells of 0.01 mm falls short by about
/// 4e-4 relative and converges on the blend's figure, held here to 1e-3). The pin
/// (`prepare_variable_radius_edges`, all fixes) holds each law at its vertex value at the
/// corner, stretches it over the trimmed round and fills the corner with a Coons patch
/// (10 faces, removing 13.973521539 and 15.873364064;
/// `bug:variable-law-corner-stretched-law`). Laws whose end balls differ take that patch on
/// the asked laws (`three_variable_laws_with_end_balls_apart_meet_a_coons_corner`) where one
/// round ends on both its crossings; `[1, 2], [2, 1], [1.5, 1.5]`, whose rounds each end on one
/// crossing, takes the n-sided fill (the pin refuses it,
/// `law_corners_with_rails_apart_on_two_faces_take_the_n_sided_fill`).
#[test]
fn three_variable_laws_ending_on_one_ball_are_its_sphere() {
    for (laws, big) in [
        ([[1.0, 2.0]; 3], 10.0 / 9.0),
        ([[2.0, 1.0]; 3], 20.0 / 11.0),
        // a constant radius beside two laws (its round a cylinder): `1 + t/2 = 2` at 2
        ([[1.0, 6.0], [1.0, 6.0], [2.0, 2.0]], 2.0),
    ] {
        let (body, out) = rounded(&laws, LawRound::RollingBall);
        let out = out.unwrap_or_else(|e| panic!("{laws:?}: {e:?}")).done.body;
        assert_eq!(class(&out), Class::Solid, "{laws:?}");
        assert_eq!(out.faces().count(), 10, "{laws:?}");
        let spheres = out
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(s) if (s.radius().mm() - big).abs() < 1e-9))
            .count();
        assert_eq!(spheres, 1, "{laws:?}");
        let got = removed(&body, &out);
        let truth = corner_truth(&laws, big, 0.01);
        assert!(
            got >= truth && got - truth <= 1e-3 * truth,
            "{laws:?}: removed {got}, the truth {truth}"
        );
    }
}

/// Bounds on the volume three rolling-ball laws `laws` (as [`corner_truth`]'s) take from the
/// corner when each round `i` ends at the station `ends[i]` along its edge, on its cone's
/// parallel there (the plane `(p - c) . c' = -r r'` of its ball at the station), and a corner
/// face fills the zone short of all three parallels (independent of the blend). Past its
/// parallel a point is removed where it lies in the round's box between its edge and its
/// rails at its own station and no ball of the round past its end holds it (both bounds);
/// a point of the zone counts only in the upper bound (the corner face decides it).
/// Midpoint rule on cells of `h`; returns (lower, upper).
fn apart_bounds(laws: &[[f64; 2]; 3], ends: [f64; 3], h: f64) -> (f64, f64) {
    let frames: [([f64; 3], [f64; 3], [f64; 3]); 3] = [
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]),
        ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]),
        ([0.0, 0.0, -1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ];
    let reach = laws.iter().flatten().fold(0.0f64, |m, &r| m.max(r)) + 0.5;
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let n = (10.0 / h).round() as usize;
    let (mut sure, mut maybe) = (0usize, 0usize);
    // round i's centre line: its point and direction at `t`, and its radius and slope
    let spine = |i: usize, t: f64| {
        let (e, f, g) = frames[i];
        let [a, b] = laws[i];
        let k = (b - a) / 10.0;
        let r = a + k * t;
        let fg = [f[0] + g[0], f[1] + g[1], f[2] + g[2]];
        let c = [
            t * e[0] + r * fg[0],
            t * e[1] + r * fg[1],
            t * e[2] + r * fg[2],
        ];
        let d = [e[0] + k * fg[0], e[1] + k * fg[1], e[2] + k * fg[2]];
        (c, d, r, k)
    };
    let beyond = |p: [f64; 3], i: usize| {
        let (c, d, r, k) = spine(i, ends[i]);
        dot([p[0] - c[0], p[1] - c[1], p[2] - c[2]], d) + r * k > 0.0
    };
    let covered = |p: [f64; 3], i: usize| -> bool {
        let (e, f, g) = frames[i];
        let [a, b] = laws[i];
        let k = (b - a) / 10.0;
        let fg = [f[0] + g[0], f[1] + g[1], f[2] + g[2]];
        let d = [e[0] + k * fg[0], e[1] + k * fg[1], e[2] + k * fg[2]];
        let w = [p[0] - a * fg[0], p[1] - a * fg[1], p[2] - a * fg[2]];
        let qa = dot(d, d) - k * k;
        let qb = -2.0 * dot(w, d) - 2.0 * a * k;
        let qc = dot(w, w) - a * a;
        let q = |t: f64| (qa * t + qb) * t + qc;
        let mut least = q(ends[i]).min(q(10.0));
        if qa > 0.0 {
            let t = -qb / (2.0 * qa);
            if t > ends[i] && t < 10.0 {
                least = least.min(q(t));
            }
        }
        least < 0.0
    };
    let r = |i: usize, t: f64| laws[i][0] + (laws[i][1] - laws[i][0]) * t / 10.0;
    for ix in 0..n {
        let x = (ix as f64 + 0.5) * h;
        for iy in 0..n {
            let y = (iy as f64 + 0.5) * h;
            if x > reach && y > reach {
                continue;
            }
            for iz in 0..n {
                let depth = (iz as f64 + 0.5) * h;
                if (x > reach || y > reach) && depth > reach {
                    continue;
                }
                let p = [x, y, -depth];
                let past = [beyond(p, 0), beyond(p, 1), beyond(p, 2)];
                if past.iter().all(|&b| !b) {
                    maybe += 1;
                    continue;
                }
                let boxed = [
                    y < r(0, x) && depth < r(0, x),
                    x < r(1, y) && depth < r(1, y),
                    x < r(2, depth) && y < r(2, depth),
                ];
                if (0..3).any(|i| past[i] && boxed[i] && !covered(p, i)) {
                    sure += 1;
                }
            }
        }
    }
    let cell = h * h * h;
    (sure as f64 * cell, (sure + maybe) as f64 * cell)
}

/// The largest angle (radians) between the normals of the two faces along every edge of
/// `body` between a NURBS face and a face of another kind, read at 15 stations inside each.
fn largest_seam_angle(body: &Brep) -> f64 {
    let mut largest = 0.0f64;
    for e in body.edges() {
        let faces: Vec<_> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.record().edge == e.id()))
            .map(|f| f.surface().clone())
            .collect();
        let [s0, s1] = faces.as_slice() else { continue };
        let nurbs = |s: &Surface| matches!(s, Surface::Nurbs(_));
        if nurbs(s0) == nurbs(s1) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for k in 1..16 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 16.0;
            let p = curve.point(t);
            let normal = |s: &Surface| {
                let foot = s
                    .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                let uv = foot.foot().at;
                s.normal(uv, [Approach::Above; 2]).unwrap().as_vec()
            };
            let (n0, n1) = (normal(s0), normal(s1));
            let angle = scx_num::fmath::atan2(n0.cross(n1).length(), n0.dot(n1).abs());
            largest = largest.max(angle);
        }
    }
    largest
}

/// Three rolling-ball laws at the block's corner whose end balls differ (row `PF1244`, ruled
/// 12-06): first `[1, 2]` along x and y, `[2, 3]` down z, each kept as asked. The down round's
/// rails cross the others' on the side faces at the same station (`1.2121`, depth), the
/// others end there (`2.1212`), past their own crossing on the top face (`1.1111`), so the
/// corner is the pin's four-sided Coons patch: the three rounds' parallel arcs and, on the
/// top, the parabola from rail end to rail end through the rails' crossing (the pin's
/// rail-rail interpolation). A solid of the block's six faces, the three cones and the patch
/// (10 faces, as the pin's). The patch is not unique, so its volume is held between bounds
/// independent of the blend ([`apart_bounds`]: the asked laws' rounds exactly, the corner's
/// box free), and it meets its neighbours G1 to WR-547's fit (within a degree). The pin
/// removes 21.668875594 (it stretches each law over its trimmed round,
/// `bug:variable-law-corner-stretched-law`).
#[test]
fn three_variable_laws_with_end_balls_apart_meet_a_coons_corner() {
    // (laws, each round's end station from the layout): the case above; then a constant
    // radius beside laws (row `PF1244`: a constant law is read as its radius, its round the
    // cone of slope 0, a cylinder), once as `K` (it ends on both crossings, 2.0 down z) and
    // once as `A` and `B` (2.425 along y and down z). The pin removes 44.634588580 and
    // 20.274171472 (vertex radii held).
    for (laws, ends) in [
        (
            [[1.0, 2.0], [1.0, 2.0], [2.0, 3.0]],
            [2.1 / 0.99, 2.1 / 0.99, 1.2 / 0.99],
        ),
        ([[1.0, 5.0], [1.0, 5.0], [2.5, 2.5]], [2.5, 2.5, 2.0]),
        ([[2.5, 2.0], [1.5, 1.5], [1.5, 1.5]], [1.5, 2.425, 2.425]),
    ] {
        let (body, out) = rounded(&laws, LawRound::RollingBall);
        let out = out.unwrap_or_else(|e| panic!("{laws:?}: {e:?}")).done.body;
        assert_eq!(class(&out), Class::Solid, "{laws:?}");
        assert_eq!(out.faces().count(), 10, "{laws:?}");
        let nurbs = out
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .count();
        assert_eq!(nurbs, 1, "{laws:?}");
        let got = removed(&body, &out);
        let (lower, upper) = apart_bounds(&laws, ends, 0.01);
        let angle = largest_seam_angle(&out);
        assert!(
            got >= lower && got <= upper,
            "{laws:?}: removed {got}, bounds {lower}..{upper}"
        );
        assert!(
            angle.to_degrees() <= 1.0,
            "{laws:?}: {} degrees",
            angle.to_degrees()
        );
    }
}

/// Every rail of the rounds (an edge between a cone or cylinder and one of the block's
/// planes near the corner) lies, at sampled points, on its support at the asked law's radius
/// from its edge: a point `p` on the top `z = 10` or a side `x = 0`, `y = 0` is, for some leg
/// `i` with that support, `r_i(s)` from leg `i`'s edge line at its station `s` (the block's
/// faces are square, so the foot is `r` from the edge). The number of points read.
fn rails_at_law(body: &Brep, laws: &[[f64; 2]; 3]) -> usize {
    // each leg: its direction from (0, 0, 10) and its supports' tests
    let dirs = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]];
    let mut n = 0;
    for e in body.edges() {
        let kinds: Vec<bool> = e
            .fins()
            .filter_map(|f| body.face(f.face))
            .map(|f| matches!(f.surface(), Surface::Cone(_) | Surface::Cylinder(_)))
            .collect();
        let planes = e
            .fins()
            .filter_map(|f| body.face(f.face))
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .count();
        if kinds.iter().filter(|&&k| k).count() != 1 || planes != 1 {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        // only on the supports (the top and the sides through the corner), not the far ends
        let m = curve.point(interval.mid());
        if !((m.z - 10.0).abs() < 1e-9 || m.x.abs() < 1e-9 || m.y.abs() < 1e-9) {
            continue;
        }
        for k in 0..=8 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
            let p = curve.point(t);
            let q = [p.x, p.y, p.z - 10.0];
            let fits = (0..3).any(|i| {
                let d = dirs[i];
                let s = q[0] * d[0] + q[1] * d[1] + q[2] * d[2];
                let off = [q[0] - s * d[0], q[1] - s * d[1], q[2] - s * d[2]];
                let dist = (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]).sqrt();
                let r = laws[i][0] + (laws[i][1] - laws[i][0]) * s / 10.0;
                s > 0.0 && s <= 10.0 + 1e-9 && (dist - r).abs() <= 1e-7
            });
            assert!(fits, "rail point {p:?} is at no leg's asked radius");
            n += 1;
        }
    }
    n
}

/// Each round's end station for three rolling-ball laws `laws` at the block's corner (as
/// [`corner_truth`]'s): the farther of its rails' crossings with the other two on their
/// shared faces. On a face square to both edges the feet are `(s, r_i(s))` and `(r_j(t), t)`
/// in the face's edge coordinates, so the crossing is `s = r_j(t)`, `t = r_i(s)`: with
/// `r = a + k s`, `s = (a_j + k_j a_i) / (1 - k_i k_j)`. Independent of the blend.
fn law_ends(laws: &[[f64; 2]; 3]) -> [f64; 3] {
    let k = laws.map(|[a, b]| (b - a) / 10.0);
    let at = |i: usize, j: usize| (laws[j][0] + k[j] * laws[i][0]) / (1.0 - k[i] * k[j]);
    [
        at(0, 1).max(at(0, 2)),
        at(1, 0).max(at(1, 2)),
        at(2, 0).max(at(2, 1)),
    ]
}

/// Three rolling-ball laws at the block's corner whose rails end apart on two or three faces
/// (row `PF1244` (b), ruled 12-07), each round ending at its parallel through the farther of
/// its crossings ([`law_ends`]):
///
/// - `[1, 1.5]` along x, `[1, 2]` along y, `[1.5, 2.5]` down z (ends 1.6080, 1.6162, 1.1616):
///   on the top both rails pass their crossing (the parabola), on the side y = 0 the down
///   round's rail ends at its crossing and the x round's past it (the rail-rail cubic, tangent
///   to both rails: a convex corner where it leaves the crossing), on the side x = 0 both end
///   at their crossing (no side): a five-sided hole. The pin builds it with its laws
///   stretched (`bug:variable-law-corner-stretched-law`, 15.921412613 removed), so the
///   volume is held to the asked laws' bounds, not the pin's.
/// - `[1, 2]`, `[2, 1]`, `[1.5, 1.5]`: each round ends on one crossing, a hole of five or six
///   sides; the pin refuses it (`ExecutiveStepFailed`, probed 12-07), so it is built beyond
///   the pin and held to the same truth.
///
/// Each is filled by the n-sided patch tangent to the three cones and the faces: a solid
/// whose rails are at the asked radii, removing a volume within [`apart_bounds`], and every
/// edge of the fill proved G1 by `scx_bodyq::continuity`.
#[test]
fn law_corners_with_rails_apart_on_two_faces_take_the_n_sided_fill() {
    for laws in [
        [[1.0, 1.5], [1.0, 2.0], [1.5, 2.5]],
        [[1.0, 2.0], [2.0, 1.0], [1.5, 1.5]],
    ] {
        let ends = law_ends(&laws);
        let (body, out) = rounded(&laws, LawRound::RollingBall);
        let got = out.unwrap_or_else(|e| panic!("{laws:?}: {e:?}"));
        let out = &got.done.body;
        assert_eq!(class(out), Class::Solid, "{laws:?}");
        let removed = removed(&body, out);
        let (lower, upper) = apart_bounds(&laws, ends, 0.01);
        eprintln!(
            "{laws:?}: ends {ends:?} faces {} removed {removed} bounds {lower}..{upper} angle {}",
            out.faces().count(),
            largest_seam_angle(out).to_degrees()
        );
        assert!(
            removed >= lower && removed <= upper,
            "{laws:?}: removed {removed}, bounds {lower}..{upper}"
        );
        assert!(rails_at_law(out, &laws) >= 6 * 9, "{laws:?}");
        // every edge of the fill is proved G1 (and the fill claims no more)
        let fill: Vec<_> = got.fills()[0].faces().to_vec();
        assert!((5..=6).contains(&fill.len()), "{laws:?}: one quad a side");
        let tol = scx_bodyq::ContinuityTolerances {
            gap: mm(1e-6),
            angle: scx_make::G1_ANGLE,
            curvature: 1e-6,
            curvature_rate: 1e-6,
            curvature_accel: 1e-6,
        };
        for e in out.edges() {
            if matches!(e.shape(), EdgeShape::Collapsed)
                || !e.fins().any(|f| fill.contains(&f.face))
            {
                continue;
            }
            let c = scx_bodyq::continuity(
                out,
                e.id(),
                &tol,
                &mut Budget::new(10_000_000),
                &Stop::new(),
            )
            .unwrap();
            assert!(
                c.proved >= Some(scx_bodyq::Order::G1),
                "{laws:?} {}: {c:?}",
                e.id()
            );
        }
    }
}

/// `rounded` under the corner style `opts`.
fn rounded_with(laws: &[[f64; 2]], opts: &BlendOptions) -> (Brep, Result<Blended, InsertError>) {
    let body = block();
    let (v0, edges) = corner(&body);
    let asks: Vec<BlendAsk> = laws
        .iter()
        .zip(edges)
        .map(|(&l, e)| BlendAsk {
            edges: vec![e],
            size: sized(l, v0, LawRound::RollingBall),
            section: Section::Circle,
        })
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(&body, &asks, opts, &mut cx);
    (body, out)
}

/// The rolling ball asked of the whole blend, and picked at the corner's vertex under Auto.
fn rolling_both(body: &Brep) -> [BlendOptions; 2] {
    let (v0, _) = corner(body);
    [
        BlendOptions {
            corner: CornerChoice::RollingBall,
            ..BlendOptions::default()
        },
        BlendOptions {
            corner_at: vec![CornerAt {
                vertex: v0,
                corner: CornerChoice::RollingBall,
            }],
            ..BlendOptions::default()
        },
    ]
}

/// t2 1218zz (row `PF5553`): three rolling-ball laws ending on one common ball are that
/// ball's sphere, so the rolling ball asked of the corner builds Auto's corner (10 faces, no
/// fill, the one sphere), though the laws' sizes differ along the edges. Laws ending on
/// different balls (Auto's Coons patch, and its n-sided fill) are refused by name, unequal
/// radii.
#[test]
fn the_rolling_ball_takes_laws_ending_on_one_ball() {
    for (laws, big) in [
        ([[1.0, 2.0]; 3], 10.0 / 9.0),
        ([[2.0, 1.0]; 3], 20.0 / 11.0),
        ([[1.0, 6.0], [1.0, 6.0], [2.0, 2.0]], 2.0),
    ] {
        let body = block();
        for (i, opts) in rolling_both(&body).iter().enumerate() {
            let (_, out) = rounded_with(&laws, opts);
            let out = out.unwrap_or_else(|e| panic!("{laws:?} {i}: {e:?}"));
            assert!(out.fills().is_empty(), "{laws:?} {i}");
            let out = out.done.body;
            assert_eq!(class(&out), Class::Solid, "{laws:?} {i}");
            assert_eq!(out.faces().count(), 10, "{laws:?} {i}");
            let spheres = out
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Sphere(s) if (s.radius().mm() - big).abs() < 1e-9))
                .count();
            assert_eq!(spheres, 1, "{laws:?} {i}");
        }
    }
    for laws in [
        [[1.0, 2.0], [1.0, 2.0], [2.0, 3.0]],
        [[1.0, 2.0], [2.0, 1.0], [1.5, 1.5]],
    ] {
        let body = block();
        for (i, opts) in rolling_both(&body).iter().enumerate() {
            match rounded_with(&laws, opts).1 {
                Err(InsertError::Fill {
                    cause: FillError::RollingBall { why, .. },
                    ..
                }) => assert_eq!(why, RollingBallWhy::UnequalRadii, "{laws:?} {i}"),
                other => panic!("{laws:?} {i}: {other:?}"),
            }
        }
    }
}

/// How the block's faces are written in the turns on nets below.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Written {
    /// Planes.
    Planes,
    /// Each face its exact NURBS image, degree 1 each way ([`scx_bodyq::nurbs_twin`]).
    Nets,
    /// The same images raised to degree 3 by 2, with a knot inserted each way: the same
    /// planes by other nets.
    Refined,
    /// The images, with the face at `z = 10` (`true`) or at `y = 0` bowed outward by 0.05 at
    /// its middle, its four edges kept: a support that is no plane.
    Bowed(bool),
}

/// The block with its faces so written.
fn written(how: Written) -> Brep {
    let body = block();
    if how == Written::Planes {
        return body;
    }
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let faces: Vec<_> = twin.faces().map(scx_brep::Face::id).collect();
    let mut draft = twin.edit();
    for id in faces {
        let Surface::Nurbs(net) = &draft.face_mut(id).unwrap().surface else {
            panic!("a face of the twin is no net");
        };
        let net = NurbsSurface::clone(net);
        let mid = net.domain().mid();
        let at = net.point([mid.x, mid.y], [Approach::Above; 2]).unwrap();
        let new = match how {
            Written::Refined => net
                .elevate(ParamAxis::U, 2)
                .and_then(|n| n.elevate(ParamAxis::V, 1))
                .and_then(|n| n.insert_knot(ParamAxis::U, mid.x, 1))
                .and_then(|n| n.insert_knot(ParamAxis::V, mid.y, 1))
                .unwrap(),
            Written::Bowed(top) if at[if top { 2 } else { 1 }] == if top { 10.0 } else { 0.0 } => {
                let net = net
                    .elevate(ParamAxis::U, 1)
                    .and_then(|n| n.elevate(ParamAxis::V, 1))
                    .unwrap();
                let mut points = net.points().clone();
                // the middle one of 3 by 3, which weighs 1/4 at the middle
                let p = &mut points.row_mut(1).unwrap()[1];
                if top {
                    p[2] += 0.2;
                } else {
                    p[1] -= 0.2;
                }
                net.with_points(points).unwrap()
            }
            _ => continue,
        };
        draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(new));
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The turn of `laws` on the block so `written`, no face promoted to its plane, in `proofs`.
fn turned(
    how: Written,
    laws: [[f64; 2]; 2],
    round: LawRound,
    proofs: Proofs,
) -> (Brep, Result<Blended, InsertError>) {
    let body = written(how);
    let (v0, edges) = corner(&body);
    let asks: Vec<BlendAsk> = laws
        .iter()
        .zip(edges)
        .map(|(&l, e)| BlendAsk {
            edges: vec![e],
            size: sized(l, v0, round),
            section: Section::Circle,
        })
        .collect();
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx);
    (body, out)
}

/// Two laws at a turn of a block whose faces are NURBS nets mitre as they do on its planes
/// (row `PF6661`): a net is not read as the plane it happens to be, so the rounds are nets, the
/// balls' of their touch circles, met by their intersection. The volumes are the integrals of
/// [`cross_section_laws_at_a_turn_mitre_as_their_union`] and, for the balls, of their cones
/// (`a + k^2 y - sqrt(2 (1 + k^2) a y - (1 - k^4) y^2)` deep, `k` the law's slope), which the
/// pin's figures on planes agree with to every digit.
#[test]
fn laws_at_a_turn_of_nets_mitre_as_on_planes() {
    for (laws, round, want) in [
        (
            [[1.0, 2.0], [1.0, 2.0]],
            LawRound::RollingBall,
            9.878_564_574,
        ),
        (
            [[2.0, 1.0], [2.0, 1.0]],
            LawRound::RollingBall,
            9.272_291_350,
        ),
        (
            [[1.0, 2.0], [2.0, 2.0]],
            LawRound::RollingBall,
            13.297_424_864,
        ),
        (
            [[1.0, 2.0], [1.0, 2.0]],
            LawRound::CrossSection,
            9.910_933_970,
        ),
        (
            [[1.0, 2.0], [2.0, 2.0]],
            LawRound::CrossSection,
            13.313_118_843,
        ),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (body, out) = turned(Written::Nets, laws, round, proofs);
            let out = out
                .unwrap_or_else(|e| panic!("{laws:?} {round:?} {proofs:?}: {e:?}"))
                .done
                .body;
            assert_eq!(class(&out), Class::Solid, "{laws:?} {round:?} {proofs:?}");
            assert_eq!(out.faces().count(), 8, "{laws:?} {round:?} {proofs:?}");
            let got = removed(&body, &out);
            assert!(
                (got - want).abs() <= 1e-5 * want,
                "{laws:?} {round:?} {proofs:?}: removed {got}, the integral {want}"
            );
        }
    }
}

/// The same turns of balls on the block's planes written by finer nets, and with the top face
/// bowed off its plane (row `PF6661`): a knot line the rails cross, an inserted knot or a face's
/// old rim past which its net is ruled on, is no fold of the balls. The refined nets are the
/// same planes, so the volumes are the integrals above. The bowed top's are the same integral
/// with each ball's centre solved off the bowed face (`z = 10 + 0.8 u (1 - u) v (1 - v)`,
/// `x = 10 u`, `y = 10 v`) and the cut at a point the drop to the highest ball over it (Gauss,
/// settled to 1e-9; with no bow it gives 9.878564574 again).
#[test]
fn a_knot_line_under_a_law_round_is_no_fold() {
    for (how, laws, want) in [
        (Written::Refined, [[1.0, 2.0], [1.0, 2.0]], 9.878_564_574),
        (Written::Refined, [[2.0, 1.0], [2.0, 1.0]], 9.272_291_350),
        (
            Written::Bowed(true),
            [[1.0, 2.0], [1.0, 2.0]],
            9.636_116_628,
        ),
        (
            Written::Bowed(true),
            [[2.0, 1.0], [2.0, 1.0]],
            9.036_822_893,
        ),
    ] {
        let (body, out) = turned(how, laws, LawRound::RollingBall, Proofs::Sample);
        let out = out
            .unwrap_or_else(|e| panic!("{how:?} {laws:?}: {e:?}"))
            .done
            .body;
        assert_eq!(class(&out), Class::Solid, "{how:?} {laws:?}");
        assert_eq!(out.faces().count(), 8, "{how:?} {laws:?}");
        let got = removed(&body, &out);
        assert!(
            (got - want).abs() <= 1e-5 * want,
            "{how:?} {laws:?}: removed {got}, the integral {want}"
        );
    }
}

/// The mitre of two law rounds' nets under Sample is traced between two points, its pcurves
/// fitted on the two nets, and says how far they stand from it (row `PF6661`): the edge between
/// the rounds is recorded at no less than the most either use is seen to stand off it.
/// Before the distance was measured the turn of balls `[1, 2]` twice on nets recorded 3.4614e-6
/// under 3.7372e-6 seen, and `[4, 1]` twice on planes 4.8493e-6 under 4.8496e-6.
#[test]
fn a_sampled_mitre_of_two_laws_records_how_far_its_uses_stand() {
    let ball = LawRound::RollingBall;
    let across = LawRound::CrossSection;
    for (how, laws, round) in [
        (Written::Planes, [[1.0, 2.0], [1.0, 2.0]], across),
        (Written::Planes, [[2.0, 1.0], [2.0, 1.0]], across),
        (Written::Planes, [[4.0, 1.0], [4.0, 1.0]], across),
        (Written::Nets, [[1.0, 2.0], [1.0, 2.0]], ball),
        (Written::Nets, [[2.0, 1.0], [2.0, 1.0]], ball),
        (Written::Nets, [[1.0, 2.0], [2.0, 2.0]], ball),
    ] {
        let zone = Document::default().resolution().zone().mm();
        let (_, out) = turned(how, laws, round, Proofs::Sample);
        let out = out
            .unwrap_or_else(|e| panic!("{how:?} {laws:?}: {e:?}"))
            .done
            .body;
        assert_eq!(class(&out), Class::Solid, "{how:?} {laws:?}");
        let mut mitres = 0;
        for e in out.edges() {
            let uses: Vec<_> = e.uses().collect();
            let round = |s: &Surface| matches!(s, Surface::Procedural(_));
            if !uses.iter().all(|u| round(u.face().surface())) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a mitre is a curve");
            };
            mitres += 1;
            let recorded = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            for u in uses {
                let scx_brep::UseGeom::Pcurve { curve: image, .. } = u.geom() else {
                    panic!("a mitre's use has a curve");
                };
                let seen = (0..=1024)
                    .map(|k| {
                        let t = interval.min() + interval.length() * f64::from(k) / 1024.0;
                        (u.face().surface().point(image.point(t)) - curve.point(t)).length()
                    })
                    .fold(0.0, f64::max);
                // the evaluation's own rounding, on coordinates up to 10
                assert!(
                    seen <= recorded + 1e-13,
                    "{how:?} {laws:?}: a use stands {seen} off, {recorded} recorded, {:?}",
                    u.bound()
                );
                let held = u.bound().map_or(0.0, |r| r.acc.length().mm());
                assert!(
                    seen <= held.max(zone),
                    "{how:?} {laws:?}: a use stands {seen} off, {held} bound"
                );
            }
        }
        assert_eq!(mitres, 1, "{how:?} {laws:?}");
    }
}
