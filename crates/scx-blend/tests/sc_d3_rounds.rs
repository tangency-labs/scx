// Written for solidcorex. Apache-2.0.
//! solidcore's round and chamfer tests of batch D3 (row PF5057) restated on
//! [`scx_blend::blend`]: drafted pockets and bosses, a cove channel and its mirror image, an
//! L plate's full round, a chain of lines and arcs just off tangent, a crease fading to
//! tangent, a chamfer rim crossing a flat face onto rounds, and a ray past a round. Each test
//! names its solidcore test and path.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, TurnChoice, blend_with};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment, Sense};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_taper::{Span, Taper};
use scx_testkit::relations::{self as rel, Map};

use crate::sc::{
    arc, block, chamfer, circle, cut, edge_at, extrude_in, extrude_xy, frame, line, mm, p2, rect,
    rel as relative, round, sound, union, vol, with_cx,
};

/// A round of `edges` at radius `r`.
fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// `asks` blended with the pin's `Turn::MitreFirst` (its own retry, a mitre before the
/// turns).
fn mitre_first(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, asks, &opts, cx).map(|d| d.done.body))
}

/// The points of the edge's curve at `n + 1` even steps of its interval.
fn samples(e: &scx_brep::Edge<'_>, n: u32) -> Vec<Point3> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Vec::new();
    };
    (0..=n)
        .map(|k| curve.point(interval.min() + interval.length() * f64::from(k) / f64::from(n)))
        .collect()
}

/// The edges of `b` whose samples `keep` holds for.
fn edges_where(b: &Brep, n: u32, keep: impl Fn(&[Point3]) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let s = samples(e, n);
            !s.is_empty() && keep(&s)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The edge of `b` nearest `p`, however far.
fn nearest_edge(b: &Brep, p: [f64; 3]) -> EdgeId {
    let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let near = scx_bodyq::closest_to_point(
        b,
        &[],
        &all,
        Point3::new(p[0], p[1], p[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let Entity::Edge(e) = near.member else {
        panic!("{near:?}")
    };
    e
}

/// The length of the edge, as a polyline of 4096 pieces.
fn edge_length(b: &Brep, e: EdgeId) -> f64 {
    let s = samples(&b.edge(e).unwrap(), 4096);
    s.windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

/// The pin's `extrude(rect(hx, hy, 10), -z, depth, draft, Curvature)`: the rectangle about
/// the z axis at z = 10 swept down by `depth` with `draft` degrees of inward draft.
fn drafted_pocket(hx: f64, hy: f64, depth: f64, draft: f64) -> Brep {
    let f = frame([0.0, 0.0, 10.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        let region =
            Region::new(rect([-hx, -hy], [hx, hy]), Vec::new(), cx.doc.resolution()).unwrap();
        let taper = Taper::new(draft.to_radians(), Corner::Extend);
        scx_taper::extrude(&region, &f, Span::new(mm(0.0), mm(depth)), taper, cx)
            .unwrap()
            .body
    })
}

/// solidcore's `a_boss_to_drafted_wall_round_after_the_floor_round_builds_alike_on_both_sides`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #30375): a 50 x 36 x 10 block with a
/// 32 x 20 pocket 4 deep whose walls have 1 degree of draft, and an R4 boss centred on the
/// top of the pocket's +x wall, 4.5 high, so half of it stands in the pocket: a part mirror
/// symmetric about y = 0. The floor loop is rounded r 1 first; then one of the two upright
/// edges where the boss meets the drafted wall, at y = +4 or at y = -4, is rounded alone.
/// Both build, adding material (a concave corner), and are mirror images: equal volumes
/// within twice the body's tolerance (1e-4) over a quarter turn of r along the boss's
/// height.
///
/// Row PF6231: the edge runs down onto the top of the boss's floor round at a vertex where
/// it continues tangentially into the floor round's short edge on the wall, which turns
/// into the wall with the floor round's curvature, so the round runs on past the vertex
/// (the pin's `run_on_leaves_the_part`) and ends on both floor rounds: its rails end on the
/// floor rounds' top edges, its bottom cut on each floor round meets the other where the
/// round crosses the floor rounds' crease, 0.4 below the rails' ends (the pin's global
/// merge). So each round adds one face, three edges (one rail more, the top cut, two bottom
/// cuts, the short wall edge gone; the crease is re-ended) and two vertices (four rail ends
/// and the crease's crossing for the edge's two ends and the short edge's other end), and
/// the volume it adds is the pin's, within the same bound.
#[test]
fn a_boss_to_drafted_wall_round_after_the_floor_round_builds_alike_on_both_sides() {
    let (depth, boss_r, t) = (4.0_f64, 4.0_f64, fmath::tan(1.0_f64.to_radians()));
    let pocketed = cut(
        &block([-25.0, -18.0, 0.0], [50.0, 36.0, 10.0]),
        &drafted_pocket(16.0, 10.0, depth, 1.0),
    );
    let base = union(
        &pocketed,
        &extrude_xy(circle([16.0, 0.0], boss_r), Vec::new(), 5.5, 10.0),
    );
    // the floor loop: the pocket's floor is z = 6, its walls drawn in by depth t
    let (fx, fy, floor_z) = (16.0 - depth * t, 10.0 - depth * t, 10.0 - depth);
    let mut floor: Vec<EdgeId> = Vec::new();
    for p in [
        [-fx, 0.0, floor_z],
        [0.0, -fy, floor_z],
        [0.0, fy, floor_z],
        [16.0 - boss_r, 0.0, floor_z],
        [fx, -(fy + boss_r) / 2.0, floor_z],
        [fx, (fy + boss_r) / 2.0, floor_z],
    ] {
        let e = edge_at(&base, p);
        if !floor.contains(&e) {
            floor.push(e);
        }
    }
    let floored = mitre_first(&base, &[ask(floor, 1.0)]).unwrap();
    sound("the floor round", &floored);
    let before = vol(&floored);
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    let floored_counts = counts(&floored);
    // the upright edge where the boss meets the wall, at mid height above the floor round
    let z = (10.0 + floor_z + 1.0) / 2.0;
    let x = 16.0 - (10.0 - z) * t;
    let y = (boss_r * boss_r - (x - 16.0) * (x - 16.0)).sqrt();
    // the volume each round adds in the pin (solidcore at 201c9b5c48, every fix on), the
    // same for both sides to 2e-12
    for (r, pin) in [(0.3, 0.054_675_440_097), (0.6, 0.202_410_197_451)] {
        let added = |side: f64| {
            let case = format!("r {r}, y {}", side * y);
            let e = edge_at(&floored, [x, side * y, z]);
            let b = mitre_first(&floored, &[ask(vec![e], r)])
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &b);
            let [f, e, v] = floored_counts;
            assert_eq!(counts(&b), [f + 1, e + 3, v + 2], "{case}");
            vol(&b) - before
        };
        let (plus, minus) = (added(1.0), added(-1.0));
        assert!(plus > 0.0, "r {r}: {plus}");
        let bound = 2.0 * 1e-4 * (PI / 2.0 * r * 4.5);
        assert!((plus - minus).abs() < bound, "r {r}: {plus} {minus}");
        assert!((plus - pin).abs() < bound, "r {r}: {plus}, the pin's {pin}");
    }
}

/// solidcore's `cove_channel`: a plate 60 x 40 x 20 (x -30..30, y -20..20, z 0..20) with a
/// channel 10 wide (y -5..5) cut in from above, from x -20 to its end wall x 20: its floor
/// z 3 turns up into the end wall through a quarter-circle cove of radius `cove` (centre
/// x 20 - `cove`, z 3 + `cove`). The profile is drawn on the wall y -5 and swept to y 5.
fn cove_channel(cove: f64) -> Brep {
    // the plane y = -5, its x along -x and its y along z: a point (x, z) is (-x, z)
    let f = frame([0.0, -5.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    let x0 = 20.0 - cove;
    let profile = vec![
        line([-20.0, 21.0], [-20.0, 3.0 + cove]),
        arc([-x0, 3.0 + cove], cove, PI, PI / 2.0),
        line([-x0, 3.0], [20.0, 3.0]),
        line([20.0, 3.0], [20.0, 21.0]),
        line([20.0, 21.0], [-20.0, 21.0]),
    ];
    let channel = extrude_in(&f, profile, Vec::new(), 0.0, 10.0);
    cut(&block([-30.0, -20.0, 0.0], [60.0, 40.0, 20.0]), &channel)
}

/// solidcore's
/// `a_floor_round_running_on_into_a_cove_builds_alike_on_both_sides_of_a_mirrored_channel`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #30373): [`cove_channel`] (cove 2.5)
/// and its mirror image in y = 0, with both upright edges where the end wall meets the side
/// walls rounded r, then one floor edge rounded r alone (it ends where its edge runs on into
/// the cove). The four floor rounds (either side of either body) are one round reflected:
/// each builds one sound solid, all of one volume (to 1e-9), adding at least the round's
/// constant section (1 - pi / 4) r^2 over the floor edge's 37.5.
#[test]
fn a_floor_round_running_on_into_a_cove_builds_alike_on_both_sides_of_a_mirrored_channel() {
    let mirror = Map {
        name: "mirrored in y = 0",
        affine: Affine::reflection(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0)).unwrap(),
        scale: 1.0,
    };
    for r in [2.0, 2.25] {
        let mut volumes = Vec::new();
        for mirrored in [false, true] {
            let mut body = cove_channel(2.5);
            if mirrored {
                body = rel::moved(&body, &mirror).unwrap();
            }
            for y in [5.0, -5.0] {
                body = round(&body, &[edge_at(&body, [20.0, y, 12.75])], r).unwrap();
            }
            let before = vol(&body);
            for side in [5.0, -5.0] {
                let case = format!("r {r}, mirrored {mirrored}, side {side}");
                let floor = edge_at(&body, [-1.25, side, 3.0]);
                let made = round(&body, &[floor], r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &made);
                let added = vol(&made) - before;
                let section = (1.0 - PI / 4.0) * r * r;
                assert!(added > section * 37.5, "{case}: added {added}");
                volumes.push(vol(&made));
            }
        }
        for v in &volumes {
            assert!(relative(*v, volumes[0]) < 1e-9, "r {r}: {volumes:?}");
        }
    }
}

/// solidcore's
/// `an_l_plate_s_outer_edges_at_half_its_thickness_beside_a_sharp_corner_are_a_full_round`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #30470): an L of a 136.2 x 180.2 x 4
/// plate and a 4 x 180.2 x 40 tab along its x = 0 side, the plate's outer top and bottom
/// edges, its two upright corner edges and the tab's outer bottom edge rounded at half the
/// plate's thickness. Each convex square edge of length l takes (1 - pi/4) r^2 l, 1101.4 in
/// all; a corner of three rounds gives back (2 - 7 pi/12) r^3, a corner of two rounds and a
/// sharp edge (5/3 - pi/2) r^3. So the volume is
/// V0 - (1 - pi/4) 1101.4 r^2 + (4 (2 - 7 pi/12) + 2 (5/3 - pi/2)) r^3, to 1e-9, at r 2
/// (the full round) and 1.99.
#[test]
fn an_l_plate_s_outer_edges_at_half_its_thickness_beside_a_sharp_corner_are_a_full_round() {
    let picks = [
        [-4.0, 90.1, 0.0],
        [66.1, 0.0, 0.0],
        [68.1, 0.0, 4.0],
        [136.2, 90.1, 0.0],
        [136.2, 90.1, 4.0],
        [136.2, 0.0, 2.0],
        [66.1, 180.2, 0.0],
        [68.1, 180.2, 4.0],
        [136.2, 180.2, 2.0],
    ];
    let v0 = 136.2 * 180.2 * 4.0 + 4.0 * 180.2 * 40.0;
    let length = 2.0 * (140.2 + 136.2 + 4.0) + 3.0 * 180.2;
    let corners = 4.0 * (2.0 - 7.0 * PI / 12.0) + 2.0 * (5.0 / 3.0 - PI / 2.0);
    let b = union(
        &block([0.0; 3], [136.2, 180.2, 4.0]),
        &block([-4.0, 0.0, 0.0], [4.0, 180.2, 40.0]),
    );
    let edges: Vec<EdgeId> = picks.iter().map(|&p| edge_at(&b, p)).collect();
    for r in [2.0, 1.99] {
        let made = round(&b, &edges, r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        sound(&format!("r {r}"), &made);
        let want = v0 - (1.0 - PI / 4.0) * length * r * r + corners * r * r * r;
        let got = vol(&made);
        assert!(relative(got, want) < 1e-9, "r {r}: volume {got} vs {want}");
    }
}

/// solidcore's `arc_past_chord`: the arc from `a` to `b` round the side of their chord away
/// from `c`, its half sweep `half` radians; with its radius.
fn arc_past_chord(a: [f64; 2], b: [f64; 2], c: [f64; 2], half: f64) -> (Segment, f64) {
    let m = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0];
    let (d, u) = ([b[0] - a[0], b[1] - a[1]], [c[0] - m[0], c[1] - m[1]]);
    let (chord, l) = (fmath::hypot(d[0], d[1]), fmath::hypot(u[0], u[1]));
    let radius = chord / 2.0 / fmath::sin(half);
    let back = radius * fmath::cos(half) / l;
    let o = p2(m[0] + u[0] * back, m[1] + u[1] * back);
    // counter-clockwise from a to b when c lies to the left of the chord
    let sense = if d[0] * u[1] - d[1] * u[0] > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    (
        Segment::arc(o, p2(a[0], a[1]), p2(b[0], b[1]), sense),
        radius,
    )
}

/// The `n` Gauss-Legendre nodes and weights on [-1, 1] (solidcore's `gauss_legendre`).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for i in 1..=n {
        let mut x = fmath::cos(PI * (i as f64 - 0.25) / (n as f64 + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for j in 2..=n {
                let p2 = ((2 * j - 1) as f64 * x * p1 - (j - 1) as f64 * p0) / j as f64;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let step = p1 / dp;
            x -= step;
            if step.abs() < 1e-16 {
                break;
            }
        }
        out.push((x, 2.0 / ((1.0 - x * x) * dp * dp)));
    }
    out
}

/// `f` integrated over `[a, b]` by the `n`-point Gauss-Legendre rule on `panels` panels.
pub(crate) fn gauss(f: &dyn Fn(f64) -> f64, a: f64, b: f64, n: usize, panels: usize) -> f64 {
    let rule = gauss_legendre(n);
    let h = (b - a) / panels as f64;
    let mut sum = 0.0;
    for k in 0..panels {
        let (lo, hi) = (a + h * k as f64, a + h * (k + 1) as f64);
        for &(x, w) in &rule {
            sum += w * 0.5 * (hi - lo) * f(0.5 * (lo + hi) + 0.5 * (hi - lo) * x);
        }
    }
    sum
}

/// solidcore's `a_round_runs_through_lines_and_arcs_just_off_tangent`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #30357): a U-channel 100 high, its walls
/// 20 thick, its outline lines and quarter arcs (R 40 inside, R 60 outside), the inner arcs
/// drawn through three points so that each meets its two lines `kink` degrees off tangent.
/// The inner line-arc-line-arc-line chain of the top is rounded as one: a sound solid of 19
/// faces (14 and 5 rounds). The volume taken off: at `s` from the wall the round is
/// `g(s) = r - sqrt(r^2 - (r - s)^2)` under the top along the outline's offset by `s`, the
/// integral of `g(s) L(s)` over 0..r, with the lines' and arcs' offsets meeting where they
/// cross; with `s = r (1 - cos a)` it is smooth in `a`, integrated by Gauss-Legendre (16
/// points on 8 panels). It agrees to 1e-8.
#[test]
#[ignore = "PF5104: refused NotMirror at kink 0.0769, r 12"]
fn a_round_runs_through_lines_and_arcs_just_off_tangent() {
    let quarter = 45.0_f64.to_radians();
    let channel = |kink: f64| {
        let inner = quarter + kink.to_radians();
        let (right, radius) = arc_past_chord([140.0, 40.0], [100.0, 0.0], [100.0, 40.0], inner);
        let (left, _) = arc_past_chord([-100.0, 0.0], [-140.0, 40.0], [-100.0, 40.0], inner);
        let (outer_left, _) =
            arc_past_chord([-160.0, 40.0], [-100.0, -20.0], [-100.0, 40.0], quarter);
        let (outer_right, _) =
            arc_past_chord([100.0, -20.0], [160.0, 40.0], [100.0, 40.0], quarter);
        let profile = vec![
            line([140.0, 200.0], [140.0, 40.0]),
            right,
            line([100.0, 0.0], [-100.0, 0.0]),
            left,
            line([-140.0, 40.0], [-140.0, 200.0]),
            line([-140.0, 200.0], [-160.0, 200.0]),
            line([-160.0, 200.0], [-160.0, 40.0]),
            outer_left,
            line([-100.0, -20.0], [100.0, -20.0]),
            outer_right,
            line([160.0, 40.0], [160.0, 200.0]),
            line([160.0, 200.0], [140.0, 200.0]),
        ];
        let b = extrude_xy(profile, Vec::new(), 0.0, 100.0);
        let middle = 40.0 - 40.0 * fmath::sin(quarter);
        let picks = [
            [140.0, 120.0],
            [140.0 - middle, middle],
            [0.0, 0.0],
            [middle - 140.0, middle],
            [-140.0, 120.0],
        ];
        let edges: Vec<EdgeId> = picks
            .iter()
            .map(|p| nearest_edge(&b, [p[0], p[1], 100.0]))
            .collect();
        (b, edges, radius)
    };
    // 0.0769 degrees: the issue's arcs, their middle points rounded to 0.1
    for kink in [0.0, 0.01, 0.0769, 0.1, 0.2, -0.01, -0.0769, -0.1, -0.2] {
        let (b, edges, radius) = channel(kink);
        let before = vol(&b);
        for r in [5.0, 12.0, 16.0] {
            let case = format!("kink {kink}, r {r}");
            let made = round(&b, &edges, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            assert_eq!(made.faces().count(), 19, "{case}");
            let t = kink.to_radians();
            let side = if kink < 0.0 { -1.0 } else { 1.0 };
            let at = |a: f64| {
                let s = r * (1.0 - fmath::cos(a));
                let (turn, off) = (radius + s, radius * fmath::cos(t) + s);
                let x = (turn * turn - off * off).max(0.0).sqrt();
                let grown = x - radius * fmath::sin(t).abs();
                let lines = 2.0 * 160.0 + 200.0 - 4.0 * side * grown;
                let arcs = turn * (PI + 4.0 * side * fmath::asin(x / turn));
                (lines + arcs) * r * (1.0 - fmath::sin(a)) * r * fmath::sin(a)
            };
            let want = gauss(&at, 0.0, PI / 2.0, 16, 8);
            let took = before - vol(&made);
            assert!(
                relative(took, want) < 1e-8,
                "{case}: {took} off, want {want}"
            );
        }
    }
}

/// solidcore's `a_small_round_of_a_crease_that_fades_to_tangent_builds`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #31046): a plate 10 x 10 x 3 with a
/// D-shaped hole (a circle of radius 3.03 cut flat at x = 2.25) whose rim edges are rounded
/// 0.06. Where the arc's round meets the flat's, the short edge between them turns its faces
/// by acos(2.25 / 3.03), 42 degrees, at its top and fades to tangent where both rounds run
/// into the plate's face. Rounds of 0.01 to 0.05 of it build, adding under 1e-5. The pin
/// draws the arc as a rational B-spline of four pieces; here it is the exact arc.
#[test]
#[ignore = "PF5107: 0.05 refused EndFaces NoCrossing"]
fn a_small_round_of_a_crease_that_fades_to_tangent_builds() {
    let (r, flat) = (3.03_f64, 2.25_f64);
    let t0 = fmath::acos(flat / r);
    let h = r * fmath::sin(t0);
    let d = vec![
        arc([0.0, 0.0], r, t0, 2.0 * PI - 2.0 * t0),
        line([flat, -h], [flat, h]),
    ];
    let hole = extrude_xy(d, Vec::new(), -3.0, 3.0);
    let body = cut(&block([-5.0, -5.0, -1.5], [10.0, 10.0, 3.0]), &hole);
    let rims = edges_where(&body, 4, |q| {
        q.iter()
            .all(|p| (p.z.abs() - 1.5).abs() < 1e-9 && fmath::hypot(p.x, p.y) < 4.0)
    });
    assert_eq!(rims.len(), 4);
    let body = mitre_first(&body, &[ask(rims, 0.06)]).unwrap();
    let before = vol(&body);
    // the short edge at the top corner, from (2.25, -2.03, 1.44) to (2.31, -2.05, 1.5)
    let short = edges_where(&body, 4, |q| {
        q.iter()
            .all(|p| p.x > 2.24 && p.x < 2.32 && p.y < -2.0 && p.y > -2.1 && p.z > 1.43)
            && (q[4].z - q[0].z).abs() > 0.02
    });
    assert_eq!(short.len(), 1);
    for size in [0.01, 0.03, 0.05] {
        let b = round(&body, &short, size)
            .unwrap_or_else(|e| panic!("a round of {size} builds: {e:?}"));
        let added = vol(&b) - before;
        assert!(added > 0.0 && added < 1e-5, "{size}: {added}");
        sound(&format!("{size}"), &b);
    }
}

/// solidcore's `drafted_corner_cut`: the cut a round's cylinder of radius `cyl` makes in the
/// corner between two drafted walls (the planes x = t z and y = t z, each moved `off` into
/// the opening), in the plane z = `zs`: its area, the sum of its two straight sides and the
/// length of its arc (an arc of an ellipse touching both lines, 20 000 pieces).
fn drafted_corner_cut(t: f64, cyl: f64, off: f64, zs: f64) -> (f64, f64, f64) {
    let s = (1.0 + t * t).sqrt();
    let reach = cyl + off;
    let (na, nb) = ([1.0 / s, 0.0, -t / s], [0.0, 1.0 / s, -t / s]);
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let d = {
        let n = (1.0 + 2.0 * t * t).sqrt();
        [t / n, t / n, 1.0 / n]
    };
    let c = [-reach * s, -reach * s, 0.0];
    let cos = dot(na, nb);
    let m = {
        let v = [
            nb[0] - cos * na[0],
            nb[1] - cos * na[1],
            nb[2] - cos * na[2],
        ];
        let n = dot(v, v).sqrt();
        [v[0] / n, v[1] / n, v[2] / n]
    };
    let turn = fmath::acos(cos);
    let steps = 20_000;
    let arc: Vec<[f64; 2]> = (0..=steps)
        .map(|i| {
            let a = turn * f64::from(i) / f64::from(steps);
            let w: Vec<f64> = (0..3)
                .map(|j| na[j] * fmath::cos(a) + m[j] * fmath::sin(a))
                .collect();
            let along = (zs - c[2] - cyl * w[2]) / d[2];
            [
                c[0] + cyl * w[0] + along * d[0],
                c[1] + cyl * w[1] + along * d[1],
            ]
        })
        .collect();
    let corner = [zs * t - off * s, zs * t - off * s];
    let (first, last) = (arc[0], arc[arc.len() - 1]);
    let dist = |a: [f64; 2], b: [f64; 2]| fmath::hypot(a[0] - b[0], a[1] - b[1]);
    let outline: Vec<[f64; 2]> = core::iter::once(corner)
        .chain(arc.iter().copied())
        .collect();
    let twice_area: f64 = (0..outline.len())
        .map(|i| {
            let (p, q) = (outline[i], outline[(i + 1) % outline.len()]);
            p[0] * q[1] - q[0] * p[1]
        })
        .sum();
    let length: f64 = arc.windows(2).map(|w| dist(w[0], w[1])).sum();
    (
        twice_area.abs() / 2.0,
        dist(corner, first) + dist(corner, last),
        length,
    )
}

/// solidcore's `an_upright_round_after_a_drafted_pocket_s_floor_round_is_the_same_at_every_corner`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #30937): a 60 x 60 x 10 block with a
/// 30 x 20 pocket 5 deep whose walls have 1 or 3 degrees of draft; the floor loop rounded
/// r 1 and one upright corner edge R 2 or R 3, in one blend. What it adds to the
/// floor-rounded body, from the slices z = const of the opening (Steiner's formula for the
/// corner each slice fills, [`drafted_corner_cut`] for the cylinder's cut):
/// `r a0 + r^2 (s1 + s2 - l0) pi / 4 + r^3 (1 - pi / 4) 2 / 3 + aF (depth - r)`, within the
/// slab between the floor round and the upright round's own cut and the faces' tolerance
/// (1e-4) over their areas. Every corner of both pockets (30 x 20 and 20 x 30) adds it.
#[test]
#[ignore = "PF5106: the drafted corner adds 4.627, not 4.127"]
fn an_upright_round_after_a_drafted_pocket_s_floor_round_is_the_same_at_every_corner() {
    let (depth, r) = (5.0_f64, 1.0_f64);
    for (draft, big_r) in [(1.0_f64, 2.0_f64), (1.0, 3.0), (3.0, 2.0)] {
        let t = fmath::tan(draft.to_radians());
        let s = (1.0 + t * t).sqrt();
        let (a0, tangents, l0) = drafted_corner_cut(t, big_r - r, r, r - depth);
        let (af, upright_tangents, _) = drafted_corner_cut(t, big_r, 0.0, r - depth);
        let filled = |rho: f64| a0 + rho * (tangents - l0) + rho * rho * (1.0 - PI / 4.0);
        let want = r * a0
            + r * r * (tangents - l0) * PI / 4.0
            + r * r * r * (1.0 - PI / 4.0) * 2.0 / 3.0
            + af * (depth - r);
        let slab = 2.0_f64.sqrt() * t * r * ((filled(r) - af).abs() + (s - 1.0) * upright_tangents);
        let bound = slab + 1e-4 * (PI / 2.0 * big_r * depth + PI / 2.0 * r * PI / 2.0 * big_r);
        for (hx, hy) in [(15.0_f64, 10.0_f64), (10.0, 15.0)] {
            let base = cut(
                &block([-30.0, -30.0, 0.0], [60.0, 60.0, 10.0]),
                &drafted_pocket(hx, hy, depth, draft),
            );
            // the floor loop: the pocket's floor is z = 5, its walls drawn in by depth t
            let (fx, fy, floor_z) = (hx - depth * t, hy - depth * t, 10.0 - depth);
            let floor: Vec<EdgeId> = [
                [fx, 0.0, floor_z],
                [-fx, 0.0, floor_z],
                [0.0, fy, floor_z],
                [0.0, -fy, floor_z],
            ]
            .iter()
            .map(|&p| edge_at(&base, p))
            .collect();
            let floored = vol(&mitre_first(&base, &[ask(floor.clone(), r)]).unwrap());
            // the upright corner edge, 2 below the pocket's top
            let (cx, cy, cz) = (hx - 2.0 * t, hy - 2.0 * t, 8.0);
            for (sx, sy) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
                let at = format!("{draft} deg, R {big_r}, pocket {hx} x {hy}, corner {sx} {sy}");
                let upright = edge_at(&base, [sx * cx, sy * cy, cz]);
                let b = mitre_first(&base, &[ask(floor.clone(), r), ask(vec![upright], big_r)])
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                sound(&at, &b);
                let added = vol(&b) - floored;
                assert!(
                    (added - want).abs() < bound,
                    "{at}: added {added} against {want}, within {bound}"
                );
            }
        }
    }
}

/// solidcore's `chamfer_rim_crossing_flat_face_and_rounds_keeps_full_width`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #30528): a 10 x 20 x 30 block with every
/// edge rounded 1.5 and a ball of 5 cut about the middle of its top, so the ball's rim
/// crosses from the flat top (a square wedge) onto the rounds along the top's long edges.
/// A chamfer of the whole rim keeps the asked setback across it: it takes off more than
/// Pappus's lower bound on the two flat-top arcs alone (the triangle of legs d less the
/// ball's segment, about the ball's axis), more than the chamfer of those two arcs by
/// themselves at 0.2, and scales with d^2 (ratios 3.7 to 4.2 from 0.05 to 0.1 to 0.2).
#[test]
#[ignore = "PF5103: refused at a corner AtSmooth"]
fn chamfer_rim_crossing_flat_face_and_rounds_keeps_full_width() {
    let (centre, r_sphere) = ([0.0_f64, 0.0, 15.0], 5.0_f64);
    let blockish = block([-5.0, -10.0, -15.0], [10.0, 20.0, 30.0]);
    let all: Vec<EdgeId> = blockish.edges().map(scx_brep::Edge::id).collect();
    let rounded = round(&blockish, &all, 1.5).unwrap();
    let ball = with_cx(|cx| {
        let f = frame(centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::sphere(&f, mm(r_sphere), cx).unwrap().body
    });
    let part = cut(&rounded, &ball);
    let before = vol(&part);
    let on_ball = |p: &Point3| {
        let d = fmath::hypot(
            fmath::hypot(p.x - centre[0], p.y - centre[1]),
            p.z - centre[2],
        );
        (d - r_sphere).abs() < 1e-4 && p.z > 13.0
    };
    let rim = edges_where(&part, 8, |q| q.iter().all(on_ball));
    let top_arcs = edges_where(&part, 8, |q| {
        q.iter().all(|p| on_ball(p) && (p.z - 15.0).abs() < 1e-9)
    });
    assert_eq!(top_arcs.len(), 2, "{rim:?}");
    assert!(rim.len() >= 4, "{rim:?}");
    let top_length: f64 = top_arcs.iter().map(|&e| edge_length(&part, e)).sum();
    let top_only_removed = before - vol(&chamfer(&part, &top_arcs, 0.2).unwrap());
    let mut removed_by_d = Vec::new();
    for d in [0.05_f64, 0.1, 0.2, 0.3] {
        let made = chamfer(&part, &rim, d).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        sound(&format!("d {d}"), &made);
        let removed = before - vol(&made);
        let section_lb = 0.5 * d * d - (d * d * d) / (6.0 * r_sphere);
        let pappus_top_lb = section_lb * (top_length / r_sphere) * (r_sphere + d / 3.0);
        assert!(
            removed > pappus_top_lb,
            "d {d}: removed {removed:.6} <= flat-top Pappus bound {pappus_top_lb:.6}"
        );
        if (d - 0.2).abs() < 1e-12 {
            assert!(
                removed > top_only_removed,
                "d {d}: whole rim removed {removed:.6} <= flat-top arcs alone {top_only_removed:.6}"
            );
        }
        removed_by_d.push((d, removed));
    }
    let ratio_1 = removed_by_d[1].1 / removed_by_d[0].1;
    let ratio_2 = removed_by_d[2].1 / removed_by_d[1].1;
    assert!(
        (3.7..4.2).contains(&ratio_1) && (3.7..4.2).contains(&ratio_2),
        "quadratic ratios {ratio_1:.4}, {ratio_2:.4} from {removed_by_d:?}"
    );
}

/// #30528's block, rounded 1.5 on every edge with the ball of 5 cut about its top's middle,
/// and the ball's rim on the top (the edges on the ball above z = 13).
fn ball_rim_block() -> (Brep, Vec<EdgeId>) {
    let (centre, r_sphere) = ([0.0_f64, 0.0, 15.0], 5.0_f64);
    let blockish = block([-5.0, -10.0, -15.0], [10.0, 20.0, 30.0]);
    let all: Vec<EdgeId> = blockish.edges().map(scx_brep::Edge::id).collect();
    let rounded = round(&blockish, &all, 1.5).unwrap();
    let ball = with_cx(|cx| {
        let f = frame(centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::sphere(&f, mm(r_sphere), cx).unwrap().body
    });
    let part = cut(&rounded, &ball);
    let rim = edges_where(&part, 8, |q| q.iter().all(on_ball_rim));
    (part, rim)
}

/// Whether `p` lies on #30528's ball (centre (0, 0, 15), radius 5) above z = 13.
fn on_ball_rim(p: &Point3) -> bool {
    let d = fmath::hypot(fmath::hypot(p.x, p.y), p.z - 15.0);
    (d - 5.0).abs() < 1e-4 && p.z > 13.0
}

/// `edges` chamfered `d1` along the face of each that faces up more and `d2` along its other
/// (the pin's `chamfer_sides_facing(.., [0, 0, 1])`), the sides kept along the tangent chains.
fn chamfer_facing_up(b: &Brep, edges: &[EdgeId], d1: f64, d2: f64) -> Result<Brep, InsertError> {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let leans: Vec<_> = edges
        .iter()
        .map(|&e| {
            let pair =
                scx_blend::edge_faces_along(b, e, up, &mut Budget::unlimited(), &Stop::new());
            (e, pair.unwrap())
        })
        .collect();
    let sides = scx_blend::sides_kept_along_chains(b, &leans).unwrap();
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(sides)
        .map(|(&e, along)| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(scx_blend::Chamfer::Distances {
                first: mm(d1),
                second: mm(d2),
                along,
            }),
            section: Section::Chord,
        })
        .collect();
    with_cx(|cx| scx_blend::blend(b, &asks, cx).map(|d| d.done.body))
}

/// solidcore's `a_closed_rim_chamfered_by_two_distances_lies_between_its_equal_chamfers`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #34313): #30528's rim chamfered 0.2 on the
/// faces facing up more and 0.18 on the ball, held at every station as an equal chamfer on it
/// is. By containment, as for #24995's notch: in each wedge the 0.2 x 0.18 triangle holds the
/// 0.18 x 0.18 one and lies within the 0.2 x 0.2 one, so the body takes off strictly between
/// the equal chamfers of 0.18 and 0.2 on the same rim (with one pair of offsets taken at one
/// wedge the setbacks run with the wedge and the order breaks). Both distances keep both
/// offsets positive all round: `0.18 > 0.2 cos(31.8 deg)`.
#[test]
#[ignore = "PF5103: the rim's chamfer is refused at a corner AtSmooth"]
fn a_closed_rim_chamfered_by_two_distances_lies_between_its_equal_chamfers() {
    let (part, rim) = ball_rim_block();
    assert_eq!(rim.len(), 5, "{rim:?}");
    let before = vol(&part);
    let removed = |d1: f64, d2: f64| {
        let b =
            chamfer_facing_up(&part, &rim, d1, d2).unwrap_or_else(|e| panic!("{d1} / {d2}: {e:?}"));
        sound(&format!("{d1} / {d2}"), &b);
        before - vol(&b)
    };
    let (outer, inner, two) = (removed(0.2, 0.2), removed(0.18, 0.18), removed(0.2, 0.18));
    assert!(inner < two && two < outer, "{inner} < {two} < {outer}");
}

/// solidcore's `a_closed_rim_chamfered_by_two_distances_holds_each_setback_on_its_face`
/// (#34313): #30528's rim chamfered 0.2 on the faces facing up more and 0.18 on the ball
/// holds both setbacks: from stations on the rim's two flat-top arcs (clear of their ends,
/// where the rim runs onto the rounds), the chamfer's contact line on the top (z = 15) lies
/// 0.2 off the rim and its contact line on the ball 0.18. The station solve holds them in the
/// faces' tangent planes; the ball (radius 5) bends off its tangent plane by `d^2 / 2R` over
/// the setback, 0.0032, and the line the tangent planes meet in moves off the rim by as much,
/// so both are held to 0.01. (A band of 0.19 on both faces, which the containment test alone
/// lets through, misses one or the other by 0.01.)
#[test]
#[ignore = "PF5103: the rim's chamfer is refused at a corner AtSmooth"]
fn a_closed_rim_chamfered_by_two_distances_holds_each_setback_on_its_face() {
    let (part, rim) = ball_rim_block();
    assert_eq!(rim.len(), 5, "{rim:?}");
    let top_arcs: Vec<EdgeId> = rim
        .iter()
        .copied()
        .filter(|&e| {
            samples(&part.edge(e).unwrap(), 8)
                .iter()
                .all(|p| (p.z - 15.0).abs() < 1e-9)
        })
        .collect();
    assert_eq!(top_arcs.len(), 2, "{top_arcs:?}");
    // stations on the flat-top arcs, clear of their ends
    let stations: Vec<Point3> = top_arcs
        .iter()
        .flat_map(|&e| samples(&part.edge(e).unwrap(), 10)[2..=8].to_vec())
        .collect();
    let b = chamfer_facing_up(&part, &rim, 0.2, 0.18)
        .unwrap_or_else(|e| panic!("the chamfer does not build: {e:?}"));
    sound("0.2 / 0.18", &b);
    let mid = |e: EdgeId| samples(&b.edge(e).unwrap(), 2)[1];
    let on_top = edges_where(&b, 2, |q| q.iter().all(|p| (p.z - 15.0).abs() < 1e-7))
        .into_iter()
        .filter(|&e| mid(e).x.abs() < 4.9 && mid(e).y.abs() < 9.9)
        .collect::<Vec<_>>();
    let on_ball = edges_where(&b, 2, |q| {
        q.iter().all(|p| {
            let d = fmath::hypot(fmath::hypot(p.x, p.y), p.z - 15.0);
            (d - 5.0).abs() < 1e-6
        })
    })
    .into_iter()
    .filter(|&e| mid(e).z < 15.0 - 1e-3 && mid(e).z > 13.0)
    .collect::<Vec<_>>();
    let nearest = |ids: &[EdgeId], p: Point3| -> f64 {
        scx_bodyq::closest_to_point(&b, &[], ids, p, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap()
            .distance
            .mm()
    };
    for p in &stations {
        let top = nearest(&on_top, *p);
        let ball = nearest(&on_ball, *p);
        assert!(
            (top - 0.2).abs() < 0.01,
            "setback on the top {top} at {p:?}"
        );
        assert!(
            (ball - 0.18).abs() < 0.01,
            "setback on the ball {ball} at {p:?}"
        );
    }
}

/// solidcore's `a_ray_is_clear_of_a_blend_whose_net_it_passes`
/// (solidcore/crates/solidcore-kernel/src/query/brep.rs): the ball of radius 2 rolled along
/// x in the corner between the planes y = 0 and z = 0 (a quarter cylinder about y = z = 2).
/// Along -y from the open side, the ray at z = 1 meets the round first, at y = 2 - sqrt(3);
/// the rays at z = 2.005 (just past the round's edge z = 2) and z = 3 meet the wall y = 0
/// and never the round. The pin's check is on its box test for the round's net; here the
/// body's pick answers where the ray goes.
#[test]
fn a_ray_is_clear_of_a_blend_whose_net_it_passes() {
    let l = union(
        &block([0.0, -10.0, -10.0], [10.0, 10.0, 30.0]),
        &block([0.0, -10.0, -10.0], [10.0, 30.0, 10.0]),
    );
    let b = round(&l, &[edge_at(&l, [5.0, 0.0, 0.0])], 2.0).unwrap();
    let hits = |z: f64| {
        scx_bodyq::pick(
            &b,
            Point3::new(5.0, 15.0, z),
            Vec3::new(0.0, -1.0, 0.0),
            EntityKind::Face,
            Length::from_mm(0.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let is_round = |e: Entity| match e {
        Entity::Face(f) => !matches!(b.face(f).unwrap().surface(), Surface::Plane(_)),
        _ => false,
    };
    let near = hits(1.0);
    let first = near.first().expect("the ray at z = 1 meets the body");
    assert!(is_round(first.entity), "{near:?}");
    assert!((first.at.y - (2.0 - 3f64.sqrt())).abs() < 1e-6, "{first:?}");
    for z in [2.005, 3.0] {
        let past = hits(z);
        assert!(!past.is_empty(), "z {z}: the ray meets the wall");
        assert!(past.iter().all(|h| !is_round(h.entity)), "z {z}: {past:?}");
    }
}
