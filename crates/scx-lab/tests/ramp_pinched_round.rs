// Written for solidcorex. Apache-2.0.
//! The `ramp_pinched_round` case (Brett's design 5, 12-21; rows PF6356-PF6358): a 40 x 40 x 20
//! plate with a block on its back strip whose end is cut by a ramp rising from a crease at the
//! plate's edge; the plate's side / top edge rounded where the top face narrows to a point.
//! The unrounded body's volume in closed form (the block box cut by one plane), the control
//! (the crease `gap >= r` from the edge: the plain cylinder, `k r^2 W` removed, k = 1 - pi/4)
//! on scx, and the selected edge's intended round ([`Ride`]): its volumes, the lines the ball
//! touches along and the ramp it leaves, checked here as geometry and held as an ignored target
//! for the kernel (PF6357). r 6 is an ignored build check only (PF6358).

use scx_bodyq::PointClass;
use scx_brep::{Brep, RegionId};
use scx_lab::case::{Case, Value};
use scx_lab::run::{Mode, ModeReport, run, shown_body};
use scx_lab::{Point, load};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;

const NAME: &str = "ramp_pinched_round";
const K: f64 = 1.0 - core::f64::consts::FRAC_PI_4;
/// The plate's length along the rounded edge.
const W: f64 = 40.0;

fn case_at(values: &[(&str, f64)]) -> Case {
    let path = format!("{}/cases/{NAME}.rhai", env!("CARGO_MANIFEST_DIR"));
    let source = std::fs::read_to_string(path).unwrap_or_default();
    let point: Point = values
        .iter()
        .map(|(k, v)| ((*k).to_string(), Value::Num(*v)))
        .collect();
    let case = load(&source, &point).unwrap_or_default();
    assert_eq!(case.name, NAME);
    case
}

fn sample(values: &[(&str, f64)]) -> ModeReport {
    run(&case_at(values), &[Mode::Sample])
        .modes
        .into_iter()
        .next()
        .unwrap_or_else(|| panic!("{NAME}: no mode"))
}

/// The volume of the box `o + [0, size]` on the side `n . p <= w` of a plane, every `n[i]`
/// nonzero: `sum over the corners v_e of (-1)^|e| max(0, w - n . v_e)^3 / (6 n0 n1 n2)` (the
/// half-space's volume cut by the box's octants, inclusion-exclusion over its eight corners).
fn box_below(o: [f64; 3], size: [f64; 3], n: [f64; 3], w: f64) -> f64 {
    let w = w - (n[0] * o[0] + n[1] * o[1] + n[2] * o[2]);
    let mut sum = 0.0;
    for e in 0..8_usize {
        let v: [f64; 3] = core::array::from_fn(|i| if (e >> i) & 1 == 1 { size[i] } else { 0.0 });
        let t = (w - (n[0] * v[0] + n[1] * v[1] + n[2] * v[2])).max(0.0);
        let sign = if e.count_ones() % 2 == 1 { -1.0 } else { 1.0 };
        sum += sign * t * t * t;
    }
    sum / (6.0 * n[0] * n[1] * n[2])
}

/// The unrounded body: the plate 40 x 40 x 20 and the block box (-1, 25, 20) 41 x 15 x 20 below
/// the ramp through (gap, 40, 20), normal (-sin a cos c, -sin a sin c, cos a).
fn body(ramp: f64, crease: f64, gap: f64) -> f64 {
    let (a, c) = (ramp.to_radians(), crease.to_radians());
    let n = [
        -fmath::sin(a) * fmath::cos(c),
        -fmath::sin(a) * fmath::sin(c),
        fmath::cos(a),
    ];
    let w = n[0] * gap + n[1] * W + n[2] * 20.0;
    32000.0 + box_below([-1.0, 25.0, 20.0], [41.0, 15.0, 20.0], n, w)
}

fn removed(values: &[(&str, f64)], ramp: f64, crease: f64, gap: f64) -> f64 {
    let m = sample(values);
    assert!(
        m.not_made.is_none() && m.unmet.is_empty() && m.outcome.rank >= 3,
        "{values:?}: {m:?}"
    );
    body(ramp, crease, gap) - m.volume.map_or(f64::NAN, |(v, _)| v)
}

/// The intended round of the selected edge where the crease is nearer than `r` (`gap < r`): the
/// ball stays against the side face x = 0 and rolls from the top face over the crease onto the
/// ramp, its centre `(r, u, height(u))`. With `s = (r - gap) cos c + (u - W) sin c`, the centre's
/// distance past the crease in plan, the ball rests on
/// - the top face while `s <= 0` (centre height `20 - r`),
/// - the crease while `0 < s < r sin a` (`20 - sqrt(r^2 - s^2)`),
/// - the ramp from there on (`20 + (s sin a - r) / cos a`).
///
/// The side, top, crease and ramp are carried on past y 0 and y W and the result cut back to the
/// end faces. Only the material between the ball's two contact lines goes: the ramp past the
/// contact stays, and no other edge is rounded.
///
/// Holds for `gap < r <= gap + 15 tan c` ([`Ride::holds`]): the ball then leaves the top face at
/// or behind the block's front face, y 25, and never meets the air in front of it (above z 20 the
/// ball lies within `s` of its centre in plan, and `u - s` only grows from there on). For larger
/// r the front face interrupts the crease before the ball is on it, and no target is claimed.
#[derive(Clone, Copy)]
struct Ride {
    r: f64,
    gap: f64,
    sin_a: f64,
    cos_a: f64,
    sin_c: f64,
    cos_c: f64,
}

impl Ride {
    fn new(r: f64, ramp: f64, crease: f64, gap: f64) -> Self {
        let (a, c) = (ramp.to_radians(), crease.to_radians());
        Self {
            r,
            gap,
            sin_a: fmath::sin(a),
            cos_a: fmath::cos(a),
            sin_c: fmath::sin(c),
            cos_c: fmath::cos(c),
        }
    }

    fn holds(&self) -> bool {
        self.gap < self.r && self.leaves_top() >= 25.0
    }

    /// The y where the ball leaves the top face for the crease.
    fn leaves_top(&self) -> f64 {
        W - (self.r - self.gap) * self.cos_c / self.sin_c
    }

    /// The y where it leaves the crease for the ramp.
    fn meets_ramp(&self) -> f64 {
        self.leaves_top() + self.r * self.sin_a / self.sin_c
    }

    fn past_crease(&self, x: f64, y: f64) -> f64 {
        (x - self.gap) * self.cos_c + (y - W) * self.sin_c
    }

    /// The centre's height at `u`, with its first two derivatives.
    fn height(&self, u: f64) -> (f64, f64, f64) {
        let (r, s) = (self.r, self.past_crease(self.r, u));
        if s <= 0.0 {
            (20.0 - r, 0.0, 0.0)
        } else if s < r * self.sin_a {
            let q = (r * r - s * s).sqrt();
            let bend = self.sin_c * self.sin_c * r * r / (q * q * q);
            (20.0 - q, self.sin_c * s / q, bend)
        } else {
            let slope = self.sin_c * self.sin_a / self.cos_a;
            (20.0 + (s * self.sin_a - r) / self.cos_a, slope, 0.0)
        }
    }

    /// The point of the round at `x = r (1 - cos t)` that the ball at `u` touches, moved out from
    /// the centre's line by `out`: its (x, y, z).
    fn at(&self, t: f64, u: f64, out: f64) -> [f64; 3] {
        let (g, slope, _) = self.height(u);
        let (radius, w) = (self.r + out, (1.0 + slope * slope).sqrt());
        let l = radius * fmath::sin(t);
        [
            self.r - radius * fmath::cos(t),
            u - l * slope / w,
            g + l / w,
        ]
    }

    /// Where the ball at `u` touches the top face, the crease or the ramp.
    fn contact(&self, u: f64) -> [f64; 3] {
        let (r, s) = (self.r, self.past_crease(self.r, u));
        if s <= 0.0 {
            [r, u, 20.0]
        } else if s < r * self.sin_a {
            [r - s * self.cos_c, u - s * self.sin_c, 20.0]
        } else {
            let (g, _, _) = self.height(u);
            [
                r - r * self.sin_a * self.cos_c,
                u - r * self.sin_a * self.sin_c,
                g + r * self.cos_a,
            ]
        }
    }

    /// The angle `t` of [`Ride::contact`].
    fn contact_angle(&self, u: f64) -> f64 {
        fmath::acos(1.0 - self.contact(u)[0] / self.r)
    }

    /// The unrounded body's top over (x, y), the ramp carried on past y 25.
    fn top(&self, x: f64, y: f64) -> f64 {
        20.0 + (self.past_crease(x, y) * self.sin_a / self.cos_a).max(0.0)
    }

    /// The `u` whose round point at angle `t` has this y (y grows with u at each t).
    fn u_at(&self, t: f64, y: f64) -> f64 {
        let (mut lo, mut hi) = (y, y + 2.0 * self.r);
        for _ in 0..60 {
            let m = f64::midpoint(lo, hi);
            if self.at(t, m, 0.0)[1] < y {
                lo = m;
            } else {
                hi = m;
            }
        }
        f64::midpoint(lo, hi)
    }

    /// The volume between the unrounded top and the round: the plain cylinder's up to
    /// [`Ride::leaves_top`], then a column integral over `(t, u)`, smooth between its breaks.
    fn removed(&self) -> f64 {
        let (r, start) = (self.r, self.leaves_top());
        let ramp_angle = fmath::acos(self.sin_a * self.cos_c);
        let column = |t: f64| {
            let x = r * (1.0 - fmath::cos(t));
            let mut end = self.u_at(t, W);
            if t > ramp_angle {
                // the crease contact passes this column at s cos c = r cos t
                end = end.min(start + r * fmath::cos(t) / (self.cos_c * self.sin_c));
            }
            let crease_y = W - (x - self.gap) * self.cos_c / self.sin_c;
            let mut breaks =
                [self.meets_ramp(), self.u_at(t, crease_y)].map(|b| b.clamp(start, end));
            breaks.sort_by(f64::total_cmp);
            let [b0, b1] = breaks;
            let slab = |u: f64| {
                let [x, y, z] = self.at(t, u, 0.0);
                let (_, slope, bend) = self.height(u);
                let turn = (1.0 + slope * slope).sqrt();
                let dy = 1.0 - r * fmath::sin(t) * bend / (turn * turn * turn);
                (self.top(x, y) - z) * dy
            };
            [(start, b0), (b0, b1), (b1, end)]
                .iter()
                .map(|&(lo, hi)| gauss(lo, hi, 8, slab))
                .sum::<f64>()
                * r
                * fmath::sin(t)
        };
        K * r * r * start
            + gauss(0.0, ramp_angle, 24, column)
            + gauss(ramp_angle, core::f64::consts::FRAC_PI_2, 24, column)
    }

    /// Whether the intended body holds the point `p`.
    fn keeps(&self, p: [f64; 3]) -> bool {
        let [x, y, z] = p;
        let top = if y < 25.0 { 20.0 } else { self.top(x, y) };
        if !(x > 0.0 && x < 40.0 && y > 0.0 && y < W && z > 0.0 && z < top) {
            return false;
        }
        if x >= self.r {
            return true;
        }
        let t = fmath::acos(1.0 - x / self.r);
        let u = self.u_at(t, y);
        t >= self.contact_angle(u) || z < self.at(t, u, 0.0)[2]
    }

    /// Where a body departs from the intended round, `solid` telling whether it holds a point:
    /// the round itself, its contact line on the side face, its contact line on the top, crease
    /// and ramp, and the ramp kept past that line. Empty for the intended body.
    fn departures(&self, solid: impl Fn([f64; 3]) -> bool) -> Vec<String> {
        let mut bad = Vec::new();
        let mut want = |what: &str, u: f64, p: [f64; 3], inside: bool| {
            if solid(p) != inside {
                let side = if inside { "missing" } else { "left" };
                bad.push(format!("{what} at u {u:.4}: material {side} at {p:?}"));
            }
        };
        let (leave, ramp) = (self.leaves_top().min(W), self.meets_ramp().min(W));
        // on each support, off its two ends
        let mut stations = vec![1.0, 0.5 * leave, leave - 0.1];
        for (lo, hi) in [(leave, ramp), (ramp, W)] {
            if hi - lo > 0.2 {
                stations.extend([lo + 0.1, f64::midpoint(lo, hi), hi - 0.1]);
            }
        }
        // off a contact line by `off`, a surface touching the ball there is off it by off^2 / 2r
        let off = 0.05;
        let deep = 0.4 * off * off / (2.0 * self.r);
        for u in stations {
            let (g, slope, _) = self.height(u);
            for part in [0.1, 0.5, 0.9] {
                let t = part * self.contact_angle(u);
                want("round", u, self.at(t, u, -1e-3), true);
                want("round", u, self.at(t, u, 1e-3), false);
            }
            want("side contact", u, [deep, u, g - off], true);
            want("side contact", u, [deep, u, g + off], false);
            let [x, y, z] = self.contact(u);
            if self.past_crease(self.r, u) <= 0.0 {
                want("top contact", u, [x - off, y, z - deep], false);
                want("top contact", u, [x + off, y, z - deep], true);
            } else if u < ramp {
                // just up the ramp from the crease
                let (px, py) = (x + off * self.cos_c, y + off * self.sin_c);
                let pz = z + off * self.sin_a / self.cos_a;
                want("ramp past the crease", u, [px, py, pz - 1e-3], true);
                want("ramp past the crease", u, [px, py, pz + 1e-3], false);
            } else {
                let n = [
                    -self.sin_a * self.cos_c,
                    -self.sin_a * self.sin_c,
                    self.cos_a,
                ];
                // in the ramp, square to the contact line (0, 1, slope), away from the edge
                let q = [slope * n[1] - n[2], -slope * n[0], n[0]];
                let len = -(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt();
                let p = |along: f64, down: f64| -> [f64; 3] {
                    let [cx, cy, cz] = [x, y, z];
                    [
                        cx + along * q[0] / len - down * n[0],
                        cy + along * q[1] / len - down * n[1],
                        cz + along * q[2] / len - down * n[2],
                    ]
                };
                want("ramp contact", u, p(-off, deep), false);
                for along in [off, 1.0] {
                    want("kept ramp", u, p(along, deep), true);
                    want("kept ramp", u, p(along, -deep), false);
                }
            }
        }
        bad
    }
}

/// Three-point Gauss quadrature over `panels` equal panels.
fn gauss(lo: f64, hi: f64, panels: u32, f: impl Fn(f64) -> f64) -> f64 {
    let half = (hi - lo) / f64::from(2 * panels);
    let node = half * 0.6_f64.sqrt();
    (0..panels)
        .map(|i| {
            let m = lo + half * f64::from(2 * i + 1);
            half * (5.0 * (f(m - node) + f(m + node)) + 8.0 * f(m)) / 9.0
        })
        .sum()
}

/// The distance from `p` to the air above the crease, the top face and ramp both carried on
/// (`{z >= 20, n . p >= w}`), written from the wedge alone and not from [`Ride`]'s regimes.
fn to_air(ride: &Ride, p: [f64; 3]) -> f64 {
    let s = ride.past_crease(p[0], p[1]);
    let below_top = 20.0 - p[2];
    let below_ramp = s * ride.sin_a + below_top * ride.cos_a;
    // the wedge's nearest point is on the top face (s <= 0), on the ramp (the foot of the
    // perpendicular lies up it) or on the crease between them
    if s <= 0.0 {
        below_top
    } else if s * ride.cos_a - below_top * ride.sin_a >= 0.0 {
        below_ramp
    } else {
        fmath::hypot(s, below_top)
    }
}

/// The selected edge's targets: (r, ramp, crease, gap, volume removed), every point of the
/// case's sweeps where [`Ride::holds`]. The case header carries the same numbers.
const TARGETS: [(f64, f64, f64, f64, f64); 18] = [
    (1.0, 30.0, 20.0, 0.0, 8.360798),
    (2.0, 30.0, 20.0, 0.0, 32.550092),
    (3.0, 30.0, 20.0, 0.0, 71.228229),
    (4.0, 30.0, 20.0, 0.0, 123.055557),
    (4.9, 30.0, 20.0, 0.0, 179.835490),
    (5.0, 30.0, 20.0, 0.0, 186.692426),
    (2.0, 15.0, 20.0, 0.0, 33.086342),
    (2.0, 45.0, 20.0, 0.0, 32.351838),
    (2.0, 60.0, 20.0, 0.0, 32.294503),
    (5.0, 15.0, 20.0, 0.0, 195.071332),
    (5.0, 45.0, 20.0, 0.0, 183.594716),
    (5.0, 60.0, 20.0, 0.0, 182.698850),
    (2.0, 30.0, 10.0, 0.0, 30.535089),
    (5.0, 30.0, 45.0, 0.0, 206.416379),
    (5.0, 30.0, 70.0, 0.0, 213.222433),
    (5.0, 30.0, 20.0, 1.0, 197.002306),
    (5.0, 30.0, 20.0, 3.0, 211.692319),
    (5.0, 30.0, 20.0, 4.9, 214.601396),
];

/// A solid's own answer for [`Ride::departures`]: `p` strictly inside `body`.
fn holds_point(body: &Brep, [x, y, z]: [f64; 3]) -> bool {
    let class = scx_bodyq::classify_point(
        body,
        Point3::new(x, y, z),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    match class {
        Ok(PointClass::In(region)) => region != RegionId::OUTSIDE,
        Ok(_) => false,
        Err(e) => panic!("({x}, {y}, {z}): {e:?}"),
    }
}

/// The scx body at a point, Sample.
fn built(values: &[(&str, f64)]) -> Brep {
    shown_body(&case_at(values), Mode::Sample).unwrap_or_else(|e| panic!("{values:?}: {e:?}"))
}

/// The case is published with its points file.
#[test]
fn the_case_is_published_with_points() {
    let dir = format!("{}/cases", env!("CARGO_MANIFEST_DIR"));
    let published = std::fs::read_to_string(format!("{dir}/published.txt")).unwrap_or_default();
    assert!(published.lines().any(|l| l.trim() == NAME));
    assert!(std::path::Path::new(&format!("{dir}/{NAME}.points")).exists());
}

/// The box-and-plane formula against a box cut by axis planes and against the unrounded bodies
/// both kernels build from the peer's scripts (to their printed 1e-6): the design, gap 6,
/// ramp 60 and crease 45.
#[test]
fn the_unrounded_body_is_the_plate_and_the_cut_block() {
    // the corner tetrahedron x + y + z <= 1 of the unit cube, and the cube's lower half
    let t = box_below([0.0; 3], [1.0; 3], [1.0, 1.0, 1.0], 1.0);
    assert!((t - 1.0 / 6.0).abs() < 1e-15, "{t}");
    let h = box_below([0.0; 3], [1.0; 3], [1.0, 1.0, 1.0], 1.5);
    assert!((h - 0.5).abs() < 1e-15, "{h}");
    for (ramp, crease, gap, kernels) in [
        (30.0, 20.0, 0.0, 37654.554357),
        (30.0, 20.0, 6.0, 35988.873099),
        (60.0, 20.0, 0.0, 41337.857003),
        (30.0, 45.0, 0.0, 35291.501842),
    ] {
        let v = body(ramp, crease, gap);
        assert!(
            (v - kernels).abs() < 1e-6,
            "ramp {ramp} crease {crease} gap {gap}: {v}, kernels {kernels}"
        );
    }
}

/// The control: with the crease `gap >= r` from the edge the top face is never narrower than r,
/// so the round is the plain cylinder and removes `k r^2 W` exactly (r 5: 214.601837).
#[test]
fn the_crease_off_the_edge_leaves_the_plain_cylinder() {
    for r in [2.0, 5.0] {
        let got = removed(&[("gap", 6.0), ("r", r)], 30.0, 20.0, 6.0);
        let want = K * r * r * W;
        assert!(
            (got - want).abs() < 1e-6,
            "r {r}: removed {got}, k r^2 W {want}"
        );
    }
}

/// The targets: the volumes, the design's stations, and where they apply. The ball rests on the
/// supports at every station (exactly r from the air above the crease, by a distance written
/// apart from the regimes) and touches where [`Ride::contact`] says.
#[test]
fn the_selected_edge_round_is_the_ball_over_the_crease() {
    for (r, ramp, crease, gap, want) in TARGETS {
        let ride = Ride::new(r, ramp, crease, gap);
        let at = format!("r {r} ramp {ramp} crease {crease} gap {gap}");
        assert!(ride.holds(), "{at}: outside the targets' range");
        let got = ride.removed();
        assert!((got - want).abs() < 2e-6, "{at}: {got}, table {want}");
        for i in 0..=400 {
            let u = ride.leaves_top() - 1.0 + f64::from(i) * 0.05;
            let (g, _, _) = ride.height(u);
            let d = to_air(&ride, [r, u, g]);
            assert!((d - r).abs() < 1e-12, "{at}: u {u} is {d} from the air");
            let [x, y, z] = ride.contact(u);
            let touch = fmath::hypot(fmath::hypot(x - r, y - u), z - g);
            assert!((touch - r).abs() < 1e-12, "{at}: u {u} touches at {touch}");
            assert!(
                (z - ride.top(x, y)).abs() < 1e-12,
                "{at}: u {u} off the top"
            );
        }
        let bad = ride.departures(|p| ride.keeps(p));
        assert!(bad.is_empty(), "{at}: {bad:#?}");
    }
    // the design, the side face's contact line: z 15 to y 26.26, on the ramp from y 33.57
    let design = Ride::new(5.0, 30.0, 20.0, 0.0);
    for (got, want) in [
        (design.leaves_top(), 26.262613),
        (design.meets_ramp(), 33.572124),
        (design.height(design.leaves_top()).0, 15.0),
        (design.height(W).0, 16.939156),
    ] {
        assert!((got - want).abs() < 1e-6, "{got}, {want}");
    }
    // as the crease moves off to r the plain cylinder comes back
    let near = Ride::new(5.0, 30.0, 20.0, 5.0 - 1e-6).removed();
    assert!((near - K * 25.0 * W).abs() < 1e-9, "{near}");
    // no target: the crease reaches the block's front face before the ball is on it
    for (r, crease) in [(5.46, 20.0), (6.0, 20.0), (8.0, 20.0), (5.0, 10.0)] {
        assert!(
            !Ride::new(r, 30.0, crease, 0.0).holds(),
            "r {r} crease {crease}"
        );
    }
}

/// The probes read a kernel body: the control has the plain cylinder's contact lines (z 20 - r on
/// the side, x r on the top), and a round of another radius is told apart from it.
#[test]
fn the_control_touches_along_the_plain_lines() {
    let body = built(&[("gap", 6.0), ("r", 5.0)]);
    let bad = Ride::new(5.0, 30.0, 20.0, 6.0).departures(|p| holds_point(&body, p));
    assert!(bad.is_empty(), "{bad:#?}");
    let other = Ride::new(4.9, 30.0, 20.0, 6.0).departures(|p| holds_point(&body, p));
    assert!(!other.is_empty());
}

/// PF6357 target: at the design (and at r 2) the round of the selected edge rides over the crease
/// onto the ramp. The volume alone does not decide it (on steep ramps today's error has the other
/// sign), so the body's contact lines and the ramp it keeps are checked with it. Today scx and
/// the pin cap the round under the ramp plane continued: the pin removes 167.795209 at r 5, scx,
/// which stops the plane at the block's front face (PF9065), 168.666024; both 31.340669 at r 2. The volumes are numerical, approximate checks to 0.01.
#[test]
#[ignore = "PF6357: the round ends under the continued ramp plane"]
fn the_ball_rides_onto_the_ramp() {
    let mut bad = Vec::new();
    for r in [5.0, 2.0] {
        let ride = Ride::new(r, 30.0, 20.0, 0.0);
        let (got, want) = (removed(&[("r", r)], 30.0, 20.0, 0.0), ride.removed());
        if (got - want).abs() >= 0.01 {
            bad.push(format!("r {r}: removed {got}, intended {want}"));
        }
        let body = built(&[("r", r)]);
        let wrong = ride.departures(|p| holds_point(&body, p));
        bad.extend(wrong.iter().map(|w| format!("r {r}: {w}")));
        // the back face's corners of the round: on the side face, and on the ramp
        let on_ramp = ride.contact(W + r * ride.sin_a * ride.sin_c);
        for corner in [[0.0, W, ride.height(W).0], on_ramp] {
            let near = body.vertices().any(|v| {
                let p = v.point();
                let [x, y, z] = corner;
                (p.x - x).abs().max((p.y - y).abs()).max((p.z - z).abs()) < 1e-3
            });
            if !near {
                bad.push(format!("r {r}: no vertex at {corner:?}"));
            }
        }
        if r == 5.0 {
            // a ramp point the selected round never reaches, though a ball under it would meet
            // the air in front of the block (so the full opening takes it away)
            for (z, inside) in [(20.03059979 - 1e-3, true), (20.03059979 + 1e-3, false)] {
                if holds_point(&body, [4.97, 26.5, z]) != inside {
                    bad.push(format!("r 5: the ramp is not kept at (4.97, 26.5, {z})"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// PF6358 build check: r 6 at the design builds (scx refuses `blend_end_faces`; the pin builds
/// the continued-ramp kind). Not a target for the shape: r 6 is past `15 tan 20 = 5.46`, where
/// the ball meets the block's front face, and no intended volume is claimed.
#[test]
#[ignore = "PF6358: scx refuses blend_end_faces at r 6"]
fn r6_builds() {
    let got = removed(&[("r", 6.0)], 30.0, 20.0, 0.0);
    assert!(got > 0.0, "removed {got}");
}
