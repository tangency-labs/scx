// Written for solidcorex. Apache-2.0.
//! The rounded edge between a leaning wall and a round tunnel that starts to climb half way
//! through the wall (row PF12455).
//!
//! The tunnel runs level behind `x = 0` and climbs ahead of it, the same circle carried along
//! another direction. The wall leans a little across `x = 0`, so that between the wall and the
//! crease the level part is a strip, zero wide at the vertex where wall, level and climbing part
//! meet, and widest at the tunnel's straight side. A ball that rolls along the wall's edge stands
//! on the strip only while its foot falls inside it: a small round ends its level part where the
//! foot runs over the crease, many radii before the vertex, and turns there into the climbing
//! part's round. A round wider than the strip is the climbing part's alone.
//!
//! Volumes are integrals of the numbers in [`Shape`], worked out here without the kernel.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, atan2, cos, powi, sin, sin_cos, tan};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{arc, block, cut, extrude_in, frame, line, mm, sound, vol};

/// A block `x` -2..2, `y` `near..far`, `z` `bottom..top`, outside a tunnel about the `x` axis of
/// radius `radius` whose circle climbs by `climb` over `x` ahead of `x = 0`, and in front of the
/// wall `x = -lean (y - turn)`.
#[derive(Debug, Clone, Copy)]
pub struct Shape {
    pub radius: f64,
    pub climb: f64,
    pub lean: f64,
    pub turn: f64,
    pub near: f64,
    pub far: f64,
    pub bottom: f64,
    pub top: f64,
}

/// The vertex is `(0, 1.2, 1.6)`.
const SHAPE: Shape = Shape {
    radius: 2.0,
    climb: 0.2,
    lean: 0.08,
    turn: 1.2,
    near: 0.6,
    far: 3.5,
    bottom: -1.0,
    top: 4.0,
};
const HALF: f64 = 2.0;

// ---- the volumes, without the kernel ----

/// `f` over `a..b` by Gauss's rule of four points on `m` equal parts.
fn integral(f: &dyn Fn(f64) -> f64, a: f64, b: f64, m: u32) -> f64 {
    const RULE: [(f64, f64); 2] = [
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    ];
    let h = (b - a) / f64::from(m) / 2.0;
    (0..m)
        .map(|i| {
            let c = a + h * f64::from(2 * i + 1);
            RULE.iter()
                .map(|(x, w)| w * h * (f(c - h * x) + f(c + h * x)))
                .sum::<f64>()
        })
        .sum()
}

/// The place of the least value of `f`, which falls and then rises, between `a` and `b`.
fn least(f: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let g = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..42 {
        if fc < fd {
            (b, d, fd) = (d, c, fc);
            c = b - g * (b - a);
            fc = f(c);
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + g * (b - a);
            fd = f(d);
        }
    }
    (a + b) / 2.0
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl Shape {
    fn wall(&self, y: f64) -> f64 {
        -self.lean * (y - self.turn)
    }

    /// The largest ball that still stands on the level strip, at the tunnel's straight side.
    pub fn limit(&self) -> f64 {
        let t = self.lean;
        t * (self.radius - self.turn) / ((1.0 + t * t).sqrt() - t)
    }

    fn body_volume(&self) -> f64 {
        let r = self.radius;
        let tall = |y: f64| {
            let w = self.wall(y);
            (self.top - (r * r - y * y).max(0.0).sqrt()) * (HALF - w)
                - self.climb * (HALF * HALF - powi(w.max(0.0), 2)) / 2.0
        };
        let arc = |a: f64| tall(r * cos(a)) * r * sin(a);
        let (v, e) = (acos(self.turn / r), acos(self.near / r));
        let beside = |y: f64| (self.top - self.bottom) * (HALF - self.wall(y));
        integral(&arc, 0.0, v, 12) + integral(&arc, v, e, 12) + integral(&beside, r, self.far, 1)
    }

    /// The outward normal (into the material) of the tunnel climbing by `s`, at angle `a`.
    fn normal(a: f64, s: f64) -> [f64; 3] {
        let a = a.max(0.0);
        let n = (1.0 + powi(s * sin(a), 2)).sqrt();
        [-s * sin(a) / n, cos(a) / n, sin(a) / n]
    }

    /// The centre of the ball of radius `r` on the wall and the tunnel climbing by `s`, its foot at
    /// angle `a` of the circle; below 0, on the straight side as far under it.
    fn centre(&self, a: f64, s: f64, r: f64) -> [f64; 3] {
        let (n, on) = (Self::normal(a, s), a.max(0.0));
        let y = self.radius * cos(on) + r * n[1];
        let x = r * (1.0 + self.lean * self.lean).sqrt() + self.wall(y);
        let z = self.radius * sin(on) + s * (x - r * n[0]) + r * n[2];
        [x, y, z + self.radius * a.min(0.0)]
    }

    /// The `x` where the line `(x, y, z + k x)` first enters a ball of the round on the tunnel
    /// climbing by `s`: past the round's foot on the wall no part of it is taken (`None`), and one
    /// that passes under the balls is taken to its end.
    fn enters(&self, [y, z]: [f64; 2], k: f64, s: f64, r: f64) -> Option<f64> {
        let long = 1.0 + k * k;
        // the middle of the line's way through the ball at `a`, and how far that is from its
        // centre, squared
        let mid = |a: f64| {
            let c = self.centre(a, s, r);
            let x = (c[0] + k * (c[2] - z)) / long;
            let d = [x - c[0], y - c[1], z + k * x - c[2]];
            (x, d, dot(d, d))
        };
        let off = |a: f64| mid(a).2;
        // a ball's foot stands no farther off: its own reach, and what the climb lifts it by
        let lift = self.climb * self.lean * (self.radius - self.near);
        let (at, wide) = (atan2(z, y), (4.0 * r + lift) / self.radius);
        let near = least(&off, at - wide, at + wide);
        let hit = off(near) < r * r;
        let edge = |to: f64| {
            let (mut p, mut q) = (near, to);
            for _ in 0..50 {
                let h = (p + q) / 2.0;
                if off(h) < r * r { p = h } else { q = h }
            }
            p
        };
        let first = |a: f64| {
            let (x, _, off) = mid(a);
            x - ((r * r - off).max(0.0) / long).sqrt()
        };
        let (a, x, d) = if hit {
            let a = least(&first, edge(near - wide), edge(near + wide));
            let (x, c) = (first(a), self.centre(a, s, r));
            (a, x, [x - c[0], y - c[1], z + k * x - c[2]])
        } else {
            (near, f64::INFINITY, mid(near).1)
        };
        // the round is the part of the ball between its two feet
        let n = Self::normal(a, s);
        let t = (1.0 + self.lean * self.lean).sqrt();
        let wall = [1.0 / t, self.lean / t, 0.0];
        let h = dot(wall, n);
        if dot(d, n) > h * dot(d, wall) {
            None
        } else if hit && dot(d, wall) <= h * dot(d, n) {
            Some(x)
        } else if k > s {
            None
        } else {
            Some(f64::INFINITY)
        }
    }

    /// What the round of radius `r` takes: along each line along the tunnel, from the wall to where
    /// the line is in a ball of every part's round (what either part's round takes is taken).
    pub fn taken(&self, r: f64) -> f64 {
        const M: u32 = 4;
        let slopes = [0.0, self.climb];
        let first = |y: f64, z: f64, k: f64, from: f64| {
            slopes
                .iter()
                .filter_map(|&s| self.enters([y, z], k, s, r))
                .fold(from, f64::max)
        };
        let along = |y: f64, z: f64| {
            let w = self.wall(y);
            let level = if w < 0.0 {
                first(y, z, 0.0, w).min(0.0) - w
            } else {
                0.0
            };
            let from = w.max(0.0);
            level + first(y, z, self.climb, from) - from
        };
        // how far off the tunnel a ball's foot on the wall stands, at most: the wall leans over the
        // tunnel by `atan climb` where the circle is highest and by less elsewhere
        let k = self.climb;
        let far = r * (k + (1.0 + k * k).sqrt());
        // off the tunnel by far u^2: the round leaves the tunnel along it
        let ring = |u: f64| {
            let q = self.radius + far * u * u;
            let row = |a: f64| along(q * cos(a), q * sin(a));
            let v = acos(self.turn / self.radius);
            let near = (4.0 * r / self.radius).min(0.2);
            // where the level part's foot runs over the crease, about
            let over = (self.turn + (self.radius - self.turn) * r / self.limit()) / self.radius;
            let over = acos(over.min(1.0));
            let e = acos(self.near / q);
            let mut cuts = [
                0.0,
                near,
                (over - near).max(0.0),
                over,
                over + near,
                v - near,
                v,
                (v + near).min(e),
                e,
            ];
            cuts.sort_by(f64::total_cmp);
            cuts.iter()
                .zip(cuts.iter().skip(1))
                .map(|(from, to)| integral(&row, *from, *to, M))
                .sum::<f64>()
                * q
                * 2.0
                * far
                * u
        };
        // beside the straight side, ahead of the crease and under the climbing part's first line
        let t = self.lean;
        let slope = (1.0 + t * t).sqrt();
        let beside = |u: f64| {
            let y = self.radius + r * u * u;
            let x = r * slope + self.wall(self.radius + r)
                - (r * r - powi(y - self.radius - r, 2)).sqrt();
            let from = self.wall(y).max(0.0);
            self.climb / 2.0 * (powi(x.max(from), 2) - from * from) * 2.0 * r * u
        };
        // the straight edge below: the corner's kite less the ball's sector
        let half = acos(-t / slope) / 2.0;
        integral(&ring, 0.0, 1.0, M)
            + integral(&beside, 0.0, (1.0 - t / slope).sqrt(), M)
            + r * r * (1.0 / tan(half) - (PI / 2.0 - half)) * -self.bottom
    }
}

// ---- the body ----

fn moved(b: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

impl Shape {
    /// The tunnel climbing by `rise` for `x` in `from..to`, its circle's seam at `seam` degrees.
    fn tunnel(&self, rise: f64, [from, to]: [f64; 2], seam: f64) -> Brep {
        let (s, c) = sin_cos(seam.to_radians());
        let at = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, c, s]);
        let p = |y: f64, z: f64| [y * c + z * s, z * c - y * s];
        let (r, low) = (self.radius, self.bottom - 3.0);
        let outline: Vec<Segment> = vec![
            arc([0.0, 0.0], r, -seam.to_radians(), PI / 2.0),
            line(p(0.0, r), p(-1.0, r)),
            line(p(-1.0, r), p(-1.0, low)),
            line(p(-1.0, low), p(r, low)),
            line(p(r, low), p(r, 0.0)),
        ];
        let level = extrude_in(&at, outline, vec![], from, to);
        if rise == 0.0 {
            return level;
        }
        let on = Vec3::new(1.0, 0.0, rise);
        moved(
            &level,
            &Affine::from_axes(on, Vec3::Y, Vec3::Z, Point3::ORIGIN),
        )
    }

    /// The body, its tunnel in `parts`, each climbing by one rise between two places along `x`.
    fn with(&self, parts: &[(f64, [f64; 2])], seam: f64) -> Brep {
        let size = [2.0 * HALF, self.far - self.near, self.top - self.bottom];
        let mut b = block([-HALF, self.near, self.bottom], size);
        for &(rise, over) in parts {
            b = cut(&b, &self.tunnel(rise, over, seam));
        }
        // what stands behind the wall
        let n = (1.0 + self.lean * self.lean).sqrt();
        let (nx, ny) = (1.0 / n, self.lean / n);
        let at = [
            20.0 * ny - 20.0 * nx,
            self.turn - 20.0 * nx - 20.0 * ny,
            self.bottom - 5.0,
        ];
        let at = frame(at, [0.0, 0.0, 1.0], [nx, ny, 0.0]);
        let behind = crate::sc::with_cx(|cx| {
            let size = [20.0, 40.0, self.top - self.bottom + 10.0].map(mm);
            scx_make::block(&at, size, cx).unwrap().body
        });
        cut(&b, &behind)
    }

    fn bent(&self, seam: f64) -> Brep {
        self.with(&[(0.0, [-3.0, 0.0]), (self.climb, [0.0, 3.0])], seam)
    }

    /// The wall's edges along the tunnel, from the straight side up.
    fn rim(&self, b: &Brep) -> Vec<EdgeId> {
        let mut found: Vec<(f64, EdgeId)> = b
            .edges()
            .filter_map(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let p = curve.point(interval.mid());
                let on = (p.x - self.wall(p.y)).abs() < 1e-7
                    && p.y > self.near + 1e-3
                    && p.y < self.radius + 1e-7
                    && p.z < self.radius + 0.1
                    && p.z > self.bottom + 1e-3;
                on.then_some((p.z, e.id()))
            })
            .collect();
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        found.into_iter().map(|(_, e)| e).collect()
    }
}

fn round(b: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], cx).map(|made| made.done.body)
}

/// The full check finds no fault. Close under the limit two rounds that part by a few thousandths
/// of a radian a mm leave it a pair it cannot decide, which is no fault.
pub fn faultless(what: &str, b: &Brep) {
    let report = crate::sc::with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
}

/// The round of `r` on `edges` takes what the integral says, to `within` of it.
fn takes(what: &str, b: &Brep, edges: &[EdgeId], r: f64, want: f64, how: (Proofs, f64)) -> Brep {
    let got = round(b, edges, r, how.0).unwrap_or_else(|e| panic!("{what} r {r}: {e:?}"));
    let took = vol(b) - vol(&got);
    assert!(
        (took - want).abs() < how.1 * want,
        "{what} r {r}: takes {took}, not {want}"
    );
    got
}

const PROVED: (Proofs, f64) = (Proofs::Prove, 1e-4);
const SAMPLED: (Proofs, f64) = (Proofs::Sample, 1e-3);

/// The ball ends its level round where its foot runs over the crease and turns there into the
/// climbing round, however far before the vertex; past the limit there is the climbing round alone.
#[test]
fn a_round_ends_on_the_strip_and_turns_into_the_climbing_one() {
    let s = SHAPE;
    let (b, l) = (s.bent(0.0), s.limit());
    let edges = s.rim(&b);
    assert!((vol(&b) - s.body_volume()).abs() < 1e-7);
    for r in [0.005, 0.02, 0.5 * l, 0.87 * l, 1.01 * l, 1.5 * l] {
        let got = takes("own", &b, &edges, r, s.taken(r), PROVED);
        sound(&format!("r {r}"), &got);
    }
}

/// Up to the size whose ball leaves the strip just at the tunnel's straight side: there the two
/// rounds part by a thousandth of a radian and less along all their mitre.
#[test]
fn a_round_almost_as_wide_as_the_strip_still_turns() {
    let steep = Shape {
        climb: 0.5,
        ..SHAPE
    };
    let leaning = Shape {
        lean: 0.16,
        ..SHAPE
    };
    for (what, s) in [("own", SHAPE), ("steep", steep), ("leaning", leaning)] {
        let b = s.bent(0.0);
        let r = 0.99 * s.limit();
        let got = takes(what, &b, &s.rim(&b), r, s.taken(r), PROVED);
        faultless(what, &got);
    }
}

/// The vertex higher and lower on the circle, slower and faster climbs, a wall that leans less and
/// more, and no straight side under the circle.
#[test]
fn other_vertices_climbs_and_leans_turn_as_well() {
    let q = SHAPE;
    let shapes = [
        ("vertex 1.6", Shape { turn: 1.6, ..q }, 0.02),
        ("vertex 0.8", Shape { turn: 0.8, ..q }, 0.05),
        ("climb 0.1", Shape { climb: 0.1, ..q }, 0.02),
        ("climb 0.5", Shape { climb: 0.5, ..q }, 0.035),
        (
            "climb 1",
            Shape {
                climb: 1.0,
                lean: 0.25,
                ..q
            },
            0.2229,
        ),
        ("lean 0.04", Shape { lean: 0.04, ..q }, 0.02),
        ("lean 0.16", Shape { lean: 0.16, ..q }, 0.05),
        ("bottom 0", Shape { bottom: 0.0, ..q }, 0.02),
    ];
    for (what, s, r) in shapes {
        let b = s.bent(0.0);
        let got = takes(what, &b, &s.rim(&b), r, s.taken(r), PROVED);
        sound(what, &got);
    }
}

/// Where the circle's seam lies, the order of the picks, how the body is turned and whether its
/// faces are nets change nothing.
#[test]
fn seams_orders_places_and_nets_change_nothing() {
    let (s, r) = (SHAPE, 0.02);
    let want = s.taken(r);
    let one = |what: &str, b: &Brep, edges: &[EdgeId]| {
        sound(what, &takes(what, b, edges, r, want, PROVED));
    };
    for seam in [35.128, 90.0, 180.0] {
        let b = s.bent(seam);
        one(&format!("seam {seam}"), &b, &s.rim(&b));
    }
    let b = s.bent(0.0);
    let e = s.rim(&b);
    assert_eq!(e.len(), 3);
    for order in [[1, 0, 2], [2, 1, 0]] {
        one(&format!("order {order:?}"), &b, &order.map(|i| e[i]));
    }
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, -0.7), 0.937).unwrap();
    one("turned", &moved(&b, &turn), &e);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    one("nets", &twin, &s.rim(&twin));
}

#[test]
fn a_sampled_round_turns_as_well() {
    let s = SHAPE;
    let (b, l) = (s.bent(0.0), s.limit());
    for r in [0.005, 0.02, 0.5 * l, 0.99 * l] {
        let got = takes("sampled", &b, &s.rim(&b), r, s.taken(r), SAMPLED);
        faultless("sampled", &got);
    }
}

/// A ball so large that the crease's end is within its reach of the climbing arc's middle too:
/// the climbing part is no strip for that, and its round takes the whole edge (row PF13600). Up
/// to 1.629: at 1.62998 the ball's foot on the wall comes to the block's side at `y = 3.5` all along
/// the tunnel's straight side.
#[test]
fn a_wide_round_beside_the_strip_is_the_climbing_ones() {
    let q = SHAPE;
    let shapes = [
        ("own", q, vec![0.3, 1.0, 1.629]),
        ("vertex 0.8", Shape { turn: 0.8, ..q }, vec![0.12, 0.6]),
        ("vertex 1.6", Shape { turn: 1.6, ..q }, vec![0.6]),
        ("climb 1", Shape { climb: 1.0, ..q }, vec![0.2, 0.6]),
        ("lean 0.16", Shape { lean: 0.16, ..q }, vec![0.4, 1.6]),
        // the last sections touch the straight side, below the circle
        ("bottom 0", Shape { bottom: 0.0, ..q }, vec![0.1, 0.6, 1.6]),
    ];
    for (what, s, sizes) in shapes {
        let b = s.bent(0.0);
        let edges = s.rim(&b);
        for r in sizes {
            let want = s.taken(r);
            for how in [PROVED, (Proofs::Sample, PROVED.1)] {
                let got = takes(what, &b, &edges, r, want, how);
                sound(&format!("{what} r {r} {:?}", how.0), &got);
            }
        }
    }
}

/// The wide round with the circle's seam elsewhere, the picks in another order, the body turned
/// and on nets.
#[test]
fn a_wide_round_does_not_turn_on_seams_orders_places_or_nets() {
    let (s, r) = (SHAPE, 0.6);
    let want = s.taken(r);
    let one = |what: &str, b: &Brep, edges: &[EdgeId]| {
        sound(what, &takes(what, b, edges, r, want, PROVED));
    };
    for seam in [35.128, 90.0, 180.0] {
        let b = s.bent(seam);
        one(&format!("seam {seam}"), &b, &s.rim(&b));
    }
    let b = s.bent(0.0);
    let e = s.rim(&b);
    assert_eq!(e.len(), 3);
    for order in [[1, 0, 2], [2, 1, 0]] {
        one(&format!("order {order:?}"), &b, &order.map(|i| e[i]));
    }
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, -0.7), 0.937).unwrap();
    one("turned", &moved(&b, &turn), &e);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    one("nets", &twin, &s.rim(&twin));
}

/// A thin slot along the tunnel that ends near the place where the last balls' contact leaves the
/// circle for the straight side: short of the round it changes nothing; where it ends in what the
/// round takes the answer is a refusal or a sound body with the same volume taken, but for the
/// slot's own part of it, which is under a millionth.
#[test]
fn a_thin_slot_that_ends_at_the_last_contact_gives_no_wrong_round() {
    let (s, r) = (
        Shape {
            bottom: 0.0,
            ..SHAPE
        },
        0.6,
    );
    let want = s.taken(r);
    // the last contact is (x, 2, 0); the nearest point to it of the line (x, 2, x / 5)
    let x = s.centre(0.0, s.climb, r)[0];
    let q = x / (1.0 + s.climb * s.climb);
    let z = s.climb * q;
    for (what, end, clear) in [
        ("short of the round", x + 1e-3, true),
        ("in the round", x - 1e-3, false),
        ("5e-6 past the place", q + 5e-6, false),
        ("at the place", q, false),
        ("5e-6 before the place", q - 5e-6, false),
    ] {
        let slot = block([end, 1.9, z - 1e-3], [3.0, 0.2, 2e-3]);
        let b = cut(&s.bent(0.0), &slot);
        let edges = s.rim(&b);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{what} {proofs:?}");
            match round(&b, &edges, r, proofs) {
                Ok(got) => {
                    let took = vol(&b) - vol(&got);
                    assert!(
                        (took - want).abs() < 1e-4 * want,
                        "{what}: {took}, not {want}"
                    );
                    faultless(&what, &got);
                }
                Err(e) => assert!(!clear, "{what}: {e:?}"),
            }
        }
    }
}
