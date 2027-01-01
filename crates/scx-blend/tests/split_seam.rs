// Written for solidcorex. Apache-2.0.
//! A round or chamfer whose band runs across a wall's seam that other features have already
//! split in pieces (row `PF7087`): every piece the band's rail crosses is cut there. The wall
//! is a cylinder's, a cone's, a sphere's or a torus's, with a bore along +X whose mouth is
//! blended and small bores along the seam, none touching another. The volumes are the wall's
//! closed form less the bores and the round, both integrated from the walls' equations
//! ([`Wall::bore`], [`Wall::round`]), so no body of the kernel's is the reference.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, TakenWhole, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn square(x: f64) -> f64 {
    x * x
}

/// The walls, about the z axis, their seam at an angle from +X.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Wall {
    /// r 10 from z 0 to 20.
    Cylinder,
    /// r 12 at z 0 to 10 at z 20.
    Cone,
    /// r 10 about (0, 0, 10).
    Sphere,
    /// Radii 20 and 6 about (0, 0, 10).
    Torus,
}

/// Gauss's 5 points and weights on [-1, 1].
const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// The integral of `f` over [0, `to`] by [`GAUSS`] on 8 panels.
fn along(to: f64, f: impl Fn(f64) -> f64) -> f64 {
    let half = to / 16.0;
    (0..8_i32)
        .flat_map(|k| GAUSS.map(|(x, w)| (half * (f64::from(2 * k + 1) + x), w * half)))
        .map(|(x, w)| w * f(x))
        .sum()
}

/// The integral of the periodic `f` over a turn, at 512 even places.
fn around(f: impl Fn(f64) -> f64) -> f64 {
    let step = TAU / 512.0;
    (0..512_i32).map(|k| f(step * f64::from(k)) * step).sum()
}

impl Wall {
    /// The x of the wall's +X side at (y, z), the wall moved `inward`.
    fn x(self, inward: f64, y: f64, z: f64) -> f64 {
        match self {
            Self::Cylinder => (square(10.0 - inward) - y * y).sqrt(),
            Self::Cone => (square(12.0 - z / 10.0 - inward * 1.01_f64.sqrt()) - y * y).sqrt(),
            Self::Sphere => (square(10.0 - inward) - square(z - 10.0) - y * y).sqrt(),
            Self::Torus => {
                let r = 20.0 + (square(6.0 - inward) - square(z - 10.0)).sqrt();
                (r * r - y * y).sqrt()
            }
        }
    }

    fn solid(self) -> f64 {
        match self {
            Self::Cylinder => 2000.0 * PI,
            Self::Cone => 20.0 / 3.0 * PI * (144.0 + 120.0 + 100.0),
            Self::Sphere => 4000.0 / 3.0 * PI,
            Self::Torus => 2.0 * PI * PI * 20.0 * 36.0,
        }
    }

    /// Where the bores start, inside the wall.
    const fn start(self) -> f64 {
        match self {
            Self::Torus => 20.0,
            _ => 3.0,
        }
    }

    /// The volume a bore of radius `r` along +X at height `z` takes from the wall.
    fn bore(self, z: f64, r: f64) -> f64 {
        around(|a| {
            let (s, c) = fmath::sin_cos(a);
            along(r, |q| q * (self.x(0.0, q * c, z + q * s) - self.start()))
        })
    }

    /// The point of the round `s` of that bore's mouth at the turn `a` about the bore and
    /// `t` of the way (0 to 1) round the ball from its contact with the bore to the wall's: the
    /// ball's centre stands `r + s` from the bore's axis and `s` inside the wall.
    fn ball(self, (z, r, s): (f64, f64, f64), a: f64, t: f64) -> [f64; 3] {
        let (sin, cos) = fmath::sin_cos(a);
        let (y, h) = ((r + s) * cos, z + (r + s) * sin);
        let x = self.x(s, y, h);
        let d = 1e-5;
        let fy = (self.x(s, y + d, h) - self.x(s, y - d, h)) / (2.0 * d);
        let fz = (self.x(s, y, h + d) - self.x(s, y, h - d)) / (2.0 * d);
        let out = Vec3::new(1.0, -fy, -fz);
        let out = out / out.length();
        let to_bore = Vec3::new(0.0, -cos, -sin);
        let w = fmath::acos(out.dot(to_bore));
        let p = Point3::new(x, y, h)
            + (to_bore * fmath::sin((1.0 - t) * w) + out * fmath::sin(t * w)) * (s / fmath::sin(w));
        [p.x, p.y, p.z]
    }

    /// The volume the round `s` of that bore's mouth takes: the height of the wall over the
    /// ball's sweep, over the patch it covers seen along x.
    fn round(self, bore: (f64, f64, f64)) -> f64 {
        let d = 1e-4;
        around(|a| {
            along(1.0, |t| {
                let [x, y, z] = self.ball(bore, a, t);
                let [a1, a0] = [a + d, a - d].map(|a| self.ball(bore, a, t));
                let [t1, t0] = [t + d, t - d].map(|t| self.ball(bore, a, t));
                let area = (a1[1] - a0[1]) * (t1[2] - t0[2]) - (a1[2] - a0[2]) * (t1[1] - t0[1]);
                (self.x(0.0, y, z) - x) * area.abs() / (4.0 * d * d)
            })
        })
    }
}

/// One case: a wall with its seam at `seam` degrees, all lengths by `scale`; a bore `main`
/// (height, radius) along +X, and bores `side` along the seam.
#[derive(Debug, Clone, Copy)]
struct Case<'a> {
    wall: Wall,
    seam: f64,
    scale: f64,
    main: (f64, f64),
    side: &'a [(f64, f64)],
}

impl Case<'_> {
    fn turned(&self) -> Vec3 {
        let (s, c) = fmath::sin_cos(self.seam.to_radians());
        Vec3::new(c, s, 0.0)
    }

    fn body(&self) -> Brep {
        let k = self.scale;
        let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z * k), Vec3::Z, self.turned()).unwrap();
        with_cx(|cx| match self.wall {
            Wall::Cylinder => {
                scx_make::cylinder(&at(0.0), mm(10.0 * k), mm(20.0 * k), cx)
                    .unwrap()
                    .body
            }
            Wall::Cone => {
                scx_make::cone(&at(0.0), [mm(12.0 * k), mm(10.0 * k)], mm(20.0 * k), cx)
                    .unwrap()
                    .body
            }
            Wall::Sphere => scx_make::sphere(&at(10.0), mm(10.0 * k), cx).unwrap().body,
            Wall::Torus => {
                scx_make::torus(&at(10.0), mm(20.0 * k), mm(6.0 * k), cx)
                    .unwrap()
                    .body
            }
        })
    }

    /// `b` less a bore of `(height, radius)` along `dir`.
    fn bored(&self, b: &Brep, dir: Vec3, (z, r): (f64, f64)) -> Brep {
        let k = self.scale;
        let from = Point3::new(0.0, 0.0, z * k) + dir * (self.wall.start() * k);
        let frame = Frame::new(from, dir, Vec3::Z).unwrap();
        with_cx(|cx| {
            let tool = scx_make::cylinder(&frame, mm(r * k), mm(20.0 * k), cx)
                .unwrap()
                .body;
            boolean(b, &tool, BooleanOp::Subtract, cx).unwrap().body
        })
    }

    fn side_bored(&self, b: &Brep) -> Brep {
        self.side
            .iter()
            .fold(b.clone(), |b, &at| self.bored(&b, self.turned(), at))
    }

    /// The edges of the main bore's mouth: on its wall, `r` about its axis.
    fn mouth(&self, b: &Brep) -> Vec<EdgeId> {
        let (k, (z, r)) = (self.scale, self.main);
        b.edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let step = interval.length() / 6.0;
                (0..=6_i32).all(|i| {
                    let p = curve.point(interval.min() + step * f64::from(i));
                    let on = fmath::hypot(p.y, p.z - z * k) - r * k;
                    let wall = p.x - k * self.wall.x(0.0, p.y / k, p.z / k);
                    on.abs() < 1e-4 * k && wall.abs() < 1e-4 * k
                })
            })
            .map(scx_brep::Edge::id)
            .collect()
    }

    fn blended(&self, b: &Brep, size: Size, section: Section) -> Result<Brep, String> {
        let edges = self.mouth(b);
        assert!(!edges.is_empty(), "{self:?}: no mouth");
        with_cx(|cx| {
            let asks = [BlendAsk {
                edges,
                size,
                section,
            }];
            blend_with(b, &asks, &BlendOptions::default(), cx)
                .map(|m| m.done.body)
                .map_err(|e| format!("{e:?}"))
        })
    }

    fn round(&self, b: &Brep, r: f64) -> Brep {
        self.blended(b, Size::Radius(mm(r * self.scale)), Section::Circle)
            .unwrap_or_else(|e| panic!("{self:?}: {e}"))
    }

    fn truth(&self, r: f64) -> f64 {
        let (z, bore) = self.main;
        let side: f64 = self.side.iter().map(|&(z, r)| self.wall.bore(z, r)).sum();
        let one =
            self.wall.solid() - self.wall.bore(z, bore) - self.wall.round((z, bore, r)) - side;
        one * self.scale * square(self.scale)
    }

    /// The seam's pieces on the wall's face, each as the heights it runs between, in the order
    /// the face's loop passes them going up, and checked to be used once each way.
    fn seam_heights(&self, b: &Brep) -> Vec<[f64; 2]> {
        let wall = b
            .faces()
            .find(|f| match (self.wall, f.surface()) {
                (Wall::Cylinder, Surface::Cylinder(c)) => c.radius().mm() > 9.0 * self.scale,
                (Wall::Cone, Surface::Cone(_))
                | (Wall::Sphere, Surface::Sphere(_))
                | (Wall::Torus, Surface::Torus(_)) => true,
                _ => false,
            })
            .expect("the wall");
        let mut up: Vec<(EdgeId, [f64; 2])> = Vec::new();
        let mut down: Vec<EdgeId> = Vec::new();
        for l in wall.loops() {
            let uses: Vec<_> = l.uses().collect();
            for u in &uses {
                if uses
                    .iter()
                    .filter(|x| x.edge().id() == u.edge().id())
                    .count()
                    != 2
                {
                    continue;
                }
                let [a, z] = [u.start(), u.end()].map(|v| v.point().z / self.scale);
                if z > a {
                    up.push((u.edge().id(), [a, z]));
                } else {
                    down.push(u.edge().id());
                }
            }
        }
        down.reverse();
        let ids: Vec<EdgeId> = up.iter().map(|(e, _)| *e).collect();
        let turn = down
            .iter()
            .position(|e| Some(e) == ids.first())
            .unwrap_or(0);
        down.rotate_left(turn);
        let first = up.iter().map(|(_, h)| h[0]).fold(f64::MAX, f64::min);
        let turn = up.iter().position(|(_, h)| h[0] <= first).unwrap_or(0);
        assert_eq!(
            ids, down,
            "{self:?}: each piece once each way, in one order"
        );
        up.rotate_left(turn);
        up.into_iter().map(|(_, h)| h).collect()
    }

    /// `out` checked in full and at the truth's volume, to its resolution over its area.
    fn assert_right(&self, out: &Brep, truth: f64) {
        let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{self:?}: {:?}", report.list);
        let area = match self.wall {
            Wall::Torus => 5000.0,
            _ => 2300.0,
        } * square(self.scale);
        let v = vol(out);
        assert!(
            (v - truth).abs() <= area * 1e-6,
            "{self:?}: volume {v}, truth {truth}"
        );
    }
}

/// The heights of the round's rail (r 1 on the bore (12, 2)) on the cylinder's ruling at
/// `seam` degrees: the ball's centre on the cylinder r 9 at that angle, 3 from the bore's
/// axis.
fn rail_heights(seam: f64) -> [f64; 2] {
    let y = 9.0 * fmath::sin(seam.to_radians());
    let h = (9.0 - y * y).sqrt();
    [12.0 - h, 12.0 + h]
}

fn assert_heights(got: &[[f64; 2]], want: &[[f64; 2]]) {
    assert_eq!(got.len(), want.len(), "{got:?}, not {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            g.iter().zip(w).all(|(a, b)| (a - b).abs() < 1e-5),
            "{got:?}, not {want:?}"
        );
    }
}

const MAIN: (f64, f64) = (12.0, 2.0);
const BELOW: (f64, f64) = (4.0, 1.5);
const ABOVE: (f64, f64) = (17.0, 1.0);

/// The quadrature against the pin's volumes of two of its valid bodies.
#[test]
fn the_truth_agrees_with_the_pins_bodies() {
    let mut case = Case {
        wall: Wall::Cylinder,
        seam: 14.0,
        scale: 1.0,
        main: MAIN,
        side: &[],
    };
    // the pin's bores start at 5 and 6, these at 3
    let main = 2.0 * 4.0 * PI;
    let side = 3.0 * 2.25 * PI;
    let one = case.truth(1.0) + main;
    assert!((one - 6_216.634_036).abs() < 2e-5, "{one}");
    case.side = &[BELOW];
    let two = case.truth(1.0) + main + side;
    assert!((two - 6_188.559_069).abs() < 2e-5, "{two}");
}

/// The seam split below the rail, above it, and both: the pieces left are the ruling's
/// stretches outside the bores and the rail, in order, and the body is right.
#[test]
fn a_round_across_a_split_seam_cuts_the_piece_it_crosses() {
    let [lo, hi] = rail_heights(14.0);
    let below: &[[f64; 2]] = &[[0.0, 2.5], [5.5, lo], [hi, 20.0]];
    let above: &[[f64; 2]] = &[[0.0, lo], [hi, 16.0], [18.0, 20.0]];
    let both: &[[f64; 2]] = &[[0.0, 2.5], [5.5, lo], [hi, 16.0], [18.0, 20.0]];
    let sides: [(&[(f64, f64)], _); 3] = [
        (&[BELOW], below),
        (&[ABOVE], above),
        (&[BELOW, ABOVE], both),
    ];
    for (side, want) in sides {
        let case = Case {
            wall: Wall::Cylinder,
            seam: 14.0,
            scale: 1.0,
            main: MAIN,
            side,
        };
        let truth = case.truth(1.0);
        let main = case.bored(&case.body(), Vec3::X, MAIN);
        let out = case.round(&case.side_bored(&main), 1.0);
        case.assert_right(&out, truth);
        assert_heights(&case.seam_heights(&out), want);
        // the other order: the seam cut by the round first, then by the bores
        let out = case.side_bored(&case.round(&main, 1.0));
        case.assert_right(&out, truth);
        assert_heights(&case.seam_heights(&out), want);
    }
}

/// The seam split at a vertex that joins two pieces and nothing else, below the rail, in the
/// band, and on the rail itself: the vertex in the band goes with it, the one on the rail is
/// one crossing.
#[test]
fn a_seam_split_before_on_and_after_the_rail_is_cut_once() {
    let case = Case {
        wall: Wall::Cylinder,
        seam: 14.0,
        scale: 1.0,
        main: MAIN,
        side: &[],
    };
    let [lo, hi] = rail_heights(14.0);
    let truth = case.truth(1.0);
    let main = case.bored(&case.body(), Vec3::X, MAIN);
    let seam = main
        .edges()
        .find(|e| {
            let mut f = e.fins();
            matches!((f.next(), f.next()), (Some(a), Some(b)) if a.face == b.face)
                && fmath::hypot(e.start().point().x, e.start().point().y) > 9.0
        })
        .expect("the post's seam");
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        panic!("the seam has a curve")
    };
    let up = curve.point(interval.max()).z > curve.point(interval.min()).z;
    let place = |z: f64| {
        let t = if up { z } else { 20.0 - z } / 20.0;
        interval.min() + t * interval.length()
    };
    let cases: [(f64, &[[f64; 2]]); 5] = [
        (6.0, &[[0.0, 6.0], [6.0, lo], [hi, 20.0]]),
        (lo, &[[0.0, lo], [hi, 20.0]]),
        (12.0, &[[0.0, lo], [hi, 20.0]]),
        (hi, &[[0.0, lo], [hi, 20.0]]),
        (17.0, &[[0.0, lo], [hi, 17.0], [17.0, 20.0]]),
    ];
    for (z, want) in cases {
        let mut draft = main.edit();
        draft.split_edge(seam.id(), place(z)).unwrap();
        let b = draft.finish(&Document::default()).unwrap().0;
        let out = case.round(&b, 1.0);
        case.assert_right(&out, truth);
        assert_heights(&case.seam_heights(&out), want);
    }
}

/// A chamfer of the mouth, whole seam and split: the same faces taken, so the split seam's
/// volume is the whole one's less the small bore.
#[test]
fn a_chamfer_across_a_split_seam_cuts_the_piece_it_crosses() {
    let volume = |side: &[(f64, f64)], seam: f64| {
        let case = Case {
            wall: Wall::Cylinder,
            seam,
            scale: 1.0,
            main: MAIN,
            side,
        };
        let b = case.side_bored(&case.bored(&case.body(), Vec3::X, MAIN));
        let size = Size::Chamfer(Chamfer::Equal(mm(1.0)));
        let out = case
            .blended(&b, size, Section::Chord)
            .unwrap_or_else(|e| panic!("{case:?}: {e}"));
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{case:?}: {:?}", report.list);
        (vol(&out), case.seam_heights(&out).len())
    };
    let (far, _) = volume(&[], 180.0);
    let (split, pieces) = volume(&[BELOW, ABOVE], 14.0);
    let side = Wall::Cylinder.bore(BELOW.0, BELOW.1) + Wall::Cylinder.bore(ABOVE.0, ABOVE.1);
    assert_eq!(pieces, 4);
    assert!(
        (split - (far - side)).abs() < 2e-3,
        "{split}, {far} less {side}"
    );
}

/// The other walls, their seams split below and above the rail.
#[test]
fn a_round_across_a_cone_s_and_a_sphere_s_split_seam_is_right() {
    for wall in [Wall::Cone, Wall::Sphere] {
        let case = Case {
            wall,
            seam: 14.0,
            scale: 1.0,
            main: MAIN,
            side: &[BELOW, ABOVE],
        };
        let b = case.side_bored(&case.bored(&case.body(), Vec3::X, MAIN));
        let out = case.round(&b, 1.0);
        case.assert_right(&out, case.truth(1.0));
        assert_eq!(case.seam_heights(&out).len(), 4, "{wall:?}");
    }
}

/// A torus with its seams at `seam` degrees, the bore `main` and small ones on its meridian.
fn torus_case(seam: f64, main: (f64, f64), side: &[(f64, f64)]) -> (Case<'_>, Brep) {
    let case = Case {
        wall: Wall::Torus,
        seam,
        scale: 1.0,
        main,
        side,
    };
    let b = case.side_bored(&case.bored(&case.body(), Vec3::X, main));
    (case, b)
}

/// A torus's two seams, the meridian and the outer equator: the rail crosses the equator
/// alone, the meridian alone, whole and split, and round the corner where they meet, which
/// goes with the hole. The bore itself stands clear of both seams.
#[test]
fn a_round_across_a_torus_s_seams_is_right() {
    for (seam, main, r, side) in [
        (180.0, (12.0, 1.5), 1.0, &[][..]),
        (3.6, (12.5, 1.0), 0.5, &[]),
        (3.6, (12.5, 1.0), 0.5, &[(6.5, 0.5)]),
        (3.6, (11.7, 1.5), 1.0, &[]),
    ] {
        let (case, b) = torus_case(seam, main, side);
        case.assert_right(&case.round(&b, r), case.truth(r));
    }
}

/// A round whose rail comes down to a torus's outer equator and does not cross it (row `PF7166`):
/// the rail and the equator are split at the touch and joined there, and nothing of either is
/// left out. The body has 9 edges, 2 more than away from the equator: each of the two that
/// touch is two.
#[test]
fn a_rail_that_touches_a_torus_s_equator_is_joined_to_it() {
    // the equator is at 10, the rail's lowest at `bore + r` under the bore's axis; the last four were
    // refused or not by the last digits of the rail's fit (row PF9561)
    for (bore, r) in [
        (1.0, 1.0),
        (1.5, 0.5),
        (1.0, 0.6),
        (1.0, 1.1),
        (1.2, 0.7),
        (1.2, 0.9),
    ] {
        let main = (10.0 + bore + r, bore);
        let (case, b) = torus_case(180.0, main, &[]);
        let out = case.round(&b, r);
        case.assert_right(&out, case.truth(r));
        assert_eq!(out.edges().count(), 9, "{main:?} {r}");
    }
}

/// A rail that crosses both of a torus's seams with their corner just outside it: the wall
/// between the corner and the rail hangs on the rest only across the seams. Three of the four
/// stretches from the corner stay and one goes, so the face is one (row PF12387; refused before).
#[test]
fn a_rail_beside_a_torus_s_corner_leaves_one_face() {
    let (case, b) = torus_case(4.5, (12.0, 1.5), &[]);
    let out = case.round(&b, 1.0);
    case.assert_right(&out, case.truth(1.0));
}

/// The split seam at 2000 times the size.
#[test]
fn a_round_across_a_split_seam_is_right_at_2000_times_the_size() {
    let case = Case {
        wall: Wall::Cylinder,
        seam: 14.0,
        scale: 2000.0,
        main: MAIN,
        side: &[BELOW, ABOVE],
    };
    let b = case.side_bored(&case.bored(&case.body(), Vec3::X, MAIN));
    let out = case.round(&b, 1.0);
    case.assert_right(&out, case.truth(1.0));
    assert_eq!(case.seam_heights(&out).len(), 4);
}

/// A post of radius 10 cut across along Y by cylinders of radius 10 with their axes at x 10.
struct Cross<'a> {
    height: f64,
    /// The cylinders' axes' heights.
    cuts: &'a [f64],
    /// The lowest of the slots, where there are any.
    slots: Option<f64>,
}

/// One cylinder through the post's top.
const RING: Cross<'static> = Cross {
    height: 20.0,
    cuts: &[15.0],
    slots: Some(0.4),
};

/// The same post with no slot.
const PLAIN: Cross<'static> = Cross {
    height: 20.0,
    cuts: &[15.0],
    slots: None,
};

/// `cross` with the cuts' edges rounded `r` and the post's seam `seam` degrees round. Four shallow
/// slots, 90 degrees apart, meet every full-height ruling, so the seam is in pieces.
fn crossed(cross: &Cross<'_>, seam: f64, r: f64) -> Result<Brep, String> {
    with_cx(|cx| {
        let b = cut_post(cross, seam, cx);
        let edges = cut_edges(&b);
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        blend_with(&b, &asks, &BlendOptions::default(), cx)
            .map(|b| b.done.body)
            .map_err(|e| format!("{e:?}"))
    })
}

/// The post of [`crossed`] before its round.
fn cut_post(cross: &Cross<'_>, seam: f64, cx: &mut Cx<'_>) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let post = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let mut b = scx_make::cylinder(&post, mm(10.0), mm(cross.height), cx)
        .unwrap()
        .body;
    let slots = cross
        .slots
        .map(|at| [(0_i32, at), (1, at + 1.0), (2, at), (3, at + 1.0)]);
    for (k, z) in slots.into_iter().flatten() {
        let (s, c) = fmath::sin_cos((56.0 + 90.0 * f64::from(k)).to_radians());
        let out = Vec3::new(c, s, 0.0);
        // From its chord plane, 7.01 from the axis, outward; 24 long and 0.6 high.
        let from = Point3::new(0.0, 0.0, z) + out * 7.01 - Vec3::Z.cross(out) * 12.0;
        let at = Frame::new(from, Vec3::Z, out).unwrap();
        let slot = scx_make::block(&at, [mm(10.0), mm(24.0), mm(0.6)], cx)
            .unwrap()
            .body;
        b = boolean(&b, &slot, BooleanOp::Subtract, cx).unwrap().body;
    }
    for &z in cross.cuts {
        let at = Frame::new(Point3::new(10.0, -15.0, z), Vec3::Y, Vec3::X).unwrap();
        let tool = scx_make::cylinder(&at, mm(10.0), mm(30.0), cx)
            .unwrap()
            .body;
        b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    b
}

/// The edges of a post's cuts.
fn cut_edges(b: &Brep) -> Vec<EdgeId> {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Cylinder(c)
            if c.frame().z().as_vec().dot(Vec3::Y).abs() > 0.5)
        })
        .flat_map(|f| {
            f.loops()
                .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                .collect::<Vec<_>>()
        })
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect()
}

/// Two cylinders through a post, both open at its ends.
const BOTH: Cross<'static> = Cross {
    height: 52.0,
    cuts: &[8.0, 44.0],
    slots: Some(24.0),
};

/// Two cylinders through a post, the lower one a whole ring clear of both ends.
const OVER: Cross<'static> = Cross {
    height: 52.0,
    cuts: &[15.0, 44.0],
    slots: Some(0.4),
};

/// Where a cut's round of radius `r` ends on the post, from the cut's axis up, `seam` degrees round:
/// the ball's centre there, `r` inside the post and `10 + r` from the cut's axis.
fn rail_over(seam: f64, r: f64) -> f64 {
    let x = 10.0 - (10.0 - r) * fmath::cos(seam.to_radians());
    (square(10.0 + r) - x * x).sqrt()
}

/// `out` is Full clean, of volume `want`, with these counts of faces, edges and vertices, and the seam
/// where `heights` say.
fn assert_cut(out: &Brep, want: f64, count: (usize, usize, usize), heights: &[[f64; 2]]) {
    let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    let v = vol(out);
    assert!((v - want).abs() <= 2e-5, "{v}, truth {want}");
    let got = (
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    );
    assert_eq!(got, count);
    let got = heights_of(out);
    let near = |(a, b): (&[f64; 2], &[f64; 2])| a.iter().zip(b).all(|(a, b)| (a - b).abs() <= 1e-4);
    assert!(
        got.len() == heights.len() && got.iter().zip(heights).all(near),
        "{got:?}, {heights:?}"
    );
}

/// Four crossings, two edges each across the seam and back, each with the seam's own end on a rim past
/// it: both end stretches have a loop on each side and go, the stretch between the cuts stays, and
/// neither rim keeps a vertex where the seam ended.
#[test]
fn a_seam_crossed_four_times_keeps_the_stretch_between_the_cuts() {
    let far = vol(&crossed(&BOTH, 180.0, 1.45).unwrap());
    for seam in [90.5, 96.0, 98.0] {
        let h = rail_over(seam, 1.45);
        let heights = [[8.0 + h, 24.0], [24.6, 44.0 - h]];
        let out = crossed(&BOTH, seam, 1.45).unwrap_or_else(|e| panic!("{seam}: {e}"));
        assert_cut(&out, far, (21, 48, 32), &heights);
    }
}

/// Four crossings, the lower two of one hole: the seam goes on past the hole, and only the stretch from
/// the last crossing to the rim goes. The volume is the two-ended post's with one of its cuts whole.
#[test]
fn a_seam_goes_on_past_a_hole_and_ends_below_an_open_cut() {
    // What one whole cut takes with its rounds: slices of the post square to its axis, less the
    // slices of the ball's sweep, integrated along it. No body of the kernel's.
    let whole = 2_353.403_557_7;
    // The four slots: a segment of the post past a chord 7.01 from its axis, 0.6 high.
    let slot = 100.0 * fmath::acos(0.701) - 7.01 * (100.0_f64 - square(7.01)).sqrt();
    let post = 5_200.0 * PI - 2.4 * slot;
    let both = vol(&crossed(&BOTH, 180.0, 1.45).unwrap());
    let truth = post - whole - 0.5 * (post - both);
    for seam in [90.5, 96.0, 98.0] {
        let h = rail_over(seam, 1.45);
        let heights = [[0.0, 0.4], [1.0, 15.0 - h], [15.0 + h, 44.0 - h]];
        let out = crossed(&OVER, seam, 1.45).unwrap_or_else(|e| panic!("{seam}: {e}"));
        assert_cut(&out, truth, (20, 45, 30), &heights);
    }
}

/// The heights the post's seam runs between, from the bottom.
fn heights_of(b: &Brep) -> Vec<[f64; 2]> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    for f in b.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        if c.frame().z().as_vec().dot(Vec3::Z).abs() < 0.5 {
            continue;
        }
        let uses: Vec<EdgeId> = f
            .loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .collect();
        for e in b.edges() {
            if uses.iter().filter(|&&u| u == e.id()).count() == 2
                && let EdgeShape::Curve { curve, interval } = e.shape()
            {
                let (p, q) = (curve.point(interval.min()).z, curve.point(interval.max()).z);
                out.push([p.min(q), p.max(q)]);
            }
        }
    }
    out.sort_by(|a, b| a[0].total_cmp(&b[0]));
    out
}

/// Two crossings: a rail that bulges over the seam and comes back leaves a strip of the wall across
/// it, up to the top. The stretch of the seam above has a loop on each side, both its ends on both, so
/// it goes, with the vertex the seam had on the top rim. The volume is the pin's, and that of the
/// post with its seam on the far side.
#[test]
fn a_seam_crossed_twice_ends_at_the_first_crossing() {
    for (r, pin) in [(1.45, 4_268.404_742), (1.5, 4_265.697_747)] {
        let out = crossed(&RING, 90.5, r).unwrap();
        let (v, far) = (vol(&out), vol(&crossed(&RING, 180.0, r).unwrap()));
        assert!((v - pin).abs() <= 2e-3, "{r}: {v}, the pin {pin}");
        // The seam keeps its place (rows PF7121, PF7144): it ends at the rail there.
        let heights = [[0.0, 0.4], [1.0, 15.0 - rail_over(90.5, r)]];
        assert_cut(&out, far, (18, 39, 26), &heights);
    }
}

/// A seam whose foot on the top rim goes with the round's corner (row `PF7121`; the first is Brett's
/// report, r 1.45 at 95 degrees). It keeps its place and ends where the round leaves the wall under it,
/// at every angle the same body: 18 faces, 39 edges, 26 vertices. At 95 degrees the border of what
/// the round takes passes over the seam three times: out by the corner's edge, in and out again by
/// the rail. The piece of wall between the first two is kept and has no seam. One rail alone never
/// passes three times: it is met at 15 +- `rail_over`.
#[test]
fn a_seam_whose_foot_goes_with_the_corner_ends_at_the_rail() {
    // The rail stands over the seam under the top at the first and not at the second.
    assert!(rail_over(95.0, 1.45) < 5.0 && rail_over(91.0, 1.45) > 5.0);
    for (r, pin, seams) in [
        (1.45, 4_268.404_742, &[95.0, 91.0][..]),
        (
            2.0,
            4_233.945_700,
            &[91.0, 93.0, 95.0, 97.0, 98.0, 99.0][..],
        ),
    ] {
        let far = vol(&crossed(&RING, 180.0, r).unwrap());
        assert!((far - pin).abs() <= 2e-5, "{r}: {far}, the pin {pin}");
        for &seam in seams {
            let out = crossed(&RING, seam, r).unwrap_or_else(|e| panic!("{r}, {seam}: {e}"));
            let end = 15.0 - rail_over(seam, r);
            assert_cut(&out, far, (18, 39, 26), &[[0.0, 0.4], [1.0, end]]);
        }
    }
}

/// The seam keeps its place where it was once turned further into the round (row `PF7144`), and
/// where its foot stays on the rim and the rail passes over it twice (100 and 101 degrees). At 101
/// degrees two of the slots cut it, so it is in one piece more.
#[test]
fn a_seam_beside_the_ring_s_round_keeps_its_place() {
    let low: &[[f64; 2]] = &[[0.0, 0.4]];
    let both: &[[f64; 2]] = &[[0.0, 0.4], [1.0, 1.4]];
    for (r, seam, under, last, count) in [
        (1.45, 90.5, low, 1.0, (18, 39, 26)),
        (1.6, 91.0, low, 1.0, (18, 39, 26)),
        (2.0, 100.0, low, 1.0, (18, 39, 26)),
        (2.0, 101.0, both, 2.0, (18, 42, 28)),
    ] {
        let far = vol(&crossed(&RING, 180.0, r).unwrap());
        let out = crossed(&RING, seam, r).unwrap_or_else(|e| panic!("{r}, {seam}: {e}"));
        let end = 15.0 - rail_over(seam, r);
        assert_cut(&out, far, count, &[under, &[[last, end]]].concat());
    }
}

/// A post with a ring below, cut by a cylinder of radius 10 through its top and below that by one of 40,
/// down to a floor at -5, the edges of both cuts and of the floor rounded 2, its seam `off` along the wall
/// from 95 degrees. Four slots below hold the seam. The long cut's round comes to the seam's ruling at
/// 95 degrees, 2 up, and turns back there. The seam's foot goes with the upper cut's corner.
/// The body is checked in full, in the mode it is made in.
fn long_cut_beside_the_seam(turn: f64, off: f64, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (s, c) = fmath::sin_cos(turn.to_radians() + off / 10.0);
    let post = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::new(c, s, 0.0));
    let mut b = scx_make::cylinder(&post.unwrap(), mm(10.0), mm(40.0), cx)
        .unwrap()
        .body;
    for (k, z) in [(0_i32, -19.6), (1, -18.6), (2, -19.6), (3, -18.6)] {
        let (s, c) = fmath::sin_cos((56.0 + 90.0 * f64::from(k)).to_radians());
        let out = Vec3::new(c, s, 0.0);
        let from = Point3::new(0.0, 0.0, z) + out * 7.01 - Vec3::Z.cross(out) * 12.0;
        let at = Frame::new(from, Vec3::Z, out).unwrap();
        let slot = scx_make::block(&at, [mm(10.0), mm(24.0), mm(0.6)], cx)
            .unwrap()
            .body;
        b = boolean(&b, &slot, BooleanOp::Subtract, cx).unwrap().body;
    }
    let long = 42.0 + 8.0 * fmath::cos(95.0_f64.to_radians());
    for (x, z, r) in [(10.0, 15.0, 10.0), (long, 2.0, 40.0)] {
        let at = Frame::new(Point3::new(x, -15.0, z), Vec3::Y, Vec3::X).unwrap();
        let tool = scx_make::cylinder(&at, mm(r), mm(30.0), cx).unwrap().body;
        let at = Frame::new(Point3::new(-50.0, -20.0, -5.0), Vec3::Z, Vec3::X).unwrap();
        let above = scx_make::block(&at, [mm(100.0), mm(40.0), mm(40.0)], cx)
            .unwrap()
            .body;
        let tool = boolean(&tool, &above, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    let floor = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z + 5.0).abs() < 1e-9);
    let mut edges = cut_edges(&b);
    edges.extend(b.faces().filter(floor).flat_map(|f| {
        f.loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    }));
    edges.sort_unstable();
    edges.dedup();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let out = blend_with(&b, &[ask], &BlendOptions::default(), cx)
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let report = scx_check::check(&out, cx, Scope::Full).unwrap();
    assert!(report.is_clean(), "{turn} {off}: {report:?}");
    Ok(out)
}

/// The long cut's rail stands within micrometres of the seam, its pcurve on one side: within its gap it
/// could touch the seam or pass over it. A sampled rail's miss is taken, and owes for it
/// (`insert/seam_foot.rs`), so the seam ends at the upper cut's rail, where it does with the long one
/// clear of it by 0.01.
#[test]
fn a_seam_ends_at_one_rail_with_another_beside_it() {
    let far = vol(&long_cut_beside_the_seam(5.0, 0.0, Proofs::Sample).unwrap());
    for off in [0.0, 1e-7, 1e-6, 3e-6, 1e-2] {
        let out = long_cut_beside_the_seam(95.0, off, Proofs::Sample);
        let out = out.unwrap_or_else(|e| panic!("{off}: {e}"));
        let v = vol(&out);
        assert!((v - far).abs() <= 2e-5, "{off}: {v}, {far}");
        let end = 15.0 - rail_over(95.0 + (off / 10.0).to_degrees(), 2.0);
        let got = heights_of(&out);
        assert!(
            (got.last().unwrap()[1] - end).abs() < 1e-4,
            "{off}: {got:?}"
        );
    }
}

/// The seam ends on the cut's own edge, and the cut has taken the seam's short end above it: the
/// vertex that end stood on parts the edge and has no other edge (row `PF7705`). The two pieces are
/// one edge to the round, so the piece beside the corner, 0.25 long at 83 degrees, needs no section of
/// its own. The seam keeps its place, ends at the rail, and does not part the round where it still ends
/// on the edge: the body is that of the post with its seam on the far side.
#[test]
fn a_vertex_the_seam_left_on_the_cut_is_no_corner() {
    for (r, seams) in [(1.45, &[83.0, 276.0][..]), (2.0, &[83.0, 86.0, 277.0][..])] {
        let far = vol(&crossed(&RING, 180.0, r).unwrap());
        for &seam in seams {
            let out = crossed(&RING, seam, r).unwrap_or_else(|e| panic!("{r}, {seam}: {e}"));
            let end = 15.0 - rail_over(seam, r);
            assert_cut(&out, far, (18, 39, 26), &[[0.0, 0.4], [1.0, end]]);
        }
    }
}

/// The same post's cut chamfered 2.76, the seam 13 degrees from the cut's corner: one chamfer across the
/// seam in both modes, on the post and on its exact net (row `PF9123`). The two pieces of the blended
/// edge are fits of one curve, 7e-5 per mm apart in their curvature at the seam, and the chamfer is not
/// parted for that. The truth is the integral of row `PF8804`, the chamfer 2.76 along each face at every
/// station.
#[test]
fn a_chamfer_the_seam_meets_beside_its_corner_is_one() {
    for (net, proofs) in [
        (false, Proofs::Prove),
        (false, Proofs::Sample),
        (true, Proofs::Prove),
        (true, Proofs::Sample),
    ] {
        let doc = Document::default();
        let mut settings = Settings::new().with_proofs(proofs);
        settings.disable_geometry_promotion = net;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = cut_post(&RING, 68.87, cx);
        let edges = cut_edges(&b);
        let b = if net {
            scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
        } else {
            b
        };
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(2.76))),
            section: Section::Chord,
        };
        let out = blend_with(&b, &[ask], &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body;
        let how = format!("net {net}, {proofs:?}");
        let full = scx_check::check(&out, cx, Scope::Full).unwrap();
        assert!(full.is_clean(), "{how}: {full:?}");
        let v = vol(&out);
        assert!((v - 4_054.805_118).abs() < 1e-4, "{how}: {v}");
        let got = (
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        );
        // on the net each of the chamfer's rails keeps a vertex where the two pieces met, as a round's do
        // there: the net's exact pcurves are not joined
        let want = if net { (18, 41, 28) } else { (18, 39, 26) };
        assert_eq!(got, want, "{how}");
    }
}

/// A post of radius 5, or the block about that hole, its wall's seam `seam` degrees round, cut by a wide
/// trough along Y and a step over x 3 to 23, made under Sample; with the trough's edges on the wall.
fn troughed(hole: bool, seam: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let mut b = scx_make::cylinder(&at, mm(5.0), mm(12.0), cx).unwrap().body;
    if hole {
        let at = Frame::new(Point3::new(-10.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at, [20.0, 20.0, 12.0].map(mm), cx).unwrap();
        b = boolean(&block.body, &b, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
    }
    let at = Frame::new(Point3::new(4.0, -30.0, 20.0), Vec3::Y, Vec3::X).unwrap();
    let trough = scx_make::cylinder(&at, mm(12.5), mm(60.0), cx)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(3.0, -20.0, 4.0), Vec3::Z, Vec3::X).unwrap();
    let step = scx_make::block(&at, [20.0, 40.0, 20.0].map(mm), cx)
        .unwrap()
        .body;
    for tool in [&trough, &step] {
        b = boolean(&b, tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    let axis = |f: scx_brep::FaceId| match b.face(f).unwrap().surface() {
        Surface::Cylinder(c) => Some(c.frame().z().as_vec().dot(Vec3::Y).abs() > 0.5),
        _ => None,
    };
    let edges = b
        .edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| axis(f.face)).collect();
            on.contains(&Some(true)) && on.contains(&Some(false))
        })
        .map(scx_brep::Edge::id)
        .collect();
    (b, edges)
}

/// A blend whose edge the wall's seam parts, both its ends on plane faces, is the blend of the edge the seam
/// is not on: the same faces and solid, in every mode it is asked in (row `PF9123`). The post's
/// chamfer goes on past its last edge along that edge's own curve; the hole's round has its two rails end
/// apart on one plane, each read by its own ball.
#[test]
fn a_blend_a_seam_parts_between_flat_ends_is_the_unparted_one() {
    let chamfer = (Size::Chamfer(Chamfer::Equal(mm(0.5))), Section::Chord);
    let round = (Size::Radius(mm(0.5)), Section::Circle);
    for (hole, seam, (size, section), runs) in [
        (
            false,
            100.0,
            chamfer,
            vec![(true, Proofs::Prove), (true, Proofs::Sample)],
        ),
        (
            true,
            60.0,
            round,
            vec![
                (false, Proofs::Prove),
                (true, Proofs::Prove),
                (true, Proofs::Defer),
                (true, Proofs::Sample),
            ],
        ),
    ] {
        for (net, proofs) in runs {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let how = format!("hole {hole}, net {net}, {proofs:?}");
            let mut of = |seam: f64, parts: usize| {
                // the part is one for both modes, so that the blend alone differs
                let (b, edges) = troughed(hole, seam);
                assert_eq!(edges.len(), parts, "{how}, seam {seam}");
                let b = if net {
                    scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
                } else {
                    b
                };
                let ask = BlendAsk {
                    edges,
                    size: size.clone(),
                    section,
                };
                let out = blend_with(&b, &[ask], &BlendOptions::default(), cx)
                    .unwrap_or_else(|e| panic!("{how}, seam {seam}: {e:?}"))
                    .done
                    .body;
                let full = scx_check::check(&out, cx, Scope::Full).unwrap();
                assert!(full.is_clean(), "{how}, seam {seam}: {full:?}");
                (out.faces().count(), vol(&out))
            };
            let ((faces, v), (whole, want)) = (of(seam, 2), of(0.0, 1));
            assert_eq!(faces, whole, "{how}");
            assert!((v - want).abs() < 4e-6, "{how}: {v} against {want}");
        }
    }
}

/// The ring's round, whose edge the bare vertex parts, asked together with a cube's corner beside it: a
/// round of 21 on one edge that takes the other two edges' rounds of 5 away whole, left out as asked. Both
/// are named by a warning, as without the ring (row `PF3045`), and the two solids are those of each
/// asked alone.
#[test]
fn a_pick_a_wider_round_takes_is_named_beside_a_bare_vertex() {
    let ring = with_cx(|cx| cut_post(&RING, 83.0, cx));
    let (b, corner) = with_cx(|cx| {
        let at = Frame::new(Point3::new(100.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let cube = scx_make::block(&at, [mm(20.0); 3], cx).unwrap().body;
        let b = boolean(&ring, &cube, BooleanOp::Union, cx).unwrap().body;
        let along = |d: Vec3| {
            let mid = Point3::new(100.0, 0.0, 0.0) + d * 10.0;
            let mut on = b.edges().filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                curve.point(interval.mid()).distance(mid) < 1e-9
            });
            on.next().unwrap().id()
        };
        let corner = [Vec3::X, Vec3::Y, Vec3::Z].map(along);
        (b, corner)
    });
    let [x, y, z] = corner;
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(cut_edges(&b), 2.0),
        ask(vec![x], 21.0),
        ask(vec![y], 5.0),
        ask(vec![z], 5.0),
    ];
    let opts = BlendOptions {
        taken_whole: TakenWhole::Drop,
        ..BlendOptions::default()
    };
    let out = with_cx(|cx| blend_with(&b, &asks, &opts, cx).unwrap().done);
    let taken: Vec<Entity> = out
        .report
        .warnings
        .iter()
        .filter(|w| {
            let why = NotHonoured::TakenByRound { by: Some(x) };
            w.kind == WarningKind::PickNotHonoured { why }
        })
        .map(|w| w.entity)
        .collect();
    assert_eq!(taken, [Entity::Edge(y), Entity::Edge(z)]);
    assert_eq!(out.body.faces().count(), 18 + 5);
    let ring = vol(&crossed(&RING, 83.0, 2.0).unwrap());
    // the cube with its R21 alone, SolidCraft's figure
    let want = ring + 6_107.529;
    assert!(
        (vol(&out.body) - want).abs() < 1e-3,
        "{} {want}",
        vol(&out.body)
    );
}

/// Farther round, and on the ring's other side, where the wall has a gap clear of the round, the seam
/// is not turned into it either (row `PF7082`): it ends at the round's rail, at the same body.
#[test]
fn a_seam_with_a_gap_beside_the_round_keeps_its_place() {
    for (r, seam, slot) in [
        (1.45, 266.0, 0.4),
        (2.0, 104.0, 1.4),
        (2.0, 256.0, 0.4),
        (2.0, 260.0, 0.4),
        (2.0, 262.0, 0.4),
        (2.0, 265.0, 0.4),
        (2.0, 268.0, 0.4),
    ] {
        let far = vol(&crossed(&RING, 180.0, r).unwrap());
        let out = crossed(&RING, seam, r).unwrap_or_else(|e| panic!("{r}, {seam}: {e}"));
        let heights = [[0.0, slot], [slot + 0.6, 15.0 - rail_over(seam, r)]];
        assert_cut(&out, far, (18, 39, 26), &heights);
    }
}

/// [`crossed`] of [`RING`] with a box 3 by 3 standing out of the post's side to 13 from its axis, `at`
/// degrees round and its middle 5 up, all its edges rounded 0.5 in the same blend.
fn crossed_with_a_box(seam: f64, r: f64, at: f64) -> Result<Brep, String> {
    let (s, c) = fmath::sin_cos(at.to_radians());
    let (out, side) = (Vec3::new(c, s, 0.0), Vec3::new(-s, c, 0.0));
    let b = with_cx(|cx| {
        let from = Point3::new(0.0, 0.0, 3.5) + out * 7.0 - side * 1.5;
        let at = Frame::new(from, Vec3::Z, out).unwrap();
        let stood = scx_make::block(&at, [mm(6.0), mm(3.0), mm(3.0)], cx)
            .unwrap()
            .body;
        boolean(&cut_post(&RING, seam, cx), &stood, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let boxed = b
        .edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            matches!(on[..], [a, b] if a != b)
                && [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    let p = Vec3::new(p.x, p.y, p.z);
                    p.dot(out) > 9.0 && p.dot(side).abs() < 1.6 && (p.z - 5.0).abs() < 1.6
                })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = |edges, r| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [ask(cut_edges(&b), r), ask(boxed, 0.5)];
    with_cx(|cx| {
        blend_with(&b, &asks, &BlendOptions::default(), cx)
            .map(|b| b.done.body)
            .map_err(|e| format!("{e:?}"))
    })
}

/// One seam that leaves one blend across a corner's rail (row `PF7074`) and loses its other end with
/// the foot of a cut's round (row `PF7121`): it runs from the one to the other. The box's top edge
/// meets the seam 0.975 from its middle: short of the corner's round, where the rail of the top's
/// own round has ended already.
#[test]
fn a_seam_with_an_exit_at_one_end_and_its_foot_gone_at_the_other() {
    let (r, seam) = (2.0, 95.0);
    let at = seam + fmath::asin(0.0975).to_degrees();
    let far = crossed_with_a_box(180.0, r, at).unwrap();
    let out = crossed_with_a_box(seam, r, at).unwrap();
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    assert_eq!(out.faces().count(), far.faces().count());
    let (v, want) = (vol(&out), vol(&far));
    assert!((v - want).abs() <= 1e-4, "{v}, {want}");
    let heights = heights_of(&out);
    let last = heights.last().unwrap();
    // from the corner's rail above the box to the rail of the cut's round
    assert!(last[0] > 6.99 && last[0] < 7.0, "{heights:?}");
    assert!(
        (last[1] - (15.0 - rail_over(seam, r))).abs() < 1e-4,
        "{heights:?}"
    );
}

/// The post with no slot (row `PF7082`): a seam that does not end on the cut's edge stands where it was
/// given. Past the round it runs the post's whole height; under the round, up to the rail, the two sides
/// of the post alike. (One that ends on the cut's edge, as at 280 degrees, the Boolean has moved before
/// the round, `scx_boolean`'s `seam_off`, row `PF5460`.)
#[test]
fn a_seam_of_a_plain_post_keeps_its_place() {
    let far = vol(&crossed(&PLAIN, 180.0, 2.0).unwrap());
    // the pin's volume, to its record's digits
    assert!((far - 4_304.522_871).abs() < 1e-5, "{far}");
    for (seam, under) in [
        (120.0, false),
        (240.0, false),
        (100.0, true),
        (260.0, true),
        (104.0, true),
        (256.0, true),
    ] {
        let out = crossed(&PLAIN, seam, 2.0).unwrap_or_else(|e| panic!("{seam}: {e}"));
        let top = if under {
            15.0 - rail_over(seam, 2.0)
        } else {
            20.0
        };
        assert_cut(&out, far, (6, 12, 8), &[[0.0, top]]);
        let (s, c) = fmath::sin_cos(seam.to_radians());
        let stands = out
            .vertices()
            .any(|v| (v.point() - Point3::new(10.0 * c, 10.0 * s, 0.0)).length() < 1e-9);
        assert!(stands, "{seam}: the seam's foot moved");
    }
}

/// The seam on the ruling the round's rail only touches, where it turns back (row `PF7082`): it ends at
/// the touch, half way up the cut, as from there to the rim it would have a loop on each side. 1e-8
/// degrees from that ruling on the round's side the rail crosses it twice, closer than 1e-3 to the touch.
/// Within 1e-10 degrees, 2e-11 on the post, it is one with the ruling: a touch (row PF9561).
#[test]
fn a_seam_the_round_s_rail_only_touches_ends_there() {
    for (cross, count) in [(&PLAIN, (6, 12, 8)), (&RING, (18, 39, 26))] {
        for r in [1.45, 2.0] {
            let far = vol(&crossed(cross, 180.0, r).unwrap());
            let turn = fmath::acos(-r / (10.0 - r)).to_degrees();
            for (seam, off) in [0.0, 1e-13, 1e-12, 1e-11, 1e-10, 1e-8]
                .into_iter()
                .flat_map(|d| [(turn - d, d), (360.0 - turn + d, d)])
            {
                let out = crossed(cross, seam, r)
                    .unwrap_or_else(|e| panic!("{r}, {seam} ({off} in): {e}"));
                let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
                assert!(report.list.is_empty(), "{r}, {seam}: {:?}", report.list);
                let v = vol(&out);
                assert!((v - far).abs() <= 2e-5, "{r}, {seam}: {v}, truth {far}");
                let got = (
                    out.faces().count(),
                    out.edges().count(),
                    out.vertices().count(),
                );
                assert_eq!(got, count, "{r}, {seam}");
                let heights = heights_of(&out);
                let top = heights.last().unwrap()[1];
                assert!((top - 15.0).abs() < 1e-3, "{r}, {seam}: {heights:?}");
            }
        }
    }
}
