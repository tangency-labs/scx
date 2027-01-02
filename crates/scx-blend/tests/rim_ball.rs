// Written for solidcorex. Apache-2.0.
//! An upright edge rounded together with the seam at its top, where the rounds of a rim meet (row
//! `PF13349`, issue 4081): the ball rolls on along the seam wherever it fits, and past that the rim goes
//! about the rounded upright.
//!
//! The volumes of the ball are integrals over the planes square to its centre's way ([`ball`]), those
//! past the limit are of the body whose upright was rounded before the rim. The limits are the formula of
//! the crate's `rim_corner` module, worked out here again from the curvature.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, SQRT_2};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, InsertError, RimCorner, Size, TurnChoice, blend_with,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{common, cut, edge_at, extrude_in, mm, polygon, sound, union, with_cx};

const K: Vec3 = Vec3::new(0.0, 0.0, 1.0);
/// Half the tool's width at z = 10, the middle of its height.
const W: f64 = 14.0;
/// The rim's rounds.
const RIM: f64 = 2.0;
const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// Where the rim is: a pocket's opening or floor, a post's top or foot. A ball rolls outside the rounds
/// of the first and the last, and inside those of the others.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Part {
    PocketRim,
    PocketFloor,
    PostTop,
    PostFoot,
}

/// A tool of four walls 20 high, cut out of a plate or standing on one.
#[derive(Debug, Clone, Copy)]
struct Shape {
    part: Part,
    /// The angle between the two pairs of walls, and their lean: the tool widens upwards.
    turn: f64,
    lean: f64,
    /// Turned about two axes and moved.
    posed: bool,
    /// The rim's rounds.
    rim: f64,
}

const fn square(part: Part) -> Shape {
    Shape {
        part,
        turn: FRAC_PI_2,
        lean: 0.0,
        posed: false,
        rim: RIM,
    }
}

impl Shape {
    fn dir(self, v: Vec3) -> Vec3 {
        if !self.posed {
            return v;
        }
        let (s, c) = fmath::sin_cos(0.7);
        let (t, d) = fmath::sin_cos(0.4);
        Vec3::new(c, s * d, s * t) * v.x
            + Vec3::new(-s, c * d, c * t) * v.y
            + Vec3::new(0.0, -t, d) * v.z
    }
    fn at(self, v: Vec3) -> Point3 {
        let o = if self.posed {
            Point3::new(31.0, -17.0, 8.0)
        } else {
            Point3::new(0.0, 0.0, 0.0)
        };
        o + self.dir(v)
    }
    fn half(self, z: f64) -> f64 {
        W + (z - 10.0) * fmath::tan(self.lean)
    }
    /// The corner of sides `on` at height `z`.
    fn corner(self, on: [f64; 2], z: f64) -> Vec3 {
        let (s, c) = fmath::sin_cos(self.turn);
        let d = self.half(z);
        Vec3::new(on[0] * d, (on[1] - c * on[0]) * d / s, z)
    }
    fn tool(self) -> Brep {
        let (s, c) = fmath::sin_cos(self.turn);
        let [a, b] = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(c, s, 0.0)].map(|h| {
            let f = Frame::new(self.at(Vec3::ZERO), self.dir(h.cross(K)), self.dir(h)).unwrap();
            let (lo, hi) = (self.half(0.0), self.half(20.0));
            let shape = polygon(&[[-lo, 0.0], [lo, 0.0], [hi, 20.0], [-hi, 20.0]]);
            extrude_in(&f, shape, Vec::new(), -80.0, 80.0)
        });
        common(&a, &b)
    }
    fn sharp(self) -> Brep {
        let plate = |h| {
            let f = Frame::new(
                self.at(Vec3::new(-60.0, -60.0, -10.0)),
                self.dir(K),
                self.dir(Vec3::X),
            );
            with_cx(|cx| {
                scx_make::block(&f.unwrap(), [120.0, 120.0, h].map(mm), cx)
                    .unwrap()
                    .body
            })
        };
        match self.part {
            Part::PocketRim | Part::PocketFloor => cut(&plate(30.0), &self.tool()),
            Part::PostTop => self.tool(),
            Part::PostFoot => union(&plate(10.0), &self.tool()),
        }
    }
    fn outside(self) -> bool {
        matches!(self.part, Part::PocketRim | Part::PostFoot)
    }
    fn rim_z(self) -> f64 {
        match self.part {
            Part::PocketRim | Part::PostTop => 20.0,
            Part::PocketFloor | Part::PostFoot => 0.0,
        }
    }
    /// The four edges of the rim, by the middles of the sides.
    fn sides(self) -> [Point3; 4] {
        let q = |i, j| self.corner([i, j], self.rim_z());
        [
            (q(1., 1.), q(1., -1.)),
            (q(1., -1.), q(-1., -1.)),
            (q(-1., -1.), q(-1., 1.)),
            (q(-1., 1.), q(1., 1.)),
        ]
        .map(|(a, b)| self.at((a + b) * 0.5))
    }
    /// The part with the uprights at `done` rounded by `big` and its rim rounded after: one call a side,
    /// or in one where the rim runs on round an upright.
    fn made(self, done: &[[f64; 2]], big: f64) -> Brep {
        let saved = RimCorner::AsBefore;
        let mut b = self.sharp();
        if done.is_empty() {
            for p in self.sides() {
                let on = vec![edge_at(&b, [p.x, p.y, p.z])];
                b = built(run(&b, on, self.rim, saved, Proofs::Prove));
            }
            return b;
        }
        let on = done.iter().map(|&c| self.picks(&b, c)[0]).collect();
        b = built(run(&b, on, big, saved, Proofs::Prove));
        let level = |p: Point3| {
            let v = p - self.at(Vec3::ZERO);
            let flat = |d| v.dot(self.dir(d)).abs();
            (v.dot(self.dir(K)) - self.rim_z()).abs() < 1e-7
                && flat(Vec3::X).max(flat(Vec3::Y)) < 50.0
        };
        let on = b
            .edges()
            .filter(|e| level(e.start().point()) && level(e.end().point()))
            .map(scx_brep::Edge::id)
            .collect();
        built(run(&b, on, self.rim, saved, Proofs::Prove))
    }
    /// The upright at a corner and the curved edges at its end by the rim.
    fn picks(self, b: &Brep, on: [f64; 2]) -> Vec<EdgeId> {
        let [rim, far] = [self.rim_z(), 20.0 - self.rim_z()].map(|z| self.at(self.corner(on, z)));
        let axis = (far - rim).normalized().unwrap().as_vec();
        let is = |p: Point3| ((p - rim) - axis * (p - rim).dot(axis)).length() < 1e-7;
        let line = b
            .edges()
            .find(|e| is(e.start().point()) && is(e.end().point()))
            .unwrap();
        let away = |v| b.vertex(v).unwrap().point().distance(rim);
        let [p, q] = line.ends();
        let near = if away(p) < away(q) { p } else { q };
        let straight = |e: &scx_brep::Edge<'_>| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        };
        let seams = b.vertex(near).unwrap().edges().filter(|e| !straight(e));
        core::iter::once(line.id())
            .chain(seams.map(scx_brep::Edge::id))
            .collect()
    }
    /// The volume of the ball's way round one corner, `plan` the angle of the rim's edges there.
    fn ball(self, plan: f64, big: f64) -> f64 {
        let lean = match self.part {
            Part::PocketRim | Part::PocketFloor => self.lean,
            Part::PostTop | Part::PostFoot => -self.lean,
        };
        ball(self.outside(), plan, lean, self.rim, big, 20.0)
    }
}

fn run(
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    rule: RimCorner,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let opts = BlendOptions {
        rim_corner: rule,
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask(edges, r)], &opts, &mut cx)
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn built(made: Result<Blended, InsertError>) -> Brep {
    made.unwrap().done.body
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What each warning says fits, in order.
fn fits(m: &Blended) -> Vec<f64> {
    let said = m.done.report.warnings.iter();
    said.filter_map(|w| match w.kind {
        WarningKind::RimBallTooLarge { fits, .. } => Some(fits.mm()),
        _ => None,
    })
    .collect()
}

/// The largest ball that rolls outside rounds of radius `rim` between upright walls whose rim turns by `plan`.
fn limit(rim: f64, plan: f64) -> f64 {
    let s = fmath::sin(0.5 * plan);
    rim * s / (1.0 - s)
}

/// The volume between the walls, the rounds and the ball rolled up the upright and along the seam: the
/// normal planes of the centre's way, each by rays from the centre. `plan` is the angle of the rim's
/// edges on the ball's side, `h` the height from the rim's flat to the upright's far flat.
fn ball(outside: bool, plan: f64, lean: f64, r: f64, big: f64, h: f64) -> f64 {
    let n = 240;
    let simpson = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let w = (b - a) / f64::from(n);
        let sum: f64 = (0..=n)
            .map(|i| {
                let c = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                c * f(a + w * f64::from(i))
            })
            .sum();
        sum * w / 3.0
    };
    let sign = if outside { 1.0 } else { -1.0 };
    let q = if outside { big + r } else { r - big };
    let s = fmath::sin(0.5 * plan);
    let c = (1.0 - s * s).sqrt();
    // from the axes to the seam, e along x: the way out of each round
    let out = Vec3::new(s, c, 0.0);
    let other = Vec3::new(s, -c, 0.0);
    let axis = out.cross(K);
    let up = |d: Vec3, t: f64| {
        let (sn, cs) = fmath::sin_cos(t);
        (d * cs + K * sn) * -sign
    };
    let centre = |t: f64| {
        let (sn, cs) = fmath::sin_cos(t);
        Vec3::new(q * cs / s, 0.0, q * sn)
    };
    // the wall below the round, tangent where the seam starts
    let wall = out * fmath::cos(lean) + K * fmath::sin(lean);
    let reach = |from: Vec3, d: Vec3| {
        let away = d.dot(wall);
        let flat = (r - from.dot(wall)) / away;
        if flat > 0.0 && (from.z + flat * d.z) <= r * fmath::sin(lean) + 1e-12 {
            return flat;
        }
        let (p, e) = (from - axis * from.dot(axis), d - axis * d.dot(axis));
        let (a, b, c) = (e.dot(e), p.dot(e), p.dot(p) - r * r);
        let root = (b * b - a * c).max(0.0).sqrt();
        if outside {
            (-b - root) / a
        } else {
            (-b + root) / a
        }
    };
    // of the plane at `from`, its share `f(rho, omega) rho`, by its integrals to the surface
    let across = |from: Vec3, t: f64, f: &dyn Fn(f64, f64, Vec3) -> f64| {
        let (d, e) = (up(out, t), up(other, t));
        let mid = (d + e).normalized().unwrap().as_vec();
        let side = d - mid * d.dot(mid);
        let full = fmath::atan2(side.length(), d.dot(mid));
        if full < 1e-9 {
            return 0.0;
        }
        let side = side * (1.0 / side.length());
        2.0 * simpson(0.0, full, &|w| {
            let (sn, cs) = fmath::sin_cos(w);
            let ray = mid * cs + side * sn;
            f(reach(from, ray), cs, ray)
        })
    };
    let seam = simpson(lean, FRAC_PI_2, &|t| {
        let (sn, cs) = fmath::sin_cos(t);
        let long = (sn * sn / (s * s) + cs * cs).sqrt();
        let (dl, turn) = (q * long, 1.0 / (s * long * long));
        across(centre(t), t, &|to, cw, _| {
            0.5 * (to * to - big * big) * dl
                - sign * cw * turn * (to * to * to - big * big * big) / 3.0
        })
    });
    let (d, e) = (up(out, lean), up(other, lean));
    let along = d.cross(e).normalized().unwrap().as_vec();
    let along = if along.z < 0.0 { -along } else { along };
    let start = centre(lean);
    let below = if lean == 0.0 { 0.0 } else { 6.0 };
    let near = simpson(0.0, below, &|l| {
        across(start - along * l, lean, &|to, _, _| {
            0.5 * (to * to - big * big)
        })
    });
    let from = start - along * below;
    let floor = r - h;
    let far = across(from, lean, &|to, _, ray| {
        ((from.z - floor) * 0.5 * (to * to - big * big)
            + ray.z * (to * to * to - big * big * big) / 3.0)
            / along.z
    });
    seam + near + far
}

const PAIR: [[f64; 2]; 2] = [[1.0, 1.0], [-1.0, -1.0]];

/// `s` with the uprights and seams at the first `n` corners of [`PAIR`] rounded by `big` with the ball
/// asked for: `after` of the volume each, sound, and the notice of each corner it did not fit at.
fn holds(s: Shape, n: usize, big: f64, after: f64, tight: bool) {
    let b = s.made(&[], 0.0);
    let v = vol(&b);
    for proofs in MODES {
        let case = format!("{s:?} {n} by {big}, {proofs:?}");
        let on = PAIR[..n].iter().flat_map(|&c| s.picks(&b, c)).collect();
        let m =
            run(&b, on, big, RimCorner::Ball, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let each = (vol(&m.done.body) - v).abs() / n as f64;
        assert!(
            (each - after).abs() < 3e-6 * after,
            "{case}: {each} for {after}"
        );
        sound(&case, &m.done.body);
        assert_eq!(fits(&m).len(), if tight { n } else { 0 }, "{case}");
        assert!(
            m.made
                .iter()
                .all(|f| b.edge(f.edge()).is_some() && m.done.body.face(f.face()).is_some())
        );
    }
}

/// How much a corner of [`PAIR`] changes by where its upright is rounded before the rim.
fn after(s: Shape, big: f64) -> f64 {
    (vol(&s.made(&PAIR, big)) - vol(&s.made(&[], 0.0))).abs() / 2.0
}

#[test]
fn the_ball_rolls_on_along_the_seam_where_it_fits() {
    for part in [Part::PocketRim, Part::PostFoot] {
        for big in [1.0, 3.0, 4.75] {
            for n in [1, 2] {
                holds(
                    square(part),
                    n,
                    big,
                    square(part).ball(FRAC_PI_2, big),
                    false,
                );
            }
        }
    }
    for part in [Part::PostTop, Part::PocketFloor] {
        for big in [1.0, 2.0] {
            holds(
                square(part),
                2,
                big,
                square(part).ball(FRAC_PI_2, big),
                false,
            );
        }
    }
}

#[test]
fn past_its_limit_the_rim_goes_about_the_rounded_upright() {
    for part in [Part::PocketRim, Part::PostFoot] {
        for big in [4.829, 6.0] {
            for n in [1, 2] {
                holds(square(part), n, big, after(square(part), big), true);
            }
        }
    }
    for part in [Part::PostTop, Part::PocketFloor] {
        for n in [1, 2] {
            holds(square(part), n, 3.0, after(square(part), 3.0), true);
        }
    }
}

/// At a corner of 120 degrees more fits than at a square one, at one of 60 no more than the rounds'
/// radius. The walls lean and the part is turned.
#[test]
fn the_limit_goes_by_the_corner() {
    for part in [Part::PocketRim, Part::PostFoot] {
        // the two corners of `PAIR` turn by 180 degrees less the walls' angle
        for (turn, plan) in [(FRAC_PI_3, 2.0 * FRAC_PI_3), (2.0 * FRAC_PI_3, FRAC_PI_3)] {
            let s = Shape {
                turn,
                posed: true,
                ..square(part)
            };
            let most = limit(RIM, plan);
            for n in [1, 2] {
                holds(s, n, 0.95 * most, s.ball(plan, 0.95 * most), false);
                holds(s, n, 1.05 * most, after(s, 1.05 * most), true);
            }
        }
    }
    for part in [Part::PostTop, Part::PocketFloor] {
        let s = Shape {
            lean: 5f64.to_radians(),
            ..square(part)
        };
        holds(s, 2, 1.0, s.ball(FRAC_PI_2, 1.0), false);
        for n in [1, 2] {
            holds(s, n, 3.0, after(s, 3.0), true);
        }
    }
}

/// The size a notice names rolls, as the next smaller number does, and the next larger one does not: in
/// both modes, outside the rounds at corners of 60, 90 and 120 degrees and inside them.
#[test]
fn the_size_a_notice_names_is_the_largest_that_rolls() {
    for rim in [1.25, RIM] {
        for (turn, plan) in [
            (FRAC_PI_2, FRAC_PI_2),
            (FRAC_PI_3, 2.0 * FRAC_PI_3),
            (2.0 * FRAC_PI_3, FRAC_PI_3),
        ] {
            for (part, posed) in [(Part::PocketRim, false), (Part::PostFoot, true)] {
                let s = Shape {
                    turn,
                    posed,
                    rim,
                    ..square(part)
                };
                let most = named(s, &s.made(&[], 0.0), plan);
                // a face as thin as the resolution is left at its tightest, over 1 - s
                let short = 1e-5 / (1.0 - fmath::sin(0.5 * plan));
                assert!((limit(rim, plan) - most - short).abs() < 1e-9, "{s:?}");
            }
        }
        for part in [Part::PostTop, Part::PocketFloor] {
            let s = Shape {
                rim,
                ..square(part)
            };
            assert!((named(s, &s.made(&[], 0.0), FRAC_PI_2) - rim).abs() < 1e-9);
        }
    }
}

/// The same where the rim's rounds are spline faces.
#[test]
fn the_size_a_notice_names_rolls_between_spline_faces() {
    let s = Shape {
        rim: 1.25,
        ..square(Part::PocketRim)
    };
    let nets = scx_bodyq::nurbs_twin(&s.made(&[], 0.0), &[]).unwrap().body;
    named(s, &nets, FRAC_PI_2);
}

/// The full check of `m`, whose ball rolled at `corners`, each an upright and the seam at its end: how
/// many of the balls' faces it lists for a pole inside, and at each corner the faces whose crossing with
/// the ball's it leaves open.
///
/// Sampled proofs have no finding. Exact ones have at most that one a ball, in a corner sharper than a
/// square one: the net of the ball's face has a knot line along its middle, which just below the limit is
/// shorter over one span than the check's tolerance. It is a finding, and no such body counts as clean.
/// Apart from that the check may leave open whether a ball's face and its own upright's cross. Where the
/// rim's rounds in `b`, the part before, are spline faces, it may leave open instead whether the ball's
/// face crosses the two it rolls between. No other pair.
fn checked(
    b: &Brep,
    m: &Blended,
    corners: &[Vec<EdgeId>],
    plan: f64,
    proofs: Proofs,
    what: &str,
) -> (usize, Vec<Vec<FaceId>>) {
    let check = with_cx(|cx| scx_check::check(&m.done.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(check.class == scx_check::Class::Solid, "{what}: {check:?}");
    // by the edge each face was made for
    let pairs: Vec<[FaceId; 2]> = corners
        .iter()
        .map(|on| {
            let &[upright, seam] = on.as_slice() else {
                panic!("{what}: {on:?}");
            };
            [seam, upright].map(|e| {
                let of: Vec<_> = m.made.iter().filter(|f| f.edge() == e).collect();
                let [one] = of.as_slice() else {
                    panic!("{what}: {} faces for {e:?}", of.len());
                };
                one.face()
            })
        })
        .collect();
    let mut poles = Vec::new();
    for found in &check.list {
        let &scx_check::Finding::SurfaceFlaw {
            face,
            flaw:
                scx_surface::Flaw::InternalPole {
                    axis: ParamAxis::V,
                    knot,
                },
            ..
        } = found
        else {
            panic!("{what}: {found:?}");
        };
        assert!(proofs == Proofs::Prove && plan < 1.5, "{what}: {found:?}");
        assert!(pairs.iter().any(|p| p[0] == face), "{what}: {found:?}");
        let body = &m.done.body;
        let Surface::Procedural(ball) = body.face(face).unwrap().surface() else {
            panic!("{what}: {found:?}");
        };
        let knots = ball.net().knots(ParamAxis::V);
        let middle = 0.5 * (knots[0] + knots[knots.len() - 1]);
        assert!((knot - middle).abs() < 1e-12, "{what}: {knot}, {middle}");
        assert!(!poles.contains(&face), "{what}: {check:?}");
        poles.push(face);
    }
    // the two rounds at each seam, where they are spline faces
    let rounds: Vec<[FaceId; 2]> = corners
        .iter()
        .map(|on| b.edge_face_pair(on[1]).unwrap())
        .collect();
    let net = |f: FaceId| matches!(m.done.body.face(f).unwrap().surface(), Surface::Nurbs(_));
    let mut open = vec![Vec::new(); corners.len()];
    for left in &check.undecided {
        let scx_check::Undecided::SsiRefused { a, b, cause } = left else {
            panic!("{what}: {left:?}");
        };
        let is = |p: FaceId, q: FaceId| [*a, *b] == [p.min(q), p.max(q)];
        let known =
            pairs
                .iter()
                .zip(&rounds)
                .enumerate()
                .find_map(|(i, (&[ball, upright], on))| {
                    let (with, cause) = if on.iter().all(|&f| net(f)) {
                        let given_up = matches!(
                            cause,
                            SsiError::Unresolved { .. } | SsiError::Untraced { .. }
                        );
                        (on.as_slice(), given_up)
                    } else {
                        (&[upright][..], matches!(cause, SsiError::Procedural { .. }))
                    };
                    let other = with.iter().find(|&&f| is(ball, f))?;
                    cause.then_some((i, *other))
                });
        let Some((corner, other)) = known else {
            panic!("{what}: {left:?}");
        };
        assert!(!open[corner].contains(&other), "{what}: {left:?}");
        open[corner].push(other);
    }
    for o in &mut open {
        o.sort();
    }
    (poles.len(), open)
}

/// What a notice says fits at the first corner of `b`, which is `s`: held against the same call by that
/// very number and by those next to it.
fn named(s: Shape, b: &Brep, plan: f64) -> f64 {
    let on = s.picks(b, PAIR[0]);
    let v = vol(b);
    let far = after(s, 1.05 * limit(s.rim, plan).max(s.rim));
    let mut said = Vec::new();
    for proofs in MODES {
        let by = |r| {
            run(b, on.clone(), r, RimCorner::Ball, proofs)
                .unwrap_or_else(|e| panic!("{s:?} by {r}, {proofs:?}: {e:?}"))
        };
        let all = fits(&by(1.05 * limit(s.rim, plan).max(s.rim)));
        let [most] = all.as_slice() else {
            panic!("{s:?}, {proofs:?}: {all:?}");
        };
        said.push(*most);
        for r in [most.next_down(), *most] {
            let m = by(r);
            assert!(fits(&m).is_empty(), "{s:?} by {r}, {proofs:?}");
            let what = format!("{s:?} by {r}, {proofs:?}");
            let (poles, open) = checked(b, &m, core::slice::from_ref(&on), plan, proofs, &what);
            let seam = b.edge_face_pair(on[1]).unwrap();
            let nets = seam.map(|f| matches!(b.face(f).unwrap().surface(), Surface::Nurbs(_)));
            if plan < 1.5 || nets == [true; 2] {
                // the saved calls' construction, which rolls two corners: as many poles at each of
                // them, and the same pairs left open
                let two = PAIR.map(|c| s.picks(b, c));
                let saved = run(b, two.concat(), r, RimCorner::AsBefore, proofs).unwrap();
                let what = format!("{what}, saved");
                let (all, left) = checked(b, &saved, &two, plan, proofs, &what);
                assert_eq!(all, 2 * poles, "{what}");
                assert_eq!(left[0], open[0], "{what}");
                assert_eq!(left[1].len(), open[0].len(), "{what}");
                let (one, each) = (vol(&m.done.body) - v, 0.5 * (vol(&saved.done.body) - v));
                assert!(
                    (one - each).abs() < 1e-6 * one.abs(),
                    "{what}: {one}, {each}"
                );
            }
            let (got, want) = ((vol(&m.done.body) - v).abs(), s.ball(plan, r));
            assert!((got - want).abs() < 3e-6 * want, "{s:?}: {got} for {want}");
        }
        if plan < 1.5 {
            // a little below the limit the check finds nothing
            let m = by(most - 1e-3);
            let what = format!("{s:?}, {proofs:?}, .001 below");
            let (poles, _) = checked(b, &m, core::slice::from_ref(&on), plan, proofs, &what);
            assert_eq!(poles, 0, "{what}");
        }
        let m = by(most.next_up());
        assert_eq!(fits(&m), [*most], "{s:?}, {proofs:?}");
        let got = (vol(&m.done.body) - v).abs();
        let ball = s.ball(plan, *most);
        // outside the rounds the two bodies differ, and inside they meet at the rounds' own size
        let least = if s.outside() { 1.0001 } else { 0.9999 };
        assert!(
            got > least * ball && got < far,
            "{s:?}: {got} over {ball}, to {far}"
        );
    }
    assert_eq!(said[0].to_bits(), said[1].to_bits());
    said[0]
}

/// With nothing said of the corner a call is what it was: at one inside corner the rim after, at every
/// size and with no notice, and at two the ball.
#[test]
fn a_saved_call_keeps_its_body() {
    assert_eq!(BlendOptions::default().rim_corner, RimCorner::AsBefore);
    let s = square(Part::PocketRim);
    let b = s.made(&[], 0.0);
    let v = vol(&b);
    for (n, want) in [(1, after(s, 3.0)), (2, s.ball(FRAC_PI_2, 3.0))] {
        let on = PAIR[..n].iter().flat_map(|&c| s.picks(&b, c)).collect();
        let m = run(&b, on, 3.0, RimCorner::AsBefore, Proofs::Prove).unwrap();
        let each = (vol(&m.done.body) - v).abs() / n as f64;
        assert!((each - want).abs() < 1e-4, "{n}: {each} for {want}");
        assert!(fits(&m).is_empty());
    }
    for rule in [RimCorner::AsBefore, RimCorner::Ball] {
        assert_eq!(RimCorner::from_code(rule.code()), Some(rule));
    }
    assert_eq!(RimCorner::from_code("other"), None);
}

/// A channel's inside corner and an outside one in one call by 3: the ball fits at the first and not at
/// the second. In either order of the picks.
#[test]
fn each_corner_goes_by_its_own_limit() {
    let outline = [
        [0., 0.],
        [72., 0.],
        [72., 48.],
        [48., 48.],
        [48., 24.],
        [24., 24.],
        [24., 48.],
        [0., 48.],
    ];
    let mut b = crate::sc::extrude_xy(polygon(&outline), Vec::new(), 0.0, 20.0);
    let level = |p: Point3| (p.z - 20.0).abs() < 1e-7;
    let top = b
        .edges()
        .filter(|e| level(e.start().point()) && level(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    b = built(run(&b, top, RIM, RimCorner::AsBefore, Proofs::Prove));
    let v = vol(&b);
    let mid = |c: [f64; 2], way: [f64; 2]| {
        let o = RIM * (1.0 - 0.5 * SQRT_2);
        [
            [c[0], c[1], 9.0],
            [c[0] + way[0] * o, c[1] + way[1] * o, 20.0 - o],
        ]
    };
    let mut on: Vec<EdgeId> = [mid([24., 24.], [-1., -1.]), mid([0., 0.], [1., 1.])]
        .concat()
        .iter()
        .map(|&p| edge_at(&b, p))
        .collect();
    let inside = ball(true, FRAC_PI_2, 0.0, RIM, 3.0, 20.0);
    let outside = after(square(Part::PostTop), 3.0);
    for proofs in MODES {
        for _ in 0..2 {
            on.reverse();
            let m = run(&b, on.clone(), 3.0, RimCorner::Ball, proofs).unwrap();
            let got = vol(&m.done.body) - v;
            assert!((got - (inside - outside)).abs() < 1e-4, "{proofs:?}: {got}");
            sound("a channel", &m.done.body);
            assert_eq!(fits(&m), [RIM]);
        }
    }
}

/// The walls, the rounds and the flats as their nets: the same bodies. Turned too where the ball fits;
/// past the limit a turned net keeps a record of its edges that is not read again yet.
#[test]
fn a_part_of_nets_gets_the_same_answer() {
    for (part, big, tight) in [
        (Part::PocketRim, 3.0, false),
        (Part::PocketRim, 6.0, true),
        (Part::PostTop, 3.0, true),
        (Part::PocketFloor, 3.0, true),
        (Part::PostFoot, 6.0, true),
    ] {
        let s = Shape {
            posed: !tight,
            ..square(part)
        };
        let b = s.made(&[], 0.0);
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        assert!(
            nets.faces()
                .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
        );
        for proofs in MODES {
            let by = |b: &Brep| run(b, s.picks(b, PAIR[0]), big, RimCorner::Ball, proofs).unwrap();
            let (m, n) = (by(&b), by(&nets));
            assert!(
                (vol(&m.done.body) - vol(&n.done.body)).abs() < 1e-3,
                "{part:?} {big}"
            );
            assert_eq!(m.done.body.faces().len(), n.done.body.faces().len());
            assert_eq!([fits(&m).len(), fits(&n).len()], [usize::from(tight); 2]);
        }
    }
}

/// A call states the work it was charged, a short grant is a spent budget and a stop a stop.
#[test]
fn a_short_grant_and_a_stop_come_out_as_themselves() {
    let s = square(Part::PocketRim);
    let b = s.made(&[], 0.0);
    let on: Vec<EdgeId> = PAIR.iter().flat_map(|&c| s.picks(&b, c)).collect();
    let opts = BlendOptions {
        rim_corner: RimCorner::Ball,
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    for big in [3.0, 6.0] {
        let asks = [ask(on.clone(), big)];
        let go = |pc: &mut PlainCx| scx_blend::blend_step(&b, &asks, &opts, &mut pc.cx(&doc));
        let mut free = PlainCx::new();
        let work = go(&mut free).unwrap().done.report.work;
        assert_eq!(work, free.charged(), "{big}");
        // an ordinary round needs more at once than it states: a block's upright by 6 states 200 and builds
        // from 518 on
        let twice = go(&mut PlainCx::with_budget(2 * work));
        assert!(twice.is_ok(), "{big} on twice {work}: {:?}", twice.err());
        for part in [0, 1, 3, 7, work / 2] {
            let short = go(&mut PlainCx::with_budget(part));
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{big} on {part}"
            );
        }
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        stop.set();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let stopped = scx_blend::blend_step(&b, &asks, &opts, &mut cx);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{big}");
    }
}
