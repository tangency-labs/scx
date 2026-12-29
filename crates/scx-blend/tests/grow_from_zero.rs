// Written for solidcorex. Apache-2.0.
//! A round that grows from radius zero and ends where two walls meet in a mitre (row `PF11608`,
//! public issue #2402).
//!
//! A cube's edge `y = z = 9` runs from `x = -28`, where the radius is zero, into two walls that
//! meet along `y = z`: two cylinders, or two leaning planes. The round's end is then two cuts that
//! meet on the mitre, and its other end is one point, the vertex. The point where the cuts meet was
//! held against the other end's edges, and a point has none, so the round was refused as pinched.
//!
//! Truth, without the kernel ([`removed`]): the radius grows by its straight law on past the
//! mitre's vertex. With `y` and `z` counted from the edge, a point is on the round where the law's
//! radius is `y + z + c sqrt(2 y z)`: `c = 1` for the circle square to the edge, and
//! `c = sqrt(1 + k^2)` for the ball's cone of slope `k`. Nearer the start the round has passed it
//! by, so it is taken from there to the wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, EdgeLaw, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};

/// The edge's place in `y` and in `z`.
const E: f64 = 9.0;
/// Where the round starts.
const START: f64 = -28.0;

/// The two walls, the one that cuts at `y` and the one that cuts at `z`.
#[derive(Clone, Copy, Debug)]
enum Walls {
    /// Cylinders of these radii about lines along `z` and `y`.
    Cylinders([f64; 2]),
    /// Planes that lean by these lengths in `x` for one across.
    Planes([f64; 2]),
}

impl Walls {
    /// Where the edge ends, on both walls: the first cylinder's axis stands at `x = 0`.
    fn vertex(self) -> f64 {
        match self {
            Self::Cylinders([r, _]) => -(r * r - E * E).sqrt(),
            Self::Planes(_) => -15.0,
        }
    }

    /// The `x` of wall `k` at `across` from the edge.
    fn at(self, k: usize, across: f64) -> f64 {
        let x = self.vertex();
        match self {
            Self::Cylinders(r) => {
                let (r, h) = (r[k], E + across);
                x + (r * r - E * E).sqrt() - (r * r - h * h).max(0.0).sqrt()
            }
            Self::Planes(m) => x + m[k] * across,
        }
    }

    /// The solid before wall `k` (behind it, as the edge comes), `side` -1 for the mirror's.
    fn solid(self, k: usize, side: f64) -> Brep {
        let (along, across) = [(Vec3::Z, Vec3::Y), (Vec3::Y, Vec3::Z)][k];
        with_cx(Proofs::Prove, |cx| match self {
            Self::Cylinders(r) => {
                let c = self.vertex() + (r[k] * r[k] - E * E).sqrt();
                let foot = Point3::new(side * c, 0.0, 0.0) + along * -60.0;
                let at = Frame::new(foot, along, Vec3::X).unwrap();
                cylinder(&at, mm(r[k]), mm(120.0), cx).unwrap().body
            }
            Self::Planes(m) => {
                let n = Vec3::X * side + across * -m[k];
                let w = n.cross(along) * (1.0 / n.length());
                let foot = Point3::new(side * self.vertex(), E, E) + (along + w) * -60.0;
                let at = Frame::new(foot, n, along).unwrap();
                block(&at, [mm(120.0), mm(120.0), mm(60.0)], cx)
                    .unwrap()
                    .body
            }
        })
    }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, op, cx).unwrap().body)
}

/// The block 20 x 11 x 11 cut by the walls and joined with the cube of 19 whose edge it is;
/// `side` -1 for its mirror image in `x`.
fn body(walls: Walls, side: f64) -> Brep {
    let bx = |lo: [f64; 3], size: [f64; 3]| {
        let x = if side > 0.0 { lo[0] } else { -lo[0] - size[0] };
        let at = Frame::new(Point3::new(x, lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
        with_cx(Proofs::Prove, |cx| {
            block(&at, size.map(mm), cx).unwrap().body
        })
    };
    let mut wall = bx([-25.0, 2.0, 2.0], [20.0, 11.0, 11.0]);
    for k in [0, 1] {
        wall = joined(&wall, &walls.solid(k, side), BooleanOp::Intersect);
    }
    joined(&wall, &bx([START, E, E], [19.0; 3]), BooleanOp::Union)
}

/// The edge of `body` rounded from `r0` at its start to `r1` at the mitre.
fn rounded(
    body: &Brep,
    side: f64,
    [r0, r1]: [f64; 2],
    round: LawRound,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let start = Point3::new(side * START, E, E);
    let at = |v| body.vertex(v).unwrap().point();
    let on = |p: Point3| (p.y - E).abs() < 1e-6 && (p.z - E).abs() < 1e-6;
    let edge = body
        .edges()
        .find(|e| {
            let p = e.ends().map(at);
            p.iter().all(|p| on(*p)) && p.iter().any(|p| (*p - start).length() < 1e-6)
        })
        .unwrap();
    let from = edge
        .ends()
        .into_iter()
        .find(|v| (at(*v) - start).length() < 1e-6)
        .unwrap();
    let law = EdgeLaw::new(Measure::Radius, round, &[mm(r0), mm(r1)], from).unwrap();
    let ask = BlendAsk {
        edges: vec![edge.id()],
        size: Size::law(law),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| blend(body, &[ask], cx))
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The volume the round takes (the module docs), on `z = y t^2` and its mirror image: for each `t`
/// the round leaves the walls at one `y`, found by halving, and up to there both integrals are
/// Gauss's of three points a panel. Right to 1e-6 at these sizes.
fn removed(walls: Walls, [r0, r1]: [f64; 2], round: LawRound) -> f64 {
    let end = walls.vertex();
    let k = (r1 - r0) / (end - START);
    let c = match round {
        LawRound::RollingBall => (1.0 + k * k).sqrt(),
        LawRound::CrossSection => 1.0,
    };
    let taken = |side: usize, y: f64, t: f64| {
        let z = y * t * t;
        // the law's radius at which the round runs through the point, and where that is
        let on = START + (y + z + c * (2.0 * y * z).sqrt() - r0) / k;
        let wall = walls.at(side, y).max(walls.at(1 - side, z));
        if k > 0.0 {
            wall - on.max(START)
        } else {
            wall.min(on) - START
        }
    };
    let gauss = [(-(0.6_f64.sqrt()), 5.0), (0.0, 8.0), (0.6_f64.sqrt(), 5.0)];
    let panels = |n: u32| {
        (0..n).flat_map(move |i| {
            gauss.map(|(x, w)| {
                let n = f64::from(n);
                ((f64::from(i) + 0.5 + 0.5 * x) / n, w / (18.0 * n))
            })
        })
    };
    let mut sum = 0.0;
    for side in [0, 1] {
        for (t, dt) in panels(40) {
            let (mut last, mut past) = (0.0, 2.0 * r0.max(r1));
            for _ in 0..50 {
                let y = 0.5 * (last + past);
                if taken(side, y, t) > 0.0 {
                    last = y;
                } else {
                    past = y;
                }
            }
            for (s, dy) in panels(100) {
                let y = last * s;
                sum += taken(side, y, t) * 2.0 * y * t * dt * dy * last;
            }
        }
    }
    sum
}

const ROUNDS: [LawRound; 2] = [LawRound::RollingBall, LawRound::CrossSection];

/// The round builds in both modes, a clean solid of one more face, and takes [`removed`].
fn holds(body: &Brep, side: f64, walls: Walls, radii: [f64; 2], round: LawRound) {
    let truth = removed(walls, radii, round);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let case = format!("{walls:?} {side} {radii:?} {round:?} {proofs:?}");
        let out = rounded(body, side, radii, round, proofs)
            .unwrap_or_else(|e| panic!("{case}: {e:?}"))
            .done
            .body;
        let found = with_cx(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert_eq!(found.class, Class::Solid, "{case}");
        assert!(found.list.is_empty(), "{case}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "{case}: {:?}", found.undecided);
        assert_eq!(out.faces().count(), body.faces().count() + 1, "{case}");
        let took = volume_of(body) - volume_of(&out);
        assert!((took - truth).abs() < 1e-5, "{case}: {took} for {truth}");
    }
}

const ISSUE: Walls = Walls::Cylinders([18.0; 2]);

/// The integral gives the issue's volumes, worked out apart from it by its reporter.
#[test]
fn the_integral_is_the_issues() {
    for (radii, volume) in [
        ([0.0, 0.5], 0.22757),
        ([0.0, 1.0], 0.93355),
        ([0.0, 2.0], 3.93286),
        ([0.0, 2.5], 6.31348),
        ([0.0, 3.0], 9.35140),
        ([0.001, 3.0], 9.35405),
        ([0.1, 3.0], 9.62498),
        ([1.0, 2.0], 6.59650),
        ([3.0, 0.0], 7.84109),
    ] {
        let got = removed(ISSUE, radii, LawRound::RollingBall);
        assert!((got - volume).abs() < 1e-5, "{radii:?}: {got}");
    }
}

#[test]
fn a_round_from_zero_ends_at_a_mitre_of_two_cylinders() {
    let body = body(ISSUE, 1.0);
    for round in ROUNDS {
        for r1 in [0.5, 1.0, 2.0, 2.5, 3.0, 3.15] {
            holds(&body, 1.0, ISSUE, [0.0, r1], round);
        }
    }
}

/// The laws that built before: a start of some width, and a round that runs to zero at the mitre.
#[test]
fn the_other_laws_at_the_mitre_keep_their_volumes() {
    let body = body(ISSUE, 1.0);
    for round in ROUNDS {
        for radii in [[0.001, 3.0], [0.1, 3.0], [1.0, 2.0], [3.0, 0.0]] {
            holds(&body, 1.0, ISSUE, radii, round);
        }
    }
}

#[test]
fn the_mirror_image_takes_the_same() {
    let body = body(ISSUE, -1.0);
    for round in ROUNDS {
        holds(&body, -1.0, ISSUE, [0.0, 1.0], round);
        holds(&body, -1.0, ISSUE, [0.0, 3.0], round);
    }
}

/// Mitres of other angles: two cylinders of unlike radii, and planes that lean.
#[test]
fn a_round_from_zero_ends_at_other_mitres() {
    for walls in [
        Walls::Cylinders([18.0, 24.0]),
        Walls::Cylinders([18.0, 15.0]),
        Walls::Planes([1.0; 2]),
        Walls::Planes([0.5; 2]),
        Walls::Planes([0.3, 1.5]),
    ] {
        let body = body(walls, 1.0);
        for round in ROUNDS {
            holds(&body, 1.0, walls, [0.0, 2.0], round);
        }
    }
}

/// Every face written as a net.
#[test]
fn the_nurbs_twin_takes_the_same() {
    let twin = scx_bodyq::nurbs_twin(&body(ISSUE, 1.0), &[]).unwrap().body;
    for round in ROUNDS {
        holds(&twin, 1.0, ISSUE, [0.0, 1.0], round);
        holds(&twin, 1.0, ISSUE, [0.0, 3.0], round);
    }
}

/// From 3.2 on the round touches the walls past `y = 13`, where the block and its cylinders stop:
/// from zero it is refused by the same name as from a start of some width.
#[test]
fn a_round_past_the_walls_top_is_refused() {
    let body = body(ISSUE, 1.0);
    for round in ROUNDS {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for r0 in [0.0, 0.001] {
                let e = rounded(&body, 1.0, [r0, 3.2], round, proofs).unwrap_err();
                let InsertError::EndFaces { cause, .. } = &e else {
                    panic!("{r0}: {e:?}");
                };
                assert!(
                    matches!(**cause, InsertError::Unrolled { .. }),
                    "{r0}: {cause:?}"
                );
            }
        }
    }
}
