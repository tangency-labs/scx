// Written for solidcorex. Apache-2.0.
//! A round boss or hole on a plate, its foot or rim rounded, and the same boss or hole again,
//! longer (row PF8516). The tool's wall is the very cone or cylinder the round leaves: the two are
//! tangent along the round's whole contact line and meet nowhere else, so every result is the
//! rounded body and whole frusta, in closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{
    block, cut, edges_at, frame, full_clean, g2_ask, mm, p3, round_ask, union, vol, with_cx,
};
use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

/// A boss narrowing upward by a draft (degrees; a hole where below 0: it widens), of this radius at
/// the plate's top.
#[derive(Clone, Copy, Debug)]
struct Wall {
    r: f64,
    draft: f64,
}

/// The plate's top.
const TOP: f64 = 10.0;

impl Wall {
    fn radius(self, z: f64) -> f64 {
        self.r - (z - TOP) * fmath::tan(self.draft.to_radians())
    }

    /// The solid inside the wall between two heights, its seam `turn` degrees from +x.
    fn solid(self, [lo, hi]: [f64; 2], turn: f64) -> Brep {
        let (s, c) = (fmath::sin(turn.to_radians()), fmath::cos(turn.to_radians()));
        let f = frame(p3(0.0, 0.0, lo), Vec3::Z, Vec3::new(c, s, 0.0));
        let (a, b, h) = (mm(self.radius(lo)), mm(self.radius(hi)), mm(hi - lo));
        with_cx(|cx| {
            if self.draft == 0.0 {
                scx_make::cylinder(&f, a, h, cx).unwrap().body
            } else {
                scx_make::cone(&f, [a, b], h, cx).unwrap().body
            }
        })
    }

    /// Its volume.
    fn volume(self, [lo, hi]: [f64; 2]) -> f64 {
        let (a, b) = (self.radius(lo), self.radius(hi));
        core::f64::consts::PI * (hi - lo) * (a * a + a * b + b * b) / 3.0
    }
}

#[derive(Clone, Copy, Debug)]
enum Round {
    /// Curvature-continuous.
    Smooth(f64),
    Circular(f64),
    /// A radius law, linear from the edge's end on +x to its other end.
    Law(f64, f64),
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `body`'s edge through `at` on the wall's circle in the plate's top, rounded, as SolidCraft
/// builds it.
fn rounded(body: &Brep, wall: Wall, round: Round) -> Brep {
    let edges = edges_at(body, &[p3(0.0, wall.r, TOP)]);
    let ask = match round {
        Round::Smooth(r) => g2_ask(edges, r),
        Round::Circular(r) => round_ask(edges, r),
        Round::Law(a, b) => {
            let ends = body.edge(edges[0]).unwrap().ends();
            let from = ends
                .into_iter()
                .find(|&v| body.vertex(v).unwrap().point().x > 0.0)
                .unwrap();
            let law = EdgeLaw::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[mm(a), mm(b)],
                from,
            )
            .unwrap();
            BlendAsk {
                edges,
                size: Size::law(law),
                section: Section::Circle,
            }
        }
    };
    under(Proofs::Sample, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap()
    .done
    .body
}

/// `a op b` in both proof modes, of volume `truth`. The Full check finds nothing; where the round
/// ends the solid in a `cusp` (it runs out tangent to the wall that is now the body's own), the
/// check may leave that contact undecided.
fn holds(a: &Brep, b: &Brep, op: BooleanOp, truth: f64, cusp: bool, what: &str) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let what = format!("{what} {op:?} {proofs:?}");
        let made = under(proofs, |cx| boolean(a, b, op, cx))
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .body;
        // the contact line is held to a few 1e-6 mm, and is under 90 mm long beside a round
        // under 10 across
        let v = vol(&made);
        assert!((v - truth).abs() < 2e-3, "{what}: {v} against {truth}");
        if proofs == Proofs::Sample {
            if cusp {
                let found =
                    with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full)).unwrap();
                assert!(found.list.is_empty(), "{what}: {found:?}");
            } else {
                full_clean(&made, &what);
            }
        }
    }
}

fn plate() -> Brep {
    block([-30.0, -30.0, 0.0], [30.0, 30.0, TOP])
}

/// The boss drawn 10 longer over its rounded foot: joined, cut and in common.
fn boss(wall: Wall, round: Round, turn: f64) {
    let (short, long) = ([6.0, 26.0], [6.0, 36.0]);
    let b = rounded(&union(&plate(), &wall.solid(short, 0.0)), wall, round);
    let (v, what) = (vol(&b), format!("boss {wall:?} {round:?} turned {turn}"));
    let tool = wall.solid(long, turn);
    let (inside, past) = (wall.volume(short), wall.volume([26.0, 36.0]));
    holds(&b, &tool, BooleanOp::Union, v + past, false, &what);
    holds(&b, &tool, BooleanOp::Subtract, v - inside, true, &what);
    holds(&b, &tool, BooleanOp::Intersect, inside, false, &what);
}

/// The form a user meets: a tapered boss with a curvature-continuous foot.
#[test]
fn a_tapered_boss_drawn_longer_over_its_smooth_foot() {
    for draft in [2.0, 5.0, 20.0] {
        boss(Wall { r: 11.5, draft }, Round::Smooth(6.0), 0.0);
    }
}

/// Controls: a straight boss, and a circular foot with the tool's seam away from the boss's.
#[test]
fn a_boss_drawn_longer_over_a_foot_that_always_built() {
    boss(
        Wall {
            r: 11.5,
            draft: 0.0,
        },
        Round::Smooth(6.0),
        0.0,
    );
    boss(
        Wall {
            r: 11.5,
            draft: 5.0,
        },
        Round::Circular(6.0),
        40.0,
    );
}

/// Half a boss flush with the plate's side, its foot rounded by a radius law: the round's contact
/// line runs up the wall as the radius grows.
#[test]
fn half_a_boss_drawn_longer_over_a_foot_of_changing_radius() {
    for draft in [0.0, 5.0] {
        let wall = Wall { r: 11.5, draft };
        let half = |b: &Brep| cut(b, &block([-40.0, -40.0, -5.0], [40.0, 0.0, 60.0]));
        let (short, long) = ([6.0, 26.0], [6.0, 36.0]);
        let whole = union(&plate(), &wall.solid(short, 0.0));
        let b = rounded(&half(&whole), wall, Round::Law(3.0, 6.0));
        let (v, what) = (vol(&b), format!("half a boss, draft {draft}"));
        let tool = half(&wall.solid(long, 0.0));
        let (inside, past) = (wall.volume(short) / 2.0, wall.volume([26.0, 36.0]) / 2.0);
        holds(&b, &tool, BooleanOp::Union, v + past, false, &what);
        holds(&b, &tool, BooleanOp::Subtract, v - inside, true, &what);
        holds(&b, &tool, BooleanOp::Intersect, inside, false, &what);
    }
}

/// A tapered hole with a smooth rim, its wall cut again and plugged.
#[test]
fn a_tapered_hole_cut_again_and_plugged_under_its_smooth_rim() {
    let wall = Wall {
        r: 9.0,
        draft: -5.0,
    };
    let run = [-5.0, 15.0];
    let b = rounded(
        &cut(&plate(), &wall.solid(run, 0.0)),
        wall,
        Round::Smooth(4.0),
    );
    let (v, tool) = (vol(&b), wall.solid(run, 0.0));
    holds(&b, &tool, BooleanOp::Subtract, v, false, "hole");
    holds(
        &b,
        &tool,
        BooleanOp::Union,
        v + wall.volume(run),
        true,
        "plug",
    );
}

/// Which walls are their exact NURBS images.
#[derive(Clone, Copy, Debug)]
enum Nets {
    /// Every face of both bodies that has one.
    All,
    /// The tool's round wall alone.
    Wall,
}

/// The body and the tool as `nets` has them.
fn held_as(nets: Nets, body: &Brep, tool: &Brep) -> [Brep; 2] {
    // A round or a wall whose box runs past one turn has no one image and stays as it is: the body's
    // only, and never the tool's.
    let all = |b: &Brep, whole: bool| {
        let t = scx_bodyq::nurbs_twin(b, &[]).unwrap();
        for (f, why) in &t.kept {
            let s = b.face(*f).unwrap().surface();
            let turns = matches!(s, Surface::Procedural(_) | Surface::Cone(_));
            let kept = !whole && turns && *why == scx_bodyq::Kept::PastTurn;
            assert!(kept, "{f} {why:?} {:?}", scx_surface::SurfaceKind::of(s));
        }
        t.body
    };
    match nets {
        Nets::All => [all(body, false), all(tool, true)],
        Nets::Wall => {
            let wall: Vec<_> = tool
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_) | Surface::Cylinder(_)))
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(wall.len(), 1);
            let t = scx_bodyq::nurbs_twin_of(tool, &wall).unwrap();
            assert_eq!(t.rewritten, wall);
            [body.clone(), t.body]
        }
    }
}

/// What the Full check of a result under Sample is to say.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Check {
    Clean,
    /// No finding; the round may end in a cusp ([`holds`]) and leave its contact undecided.
    Cusp,
    /// Not asked: two minutes and more for the rod's unions as nets, which it finds clean.
    Slow,
}

/// Whether the tool is the first operand, the operation, its volume and its check.
type Ask = (bool, BooleanOp, f64, Check);

/// What is asked of a boss, from [`boss_and_tool`]'s volumes: a union and an intersection both ways round.
fn of_boss([v, inside, past]: [f64; 3]) -> [Ask; 5] {
    [
        (false, BooleanOp::Union, v + past, Check::Clean),
        (true, BooleanOp::Union, v + past, Check::Clean),
        (false, BooleanOp::Subtract, v - inside, Check::Cusp),
        (false, BooleanOp::Intersect, inside, Check::Clean),
        (true, BooleanOp::Intersect, inside, Check::Clean),
    ]
}

/// [`holds`] for the bodies as nets (row PF8611), with no net read as a cone or cylinder for the result.
fn nets_hold(body: &Brep, tool: &Brep, asks: &[Ask], modes: &[Proofs], what: &str) {
    for nets in [Nets::All, Nets::Wall] {
        let [b, t] = held_as(nets, body, tool);
        for &(tool_first, op, truth, check) in asks {
            let (x, y) = if tool_first { (&t, &b) } else { (&b, &t) };
            for &proofs in modes {
                let what = format!("{what} {nets:?} {op:?} {proofs:?}");
                let doc = Document::default();
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(true);
                let (stop, mut scratch) = (Stop::new(), Scratch::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = boolean(x, y, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .body;
                let got = vol(&made);
                assert!((got - truth).abs() < 2e-3, "{what}: {got} against {truth}");
                if proofs == Proofs::Sample && check != Check::Slow {
                    let found = under(Proofs::Sample, |cx| {
                        scx_check::check(&made, cx, scx_check::Scope::Full)
                    })
                    .unwrap();
                    assert!(found.list.is_empty(), "{what}: {found:?}");
                    assert!(
                        check == Check::Cusp || found.undecided.is_empty(),
                        "{what}: {found:?}"
                    );
                }
            }
        }
    }
}

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The rounded boss, the longer boss, and the volumes of the first, of the part of it inside the
/// second and of what the second adds.
fn boss_and_tool(wall: Wall, round: Round, turn: f64) -> (Brep, Brep, [f64; 3]) {
    let (short, long) = ([6.0, 26.0], [6.0, 36.0]);
    let b = rounded(&union(&plate(), &wall.solid(short, 0.0)), wall, round);
    let at = [vol(&b), wall.volume(short), wall.volume([26.0, 36.0])];
    (b, wall.solid(long, turn), at)
}

/// The boss as nets: the round and the tool's wall touch along the round's contact line, and no
/// form is left to read it from.
#[test]
fn a_boss_of_nets_drawn_longer_over_its_round_foot() {
    for (draft, round, turn) in [
        (0.0, Round::Smooth(6.0), 0.0),
        (5.0, Round::Smooth(6.0), 0.0),
        (5.0, Round::Circular(6.0), 40.0),
    ] {
        let wall = Wall { r: 11.5, draft };
        let (b, tool, at) = boss_and_tool(wall, round, turn);
        let what = format!("nets, draft {draft} {round:?} turned {turn}");
        nets_hold(&b, &tool, &of_boss(at), &BOTH, &what);
    }
}

/// The same turned about a leaning axis and moved 2.3 m off.
#[test]
fn a_boss_of_nets_drawn_longer_turned_and_far_off() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let place = Affine::translation(Vec3::new(1000.0, -2000.0, 500.0)) * turn;
    let wall = Wall {
        r: 11.5,
        draft: 5.0,
    };
    let (b, tool, at) = boss_and_tool(wall, Round::Smooth(6.0), 0.0);
    let [b, tool] = [b, tool].map(|x| crate::sc::b5::moved(&x, &place));
    nets_hold(&b, &tool, &of_boss(at), &BOTH, "nets, far off");
}

/// Half a boss under a radius law, as nets.
#[test]
fn half_a_boss_of_nets_drawn_longer_over_a_foot_of_changing_radius() {
    for draft in [0.0, 5.0] {
        let wall = Wall { r: 11.5, draft };
        let half = |b: &Brep| cut(b, &block([-40.0, -40.0, -5.0], [40.0, 0.0, 60.0]));
        let (short, long) = ([6.0, 26.0], [6.0, 36.0]);
        let whole = union(&plate(), &wall.solid(short, 0.0));
        let b = rounded(&half(&whole), wall, Round::Law(3.0, 6.0));
        let at = [
            vol(&b),
            wall.volume(short) / 2.0,
            wall.volume([26.0, 36.0]) / 2.0,
        ];
        // the round is a net here too
        assert!(scx_bodyq::nurbs_twin(&b, &[]).unwrap().kept.is_empty());
        let tool = half(&wall.solid(long, 0.0));
        let what = format!("half a boss of nets, draft {draft}");
        nets_hold(&b, &tool, &of_boss(at), &BOTH, &what);
    }
}

/// The tapered hole with a smooth rim as nets, its wall cut again and plugged.
#[test]
fn a_tapered_hole_of_nets_cut_again_and_plugged() {
    let wall = Wall {
        r: 9.0,
        draft: -5.0,
    };
    let run = [-5.0, 15.0];
    let b = rounded(
        &cut(&plate(), &wall.solid(run, 0.0)),
        wall,
        Round::Smooth(4.0),
    );
    let (v, tool) = (vol(&b), wall.solid(run, 0.0));
    let asks = [
        (false, BooleanOp::Subtract, v, Check::Clean),
        (false, BooleanOp::Union, v + wall.volume(run), Check::Cusp),
        (true, BooleanOp::Union, v + wall.volume(run), Check::Cusp),
    ];
    nets_hold(&b, &tool, &asks, &BOTH, "hole of nets");
}

/// A tapered boss on a lying rod, as nets. Under Prove even the analytic bodies give no answer in ten
/// minutes (row PF8745), so this is the Sample mode's.
#[test]
fn a_boss_of_nets_on_a_lying_rod_drawn_longer() {
    // radius 9 at height 5, the wall's own height being measured from the plate's top
    let slope = fmath::tan(5.0_f64.to_radians());
    let wall = Wall {
        r: 9.0 - (TOP - 5.0) * slope,
        draft: 5.0,
    };
    let rod = with_cx(|cx| {
        let f = frame(p3(-30.0, 0.0, 0.0), Vec3::X, Vec3::new(0.0, 0.0, -1.0));
        scx_make::cylinder(&f, mm(15.0), mm(60.0), cx).unwrap().body
    });
    let (short, long) = ([5.0, 35.0], [5.0, 45.0]);
    let whole = union(&rod, &wall.solid(short, 0.0));
    // where the wall meets the rod across it: y = R(z), y² + z² = 15²
    let z = (0..60).fold(13.0, |z, _| {
        let y = wall.radius(z);
        (225.0 - y * y).sqrt()
    });
    let edges = edges_at(&whole, &[p3(0.0, wall.radius(z), z)]);
    let b = under(Proofs::Sample, |cx| {
        blend_with(&whole, &[g2_ask(edges, 3.0)], &BlendOptions::default(), cx)
    })
    .unwrap()
    .done
    .body;
    let (v, past) = (vol(&b), wall.volume([35.0, 45.0]));
    assert!((v + past - 47008.9887).abs() < 2e-3, "{v} and {past}");
    let tool = wall.solid(long, 0.0);
    let at = [v, wall.volume(short), past];
    let asks = of_boss(at).map(|(first, op, truth, check)| match op {
        BooleanOp::Union => (first, op, truth, Check::Slow),
        _ => (first, op, truth, check),
    });
    nets_hold(&b, &tool, &asks, &[Proofs::Sample], "nets on a rod");
}
