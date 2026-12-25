// Written for solidcorex. Apache-2.0.
//! One picked piece of an edge an opening splits (row `PF7443`, Brett D161): the blend ends on the
//! opening's wall, and the part of it that passes beside the opening in one flat face; the piece
//! past the opening stays sharp.
//!
//! What a blend takes is the integral over its section of the way along the edge to its end: to
//! the wall where a line along the edge meets it, else to the plane halfway through the wall's gap.
//! For a wall of radius `b` (`b - k h` at height `h`, `k` the tangent of a cone's half angle)
//! about the unit `a` through (30, 0, 20), a line at `p` across the edge meets it where
//! `|q|^2 - (q.a)^2 = (b - k q.a)^2`, `q = p + x e`: `x = m -+ sqrt(d)`, and `m` is the plane.
//! The numbers below are that integral by Gauss' rule on panels parted where `d` changes sign,
//! in a program apart from the blend; those of the cylinders square to the edge agree with a second one
//! to 5e-7.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BesideWhy, BlendAsk, BlendOptions, Blended, GeomError, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, common, cut, edge_at, frame, mm, sound, union, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const LEFT: [f64; 3] = [14.7, 0.0, 20.0];
const RIGHT: [f64; 3] = [45.3, 0.0, 20.0];
/// The bore's radius on the edge.
const BORE: f64 = 0.602;

fn blended(
    b: &Brep,
    at: &[[f64; 3]],
    round: bool,
    size: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges: Vec<EdgeId> = at.iter().map(|p| edge_at(b, *p)).collect();
    let ask: BlendAsk = if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    };
    scx_blend::blend_with(
        b,
        &[ask],
        &BlendOptions::default(),
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// The axis of the opening: `lean` degrees down from the top, `along` degrees along the edge; and
/// the direction its seam lies in, `seam` round from the edge's side.
fn axes(lean: f64, along: f64, seam: f64) -> ([f64; 3], [f64; 3]) {
    let [s, sa, sin] = [lean.to_radians(), along.to_radians(), seam].map(fmath::sin);
    let [c, ca, cos] = [lean.to_radians(), along.to_radians(), seam].map(fmath::cos);
    let (u, w) = ([ca, -sa * c, sa * s], [0.0, s, c]);
    (
        [sa, ca * c, -ca * s],
        [0, 1, 2].map(|i| cos * u[i] + sin * w[i]),
    )
}

/// A bore through (30, 0, 20), or its cone (radius `BORE` there, less by `k` a mm inward, down to
/// 0.202 and then a bore of that radius).
fn opening(lean: f64, along: f64, seam: f64, k: f64) -> Brep {
    let (d, x) = axes(lean, along, seam);
    let from = |l: f64| frame([30.0 - l * d[0], -l * d[1], 20.0 - l * d[2]], d, x);
    if k == 0.0 {
        return with_cx(|cx| {
            scx_make::cylinder(&from(11.0), mm(BORE), mm(100.0), cx)
                .unwrap()
                .body
        });
    }
    let (back, to) = if k > 0.0 { (8.0, 0.4 / k) } else { (2.0, 43.0) };
    let cone = with_cx(|cx| {
        scx_make::cone(
            &from(back),
            [mm(BORE + k * back), mm(BORE - k * to)],
            mm(back + to),
            cx,
        )
        .unwrap()
        .body
    });
    if k > 0.0 {
        let bore = with_cx(|cx| {
            scx_make::cylinder(&from(back), mm(0.202), mm(100.0), cx)
                .unwrap()
                .body
        });
        union(&cone, &bore)
    } else {
        cone
    }
}

fn plain() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// `body` blended is sound, has taken (or on a concave edge given) `truth`, owes no retry, and the
/// piece past the opening is the edge it was.
fn ends_right(case: &str, body: &Brep, pick: [f64; 3], round: bool, size: f64, truth: f64) {
    let other = edge_at(body, if pick == LEFT { RIGHT } else { LEFT });
    for proofs in MODES {
        let case = format!("{case}, {proofs:?} round {round} {size} at {}", pick[0]);
        let done =
            blended(body, &[pick], round, size, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(&case, &done.done.body);
        let took = (vol(body) - vol(&done.done.body)).abs();
        assert!((took - truth).abs() < 3e-6, "{case}: {took}, not {truth}");
        let [still] = done.done.changes.edges.kept(other)[..] else {
            panic!("{case}: the other piece is no longer one edge");
        };
        let ends = |b: &Brep, e: EdgeId| {
            let mut at = b
                .edge(e)
                .unwrap()
                .ends()
                .map(|v| b.vertex(v).unwrap().point());
            at.sort_by(|p, q| p.x.total_cmp(&q.x));
            at
        };
        let (was, is) = (ends(body, other), ends(&done.done.body, still));
        for (p, q) in was.iter().zip(is) {
            assert!(p.distance(q) < 1e-7, "{case}: the other piece moved");
        }
    }
}

/// A bore through the edge, leaning into the part and along the edge, wherever its seam lies. The
/// end grows from the size the blend first passes the bore at (0.64065 at 20 degrees).
#[test]
fn a_piece_beside_a_bore_ends_on_its_wall_and_in_a_flat() {
    for (round, by_size, along) in [
        (
            true,
            [2.586273, 10.703090, 57.331859],
            [10.753605, 10.597742],
        ),
        (
            false,
            [6.029722, 24.992516, 133.893845],
            [25.208175, 24.666251],
        ),
    ] {
        let body = cut(&plain(), &opening(20.0, 0.0, 1.0, 0.0));
        for (size, truth) in [0.64, 1.3, 3.0].into_iter().zip(by_size) {
            ends_right("lean 20", &body, LEFT, round, size, truth);
        }
        let body = cut(&plain(), &opening(20.0, 30.0, 0.0, 0.0));
        for (pick, truth) in [LEFT, RIGHT].into_iter().zip(along) {
            ends_right("along 30", &body, pick, round, 1.3, truth);
        }
    }
}

/// A cone narrowing or widening into the part, leaning both ways: the plane passes through its
/// apex and does not hold its axis.
#[test]
fn a_piece_beside_a_cone_ends_on_its_wall_and_in_a_flat() {
    let k = fmath::tan(10.0_f64.to_radians());
    for (round, narrow, wide) in [(true, 6.343952, 25.498628), (false, 14.851758, 59.682537)] {
        let body = cut(&plain(), &opening(20.0, 20.0, 0.0, k));
        ends_right("narrowing", &body, LEFT, round, 1.0, narrow);
        let body = cut(&plain(), &opening(20.0, 20.0, 0.0, -k));
        ends_right("widening", &body, LEFT, round, 2.0, wide);
    }
}

/// The same bore at the foot of a wall (the blend gives material), and through the edge between a
/// half rod's flat and its round side.
#[test]
fn a_piece_at_a_foot_and_beside_a_round_side_ends_so_too() {
    let foot = union(&plain(), &block([0.0, -10.0, 0.0], [60.0, 10.0, 40.0]));
    let body = cut(&foot, &opening(20.0, 0.0, 0.0, 0.0));
    for (round, truth) in [(true, 25.528486), (false, 59.773728)] {
        ends_right("foot", &body, RIGHT, round, 2.0, truth);
    }
    let f = frame([0.0, 30.0, 20.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let bar = with_cx(|cx| scx_make::cylinder(&f, mm(30.0), mm(60.0), cx).unwrap().body);
    let rod = common(&bar, &block([-1.0, -1.0, -20.0], [62.0, 62.0, 40.0]));
    let body = cut(&rod, &opening(20.0, 0.0, 1.0, 0.0));
    ends_right("rod", &body, RIGHT, true, 1.3, 11.476762);
}

/// A slot one deep whose walls lean 20 degrees toward each other: under its floor the blend ends
/// on the wall's own plane carried on. The section is `r^2 / 2` or `(1 - pi/4) r^2`, its
/// middle `r / 3` or `(5/6 - pi/4) / (1 - pi/4) r` down; the end at `29 + tan 20` of that.
#[test]
fn a_piece_at_a_leaning_flat_wall_ends_on_its_plane_under_the_floor() {
    let t = fmath::tan(20.0_f64.to_radians());
    let corners = [
        [29.0 - 5.0 * t, -5.0],
        [31.0 + 5.0 * t, -5.0],
        [31.0 - t, 1.0],
        [29.0 + t, 1.0],
    ]
    .map(|[x, y]: [f64; 2]| Point2::new(x, y));
    let slot = with_cx(|cx| {
        let sides = (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0, -1.0, 20.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(40.0)), cx)
            .unwrap()
            .body
    });
    let body = cut(&plain(), &slot);
    let quarter = core::f64::consts::FRAC_PI_4;
    let (r, down) = (2.0, (5.0 / 6.0 - quarter) / (1.0 - quarter));
    let rounded = (1.0 - quarter) * r * r * (29.0 + t * r * down);
    for pick in [LEFT, RIGHT] {
        ends_right("slot", &body, pick, true, r, rounded);
        ends_right(
            "slot",
            &body,
            pick,
            false,
            r,
            0.5 * r * r * (29.0 + t * r / 3.0),
        );
    }
}

/// The opening is the same wall after the blend: its face keeps its name and its surface, and the
/// rim where it comes out of the part away from the blend is the edges it was.
#[test]
fn the_opening_keeps_its_wall_and_its_far_rim() {
    for (what, lean, along, seam, k) in [
        ("bore", 20.0, 0.0, 1.0, 0.0),
        ("bore along", 20.0, 30.0, 0.0, 0.0),
        ("cone", 20.0, 20.0, 0.0, -0.17632698070846498),
    ] {
        let body = cut(&plain(), &opening(lean, along, seam, k));
        let wall: FaceId = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
            .unwrap()
            .id();
        let far = |b: &Brep| {
            let on = |f: FaceId| {
                b.face(f)
                    .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
            };
            let mut rim: Vec<EdgeId> = b
                .edges()
                .filter(|e| e.fins().any(|f| on(f.face)))
                .filter(|e| {
                    e.ends()
                        .into_iter()
                        .all(|v| b.vertex(v).unwrap().point().y > 5.0)
                })
                .map(scx_brep::Edge::id)
                .collect();
            rim.sort_unstable();
            rim
        };
        let rim = far(&body);
        assert!(!rim.is_empty(), "{what}");
        for proofs in MODES {
            let done = blended(&body, &[LEFT], false, 1.3, proofs).unwrap();
            let out = &done.done.body;
            let [still] = done.done.changes.faces.kept(wall)[..] else {
                panic!("{what}: the wall is no longer one face");
            };
            assert_eq!(
                out.face(still).unwrap().surface(),
                body.face(wall).unwrap().surface(),
                "{what}"
            );
            assert_eq!(far(out), rim, "{what} {proofs:?}: the far rim");
            assert!(!done.made.iter().any(|m| m.face() == still), "{what}");
            let owes = |o: Owed| {
                done.done.report.warnings.iter().any(|w| {
                    format!("{w:?}").contains(o.name())
                        && matches!(w.entity, Entity::Face(_) | Entity::Edge(_))
                })
            };
            assert!(!owes(Owed::PinRetry), "{what}");
            // the cone's filling is cut on the Boolean's second walk (`PF1251`)
            assert!(what == "cone" || !owes(Owed::ScxRetry), "{what}");
        }
    }
}

/// What lies beside or behind the opening where the flat end would: another bore, a boss, a slot
/// close behind the edge. Refused by name; a blind bore's floor within the blend too, with the
/// size that stays clear of it. (Something standing in the opening is the ordinary blend's:
/// `pin_c28_run_out`.)
#[test]
fn a_flat_end_that_would_meet_something_else_is_refused_by_name() {
    let body = cut(&plain(), &opening(20.0, 0.0, 1.0, 0.0));
    let post = |at, z, r, h| {
        let x = if z == [1.0, 0.0, 0.0] {
            [0.0, 1.0, 0.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        with_cx(|cx| {
            scx_make::cylinder(&frame(at, z, x), mm(r), mm(h), cx)
                .unwrap()
                .body
        })
    };
    // along the edge, 0.7 behind and 2.1 under it
    let bored = cut(&body, &post([-1.0, 0.7, 17.9], [1.0, 0.0, 0.0], 0.15, 62.0));
    // on the top, clear of the bore's mouth, which reaches 1.76 from the edge
    let bossed = union(&body, &post([30.0, 2.6, 20.0], [0.0, 0.0, 1.0], 0.5, 4.0));
    let thin = cut(&body, &block([10.0, 1.5, 10.0], [40.0, 4.0, 11.0]));
    for (what, b, size) in [
        ("bore", &bored, 3.0),
        ("boss", &bossed, 3.0),
        ("thin wall", &thin, 2.0),
    ] {
        for proofs in MODES {
            match blended(b, &[LEFT], false, size, proofs) {
                Err(InsertError::BesideOpening {
                    why: BesideWhy::Crowded,
                    ..
                }) => {}
                Err(e) => panic!("{what} {proofs:?}: {e:?}"),
                Ok(d) => panic!("{what} {proofs:?}: took {}", vol(b) - vol(&d.done.body)),
            }
        }
    }
    let (d, x) = axes(20.0, 0.0, 1.0);
    let from = frame([30.0, -11.0 * d[1], 20.0 - 11.0 * d[2]], d, x);
    let short = with_cx(|cx| {
        scx_make::cylinder(&from, mm(BORE), mm(12.0), cx)
            .unwrap()
            .body
    });
    let blind = cut(&plain(), &short);
    let fits = match blended(&blind, &[LEFT], false, 2.0, Proofs::Prove) {
        Err(InsertError::BesideOpening {
            why: BesideWhy::WallEnds { fits },
            ..
        }) => fits,
        other => panic!(
            "a blind bore's floor within the blend: {:?}",
            other.map(|_| ())
        ),
    };
    // the floor is 1 down the axis, and a chamfer's rail on the top `s cos 20` down it
    let most = 1.0 / fmath::cos(20.0_f64.to_radians());
    assert!((fits.mm() - most).abs() < 1e-6, "{fits:?}, not {most}");
    blended(&blind, &[LEFT], false, 0.99 * most, Proofs::Prove).unwrap();
}

/// A wall's foot along the edge's line.
fn foot() -> Brep {
    union(
        &block([0.0, -15.0, 0.0], [60.0, 30.0, 20.0]),
        &block([0.0, 0.0, 20.0], [60.0, 15.0, 20.0]),
    )
}

/// A bar of radius 5 lying across the foot, its axis 2 under the edge: the edge runs into a hump
/// of material there, not into an opening, and the ordinary blend answers. Each line of it ends
/// on the bar, and over the bar's top runs to the middle: the integral over the section of
/// `30 - sqrt(25 - (2 + h)^2)`, `h` the height over the edge, and 30 from `h` = 3 on.
#[test]
fn a_hump_across_the_edge_is_no_opening() {
    let f = frame([30.0, -15.0, 18.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let bar = with_cx(|cx| scx_make::cylinder(&f, mm(5.0), mm(30.0), cx).unwrap().body);
    let body = union(&foot(), &bar);
    ends_right("hump", &body, LEFT, true, 4.0, 89.508_804);
    ends_right("hump", &body, LEFT, false, 4.0, 212.627_523);
}

/// The foot parted by a bore of radius 5 that is open to the front, its foot edge rounded together
/// with the upright side's edge it meets at the bore: the two make a corner there, which is no free
/// end of the foot's round. The round of the foot rolls over the other one's and is cut off flush
/// with the side, `CORNER r^3` more than the plain rounds 25 and 15 long
/// (the polar integral about the side's round; pin case 10876 is this corner on a real part).
#[test]
fn a_corner_of_two_picked_edges_at_the_bore_is_no_free_end() {
    const CORNER: f64 = 0.047_071_660_8;
    let f = frame([30.0, 0.0, -5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bore = with_cx(|cx| scx_make::cylinder(&f, mm(5.0), mm(60.0), cx).unwrap().body);
    let body = cut(
        &cut(&foot(), &bore),
        &block([25.0, -20.0, -5.0], [10.0, 20.0, 60.0]),
    );
    for proofs in MODES {
        for r in [0.5, 4.0] {
            let case = format!("{proofs:?} {r}");
            let done = blended(&body, &[LEFT, [25.0, -7.0, 20.0]], true, r, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let gave = vol(&done.done.body) - vol(&body);
            let truth = 10.0 * (1.0 - core::f64::consts::FRAC_PI_4) * r * r + CORNER * r * r * r;
            assert!((gave - truth).abs() < 3e-6, "{case}: {gave}, not {truth}");
        }
    }
}

/// A floor in two slabs whose ends facing each other are bars of radius 5, axes 4 under the edge
/// and 16 apart, and a wall along both: the foot's edge is parted by the valley between the bars.
/// They bulge, so the valley is no opening. The bar carried on reaches 1 over the edge, and a
/// blend that goes higher is refused by the ordinary route with the size that fits, under 1.
#[test]
fn a_valley_between_two_bars_is_no_opening() {
    let slab = |x: f64, axis: f64| {
        let f = frame([axis, -15.0, 16.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let bar = with_cx(|cx| scx_make::cylinder(&f, mm(5.0), mm(30.0), cx).unwrap().body);
        let whole = union(&block([x, -15.0, 0.0], [22.0, 30.0, 20.0]), &bar);
        common(&whole, &block([-1.0, -16.0, -1.0], [62.0, 32.0, 21.0]))
    };
    let body = union(
        &union(&slab(0.0, 22.0), &slab(38.0, 38.0)),
        &block([0.0, 0.0, 0.0], [60.0, 15.0, 40.0]),
    );
    for proofs in MODES {
        for round in [true, false] {
            let case = format!("{proofs:?} round {round}");
            match blended(&body, &[LEFT], round, 2.0, proofs) {
                Err(InsertError::Geom {
                    cause: GeomError::PassesOverEndFace { fits, .. },
                    ..
                }) => {
                    assert!(fits > 0.9 && fits <= 1.0, "{case}: {fits}");
                    let done = blended(&body, &[LEFT], round, fits, proofs)
                        .unwrap_or_else(|e| panic!("{case} at {fits}: {e:?}"));
                    sound(&case, &done.done.body);
                }
                Err(e) => panic!("{case}: {e:?}"),
                Ok(done) => panic!("{case}: built {}", vol(&done.done.body)),
            }
        }
    }
}
