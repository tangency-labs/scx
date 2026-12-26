// Written for solidcorex. Apache-2.0.
//! A rim split into pieces is one rim (rows `PF9244`, `PF9245`): picked in two, three or five pieces
//! in any order, a blend takes what it takes of the whole circle and says the same, whichever
//! option is asked. Which edge is kept is a matter of the shape, not of how a circle is divided.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeOverflow, InsertError, PlanError, SetBack, Size,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, VertexId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::split_edge;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::Section;

use crate::sc::{arc, block, cut, cylinder, extrude_xy, line, mm, union, vol, with_cx};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The arcs of `b` on the circle of `r` about the z axis at height `z`, longest first.
fn on_circle(b: &Brep, r: f64, z: f64) -> Vec<(EdgeId, f64, f64)> {
    let mut at: Vec<(EdgeId, f64, f64)> = b
        .edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let third = interval.length() / 3.0;
            let on = [0.0, 1.0, 2.0, 3.0].iter().all(|k| {
                let p = curve.point(interval.min() + k * third);
                (fmath::hypot(p.x, p.y) - r).abs() < 1e-6 && (p.z - z).abs() < 1e-6
            });
            let straight = matches!(curve, Curve::Line(_));
            (on && !straight).then(|| (e.id(), interval.min(), interval.max()))
        })
        .collect();
    at.sort_by(|a, b| (b.2 - b.1).total_cmp(&(a.2 - a.1)).then(a.0.cmp(&b.0)));
    at
}

/// `b` with its rim of `r` at `z` in `n` pieces, no two alike.
fn split(b: &Brep, r: f64, z: f64, n: usize) -> Brep {
    let mut out = b.clone();
    while on_circle(&out, r, z).len() < n {
        let (e, lo, hi) = on_circle(&out, r, z)[0];
        out = with_cx(|cx| split_edge(&out, e, lo + 0.37 * (hi - lo), cx))
            .unwrap()
            .done
            .body;
    }
    out
}

/// What a blend of the rims took and said: the volume, the faces left, the kinds of its warnings.
#[derive(Debug, Clone, PartialEq)]
struct Took {
    volume: f64,
    faces: usize,
    said: Vec<String>,
    /// How it was proved, printed and not compared: a cut and a trace of one body differ in it.
    proof: Vec<String>,
}

fn blend(
    b: &Brep,
    edges: Vec<EdgeId>,
    size: Size,
    law: EdgeOverflow,
    (proofs, nets): (Proofs, bool),
) -> Result<Took, String> {
    let section = match size {
        Size::Radius(_) => Section::Circle,
        _ => Section::Chord,
    };
    let ask = [BlendAsk {
        edges,
        size,
        section,
    }];
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(nets);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        edge_overflow: law,
        ..BlendOptions::default()
    };
    let made = blend_with(b, &ask, &opts, cx).map_err(|e| format!("refused {e:.150?}"))?;
    let out = &made.done.body;
    let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
    let mut said: Vec<String> = made
        .done
        .report
        .warnings
        .iter()
        .map(|w| match w.kind {
            WarningKind::PickNotHonoured { why } => format!("{why:?}")
                .chars()
                .take_while(|c| c.is_alphanumeric())
                .collect(),
            ref k => format!("{k:?}")
                .chars()
                .take_while(|c| c.is_alphanumeric())
                .collect(),
        })
        .collect();
    said.sort();
    said.dedup();
    let (proof, mut said): (Vec<String>, Vec<String>) = said
        .into_iter()
        .partition(|s| matches!(s.as_str(), "Sampled" | "Decided"));
    if !(report.is_clean() && report.class == Class::Solid) {
        said.push("NOT SOUND".into());
    }
    Ok(Took {
        volume: vol(b) - vol(out),
        faces: out.faces().count(),
        said,
        proof,
    })
}

/// A part whose rims stand on circles about the z axis: what it is, the body, each rim's radius and
/// height, and how wide the narrow side beside the first is.
type Part = (&'static str, Brep, Vec<(f64, f64)>, f64);

fn parts() -> Vec<Part> {
    let slab = || block([-10.0, -10.0, -10.0], [20.0, 20.0, 10.0]);
    let disc = || cylinder([0.0, 0.0, -10.0], UP, 20.0, 10.0);
    let ledge = union(&disc(), &cylinder([0.0; 3], UP, 17.0, 5.0));
    let low = union(&disc(), &cylinder([0.0; 3], UP, 17.0, 1.0));
    let boss = union(&slab(), &cylinder([0.0; 3], UP, 5.0, 1.0));
    let bore = cut(&slab(), &cylinder([0.0, 0.0, -1.0], UP, 5.0, 2.0));
    let half = cut(&ledge, &block([-30.0, -30.0, -11.0], [60.0, 30.0, 30.0]));
    // the half the wall's seam stands in: the Boolean itself leaves a vertex on the rim there
    let seamed = cut(&ledge, &block([-30.0, -30.0, -11.0], [30.0, 60.0, 30.0]));
    let foot = split(&ledge, 17.0, 0.0, 2);
    // walls in two pieces, a joint of theirs on the rim
    let halves = |r: f64, z0: f64, z1: f64| {
        extrude_xy(
            vec![arc([0.0; 2], r, 0.5, PI), arc([0.0; 2], r, 0.5 + PI, PI)],
            vec![],
            z0,
            z1,
        )
    };
    let walls = union(&halves(20.0, -10.0, 0.0), &halves(17.0, 0.0, 5.0));
    // a post round at one end and square at the other on a base that follows it, 3 out
    let bullet = |r: f64, z0: f64, z1: f64| {
        extrude_xy(
            vec![
                arc([0.0; 2], r, 0.0, PI),
                line([-r, 0.0], [-r, -30.0]),
                line([-r, -30.0], [r, -30.0]),
                line([r, -30.0], [r, 0.0]),
            ],
            vec![],
            z0,
            z1,
        )
    };
    let outline = union(&bullet(20.0, -10.0, 0.0), &bullet(17.0, 0.0, 5.0));
    vec![
        ("ledge", ledge, vec![(20.0, 0.0)], 3.0),
        ("boss", boss, vec![(5.0, 1.0)], 1.0),
        ("bore", bore, vec![(5.0, 0.0)], 1.0),
        (
            "plate",
            cylinder([0.0; 3], UP, 5.0, 1.0),
            vec![(5.0, 1.0)],
            1.0,
        ),
        ("half", half, vec![(20.0, 0.0)], 3.0),
        ("seamed", seamed, vec![(20.0, 0.0)], 3.0),
        ("walls", walls, vec![(20.0, 0.0)], 3.0),
        ("foot", foot, vec![(20.0, 0.0)], 3.0),
        ("outline", outline, vec![(20.0, 0.0)], 3.0),
        ("both", low, vec![(20.0, 0.0), (17.0, 1.0)], 1.0),
    ]
}

fn rims(b: &Brep, at: &[(f64, f64)]) -> Vec<EdgeId> {
    at.iter()
        .flat_map(|&(r, z)| on_circle(b, r, z).into_iter().map(|x| x.0))
        .collect()
}

/// Whole and split, by part, option, proof mode and size: one volume, one edge kept, one set of
/// warnings.
fn table(nets: bool, modes: &[Proofs], sizes: &[f64], pieces: &[usize]) {
    let mut wrong = Vec::new();
    let ledge = parts().swap_remove(0).1;
    for (what, body, at, side) in parts() {
        for &proofs in modes {
            let twin = |b: &Brep| {
                if nets {
                    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
                } else {
                    b.clone()
                }
            };
            // walls or a foot in two pieces are the same disc and boss
            let whole = twin(if matches!(what, "walls" | "foot") {
                &ledge
            } else {
                &body
            });
            let cuts: Vec<(usize, Brep)> = pieces
                .iter()
                .map(|&n| {
                    let b = at
                        .iter()
                        .fold(body.clone(), |b, &(r, z)| split(&b, r, z, n));
                    (n, twin(&b))
                })
                .collect();
            for law in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                for &share in sizes {
                    let d: Length = mm(share * side);
                    for (kind, size) in [
                        ("round", Size::Radius(d)),
                        ("chamfer", Size::Chamfer(Chamfer::Equal(d))),
                    ] {
                        let one =
                            blend(&whole, rims(&whole, &at), size.clone(), law, (proofs, nets));
                        for (n, b) in &cuts {
                            let mut picks = rims(b, &at);
                            if n % 2 == 1 {
                                picks.reverse();
                            }
                            let many = blend(b, picks, size.clone(), law, (proofs, nets));
                            let same = match (&one, &many) {
                                (Ok(a), Ok(b)) => {
                                    (a.volume - b.volume).abs() < 1e-9 * vol(&body)
                                        && a.said == b.said
                                }
                                (Err(_), Err(_)) => true,
                                _ => false,
                            };
                            let row = format!(
                                "{} {what} nets={nets} {proofs:?} {law:?} {kind} {share} in {n}: \
                                 whole {one:?} split {many:?}",
                                if same { "same " } else { "WRONG" }
                            );
                            println!("{row}");
                            if !same {
                                wrong.push(row);
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} rows: {wrong:#?}", wrong.len());
}

/// A third wider than the narrow side, in three pieces: feet, outer edges, half rims, one of them across
/// the wall's seam, a rim that runs on into straight sides, and two rims at once.
#[test]
fn a_rim_in_pieces_is_the_whole_rim() {
    table(false, &[Proofs::Prove], &[1.34], &[3]);
}

/// A disc of 20 under a boss of 17, its rim in two, and the walls or the foot too: a chamfer
/// of 4 by default ends at the boss's foot, `4 (1 - u / 3)` deep at `u` from the rim.
#[test]
fn a_rim_in_two_pieces_keeps_the_foot_the_whole_one_keeps() {
    for (what, body, at, _) in parts() {
        if !matches!(what, "ledge" | "walls" | "foot") {
            continue;
        }
        let b = split(&body, 20.0, 0.0, 2);
        let picks = rims(&b, &at);
        assert_eq!(picks.len(), 2, "{what}");
        let size = Size::Chamfer(Chamfer::Equal(mm(4.0)));
        let made = blend(
            &b,
            picks,
            size,
            EdgeOverflow::KeepEdges,
            (Proofs::Prove, false),
        );
        let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
        // 2 pi of the integral of (20 - u) 4 (1 - u / 3) over [0, 3]
        let want = 2.0 * PI * 4.0 * (20.0 * 1.5 - 1.5);
        assert!(
            (made.volume - want).abs() < 1e-7,
            "{what}: {made:?}, not {want}"
        );
        assert_eq!(made.said, ["DistanceStopsAtEdge"], "{what}");
    }
}

/// A boss 1 high on the disc, both rims chamfered 1 and 2, the boss's in two pieces. Taken together, a
/// turn each: of the disc's rim `d` as deep as wide; of the boss's side all of it, down to its foot by
/// default, and past the foot no deeper where asked to run past.
#[test]
fn a_split_boss_rim_beside_another_rim_builds_as_the_whole_one_does() {
    let (_, body, at, _) = parts().pop().unwrap();
    let b = split(&body, 17.0, 1.0, 2);
    // the integrals of depth by radius over the width
    let own = |r: f64, d: f64| d * d * (0.5 * r - d / 6.0);
    let past = 16.5 + 7.5 + 1.0 / 3.0;
    for (d, law, boss) in [
        (1.0, EdgeOverflow::KeepEdges, own(17.0, 1.0)),
        (1.0, EdgeOverflow::RollPast, own(17.0, 1.0)),
        (2.0, EdgeOverflow::KeepEdges, 0.5 * own(17.0, 2.0)),
        (2.0, EdgeOverflow::RollPast, past),
    ] {
        let picks = rims(&b, &at);
        assert_eq!(picks.len(), 3);
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        let made = blend(&b, picks, size, law, (Proofs::Prove, false));
        let made = made.unwrap_or_else(|e| panic!("{d} {law:?}: {e}"));
        let want = 2.0 * PI * (own(20.0, d) + boss);
        assert!(
            (made.volume - want).abs() < 1e-7,
            "{d} {law:?}: {made:?}, not {want}"
        );
    }
}

/// The part `what` of [`parts`].
fn part(what: &str) -> Brep {
    parts().into_iter().find(|p| p.0 == what).unwrap().1
}

fn rounds(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// What the rounds `asks` take of `b` with a setback of 1 at each of `at`, edges kept, and the setbacks
/// said not to be honoured: each by its pick and why.
fn set_back(
    b: &Brep,
    asks: &[BlendAsk],
    at: &[(EdgeId, Option<VertexId>)],
) -> Result<(f64, Vec<(Entity, NotHonoured)>), InsertError> {
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::KeepEdges,
        setbacks: at
            .iter()
            .map(|&(edge, vertex)| SetBack {
                edge,
                vertex,
                distance: mm(1.0),
            })
            .collect(),
        ..BlendOptions::default()
    };
    let made = with_cx(|cx| blend_with(b, asks, &opts, cx))?;
    let out = &made.done.body;
    let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
    assert!(report.is_clean() && report.class == Class::Solid, "{at:?}");
    let said = made
        .done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::PickNotHonoured { why }
                if !matches!(why, NotHonoured::DistanceStopsAtEdge { .. }) =>
            {
                Some((w.entity, why))
            }
            _ => None,
        });
    Ok((vol(b) - vol(out), said.collect()))
}

/// Half a ledge, its rim whole and in two pieces, with each piece's outer end and the vertex
/// between them.
fn half_in_two() -> (Brep, EdgeId, Brep, [(EdgeId, VertexId); 2], VertexId) {
    let whole = part("half");
    let b = split(&whole, 20.0, 0.0, 2);
    let (one, two) = (rims(&whole, &[(20.0, 0.0)]), rims(&b, &[(20.0, 0.0)]));
    let ends = |e: EdgeId| b.edge(e).unwrap().ends();
    let [x, y] = two[..] else { panic!("{two:?}") };
    let between = ends(x).into_iter().find(|v| ends(y).contains(v)).unwrap();
    let outer = [x, y].map(|e| (e, ends(e).into_iter().find(|&v| v != between).unwrap()));
    (whole, one[0], b, outer, between)
}

/// A setback at an outer end of a rim in two pieces is the whole rim's there, whichever piece goes
/// into the other: the round only ends there, which is said of the piece it was asked on. Both ends
/// at once too.
#[test]
fn a_setback_at_an_end_of_a_rim_in_pieces_is_the_whole_rims() {
    let (whole, rim, b, outer, _) = half_in_two();
    let picks = outer.map(|(e, _)| e);
    let end = |e: EdgeId, vertex| (Entity::Edge(e), NotHonoured::SetbackAtRoundEnd { vertex });
    let (plain, _) = set_back(&whole, &[rounds(&[rim], 4.0)], &[]).unwrap();
    for at in [&outer[..1], &outer[1..], &outer[..]] {
        let on_whole: Vec<_> = at.iter().map(|&(_, v)| (rim, Some(v))).collect();
        let (one, mut said) = set_back(&whole, &[rounds(&[rim], 4.0)], &on_whole).unwrap();
        said.sort();
        let mut want: Vec<_> = at.iter().map(|&(_, v)| end(rim, v)).collect();
        want.sort();
        assert_eq!(said, want);
        let on_pieces: Vec<_> = at.iter().map(|&(e, v)| (e, Some(v))).collect();
        for order in [picks, [picks[1], picks[0]]] {
            let (many, mut said) = set_back(&b, &[rounds(&order, 4.0)], &on_pieces)
                .unwrap_or_else(|e| panic!("{on_pieces:?}: {e:?}"));
            assert!(
                (one - plain).abs() < 1e-9 && (many - one).abs() < 1e-7,
                "{many} {one}"
            );
            said.sort();
            let mut want: Vec<_> = at.iter().map(|&(e, v)| end(e, v)).collect();
            want.sort();
            assert_eq!(said, want);
        }
    }
}

/// A setback that names the vertex between two pieces, or a piece and no vertex, or a vertex that is
/// not its piece's, is about the pieces: they stay, and it is said of the pick it was asked on. Two arcs
/// are then rounded past the foot, which is said of each.
#[test]
fn a_setback_between_two_pieces_keeps_them_apart() {
    let (_, _, b, outer, between) = half_in_two();
    let [(x, vx), (y, vy)] = outer;
    let asks = [rounds(&[x, y], 4.0)];
    let on = Entity::Edge;
    let round_end = |vertex| NotHonoured::SetbackAtRoundEnd { vertex };
    let join = NotHonoured::SetbackAtJoin { vertex: between };
    for (at, want) in [
        (vec![(x, Some(between))], vec![(on(x), join)]),
        (vec![(y, Some(between))], vec![(on(y), join)]),
        (
            vec![(x, None), (y, None)],
            vec![
                (on(x), round_end(vx)),
                (on(x), join),
                (on(y), round_end(vy)),
                (on(y), join),
            ],
        ),
        (
            vec![(x, Some(vy))],
            vec![(on(x), NotHonoured::SetbackOffItsEdge { vertex: vy })],
        ),
    ] {
        let (_, mut said) = set_back(&b, &asks, &at).unwrap_or_else(|e| panic!("{at:?}: {e:?}"));
        said.sort();
        let mut want = want;
        want.extend([x, y].map(|e| (on(e), NotHonoured::EdgeRolledPast)));
        want.sort();
        assert_eq!(said, want, "{at:?}");
    }
}

/// Pieces asked at two sizes are two rounds: neither goes into the other, and a setback at the outer
/// end of either changes nothing of what is built or refused.
#[test]
fn pieces_of_two_sizes_keep_their_setbacks() {
    let (_, _, b, outer, _) = half_in_two();
    let asks = [rounds(&[outer[0].0], 4.0), rounds(&[outer[1].0], 3.5)];
    let plain = set_back(&b, &asks, &[]);
    for (e, v) in outer {
        let made = set_back(&b, &asks, &[(e, Some(v))]);
        match (&made, &plain) {
            (Ok((a, said)), Ok((b, _))) => {
                assert!((a - b).abs() < 1e-9);
                assert_eq!(
                    said[..],
                    [(
                        Entity::Edge(e),
                        NotHonoured::SetbackAtRoundEnd { vertex: v }
                    )]
                );
            }
            (Err(a), Err(b)) => assert_eq!(format!("{a:?}"), format!("{b:?}")),
            _ => panic!("{made:?}, without {plain:?}"),
        }
    }
}

/// The read of the far edges is the operation's work: where the budget (one of fewer units than the
/// read takes) or a stop ends in it, that is what is said, with the operation's own limit, and
/// what it spent is counted.
#[test]
fn a_budget_or_a_stop_in_the_read_of_the_pieces_is_the_operations() {
    let b = split(&part("walls"), 20.0, 0.0, 2);
    let asks = [rounds(&rims(&b, &[(20.0, 0.0)]), 4.0)];
    let doc = Document::default();
    for limit in [0, 1, 2] {
        let mut own = PlainCx::with_budget(limit);
        let made = blend_with(&b, &asks, &BlendOptions::default(), &mut own.cx(&doc));
        let Err(InsertError::Exhausted(x) | InsertError::Plan(PlanError::Exhausted(x))) = made
        else {
            panic!("{limit}: {made:?}");
        };
        assert_eq!(x.limit, limit);
        assert!(own.charged() > limit, "{limit}: {}", own.charged());
    }
    let (stop, settings, mut scratch) = (Stop::new(), Settings::new(), Scratch::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(&b, &asks, &BlendOptions::default(), &mut cx);
    assert!(
        matches!(
            made,
            Err(InsertError::Stopped | InsertError::Plan(PlanError::Stopped))
        ),
        "{made:?}"
    );
}
