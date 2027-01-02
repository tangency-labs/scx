// Written for solidcorex. Apache-2.0.
//! An opening parts one edge into pieces, and a blend wider than the opening is asked of one
//! piece: the others stay sharp (row PF8589, Brett D133). The route that fills the opening,
//! blends and cuts it again ([`scx_blend`]'s `past_opening`, row PF6211) saw the pieces as one
//! edge on the filled part and blended them all.
//!
//! And a round of a low step that ends exactly on the face of a post standing on the step (row
//! PF8588), which a tester's build made 0.0956 mm3 too small.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, EdgeOverflow, GeomError, InsertError};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, common, cut, edge_at, frame, mm, sound, union, vol, with_cx};

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn blended(
    b: &Brep,
    at: &[[f64; 3]],
    ask: Ask,
    size: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    blended_past(b, at, ask, size, proofs, EdgeOverflow::default())
}

/// [`blended`] with what a blend wider than the side beside its edge does there.
fn blended_past(
    b: &Brep,
    at: &[[f64; 3]],
    ask: Ask,
    size: f64,
    proofs: Proofs,
    edge_overflow: EdgeOverflow,
) -> Result<Blended, InsertError> {
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges = at.iter().map(|p| edge_at(b, *p)).collect();
    scx_blend::blend_with(
        b,
        &[ask(edges, size)],
        &opts,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// The bore's radius; it opens on the edge from x = 30 - `BORE` to 30 + `BORE`.
const BORE: f64 = 0.602;

/// The bore, its wall's seam `seam` round from x, leaning 20 degrees off the top or, the mirror
/// image with top and front swapped, off the front.
fn bore_off(top: bool, seam: f64) -> Brep {
    let (s, c) = (
        fmath::sin(20.0_f64.to_radians()),
        fmath::cos(20.0_f64.to_radians()),
    );
    let (y, z) = if top { (c, s) } else { (s, c) };
    let (sin, cos) = (fmath::sin(seam), fmath::cos(seam));
    let f = frame(
        [30.0, -20.0 * y, 20.0 + 20.0 * z],
        [0.0, y, -z],
        [cos, sin * z, sin * y],
    );
    with_cx(|cx| scx_make::cylinder(&f, mm(BORE), mm(80.0), cx).unwrap().body)
}

fn bore(seam: f64) -> Brep {
    bore_off(true, seam)
}

/// What a blend of `size` takes off a square corner, by the length.
fn section(round: bool, size: f64) -> f64 {
    size * size * if round { 1.0 - PI / 4.0 } else { 0.5 }
}

/// What a blend takes of a piece 30 long to the axis of a bore of radius `BORE` leaning 20
/// degrees: the integral of `one_piece_past_opening`.
fn beside(round: bool, size: f64) -> f64 {
    let took = [
        (1.8, [20.562917, 48.026816]),
        (2.0, [25.404943, 59.337987]),
        (2.5, [39.760055, 92.865916]),
        (3.0, [57.331859, 133.893845]),
        (4.0, [102.129504, 238.449703]),
    ];
    let of = took.iter().find(|(s, _)| *s == size).unwrap().1;
    of[usize::from(!round)]
}

/// A block 60 x 30 x 20 with a bore through the middle of its top front edge, leaning 20
/// degrees: two pieces, each 30 - 0.602 long. A blend wide enough to swallow the bore's mouth
/// (from `BORE / sin 20` = 1.760 on) still ends on the bore's wall, and beside the bore in the flat
/// through its axis (row PF7443, Brett D161). Either piece, rounds and chamfers.
#[test]
fn a_blend_wider_than_the_bore_takes_only_the_picked_piece() {
    let mut wrong = Vec::new();
    for (top, seam, size) in [
        (true, 0.0, 1.8),
        (true, 0.0, 2.5),
        (true, -0.6131, 1.8),
        // a prism of this size, ended square, touches the bore's traced rim (PF8742)
        (true, -0.6131, 4.0),
        (true, -2.5, 2.0),
        (true, 1.0, 2.5),
        (false, 0.0, 1.8),
    ] {
        let body = cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &bore_off(top, seam));
        let whole = vol(&body);
        for (proofs, x) in MODES.into_iter().flat_map(|p| [(p, 14.7), (p, 45.3)]) {
            for (round, ask) in [(true, round_ask as Ask), (false, chamfer_ask as Ask)] {
                let case = format!(
                    "{proofs:?} round {round} {size} at {x}, off the top {top}, seam {seam}"
                );
                let done = blended(&body, &[[x, 0.0, 20.0]], ask, size, proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &done.done.body);
                let took = whole - vol(&done.done.body);
                let expected = beside(round, size);
                if (took - expected).abs() > 3e-6 {
                    wrong.push(format!("{case}: took {took}, not {expected}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A chip in the bore, in the way of the round, keeps its end square. That end's one touch with the
/// bore's fitted rim is decided on the rim as it is held (PF8742). That rim is an edge of a step's
/// body only; the finished body still says what it rests on, and is the one the round gives where
/// the bore's seam lies on the other side and nothing touches.
#[test]
fn a_square_end_on_a_fitted_rim_says_what_it_rests_on() {
    let chipped = |seam| {
        let bored = cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &bore(seam));
        union(&bored, &block([29.95, 0.1, 19.7], [0.1; 3]))
    };
    let [body, clear] = [-0.6131, 0.6131].map(chipped);
    for (proofs, x) in MODES.into_iter().flat_map(|p| [(p, 14.7), (p, 45.3)]) {
        let round = |b| blended(b, &[[x, 0.0, 20.0]], round_ask, 4.0, proofs).unwrap();
        let done = round(&body);
        let (v, truth) = (vol(&done.done.body), vol(&round(&clear).done.body));
        assert!(
            (v - truth).abs() < 1e-6,
            "{proofs:?} at {x}: {v}, not {truth}"
        );
        // the chip is still there, whole: a block about it in the bore holds nothing else
        let chip = vol(&common(
            &done.done.body,
            &block([29.9, 0.05, 19.65], [0.2; 3]),
        ));
        assert!(
            (chip - 1e-3).abs() < 1e-9,
            "{proofs:?} at {x}: a chip of {chip}"
        );
        let owed = Owed::OneTouchHeld;
        let said = |w: &Warning| w.kind == WarningKind::Decided { owed };
        assert_eq!(
            done.done.report.warnings.iter().any(said),
            proofs == Proofs::Sample,
            "{proofs:?} at {x}: {:?}",
            done.done.report.warnings
        );
    }
}

/// Both pieces picked: the blend runs over the bore, the blended block less the bore.
#[test]
fn both_pieces_picked_are_blended_over_the_bore() {
    let plain = block([0.0; 3], [60.0, 30.0, 20.0]);
    let body = cut(&plain, &bore(0.0));
    for proofs in MODES {
        let whole = blended(&plain, &[[14.7, 0.0, 20.0]], round_ask, 1.8, proofs).unwrap();
        let truth = vol(&cut(&whole.done.body, &bore(0.0)));
        let picks = [[14.7, 0.0, 20.0], [45.3, 0.0, 20.0]];
        let done = blended(&body, &picks, round_ask, 1.8, proofs).unwrap();
        sound(&format!("{proofs:?}"), &done.done.body);
        let v = vol(&done.done.body);
        assert!((v - truth).abs() < 1e-6, "{proofs:?}: {v}, not {truth}");
    }
}

/// The bore through (30, 0, 20), leaning `lean` degrees off the top and `along` along the edge,
/// its wall's seam `seam` round from the edge's side.
fn leaning_bore(at: f64, lean: f64, along: f64, seam: f64) -> Brep {
    let [s, sa, sin] = [lean.to_radians(), along.to_radians(), seam].map(fmath::sin);
    let [c, ca, cos] = [lean.to_radians(), along.to_radians(), seam].map(fmath::cos);
    let d = [sa, ca * c, -ca * s];
    let (u, w) = ([ca, -sa * c, sa * s], [0.0, s, c]);
    let from = [at - 20.0 * d[0], -20.0 * d[1], 20.0 - 20.0 * d[2]];
    let f = frame(from, d, [0, 1, 2].map(|i| cos * u[i] + sin * w[i]));
    with_cx(|cx| {
        scx_make::cylinder(&f, mm(BORE), mm(100.0), cx)
            .unwrap()
            .body
    })
}

/// Both pieces picked, the blend passing beside the bore, wherever the seam of the bore's wall
/// lies (row PF8894): one blend of the whole edge, the bore cut through it. Before, some seams
/// were refused (`blend_trim`, `blend_finish`; on the half rod `blend_corner`). Expected: the
/// integral over the blend's section of 60 less the bore's chord there.
#[test]
fn both_pieces_are_blended_past_the_bore_wherever_its_seam_lies() {
    let plain = block([0.0; 3], [60.0, 30.0, 20.0]);
    let f = frame([0.0, 30.0, 20.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let bar = with_cx(|cx| scx_make::cylinder(&f, mm(30.0), mm(60.0), cx).unwrap().body);
    let rod = common(&bar, &block([-1.0, -1.0, -20.0], [62.0, 62.0, 40.0]));
    let (round, chamfer) = (round_ask as Ask, chamfer_ask as Ask);
    for (part, lean, along, seams, ask, size, expected) in [
        (&plain, 10.0, 0.0, [1.0, 0.0], round, 3.0, 114.665_696),
        (&plain, 10.0, 0.0, [1.0, 0.0], chamfer, 3.0, 267.896_754),
        (&plain, 70.0, 0.0, [-0.7, 0.0], round, 1.3, 21.406_180),
        (&plain, 20.0, 45.0, [1.0, 0.0], chamfer, 1.3, 49.688_883),
        // wider than four bores: a quarter of the size past the pick is beyond the bore
        (&plain, 20.0, 0.0, [1.0, 0.0], round, 5.0, 319.602_759),
        (&rod, 20.0, 0.0, [0.0, 1.0], round, 0.65, 5.521_441),
        (&rod, 20.0, 0.0, [0.0, 1.0], round, 3.0, 135.726_977),
        (&rod, 20.0, 0.0, [0.0, 1.0], round, 5.0, 430.616_238),
    ] {
        for (seam, proofs) in seams.into_iter().flat_map(|s| MODES.map(|p| (s, p))) {
            let case = format!("{proofs:?} lean {lean} along {along} seam {seam} size {size}");
            let body = cut(part, &leaning_bore(30.0, lean, along, seam));
            let picks = [[14.7, 0.0, 20.0], [45.3, 0.0, 20.0]];
            let done = blended(&body, &picks, ask, size, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let took = vol(&body) - vol(&done.done.body);
            assert!(
                (took - expected).abs() < 1e-5,
                "{case}: took {took}, not {expected}"
            );
        }
    }
}

/// What a blend of `size` on a square edge takes by the length, wider than one side, `side` wide. Kept
/// (row `PF7858`, Brett D134), it ends at that side's far edge: a round's ball touches that edge
/// and the other side, `up` from the corner; a chamfer keeps its distance there. Rolled past, it
/// is the blend of its size cut off at that edge.
fn past_side(round: bool, size: f64, side: f64, kept: bool) -> f64 {
    if !round {
        return side * if kept { 0.5 * size } else { size - 0.5 * side };
    }
    let u = size - side;
    let up = (size * size - u * u).sqrt();
    let under = 0.5 * (size * size * fmath::acos(u / size) - u * up);
    side * if kept { up } else { size } - under
}

/// The picks said not honoured, with why.
fn said(done: &Blended) -> Vec<(Entity, NotHonoured)> {
    let warned = done.done.report.warnings.iter();
    warned
        .filter_map(|w| match w.kind {
            WarningKind::PickNotHonoured { why } => Some((w.entity, why)),
            _ => None,
        })
        .collect()
}

/// `whole`, 60 long, its edge at y = 0, z = 20 blended wider than a side of `side`, against
/// [`past_side`] under both settings; then drilled through that edge at some seams and both pieces picked
/// in either order: the same blend less the bore, and what is said of a pick said of both.
fn wider_than_a_side(whole: &Brep, side: f64, blends: &[(bool, f64)], foot: Option<[f64; 3]>) {
    for (lean, seam) in [(20.0, 1.0), (10.0, 0.0)] {
        let bore = leaning_bore(30.0, lean, 0.0, seam);
        let body = cut(whole, &bore);
        for (proofs, &(round, size)) in MODES
            .into_iter()
            .flat_map(|p| blends.iter().map(move |b| (p, b)))
        {
            let ask = if round {
                round_ask as Ask
            } else {
                chamfer_ask as Ask
            };
            for law in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                let case =
                    format!("{proofs:?} {law:?} round {round} {size}, lean {lean}, seam {seam}");
                let kept = law == EdgeOverflow::KeepEdges;
                let picks = [[14.7, 0.0, 20.0], [45.3, 0.0, 20.0]];
                let plain = blended_past(whole, &picks[..1], ask, size, proofs, law).unwrap();
                let took = vol(whole) - vol(&plain.done.body);
                let expected = 60.0 * past_side(round, size, side, kept);
                assert!(
                    (took - expected).abs() < 1e-5,
                    "{case}: took {took}, not {expected}"
                );
                let truth = vol(&cut(&plain.done.body, &bore));
                for picks in [picks, [picks[1], picks[0]]] {
                    let done = blended_past(&body, &picks, ask, size, proofs, law)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    sound(&case, &done.done.body);
                    let v = vol(&done.done.body);
                    assert!((v - truth).abs() < 1e-5, "{case}: {v}, not {truth}");
                    // a chamfer's distance stopped at the foot is said, of each piece
                    let mut expected = Vec::new();
                    if let Some(foot) = foot.filter(|_| kept && !round) {
                        let edge = edge_at(&body, foot);
                        let why = NotHonoured::DistanceStopsAtEdge { edge };
                        expected.extend(picks.map(|p| (Entity::Edge(edge_at(&body, p)), why)));
                    }
                    let said = said(&done);
                    assert_eq!(said.len(), expected.len(), "{case}: {said:?}");
                    assert!(
                        expected.iter().all(|x| said.contains(x)),
                        "{case}: {said:?}"
                    );
                }
            }
        }
    }
}

/// Both pieces picked, a round of 25 deeper than the block's 20: the plain block's own round, less
/// the bore. By default it ends on the front's lower edge.
#[test]
fn a_round_deeper_than_the_front_is_the_plain_blocks_less_the_bore() {
    let plain = block([0.0; 3], [60.0, 30.0, 20.0]);
    wider_than_a_side(&plain, 20.0, &[(true, 25.0)], None);
}

/// The block with a ridge standing on its top 5 mm behind the edge, both pieces picked, a blend
/// wider than those 5: the undrilled part's own blend, less the bore. By default it ends at the
/// ridge's foot. Before, 6 and 8 were refused as too large.
#[test]
fn a_blend_into_a_ridge_behind_the_edge_is_the_undrilled_parts_less_the_bore() {
    let whole = union(
        &block([0.0; 3], [60.0, 30.0, 20.0]),
        &block([0.0, 5.0, 19.0], [60.0, 25.0, 11.0]),
    );
    let blends = [(true, 6.0), (true, 12.0), (false, 8.0)];
    wider_than_a_side(&whole, 5.0, &blends, Some([30.0, 5.0, 20.0]));
}

/// The foot of a wall parted by a bore leaning 20 degrees, both pieces picked, the round wider than
/// the bore's half: one round of the whole foot less the bore, wherever the seam lies (row
/// PF8894). Before, refused (`blend_corner`, `geom_overflows_side_edge`) or, at seam -0.7, a body
/// the check faults.
#[test]
fn both_pieces_of_a_foot_are_rounded_across_the_bore() {
    let step = union(
        &block([0.0; 3], [60.0, 30.0, 20.0]),
        &block([0.0, 15.0, 0.0], [60.0, 15.0, 40.0]),
    );
    let (s, c) = (
        fmath::sin(20.0_f64.to_radians()),
        fmath::cos(20.0_f64.to_radians()),
    );
    for (seam, size) in [(0.0, 1.0), (0.0, 1.5), (1.0, 1.5), (-0.7, 1.5)] {
        let (sin, cos) = (fmath::sin(seam), fmath::cos(seam));
        let f = frame(
            [30.0, 15.0 - 60.0 * c, 20.0 - 60.0 * s],
            [0.0, c, s],
            [cos, -sin * s, sin * c],
        );
        let bore = with_cx(|cx| {
            scx_make::cylinder(&f, mm(BORE), mm(160.0), cx)
                .unwrap()
                .body
        });
        let body = cut(&step, &bore);
        for proofs in MODES {
            let case = format!("{proofs:?} seam {seam} size {size}");
            let whole = blended(&step, &[[14.7, 15.0, 20.0]], round_ask, size, proofs).unwrap();
            let truth = vol(&cut(&whole.done.body, &bore));
            let picks = [[14.7, 15.0, 20.0], [45.3, 15.0, 20.0]];
            let done = blended(&body, &picks, round_ask, size, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-5, "{case}: {v}, not {truth}");
        }
    }
}

/// A square foot along x, drilled down through its edge at x = 0, or there and at x = -8, all pieces
/// picked for a round of 2, something standing in the bore at 0 (t2's review 1289P). It is seen
/// wherever it comes in and whichever bore is met first, and the blend at each end answers, not
/// the round of the whole foot run through it.
///
/// - A thin sliver clear of the part, whose long edges come 0.1 from the axis though neither their
///   ends, middles nor nearest points to the foot do, with and without a vertex at x = 0: refused.
/// - A slab right across the bore, no edge of it inside, and a cube on the foot's line: the
///   rounded and drilled foot with it.
#[test]
fn what_stands_in_a_bore_is_seen_in_each_that_would_be_filled() {
    let foot = union(
        &block([-20.0, -10.0, -10.0], [40.0, 10.0, 20.0]),
        &block([-20.0, -10.0, -10.0], [40.0, 20.0, 10.0]),
    );
    let bored = |b: &Brep, at: &[f64]| {
        at.iter().fold(b.clone(), |b, &x| {
            let f = frame([x, 0.0, -30.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let tool = with_cx(|cx| scx_make::cylinder(&f, mm(0.3), mm(60.0), cx).unwrap().body);
            cut(&b, &tool)
        })
    };
    // 0.10 <= y <= 0.11 and 0.80 <= x + z <= 0.81, x over `xs`
    let sliver = |xs: [f64; 2]| {
        let corners = [(xs[0], 0.80), (xs[1], 0.80), (xs[1], 0.81), (xs[0], 0.81)]
            .map(|(x, sum)| Point2::new(x, sum - x));
        let sides = (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let f = frame([0.0, 0.11, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        with_cx(|cx| {
            let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(0.01)), cx)
                .unwrap()
                .body
        })
    };
    let slivers = [
        sliver([-2.0, 0.75]),
        union(&sliver([-2.0, 0.0]), &sliver([0.0, 0.75])),
    ];
    let stands = [
        block([-1.0, -1.0, 0.8], [2.0, 2.0, 0.1]),
        block([-0.05; 3], [0.1; 3]),
    ];
    let bores: [(&[f64], &[f64]); 2] = [
        (&[0.0], &[-10.0, 10.0]),
        (&[-8.0, 0.0], &[-14.0, -4.0, 10.0]),
    ];
    for (proofs, (at, picks)) in MODES.into_iter().flat_map(|p| bores.map(|b| (p, b))) {
        let whole = blended(&foot, &[[-10.0, 0.0, 0.0]], round_ask, 2.0, proofs).unwrap();
        let (part, rounded) = (bored(&foot, at), bored(&whole.done.body, at));
        let mut orders = [picks.to_vec(), picks.to_vec()];
        orders[1].reverse();
        for order in orders {
            let picks: Vec<[f64; 3]> = order.iter().map(|&x| [x, 0.0, 0.0]).collect();
            let case = format!("{proofs:?} {order:?}");
            for chip in &slivers {
                match blended(&union(&part, chip), &picks, round_ask, 2.0, proofs) {
                    Err(InsertError::PastPartedEdge { .. }) => {
                        panic!("{case}: the foot was filled across the sliver")
                    }
                    // refused at the ends, as with no route over the bore
                    Err(InsertError::Corner { .. }) => {}
                    Err(e) => panic!("{case}: {e:?}"),
                    Ok(done) => panic!("{case}: built {}", vol(&done.done.body)),
                }
            }
            for thing in &stands {
                let truth = vol(&union(&rounded, thing));
                let done = blended(&union(&part, thing), &picks, round_ask, 2.0, proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &done.done.body);
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 1e-6, "{case}: {v}, not {truth}");
            }
        }
    }
}

/// A square foot along x, a bore of 0.3 through the middle of its edge along (30, 1, 1), nearly
/// parallel to it, both pieces picked for a round of 2 (t2's review 1291M). The bore meets the
/// round 17.6 along itself from the edge: a cube standing there, clear of the part, is seen and
/// refused as the blend at each end refuses it. Without it, the round of the whole foot less the bore.
#[test]
fn a_chip_far_along_a_bore_that_runs_near_the_edge_is_seen() {
    let foot = union(
        &block([-40.0, -10.0, -10.0], [80.0, 10.0, 20.0]),
        &block([-40.0, -10.0, -10.0], [80.0, 20.0, 10.0]),
    );
    let f = frame([-60.0, -2.0, -2.0], [30.0, 1.0, 1.0], [0.0, 1.0, -1.0]);
    let bore = with_cx(|cx| scx_make::cylinder(&f, mm(0.3), mm(160.0), cx).unwrap().body);
    let part = cut(&foot, &bore);
    let q = 2.0 - 2.0_f64.sqrt();
    let chipped = union(&part, &block([30.0 * q - 0.05, 0.54, 0.54], [0.1; 3]));
    // the axis is y = z = x / 30: on z = 0 the wall is x^2 + y^2 - (30 x + y)^2 / 902 = 0.3^2, whose
    // greatest y is 0.3 sqrt(2)
    let (reach, zone) = (0.3 * 2.0_f64.sqrt(), chipped.resolution().zone().mm());
    for proofs in MODES {
        let whole = blended(&foot, &[[-22.0, 0.0, 0.0]], round_ask, 2.0, proofs).unwrap();
        let truth = vol(&cut(&whole.done.body, &bore));
        for xs in [[-22.0, 22.0], [22.0, -22.0]] {
            let (case, picks) = (format!("{proofs:?} {xs:?}"), xs.map(|x| [x, 0.0, 0.0]));
            match blended(&chipped, &picks, round_ask, 2.0, proofs) {
                Err(InsertError::PastPartedEdge { .. }) => panic!("{case}: filled across the chip"),
                // each rail passes over the bore's mouth on its flat, only rounds below its reach end on it
                Err(InsertError::Geom {
                    cause: GeomError::OverflowsSideEdge { fits, .. },
                    ..
                }) => assert!(
                    fits < reach && reach - fits < 2.0 * zone,
                    "{case}: {fits}, not {reach}"
                ),
                Err(e) => panic!("{case}: {e:?}"),
                Ok(done) => panic!("{case}: built {}", vol(&done.done.body)),
            }
            let done = blended(&part, &picks, round_ask, 2.0, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-6, "{case}: {v}, not {truth}");
        }
    }
}

/// Two bores 2 mm apart through the edge, only the two outer pieces picked: the short middle
/// piece stays sharp (row PF8893; main blended it too, with no warning). Each outer piece's blend
/// ends on its bore's wall and in the flat through that bore's axis, 29 along (row PF7443).
#[test]
fn the_middle_piece_between_two_bores_stays_sharp() {
    let plain = block([0.0; 3], [60.0, 30.0, 20.0]);
    let one = cut(&plain, &leaning_bore(29.0, 20.0, 0.0, 1.0));
    let body = cut(&one, &leaning_bore(31.0, 20.0, 0.0, 1.0));
    let picks = [[14.7, 0.0, 20.0], [45.3, 0.0, 20.0]];
    for (proofs, size) in MODES.into_iter().flat_map(|p| [(p, 2.0), (p, 3.0)]) {
        for (round, ask) in [(true, round_ask as Ask), (false, chamfer_ask as Ask)] {
            let case = format!("{proofs:?} round {round} {size}");
            let done = blended(&body, &picks, ask, size, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let took = vol(&body) - vol(&done.done.body);
            let expected = 2.0 * (beside(round, size) - section(round, size));
            assert!(
                (took - expected).abs() < 6e-6,
                "{case}: took {took}, not {expected}"
            );
        }
    }
}

/// A bore right through from each long edge of the top, clear of each other, both pieces picked at the front and one at the
/// back: the front's blend runs over its bore, the back's ends at its bore, in either
/// order of the picks. Expected: the front's two rounded alone, less what the back piece's takes.
#[test]
fn only_the_picked_piece_is_blended_beside_an_edge_picked_whole() {
    let back = |b: &Brep| {
        let (s, c) = (
            fmath::sin(20.0_f64.to_radians()),
            fmath::cos(20.0_f64.to_radians()),
        );
        let f = frame(
            [20.0, 30.0 + 20.0 * c, 20.0 + 20.0 * s],
            [0.0, -c, -s],
            [1.0, 0.0, 0.0],
        );
        cut(
            b,
            &with_cx(|cx| scx_make::cylinder(&f, mm(BORE), mm(80.0), cx).unwrap().body),
        )
    };
    let body = back(&cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &bore(0.0)));
    let front = [[14.7, 0.0, 20.0], [45.3, 0.0, 20.0]];
    let one = [9.7, 30.0, 20.0];
    for proofs in MODES {
        let alone = blended(&body, &front, round_ask, 1.8, proofs).unwrap();
        let expected = vol(&alone.done.body) - (beside(true, 1.8) - 10.0 * section(true, 1.8));
        for picks in [[front[0], front[1], one], [one, front[1], front[0]]] {
            let done = blended(&body, &picks, round_ask, 1.8, proofs)
                .unwrap_or_else(|e| panic!("{proofs:?} {picks:?}: {e:?}"));
            sound(&format!("{proofs:?} {picks:?}"), &done.done.body);
            let v = vol(&done.done.body);
            assert!(
                (v - expected).abs() < 3e-6,
                "{proofs:?}: {v}, not {expected}"
            );
        }
    }
}

/// The same bore through the edge of a half rod, between its flat top and its round side: the round
/// ends the same way beside a curved face, and the other piece stays.
#[test]
fn a_round_beside_a_bore_in_a_half_rod_leaves_the_unpicked_piece() {
    // the bar's seam at its bottom, away from the edge
    let f = frame([0.0, 30.0, 20.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let round_bar = with_cx(|cx| scx_make::cylinder(&f, mm(30.0), mm(60.0), cx).unwrap().body);
    let rod = common(&round_bar, &block([-1.0, -1.0, -20.0], [62.0, 62.0, 40.0]));
    let body = cut(&rod, &bore(0.0));
    let other = edge_at(&body, [45.3, 0.0, 20.0]);
    for proofs in MODES {
        let done = blended(&body, &[[14.7, 0.0, 20.0]], round_ask, 1.8, proofs)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        sound(&format!("{proofs:?}"), &done.done.body);
        assert_eq!(done.done.changes.edges.kept(other).len(), 1, "{proofs:?}");
        let took = vol(&body) - vol(&done.done.body);
        assert!((took - 22.678787).abs() < 3e-6, "{proofs:?}: took {took}");
    }
}

/// A step's concave edge parted by a pocket narrower than the round, its end walls slanted, so
/// the pieces end on different walls (t2's review 1275L). One piece picked: the round ends on its
/// wall's plane carried on past the pocket's corner, `25 - u` long at `u` from the edge, never
/// run over the other piece. Both
/// picked: the round of the step before the pocket was cut, less the pocket.
#[test]
fn a_concave_round_ends_at_the_pocket_beside_an_unpicked_piece() {
    let step = union(
        &block([0.0; 3], [60.0, 20.0, 10.0]),
        &block([0.0, 10.0, 0.0], [60.0, 10.0, 20.0]),
    );
    let corners = [[24.0, 9.0], [36.0, 9.0], [34.0, 11.0], [26.0, 11.0]]
        .map(|[x, y]: [f64; 2]| Point2::new(x, y));
    let pocket = with_cx(|cx| {
        let sides = (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(6.0), mm(26.0)), cx)
            .unwrap()
            .body
    });
    let body = cut(&step, &pocket);
    let picks = [[12.0, 10.0, 10.0], [48.0, 10.0, 10.0]];
    for proofs in MODES {
        for pick in picks {
            let done = blended(&body, &[pick], round_ask, 2.0, proofs)
                .unwrap_or_else(|e| panic!("{proofs:?} {pick:?}: {e:?}"));
            sound(&format!("{proofs:?} {pick:?}"), &done.done.body);
            // the section's middle, from the edge
            let quarter = core::f64::consts::FRAC_PI_4;
            let middle = 2.0 * (5.0 / 6.0 - quarter) / (1.0 - quarter);
            let truth = section(true, 2.0) * (25.0 - middle);
            let gave = vol(&done.done.body) - vol(&body);
            assert!(
                (gave - truth).abs() < 1e-6,
                "{proofs:?} {pick:?}: gave {gave}, not {truth}"
            );
        }
        let whole = blended(&step, &[picks[0]], round_ask, 2.0, proofs).unwrap();
        let truth = vol(&cut(&whole.done.body, &pocket));
        let done = blended(&body, &picks, round_ask, 2.0, proofs).unwrap();
        sound(&format!("{proofs:?}"), &done.done.body);
        let v = vol(&done.done.body);
        assert!((v - truth).abs() < 1e-6, "{proofs:?}: {v}, not {truth}");
    }
}

/// A step 0.2 high, its edge at x = 10, a post 0.4 square standing on it with its near face at
/// x = 9.5. The post stands whole beside a round wider than the step is high, whose contact line
/// `c` in from the edge lies on the post's face at 0.5. Rolled past the step's foot, the round is
/// cut by the floor there and `c` is its radius: it takes `h r` less the arc's area over the
/// floor (at 0.501 it passes under the post by 0.001, less than 1e-9 mm3). By default it ends at
/// the foot (row PF7858, Brett D134): its ball touches the foot and `c^2 = r^2 - (r - h)^2`,
/// 0.5 at 0.725. Neither says that a pick was not honoured.
#[test]
fn a_round_that_ends_on_a_post_s_face_is_the_round_beside_it() {
    let h = 0.2;
    let mut body = union(
        &block([0.0; 3], [20.0, 10.0, 20.0]),
        &block([0.0, 0.0, 20.0], [10.0, 10.0, h]),
    );
    body = union(&body, &block([9.1, 5.0, 20.0 + h], [0.4, 0.4, 3.0]));
    let whole = 4000.0 + 20.0 + 0.48;
    let (past, kept) = (EdgeOverflow::RollPast, EdgeOverflow::KeepEdges);
    let mut wrong = Vec::new();
    for proofs in MODES {
        for (law, r) in [
            (past, 0.3),
            (past, 0.49),
            (past, 0.5),
            (past, 0.501),
            (kept, 0.3),
            (kept, 0.5),
            (kept, 0.725),
        ] {
            let done = blended_past(&body, &[[10.0, 2.0, 20.0 + h]], round_ask, r, proofs, law)
                .unwrap_or_else(|e| panic!("{proofs:?} {law:?} {r}: {e:?}"));
            sound(&format!("{proofs:?} {law:?} {r}"), &done.done.body);
            // each round is of the size asked and does at the foot what its setting says
            let said = done.done.report.warnings.iter();
            let said: Vec<_> = said
                .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
                .collect();
            assert!(said.is_empty(), "{proofs:?} {law:?} {r}: {said:?}");
            // half the chord at the foot's height, and the disc's cap above that height
            let u = r - h;
            let c = (r * r - u * u).sqrt();
            let cap = r * r * fmath::acos(u / r) - u * c;
            // what the arc leaves over the floor: its quarter's, half the cap; `past`, the ball's
            // axis is `r` in from the edge, `kept`, `c`
            let reach = if law == past { r } else { c };
            let truth = whole - 10.0 * (h * reach - 0.5 * cap);
            let v = vol(&done.done.body);
            if (v - truth).abs() > 1e-6 {
                wrong.push(format!("{proofs:?} {law:?} {r}: {v}, not {truth}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
