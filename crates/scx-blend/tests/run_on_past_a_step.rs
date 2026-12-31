// Written for solidcorex. Apache-2.0.
//! Row `PF12622` (Brett, D166, D168, D193): a blend asked to run on ([`EndStyle::RunOn`]) whose edge ends on the
//! wall of a step to a wider part goes straight on through that part, and comes out on its side. Where the stock
//! behind the wall has no such side, a window's or a pocket's, there is no choice.
//!
//! The front is a block 30 x 12 x 16, `x` 0 to 30, `y` 0 to 12, and the edge `x = 0, z = 16`. The part behind it,
//! `y` 12 to 24, stands out by `s` past the side `x = 0` and by `t` over the top. Past the front the section goes
//! on outwards. A chamfer `a` down the side and `c` in on the top takes the triangle of legs `c + s + t c / a` and
//! `a / c` times that. A round takes its corner `(1 - pi / 4) r^2`, level bands `s r` and `t r`, and `s t`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendEnd, BlendOptions, Blended, Chamfer, EndAt, EndAtWhy, EndChoice, EndStyle,
    InsertError, NoChoice, RunOnWhy, Size, WallFoot, blend_ends, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_surface::blend::Section;
use scx_testkit::relations::{self as rel, Map};

use crate::sc::{
    arc, block, cut as cut_out, edge_at, extrude_in, frame, line, mm, p3, polygon, union, vol,
};

const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];
const FEET: [WallFoot; 2] = [WallFoot::Stop, WallFoot::CutUnder];
const PICK: [f64; 3] = [0.0, 6.0, 16.0];

/// A blend asked: a round's radius, or a chamfer's distances down the side and in on the top.
#[derive(Debug, Clone, Copy)]
enum Cut {
    Round(f64),
    Chamfer(f64, f64),
}

impl Cut {
    /// What it takes per length where the part stands out by `s` past the side and by `t` over the top.
    fn section(self, s: f64, t: f64) -> f64 {
        match self {
            Self::Round(r) => (1.0 - PI / 4.0) * r * r + (s + t) * r + s * t,
            Self::Chamfer(a, c) => {
                let leg = c + s + t * c / a;
                leg * leg * a / c / 2.0
            }
        }
    }

    fn ask(
        self,
        b: &Brep,
        edge: EdgeId,
        side: impl Fn(&Brep, EdgeId) -> scx_brep::FaceId,
    ) -> BlendAsk {
        let (size, section) = match self {
            Self::Round(r) => (Size::Radius(mm(r)), Section::Circle),
            Self::Chamfer(a, c) if a.to_bits() == c.to_bits() => {
                (Size::Chamfer(Chamfer::Equal(mm(a))), Section::Chord)
            }
            Self::Chamfer(a, c) => {
                let size = Chamfer::Distances {
                    first: mm(a),
                    second: mm(c),
                    along: side(b, edge),
                };
                (Size::Chamfer(size), Section::Chord)
            }
        };
        BlendAsk {
            edges: vec![edge],
            size,
            section,
        }
    }
}

const FRONT: [f64; 3] = [30.0, 12.0, 16.0];

/// The front and the part behind it, out by `s` past the side and by `t` over the top.
fn step(s: f64, t: f64) -> Brep {
    let behind = block([-s, 12.0, 0.0], [30.0 + s, 12.0, 16.0 + t]);
    union(&block([0.0; 3], FRONT), &behind)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The part `b` moved by `map`, its pick, and the pick's ask. The side is the face of the pick with a corner
/// at the part's foot.
fn placed(b: &Brep, map: &Map, cut: Cut) -> (Brep, BlendAsk) {
    let b = rel::moved(b, map).unwrap();
    let at = |p: [f64; 3]| map.point(p3(p));
    let q = at(PICK);
    let edge = edge_at(&b, [q.x, q.y, q.z]);
    let foot = at([0.0; 3]);
    let side = |b: &Brep, e: EdgeId| {
        let faces = b.edge(e).unwrap().fins().map(|f| f.face);
        let low = |f: &scx_brep::FaceId| {
            let mut uses = b.face(*f).unwrap().uses();
            uses.any(|u| (u.start().point() - foot).length() < 1e-6)
        };
        faces.into_iter().find(low).unwrap()
    };
    let ask = cut.ask(&b, edge, side);
    (b, ask)
}

/// The ends of the pick, the free one at `y = 0` first.
fn ends(b: &Brep, map: &Map, ask: &BlendAsk, opts: &BlendOptions) -> [BlendEnd; 2] {
    let mut found = with(Proofs::Sample, |cx| {
        blend_ends(b, core::slice::from_ref(ask), opts, cx)
    })
    .unwrap();
    let free = map.point(p3([0.0, 0.0, 16.0]));
    let far = |x: &BlendEnd| (x.point - free).length();
    found.sort_by(|a, b| far(a).total_cmp(&far(b)));
    <[BlendEnd; 2]>::try_from(found).unwrap()
}

/// `style` for the whole blend, or at `end` alone, the other end stopping.
fn styled(style: EndStyle, end: Option<&BlendEnd>, wall_foot: WallFoot) -> BlendOptions {
    BlendOptions {
        ends: if end.is_some() {
            EndStyle::Square
        } else {
            style
        },
        end_at: end
            .map(|x| EndAt {
                edge: x.edge,
                vertex: x.vertex,
                style,
            })
            .into_iter()
            .collect(),
        wall_foot,
        ..BlendOptions::default()
    }
}

fn blended(
    b: &Brep,
    ask: &BlendAsk,
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    with(proofs, |cx| {
        blend_with(b, core::slice::from_ref(ask), opts, cx)
    })
}

/// What the blend took, the body checked in full.
fn took(b: &Brep, made: &Blended, proofs: Proofs) -> f64 {
    let full = with(proofs, |cx| {
        scx_check::check(&made.done.body, cx, scx_check::Scope::Full)
    });
    assert!(full.unwrap().is_clean());
    vol(b) - vol(&made.done.body)
}

/// Out past the side and over the top, by less and by more than the blend's size: the choice is offered,
/// and the end asked alone and the whole blend take the same. The chamfer of 3 at a side 4 out takes 54 beside
/// the front and 294 beyond it. Stop takes the front's part alone.
#[test]
fn a_run_on_at_a_step_goes_straight_on_through_the_wider_part() {
    let cuts = [
        Cut::Chamfer(3.0, 3.0),
        Cut::Chamfer(2.0, 5.0),
        Cut::Round(3.0),
    ];
    assert!((12.0 * cuts[0].section(4.0, 0.0) - 294.0).abs() < 1e-12);
    let mut wrong = Vec::new();
    for (s, t) in [(4.0, 0.0), (1.0, 0.0), (0.0, 2.0)] {
        let b = step(s, t);
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for cut in cuts {
            let stop = 12.0 * cut.section(0.0, 0.0);
            let on = stop + 12.0 * cut.section(s, t);
            for (form, b, map) in [
                ("planes", &b, Map::IDENTITY),
                ("turned", &b, rel::turned()),
                ("mirrored", &b, rel::mirrored()),
                ("nets", &net, Map::IDENTITY),
            ] {
                let (b, ask) = placed(b, &map, cut);
                for foot in FEET {
                    let asked = styled(EndStyle::RunOn, None, foot);
                    let [free, end] = ends(&b, &map, &ask, &asked);
                    let case = format!("out {s}, {t}, {cut:?}, {form}, {foot:?}");
                    if free.choice != EndChoice::None(NoChoice::EndsOnFace)
                        || end.choice != EndChoice::Offered
                    {
                        wrong.push(format!("{case}: {:?}, {:?}", free.choice, end.choice));
                    }
                    for (how, opts, want) in [
                        ("whole", asked, on),
                        ("one end", styled(EndStyle::RunOn, Some(&end), foot), on),
                        ("stop", styled(EndStyle::Square, None, foot), stop),
                    ] {
                        for proofs in MODES {
                            match blended(&b, &ask, &opts, proofs) {
                                Ok(made) => {
                                    let got = took(&b, &made, proofs);
                                    if (got - want).abs() > 1e-6 {
                                        wrong.push(format!(
                                            "{case}, {how}, {proofs:?}: {got} for {want}"
                                        ));
                                    }
                                }
                                Err(e) => wrong.push(format!("{case}, {how}, {proofs:?}: {e:?}")),
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The front with `behind` joined, each a corner and a size.
fn front_and(behind: &[[[f64; 3]; 2]]) -> Brep {
    let mut b = block([0.0; 3], FRONT);
    for &[corner, size] in behind {
        b = union(&b, &block(corner, size));
    }
    b
}

/// Where the run-on is shut in there is no choice, at that size: the end asked alone is refused before anything is
/// built, and the whole blend asked is the one that stops, and says that it changed nothing. The same part keeps
/// the choice at a size whose run-on comes out on its side: a chamfer of 3 goes down 15 where the part stands out
/// by 12, and past its foot, 16 down, where it stands out by 14; a round's band stays level.
#[test]
fn a_run_on_that_is_shut_in_behind_the_wall_is_not_offered() {
    let chamfer = Cut::Chamfer(3.0, 3.0);
    let round = Cut::Round(3.0);
    // a side pocket: the wall at its end goes on to one that comes back beside the front
    let pocket = front_and(&[
        [[-20.0, 12.0, 0.0], [50.0, 12.0, 16.0]],
        [[-20.0, 0.0, 0.0], [10.0, 12.0, 16.0]],
    ]);
    // a window through a wall 30 thick, over the pick as its sill: 12 wide and 14 high, its upper corners rounded
    let [low, high] = [[0.0, 16.0], [12.0, 30.0]];
    let opening = vec![
        line([low[0], low[1]], [high[0], low[1]]),
        line([high[0], low[1]], [high[0], 27.0]),
        arc([9.0, 27.0], 3.0, 0.0, 0.5 * PI),
        line([9.0, high[1]], [3.0, high[1]]),
        arc([3.0, 27.0], 3.0, 0.5 * PI, 0.5 * PI),
        line([low[0], 27.0], [low[0], low[1]]),
    ];
    let through = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let window = cut_out(
        &block([0.0, -20.0, 0.0], [30.0, 52.0, 50.0]),
        &extrude_in(&through, opening, Vec::new(), -1.0, 31.0),
    );
    // a wall aslant to the edge: 2 farther back at the foot than at the top
    let ring = [[12.0, 16.0], [14.0, 0.0], [24.0, 0.0], [24.0, 16.0]];
    let on = frame([-4.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let aslant = extrude_in(&on, polygon(&ring), Vec::new(), 0.0, 4.0);
    let aslant = union(&block([0.0; 3], [30.0, 24.0, 16.0]), &aslant);
    let mut wrong = Vec::new();
    for (name, b, cut, offered) in [
        ("out 12", &step(12.0, 0.0), chamfer, true),
        ("out 14", &step(14.0, 0.0), chamfer, false),
        ("out 14", &step(14.0, 0.0), round, true),
        ("pocket", &pocket, chamfer, false),
        ("pocket", &pocket, round, false),
        ("window", &window, chamfer, false),
        ("window", &window, round, false),
        ("aslant", &aslant, chamfer, false),
        ("aslant", &aslant, round, false),
    ] {
        let net = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        for (form, b, map) in [
            ("planes", b, Map::IDENTITY),
            ("turned", b, rel::turned()),
            ("nets", &net, Map::IDENTITY),
        ] {
            let (b, ask) = placed(b, &map, cut);
            for foot in FEET {
                let case = format!("{name}, {cut:?}, {form}, {foot:?}");
                let whole = styled(EndStyle::RunOn, None, foot);
                let [_, end] = ends(&b, &map, &ask, &whole);
                let want = if offered {
                    EndChoice::Offered
                } else {
                    EndChoice::None(NoChoice::EndsOnWall)
                };
                if end.choice != want {
                    wrong.push(format!("{case}: {:?}", end.choice));
                    continue;
                }
                let one = styled(EndStyle::RunOn, Some(&end), foot);
                let one = blended(&b, &ask, &one, Proofs::Sample);
                if offered {
                    if let Err(e) = one {
                        wrong.push(format!("{case}, one end: {e:?}"));
                    }
                    continue;
                }
                let no = EndAtWhy::NoChoice(NoChoice::EndsOnWall);
                if !matches!(&one, Err(InsertError::EndStyle { why, .. }) if *why == no) {
                    wrong.push(format!("{case}, one end: {:?}", one.map(|_| ())));
                }
                let stop = styled(EndStyle::Square, None, foot);
                let [made, stop] = [&whole, &stop].map(|o| blended(&b, &ask, o, Proofs::Sample));
                let (Ok(made), Ok(stop)) = (made, stop) else {
                    wrong.push(format!("{case}: not built"));
                    continue;
                };
                let [got, want] = [&made, &stop].map(|m| took(&b, m, Proofs::Sample));
                let said = made.done.report.warnings.iter();
                let said = said.filter(|w| matches!(w.kind, WarningKind::RunOnChangedNothing));
                if (got - want).abs() > 1e-9 || said.count() != 1 {
                    wrong.push(format!("{case}: {got} for {want}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A second step farther back is no side the run-on may come out on. That is not told before it is built, so the
/// choice is offered, and the run-on asked is refused by name, never a blend that stops instead.
#[test]
fn a_run_on_past_two_steps_is_refused_by_name() {
    let b = front_and(&[
        [[-4.0, 12.0, 0.0], [34.0, 6.0, 16.0]],
        [[-9.0, 18.0, 0.0], [39.0, 6.0, 16.0]],
    ]);
    for cut in [Cut::Chamfer(3.0, 3.0), Cut::Round(3.0)] {
        let (b, ask) = placed(&b, &Map::IDENTITY, cut);
        for foot in FEET {
            let whole = styled(EndStyle::RunOn, None, foot);
            let [_, end] = ends(&b, &Map::IDENTITY, &ask, &whole);
            assert_eq!(end.choice, EndChoice::Offered);
            for opts in [styled(EndStyle::RunOn, Some(&end), foot), whole] {
                let refused = blended(&b, &ask, &opts, Proofs::Sample);
                assert!(
                    matches!(
                        refused,
                        Err(InsertError::RunOn { why: RunOnWhy::MeetsWall, vertex, .. }) if vertex == end.vertex
                    ),
                    "{cut:?}: {:?}",
                    refused.map(|_| ())
                );
            }
        }
    }
}
