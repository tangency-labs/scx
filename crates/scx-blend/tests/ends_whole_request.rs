// Written for solidcorex. Apache-2.0.
//! Row `PF9234`: a request is checked whole, once, whatever styles its ends have. A run-on is held to
//! what the options protect on all it takes, the part past the edge's end with it; a pick asked twice, a
//! corner style off the part or a size no round has is refused in the same words by every style; and the
//! rule before is kept where every end asks for it, whatever style is asked for the ends without one.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerAt, CornerChoice, EndAt, EndStyle, InsertError,
    PlanError, SetBack, Size, Voids, blend_ends, blend_step, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, VertexId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::blend::Section;

use crate::blend_ends::{FAR, asked, plate, with_settings};
use crate::sc::{cut, edge_at, extrude_xy, line, mm, sound, vol};

const STYLES: [EndStyle; 3] = [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn];

fn styled(ends: EndStyle) -> BlendOptions {
    BlendOptions {
        ends,
        ..BlendOptions::default()
    }
}

fn build(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    with_settings(Proofs::Prove, |cx| blend_with(b, asks, opts, cx))
}

/// The plate whose side turns in by 5 degrees at y 10, and the same with the box `lo` to `hi` hollow
/// inside it.
fn hollowed(lo: [f64; 3], hi: [f64; 3]) -> [Brep; 2] {
    let solid = plate(false, 5.0, FAR);
    let outer = vec![
        line([lo[0], lo[1]], [hi[0], lo[1]]),
        line([hi[0], lo[1]], [hi[0], hi[1]]),
        line([hi[0], hi[1]], [lo[0], hi[1]]),
        line([lo[0], hi[1]], [lo[0], lo[1]]),
    ];
    let hollow = cut(&solid, &extrude_xy(outer, Vec::new(), lo[2], hi[2]));
    [solid, hollow]
}

/// The chamfer of 2 along the plate's edge takes what lies under `x + (20 - z) < 2`. Of the hollow's
/// section, x 0.5 to 1.4 and z 18.7 to 19.5, that leaves the triangle of legs 0.7 at the corner (1.4, 18.7):
/// so much air stays, over 1 along the edge.
const HOLLOW_LEFT: f64 = 0.245;

/// A closed hollow a chamfer opens is refused where it is to be kept, in every style, and beside the edge
/// picked as beside the run-on past its end. Where it may be opened the run-on takes what it takes of the
/// solid plate, and the hollow's air outside it stays air.
#[test]
fn a_run_on_opens_no_hollow_that_is_to_be_kept() {
    for (name, y, square_reaches) in [
        ("beside the edge", 2.0, true),
        ("past its end", 12.0, false),
    ] {
        let [solid, b] = hollowed([0.5, y, 18.7], [1.4, y + 1.0, 19.5]);
        assert!((vol(&solid) - vol(&b) - 0.72).abs() < 1e-9, "{name}");
        let ask = [asked(&b, false, 2.0)];
        for ends in STYLES {
            if ends == EndStyle::AsBefore && !square_reaches {
                continue;
            }
            let keep = BlendOptions {
                voids: Voids::Keep,
                ..styled(ends)
            };
            let made = build(&b, &ask, &keep);
            if ends == EndStyle::Square && !square_reaches {
                let whole = build(&solid, &[asked(&solid, false, 2.0)], &styled(ends)).unwrap();
                let made = made.unwrap_or_else(|e| panic!("{name}, {ends:?}: {e:?}"));
                sound("a request checked whole", &made.done.body);
                let kept = vol(&whole.done.body) - vol(&made.done.body);
                assert!((kept - 0.72).abs() < 1e-8, "{name}: {kept}");
                continue;
            }
            match made {
                Err(InsertError::BreaksThrough(at)) => {
                    let p = at.at();
                    assert!(
                        p.y > y - 1e-6 && p.y < y + 1.0 + 1e-6,
                        "{name}, {ends:?}: {at:?}"
                    );
                }
                Err(e) => panic!("{name}, {ends:?}: {e:?}"),
                Ok(made) => panic!("{name}, {ends:?}: built {}", vol(&made.done.body)),
            }
        }
        let whole = build(
            &solid,
            &[asked(&solid, false, 2.0)],
            &styled(EndStyle::RunOn),
        )
        .unwrap();
        let open = BlendOptions {
            voids: Voids::Open,
            ..styled(EndStyle::RunOn)
        };
        let made = build(&b, &ask, &open).unwrap_or_else(|e| panic!("{name}, opened: {e:?}"));
        sound("a request checked whole", &made.done.body);
        let left = vol(&whole.done.body) - vol(&made.done.body);
        assert!((left - HOLLOW_LEFT).abs() < 1e-8, "{name}: {left}");
    }
}

/// A closed hollow the section passes by is no reason to refuse, however near its box is.
#[test]
fn a_run_on_past_a_hollow_it_does_not_reach_is_built() {
    let [solid, b] = hollowed([1.5, 12.0, 18.5], [1.9, 13.0, 18.9]);
    let whole = build(
        &solid,
        &[asked(&solid, false, 2.0)],
        &styled(EndStyle::RunOn),
    )
    .unwrap();
    for voids in [Voids::Keep, Voids::Open] {
        let opts = BlendOptions {
            voids,
            ..styled(EndStyle::RunOn)
        };
        let made = build(&b, &[asked(&b, false, 2.0)], &opts).unwrap();
        sound("a request checked whole", &made.done.body);
        let hollow = vol(&whole.done.body) - vol(&made.done.body);
        assert!((hollow - 0.4 * 0.4).abs() < 1e-8, "{voids:?}: {hollow}");
    }
}

/// One edge at two sizes is refused in either order and by every style; the same pick given twice is that
/// pick.
#[test]
fn an_edge_picked_twice_is_one_answer_in_every_style() {
    let b = plate(false, 5.0, FAR);
    let at = |r: f64| asked(&b, true, r);
    let edge = at(2.0).edges[0];
    for ends in STYLES {
        let opts = styled(ends);
        for sizes in [[2.0, 3.0], [3.0, 2.0]] {
            match build(&b, &sizes.map(at), &opts) {
                Err(InsertError::Plan(PlanError::Twice { edge: e })) => assert_eq!(e, edge),
                Err(e) => panic!("{ends:?} {sizes:?}: {e:?}"),
                Ok(made) => panic!("{ends:?} {sizes:?}: built {}", vol(&made.done.body)),
            }
        }
        let one = build(&b, &[at(2.0)], &opts).unwrap();
        let two = build(&b, &[at(2.0), at(2.0)], &opts)
            .unwrap_or_else(|e| panic!("{ends:?} twice alike: {e:?}"));
        sound("a request checked whole", &two.done.body);
        assert_eq!(
            vol(&one.done.body).to_bits(),
            vol(&two.done.body).to_bits(),
            "{ends:?}"
        );
    }
}

/// What a request asks that the part has no place for is refused in the same words by every style, and a
/// setback nothing reads is said by every style that builds.
#[test]
fn a_request_the_part_has_no_place_for_is_one_answer_in_every_style() {
    let b = plate(false, 5.0, FAR);
    let ask = [asked(&b, true, 2.0)];
    let edge = ask[0].edges[0];
    let nowhere = VertexId::from_raw(9999);
    let other = edge_at(&b, [10.0, 0.0, 10.0]);
    let setback = |edge, vertex| SetBack {
        edge,
        vertex,
        distance: mm(1.0),
    };
    let refused: Vec<(&str, BlendOptions)> = vec![
        (
            "a corner style off the part",
            BlendOptions {
                corner_at: vec![CornerAt {
                    vertex: nowhere,
                    corner: CornerChoice::Auto,
                }],
                ..BlendOptions::default()
            },
        ),
        (
            "a setback at no vertex",
            BlendOptions {
                setbacks: vec![setback(edge, Some(nowhere))],
                ..BlendOptions::default()
            },
        ),
        (
            "a setback on no edge",
            BlendOptions {
                setbacks: vec![setback(scx_brep::EdgeId::from_raw(9999), None)],
                ..BlendOptions::default()
            },
        ),
    ];
    for (what, opts) in refused {
        let said = STYLES.map(|ends| {
            let opts = BlendOptions {
                ends,
                ..opts.clone()
            };
            match build(&b, &ask, &opts) {
                Err(e) => format!("{e:?}"),
                Ok(made) => format!("built {}", vol(&made.done.body)),
            }
        });
        assert!(!said[0].starts_with("built"), "{what}: {said:?}");
        assert!(said.iter().all(|s| *s == said[0]), "{what}: {said:?}");
    }
    // the size too: none, and one within the part's resolution
    for size in [0.0, -1.0, f64::NAN, 1e-7] {
        let ask = [BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(size)),
            section: Section::Circle,
        }];
        let said = STYLES.map(|ends| {
            format!(
                "{:?}",
                build(&b, &ask, &styled(ends)).map(|m| vol(&m.done.body))
            )
        });
        assert!(said[0].starts_with("Err"), "{size}: {said:?}");
        assert!(said.iter().all(|s| *s == said[0]), "{size}: {said:?}");
    }
    // a setback along the pick, whose round only ends there, and one on an edge not picked
    for on in [edge, other] {
        let said = STYLES.map(|ends| {
            let opts = BlendOptions {
                setbacks: vec![setback(on, None)],
                ..styled(ends)
            };
            let made = build(&b, &ask, &opts).unwrap_or_else(|e| panic!("{ends:?}: {e:?}"));
            let of: Vec<String> = made
                .done
                .report
                .warnings
                .iter()
                .map(|w| format!("{w:?}"))
                .filter(|w| w.contains("Setback"))
                .collect();
            of
        });
        assert!(!said[0].is_empty(), "{said:?}");
        assert!(said.iter().all(|s| *s == said[0]), "{said:?}");
    }
}

/// Every end asked for the rule before by name is that rule's blend, whatever style is asked for ends
/// without a name: a hollow arc run on over the walls past both its ends, which no other style gives.
#[test]
fn every_end_asked_as_before_is_the_blend_before_under_any_style() {
    use crate::kinked_wall_past_arc::{RC, arc_top, plate};
    let b = plate(&Frame::WORLD, RC, 0.0);
    let asks = [BlendAsk {
        edges: vec![arc_top(&b, &Frame::WORLD, RC)],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let ends = with_settings(Proofs::Prove, |cx| {
        blend_ends(&b, &asks, &BlendOptions::default(), cx)
    })
    .unwrap();
    let end_at: Vec<EndAt> = ends
        .iter()
        .map(|x| EndAt {
            edge: x.edge,
            vertex: x.vertex,
            style: EndStyle::AsBefore,
        })
        .collect();
    let before = build(&b, &asks, &BlendOptions::default()).unwrap();
    for style in STYLES {
        let opts = BlendOptions {
            end_at: end_at.clone(),
            ..styled(style)
        };
        let made = build(&b, &asks, &opts).unwrap_or_else(|e| panic!("{style:?}: {e:?}"));
        assert_eq!(
            vol(&before.done.body).to_bits(),
            vol(&made.done.body).to_bits(),
            "{style:?}"
        );
        assert_eq!(
            before.done.report.warnings, made.done.report.warnings,
            "{style:?}"
        );
        assert!(
            made.ends.iter().all(|x| x.style == EndStyle::AsBefore),
            "{style:?}"
        );
    }
}

/// A blend that runs on is one operation with one budget. Alone, what its report states is enough for it and
/// half of that is not. Beside an edge that stops, any budget gives the same body or the budget's refusal,
/// never a third answer; the ordinary blend in it takes more to be let through than it states.
#[test]
fn a_run_on_works_within_one_budget() {
    let b = plate(false, 5.0, FAR);
    let doc = Document::default();
    let within = |asks: &[BlendAsk], opts: &BlendOptions, limit: Option<u64>| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(&b, asks, opts, &mut cx)
    };
    let one = asked(&b, false, 2.0);
    let far = BlendAsk {
        edges: vec![edge_at(&b, [10.0, 5.0, 20.0])],
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    let of_far: Vec<EndAt> = b
        .edge(far.edges[0])
        .unwrap()
        .ends()
        .map(|vertex| EndAt {
            edge: far.edges[0],
            vertex,
            style: EndStyle::Square,
        })
        .to_vec();
    let mixed = BlendOptions {
        end_at: of_far,
        ..styled(EndStyle::RunOn)
    };
    for (name, asks, opts) in [
        ("alone", vec![one.clone()], styled(EndStyle::RunOn)),
        ("mixed", vec![one, far], mixed),
    ] {
        let made = within(&asks, &opts, None).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        sound("a request checked whole", &made.done.body);
        let work = made.done.report.work;
        let same = |again: &Blended| {
            assert_eq!(
                vol(&made.done.body).to_bits(),
                vol(&again.done.body).to_bits(),
                "{name}"
            );
        };
        if name == "alone" {
            same(&within(&asks, &opts, Some(work)).unwrap_or_else(|e| panic!("{name}: {e:?}")));
        }
        let (mut built, mut spent) = (0, 0);
        for k in 0..16 {
            match within(&asks, &opts, Some(((work << k) / 32).max(1))) {
                Ok(again) => {
                    same(&again);
                    built += 1;
                }
                Err(e) if e.kind() == ErrorKind::Exhausted => spent += 1,
                Err(e) => panic!("{name}: {e:?}"),
            }
        }
        assert!(
            built > 0 && spent >= 4,
            "{name}: {built} built, {spent} spent"
        );
    }
}

/// The whole of what a blend's own checks and readings of its ends take is in its report. A round, whose size is
/// asked before it is built, that runs on into a hollow and opens it, on planes and on nets put on planes, needs
/// no more than that, and one unit less is not enough, as a step of another operation and as the operation itself:
/// but what the finished blend is read for may be left out, and is said. With promotion off a net is no plane to
/// run on along: there the round stops, whose ordinary blend takes more to be let through than it states, and any
/// budget gives its body or the budget's refusal.
#[test]
fn a_run_on_states_all_its_work_and_needs_no_more() {
    let [_, b] = hollowed([0.5, 12.0, 18.7], [1.4, 13.0, 19.5]);
    let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let doc = Document::default();
    for (name, b, promotes, ends) in [
        ("planes", &b, true, EndStyle::RunOn),
        ("planes, promotion off", &b, false, EndStyle::RunOn),
        ("nets", &nets, true, EndStyle::RunOn),
        ("nets, promotion off", &nets, false, EndStyle::Square),
    ] {
        let opts = BlendOptions {
            voids: Voids::Open,
            ..styled(ends)
        };
        let ask = [asked(b, true, 2.0)];
        for step in [true, false] {
            let within = |limit: Option<u64>| {
                let mut settings = Settings::new();
                if !promotes {
                    settings = settings.with_geometry_promotion_disabled(true);
                }
                if let Some(limit) = limit {
                    settings = settings.with_budget(limit);
                }
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let made = {
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    if step {
                        blend_step(b, &ask, &opts, &mut cx)
                    } else {
                        blend_with(b, &ask, &opts, &mut cx)
                    }
                };
                (made, scratch.charged())
            };
            let what = format!("{name}, step {step}");
            let (made, charged) = within(None);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound("a request checked whole", &made.done.body);
            let work = made.done.report.work;
            assert_eq!(work, charged, "{what}");
            if ends == EndStyle::Square {
                for limit in [work, work - 1, 2 * work] {
                    match within(Some(limit)).0 {
                        Ok(again) => assert_eq!(
                            vol(&made.done.body).to_bits(),
                            vol(&again.done.body).to_bits(),
                            "{what}, on {limit}"
                        ),
                        Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{what}: {e:?}"),
                    }
                }
                continue;
            }
            let (again, _) = within(Some(work));
            let again = again.unwrap_or_else(|e| panic!("{what}, on {work}: {e:?}"));
            assert_eq!(
                vol(&made.done.body).to_bits(),
                vol(&again.done.body).to_bits(),
                "{what}"
            );
            assert_eq!(again.done.report.work, work, "{what}");
            match within(Some(work - 1)).0 {
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{what}: {e:?}"),
                Ok(short) => assert!(
                    !step
                        && short
                            .done
                            .report
                            .warnings
                            .iter()
                            .any(|w| w.kind == WarningKind::BlendCutsUnread),
                    "{what}: {:?}",
                    short.done.report.warnings
                ),
            }
        }
    }
}
