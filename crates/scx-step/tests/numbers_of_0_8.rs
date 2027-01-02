// Written for solidcorex. Apache-2.0.
//! The faces 0.8.0 gave of the files in `tests/numbers_of_0_8`, by their numbers, as that version
//! was seen to give them, and what [`Numbering::V0_8`] makes of each number now. A line of [`FILES`]
//! never changes in what 0.8.0 gave. Each file has a body that a rule of the reader reads otherwise
//! since: a new rule of that kind gets a file here (`src/build/old.rs` says when). The files are our own,
//! written entity by entity from formulas.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_num::budget::Stop;
use scx_step::{Built, Numbering, OldFace, ReadOptions, SolidOrSheet, Unresolved, import};

/// A file and what is known of it.
struct Known {
    name: &'static str,
    text: &'static str,
    /// Each closed or open shell's faces, as the file lists them.
    shells: &'static [&'static [u64]],
    /// The faces 0.8.0 had, in the order of the file.
    had: &'static [u64],
    /// Those it had with gaps closed, where they were others.
    had_closed: Option<&'static [u64]>,
    /// Those of them that are in the body no more.
    gone: &'static [u64],
    kind: SolidOrSheet,
    /// How many faces the body has now.
    faces: usize,
}

const FILES: [Known; 18] = [
    // A half rod with a wall of no width (#121) between two edges on one arc of a closed spline.
    // 0.8.0 refused the solid and gave the sheet of all five faces.
    Known {
        name: "wall_on_a_closed_spline",
        text: include_str!("numbers_of_0_8/wall_on_a_closed_spline.step"),
        shells: &[&[93, 98, 107, 114, 121]],
        had: &[93, 98, 107, 114, 121],
        had_closed: None,
        gone: &[121],
        kind: SolidOrSheet::Solid,
        faces: 4,
    },
    // A disk (#41) in a ring, the rim between them open by 2e-6 with an edge over the gap. 0.8.0 took
    // that edge for the whole rim: the disk had no area, and the ring was face 0.
    Known {
        name: "open_rim_in_a_ring",
        text: include_str!("numbers_of_0_8/open_rim_in_a_ring.step"),
        shells: &[&[41, 42]],
        had: &[42],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Sheet,
        faces: 2,
    },
    // A rod with two such rims. No face of it built alone: the sheet 0.8.0 gave was empty.
    Known {
        name: "rod_with_open_rims",
        text: include_str!("numbers_of_0_8/rod_with_open_rims.step"),
        shells: &[&[69, 70, 71]],
        had: &[],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 3,
    },
    // Half a ball in two walls (#41, #47) on a disc, the corner at its pole 0.003 to one side. 0.8.0 left
    // out the wall one of whose sides stops short of the pole.
    Known {
        name: "ball_short_of_its_pole",
        text: include_str!("numbers_of_0_8/ball_short_of_its_pole.step"),
        shells: &[&[41, 47, 57]],
        had: &[41, 57],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 3,
    },
    // A horn whose sides stop 0.006 short of the tip its wall (#84), a net, narrows to. 0.8.0 left the
    // wall out.
    Known {
        name: "wall_short_of_its_tip",
        text: include_str!("numbers_of_0_8/wall_short_of_its_tip.step"),
        shells: &[&[66, 72, 78, 84]],
        had: &[66, 72, 78],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 4,
    },
    // A box with one void beside it (#291 to #399) and one inside. 0.8.0 kept both. The top lies on
    // a scaled replica, so the box is built by the rules of 0.8.0 again, and as a solid.
    Known {
        name: "void_beside_a_solid",
        text: include_str!("numbers_of_0_8/void_beside_a_solid.step"),
        shells: &[
            &[139, 182, 204, 221, 238, 250],
            &[291, 331, 353, 370, 387, 399],
            &[441, 481, 503, 520, 537, 549],
        ],
        had: &[
            139, 182, 204, 221, 238, 250, 291, 331, 353, 370, 387, 399, 441, 481, 503, 520, 537,
            549,
        ],
        had_closed: None,
        gone: &[291, 331, 353, 370, 387, 399],
        kind: SolidOrSheet::Solid,
        faces: 12,
    },
    // A disk (#41) in a ring, the rim between them open by 0.005, under the stated 0.01, with an edge
    // over the gap. With gaps closed 0.8.0 took that edge for the whole rim, and the ring was face 0.
    Known {
        name: "rim_open_by_its_short_edge",
        text: include_str!("numbers_of_0_8/rim_open_by_its_short_edge.step"),
        shells: &[&[41, 42]],
        had: &[41, 42],
        had_closed: Some(&[42]),
        gone: &[],
        kind: SolidOrSheet::Sheet,
        faces: 2,
    },
    // A disk (#40) in a ring, its rim of straight sides closed, a short edge over the joint between two
    // vertices 0.008 apart. With gaps closed 0.8.0 took that edge for the whole rim too.
    Known {
        name: "short_edge_over_a_joint",
        text: include_str!("numbers_of_0_8/short_edge_over_a_joint.step"),
        shells: &[&[40, 41]],
        had: &[40, 41],
        had_closed: Some(&[41]),
        gone: &[],
        kind: SolidOrSheet::Sheet,
        faces: 2,
    },
    // The same, the first of the two sides of the short edge over 5e-9 of the parameter: 0.8.0 took
    // the vertex at its end to the joint.
    Known {
        name: "side_of_next_to_no_parameter",
        text: include_str!("numbers_of_0_8/side_of_next_to_no_parameter.step"),
        shells: &[&[40, 41]],
        had: &[40, 41],
        had_closed: Some(&[41]),
        gone: &[],
        kind: SolidOrSheet::Sheet,
        faces: 2,
    },
    // A pin 4 high, its side (#41) a cone from radius 1.5 to 1.506, its upper rim of radius 1.514, in
    // a file that states 0.01. 0.8.0 took the cone for the cylinder of radius 1.5, which the rim lies
    // 0.014 off, refused the solid and gave the sheet of its two flats: number 1 was the top (#43),
    // which is face 2 of the solid now. The cone lies 0.008 off the rim, within what the file states.
    Known {
        name: "shallow_cone_off_its_rim",
        text: include_str!("numbers_of_0_8/shallow_cone_off_its_rim.step"),
        shells: &[&[41, 42, 43]],
        had: &[42, 43],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 3,
    },
    // The same with the cone written as a spline, which 0.8.0 took for the cylinder half way.
    Known {
        name: "shallow_spline_off_its_rim",
        text: include_str!("numbers_of_0_8/shallow_spline_off_its_rim.step"),
        shells: &[&[41, 42, 43]],
        had: &[42, 43],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 3,
    },
    // A cone written as a spline, from radius 5 to 0.004, and the flat (#43) at its tip, in a file that
    // states 0.01. 0.8.0 drew the side (#41) to a point and had the flat all the same: each number
    // names the face it had, the side's the side alone, not the flat beside it.
    Known {
        name: "cut_tip_within_the_accuracy",
        text: include_str!("numbers_of_0_8/cut_tip_within_the_accuracy.step"),
        shells: &[&[41, 42, 43]],
        had: &[41, 42, 43],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 3,
    },
    // A cube of polygons whose top steps up by 0.002 half way (#40), in a file that states 0.1. 0.8.0
    // refused the loops with a side no longer than that, of the step and the two walls beside it, and
    // gave the sheet of the other five faces.
    Known {
        name: "step_under_the_accuracy",
        text: include_str!("numbers_of_0_8/step_under_the_accuracy.step"),
        shells: &[&[19, 26, 33, 40, 47, 54, 61, 68]],
        had: &[19, 26, 33, 47, 54],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 8,
    },
    // The same with a step of 5e-6, thinner than the resolution: its face is left out, and it was none
    // of the five.
    Known {
        name: "step_thinner_than_the_resolution",
        text: include_str!("numbers_of_0_8/step_thinner_than_the_resolution.step"),
        shells: &[&[19, 26, 33, 40, 47, 54, 61, 68]],
        had: &[19, 26, 33, 47, 54],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 7,
    },
    // A cube in three open shells of one model that share their edges. 0.8.0 kept the shells apart and
    // refused the body; with its gaps closed or its faces kept as surfaces it gave the sheet of them.
    Known {
        name: "cube_in_open_shells",
        text: include_str!("numbers_of_0_8/cube_in_open_shells.step"),
        shells: &[&[247, 201], &[139], &[235, 179, 223]],
        had: &[247, 201, 139, 235, 179, 223],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 6,
    },
    // The cube with edges on lines and a step of exactly the resolution (#124). 0.8.0 had the same faces,
    // two edges fewer.
    Known {
        name: "edge_of_the_resolution",
        text: include_str!("numbers_of_0_8/edge_of_the_resolution.step"),
        shells: &[&[52, 76, 100, 124, 148, 168, 182, 196]],
        had: &[52, 76, 100, 124, 148, 168, 182, 196],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 8,
    },
    // A block with a round boss 5e-6 high. 0.8.0 kept the boss's wall (#135).
    Known {
        name: "thin_round_wall",
        text: include_str!("numbers_of_0_8/thin_round_wall.step"),
        shells: &[&[124, 128, 135, 145, 157, 169, 181, 193]],
        had: &[124, 128, 135, 145, 157, 169, 181, 193],
        had_closed: None,
        gone: &[135],
        kind: SolidOrSheet::Solid,
        faces: 7,
    },
    // A ring in four faces on one spline whose ends are 2e-8 apart both ways. 0.8.0 refused the faces
    // over its start, and gave the sheet of the one that is not.
    Known {
        name: "spline_ring_ends_apart",
        text: include_str!("numbers_of_0_8/spline_ring_ends_apart.step"),
        shells: &[&[145, 152, 159, 166]],
        had: &[145],
        had_closed: None,
        gone: &[],
        kind: SolidOrSheet::Solid,
        faces: 4,
    },
];

fn opened(text: &str, opts: &ReadOptions, proofs: Proofs) -> Built {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut made = import(&ex, opts, &mut cx).unwrap();
    assert!(made.unbuilt.is_empty(), "{:?}", made.unbuilt);
    assert_eq!(made.built.len(), 1);
    made.built.remove(0)
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    format!("({})", ids.join(","))
}

/// Each number 0.8.0 gave names its face, or says that it is left out, and the numbers after them name
/// none: under every set of options, both proof modes, and with the faces of each shell listed the other way
/// round. The body is the one read by the file's numbers.
#[test]
fn a_number_of_0_8_names_its_face_or_none() {
    let app = ReadOptions::default().healing().closing_gaps();
    let options = [
        (ReadOptions::default(), false),
        (ReadOptions::default().closing_gaps(), true),
        (ReadOptions::default().keeping_refused_as_surfaces(), false),
        (app.keeping_refused_as_surfaces(), true),
    ];
    for file in &FILES {
        for turned in [false, true] {
            let closed = file.had_closed.unwrap_or(file.had);
            let (mut text, mut had) = (file.text.to_owned(), [Vec::new(), Vec::new()]);
            for shell in file.shells {
                let mut faces = shell.to_vec();
                if turned {
                    faces.reverse();
                    let (from, to) = (list(shell), list(&faces));
                    assert_eq!(text.matches(&from).count(), 1);
                    text = text.replace(&from, &to);
                }
                for (had, of) in had.iter_mut().zip([file.had, closed]) {
                    had.extend(faces.iter().copied().filter(|f| of.contains(f)));
                }
            }
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (opts, closing) in &options {
                    let what = format!("{}, {turned}, {proofs:?}, {opts:?}", file.name);
                    let now = opened(&text, opts, proofs);
                    let old = opened(&text, &opts.numbering_by(Numbering::V0_8), proofs);
                    let shape = |b: &Built| format!("{:?} {:?} {:?}", b.body, b.notes, b.findings);
                    assert_eq!(shape(&now), shape(&old), "{what}");
                    assert_eq!((old.kind, old.body.faces().len()), (file.kind, file.faces));
                    named(&old, &had[usize::from(*closing)], file.gone, &what);
                }
            }
        }
    }
}

/// Asks `b` for each number of 0.8.0, whose faces were `had`, those in `gone` left out since.
fn named(b: &Built, had: &[u64], gone: &[u64], what: &str) {
    for (number, entity) in had.iter().enumerate() {
        let got = b.face_of_0_8(number);
        let want = if gone.contains(entity) {
            OldFace::Unresolved(Unresolved::LeftOut)
        } else {
            OldFace::Face(b.faces.iter().find(|f| f.0 == *entity).unwrap().1)
        };
        assert_eq!(got, Some(want), "{what}: {number}");
    }
    // The faces 0.8.0 did not have come after its own.
    let numbers = b.face_numbers();
    assert_eq!(
        numbers.iter().filter(|n| **n < had.len()).count(),
        had.len() - gone.len(),
        "{what}"
    );
    let past = b.face_of_0_8(had.len());
    if had.is_empty() {
        // An empty sheet is no body to the reader now, so that no number is known.
        assert!(
            matches!(past, Some(OldFace::Unresolved(_))),
            "{what}: {past:?}"
        );
    } else {
        assert_eq!(past, Some(OldFace::None), "{what}");
    }
}

/// A plate of 10 by 10 by 5e-6, of which 0.8.0 made a solid of two faces back to back (#44 and #72), is
/// refused now. Where it is kept as surfaces the two numbers name these faces.
#[test]
fn the_two_numbers_of_a_thin_plate_name_its_faces() {
    let text = include_str!("numbers_of_0_8/thin_plate.step");
    let opts = ReadOptions::default().keeping_refused_as_surfaces();
    for opts in [opts, opts.healing().closing_gaps()] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = opened(text, &opts.numbering_by(Numbering::V0_8), proofs);
            assert_eq!(b.kind, SolidOrSheet::Sheet);
            named(&b, &[44, 72], &[], "thin plate");
        }
    }
}
