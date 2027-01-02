// Written for solidcorex. Apache-2.0.
//! `face(primitive, name)` after a round moves the face and not its round (#5054): the round follows at its
//! radius. Picked with its wall it took the wall's distance as well, and went from 2 to 1 or 3.

use scx_lab::case::{Case, FaceName, Origin, Pick, Value};
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};
use std::collections::BTreeSet;

const CASE: &str = include_str!("data/wall_beside_inside_round.rhai");

/// The volumes by hand: the wall moved, and the round of 2 tangent to it again.
#[test]
fn the_round_beside_a_picked_wall_follows_at_its_radius() {
    for (s, d, want) in [
        (0.0, -1.0, 121_529.302_9),
        (0.0, 1.0, 123_529.302_9),
        (0.2, -1.0, 125_369.251_5),
        (0.2, 1.0, 127_289.352_6),
    ] {
        for how in ["push", "offset"] {
            let point: Point = [
                ("s".to_string(), Value::Num(s)),
                ("d".to_string(), Value::Num(d)),
                ("how".to_string(), Value::Text(how.to_string())),
            ]
            .into_iter()
            .collect();
            let case = load(CASE, &point).unwrap_or_default();
            let r = run(&case, &[Mode::Prove, Mode::Sample]);
            assert_eq!(r.modes.len(), 2);
            for m in &r.modes {
                assert!(
                    m.not_made.is_none() && m.volume.is_some_and(|(v, _)| (v - want).abs() < 1e-4),
                    "{how} {s} {d}: want {want}, {m:?}"
                );
            }
        }
    }
}

/// A named face is taken without the blends that descend from it, and they are where no other is left. A
/// whole shape takes all its faces.
#[test]
fn a_blend_face_is_moved_only_where_its_face_is_gone() {
    let of = |face, joined| Origin {
        node: 0,
        face: Some(face),
        joined,
    };
    let (x, y) = (FaceName::MinusX, FaceName::MinusY);
    let wall = BTreeSet::from([of(y, false)]);
    let other = BTreeSet::from([of(x, false)]);
    let round = BTreeSet::from([of(x, true), of(y, true)]);
    // the wall, and the round merged into it
    let merged = BTreeSet::from([of(y, false), of(x, true), of(y, true)]);
    let case = Case::default();
    let moves = |faces: [&BTreeSet<Origin>; 3]| case.moves(Pick::Face(0, y), faces.map(Some));
    assert_eq!(moves([&wall, &round, &other]), [0]);
    assert_eq!(moves([&other, &round, &merged]), [2]);
    assert_eq!(moves([&other, &round, &other]), [1]);
    assert!(moves([&other, &other, &other]).is_empty());
    assert_eq!(case.moves(Pick::Face(0, y), [None, Some(&wall)]), [1]);
}
