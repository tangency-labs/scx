// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of rounds refused as too small or too large, naming the size that
//! builds, and of the sizes about them that build (row `PF3018`, batch B3; SolidCraft
//! `crates/kernel-solidcore/src/blend.rs` at 3ca17ff6e4), restated on scx's blend. The
//! refusal's words are SolidCraft's and the pin's; here the refusal is typed
//! ([`InsertError::TooSmall`], [`InsertError::TooLarge`], [`InsertError::BreaksThrough`]) and
//! its size is checked against the closed form. SolidCraft's search for the largest size
//! that builds (`fillet_max`) is SolidCraft's until scx answers it up front (row `PF1521`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, SQRT_2};

use crate::sc::b3::{
    blend, block, cut, edges_at, extrude_on, faces, fillet, full_clean, p3, plane_xy, polygon,
    round_ask, shells, union, vol,
};
use scx_blend::{GeomError, InsertError};
use scx_bodyq::tangent_edge_chain;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;

/// SolidCraft's `roof`: a block 40 wide and 20 deep (z 0 to 20) whose top rises from y 20 at
/// its sides to a crease along z at x 20, each half sloping `slope` degrees, so the faces turn
/// by twice that across the crease; and a point on the crease.
fn roof(slope: f64) -> (Brep, Point3) {
    let h = 20.0 * fmath::tan(slope.to_radians());
    let body = extrude_on(
        &plane_xy(),
        polygon(&[
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 20.0],
            [20.0, 20.0 + h],
            [0.0, 20.0],
        ]),
        vec![],
        0.0,
        20.0,
    );
    (body, p3(20.0, 20.0 + h, 10.0))
}

/// The volume a round of `r` takes off a crease turning `turn` along 20:
/// `20 r² (tan(turn/2) - turn/2)`.
fn crease_taken(r: f64, turn: f64) -> f64 {
    20.0 * r * r * (fmath::tan(0.5 * turn) - 0.5 * turn)
}

/// SolidCraft `blend.rs::a_round_too_small_to_change_the_part_is_refused_naming_the_smallest_that_rounds`:
/// a round lies `r (sec(turn/2) - 1)` inside the crease it replaces; below the edge's
/// tolerance it changes nothing and is refused as too small, naming the smallest radius
/// that rounds. At 1 degree, R0.2 is refused naming one over it, which builds; R0.4 builds
/// (as it does on the pin, whose smallest is 0.263) and removes the closed form; at 3 degrees
/// R2 builds one face more, the top that much lower, removing its closed form.
#[test]
fn a_round_too_small_to_change_the_part_is_refused_naming_the_smallest_that_rounds() {
    let (gentle, crease) = roof(0.5);
    let turn = 1_f64.to_radians();
    let least = match fillet(&gentle, &[crease], 0.2) {
        Err(InsertError::TooSmall { fits, .. }) => fits,
        other => panic!(
            "R0.2: not refused as too small: {:?}",
            other.map(|b| vol(&b))
        ),
    };
    let zone = Document::default().resolution().zone().mm();
    let inside = |r: f64| r * (1.0 / fmath::cos(0.5 * turn) - 1.0);
    assert!(
        least > 0.2 && inside(least) >= zone * (1.0 - 1e-9),
        "{least}"
    );
    fillet(&gentle, &[crease], least).unwrap_or_else(|e| panic!("{least}: {e}"));
    let r = 0.4;
    let rounded = fillet(&gentle, &[crease], r).unwrap();
    full_clean(&rounded, "R0.4");
    assert_eq!(faces(&rounded), faces(&gentle) + 1);
    let gone = vol(&gentle) - vol(&rounded);
    assert!(
        (gone - crease_taken(r, turn)).abs() < 1e-8,
        "{gone} against {}",
        crease_taken(r, turn)
    );

    let (steeper, crease) = roof(1.5);
    let (r, turn) = (2.0, 3_f64.to_radians());
    let rounded = fillet(&steeper, &[crease], r).unwrap();
    full_clean(&rounded, "R2 at 3 degrees");
    assert_eq!(faces(&rounded), faces(&steeper) + 1);
    let sag = r * (1.0 / fmath::cos(0.5 * turn) - 1.0);
    let removed = vol(&steeper) - vol(&rounded);
    assert!(
        (removed - crease_taken(r, turn)).abs() < 1e-6,
        "{removed} against {}",
        crease_taken(r, turn)
    );
    // the top is `sag` lower: the round's middle lies `sag` under the crease, on the body
    let middle = p3(20.0, crease.y - sag, 10.0);
    let near = scx_bodyq::closest_to_point(
        &rounded,
        &rounded.faces().map(scx_brep::Face::id).collect::<Vec<_>>(),
        &[],
        middle,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(
        near.distance.mm() < 1e-9,
        "the round's middle {:?}",
        near.distance
    );
}

/// SolidCraft `blend.rs::a_one_degree_crease_rounds_from_the_smallest_radius_named`: at 1
/// degree the crease rounds at R2 and R20, each removing `20 r² (tan(turn/2) - turn/2)`.
#[test]
fn a_one_degree_crease_rounds_from_the_smallest_radius_named() {
    let (gentle, crease) = roof(0.5);
    let turn = 1_f64.to_radians();
    for r in [2.0, 20.0] {
        let rounded = fillet(&gentle, &[crease], r).unwrap();
        full_clean(&rounded, &format!("R{r}"));
        let removed = vol(&gentle) - vol(&rounded);
        assert!(
            (removed - crease_taken(r, turn)).abs() < 1e-6,
            "R{r}: {removed} against {}",
            crease_taken(r, turn)
        );
    }
}

/// SolidCraft's `thin_walled_case`: a box 104 x 64 x 42 hollowed 2 from the inside, open at
/// the bottom.
fn thin_walled_case() -> Brep {
    let outer = block([-52.0, -32.0, 0.0], [52.0, 32.0, 42.0]);
    let hollow = block([-50.0, -30.0, -1.0], [50.0, 30.0, 40.0]);
    cut(&outer, &hollow)
}

/// SolidCraft `blend.rs::a_round_cutting_through_a_thin_wall_into_the_hollow_is_refused_naming_the_largest_that_fits`:
/// the top's long edge rounded 7 breaks through the 2 mm wall into the hollow: the round's
/// centre is at (32 - r, 42 - r) and the hollow's corner (30, 40) leaves its circle where
/// `√2 (r - 2) = r`, `r = 4 + 2√2` (6.8284). Refused naming a radius under that, which
/// builds; at 6.8 the round's whole section along the 104. With the inside edge rounded 7
/// too the corner is filled; the outer round then reaches the inner R7's arc (centre (23,
/// 33)) only at `√2 (r - 9) + 7 = r`, 13.83: 13.8 builds and 13.9 breaks into the hollow.
#[test]
fn a_round_cutting_through_a_thin_wall_into_the_hollow_is_refused_naming_the_largest_that_fits() {
    let case = thin_walled_case();
    let top = p3(0.0, 32.0, 42.0);
    let opens = 4.0 + 2.0 * SQRT_2;
    let named = match fillet(&case, &[top], 7.0) {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        Err(InsertError::BreaksThrough(b)) => b.fit().expect("a fit named").mm(),
        other => panic!("R7: not refused: {:?}", other.map(|b| vol(&b))),
    };
    assert!(named <= opens && named > opens - 0.02, "{named}");
    fillet(&case, &[top], named).unwrap_or_else(|e| panic!("{named}: {e}"));
    let r = 6.8;
    let rounded = fillet(&case, &[top], r).unwrap();
    full_clean(&rounded, "R6.8");
    let want = 104.0 * 64.0 * 42.0 - 100.0 * 60.0 * 40.0 - (1.0 - FRAC_PI_4) * r * r * 104.0;
    let got = vol(&rounded);
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");

    let inside = p3(0.0, 30.0, 40.0);
    let both = fillet(&case, &[top, inside], 7.0).unwrap();
    full_clean(&both, "both R7");
    let each = |ro: f64, ri: f64| {
        blend(
            &case,
            &[
                round_ask(edges_at(&case, &[top]), ro),
                round_ask(edges_at(&case, &[inside]), ri),
            ],
        )
    };
    let fits = each(13.8, 7.0).unwrap();
    full_clean(&fits, "13.8 and 7");
    match each(13.9, 7.0) {
        Err(InsertError::BreaksThrough(_) | InsertError::TooLarge { .. }) => {}
        other => panic!("13.9 and 7: not refused: {:?}", other.map(|b| vol(&b))),
    }
}

/// SolidCraft `blend.rs::a_round_passing_over_the_face_it_ends_on_names_the_radius_that_fits`
/// (#19454): two 20 x 20 x 10 tiles side by side, each with its four top edges rounded 5,
/// and on them the box from (3, 3, 5) to (37, 17, 15) with its upright edges rounded 1: 24
/// faces. The foot of the wall's front on the second tile with its tangent chain (the line
/// and the half of the wall's corner arc it runs on into) ends on the plate's next round,
/// which falls away under it; its contact line on the wall reaches that round only up to
/// radius 1/2, so 0.5, 1 and 2 are refused as passing over the face the round ends on
/// ([`GeomError::PassesOverEndFace`]), naming a radius from 0.45 to 0.5,
/// and 0.4 builds one solid that adds material.
#[test]
fn a_round_passing_over_the_face_it_ends_on_names_the_radius_that_fits() {
    let (body, chain) = wall_on_tiles();
    for r in [0.5, 1.0, 2.0] {
        match blend(&body, &[round_ask(chain.clone(), r)]) {
            Err(InsertError::Geom {
                cause: GeomError::PassesOverEndFace { fits, .. },
                ..
            }) => {
                assert!(fits < 0.5 && fits > 0.45, "{r}: {fits}");
            }
            other => panic!(
                "{r}: not refused as too large: {:?}",
                other.map(|b| vol(&b))
            ),
        }
    }
    let rounded = blend(&body, &[round_ask(chain, 0.4)]).unwrap();
    assert!(
        shells(&rounded) == 1 && vol(&rounded) > vol(&body),
        "{} against {}",
        vol(&rounded),
        vol(&body)
    );
}

/// SolidCraft `blend.rs::a_round_passing_over_the_face_it_ends_on_names_the_radius_that_fits`
/// (the check): the round at 0.4 checks clean.
#[test]
#[ignore = "PF3041: the round at 0.4 builds with loops crossing on the plate's next round"]
fn a_round_just_under_the_radius_named_over_the_face_it_ends_on_checks_clean() {
    let (body, chain) = wall_on_tiles();
    let rounded = blend(&body, &[round_ask(chain, 0.4)]).unwrap();
    full_clean(&rounded, "0.4");
}

/// The wall on the two tiles ([`a_round_passing_over_the_face_it_ends_on_names_the_radius_that_fits`])
/// and the tangent chain of its front's foot on the second tile.
fn wall_on_tiles() -> (Brep, Vec<scx_brep::EdgeId>) {
    let tile = |x: f64| {
        let b = block([x, 0.0, 0.0], [x + 20.0, 20.0, 10.0]);
        let rim = [
            (x + 10.0, 0.0),
            (x + 10.0, 20.0),
            (x, 10.0),
            (x + 20.0, 10.0),
        ]
        .map(|(x, y)| p3(x, y, 10.0));
        fillet(&b, &rim, 5.0).unwrap()
    };
    let plate = union(&tile(0.0), &tile(20.0));
    let wall = block([3.0, 3.0, 5.0], [37.0, 17.0, 15.0]);
    let uprights =
        [(3.0, 3.0), (37.0, 3.0), (37.0, 17.0), (3.0, 17.0)].map(|(x, y)| p3(x, y, 10.0));
    let wall = fillet(&wall, &uprights, 1.0).unwrap();
    let body = union(&plate, &wall);
    assert_eq!((faces(&body), shells(&body)), (24, 1));
    let seeds = vec![crate::sc::b3::edge_near(&body, p3(25.0, 3.0, 9.6), 0.02)];
    let chain = tangent_edge_chain(
        &body,
        &seeds,
        &[],
        crate::sc::b3::SC_CHAIN,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    assert_eq!(
        chain.edges.len(),
        2,
        "the line and the corner arc's half: {:?}",
        chain.edges
    );
    (body, chain.edges)
}
