// Written for solidcorex. Apache-2.0.
//! Row `PF9243`: another solid of the body where a blend cuts or fills. A blend changes the solid
//! its edge is on. A cube standing clear of that solid, in what a tool cuts away or a column
//! makes anew, is as it was, each of its faces told as itself, and the blend takes what it takes
//! with no cube there; nets that are refused without it are refused the same. One standing in what
//! the blend fills with material is refused by name.
//!
//! One body to a route: the crease trim past a cylinder wall's far edge, a round into a wall, a round
//! run over a bore, and the fill of an apex under an earlier round. The crease trim beside a bevel is
//! in `narrow_end_round.rs`.
//!
//! Row `PF9998`: one that stands nowhere near and is on nets stays on them. The routes' Booleans wrote
//! it as the cylinder it is, and the blend was refused for it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, InsertError, NoItems, blend};
use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Face, FaceId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector3d::Point3;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{
    arc, block, cut, cylinder, edge_at, extrude_xy, line, polygon, round, sound, union, vol,
};

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

struct Route {
    name: &'static str,
    part: Brep,
    picks: Vec<[f64; 3]>,
    asks: Vec<(Ask, f64)>,
    /// The cube's corner and side.
    cube: ([f64; 3], f64),
    /// The cube stands in the fill.
    filled: bool,
}

/// A block whose side is a hollow cylinder wall of radius 10 about `(10, 2)`: 2 high at its
/// top edge `x = 0`, and past its foot `y = 0` nothing.
fn hollow_side() -> Route {
    let foot = 10.0 - 96.0_f64.sqrt();
    let turn = fmath::asin(0.2);
    let outline = vec![
        line([foot, 0.0], [15.0, 0.0]),
        line([15.0, 0.0], [15.0, 2.0]),
        line([15.0, 2.0], [0.0, 2.0]),
        arc([10.0, 2.0], 10.0, core::f64::consts::PI, turn),
    ];
    Route {
        name: "crease trim past a cylinder wall",
        part: extrude_xy(outline, Vec::new(), 0.0, 10.0),
        picks: vec![[0.0, 2.0, 5.0]],
        asks: vec![(round_ask, 4.0), (chamfer_ask, 3.0), (chamfer_ask, 4.0)],
        cube: ([0.25, -0.35, 4.0], 0.1),
        filled: false,
    }
}

/// A plate 15 high whose top narrows from 20 to 2 along a wall standing behind it.
fn plate_and_wall() -> Route {
    let plate = [[0.0, 0.0], [40.0, 0.0], [40.0, 2.0], [0.0, 20.0]];
    let wall = [[40.0, 2.0], [0.0, 20.0], [0.0, 30.0], [40.0, 30.0]];
    Route {
        name: "round into a wall",
        part: union(
            &extrude_xy(polygon(&plate), Vec::new(), 0.0, 15.0),
            &extrude_xy(polygon(&wall), Vec::new(), -15.0, 30.0),
        ),
        picks: vec![[20.0, 0.0, 15.0]],
        asks: vec![(round_ask, 12.0), (round_ask, 15.0)],
        cube: ([18.6, -4.1, 14.3], 0.9),
        filled: false,
    }
}

/// A square foot along x drilled down through its edge, both pieces of the edge picked.
fn bored_foot() -> Route {
    let foot = union(
        &block([-20.0, -10.0, -10.0], [40.0, 10.0, 20.0]),
        &block([-20.0, -10.0, -10.0], [40.0, 20.0, 10.0]),
    );
    Route {
        name: "round over a bore",
        part: cut(
            &foot,
            &cylinder([0.0, 0.0, -30.0], [0.0, 0.0, 1.0], 0.3, 60.0),
        ),
        picks: vec![[-10.0, 0.0, 0.0], [10.0, 0.0, 0.0]],
        asks: vec![(round_ask, 2.0), (chamfer_ask, 1.5)],
        cube: ([-0.05; 3], 0.1),
        filled: false,
    }
}

/// A block with a triangle through it, its apex 5 short of the top's edge rounded at 6: the
/// apex's fill stops under that round.
fn apex() -> Route {
    let outline = [[0.0, 0.0], [30.0, 0.0], [30.0, 40.0], [0.0, 40.0]];
    let hole = [[9.0, 5.0], [21.0, 5.0], [15.0, 35.0]];
    let body = extrude_xy(polygon(&outline), vec![polygon(&hole)], 0.0, 10.0);
    Route {
        name: "fill of an apex",
        part: round(&body, &[edge_at(&body, [2.0, 40.0, 10.0])], 6.0).unwrap(),
        picks: vec![[15.0, 35.0, 4.0]],
        asks: vec![(chamfer_ask, 2.0)],
        cube: ([14.95, 33.4, 4.0], 0.1),
        filled: true,
    }
}

fn blended(
    b: &Brep,
    picks: &[[f64; 3]],
    (ask, size): (Ask, f64),
    proofs: Proofs,
) -> Result<Done<NoItems>, InsertError> {
    blended_under(b, picks, (ask, size), Settings::new().with_proofs(proofs))
}

fn blended_under(
    b: &Brep,
    picks: &[[f64; 3]],
    (ask, size): (Ask, f64),
    settings: Settings,
) -> Result<Done<NoItems>, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges = picks.iter().map(|p| edge_at(b, *p)).collect();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask(edges, size)], &mut cx).map(|made| made.done)
}

/// The faces of `b` that lie in the cube, by their boxes.
fn of_cube(b: &Brep, (lo, side): ([f64; 3], f64)) -> Vec<FaceId> {
    let on = |p: Point3| {
        [p.x, p.y, p.z]
            .iter()
            .zip(lo)
            .all(|(p, lo)| *p > lo - 1e-3 && *p < lo + side + 1e-3)
    };
    b.faces()
        .filter(|f| f.bounding_box().is_some_and(|b| on(b.min()) && on(b.max())))
        .map(Face::id)
        .collect()
}

#[test]
fn a_cube_where_a_blend_cuts_is_kept_and_one_where_it_fills_is_refused() {
    let mut wrong = Vec::new();
    for route in [hollow_side(), plate_and_wall(), bored_foot(), apex()] {
        let (lo, side) = route.cube;
        let with_cube = union(&route.part, &block(lo, [side; 3]));
        for nets in [false, true] {
            let form = |b: &Brep| {
                if nets {
                    nurbs_twin(b, &[]).unwrap().body
                } else {
                    b.clone()
                }
            };
            let (part, body) = (form(&route.part), form(&with_cube));
            let cube = of_cube(&body, route.cube);
            assert_eq!(cube.len(), 6, "{}", route.name);
            for &ask in &route.asks {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{}, nets {nets}, {}, {proofs:?}", route.name, ask.1);
                    let alone = blended(&part, &route.picks, ask, proofs);
                    let made = blended(&body, &route.picks, ask, proofs);
                    let (alone, made) = match (alone, made) {
                        (Ok(_), Err(InsertError::InTheWay { .. })) if route.filled => continue,
                        (Ok(_), Ok(_)) if route.filled => {
                            wrong.push(format!("{what}: filled over the cube"));
                            continue;
                        }
                        (Ok(alone), Ok(made)) => (alone, made),
                        // some routes build on planes alone: with the cube they say the same
                        (Err(alone), Err(made))
                            if nets && alone.to_string() == made.to_string() =>
                        {
                            continue;
                        }
                        (alone, made) => {
                            let said = [alone, made].map(|m| m.err().map(|e| e.to_string()));
                            wrong.push(format!("{what}: alone and with the cube {said:?}"));
                            continue;
                        }
                    };
                    sound(&what, &alone.body);
                    let took = [vol(&part) - vol(&alone.body), vol(&body) - vol(&made.body)];
                    if (took[0] - took[1]).abs() > 1e-6 {
                        wrong.push(format!("{what}: took {} for {}", took[1], took[0]));
                    }
                    let mut now = of_cube(&made.body, route.cube);
                    let mut told: Vec<FaceId> = cube
                        .iter()
                        .flat_map(|f| made.changes.faces.kept(*f))
                        .collect();
                    now.sort_unstable();
                    told.sort_unstable();
                    if now.len() != 6 || told != now {
                        wrong.push(format!("{what}: the cube's faces {now:?}, told {told:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn a_rod_far_from_a_blend_keeps_its_nets_and_its_history() {
    let mut wrong = Vec::new();
    let mut built = 0;
    for route in [hollow_side(), plate_and_wall(), bored_foot(), apex()] {
        let rod = cylinder([200.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, 9.0);
        let net = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
        let (part, body) = (net(&route.part), net(&union(&route.part, &rod)));
        let far: Vec<Face<'_>> = (body.faces())
            .filter(|f| f.bounding_box().unwrap().min().x > 150.0)
            .collect();
        assert_eq!(far.len(), 3, "{}", route.name);
        for &ask in &route.asks {
            for (proofs, off) in [
                (Proofs::Sample, false),
                (Proofs::Sample, true),
                (Proofs::Prove, false),
                (Proofs::Prove, true),
            ] {
                let what = format!("{}, {}, {proofs:?}, promotion off {off}", route.name, ask.1);
                let under = || {
                    Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(off)
                };
                let alone = blended_under(&part, &route.picks, ask, under());
                let made = blended_under(&body, &route.picks, ask, under());
                let (alone, made) = match (alone, made) {
                    (Ok(alone), Ok(made)) => (alone, made),
                    (Err(a), Err(b)) if a.to_string() == b.to_string() => continue,
                    (a, b) => {
                        let said = [a, b].map(|m| m.err().map(|e| e.to_string()));
                        wrong.push(format!("{what}: alone and with the rod {said:?}"));
                        continue;
                    }
                };
                built += 1;
                sound(&what, &made.body);
                let took = [vol(&part) - vol(&alone.body), vol(&body) - vol(&made.body)];
                if (took[0] - took[1]).abs() > 1e-6 {
                    wrong.push(format!("{what}: took {} for {}", took[1], took[0]));
                }
                for f in &far {
                    let same = (made.body.face(f.id())).is_some_and(|g| f.same_content(g));
                    let told = &made.changes.faces;
                    if !same || told.kept(f.id()) != [f.id()] || told.touch(f.id()).is_some() {
                        wrong.push(format!("{what}: {:?} of the rod is changed", f.id()));
                    }
                }
            }
        }
    }
    assert!(built > 0);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
