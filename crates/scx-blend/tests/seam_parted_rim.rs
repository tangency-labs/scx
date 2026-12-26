// Written for solidcorex. Apache-2.0.
//! Row `PF9139`: a rim's arc in two edges, parted where a support's own seam stands on it, is one
//! round or one chamfer though the two edges have their faces in opposite orders (a hole's rim in the
//! acid test `acid_7_holed_cone`). A post, or a hole in a block, whose wall is a cylinder, a cone, a
//! sphere or a torus with 5 across at its flat top (z 12), cut away over x > 3 above z 6, so the
//! rim is an arc between two corners; the wall's seam stands on the cut-away side, or at one of
//! two places along the arc. The seam moves no point of the body, so each blended body is the one whose seam is
//! off the arc: as many faces, the same volume.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    settings.proofs = proofs;
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let ask = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, ask, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&f, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Sample, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

#[derive(Debug, Clone, Copy)]
enum Wall {
    Cylinder,
    Cone,
    Sphere,
    Torus,
}

const WALLS: [Wall; 4] = [Wall::Cylinder, Wall::Cone, Wall::Sphere, Wall::Torus];

/// Where the wall's seam stands on the arc, which runs from 53 to 307 degrees.
const SEAMS: [f64; 2] = [100.0, 250.0];

/// The post, or the block about the hole, its wall's seam at `seam` degrees.
fn part(wall: Wall, hole: bool, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let at = |z: f64| {
        let o = Point3::new(0.0, 0.0, z);
        Frame::new(o, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap()
    };
    let doc = Document::default();
    let above = block([-30.0, -30.0, 12.0], [60.0, 60.0, 20.0]);
    let below = block([-30.0, -30.0, -20.0], [60.0, 60.0, 20.0]);
    let round = match wall {
        Wall::Cylinder => {
            made::cylinder(&at(0.0), mm(5.0), mm(12.0), &doc)
                .unwrap()
                .body
        }
        Wall::Cone => {
            made::cone(&at(0.0), [7.0, 5.0].map(mm), mm(12.0), &doc)
                .unwrap()
                .body
        }
        Wall::Sphere => {
            let ball = made::sphere(&at(12.0 - 39.0_f64.sqrt()), mm(8.0), &doc)
                .unwrap()
                .body;
            less(&less(&ball, &above), &below)
        }
        Wall::Torus => {
            let ring = made::torus(&at(12.0 - 7.0_f64.sqrt()), mm(8.0), mm(4.0), &doc)
                .unwrap()
                .body;
            let post = made::cylinder(&at(0.0), mm(8.0), mm(12.0), &doc)
                .unwrap()
                .body;
            less(&post, &ring)
        }
    };
    let whole = if hole {
        less(&block([-10.0, -10.0, 0.0], [20.0, 20.0, 12.0]), &round)
    } else {
        round
    };
    less(&whole, &block([3.0, -20.0, 6.0], [20.0, 40.0, 20.0]))
}

/// The top edges on the arc and on the cut's wall x 3, the arc's first, and the top face.
fn rim(b: &Brep) -> (Vec<EdgeId>, usize, FaceId) {
    let on = |e: &scx_brep::Edge<'_>, arc: bool| {
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            return false;
        };
        let at = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        let off = |p: &Point3| {
            if arc {
                fmath::hypot(p.x, p.y) - 5.0
            } else {
                p.x - 3.0
            }
        };
        at.iter()
            .all(|p| (p.z - 12.0).abs() < 1e-9 && off(p).abs() < 1e-9)
    };
    let of = |arc: bool| {
        b.edges()
            .filter(move |e| on(e, arc))
            .map(scx_brep::Edge::id)
    };
    let mut edges: Vec<EdgeId> = of(true).collect();
    let arcs = edges.len();
    edges.extend(of(false));
    let top = b.edge(edges[0]).unwrap().fins().map(|f| f.face).find(|f| {
        let face = b.face(*f).unwrap();
        matches!(face.surface(), Surface::Plane(_) | Surface::Nurbs(_))
            && face.uses().all(|u| {
                let ends = u.edge().ends();
                ends.iter()
                    .all(|v| (b.vertex(*v).unwrap().point().z - 12.0).abs() < 1e-9)
            })
    });
    (edges, arcs, top.unwrap())
}

/// `b` with the last of the rim's arcs listing its two faces the other way round: the same body, an
/// edge of two faces having no first one.
fn swapped(b: &Brep) -> Brep {
    let (edges, arcs, _) = rim(b);
    let mut draft = b.edit();
    draft.adjacency_mut(edges[arcs - 1]).unwrap().fins.reverse();
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

#[derive(Debug, Clone, Copy)]
enum Ask {
    Round,
    /// The larger distance along the wall, or along the top.
    Two(bool),
}

const ASKS: [Ask; 3] = [Ask::Round, Ask::Two(false), Ask::Two(true)];

/// The blended body, and the edges its made faces are named by.
fn blended(b: &Brep, alone: bool, ask: Ask, proofs: Proofs) -> Result<(Brep, Vec<EdgeId>), String> {
    let (mut edges, arcs, along) = rim(b);
    if alone {
        edges.truncate(arcs);
    }
    let (size, section) = match ask {
        Ask::Round => (Size::Radius(mm(0.5)), Section::Circle),
        Ask::Two(on_top) => {
            let (first, second) = if on_top { (0.8, 0.4) } else { (0.4, 0.8) };
            let size = Chamfer::Distances {
                first: mm(first),
                second: mm(second),
                along,
            };
            (Size::Chamfer(size), Section::Chord)
        }
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(proofs, |cx| blend(b, &[ask], cx))
        .map(|out| {
            let names = out.made.iter().map(scx_blend::MadeFace::edge).collect();
            (out.done.body, names)
        })
        .map_err(|e| format!("{e:?}").chars().take(90).collect())
}

/// The arc blended alone, and with the edge that closes the outline over the cut (a cylinder's wall:
/// the others' corners there are refused for most sizes), its two edges listing their faces alike or
/// not: the body of the unparted arc, each of its edges naming the blend; under Prove too on the
/// cylinder. A chamfer longer along the wall of a hole in a sphere or a post in a torus keeps two
/// faces whichever way the edges list theirs, from another cause (row `PF9192`: each edge's own setbacks are a few
/// roundings apart, over the cap on one form), and is left out.
#[test]
fn a_rim_parted_by_its_wall_s_seam_is_one_blend_in_either_order_of_its_faces() {
    let mut wrong = Vec::new();
    for wall in WALLS {
        for hole in [false, true] {
            for alone in [true, false] {
                if !alone && !matches!(wall, Wall::Cylinder) {
                    continue;
                }
                let whole = part(wall, hole, 0.0);
                assert_eq!(rim(&whole).1, 1, "{wall:?} hole {hole}");
                for ask in ASKS {
                    let other_row = matches!(
                        (wall, hole, ask),
                        (Wall::Sphere, true, Ask::Two(false))
                            | (Wall::Torus, false, Ask::Two(false))
                    );
                    if other_row {
                        continue;
                    }
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        if proofs == Proofs::Prove && !matches!(wall, Wall::Cylinder) {
                            continue;
                        }
                        let (one, _) = blended(&whole, alone, ask, proofs).unwrap();
                        for seam in SEAMS {
                            let parted = part(wall, hole, seam);
                            assert_eq!(rim(&parted).1, 2, "{wall:?} hole {hole} seam {seam}");
                            for (order, b) in [("alike", parted.clone()), ("not", swapped(&parted))]
                            {
                                let at = format!(
                                    "{wall:?} hole {hole} alone {alone} seam {seam} {ask:?} {proofs:?} {order}"
                                );
                                match blended(&b, alone, ask, proofs) {
                                    Err(e) => wrong.push(format!("{at}: {e}")),
                                    Ok((out, mut names)) => {
                                        let (mut asked, arcs, _) = rim(&b);
                                        asked.truncate(if alone { arcs } else { asked.len() });
                                        asked.sort();
                                        names.sort();
                                        let full = with_cx(Proofs::Prove, |cx| {
                                            scx_check::check(&out, cx, Scope::Full)
                                        })
                                        .unwrap();
                                        let clean =
                                            full.list.is_empty() && full.undecided.is_empty();
                                        let faces = [&out, &one].map(|b| b.faces().count());
                                        let off = vol(&out) - vol(&one);
                                        if !clean
                                            || faces[0] != faces[1]
                                            || off.abs() > 1e-8
                                            || names != asked
                                        {
                                            wrong.push(format!(
                                                "{at}: faces {faces:?} off {off:e} clean {clean} names {names:?}"
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
