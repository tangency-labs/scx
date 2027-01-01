// Written for solidcorex. Apache-2.0.
//! The round between two flat walls that share no edge, the ball taking the floor of a groove or
//! a narrow strip between them (issue 610).
//!
//! The walls' planes cross in a line, at the angle `a` in front of them. A ball of radius `r`
//! touches each `t = r / tan(a / 2)` from the line. The kite of the line, the two contacts and
//! the ball's centre has the area `r t`, and the ball's sector in it `r^2 (pi - a) / 2`. What the
//! round fills or takes off is their difference less the corner past the faces between, which is
//! empty already ([`changed`]).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BetweenAsk, BetweenError, BlendedBetween, Size, blend_between};
use scx_bodyq::{PointClass, Tangency, classify_point, tangent_all_along};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeShape, EntityKind, FaceId, Located};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use crate::between_lids::{moved, refused, run, tangent_to_both};
use crate::sc::b3::{
    block, chamfer, close, cut, cylinder, extrude_on, faces, fillet, full_clean, mm, p3, plane_xy,
    polygon, shells, union, vol, with_cx,
};

type P = [f64; 2];

/// The outline `drawn`, from `z = 0` up to `to`.
fn bar(drawn: &[P], to: f64) -> Brep {
    extrude_on(&plane_xy(), polygon(drawn), Vec::new(), 0.0, to)
}

/// The flat upright faces of `b` through the line over `p` and the one over `q`.
fn over(b: &Brep, [p, q]: [P; 2]) -> Vec<FaceId> {
    let through = |f: &scx_brep::Face<'_>| {
        let Surface::Plane(s) = f.surface() else {
            return false;
        };
        let (o, n) = (s.frame().origin(), Vec3::from(s.frame().z()));
        [p, q].iter().all(|a| {
            [0.0, 10.0]
                .iter()
                .all(|&z| (p3(a[0], a[1], z) - o).dot(n).abs() < 1e-6)
        })
    };
    b.faces().filter(through).map(scx_brep::Face::id).collect()
}

fn one(sides: [Vec<FaceId>; 2], r: f64) -> Vec<BetweenAsk> {
    vec![BetweenAsk {
        sides,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
        near: None,
    }]
}

/// A cube 400 wide standing on the plane through `at` square to `n`, on `n`'s side.
fn beyond(at: [f64; 3], n: [f64; 3]) -> Brep {
    let n = Vec3::from_array(n);
    let x = n.cross(Vec3::new(0.3, 0.7, 0.2));
    let f = Frame::new(p3(at[0], at[1], at[2]), n, x).unwrap();
    let square = [
        [-200.0, -200.0],
        [200.0, -200.0],
        [200.0, 200.0],
        [-200.0, 200.0],
    ];
    extrude_on(&f, polygon(&square), Vec::new(), 0.0, 400.0)
}

/// The area the round of radius `r` fills or takes off between walls at the angle `a`, the
/// corner past the faces between them of the area `corner`.
fn changed(r: f64, a: f64, corner: f64) -> f64 {
    r * r * (1.0 / fmath::tan(a / 2.0) - (PI - a) / 2.0) - corner
}

/// The face `f` is tangent to what lies past each of its straight edges, all along.
fn tangent(b: &Brep, f: FaceId, what: &str) {
    let mut smooth = 0;
    for e in b.face(f).unwrap().uses().map(scx_brep::Use::edge) {
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = e.shape()
        else {
            continue;
        };
        let t = tangent_all_along(b, e.id(), 1e-7, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(matches!(t, Tangency::Tangent { .. }), "{what}: {t:?}");
        smooth += 1;
    }
    assert!(smooth >= 2, "{what}: an edge on each wall");
}

/// Builds the round and checks the body, the round and the volume the round changes, within
/// `rel`: positive for material added.
fn built(
    b: &Brep,
    asks: &[BetweenAsk],
    r: f64,
    change: f64,
    rel: f64,
    what: &str,
) -> BlendedBetween {
    let out = run(b, asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    full_clean(out.body(), what);
    assert_eq!(shells(out.body()), shells(b), "{what}");
    for m in &out.made {
        let whole = asks[0].sides.iter().all(|side| side.len() == 1);
        if whole {
            tangent_to_both(out.body(), m, r, what);
        }
        tangent(out.body(), m.face(), what);
        for (on, side) in m.between().iter().zip(&asks[0].sides) {
            assert!(side.contains(on), "{what}: {on:?} of {side:?}");
        }
    }
    close(vol(out.body()) - vol(b), change, rel, what);
    out
}

/// A groove with its floor `2 half` wide `under` over the block's bottom and its walls leaning
/// `lean` off upright, in a block `2 wide` wide and 20 higher than the floor.
#[derive(Clone, Copy)]
struct Groove {
    half: f64,
    lean: f64,
    under: f64,
    wide: f64,
}

const STD: Groove = Groove {
    half: 2.0,
    lean: PI / 6.0,
    under: 10.0,
    wide: 30.0,
};

impl Groove {
    fn drawn(self) -> [P; 8] {
        let (h, w, u) = (self.half, self.wide, self.under);
        let top = h + 20.0 * fmath::tan(self.lean);
        [
            [-w, 0.0],
            [w, 0.0],
            [w, u + 20.0],
            [top, u + 20.0],
            [h, u],
            [-h, u],
            [-top, u + 20.0],
            [-w, u + 20.0],
        ]
    }

    fn walls(self, b: &Brep) -> [Vec<FaceId>; 2] {
        let d = self.drawn();
        [over(b, [d[3], d[4]]), over(b, [d[5], d[6]])]
    }

    /// The area a ball of radius `r` fills.
    fn fills(self, r: f64) -> f64 {
        let corner = self.half * self.half / fmath::tan(self.lean);
        changed(r, 2.0 * self.lean, corner)
    }
}

/// The issue's groove, 30 long, and its walls.
pub(crate) fn groove() -> (Brep, [Vec<FaceId>; 2]) {
    let b = bar(&STD.drawn(), 30.0);
    let walls = STD.walls(&b);
    (b, walls)
}

/// The issue's groove, 30 long, its floor 4 wide and its walls 30 degrees off upright, under a
/// ball of radius 10: whichever wall is named first, over a thick bottom and over a thin one,
/// where the walls cannot run on to the line they cross in, 3.46 under the floor.
#[test]
fn a_groove_loses_its_floor() {
    assert!((30.0 * STD.fills(10.0) - 1_846.713_672).abs() < 1e-6);
    for under in [10.0, 4.0, 3.47, 3.46, 3.0, 1.0, 0.1] {
        let g = Groove { under, ..STD };
        let b = bar(&g.drawn(), 30.0);
        let [one_side, other] = g.walls(&b);
        assert_eq!([one_side.len(), other.len()], [1, 1]);
        for (sides, order) in [
            ([one_side.clone(), other.clone()], "as drawn"),
            ([other, one_side], "swapped"),
        ] {
            let what = format!("{under} under the floor, {order}");
            let out = built(
                &b,
                &one(sides, 10.0),
                10.0,
                30.0 * g.fills(10.0),
                1e-9,
                &what,
            );
            assert_eq!(out.made.len(), 1, "{what}");
            assert_eq!(faces(out.body()), faces(&b), "{what}");
        }
    }
}

/// Walls at many angles, floors of many widths and balls from one that just clears the floor to
/// a large one, over a thick bottom and a thin one.
#[test]
fn grooves_of_many_shapes() {
    for degrees in [0.5_f64, 5.0, 20.0, 45.0, 60.0] {
        for half in [0.05, 2.0] {
            let lean = degrees.to_radians();
            for under in [1.0, 60.0] {
                let g = Groove {
                    half,
                    lean,
                    under,
                    wide: 60.0,
                };
                let b = bar(&g.drawn(), 12.0);
                // the ball's lowest point is on the floor at the least radius
                let least = half / fmath::tan(lean) / (1.0 / fmath::sin(lean) - 1.0);
                for r in [1.01 * least, 1.5 * least] {
                    // the contacts stay under the walls' tops
                    if r / fmath::tan(lean) > (20.0 + half / fmath::tan(lean)) / fmath::cos(lean) {
                        continue;
                    }
                    let what = format!("{degrees} degrees, floor {half}, {under} under, r {r}");
                    built(&b, &one(g.walls(&b), r), r, 12.0 * g.fills(r), 1e-7, &what);
                }
            }
        }
    }
}

/// A block's edge chamfered by 1, then a round of radius 2 between its faces: the round the
/// sharp edge gets, the chamfer gone. Also over a strip that leans, and beside a bore that keeps
/// the walls from running on to their edge.
#[test]
fn a_corner_loses_its_chamfer() {
    let sharp = block([0.0; 3], [30.0, 10.0, 40.0]);
    let b = chamfer(&sharp, &[p3(30.0, 10.0, 20.0)], 1.0).unwrap();
    assert_eq!(vol(&b).round(), 11_980.0);
    let sides = [
        over(&b, [[30.0, 0.0], [30.0, 5.0]]),
        over(&b, [[0.0, 10.0], [5.0, 10.0]]),
    ];
    let taken = 40.0 * changed(2.0, PI / 2.0, 0.5);
    let out = built(&b, &one(sides, 2.0), 2.0, -taken, 1e-9, "a chamfer");
    assert!((vol(out.body()) - 11_965.663_706).abs() < 1e-6);
    let round = fillet(&sharp, &[p3(30.0, 10.0, 20.0)], 2.0).unwrap();
    close(vol(out.body()), vol(&round), 1e-12, "as on the sharp edge");
    assert_eq!(faces(out.body()), faces(&round));

    // a corner of 60 degrees, a strip cut off it askew
    let (s, c) = fmath::sin_cos(PI / 3.0);
    let on = |t: f64| [t * c, t * s];
    let drawn = [[1.0, 0.0], [40.0, 0.0], on(40.0), on(1.5)];
    let b = bar(&drawn, 15.0);
    let sides = [
        over(&b, [drawn[0], drawn[1]]),
        over(&b, [drawn[2], drawn[3]]),
    ];
    let taken = 15.0 * changed(4.0, PI / 3.0, 0.5 * 1.5 * s);
    built(&b, &one(sides, 4.0), 4.0, -taken, 1e-9, "a strip askew");
}

/// Several faces between the walls: a floor of three flats, one with rounds at its corners, and
/// a chamfer with a flat beside it.
#[test]
fn several_faces_go_together() {
    let g = STD;
    let mut drawn = g.drawn().to_vec();
    // the floor in three: a shallow trapezoid on it, 0.5 high
    drawn.splice(5..5, [[1.0, 9.5], [-1.0, 9.5]]);
    let (b, shallow) = (bar(&drawn, 30.0), 0.5 * (4.0 + 2.0) / 2.0);
    let sides = [
        over(&b, [drawn[3], drawn[4]]),
        over(&b, [drawn[7], drawn[8]]),
    ];
    let fills = 30.0 * (g.fills(10.0) + shallow);
    let out = built(&b, &one(sides, 10.0), 10.0, fills, 1e-9, "a floor of three");
    assert_eq!(faces(out.body()), faces(&b) - 2);

    let plain = bar(&g.drawn(), 30.0);
    let at = [p3(2.0, 10.0, 15.0), p3(-2.0, 10.0, 15.0)];
    let b = fillet(&plain, &at, 1.0).unwrap();
    let fills = 30.0 * g.fills(10.0) - (vol(&b) - vol(&plain));
    let out = built(
        &b,
        &one(g.walls(&b), 10.0),
        10.0,
        fills,
        1e-9,
        "a round floor",
    );
    assert_eq!(faces(out.body()), faces(&b) - 2);
}

/// A strip off the corner of a block that leans against both of its walls: across the edge, along
/// it, and both. It is `a(z) = 1 + s z` wide on the one wall and `k a(z)` on the other. Where it
/// narrows to nothing, half way up, the round goes on past it along the sharp edge.
#[test]
fn a_strip_that_leans_and_runs_out() {
    let sharp = block([0.0; 3], [30.0, 30.0, 40.0]);
    for (k, s) in [
        (1.0, 0.01),
        (1.5, 0.0),
        (1.5, 0.015),
        (0.6, -0.02),
        (1.0, -0.05),
        (1.5, -0.05),
        (0.7, -0.1),
    ] {
        let what = format!("a strip {k} as wide on the other wall, {s} wider along it");
        let b = cut(&sharp, &beyond([1.0, 0.0, 0.0], [-1.0, -1.0 / k, s]));
        assert_eq!(faces(&b), 7, "{what}");
        // what the strip took: half of a (k a) over the height it reaches
        let up = if s < -0.025 { -1.0 / s } else { 40.0 };
        let took = 0.5 * k * up * (1.0 + s * up + s * s * up * up / 3.0);
        close(vol(&sharp) - vol(&b), took, 1e-9, &what);
        let sides = [
            over(&b, [[5.0, 0.0], [9.0, 0.0]]),
            over(&b, [[0.0, 5.0], [0.0, 9.0]]),
        ];
        for r in [5.0, 9.0] {
            let taken = 40.0 * changed(r, PI / 2.0, 0.0) - took;
            for sides in [sides.clone(), [sides[1].clone(), sides[0].clone()]] {
                let out = built(&b, &one(sides, r), r, -taken, 1e-9, &what);
                assert_eq!(faces(out.body()), 7, "{what}");
            }
        }
    }
}

/// A strip that stops before the round's end, on a flat of its own: at the one end of the corner,
/// at both, in the middle, and twice. The walls share an edge past it, and one round runs over
/// all of it. So too where a groove with a sharp bottom has a floor for a part of its length.
#[test]
fn a_strip_that_stops_before_the_end() {
    let sharp = block([0.0; 3], [30.0, 30.0, 40.0]);
    let v = Groove { half: 0.0, ..STD }.drawn();
    let v = [v[0], v[1], v[2], v[3], v[4], v[6], v[7]];
    let groove = bar(&v, 40.0);
    for stretches in [
        &[[0.0, 20.0]][..],
        &[[25.0, 40.0]],
        &[[10.0, 20.0]],
        &[[0.0, 5.0], [30.0, 40.0]],
        &[[5.0, 10.0], [12.0, 39.0]],
    ] {
        let what = format!("a strip over {stretches:?}");
        let (mut b, mut g) = (sharp.clone(), groove.clone());
        let mut long = 0.0;
        for &[from, to] in stretches {
            let off = polygon(&[[-1.0, -1.0], [2.5, -1.0], [-1.0, 2.5]]);
            b = cut(&b, &extrude_on(&plane_xy(), off, Vec::new(), from, to));
            let floor = polygon(&[
                [0.0, 9.0],
                [2.0, 9.0],
                [2.0, 13.0],
                [-2.0, 13.0],
                [-2.0, 9.0],
            ]);
            g = union(&g, &extrude_on(&plane_xy(), floor, Vec::new(), from, to));
            long += to - from;
        }
        let sides = [
            over(&b, [[5.0, 0.0], [9.0, 0.0]]),
            over(&b, [[0.0, 5.0], [0.0, 9.0]]),
        ];
        let taken = 40.0 * changed(5.0, PI / 2.0, 0.0) - long * 0.5 * 1.5 * 1.5;
        let out = built(&b, &one(sides, 5.0), 5.0, -taken, 1e-9, &what);
        assert_eq!((out.made.len(), faces(out.body())), (1, 7), "{what}");

        // the floor 3 over the bottom, sqrt(3) to each side of the middle there
        let sides = [over(&g, [v[3], v[4]]), over(&g, [v[4], v[5]])];
        let fills = 40.0 * changed(10.0, PI / 3.0, 0.0) - long * 3.0 * 3.0_f64.sqrt();
        let out = built(&g, &one(sides, 10.0), 10.0, fills, 1e-9, &what);
        assert_eq!((out.made.len(), faces(out.body())), (1, 10), "{what}");
    }
    // no strip at all: the edge's own round
    let sides = [
        over(&sharp, [[5.0, 0.0], [9.0, 0.0]]),
        over(&sharp, [[0.0, 5.0], [0.0, 9.0]]),
    ];
    let e = refused(&sharp, &one(sides, 5.0), "a sharp corner");
    assert!(matches!(e, BetweenError::SharedEdge { .. }), "{e:?}");
}

/// Ends that slant or are curved: the round ends on them. A slant changes the length by its rise
/// across the section, which is even about the groove's middle.
#[test]
fn slanting_and_curved_ends() {
    let g = STD;
    let long = bar(&g.drawn(), 60.0);
    for under in [10.0, 1.0] {
        let g = Groove { under, ..g };
        let long = bar(&g.drawn(), 60.0);
        // cut by the plane z = 40 + x / 4: the lengths average 40
        let b = cut(&long, &beyond([0.0, 0.0, 40.0], [-0.25, 0.0, 1.0]));
        let what = format!("a slant, {under} under");
        built(
            &b,
            &one(g.walls(&b), 10.0),
            10.0,
            40.0 * g.fills(10.0),
            1e-9,
            &what,
        );
    }
    // a bore across the end, its seam in several places
    let whole = run(&long, &one(g.walls(&long), 10.0)).unwrap();
    for turn in [0.0, 1.0, 0.5 * PI, 2.5, PI, 4.0, 1.5 * PI, 5.5] {
        let along = Vec3::new(1.0, 0.0, 0.0);
        let turned = Affine::rotation(p3(0.0, 20.0, 60.0), along, turn).unwrap();
        let bore = cylinder([-50.0, 20.0, 60.0], [1.0, 0.0, 0.0], 25.0, 100.0);
        let bore = moved(&bore, &turned);
        let b = cut(&long, &bore);
        let what = format!("a bore across the end turned by {turn}");
        let change = vol(&cut(whole.body(), &bore)) - vol(&b);
        built(&b, &one(g.walls(&b), 10.0), 10.0, change, 1e-8, &what);
    }
    // where the walls cannot run on to their line the filling is made on its own, and only
    // between flat ends
    let thin = Groove { under: 1.0, ..g };
    let bore = cylinder([-50.0, 11.0, 60.0], [1.0, 0.0, 0.0], 25.0, 100.0);
    let b = cut(&bar(&thin.drawn(), 60.0), &bore);
    let e = refused(&b, &one(thin.walls(&b), 10.0), "a bore, a thin floor");
    assert_eq!(e.loci().len(), 1, "{e:?}");
}

/// A groove that ends in the block, walls square to it at both ends, and one crossed by a deeper
/// one, which parts the round in two.
#[test]
fn blind_and_parted_grooves() {
    let g = STD;
    let d = g.drawn();
    let slot = {
        let in_slot = [d[4], d[3], d[6], d[5]];
        extrude_on(&plane_xy(), polygon(&in_slot), Vec::new(), 5.0, 35.0)
    };
    let b = cut(&block([-30.0, 0.0, 0.0], [30.0, 30.0, 50.0]), &slot);
    let out = built(
        &b,
        &one(g.walls(&b), 10.0),
        10.0,
        30.0 * g.fills(10.0),
        1e-9,
        "blind",
    );
    assert_eq!(out.made.len(), 1);

    for under in [10.0, 1.0] {
        let g = Groove { under, ..STD };
        let across = block([-50.0, 0.5, 20.0], [50.0, 90.0, 30.0]);
        let b = cut(&bar(&g.drawn(), 60.0), &across);
        let sides = g.walls(&b);
        assert_eq!(sides.each_ref().map(Vec::len), [2, 2]);
        let what = format!("parted, {under} under");
        let out = built(
            &b,
            &one(sides, 10.0),
            10.0,
            50.0 * g.fills(10.0),
            1e-9,
            &what,
        );
        assert_eq!(out.made.len(), 2, "{what}");
    }
}

/// Walls parted by lines on them are one wall each: named whole they build as before, and one
/// left out is named where the ball needs it.
#[test]
fn walls_in_several_faces() {
    for under in [10.0, 1.0] {
        let g = Groove { under, ..STD };
        let plain = bar(&g.drawn(), 30.0);
        let level = |z: f64| {
            Frame::new(
                p3(0.0, 0.0, z),
                Vec3::new(0.1, 0.0, 1.0),
                Vec3::new(1.0, 0.0, -0.1),
            )
        };
        let flat = |h: f64| {
            Frame::new(
                p3(0.0, h, 0.0),
                Vec3::new(0.0, 1.0, 0.2),
                Vec3::new(1.0, 0.0, 0.0),
            )
        };
        // the contacts are 15 over the walls' line, 11.54 over the floor
        for (planes, needed) in [
            (vec![level(12.0)], true),
            (vec![level(7.0), level(20.0)], true),
            (vec![flat(under + 16.0)], false),
            (vec![flat(under + 5.0)], true),
        ] {
            let mut b = plain.clone();
            for f in &planes {
                let by = Surface::Plane(Plane::new(f.unwrap()));
                let [one_side, other] = g.walls(&b);
                let both: Vec<FaceId> = one_side.into_iter().chain(other).collect();
                b = with_cx(|cx| split_faces(&b, &both, &[Tool::Surface(&by)], cx))
                    .unwrap()
                    .body;
            }
            let [first, second] = g.walls(&b);
            assert_eq!(first.len(), planes.len() + 1);
            let what = format!("{} parts, {under} under", first.len());
            let sides = [first.clone(), second.clone()];
            let out = built(
                &b,
                &one(sides, 10.0),
                10.0,
                30.0 * g.fills(10.0),
                1e-9,
                &what,
            );
            assert_eq!(out.made.len(), 1, "{what}");
            for left_out in &first {
                let rest = first.iter().copied().filter(|f| f != left_out).collect();
                match run(&b, &one([rest, second.clone()], 10.0)) {
                    Err(BetweenError::RunsOn { face, .. } | BetweenError::InTheWay { face }) => {
                        assert_eq!(face, *left_out, "{what}");
                    }
                    Err(e) => panic!("{what}: {e:?}"),
                    Ok(_) => assert!(!needed, "{what}"),
                }
            }
        }
    }
}

/// Two grooves in one block asked in one call, each with its own radius, a point near a round
/// and a groove asked twice.
#[test]
fn several_grooves_at_once() {
    let d = STD.drawn();
    let mut both: Vec<P> = d[..7].iter().map(|p| [p[0] + 40.0, p[1]]).collect();
    both.extend(d[3..].iter().map(|p| [p[0] - 40.0, p[1]]));
    both[0][0] = -70.0;
    let b = bar(&both, 30.0);
    let sides = |b: &Brep, x: f64| {
        [[d[3], d[4]], [d[5], d[6]]].map(|e| over(b, e.map(|p| [p[0] + x, p[1]])))
    };
    let [right, left] = [40.0, -40.0].map(|x| sides(&b, x));
    let mut asks = one(right.clone(), 10.0);
    asks.extend(one(left, 8.0));
    asks[1].near = Some(p3(-40.0, 15.0, 5.0));
    let out = run(&b, &asks).unwrap();
    full_clean(out.body(), "two grooves");
    assert_eq!(
        out.made
            .iter()
            .map(scx_blend::MadeBetween::ask)
            .collect::<Vec<_>>(),
        [0, 1]
    );
    for (m, r) in out.made.iter().zip([10.0, 8.0]) {
        tangent_to_both(out.body(), m, r, "two grooves");
    }
    let fills = 30.0 * (STD.fills(10.0) + STD.fills(8.0));
    close(vol(out.body()) - vol(&b), fills, 1e-9, "two grooves");

    // the same round twice is one, and two sizes are no round
    let turned = [right[1].clone(), right[0].clone()];
    let mut twice = one(right, 10.0);
    twice.extend(one(turned, 9.0));
    let e = refused(&b, &twice, "two sizes");
    assert!(
        matches!(e, BetweenError::AskedTwice { asks: [0, 1] }),
        "{e:?}"
    );
}

/// Where the body stands, and how it is turned, changes nothing.
#[test]
fn a_groove_anywhere() {
    let b = bar(&STD.drawn(), 30.0);
    let sides = STD.walls(&b);
    for (i, axis) in [[1.0, 0.0, 0.0], [0.3, -0.5, 0.8], [0.0, 1.0, 0.01]]
        .iter()
        .enumerate()
    {
        let axis = Vec3::from_array(*axis).normalized().unwrap();
        for far in [0.0, 3_000.0] {
            let turn = Affine::rotation(Point3::ORIGIN, *axis, 0.7 + i as f64).unwrap();
            let map = Affine::translation(Vec3::new(far, -far, 0.5 * far)) * turn;
            let b = moved(&b, &map);
            let what = format!("turned about {axis:?}, {far} away");
            let rel = if far > 0.0 { 1e-6 } else { 1e-9 };
            built(
                &b,
                &one(sides.clone(), 10.0),
                10.0,
                30.0 * STD.fills(10.0),
                rel,
                &what,
            );
        }
    }
}

/// What stands between the walls and does not run from end to end is named, on the floor, in it
/// and beside it, over a thick bottom and a thin one.
#[test]
fn what_is_in_the_way_is_named() {
    for under in [10.0, 1.0] {
        let g = Groove { under, ..STD };
        let plain = bar(&g.drawn(), 30.0);
        let up = [0.0, 1.0, 0.0];
        let hole = cylinder([0.0, -1.0, 15.0], up, 1.0, 40.0);
        let pin = cylinder([0.0, 0.5 * under, 15.0], up, 1.0, 0.5 * under + 2.0);
        let low = block([-1.0, 0.5 * under, 10.0], [1.0, under + 1.0, 20.0]);
        let beside = cylinder([4.0, -1.0, 15.0], up, 1.0, 40.0);
        for (b, what) in [
            (cut(&plain, &hole), "a hole in the floor"),
            (union(&plain, &pin), "a pin on it"),
            (union(&plain, &low), "a block on it"),
            (cut(&plain, &beside), "a hole beside it"),
        ] {
            let e = refused(&b, &one(g.walls(&b), 10.0), what);
            let named = matches!(
                e,
                BetweenError::InTheWay { .. } | BetweenError::WallCut { .. }
            );
            assert!(named, "{what}, {under} under: {e:?}");
            assert_eq!(e.loci().len(), 1, "{what}");
        }
        // a bore in the wall past the contact does not matter
        let past = cylinder([-60.0, under + 18.5, 15.0], [1.0, 0.0, 0.0], 0.7, 120.0);
        let b = cut(&plain, &past);
        let what = format!("a bore past the round, {under} under");
        built(
            &b,
            &one(g.walls(&b), 10.0),
            10.0,
            30.0 * g.fills(10.0),
            1e-9,
            &what,
        );
    }
}

/// A floor that reaches in under a wall is in the way: a round over it would close it off. So is
/// the plate two leaning walls stand on, wider than they are long. Stretches of the walls that do
/// not face each other are no pair.
#[test]
fn walls_that_make_no_groove() {
    let (g, d) = (STD, STD.drawn());
    let mut under = d.to_vec();
    under.splice(
        4..6,
        [
            d[4],
            [5.0, 10.0],
            [5.0, 8.0],
            [-5.0, 8.0],
            [-5.0, 10.0],
            d[5],
        ],
    );
    let b = bar(&under, 30.0);
    let sides = [over(&b, [d[3], d[4]]), over(&b, [d[5], d[6]])];
    let e = refused(&b, &one(sides, 10.0), "a floor in under the walls");
    assert!(matches!(e, BetweenError::InTheWay { .. }), "{e:?}");

    let on_plate = union(
        &block([-60.0, -5.0, -20.0], [60.0, 10.0, 50.0]),
        &bar(&d, 30.0),
    );
    let e = refused(&on_plate, &one(g.walls(&on_plate), 10.0), "on a plate");
    assert!(matches!(e, BetweenError::InTheWay { .. }), "{e:?}");

    let across = block([-50.0, 0.5, 20.0], [50.0, 90.0, 30.0]);
    let b = cut(&bar(&d, 60.0), &across);
    let [a, c] = g.walls(&b);
    let low = |f: &FaceId| b.face(*f).unwrap().bounding_box().unwrap().min().z < 1.0;
    let (first, last): (Vec<_>, Vec<_>) = c.iter().partition(|f| low(f));
    let lower: Vec<FaceId> = a.iter().copied().filter(low).collect();
    // across the floor from a wall lies one the other side does not name
    for (sides, across) in [
        ([lower.clone(), last.clone()], first[0]),
        ([a.clone(), first.clone()], last[0]),
    ] {
        let e = refused(&b, &one(sides, 10.0), "a wall unnamed");
        assert_eq!(e, BetweenError::InTheWay { face: across });
    }
    for sides in [[lower.clone(), c.clone()], [c, lower]] {
        let e = refused(&b, &one(sides, 10.0), "a wall alone");
        let named = matches!(e, BetweenError::Apart | BetweenError::InTheWay { .. });
        assert!(named, "{e:?}");
    }
}

/// A corner's round keeps clear of a bore beside it, or names it.
#[test]
fn a_bore_beside_a_corner() {
    let sharp = block([0.0; 3], [30.0, 10.0, 40.0]);
    let b = chamfer(&sharp, &[p3(30.0, 10.0, 20.0)], 1.0).unwrap();
    // the ball of radius 6 has its centre 6 from both faces and reaches 2.49 in from the corner
    for (off, reached) in [(4.0, false), (2.0, true)] {
        let at = [30.0 - off, 10.0 - off, -1.0];
        let b = cut(&b, &cylinder(at, [0.0, 0.0, 1.0], 0.6, 50.0));
        let sides = [
            over(&b, [[30.0, 0.0], [30.0, 5.0]]),
            over(&b, [[0.0, 10.0], [5.0, 10.0]]),
        ];
        let what = format!("a bore {off} in");
        if reached {
            let e = refused(&b, &one(sides, 6.0), &what);
            assert!(matches!(e, BetweenError::InTheWay { .. }), "{what}: {e:?}");
        } else {
            let taken = 40.0 * changed(6.0, PI / 2.0, 0.5);
            built(&b, &one(sides, 6.0), 6.0, -taken, 1e-9, &what);
        }
    }
}

/// A ball that reaches the floor is too small, one that runs off a wall too large, and the least
/// radius named builds.
#[test]
fn balls_that_do_not_fit() {
    let b = bar(&STD.drawn(), 30.0);
    // the centre 2 r over the walls' line, the ball's lowest point on the floor
    let least = 2.0 * 3.0_f64.sqrt();
    for r in [0.5, 3.0, 3.46] {
        let what = format!("r {r}");
        let e = refused(&b, &one(STD.walls(&b), r), &what);
        assert_eq!(e.kind(), ErrorKind::Refused, "{what}");
        let BetweenError::TooSmall { ask, gap, fits } = e else {
            panic!("{what}: {e:?}");
        };
        assert_eq!(ask, 0);
        assert!((gap.mm() - 4.0).abs() < 1e-3, "{what}: {gap:?}");
        let fits = fits.unwrap().mm();
        assert!(
            fits >= least && fits - least < 1e-2,
            "{what}: {fits} of {least}"
        );
        built(
            &b,
            &one(STD.walls(&b), fits),
            fits,
            30.0 * STD.fills(fits),
            1e-5,
            &what,
        );
    }
    // the walls end 23.46 over their line, 27.09 along them
    for r in [15.65, 40.0, 1e6, 1e300] {
        let e = refused(&b, &one(STD.walls(&b), r), "large");
        assert!(
            matches!(e, BetweenError::TooLarge { ask: 0 }),
            "r {r}: {e:?}"
        );
    }
    built(
        &b,
        &one(STD.walls(&b), 15.6),
        15.6,
        30.0 * STD.fills(15.6),
        1e-9,
        "the largest",
    );
    for r in [0.0, -1.0, 1e-300, f64::NAN, f64::INFINITY] {
        let e = refused(&b, &one(STD.walls(&b), r), "no size");
        assert_eq!(e.kind(), ErrorKind::Refused, "r {r}: {e:?}");
    }
}

/// Corners and grooves drawn by a fixed run of numbers: angles from 1 to 179 degrees, strips cut
/// off askew, and any ball. Each is built with the closed form's volume or is too small or too
/// large.
#[test]
fn corners_and_grooves_at_random() {
    let mut seed = 7_u64;
    let mut next = |lo: f64, hi: f64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        lo + (hi - lo) * ((seed >> 33) as f64 / 2_147_483_648.0)
    };
    let (mut made, mut small, mut large) = (0, 0, 0);
    for n in 0..120 {
        let a = next(0.02, PI - 0.02);
        let (one_wide, other_wide, r) = (next(0.0, 3.0), next(0.0, 3.0), next(0.1, 12.0));
        let under = next(0.05, 5.0);
        let (s, c) = fmath::sin_cos(a);
        let on = |t: f64| [t * c, t * s];
        let start = [[one_wide, 0.0], [25.0, 0.0]];
        let groove = n % 2 == 0;
        let drawn: Vec<P> = if groove {
            let round = [
                [25.0, -under],
                [-70.0, -under],
                [-70.0, 70.0],
                on(60.0),
                on(other_wide),
            ];
            let all: Vec<P> = start.into_iter().chain(round).collect();
            all.into_iter().rev().collect()
        } else {
            start
                .into_iter()
                .chain([on(25.0), on(other_wide)])
                .collect()
        };
        let b = bar(&drawn, 20.0);
        let sides = [over(&b, start), over(&b, [on(20.0), on(21.0)])];
        let what = format!("{n}: angle {a}, strip {one_wide} by {other_wide}, r {r}");
        match run(&b, &one(sides.clone(), r)) {
            Ok(_) => {
                let area = changed(r, a, 0.5 * one_wide * other_wide * s);
                let change = if groove { 20.0 * area } else { -20.0 * area };
                built(&b, &one(sides, r), r, change, 1e-6, &what);
                made += 1;
            }
            Err(BetweenError::TooSmall { .. }) => small += 1,
            Err(BetweenError::TooLarge { .. }) => large += 1,
            Err(e) => panic!("{what}: {e:?}"),
        }
    }
    assert!(
        made > 50 && small > 5 && large > 5,
        "{made} {small} {large}"
    );
}

/// What `run` gives under a budget of `limit` units.
fn within(b: &Brep, asks: &[BetweenAsk], limit: u64) -> Result<BlendedBetween, BetweenError> {
    let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    blend_between(
        b,
        asks,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// A hole or a void under the floor of a groove, clear of the round, stays as it is: the round adds
/// what it adds without it, and the hole is open all the way. The walls run on through all of them.
#[test]
fn what_lies_under_a_groove_stays() {
    for under in [10.0, 3.0] {
        let g = Groove { under, ..STD };
        let plain = bar(&g.drawn(), 30.0);
        // the walls' line is 3.46 under the floor, these 1.5 or 2
        for deep in [1.5, 2.0] {
            let y = under - deep;
            for (tool, along) in [
                (
                    cylinder([-40.0, y, 15.0], [1.0, 0.0, 0.0], 0.9, 80.0),
                    [1.0, 0.0, 0.0],
                ),
                (
                    cylinder([0.0, y, -1.0], [0.0, 0.0, 1.0], 0.9, 40.0),
                    [0.0, 0.0, 1.0],
                ),
                (
                    block([-0.5, y - 0.4, 10.0], [0.5, y + 0.4, 20.0]),
                    [0.0, 0.0, 0.3],
                ),
            ] {
                let b = cut(&plain, &tool);
                let what = format!("{deep} under the floor along {along:?}, {under} thick");
                let [first, second] = g.walls(&b);
                for sides in [[first.clone(), second.clone()], [second, first]] {
                    let fills = 30.0 * g.fills(10.0);
                    let out = built(&b, &one(sides, 10.0), 10.0, fills, 1e-9, &what);
                    assert_eq!(faces(out.body()), faces(&b), "{what}");
                    for i in -14..=14 {
                        let t = f64::from(i);
                        let p = p3(t * along[0], y, 15.0 + t * along[2]);
                        let at =
                            classify_point(out.body(), p, &mut Budget::unlimited(), &Stop::new());
                        let Ok(PointClass::In(region)) = at else {
                            panic!("{what}, {t}: {at:?}");
                        };
                        let region = out.body().region(region).unwrap();
                        assert!(!region.is_solid(), "{what}, {t}: filled");
                    }
                }
            }
        }
    }
}

/// A loose part in what the round fills, and a void or a hole in what it takes off, are in the way:
/// whole in it, out at one end, or through. The first is named also where the floor has rounded
/// corners, which is built the other way. Past the round both stay.
#[test]
fn nothing_is_lost_in_what_goes() {
    let ball = |c: [f64; 3], r: f64| {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let f = Frame::new(p3(c[0], c[1], c[2]), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        with_cx(|cx| scx_make::sphere(&f, mm(r), cx)).unwrap().body
    };
    let up = [0.0, 0.0, 1.0];
    let g = STD;
    let plain = bar(&g.drawn(), 30.0);
    let at = [p3(2.0, 10.0, 15.0), p3(-2.0, 10.0, 15.0)];
    for floor in [plain.clone(), fillet(&plain, &at, 1.0).unwrap()] {
        for (part, what) in [
            (ball([0.0, 13.0, 15.0], 0.8), "a ball"),
            (cylinder([0.0, 13.0, 5.0], up, 0.8, 20.0), "a rod in it"),
            (cylinder([0.0, 13.0, 5.0], up, 0.8, 40.0), "out at the top"),
            (
                cylinder([0.0, 13.0, -15.0], up, 0.8, 40.0),
                "out at the bottom",
            ),
            (cylinder([0.0, 13.0, -15.0], up, 0.8, 80.0), "through"),
        ] {
            let b = union(&floor, &part);
            assert_eq!(shells(&b), 2, "{what}");
            refused(&b, &one(g.walls(&b), 10.0), what);
        }
        let b = union(&plain, &ball([0.0, 20.0, 15.0], 0.8));
        let fills = 30.0 * g.fills(10.0);
        built(
            &b,
            &one(g.walls(&b), 10.0),
            10.0,
            fills,
            1e-9,
            "over the round",
        );
    }
    let sharp = block([0.0; 3], [30.0, 30.0, 40.0]);
    let chamfered = chamfer(&sharp, &[p3(0.0, 0.0, 20.0)], 1.0).unwrap();
    let leaning = cut(&sharp, &beyond([1.0, 0.0, 0.0], [-1.0, -1.0 / 1.5, 0.015]));
    let sides = |b: &Brep| {
        [
            over(b, [[5.0, 0.0], [9.0, 0.0]]),
            over(b, [[0.0, 5.0], [0.0, 9.0]]),
        ]
    };
    for corner in [chamfered, leaning] {
        for (part, what) in [
            (ball([1.05, 1.05, 30.0], 0.15), "a void"),
            (cylinder([1.05, 1.05, 30.0], up, 0.15, 20.0), "a blind hole"),
        ] {
            let b = cut(&corner, &part);
            let e = refused(&b, &one(sides(&b), 5.0), what);
            assert!(matches!(e, BetweenError::InTheWay { .. }), "{what}: {e:?}");
        }
    }
}

/// Walls, floors and ends stored as nets that lie in planes get the round the planes get, built
/// either way, and a wall stays a net. (An end may come out as its plane.) With promotion off a net is no flat wall.
#[test]
fn spline_copies_are_rounded_as_their_planes() {
    let sharp = block([0.0; 3], [30.0, 30.0, 40.0]);
    let corner = |b: &Brep| {
        [
            over(b, [[5.0, 0.0], [9.0, 0.0]]),
            over(b, [[0.0, 5.0], [0.0, 9.0]]),
        ]
    };
    let at = [p3(2.0, 10.0, 15.0), p3(-2.0, 10.0, 15.0)];
    let grooves = [STD, Groove { under: 1.0, ..STD }].map(|g| bar(&g.drawn(), 30.0));
    let soft = fillet(&grooves[0], &at, 1.0).unwrap();
    let chamfered = chamfer(&sharp, &[p3(0.0, 0.0, 20.0)], 1.0).unwrap();
    let leaning = cut(&sharp, &beyond([1.0, 0.0, 0.0], [-1.0, -1.0 / 1.5, 0.015]));
    let thin = Groove { under: 1.0, ..STD };
    for (b, sides, r, what) in [
        (&grooves[0], STD.walls(&grooves[0]), 10.0, "a groove"),
        (&grooves[1], thin.walls(&grooves[1]), 10.0, "a thin one"),
        (&soft, STD.walls(&soft), 10.0, "a rounded floor"),
        (&chamfered, corner(&chamfered), 5.0, "a chamfer"),
        (&leaning, corner(&leaning), 5.0, "a strip that leans"),
    ] {
        let plain = run(b, &one(sides.clone(), r)).unwrap();
        let change = vol(plain.body()) - vol(b);
        let is_flat = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
        let all: Vec<FaceId> = b.faces().filter(is_flat).map(scx_brep::Face::id).collect();
        let walls = sides.concat();
        let rest: Vec<FaceId> = all.iter().copied().filter(|f| !walls.contains(f)).collect();
        for nets in [&all, &walls, &rest, &sides[0], &sides[1]] {
            let what = format!("{what}, {} nets", nets.len());
            let copy = scx_bodyq::nurbs_twin_of(b, nets).unwrap().body;
            let [first, second] = sides.clone();
            for sides in [sides.clone(), [second, first]] {
                let out = built(&copy, &one(sides, r), r, change, 1e-9, &what);
                assert_eq!(faces(out.body()), faces(plain.body()), "{what}");
                for f in nets.iter().filter(|f| walls.contains(f)) {
                    for g in out.done.changes.faces.kept(*f) {
                        let net = matches!(
                            out.body().face(g).map(scx_brep::Face::surface),
                            Some(Surface::Nurbs(_))
                        );
                        assert!(net, "{what}: {f:?} is a net still");
                    }
                }
            }
        }
        let copy = scx_bodyq::nurbs_twin_of(b, &all).unwrap().body;
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let settings = Settings::new().with_geometry_promotion_disabled(true);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        assert!(
            blend_between(&copy, &one(sides, r), &mut cx).is_err(),
            "{what}"
        );
    }
}

/// A stop and a spent budget end it as what they are, wherever they do, built either way: the least
/// grant that builds is found, one unit less is short, and no grant gives another refusal.
#[test]
fn a_stop_and_a_budget_end_a_round_between_flats() {
    let g = STD;
    let plain = bar(&g.drawn(), 30.0);
    let at = [p3(2.0, 10.0, 15.0), p3(-2.0, 10.0, 15.0)];
    let slanted = cut(&plain, &beyond([0.0, 0.0, 20.0], [-0.25, 0.0, 1.0]));
    for b in [plain.clone(), fillet(&plain, &at, 1.0).unwrap(), slanted] {
        let asks = one(g.walls(&b), 10.0);
        let short = |limit: u64| match within(&b, &asks, limit) {
            Ok(_) => false,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                true
            }
        };
        let (mut lo, mut hi) = (0, 1_u64 << 24);
        assert!(short(lo) && !short(hi));
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if short(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        for i in 0..200 {
            assert!(short(lo * i / 200), "{i} of 200 parts of {lo}");
        }
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        stop.set();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = blend_between(&b, &asks, &mut cx).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
        // and one set on the way, from another thread: it ends the operation as a stop, or comes
        // too late
        for i in 0..40 {
            let (stop, mut scratch) = (Stop::new(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = std::thread::scope(|on| {
                on.spawn(|| {
                    std::thread::sleep(std::time::Duration::from_micros(100 * i));
                    stop.set();
                });
                blend_between(&b, &asks, &mut cx)
            });
            if let Err(e) = got {
                assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
            }
        }
    }
    // a ball too small: spent, or the refusal for the size, with a radius only where one was tried
    let asks = one(g.walls(&plain), 2.5);
    let mut seen = [0; 3];
    for i in 0..400 {
        match within(&plain, &asks, 25 * i) {
            Err(BetweenError::TooSmall { fits: None, .. }) => seen[1] += 1,
            Err(BetweenError::TooSmall { fits: Some(r), .. }) => {
                seen[2] += 1;
                run(&plain, &one(g.walls(&plain), r.mm())).unwrap();
            }
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
                seen[0] += 1;
            }
            Ok(_) => panic!("built"),
        }
    }
    assert!(seen.iter().all(|n| *n > 0), "{seen:?}");
}

/// Many deleted faces in the tables of the body, after its own or before them: the round is the
/// same, their slots are paid for, and a grant that ends among them is spent there.
#[test]
fn slots_of_deleted_faces_are_paid_for() {
    let doc = Document::default();
    let plain = bar(&STD.drawn(), 30.0);
    let kinds = [EntityKind::Face, EntityKind::Edge];
    let with = |n: u32, first: bool| {
        let draft = if first {
            let mut draft = Draft::new();
            for kind in kinds {
                draft.skip(kind, n).unwrap();
            }
            draft.append(&plain).unwrap();
            draft
        } else {
            let mut draft = plain.edit();
            for kind in kinds {
                draft.skip(kind, n).unwrap();
            }
            draft
        };
        let b = draft.finish(&doc).unwrap().0;
        assert_eq!(faces(&b), faces(&plain));
        assert!(b.face_slots() >= n as usize + faces(&b));
        b
    };
    let holes = 20_000;
    for first in [false, true] {
        let work = [0, holes, 2 * holes].map(|n| {
            let b = with(n, first);
            let out = run(&b, &one(STD.walls(&b), 10.0)).unwrap();
            close(
                vol(out.body()) - vol(&b),
                30.0 * STD.fills(10.0),
                1e-9,
                "after them",
            );
            out.done.report.work
        });
        let [one_more, two_more] = [work[1] - work[0], work[2] - work[1]];
        assert!(one_more >= u64::from(holes), "{first}: {work:?}");
        assert!(two_more <= one_more + one_more / 10, "{first}: {work:?}");
        let b = with(holes, first);
        let asks = one(STD.walls(&b), 10.0);
        assert!(within(&b, &asks, work[1]).is_ok(), "{first}");
        for limit in [work[0], work[0] + u64::from(holes) / 2, work[1] - 256] {
            let e = within(&b, &asks, limit).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{first}, {limit}: {e:?}");
        }
    }
}

/// A slot of 1 by 1 along the middle of the floor. Where it runs the whole length its sides and bottom
/// are strips between the walls like the floor, and go with it. A shorter one is no strip: it is
/// in the way.
#[test]
fn a_slot_in_the_floor() {
    let (g, r, long) = (STD, 10.0, 30.0);
    let plain = bar(&g.drawn(), long);
    let slot = |from: f64, to: f64| block([-0.5, 9.0, from], [0.5, 11.0, to]);
    let through = cut(&plain, &slot(-1.0, long + 1.0));
    close(vol(&plain) - vol(&through), long, 1e-9, "the slot");
    let asks = one(g.walls(&through), r);
    built(
        &through,
        &asks,
        r,
        long * (g.fills(r) + 1.0),
        1e-9,
        "a slot all along",
    );
    for (from, to) in [(-1.0, 20.0), (5.0, 20.0)] {
        let short = cut(&plain, &slot(from, to));
        let e = refused(&short, &one(g.walls(&short), r), "a short slot");
        assert!(matches!(e, BetweenError::InTheWay { .. }), "{e:?}");
    }
}

/// The work grows with the faces between the walls and with the stretches, no faster.
#[test]
fn the_work_grows_with_the_body() {
    // a floor in `n` flats, sagging in the middle
    let floor = |n: u32| {
        let mut drawn = STD.drawn().to_vec();
        let sag = (1..n).map(|i| {
            let x = 2.0 - 4.0 * f64::from(i) / f64::from(n);
            [x, 10.0 - 0.25 * (4.0 - x * x)]
        });
        drawn.splice(5..5, sag);
        bar(&drawn, 30.0)
    };
    let sides = |b: &Brep| {
        let d = STD.drawn();
        [over(b, [d[3], d[4]]), over(b, [d[5], d[6]])]
    };
    let parted = |n: u32| {
        let mut b = bar(&STD.drawn(), 4.0 * f64::from(n) - 1.0);
        for i in 1..n {
            let z = 4.0 * f64::from(i) - 1.0;
            b = cut(&b, &block([-50.0, 0.5, z], [50.0, 90.0, z + 1.0]));
        }
        b
    };
    let work = |b: &Brep, n: usize| {
        let out = run(b, &one(sides(b), 10.0)).unwrap();
        full_clean(out.body(), "many");
        assert_eq!(out.made.len(), n);
        out.done.report.work as f64
    };
    let [few, many] = [8, 32].map(|n| work(&floor(n), 1));
    assert!(many < 4.0 * few, "{few} {many}");
    let [few, many] = [4_u32, 16].map(|n| work(&parted(n), n as usize));
    assert!(many < 5.0 * few, "{few} {many}");
}
