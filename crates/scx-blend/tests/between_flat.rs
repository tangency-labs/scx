// Written for solidcorex. Apache-2.0.
//! The round between a boss and a flat wall that stands along its axis and shares no edge with
//! it (issue 610).
//!
//! A ball of radius `r` that touches both runs on a line, `r` from the wall and `R + r` from
//! the axis. With the wall `d` from the axis its centre is `y = sqrt((R + r)^2 - (d - r)^2)` to
//! the side, and the filling's half is the trapezoid under the ball's centre less a sector of
//! the boss and one of the ball ([`half`]). [`over_section`] adds up a height over it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BetweenAsk, BetweenError, BlendedBetween, MadeBetween, Size};
use scx_brep::op::Outcome;
use scx_brep::{Brep, Document, FaceId, Located};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use crate::between_lids::{
    ball, beyond, common, moved, nodes, on_ball, plate, post, refused, run, tangent_to_both, walls,
};
use crate::sc::b3::{
    blend, block, chain, chamfer, close, cut, cylinder, extrude_on, faces, fillet, full_clean, mm,
    p2, p3, plane_xy, polygon, round_ask, shells, union, vol,
};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The boss's radius, the flat wall's distance from its axis, and the ball in front and behind.
type Gap = (f64, f64, [f64; 2]);

/// The issue's gap: 8097.864972 cubic mm at height 30.
const STD: Gap = (15.0, 25.0, [10.0, 10.0]);
/// Unequal balls, a small boss and a large ball, a boss as near as the ball is wide.
const OTHERS: [Gap; 3] = [
    (15.0, 25.0, [10.0, 7.0]),
    (6.0, 9.0, [14.0, 9.5]),
    (20.0, 21.0, [3.0, 3.0]),
];

/// The centre of the ball of radius `r` in front of the gap.
fn centre(r_boss: f64, d: f64, r: f64) -> [f64; 2] {
    [
        d - r,
        (fmath::powi(r_boss + r, 2) - fmath::powi(d - r, 2)).sqrt(),
    ]
}

/// The area of the filling on the side of the ball of radius `r`.
fn half(r_boss: f64, d: f64, r: f64) -> f64 {
    let [x, y] = centre(r_boss, d, r);
    let at = fmath::atan2(y, x);
    0.5 * (d + r) * y - 0.5 * r_boss * r_boss * at - 0.5 * r * r * (PI - at)
}

fn area((r_boss, d, balls): Gap) -> f64 {
    balls.iter().map(|&r| half(r_boss, d, r)).sum()
}

/// `f` added up over the filling's section, the boss's axis at the origin and the wall at
/// `x = d`.
fn over_section((r_boss, d, balls): Gap, f: impl Fn(f64, f64) -> f64) -> f64 {
    let nodes = nodes();
    let twice = |g: &dyn Fn(f64, f64) -> f64| -> f64 {
        nodes
            .iter()
            .flat_map(|&[u, wu]| nodes.iter().map(move |&[v, wv]| (u, v, wu * wv)))
            .map(|(u, v, w)| w * g(u, v))
            .sum()
    };
    let mut sum = 0.0;
    for (r, side) in [(balls[0], 1.0), (balls[1], -1.0)] {
        let [x, y] = centre(r_boss, d, r);
        // across at each height, from the line through both centres to the wall
        sum += twice(&|u, v| {
            let from = v * x;
            f(from + u * (d - from), side * v * y) * (d - from) * y
        });
        let at = fmath::atan2(y, x);
        for (cx, cy, radius, from, to) in
            [(0.0, 0.0, r_boss, 0.0, at), (x, y, r, PI + at, 2.0 * PI)]
        {
            sum -= twice(&|u, v| {
                let (rho, t) = (u * radius, from + v * (to - from));
                let (px, py) = (cx + rho * fmath::cos(t), cy + rho * fmath::sin(t));
                f(px, side * py) * rho * radius * (to - from)
            });
        }
    }
    sum
}

/// A boss of radius `r` at the origin and a block whose flat side is `d` from its axis, over
/// the heights `z`.
fn pair((r, d, _): Gap, [boss, wall]: [[f64; 2]; 2]) -> [Brep; 2] {
    [
        post(0.0, r, boss, PI),
        block([d, -50.0, wall[0]], [d + 20.0, 50.0, wall[1]]),
    ]
}

fn stood([a, b]: &[Brep; 2]) -> Brep {
    union(&union(&plate(), a), b)
}

/// The boss and the block joined behind the boss over the heights 12 to 18, with no plate.
fn bowed((r, d, _): Gap, [boss, wall]: &[Brep; 2]) -> Brep {
    let bar = |x: [f64; 2], y: [f64; 2]| block([x[0], y[0], 12.0], [x[1], y[1], 18.0]);
    [
        wall.clone(),
        bar([-r - 10.0, -r + 3.0], [-3.0, 3.0]),
        bar([-r - 10.0, -r - 4.0], [-49.0, 3.0]),
        bar([-r - 10.0, d + 3.0], [-49.0, -43.0]),
    ]
    .iter()
    .fold(boss.clone(), |b, part| union(&b, part))
}

/// The faces of `b` in the plane `x = d` that face the boss.
fn flats(b: &Brep, d: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().x.abs() > 1.0 - 1e-12 && (p.frame().origin().x - d).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The faces of `b` near the plane `x = d` that face the boss, wherever their planes are stored.
fn flats_near(b: &Brep, d: f64) -> Vec<FaceId> {
    let at = |f: &scx_brep::Face<'_>| {
        f.uses()
            .all(|u| (u.edge().start().point().x - d).abs() < 1e-7)
    };
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().x.abs() > 0.5) && at(f)
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn sides(b: &Brep, (r, d, _): Gap) -> [Vec<FaceId>; 2] {
    [walls(b, p3(0.0, 0.0, 0.0), r), flats(b, d)]
}

/// The asks for the gap's rounds, each by a point on its side.
fn asks(b: &Brep, g: Gap) -> Vec<BetweenAsk> {
    [(0, 5.0), (1, -5.0)]
        .map(|(i, y)| BetweenAsk {
            sides: sides(b, g),
            size: Size::Radius(mm(g.2[i])),
            section: Section::Circle,
            near: Some(p3(g.1 - 1.0, y, 3.0)),
        })
        .to_vec()
}

fn one_ask(sides: [Vec<FaceId>; 2], r: f64) -> Vec<BetweenAsk> {
    vec![BetweenAsk {
        sides,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
        near: None,
    }]
}

/// Builds the rounds and checks the body, both rounds and the volume added, within `rel`.
fn built_by(b: &Brep, asks: &[BetweenAsk], added: f64, rel: f64, what: &str) -> BlendedBetween {
    let out = run(b, asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    full_clean(out.body(), what);
    close(vol(out.body()) - vol(b), added, rel, what);
    assert_eq!(shells(out.body()), 1, "{what}");
    assert_eq!(out.made.len(), 2, "{what}");
    for m in &out.made {
        let Size::Radius(r) = asks[m.ask()].size else {
            panic!("{what}");
        };
        tangent_to_both(out.body(), m, r.mm(), what);
        for (f, side) in m.between().iter().zip(&asks[m.ask()].sides) {
            assert!(side.contains(f), "{what}: {f:?}");
        }
    }
    out
}

fn built(b: &Brep, g: Gap, added: f64, rel: f64, what: &str) -> BlendedBetween {
    full_clean(b, &format!("{what}, before"));
    built_by(b, &asks(b, g), added, rel, what)
}

/// The issue's volume and the other gaps', on a plate: the top is one face with the filling's.
#[test]
fn a_boss_beside_a_flat_wall() {
    assert!((30.0 * area(STD) - 8_097.864_972).abs() < 1e-6);
    for g in [STD, OTHERS[0], OTHERS[1], OTHERS[2]] {
        let what = format!("{g:?}");
        close(over_section(g, |_, _| 1.0), area(g), 1e-10, &what);
        let b = stood(&pair(g, [[0.0, 30.0]; 2]));
        let out = built(&b, g, 30.0 * area(g), 1e-9, &what);
        // the wall is now two faces, one on each side of the filling
        assert_eq!(faces(out.body()), faces(&b) + 2 - 1 + 1, "{what}");
        assert_eq!(flats(out.body(), g.1).len(), 2, "{what}");
    }
}

/// One wall higher than the other, and no plate: the filling runs over the heights both have.
#[test]
fn unequal_heights_and_no_plate() {
    for g in [STD, OTHERS[1]] {
        for heights in [[[0.0, 30.0], [0.0, 22.0]], [[0.0, 22.0], [0.0, 30.0]]] {
            let what = format!("{g:?} {heights:?}");
            built(&stood(&pair(g, heights)), g, 22.0 * area(g), 1e-9, &what);
        }
        for (heights, over) in [
            ([[0.0, 30.0], [0.0, 30.0]], 30.0),
            ([[0.0, 30.0], [7.0, 40.0]], 23.0),
            ([[5.0, 40.0], [0.0, 30.0]], 25.0),
            ([[3.0, 25.0], [0.0, 30.0]], 22.0),
        ] {
            let what = format!("{g:?} {heights:?}, no plate");
            built(&bowed(g, &pair(g, heights)), g, over * area(g), 1e-9, &what);
        }
    }
}

/// The sides named the other way round, the boss's seam anywhere, a wall of several faces, and
/// the body turned and moved far off: the same rounds.
#[test]
fn swapped_turned_and_split() {
    let turn = Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for g in [STD, OTHERS[0], OTHERS[1]] {
        let added = 30.0 * area(g);
        let start = stood(&pair(g, [[0.0, 30.0]; 2]));
        for far in [0.0, 1e3, 2e4] {
            let what = format!("{g:?} {far} off");
            let shift = Affine::translation(Vec3::new(far, -2.0 * far, 1.5 * far));
            let mut asks = asks(&start, g);
            for a in &mut asks {
                a.near = a.near.map(|p| shift.apply(turn.apply(p)));
            }
            let b = moved(&moved(&start, &turn), &shift);
            let there = built_by(&b, &asks, added, 1e-7, &what);
            assert_eq!(there.made[0].ask(), 0, "{what}: in front first");
            for a in &mut asks {
                a.sides.reverse();
            }
            let back = built_by(&b, &asks, added, 1e-7, &format!("{what}, swapped"));
            assert_eq!(back.made[0].ask(), 1, "{what}: the other is in front now");
            assert_eq!(faces(there.body()), faces(back.body()), "{what}");
        }
    }
    let contact = fmath::atan2(20.0, 15.0);
    for seam in [0.0, 0.4, contact, -contact, 2.0] {
        let [_, wall] = pair(STD, [[0.0, 30.0]; 2]);
        let b = stood(&[post(0.0, 15.0, [0.0, 30.0], seam), wall]);
        built(&b, STD, 30.0 * area(STD), 1e-9, &format!("seam at {seam}"));
    }
    // a wall drawn as three pieces of one line, parted within the filling and at its middle
    let drawn = [
        [25.0, -50.0],
        [45.0, -50.0],
        [45.0, 50.0],
        [25.0, 50.0],
        [25.0, 12.0],
        [25.0, 0.0],
    ];
    let wall = extrude_on(&plane_xy(), polygon(&drawn), Vec::new(), 0.0, 30.0);
    let b = stood(&[post(0.0, 15.0, [0.0, 30.0], 1.0), wall]);
    let split = flats(&b, 25.0);
    built(&b, STD, 30.0 * area(STD), 1e-9, "a wall in pieces");
    assert_eq!(split.len(), 3);
    let [boss, _] = sides(&b, STD);
    let e = refused(&b, &one_ask([boss, split[..1].to_vec()], 10.0), "one piece");
    let BetweenError::RunsOn { face, .. } = e else {
        panic!("{e:?}");
    };
    assert!(split[1..].contains(&face), "{e:?}");
}

/// The least radius is `(d - R) / (1 + sqrt(2 R / (R + d)))`, where the two balls meet on the
/// line from the axis to the wall: below it a refusal names a radius that builds, above it the
/// round is built.
#[test]
fn the_ball_must_leave_material_beside_a_flat_wall() {
    let b = stood(&pair(STD, [[0.0, 30.0]; 2]));
    let least = 10.0 / (1.0 + (30.0_f64 / 40.0).sqrt());
    let [boss, flat] = sides(&b, STD);
    for sides in [[boss.clone(), flat.clone()], [flat, boss]] {
        for r in [0.1, 3.0, 5.0] {
            let e = refused(&b, &one_ask(sides.clone(), r), "too small");
            let BetweenError::TooSmall { gap, fits, .. } = e else {
                panic!("{r}: {e:?}");
            };
            assert!((gap.mm() - 10.0).abs() < 1e-12);
            let fits = fits.unwrap().mm();
            assert!(fits > least && fits < least * 1.011, "{fits}");
        }
        for r in [5.0 + 1e-6, 5.2, least] {
            let e = refused(&b, &one_ask(sides.clone(), r), "rolls through");
            let BetweenError::RollsThrough { fits, .. } = e else {
                panic!("{r}: {e:?}");
            };
            let fits = fits.unwrap().mm();
            assert!(fits > least && fits < least * 1.011, "{fits}");
        }
        for r in [least + 1e-3, 5.4, 12.0, 25.0] {
            let added = 60.0 * half(15.0, 25.0, r);
            built_by(&b, &one_ask(sides.clone(), r), added, 1e-8, &format!("{r}"));
        }
    }
}

/// Bosses, distances and balls of many sizes: built with the closed form's volume or refused
/// by name.
#[test]
fn every_size_beside_a_flat_wall() {
    let mut made = 0;
    for r_boss in [1.0, 6.0, 25.0] {
        for gap in [0.5, 4.0, 15.0] {
            let d = r_boss + gap;
            let [boss, _] = pair((r_boss, d, [0.0; 2]), [[0.0, 5.0]; 2]);
            let b = stood(&[boss, block([d, -55.0, 0.0], [d + 9.0, 55.0, 6.0])]);
            for r in [0.3, 2.0, 11.0, 40.0, 400.0] {
                let what = format!("R{r_boss} gap {gap} ball {r}");
                let least = gap / (1.0 + (2.0 * r_boss / (r_boss + d)).sqrt());
                match run(&b, &one_ask(sides(&b, (r_boss, d, [r; 2])), r)) {
                    Ok(out) => {
                        assert!(r > least, "{what}");
                        full_clean(out.body(), &what);
                        let added = 10.0 * half(r_boss, d, r);
                        close(vol(out.body()) - vol(&b), added, 1e-7, &what);
                        made += 1;
                    }
                    Err(BetweenError::TooSmall { .. } | BetweenError::RollsThrough { .. }) => {
                        assert!(r <= least, "{what}: {least}");
                    }
                    // the ball touches the wall's plane past the end of the wall
                    Err(BetweenError::WallCut { edge }) => {
                        assert!(centre(r_boss, d, r)[1] > 55.0, "{what}");
                        assert!(b.edge(edge).is_some(), "{what}");
                    }
                    Err(e) => panic!("{what}: {e:?}"),
                }
            }
        }
    }
    assert!(made >= 20, "{made}");
}

/// The wall must reach as far along as the ball touches it: 20 mm to each side here.
#[test]
fn a_wall_that_stops_before_the_ball_is_refused() {
    let wall = |lo: f64, hi: f64| {
        let [boss, _] = pair(STD, [[0.0, 30.0]; 2]);
        stood(&[boss, block([25.0, lo, 0.0], [45.0, hi, 30.0])])
    };
    for (lo, hi) in [(-50.0, 19.0), (-12.0, 50.0), (-5.0, 5.0), (3.0, 50.0)] {
        let what = format!("{lo} to {hi}");
        let b = wall(lo, hi);
        let e = refused(&b, &asks(&b, STD), &what);
        let BetweenError::WallCut { edge } = e else {
            panic!("{what}: {e:?}");
        };
        let y = b.edge(edge).unwrap().start().point().y;
        assert!((y - lo).abs().min((y - hi).abs()) < 1e-9, "{what}: {y}");
    }
    built(
        &wall(-20.01, 20.01),
        STD,
        30.0 * area(STD),
        1e-9,
        "just wide enough",
    );
    // something on the wall, and a hole through it, where the filling would lie
    let b = stood(&pair(STD, [[0.0, 30.0]; 2]));
    let rib = union(&b, &block([24.0, 4.0, 0.0], [26.0, 6.0, 20.0]));
    let hole = cut(&b, &cylinder([10.0, 0.0, 15.0], [1.0, 0.0, 0.0], 4.0, 50.0));
    let large = cut(
        &b,
        &cylinder([24.0, 0.0, 15.0], [1.0, 0.0, 0.0], 14.0, 50.0),
    );
    let slot = cut(&b, &block([24.0, -60.0, 10.0], [27.0, 60.0, 14.0]));
    for (what, b) in [
        ("a rib", rib),
        ("a hole", hole),
        ("a large hole", large),
        ("a slot", slot),
    ] {
        let e = refused(&b, &asks(&b, STD), what);
        assert!(!e.loci().is_empty(), "{what}: {e:?}");
        let named = matches!(
            e,
            BetweenError::WallCut { .. }
                | BetweenError::InTheWay { .. }
                | BetweenError::EndNotSquare { .. }
        );
        assert!(named, "{what}: {e:?}");
    }
}

/// What is no such pair of walls stays refused by name: two flat walls, a groove whose floor
/// one round would swallow, a plane that leans to the axis or lies square to it, a bore, a
/// wall that faces away from the boss, and walls that cross.
#[test]
fn other_flat_walls_are_refused() {
    let wall_of = |e: BetweenError, what: &str| {
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{what}");
        let BetweenError::Wall { face } = e else {
            panic!("{what}: {e:?}");
        };
        face
    };
    let two = union(
        &union(&plate(), &block([0.0, -40.0, 0.0], [10.0, 40.0, 30.0])),
        &block([20.0, -40.0, 0.0], [30.0, 40.0, 30.0]),
    );
    let (one, other) = (flats(&two, 10.0), flats(&two, 20.0));
    let e = refused(&two, &one_ask([one.clone(), other], 5.0), "two flats");
    assert_eq!(wall_of(e, "two flats"), one[0]);

    // a groove with a floor 4 wide and walls 30 degrees off upright, the ball on both walls
    let (floor, up) = (2.0, 20.0 * fmath::tan(PI / 6.0));
    let drawn = [
        [-30.0, 0.0],
        [30.0, 0.0],
        [30.0, 30.0],
        [floor + up, 30.0],
        [floor, 10.0],
        [-floor, 10.0],
        [-floor - up, 30.0],
        [-30.0, 30.0],
    ];
    let groove = extrude_on(&plane_xy(), polygon(&drawn), Vec::new(), 0.0, 30.0);
    let leaning: Vec<FaceId> = groove
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p) if (p.frame().z().y.abs() - 0.5).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    let e = refused(
        &groove,
        &one_ask([vec![leaning[0]], vec![leaning[1]]], 10.0),
        "a groove",
    );
    assert_eq!(wall_of(e, "a groove"), leaning[0]);

    let b = stood(&pair(STD, [[0.0, 30.0]; 2]));
    let [boss, flat] = sides(&b, STD);
    let top = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5))
        .unwrap()
        .id();
    let e = refused(&b, &one_ask([boss.clone(), vec![top]], 10.0), "a top");
    assert_eq!(wall_of(e, "a top"), top);
    for lean in [1e-6, 0.1] {
        let tilt = Affine::rotation(p3(25.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), lean).unwrap();
        let slab = moved(&block([25.0, -50.0, -5.0], [45.0, 50.0, 30.0]), &tilt);
        let b = stood(&[post(0.0, 15.0, [0.0, 30.0], PI), slab]);
        let leans = b
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().x.abs() > 0.9
                    && (p.frame().origin() - p3(25.0, 0.0, 0.0)).dot(p.frame().z().into()).abs() < 1e-9)
            })
            .unwrap()
            .id();
        let boss = walls(&b, p3(0.0, 0.0, 0.0), 15.0);
        let e = refused(&b, &one_ask([boss, vec![leans]], 10.0), "a leaning wall");
        assert_eq!(wall_of(e, "a leaning wall"), leans);
    }
    let bored = cut(&b, &cylinder([-40.0, 0.0, -20.0], UP, 5.0, 40.0));
    let bore = walls(&bored, p3(-40.0, 0.0, 0.0), 5.0);
    let e = refused(
        &bored,
        &one_ask([flats(&bored, 25.0), bore.clone()], 10.0),
        "a bore",
    );
    assert_eq!(wall_of(e, "a bore"), bore[0]);

    let back = flats(&b, 45.0);
    let e = refused(&b, &one_ask([boss.clone(), back], 10.0), "the far side");
    assert_eq!(e, BetweenError::NoBall);
    let mut mixed = flat;
    mixed.extend(walls(&b, p3(0.0, 0.0, 0.0), 15.0));
    let e = refused(&b, &one_ask([mixed, vec![top]], 10.0), "mixed");
    assert!(matches!(e, BetweenError::SeveralWalls { .. }), "{e:?}");

    let near = stood(&pair((15.0, 12.0, [10.0; 2]), [[0.0, 30.0]; 2]));
    let e = refused(
        &near,
        &one_ask(sides(&near, (15.0, 12.0, [10.0; 2])), 10.0),
        "walls that meet",
    );
    assert!(matches!(e, BetweenError::SharedEdge { .. }), "{e:?}");
    let loose = union(
        &post(0.0, 15.0, [0.0, 30.0], PI),
        &block([25.0, -50.0, 0.0], [45.0, 50.0, 30.0]),
    );
    let e = refused(&loose, &asks(&loose, STD), "two solids");
    assert_eq!(e, BetweenError::TwoSolids);
}

/// Another face in the filling, and a floor that does not carry it, are named.
#[test]
fn what_is_in_the_way_beside_a_flat_wall() {
    let b = stood(&pair(STD, [[0.0, 30.0]; 2]));
    for (what, thing) in [
        ("a post", cylinder([20.0, 1.0, 0.0], UP, 1.0, 12.0)),
        ("a post through", cylinder([20.0, 1.0, 0.0], UP, 1.0, 45.0)),
        (
            "a post at the wall",
            cylinder([22.0, 14.0, 0.0], UP, 1.0, 12.0),
        ),
    ] {
        let b = union(&b, &thing);
        let e = refused(&b, &asks(&b, STD), what);
        assert!(matches!(e, BetweenError::InTheWay { .. }), "{what}: {e:?}");
    }
    let hole = cut(&b, &cylinder([20.0, 1.0, -20.0], UP, 2.0, 25.0));
    let e = refused(&hole, &asks(&hole, STD), "a hole");
    assert!(matches!(e, BetweenError::NoFloor { .. }), "{e:?}");
    let clear = union(&b, &cylinder([10.0, 25.0, 0.0], UP, 1.0, 12.0));
    built(&clear, STD, 30.0 * area(STD), 1e-9, "a post beside it");
}

/// Ends that slant or curve, and rims rounded or chamfered first, beside a flat wall.
#[test]
fn ends_beside_a_flat_wall() {
    let tall = |g: Gap| pair(g, [[0.0, 90.0]; 2]);
    for g in [STD, OTHERS[1]] {
        for slope in [
            [0.0, 0.2],
            [0.2, 0.0],
            [-0.2, 0.0],
            [0.0, 1e-6],
            [1e-6, 0.0],
            [0.3, -0.2],
        ] {
            let what = format!("{g:?} {slope:?}");
            let cap = beyond(30.0, slope, true);
            let b = stood(&tall(g).map(|p| cut(&p, &cap)));
            let added = over_section(g, |x, y| 30.0 + slope[0] * x + slope[1] * y);
            built(&b, g, added, 1e-9, &what);
        }
        // the boss slants and the wall goes on past it, and the other way about
        let cap = beyond(30.0, [0.1, 0.15], true);
        let added = over_section(g, |x, y| 30.0 + 0.1 * x + 0.15 * y);
        let [boss, wall] = tall(g);
        for (what, two) in [
            ("the boss slants", [cut(&boss, &cap), wall.clone()]),
            ("the wall slants", [boss.clone(), cut(&wall, &cap)]),
        ] {
            built(&stood(&two), g, added, 1e-9, what);
        }
    }
    let dome = [15.0, 3.0, -40.0];
    let globe = ball(dome, 90.0, [0.0, 1.0, 0.0]);
    let b = stood(&tall(STD).map(|p| common(&p, &globe)));
    let added = over_section(STD, on_ball(dome, 90.0, true));
    built_by(&b, &asks(&b, STD), added, 1e-8, "a ball over both");
}

/// Rims rounded or chamfered first, on the boss, the block or both.
#[test]
fn rims_beside_a_flat_wall() {
    let b = stood(&pair(STD, [[0.0, 30.0]; 2]));
    let (boss, wall) = (p3(0.0, 15.0, 30.0), p3(25.0, 0.0, 30.0));
    for (what, b, over) in [
        ("both rounded", fillet(&b, &[boss, wall], 2.0), 28.0),
        ("both chamfered", chamfer(&b, &[boss, wall], 2.0), 28.0),
        ("the wall's rounded", fillet(&b, &[wall], 3.0), 27.0),
        ("the wall's chamfered", chamfer(&b, &[wall], 1.5), 28.5),
        ("the boss's rounded", fillet(&b, &[boss], 2.0), 28.0),
    ] {
        built(&b.unwrap(), STD, over * area(STD), 1e-9, what);
    }
    let foot = fillet(&b, &[p3(25.0, 0.0, 0.0)], 2.0).unwrap();
    let e = refused(&foot, &asks(&foot, STD), "a rounded foot");
    assert!(matches!(e, BetweenError::EndNotSquare { .. }), "{e:?}");
}

/// A boss with flat sides and round ends beside a round one: an ordinary round goes on along
/// the rim of the joined top and along the foot, through both new rounds.
#[test]
fn a_later_round_beside_a_flat_wall() {
    let long = {
        let (a, b) = (p2(35.0, -40.0), p2(35.0, 40.0));
        let arc = |c, s, e| scx_planar::Segment::arc(c, s, e, scx_num::frame::Sense::Forward);
        let drawn = vec![
            arc(a, p2(25.0, -40.0), p2(45.0, -40.0)),
            scx_planar::Segment::line(p2(45.0, -40.0), p2(45.0, 40.0)),
            arc(b, p2(45.0, 40.0), p2(25.0, 40.0)),
            scx_planar::Segment::line(p2(25.0, 40.0), p2(25.0, -40.0)),
        ];
        extrude_on(&plane_xy(), drawn, Vec::new(), 0.0, 30.0)
    };
    let b = stood(&[post(0.0, 15.0, [0.0, 30.0], PI), long]);
    let out = built(&b, STD, 30.0 * area(STD), 1e-9, "a long boss");
    // the ball's centre is (15, 20): it turns pi - at, the round boss 2 pi - 2 at
    let at = fmath::atan2(20.0, 15.0);
    let straight = 80.0 + (80.0 - 40.0);
    let rim = straight + 2.0 * PI * 10.0 + 15.0 * (2.0 * PI - 2.0 * at) + 20.0 * (PI - at);
    let off = 2.0 * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    for (z, foot) in [(30.0, false), (0.0, true)] {
        let what = format!("the round at {z}");
        let edges = chain(out.body(), &[p3(45.0, 0.0, z)]);
        let later = blend(out.body(), &[round_ask(edges, 2.0)]).unwrap();
        full_clean(&later, &what);
        let turn = if foot { 2.0 * PI } else { -2.0 * PI };
        let want = (1.0 - PI / 4.0) * 4.0 * (rim + turn * off);
        let change = vol(&later) - vol(out.body());
        close(change.abs(), want, 1e-9, &what);
        assert_eq!(change > 0.0, foot, "{what}");
    }
}

/// A boss between two flat walls: both gaps in one call.
#[test]
fn a_boss_between_two_flat_walls() {
    let b = union(
        &stood(&pair(STD, [[0.0, 30.0]; 2])),
        &block([-45.0, -50.0, 0.0], [-25.0, 50.0, 30.0]),
    );
    let boss = walls(&b, Point3::new(0.0, 0.0, 0.0), 15.0);
    let ask = |d: f64, r: f64| one_ask([boss.clone(), flats(&b, d)], r).remove(0);
    let out = run(&b, &[ask(25.0, 10.0), ask(-25.0, 8.0)]).unwrap();
    full_clean(out.body(), "two walls");
    let added = 60.0 * (half(15.0, 25.0, 10.0) + half(15.0, 25.0, 8.0));
    close(vol(out.body()) - vol(&b), added, 1e-9, "two walls");
    assert_eq!(
        out.made.iter().map(MadeBetween::ask).collect::<Vec<_>>(),
        [0, 0, 1, 1]
    );
    // so large that they meet on the boss
    let e = refused(
        &b,
        &[ask(25.0, 60.0), ask(-25.0, 60.0)],
        "too large for both",
    );
    assert!(!e.to_string().is_empty(), "{e:?}");
}

/// A flat wall that touches the boss, within eight zones apart or crossing, is refused by name;
/// one that stands off by more is filled. Either side may be named first, and no wall is
/// filled wrong between the two.
#[test]
fn a_flat_wall_that_touches_the_boss_is_refused() {
    for r in [15.0, 3.0] {
        for off in [-1e-3, -7e-5, 0.0, 7e-5, 1.2e-4, 3e-4, 1e-3, 1e-2] {
            let g = (r, r + off, [4.0, 4.0]);
            let what = format!("R {r}, {off} apart");
            let b = stood(&pair(g, [[0.0, 30.0]; 2]));
            let asked = one_ask(sides(&b, g), 4.0);
            let mut turned = asked.clone();
            turned[0].sides.reverse();
            for asked in [asked, turned] {
                if off > 8e-5 {
                    built_by(&b, &asked, 30.0 * area(g), 1e-6, &what);
                    continue;
                }
                let e = refused(&b, &asked, &what);
                assert!(
                    matches!(
                        e,
                        BetweenError::WallsCross | BetweenError::SharedEdge { .. }
                    ),
                    "{what}: {e:?}"
                );
            }
        }
    }
}

/// The side a point is on is read from the axis and the flat wall as they are stored: far along
/// the axis, for either side first, and refused within a zone of the plane between the rounds.
#[test]
fn a_point_near_the_middle_tells_the_side_beside_a_flat_wall() {
    let g = (15.0, 25.0, [10.0, 8.0]);
    let b = stood(&pair(g, [[0.0, 30.0]; 2]));
    for swap in [false, true] {
        for (y, told) in [(2e-5, true), (5e-6, false), (0.0, false)] {
            for z in [3.0, 1e6] {
                let mut asked = asks(&b, g);
                for (a, y) in asked.iter_mut().zip([y, -y]) {
                    a.near = Some(p3(20.0, y, z));
                    if swap {
                        a.sides.reverse();
                    }
                }
                let what = format!("{y} {z} {swap}");
                if told {
                    let out = built_by(&b, &asked, 30.0 * area(g), 1e-9, &what);
                    assert_eq!(out.made[0].ask(), usize::from(swap), "{what}");
                } else {
                    let e = refused(&b, &asked, &what);
                    assert!(matches!(e, BetweenError::NearBoth { .. }), "{e:?}");
                }
            }
        }
    }
}

/// `b` with the flat wall `x = d` stored as the plane `x = d + z lean`, its origin `h` up on it.
/// Over the wall's height that is no more than 2e-9 from its edges.
fn restated(b: &Brep, d: f64, lean: f64, h: f64) -> Brep {
    let wall = *flats(b, d).first().unwrap();
    let doc = Document::default();
    let mut draft = b.edit();
    let face = b.face(wall).unwrap();
    let Surface::Plane(was) = face.surface() else {
        panic!("a flat wall is a plane")
    };
    let normal = Vec3::new(1.0, 0.0, -lean) * was.frame().z().x.signum();
    let at = p3(d + lean * h, 0.0, h);
    let frame = Frame::new(at, normal, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let surface = Surface::Plane(Plane::new(frame));
    let loops: Vec<Vec<_>> = face
        .loops()
        .map(|l| l.uses().map(|u| (u.edge().id(), u.sense())).collect())
        .collect();
    let loops = draft.exact_loops(&surface, &loops, &doc).unwrap();
    let record = draft.face_mut(wall).unwrap();
    record.surface = surface;
    record.loops = loops;
    record.made_over = None;
    draft.finish(&doc).unwrap().0
}

/// A flat wall that leans by 2^-34, 1.75e-9 over its height, or not at all: where on itself its
/// plane is stored moves neither the rounds nor the line at which walls touch. Read across the
/// axis alone, an origin 2^21 up or down moved the wall by twelve zones: a gap of twelve was
/// refused as a touch, and a touch of six passed for a gap.
#[test]
fn where_a_flat_wall_s_plane_is_stored_does_not_move_it() {
    let (lean, far) = (1.0 / 17_179_869_184.0, 2_097_152.0);
    for (g, touches) in [
        ((15.0, 15.0 + 1.0 / 8192.0, [3.0, 3.0]), false),
        (STD, false),
        ((15.0, 15.0 + 1.0 / 16_384.0, [3.0, 3.0]), true),
    ] {
        let b = stood(&pair(g, [[0.0, 30.0]; 2]));
        for (lean, h) in [(lean, 0.0), (lean, far), (lean, -far), (0.0, far)] {
            let what = format!("{g:?}, leaning {lean}, stored at {h}");
            let b = restated(&b, g.1, lean, h);
            full_clean(&b, &what);
            let sides = [walls(&b, p3(0.0, 0.0, 0.0), g.0), flats_near(&b, g.1)];
            let mut asked = one_ask(sides, g.2[0]);
            for order in ["boss first", "wall first"] {
                let what = format!("{what}, {order}");
                if touches {
                    let e = refused(&b, &asked, &what);
                    assert!(matches!(e, BetweenError::WallsCross), "{what}: {e:?}");
                } else {
                    built_by(&b, &asked, 30.0 * area(g), 1e-8, &what);
                }
                asked[0].sides.reverse();
            }
        }
    }
}
