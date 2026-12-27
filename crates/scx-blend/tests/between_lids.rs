// Written for solidcorex. Apache-2.0.
//! The round between two faces that share no edge (issue 610) where the walls do not end square
//! to their axes: on a slanting plane, a ball, a cone, a cylinder across, or on a rim that was
//! rounded or chamfered first.
//!
//! The rounds are the ones of straight ends, so the filling's volume is its height over its
//! section, integrated: [`over_section`] adds the height up over the triangle of the three
//! centres on each side and takes away the sectors of both walls and of the ball. A plane's
//! height over a section that is symmetric about its middle is the height there times the area,
//! which the tests check by the closed form too.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BetweenAsk, BetweenError, BlendedBetween, MadeBetween, MadeBlend, Size, blend_between,
};
use scx_bodyq::{Tangency, tangent_all_along};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::b3::{
    blend, block, chain, chamfer, close, cut, cylinder, extrude_on, faces, fillet, frame,
    full_clean, mm, op, p3, polygon, round_ask, shells, union, vol, with_cx,
};

/// Radii of the walls, distance of their axes, ball in front and behind.
pub type Gap = ([f64; 2], f64, [f64; 2]);

/// The issue's gap, whose section measures 124.965457 square mm.
pub const STD: Gap = ([15.0, 15.0], 40.0, [10.0, 10.0]);
/// Two other gaps, one of unequal rounds and one of unequal walls.
const OTHERS: [Gap; 2] = [
    ([15.0, 15.0], 40.0, [10.0, 8.0]),
    ([15.0, 10.0], 35.0, [10.0, 10.0]),
];

/// The nodes and weights of Gauss's rule of five points on `[0, 1]`, over eight equal parts.
pub fn nodes() -> Vec<[f64; 2]> {
    let (a, b) = (
        (5.0 - 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0,
        (5.0 + 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0,
    );
    let (u, v) = (
        (322.0 + 13.0 * 70.0_f64.sqrt()) / 900.0,
        (322.0 - 13.0 * 70.0_f64.sqrt()) / 900.0,
    );
    let five = [[-b, v], [-a, u], [0.0, 128.0 / 225.0], [a, u], [b, v]];
    (0..8)
        .flat_map(|i| five.map(|[x, w]| [(f64::from(i) + (x + 1.0) / 2.0) / 8.0, w / 16.0]))
        .collect()
}

/// `f` added up over the filling's section, the first wall's axis at the origin and the
/// second's at `(d, 0)`.
pub fn over_section(([a, b], d, balls): Gap, f: impl Fn(f64, f64) -> f64) -> f64 {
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
        let x = (fmath::powi(a + r, 2) - fmath::powi(b + r, 2) + d * d) / (2.0 * d);
        let y = (fmath::powi(a + r, 2) - x * x).sqrt();
        // the triangle, from the first centre out
        sum += twice(&|u, v| f(u * (d + v * (x - d)), side * u * v * y) * u * d * y);
        // the sectors, each from the one side of the triangle to the other
        let (at_a, at_b) = (fmath::atan2(y, x), fmath::atan2(y, d - x));
        for (cx, cy, radius, from, to) in [
            (0.0, 0.0, a, 0.0, at_a),
            (d, 0.0, b, PI - at_b, PI),
            (x, y, r, PI + at_a, 2.0 * PI - at_b),
        ] {
            sum -= twice(&|u, v| {
                let (rho, t) = (u * radius, from + v * (to - from));
                let (px, py) = (cx + rho * fmath::cos(t), cy + rho * fmath::sin(t));
                f(px, side * py) * rho * radius * (to - from)
            });
        }
    }
    sum
}

pub fn area(g: Gap) -> f64 {
    over_section(g, |_, _| 1.0)
}

/// A post of radius `r` over `z` about the vertical line through `(x, 0)`, its seam turned
/// `seam` past the x axis.
pub fn post(x: f64, r: f64, [lo, hi]: [f64; 2], seam: f64) -> Brep {
    let way = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
    let f = frame(p3(x, 0.0, lo), Vec3::new(0.0, 0.0, 1.0), way);
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(hi - lo), cx))
        .unwrap()
        .body
}

/// The two posts of a gap over `z`, their seams on the far sides.
pub fn posts(([a, b], d, _): Gap, z: [f64; 2]) -> [Brep; 2] {
    [post(0.0, a, z, PI), post(d, b, z, 0.0)]
}

/// A plate with its top at z = 0.
pub fn plate() -> Brep {
    block([-60.0, -60.0, -10.0], [100.0, 60.0, 0.0])
}

/// The posts on the plate.
pub fn stood([a, b]: &[Brep; 2]) -> Brep {
    union(&union(&plate(), a), b)
}

/// The posts joined round their far sides over the heights 12 to 18, with no plate.
fn bowed(([a, b], d, _): Gap, [one, two]: &[Brep; 2]) -> Brep {
    let (left, right) = (-a, d + b);
    let bar = |x: [f64; 2], y: [f64; 2]| block([x[0], y[0], 12.0], [x[1], y[1], 18.0]);
    [
        two.clone(),
        bar([left - 10.0, left + 3.0], [-3.0, 3.0]),
        bar([left - 10.0, left - 4.0], [-60.0, 3.0]),
        bar([left - 10.0, right + 10.0], [-60.0, -54.0]),
        bar([right + 4.0, right + 10.0], [-60.0, 3.0]),
        bar([right - 3.0, right + 10.0], [-3.0, 3.0]),
    ]
    .iter()
    .fold(one.clone(), |b, part| union(&b, part))
}

/// What lies above the plane `z = at + slope . (x, y)`, or below it.
pub fn beyond(at: f64, [sx, sy]: [f64; 2], above: bool) -> Brep {
    let up = if above { 1.0 } else { -1.0 };
    let z = Vec3::new(-sx * up, -sy * up, up);
    let f = frame(p3(0.0, 0.0, at), z, Vec3::new(0.0, up, sy * up));
    let half = 300.0;
    let square = polygon(&[[-half, -half], [half, -half], [half, half], [-half, half]]);
    extrude_on(&f, square, Vec::new(), 0.0, 200.0)
}

pub fn ball(at: [f64; 3], r: f64, pole: [f64; 3]) -> Brep {
    let z = Vec3::new(pole[0], pole[1], pole[2]);
    let x = if pole[0].abs() < 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let f = frame(p3(at[0], at[1], at[2]), z, x);
    with_cx(|cx| scx_make::sphere(&f, mm(r), cx)).unwrap().body
}

pub fn common(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Intersect)
}

/// The cylinder faces of radius `r` whose axis runs through `p`.
pub fn walls(b: &Brep, p: Point3, r: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            let Surface::Cylinder(c) = f.surface() else {
                return false;
            };
            let off = (p - c.frame().origin()).cross(c.frame().z().into());
            off.length() < 1e-6 && (c.radius().mm() - r).abs() < 1e-9
        })
        .map(scx_brep::Face::id)
        .collect()
}

pub fn sides(b: &Brep, ([r, s], d, _): Gap) -> [Vec<FaceId>; 2] {
    [walls(b, p3(0.0, 0.0, 0.0), r), walls(b, p3(d, 0.0, 0.0), s)]
}

/// The asks for the gap's rounds, each by a point on its side.
pub fn asks(b: &Brep, g: Gap) -> Vec<BetweenAsk> {
    let near = |i: usize, y: f64| BetweenAsk {
        sides: sides(b, g),
        size: Size::Radius(mm(g.2[i])),
        section: Section::Circle,
        near: Some(p3(g.0[0] + 5.0, y, 3.0)),
    };
    vec![near(0, 5.0), near(1, -5.0)]
}

pub fn run(b: &Brep, asks: &[BetweenAsk]) -> Result<BlendedBetween, BetweenError> {
    with_cx(|cx| blend_between(b, asks, cx))
}

fn run_in(b: &Brep, asks: &[BetweenAsk], proofs: Proofs) -> Result<BlendedBetween, BetweenError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_between(b, asks, &mut cx)
}

/// The refusal of `asks` on `b`, which is left as it was.
pub fn refused(b: &Brep, asks: &[BetweenAsk], what: &str) -> BetweenError {
    let before = scx_record::write_text(b).unwrap();
    let e = match run(b, asks) {
        Err(e) => e,
        Ok(out) => panic!("{what}: built {}", vol(out.body()) - vol(b)),
    };
    assert_eq!(before, scx_record::write_text(b).unwrap(), "{what}");
    e
}

/// The round `m` is one face, a cylinder of the ball's radius, tangent to a wall of each side
/// along a whole edge that runs along the axes.
pub fn tangent_to_both(b: &Brep, m: &MadeBetween, r: f64, what: &str) {
    let face = b.face(m.face()).unwrap();
    let Surface::Cylinder(c) = face.surface() else {
        panic!("{what}: {:?}", face.surface());
    };
    assert_eq!(c.radius(), mm(r), "{what}: the ball's radius, exactly");
    assert!(matches!(m.blend(), MadeBlend::Rolled(_)), "{what}");
    let mut smooth = 0;
    for e in face.uses().map(scx_brep::Use::edge) {
        let scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Line(_),
            ..
        } = e.shape()
        else {
            continue;
        };
        let t = tangent_all_along(b, e.id(), 1e-7, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(matches!(t, Tangency::Tangent { .. }), "{what}: {t:?}");
        smooth += 1;
    }
    assert_eq!(smooth, 2, "{what}: one edge on each wall");
}

/// Builds the gap's rounds on `b` and checks the body, both rounds and the volume added,
/// within `rel`.
fn built(b: &Brep, g: Gap, added: f64, rel: f64, what: &str) -> BlendedBetween {
    full_clean(b, &format!("{what}, before"));
    built_by(b, &asks(b, g), g, added, rel, what)
}

pub fn built_by(
    b: &Brep,
    asks: &[BetweenAsk],
    g: Gap,
    added: f64,
    rel: f64,
    what: &str,
) -> BlendedBetween {
    let out = run(b, asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    full_clean(out.body(), what);
    close(vol(out.body()) - vol(b), added, rel, what);
    assert_eq!(shells(out.body()), 1, "{what}");
    assert_eq!(out.made.len(), 2, "{what}");
    for m in &out.made {
        tangent_to_both(out.body(), m, g.2[m.ask()], what);
    }
    out
}

/// `b` moved by `map`, its entities under their names.
pub fn moved(b: &Brep, map: &Affine) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    draft.transform(map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The integral gives the section the issue's figures are made of.
#[test]
fn the_section_adds_up() {
    for (g, at_30) in [
        (STD, 3_748.963_723),
        (OTHERS[0], 3_178.667_999),
        (OTHERS[1], 3_043.741_623),
    ] {
        assert!((30.0 * area(g) - at_30).abs() < 1e-6, "{g:?}");
    }
}

/// Both tops on one slanting plane, over a plate: across the gap, along it, both, steeply, and
/// so little that no more than the last digits tell it from a square end.
#[test]
fn tops_on_a_slanting_plane() {
    let mid = |[sx, sy]: [f64; 2]| 30.0 - 20.0 * sx + 0.0 * sy;
    for slope in [
        [0.0, 0.2],
        [0.2, 0.0],
        [0.0, 1e-6],
        [1e-6, 0.0],
        [-0.3, 0.1],
        [0.0, 1.2],
        [0.7, -0.7],
    ] {
        for g in [STD, OTHERS[0], OTHERS[1]] {
            let what = format!("{g:?} {slope:?}");
            let at = mid(slope);
            let cap = beyond(at, slope, true);
            let b = stood(&posts(g, [0.0, 90.0]).map(|p| cut(&p, &cap)));
            let added = over_section(g, |x, y| at + slope[0] * x + slope[1] * y);
            let out = built(&b, g, added, 1e-9, &what);
            assert_eq!(faces(out.body()), faces(&b) + 2 - 1, "{what}: one top");
            if g == STD {
                assert!((added - 3_748.963_723).abs() < 1e-6, "{what}: {added}");
            }
        }
    }
}

/// From a lean that is no more than rounding up to one that is plain to see, on both tops, on
/// one beside a square end at its height, and on the far side of a boss alone, where it is
/// nothing to the gap.
#[test]
fn no_lean_is_too_small() {
    for lean in [1e-10, 1e-9, 1e-8, 1e-7, 2e-7, 4e-7, 1e-6, 1e-5, 1e-3] {
        let cap = beyond(30.0, [0.0, lean], true);
        let two = posts(STD, [0.0, 90.0]).map(|p| cut(&p, &cap));
        let what = format!("both lean {lean}");
        let out = built(&stood(&two), STD, 30.0 * area(STD), 1e-9, &what);
        assert!(faces(out.body()) <= 11, "{what}: {}", faces(out.body()));
        // the square end stands lower or higher by the lean over the boss
        if lean < 5e-7 {
            let [one, _] = &two;
            let b = stood(&[one.clone(), post(40.0, 15.0, [0.0, 30.0], 0.0)]);
            built(
                &b,
                STD,
                30.0 * area(STD),
                1e-6,
                &format!("one leans {lean}"),
            );
        }
    }
    let far = {
        let [a, b] = posts(STD, [0.0, 30.0]);
        stood(&[cut(&a, &beyond(38.0, [1.0, 0.0], true)), b])
    };
    built(&far, STD, 30.0 * area(STD), 1e-9, "the far side alone");
}

/// Each boss cut by a plane of its own: the lower one closes the gap where the other wall goes
/// on past it all over the gap.
#[test]
fn a_slanting_top_beside_a_taller_boss() {
    for (one, two) in [
        ((30.0, [0.1, 0.2]), (50.0, [0.0, 0.0])),
        ((50.0, [0.0, 0.0]), (30.0, [0.1, 0.2])),
        ((30.0, [0.1, 0.2]), (50.0, [-0.2, 0.3])),
        ((50.0, [0.2, 0.0]), (30.0, [0.0, 0.0])),
    ] {
        for g in [STD, OTHERS[0], OTHERS[1]] {
            let what = format!("{g:?} {one:?} {two:?}");
            let [a, b] = posts(g, [0.0, 90.0]);
            let b = stood(&[
                cut(&a, &beyond(one.0, one.1, true)),
                cut(&b, &beyond(two.0, two.1, true)),
            ]);
            let low = if one.0 < two.0 { one } else { two };
            let added = over_section(g, |x, y| low.0 + low.1[0] * x + low.1[1] * y);
            let out = built(&b, g, added, 1e-9, &what);
            assert_eq!(faces(out.body()), faces(&b) + 2, "{what}");
        }
    }
}

/// No plate: both ends lean, each its own way, and one end leans and the other is square.
#[test]
fn both_ends_lean_without_a_plate() {
    for (low, high) in [
        ((0.0, [0.0, 0.2]), (30.0, [0.0, 0.2])),
        ((0.0, [0.1, -0.2]), (32.0, [-0.1, 0.15])),
        ((0.0, [0.0, 0.0]), (30.0, [0.05, 0.2])),
        ((3.0, [0.05, 0.2]), (30.0, [0.0, 0.0])),
    ] {
        for g in [STD, OTHERS[0], OTHERS[1]] {
            let what = format!("{g:?} {low:?} {high:?}");
            let (under, over) = (beyond(low.0, low.1, false), beyond(high.0, high.1, true));
            let b = bowed(
                g,
                &posts(g, [-40.0, 90.0]).map(|p| cut(&cut(&p, &under), &over)),
            );
            let added = over_section(g, |x, y| {
                high.0 - low.0 + (high.1[0] - low.1[0]) * x + (high.1[1] - low.1[1]) * y
            });
            let out = built(&b, g, added, 1e-9, &what);
            assert_eq!(faces(out.body()), faces(&b) + 2 - 2, "{what}");
        }
    }
}

/// Low fillings between ends that slant along the gap: the round in front rises farther from
/// one wall to the other than the filling is high, so an end's place shows only where both are
/// read at the same wall. The floor is a slanting one, and the top is cut off, or what is left
/// under a block, so its plane faces either way.
#[test]
fn low_between_steep_ends() {
    for g in [STD, OTHERS[0], OTHERS[1]] {
        for slope in [0.8, -0.8, 1.2, -1.2] {
            let slope = [slope, 0.0];
            let room = block([-60.0, -60.0, -150.0], [100.0, 60.0, 150.0]);
            let slab = common(&beyond(0.0, slope, false), &room);
            let bars = posts(g, [-90.0, 120.0]).map(|p| cut(&p, &beyond(-10.0, slope, false)));
            let (above, below) = (beyond(5.0, slope, true), beyond(5.0, slope, false));
            for (how, two) in [
                ("cut off", bars.each_ref().map(|p| cut(p, &above))),
                ("in common", bars.each_ref().map(|p| common(p, &below))),
            ] {
                let what = format!("{g:?} {slope:?} {how}");
                let b = union(&union(&slab, &two[0]), &two[1]);
                built(&b, g, 5.0 * area(g), 1e-9, &what);
                no_floor(&b, &asks(&b, g), &what);
            }
        }
    }
}

/// `b` with its floor gone under a part of the filling, by a hole and by a slot to the side: the
/// filling stands over it and is refused with the floor, the plane through the origin.
fn no_floor(b: &Brep, asks: &[BetweenAsk], what: &str) {
    let hole = cylinder([20.0, 0.0, -200.0], [0.0, 0.0, 1.0], 1.0, 400.0);
    let slot = block([19.0, 1.0, -200.0], [21.0, 70.0, 200.0]);
    for (gone, by) in [("a hole", hole), ("a slot", slot)] {
        let what = format!("{what}, {gone}");
        let b = cut(b, &by);
        let e = refused(&b, asks, &what);
        let BetweenError::NoFloor { face } = e else {
            panic!("{what}: {e:?}");
        };
        let Surface::Plane(floor) = b.face(face).unwrap().surface() else {
            panic!("{what}: {face:?}");
        };
        let off = (floor.frame().origin() - p3(0.0, 0.0, 0.0)).dot(floor.frame().z().into());
        assert!(off.abs() < 1e-9, "{what}: {off}");
    }
}

/// Bosses that lean together, on a plate and cut flat: every end is a plane that slants to
/// the axes, and the volume is the section's over the height along them.
#[test]
fn leaning_bosses() {
    for g in [STD, OTHERS[0], OTHERS[1]] {
        for (way, angle, high) in [
            ([0.0, 1.0], 10.0_f64, 30.0),
            ([1.0, 0.0], 10.0, 30.0),
            ([0.6, -0.8], 25.0, 30.0),
            // low, and leaning along the gap
            ([1.0, 0.0], 25.0, 5.0),
            ([-1.0, 0.0], 25.0, 3.0),
            ([1.0, 0.0], 40.0, 3.0),
            ([-1.0, 0.0], 40.0, 5.0),
        ] {
            let what = format!("{g:?} {way:?} {angle} {high}");
            let (s, k) = (
                fmath::sin(angle.to_radians()),
                fmath::cos(angle.to_radians()),
            );
            let axis = [s * way[0], s * way[1], k];
            let ([r, q], _, _) = g;
            // the axes keep their distance square to them
            let z = Vec3::new(axis[0], axis[1], axis[2]);
            let x = Vec3::new(1.0, 0.0, 0.0);
            let across = x - z * x.dot(z);
            let d = g.1 / across.length();
            let bar = |x: f64, r: f64| {
                let base = [x - 40.0 * axis[0], -40.0 * axis[1], -40.0 * axis[2]];
                cylinder(base, axis, r, 120.0)
            };
            let over = block([-200.0, -200.0, 0.0], [200.0, 200.0, high]);
            let bars = [bar(0.0, r), bar(d, q)].map(|b| common(&b, &over));
            let b = stood(&bars);
            let sides = [
                walls(&b, p3(0.0, 0.0, 0.0), r),
                walls(&b, p3(d, 0.0, 0.0), q),
            ];
            let asks: Vec<BetweenAsk> = [(0, 5.0), (1, -5.0)]
                .map(|(i, y)| BetweenAsk {
                    sides: sides.clone(),
                    size: Size::Radius(mm(g.2[i])),
                    section: Section::Circle,
                    // off the plane of the axes
                    near: Some(p3((r + 5.0) * d / g.1, 0.0, 0.0) + z.cross(across) * y),
                })
                .into_iter()
                .collect();
            let out = built_by(&b, &asks, g, area(g) * high / k, 1e-9, &what);
            assert_eq!(faces(out.body()), faces(&b) + 2 - 1, "{what}");
        }
    }
}

/// The seams anywhere: behind the filling, in it, at a contact.
#[test]
fn seams_anywhere() {
    let slope = [0.1, 0.2];
    let cap = beyond(30.0, slope, true);
    let added = over_section(STD, |x, y| 30.0 + slope[0] * x + slope[1] * y);
    let contact = fmath::atan2(15.0, 20.0);
    for (a, b) in [
        (0.0, PI),
        (0.3, PI - 0.3),
        (contact, PI - contact),
        (-contact, PI),
        (2.0, 1.0),
        (0.0, 0.0),
    ] {
        let what = format!("seams at {a} and {b}");
        let two = [
            post(0.0, 15.0, [0.0, 90.0], a),
            post(40.0, 15.0, [0.0, 90.0], b),
        ];
        let b = stood(&two.map(|p| cut(&p, &cap)));
        let out = built(&b, STD, added, 1e-9, &what);
        assert_eq!(shells(out.body()), 1);
    }
}

/// The height of the ball of radius `r` about `at` over `(x, y)`: its upper half or its lower.
pub fn on_ball(at: [f64; 3], r: f64, upper: bool) -> impl Fn(f64, f64) -> f64 {
    move |x, y| {
        let h = (r * r - fmath::powi(x - at[0], 2) - fmath::powi(y - at[1], 2)).sqrt();
        at[2] + if upper { h } else { -h }
    }
}

/// Both tops on one ball, over a plate: its pole in the filling's top, and its seam across.
#[test]
fn tops_on_a_ball() {
    let dome = [20.0, 0.0, -10.0];
    for (g, pole) in [
        (STD, [0.0, 0.0, 1.0]),
        (STD, [0.0, 1.0, 0.0]),
        (OTHERS[0], [1.0, 0.0, 0.0]),
        (OTHERS[1], [0.0, 1.0, 0.0]),
    ] {
        let what = format!("{g:?} pole {pole:?}");
        let b = stood(&posts(g, [0.0, 80.0]).map(|p| common(&p, &ball(dome, 60.0, pole))));
        let added = over_section(g, on_ball(dome, 60.0, true));
        let out = built_by(&b, &asks(&b, g), g, added, 1e-8, &what);
        assert_eq!(faces(out.body()), faces(&b) + 2 - 1, "{what}");
        if g == STD {
            assert!((added - 6_222.436).abs() < 2e-3, "{what}: {added}");
        }
    }
}

/// A ball and a cylinder across that end short of the walls' far sides, or of a box round both
/// walls alone: they close the gap where they cover it.
#[test]
fn tops_on_a_ball_or_cylinder_no_wider_than_the_gap_needs() {
    for (g, r) in [
        (STD, 36.0),
        (STD, 30.0),
        (OTHERS[0], 36.0),
        (OTHERS[1], 32.0),
    ] {
        let x = g.1 / 2.0;
        let ball = ball([x, 0.0, 0.0], r, [0.0, 0.0, 1.0]);
        let f = frame(
            p3(x, -80.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let bar = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(160.0), cx))
            .unwrap()
            .body;
        let over_bar = |at: f64, _: f64| (r * r - fmath::powi(at - x, 2)).sqrt();
        for (what, tool, added) in [
            (
                "ball",
                &ball,
                over_section(g, on_ball([x, 0.0, 0.0], r, true)),
            ),
            ("cylinder", &bar, over_section(g, over_bar)),
        ] {
            let what = format!("{g:?} {what} {r}");
            let b = stood(&posts(g, [-5.0, 80.0]).map(|p| common(&p, tool)));
            built_by(&b, &asks(&b, g), g, added, 1e-8, &what);
        }
    }
}

/// A dish cut into both tops.
#[test]
fn tops_on_a_dish() {
    let dish = [20.0, 4.0, 90.0];
    for (g, pole) in [
        (STD, [0.0, 0.0, 1.0]),
        (OTHERS[0], [1.0, 0.0, 0.0]),
        (OTHERS[1], [0.0, 1.0, 0.0]),
    ] {
        let what = format!("{g:?} pole {pole:?}");
        let b = stood(&posts(g, [0.0, 80.0]).map(|p| cut(&p, &ball(dish, 60.0, pole))));
        let added = over_section(g, on_ball(dish, 60.0, false));
        built_by(&b, &asks(&b, g), g, added, 1e-8, &what);
    }
}

/// Posts that one ball ends above and below.
#[test]
fn both_ends_on_one_ball() {
    let mid = [18.0, 1.0, 15.0];
    for (g, pole) in [(STD, [0.0, 0.0, 1.0]), (OTHERS[1], [0.0, 1.0, 0.0])] {
        let what = format!("{g:?} pole {pole:?}");
        let b = bowed(
            g,
            &posts(g, [-80.0, 80.0]).map(|p| common(&p, &ball(mid, 60.0, pole))),
        );
        let (top, bottom) = (on_ball(mid, 60.0, true), on_ball(mid, 60.0, false));
        let added = over_section(g, |x, y| top(x, y) - bottom(x, y));
        built_by(&b, &asks(&b, g), g, added, 1e-8, &what);
    }
}

/// One ball about the first wall's axis ends both posts at both ends, so that the first wall has
/// two square rims, and each belongs to the ball's own side it lies on. The filling stands from
/// the lower side to the upper, whichever wall is named first and whichever way an axis runs,
/// which turns the order the ends are met in.
#[test]
fn a_ball_about_one_axis_caps_both_ends() {
    // about the first wall's axis or the second's, and which way each axis runs
    for (g, second, [up_a, up_b]) in [
        (STD, false, [true, true]),
        (STD, true, [false, false]),
        (OTHERS[0], true, [true, false]),
        (OTHERS[1], false, [false, true]),
    ] {
        let ([a, b], d, _) = g;
        let what = format!("{g:?}, about the second {second}, axes {up_a} {up_b}");
        let post = |x: f64, r: f64, up: bool| {
            let (from, way) = if up { (-80.0, 1.0) } else { (80.0, -1.0) };
            cylinder([x, 0.0, from], [0.0, 0.0, way], r, 160.0)
        };
        let mid = [if second { d } else { 0.0 }, 0.0, 0.0];
        let pole = if second {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let two = [post(0.0, a, up_a), post(d, b, up_b)];
        let body = bowed(g, &two.map(|p| common(&p, &ball(mid, 60.0, pole))));
        let (top, bottom) = (on_ball(mid, 60.0, true), on_ball(mid, 60.0, false));
        let added = over_section(g, |x, y| top(x, y) - bottom(x, y));
        let mut asked = asks(&body, g);
        built_by(&body, &asked, g, added, 1e-8, &what);
        for ask in &mut asked {
            ask.sides.reverse();
        }
        built_by(&body, &asked, g, added, 1e-8, &format!("{what}, swapped"));
    }
}

/// The cone of half-angle `half` (radians) from `apex` along `axis`, `length` long.
fn cone(apex: [f64; 3], axis: [f64; 3], half: f64, length: f64) -> Brep {
    let z = Vec3::new(axis[0], axis[1], axis[2]);
    let z = z * (1.0 / z.length());
    let x = if z.x.abs() < 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let f = frame(
        p3(apex[0], apex[1], apex[2]) + z * length,
        z * -1.0,
        x - z * x.dot(z),
    );
    let radius = length * fmath::tan(half);
    with_cx(|cx| scx_make::cone(&f, [mm(radius), mm(0.0)], mm(length), cx))
        .unwrap()
        .body
}

/// The height over `(x, y)` where `inside` turns from true to false between `lo` and `hi`.
fn turning(lo: f64, hi: f64, inside: impl Fn(f64) -> bool) -> f64 {
    let (mut lo, mut hi) = (lo, hi);
    for _ in 0..80 {
        let mid = (lo + hi) / 2.0;
        if inside(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

/// Both tops on one cone, its apex over the gap.
#[test]
fn tops_on_a_cone() {
    on_a_cone(STD, [20.0, 0.0, 45.0], [0.0, 0.0, -1.0], 5_358.346_905);
}

/// The cone leans, and stands beside the gap.
#[test]
fn tops_on_a_leaning_cone() {
    on_a_cone(
        OTHERS[1],
        [60.0, 30.0, 60.0],
        [0.1, -0.2, -1.0],
        3_884.969_237,
    );
}

/// The cone stands about the first wall's own axis: its rim is square, and yet the cone is
/// what both walls end on.
#[test]
fn tops_on_a_cone_about_one_axis() {
    on_a_cone(OTHERS[1], [0.0, 0.0, 45.0], [0.0, 0.0, -1.0], 3_615.278_891);
}

/// `b` mirrored in the plane through both posts' axes, its cones reversed.
fn front_to_back(b: &Brep) -> Brep {
    let mirror = Affine::reflection(p3(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let b = moved(b, &mirror);
    let mut cones = 0;
    for f in b.faces() {
        if let Surface::Cone(c) = f.surface() {
            assert_eq!(c.sense(), Sense::Reversed);
            cones += 1;
        }
    }
    assert!(cones > 0, "nothing reversed");
    b
}

/// The gap's rounds, of one size, on `b` mirrored front to back are those `out` has: proved and
/// sampled, as many faces and the volume `added`.
fn mirrored_alike(b: &Brep, out: &BlendedBetween, g: Gap, added: f64, what: &str) {
    let b = front_to_back(b);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{what}, mirrored, {proofs:?}");
        let twin = run_in(&b, &asks(&b, g), proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        full_clean(twin.body(), &what);
        close(vol(twin.body()) - vol(&b), added, 1e-9, &what);
        close(vol(twin.body()), vol(out.body()), 1e-12, &what);
        assert_eq!(faces(twin.body()), faces(out.body()), "{what}");
        for m in &twin.made {
            tangent_to_both(twin.body(), m, g.2[m.ask()], &what);
        }
    }
}

/// `added` is worked out apart from this file, column by column to the cone.
fn on_a_cone(g: Gap, apex: [f64; 3], axis: [f64; 3], added: f64) {
    let half = 65.0_f64.to_radians();
    {
        let what = format!("{g:?} a cone from {apex:?} along {axis:?}");
        let over = cone(apex, axis, half, 80.0);
        let b = stood(&posts(g, [0.0, 80.0]).map(|p| common(&p, &over)));
        let z = Vec3::new(axis[0], axis[1], axis[2]);
        let within = |x: f64, y: f64, h: f64| {
            let d = Vec3::new(x - apex[0], y - apex[1], h - apex[2]);
            d.dot(z) >= d.length() * z.length() * fmath::cos(half)
        };
        let top = |x: f64, y: f64| turning(-20.0, 80.0, |h| within(x, y, h));
        // the height has a corner at the apex: the sum converges slowly there
        let out = built_by(&b, &asks(&b, g), g, over_section(g, top), 2e-4, &what);
        close(vol(out.body()) - vol(&b), added, 1e-9, &what);
        mirrored_alike(&b, &out, g, added, &what);
    }
}

/// Both tops on a cylinder that lies across them, and in a trough.
#[test]
fn tops_on_a_cylinder_across() {
    for (g, at, axis, up) in [
        (STD, [20.0, 0.0, -30.0], [1.0, 0.0, 0.0], true),
        (OTHERS[0], [20.0, 3.0, -30.0], [0.6, 0.8, 0.1], true),
        (OTHERS[1], [20.0, 3.0, 90.0], [0.0, 1.0, 0.0], false),
    ] {
        let what = format!("{g:?} a cylinder through {at:?} along {axis:?}");
        let base = [0, 1, 2].map(|i| at[i] - 150.0 * axis[i]);
        let across = cylinder(base, axis, 60.0, 300.0);
        let b = stood(&posts(g, [0.0, 80.0]).map(|p| {
            if up {
                common(&p, &across)
            } else {
                cut(&p, &across)
            }
        }));
        let z = Vec3::new(axis[0], axis[1], axis[2]);
        let height = |x: f64, y: f64| {
            turning(at[2], if up { 80.0 } else { 0.0 }, |h| {
                let d = Vec3::new(x - at[0], y - at[1], h - at[2]);
                d.cross(z).length() <= 60.0 * z.length()
            })
        };
        built_by(&b, &asks(&b, g), g, over_section(g, height), 1e-8, &what);
    }
}

/// Posts taller than the ball or the cylinder that ends them: its other half crosses the gap
/// farther down, and does not cut the filling there.
#[test]
fn a_ball_that_crosses_the_gap_again_lower_down() {
    for (g, r) in [(STD, 40.0), (OTHERS[1], 45.0)] {
        let what = format!("{g:?} ball {r}");
        let at = [20.0, 0.0, 60.0];
        let b = stood(&posts(g, [0.0, 60.0]).map(|p| {
            // the post up to the ball's middle, and its part inside the ball
            let more = moved(&p, &Affine::translation(Vec3::new(0.0, 0.0, 50.0)));
            union(&p, &common(&more, &ball(at, r, [0.0, 1.0, 0.0])))
        }));
        built_by(
            &b,
            &asks(&b, g),
            g,
            over_section(g, on_ball(at, r, true)),
            1e-8,
            &what,
        );
    }
}

/// Bosses with their rims rounded or chamfered first: the walls end at the rim, square to the
/// axes, and so does the filling.
#[test]
fn rounded_and_chamfered_rims() {
    for g in [STD, OTHERS[1]] {
        let ([r, q], d, _) = g;
        let tops = [p3(0.0, r, 30.0), p3(d, q, 30.0)];
        let feet = [p3(0.0, r, 0.0), p3(d, q, 0.0)];
        let b = stood(&posts(g, [0.0, 30.0]));
        let free = bowed(g, &posts(g, [0.0, 30.0]));
        let all = [tops, feet].concat();
        for (what, b, over) in [
            ("two rounded rims", fillet(&b, &tops, 2.0), 28.0),
            ("two chamfered rims", chamfer(&b, &tops, 2.0), 28.0),
            ("one rounded rim", fillet(&b, &tops[..1], 2.0), 28.0),
            ("one chamfered rim", chamfer(&b, &tops[1..], 1.5), 28.5),
            ("four rounded rims", fillet(&free, &all, 2.0), 26.0),
            ("four chamfered rims", chamfer(&free, &all, 2.0), 26.0),
        ] {
            let what = format!("{g:?} {what}");
            let b = b.unwrap();
            let out = built(&b, g, over * area(g), 1e-9, &what);
            assert!(faces(out.body()) >= faces(&b) + 2, "{what}");
            if what.contains("chamfered") {
                // the height left between the rims times the section, 124.965457443 square mm or
                // 101.458054111
                let section = if g == STD {
                    124.965_457_443
                } else {
                    101.458_054_111
                };
                mirrored_alike(&b, &out, g, over * section, &what);
            }
            if g == STD && what.contains("four rounded") {
                assert!((vol(out.body()) - vol(&b) - 3_249.101_894).abs() < 1e-6);
            }
        }
    }
}

/// Two walls that end on surfaces that cross in the gap, on more than one surface, or on one
/// that spreads from the wall: no one surface closes the gap, and the wall's edge is named
/// with the face across it.
#[test]
fn ends_that_no_one_surface_closes_are_refused() {
    let tall = || posts(STD, [0.0, 90.0]);
    let [a, b] = tall();
    let along = |slope: [f64; 2]| beyond(30.0, slope, true);
    let crossed = stood(&[cut(&a, &along([0.0, 0.2])), cut(&b, &along([0.0, -0.2]))]);
    let level = stood(&[cut(&a, &along([0.0, 0.2])), cut(&b, &along([0.0, 0.0]))]);
    let roof = {
        let one = beyond(30.0, [0.0, 0.2], true);
        let two = beyond(30.0, [0.0, -0.2], true);
        stood(&tall().map(|p| cut(&cut(&p, &one), &two)))
    };
    let small = {
        let low = post(0.0, 15.0, [0.0, 25.0], PI);
        let top = common(&a, &ball([0.0, 3.0, 25.0], 20.0, [0.0, 0.0, 1.0]));
        stood(&[union(&low, &top), b])
    };
    let foot = fillet(&stood(&posts(STD, [0.0, 30.0])), &[p3(0.0, 15.0, 0.0)], 2.0).unwrap();
    // the filling would stop flat above the plate
    let feet = [p3(0.0, 15.0, 0.0), p3(40.0, 15.0, 0.0)];
    let spread = chamfer(&stood(&posts(STD, [0.0, 30.0])), &feet, 2.0).unwrap();
    for (what, b) in [
        ("two planes that cross", crossed),
        ("a slanting and a square end", level),
        ("a roof", roof),
        ("a ball over one boss alone", small),
        ("a rounded foot", foot),
        ("chamfered feet, mirrored", front_to_back(&spread)),
        ("chamfered feet", spread),
    ] {
        full_clean(&b, what);
        let e = refused(&b, &asks(&b, STD), what);
        let BetweenError::EndNotSquare { edge, face } = e else {
            panic!("{what}: {e:?}");
        };
        let sampled = run_in(&b, &asks(&b, STD), Proofs::Sample).map(|out| vol(out.body()));
        assert_eq!(sampled.unwrap_err(), e, "{what}");
        let fins = b.edge(edge).unwrap().fins();
        assert!(fins.map(|f| f.face).any(|f| f == face), "{what}");
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{what}");
        let walls = sides(&b, STD).concat();
        assert!(
            b.edge(edge)
                .unwrap()
                .fins()
                .any(|f| walls.contains(&f.face)),
            "{what}: an edge of a wall"
        );
    }
}

/// One boss under a ball and the other taller, and a dish about the first wall's own axis: the
/// ball is carried on over the gap.
#[test]
fn one_ball_carried_on_over_the_gap() {
    let dome = [15.0, 3.0, -10.0];
    let [a, b] = posts(STD, [0.0, 80.0]);
    let body = stood(&[common(&a, &ball(dome, 60.0, [0.0, 1.0, 0.0])), b]);
    let added = over_section(STD, on_ball(dome, 60.0, true));
    let out = built_by(&body, &asks(&body, STD), STD, added, 1e-8, "one domed");
    assert_eq!(faces(out.body()), faces(&body) + 2);

    let dish = [0.0, 0.0, 90.0];
    let body = stood(&posts(STD, [0.0, 80.0]).map(|p| cut(&p, &ball(dish, 60.0, [0.0, 1.0, 0.0]))));
    let added = over_section(STD, on_ball(dish, 60.0, false));
    built_by(
        &body,
        &asks(&body, STD),
        STD,
        added,
        1e-8,
        "a dish about one axis",
    );
}

/// Bosses that stand on a round bar lying across under them, and on a ball: the floor is
/// curved, and the filling stands on it.
#[test]
fn a_curved_floor() {
    let top = posts(STD, [-20.0, 30.0]);
    let on = |floor: &Brep| union(&union(floor, &top[0]), &top[1]);
    let bar = on(&cylinder(
        [-150.0, 0.0, -80.0],
        [1.0, 0.0, 0.0],
        80.0,
        340.0,
    ));
    let added = over_section(STD, |_, y| 30.0 + 80.0 - (6400.0 - y * y).sqrt());
    built_by(&bar, &asks(&bar, STD), STD, added, 1e-8, "on a bar");
    let centre = [20.0, 2.0, -85.0];
    let globe = on(&ball(centre, 85.0, [0.0, 1.0, 0.0]));
    let floor = on_ball(centre, 85.0, true);
    let added = over_section(STD, |x, y| 30.0 - floor(x, y));
    built_by(&globe, &asks(&globe, STD), STD, added, 1e-8, "on a ball");
}

/// Turned to a skew position and moved far off, and with the sides named the other way round,
/// the same rounds are built.
#[test]
fn turned_moved_and_swapped() {
    let turn = Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for (g, slope) in [
        (STD, [0.0, 0.2]),
        (OTHERS[0], [0.2, -0.1]),
        (OTHERS[1], [1e-6, 0.0]),
    ] {
        let cap = beyond(30.0, slope, true);
        let start = stood(&posts(g, [0.0, 90.0]).map(|p| cut(&p, &cap)));
        let added = over_section(g, |x, y| 30.0 + slope[0] * x + slope[1] * y);
        for far in [0.0, 1e3, 2e4] {
            let what = format!("{g:?} {slope:?} {far} off");
            let shift = Affine::translation(Vec3::new(far, -2.0 * far, 1.5 * far));
            let mut asks = asks(&start, g);
            for a in &mut asks {
                a.near = a.near.map(|p| shift.apply(turn.apply(p)));
            }
            let b = moved(&moved(&start, &turn), &shift);
            built_by(&b, &asks, g, added, 1e-7, &what);
            for a in &mut asks {
                a.sides.reverse();
            }
            built_by(&b, &asks, g, added, 1e-7, &format!("{what}, swapped"));
        }
    }
}

/// An ordinary round goes on along the rim of the joined top, through both walls and both new
/// rounds, and along the foot. Where the top is as good as square, it takes off the corner's
/// area along the rim.
#[test]
fn a_later_round_runs_along_the_slanting_rim() {
    let alpha = fmath::atan2(15.0, 20.0);
    let rim = 4.0 * 15.0 * (PI - alpha) + 2.0 * 10.0 * (PI - 2.0 * alpha);
    let off = 2.0 * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let square = (1.0 - PI / 4.0) * 4.0 * (rim - 2.0 * PI * off);
    for slope in [[0.0, 1e-6], [0.0, 0.2], [0.15, 0.1]] {
        let cap = beyond(30.0, slope, true);
        let b = stood(&posts(STD, [0.0, 90.0]).map(|p| cut(&p, &cap)));
        let out = run(&b, &asks(&b, STD)).unwrap();
        for (up, foot) in [(1.0, false), (0.0, true)] {
            let what = format!("{slope:?}, the foot {foot}");
            // on the round in front, where it comes nearest to the middle
            let z = up * (30.0 + 20.0 * slope[0] + 5.0 * slope[1]);
            let edges = chain(out.body(), &[p3(20.0, 5.0, z)]);
            let later = blend(out.body(), &[round_ask(edges, 2.0)])
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(&later, &what);
            let change = vol(&later) - vol(out.body());
            assert_eq!(change > 0.0, foot, "{what}");
            if !foot {
                // a corner off the right angle by `d` loses more, by `d^2 / 2` in 0.2146
                let most = square * if slope[1] < 0.1 { 1.0 + 1e-5 } else { 1.1 };
                assert!(
                    (square * (1.0 - 1e-5)..most).contains(&-change),
                    "{what}: {change} against {square}"
                );
            }
        }
    }
}

/// What stands in the gap below a slanting top, and a hole in the floor under it, are refused
/// as with a square end.
#[test]
fn a_slanting_end_hides_nothing_in_the_way() {
    let cap = beyond(30.0, [0.0, 0.2], true);
    let b = stood(&posts(STD, [0.0, 90.0]).map(|p| cut(&p, &cap)));
    let post = union(&b, &cylinder([20.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0, 12.0));
    let e = refused(&post, &asks(&post, STD), "a post");
    assert!(matches!(e, BetweenError::InTheWay { .. }), "{e:?}");
    let over = union(&b, &cylinder([20.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0, 45.0));
    let e = refused(&over, &asks(&over, STD), "a post through the top");
    assert!(matches!(e, BetweenError::InTheWay { .. }), "{e:?}");
    let hole = cut(
        &b,
        &cylinder([20.0, 1.0, -20.0], [0.0, 0.0, 1.0], 2.0, 30.0),
    );
    let e = refused(&hole, &asks(&hole, STD), "a hole");
    assert!(matches!(e, BetweenError::NoFloor { .. }), "{e:?}");
}
