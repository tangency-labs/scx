// Written for solidcorex. Apache-2.0.
//! The flat face at the corner of a filling and a cutting chamfer (row `PF7424`, Brett D127):
//! where it fits, by its closed-form volume; where it does not, and unless it is asked for,
//! the corner of the fill first and the cut through it.
//!
//! **The volumes.** An L block's wall `X < 0` stands on its base, its front and the wall's face
//! `T` (`X = 0`) meeting along an upright at the angle `t` to the foot in `T`. In every slice
//! `X = const` the flat face is one ray from the foot of the front. With the upright cut `a` and
//! the foot filled `b`, the slice at `-a < X < 0` gets back the triangle under that ray in the
//! cut's strip, `w^2 b / (2 a sin t)` at `w = a + X`, and the slice at `0 < X < b` loses the one
//! over it in the fill's, `h^2 a / (2 b sin t)` at `h = b - X`: `a b (a - b) / (6 sin t)` in
//! all, beside the two whole prisms. At a right angle the fill first and the cut through it
//! keep `a^2 b / 2 + a^3 / 6` beside the prisms, `a (a + b)^2 / 6` more.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, MixedChamfers, Size, blend_with};
use scx_brep::op::{Cx, NoFlatCorner, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{
    arc, block, cut, edge_at, extrude_in, extrude_xy, frame, line, mm, polygon, sound, union, vol,
};

/// The upright's cut and the foot's fill at one corner.
#[derive(Debug, Clone, Copy)]
struct Sizes {
    cut: f64,
    fill: f64,
}

fn chamfer(e: EdgeId, d: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

/// The body made and, for each corner the flat face was asked at and did not fit, its vertex's
/// place and why.
type Made = (Brep, Vec<([f64; 3], NoFlatCorner)>);

fn made(b: &Brep, asks: &[BlendAsk], how: MixedChamfers) -> Result<Made, InsertError> {
    made_with(true, b, asks, how)
}

/// [`made`], the operation promoting geometry or not.
fn made_with(
    promotes: bool,
    b: &Brep,
    asks: &[BlendAsk],
    how: MixedChamfers,
) -> Result<Made, InsertError> {
    let options = BlendOptions {
        mixed_chamfers: how,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(b, asks, &options, &mut cx)?.done;
    let left = (done.report.warnings.iter())
        .filter_map(|w| match (w.entity, w.kind) {
            (
                Entity::Vertex(v),
                WarningKind::PickNotHonoured {
                    why: NotHonoured::FlatChamferCorner { why },
                },
            ) => {
                let p = b.vertex(v).expect("a vertex of the body given").point();
                Some(([p.x, p.y, p.z], why))
            }
            _ => None,
        })
        .collect();
    Ok((done.body, left))
}

/// How many of the faces lie on NURBS surfaces.
fn nets(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count()
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// `made`'s body holds `want`, checks clean and has `n` faces, edges and vertices.
#[track_caller]
fn holds(what: &str, b: &Brep, want: f64, n: [usize; 3]) {
    let got = vol(b);
    assert!((got - want).abs() < 1e-8, "{what}: {got}, not {want}");
    assert_eq!(counts(b), n, "{what}");
    sound(what, b);
}

/// The L block of the module docs: the wall 10 thick and the base 30 wide, both `long` along
/// the foot, the base 10 and the wall 20 along the upright. `V` is the origin.
pub(crate) fn l_block(t: f64, long: f64) -> Brep {
    let (c, s) = (fmath::cos(t), fmath::sin(t));
    let slab = |from: f64, to: f64, x0: f64, x1: f64| {
        let at = |y: f64, along: f64| [y + along * c, along * s];
        extrude_in(
            &frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            polygon(&[at(0.0, from), at(long, from), at(long, to), at(0.0, to)]),
            Vec::new(),
            x0,
            x1,
        )
    };
    let b = union(&slab(-10.0, 0.0, -10.0, 20.0), &slab(0.0, 20.0, -10.0, 0.0));
    assert_eq!(counts(&b), [8, 18, 12]);
    b
}

/// The asks at `V`: the upright's cut and the foot's fill.
fn asks(b: &Brep, t: f64, long: f64, k: Sizes) -> [BlendAsk; 2] {
    let (c, s) = (fmath::cos(t), fmath::sin(t));
    [
        chamfer(edge_at(b, [0.0, 10.0 * c, 10.0 * s]), k.cut),
        chamfer(edge_at(b, [0.0, 0.5 * long, 0.0]), k.fill),
    ]
}

/// The volume of the block with both prisms whole.
fn prisms(t: f64, long: f64, k: Sizes) -> f64 {
    500.0 * long * fmath::sin(t) + 0.5 * (long * k.fill * k.fill - 20.0 * k.cut * k.cut)
}

/// The volume with the flat face.
fn flat(t: f64, long: f64, k: Sizes) -> f64 {
    prisms(t, long, k) + k.cut * k.fill * (k.cut - k.fill) / (6.0 * fmath::sin(t))
}

/// The block's 8, 18 and 12 with two chamfers and the corner's face: each chamfer adds an edge
/// along itself and an edge and a vertex at its far end; `V` gives way to three vertices and the
/// face's three edges.
const FLAT: [usize; 3] = [11, 25, 16];
const SIZES: [Sizes; 3] = [
    Sizes {
        cut: 1.0,
        fill: 1.0,
    },
    Sizes {
        cut: 1.0,
        fill: 2.0,
    },
    Sizes {
        cut: 2.0,
        fill: 1.0,
    },
];

#[test]
fn a_flat_face_closes_the_corner_at_any_two_sizes_and_either_order() {
    let b = l_block(FRAC_PI_2, 20.0);
    for k in SIZES {
        let [up, foot] = asks(&b, FRAC_PI_2, 20.0, k);
        for a in [[up.clone(), foot.clone()], [foot, up]] {
            let (o, left) = made(&b, &a, MixedChamfers::Flat).unwrap();
            holds(&format!("{k:?}"), &o, flat(FRAC_PI_2, 20.0, k), FLAT);
            assert_eq!(left, []);
        }
    }
}

#[test]
fn unless_asked_the_cut_runs_through_the_fill_as_before() {
    let b = l_block(FRAC_PI_2, 20.0);
    for k in SIZES {
        let a = asks(&b, FRAC_PI_2, 20.0, k);
        let (o, left) = made(&b, &a, MixedChamfers::default()).unwrap();
        let more = k.cut * k.cut * (0.5 * k.fill + k.cut / 6.0);
        let want = prisms(FRAC_PI_2, 20.0, k) + more;
        holds(&format!("{k:?}"), &o, want, [10, 24, 16]);
        assert_eq!(left, []);
    }
}

#[test]
fn the_corner_may_be_oblique_and_a_rail_may_run_on_past_its_edge() {
    let long = Sizes {
        cut: 1.0,
        fill: 3.0,
    };
    // at 120 degrees and 1 with 3 the two bevels meet 0.577 behind the end of the foot
    for (deg, k) in [
        (60.0_f64, SIZES[0]),
        (60.0, SIZES[1]),
        (120.0, SIZES[0]),
        (120.0, long),
        (
            120.0,
            Sizes {
                cut: 3.0,
                fill: 1.0,
            },
        ),
        (30.0, SIZES[0]),
    ] {
        let t = deg.to_radians();
        let b = l_block(t, 20.0);
        let (o, left) = made(&b, &asks(&b, t, 20.0, k), MixedChamfers::Flat)
            .unwrap_or_else(|e| panic!("{deg} degrees, {k:?}: {e:?}"));
        holds(&format!("{deg} degrees, {k:?}"), &o, flat(t, 20.0, k), FLAT);
        assert_eq!(left, [], "{deg} degrees, {k:?}");
    }
}

/// At 30 degrees the rails of two chamfers of 1 cross 3.732 along the foot, `1 / tan 15`: on a
/// block cut square 3 along it there is no room.
#[test]
fn a_foot_too_short_for_the_flat_face_keeps_the_other_corner_and_says_so() {
    let (t, k) = (30.0_f64.to_radians(), SIZES[0]);
    let b = cut(
        &l_block(t, 20.0),
        &block([-20.0, 3.0, -20.0], [50.0, 60.0, 50.0]),
    );
    let a = [
        chamfer(edge_at(&b, [0.0, fmath::cos(t), fmath::sin(t)]), k.cut),
        chamfer(edge_at(&b, [0.0, 1.5, 0.0]), k.fill),
    ];
    match (
        made(&b, &a, MixedChamfers::Flat),
        made(&b, &a, MixedChamfers::FillFirst),
    ) {
        (Ok((o, left)), Ok((p, _))) => {
            assert!((vol(&o) - vol(&p)).abs() < 1e-9, "{} {}", vol(&o), vol(&p));
            assert_eq!(counts(&o), counts(&p));
            assert_eq!(left, [([0.0; 3], NoFlatCorner::NoRoom)]);
        }
        (Err(x), Err(y)) => assert_eq!(x.name(), y.name()),
        (x, y) => panic!("{x:?} against {y:?}"),
    }
}

/// The L block taken out of the block `[-10, 20]^3`: its upright is an inside edge and its foot
/// an outside one, and the third edge an inside one. The body is the slab `y < 0` and the block
/// over `x, y, z > 0`; the flat face takes what it gives the L block.
#[test]
fn an_inside_third_edge_takes_the_flat_face_alike() {
    let b = union(
        &block([-10.0, -10.0, -10.0], [30.0, 10.0, 30.0]),
        &block([0.0; 3], [20.0; 3]),
    );
    for k in SIZES {
        let a = [
            chamfer(edge_at(&b, [0.0, 0.0, 10.0]), k.fill),
            chamfer(edge_at(&b, [0.0, 10.0, 0.0]), k.cut),
        ];
        let (o, left) = made(&b, &a, MixedChamfers::Flat).unwrap();
        let want = 17000.0
            + 10.0 * (k.fill * k.fill - k.cut * k.cut)
            + k.cut * k.fill * (k.cut - k.fill) / 6.0;
        let n = counts(&b);
        holds(&format!("{k:?}"), &o, want, [n[0] + 3, n[1] + 7, n[2] + 4]);
        assert_eq!(left, []);
    }
}

/// Both uprights of the front and the back with the foot between them: two flat faces where
/// there is room for both, neither where the foot is shorter than the two cuts.
#[test]
fn a_foot_between_two_uprights_takes_a_flat_face_at_each_end_where_both_fit() {
    let k = Sizes {
        cut: 1.0,
        fill: 2.0,
    };
    for (long, fit) in [(20.0, true), (2.5, true), (1.9, false)] {
        let b = l_block(FRAC_PI_2, long);
        let mut a = asks(&b, FRAC_PI_2, long, k).to_vec();
        a.push(chamfer(edge_at(&b, [0.0, long, 10.0]), k.cut));
        let flat_ones = made(&b, &a, MixedChamfers::Flat);
        if fit {
            let (o, left) = flat_ones.unwrap();
            let one = flat(FRAC_PI_2, long, k) - prisms(FRAC_PI_2, long, k);
            let want = prisms(FRAC_PI_2, long, k) - 10.0 * k.cut * k.cut + 2.0 * one;
            holds(&format!("{long} long"), &o, want, [13, 29, 18]);
            assert_eq!(left, []);
            continue;
        }
        match (flat_ones, made(&b, &a, MixedChamfers::FillFirst)) {
            (Ok((o, left)), Ok((p, _))) => {
                assert!((vol(&o) - vol(&p)).abs() < 1e-9);
                assert_eq!(left.len(), 2);
                assert!(left.iter().all(|(_, why)| *why == NoFlatCorner::NoRoom));
            }
            (Err(x), Err(y)) => assert_eq!(x.name(), y.name()),
            (x, y) => panic!("{x:?} against {y:?}"),
        }
    }
}

/// The three points give one plane whatever the chamfers' two distances are.
#[test]
fn a_chamfer_of_two_distances_or_an_angle_takes_the_flat_face() {
    let b = l_block(FRAC_PI_2, 20.0);
    let (up, foot) = (edge_at(&b, [0.0, 0.0, 10.0]), edge_at(&b, [0.0, 10.0, 0.0]));
    let wall = |e: EdgeId| {
        let of = |x: EdgeId| -> Vec<_> { b.edge(x).unwrap().fins().map(|f| f.face).collect() };
        let (mine, other) = (of(e), of(if e == up { foot } else { up }));
        *mine.iter().find(|f| other.contains(f)).unwrap()
    };
    // back on the wall's face `on`, and `off` on the other: the cut 1 and 2, the fill 1.5 and 3
    let two = |e: EdgeId, on: f64, off: f64| BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(on),
            second: mm(off),
            along: wall(e),
        }),
        section: Section::Chord,
    };
    let angled = |e: EdgeId, on: f64, off: f64| BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(on),
            angle: fmath::atan2(off, on),
            along: wall(e),
        }),
        section: Section::Chord,
    };
    let ((a, a2), (f, f2)) = ((1.0, 2.0), (1.5, 3.0));
    // A = (-a2, 0, 0), B = (f2, 0, 0), C = (0, a, f): the slices of the module docs, stretched
    // along X by a2 / a and f2 / f
    let want = 10000.0 + 10.0 * (f * f2 - a * a2) + a * f * (a2 - f2) / 6.0;
    for asks in [
        [two(up, a, a2), two(foot, f, f2)],
        [angled(up, a, a2), angled(foot, f, f2)],
    ] {
        let (o, left) = made(&b, &asks, MixedChamfers::Flat).unwrap();
        holds("two distances", &o, want, FLAT);
        assert_eq!(left, []);
    }
}

/// The L block drawn with two points more on its floor, one on its wall or all, 0.5 and 1 from
/// the foot: the floor and the sharp edge, or the wall and the upright, are in pieces there.
/// The flat face is the undivided block's.
#[test]
fn a_split_in_the_corner_does_not_change_it() {
    for (floor, wall) in [(true, false), (false, true), (true, true)] {
        let mut outline = vec![[-10.0, -10.0], [20.0, -10.0], [20.0, 0.0]];
        if floor {
            // two pieces past each other within the fill's 2
            outline.extend([[1.0, 0.0], [0.5, 0.0]]);
        }
        outline.push([0.0, 0.0]);
        outline.extend(wall.then_some([0.0, 0.5]));
        outline.extend([[0.0, 20.0], [-10.0, 20.0]]);
        // drawn in the plane of X and Z, its normal -Y
        let b = extrude_in(
            &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
            polygon(&outline),
            Vec::new(),
            -20.0,
            0.0,
        );
        let k = Sizes {
            cut: 1.0,
            fill: 2.0,
        };
        let mut up = chamfer(edge_at(&b, [0.0, 0.0, 10.0]), k.cut);
        if wall && b.faces().len() > 8 {
            up.edges.push(edge_at(&b, [0.0, 0.0, 0.25]));
        }
        let foot = chamfer(edge_at(&b, [0.0, 10.0, 0.0]), k.fill);
        let (o, left) = made(&b, &[up, foot], MixedChamfers::Flat).unwrap();
        let what = format!("floor {floor}, wall {wall}, {:?}", counts(&b));
        holds(&what, &o, flat(FRAC_PI_2, 20.0, k), FLAT);
        assert_eq!(left, []);
    }
}

/// The part of solidcraft#35737: a quarter cylinder of radius 30 hollowed 2, its end on `y = 0`
/// open. The chamfer 0.5 of the arc at the cavity's ceiling fills, that of the upright cuts; the
/// wall they share is the cylinder of radius 28.
fn hollow_quarter_cylinder() -> Brep {
    let quarter = extrude_xy(
        vec![
            line([0.0, 0.0], [30.0, 0.0]),
            arc([0.0, 0.0], 30.0, 0.0, FRAC_PI_2),
            line([0.0, 30.0], [0.0, 0.0]),
        ],
        Vec::new(),
        -27.5,
        0.0,
    );
    let top = (28.0_f64 * 28.0 - 4.0).sqrt();
    let hollow = extrude_xy(
        vec![
            line([2.0, -1.0], [28.0, -1.0]),
            line([28.0, -1.0], [28.0, 0.0]),
            arc([0.0, 0.0], 28.0, 0.0, fmath::atan2(top, 2.0)),
            line([2.0, top], [2.0, -1.0]),
        ],
        Vec::new(),
        -25.5,
        -2.0,
    );
    cut(&quarter, &hollow)
}

/// The arc's chamfer adds `(r - 27.5) r acos(2 / r)` over `r` from 27.5 to 28 and the upright's,
/// 0.5 along the wall, takes its section over the height. Beside the fill first
/// (2.369294835), the flat face takes off the integral over `0 < y < f = 28 sin(0.5 / 28)` and,
/// at `s = y / f` and `h = 27.5 + 0.5 s`, over `x` from `sqrt(h^2 - y^2)` to
/// `28.5 + (28 cos(0.5 / 28) - 28.5) s` of `hypot(x, y) - h`: 0.083143072.
#[test]
fn the_flat_face_closes_the_corner_on_a_cylinder_wall() {
    let b = hollow_quarter_cylinder();
    let m = 28.0 * core::f64::consts::FRAC_1_SQRT_2;
    let [arc, up] = [[m, m, -2.0], [28.0, 0.0, -13.75]].map(|p| chamfer(edge_at(&b, p), 0.5));
    let base = vol(&b);
    for (how, gain, n) in [
        (MixedChamfers::FillFirst, 2.369_294_835, [11, 24, 16]),
        (MixedChamfers::Flat, 2.286_151_763, [12, 25, 16]),
    ] {
        for a in [[arc.clone(), up.clone()], [up.clone(), arc.clone()]] {
            let (o, left) = made(&b, &a, how).unwrap();
            // the flat face meets the cone in an ellipse nearly a parabola, its centre hundreds of
            // metres away, whose points round to 4e-10: the volume is not had to 1e-12
            let got = scx_mass::volume(
                &o,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut scx_num::budget::Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!((got - base - gain).abs() < 1e-8, "{how:?}: {}", got - base);
            assert_eq!(counts(&o), n, "{how:?}");
            sound("cylinder", &o);
            assert_eq!(left, []);
        }
    }
}

/// A hole of 0.1 through the wall along the flat face's own plane `y = z`, half a millimetre from
/// the foot and from the upright: it stays open, its mouth half 0.5 deeper and half 0.5 less
/// deep than on the wall, so it takes what it took, and parts the flat face in two.
#[test]
fn a_hole_through_the_flat_face_stays_open() {
    let b = l_block(FRAC_PI_2, 20.0);
    let hole = crate::sc::cylinder([-11.0, 0.5, 0.5], [1.0, 0.0, 0.0], 0.1, 12.0);
    let b = cut(&b, &hole);
    let (o, left) = made(
        &b,
        &asks(&b, FRAC_PI_2, 20.0, SIZES[0]),
        MixedChamfers::Flat,
    )
    .unwrap();
    let want = flat(FRAC_PI_2, 20.0, SIZES[0]) - 0.1 * core::f64::consts::PI;
    assert!((vol(&o) - want).abs() < 1e-8, "{}", vol(&o));
    assert_eq!((o.faces().len(), left), (FLAT[0] + 2, vec![]));
    sound("hole", &o);
}

/// The pin's `a_pillar_s_upright_chamfer_and_one_foot_chamfer_are_closed_by_a_plane` (#23136):
/// a pillar 20 x 20 x 20 on a plate, its upright cut and one foot edge filled, the other foot
/// edge, an inside one, left sharp.
#[test]
fn a_pillar_s_upright_and_one_foot_edge_are_closed_by_a_flat_face() {
    let b = union(
        &block([0.0; 3], [40.0, 40.0, 4.0]),
        &block([0.0, 0.0, 4.0], [20.0; 3]),
    );
    for (c, s) in [(2.0, 2.0), (1.5, 1.0), (0.5, 2.0)] {
        let a = [
            chamfer(edge_at(&b, [20.0, 20.0, 14.0]), c),
            chamfer(edge_at(&b, [10.0, 20.0, 4.0]), s),
        ];
        let (o, left) = made(&b, &a, MixedChamfers::Flat).unwrap();
        let want = 14400.0 - 10.0 * c * c + 10.0 * s * s - c * s * (s - c) / 6.0;
        let n = counts(&b);
        holds(
            &format!("cut {c}, fill {s}"),
            &o,
            want,
            [n[0] + 3, n[1] + 7, n[2] + 4],
        );
        assert_eq!(left, []);
    }
}

/// The pin's `a_slot_s_end_wall_is_chamfered_on_its_four_edges_in_a_thin_plate`
/// (solidcore#3456): four flat faces, two along each of the end wall's upright and level edges.
#[test]
fn a_slot_s_end_wall_takes_a_flat_face_at_each_corner_down_to_a_thin_plate() {
    for h in [5.0, 4.0, 3.0, 2.2] {
        let b = cut(
            &block([0.0; 3], [40.0, 30.0, h]),
            &block([8.0, 8.0, -1.0], [24.0, 14.0, h + 2.0]),
        );
        let a = [
            [8.0, 8.0, h / 2.0],
            [8.0, 22.0, h / 2.0],
            [8.0, 15.0, 0.0],
            [8.0, 15.0, h],
        ]
        .map(|p| chamfer(edge_at(&b, p), 1.0));
        let (o, left) = made(&b, &a, MixedChamfers::Flat).unwrap();
        let n = counts(&b);
        let more = [n[0] + 8, n[1] + 16, n[2] + 8];
        holds(&format!("plate of {h}"), &o, 864.0 * h + h - 14.0, more);
        assert_eq!(left, []);
    }
}

/// The NURBS twin's faces are planes by proof: the flat face is the L block's own.
#[test]
fn the_flat_face_closes_the_corner_of_the_block_s_nurbs_twin() {
    let b = scx_bodyq::nurbs_twin(&l_block(FRAC_PI_2, 20.0), &[])
        .unwrap()
        .body;
    for k in SIZES {
        let (o, left) = made(&b, &asks(&b, FRAC_PI_2, 20.0, k), MixedChamfers::Flat).unwrap();
        holds(&format!("twin, {k:?}"), &o, flat(FRAC_PI_2, 20.0, k), FLAT);
        assert_eq!(left, []);
    }
}

/// With geometry promotion off the twin's walls stay nets, all eight, and count as curved: the
/// corner is the one made unless asked, and the warning names it.
#[test]
fn with_promotion_off_the_nurbs_twin_keeps_its_nets_and_says_the_corner_is_not_flat() {
    let b = scx_bodyq::nurbs_twin(&l_block(FRAC_PI_2, 20.0), &[])
        .unwrap()
        .body;
    assert_eq!(nets(&b), 8);
    for k in SIZES {
        let a = asks(&b, FRAC_PI_2, 20.0, k);
        let (o, left) = made_with(false, &b, &a, MixedChamfers::Flat).unwrap();
        let (p, none) = made_with(false, &b, &a, MixedChamfers::FillFirst).unwrap();
        let more = k.cut * (k.cut + k.fill) * (k.cut + k.fill) / 6.0;
        holds(
            &format!("{k:?}"),
            &o,
            flat(FRAC_PI_2, 20.0, k) + more,
            counts(&p),
        );
        assert_eq!((nets(&o), nets(&p)), (8, 8), "{k:?}");
        assert_eq!(left, [([0.0; 3], NoFlatCorner::SharpEdgeBends)]);
        assert_eq!(none, []);
    }
}

/// Planes need no promotion: the block itself takes the flat face with it off too.
#[test]
fn with_promotion_off_the_block_of_planes_takes_the_flat_face() {
    let b = l_block(FRAC_PI_2, 20.0);
    for k in SIZES {
        let a = asks(&b, FRAC_PI_2, 20.0, k);
        let (o, left) = made_with(false, &b, &a, MixedChamfers::Flat).unwrap();
        holds(&format!("{k:?}"), &o, flat(FRAC_PI_2, 20.0, k), FLAT);
        assert_eq!(left, []);
    }
}

/// The far end of the foot is hollowed by a cylinder of 20, so the sharp edge there is an arc:
/// no flat face at that corner, and none at the near one, which would fit alone: the two are
/// made in the same two passes.
#[test]
fn a_corner_that_shares_a_chamfer_with_one_that_does_not_fit_stays_too() {
    let k = Sizes {
        cut: 1.0,
        fill: 2.0,
    };
    let b = cut(
        &l_block(FRAC_PI_2, 20.0),
        &crate::sc::cylinder([0.0, 30.0, -15.0], [0.0, 0.0, 1.0], 20.0, 40.0),
    );
    let near = [
        chamfer(edge_at(&b, [0.0, 0.0, 10.0]), k.cut),
        chamfer(edge_at(&b, [0.0, 5.0, 0.0]), k.fill),
    ];
    let (o, left) = made(&b, &near, MixedChamfers::Flat).unwrap();
    sound("the near corner alone", &o);
    assert_eq!((o.faces().len(), left), (b.faces().len() + 3, vec![]));
    let mut a = near.to_vec();
    a.push(chamfer(edge_at(&b, [0.0, 10.0, 10.0]), k.cut));
    let (o, mut left) = made(&b, &a, MixedChamfers::Flat).unwrap();
    let (p, none) = made(&b, &a, MixedChamfers::FillFirst).unwrap();
    assert!((vol(&o) - vol(&p)).abs() < 1e-9, "{} {}", vol(&o), vol(&p));
    left.sort_by(|x, y| x.0[1].total_cmp(&y.0[1]));
    let why: Vec<_> = left.iter().map(|(_, why)| *why).collect();
    assert_eq!(why, [NoFlatCorner::Passes, NoFlatCorner::SharpEdgeBends]);
    assert_eq!(none, []);
}

/// The bracket of row `PF9486`: an L in plan drawn on two axes at the angle `t`, its arms
/// `arms` thick along the axes and 20 long past the inside corner, 20 high. `V` is that corner
/// on the top. The inside upright is filled and the top edge along one arm cut, both `d`; the
/// top edge along the other arm stays sharp.
struct Bracket {
    body: Brep,
    t: f64,
    arms: [f64; 2],
}

impl Bracket {
    fn new(t: f64, arms: [f64; 2]) -> Self {
        let [w0, w1] = arms;
        let (x, y) = (w0 + 20.0, w1 + 20.0);
        let at = |[x, y]: [f64; 2]| [x + y * fmath::cos(t), y * fmath::sin(t)];
        let outline = [[0.0, 0.0], [x, 0.0], [x, w1], [w0, w1], [w0, y], [0.0, y]].map(at);
        let body = extrude_in(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            polygon(&outline),
            Vec::new(),
            0.0,
            20.0,
        );
        Self { body, t, arms }
    }

    /// The point `x` and `y` along the two axes from the inside corner, at `z`.
    fn at(&self, x: f64, y: f64, z: f64) -> [f64; 3] {
        let (x, y) = (x + self.arms[0], y + self.arms[1]);
        [x + y * fmath::cos(self.t), y * fmath::sin(self.t), z]
    }

    /// The upright and the middle of the top edge along axis `k`, with sizes.
    fn asks(&self, k: usize, d: f64) -> Vec<BlendAsk> {
        let top = [self.at(10.0, 0.0, 20.0), self.at(0.0, 10.0, 20.0)][k];
        [self.at(0.0, 0.0, 10.0), top]
            .map(|p| chamfer(edge_at(&self.body, p), d))
            .to_vec()
    }

    /// The volume with the flat face. Its plane holds the sharp edge's line, so it ends both
    /// chamfers' prisms at `V`, each a truncated triangular one: the section times the mean of
    /// its three edges. Those are 20, 20 and, at `C`, `20 - d` for either: `A` and `B` lie on the
    /// sharp edge's line, which the far ends are parallel to.
    fn flat(&self, d: f64) -> f64 {
        vol(&self.body) + 0.5 * d * d * (fmath::sin(self.t) - 1.0) * (20.0 - d / 3.0)
    }
}

/// Row `PF9486`: the flat face fits while the cut is narrower than the arm it runs along. The
/// trace reads its rail on the top three sizes past the corner, over the other arm and, from a
/// third of that one's thickness on, across its far side; no part of the rail there is built.
#[test]
fn the_flat_face_closes_the_corner_up_to_the_width_of_the_arm_it_is_cut_along() {
    for (deg, arms) in [
        (90.0_f64, [10.0, 10.0]),
        (90.0, [10.0, 20.0]),
        (90.0, [20.0, 10.0]),
        (80.0, [10.0, 10.0]),
        (100.0, [10.0, 10.0]),
    ] {
        let t = deg.to_radians();
        let l = Bracket::new(t, arms);
        for k in [0, 1] {
            // the cut's foot on the top stays short of the arm's other side
            let wide = arms[1 - k] * fmath::sin(t);
            for d in [3.3333, 3.33334, 4.0, 6.0, 9.0, 9.8, 14.0] {
                if d >= wide {
                    continue;
                }
                let what = format!("{deg} degrees, arms {arms:?}, axis {k}, {d}");
                let mut a = l.asks(k, d);
                let (o, left) = made(&l.body, &a, MixedChamfers::Flat)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                holds(&what, &o, l.flat(d), FLAT);
                assert_eq!(left, [], "{what}");
                a.reverse();
                let (o, left) = made(&l.body, &a, MixedChamfers::Flat).unwrap();
                holds(&what, &o, l.flat(d), FLAT);
                assert_eq!(left, [], "{what}");
            }
        }
    }
}

/// The cut run along the top and the bottom of one arm, and one along each: two flat faces, on
/// the fill's two ends. Each cut is 20 long but at `C`, the fill `2 d` shorter there.
#[test]
fn a_flat_face_closes_each_end_of_the_upright_past_a_third_of_the_arm() {
    let l = Bracket::new(FRAC_PI_2, [10.0, 10.0]);
    for d in [4.0, 7.0, 9.0] {
        for under in [l.at(10.0, 0.0, 0.0), l.at(0.0, 10.0, 0.0)] {
            let mut a = l.asks(0, d);
            a.push(chamfer(edge_at(&l.body, under), d));
            let what = format!("{d}, {under:?}");
            let (o, left) =
                made(&l.body, &a, MixedChamfers::Flat).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let edges = (20.0 - 2.0 * d / 3.0) - 2.0 * (20.0 - d / 3.0);
            holds(&what, &o, 10000.0 + 0.5 * d * d * edges, [13, 29, 18]);
            assert_eq!(left, [], "{what}");
        }
    }
}

/// A pocket in the top past the corner, across the line of the cut's rail, stays as it is.
#[test]
fn a_pocket_past_the_corner_on_the_line_of_the_rail_is_left_alone() {
    let l = Bracket::new(FRAC_PI_2, [10.0, 10.0]);
    let b = cut(&l.body, &block([4.0, 2.0, 15.0], [2.0, 6.0, 9.0]));
    for d in [2.0, 4.0, 7.0] {
        let a = [[10.0, 10.0, 10.0], [20.0, 10.0, 20.0]].map(|p| chamfer(edge_at(&b, p), d));
        let (o, left) = made(&b, &a, MixedChamfers::Flat).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        let n = counts(&b);
        holds(
            &format!("{d}"),
            &o,
            l.flat(d) - 60.0,
            [n[0] + 3, n[1] + 7, n[2] + 4],
        );
        assert_eq!(left, []);
    }
}

/// `f`'s integral from `a` to `b` by Simpson's rule in 4000 pieces.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / 4000.0;
    (0..=4000)
        .map(|i| {
            let w = match i {
                0 | 4000 => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * f(a + h * f64::from(i))
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// A quarter disc of radius 20 on the back of a bar 10 thick, 20 high: the upright where the
/// disc's wall meets the bar is filled and the disc's top arc cut, both `d`. The cut's rail on
/// the top is the circle of radius `20 - d`, which past the corner runs over the bar and off its
/// far side.
///
/// The fill's foot on the wall is `p = d / 20` round it, its foot on the bar `d` along. The flat
/// face's plane is `k y` under the top, `k = d / (20 sin p)`. Above it the fill is not there, and
/// the cut takes at `(r, a)` the lesser of `k r sin a` and the cone's depth `r - 20 + d`.
#[test]
fn a_cut_along_an_arc_takes_the_flat_face_where_its_rail_runs_off_past_the_corner() {
    let quarter = extrude_xy(
        vec![
            line([0.0, 0.0], [20.0, 0.0]),
            arc([0.0, 0.0], 20.0, 0.0, FRAC_PI_2),
            line([0.0, 20.0], [0.0, 0.0]),
        ],
        Vec::new(),
        0.0,
        20.0,
    );
    let b = union(&quarter, &block([0.0, -10.0, 0.0], [40.0, 10.0, 20.0]));
    let m = 20.0 * core::f64::consts::FRAC_1_SQRT_2;
    for d in [2.0, 4.0, 5.0, 7.0] {
        let a = [[20.0, 0.0, 10.0], [m, m, 20.0]].map(|p| chamfer(edge_at(&b, p), d));
        let (o, left) = made(&b, &a, MixedChamfers::Flat).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        let (s, c) = (fmath::sin(d / 20.0), fmath::cos(d / 20.0));
        let k = d / (20.0 * s);
        let fill = simpson(0.0, 20.0 * s, |y| {
            let chord = 20.0 + d + (20.0 * c - 20.0 - d) * y / (20.0 * s);
            (chord - (400.0 - y * y).sqrt()) * (20.0 - k * y)
        });
        let cut = simpson(20.0 - d, 20.0, |r| {
            let depth = r - 20.0 + d;
            let a = fmath::atan2(depth, (k * k * r * r - depth * depth).sqrt());
            r * (k * r * (1.0 - fmath::cos(a)) + depth * (FRAC_PI_2 - a))
        });
        let want = vol(&b) + fill - cut;
        assert!(
            (vol(&o) - want).abs() < 1e-7,
            "{d}: {}, not {want}",
            vol(&o)
        );
        assert_eq!(
            (o.faces().len(), left),
            (b.faces().len() + 3, vec![]),
            "{d}"
        );
        sound(&format!("{d}"), &o);
    }
}

/// The arm the cut runs along narrows from 10 to 4. Up to 4 the cut's rail keeps to the top all
/// the way and the flat face closes the corner. Past it the rail leaves the top across the
/// slanted side before the far end: the cut is made on its own there, after the fill, so the
/// corner is the one made unless asked, and the warning names it.
#[test]
fn a_cut_whose_rail_leaves_the_arm_before_its_end_keeps_the_other_corner_and_says_so() {
    let outline = [
        [0.0, 0.0],
        [10.0, 0.0],
        [30.0, 6.0],
        [30.0, 10.0],
        [10.0, 10.0],
        [10.0, 30.0],
        [0.0, 30.0],
    ];
    let b = extrude_in(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        polygon(&outline),
        Vec::new(),
        0.0,
        20.0,
    );
    for d in [3.0, 3.9, 5.0, 7.0] {
        let a = [[10.0, 10.0, 10.0], [20.0, 10.0, 20.0]].map(|p| chamfer(edge_at(&b, p), d));
        let (o, left) = made(&b, &a, MixedChamfers::Flat).unwrap();
        if d < 4.0 {
            let n = counts(&b);
            // as much filled as cut
            holds(&format!("{d}"), &o, 8800.0, [n[0] + 3, n[1] + 7, n[2] + 4]);
            assert_eq!(left, []);
            continue;
        }
        let (p, none) = made(&b, &a, MixedChamfers::FillFirst).unwrap();
        assert!((vol(&o) - vol(&p)).abs() < 1e-9, "{} {}", vol(&o), vol(&p));
        assert_eq!(counts(&o), counts(&p));
        assert_eq!(left, [([10.0, 10.0, 20.0], NoFlatCorner::Passes)]);
        assert_eq!(none, []);
        sound(&format!("{d}"), &o);
    }
}
