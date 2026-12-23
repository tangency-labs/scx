// Written for solidcorex. Apache-2.0.
//! A round in the corner between two wings whose lower and upper edges slant (row `PF6385`):
//! its rails run to those edges, and its ends are the planes through them.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, CornerEvent, InsertError, SetbackWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::relations::{Map, mirrored, moved};

use crate::sc::{mm, vol};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// The frustum on the rectangle about `c` of half sizes `half` along the unit `o[0]` and
/// `o[1]`, `len` long along `e = o[0] x o[1]`, its four walls drafted in by `deg` degrees
/// (out where negative): each wall's distance from the axis falls by `tan deg` per unit
/// along `e`, the case lab's `six_edge_vertex` walls.
fn frustum(c: Point3, o: [Vec3; 2], half: [f64; 2], len: f64, deg: f64) -> Brep {
    let e = o[0].cross(o[1]);
    let k = fmath::tan(deg.to_radians());
    let mut corners = Vec::with_capacity(8);
    for (l, shrink) in [(0.0, 0.0), (len, k * len)] {
        for (s0, s1) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            corners.push(
                c + e * l + o[0] * (s0 * (half[0] - shrink)) + o[1] * (s1 * (half[1] - shrink)),
            );
        }
    }
    let rings = [
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
        [4, 5, 6, 7],
        [3, 2, 1, 0],
    ];
    scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn run_in(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    run_as(body, asks, opts, Settings::new().with_proofs(proofs))
}

fn run_as(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    settings: Settings,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx).map(|b| b.done.body)
}

/// `b` is a solid with no Full finding and nothing undecided, and keeps its contract; under
/// Prove nothing is left unchecked either (a Sample build lists its sampled decisions there).
fn sound(b: &Brep, proofs: Proofs) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    if proofs == Proofs::Prove {
        assert!(report.unchecked.is_empty(), "{:?}", report.unchecked);
    }
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The box `(-5..5)^2 x 0..10`, a wing on its face at `x = 5` and one on that at `y = 5`, each
/// 10 long and drafted by `deg` degrees (in where positive), and where `tower` a straight tower
/// 10 high on its top.
fn wings(deg: [f64; 2], tower: bool) -> Brep {
    let core = frustum(Point3::new(0.0, 0.0, 0.0), [X, Y], [5.0, 5.0], 10.0, 0.0);
    let wing_x = frustum(Point3::new(5.0, 0.0, 5.0), [Y, Z], [5.0, 5.0], 10.0, deg[0]);
    let wing_y = frustum(Point3::new(0.0, 5.0, 5.0), [Z, X], [5.0, 5.0], 10.0, deg[1]);
    let body = union(&union(&core, &wing_x), &wing_y);
    if tower {
        let top = frustum(Point3::new(0.0, 0.0, 10.0), [X, Y], [5.0, 5.0], 10.0, 0.0);
        union(&body, &top)
    } else {
        body
    }
}

fn vertex_at(b: &Brep, at: Point3) -> Option<VertexId> {
    b.vertices()
        .find(|v| v.point().distance(at) < 1e-8)
        .map(scx_brep::Vertex::id)
}

/// The wings' inner corner, the edge from `(5, 5, 0)` to `(5, 5, 10)`.
fn inner(b: &Brep) -> EdgeId {
    let ends = [0.0, 10.0].map(|h| vertex_at(b, Point3::new(5.0, 5.0, h)).unwrap());
    b.edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)))
        .unwrap()
        .id()
}

fn ask(b: &Brep, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: vec![inner(b)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

/// What the round of radius `r` fills between square ends, what each slanting end adds, and
/// each rail's place in plan with how far it runs past the square end there.
///
/// In plan the first wing's wall leaves the corner along `(1, -tan a)` and the second's along
/// `(-tan b, 1)`; the lower edges rise by `tan a` and `tan b` per unit of `x` and of `y` (the
/// upper ones fall). The filled region is the kite of the corner, the two tangent points and
/// the centre less the sector at the centre, and an end plane's lift is linear over it, so what
/// an end adds is the area times the lift, downward, at the region's centroid.
fn closed_form(deg: [f64; 2], r: f64) -> (f64, f64, [(Vec3, f64); 2]) {
    let [ta, tb] = deg.map(|d| fmath::tan(d.to_radians()));
    // the lift `g . p`: `ta` at (1, -ta) and `tb` at (-tb, 1)
    let g = Vec3::new(ta + ta * tb, tb + ta * tb, 0.0) * (1.0 / (1.0 - ta * tb));
    closed_form_to(deg, r, g)
}

/// [`closed_form`] where each end's plane lifts by `g . p` instead.
fn closed_form_to(deg: [f64; 2], r: f64, g: Vec3) -> (f64, f64, [(Vec3, f64); 2]) {
    let [ta, tb] = deg.map(|d| fmath::tan(d.to_radians()));
    let walls = [Vec3::new(1.0, -ta, 0.0), Vec3::new(-tb, 1.0, 0.0)];
    let [a, b] = walls.map(|w| w * (1.0 / w.length()));
    let half = 0.5 * fmath::acos(a.dot(b));
    let reach = r / fmath::tan(half);
    let centre = (a + b) * (r / fmath::sin(half) / (a + b).length());
    let (kite, turn) = (r * reach, core::f64::consts::FRAC_PI_2 - half);
    let sector = r * r * turn;
    let far = 2.0 * r * fmath::sin(turn) / (3.0 * turn);
    let moment = (a + b) * (reach / 6.0 * kite) + centre * (kite / 3.0)
        - centre * (sector * (1.0 - far / centre.length()));
    let rails = [a, b].map(|w| (w * reach, -g.dot(w * reach)));
    (10.0 * (kite - sector), -moment.dot(g), rails)
}

/// The round alone is the closed form, sound in both proof modes, each rail ending on its
/// wing's edges, on the planes and on their NURBS twin.
fn ends_on_the_wings_edges(deg: [f64; 2], r: f64) {
    let (square, end, rails) = closed_form(deg, r);
    for tower in [false, true] {
        let body = wings(deg, tower);
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        // the twin with geometry promotion on and off (row PF6955): off, its nets stay nets
        for (form, b, off) in [
            ("planes", &body, false),
            ("twin", &twin, false),
            ("nets", &twin, true),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("{deg:?} r {r} tower {tower} {form} {proofs:?}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(off);
                let x = match run_as(b, &ask(b, r), &BlendOptions::default(), settings) {
                    Ok(x) => x,
                    Err(e) => panic!("{name}: {e:?}"),
                };
                sound(&x, proofs);
                // with promotion on, flat nets whose cap would be crowded are read as planes, as
                // the pin reads them, and the round is a cylinder; a straight wing with no tower
                // merges into the box, two faces cut the end, and the nets are kept
                let cylinder = x
                    .faces()
                    .any(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)));
                let flat = tower || !deg.contains(&0.0);
                assert_eq!(
                    cylinder,
                    form == "planes" || form == "twin" && flat,
                    "{name}"
                );
                let fill = vol(&x) - vol(b);
                assert!(
                    (fill - square - 2.0 * end).abs() < 1e-6,
                    "{name}: {fill} for {square} and {end} at each end"
                );
                for (p, past) in rails {
                    for h in [-past, 10.0 + past] {
                        let at = Point3::new(5.0 + p.x, 5.0 + p.y, h);
                        assert!(vertex_at(&x, at).is_some(), "{name}: no rail end at {at:?}");
                    }
                }
            }
        }
    }
}

/// An L `(-10..10)^2` less `x > 0, z > 0`, along `y` to 20 from the further of the planes
/// `y = a z` and `y = b x`, `a < b`: two end faces that lean in and share one edge, down from the
/// corner at the origin.
fn step_between(a: f64, b: f64) -> Brep {
    let l = [
        [-10.0, -10.0],
        [-10.0 * a / b, -10.0],
        [10.0, -10.0],
        [10.0, 0.0],
        [0.0, 0.0],
        [0.0, 10.0],
        [-10.0, 10.0],
    ];
    let near = l.map(|[x, z]: [f64; 2]| Point3::new(x, (a * z).max(b * x), z));
    // the far end has no corner where the near one's shared edge ends
    let far = [0, 2, 3, 4, 5, 6].map(|i: usize| Point3::new(l[i][0], 20.0, l[i][1]));
    let corners = [&near[..], &far[..]].concat();
    let rings: [&[usize]; 9] = [
        &[4, 5, 6, 0, 1],
        &[1, 2, 3, 4],
        &[12, 11, 10, 9, 8, 7],
        &[2, 1, 0, 7, 8],
        &[3, 2, 8, 9],
        &[4, 3, 9, 10],
        &[5, 4, 10, 11],
        &[6, 5, 11, 12],
        &[0, 6, 12, 7],
    ];
    scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// What the round of radius `r` fills in [`step_between`]'s corner, up to both end faces' planes:
/// its section between the corner and the arc, 20 long less the further plane's `y`. The integral
/// of that, linear on either side of the planes' line, is a third of its value along the arc over
/// the fan from the corner, taken by Simpson's rule on each side.
fn cut_by_both(a: f64, b: f64, r: f64) -> f64 {
    let at = |t: f64| (r * (1.0 - fmath::sin(t)), r * (1.0 - fmath::cos(t)));
    let lost = |t: f64| {
        let (x, z) = at(t);
        let turn = x * r * fmath::sin(t) + z * r * fmath::cos(t);
        (a * z).max(b * x) * turn / 3.0
    };
    let end = core::f64::consts::FRAC_PI_2;
    let (mut lo, mut hi) = (0.0, end);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        let (x, z) = at(mid);
        if b * x > a * z { lo = mid } else { hi = mid }
    }
    let simpson = |from: f64, to: f64| {
        let n = 400;
        let h = (to - from) / f64::from(n);
        let sum: f64 = (0..=n)
            .map(|i| {
                let w = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * lost(from + h * f64::from(i))
            })
            .sum();
        sum * h / 3.0
    };
    20.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4) - simpson(0.0, lo) - simpson(lo, end)
}

/// Row `PF7168`: two end faces that lean in by 12 and 14 degrees and share an edge. Neither
/// plane is reached on the other side's face, and both cut the round: each rail ends on its own
/// side edge, and no face is added at that end.
#[test]
fn two_end_faces_leaning_in_beside_each_other_both_cut() {
    let [a, b] = [12.0f64, 14.0].map(|d| fmath::tan(d.to_radians()));
    let body = step_between(a, b);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let ends = [0.0, 20.0].map(|y| Point3::new(0.0, y, 0.0));
    for (form, solid) in [("planes", &body), ("twin", &twin)] {
        let [p, q] = ends.map(|at| vertex_at(solid, at).unwrap());
        let edge = solid
            .edges()
            .find(|e| e.ends().contains(&p) && e.ends().contains(&q))
            .unwrap()
            .id();
        for (r, proofs) in [1.0, 3.0]
            .into_iter()
            .flat_map(|r| [Proofs::Sample, Proofs::Prove].map(|m| (r, m)))
        {
            let name = format!("{form} r {r} {proofs:?}");
            let asks = [BlendAsk {
                edges: vec![edge],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let x = run_in(solid, &asks, &BlendOptions::default(), proofs)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            sound(&x, proofs);
            let (fill, want) = (vol(&x) - vol(solid), cut_by_both(a, b, r));
            assert!((fill - want).abs() < 1e-6, "{name}: {fill} for {want}");
            assert_eq!(x.faces().count(), 10, "{name}");
            for at in [Point3::new(r, b * r, 0.0), Point3::new(0.0, a * r, r)] {
                assert!(vertex_at(&x, at).is_some(), "{name}: no rail end at {at:?}");
            }
        }
    }
}

/// The closed form's own figures: a square end leaves 0.411 mm^3 at each end at 5 degrees out
/// and 1.485 at 10.
#[test]
fn the_square_ends_stub_is_no_rounding() {
    for (deg, square, stub) in [
        (-5.0, 28.718_007, 0.410_863),
        (-10.0, 42.139_523, 1.484_675),
    ] {
        let (s, e, _) = closed_form([deg; 2], 3.0);
        assert!(
            (s - square).abs() < 1e-6 && (e - stub).abs() < 1e-6,
            "{s} {e}"
        );
    }
}

#[test]
fn both_wings_out() {
    ends_on_the_wings_edges([-5.0, -5.0], 3.0);
    ends_on_the_wings_edges([-10.0, -10.0], 3.0);
    ends_on_the_wings_edges([-3.0, -10.0], 2.0);
}

#[test]
fn both_wings_in() {
    ends_on_the_wings_edges([5.0, 5.0], 3.0);
    ends_on_the_wings_edges([10.0, 3.0], 1.0);
}

/// Row `PF7168`: both wings steeply in, by different angles. From about 8.75 degrees beside 10
/// each lower edge leaves the other wing's underside by more than 10 degrees, and the plane of the
/// squarer underside was asked to close the round. The rail runs off its own wall before that
/// plane, so the round was refused between two settings that build; it ends on both edges as
/// they do, on either side of that angle and at equal drafts.
#[test]
fn both_wings_steeply_in_below_and_above_ten_degrees_apart() {
    for r in [1.0, 3.0] {
        ends_on_the_wings_edges([8.7, 10.0], r);
        ends_on_the_wings_edges([8.8, 10.0], r);
    }
}

/// Row `PF7168`, the reported drafts, each way round.
#[test]
fn wings_drafted_in_by_9_and_10() {
    for r in [1.0, 3.0] {
        ends_on_the_wings_edges([9.0, 10.0], r);
        ends_on_the_wings_edges([10.0, 9.0], r);
    }
}

/// Row `PF7168`, up to equal drafts, where neither underside is the squarer.
#[test]
fn wings_drafted_in_by_nearly_and_just_10() {
    for r in [1.0, 3.0] {
        ends_on_the_wings_edges([9.5, 10.0], r);
        ends_on_the_wings_edges([10.0, 10.0], r);
    }
}

#[test]
fn one_wing_in_and_one_out() {
    ends_on_the_wings_edges([-5.0, 5.0], 3.0);
    ends_on_the_wings_edges([10.0, -3.0], 2.0);
}

#[test]
fn one_wing_straight_and_one_out() {
    ends_on_the_wings_edges([0.0, -5.0], 3.0);
    ends_on_the_wings_edges([-10.0, 0.0], 2.0);
}

#[test]
fn one_wing_straight_and_one_in() {
    ends_on_the_wings_edges([0.0, 5.0], 3.0);
    ends_on_the_wings_edges([10.0, 0.0], 2.0);
}

/// Row `PF6926`: on the NURBS twins the round's ends on the slanting faces are decided beside the
/// edges they meet along, not swept along them. The search for crossing faces took 8 to 17 million
/// units there, one pair at its limit but for the last bits, and takes under a hundred
/// thousand; the bound lies between, well clear of both.
#[test]
fn a_round_s_slanting_ends_are_searched_in_bounded_work() {
    const WORK: u64 = 500_000;
    for (deg, r) in [([-10.0, 0.0], 2.0), ([-10.0, 0.0], 1.0), ([0.0, -5.0], 3.0)] {
        let twin = scx_bodyq::nurbs_twin(&wings(deg, false), &[]).unwrap().body;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let x = run_in(&twin, &ask(&twin, r), &BlendOptions::default(), proofs).unwrap();
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = scx_check::faces_cross(&x, &mut cx).unwrap();
            let work = found.spent.work;
            assert!(work < WORK, "{deg:?} r {r} {proofs:?}: {work}");
            assert!(found.list.is_empty(), "{:?}", found.list);
            assert!(found.undecided.is_empty(), "{:?}", found.undecided);
        }
    }
}

/// The first wing's lower edge cut off at `x = 7`, short of the rail (at 8.56): the round is
/// refused at that end, no square end put there instead.
#[test]
fn a_rail_past_its_side_edge_is_refused() {
    let body = wings([-5.0, -5.0], false);
    let notch = frustum(Point3::new(17.0, 0.0, -5.0), [X, Y], [10.0, 20.0], 8.0, 0.0);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = boolean(&body, &notch, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let foot = vertex_at(&b, Point3::new(5.0, 5.0, 0.0)).unwrap();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        match run_in(&b, &ask(&b, 3.0), &BlendOptions::default(), proofs) {
            Err(InsertError::ViaSetback {
                vertex,
                event,
                why: SetbackWhy::Crowded,
            }) => {
                assert_eq!(vertex, foot);
                assert!(matches!(event, CornerEvent::End(_)), "{event:?}");
            }
            other => panic!("{other:?}"),
        }
    }
}

/// Past the pin's tangency, 10 degrees, neither wing's edge lies along the other's end face, and
/// the squarer end face closes the round: on the planes and on their nets alike (row `PF6955`).
/// Wing x's own top runs down by `tan` of its draft along `x`, wing y's along `y`; the one drafted
/// less is the squarer. Drafted in, that face's plane passes above the other wing's edge and
/// closes nothing (`PF7168`).
#[test]
fn past_ten_degrees_the_squarer_end_face_closes_the_round() {
    for (deg, r) in [([-20.0, -19.0], 1.0), ([-19.0, -20.0], 2.0)] {
        let [ta, tb] = deg.map(|d: f64| fmath::tan(d.to_radians()));
        let g = if ta.abs() < tb.abs() {
            Vec3::new(ta, 0.0, 0.0)
        } else {
            Vec3::new(0.0, tb, 0.0)
        };
        let (square, end, _) = closed_form_to(deg, r, g);
        let body = wings(deg, false);
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for (form, b) in [("planes", &body), ("nets", &twin)] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(true);
                let name = format!("{deg:?} r {r} {form} {proofs:?}");
                let x = match run_as(b, &ask(b, r), &BlendOptions::default(), settings) {
                    Ok(x) => x,
                    Err(e) => panic!("{name}: {e:?}"),
                };
                sound(&x, proofs);
                let fill = vol(&x) - vol(b);
                assert!(
                    (fill - square - 2.0 * end).abs() < 1e-6,
                    "{name}: {fill} for {square} and {end} at each end"
                );
            }
        }
    }
}

/// The pin's tangency switch, 10 degrees, itself (row `PF6955`): with wing y drafted out by 20
/// degrees, wing x's side edge `(1, -t, t)` leaves wing y's end face at the switch where
/// `|t| (cos 20 - sin 20) / sqrt(1 + 2 t^2)` is `sin 10`, `t` the tangent of wing x's draft; wing
/// y's leaves wing x's by more (sine 0.21). A step of the draft short of it the ends are the planes
/// through both side edges, a step past it wing x's own end face, the squarer: on planes and nets
/// alike. On the switch the nets' normals, read to `1e-9`, do not tell which, and the end is refused.
#[test]
fn on_the_ten_degree_switch_nets_are_refused_and_beside_it_end_as_planes() {
    let y = 20.0_f64.to_radians();
    let (k, s) = (
        fmath::cos(y) - fmath::sin(y),
        fmath::sin(10.0_f64.to_radians()),
    );
    let switch = fmath::atan(s / (k * k - 2.0 * s * s).sqrt()).to_degrees();
    for step in [-1e-6, 0.0, 1e-6] {
        let deg = [-(switch + step), -20.0];
        let (square, end, _) = if step > 0.0 {
            let own = Vec3::new(fmath::tan(deg[0].to_radians()), 0.0, 0.0);
            closed_form_to(deg, 1.0, own)
        } else {
            closed_form(deg, 1.0)
        };
        let body = wings(deg, false);
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for (form, b) in [("planes", &body), ("nets", &twin)] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("{switch} {step:+e} {form} {proofs:?}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(true);
                let got = run_as(b, &ask(b, 1.0), &BlendOptions::default(), settings);
                if step == 0.0 {
                    // the planes' own normals tell one side or the other by their rounding
                    let refused = matches!(
                        got,
                        Err(InsertError::ViaSetback {
                            why: SetbackWhy::Crowded,
                            ..
                        })
                    );
                    assert!(
                        refused || form == "planes",
                        "{name}: {:?}",
                        got.map(|x| vol(&x))
                    );
                    continue;
                }
                let x = match got {
                    Ok(x) => x,
                    Err(e) => panic!("{name}: {e:?}"),
                };
                sound(&x, proofs);
                let fill = vol(&x) - vol(b);
                assert!(
                    (fill - square - 2.0 * end).abs() < 1e-6,
                    "{name}: {fill} for {square} and {end} at each end"
                );
            }
        }
    }
}

/// Drafted in past ten degrees the squarer end face's plane is not reached on the other wing's wall
/// (row `PF7168`): the ends are the planes through both side edges, on planes and nets alike.
#[test]
fn drafted_in_past_ten_degrees_the_round_ends_on_the_wings_edges() {
    ends_on_the_wings_edges([12.0, 10.5], 1.0);
    ends_on_the_wings_edges([10.0, 9.5], 1.0);
}

/// Row `PF6955`: the nets 2000 mm along `x`, and in a mirror, keep the closed form.
#[test]
fn nets_far_off_and_mirrored_end_on_the_wings_edges() {
    let shift = Map {
        name: "x 2000",
        affine: Affine::translation(Vec3::new(2000.0, 0.0, 0.0)),
        scale: 1.0,
    };
    for deg in [[5.0, 5.0], [-5.0, 5.0]] {
        let (square, end, _) = closed_form(deg, 3.0);
        let twin = scx_bodyq::nurbs_twin(&wings(deg, true), &[]).unwrap().body;
        for map in [shift, mirrored()] {
            let b = moved(&twin, &map).unwrap();
            let settings = Settings::new().with_geometry_promotion_disabled(true);
            let x = match run_as(&b, &ask(&twin, 3.0), &BlendOptions::default(), settings) {
                Ok(x) => x,
                Err(e) => panic!("{deg:?} {}: {e:?}", map.name),
            };
            sound(&x, Proofs::Sample);
            let fill = vol(&x) - vol(&b);
            // the round's and its ends' some 60 mm2, each within the approximation tolerance
            let within = 60.0 * x.resolution().approx().mm();
            assert!(
                (fill - square - 2.0 * end).abs() < within,
                "{deg:?} {}: {fill} for {square} and {end} at each end",
                map.name
            );
        }
    }
}
