// Written for solidcorex. Apache-2.0.
//! Row `PF6353` (Brett's user case 39): a round of a column's upright edge whose rail runs on
//! down the column's side face past the edge's foot. The column (10 x 10, 20 tall) stands on a
//! 20 mm cube from z 10, at the cube's front, where the cube's top front edge was rounded 9
//! first: the column's +x face runs on below the cube's top (z 20) down to that round. Rounded
//! at `r`, the upright edge's rail on that face lies `r` from the edge, and the round rolls on
//! down the face past the edge's foot onto the cube's round.
//!
//! At `r` 10 the rail lies along the face's far edge (the cube's front), and the round takes
//! the face whole, the part past the foot too; within the zone under 10 the face left beside
//! the rail has no width and the round takes it whole as well. Past 10 the rail lies past the
//! face, however little: the round is off that face, rolls over onto the front and ends square
//! on the cube's top, a shelf. The bound is inclusive at the face's depth and open past it
//! (`trace::rest::used_up`). The pin refuses this case at every size.
//!
//! Volumes: the round removes `k r^2` per mm over the column's 10 above the top (`k = 1 - pi/4`)
//! and, rolled down, the corner region's part in front of the cube's round (y < 9) down to that
//! round, an integral of two circles taken by quadrature ([`below`]), held to the row's six values,
//! evaluated apart from it. The controls end on the cube's top at every size: the column on the
//! plain cube, and the cube's top front cut square instead of rounded, a crease the round does
//! not run on past.
//!
//! Row `PF7133`: a chamfer of the same edge runs on down as the round does ([`chamfer_removes`]).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chain, Chamfer, InsertError, Leave, Size, TraceError,
    blend_with, leaves, trace,
};
use scx_bodyq::PointClass;
use scx_brep::need::reach;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, RegionId, UseGeom};
use scx_check::{Class, Findings, Scope, Undecided, Why};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::{Aim, Surface, curve_surface_gap};
use scx_testkit::relations::{Map, moved};

use crate::sc::{block, cut, edges_at, extrude_xy, mm, polygon, round, sound, union, vol, with_cx};

/// The removal of a convex round of a right-angled edge, per mm and radius squared.
const K: f64 = 1.0 - PI / 4.0;

/// The sizes asked: well under the face's depth 10, just over the insert's vertex reach under it,
/// within that reach, a zone under, inside the zone down to rounding, at it, and past it from
/// rounding's size to far.
const SIZES: [f64; 19] = [
    9.0,
    9.9999,
    9.99998,
    9.999_985,
    9.999_989,
    9.99999,
    9.999_991,
    9.999_995,
    9.999_999,
    10.0 - 1e-9,
    10.0 - 1e-10,
    10.0 - 1e-11,
    10.0 - 1e-12,
    10.0 - 1e-13,
    10.0,
    10.0 + 1e-12,
    10.0 + 1e-9,
    10.0 + 1e-6,
    10.1,
];

/// `edges` of `b` rounded at `r` under `proofs`.
fn round_in(b: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|m| m.done.body)
}

/// The column, x 0..10, y 0..10, z 10..30, joined to `base`.
fn with_column(base: &Brep) -> Brep {
    union(base, &block([0.0, 0.0, 10.0], [10.0, 10.0, 20.0]))
}

/// Case 39's part: the cube's top front edge rounded 9, the column joined (volume 8826.172512).
fn column_on_round() -> Brep {
    let b = block([0.0; 3], [20.0; 3]);
    let e = edges_at(&b, &[[10.0, 0.0, 20.0]]);
    with_column(&round(&b, &e, 9.0).unwrap())
}

/// Case 39's part with the cube and the column 5 wider away from the rounded corner: a round past
/// 10 is as wide as the column's side face alone, and has room on its +y face.
fn wide_column_on_round() -> Brep {
    let b = block([-5.0, 0.0, 0.0], [25.0, 20.0, 20.0]);
    let e = edges_at(&b, &[[7.5, 0.0, 20.0]]);
    union(
        &round(&b, &e, 9.0).unwrap(),
        &block([-5.0, 0.0, 10.0], [15.0, 10.0, 20.0]),
    )
}

/// The planar step control: the cube's top front cut square, y < 9 above z 11.
fn column_on_step() -> Brep {
    let b = cut(
        &block([0.0; 3], [20.0; 3]),
        &block([-1.0, -1.0, 11.0], [22.0, 10.0, 10.0]),
    );
    with_column(&b)
}

/// The flat-top control: the column on the plain cube.
fn column_on_top() -> Brep {
    with_column(&block([0.0; 3], [20.0; 3]))
}

/// The column's upright edge, between its +x and +y faces.
fn upright(b: &Brep) -> Vec<EdgeId> {
    edges_at(b, &[[10.0, 10.0, 25.0]])
}

/// What a round of `r` removes over the column's 10 above the cube's top: the section's corner
/// region, `k r^2`, less past 10 the two strips where the ball's square stands out of the column
/// by `e = r - 10`, each `int_0^e (r - sqrt(r^2 - t^2)) dt`.
fn above(r: f64) -> f64 {
    let e = (r - 10.0).max(0.0);
    let strip = r * e - 0.5 * (e * (r * r - e * e).sqrt() + r * r * fmath::asin(e / r));
    10.0 * (K * r * r - 2.0 * strip)
}

/// Each size built under both proof modes, Full-clean, at `want(r)` within `tol`; every miss is
/// named together.
fn builds_at(case: &str, b: &Brep, want: impl Fn(f64) -> f64, tol: f64) {
    sound(case, b);
    let missed = misses(b, &upright(b), &SIZES, want, tol);
    assert!(missed.is_empty(), "{case}:\n{}", missed.join("\n"));
}

/// What [`builds_at`] finds wrong with edges `e` of `b` rounded at `sizes`.
fn misses(
    b: &Brep,
    e: &[EdgeId],
    sizes: &[f64],
    want: impl Fn(f64) -> f64,
    tol: f64,
) -> Vec<String> {
    misses_but_ties(b, e, sizes, want, tol, None)
}

/// Whether nothing but a tie is open in `report`: an edge along a chain whose gap is enclosed on
/// both sides of the allowance, so no more digits of this size decide it.
fn only_tied(report: &Findings) -> bool {
    report.list.is_empty()
        && !report.ran_short()
        && report.undecided.iter().all(|u| {
            matches!(u, Undecided::EdgeAlongChain { why: Why::AtAllowance, gap, allowed, .. }
                if (gap.lower()..=gap.upper()).contains(&allowed.mm())
                    && gap.upper() - gap.lower() < 1e-8)
        })
}

/// [`misses`], with the one size at which a tie ([`only_tied`]) is no miss, on a body with the
/// faces, edges and vertices given with it.
fn misses_but_ties(
    b: &Brep,
    e: &[EdgeId],
    sizes: &[f64],
    want: impl Fn(f64) -> f64,
    tol: f64,
    tie: Option<(f64, [usize; 3])>,
) -> Vec<String> {
    let mut missed = Vec::new();
    for &r in sizes {
        let want = want(r);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            match round_in(b, e, r, proofs) {
                Ok(out) => {
                    let v = vol(&out);
                    if (v - want).abs() > tol {
                        missed.push(format!("r {r} {proofs:?}: {v:.9} vs {want:.9}"));
                    }
                    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
                    let tied = tie.is_some_and(|(size, counts)| {
                        size == r && only_tied(&report) && counts == counts_of(&out)
                    });
                    let clean = report.is_clean() || tied;
                    if !(clean && report.class == Class::Solid) {
                        let said = format!("{report:?}").chars().take(600).collect::<String>();
                        missed.push(format!(
                            "r {r} {proofs:?}: {} faces, {} edges, {said}",
                            out.faces().count(),
                            out.edges().count()
                        ));
                    }
                }
                Err(err) => missed.push(format!("r {r} {proofs:?}: {err:?}")),
            }
        }
    }
    missed
}

/// The faces, edges and vertices of `b`.
fn counts_of(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The removal of case 39 below the cube's top: the corner region `10 - sqrt(r^2 - (y - c)^2) - c`
/// wide (`c = 10 - r`, the ball's centre) in front of the cube's round, from the top down to that round
/// at `11 + sqrt(81 - (y - 9)^2)`, over `y` from the rail to 9. By Simpson's rule in `s`, `y = c + s^2`,
/// which takes out the square root at the rail (its error past `n` 2000 is under 1e-9).
fn below(r: f64) -> f64 {
    let c = 10.0 - r;
    let top = (9.0 - c).sqrt();
    let f = |s: f64| {
        let y = c + s * s;
        let wide = r - (r * r - s * s * s * s).sqrt();
        let deep = 9.0 - (81.0 - (y - 9.0) * (y - 9.0)).max(0.0).sqrt();
        wide * deep * 2.0 * s
    };
    let n = 20_000_u32;
    let h = top / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * f(h * f64::from(i))
        })
        .sum();
    sum * h / 3.0
}

/// Case 39: rolled down the column's face through 10 inclusive (within the zone under 10 and at
/// 10 the face is taken whole), a shelf on the cube's top past 10, however little.
#[test]
fn a_round_rolled_down_a_face_it_uses_up_exactly_rolls_down_through_its_depth() {
    let b = column_on_round();
    let v0 = vol(&b);
    assert!((v0 - 8_826.172_512).abs() < 1e-6, "{v0}");
    let law = |r: f64| v0 - above(r) - if r > 10.0 { 0.0 } else { below(r) };
    // the row's values, evaluated apart from this law
    for (r, v) in [
        (9.0, 8_648.498_542),
        (9.9999, 8_605.178_892),
        (9.99999, 8_605.174_751),
        (10.0, 8_605.174_290),
        (10.0 + 1e-6, 8_611.570_633),
        (10.1, 8_607.257_509),
    ] {
        assert!((law(r) - v).abs() < 2e-6, "r {r}: {} vs {v}", law(r));
    }
    builds_at("case 39", &b, law, 1e-6);
}

/// The planar step control: the cube's top ends at a crease, so the round ends on the top
/// carried on, a shelf, at every size (`k r^2` over the 10 above the top).
#[test]
fn a_round_beside_a_square_step_ends_on_the_top_at_every_size() {
    let b = column_on_step();
    let v0 = 8_000.0 - 20.0 * 9.0 * 9.0 + 10.0 * 9.0 * 9.0 + 1_000.0;
    assert!((vol(&b) - v0).abs() < 1e-9, "{}", vol(&b));
    builds_at("step", &b, |r| v0 - above(r), 1e-6);
}

/// The flat-top control: the column's face ends at the cube's top, nothing past the foot; the
/// round removes `k r^2` over the 10 above the top at every size.
#[test]
fn a_round_of_a_column_on_a_flat_top_removes_its_section() {
    let b = column_on_top();
    assert!((vol(&b) - 9_000.0).abs() < 1e-9, "{}", vol(&b));
    builds_at("flat top", &b, |r| 9_000.0 - above(r), 1e-6);
}

/// The part moved: along the edge, across the face (the direction the round's setback runs in),
/// both, and turned, about the edge's direction and about none of the part's own.
fn placements() -> Vec<Map> {
    let by = |x: f64, y: f64, z: f64| Affine::translation(Vec3::new(x, y, z));
    let turn = |axis: Vec3, angle: f64| Affine::rotation(Point3::ORIGIN, axis, angle).unwrap();
    let z = Vec3::new(0.0, 0.0, 1.0);
    [
        ("along the edge 4096", by(0.0, 0.0, 4096.0)),
        ("along the edge 8192.1", by(0.0, 0.0, 8192.1)),
        ("across 4096", by(0.0, 4096.0, 0.0)),
        ("across 0.1", by(0.0, 0.1, 0.0)),
        ("across -5.3", by(0.0, -5.3, 0.0)),
        ("across 4090.1", by(0.0, 4090.1, 0.0)),
        ("both ways", by(-1023.7, 511.3, 77.7)),
        ("turned 30 degrees", turn(z, PI / 6.0)),
        (
            "turned 1 radian, 100 out",
            by(100.0, -30.0, 0.0) * turn(z, 1.0),
        ),
        (
            "turned about (1, 2, 3)",
            turn(Vec3::new(1.0, 2.0, 3.0), 0.7),
        ),
    ]
    .map(|(name, affine)| Map {
        name,
        affine,
        scale: 1.0,
    })
    .to_vec()
}

/// How far a depth of 10 may be off in the part moved by `m`, by the rounding of its coordinates
/// across the face: nothing for the part where it was drawn or moved along the edge.
fn rounding_across(b: &Brep, m: &Map) -> f64 {
    let v = m.vector(Vec3::new(0.0, 1.0, 0.0));
    let turned = [v.x, v.y, v.z].iter().filter(|c| **c != 0.0).count() > 1;
    let far = b
        .vertices()
        .map(|w| {
            let p = w.point();
            (p.x * v.x).abs() + (p.y * v.y).abs() + (p.z * v.z).abs()
        })
        .fold(10.0, f64::max);
    let ulp = far.next_up() - far;
    if turned { 16.0 * ulp } else { ulp }
}

/// Case 39 wherever the part stands: at 10 and the doubles next under it the round rolls down,
/// and past 10 by more than the coordinates across the face can tell it is a shelf. Moved along
/// the edge that is the very next double, as where it was drawn.
///
/// At 9.99999 the strip left beside the rail is the coincidence allowance, 1e-5, to the last
/// place: the check may leave it open there ([`only_tied`]), on the body that keeps the strip, 10
/// faces, 23 edges and 15 vertices, as it is where the check closes. At 9.99998, twice the
/// allowance, nothing is open.
#[test]
fn the_side_a_round_as_wide_as_its_face_falls_on_does_not_turn_on_where_the_part_stands() {
    let b = column_on_round();
    let e = upright(&b);
    let v0 = vol(&b);
    let law = |r: f64| v0 - above(r) - if r > 10.0 { 0.0 } else { below(r) };
    let mut missed = misses(
        &b,
        &e,
        &[10_f64.next_down(), 10.0, 10_f64.next_up()],
        law,
        1e-6,
    );
    for m in placements() {
        let at = moved(&b, &m).unwrap();
        let least = if m.name.starts_with("along") {
            10_f64.next_up()
        } else {
            10.0 + 2.0 * rounding_across(&at, &m)
        };
        let sizes = [
            9.99998,
            9.99999,
            10.0 - 1e-12,
            10_f64.next_down(),
            10.0,
            least,
            10.0 + 1e-10,
        ];
        for miss in misses_but_ties(&at, &e, &sizes, law, 2e-6, Some((9.99999, [10, 23, 15]))) {
            missed.push(format!("{}: {miss}", m.name));
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// The leaves of the upright edge's round of `r` on `b`, as [`leaves`] gives them.
fn leaves_at(b: &Brep, e: &[EdgeId], r: f64) -> Vec<Leave> {
    try_leaves_at(b, e, r).unwrap()
}

/// [`leaves_at`], or the trace's cause where the round's rail is off its face.
fn try_leaves_at(b: &Brep, e: &[EdgeId], r: f64) -> Result<Vec<Leave>, TraceError> {
    let chain = Chain::new(b, e).unwrap();
    let mut budget = Budget::new(10_000_000);
    let stop = Stop::new();
    let approx = b.resolution().approx();
    let size = Size::Radius(mm(r));
    let t = trace(
        b,
        &chain,
        &size,
        Section::Circle,
        approx,
        &mut budget,
        &stop,
    )?;
    let [run] = t.runs() else {
        panic!("{} runs", t.runs().len());
    };
    leaves(b, run, &mut budget, &stop)
}

/// The rail on the column's side face crosses the cube's round (radius 9 about y 9, z 11) at
/// `z = 11 + sqrt(y (18 - y))`, `y = 10 - r`: `sqrt(18 y)` above the face's corner (10, 0, 11) and
/// on it at 10, the double root. The leave's point is that crossing to its own bound, and its
/// spine parameters hold it, however near the corner it is read to be at (1.3e-6 off it at
/// 10 - 1e-13).
#[test]
fn a_rail_just_inside_its_faces_far_edge_is_read_where_it_crosses_the_round_below() {
    let b = column_on_round();
    let e = upright(&b);
    let edge = b.edge(e[0]).unwrap();
    let (foot, top) = {
        let [p, q] = [edge.start().point(), edge.end().point()];
        if p.z < q.z { (p, q) } else { (q, p) }
    };
    assert_eq!((foot.z, top.z), (20.0, 30.0));
    for r in [
        10.0 - 1e-6,
        10.0 - 1e-9,
        10.0 - 1e-11,
        10.0 - 1e-12,
        10.0 - 1e-13,
        10_f64.next_down(),
        10.0,
    ] {
        let y = 10.0 - r;
        let z = 11.0 + (y * (18.0 - y)).sqrt();
        let all = leaves_at(&b, &e, r);
        let l = all
            .iter()
            .find(|l| (l.point().x - 10.0).abs() < 1e-9)
            .unwrap_or_else(|| panic!("r {r}: no leave on the side face: {all:?}"));
        let p = l.point();
        let off = (p - Point3::new(10.0, y, z)).length();
        // the values above are good to two last places of 11
        let own = 4e-15;
        assert!(
            off <= l.bound() + own,
            "r {r}: {p:?} is {off:e} off the crossing (z {z}), bound {:e}",
            l.bound()
        );
        assert!(l.bound() <= 1e-9, "r {r}: bound {:e}", l.bound());
        assert_eq!((l.owed(), l.contact()), (None, None), "r {r}");
        assert!(matches!(
            b.face(l.onto()).unwrap().surface(),
            Surface::Cylinder(_)
        ));
        // the spine's parameter there
        let (curve, over) = match edge.shape() {
            EdgeShape::Curve { curve, interval } => (curve, interval),
            EdgeShape::Collapsed => panic!("the upright edge has a curve"),
        };
        let at = |t: f64| curve.point(t).z;
        let [lo, hi] = l.t();
        let (a, z0, z1) = (over.min(), at(over.min()), at(over.max()));
        let t = a + (z - z0) / (z1 - z0) * over.length();
        assert!(
            lo - 1e-15 <= t && t <= hi + 1e-15,
            "r {r}: t {t} outside [{lo}, {hi}]"
        );
        // at the corner to the insert, the crossing itself beside it
        if y <= 1e-12 {
            let w = b.vertex(l.vertex().unwrap()).unwrap().point();
            assert!((w - Point3::new(10.0, 0.0, 11.0)).length() < 1e-12, "{w:?}");
        }
    }
}

/// The widest round read as wide as the face moved 4096 across: 10 and half a last place of each
/// of the face's two sides, 4096 and 4106.
const ROUNDED_4096: f64 = 10.0 + 9.094_947_017_729_282e-13;

/// The body made from a contact holds it. Moved 4096 across, a round of the next double past 10, and
/// the widest one read as wide as the face, pass outside the cube's round by [`Leave::contact`].
/// The body is built rolled down all the same, so what stands for the rail in it is off one
/// surface or the other: every edge's certified gap from each of its faces, and every vertex's
/// distance from its edges and faces, with the contact added, lies within the reach each records.
#[test]
fn a_body_made_from_a_contact_covers_it_in_its_edges_and_vertices() {
    let drawn = wide_column_on_round();
    let e = upright(&drawn);
    let m = placements()
        .into_iter()
        .find(|m| m.name == "across 4096")
        .unwrap();
    let b = moved(&drawn, &m).unwrap();
    let corner = Point3::new(10.0, 4096.0, 11.0);
    let mut missed = misses(
        &b,
        &e,
        &[10_f64.next_up(), ROUNDED_4096],
        |r| vol(&drawn) - above(r) - below(r),
        2e-6,
    );
    for r in [10_f64.next_up(), ROUNDED_4096] {
        let leaves = leaves_at(&b, &e, r);
        let [_, contact] = leaves
            .iter()
            .find_map(Leave::contact)
            .unwrap_or_else(|| panic!("r {r:?}: {leaves:?}"));
        assert!(contact >= r - 10.0, "{contact:e}");
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let out = round_in(&b, &e, r, proofs).unwrap();
            let case = format!("r {r:?} {proofs:?}");
            let res = out.resolution();
            for x in out.edges() {
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    continue;
                };
                let most = reach(x.accuracy(), res);
                for fin in x.fins() {
                    let on = out.face(fin.face).unwrap();
                    let aim = Aim::Width(1e-3 * res.zone().mm());
                    let mut budget = Budget::new(10_000_000);
                    let gap = curve_surface_gap(
                        curve,
                        interval,
                        on.surface(),
                        aim,
                        &mut budget,
                        &Stop::new(),
                    )
                    .unwrap_or_else(|why| panic!("{case}: {why:?}"))
                    .upper();
                    let covered = gap + contact <= most;
                    if !covered {
                        missed.push(format!("{case}: edge {:?} {gap:e} of {most:e}", x.id()));
                    }
                }
            }
            let mut beside = 0;
            for v in out.vertices() {
                let (p, most) = (v.point(), reach(v.accuracy(), res));
                let mut off: f64 = 0.0;
                for x in v.edges() {
                    let EdgeShape::Curve { curve, interval } = x.shape() else {
                        continue;
                    };
                    let ends =
                        [interval.min(), interval.max()].map(|t| (curve.point(t) - p).length());
                    off = off.max(ends[0].min(ends[1]));
                    for fin in x.fins() {
                        off = off.max(match out.face(fin.face).unwrap().surface() {
                            Surface::Plane(s) => (p - s.frame().origin()).dot(*s.frame().z()).abs(),
                            Surface::Cylinder(s) => {
                                let from = p - s.frame().origin();
                                (from.cross(*s.frame().z()).length() - s.radius().mm()).abs()
                            }
                            other => panic!("{case}: {other:?}"),
                        });
                    }
                }
                let covered = off + contact <= most;
                if !covered {
                    missed.push(format!("{case}: vertex {p:?} {off:e} of {most:e}"));
                }
                beside += usize::from((p - corner).length() <= most);
            }
            assert_eq!(beside, 1, "{case}: vertices at the foot of the far edge");
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// The part moved across the face, the round at 10 and the doubles either side of it. The rail runs
/// at `y = P - r` (`P` the column's far plane as stored) and the cube's round touches
/// `y = A - 9` (`A` its axis as stored), so the rail passes `(P - r) - (A - 9)` inside it, read
/// here in exact differences. Not negative, they meet: the leave is a proved crossing, a double
/// root where it is zero. Negative, there is no crossing (moved 4096, `(z - 11)^2 = -3.2e-14`
/// at the next double past 10): where the round is still read as wide as the face the leave
/// says so, a contact holding how far apart the two are, placed at the rail's nearest pass.
/// It is read so while `r` is past the stored depth by no more than half a last place of each of
/// the face's two sides; past that the round is off the face (moved 0.1 or -5.3, already at the
/// next double).
#[test]
fn a_rail_that_misses_the_round_below_by_a_rounding_is_a_contact_not_a_crossing() {
    let drawn = wide_column_on_round();
    let e = upright(&drawn);
    let (mut seen, mut shelves) = (Vec::new(), Vec::new());
    for m in placements() {
        if !m.name.starts_with("across") {
            continue;
        }
        let b = moved(&drawn, &m).unwrap();
        let edge = b.edge(e[0]).unwrap();
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            panic!("the upright edge has a curve");
        };
        let far = edge.start().point().y;
        let axis = b
            .faces()
            .find_map(|f| match f.surface() {
                Surface::Cylinder(c) => Some(c.frame().origin()),
                _ => None,
            })
            .unwrap();
        assert_eq!(axis.z, 11.0, "{}", m.name);
        let mut sizes = vec![10_f64.next_down(), 10.0, 10_f64.next_up()];
        if m.name == "across 4096" {
            // past the depth by exactly the two half places, and by a double more
            sizes.extend([ROUNDED_4096, ROUNDED_4096.next_up()]);
        }
        for r in sizes {
            let case = format!("{} r {r:?}", m.name);
            let inside = Expansion::difference(far, r).sub(&Expansion::difference(axis.y, 9.0));
            let value = inside.enclosure().mid();
            // the face runs from its far edge, at `y = 0` as drawn and stored `near`, to `far`
            let near = b
                .vertices()
                .map(scx_brep::Vertex::point)
                .filter(|p| (p.x - 10.0).abs() < 1e-9)
                .fold(f64::INFINITY, |least, p| least.min(p.y));
            let half = |x: f64| 0.5 * (x.abs().next_up() - x.abs());
            let left = Expansion::difference(far, near).sub(&Expansion::of(r));
            let slack = Expansion::of(half(far)).add(&Expansion::of(half(near)));
            let got = try_leaves_at(&b, &e, r);
            if left.add(&slack).sign() < 0 {
                assert!(
                    matches!(got, Err(TraceError::StartsOutside { .. })),
                    "{case}: {got:?}"
                );
                shelves.push((m.name, r));
                continue;
            }
            let all = got.unwrap_or_else(|x| panic!("{case}: {x:?}"));
            let l = all
                .iter()
                .find(|l| (l.point().x - 10.0).abs() < 1e-9)
                .unwrap_or_else(|| panic!("{case}: no leave on the side face: {all:?}"));
            assert_eq!(l.owed(), None, "{case}");
            let z = if inside.sign() < 0 {
                let [lo, hi] = l.contact().unwrap_or_else(|| panic!("{case}: {l:?}"));
                // proved apart, by their distance to a last place of it
                assert!(
                    0.0 < lo && lo <= -value && -value <= hi && hi - lo <= 1e-12 * hi,
                    "{case}: [{lo:e}, {hi:e}] for {value:e}"
                );
                11.0
            } else {
                assert_eq!(l.contact(), None, "{case}: {value:e} inside");
                11.0 + (value * (18.0 - value)).sqrt()
            };
            // the place, to its bound and the last places these values are good to
            let own = 4e-15 + (far.abs().next_up() - far.abs());
            let off = (l.point() - Point3::new(10.0, far - r, z)).length();
            assert!(
                off <= l.bound() + own && l.bound() <= 1e-9,
                "{case}: {off:e} off, bound {:e}",
                l.bound()
            );
            let [lo, hi] = l.t().map(|t| curve.point(t).z);
            assert!(
                lo.min(hi) - 1e-14 <= z && z <= lo.max(hi) + 1e-14,
                "{case}: z {z} outside [{lo}, {hi}]"
            );
            let w = b.vertex(l.vertex().unwrap()).unwrap().point();
            assert!((w - Point3::new(10.0, axis.y - 9.0, 11.0)).length() < 1e-11);
            seen.push((m.name, r, inside.sign()));
        }
    }
    // the three readings moved 4096, where every coordinate is exact
    for (r, sign) in [
        (10_f64.next_down(), 1),
        (10.0, 0),
        (10_f64.next_up(), -1),
        (ROUNDED_4096, -1),
    ] {
        assert!(seen.contains(&("across 4096", r, sign)), "{seen:?}");
    }
    let past = 10_f64.next_up();
    let shelf = [
        ("across 4096", ROUNDED_4096.next_up()),
        ("across 0.1", past),
        ("across -5.3", past),
    ];
    assert_eq!(shelves, shelf);
}

/// Turned, the stored numbers are rounded every way, and at 10 they may put the rail inside the
/// round below, outside it, or not settle which. A leave that is not a proved crossing says so,
/// how far apart to the rounding of the coordinates; one of the three placements at least is
/// such.
#[test]
fn a_turned_rail_as_wide_as_its_face_claims_no_crossing_it_cannot_prove() {
    let drawn = column_on_round();
    let e = upright(&drawn);
    let mut contacts = Vec::new();
    for m in placements() {
        if !m.name.starts_with("turned") {
            continue;
        }
        let b = moved(&drawn, &m).unwrap();
        let corner = m.point(Point3::new(10.0, 0.0, 11.0));
        let all = leaves_at(&b, &e, 10.0);
        let l = all
            .iter()
            .find(|l| (l.point() - corner).length() < 5e-6)
            .unwrap_or_else(|| panic!("{}: no leave at the corner: {all:?}", m.name));
        assert_eq!(l.owed(), None, "{}", m.name);
        assert!(l.vertex().is_some(), "{}: {l:?}", m.name);
        if let Some([lo, hi]) = l.contact() {
            assert!(
                lo <= hi && lo.abs().max(hi.abs()) < 1e-11,
                "{}: [{lo:e}, {hi:e}]",
                m.name
            );
            // the nearest pass is beside the corner, and the place holds it
            assert!(
                (l.point() - corner).length() <= l.bound() + 1e-12,
                "{}: {l:?}",
                m.name
            );
            contacts.push(m.name);
        }
    }
    assert!(!contacts.is_empty());
}

/// The same with the column's side leaning across the cube's round: a column whose +x face runs
/// from (10, 10) to (12, 0), so the face's lower edge is an ellipse's arc, tangent to the face's
/// far edge like the circle's. A round as wide as that face, `sqrt(104) tan(a / 2)` for the
/// corner's angle `a`, rolls down it as one a hair smaller does (the shelf leaves about 6 mm3
/// more).
#[test]
fn a_round_as_wide_as_a_leaning_face_rolls_down_it_across_an_ellipse() {
    let base = block([-20.0, 0.0, 0.0], [20.0; 3]);
    let e = edges_at(&base, &[[0.0, 0.0, 20.0]]);
    let base = round(&base, &e, 9.0).unwrap();
    let corners = [[-10.0, 0.0], [12.0, 0.0], [10.0, 10.0], [-10.0, 10.0]];
    let b = union(
        &base,
        &extrude_xy(polygon(&corners), Vec::new(), 10.0, 30.0),
    );
    sound("leaning column", &b);
    let e = edges_at(&b, &[[10.0, 10.0, 25.0]]);
    let wide = 104_f64.sqrt();
    // tan(a / 2) = (1 - cos a) / sin a, cos a = -2 / wide, sin a = 10 / wide
    let full = wide * (wide + 2.0) / 10.0;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let [under, at] = [full - 1e-6, full].map(|r| {
            let out = round_in(&b, &e, r, proofs).unwrap_or_else(|x| panic!("r {r}: {x:?}"));
            sound(&format!("leaning column rounded {r}"), &out);
            vol(&out)
        });
        assert!((under - at).abs() < 1e-3, "{proofs:?}: {under} vs {at}");
    }
}

/// Where the strip beside the rail is taken, the cube's arc and the round's end curve meet at the
/// rail's end with no rail between them. The round is tangent to the column's face along the
/// rail, so its section with the cube's round leaves in the arc's own direction, at any width:
/// the fitted curve holds it to a sine of 1e-10, well inside what the check follows a boundary
/// through, and the body is Full-clean.
#[test]
fn the_round_leaves_the_arc_it_carries_on_in_the_arcs_direction() {
    let b = column_on_round();
    let e = upright(&b);
    let mut missed = Vec::new();
    for w in [9.3e-6, 7e-6, 5e-6, 3.1e-6, 2e-6, 1e-6, 4.7e-7, 1e-7] {
        let r = 10.0 - w;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let out = round_in(&b, &e, r, proofs).unwrap();
            let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
            // the rail's end on the cube's round, `w` in from the front
            let at = Point3::new(10.0, w, 11.0 + (w * (18.0 - w)).sqrt());
            let v = out
                .vertices()
                .min_by(|p, q| {
                    let far = |v: &scx_brep::Vertex<'_>| v.point().distance(at);
                    far(p).total_cmp(&far(q))
                })
                .unwrap();
            assert!(v.point().distance(at) < 1e-6, "w {w:e}: {:?}", v.point());
            let into: Vec<Vec3> = v
                .edges()
                .map(|x| {
                    let EdgeShape::Curve { curve, interval } = x.shape() else {
                        panic!("w {w:e}: a collapsed edge");
                    };
                    let (t, side, way) = if x.ends()[0] == v.id() {
                        (interval.min(), Approach::Above, 1.0)
                    } else {
                        (interval.max(), Approach::Below, -1.0)
                    };
                    let [d] = curve.jet::<1>(t, side).d;
                    d * (way / d.length())
                })
                .collect();
            // of all the pairs of edges there, the straightest
            let mut sine = f64::INFINITY;
            for (i, p) in into.iter().enumerate() {
                for q in &into[i + 1..] {
                    if p.dot(*q) < 0.0 {
                        sine = sine.min(p.cross(*q).length());
                    }
                }
            }
            if !(sine <= 1e-10 && report.is_clean() && report.class == Class::Solid) {
                missed.push(format!(
                    "w {w:e} {proofs:?}: {} edges, sine {sine:e}, clean {}",
                    into.len(),
                    report.is_clean()
                ));
            }
        }
    }
    assert!(missed.is_empty(), "{}", missed.join("\n"));
}

/// `edges` of `b` chamfered `d` along both faces under `proofs`, with what the blend says it did
/// to each entity.
fn chamfer_in(b: &Brep, edges: &[EdgeId], d: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    chamfer_by(b, edges, Chamfer::Equal(mm(d)), proofs)
}

/// [`chamfer_in`] of any chamfer.
fn chamfer_by(
    b: &Brep,
    edges: &[EdgeId],
    chamfer: Chamfer,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(chamfer),
        section: Section::Chord,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
}

/// What a chamfer of `d` removes of case 39's part (row `PF7133`): its triangle, `d^2 / 2`, over
/// the 10 above the cube's top, and below the top the wedge between the bevel, the column's side
/// and the cube's round. With `h = d - 1` the bevel's setback past the foot at y 9 and `u = 9 - y`,
/// the bevel stands `h - u` in from the side and the round `9 - sqrt(81 - u^2)` under the top:
/// `int_0^h (h - u)(9 - sqrt(81 - u^2)) du`, in closed form with `s = sqrt(81 - h^2)`. Nothing to 1.
fn chamfer_removes(d: f64) -> f64 {
    let h = (d - 1.0).max(0.0);
    let s = (81.0 - h * h).max(0.0).sqrt();
    let turn = fmath::asin((h / 9.0).min(1.0));
    5.0 * d * d + 4.5 * h * h - h * (0.5 * h * s + 40.5 * turn) + (729.0 - s * s * s) / 3.0
}

/// Row `PF7133`: the same corner bevelled in place of rounded runs on down the column's side to
/// the cube's round as the round does, at every size past 1, where its rail passes the side's
/// foot, through 10, where it takes the side whole. The first four are held to values worked out
/// apart from the closed form. No jump at 1 or under 10.
#[test]
fn a_chamfer_runs_down_past_its_foot_as_a_round_does() {
    for (d, want) in [
        (2.0, 20.004_635),
        (5.0, 126.209_940),
        (9.0, 425.944_194),
        (10.0, 534.944_739),
    ] {
        assert!((chamfer_removes(d) - want).abs() < 1e-6, "{d}");
    }
    let b = column_on_round();
    let (e, v0) = (upright(&b), vol(&b));
    let whole = chamfer_in(&b, &e, 10.0, Proofs::Sample).unwrap().done.body;
    let whole = whole.edges().count();
    let mut wrong = Vec::new();
    for d in [
        0.5,
        1.0 - 1e-6,
        1.0,
        1.0 + 1e-6,
        1.01,
        2.0,
        5.0,
        9.0,
        9.9999,
        9.99998,
        9.999_985,
        9.999_986,
        9.99999,
        9.999995,
        9.999998,
        10.0 - 1e-6,
        10.0 - 1e-9,
        10.0,
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            match chamfer_in(&b, &e, d, proofs) {
                Ok(m) => {
                    let out = m.done.body;
                    sound(&format!("chamfer {d} {proofs:?}"), &out);
                    // within the zone of the side's whole width the bevel ends on its far edge
                    if d < 10.0 && 10.0 - d <= 0.99e-5 {
                        assert_eq!(out.edges().count(), whole, "{d} {proofs:?}");
                    }
                    let (got, want) = (v0 - vol(&out), chamfer_removes(d));
                    if (got - want).abs() > 1e-6 {
                        wrong.push(format!("{d} {proofs:?}: removed {got} against {want}"));
                    }
                }
                Err(x) => wrong.push(format!("{d} {proofs:?}: {x:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The two sizes either side of a strip of one zone, by the doubles as stored: 9.99999 leaves the
/// column's side 3.8e-16 less than the zone and is taken whole, the double under it leaves
/// 1.4e-15 more and keeps its strip, one face more. A round, a chamfer and one of two distances.
/// A body with no strip is Full-clean, and so is one whose strip is 1.002 of the zone. At the double
/// itself the check finds nothing wrong, but may leave open whether a strip that near the zone is
/// one: the chamfer of two distances is left so.
#[test]
fn a_strip_is_taken_or_kept_by_the_last_bit_of_the_size() {
    let b = column_on_round();
    let (e, v0) = (upright(&b), vol(&b));
    let on = |f: &scx_brep::Face<'_>| {
        let p = Point3::new(10.0, 5.0, 25.0);
        scx_bodyq::face_contains(&b, f.id(), p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let side = b.faces().find(on).unwrap().id();
    let mut wrong = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for kind in ["round", "chamfer", "chamfer by 5"] {
            let sizes = [9.99999, 9.99999_f64.next_down(), 10.0 - 1.002e-5];
            let [whole, kept, wider] = sizes.map(|d| {
                let two = Chamfer::Distances {
                    first: mm(d),
                    second: mm(5.0),
                    along: side,
                };
                let (made, gone) = match kind {
                    "round" => (round_in(&b, &e, d, proofs), above(d) + below(d)),
                    "chamfer" => (
                        chamfer_in(&b, &e, d, proofs).map(|m| m.done.body),
                        chamfer_removes(d),
                    ),
                    _ => (
                        chamfer_by(&b, &e, two, proofs).map(|m| m.done.body),
                        chamfer_removes(d) * 5.0 / d,
                    ),
                };
                match made {
                    Ok(out) => {
                        let r = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
                        let clean = if d == sizes[1] {
                            r.list.is_empty()
                        } else {
                            r.is_clean()
                        };
                        if !clean || r.class != Class::Solid {
                            wrong.push(format!("{kind} {d:?} {proofs:?}: {r:?}"));
                        }
                        let off = v0 - vol(&out) - gone;
                        if off.abs() > 1e-6 {
                            wrong.push(format!("{kind} {d:?} {proofs:?}: {off:e} off"));
                        }
                        out.faces().count()
                    }
                    Err(x) => {
                        wrong.push(format!("{kind} {d:?} {proofs:?}: {x:?}"));
                        0
                    }
                }
            });
            if [kept, wider] != [whole + 1; 2] {
                wrong.push(format!("{kind} {proofs:?}: {whole} faces, {kept}, {wider}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Past 10 the bevel crosses the column's front too, and stops on the cube's top as the round
/// does there: it takes off the column's corner beyond the plane x + y = 20 - d, 10 high.
#[test]
fn a_chamfer_past_the_sides_whole_width_ends_on_the_top() {
    let b = column_on_round();
    let (e, v0) = (upright(&b), vol(&b));
    for d in [10.0 + 1e-9, 10.0 + 1e-6, 10.1, 12.0] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let out = chamfer_in(&b, &e, d, proofs).unwrap().done.body;
            sound(&format!("chamfer {d} {proofs:?}"), &out);
            let want = 10.0 * (100.0 - 0.5 * (20.0 - d) * (20.0 - d));
            let got = v0 - vol(&out);
            assert!(
                (got - want).abs() < 1e-6,
                "{d} {proofs:?}: {got} for {want}"
            );
        }
    }
}

/// A chamfer of two distances, `a` along the side that runs down and `b` along the column's back.
/// Across the bevel every depth is `b / a` of the equal chamfer's, and so is what it removes.
#[test]
fn a_chamfer_of_two_distances_runs_down_too() {
    let b = column_on_round();
    let (e, v0) = (upright(&b), vol(&b));
    let on = |f: &scx_brep::Face<'_>| {
        let p = Point3::new(10.0, 5.0, 25.0);
        scx_bodyq::face_contains(&b, f.id(), p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let side = b.faces().find(on).unwrap().id();
    for (along_side, along_back) in [
        (9.0, 4.0),
        (9.99999, 5.0),
        (9.999995, 5.0),
        (9.999995, 2.0),
        (10.0, 5.0),
        (5.0, 10.0),
    ] {
        let chamfer = Chamfer::Distances {
            first: mm(along_side),
            second: mm(along_back),
            along: side,
        };
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("{along_side} x {along_back} {proofs:?}");
            let out = chamfer_by(&b, &e, chamfer, proofs)
                .unwrap_or_else(|x| unreachable!("{case}: {x:?}"))
                .done
                .body;
            sound(&case, &out);
            let want = chamfer_removes(along_side) * along_back / along_side;
            let got = v0 - vol(&out);
            assert!(
                (got - want).abs() < 1e-6,
                "{case}: removed {got} against {want}"
            );
        }
    }
}

/// The uses of `b` whose pcurve lifts farther from its edge, at 65 places along it, than the use's
/// record says (with none, than an exact use's fine width, a thousandth of the zone), those with a
/// record past the zone, and the largest record of a use on the bevel (the one face that leans
/// from both x and y).
fn uses_off_their_records(b: &Brep) -> (Vec<String>, f64) {
    let zone = b.resolution().zone().mm();
    let (mut wrong, mut widest) = (Vec::new(), 0.0_f64);
    for e in b.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        for u in e.uses() {
            let UseGeom::Pcurve {
                curve: pc,
                interval,
            } = u.geom()
            else {
                continue;
            };
            let face = u.face();
            let off = (0..=64)
                .map(|i| {
                    let t = interval.evaluate(f64::from(i) / 64.0);
                    (face.surface().point(pc.point(t)) - curve.point(t)).length()
                })
                .fold(0.0, f64::max);
            let record = u.bound().map(|r| r.acc.length().mm());
            if off > record.unwrap_or(zone / 1024.0) || record.is_some_and(|r| r > zone) {
                wrong.push(format!("{:?}: {off:e} of {record:?}", e.id()));
            }
            if let Surface::Plane(p) = face.surface()
                && p.frame().z().x.abs() > 0.1
                && p.frame().z().y.abs() > 0.1
            {
                widest = widest.max(record.unwrap_or(0.0));
            }
        }
    }
    (wrong, widest)
}

/// Beside the side's whole width the bevel keeps the far edge of the strip it took, which stands
/// off its plane by the strip's width times the sine of the bevel's angle. What the finished body
/// records of each use covers its pcurve's own lift, the sections run on to that edge among them, and
/// the far edge's record is that distance and not a guess of the zone.
#[test]
fn a_bevel_that_took_a_strip_records_how_far_its_edges_stand() {
    let b = column_on_round();
    let e = upright(&b);
    let on = |f: &scx_brep::Face<'_>| {
        let p = Point3::new(10.0, 5.0, 25.0);
        scx_bodyq::face_contains(&b, f.id(), p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let side = b.faces().find(on).unwrap().id();
    for (d, back) in [
        (9.999_991, 9.999_991),
        (9.999_995, 9.999_995),
        (10.0 - 1e-6, 10.0 - 1e-6),
        (9.999_995, 5.0),
        (9.999_995, 2.0),
        (10.0, 10.0),
        (10.0, 5.0),
    ] {
        let chamfer = Chamfer::Distances {
            first: mm(d),
            second: mm(back),
            along: side,
        };
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("{d} x {back} {proofs:?}");
            let out = chamfer_by(&b, &e, chamfer, proofs).unwrap().done.body;
            let (wrong, widest) = uses_off_their_records(&out);
            assert!(wrong.is_empty(), "{case}: {wrong:#?}");
            // the bevel's angle to the side has the sine back / hypot
            let off = (10.0 - d) * back / fmath::hypot(d, back);
            assert!(
                widest >= off - 1e-12 && widest <= off + 1e-6,
                "{case}: {widest:e} for {off:e}"
            );
        }
    }
}

/// The bevel's ends: beside the front cut square, and on the plain cube, the cube's top is the
/// end of the column's side and the chamfer ends on it, its triangle alone.
#[test]
fn a_chamfer_beside_a_square_step_ends_on_the_top() {
    for (case, b) in [("step", column_on_step()), ("top", column_on_top())] {
        let (e, v0) = (upright(&b), vol(&b));
        for d in [2.0, 5.0, 9.0] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let out = chamfer_in(&b, &e, d, proofs).unwrap().done.body;
                sound(&format!("{case} {d} {proofs:?}"), &out);
                let got = v0 - vol(&out);
                assert!(
                    (got - 5.0 * d * d).abs() < 1e-6,
                    "{case} {d} {proofs:?}: {got}"
                );
            }
        }
    }
}

/// No ledge: just under the cube's old top, in front of the bevel, there is air down to the
/// cube's round, and behind it the column stands. At 9 the bevel is the plane x + y = 11 and
/// the round at y 2 is 11 + sqrt(32) = 16.66 high.
#[test]
fn a_chamfer_leaves_no_ledge_under_the_cubes_top() {
    let b = column_on_round();
    let out = chamfer_in(&b, &upright(&b), 9.0, Proofs::Prove)
        .unwrap()
        .done
        .body;
    for (p, want) in [
        ([9.9, 2.0, 19.999], false),
        ([9.9, 2.0, 16.7], false),
        ([9.9, 2.0, 16.6], true),
        ([8.9, 2.0, 19.999], true),
        ([8.9, 2.0, 25.0], true),
    ] {
        let at = Point3::new(p[0], p[1], p[2]);
        let got =
            scx_bodyq::classify_point(&out, at, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let material = matches!(got, PointClass::In(r) if r != RegionId::OUTSIDE);
        assert_eq!(material, want, "{p:?}: {got:?}");
    }
}

/// The other way round: the part mirrored in x, so the side that runs on is the edge's other
/// face, and chamfered it removes the same.
#[test]
fn a_chamfer_of_the_mirrored_column_runs_down_too() {
    let b = block([0.0; 3], [20.0; 3]);
    let e = edges_at(&b, &[[10.0, 0.0, 20.0]]);
    let b = union(
        &round(&b, &e, 9.0).unwrap(),
        &block([10.0, 0.0, 10.0], [10.0, 10.0, 20.0]),
    );
    let (e, v0) = (edges_at(&b, &[[10.0, 10.0, 25.0]]), vol(&b));
    for d in [1.0, 2.0, 9.0, 10.0] {
        let out = chamfer_in(&b, &e, d, Proofs::Sample).unwrap().done.body;
        sound(&format!("mirrored {d}"), &out);
        let got = v0 - vol(&out);
        assert!((got - chamfer_removes(d)).abs() < 1e-6, "{d}: {got}");
    }
}

/// What a user may pick beside the bevel afterwards: the column's side, narrowed to the strip
/// `10 - d` wide, is still the face it was while any of it is left, and is gone at 10, where the
/// cube's round, the cube's top and the column's top are all still themselves.
#[test]
fn the_faces_beside_a_chamfer_that_ran_down_are_still_themselves() {
    let b = column_on_round();
    let e = upright(&b);
    let at = |p: [f64; 3]| {
        let p = Point3::new(p[0], p[1], p[2]);
        let on = |f: &scx_brep::Face<'_>| {
            scx_bodyq::face_contains(&b, f.id(), p, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        b.faces().find(on).unwrap().id()
    };
    let side = at([10.0, 5.0, 25.0]);
    let round_z = 11.0 + 0.5f64.sqrt() * 9.0;
    let rest = [
        at([15.0, 9.0 - 0.5f64.sqrt() * 9.0, round_z]),
        at([15.0, 15.0, 20.0]),
        at([2.0, 2.0, 30.0]),
    ];
    for d in [2.0, 9.0, 9.9999, 10.0] {
        let m = chamfer_in(&b, &e, d, Proofs::Sample).unwrap();
        let faces = &m.done.changes.faces;
        for f in rest {
            assert_eq!(faces.kept(f).len(), 1, "{d}: {f:?}");
        }
        assert_eq!(
            faces.kept(side).len(),
            usize::from(d < 10.0),
            "{d}: the side"
        );
    }
}

/// The corner's other face is as deep, and moved across only the first is stored short: on the 10 x
/// 10 column the widest round read as wide as that face is past the other by more than its
/// rounding, which has none, and is refused there. The contacts above take a column 5 wider, so
/// that one boundary is asked at a time.
#[test]
fn a_contact_on_one_face_does_not_excuse_the_other() {
    let drawn = column_on_round();
    let e = upright(&drawn);
    let m = placements()
        .into_iter()
        .find(|m| m.name == "across 4096")
        .unwrap();
    let b = moved(&drawn, &m).unwrap();
    let got = try_leaves_at(&b, &e, ROUNDED_4096);
    assert!(
        matches!(got, Err(TraceError::StartsOutside { .. })),
        "{got:?}"
    );
}
