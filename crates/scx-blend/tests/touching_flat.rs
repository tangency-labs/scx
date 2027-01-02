// Written for solidcorex. Apache-2.0.
//! Row `PF6586` (SolidCraft #26813's body): a flat that just touches a cone's top rim, or passes
//! a little inside or outside it, rounded along its outline and the rim.
//!
//! The cone has radius 100 at z 0 and 50 at z 100; the upright flat y = 50 touches the top
//! rim at (0, 50, 100) only, where the flat's outline (a hyperbola on y = 50) and the rim leave
//! along one line. The two rounds run into each other and are each cut where they meet, in a
//! sharp line, through the touch (decision D97). The pin rolls one ball over the touch and
//! refuses both sides of it: docs/12 `pin-round-at-a-cone-rim-s-touch-rolled`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, InsertError, RollWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, RegionId, ShellRecord, VertexRecord};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    under(Proofs::Prove, f)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The tangent chain through the flat's outline at z 50 (where the cone's radius is 75),
/// within half a degree, as SolidCraft picks it: both halves of the outline and the rim (the
/// pin's Boolean splits the rim at the touching point; scx's leaves it one closed edge
/// through it, which the chain takes whole, row PF2209).
fn chain(body: &Brep) -> Vec<EdgeId> {
    let pick = edge_at(body, [3125.0_f64.sqrt(), 50.0, 50.0]);
    let chain = scx_bodyq::tangent_edge_chain(
        body,
        &[pick],
        &[],
        scx_bodyq::ChainAngles::one(0.5_f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    assert!(chain.edges.contains(&edge_at(body, [-50.0, 0.0, 100.0])));
    chain.edges
}

/// SolidCraft #26813's body: the cone cut by the upright flat y = 50, which touches the top
/// rim at (0, 50, 100) only.
fn cone_with_a_flat_touching_its_rim() -> Brep {
    touching_at(0.0)
}

/// The same body `x` along x.
fn touching_at(x: f64) -> Brep {
    let cone = made::cone(
        &Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        [mm(100.0), mm(50.0)],
        mm(100.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let beyond = block([x - 150.0, 50.0, -10.0], [300.0, 200.0, 120.0]);
    op(&cone, &beyond, BooleanOp::Subtract)
}

/// The body before: the frustum, pi h (R^2 + R r + r^2) / 3, less the segment beyond y = 50,
/// the pin's 1 602 067.7916.
const BEFORE: f64 = 1_602_067.791_6;

/// The volumes of the chain rounded at whole radii 1 to 20 (index r - 1): the body less what
/// each round takes off made alone, integrated between the two rounds' surfaces by Gauss's rule
/// over height and width. Radii 1 to 11 and 14 are also solidcore's own Booleans' on the two
/// rounds made apart, to 1e-6 mm^3.
const ROUNDED: [f64; 20] = [
    1_602_038.865_470,
    1_601_952.087_246,
    1_601_807.310_106,
    1_601_604.300_182,
    1_601_342.766_550,
    1_601_022.369_700,
    1_600_642.724_462,
    1_600_203.400_572,
    1_599_703.921_927,
    1_599_143.765_014,
    1_598_522.356_686,
    1_597_839.071_402,
    1_597_093.227_974,
    1_596_284.085_815,
    1_595_410.840_686,
    1_594_472.619_912,
    1_593_468.477_004,
    1_592_397.385_658,
    1_591_258.233_036,
    1_590_049.812_246,
];

fn round(
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    proofs: Proofs,
) -> Result<scx_blend::Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    under(proofs, |cx| blend(body, &[ask], cx))
}

/// How far the volume of `b` may stand from the true rounds': the outline's round is a net, its
/// sampled distance from the true round (about 2.5e-6 mm) times its area, the most a layer
/// that thick holds. The rim's round is an exact torus; 1e-6 is the derived volumes' last digit.
fn within(b: &Brep) -> f64 {
    let mut most = 1e-6;
    for f in b.faces() {
        let Surface::Procedural(p) = f.surface() else {
            continue;
        };
        let scx_surface::Definition::Blend(d) = p.definition() else {
            panic!("no round: {:?}", f.id());
        };
        let net = d.base();
        let off = net
            .deferred()
            .map(|x| x.0)
            .or_else(|| net.sampled())
            .or_else(|| net.floor_sampled_over(net.along(), false, 5e-6))
            .unwrap();
        assert!(off <= 5e-6, "{off}: past the net's fit tolerance");
        let area = face_area(
            f,
            RelAccuracy::new(1e-6).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        most += off * area;
    }
    most
}

/// `body` with its rim and outline rounded `r`, under `Prove` and `Sample`: a solid with
/// nothing wrong (`d` the flat's distance from the axis), no ball rolled over the touch (no cylinder, no sphere), every asked edge with
/// a face of its own, and of the volume `expected`, to what the net allows ([`within`]).
fn rounds_to(body: &Brep, edges: &[EdgeId], [d, r]: [f64; 2], expected: f64, what: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = round(body, edges.to_vec(), r, proofs)
            .unwrap_or_else(|e| panic!("{what} {proofs:?}: {e} {e:?}"));
        let out = &made.done.body;
        let (v, most) = (vol(out), within(out));
        assert!(
            (v - expected).abs() <= most,
            "{what} {proofs:?}: {v} against {expected}, {most} allowed"
        );
        // where the rounds run into each other, their contact with the cone is sampled in either
        // mode, and the finished blend says so, whatever the later cuts took of the edges the
        // first noted it on; apart, they are the blend's own, which cuts with no such contact
        let says = made.done.report.warnings.iter().any(
            |w| matches!(w.kind, WarningKind::Sampled { owed, .. } if owed == Owed::TangentContact),
        );
        assert_eq!(
            says,
            run_into_each_other(d, r),
            "{what} {proofs:?}: {:?}",
            made.done.report.warnings
        );
        let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
        assert!(
            report.list.is_empty(),
            "{what} {proofs:?}: {:?}",
            report.list
        );
        assert_eq!(report.class, Class::Solid, "{what}");
        let rolled = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Sphere(_));
        assert!(!out.faces().any(|f| rolled(f.surface())), "{what}");
        for e in edges {
            assert!(made.made.iter().any(|m| m.edge() == *e), "{what}: {e:?}");
        }
    }
}

/// Whether the rounds `r` of the rim and of the outline of the flat y = `d` meet. With the flat `x`
/// outside the rim, `sqrt(5) x` of the cone lies between the two edges on its line nearest the
/// flat, and the rounds' feet on it are `(sqrt(5) - 1) / 2` and `sqrt(5) - 2` radii from them. On
/// the rim or inside it they meet at every size here.
fn run_into_each_other(d: f64, r: f64) -> bool {
    let (x, s) = (d - 50.0, 5.0_f64.sqrt());
    x <= 0.0 || r * ((s - 1.0) / 2.0 + s - 2.0) > s * x
}

fn rounds_as_derived(r: usize) {
    let body = cone_with_a_flat_touching_its_rim();
    assert!((vol(&body) - BEFORE).abs() < 1e-3, "{}", vol(&body));
    let edges = chain(&body);
    rounds_to(
        &body,
        &edges,
        [50.0, r as f64],
        ROUNDED[r - 1],
        &format!("r {r}"),
    );
}

/// The edges of the cone with the top and with the flat y = `d`.
fn rim_and_outline(body: &Brep, d: f64) -> Vec<EdgeId> {
    let on = |f: scx_brep::FaceId| {
        let Surface::Plane(p) = body.face(f).unwrap().surface() else {
            return false;
        };
        let (o, n) = (p.frame().origin(), Vec3::from(p.frame().z()));
        (n.z.abs() > 0.5 && (o.z - 100.0).abs() < 1e-3)
            || (n.y.abs() > 0.5 && (o.y - d).abs() < 1e-9)
    };
    let cone = |f: scx_brep::FaceId| matches!(body.face(f).unwrap().surface(), Surface::Cone(_));
    body.edges()
        .filter(|e| e.fins().any(|f| on(f.face)) && e.fins().any(|f| cone(f.face)))
        .map(scx_brep::Edge::id)
        .collect()
}

fn cone_cut_at(d: f64) -> Brep {
    let cone = made::cone(
        &Frame::WORLD,
        [mm(100.0), mm(50.0)],
        mm(100.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let beyond = block([-150.0, d, -10.0], [300.0, 200.0, 120.0]);
    op(&cone, &beyond, BooleanOp::Subtract)
}

/// Volumes beside the touch: `(d, [round 2, round 5, round 10])`. Inside it (`d` below 50) the flat
/// cuts an edge off the top, 28 mm at 49 to 6 at 49.9, not asked, which the rounds use up;
/// outside it the outline turns below the rim. Each is an integral of its own, no net or Boolean
/// in it: at each height and depth the width left by the balls that fit between the cone and the
/// flat, or the rim's round where that is less. It gives the volumes above at the touch, and
/// solidcore's Booleans' at round 5 half a millimetre either side; two spacings of its points
/// agree within 5e-4 at 51, round 10, and 7e-5 elsewhere.
const BESIDE: [(f64, [f64; 3]); 6] = [
    (
        49.0,
        [1_591_097.917_676, 1_590_493.392_207, 1_588_290.664_711],
    ),
    (
        49.5,
        [1_596_554.661_457, 1_595_947.324_256, 1_593_745.783_811],
    ),
    (
        49.9,
        [1_600_877.495_407, 1_600_268.457_171, 1_598_068.813_320],
    ),
    (
        50.1,
        [1_603_024.178_336, 1_602_414.650_421, 1_600_216.368_600],
    ),
    (
        50.5,
        [1_607_287.025_060, 1_606_677.580_636, 1_604_483.049_771],
    ),
    (
        51.0,
        [1_612_556.840_664, 1_611_949.705_599, 1_609_762.100_936],
    ),
];

fn rounds_beside(d: f64) {
    let (_, volumes) = BESIDE.iter().find(|b| b.0 == d).unwrap();
    let body = cone_cut_at(d);
    let edges = rim_and_outline(&body, d);
    for (r, expected) in [2.0, 5.0, 10.0].into_iter().zip(volumes) {
        // under Prove the two rounds' own section is not found at this one size (row PF6453)
        if (d, r) == (49.0, 5.0) {
            let made = round(&body, edges.clone(), r, Proofs::Sample).unwrap();
            let out = &made.done.body;
            assert!((vol(out) - expected).abs() <= within(out), "{}", vol(out));
            match round(&body, edges.clone(), r, Proofs::Prove) {
                Err(e) => {
                    let e = format!("{e:?}");
                    assert!(e.contains("SsiPair") && e.contains("Unresolved"), "{e}");
                }
                Ok(m) => panic!("d {d} r {r} builds under Prove: {}", vol(&m.done.body)),
            }
            continue;
        }
        rounds_to(&body, &edges, [d, r], *expected, &format!("d {d} r {r}"));
    }
}

/// Up to a millimetre inside the touch, at three sizes each.
#[test]
fn a_flat_a_little_inside_a_cone_s_rim_rounds_with_it() {
    for d in [49.0, 49.5, 49.9] {
        rounds_beside(d);
    }
}

/// Up to a millimetre outside the touch, at three sizes each.
#[test]
fn a_flat_a_little_outside_a_cone_s_rim_rounds_with_it() {
    for d in [50.1, 50.5, 51.0] {
        rounds_beside(d);
    }
}

/// The same body whatever frames its surfaces stand on: the cone's 40 below the base, and the
/// top's plane named by a point 5 m off the axis and leaning 2e-8, a thousandth of a micrometre
/// over the rim but 1e-4 mm between that point's height and the rim's.
#[test]
fn the_rounds_do_not_depend_on_where_the_planes_are_named() {
    let cone = made::cone(
        &Frame::new(Point3::new(0.0, 0.0, -40.0), Vec3::Z, Vec3::X).unwrap(),
        [mm(120.0), mm(40.0)],
        mm(160.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let lean = 2e-8;
    let above = Frame::new(
        Point3::new(-5000.0, -300.0, 100.0 + 5000.0 * lean),
        Vec3::new(lean, 0.0, 1.0),
        Vec3::new(1.0, 0.0, -lean),
    )
    .unwrap();
    let above = made::block(&above, [5300.0, 600.0, 100.0].map(mm), &Document::default())
        .unwrap()
        .body;
    let below = block([-300.0, -300.0, -100.0], [600.0, 600.0, 100.0]);
    let beyond = block([-150.0, 50.0, -50.0], [300.0, 200.0, 200.0]);
    let body = op(&cone, &below, BooleanOp::Subtract);
    let body = op(&body, &above, BooleanOp::Subtract);
    let body = op(&body, &beyond, BooleanOp::Subtract);
    let edges = rim_and_outline(&body, 50.0);
    let made = round(&body, edges, 5.0, Proofs::Sample).unwrap();
    let out = &made.done.body;
    // the lean moves what is above and below the rim's plane alike but for the flat's segment
    let v = vol(out);
    assert!((v - ROUNDED[4]).abs() <= within(out) + 1e-2, "{v}");
    let rolled = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Sphere(_));
    assert!(!out.faces().any(|f| rolled(f.surface())));
}

/// Another feature across the outline's round, away from where it meets the rim's: a slot 4 wide
/// down the whole flat and cone at x 60 to 64. The rounds' own contact with the cone hides no
/// crossing of the slot's walls: the body rounded with the slot in it is the rounded body slotted.
#[test]
fn a_slot_across_the_outline_s_round_is_cut_by_it() {
    let slot = block([60.0, 0.0, -10.0], [4.0, 100.0, 120.0]);
    let whole = cone_with_a_flat_touching_its_rim();
    let edges = rim_and_outline(&whole, 50.0);
    let rounded = round(&whole, edges, 5.0, Proofs::Sample).unwrap().done.body;
    let expected = vol(&op(&rounded, &slot, BooleanOp::Subtract));
    let body = op(&whole, &slot, BooleanOp::Subtract);
    let edges = rim_and_outline(&body, 50.0);
    assert!(edges.len() > 3, "{edges:?}");
    rounds_to(&body, &edges, [50.0, 5.0], expected, "slotted");
}

/// A round takes nothing of a feature that is neither an asked edge's own face nor at its ends: a
/// pocket in the cone's wall on the far side, its walls inside what the rim's round takes off,
/// is refused by name, naming a wall of the pocket, for the body with the flat inside the touch's
/// other side too, where the rim's round may cut the flat.
#[test]
fn a_pocket_the_rim_s_round_would_cut_is_refused_by_name() {
    let pocket = block([-1.0, -60.0, 97.5], [2.0, 20.0, 1.0]);
    for d in [50.0, 50.5] {
        let body = op(&cone_cut_at(d), &pocket, BooleanOp::Subtract);
        let edges = rim_and_outline(&body, d);
        match round(&body, edges, 5.0, Proofs::Sample) {
            Err(InsertError::Unrolled {
                why: RollWhy::Blocked { face },
                ..
            }) => {
                let b = body.face(face).unwrap().bounding_box().unwrap();
                assert!(
                    b.min().z > 97.0 && b.max().z < 99.0 && b.max().y < -39.0,
                    "d {d}: {face:?} is no wall of the pocket"
                );
            }
            other => panic!("d {d}: {:?}", other.map(|m| vol(&m.done.body))),
        }
    }
}

/// Where a flat just touches a cone's top rim, at round 1 to 7.
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_small_radii() {
    for r in 1..=7 {
        rounds_as_derived(r);
    }
}

/// Round 0.25 (row PF7109), here and 2000 and 16384 along x. The two rounds' nets are 2e-6 apart where their
/// surfaces touch, so the nets' own section passes that point 2.7e-3 by and used to end 3e-3 short
/// of it. The volume is integrated as [`ROUNDED`]'s, the same to 1e-6 at three orders of the rule.
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_a_quarter() {
    for x in [0.0, 2000.0, 16384.0] {
        let body = touching_at(x);
        let edges = rim_and_outline(&body, 50.0);
        let what = format!("r 0.25 at x {x}");
        rounds_to(&body, &edges, [50.0, 0.25], 1_602_065.981_851, &what);
    }
}

/// As the small radii, radii 8 to 14.
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_middle_radii() {
    for r in 8..=14 {
        rounds_as_derived(r);
    }
}

/// As the small radii, radii 15 to 20.
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_large_radii() {
    for r in 15..=20 {
        rounds_as_derived(r);
    }
}

/// Nothing stands in for an edge between the flat and the top, so nothing is cut there: a block
/// beside the body (x from 92, clear of the flat and the top by 0.1) and a bar from it towards the
/// touching point, in the corner between the two planes, stay as they are, and the rounds take
/// off what they take without them. The pin, whose cut runs along that corner, refuses this
/// (`CornerUnsupported`).
#[test]
fn a_bar_in_the_corner_of_the_flat_and_the_top_stays() {
    let plain = cone_with_a_flat_touching_its_rim();
    let taken = vol(&plain) - ROUNDED[4];
    let body = op(
        &plain,
        &block([92.0, 0.0, 0.0], [48.0, 49.9, 99.9]),
        BooleanOp::Union,
    );
    let body = op(
        &body,
        &block([89.0, 49.0, 99.0], [6.0, 0.8, 0.8]),
        BooleanOp::Union,
    );
    let edges = rim_and_outline(&body, 50.0);
    rounds_to(&body, &edges, [50.0, 5.0], vol(&body) - taken, "bar");
}

/// A lone vertex over the top, where the cone would go on and the outline's round takes the space: it
/// is no part of the body and stays, and the body is the one without it.
#[test]
fn a_lone_vertex_in_the_space_the_rounds_take_stays() {
    let d = 49.0;
    let plain = cone_cut_at(d);
    let at = Point3::new(8.5, 48.95, 100.5);
    let mut draft = plain.edit();
    let v = draft.add_vertex(VertexRecord::new(at)).unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.lone_vertices.push(v);
    draft.add_shell(shell).unwrap();
    let body = draft.finish(&Document::default()).unwrap().0;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let of = |b: &Brep| round(b, rim_and_outline(b, d), 2.0, proofs).unwrap();
        let (without, made) = (of(&plain), of(&body));
        let out = &made.done.body;
        let lone = out.shells().flat_map(scx_brep::Shell::lone_vertices);
        assert_eq!(lone.map(scx_brep::Vertex::point).collect::<Vec<_>>(), [at]);
        assert_eq!(vol(out).to_bits(), vol(&without.done.body).to_bits());
        assert_eq!(out.faces().len(), without.done.body.faces().len());
    }
}
