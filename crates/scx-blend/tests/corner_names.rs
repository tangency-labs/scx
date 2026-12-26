// Written for solidcorex. Apache-2.0.
//! The shape a blend says each corner got (row `PF8615`, Brett D152, [`Blended::corners`]): one
//! body a name, each also measured. The faces named are the ones the shape has, at the corner;
//! the volume is the shape's own where it has a closed form, else the one its own test proves.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, ChamferCorner, CornerShape, InsertError,
    MixedChamfers, SetBack, Size, TurnChoice, blend_with,
};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, SmoothOrder};

use crate::corner_style::{block, stepped};
use crate::swept_turn::{BASE, boss, bx, op};

/// The section a round of radius 1 takes off a square edge.
const A: f64 = 1.0 - PI / 4.0;

/// A corner to be named: its place, its shape, its faces' kinds.
type Named = ([f64; 3], CornerShape, &'static str);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn run(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    with_cx(|cx| blend_with(b, asks, opts, cx))
}

/// The edge of `b` whose middle is `q`.
fn edge(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-7
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

fn ask(edges: Vec<EdgeId>, size: Size, section: Section) -> BlendAsk {
    BlendAsk {
        edges,
        size,
        section,
    }
}

/// A round per edge middle and radius.
fn rounds(b: &Brep, at: &[([f64; 3], f64)]) -> Vec<BlendAsk> {
    at.iter()
        .map(|&(q, r)| ask(vec![edge(b, q)], Size::Radius(mm(r)), Section::Circle))
        .collect()
}

/// An equal chamfer per edge middle and distance.
fn chamfers(b: &Brep, at: &[([f64; 3], f64)]) -> Vec<BlendAsk> {
    at.iter()
        .map(|&(q, d)| {
            let size = Size::Chamfer(Chamfer::Equal(mm(d)));
            ask(vec![edge(b, q)], size, Section::Chord)
        })
        .collect()
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        rel,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Nurbs(_) => "net",
        Surface::Procedural(_) => "swept",
        _ => "other",
    }
}

/// `got`, the blend of `body`, names exactly the corners `want` (in the order of their places),
/// each by the vertex of `body` at its place and by faces of the blended body of the kinds said,
/// each of them reaching within `near` of the corner.
fn stated(what: &str, body: &Brep, got: &Blended, want: &[Named], near: f64) {
    let out = &got.done.body;
    let mut corners: Vec<_> = got.corners.iter().collect();
    corners.sort_by(|a, b| {
        let key = |p: Point3| [p.x, p.y, p.z];
        key(a.at()).partial_cmp(&key(b.at())).unwrap()
    });
    let said: Vec<_> = corners
        .iter()
        .map(|c| {
            let kinds: Vec<_> = c
                .faces()
                .iter()
                .map(|&f| kind(out.face(f).expect("a face of the body").surface()))
                .collect();
            let q = c.at();
            ([q.x, q.y, q.z], c.shape(), kinds.join(" "))
        })
        .collect();
    let same = said.len() == want.len()
        && said.iter().zip(want).all(|(a, b)| {
            let off = (0..3).map(|i| (a.0[i] - b.0[i]).abs()).fold(0.0, f64::max);
            off < 1e-6 && a.1 == b.1 && a.2 == b.2
        });
    assert!(same, "{what}: {said:?}");
    for c in corners {
        assert_eq!(body.vertex(c.vertex()).unwrap().point(), c.at(), "{what}");
        for &f in c.faces() {
            let face = out.face(f).unwrap();
            let reach = (face.loops().flat_map(scx_brep::Loop::uses))
                .flat_map(|u| [u.edge().start().point(), u.edge().end().point()])
                .map(|q| (q - c.at()).length())
                .fold(f64::INFINITY, f64::min);
            assert!(reach <= near, "{what}: a face {reach} off its corner");
        }
    }
}

/// [`stated`], and the body is a solid with no finding, of volume `v`.
fn names(what: &str, body: &Brep, got: &Blended, want: &[Named], near: f64, v: f64) {
    stated(what, body, got, want, near);
    let out = &got.done.body;
    let found = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
    assert!(
        found.class == Class::Solid && found.list.is_empty(),
        "{what}: {found:?}"
    );
    let got_v = vol(out);
    assert!((got_v - v).abs() < 1e-5, "{what}: {got_v}, not {v}");
}

/// Rounds of a cube's corner: their radii and options, then the shape, its faces, the volume.
type Rounded<'a> = (
    &'a str,
    [f64; 3],
    &'a BlendOptions,
    CornerShape,
    &'static str,
    f64,
);

const C: [f64; 3] = [20.0; 3];
const CUBE: [[f64; 3]; 3] = [[10.0, 20.0, 20.0], [20.0, 10.0, 20.0], [20.0, 20.0, 10.0]];

fn on_cube(size: [f64; 3]) -> Vec<([f64; 3], f64)> {
    CUBE.into_iter().zip(size).collect()
}

/// A cube's corner of rounds: a ball, two in a mitre, a setback asked, and radii of two sizes
/// and three. Two of 2 and one of 3 are no ball's (the larger is under twice the pair) and no
/// patch's: the 3 goes first and the pair rolls round it, and the corner is still the vertex of
/// the cube, that the second pass never saw.
#[test]
fn a_cube_s_rounds_are_named() {
    use CornerShape as S;
    let cube = block([0.0; 3], [20.0; 3]);
    let setback = BlendOptions {
        setbacks: CUBE
            .iter()
            .map(|&q| SetBack {
                edge: edge(&cube, q),
                vertex: None,
                distance: mm(6.0),
            })
            .collect(),
        ..BlendOptions::default()
    };
    let auto = BlendOptions::default();
    let ball = 16.0 * A * 48.0 + 64.0 * (1.0 - PI / 6.0);
    let mitre = 16.0 * A * 40.0 - 64.0 * (5.0 / 3.0 - FRAC_PI_2);
    let nets = "net net net net net net";
    let cases: [Rounded<'_>; 5] = [
        (
            "ball",
            [4.0; 3],
            &auto,
            S::RollingBall,
            "sphere",
            8000.0 - ball,
        ),
        // the set-back patches are of degree 9 (row PF8801); at the least degree certified, the
        // pin's rule, 7883.222709 here and 7878.156607 for "2 3 4"
        ("asked", [3.0; 3], &setback, S::Setback, nets, 7_883.183_215),
        (
            "2 2 5",
            [2.0, 2.0, 5.0],
            &auto,
            S::RollingBall,
            "torus",
            7_860.807_317,
        ),
        (
            "2 3 4",
            [2.0, 3.0, 4.0],
            &auto,
            S::UnequalPatch,
            nets,
            7_878.109_629,
        ),
        (
            "2 2 3",
            [2.0, 2.0, 3.0],
            &auto,
            S::UnequalInPasses,
            "swept",
            7_928.743_041,
        ),
    ];
    for (what, r, opts, shape, faces, v) in cases {
        let got = run(&cube, &rounds(&cube, &on_cube(r)), opts).unwrap();
        names(what, &cube, &got, &[(C, shape, faces)], 12.0, v);
    }
    let two = rounds(&cube, &on_cube([4.0; 3])[..2]);
    let got = run(&cube, &two, &auto).unwrap();
    names(
        "mitre",
        &cube,
        &got,
        &[(C, S::Mitre, "")],
        0.0,
        8000.0 - mitre,
    );
}

/// Three chamfers of 3 at a cube's corner, run on to their apex and cut off by the facet: of the
/// corner's cube of side `d` the first keeps the quarter where every two coordinates (from the
/// far corner) sum to `d` or more, the second the sixth where all three sum to `2 d`.
#[test]
fn chamfers_are_named_by_their_apex_and_their_facet() {
    let cube = block([0.0; 3], [20.0; 3]);
    let asks = chamfers(&cube, &on_cube([3.0; 3]));
    let prisms = 3.0 * 17.0 * 4.5;
    for (how, shape, faces, kept) in [
        (ChamferCorner::Mitre, CornerShape::ChamferApex, "", 0.25),
        (
            ChamferCorner::Facet,
            CornerShape::ChamferFacet,
            "plane",
            1.0 / 6.0,
        ),
    ] {
        let opts = BlendOptions {
            chamfer_corner: how,
            ..BlendOptions::default()
        };
        let got = run(&cube, &asks, &opts).unwrap();
        let v = 8000.0 - prisms - 27.0 * (1.0 - kept);
        names(
            &format!("{how:?}"),
            &cube,
            &got,
            &[(C, shape, faces)],
            6.0,
            v,
        );
    }
}

/// Rounds and blends of both bends: the ball rolled in two passes where two rounds of one bend
/// are equal, one patch of three radii, of curvature rounds and beside an edge left sharp, two
/// passes over the cusp of rounds that leave along one tangent, and the flat face of two chamfers.
#[test]
fn corners_of_both_bends_are_named() {
    use CornerShape as S;
    let auto = BlendOptions::default();
    let (b, at) = stepped();
    let at = [at.x, at.y, at.z];
    let on = |r: [f64; 3]| {
        let q = [[15.0, -10.0, 10.0], [22.5, 0.0, 10.0], [15.0, 0.0, 15.0]];
        rounds(&b, &q.into_iter().zip(r).collect::<Vec<_>>())
    };
    let got = run(&b, &on([2.0; 3]), &auto).unwrap();
    names(
        "2 2 2",
        &b,
        &got,
        &[(at, S::RollingBall, "torus")],
        4.0,
        8_995.842_455,
    );
    let got = run(&b, &on([2.0, 3.0, 4.0]), &auto).unwrap();
    names(
        "2 3 4",
        &b,
        &got,
        &[(at, S::MixedPatch, "net")],
        8.0,
        8_951.069_301,
    );

    let b = crate::mixed_setback::step();
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let q = [[22.5, 0.0, 10.0], [15.0, 10.0, 10.0], [15.0, 0.0, 15.0]];
    let asks = q.map(|q| ask(vec![edge(&b, q)], Size::Radius(mm(2.0)), g2));
    let got = run(&b, &asks, &auto).unwrap();
    let patch = [([15.0, 0.0, 10.0], S::MixedPatch, "net net net net net net")];
    names("G2", &b, &got, &patch, 6.0, 8_999.292_855);

    // one edge left sharp: a patch too
    let b = boss();
    let (foot, up) = ([25.0, 15.0, 10.0], [25.0, 20.0, 12.5]);
    let at = [25.0, 20.0, 10.0];
    let got = run(&b, &rounds(&b, &[(foot, 2.0), (up, 3.0)]), &auto).unwrap();
    let patch = [(at, S::MixedPatch, "net")];
    names("foot 2, upright 3", &b, &got, &patch, 5.0, 12_499.205_848);

    // the peg's rails cross at a cusp, and the inward round rolls on over the outward one
    let b = crate::rails_cross::peg();
    let front = edge(&b, [20.0, 0.0, 10.0]);
    let size = Size::Radius(mm(2.0));
    let asks = [ask(
        vec![front, edge(&b, [32.0, 8.0, 10.0])],
        size,
        Section::Circle,
    )];
    let got = run(&b, &asks, &auto).unwrap();
    let cusp = [([40.0, 0.0, 10.0], S::MixedInPasses, "")];
    names("peg", &b, &got, &cusp, 0.0, 9_399.383_266);

    let b = crate::chamfer_pair_corner::l_block(FRAC_PI_2, 20.0);
    let flat = BlendOptions {
        mixed_chamfers: MixedChamfers::Flat,
        ..BlendOptions::default()
    };
    let asks = chamfers(&b, &[([0.0, 0.0, 10.0], 2.0), ([0.0, 10.0, 0.0], 1.0)]);
    let got = run(&b, &asks, &flat).unwrap();
    let v = 10_000.0 + 0.5 * (20.0 - 80.0) + 2.0 / 6.0;
    names(
        "flat",
        &b,
        &got,
        &[([0.0; 3], S::MixedFlatEnd, "plane")],
        3.0,
        v,
    );
}

/// The plan's route is not the record's: `MitreFirst` plans mitres, which the notch beside the
/// boss refuses, and every turn is built swept.
#[test]
fn a_turn_planned_a_mitre_and_built_swept_is_named_swept() {
    let notch = bx([8.4, 3.4, 8.0], [5.0, 5.0, 3.0]);
    let b = op(&boss(), &notch, BooleanOp::Subtract);
    let edges = BASE.iter().map(|&q| edge(&b, q)).collect();
    let asks = [ask(edges, Size::Radius(mm(2.0)), Section::Circle)];
    let first = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    let got = run(&b, &asks, &first).unwrap();
    let swept = [[15.0, 10.0], [15.0, 20.0], [25.0, 10.0], [25.0, 20.0]]
        .map(|[x, y]| ([x, y, 10.0], CornerShape::Swept, "torus"));
    let v = 12_450.0 + 160.0 * A + 16.0 * PI * (5.0 / 6.0 - PI / 4.0);
    names("notched", &b, &got, &swept, 2.0 + 1e-9, v);
}

/// Two foot blends at a post beside an opening: the rounds end apart, on a flat end each; the
/// chamfers run on over the opening until they meet, `s^3 / 6` more.
#[test]
fn foot_blends_beside_an_opening_are_named() {
    let b = crate::separate_ends::post_foot(true);
    let edges = crate::separate_ends::foot_edges(&b).to_vec();
    let at = [10.0, 10.0, 4.0];
    let auto = BlendOptions::default();
    let round = [ask(edges.clone(), Size::Radius(mm(2.0)), Section::Circle)];
    let got = run(&b, &round, &auto).unwrap();
    let ends = [(at, CornerShape::SeparateEnds, "")];
    names("rounds", &b, &got, &ends, 1e-9, 12_900.0 + 80.0 * A);
    let size = Size::Chamfer(Chamfer::Equal(mm(3.0)));
    let got = run(&b, &[ask(edges, size, Section::Chord)], &auto).unwrap();
    let v = 12_900.0 + 90.0 + 4.5;
    let apex = [(at, CornerShape::ChamferApex, "")];
    names("chamfers", &b, &got, &apex, 1e-9, v);
}

/// A round of 2 run over an arc of 0.5: the bridge. The wall rounds of a scalloped knob, 1 beside
/// its rim's 3.5, run on up the rim's mitres; the rim's other corners are mitres
/// (the body itself is `curved_rim`'s, measured there).
#[test]
fn a_bridge_and_a_curved_rim_s_passes_are_named() {
    let (b, _, v, asks) = crate::tight_on_wall_edge::bridged_kite();
    let got = run(&b, &asks, &BlendOptions::default()).unwrap();
    let [c] = got.corners.as_slice() else {
        panic!("{:?}", got.corners);
    };
    assert_eq!((c.shape(), c.faces().len()), (CornerShape::Bridge, 1));
    // the arc's two ends are one corner, told by one of them
    let arc = asks[0].edges[1];
    let ends = b.edge(arc).unwrap().ends();
    assert!(ends.contains(&v) && ends.contains(&c.vertex()));

    // the scallop's side meets the knob's at (+-7.838, 18.4), turned with the scallop
    let k = crate::curved_rim::knob(5, 0.0, 3);
    let (asks, opts) = crate::curved_rim::knob_asks(&k, 1.0);
    let got = run(&k.body, &asks, &opts).unwrap();
    let mitre = |x, y| ([x, y, 15.0], CornerShape::Mitre, "");
    let passes = |x, y| ([x, y, 15.0], CornerShape::CurvedRimInPasses, "swept");
    let want = [
        mitre(-19.921_628_566, -1.768_817_484),
        mitre(-17.156_620_896, -10.278_636_068),
        mitre(-15.077_251_234, 13.140_642_877),
        mitre(-7.838_367_177, 18.4),
        mitre(-4.473_876_388, -19.493_189_325),
        passes(4.473_876_388, -19.493_189_325),
        mitre(7.838_367_177, 18.4),
        mitre(15.077_251_234, 13.140_642_877),
        passes(17.156_620_896, -10.278_636_068),
        mitre(19.921_628_566, -1.768_817_484),
    ];
    stated("knob", &k.body, &got, &want, 8.0);
}

/// Two rounds of 4 at a corner of a plate 3 thick, wider than its side faces: cut with whole
/// solids, so no step makes the corner. It is stated all the same, as another, with no faces. At
/// height `u` over the balls' centres each round takes `4 - sqrt(16 - u^2)` off its side, over
/// `u` from 1 to 4.
#[test]
fn a_corner_cut_with_whole_solids_is_named_another() {
    let b = block([0.0; 3], [20.0, 20.0, 3.0]);
    let asks = rounds(&b, &[([10.0, 20.0, 3.0], 4.0), ([20.0, 10.0, 3.0], 4.0)]);
    let got = run(&b, &asks, &BlendOptions::default()).unwrap();
    let j = 4.0 * PI - 0.5 * 15.0_f64.sqrt() - 8.0 * fmath::asin(0.25);
    let (g, g2) = (12.0 - j, 96.0 - 8.0 * j - 21.0);
    let other = [([20.0, 20.0, 3.0], CornerShape::Other, "")];
    names("plate", &b, &got, &other, 0.0, 1200.0 - 40.0 * g + g2);
}
