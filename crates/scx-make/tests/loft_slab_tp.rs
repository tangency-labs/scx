// Written for solidcorex. Apache-2.0.
//! Truth tests for a loft through parallel sections (TP-sctests-b, research 81 §48; 83 §5;
//! `PF949`): the pin's `skin_parallel_sections`, and the six lofts of squares `PF949` measured.
//!
//! The carved top: six rectangles on the planes `z = 0 .. 10` whose sides
//! step widely sideways for small steps up near the first (a carved top: 0.6 high for 16 in)
//! are lofted; a skin parameterised by chord length overshoots its first plane there. Truth:
//! every point of every wall lies between the first and last planes, and the loft's union with
//! a slab whose top is its first plane's face has the sum of their volumes (they share only
//! that face). No number of it is read from the pin or from a run of scx.
//!
//! The others stay between their end planes at the chord lengths, so they keep them. Their volumes
//! are the pin's own (a skin has no closed form that doesn't assume its parameters) and, apart
//! from both kernels' mass properties, the flux of the walls integrated here.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_curve::Curve;
use scx_make::PatchSide;
use scx_make::loft::{Loft, LoftEnd, LoftRules, Section, loft, loft_sheet};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::made::block;

/// (height, half-length, half-width, shift along x) of each section, as a carved top's.
const SECTIONS: [(f64, f64, f64, f64); 6] = [
    (0.0, 200.0, 150.0, 0.0),
    (0.6, 184.0, 132.0, 6.0),
    (3.2, 160.0, 105.0, 23.0),
    (6.4, 120.0, 68.0, 43.0),
    (8.8, 90.0, 45.0, 58.0),
    (10.0, 66.0, 30.0, 68.0),
];

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn rectangle(a: f64, b: f64, dx: f64) -> Vec<Segment> {
    let p = [
        Point2::new(dx - a, -b),
        Point2::new(dx + a, -b),
        Point2::new(dx + a, b),
        Point2::new(dx - a, b),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn carved_top() -> (Brep, Vec<scx_brep::FaceId>) {
    let sections: Vec<Section> = SECTIONS
        .iter()
        .map(|&(z, a, b, dx)| Section::new(level(z), rectangle(a, b, dx)))
        .collect();
    let m = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    (m.body, m.faces.walls)
}

fn area_of(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-11).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    area(b, rel, scratch, budget, &Stop::new()).unwrap().value
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The carved top's chord-length skin dips below its first plane, so it is skinned at its planes'
/// heights, where each wall's height is linear across the sections (81 §34c).
#[test]
fn a_loft_through_parallel_sections_stays_between_its_end_planes() {
    let (body, walls) = carved_top();
    assert_eq!(format!("{body:?}"), format!("{:?}", carved_top().0));
    assert!(!walls.is_empty());
    let top = SECTIONS[5].0;
    let slack = 64.0 * f64::EPSILON * 300.0;
    for w in walls {
        let face = body.face(w).unwrap();
        let Surface::Nurbs(n) = face.surface() else {
            panic!("a NURBS wall");
        };
        let d = n.domain();
        let (a, b) = (d.min(), d.max());
        for i in 0..=40 {
            for j in 0..=40 {
                let u = a.x + (b.x - a.x) * f64::from(i) / 40.0;
                let v = a.y + (b.y - a.y) * f64::from(j) / 40.0;
                let p = n.point([u, v], [Approach::Above; 2]).unwrap();
                assert!(
                    p[2] >= -slack && p[2] <= top + slack,
                    "{w:?} at ({u}, {v}): height {} leaves [0, {top}]",
                    p[2]
                );
            }
        }
    }
}

/// The slab's top met the overshooting walls below the loft's first plane, where the plane
/// and wall pair was unresolved; with the walls inside their planes (81 §34c) it meets the
/// loft only on its first cap, whose NURBS edges the coplanar contact does not place yet.
#[test]
#[ignore = "limit: the slab's top is coplanar with the loft's first cap, bounded by NURBS edges (the sections' lines in the skin's form); the union answers Unsupported(Nurbs) at the skin's edge 0, step 5 work (81 §34c; the SsiPair refusal of 81 §48 was the wall overshoot, fixed)"]
fn a_loft_united_with_a_slab_under_its_first_section_sums_their_volumes() {
    let (skin, _) = carved_top();
    let v_skin = vol(&skin);
    let frame = Frame::new(
        Point3::new(-260.0, -200.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let slab = block(
        &frame,
        [
            Length::from_mm(520.0),
            Length::from_mm(400.0),
            Length::from_mm(5.0),
        ],
        &Document::default(),
    )
    .unwrap()
    .body;
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let joined = boolean(&slab, &skin, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let want = 520.0 * 400.0 * 5.0 + v_skin;
    let v = vol(&joined);
    assert!(
        (v - want).abs() <= 1e-7 * want,
        "union {v}, slab + loft {want}"
    );
}

/// (x, y, side, z) of a square by its low corner.
type Square = [f64; 4];

fn flat(&[x, y, s, z]: &Square) -> Section {
    let p = [(x, y), (x + s, y), (x + s, y + s), (x, y + s)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
    Section::new(level(z), sides.collect::<Vec<_>>())
}

fn lofted(sections: &[Section]) -> Brep {
    made(sections, &Loft::new(LoftRules::as_saved()))
}

fn made(sections: &[Section], how: &Loft) -> Brep {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    loft(sections, how, &mut plain.cx(&doc)).unwrap().body
}

/// The 5-point Gauss-Legendre rule on `[-1, 1]`: exact to degree 9.
const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// The volume between horizontal caps inside the NURBS walls of `b`: the flux of `(x, 0, 0)`
/// through them, which no cap adds to. Exact for polynomial walls of degree 3 each way.
fn within(b: &Brep) -> f64 {
    let mut sum = 0.0;
    for f in b.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            continue;
        };
        let even = |w: &f64| (w - 1.0).abs() <= 1e-14;
        assert!(
            n.weights().is_none_or(|w| w.rows().flatten().all(even)),
            "{n:?}"
        );
        let (us, vs) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
        for (u, v) in us
            .windows(2)
            .flat_map(|u| vs.windows(2).map(move |v| (u, v)))
        {
            let (du, dv) = ((u[1] - u[0]) / 2.0, (v[1] - v[0]) / 2.0);
            for (a, b) in GAUSS.iter().flat_map(|a| GAUSS.iter().map(move |b| (a, b))) {
                if du * dv > 0.0 {
                    let at = [u[0] + du * (1.0 + a.0), v[0] + dv * (1.0 + b.0)];
                    let j = n.jet::<1>(at, [Approach::Above; 2]).unwrap();
                    let (p, su, sv) = (j.point(), j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
                    let x = su[1] * sv[2] - su[2] * sv[1];
                    sum += p[0] * x * a.1 * b.1 * du * dv;
                }
            }
        }
    }
    sum
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want.abs(), "{got} vs {want}");
}

/// The pin's closed cubic through sixteen even points of the unit circle (its
/// `interpolate_points`), which is not part of scx: the control points, on even knots.
const ROUND: [[f64; 2]; 19] = [
    [1.0, 0.0],
    [1.0, 0.1308685170991148],
    [0.9479318715820453, 0.3926525315792328],
    [0.7255156445305616, 0.725513958014551],
    [0.3926462374149944, 0.9479323234818483],
    [4.163336342344337e-17, 1.0260339431257766],
    [-0.3926462374149942, 0.9479319040150458],
    [-0.7255156445305615, 0.7255156358817614],
    [-0.9479318715820454, 0.39264623957719447],
    [-1.0260340642089774, 1.249000902703301e-16],
    [-0.9479318715820455, -0.39264623957719424],
    [-0.7255156445305614, -0.7255156358817613],
    [-0.39264623741499494, -0.9479319040150453],
    [-6.38378239159465e-16, -1.0260339431257766],
    [0.3926462374149936, -0.9479323234818484],
    [0.7255156445305608, -0.725513958014551],
    [0.9479318715820455, -0.3926525315792338],
    [1.0, -0.1308685170991148],
    [1.0, 0.0],
];

/// The knots of [`ROUND`].
fn knots() -> Vec<f64> {
    let inner = (0..=16).map(|i| f64::from(i) / 16.0);
    [0.0; 3].into_iter().chain(inner).chain([1.0; 3]).collect()
}

/// [`ROUND`] about the z axis at height `z`, `r` times its size.
fn ring(z: f64, r: f64) -> Vec<PatchSide> {
    let at = ROUND.iter().map(|p| [r * p[0], r * p[1], z]).collect();
    let c = NurbsCurve::new(KnotVector::new(3, knots()).unwrap(), at, None).unwrap();
    vec![PatchSide::new(
        Curve::Nurbs(c.into()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )]
}

/// The same curve as a section of its sixteen Bezier pieces, each by its polar form.
fn pieces(z: f64, r: f64) -> Section {
    let u = knots();
    let polar = |k: usize, t: [f64; 3]| {
        let mut d: Vec<[f64; 2]> = ROUND[k - 3..=k].to_vec();
        for (s, t) in t.into_iter().enumerate() {
            for j in (s + 1..4).rev() {
                let (lo, hi) = (u[k - 3 + j], u[k + j - s]);
                let a = (t - lo) / (hi - lo);
                d[j] = [0, 1].map(|i| (1.0 - a) * d[j - 1][i] + a * d[j][i]);
            }
        }
        Point2::new(r * d[3][0], r * d[3][1])
    };
    let starts: Vec<Point2> = (3..19).map(|k| polar(k, [u[k]; 3])).collect();
    let piece = |i: usize| {
        let (a, b) = (u[i + 3], u[i + 4]);
        let (c, d) = (polar(i + 3, [a, a, b]), polar(i + 3, [a, b, b]));
        Segment::cubic(starts[i], c, d, starts[(i + 1) % 16])
    };
    Section::new(level(z), (0..16).map(piece).collect::<Vec<_>>())
}

/// (height, radius): a waist that the planes' heights would pinch through its axis, and four
/// uneven sections that they would swell by 29%.
const WAIST: [(f64, f64); 3] = [(0.0, 20.0), (5.0, 10.0), (40.0, 20.0)];
const BULGE: [(f64, f64); 4] = [(0.0, 30.0), (10.0, 50.0), (60.0, 15.0), (80.0, 25.0)];

/// The pin's test of the same name: its skin is of the closed curves whole, as scx's sheet is.
/// The solid is of the curves' pieces, whose control points give chord lengths of their own, and
/// is compared with the pin's `loft` of the same pieces. Each volume is also the walls' flux.
#[test]
fn lofts_that_stay_between_their_end_planes_keep_their_chord_length_shape() {
    for (sections, whole, pieced) in [
        (&WAIST[..], 16791.357595192487, 16667.2892911046),
        (&BULGE[..], 272283.3927004977, 272870.491599361),
    ] {
        let rings: Vec<_> = sections.iter().map(|&(z, r)| ring(z, r)).collect();
        let cx = &mut PlainCx::new();
        let sheet = loft_sheet(
            &rings,
            3,
            [scx_make::loft::Leave::default(); 2],
            &mut cx.cx(&Document::default()),
        )
        .unwrap();
        near(within(&sheet.body).abs(), whole, 1e-9);
        let solid = lofted(
            &sections
                .iter()
                .map(|&(z, r)| pieces(z, r))
                .collect::<Vec<_>>(),
        );
        near(within(&solid), pieced, 1e-9);
        near(vol(&solid), pieced, 1e-9);
    }
}

/// The same two through true circles: a wall of revolution whose radius and height are the
/// polynomials through the sections' at the chord lengths of their control points.
#[test]
fn lofts_through_circles_keep_their_chord_length_shape() {
    for (sections, want) in [
        (&WAIST[..], 17876.631395458637),
        (&BULGE[..], 267653.9515504667),
    ] {
        let circle = |&(z, r): &(f64, f64)| {
            let c = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
            Section::new(level(z), vec![c])
        };
        let body = lofted(&sections.iter().map(circle).collect::<Vec<_>>());
        near(vol(&body), turned(sections), 1e-9);
        near(vol(&body), want, 1e-9);
    }
}

/// `π ∫ r² dz` of the Lagrange polynomials `r(v)` and `z(v)` through `sections`, at the mean of
/// the chord-length parameters of a circle's control points: five on it and four on the corners
/// of its square, `√2` as far out.
fn turned(sections: &[(f64, f64)]) -> f64 {
    let at = |far: f64| {
        let mut t = vec![0.0];
        for w in sections.windows(2) {
            let d = (w[1].0 - w[0].0).hypot(far * (w[1].1 - w[0].1));
            t.push(t[t.len() - 1] + d);
        }
        let all = t[t.len() - 1];
        t.into_iter().map(move |x| x / all)
    };
    let mean = at(1.0)
        .zip(at(2.0_f64.sqrt()))
        .map(|(a, b)| (5.0 * a + 4.0 * b) / 9.0);
    let v: Vec<f64> = mean.collect();
    let basis = |k: usize, t: f64| {
        let others = (0..v.len()).filter(|&j| j != k);
        others.map(|j| (t - v[j]) / (v[k] - v[j])).product::<f64>()
    };
    let slope = |k: usize, t: f64| {
        let others = || (0..v.len()).filter(|&j| j != k);
        let one = |i: usize| {
            let rest = others().filter(|&j| j != i);
            rest.map(|j| (t - v[j]) / (v[k] - v[j])).product::<f64>() / (v[k] - v[i])
        };
        others().map(one).sum::<f64>()
    };
    let on = |t: f64| {
        let r: f64 = (0..v.len()).map(|k| sections[k].1 * basis(k, t)).sum();
        let dz: f64 = (0..v.len()).map(|k| sections[k].0 * slope(k, t)).sum();
        r * r * dz
    };
    let half: f64 = GAUSS
        .iter()
        .map(|&(x, w)| w * on(f64::midpoint(x, 1.0)))
        .sum();
    std::f64::consts::PI * half / 2.0
}

/// Lofts of squares with the pin's volume and its walls' area. Only the last has sections an even
/// way apart, where the chord lengths are the heights.
#[test]
fn lofts_of_squares_between_their_end_planes_are_the_pin_s() {
    let cases: [(&[Square], f64, f64); 4] = [
        (
            &[
                [0.0, 0.0, 10.0, 0.0],
                [1.0, 1.0, 8.0, 2.0],
                [0.0, 0.0, 10.0, 10.0],
            ],
            667.5421958453114,
            343.21927760847747,
        ),
        (
            &[
                [0.0, 0.0, 10.0, 0.0],
                [1.0, 1.0, 8.0, 5.0],
                [2.0, 1.0, 9.0, 12.0],
            ],
            853.7851302209219,
            412.825964896182,
        ),
        (
            &[
                [0.0, 0.0, 10.0, 0.0],
                [1.0, 1.0, 8.0, 5.0],
                [-1.0, -1.0, 12.0, 9.0],
                [0.0, 0.0, 10.0, 16.0],
            ],
            1842.3163131969973,
            729.8087555293286,
        ),
        (
            &[
                [0.0, 0.0, 10.0, 0.0],
                [1.0, 1.0, 8.0, 5.0],
                [0.0, 0.0, 10.0, 10.0],
            ],
            754.6666666666667,
            356.25160234013526,
        ),
    ];
    for (squares, volume, walls) in cases {
        let body = lofted(&squares.iter().map(flat).collect::<Vec<_>>());
        near(vol(&body), volume, 1e-9);
        near(within(&body), volume, 1e-9);
        let caps = squares[0][2].powi(2) + squares[squares.len() - 1][2].powi(2);
        near(area_of(&body) - caps, walls, 1e-9);
        let cx = &mut PlainCx::new();
        let found = check(&body, &mut cx.cx(&Document::default()), Scope::Import).unwrap();
        assert!(found.is_clean(), "{found:?}");
    }
}

/// Sections an even way apart, whose chord lengths are the heights: the walls are the ones made
/// when every loft was skinned at its heights, to the last bit.
#[test]
fn evenly_spaced_sections_keep_their_walls_bit_for_bit() {
    let squares = [
        [0.0, 0.0, 10.0, 0.0],
        [1.0, 1.0, 8.0, 5.0],
        [0.0, 0.0, 10.0, 10.0],
    ];
    let body = lofted(&squares.iter().map(flat).collect::<Vec<_>>());
    let column = |x: f64, y: f64| {
        let mid = |c: f64| if c == 0.0 { 2.0 } else { 8.0 };
        [
            [x, y, 0.0],
            [mid(x), mid(y), 5.000000000000001],
            [x, y, 10.0],
        ]
    };
    let corners = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)].map(|(x, y)| column(x, y));
    let walls: Vec<_> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some(n),
            _ => None,
        })
        .collect();
    assert_eq!(walls.len(), 4);
    for (i, n) in walls.into_iter().enumerate() {
        assert_eq!(n.knots(ParamAxis::V), [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        assert_eq!(
            n.points().points(),
            [corners[i], corners[(i + 1) % 4]].concat()
        );
    }
}

/// Square ends are put on the skin the rule keeps: the pin's volumes at weight 1.
#[test]
fn square_ends_are_on_the_chord_length_skin() {
    let squares = [
        [0.0, 0.0, 10.0, 0.0],
        [1.0, 1.0, 8.0, 2.0],
        [0.0, 0.0, 10.0, 10.0],
    ];
    let sections: Vec<_> = squares.iter().map(flat).collect();
    let square = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    for (start, end, want) in [
        (square, LoftEnd::Free, 421.72999124203466),
        (LoftEnd::Free, square, 779.1362734236752),
        (square, square, 673.2948596613103),
    ] {
        let body = made(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_ends(start, end),
        );
        near(vol(&body), want, 1e-9);
        near(within(&body), want, 1e-9);
    }
}

/// Sections on planes that are not parallel have no heights: the middle one rises 1 along x.
#[test]
fn sections_on_turned_planes_are_at_their_chord_lengths() {
    let mut sections = [
        [0.0, 0.0, 10.0, 0.0],
        [1.0, 1.0, 8.0, 5.0],
        [2.0, 1.0, 9.0, 12.0],
    ]
    .iter()
    .map(flat)
    .collect::<Vec<_>>();
    let long = 65f64.sqrt();
    let tilted = Frame::new(
        Point3::new(1.0, 1.0, 5.0),
        Vec3::new(-1.0, 0.0, 8.0),
        Vec3::new(8.0, 0.0, 1.0),
    );
    let p = [(0.0, 0.0), (long, 0.0), (long, 8.0), (0.0, 8.0)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
    sections[1] = Section::new(tilted.unwrap(), sides.collect::<Vec<_>>());
    near(vol(&lofted(&sections)), 854.7564016565178, 1e-9);
}

/// The carved top's sheet takes the heights as its solid does, to the pin's volume.
#[test]
fn a_sheet_that_leaves_the_slab_takes_the_heights_too() {
    let (body, _) = carved_top();
    near(vol(&body), 499287.6585096414, 1e-9);
    let rings: Vec<Vec<PatchSide>> = SECTIONS
        .iter()
        .map(|&(z, a, b, dx)| {
            let p = [
                [dx - a, -b, z],
                [dx + a, -b, z],
                [dx + a, b, z],
                [dx - a, b, z],
            ];
            let side = |i: usize| {
                let ends = vec![p[i], p[(i + 1) % 4]];
                let c = NurbsCurve::new(
                    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                    ends,
                    None,
                );
                PatchSide::new(
                    Curve::Nurbs(c.unwrap().into()),
                    Extent1d::new(0.0, 1.0).unwrap(),
                )
            };
            (0..4).map(side).collect()
        })
        .collect();
    let cx = &mut PlainCx::new();
    let sheet = loft_sheet(
        &rings,
        3,
        [scx_make::loft::Leave::default(); 2],
        &mut cx.cx(&Document::default()),
    )
    .unwrap();
    near(within(&sheet.body).abs(), 499287.6585096414, 1e-9);
}

/// A closed section's first corner is also its last, so one corner counts twice in the chord
/// lengths: the one before the first given, as in the pin. These are its volumes from each start.
#[test]
fn the_corner_before_the_first_one_counts_twice() {
    let squares = [
        [0.0, 0.0, 10.0, 0.0],
        [1.0, 1.0, 8.0, 5.0],
        [2.0, 1.0, 9.0, 12.0],
    ];
    for (start, want) in [
        853.7851302209219,
        853.8480483422823,
        853.661934993974,
        853.6016115495589,
    ]
    .into_iter()
    .enumerate()
    {
        let from = |q: &Square| {
            let mut s = flat(q);
            s.segments.rotate_left(start);
            s
        };
        near(vol(&lofted(&squares.map(|q| from(&q)))), want, 1e-12);
    }
}

/// Each list of squares would cross its own ends at the chord lengths (the pin's loft did,
/// `bug:loft-crosses-its-own-end`), and at the planes' heights its walls swing past the sections'
/// box (the first list's to x 21.5, where the squares end at 18), as the pin's #24030 says no loft
/// may. The first two, the second the first upside down, take the pin's #29644 chord ends at the
/// end crossed and are the pin's (750.2288720960278 and ...277), Full-clean. The four come back
/// down through their last section even with chord ends, so their walls are made again.
#[test]
fn lofts_that_would_cross_their_own_ends_leave_toward_their_neighbours() {
    let three = [
        [0.0, 0.0, 10.0, 0.0],
        [8.0, 1.0, 8.0, 2.0],
        [8.0, 0.0, 10.0, 10.0],
    ];
    let over = [
        [8.0, 0.0, 10.0, 0.0],
        [8.0, 1.0, 8.0, 8.0],
        [0.0, 0.0, 10.0, 10.0],
    ];
    for squares in [&three[..], &over] {
        let body = lofted(&squares.iter().map(flat).collect::<Vec<_>>());
        near(vol(&body), 750.2288720960278, 1e-12);
        let doc = Document::default();
        let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.is_clean() && found.is_proved(), "{:?}", found.list);
    }
    let four = [three[0], three[1], three[2], [20.0, 0.0, 10.0, 11.0]];
    let body = lofted(&four.iter().map(flat).collect::<Vec<_>>());
    near(vol(&body), 886.243_923_608, 1e-11);
    let doc = Document::default();
    let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
}

/// A wide flare just above the first section: the chord-length skin dips below that section's
/// plane, beside the section, so its first end leaves toward the flare instead (the pin's
/// #29644 chord end, an interior control row behind the first plane), and the loft is the
/// pin's, to the bit. The heights would reach far out sideways.
#[test]
fn a_loft_that_dips_beside_its_first_section_leaves_toward_the_flare() {
    let squares = [
        [-5.0, -5.0, 10.0, 0.0],
        [-20.0, -20.0, 40.0, 0.5],
        [-5.0, -5.0, 10.0, 10.0],
    ];
    let body = lofted(&squares.iter().map(flat).collect::<Vec<_>>());
    near(vol(&body), 10313.57831395218, 1e-12);
    near(within(&body), 10313.57831395218, 1e-9);
}

/// A square, a circle in four arcs and a square. The sections' weights differ, and the pin's
/// volume changes with the place (`bug:loft-shape-depends-on-place`).
#[test]
fn a_loft_is_the_same_wherever_it_stands() {
    let quarters = |r: f64| {
        let at = |i: u8| {
            let a = std::f64::consts::FRAC_PI_2 * (f64::from(i) - 0.5);
            Point2::new(r * a.cos(), r * a.sin())
        };
        let arc = |i| Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: at(i),
            end: at(i + 1),
            sense: Sense::Forward,
        };
        (0..4).map(arc).collect::<Vec<_>>()
    };
    let square = |a: f64| {
        let p = [(a, -a), (a, a), (-a, a), (-a, -a)].map(|(x, y)| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    for z in [60.0, 0.0, -8.0, -16.0, 1000.0] {
        let body = lofted(&[
            Section::new(level(z), square(2.0)),
            Section::new(level(z + 10.0), quarters(2.0)),
            Section::new(level(z + 16.0), square(6.0)),
        ]);
        near(vol(&body), 391.0115763086184, 1e-11);
    }
}

/// An ellipse of half-width `a` along y and half-height `b` along z about `(0, c)` on the plane
/// x = `x`, as twelve cubic pieces through its points at every thirty degrees, each on the
/// ellipse's tangents there (the pin's twelve-point periodic spline).
fn oval(x: f64, a: f64, b: f64, c: f64) -> Section {
    let step = core::f64::consts::PI / 6.0;
    let at = |k: usize| {
        let t = step * k as f64;
        Point2::new(a * scx_num::fmath::sin(t), c - b * scx_num::fmath::cos(t))
    };
    let slope = |k: usize| {
        let t = step * k as f64;
        let d = step / 3.0;
        Point2::new(
            a * scx_num::fmath::cos(t) * d,
            b * scx_num::fmath::sin(t) * d,
        )
    };
    let shift = |p: Point2, s: Point2, sign: f64| Point2::new(p.x + sign * s.x, p.y + sign * s.y);
    let pieces = (0..12)
        .map(|k| {
            let (p, q) = (at(k), at((k + 1) % 12));
            Segment::cubic(p, shift(p, slope(k), 1.0), shift(q, slope(k + 1), -1.0), q)
        })
        .collect::<Vec<_>>();
    let frame = Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    Section::new(frame, pieces)
}

/// The six ovals of the pin's `a_small_end_section_moved_off_centre_never_builds_a_body_past_its_sections`
/// (#24030, #15863), the first a small one only 0.5 before the next, centred on z `first`, the
/// others on z 20; listed from the last to the first where `reversed`.
fn off_centre(first: f64, reversed: bool) -> Vec<Section> {
    let mut sections: Vec<Section> = [
        (-30.0, 2.5, 1.25, first),
        (-29.5, 7.0, 3.5, 20.0),
        (-27.8, 12.0, 6.0, 20.0),
        (-24.5, 16.0, 8.0, 20.0),
        (-15.0, 19.0, 10.0, 20.0),
        (0.0, 20.0, 12.0, 20.0),
    ]
    .iter()
    .map(|&(x, a, b, c)| oval(x, a, b, c))
    .collect();
    if reversed {
        sections.reverse();
    }
    sections
}

/// The loft of `sections`, which must stay between its end planes x = `ends`: built, Full-check
/// clean, its walls at 41 by 41 points of each within 1e-9 of those planes along x and within
/// 0.05 of the sections' box across (y 20, z 8 to 32). Its volume.
fn between_ends(what: &str, sections: &[Section], ends: [f64; 2]) -> f64 {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let m = loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut plain.cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let found = check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    // the skin ends on the first and last sections' planes (SolidCraft's test at 22d4cd3e4c)
    let xs = m.body.vertices().map(|v| v.point().x);
    let (lo, hi) = xs.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
        (lo.min(x), hi.max(x))
    });
    assert!(
        (lo - ends[0]).abs() < 1e-9 && (hi - ends[1]).abs() < 1e-9,
        "{what}: vertices from x {lo} to {hi}"
    );
    for f in m.body.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            continue;
        };
        let d = n.domain();
        for i in 0..=40 {
            for j in 0..=40 {
                let u = d.min().x + (d.max().x - d.min().x) * f64::from(i) / 40.0;
                let v = d.min().y + (d.max().y - d.min().y) * f64::from(j) / 40.0;
                let q = n.point([u, v], [Approach::Above; 2]).unwrap();
                let (x, y, z) = (q[0], q[1], q[2]);
                assert!(
                    x > ends[0] - 1e-9 && x < ends[1] + 1e-9,
                    "{what}: a wall point at x {x}"
                );
                assert!(
                    y > -20.05 && y < 20.05 && z > 8.0 - 0.05 && z < 32.0 + 0.05,
                    "{what}: a wall point at y {y}, z {z}"
                );
            }
        }
    }
    vol(&m.body)
}

/// After the pin's `a_small_end_section_moved_off_centre_never_builds_a_body_past_its_sections`
/// and `a_small_end_section_off_centre_keeps_the_skin_between_its_end_planes` (#24030, #29644,
/// SolidCraft #15863). Moved 3 to 5 off the others' centre line, the small first section's
/// chord-length skin dips behind its plane, and the skin at the planes' heights swings out
/// past every section; so the first end leaves toward the second section (the pin's chord end),
/// and the loft stays between its end planes and inside the sections' box, its volume within a
/// hundredth of the centred loft's, its vertices from x -30 to 0 (ending on the first and last
/// sections' planes; SolidCraft's test at 22d4cd3e4c builds every centre, where before it let
/// centre 17 refuse). Listed the other way round, the last end leaves, and the loft is the same
/// to rounding.
#[test]
fn a_small_end_section_moved_off_centre_stays_between_its_end_planes() {
    let want = between_ends("centred", &off_centre(20.0, false), [-30.0, 0.0]);
    for first in [17.0, 16.0, 15.0] {
        let what = format!("centre {first}");
        let got = between_ends(&what, &off_centre(first, false), [-30.0, 0.0]);
        assert!((got - want).abs() < 1e-2 * want, "{what}: {got} vs {want}");
        let back = between_ends(&what, &off_centre(first, true), [-30.0, 0.0]);
        assert!(
            (back - got).abs() <= 1e-9 * got,
            "{what} reversed: {back} vs {got}"
        );
    }
}

/// After the pin's `small_sections_off_centre_at_both_ends_keep_the_skin_between_its_end_planes`
/// (#29644): the sections with the first centred on z 16 and their mirror image through x = 0,
/// the large one shared. Both ends' chord-length skins dip behind their planes, so both leave
/// toward their neighbours; read backwards it is the loft's mirror image, of the same volume.
#[test]
fn small_sections_off_centre_at_both_ends_stay_between_their_end_planes() {
    let half = [
        (-30.0, 2.5, 1.25, 16.0),
        (-29.5, 7.0, 3.5, 20.0),
        (-27.8, 12.0, 6.0, 20.0),
        (-24.5, 16.0, 8.0, 20.0),
        (-15.0, 19.0, 10.0, 20.0),
        (0.0, 20.0, 12.0, 20.0),
    ];
    let mut loops = half.to_vec();
    loops.extend(half.iter().rev().skip(1).map(|&(x, a, b, c)| (-x, a, b, c)));
    let sections = |l: &[(f64, f64, f64, f64)]| -> Vec<Section> {
        l.iter().map(|&(x, a, b, c)| oval(x, a, b, c)).collect()
    };
    let v = between_ends("both ends", &sections(&loops), [-30.0, 30.0]);
    loops.reverse();
    let back = between_ends("both ends, backwards", &sections(&loops), [-30.0, 30.0]);
    assert!((back - v).abs() <= 1e-9 * v, "{back} backwards vs {v}");
}

/// After the pin's `a_small_end_section_off_centre_on_nearly_equal_knots_is_one_wall` (#29644):
/// the second section's height changed by a millionth and by a billionth. Here the sections are
/// made compatible exactly, two knots a hair apart staying two knots
/// ([`scx_nurbs::CompatibleCurves::from_curves`]), and each loft stays between its end planes,
/// its volume within a millionth of the unchanged one's.
#[test]
fn a_small_end_section_off_centre_with_a_section_changed_by_a_hair_stays_between_its_end_planes() {
    let want = between_ends("unchanged", &off_centre(16.0, false), [-30.0, 0.0]);
    for by in [1e-6, 1e-9] {
        let mut sections = off_centre(16.0, false);
        sections[1] = oval(-29.5, 7.0, 3.5 * (1.0 + by), 20.0);
        let what = format!("height by {by}");
        let got = between_ends(&what, &sections, [-30.0, 0.0]);
        assert!((got - want).abs() <= 1e-6 * want, "{what}: {got} vs {want}");
    }
}
