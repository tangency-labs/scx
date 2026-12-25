// Written for solidcorex. Apache-2.0.
//! Two flat sheets that cross in windows a few 1e-6 mm wide, 100 mm from the origin (rows
//! PF7345 and PF7251): the strips of two pleated lofts beside a pleat's line, as the Boolean
//! asked for them.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::super::implicit::Implicit;
use super::super::{Rule, Traced};
use crate::SsiError;

/// The eight pairs, each side its first `v` knot, its corners and its window: accuracy, sides.
type Side = (f64, [[f64; 3]; 4], [f64; 4]);

const PAIRS: [(f64, [Side; 2]); 8] = [
    (
        1.3987151342453691e-7,
        [
            (
                34.0,
                [
                    [-43.4265, -104.8409, -1.0],
                    [-29.969899999999996, -111.8493, -1.0],
                    [-5.3967, -13.0287, 88.3],
                    [-3.7244, -13.8997, 88.3],
                ],
                [
                    0.007839046471314717,
                    34.9999974927665,
                    0.007839071365931705,
                    34.99999823706838,
                ],
            ),
            (
                35.0,
                [
                    [-29.6204, -110.5448, -1.0],
                    [-14.6392, -111.196, -1.0],
                    [-31.0583, -115.9111, 6.0],
                    [-15.3499, -116.5939, 6.0],
                ],
                [
                    0.1000038284145661,
                    35.000000000212,
                    0.10000438632910279,
                    35.00000012131595,
                ],
            ),
        ],
    ),
    (
        3.0574518676215477e-12,
        [
            (
                27.0,
                [
                    [-111.8493, -29.9699, -1.0],
                    [-104.8409, -43.4265, -1.0],
                    [-13.8997, -3.7244, 88.3],
                    [-13.0287, -5.3967, 88.3],
                ],
                [
                    0.007839034024009567,
                    27.000002091405843,
                    0.007839058918625788,
                    27.000002507233507,
                ],
            ),
            (
                26.0,
                [
                    [-111.196, -14.639200000000002, -1.0],
                    [-110.5448, -29.6204, -1.0],
                    [-116.5939, -15.349900000000002, 6.0],
                    [-115.9111, -31.0583, 6.0],
                ],
                [
                    0.10000381000872818,
                    26.999999796565817,
                    0.10000442602731645,
                    26.999999999788,
                ],
            ),
        ],
    ),
    (
        3.1013109534047735e-12,
        [
            (
                39.0,
                [
                    [29.9699, -111.8493, -1.0],
                    [43.4265, -104.8409, -1.0],
                    [3.7244, -13.8997, 88.3],
                    [5.3967, -13.0287, 88.3],
                ],
                [
                    0.007839034024010845,
                    39.000002091405854,
                    0.007839058918625751,
                    39.0000025072335,
                ],
            ),
            (
                38.0,
                [
                    [14.639200000000002, -111.196, -1.0],
                    [29.6204, -110.5448, -1.0],
                    [15.349900000000002, -116.5939, 6.0],
                    [31.0583, -115.9111, 6.0],
                ],
                [
                    0.1000038100087287,
                    38.99999979656581,
                    0.10000442602732068,
                    38.999999999788,
                ],
            ),
        ],
    ),
    (
        1.3987151342453691e-7,
        [
            (
                46.0,
                [
                    [104.8409, -43.4265, -1.0],
                    [111.8493, -29.969899999999996, -1.0],
                    [13.0287, -5.3967, 88.3],
                    [13.8997, -3.7244, 88.3],
                ],
                [
                    0.007839046471311216,
                    46.999997492766475,
                    0.007839071365927038,
                    46.9999982370684,
                ],
            ),
            (
                47.0,
                [
                    [110.5448, -29.6204, -1.0],
                    [111.196, -14.6392, -1.0],
                    [115.9111, -31.0583, 6.0],
                    [116.5939, -15.3499, 6.0],
                ],
                [
                    0.10000382841447868,
                    47.000000000212,
                    0.10000438632919023,
                    47.000000121315935,
                ],
            ),
        ],
    ),
    (
        3.0562987114968463e-12,
        [
            (
                3.0,
                [
                    [111.8493, 29.9699, -1.0],
                    [104.8409, 43.4265, -1.0],
                    [13.8997, 3.7244, 88.3],
                    [13.0287, 5.3967, 88.3],
                ],
                [
                    0.00783903402402564,
                    3.00000209140588,
                    0.007839058918642977,
                    3.000002507233475,
                ],
            ),
            (
                2.0,
                [
                    [111.196, 14.639200000000002, -1.0],
                    [110.5448, 29.6204, -1.0],
                    [116.5939, 15.349900000000002, 6.0],
                    [115.9111, 31.0583, 6.0],
                ],
                [
                    0.100003810008729,
                    2.999999796565779,
                    0.10000442602700702,
                    2.9999999997879994,
                ],
            ),
        ],
    ),
    (
        8.875323867218741e-12,
        [
            (
                46.0,
                [
                    [104.8528, -43.4314, -2.0],
                    [111.8836, -29.9791, -2.0],
                    [10.9843, -4.5499, 89.3],
                    [11.7403, -3.1458, 89.3],
                ],
                [
                    0.012374913476145347,
                    46.99999937747804,
                    0.01237491809409412,
                    46.99999999977822,
                ],
            ),
            (
                47.0,
                [
                    [110.5448, -29.6204, -1.0],
                    [111.196, -14.6392, -1.0],
                    [115.9111, -31.0583, 6.0],
                    [116.5939, -15.3499, 6.0],
                ],
                [
                    0.018545029674537562,
                    47.00000085168639,
                    0.018547453444131536,
                    47.999999999777906,
                ],
            ),
        ],
    ),
    (
        8.700884125957265e-12,
        [
            (
                10.0,
                [
                    [43.4314, 104.8528, -2.0],
                    [29.9791, 111.8836, -2.0],
                    [4.5499, 10.9843, 89.3],
                    [3.1458, 11.7403, 89.3],
                ],
                [
                    0.012374918094093986,
                    10.999999502158847,
                    0.012374922712042746,
                    10.999999999778222,
                ],
            ),
            (
                11.0,
                [
                    [29.6204, 110.5448, -1.0],
                    [14.6392, 111.196, -1.0],
                    [31.0583, 115.9111, 6.0],
                    [15.3499, 116.5939, 6.0],
                ],
                [
                    0.01854502967453643,
                    11.000000851686387,
                    0.01854745344412918,
                    11.99999999977791,
                ],
            ),
        ],
    ),
    (
        2.070601334000776e-7,
        [
            (
                0.0,
                [
                    [112.5209, -14.8137, -2.0],
                    [115.8304, 0.0, -2.0],
                    [11.7876, -1.5519, 89.3],
                    [12.1544, 0.0, 89.3],
                ],
                [
                    0.018620177593637523,
                    2.8199790438607485e-6,
                    0.01862018239257329,
                    4.684133144006016e-6,
                ],
            ),
            (
                47.0,
                [
                    [108.7157, -29.1303, -2.0],
                    [109.3343, -14.3941, -2.0],
                    [115.6152, -30.979, 7.0],
                    [116.2745, -15.3078, 7.0],
                ],
                [
                    0.18888745666688692,
                    47.999998247874174,
                    0.18889138880905879,
                    47.999999999776676,
                ],
            ),
        ],
    ),
];

/// A net of degree one along `u` over `0..1` and of `rows - 1` along `v` over `v..v + 1`, its
/// points row by row.
fn sheet(v: f64, points: &[[f64; 3]]) -> Surface {
    let n = points.len() / 2;
    let kv = [vec![v; n], vec![v + 1.0; n]].concat();
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(n - 1, kv).unwrap();
    let net = Net::new(2, n, points.to_vec()).unwrap();
    Surface::from(NurbsSurface::new(ku, kv, net, None).unwrap())
}

fn window([a, b, c, d]: [f64; 4]) -> Extent2d {
    Extent2d::from_bounds(a, b, c, d).unwrap()
}

fn ask([a, b]: &[Side; 2], acc: f64, budget: &mut Budget) -> Result<Traced, SsiError> {
    let [sa, sb] = [a, b].map(|s| sheet(s.0, &s.1));
    super::super::moved(
        &sa,
        &window(a.2),
        &sb,
        &window(b.2),
        [Accuracy::new(Length::from_mm(acc)).unwrap(); 2],
        None,
        &[],
        Resolution::new(Length::from_mm(1e-5)).unwrap(),
        Length::from_mm(6.250_000_266_453_549e-7),
        false,
        false,
        None,
        Rule::CERTIFIED,
        budget,
        &Stop::new(),
    )
    .map(|(t, _)| t)
}

/// The ends of the true crossing of the second, third and fifth pairs, by exact arithmetic on
/// the stored numbers: 1.25e-6 mm long, an eighth of the resolution.
const CROSSINGS: [(usize, [[f64; 3]; 2]); 3] = [
    (
        1,
        [
            [
                -111.081_451_104_520_72,
                -29.764_192_556_804_204,
                -0.299_972_644_128_989_16,
            ],
            [
                -111.081_450_835_299_42,
                -29.764_193_746_776_46,
                -0.299_972_924_572_294_96,
            ],
        ],
    ),
    (
        2,
        [
            [
                29.764_192_556_804_105,
                -111.081_451_104_520_75,
                -0.299_972_644_128_965_1,
            ],
            [
                29.764_193_746_776_41,
                -111.081_450_835_299_44,
                -0.299_972_924_572_283,
            ],
        ],
    ),
    (
        4,
        [
            [
                111.081_451_104_520_85,
                29.764_192_556_803_664,
                -0.299_972_644_128_861_43,
            ],
            [
                111.081_450_835_299_52,
                29.764_193_746_776,
                -0.299_972_924_572_186_77,
            ],
        ],
    ),
];

fn off([x, y, z]: [f64; 3], p: Point3) -> f64 {
    (p - Point3::new(x, y, z)).length()
}

/// Sheets that cross over less than the resolution meet in one touch on the crossing. In the
/// world's own frame they were refused: neither was taken as a plane, and the march's step was
/// under the resolution at once.
#[test]
fn a_crossing_shorter_than_the_resolution_is_one_touch_on_it() {
    for (k, ends) in CROSSINGS {
        let (acc, pair) = PAIRS.get(k).unwrap();
        let t = ask(pair, *acc, &mut Budget::new(3000)).unwrap();
        assert!(t.branches.is_empty() && t.coincident.is_empty(), "pair {k}");
        let [touch] = t.touches.as_slice() else {
            panic!("pair {k}: {:?}", t.touches);
        };
        let [p, q] = ends.map(|e| off(e, touch.point));
        assert!(p.min(q) <= 1e-9, "pair {k}: {p:e} {q:e}");
    }
}

/// None of the eight is refused, and none has a branch: the longest crossing is 1.25e-6 mm.
#[test]
fn eight_tiny_windows_of_a_loft_are_answered_without_a_branch() {
    for (k, (acc, pair)) in PAIRS.iter().enumerate() {
        let t = ask(pair, *acc, &mut Budget::new(3000));
        assert!(t.is_ok_and(|t| t.branches.is_empty()), "pair {k}");
    }
}

/// The second pair in windows 16 times as long crosses over 2.6e-5 mm, past the resolution: one
/// branch, from end to end of the crossing (exact arithmetic on the stored numbers).
#[test]
fn a_crossing_just_past_the_resolution_is_one_branch() {
    let (acc, [(va, pa, _), (vb, pb, _)]) = PAIRS[1];
    let pair = [
        (
            va,
            pa,
            [
                0.007838847314387911,
                27.0,
                0.007839245628247445,
                27.000005625940986,
            ],
        ),
        (
            vb,
            pb,
            [
                0.09999918986931619,
                26.999998272399452,
                0.10000904616672843,
                27.0,
            ],
        ),
    ];
    let t = ask(&pair, acc, &mut Budget::new(20_000)).unwrap();
    assert!(t.touches.is_empty() && t.coincident.is_empty());
    let [branch] = t.branches.as_slice() else {
        panic!("{}", t.branches.len());
    };
    let points = branch.curve.points();
    let [p, q] = [points.first(), points.last()].map(|p| {
        let &[x, y, z] = p.unwrap();
        Point3::new(x, y, z)
    });
    let ends = [
        [-111.08145605586746, -29.76417067159279, -0.2999674863944196],
        [
            -111.08145044365249,
            -29.764195477876363,
            -0.2999733325443103,
        ],
    ];
    let [a, b] = ends;
    let gap = off(a, p).max(off(b, q)).min(off(a, q).max(off(b, p)));
    assert!(gap <= 1e-9, "{gap:e}: {p:?} {q:?}");
}

/// A sheet leaning by 3, 4, 5, 4e-6 mm square, its middle row of points `bow` off its plane.
/// Flat as built (`bow` 0), its points still stand off any plane by their last places, past 1e-11
/// of its size, and it is a plane. The plane through the centre of a bowed one lies a third of
/// `bow` off its sides and two thirds off its middle: with `bow` ten times what the points'
/// rounding can add, it is no plane wherever it stands.
#[test]
fn a_tiny_sheet_is_flat_by_its_shape_not_by_where_it_stands() {
    let w = 4e-6;
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for far in [0.0, 111.0, 1000.0, 16384.0] {
        let made = |bow: f64| {
            let row = |x: f64| {
                [(0.0, 0.0), (0.5, bow), (1.0, 0.0)].map(|(t, z)| {
                    let (y, z) = (0.6 * t * w - 0.8 * z, 0.8 * t * w + 0.6 * z);
                    [far + 0.1 + x, far + 0.2 + y, far + 0.3 + z]
                })
            };
            sheet(0.0, &[row(0.0), row(w)].concat())
        };
        let flat = made(0.0);
        assert!(Implicit::planar(&flat, &whole).is_some(), "flat at {far}");
        let rounding = super::super::net::Net::of(&flat, &whole).unwrap().delta;
        let bowed = made(10.0 * rounding);
        assert!(Implicit::planar(&bowed, &whole).is_none(), "bowed at {far}");
    }
}

/// Two strips under 1e-5 mm wide against walls 7 mm by 15 mm, all from the pleated loft: each
/// crosses its wall over 1.8e-6 mm, between the ends given (exact arithmetic on the stored
/// numbers). Traced over the whole wall, the crossing fell between the places its chord was read
/// at and the answer was nothing.
const ACROSS_A_WALL: [([Side; 2], [[f64; 3]; 2]); 2] = [
    (
        [
            (
                36.0,
                [
                    [-14.812, -112.5082, -1.0],
                    [1.7763568394002505e-15, -115.7949, -1.0],
                    [-1.8407, -13.9816, 88.3],
                    [2.220446049250313e-16, -14.39, 88.3],
                ],
                [
                    0.014354413793593254,
                    36.00000000022247,
                    0.01435445557399571,
                    36.00000012014723,
                ],
            ),
            (
                35.0,
                [
                    [-29.1303, -108.7157, -2.0],
                    [-14.3941, -109.3343, -2.0],
                    [-30.979, -115.6152, 7.0],
                    [-15.3078, -116.2745, 7.0],
                ],
                [
                    0.25224378325040103,
                    35.00000000021394,
                    0.8888888885993992,
                    35.99999999978606,
                ],
            ),
        ],
        [
            [-14.625804557332126, -111.09390817330508, 0.2818493705083801],
            [-14.625802779019537, -111.09390837780484, 0.2818495379139061],
        ],
    ),
    (
        [
            (
                37.0,
                [
                    [1.7763568394002505e-15, -115.7949, -1.0],
                    [14.812000000000001, -112.5082, -1.0],
                    [2.220446049250313e-16, -14.39, 88.3],
                    [1.8407000000000002, -13.9816, 88.3],
                ],
                [
                    0.014354393467397758,
                    37.99999987985277,
                    0.014354455573995723,
                    37.99999999977753,
                ],
            ),
            (
                38.0,
                [
                    [14.3941, -109.3343, -2.0],
                    [29.1303, -108.7157, -2.0],
                    [15.307800000000002, -116.2745, 7.0],
                    [30.979, -115.6152, 7.0],
                ],
                [
                    0.25224378325040303,
                    38.00000000021394,
                    0.8888888885993992,
                    38.99999999978606,
                ],
            ),
        ],
        [
            [14.625802778820054, -111.0939083762896, 0.28184953928724166],
            [14.625804557124566, -111.0939081717285, 0.28184937193732146],
        ],
    ),
];

#[test]
fn a_strip_that_crosses_a_long_wall_under_the_resolution_touches_it() {
    for (k, (pair, ends)) in ACROSS_A_WALL.iter().enumerate() {
        let [a, b] = *pair;
        for pair in [[a, b], [b, a]] {
            let t = ask(&pair, 3.8e-12, &mut Budget::new(3000)).unwrap();
            assert!(t.branches.is_empty() && t.coincident.is_empty(), "wall {k}");
            let [touch] = t.touches.as_slice() else {
                panic!("wall {k}: {:?}", t.touches);
            };
            // on the crossing, to what its length and the points' rounding allow
            let [p, q] = ends.map(|e| off(e, touch.point));
            let long = off(ends[0], {
                let [x, y, z] = ends[1];
                Point3::new(x, y, z)
            });
            assert!(p + q <= long + 1e-9, "wall {k}: {p:e} {q:e}");
        }
    }
}

/// A strip that passes a wall 15 mm long by 2.9e-5 mm, three coincidences, and one that passes a
/// sheet of 1 mm by 15 mm by 4.6e-6 mm, within the coincidence's reach: nothing, and not at the
/// price of tracing the whole wall (2300 and 4800 units, against 58 and 124 where neither side
/// was a plane).
#[test]
fn a_strip_that_passes_a_long_wall_is_not_traced_along_it() {
    let wide = (
        [
            (
                45.0,
                [
                    [100.2813, -57.8974, -1.0],
                    [104.8409, -43.4265, -1.0],
                    [12.4621, -7.195, 88.3],
                    [13.0287, -5.3967, 88.3],
                ],
                [
                    0.014353772401506518,
                    45.9999990063503,
                    0.014354019891434092,
                    45.99999999977753,
                ],
            ),
            (
                45.0,
                [
                    [97.4718, -56.2754, -2.0],
                    [101.8834, -42.2015, -2.0],
                    [103.6577, -59.8468, 7.0],
                    [108.3505, -44.8803, 7.0],
                ],
                [
                    0.2522424261861191,
                    45.00000000021394,
                    0.25353243723822755,
                    45.99999999978606,
                ],
            ),
        ],
        4.9016302898387095e-12,
        58,
    );
    let near = (
        [
            (
                22.0,
                [
                    [-104.8409, 43.4265, -1.0],
                    [-111.8493, 29.969899999999996, -1.0],
                    [-13.0287, 5.3967, 88.3],
                    [-13.8997, 3.7244, 88.3],
                ],
                [
                    2.4173078994268058e-11,
                    22.0000000002197,
                    0.007839010027439065,
                    22.9999999997803,
                ],
            ),
            (
                23.0,
                [
                    [-110.5448, 29.6204, -1.0],
                    [-111.196, 14.6392, -1.0],
                    [-115.9111, 31.0583, 6.0],
                    [-116.5939, 15.3499, 6.0],
                ],
                [
                    0.1000038100087279,
                    23.000000000212,
                    0.10000731173844779,
                    23.00000092664568,
                ],
            ),
        ],
        1.398715980208622e-7,
        4594,
    );
    for (pair, acc, room) in [wide, near] {
        let mut budget = Budget::new(room);
        let t = ask(&pair, acc, &mut budget);
        assert!(
            t.as_ref().is_ok_and(|t| {
                t.branches.is_empty() && t.touches.is_empty() && t.coincident.is_empty()
            }),
            "{:?} of {room}",
            budget.used()
        );
    }
}

/// A sheet 4e-6 mm wide that a wall passes through where the clip of the wall's net rounds 6e-5 mm
/// off it: the wall's far side is 2^40 mm away and it is asked over its last 2^-35 (t2's control,
/// batch 1248). It is refused by name, never "nothing".
#[test]
fn a_crossing_the_clip_of_a_net_rounds_away_is_not_called_nothing() {
    let far = fmath::powi(2.0, 40);
    let line = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let points = vec![
        [far, 0.0, 0.0],
        [far, 1.0, far],
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let net = Net::new(2, 2, points).unwrap();
    let wall = NurbsSurface::new(line(-1.0, 1.0), line(0.0, 1.0), net, None).unwrap();
    let wall = Surface::from(wall);
    let u = 1.0 - fmath::powi(2.0, -35) - fmath::powi(2.0, -53);
    let (x, h) = (16.0 + fmath::powi(2.0, -15), 2e-6);
    // one corner a last place off, so that the sheet is a plane by its points' rounding alone
    let (y, z) = (0.5, 0.5 * x);
    let sheet = sheet(
        0.0,
        &[
            [x, y - h, z - h],
            [x, y - h, z + h],
            [x, y + h, z - h],
            [x + fmath::powi(2.0, -48), y + h, z + h],
        ],
    );
    let all = window([0.0, 0.0, 1.0, 1.0]);
    assert!(Implicit::planar(&sheet, &all).unwrap().by_rounding());
    let part = window([u, 0.0, 1.0, 1.0]);
    for swap in [false, true] {
        let sides = [(&wall, &part), (&sheet, &all)];
        let [a, b] = if swap { [sides[1], sides[0]] } else { sides };
        let got = super::super::moved(
            a.0,
            a.1,
            b.0,
            b.1,
            [Accuracy::new(Length::from_mm(1e-12)).unwrap(); 2],
            None,
            &[],
            Resolution::new(Length::from_mm(1e-5)).unwrap(),
            Length::from_mm(6.250_000_266_453_549e-7),
            false,
            false,
            None,
            Rule::CERTIFIED,
            &mut Budget::new(100_000),
            &Stop::new(),
        );
        // The wall's places along u stand 6e-5 mm apart there and the sheet between two of them:
        // no parameter names the crossing, so it is refused where it is.
        let Err(SsiError::Unresolved { at, size }) = got else {
            panic!("swap {swap}: {:?}", got.map(|(t, _)| t));
        };
        let off = (at - Point3::new(x, y, z)).length();
        assert!(
            off <= size.mm() && size.mm() < 1e-3,
            "swap {swap}: {at:?} {size:?}"
        );
    }
}

/// A sheet's corner dips through a wall over 6.9e-8 mm, a small part of the chord the wall's
/// zeros are read along (the pleated loft again; exact arithmetic on the stored numbers): one
/// touch there, never "nothing".
#[test]
fn a_corner_that_dips_through_a_wall_is_not_called_nothing() {
    let pair: [Side; 2] = [
        (
            34.0,
            [
                [-43.4265, -104.8409, -1.0],
                [-29.969899999999996, -111.8493, -1.0],
                [-5.3967, -13.0287, 88.3],
                [-3.7244, -13.8997, 88.3],
            ],
            [
                0.014223928997553311,
                34.99999903176015,
                0.014223964583309335,
                34.99999999977753,
            ],
        ),
        (
            35.0,
            [
                [-29.1303, -108.7157, -2.0],
                [-14.3941, -109.3343, -2.0],
                [-30.979, -115.6152, 7.0],
                [-15.3078, -116.2745, 7.0],
            ],
            [
                0.25224378325040103,
                35.000001246702865,
                0.2522466283640579,
                35.99999999978606,
            ],
        ),
    ];
    let [a, b] = pair;
    for pair in [[a, b], [b, a]] {
        let t = ask(&pair, 3.6877860523667484e-12, &mut Budget::new(6495)).unwrap();
        assert!(t.branches.is_empty() && t.coincident.is_empty());
        let [touch] = t.touches.as_slice() else {
            panic!("{}", t.touches.len());
        };
        let at = [-29.596_597_78, -110.456_061_68, 0.270_200_03];
        assert!(off(at, touch.point) <= 1e-6, "{:?}", touch.point);
    }
}

/// A triangular tube of height 1, closed along u with period 1: its corners at 0, `a` and `b`. The
/// knots along u are multiplied by `wide`, and every weight is `heavy`: the same surface.
fn tube([a, b]: [f64; 2], [wide, heavy]: [f64; 2]) -> Surface {
    let u = [0.0, 0.0, a, b, 1.0, 1.0].map(|t| t * wide);
    let u = KnotVector::new(1, u.to_vec()).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let corners = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [0.0, 0.0]];
    let points = corners
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
    let net = Net::new(4, 2, points.collect()).unwrap();
    let weights = Net::new(4, 2, vec![heavy; 8]).unwrap();
    let n = NurbsSurface::new(u, v, net, Some(weights)).unwrap();
    Surface::Nurbs(n.with_period(ParamAxis::U).unwrap().into())
}

/// Row PF7345 (reviews 1265F, 1268F): on the next copy of a closed net the knot `a = 1/16 + 2^-53`
/// is the number 17/16, and the piece over `[17/16, 1 + b]` is cut from `[a, b]`, not from
/// `[1/16, b]`. Its middle is halfway up the steep side, `x = 1/2`; the tube's own place there is
/// `(h/2 - e) / (h - e)` for `h = b - 1/16`, `e = 2^-53`: 5.8e-11 off for `h = 2^-20`, and 1.5e-5
/// for `2^-38`. With the parameters 2^550 and the weights 2^500 times as large the surface is the
/// same, and the product of a weight and a width is no double.
#[test]
fn a_piece_on_another_copy_counts_the_shift_that_rounded() {
    use super::super::net::Net as Piece;
    let e = f64::EPSILON / 2.0;
    let two = |k: u64| f64::from_bits((1023 + k) << 52);
    for scale in [[1.0, 1.0], [two(550), two(500)]] {
        let [wide, _] = scale;
        let over = |lo: f64, hi: f64| window([lo * wide, 0.0, hi * wide, 1.0]);
        for (h, least) in [
            (1.0 / 1_048_576.0, 5.8e-11),
            (1.0 / 274_877_906_944.0, 1.5e-5),
        ] {
            let uv = over(1.0625, 1.0625 + h);
            let off = (0.5 - (0.5 * h - e) / (h - e)).abs();
            assert!(off > least, "{off:e}");
            let made = Piece::of(&tube([0.0625 + e, 0.0625 + h], scale), &uv).unwrap();
            assert!(
                made.delta >= off,
                "{wide:e}: {:e} under {off:e}",
                made.delta
            );
            assert!(made.delta <= 4.0 * off, "{:e} for {off:e}", made.delta);
            // It crosses the knot: no one polynomial there, so no bound of coefficients.
            assert_eq!(made.err, [f64::INFINITY; 2]);
            // Shifted exactly, the piece holds as closely as the one on the net's own copy.
            let plain = tube([0.0625, 0.0625 + h], scale);
            let there = Piece::of(&plain, &uv).unwrap();
            let here = Piece::of(&plain, &over(0.0625, 0.0625 + h)).unwrap();
            assert_eq!((there.delta, there.err), (here.delta, here.err));
            assert!(there.delta < 1e-13, "{:e}", there.delta);
        }
        // An end that rounds inside one span, where the tube is not steep, costs only rounding.
        let made = Piece::of(&tube([0.0625, 0.5], scale), &over(-0.1, -0.05)).unwrap();
        assert!(made.delta < 1e-13, "{:e}", made.delta);
        let [_, heavy] = scale;
        assert!(made.err[0] < 1e-13 * heavy, "{:e}", made.err[0]);
    }
}

/// Row PF7345 (review 1269Y): the same tube with parameters 2^-960 as large. Its steep span is
/// 3.7e-301 wide, less than what an enclosed difference is widened by, so the width is not proved
/// positive: no figure is given for the piece, nor for the last place of a parameter on that span,
/// which is worth 2^-18 along x. A figure that covers would do as well; one that leaves the span
/// out may not come back.
#[test]
fn a_span_too_narrow_to_enclose_is_not_left_out_of_the_bound() {
    use super::super::net::{Net as Piece, grain};
    let e = f64::EPSILON / 2.0;
    let h = 1.0 / 274_877_906_944.0;
    for wide in [1.0, f64::from_bits((1023 - 960) << 52)] {
        let n = tube([0.0625 + e, 0.0625 + h], [wide, 1.0]);
        let off = (0.5 - (0.5 * h - e) / (h - e)).abs();
        let uv = window([1.0625 * wide, 0.0, (1.0625 + h) * wide, 1.0]);
        let made = Piece::of(&n, &uv).map(|made| made.delta);
        assert!(
            made.is_none_or(|d| d >= off),
            "{wide:e}: {made:?} under {off:e}"
        );
        let Surface::Nurbs(net) = &n else {
            panic!("a net");
        };
        let steep = window([(0.0625 + e) * wide, 0.0, (0.0625 + h) * wide, 1.0]);
        let step = grain(net, &steep);
        assert!(
            step.is_none_or(|x| x >= 1.0 / 262_144.0),
            "{wide:e}: {step:?}"
        );
        // At the common scale both are given.
        assert_eq!([made.is_some(), step.is_some()], [wide >= 1.0; 2]);
    }
}
