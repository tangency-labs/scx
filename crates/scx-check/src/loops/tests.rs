// Written for solidcorex. Apache-2.0.
//! The pin's test 34 cases (#18212): a line and a cubic that leave one vertex, the cubic with
//! a hook of 1e-5 there. **Truth.** Past the hook they part at about 38 degrees.

#![allow(
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::unreadable_literal
)]

use std::sync::Arc;

use scx_brep::{Draft, VertexRecord};
use scx_curve::Line;
use scx_num::fmath;
use scx_num::frame::Frame as Placed;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Plane;

use super::*;

const CUBIC: [[f64; 3]; 49] = [
    [-23.583494549520516, -18.522825108202344, 20.76275230723294],
    [-23.58349459143391, -18.52282395378618, 20.762751828162166],
    [-23.583494595634157, -18.5228233855534, 20.762751780152975],
    [-23.583494490683165, -18.52282618259411, 20.762752979743382],
    [-23.583494480323253, -18.522826458695306, 20.76275309815723],
    [-23.583494475854078, -18.522826775110488, 20.76275314923958],
    [-23.583494459603386, -18.52282701089772, 20.762753334984925],
    [-23.57975849664189, -18.577033463388723, 20.80545537693825],
    [-23.576299150809056, -18.59481795336009, 20.840961491732475],
    [-23.570566298018644, -18.641506058425936, 20.891588722963668],
    [-23.54654350148155, -18.837146673962945, 21.103735749857037],
    [-23.50653855063268, -19.044679767419034, 21.327508136798212],
    [-23.455165778582174, -19.239079127244253, 21.53590303455785],
    [-23.40349431437229, -19.434608766052875, 21.745509584317777],
    [-23.335658662649085, -19.63623910179359, 21.96038290867134],
    [-23.256275701436827, -19.828640610325692, 22.164139357777195],
    [-23.074565734169486, -20.269053405258784, 22.630543950552934],
    [-22.819172928322157, -20.701735998971227, 23.082036679774845],
    [-22.487751803872957, -21.10604782090713, 23.495808567678164],
    [-22.340142761229725, -21.286121076842413, 23.6800951678386],
    [-22.184240193141484, -21.453672645044414, 23.849943504779972],
    [-22.005844048743693, -21.621357645936385, 24.017970032779992],
    [-21.887249900768204, -21.7328312423876, 24.1296706695438],
    [-21.767080516242284, -21.836521080702738, 24.232709389564906],
    [-21.63461668383053, -21.940843293861924, 24.335365007227068],
    [-21.50189328039518, -22.04536993281161, 24.438221784883392],
    [-21.3695751656428, -22.14064516919224, 24.53098268154603],
    [-21.22296483491195, -22.236366133425825, 24.62298129408234],
    [-21.07615235958569, -22.3322190765963, 24.715106753220912],
    [-20.932020914683036, -22.41755908610193, 24.795953912783766],
    [-20.771654379641078, -22.502666145431935, 24.875125579042553],
    [-20.61121003287725, -22.58781449970435, 24.95433566032149],
    [-20.455930010450004, -22.661498076158615, 25.021442324367364],
    [-20.282825292484432, -22.733707553710197, 25.085375223486487],
    [-20.168212803509658, -22.78151738839882, 25.127705142517772],
    [-20.056935280731047, -22.823934953036566, 25.164421683625797],
    [-19.937305755801546, -22.86516127680678, 25.19910297484565],
    [-19.81778136440151, -22.906351369814335, 25.233753787247217],
    [-19.702341267930038, -22.942088438398383, 25.262790246539474],
    [-19.57848521208208, -22.976010541556747, 25.28910281100417],
    [-19.454798265032633, -23.009886328642242, 25.315379449198392],
    [-19.33589327912489, -23.038354204575455, 25.336152176336377],
    [-19.208765003590884, -23.06433026986784, 25.353476642490936],
    [-19.081869599573096, -23.090258752624514, 25.37076937396897],
    [-18.960376411451612, -23.11093009443519, 25.382777570192548],
    [-18.83112589494237, -23.128431954946468, 25.390636145229386],
    [-18.72734100533557, -23.142485505447727, 25.3969463818512],
    [-18.627420157321055, -23.1532564794986, 25.399999883347043],
    [-18.522831575897523, -23.161612169449725, 25.399999999996652],
];
const BREAKS: [f64; 17] = [
    1.3321546162e-5,
    2.2457257262e-5,
    2.335906065e-5,
    0.207344008492958,
    1.076095040715497,
    1.949897175135157,
    3.950056337993551,
    4.840891464011217,
    5.433100634861487,
    6.026470275991541,
    6.620658048186671,
    7.215134127251169,
    7.608736241961278,
    8.001992448923703,
    8.394711717387553,
    8.78671160905571,
    9.101477588963798,
];
const LINE: [[f64; 3]; 2] = [
    [-23.583494648739176, -18.522825582433015, 20.762751173157692],
    [-23.58349464873918, -23.58349464873912, 20.76275117315766],
];

fn line() -> Curve {
    let [p, q] = LINE.map(|[x, y, z]| Point3::new(x, y, z));
    Curve::Line(Line::new(p, q - p).unwrap())
}

fn cubic() -> Curve {
    let last = BREAKS.len() - 1;
    let knots = BREAKS
        .iter()
        .enumerate()
        .flat_map(|(i, &u)| std::iter::repeat_n(u, if i == 0 || i == last { 4 } else { 3 }))
        .collect();
    let knots = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(knots, CUBIC.to_vec(), None).unwrap(),
    ))
}

type Part<'a> = (&'a Curve, f64, f64);

/// Whether a run of one edge along the other is proved, their ends joined as `joint` says and
/// each reaching `same`.
fn overlaps(a: Part<'_>, b: Part<'_>, joint: [[bool; 2]; 2], same: f64) -> bool {
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let bound = |(curve, lo, hi)| Bound {
        id: e,
        curve,
        spans: Rc::new(Spans::new(curve, lo, hi)),
        uv: Vec::new(),
        lo,
        hi,
        ends: [v, v],
        bx: Curve::enclose_over(curve, lo, hi),
        reach: same,
        smooth: false,
        stops: [false; 2],
    };
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let (a, b) = (bound(a), bound(b));
    let pair = Pair {
        surface: &surface,
        a: &a,
        b: &b,
        joint,
        allowed: 2.0 * same,
        same,
        end: 2.0 * same,
    };
    pair.overlap(&mut Budget::new(1 << 24), &Stop::new())
        .unwrap()
        .is_some()
}

const FREE: [[bool; 2]; 2] = [[false; 2]; 2];
/// The first ends are one vertex.
const START: [[bool; 2]; 2] = [[true, false], [false, false]];

#[test]
fn edges_that_only_share_a_vertex_do_not_overlap() {
    let (l, c) = (line(), cubic());
    let (l, c) = ((&l, 0.0, 1.0), (&c, BREAKS[0], BREAKS[16]));
    let named = [
        1e-4, 5e-4, 1e-3, 1.3e-3, 1.4e-3, 1.4897e-3, 2e-3, 2.5e-3, 2.889e-3, 4e-3, 1e-2,
    ];
    let sweep = (0..200).map(|i| 1e-5 * fmath::powf(2000.0, f64::from(i) / 199.0));
    for t in named.into_iter().chain(sweep) {
        assert!(!overlaps(l, c, START, t), "{t:e}");
        assert!(!overlaps(c, l, START, t), "{t:e}, the cubic first");
    }
}

#[test]
fn edges_that_share_a_stretch_overlap() {
    let (l, c) = (line(), cubic());
    let whole = (&c, BREAKS[0], BREAKS[16]);
    for t in [1e-5, 1.4e-3, 2.889e-3, 4e-3, 1e-2] {
        assert!(overlaps((&l, 0.0, 0.5), (&l, 0.0, 1.0), START, t), "{t:e}");
        assert!(overlaps((&c, 1.0, 3.0), whole, FREE, t), "{t:e}, [1, 3]");
        assert!(overlaps(whole, whole, FREE, t), "{t:e}, all of it");
    }
}

/// A range's enclosure from the tree holds the curve there and is no wider than the hull of
/// the spans it meets, for every range between spans and inside them.
#[test]
fn a_range_of_spans_is_enclosed_as_its_spans_are() {
    let n = CUBIC.len();
    let knots: Vec<f64> = (0..n + 4)
        .map(|i| f64::from(u32::try_from(i.clamp(3, n) - 3).unwrap()))
        .collect();
    let curve = Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), CUBIC.to_vec(), None).unwrap(),
    ));
    let end = f64::from(u32::try_from(n - 3).unwrap());
    let spans = Spans::new(&curve, 0.5, end);
    assert_eq!(spans.count(), n - 3);
    for i in 0..n - 3 {
        for j in i + 1..=n - 3 {
            for (a, b) in [(0.0, 0.0), (0.25, 0.0), (0.0, -0.25), (0.75, -0.75)] {
                let (lo, hi) = (i as f64 + a, j as f64 + b);
                if lo < 0.5 || lo >= hi {
                    continue;
                }
                let (one, two) = (spans.jet(lo, hi), spans.jet2(lo, hi));
                let direct = curve.enclose_jet_over(lo, hi);
                let mut k = 0;
                while k <= 8 {
                    let t = lo + (hi - lo) * f64::from(k) / 8.0;
                    let j = curve.jet::<2>(t, Approach::Below);
                    let holds = |b: Ivl, x: f64| b.lo - 1e-12 <= x && x <= b.hi + 1e-12;
                    assert!(holds(one.point.x, j.point.x) && holds(two.point.y, j.point.y));
                    if t > lo {
                        assert!(holds(one.d[0].x, j.d[0].x) && holds(two.d[1].z, j.d[1].z));
                    }
                    k += 1;
                }
                // Span by span is no wider than the control points of the whole run.
                assert!(side(&one.point) <= side(&direct.point) + 1e-12, "{lo} {hi}");
            }
        }
    }
}
