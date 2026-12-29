// Written for solidcorex. Apache-2.0.
//! The pin's test 34 cases (#18212): a line and a cubic that leave one vertex, the cubic with
//! a hook of 1e-5 there. **Truth.** Past the hook they part at about 38 degrees.

#![allow(
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::unreadable_literal
)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::{Draft, VertexRecord};
use scx_curve::{Line, Line2};
use scx_num::fmath;
use scx_num::frame::Frame as Placed;
use scx_num::vector2d::Vec2;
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
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, lo, hi),
        reach: same,
        stated: same,
        smooth: false,
        stops: [false; 2],
    };
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let (a, b) = (bound(a), bound(b));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint,
        allowed: 2.0 * same,
        same,
        end: 2.0 * same,
        slack: None,
    };
    let lies = pair
        .overlap(&mut Budget::new(1 << 24), &Stop::new())
        .unwrap();
    matches!(lies, Lies::Along(_))
}

const FREE: [[bool; 2]; 2] = [[false; 2]; 2];

/// Row `PF11409`: an arc on a whole circle from the circle's own vertex lies along it on either side of
/// the vertex, however short: the arc's other end is nearest one end of the circle's range or the
/// other, which are one place.
#[test]
fn an_arc_from_a_whole_circles_vertex_lies_along_it_on_either_side() {
    let f = Placed::new(Point3::new(10.0, 10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let r = Length::from_mm(1.0);
    let sense = Sense::Forward;
    let ring = Curve::Circle(Circle::new(f, r, sense).unwrap());
    let whole = (&ring, 0.0, TAU);
    for long in [0.01, 0.1, 0.19, 0.3, 1.0] {
        let first = [[true, false], [true, false]];
        assert!(overlaps(whole, (&ring, 0.0, long), first, 1e-5), "{long}");
        let last = [[false, true], [false, true]];
        let arc = (&ring, TAU - long, TAU);
        assert!(overlaps(whole, arc, last, 1e-5), "{long} before the end");
    }
}

/// Row `PF11409`: which end of a whole circle a run along it goes to, the circle's vertex the run's one
/// end. The run is an arc by that vertex on either side of it, short or nearly all round, gone either
/// way: a place half way along it, a guess from samples, may be told as the vertex itself.
#[test]
fn a_run_goes_to_the_end_of_a_whole_circle_that_it_leaves_for() {
    let circle = |up: f64| {
        let c = Point3::new(10.0, 10.0, 0.0);
        let f = Placed::new(c, Vec3::new(0.0, 0.0, up), Vec3::X).unwrap();
        let r = Length::from_mm(1.0);
        Curve::Circle(Circle::new(f, r, Sense::Forward).unwrap())
    };
    let (ring, back) = (circle(1.0), circle(-1.0));
    let mut d = Draft::new();
    let mut vertex = || d.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
    let (v, w) = (vertex(), vertex());
    let e = d.add_edge_pending([v, w]).unwrap();
    let bound = |curve, lo, hi, ends| Bound {
        id: e,
        curve,
        spans: Rc::new(Spans::new(curve, lo, hi)),
        uv: Vec::new(),
        lo,
        hi,
        ends,
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, lo, hi),
        reach: 1e-5,
        stated: 1e-5,
        smooth: true,
        stops: [false; 2],
    };
    let whole = bound(&ring, 0.0, TAU, [v, v]);
    for long in [0.01, 0.19, 0.3, 3.0, TAU - 0.3, TAU - 0.01] {
        // the arc's curve and range, whether the vertex is its first end, and the end of the circle
        for (curve, lo, first, end) in [
            (&ring, 0.0, true, 0.0),
            (&ring, TAU - long, false, TAU),
            (&back, 0.0, true, TAU),
            (&back, TAU - long, false, 0.0),
        ] {
            let hi = if lo == 0.0 { long } else { TAU };
            let arc = bound(curve, lo, hi, if first { [v, w] } else { [w, v] });
            let far = whole.foot(curve.point(if first { hi } else { lo }));
            // whichever of the two is given
            for given in [0.0, TAU] {
                let (given, want, shared) = if first {
                    ([given, far], [end, far], [true, false])
                } else {
                    ([far, given], [far, end], [false, true])
                };
                let got = abreast(&arc, &whole, [lo, hi], given, shared);
                assert_eq!(got, want, "{long} long, first {first}, given {given:?}");
            }
        }
    }
    // a line square to the circle where it leaves it goes to neither: as given
    let out = Curve::Line(Line::new(Point3::new(10.0, 11.0, 0.0), Vec3::Y).unwrap());
    let arc = bound(&out, 0.0, 1.0, [w, v]);
    for given in [0.0, TAU] {
        let given = [0.25 * TAU, given];
        assert_eq!(
            abreast(&arc, &whole, [0.0, 1.0], given, [false, true]),
            given
        );
    }
}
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

/// Where the tangent departure is read: a line along `x` from the origin, and a polyline of
/// degree 1 leaving the origin tangent to it, through `y = k x^2 (x - X0)`, a bump of `depth`
/// to the wrong side over `(0, X0)` and the crossing at `X0` (row `PF3041`: a round's sampled
/// end edge beside the certified edge it leaves tangent, 4.96e-6 and 2.9e-7). Each edge
/// reaches the zone 1e-5; the accuracies sum to 5.25e-6.
fn departure(depth: f64, slack: Option<f64>) -> Told {
    departing(|x| bump(depth, x), slack)
}

/// The height of the bump: `k x^2 (x - X0)`, `depth` below zero at its deepest.
fn bump(depth: f64, x: f64) -> f64 {
    27.0 * depth / (4.0 * X0 * X0 * X0) * x * x * (x - X0)
}

const X0: f64 = 2.5e-3;

/// [`departure`] for any height `y(x)` of the polyline over the line.
fn departing(y: impl Fn(f64) -> f64, slack: Option<f64>) -> Told {
    departing_over(y, slack, (2e-2, 200), &mut Budget::new(1 << 24))
}

/// [`departing`] over a polyline `long` from the vertex in `spans` equal spans, searched
/// under `budget`.
fn departing_over(
    y: impl Fn(f64) -> f64,
    slack: Option<f64>,
    (long, spans): (f64, u32),
    budget: &mut Budget,
) -> Told {
    let along = |i: u32| long * f64::from(i) / f64::from(spans);
    let xy: Vec<[f64; 2]> = (0..=spans)
        .map(|i| {
            let x = along(i);
            [x, y(x)]
        })
        .collect();
    let knots: Vec<f64> = core::iter::once(0.0)
        .chain((0..=spans).map(along))
        .chain(core::iter::once(long))
        .collect();
    let poly = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(1, knots.clone()).unwrap(),
            xy.iter().map(|[x, y]| [*x, *y, 0.0]).collect(),
            None,
        )
        .unwrap(),
    ));
    let poly2 = Curve2::Nurbs(Arc::new(
        NurbsCurve::<2>::new(KnotVector::new(1, knots).unwrap(), xy, None).unwrap(),
    ));
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let line2 = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let bound = |curve: &'static Curve, uv: &'static Curve2, stated: f64| Bound {
        id: e,
        curve,
        spans: Rc::new(Spans::new(curve, 0.0, long)),
        uv: vec![(0, uv)],
        lo: 0.0,
        hi: long,
        ends: [v, v],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0.0, long),
        reach: 1e-5,
        stated,
        smooth: smooth(curve, 0.0, long),
        stops: [false; 2],
    };
    let (a, b) = (
        bound(
            Box::leak(Box::new(line)),
            Box::leak(Box::new(line2)),
            2.9e-7,
        ),
        bound(
            Box::leak(Box::new(poly)),
            Box::leak(Box::new(poly2)),
            4.96e-6,
        ),
    );
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint: START,
        allowed: 2e-5,
        same: 1e-5,
        end: 4e-5,
        slack,
    };
    pair.search(&(a.whole(), b.whole()), budget)
}

/// The accuracies' sum.
const SLACK: Option<f64> = Some(5.25e-6);

/// A bump of 7e-7 to the wrong side, inside the accuracies: a tangent departure, no crossing
/// and nothing undecided. Without the rule it was halved to [`Why::Precision`].
#[test]
fn a_bump_within_the_accuracies_from_a_shared_vertex_is_a_tangent_departure() {
    let (found, open) = departure(7e-7, SLACK);
    assert!(
        found.is_empty() && open.is_none(),
        "{found:?} {:?}",
        open.map(|o| o.1)
    );
    let (found, open) = departure(7e-7, None);
    assert!(found.is_empty(), "{found:?}");
    assert!(
        matches!(open, Some((_, Why::Precision))),
        "{:?}",
        open.map(|o| o.1)
    );
}

/// Past the accuracies the bump is not excused: under the allowance it stays undecided, and
/// past the allowance it is the crossing, whichever side the edge leaves on (upside down,
/// `D` is within the accuracies of zero only just past the crossing, on the side it goes on).
#[test]
fn a_bump_past_the_accuracies_from_a_shared_vertex_is_not() {
    let (found, open) = departure(1e-5, SLACK);
    assert!(
        found.is_empty() && open.is_some(),
        "{found:?} {:?}",
        open.map(|o| o.1)
    );
    for depth in [6e-5, -6e-5] {
        let (found, _) = departure(depth, SLACK);
        assert_eq!(found.len(), 1, "{depth:e}: {found:?}");
    }
}

/// A shallow bump inside the accuracies, then clear, then a deep crossing past the departure's
/// window (a dip to -6e-5 over 4e-3..1.2e-2): the window is read only to the far end of its
/// arms, so the crossing past it is still found with the rule on, as without it (review
/// `loops-review-1`, probe `past_window`).
#[test]
fn a_deep_crossing_past_the_departure_window_is_still_found() {
    let past_window = |x: f64| {
        const FROM: f64 = 4e-3;
        if x < FROM {
            return bump(7e-7, x);
        }
        let base = bump(7e-7, FROM);
        let s = (x - FROM) / 8e-3;
        if s <= 1.0 {
            base - (base + 6e-5) * fmath::sin(core::f64::consts::PI * s)
        } else {
            base + 5e-4 * (s - 1.0)
        }
    };
    for slack in [None, SLACK] {
        let (found, _) = departing(past_window, slack);
        assert_eq!(found.len(), 1, "{slack:?}: {found:?}");
    }
}

/// Row `PF4073`: along a run where the edges lie within the accuracies of each other, the
/// arms of one tangent departure hold the later finer pairs, which are not read again. A
/// polyline wiggling 4.2e-6 about the line (inside the accuracies' sum) over 2 cm from their
/// shared vertex, then leaving it: no crossing and nothing open, under a budget of 10,000.
/// Each departure read from the vertex out cost the search 55,772 (4 times as much for each
/// doubling of the run); with the arms kept it costs 4,808 (twice).
#[test]
fn a_run_within_the_accuracies_reads_each_departure_once() {
    const L: f64 = 2e-2;
    const WAVE: f64 = 5e-4;
    let rise = 2e-4 / (L * L);
    let y = move |x: f64| {
        if x < L {
            0.8 * 5.25e-6 * fmath::sin(TAU * x / WAVE)
        } else {
            rise * (x - L) * (x - L)
        }
    };
    let (found, open) = departing_over(y, SLACK, (2.0 * L, 1600), &mut Budget::new(10_000));
    assert!(found.is_empty(), "{found:?}");
    assert!(open.is_none(), "{open:?}");
}

/// Two edges of a plane face `z = 0` from a vertex at the origin, each over `[0, long]`, the
/// first ends shared, searched as a pair reaching the zone 1e-5 each (allowance 2e-5): the
/// crossings found and what is left open.
fn in_the_normal_plane(a: Curve, b: Curve, long: f64) -> Told {
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let uv: &'static Curve2 = Box::leak(Box::new(Curve2::Line(
        Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
    )));
    let bound = |curve: &'static Curve| Bound {
        id: e,
        curve,
        spans: Rc::new(Spans::new(curve, 0.0, long)),
        uv: vec![(0, uv)],
        lo: 0.0,
        hi: long,
        ends: [v, v],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0.0, long),
        reach: 1e-5,
        stated: 1e-5,
        smooth: smooth(curve, 0.0, long),
        stops: [false; 2],
    };
    let (a, b) = (bound(Box::leak(Box::new(a))), bound(Box::leak(Box::new(b))));
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint: START,
        allowed: 2e-5,
        same: 1e-5,
        end: 4e-5,
        slack: Some(2e-5),
    };
    pair.search(&(a.whole(), b.whole()), &mut Budget::new(1 << 24))
}

/// A line from the origin along `dir`.
fn ray(dir: Vec3) -> Curve {
    Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), dir).unwrap())
}

/// The circle of radius 5 through the origin, along `x` there, its centre `(0, 0, 5 up)`.
fn bending(up: f64) -> Curve {
    let frame = Placed::new(
        Point3::new(0.0, 0.0, 5.0 * up),
        Vec3::new(0.0, -up, 0.0),
        Vec3::new(0.0, 0.0, -up),
    )
    .unwrap();
    Curve::Circle(Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap())
}

/// Row `PF3541`: two edges of a face that lie in one plane through the surface's normal and
/// leave a shared vertex apart along that normal by less than the allowance, so that read
/// across the surface (the frame's `y`) `D` is zero to rounding: a spindle wall's two
/// meridians leaving its pole `1e-5` apart in angle (two lines `x +- 5e-6 z`, within the
/// allowance of each other for their whole length 1), and a horn torus wall's start and end
/// rims leaving the axis tangent (two circles of radius 5 bending apart, within it over 0.01).
/// They were halved to [`Why::Precision`]; read along the normal they are clear. Each the other
/// way round too.
#[test]
fn edges_apart_along_the_normal_under_the_allowance_are_read_along_it() {
    let pairs = [
        (
            ray(Vec3::new(1.0, 0.0, 5e-6)),
            ray(Vec3::new(1.0, 0.0, -5e-6)),
            1.0,
        ),
        (bending(1.0), bending(-1.0), 0.1),
    ];
    for (k, (a, b, long)) in pairs.into_iter().enumerate() {
        for (a, b) in [(a.clone(), b.clone()), (b, a)] {
            let (found, open) = in_the_normal_plane(a, b, long);
            assert!(
                found.is_empty() && open.is_none(),
                "{k}: {found:?} {:?}",
                open.map(|o| o.1)
            );
        }
    }
}

/// The reading along the normal clears only what is clear: a line crossing another in the
/// plane through the normal, 1e-3 up at its start and down past it, is not cleared (it is
/// found or left open), however it is read.
#[test]
fn edges_crossing_along_the_normal_are_not_cleared() {
    let a = ray(Vec3::new(1.0, 0.0, 0.0));
    let b =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 1e-3), Vec3::new(1.0, 0.0, -2e-3)).unwrap());
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let w = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 1e-3)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let f = d.add_edge_pending([w, w]).unwrap();
    let uv: &'static Curve2 = Box::leak(Box::new(Curve2::Line(
        Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
    )));
    let bound = |id, end, curve: &'static Curve| Bound {
        id,
        curve,
        spans: Rc::new(Spans::new(curve, 0.0, 1.0)),
        uv: vec![(0, uv)],
        lo: 0.0,
        hi: 1.0,
        ends: [end, end],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0.0, 1.0),
        reach: 1e-5,
        stated: 1e-5,
        smooth: true,
        stops: [false; 2],
    };
    let (a, b) = (
        bound(e, v, Box::leak(Box::new(a))),
        bound(f, w, Box::leak(Box::new(b))),
    );
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint: FREE,
        allowed: 2e-5,
        same: 1e-5,
        end: 2e-5,
        slack: Some(2e-5),
    };
    let (found, open) = pair.search(&(a.whole(), b.whole()), &mut Budget::new(1 << 24));
    assert!(!found.is_empty() || open.is_some());
}

/// The degree-4 Bezier curve `x -> (x, y(x), z(x))` over `[lo, hi]`, each coordinate given by
/// its power coefficients in `x`.
fn quartic(c: [[f64; 5]; 3], lo: f64, hi: f64) -> Curve {
    let w = hi - lo;
    let binom =
        |n: i32, k: i32| (0..k).fold(1.0, |acc, i| acc * f64::from(n - i) / f64::from(i + 1));
    // The coefficients in `t`, `x = lo + w t`.
    let in_t = |a: [f64; 5]| {
        let mut out = [0.0; 5];
        for (j, aj) in (0..5).zip(a) {
            for k in 0..=j {
                out[k as usize] += aj * binom(j, k) * fmath::powi(lo, j - k) * fmath::powi(w, k);
            }
        }
        out
    };
    let ts = c.map(in_t);
    let pts: Vec<[f64; 3]> = (0..5)
        .map(|i| {
            ts.map(|t| {
                (0..=i)
                    .map(|j| binom(i, j) / binom(4, j) * t[j as usize])
                    .sum()
            })
        })
        .collect();
    let knots = KnotVector::new(4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::<3>::new(knots, pts, None).unwrap()))
}

/// Row `PF3541`, the reading along the normal (review): on the face `z = q x^2 + c (x + l) y`,
/// sloped across the edges, the line `y = 0` over `[-0.1, 0.1]` and the parabola
/// `y = k x^2 - dip` over `[-8, 0.1]` cross twice, at `+-sqrt(dip / k)`, the parabola dipping
/// `dip` (more than the allowance 2e-5) across the line between. Along the normal that dip
/// reads only about `c (x + l) dip`, within the allowance, so a dip or an edge's end read
/// there would clear the pair. Searched in a frame whose normal is the face's at the
/// parabola's middle, held for every piece: the crossings are found or left open, never
/// cleared.
#[test]
fn a_double_crossing_on_a_sloped_face_is_not_cleared_along_the_normal() {
    let (k, q, c, l, xa) = (0.3, 0.1, 0.05, 1.0, 8.0);
    for dip in [3e-5, 5e-5] {
        let ya = [-dip, 0.0, k, 0.0, 0.0];
        let za = [-c * l * dip, -c * dip, q + c * l * k, c * k, 0.0];
        let a = quartic([[0.0, 1.0, 0.0, 0.0, 0.0], ya, za], -xa, 0.1);
        let b = quartic(
            [[0.0, 1.0, 0.0, 0.0, 0.0], [0.0; 5], [0.0, 0.0, q, 0.0, 0.0]],
            -0.1,
            0.1,
        );
        // Both on the face.
        let h = |p: Point3| q * p.x * p.x + c * (p.x + l) * p.y;
        for t in [0.0, 0.3, 0.77, 1.0] {
            let (p, r) = (a.point(t), b.point(t));
            assert!((p.z - h(p)).abs() < 1e-12 && (r.z - h(r)).abs() < 1e-12);
        }
        let x = (0.1 - xa) / 2.0;
        let up = Vec3::new(-(2.0 * q * x + c * (k * x * x - dip)), -(c * (x + l)), 1.0);
        let (found, open) = on_a_plane(a, b, up);
        assert!(
            !found.is_empty() || open.is_some(),
            "a dip of {dip} was cleared"
        );
    }
}

/// Two edges `a`, `b` over `[0, 1]` of the plane face through the origin with normal `up`,
/// ending at vertices of their own, searched as a pair reaching the zone 1e-5 each (allowance
/// 2e-5): the crossings found and what is left open.
fn on_a_plane(a: Curve, b: Curve, up: Vec3) -> Told {
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(9.0, 0.0, 0.0)))
        .unwrap();
    let w = d
        .add_vertex(VertexRecord::new(Point3::new(-9.0, 0.0, 0.0)))
        .unwrap();
    let e = d.add_edge_pending([v, v]).unwrap();
    let f = d.add_edge_pending([w, w]).unwrap();
    let uv: &'static Curve2 = Box::leak(Box::new(Curve2::Line(
        Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
    )));
    let bound = |id, end, curve: &'static Curve| Bound {
        id,
        curve,
        spans: Rc::new(Spans::new(curve, 0.0, 1.0)),
        uv: vec![(0, uv)],
        lo: 0.0,
        hi: 1.0,
        ends: [end, end],
        next: [Vec::new(), Vec::new()],
        bx: Curve::enclose_over(curve, 0.0, 1.0),
        reach: 1e-5,
        stated: 1e-5,
        smooth: smooth(curve, 0.0, 1.0),
        stops: [false; 2],
    };
    let (a, b) = (
        bound(e, v, Box::leak(Box::new(a))),
        bound(f, w, Box::leak(Box::new(b))),
    );
    let surface = Surface::Plane(Plane::new(
        Placed::new(Point3::new(0.0, 0.0, 0.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    let pair = Pair {
        surface: &surface,
        edges: &[],
        a: &a,
        b: &b,
        joint: FREE,
        allowed: 2e-5,
        same: 1e-5,
        end: 2e-5,
        slack: Some(2e-5),
    };
    pair.search(&(a.whole(), b.whole()), &mut Budget::new(1 << 24))
}

/// Row `PF3541`, the reading along the normal (review 3): on the plane `z = 0`, `a` =
/// `(x, s x + c x^3 / 6, h)` and `b` = `(x, 0, -h)` cross once in the face, at `x = 0`, and
/// part monotonically past the allowance across it at both arms' ends, while in space they
/// keep `2h` (under the allowance) apart along the normal. Read along the normal they never
/// meet, so that reading alone would drop the windows round the crossing, and the windows
/// beside them read clear across: the crossing must be found or left open, never cleared
/// (the reviewed tip cleared 125 of these 480).
#[test]
fn an_offset_crossing_in_the_face_is_not_cleared_along_the_normal() {
    let mut cleared = Vec::new();
    for s in [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3] {
        for c in [0.1, 0.3, 1.0, 3.0, 10.0] {
            for h in [1e-6, 3e-6, 6e-6, 9e-6] {
                for (fa, fb) in [(0.37, 0.61), (0.5, 0.5), (0.41, 0.29), (0.3, 0.7)] {
                    let x = [0.0, 1.0, 0.0, 0.0, 0.0];
                    let a = quartic(
                        [x, [0.0, s, 0.0, c / 6.0, 0.0], [h, 0.0, 0.0, 0.0, 0.0]],
                        -fa,
                        1.0 - fa,
                    );
                    let b = quartic([x, [0.0; 5], [-h, 0.0, 0.0, 0.0, 0.0]], -fb, 1.0 - fb);
                    let (found, open) = on_a_plane(a, b, Vec3::new(0.0, 0.0, 1.0));
                    if found.is_empty() && open.is_none() {
                        cleared.push((s, c, h, fa, fb));
                    }
                }
            }
        }
    }
    assert!(cleared.is_empty(), "{} cleared: {cleared:?}", cleared.len());
}

/// A circle of the plane `z = 0` over a whole turn from its seam: its centre, its radius and
/// the direction of its seam (a unit vector) from the centre.
type Round = ([f64; 2], f64, [f64; 2]);

/// Two circles as two loops of one face, each reaching the zone 1e-5 (allowance 2e-5), searched
/// both ways round: the crossings found and what is left open.
fn two_circles(circles: [Round; 2]) -> Told {
    let mut d = Draft::new();
    let mut bounds = Vec::new();
    let uv: &'static Curve2 = Box::leak(Box::new(Curve2::Line(
        Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
    )));
    let turn = TAU;
    for ([x, y], r, [dx, dy]) in circles {
        let seam = Point3::new(x + r * dx, y + r * dy, 0.0);
        let v = d.add_vertex(VertexRecord::new(seam)).unwrap();
        let e = d.add_edge_pending([v, v]).unwrap();
        let frame = Placed::new(
            Point3::new(x, y, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(dx, dy, 0.0),
        )
        .unwrap();
        let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        let curve: &'static Curve = Box::leak(Box::new(Curve::Circle(c)));
        bounds.push(Bound {
            id: e,
            curve,
            spans: Rc::new(Spans::new(curve, 0.0, turn)),
            uv: vec![(0, uv)],
            lo: 0.0,
            hi: turn,
            ends: [v, v],
            next: [Vec::new(), Vec::new()],
            bx: Curve::enclose_over(curve, 0.0, turn),
            reach: 1e-5,
            stated: 1e-5,
            smooth: smooth(curve, 0.0, turn),
            stops: [false; 2],
        });
    }
    let [a, b] = <[Bound<'_>; 2]>::try_from(bounds).ok().unwrap();
    let surface = Surface::Plane(Plane::new(Placed::WORLD));
    let mut told = Vec::new();
    for (a, b) in [(&a, &b), (&b, &a)] {
        let pair = Pair {
            surface: &surface,
            edges: &[],
            a,
            b,
            joint: FREE,
            allowed: 2e-5,
            same: 1e-5,
            end: 2e-5,
            slack: Some(2e-5),
        };
        told.push(pair.search(&(a.whole(), b.whole()), &mut Budget::new(1 << 24)));
    }
    let [ab, ba] = <[Told; 2]>::try_from(told).unwrap();
    assert_eq!(ab.0.len(), ba.0.len());
    assert_eq!(ab.1.is_some(), ba.1.is_some());
    ab
}

/// Two circles of the plane `z = 0` touching from outside at the origin, radius 4 about
/// `(-4, 0)` and 24 about `(24, 0)`, each over a whole turn from its seam on its `x` axis
/// (`x` along `+x` for `seam_on_small`, else along `-x`) ([`two_circles`]).
fn circles_touching(seam_on_small: bool) -> Told {
    let dir = if seam_on_small { 1.0 } else { -1.0 };
    two_circles([
        ([-4.0, 0.0], 4.0, [dir, 0.0]),
        ([24.0, 0.0], 24.0, [dir, 0.0]),
    ])
}

/// Two loops touching where one edge has its seam vertex and the other runs on (a round's rail
/// just reaching a hole's rim): no crossing and nothing undecided (the pieces beside the vertex
/// once met it at one `x` only, read as [`Why::Precision`]).
#[test]
fn circles_touching_at_one_seam_vertex_do_not_cross() {
    for seam_on_small in [true, false] {
        let (found, open) = circles_touching(seam_on_small);
        assert!(
            found.is_empty() && open.is_none(),
            "seam on the small circle {seam_on_small}: {found:?} {open:?}"
        );
    }
}

/// The touch above pushed into a crossing: the large circle moved `1e-3` towards the small one,
/// fifty allowances, so the seam vertex at the touch lies that far inside the other loop and the
/// circles cross at `y = +-0.083`. The pieces dropped beside the vertex hold neither crossing:
/// both are found, with the seam of either circle there.
#[test]
fn circles_overlapping_past_the_allowance_at_a_seam_vertex_cross() {
    for dir in [1.0, -1.0] {
        let (found, _) = two_circles([
            ([-4.0, 0.0], 4.0, [dir, 0.0]),
            ([24.0 - 1e-3, 0.0], 24.0, [dir, 0.0]),
        ]);
        assert_eq!(found.len(), 2, "seam along {dir} x: {found:?}");
    }
}

/// Circles of radius 5 about the origin and `(6, 0)` cross at `(3, +-4)`. Each one's seam is
/// `1e-3` round from a crossing (fifty allowances): one at `(3, 4)` on the first, one at
/// `(3, -4)` on the second. Both crossings are found beside the seam vertices.
#[test]
fn circles_crossing_beside_their_seam_vertices_cross() {
    let turned = |[x, y]: [f64; 2], a: f64| {
        let (s, c) = fmath::sin_cos(a / 5.0);
        [(x * c - y * s) / 5.0, (x * s + y * c) / 5.0]
    };
    let (found, _) = two_circles([
        ([0.0, 0.0], 5.0, turned([3.0, 4.0], 1e-3)),
        ([6.0, 0.0], 5.0, turned([-3.0, -4.0], 1e-3)),
    ]);
    assert_eq!(found.len(), 2, "{found:?}");
}

/// The polyline of [`departing_over`] that crosses the line once in each of its spans, 1e-4 deep.
fn crossed_in_each_span(spans: u32, budget: &mut Budget) -> Told {
    let long = 10.0 * f64::from(spans);
    let y = |x: f64| match (x / 10.0).round() {
        0.0 => 0.0,
        k if k % 2.0 == 0.0 => 1e-4,
        _ => -1e-4,
    };
    departing_over(y, SLACK, (long, spans), budget)
}

/// More crossings than a pair is cut into pieces for: the search stops at its own limit, with
/// budget left, and more budget does not move it. A share spent exactly is not one run out, and
/// one unit less is.
#[test]
fn the_most_pieces_of_a_pair_are_no_spent_budget() {
    let mut spare = Budget::new(1 << 40);
    let (found, open) = crossed_in_each_span(6000, &mut spare);
    assert!(!found.is_empty() && found.len() < 6000, "{}", found.len());
    assert!(matches!(open, Some((_, Why::Ceiling))), "{open:?}");
    assert!(spare.used() < spare.limit());

    let mut free = Budget::new(1 << 40);
    let (all, open) = crossed_in_each_span(16, &mut free);
    assert!(open.is_none() && !all.is_empty(), "{open:?}");
    let mut exact = Budget::new(free.used());
    let (same, open) = crossed_in_each_span(16, &mut exact);
    assert!(open.is_none() && same.len() == all.len(), "{open:?}");
    assert_eq!(exact.used(), exact.limit());
    let mut short = Budget::new(free.used() - 1);
    crossed_in_each_span(16, &mut short);
    assert!(short.used() > short.limit());
}

/// The radii alone cannot part these. Tilting one through the other must put
/// the pair back through the crossing search.
#[test]
fn the_planes_part_two_turned_rims_only_while_they_are_clear() {
    let n = Vec3::new(0.768, -0.576, 0.28);
    let x = Vec3::new(0.6, 0.8, 0.0);
    let o = Point3::new(1e5, -2e5, 5e4);
    let ring = |h: f64, tilt: f64| {
        let f = Placed::new(o + n * h, n + x * tilt, x).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(3e4), Sense::Forward).unwrap())
    };
    let a = ring(0.0, 0.0);
    assert!(planes_part(&a, &ring(2e-5, 0.0)));
    assert!(!planes_part(&a, &ring(2e-5, 1e-9)));
    assert!(!planes_part(&a, &a));
    // two last places of the centre's coordinates: as far as these are written, one circle
    assert!(!planes_part(&a, &ring(6e-11, 0.0)));
}
