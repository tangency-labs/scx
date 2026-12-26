// Written for solidcorex. Apache-2.0.
//! Splines of very little weight. The kernel evaluates a rational spline from the rounded
//! products `w P`; at a weight of 2^-1060 those keep a coordinate to 2^-14 mm, so its points may
//! be 3e-5 mm from the control points `P` it was given. With less it makes no body. The truths
//! here are the body's own: its vertices, and the flat square it is.

use scx_brep::EdgeShape;
use scx_curve::Curve;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;

/// Where along x the body is, and how far off it along x and above it the control points are:
/// what a product with [`light`] loses. At 0 nothing is lost, but a reader has to do with the
/// weight.
const LOST: [(f64, [f64; 2]); 6] = [
    (0.0, [0.0, 2e-5]),
    (0.0, [0.0, -3e-5]),
    (0.0, [0.0, 0.0]),
    (FAR, [0.0, 2e-5]),
    (FAR, [0.0, -3e-5]),
    (FAR, [1.0 / 65536.0, 0.0]),
];

/// 2^35 mm, where 3e-5 mm is four roundings. The reader takes no coordinate of 1e9 mm or more, so
/// there the file alone is looked at.
const FAR: f64 = (1_u64 << 35) as f64;

/// 2^-1060.
fn light() -> f64 {
    f64::from_bits(1 << 14)
}

/// `body` written with each uncertainty the context can state.
fn both_ways(body: &Brep) -> [Written; 2] {
    let ways = [ContextUncertainty::Resolution, ContextUncertainty::Loosest];
    ways.map(|way| {
        let options = WriteOptions::default().stating(way);
        run(|cx| write_bodies("light", &[Body::new("light", body)], &options, cx)).unwrap()
    })
}

/// The coordinates of a list of `CARTESIAN_POINT`s.
fn listed(ex: &Exchange, list: &Param) -> Vec<V> {
    let points = list.as_list().unwrap().iter();
    points.map(|p| coords(ex, rid(p))).collect()
}

fn far(a: V, b: V) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

/// A block one edge of which is a spline: its curve in the file ends at the file's vertices, to
/// what the file states, and the block is read back.
#[test]
fn an_edge_of_little_weight_ends_at_its_vertices_in_the_file() {
    for (x, [by, height]) in LOST {
        let body = block([x, 0.0, 0.0], [5.0; 3]);
        let on = |p: Point3| p.y == 0.0 && p.z == 0.0;
        let mut edges = body.edges();
        let edge = edges.find(|e| on(e.start().point()) && on(e.end().point()));
        let edge = edge.unwrap();
        let EdgeShape::Curve { interval, .. } = edge.geometry().shape else {
            panic!("no curve")
        };
        let (a, b) = (interval.min(), interval.max());
        let net = [edge.start(), edge.end()].map(|v| [v.point().x + by, 0.0, height]);
        let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let weights = vec![light(); 2];
        let spline = NurbsCurve::new(knots, net.to_vec(), Some(weights)).unwrap();
        let mut draft = body.edit();
        let curve = Curve::Nurbs(Arc::new(spline));
        draft.attach_curve(edge.id(), curve, interval).unwrap();
        let body = draft.finish(&doc()).unwrap().0;
        for w in both_ways(&body) {
            let id = w.edges[0][0].iter().find(|e| e.0 == edge.id()).unwrap().1;
            let says = w.uncertainty;
            assert!(w.accuracies.is_empty(), "{:?}", w.accuracies);
            let text = w.into_parts().0.text;
            let ex = parse(&text).unwrap().exchange;
            let e = get(&ex, id).params();
            let ends = [1, 2].map(|k| coords(&ex, rid(&get(&ex, rid(&e[k])).params()[1])));
            // Degree, control points, ..
            let spline = get(&ex, rid(&e[3])).record("B_SPLINE_CURVE").unwrap();
            let points = listed(&ex, &spline[1]);
            assert_eq!(points.len(), 2);
            for (p, v) in points.into_iter().zip(ends) {
                let off = far(p, v);
                assert!(off <= says, "{x} {by} {height}: {off} mm, {says} stated");
            }
            if x == 0.0 {
                let (_, imp) = read_back(&text);
                assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
                close(measure(&imp.built[0].body).0, 125.0, 1e-9);
            }
        }
    }
}

/// A square sheet, one control point of which is off its plane by what the weight loses: the
/// file's surface is the flat one its edges, its vertices and its stated area are of.
#[test]
fn a_surface_of_little_weight_is_the_one_the_file_states_the_area_of() {
    for (x, [by, height]) in LOST {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut net = [
            [x, 0.0, 0.0],
            [x, 10.0, 0.0],
            [x + 10.0, 0.0, 0.0],
            [x + 10.0, 10.0, 0.0],
        ];
        let corners = net;
        net[3] = [x + 10.0 + by, 10.0, height];
        let points = Net::new(2, 2, net.to_vec()).unwrap();
        let weights = Net::new(2, 2, vec![light(); 4]).unwrap();
        let s = NurbsSurface::new(knots(), knots(), points, Some(weights)).unwrap();
        let body = run(|cx| scx_make::nurbs_sheet(s, None, cx)).unwrap().body;
        let at = |c: &V| body.vertices().any(|v| v.point() == Point3::from(*c));
        assert!(corners.iter().all(at));
        for w in both_ways(&body) {
            let (face, says) = (w.faces[0][0][0].1, w.uncertainty);
            if x == 0.0 {
                assert_eq!(w.validation.len(), 1);
                close(w.validation[0].area, 100.0, 1e-9);
            }
            let text = w.into_parts().0.text;
            let ex = parse(&text).unwrap().exchange;
            let of = rid(&get(&ex, face).params()[2]);
            // Both degrees, the rows of control points, ..
            let spline = get(&ex, of).record("B_SPLINE_SURFACE").unwrap();
            let rows = spline[2].as_list().unwrap();
            let points: Vec<V> = rows.iter().flat_map(|row| listed(&ex, row)).collect();
            assert_eq!(points.len(), 4);
            for (p, corner) in points.into_iter().zip(corners) {
                let off = far(p, corner);
                assert!(off <= says, "{x} {by} {height}: {off} mm, {says} stated");
            }
            if x == 0.0 {
                let (_, imp) = read_back(&text);
                assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
                let (_, area, _) = measure(&imp.built[0].body);
                close(area, 100.0, 1e-9);
            }
        }
    }
}
