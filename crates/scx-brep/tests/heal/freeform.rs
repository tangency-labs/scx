// Written for solidcorex. Apache-2.0.
//! Independently represented free-form faces meeting at an isoparametric cut.
use super::*;
use Sense::{Forward, Reversed};
use scx_brep::{Brep, Dissolve, DissolveScope};
use scx_curve::Line2;
use scx_num::{
    extent2d::Extent2d,
    vector2d::{Point2, Vec2},
};
use scx_nurbs::Approach;
use scx_nurbs_surface::{
    Net, NurbsSurface,
    ParamAxis::{U, V},
};

type N = NurbsSurface<3>;
fn point(n: &N, u: f64, v: f64) -> Point3 {
    let [x, y, z] = n.point([u, v], [Approach::Above; 2]).unwrap();
    Point3::new(x, y, z)
}
fn net() -> N {
    let deg = 6;
    let seed = 2;
    let mut points = vec![];
    let mut w = vec![];
    let k = |d| KnotVector::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap();
    let b = 3;
    for i in 0..=deg {
        for j in 0..=b {
            let z = ((i * i * 3 + j * i * 5 + j * j * 7 + seed * (i * 2 + j * 3) + i * j * j * 3)
                % 23) as f64;
            points.push([
                4. * f64::from(i as u32),
                3. * f64::from(j as u32),
                (z - 11.) / 8.,
            ]);
            w.push(1. + ((i * 3 + j * 5 + i * j + seed) % 7) as f64 / 32.);
        }
    }
    N::new(
        k(deg),
        k(b),
        Net::new(deg + 1, b + 1, points).unwrap(),
        Some(Net::new(deg + 1, b + 1, w).unwrap()),
    )
    .unwrap()
}

#[derive(Clone, Copy, Debug)]
enum Edit {
    Split,
    Along,
    Both,
    Raised,
    Overlap,
    Chart,
    Whole,
    Crease,
}
fn build(n: &N, cut: f64, edit: Edit, swap: bool) -> (Brep, EdgeId) {
    let (mut l, mut r) = n.split(U, cut).unwrap();

    let mut right = (1., 0., 1., 0.);
    match edit {
        Edit::Split => {}
        Edit::Whole => {
            l = n.clone();
            r = n.elevate(U, 1).unwrap();
        }
        Edit::Overlap => {
            l = n.split(U, 0.875).unwrap().0;
            r = n.split(U, 0.125).unwrap().1;
        }
        Edit::Both => {
            l = l.insert_knot(V, 0.25, 1).unwrap();
            r = r.insert_knot(V, 0.625, 2).unwrap();
        }
        Edit::Along => r = r.insert_knot(U, cut + (1. - cut) * 0.5, 1).unwrap(),
        Edit::Raised | Edit::Crease => {
            if matches!(edit, Edit::Crease) {
                // Preserve the position and tangent of the divider. Break curvature on one row.
                let mut points = r.points().clone();
                points.row_mut(2).unwrap()[2][2] += 1e-8;
                r = r.with_points(points).unwrap();
            }
            l = l.elevate(V, 1).unwrap();
            r = r.elevate(U, 1).unwrap().insert_knot(V, 0.375, 1).unwrap();
        }
        Edit::Chart => {
            right = (2., 4., 0.5, -2.);
            r = r
                .with_ends(Extent2d::from_bounds(2. * cut + 4., -2., 6., -1.5).unwrap())
                .unwrap();
        }
    }
    sheet(n, &[0., cut, 1.], vec![l, r], right, swap)
}

fn sheet(
    n: &N,
    xs: &[f64],
    pieces: Vec<N>,
    right: (f64, f64, f64, f64),
    swap: bool,
) -> (Brep, EdgeId) {
    let count = pieces.len();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    assert_eq!(xs.len(), count + 1);
    let vs: Vec<_> = xs
        .iter()
        .flat_map(|&u| [point(n, u, 0.), point(n, u, 1.)])
        .map(|p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let mut edges = Vec::new();
    for (i, j) in (0..=count)
        .map(|i| (2 * i, 2 * i + 1))
        .chain((0..count * 2).map(|i| (i, i + 2)))
    {
        let fixed = if j == i + 1 { U } else { V };
        let t = if fixed == U {
            xs[i / 2]
        } else {
            (i % 2) as f64
        };
        let (a, b) = if fixed == U {
            (0., 1.)
        } else {
            (xs[i / 2], xs[j / 2])
        };
        let interval = Extent1d::new(a, b).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Nurbs(n.iso(fixed, t).unwrap().into()),
            interval,
        };
        let e = d.add_edge(EdgeGeom::new(shape, [vs[i], vs[j]])).unwrap();
        edges.push((e, interval, fixed, t));
    }
    for (h, m) in pieces.into_iter().enumerate() {
        let (a, b, c, g) = if h == 0 { (1., 0., 1., 0.) } else { right };
        let mut uses: Vec<_> = [
            (count + 1 + 2 * h, Forward),
            (h + 1, Forward),
            (count + 2 + 2 * h, Reversed),
            (h, Reversed),
        ]
        .into_iter()
        .map(|(i, s)| {
            let (e, interval, axis, t) = edges[i];
            let (o, v) = if axis == U {
                (Point2::new(a * t + b, g), Vec2::new(0., c))
            } else {
                (Point2::new(b, c * t + g), Vec2::new(a, 0.))
            };
            let (o, v, s) = if swap {
                (Point2::new(o.y, o.x), Vec2::new(v.y, v.x), s.reversed())
            } else {
                (o, v, s)
            };
            EdgeUse::new(
                e,
                s,
                UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(o, v).unwrap()),
                    interval,
                },
            )
        })
        .collect();
        if swap {
            uses.reverse();
        }
        let m = if swap { m.swapped() } else { m };
        d.add_face(FaceRecord::new(
            Surface::Nurbs(m.into()),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    (
        d.finish_checking_all(&Document::default()).unwrap().0,
        edges[1].0,
    )
}

#[test]
fn freeform_dividers() {
    let n = net();
    for swap in [false, true] {
        for edit in [
            Edit::Split,
            Edit::Along,
            Edit::Both,
            Edit::Raised,
            Edit::Overlap,
            Edit::Chart,
            Edit::Whole,
            Edit::Crease,
        ] {
            let (b, e) = build(&n, 0.5, edit, swap);
            let pair = b.edge_face_pair(e).unwrap();
            let edges = BTreeSet::from([e]);
            for scope in [DissolveScope::Body, DissolveScope::Edges(&edges)] {
                let ask = Dissolve {
                    scope,
                    ..Dissolve::default()
                };
                let result = b.dissolve(&ask, &doc()).unwrap();
                if matches!(edit, Edit::Crease) {
                    assert!(result.result.is_none());
                    continue;
                }
                let (body, history) = result
                    .result
                    .unwrap_or_else(|| panic!("{edit:?} swap={swap} {:?}", result.skipped));
                checked(&body.edit());
                assert_eq!(body.faces().len(), 1);
                assert!(body.edge(e).is_none());
                assert_eq!(history.faces.kept(pair[0]), history.faces.kept(pair[1]));
                assert!(history.edges.kept(e).is_empty());
                assert!(
                    body.dissolve(&Dissolve::default(), &doc())
                        .unwrap()
                        .result
                        .is_none()
                );
                assert!(
                    b.dissolve(
                        &Dissolve {
                            protected: edges.clone(),
                            ..ask
                        },
                        &doc()
                    )
                    .unwrap()
                    .result
                    .is_none()
                );
                let joined = body.faces().next().unwrap().surface().exact_net().unwrap();
                for u in [0.125, 0.5, 0.875] {
                    for v in [0., 0.3, 1.] {
                        let target = if matches!(edit, Edit::Chart) && u > 0.5 {
                            2. * u - 0.5
                        } else {
                            u
                        };
                        let got = if swap {
                            point(joined, v, target)
                        } else {
                            point(joined, target, v)
                        };
                        assert!((got - point(&n, u, v)).length() < 1e-11);
                    }
                }
            }
        }
    }
}

#[test]
fn chain_from_the_original_strips() {
    let n = net();
    let xs = [0., 0.125, 0.25, 0.5, 0.75, 1.];
    for swap in [false, true] {
        let mut pieces = Vec::new();
        for (i, &[lo, hi]) in xs.array_windows().enumerate() {
            let mut s = if lo == 0. {
                n.clone()
            } else {
                n.split(U, lo).unwrap().1
            };
            if hi < 1. {
                s = s.split(U, hi).unwrap().0;
            }
            if i % 2 == 1 {
                s = s.insert_knot(V, 0.375, 1).unwrap();
            }
            pieces.push(s);
        }
        let mut kinked = pieces.clone();
        let mut points = kinked[2].points().clone();
        points.row_mut(2).unwrap()[2][2] += 1e-8;
        kinked[2] = kinked[2].with_points(points).unwrap();
        let (split, _) = sheet(&n, &xs, kinked, (1., 0., 1., 0.), swap);
        let cleaned = split
            .dissolve(&Dissolve::default(), &doc())
            .unwrap()
            .result
            .unwrap()
            .0;
        checked(&cleaned.edit());
        assert_eq!(cleaned.faces().len(), 3);
        assert!(
            cleaned
                .dissolve(&Dissolve::default(), &doc())
                .unwrap()
                .result
                .is_none()
        );
        let (body, edge) = sheet(&n, &xs, pieces, (1., 0., 1., 0.), swap);
        let done = body.dissolve(&Dissolve::default(), &doc()).unwrap();
        let (out, history) = done.result.unwrap();
        checked(&out.edit());
        assert_eq!(out.faces().len(), 1);
        let f = out.faces().next().unwrap().id();
        for source in body.faces() {
            assert_eq!(history.faces.kept(source.id()), vec![f]);
        }
        assert!(
            out.dissolve(&Dissolve::default(), &doc())
                .unwrap()
                .result
                .is_none()
        );
        let keep = Dissolve {
            protected: BTreeSet::from([edge]),
            ..Dissolve::default()
        };
        let retained = body.dissolve(&keep, &doc()).unwrap().result.unwrap().0;
        assert!(retained.edge(edge).is_some());
        assert_eq!(retained.faces().len(), 2);
    }
}
