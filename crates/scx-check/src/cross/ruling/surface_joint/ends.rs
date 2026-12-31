// Written for solidcorex. Apache-2.0.
// Two perpendicular unit squares, a (3,1) strip and a (1,3) wall.
// Their supports meet along the whole side. In the shortened case
// the outer eighths have separate topological edges on each face.
#[test]
fn the_unsewn_ends_of_a_partly_shared_rail_are_not_the_edge() {
    use scx_brep::{
        Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
        ShellRecord, UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::{
        budget::{Budget, Stop},
        extent1d::Extent1d,
        frame::Sense::{Forward, Reversed},
        vector2d::{Point2, Vec2},
        vector3d::Point3,
    };
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;
    let cubic = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
    let linear = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let controls = [0., 1. / 3., 2. / 3., 1.].map(|y| [0., y, 0.]);
    let rail = Curve::Nurbs(Arc::new(
        NurbsCurve::new(cubic.clone(), controls.to_vec(), None).unwrap(),
    ));
    // A cut parameter alone does not interrupt the contact. Omitting
    // either end or the middle from the common edges does.
    for (times, sewn, changed) in [
        (vec![0., 1.], vec![true], None),
        (vec![0., 0.125, 0.875, 1.], vec![false, true, false], None),
        (vec![0., 0.125, 0.875, 1.], vec![true, false, true], None),
        (vec![0., 0.125, 0.875, 1.], vec![true, true, true], None),
        (vec![0., 0.25, 1.], vec![true, true], None),
        (vec![0., 0.25, 1.], vec![true, true], Some(true)),
        (vec![0., 0.25, 1.], vec![true, true], Some(false)),
    ] {
        let covers = changed.is_none() && sewn.iter().all(|&part| part);
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let pts = times
            .iter()
            .map(|&y| {
                d.add_vertex(VertexRecord::new(Point3::new(0., y, 0.)))
                    .unwrap()
            })
            .collect::<Vec<_>>();
        let mut shared = Vec::new();
        let mut faces = Vec::new();
        for wall in [false, true] {
            let mut contour = Vec::new();
            let mut next = 0;
            for (i, pair) in times.windows(2).enumerate() {
                let interval = Extent1d::new(pair[0], pair[1]).unwrap();
                let mut add = || {
                    d.add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: rail.clone(),
                            interval,
                        },
                        [pts[i], pts[i + 1]],
                    ))
                    .unwrap()
                };
                let edge = if sewn[i] {
                    if wall {
                        let edge = shared[next];
                        next += 1;
                        edge
                    } else {
                        let id = add();
                        shared.push(id);
                        id
                    }
                } else {
                    add()
                };
                let dir = if wall { Vec2::Y } else { Vec2::X };
                // The same points at the same parameters, but a different
                // pcurve on just one side of the second piece. Neither loop
                // can lend the other its proof of a single curve.
                let pc = if i == 1 && changed == Some(wall) {
                    Curve2::Nurbs(Arc::new(
                        NurbsCurve::new(linear.clone(), vec![[0., 0.], [dir.x, dir.y]], None)
                            .unwrap(),
                    ))
                } else {
                    Curve2::Line(Line2::new(Point2::ORIGIN, dir).unwrap())
                };
                contour.push(EdgeUse::new(
                    edge,
                    if wall { Reversed } else { Forward },
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                ));
            }
            if wall {
                contour.reverse();
            }
            let far = |y| if wall { [1., y, 0.] } else { [0., y, -1.] };
            let net = if wall {
                let points = controls
                    .into_iter()
                    .chain(controls.map(|q| far(q[1])))
                    .collect();
                NurbsSurface::new(
                    linear.clone(),
                    cubic.clone(),
                    Net::new(2, 4, points).unwrap(),
                    None,
                )
            } else {
                let points = controls.into_iter().flat_map(|p| [p, far(p[1])]).collect();
                NurbsSurface::new(
                    cubic.clone(),
                    linear.clone(),
                    Net::new(4, 2, points).unwrap(),
                    None,
                )
            }
            .unwrap();
            let a = if wall { 0 } else { times.len() - 1 };
            let b = times.len() - 1 - a;
            let xyz = [
                Point3::new(0., times[a], 0.),
                Point3::from_array(far(times[a])),
                Point3::from_array(far(times[b])),
                Point3::new(0., times[b], 0.),
            ];
            let ids = [
                pts[a],
                d.add_vertex(VertexRecord::new(xyz[1])).unwrap(),
                d.add_vertex(VertexRecord::new(xyz[2])).unwrap(),
                pts[b],
            ];
            let uv = if wall {
                [(0., 0.), (1., 0.), (1., 1.), (0., 1.)]
            } else {
                [(1., 0.), (1., 1.), (0., 1.), (0., 0.)]
            };
            for i in 0..3 {
                let interval = Extent1d::new(0., 1.).unwrap();
                let curve = Curve::Line(Line::new(xyz[i], xyz[i + 1] - xyz[i]).unwrap());
                let e = d
                    .add_edge(EdgeGeom::new(
                        EdgeShape::Curve { curve, interval },
                        [ids[i], ids[i + 1]],
                    ))
                    .unwrap();
                let (x, y) = uv[i];
                let (s, t) = uv[i + 1];
                let curve =
                    Curve2::Line(Line2::new(Point2::new(x, y), Vec2::new(s - x, t - y)).unwrap());
                contour.push(EdgeUse::new(
                    e,
                    Forward,
                    UseGeom::Pcurve { curve, interval },
                ));
            }
            faces.push(
                d.add_face(FaceRecord::new(
                    scx_surface::Surface::Nurbs(Arc::new(net)),
                    [shell, shell],
                    vec![LoopRecord::new(contour)],
                ))
                .unwrap(),
            );
        }
        let doc = Document::default();
        let body = d.finish(&doc).map_err(|e| e.cause).unwrap().0;
        let strip = body.face(faces[0]).unwrap();
        let wall = body.face(faces[1]).unwrap();
        let stop = Stop::new();
        if shared.len() == 2 {
            let span =
                super::super::run::span(wall, strip, &shared, &mut Budget::unlimited(), &stop);
            assert_eq!(span.is_some(), covers);
        }
        if shared.len() == 3 {
            shared.reverse();
            let limits = |ids: &[_]| {
                super::super::run::span(wall, strip, ids, &mut Budget::unlimited(), &stop)
            };
            assert_eq!(limits(&shared), Extent1d::new(0., 1.));
            assert!(limits(&[shared[0], shared[2]]).is_none());
            assert!(limits(&[shared[0], shared[1], shared[1]]).is_none());
        }
        let run = |budget: &mut Budget| {
            crate::cross::ruling::scan(budget, &stop, |share| {
                super::prove(wall, strip, &shared, 1e-5, 1e-5, share, &stop)
            })
        };
        let mut budget = Budget::unlimited();
        assert_eq!(run(&mut budget).unwrap(), covers);
        let work = budget.used();
        assert!(work > 1 && work < super::WORK);
        for grant in [0, 1, work - 1, work, work + 1] {
            let mut b = Budget::new(7 + grant);
            b.record(7);
            let result = run(&mut b);
            if grant < work {
                assert!(matches!(result, Err(crate::cross::Halt::Exhausted)));
                assert!(b.used() > b.limit());
            } else {
                assert_eq!(result.unwrap(), covers);
                assert_eq!(b.used(), work + 7);
            }
        }
        stop.set();
        assert!(matches!(
            run(&mut Budget::unlimited()),
            Err(crate::cross::Halt::Cancelled)
        ));
    }
}
