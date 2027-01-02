// Written for solidcorex. Apache-2.0.
//! A face passing a shared vertex twice (rows `PF5356`, `PF5395`): the corner ball is proved
//! only where every pass of a face lies at one foot of one regular chart (module doc, "A face
//! passing twice"). Each sheet is built from plain values; the faces' only common points are
//! known in closed form.

use super::*;
use scx_brep::{
    Document, Draft, EdgeGeom, FaceRecord, Given, RegionId, ShellRecord, VertexRecord, op::Proofs,
};
use scx_curve::{Curve2, Line, Line2};
use scx_num::frame::{Frame, Sense};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Plane;

/// A clamped knot vector of degree `i` over `[lo, hi]`.
pub(super) fn knots(i: usize, lo: f64, hi: f64) -> KnotVector {
    KnotVector::new(i, [vec![lo; i + 1], vec![hi; i + 1]].concat())
        .unwrap_or_else(|_| unreachable!())
}

/// The cubic ruled sheet `S(u, v) = (u(1 - u), v, u^2(1 - u))` (the reviewer's witness,
/// notes/review-tcn1-1217-response.md): regular, and `S(0, 0) = S(1, 0) = 0`, the two
/// preimages' oriented normals `(0, 0, 1)` and `(1, 0, -1)`.
fn cubic_sheet() -> Surface {
    let pts = [(-2., 2.), (1., -3.), (1., 4.), (-2., -4.)]
        .into_iter()
        .flat_map(|(x, z)| [-3., 3.].map(|y| [x, y, z]))
        .collect();
    Surface::Nurbs(
        NurbsSurface::new(
            knots(3, -1., 2.),
            knots(1, -3., 3.),
            Net::new(4, 2, pts).unwrap_or_else(|_| unreachable!()),
            None,
        )
        .unwrap_or_else(|_| unreachable!())
        .into(),
    )
}

/// The plane through the origin with normal `n`, its u axis along `x`.
pub(super) fn plane(n: Vec3, x: Vec3) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, n, x).unwrap_or_else(|| unreachable!()),
    ))
}

/// A surface's partial derivatives at a place of its uv.
type Partials = fn(Point2) -> [Vec3; 2];

/// One face to build: its surface, its one loop's corners in uv (the vertex at the origin
/// may appear more than once), and where its edges are the surface's images of the uv
/// segments, cubics at most, its partial derivatives there (else they are 3D lines).
pub(super) struct Sheet {
    pub(super) surface: Surface,
    pub(super) ring: Vec<(f64, f64)>,
    pub(super) along: Option<Partials>,
    /// Loops of straight edges after the first, each clockwise in uv.
    pub(super) holes: Vec<Vec<(f64, f64)>>,
}

/// The body of `sheets` (one face each, every loop counter-clockwise in uv), its vertices
/// merged by position and an edge between two vertices shared, used the other way by the
/// second face; the vertex at the origin.
pub(super) fn build(sheets: Vec<Sheet>) -> (Brep, VertexId) {
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap_or_else(|_| unreachable!());
    let mut verts: Vec<(Point3, VertexId)> = Vec::new();
    let mut edges: Vec<([VertexId; 2], EdgeId)> = Vec::new();
    for Sheet {
        surface,
        ring,
        along,
        holes,
    } in sheets
    {
        let mut loops = vec![];
        let mut given = vec![];
        for ring in std::iter::once(ring).chain(holes) {
            let points = ring
                .into_iter()
                .map(|(x, y)| Point2::new(x, y))
                .collect::<Vec<_>>();
            let mut ids = Vec::new();
            for &p in &points {
                let q = surface.point(p);
                let id = if let Some(&(_, id)) = verts.iter().find(|(x, _)| x.distance(q) < 1e-9) {
                    id
                } else {
                    let id = d
                        .add_vertex(VertexRecord::new(q))
                        .unwrap_or_else(|_| unreachable!());
                    verts.push((q, id));
                    id
                };
                ids.push(id);
            }
            let mut uses = vec![];
            for i in 0..ids.len() {
                let j = (i + 1) % ids.len();
                let (p, q) = (points[i], points[j]);
                let interval = Extent1d::new(0., 1.).unwrap_or_else(|| unreachable!());
                if let Some(&(_, e)) = edges.iter().find(|(k, _)| *k == [ids[j], ids[i]]) {
                    uses.push((e, Sense::Reversed));
                    given.push(Given {
                        edge: e,
                        sense: Sense::Reversed,
                        pcurve: Curve2::Line(
                            Line2::new(q, p - q).unwrap_or_else(|_| unreachable!()),
                        ),
                        interval,
                        bound: None,
                    });
                    continue;
                }
                let (m, n) = (surface.point(p), surface.point(q));
                let c = if let Some(partials) = along {
                    // The image `S(p + t (q - p))` by its ends and its derivatives there.
                    let deriv = |at: Point2| {
                        let [su, sv] = partials(at);
                        su * (q.x - p.x) + sv * (q.y - p.y)
                    };
                    Curve::Nurbs(
                        NurbsCurve::new(
                            knots(3, 0., 1.),
                            [m, m + deriv(p) / 3., n - deriv(q) / 3., n]
                                .map(|p| [p.x, p.y, p.z])
                                .to_vec(),
                            None,
                        )
                        .unwrap_or_else(|_| unreachable!())
                        .into(),
                    )
                } else {
                    Curve::Line(Line::new(m, n - m).unwrap_or_else(|_| unreachable!()))
                };
                let e = d
                    .add_edge(EdgeGeom::new(
                        EdgeShape::Curve { curve: c, interval },
                        [ids[i], ids[j]],
                    ))
                    .unwrap_or_else(|_| unreachable!());
                edges.push(([ids[i], ids[j]], e));
                uses.push((e, Sense::Forward));
                given.push(Given {
                    edge: e,
                    sense: Sense::Forward,
                    pcurve: Curve2::Line(Line2::new(p, q - p).unwrap_or_else(|_| unreachable!())),
                    interval,
                    bound: None,
                });
            }
            loops.push(uses);
        }
        let (loops, _) = d
            .fitted_loops(
                &surface,
                &loops,
                &given,
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|_| unreachable!());
        d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap_or_else(|_| unreachable!());
    }
    let v = verts
        .iter()
        .find(|(p, _)| p.distance(Point3::ORIGIN) < 1e-9)
        .map_or_else(|| unreachable!(), |&(_, id)| id);
    let (body, _) = (d.finish(&doc)).unwrap_or_else(|e| panic!("{:?}", e.cause));
    (body, v)
}

/// The corner ball of the body's first two faces at `v` for claims 0, `1e-5` and `1e-4`
/// (allowance `1e-5`).
fn balls(body: &Brep, v: VertexId) -> Vec<Local> {
    let mut fs = body.faces();
    let (Some(a), Some(b)) = (fs.next(), fs.next()) else {
        unreachable!()
    };
    let (Some(ba), Some(bb)) = (crate::cross::bounds(a), crate::cross::bounds(b)) else {
        unreachable!()
    };
    [0., 1e-5, 1e-4]
        .into_iter()
        .map(|claim| {
            local(
                &mut KeptCorners::default(),
                body,
                [a, b],
                [a.surface(), b.surface()],
                [&ba, &bb],
                v,
                0.,
                1e-5,
                claim,
                0.,
                &Trims::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        })
        .collect()
}

/// The passes of face `f` through `v`.
fn passes_at<'b>(
    body: &'b Brep,
    f: Face<'b>,
    v: VertexId,
) -> Option<Vec<(scx_brep::Use<'b>, scx_brep::Use<'b>)>> {
    Walk::new(body, &mut Budget::unlimited(), &Stop::new()).passes(f, v)
}

/// The witness sheet: the cubic face passing the origin at `(0, 0)` and `(1, 0)` (loop
/// started at the first pass, or `rotated` to start at the second), and a plane face on
/// `z = 2y/3` passing it once; no shared edge.
fn witness(rotated: bool) -> (Brep, VertexId) {
    let mut a = vec![
        (0.1, -0.1),
        (0., 0.),
        (0.1, -0.2),
        (-0.2, -0.5),
        (0.5, -0.5),
        (0.9, 0.1),
        (1., 0.),
        (0.9, 0.2),
        (1.2, 0.5),
        (0.5, 0.5),
    ];
    if rotated {
        a.rotate_left(5);
    }
    let b = vec![
        (0., 0.),
        (0.1, 0.15),
        (0.5, -0.25),
        (0.5, 0.6),
        (-0.2, 0.6),
        (0.1, 0.21),
    ];
    build(vec![
        Sheet {
            surface: cubic_sheet(),
            ring: a,
            along: Some(|p| {
                [
                    Vec3::new(1. - 2. * p.x, 0., 2. * p.x - 3. * p.x * p.x),
                    Vec3::Y,
                ]
            }),
            holes: Vec::new(),
        },
        Sheet {
            surface: plane(Vec3::new(0., -2., 3.), Vec3::X),
            ring: b,
            along: None,
            holes: Vec::new(),
        },
    ])
}

/// Row PF5395 (review of TCN1): a face passing the vertex at two uv feet with opposite
/// projected normals, and a transverse crossing `3.09e-4` from the vertex, inside both faces
/// and at least `1.5e-5` from every boundary edge (past the `1e-5` allowance). TCN1 proved a
/// ball holding it with the `(0, 0)` pass first, and none with the `(1, 0)` pass first. The
/// two feet are separate preimages of the vertex, no one chart: the ball stays open in either
/// loop order.
#[test]
fn a_face_passing_the_vertex_at_two_feet_leaves_the_ball_open_either_way_round() {
    // The crossing, on both by construction: `S(u, y)` with `y = 1.5 z` lies on `z = 2y/3`.
    let u = 0.99985_f64;
    let x = u * (1. - u);
    let z = x * u;
    let y = 1.5 * z;
    let target = Point3::new(x, y, z);
    let dist = target.distance(Point3::ORIGIN);
    for rotated in [false, true] {
        let (body, v) = witness(rotated);
        let mut fs = body.faces();
        let (Some(a), Some(b)) = (fs.next(), fs.next()) else {
            unreachable!()
        };
        // The two feet, each the vertex.
        let mut fa = feet(a, v);
        fa.sort_by(|p, q| p.x.total_cmp(&q.x));
        assert_eq!(fa, [Point2::new(0., 0.), Point2::new(1., 0.)], "{rotated}");
        let ua = Point2::new(u, y);
        let ub = Point2::new(x, z * 13f64.sqrt() / 2.);
        for (face, p) in [(a, ua), (b, ub)] {
            assert_eq!(face.contains_uv(p), Some(UvSide::Inside), "{rotated}");
            assert!(
                face.surface().point(p).distance(target) < 1e-12,
                "{rotated}"
            );
        }
        for f in [a, b] {
            let Some(edges) = crate::cross::bounds(f) else {
                unreachable!()
            };
            let d = edges
                .iter()
                .map(|e| split_lower(target, e.curve, e.over.min(), e.over.max(), 1e-4, 24))
                .fold(f64::INFINITY, f64::min);
            assert!(d > 1e-5, "{rotated}: {d:e}");
        }
        for ball in balls(&body, v) {
            assert!(
                !matches!(ball, Local::Ball { r, .. } if dist < r),
                "{rotated}: a ball holding the crossing {dist:e} from the vertex: {ball:?}"
            );
        }
    }
}

/// A bow tie on `z = 0`: its loop passes the origin twice at one uv foot, out along `+x`
/// round the first quadrant and out along `-x` round the third (`rotated`: the third's pass
/// first).
fn bow_tie(rotated: bool) -> Sheet {
    let mut ring = vec![
        (0., 0.),
        (1., 0.),
        (1., 1.),
        (0., 1.),
        (0., 0.),
        (-1., 0.),
        (-1., -1.),
        (0., -1.),
    ];
    if rotated {
        ring.rotate_left(4);
    }
    Sheet {
        surface: plane(Vec3::Z, Vec3::X),
        ring,
        along: None,
        holes: Vec::new(),
    }
}

/// A fan of `wedges` about the uv origin of `surface`, each `(from, to)` in degrees
/// counter-clockwise, its corners `1` from the origin; one loop through the origin once a
/// wedge. A wedge ending at `0` degrees ends on the point `(1, 0)`.
pub(super) fn fan(surface: Surface, wedges: &[(f64, f64)]) -> Sheet {
    let at = |deg: f64| {
        let t = deg.to_radians();
        if deg.rem_euclid(360.) == 0. {
            (1., 0.)
        } else {
            (fmath::cos(t), fmath::sin(t))
        }
    };
    let ring = wedges
        .iter()
        .flat_map(|&(from, to)| [(0., 0.), at(from), at(to)])
        .collect();
    Sheet {
        surface,
        ring,
        along: None,
        holes: Vec::new(),
    }
}

/// Row PF5395, same-chart control: the bow tie passes the origin twice at one foot, so the
/// chart rule lets both passes be read. Each pass's sector runs from its out edge round to
/// its in edge, through the quadrant between the lobes: the pass out along `+x` holds the
/// second quadrant, the other the fourth. A plane wedge `z = y/2` between 300 and 360
/// degrees shares the `+x` edge, so the ball is proved on that pass in either loop order,
/// and lies in the fourth quadrant: only the extra pass's sector meets it. The ball stays
/// open either way round. (The faces meet only along the shared edge: open is the cautious
/// answer, not a crossing.)
#[test]
fn a_bow_tie_whose_extra_pass_meets_the_other_face_leaves_the_ball_open_either_way_round() {
    for rotated in [false, true] {
        let (body, v) = build(vec![
            bow_tie(rotated),
            fan(plane(Vec3::new(0., -0.5, 1.), Vec3::X), &[(300., 0.)]),
        ]);
        let mut fs = body.faces();
        let (Some(a), Some(b)) = (fs.next(), fs.next()) else {
            unreachable!()
        };
        assert_eq!(passes_at(&body, a, v).map(|p| p.len()), Some(2));
        assert_eq!(feet(a, v), [Point2::new(0., 0.); 2], "{rotated}");
        assert_eq!(passes_at(&body, b, v).map(|p| p.len()), Some(1));
        for ball in balls(&body, v) {
            assert!(matches!(ball, Local::Open), "{rotated}: {ball:?}");
        }
    }
}

/// Row PF5395, two double-pass faces: the bow tie on `z = 0` (first and third quadrants) and
/// a bow tie on the plane `z = (y - x)/2`, each passing the origin twice at one foot. The
/// second's lobes lie about the rays at 45 and 225 degrees, which lie on both planes: the
/// faces cross along both rays, inside both lobes. No ball holds a crossing, in any loop
/// order of either face.
#[test]
fn two_faces_each_passing_twice_and_crossing_leave_no_ball() {
    for (ra, rb) in [(false, false), (true, false), (false, true), (true, true)] {
        // Its u axis along `(1, 1, 0)`: uv angles 0 and 180 degrees are the rays.
        let mut b = fan(
            plane(Vec3::new(0.5, -0.5, 1.), Vec3::new(1., 1., 0.)),
            &[(-25., 25.), (155., 205.)],
        );
        if rb {
            b.ring.rotate_left(3);
        }
        let (body, v) = build(vec![bow_tie(ra), b]);
        let mut fs = body.faces();
        let (Some(a), Some(bf)) = (fs.next(), fs.next()) else {
            unreachable!()
        };
        assert_eq!(passes_at(&body, a, v).map(|p| p.len()), Some(2));
        assert_eq!(passes_at(&body, bf, v).map(|p| p.len()), Some(2));
        // A crossing point on each ray, inside both faces.
        for c in [Point3::new(1e-4, 1e-4, 0.), Point3::new(-1e-4, -1e-4, 0.)] {
            let dist = c.distance(Point3::ORIGIN);
            for ball in balls(&body, v) {
                assert!(
                    !matches!(ball, Local::Ball { r, .. } if dist < r),
                    "{ra} {rb}: a ball holding the crossing {dist:e} out: {ball:?}"
                );
            }
        }
    }
}
