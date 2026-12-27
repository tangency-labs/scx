// Written for solidcorex. Apache-2.0.
//! Sheets that meet along one edge (row PF6623): a T, a cross, three sheets at angles. They
//! are one body whose shared edge has every sheet's face in radial order about it, the same
//! for every order the sheets are given in, and the full check passes. For `k` sheets the
//! counts are closed: `k` faces, one shared edge and three open ones for each sheet, the shared
//! edge's two vertices and two more for each sheet.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_bodyq::{Tangency, tangent_between};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, decided, deferred};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexRecord,
};
use scx_check::{Finding, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_stitch::{Left, Stitched, Want, stitch};
use scx_surface::sweep_along::SMOOTH_ANGLE;
use scx_surface::{Cylinder, Flaw, Plane, Surface};
use scx_testkit::bodies::made;

/// The shared line's start, its direction and the two directions square to it.
#[derive(Clone, Copy)]
struct Place {
    at: Point3,
    along: Vec3,
    side: Vec3,
    up: Vec3,
}

impl Place {
    /// Item 15's own place: along `x` at `y = 0`, `z = 2`.
    const FLAT: Self = Self {
        at: Point3::new(0.0, 0.0, 2.0),
        along: Vec3::new(1.0, 0.0, 0.0),
        side: Vec3::new(0.0, 1.0, 0.0),
        up: Vec3::new(0.0, 0.0, 1.0),
    };

    /// Turned and tilted, square to no axis.
    fn tilted() -> Self {
        let along = Vec3::new(2.0, 3.0, 6.0) * (1.0 / 7.0);
        let side = Vec3::new(3.0, -6.0, 2.0) * (1.0 / 7.0);
        Self {
            at: Point3::new(-31.0, 17.0, 5.5),
            along,
            side,
            up: along.cross(side),
        }
    }

    /// The point `x` along the line and `r` out from it at `deg` degrees from `side`.
    fn point(&self, x: f64, r: f64, deg: f64) -> Point3 {
        let (s, c) = match deg {
            0.0 => (0.0, 1.0),
            90.0 => (1.0, 0.0),
            180.0 => (0.0, -1.0),
            270.0 => (-1.0, 0.0),
            d => fmath::sin_cos(d.to_radians()),
        };
        self.at + self.along * x + (self.side * c + self.up * s) * r
    }
}

/// One sheet of a case: `x` in `span` along the line, `size` out from it at `deg` degrees.
#[derive(Clone, Copy)]
struct Fin {
    deg: f64,
    size: f64,
    span: [f64; 2],
}

const fn fin(deg: f64, size: f64) -> Fin {
    Fin {
        deg,
        size,
        span: [0.0, 100.0],
    }
}

const TEE: [Fin; 3] = [fin(0.0, 40.0), fin(180.0, 40.0), fin(90.0, 22.0)];
const ANGLED: [Fin; 3] = [fin(10.0, 40.0), fin(130.0, 40.0), fin(250.0, 22.0)];
const CROSS: [Fin; 4] = [
    fin(0.0, 40.0),
    fin(90.0, 22.0),
    fin(180.0, 40.0),
    fin(270.0, 22.0),
];

impl Fin {
    fn corners(&self, on: &Place) -> [Point3; 4] {
        let [a, b] = self.span;
        [
            on.point(a, 0.0, self.deg),
            on.point(b, 0.0, self.deg),
            on.point(b, self.size, self.deg),
            on.point(a, self.size, self.deg),
        ]
    }

    /// The sheet on its plane.
    fn plane(&self, on: &Place) -> Brep {
        let p = self.corners(on);
        on_plane(p, &Curve::Line(Line::new(p[0], p[1] - p[0]).unwrap()))
    }

    /// The same sheet with its edges running the other way, its edge on the shared line
    /// against that line, its face looking to the other side.
    fn turned(&self, on: &Place) -> Brep {
        let [a, b, c, d] = self.corners(on);
        on_plane([b, a, d, c], &Curve::Line(Line::new(b, a - b).unwrap()))
    }

    /// The same sheet as a NURBS surface of degree 1 each way.
    fn nurbs(&self, on: &Place) -> Brep {
        let [a, b, c, d] = self.corners(on).map(|p| [p.x, p.y, p.z]);
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, vec![a, d, b, c]).unwrap();
        let n = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let surface = Surface::Nurbs(Arc::new(n.clone()));
        let loops = box_loops(&n.domain()).unwrap();
        let mut budget = Budget::unlimited();
        iso_sheet(&surface, &n, loops, true, &mut budget, Document::default())
            .unwrap()
            .0
    }
}

/// The flat sheet of corners `p`, its first edge on `rim` over `[0, 1]`.
fn on_plane(p: [Point3; 4], rim: &Curve) -> Brep {
    let mut d = Draft::new();
    let vs = p.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let uses = (0..4)
        .map(|i| {
            let j = (i + 1) % 4;
            let curve = if i == 0 {
                rim.clone()
            } else {
                Curve::Line(Line::new(p[i], p[j] - p[i]).unwrap())
            };
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            let shape = EdgeShape::Curve { curve, interval };
            let e = d.add_edge(EdgeGeom::new(shape, [vs[i], vs[j]])).unwrap();
            (e, Sense::Forward)
        })
        .collect();
    let (x, y) = (p[1] - p[0], p[3] - p[0]);
    let frame = Frame::new(p[0], x.cross(y), x).unwrap();
    one_face(d, Surface::Plane(Plane::new(frame)), vec![uses])
}

/// The sheet of one face on `surface` bounded by `loops` of the draft's edges.
fn one_face(mut d: Draft, surface: Surface, loops: Vec<Vec<(EdgeId, Sense)>>) -> Brep {
    let doc = Document::default();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let on = |(e, s)| EdgeUse::new(e, s, UseGeom::Point(Point2::ORIGIN));
    let loops = loops
        .into_iter()
        .map(|uses| LoopRecord::new(uses.into_iter().map(on).collect()))
        .collect();
    let f = d
        .add_face(FaceRecord::new(surface, [shell, shell], loops))
        .unwrap();
    d.write_pcurves(f, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn sew(sheets: &[&Brep]) -> Stitched {
    let doc = Document::default();
    stitch(sheets, Want::Sheets, &mut PlainCx::new().cx(&doc)).unwrap()
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    orders(n - 1)
        .into_iter()
        .flat_map(|o| {
            (0..n).map(move |at| {
                let mut o = o.clone();
                o.insert(at, n - 1);
                o
            })
        })
        .collect()
}

/// The area of a body of flat faces, by its faces' corners.
fn flat_area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            let mut sum = Vec3::new(0.0, 0.0, 0.0);
            for u in f.record().loops.iter().flat_map(|l| &l.uses) {
                let [a, z] = b
                    .edge(u.edge)
                    .unwrap()
                    .ends()
                    .map(|v| b.vertex(v).unwrap().point() - Point3::ORIGIN);
                let turn = a.cross(z);
                sum = if u.sense == Sense::Forward {
                    sum + turn
                } else {
                    sum - turn
                };
            }
            0.5 * sum.length()
        })
        .sum()
}

/// `got` is `fins` joined at their one line: one shell, the closed counts, the fins in turn
/// about the shared edge, the sheets' area, nothing left and nothing found by the full check.
fn assert_joined(got: &Stitched, fins: &[Fin], case: &str) {
    let (b, k) = (&got.done.body, fins.len());
    assert!(got.report.left.is_empty(), "{case}: {:?}", got.report.left);
    let counts = [
        b.shells().count(),
        b.faces().count(),
        b.edges().count(),
        b.vertices().count(),
    ];
    assert_eq!(counts, [1, k, 3 * k + 1, 2 * k + 2], "{case}");
    let shared: Vec<_> = b.edges().filter(|e| e.fins().len() > 1).collect();
    assert_eq!(shared.len(), 1, "{case}");
    assert_eq!(shared[0].fins().len(), k, "{case}");
    assert_in_turn(b, shared[0].id(), case);
    assert_eq!(got.report.joined.len(), 1, "{case}");
    assert_eq!(got.report.joined[0].edge, shared[0].id(), "{case}");
    let want: f64 = fins.iter().map(|f| f.size * (f.span[1] - f.span[0])).sum();
    let area = flat_area(b);
    assert!((area - want).abs() < 1e-8 * want, "{case}: {area} {want}");
    assert_clean(b, case);
}

/// The faces at `edge` leave it in turn, counter-clockwise about its direction: read from the
/// middles of the flat faces' corners, all to one side of the edge.
fn assert_in_turn(b: &Brep, edge: EdgeId, case: &str) {
    let e = b.edge(edge).unwrap();
    let [from, to] = e.ends().map(|v| b.vertex(v).unwrap().point());
    let mid = from + (to - from) * 0.5;
    let along = (to - from).normalized().unwrap().as_vec();
    let ways: Vec<Vec3> = e
        .fins()
        .map(|fin| {
            let uses = &b.face(fin.face).unwrap().record().loops[0].uses;
            let sum = uses
                .iter()
                .flat_map(|u| b.edge(u.edge).unwrap().ends())
                .fold(Vec3::new(0.0, 0.0, 0.0), |s, v| {
                    s + (b.vertex(v).unwrap().point() - mid)
                });
            sum - along * sum.dot(along)
        })
        .collect();
    let angles: Vec<f64> = ways
        .iter()
        .skip(1)
        .map(|w| {
            let a = fmath::atan2(along.dot(ways[0].cross(*w)), ways[0].dot(*w));
            if a < 0.0 {
                a + std::f64::consts::TAU
            } else {
                a
            }
        })
        .collect();
    assert!(angles.is_sorted_by(|x, y| x < y), "{case}: {angles:?}");
}

fn assert_clean(b: &Brep, case: &str) {
    let doc = Document::default();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{case}: {:?} {:?}",
        found.list,
        found.undecided
    );
}

/// `fins` joined in every order, on planes, as NURBS, and with the first of them NURBS.
fn joins_in_every_order(fins: &[Fin], on: &Place, name: &str) {
    for form in ["planes", "nurbs", "mixed"] {
        let sheets: Vec<Brep> = fins
            .iter()
            .enumerate()
            .map(|(i, f)| {
                if form == "nurbs" || form == "mixed" && i == 0 {
                    f.nurbs(on)
                } else {
                    f.plane(on)
                }
            })
            .collect();
        for order in orders(fins.len()) {
            let given: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
            assert_joined(&sew(&given), fins, &format!("{name} {form} {order:?}"));
        }
    }
}

/// SolidCraft's c25 item 15: 100 x 40 sheets either side of `y = 0` at `z = 2`, and a
/// 100 x 22 sheet standing on `y = 0`.
#[test]
fn a_tee_of_three_sheets_is_one_body_in_every_order() {
    joins_in_every_order(&TEE, &Place::FLAT, "tee");
}

#[test]
fn a_tee_turned_and_tilted_is_one_body_in_every_order() {
    joins_in_every_order(&TEE, &Place::tilted(), "tilted tee");
}

/// `Brep::edge_faces` and `Brep::edge_face_pair` away from two fins: three or four sheets meet
/// at one edge, whose faces are each sheet's once and no pair, every other edge has its own
/// sheet's face alone, and a wire edge has none.
#[test]
fn an_edge_of_one_three_or_four_faces_gives_them_all_and_no_pair() {
    for fins in [&TEE[..], &ANGLED[..], &CROSS[..]] {
        let sheets: Vec<Brep> = fins.iter().map(|f| f.plane(&Place::FLAT)).collect();
        for order in orders(fins.len()) {
            let b = sewn(&sheets, &order);
            let mut shared = 0;
            for e in b.edges() {
                let faces = b.edge_faces(e.id());
                assert!(e.fins().map(|f| f.face).eq(faces.iter().copied()));
                assert_eq!(b.edge_face_pair(e.id()), None);
                let mut once = faces.clone();
                once.sort_unstable();
                once.dedup();
                assert_eq!(once.len(), faces.len(), "{order:?}");
                if faces.len() == fins.len() {
                    shared += 1;
                } else {
                    assert_eq!(faces.len(), 1, "{order:?}");
                }
            }
            assert_eq!(shared, 1, "{order:?}");
        }
    }
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let over = Extent1d::new(0.0, 5.0).unwrap();
    let wire = made::wire(&line, over, &Document::default()).unwrap();
    let e = wire.edges().next().unwrap().id();
    assert!(wire.edge_faces(e).is_empty());
    assert_eq!(wire.edge_face_pair(e), None);
}

/// No two of the sheets lie in one plane: there is no flat pair to prefer.
#[test]
fn three_sheets_at_angles_are_one_body_in_every_order() {
    joins_in_every_order(&ANGLED, &Place::FLAT, "angled");
    joins_in_every_order(&ANGLED, &Place::tilted(), "tilted angled");
}

#[test]
fn a_cross_of_four_sheets_is_one_body_in_every_order() {
    joins_in_every_order(&CROSS, &Place::FLAT, "cross");
}

/// The flat pair joined first and the upright sheet then gives the same body as one stitch.
#[test]
fn a_tee_joined_in_two_steps_is_the_tee_joined_in_one() {
    let [a, b, c] = TEE.map(|f| f.plane(&Place::FLAT));
    for [x, y, z] in [[&a, &b, &c], [&a, &c, &b], [&c, &b, &a]] {
        let pair = sew(&[x, y]).done.body;
        assert_eq!(pair.edges().count(), 7);
        assert_joined(&sew(&[&pair, z]), &TEE, "two steps");
        assert_joined(&sew(&[z, &pair]), &TEE, "two steps, the pair last");
    }
}

/// An upright sheet shorter than the flat pair: the pair's edges are cut at its two corners,
/// the middle piece has three faces and the outer two have the pair's.
#[test]
fn a_short_upright_sheet_joins_the_middle_of_the_flat_pair() {
    let short = Fin {
        span: [20.0, 80.0],
        ..TEE[2]
    };
    let sheets = [TEE[0], TEE[1], short].map(|f| f.plane(&Place::FLAT));
    for order in orders(3) {
        let given: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
        let got = sew(&given);
        let b = &got.done.body;
        assert!(got.report.left.is_empty(), "{:?}", got.report.left);
        let mut fins: Vec<usize> = b.edges().map(|e| e.fins().len()).collect();
        fins.sort_unstable();
        assert_eq!(fins, [1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 3], "{order:?}");
        assert_eq!(b.vertices().count(), 10);
        assert_eq!(b.shells().count(), 1);
        assert_clean(b, "short upright");
    }
}

/// Two of three sheets lie on each other: they leave the line alike, no order is proved, and
/// the line is left open as before.
#[test]
fn sheets_lying_on_each_other_are_still_left_open() {
    let on = Place::FLAT;
    let sheets = [fin(0.0, 40.0), fin(180.0, 40.0), fin(0.0, 22.0)].map(|f| f.plane(&on));
    let got = sew(&[&sheets[0], &sheets[1], &sheets[2]]);
    let open = got
        .report
        .left
        .iter()
        .filter(|l| matches!(l, Left::Ambiguous { partners, .. } if partners.len() == 2));
    assert_eq!(open.count(), 3, "{:?}", got.report.left);
}

/// Two blocks that meet along one edge, and a sheet from it between them: a solid's edge is
/// no sheet's, and the three are left as they were.
#[test]
fn a_sheet_on_the_edge_two_blocks_share_is_still_left_open() {
    let size = [100.0, 10.0, 10.0].map(Length::from_mm);
    let block = |y: f64, z: f64| {
        let frame = Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
        made::block(&frame, size, &Document::default())
            .unwrap()
            .body
    };
    let (a, b) = (block(0.0, 2.0), block(-10.0, -8.0));
    let s = fin(135.0, 5.0).plane(&Place::FLAT);
    let got = sew(&[&a, &b, &s]);
    let ambiguous = |l: &Left| matches!(l, Left::Ambiguous { .. });
    assert!(
        got.report.left.iter().any(ambiguous),
        "{:?}",
        got.report.left
    );
}

/// Any of the sheets' edges on the shared line may run against it, the kept one's too: the
/// order read before the join and the one read after it are the same turn about the edge.
#[test]
fn sheets_whose_edges_run_against_each_other_are_one_body_in_every_order() {
    let on = Place::tilted();
    for (fins, name) in [(TEE, "tee"), (ANGLED, "angled")] {
        for against in 0..8u32 {
            let sheets: Vec<Brep> = fins
                .iter()
                .enumerate()
                .map(|(i, f)| {
                    if against >> i & 1 == 1 {
                        f.turned(&on)
                    } else {
                        f.plane(&on)
                    }
                })
                .collect();
            for order in orders(3) {
                let given: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
                let case = format!("{name} against {against:03b} {order:?}");
                assert_joined(&sew(&given), &fins, &case);
            }
        }
    }
}

/// The kept edge's curve stands still at its middle, where the order is read (an empty span:
/// both its ends one point, a valid curve): no order is proved, so the line is left open, and
/// the stitch is no defect.
#[test]
fn sheets_on_a_curve_that_stands_still_at_its_middle_are_left_open() {
    let on = Place::FLAT;
    let p = TEE[0].corners(&on);
    let mid = on.point(50.0, 0.0, 0.0);
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.4, 0.6, 1.0, 1.0]).unwrap();
    let points = [p[0], mid, mid, p[1]].map(|p| [p.x, p.y, p.z]).to_vec();
    let rim = NurbsCurve::new(knots, points, None).unwrap();
    let still = on_plane(p, &Curve::Nurbs(Arc::new(rim)));
    let (a, b) = (TEE[1].plane(&on), TEE[2].plane(&on));
    let left = sew(&[&still, &a, &b]).report.left;
    let ambiguous =
        |l: &&Left| matches!(l, Left::Ambiguous { partners, .. } if partners.len() == 2);
    assert_eq!(left.iter().filter(ambiguous).count(), 3, "{left:?}");
}

/// A circle of radius `r` about `z` at height `z`, from its point on `x`, run the other way
/// round when `turned`.
fn ring(d: &mut Draft, r: f64, z: f64, turned: bool) -> (EdgeId, Sense) {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let sense = if turned {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let curve = Curve::Circle(Circle::new(frame, Length::from_mm(r), sense).unwrap());
    let interval = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(r, 0.0, z)))
        .unwrap();
    let e = d
        .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, [v, v]))
        .unwrap();
    (e, sense)
}

const RIM: f64 = 10.0;

/// The flat sheet between radius [`RIM`] and `other` at height `z`.
fn annulus(other: f64, z: f64, turned: bool) -> Brep {
    let mut d = Draft::new();
    let rim = ring(&mut d, RIM, z, turned);
    let far = ring(&mut d, other, z, false);
    let (outer, (e, s)) = if other > RIM { (far, rim) } else { (rim, far) };
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let loops = vec![vec![outer], vec![(e, s.reversed())]];
    one_face(d, Surface::Plane(Plane::new(frame)), loops)
}

/// The wall of radius [`RIM`] standing on height `z`.
fn tube(z: f64, turned: bool) -> Brep {
    let (mut d, top) = (Draft::new(), 5.0);
    let (low, run) = ring(&mut d, RIM, z, turned);
    let (high, _) = ring(&mut d, RIM, top, false);
    let ends = [low, high].map(|e| d.edge(e).unwrap().ends()[0]);
    let up = Line::new(Point3::new(RIM, 0.0, z), Vec3::Z * (top - z)).unwrap();
    let shape = EdgeShape::Curve {
        curve: Curve::Line(up),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let seam = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let wall = Cylinder::new(frame, Length::from_mm(RIM), Sense::Forward).unwrap();
    let uses = vec![
        (low, run),
        (seam, Sense::Forward),
        (high, Sense::Reversed),
        (seam, Sense::Reversed),
    ];
    one_face(d, Surface::Cylinder(wall), vec![uses])
}

/// Three sheets whose rims are circles of one radius, 2e-6 and 5e-6 above the lowest: a flat
/// one inside, a flat one outside and a wall standing between. Two circles moved apart along
/// their axis are that far apart everywhere, and the lowest is the kept one, so the gap
/// reported is 5e-6. It is a pair's gap: proved under `Prove`, and under `Defer` and `Sample`
/// the sampled estimate, owed once on the joined edge (or its vertex) as `Owed::JoinedGap`.
/// The three pairs' joins are decisions there under `Sample` alone (`Owed::JoinMatch`).
#[test]
fn three_circles_a_little_apart_report_their_widest_gap_and_what_it_owes() {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        for turned in [false, true] {
            let sheets = [
                annulus(4.0, 0.0, false),
                annulus(16.0, 3e-6, turned),
                tube(-2e-6, false),
            ];
            for order in orders(3) {
                let case = format!("{proofs:?} turned {turned} {order:?}");
                let given: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = stitch(&given, Want::Sheets, &mut cx).unwrap();
                let b = &got.done.body;
                assert!(got.report.left.is_empty(), "{case}: {:?}", got.report.left);
                let counts = [
                    b.shells().count(),
                    b.faces().count(),
                    b.edges().count(),
                    b.vertices().count(),
                ];
                assert_eq!(counts, [1, 3, 5, 4], "{case}");
                assert_eq!(got.report.joined.len(), 1, "{case}");
                let joined = &got.report.joined[0];
                let edge = b.edge(joined.edge).unwrap();
                assert_eq!(edge.fins().len(), 3, "{case}");
                let gap = joined.gap.mm();
                if proofs == Proofs::Prove {
                    assert!(
                        (5e-6 - 1e-12..=5e-6 + 1e-9).contains(&gap),
                        "{case}: {gap:e}"
                    );
                } else {
                    assert!((gap - 5e-6).abs() <= 5e-15, "{case}: {gap:e}");
                }
                let owed: Vec<Entity> = deferred(b)
                    .into_iter()
                    .filter_map(|(at, o)| (o == Owed::JoinedGap).then_some(at))
                    .collect();
                if proofs == Proofs::Prove {
                    assert!(owed.is_empty(), "{case}: {owed:?}");
                } else {
                    let here = [Entity::Edge(joined.edge), Entity::Vertex(edge.ends()[0])];
                    assert_eq!(owed.len(), 1, "{case}: {owed:?}");
                    assert!(here.contains(&owed[0]), "{case}: {owed:?}");
                }
                let mut want = Vec::new();
                if proofs == Proofs::Sample {
                    want.push((Entity::Edge(joined.edge), Owed::JoinMatch));
                }
                assert_eq!(decided(b), want, "{case}");
                assert_clean(b, &case);
            }
        }
    }
}

// ---- which way the sheets face (row PF7242) ----
//
// Sheets that run on smoothly into each other across a shared edge face as the first given of
// them does, with all that hangs on them; a sheet with no such partner, joined to no other over
// an edge of two, keeps the way it was given. Each expected side below is that sentence read off
// the order and the sides given.

/// The unit normal of the flat face of `b` whose outline's middle is `at` (a parallelogram's
/// corners' mean, wherever its sides are cut): its corners' turn, as its uses run (the outer
/// loop is counter-clockwise about the front).
fn normal_at(b: &Brep, at: Point3) -> Vec3 {
    let mut found = Vec::new();
    for f in b.faces() {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let (mut sum, mut turn, mut n) = (zero, zero, 0.0);
        for u in &f.record().loops[0].uses {
            let ends = b.edge(u.edge).unwrap().ends();
            let [a, z] = ends.map(|v| b.vertex(v).unwrap().point() - at);
            let long = (z - a).length();
            sum += (a + z) * (0.5 * long);
            n += long;
            turn = if u.sense == Sense::Forward {
                turn + a.cross(z)
            } else {
                turn - a.cross(z)
            };
        }
        if (sum * (1.0 / n)).length() < 1e-3 {
            found.push(turn.normalized().unwrap().as_vec());
        }
    }
    assert_eq!(found.len(), 1, "faces about {at:?}");
    found[0]
}

/// `b` turned over.
fn over(b: &Brep) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.reverse_sheet(&doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The one-faced sheet `b`, whose corners' mean is `at`, facing to `way`.
fn toward(b: Brep, at: Point3, way: Vec3) -> Brep {
    if normal_at(&b, at).dot(way) > 0.0 {
        b
    } else {
        over(&b)
    }
}

/// `sheets` in `order`, stitched.
fn sewn(sheets: &[Brep], order: &[usize]) -> Brep {
    let given: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
    sew(&given).done.body
}

/// Bit `i` of `sides`.
const fn bit(sides: u32, i: usize) -> bool {
    sides >> i & 1 == 1
}

impl Fin {
    /// The mean of its corners.
    fn middle(&self, on: &Place) -> Point3 {
        let x = 0.5 * (self.span[0] + self.span[1]);
        on.point(x, 0.5 * self.size, self.deg)
    }

    /// The way it faces as `+`: up for a half of the floor, to the side for a rib.
    fn plus(&self, on: &Place) -> Vec3 {
        if self.deg % 180.0 == 0.0 {
            on.up
        } else {
            on.side
        }
    }

    /// The sheet facing `+` or `-`, on a plane or as a NURBS surface.
    fn facing(&self, on: &Place, plus: bool, nurbs: bool) -> Brep {
        let b = if nurbs {
            self.nurbs(on)
        } else {
            self.plane(on)
        };
        let way = self.plus(on);
        toward(b, self.middle(on), if plus { way } else { -way })
    }

    /// Whether its face in `b` faces `+`.
    fn is_plus(&self, on: &Place, b: &Brep) -> bool {
        let c = normal_at(b, self.middle(on)).dot(self.plus(on));
        assert!((c.abs() - 1.0).abs() < 1e-9, "{c}");
        c > 0.0
    }
}

/// SolidCraft's midsurface tee (PF7242) as its kernel gives it: the `-y` half facing `+z`, the
/// `+y` half `-z` and the rib `+y`. The second half turns to run on from the first; the rib
/// keeps the side it was given.
#[test]
fn a_floors_halves_face_as_the_first_and_its_rib_as_given() {
    let on = Place::FLAT;
    let [right, left, rib] = TEE;
    let given = [
        left.facing(&on, true, false),
        right.facing(&on, false, false),
        rib.facing(&on, true, false),
    ];
    let got = sew(&given.each_ref());
    assert_joined(&got, &TEE, "midsurface tee");
    let sides = [left, right, rib].map(|f| f.is_plus(&on, &got.done.body));
    assert_eq!(sides, [true, true, true]);
}

/// The peer's 48 cases, every order and every side of the three sheets: the two halves face as
/// the one of them given first, the rib as given. On planes, as NURBS, mixed, and tilted.
#[test]
fn every_tee_faces_as_its_first_floor_half_and_its_own_rib() {
    for (on, forms, name) in [
        (Place::FLAT, [0b000, 0b011, 0b001, 0b111], "flat"),
        (Place::tilted(), [0b000, 0b011, 0b010, 0b111], "tilted"),
    ] {
        for form in forms {
            for sides in 0..8 {
                let sheets: Vec<Brep> = (0..3)
                    .map(|i| TEE[i].facing(&on, bit(sides, i), bit(form, i)))
                    .collect();
                for order in orders(3) {
                    let case = format!("{name} nurbs {form:03b} plus {sides:03b} {order:?}");
                    let given: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
                    let got = sew(&given);
                    assert_joined(&got, &TEE, &case);
                    let first = order.iter().copied().find(|&i| i < 2).unwrap();
                    let floor = bit(sides, first);
                    let want = [floor, floor, bit(sides, 2)];
                    let b = &got.done.body;
                    assert_eq!(TEE.map(|f| f.is_plus(&on, b)), want, "{case}");
                }
            }
        }
    }
}

/// A cross has two smooth pairs, each facing as its own first; three sheets at angles have
/// none, and each keeps its side.
#[test]
fn a_cross_faces_as_the_first_of_each_pair_and_sheets_at_angles_as_given() {
    let on = Place::FLAT;
    for sides in 0..16 {
        let sheets: Vec<Brep> = (0..4)
            .map(|i| CROSS[i].facing(&on, bit(sides, i), false))
            .collect();
        for order in orders(4) {
            let b = sewn(&sheets, &order);
            let want = [0, 1, 2, 3].map(|i| {
                let first = order.iter().copied().find(|k| k % 2 == i % 2);
                bit(sides, first.unwrap())
            });
            let got = CROSS.map(|f| f.is_plus(&on, &b));
            assert_eq!(got, want, "plus {sides:04b} {order:?}");
        }
    }
    for sides in 0..8 {
        let sheets: Vec<Brep> = (0..3)
            .map(|i| {
                let b = ANGLED[i].plane(&on);
                if bit(sides, i) { over(&b) } else { b }
            })
            .collect();
        for order in orders(3) {
            let b = sewn(&sheets, &order);
            for (f, s) in ANGLED.iter().zip(&sheets) {
                let at = f.middle(&on);
                let turn = normal_at(&b, at).dot(normal_at(s, at));
                assert!((turn - 1.0).abs() < 1e-9, "{sides:03b} {order:?} {}", f.deg);
            }
        }
    }
}

/// The corners of the flat rectangle of `x` by `y` at `z = 2`.
fn rect(x: [f64; 2], y: [f64; 2]) -> [Point3; 4] {
    [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(i, j)| Point3::new(x[i], y[j], 2.0))
}

/// The flat sheet of corners `p`, facing to `way`.
fn quad(p: [Point3; 4], way: Vec3) -> Brep {
    let rim = Curve::Line(Line::new(p[0], p[1] - p[0]).unwrap());
    toward(on_plane(p, &rim), mean(p), way)
}

fn mean(p: [Point3; 4]) -> Point3 {
    let o = Point3::ORIGIN;
    let sum = p.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, &q| s + (q - o));
    o + sum * 0.25
}

/// `+z` or `-z`.
fn up(plus: bool) -> Vec3 {
    if plus { Vec3::Z } else { -Vec3::Z }
}

/// Whether the flat face of corners `p` looks up in `b`.
fn is_up(b: &Brep, p: [Point3; 4]) -> bool {
    normal_at(b, mean(p)).dot(Vec3::Z) > 0.0
}

/// An edit that only splits one half of the floor into two faces, along the rib or across it,
/// turns no sheet: every order and every side gives the sides of the tee it was. The split
/// half is one sheet of two faces, in either order of its faces.
#[test]
fn a_floor_half_split_in_two_faces_turns_no_sheet() {
    let on = Place::FLAT;
    let [right, left, rib] = TEE;
    let (x, y) = ([0.0, 100.0], [0.0, 40.0]);
    let splits = [
        [rect(x, [0.0, 15.0]), rect(x, [15.0, 40.0])],
        [rect([0.0, 30.0], y), rect([30.0, 100.0], y)],
    ];
    for (s, parts) in splits.iter().enumerate() {
        for swapped in [false, true] {
            for sides in 0..8 {
                let [a, b] = parts.map(|p| quad(p, up(bit(sides, 0))));
                let half = if swapped {
                    sew(&[&b, &a])
                } else {
                    sew(&[&a, &b])
                };
                let whole = right.facing(&on, bit(sides, 0), false);
                let [l, r] =
                    [(left, 1), (rib, 2)].map(|(f, i)| f.facing(&on, bit(sides, i), false));
                let before = [whole, l.clone(), r.clone()];
                let after = [half.done.body, l, r];
                for order in orders(3) {
                    let case = format!("split {s} swapped {swapped} plus {sides:03b} {order:?}");
                    let (was, is) = (sewn(&before, &order), sewn(&after, &order));
                    assert_eq!(is.faces().count(), 4, "{case}");
                    for p in parts {
                        assert_eq!(is_up(&is, *p), right.is_plus(&on, &was), "{case}");
                    }
                    for f in [left, rib] {
                        assert_eq!(f.is_plus(&on, &is), f.is_plus(&on, &was), "{case}");
                    }
                }
            }
        }
    }
}

/// Where the vote over ordinary edges and the first given sheet pull apart, the first given
/// decides: one half facing up, a wing past it facing down, the other half facing down. The
/// wing and the other half turn, whether the wing is one face or two.
#[test]
fn the_first_half_outweighs_the_faces_that_hang_on_it() {
    let on = Place::FLAT;
    let [right, left, rib] = TEE;
    let x = [0.0, 100.0];
    for wings in [
        vec![rect(x, [-60.0, -40.0])],
        vec![rect(x, [-50.0, -40.0]), rect(x, [-60.0, -50.0])],
    ] {
        for rib_first in [false, true] {
            let mut sheets = vec![left.facing(&on, true, false)];
            sheets.extend(wings.iter().map(|&w| quad(w, up(false))));
            sheets.push(right.facing(&on, false, false));
            let at = if rib_first { 0 } else { sheets.len() };
            sheets.insert(at, rib.facing(&on, false, false));
            let b = sewn(&sheets, &(0..sheets.len()).collect::<Vec<_>>());
            let case = format!("{} wings, rib first {rib_first}", wings.len());
            assert_eq!(
                TEE.map(|f| f.is_plus(&on, &b)),
                [true, true, false],
                "{case}"
            );
            assert!(wings.iter().all(|&w| is_up(&b, w)), "{case}");
            assert_clean(&b, &case);
        }
    }
}

/// A floor in three strips with a rib on each joint is one group of two smooth pairs: all
/// three strips face as the first given of them, whichever joint it is at, in every order.
#[test]
fn a_floor_over_two_ribs_faces_as_its_first_strip() {
    let x = [0.0, 100.0];
    let strips = [
        rect(x, [-40.0, 0.0]),
        rect(x, [0.0, 30.0]),
        rect(x, [30.0, 60.0]),
    ];
    let ribs = [0.0, 30.0].map(|y| {
        let at = |x: f64, z: f64| Point3::new(x, y, z);
        [at(0.0, 2.0), at(100.0, 2.0), at(100.0, 24.0), at(0.0, 24.0)]
    });
    for sides in 0..8 {
        let mut sheets: Vec<Brep> = (0..3).map(|i| quad(strips[i], up(bit(sides, i)))).collect();
        sheets.extend(ribs.map(|r| quad(r, Vec3::Y)));
        for order in orders(5) {
            let b = sewn(&sheets, &order);
            let first = order.iter().copied().find(|&i| i < 3).unwrap();
            for s in strips {
                assert_eq!(is_up(&b, s), bit(sides, first), "{sides:03b} {order:?}");
            }
            for r in ribs {
                assert!(normal_at(&b, mean(r)).y > 0.5, "{sides:03b} {order:?}");
            }
        }
    }
}

/// A block's top runs on into a flange past one of its edges. The block closes on itself, so
/// its sides are its inside and outside and it is never turned: given first, the flange turns
/// to it; given after, neither turns.
#[test]
fn a_flange_turns_to_a_closed_box_and_never_the_box() {
    let p = Point3::new;
    let corner = |i: usize| {
        let at = |bit: usize, size: f64| if i >> bit & 1 == 1 { size } else { 0.0 };
        p(at(0, 20.0), at(1, 10.0), at(2, 5.0))
    };
    let faces = [
        ([4, 5, 7, 6], Vec3::Z),
        ([0, 2, 3, 1], -Vec3::Z),
        ([0, 1, 5, 4], -Vec3::Y),
        ([2, 6, 7, 3], Vec3::Y),
        ([0, 4, 6, 2], -Vec3::X),
        ([1, 3, 7, 5], Vec3::X),
    ]
    .map(|(q, out)| (q.map(corner), out));
    let flange = [
        p(0.0, 10.0, 5.0),
        p(20.0, 10.0, 5.0),
        p(20.0, 18.0, 5.0),
        p(0.0, 18.0, 5.0),
    ];
    for outward in [true, false] {
        let side = |n: Vec3| if outward { n } else { -n };
        let sheets = faces.map(|(q, out)| quad(q, side(out)));
        for lip_up in [true, false] {
            let lip = quad(flange, up(lip_up));
            for box_first in [true, false] {
                let mut given: Vec<&Brep> = sheets.iter().collect();
                given.insert(if box_first { 6 } else { 0 }, &lip);
                let b = sew(&given).done.body;
                let case = format!("outward {outward} lip up {lip_up} box first {box_first}");
                assert_eq!(b.faces().count(), 7, "{case}");
                for (q, out) in faces {
                    let n = normal_at(&b, mean(q));
                    assert!((n - side(out)).length() < 1e-9, "{case}: {out:?}");
                }
                let want = if box_first { outward } else { lip_up };
                assert_eq!(is_up(&b, flange), want, "{case}");
            }
        }
    }
}

/// Rung `k` of a band of ten patches with a half twist: flat on `z = 0` from rung 0 to rung 3
/// and from rung 9 to rung 10, which is rung 0 turned end for end.
fn rung(k: usize) -> [Point3; 2] {
    let (y, z, turn) = match k {
        0..=3 => (4.0 * k as f64, 0.0, 0.0),
        9 => (-4.0, 0.0, 1.0),
        10 => (0.0, 0.0, 1.0),
        _ => {
            let t = (k - 3) as f64 / 6.0;
            let (s, c) = fmath::sin_cos(t * std::f64::consts::PI);
            (4.0 + 8.0 * c, 20.0 * s, t)
        }
    };
    let (s, c) = if turn == 1.0 {
        (0.0, -1.0)
    } else {
        fmath::sin_cos(turn * std::f64::consts::PI)
    };
    let (mid, d) = (Point3::new(0.0, y, z), Vec3::new(2.0 * c, 0.0, 2.0 * s));
    [mid - d, mid + d]
}

/// The bilinear sheet from the segment `a` to the segment `b`.
fn patch(a: [Point3; 2], b: [Point3; 2]) -> Brep {
    let net = [a[0], b[0], a[1], b[1]].map(|p| [p.x, p.y, p.z]).to_vec();
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(knots(), knots(), Net::new(2, 2, net).unwrap(), None).unwrap();
    let loops = box_loops(&s.domain()).unwrap();
    let on = Surface::Nurbs(Arc::new(s.clone()));
    let mut budget = Budget::unlimited();
    iso_sheet(&on, &s, loops, true, &mut budget, Document::default())
        .unwrap()
        .0
}

/// A one-sided band whose smooth joints carry ribs. With one rib, the joint's two patches are
/// one set over the band's ordinary edges, which hold them facing apart: the joint does not
/// turn against them. With two ribs the band is two sets, which one joint would have face one
/// way and the other apart: they stay as given. Neither is refused, as the band without a
/// rib still is.
#[test]
fn a_one_sided_band_through_a_ribbed_joint_stays_as_given() {
    let band: Vec<Brep> = (0..10).map(|k| patch(rung(k), rung(k + 1))).collect();
    let doc = Document::default();
    let refs: Vec<&Brep> = band.iter().collect();
    let got = stitch(&refs, Want::Sheets, &mut PlainCx::new().cx(&doc));
    assert_eq!(got.map(|_| ()).unwrap_err().name(), "gathered_both_sides");
    for ribs in [vec![0], vec![0, 2]] {
        // The second set (from rib 2 round to rung 0) given either way.
        for turned in [false, true] {
            let mut sheets = band.clone();
            if turned && ribs.len() == 2 {
                for s in &mut sheets[2..10] {
                    *s = over(s);
                }
            }
            for &k in &ribs {
                sheets.push(patch(rung(k), rung(k).map(|p| p - Vec3::Z * 3.0)));
            }
            let b = sewn(&sheets, &(0..sheets.len()).collect::<Vec<_>>());
            assert_eq!(b.faces().count(), sheets.len());
            for (i, y) in [(0, 2.0), (1, 6.0), (2, 10.0), (9, -2.0)] {
                let at = Point3::new(0.0, y, 0.0);
                let turn = normal_at(&b, at).dot(normal_at(&sheets[i], at));
                assert!(turn > 0.5, "ribs {ribs:?} turned {turned}: patch {i}");
            }
        }
    }
}

/// The sheet to `side` of the shared line on a cylinder of radius 50 that bends toward `up`,
/// leaving the line at `lean` degrees above flat, its front the way `along x side` looks.
fn curved(on: &Place, lean: f64) -> Brep {
    let (r, turn) = (50.0, 0.5);
    let (s, c) = fmath::sin_cos(lean.to_radians());
    // Out along the sheet at the line, and from the line to the axis.
    let (out, axis) = (on.side * c + on.up * s, on.up * c - on.side * s);
    let foot = |x: f64| on.at + on.along * x;
    // About this way `-axis` turns to `out`.
    let about = (-axis).cross(out);
    let arc = |x: f64| {
        let frame = Frame::new(foot(x) + axis * r, about, -axis).unwrap();
        Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
    };
    let (lo, hi) = (arc(0.0), arc(100.0));
    let ends = [lo, hi].map(|c| Curve::Circle(c).point(turn));
    let p = [foot(0.0), foot(100.0), ends[1], ends[0]];
    let mut d = Draft::new();
    let v = p.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let mut edge = |curve: Curve, to: f64, i: usize, j: usize| {
        let interval = Extent1d::new(0.0, to).unwrap();
        let shape = EdgeShape::Curve { curve, interval };
        d.add_edge(EdgeGeom::new(shape, [v[i], v[j]])).unwrap()
    };
    let line = |i: usize, j: usize| Curve::Line(Line::new(p[i], p[j] - p[i]).unwrap());
    let uses = vec![
        (edge(line(0, 1), 1.0, 0, 1), Sense::Forward),
        (edge(Curve::Circle(hi), turn, 1, 2), Sense::Forward),
        (edge(line(2, 3), 1.0, 2, 3), Sense::Forward),
        (edge(Curve::Circle(lo), turn, 0, 3), Sense::Reversed),
    ];
    // The front of the loop: to the axis or away from it.
    let sense = if on.along.cross(out).dot(axis) > 0.0 {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let frame = Frame::new(foot(0.0) + axis * r, on.along, -axis).unwrap();
    let wall = Cylinder::new(frame, Length::from_mm(r), sense).unwrap();
    one_face(d, Surface::Cylinder(wall), vec![uses])
}

/// Whether each cylinder face of `b` looks up at the middle of the flat place's line, with the
/// height its axis is at.
fn walls_up(b: &Brep) -> Vec<(f64, bool)> {
    let at = Place::FLAT.point(50.0, 0.0, 0.0);
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => {
                let out = at - c.frame().origin();
                Some((-out.z, out.z * c.sense().sign() > 0.0))
            }
            _ => None,
        })
        .collect()
}

/// A flat half and one that curves up from the rib: leaving the line flat, or within half a
/// degree of it, they are proved one smooth floor and face as the first; at a degree there is
/// a crease and each keeps its side.
#[test]
fn a_curved_half_faces_with_the_flat_one_only_where_it_runs_on_smoothly() {
    let on = Place::FLAT;
    let [_, left, rib] = TEE;
    for (lean, smooth) in [(0.0, true), (0.3, true), (1.0, false), (-1.0, false)] {
        for sides in 0..4 {
            let bent = curved(&on, lean);
            assert!(walls_up(&bent)[0].1);
            let bent = if bit(sides, 1) { bent } else { over(&bent) };
            let flat = left.facing(&on, bit(sides, 0), false);
            let sheets = [flat, bent, rib.facing(&on, true, false)];
            for order in orders(3) {
                let case = format!("lean {lean} up {sides:02b} {order:?}");
                let b = sewn(&sheets, &order);
                let first = order.iter().copied().find(|&i| i < 2).unwrap();
                let want = [0, 1].map(|i| bit(sides, if smooth { first } else { i }));
                let got = [left.is_plus(&on, &b), walls_up(&b)[0].1];
                assert_eq!(got, want, "{case}");
                assert!(rib.is_plus(&on, &b), "{case}");
                assert_eq!(
                    b.edges().filter(|e| e.fins().len() == 3).count(),
                    1,
                    "{case}"
                );
                assert_clean(&b, &case);
            }
        }
    }
}

/// A half of the floor (`y < 0` where `left`) on a NURBS surface that runs on past the line and
/// folds along it: it climbs `own` over the sheet's 40 mm and `past` over the 40 mm past the
/// line, which the sheet does not have. The fold is a knot line, and the sheet's edge on the
/// line runs along it.
fn folded(left: bool, own: f64, past: f64) -> Brep {
    let (low, high) = if left { (-own, past) } else { (-past, own) };
    let rows = [(-40.0, 2.0 + low), (0.0, 2.0), (40.0, 2.0 + high)];
    let points = [0.0, 100.0]
        .iter()
        .flat_map(|&x| rows.map(|(y, z)| [x, y, z]))
        .collect();
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 3, points).unwrap();
    let n = NurbsSurface::new(u, v, net, None).unwrap();
    let (v0, v1) = if left { (-1.0, 0.0) } else { (0.0, 1.0) };
    let loops = box_loops(&Extent2d::from_bounds(0.0, v0, 1.0, v1).unwrap()).unwrap();
    let surface = Surface::Nurbs(Arc::new(n.clone()));
    let mut budget = Budget::unlimited();
    iso_sheet(&surface, &n, loops, false, &mut budget, Document::default())
        .unwrap()
        .0
}

/// The full check finds `folds` surfaces creased, and nothing else: it judges a face's whole
/// surface, the part past the face too, so a [`folded`] one has its fold named.
fn assert_only_folds(b: &Brep, folds: usize, case: &str) {
    let doc = Document::default();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let creased = |f: &Finding| {
        matches!(
            f,
            Finding::SurfaceFlaw {
                flaw: Flaw::Crease { .. },
                ..
            }
        )
    };
    assert!(
        found.list.len() == folds && found.list.iter().all(creased) && found.undecided.is_empty(),
        "{case}: {folds} folds, {:?} {:?}",
        found.list,
        found.undecided
    );
}

/// A floor half whose surface folds along the line runs on into the other half where its own
/// side of the fold does: level, whatever the surface does past the line, and not at a climb of
/// 10 in 40 (14 degrees), though past the line it is level. Either half folded, facing either
/// way, its edge along the line and against it, given first or last; the other half on a
/// plane, as a NURBS surface, or folded too with only its far side climbing.
#[test]
fn a_half_whose_surface_folds_along_the_line_faces_by_its_own_side_of_the_fold() {
    let on = Place::FLAT;
    let [right, left, rib] = TEE;
    let mut runs = Vec::new();
    for (own, past) in [(0.0, 0.0), (0.0, 10.0), (10.0, 0.0), (10.0, 10.0)] {
        for (is_left, other) in [(true, right), (false, left)] {
            let side = if is_left { -1.0 } else { 1.0 };
            let at = Point3::new(50.0, 20.0 * side, 2.0 + 0.5 * own * side);
            for form in 0..3 {
                for sides in 0..4 {
                    let way = |plus: bool| if plus { on.up } else { -on.up };
                    let bent = toward(folded(is_left, own, past), at, way(bit(sides, 0)));
                    let flat = if form == 2 {
                        let b = folded(!is_left, 0.0, 10.0);
                        toward(b, other.middle(&on), way(bit(sides, 1)))
                    } else {
                        other.facing(&on, bit(sides, 1), form == 1)
                    };
                    let sheets = [bent, flat, rib.facing(&on, true, false)];
                    for order in orders(3) {
                        let case = format!(
                            "own {own} past {past} left {is_left} form {form} up {sides:02b} {order:?}"
                        );
                        let b = sewn(&sheets, &order);
                        let first = order.iter().copied().find(|&i| i < 2).unwrap();
                        let want = [0, 1].map(|i| bit(sides, if own == 0.0 { first } else { i }));
                        let got = [normal_at(&b, at).dot(on.up) > 0.0, other.is_plus(&on, &b)];
                        assert_eq!(got, want, "{case}");
                        assert!(rib.is_plus(&on, &b), "{case}");
                        let many: Vec<_> = b.edges().filter(|e| e.fins().len() == 3).collect();
                        assert_eq!(many.len(), 1, "{case}");
                        assert_only_folds(
                            &b,
                            usize::from(own != past) + usize::from(form == 2),
                            &case,
                        );
                        runs.extend(many[0].uses().filter_map(|u| {
                            let net = matches!(u.face().surface(), Surface::Nurbs(_));
                            net.then_some(u.sense())
                        }));
                    }
                }
            }
        }
    }
    for s in [Sense::Forward, Sense::Reversed] {
        assert!(runs.contains(&s), "no folded half runs {s:?}");
    }
}

/// A third sheet whose pairing the proof leaves open counts as a possible partner, and so
/// parts a pair that is proved: beside the `+y` half, a sheet that leaves the line to the same
/// side at the smoothness limit itself, which no bracket of the angle decides. Every sheet
/// keeps its side. At a degree from the floor it is no partner, and the halves are a pair.
#[test]
fn a_third_sheet_the_proof_leaves_open_parts_a_proved_pair() {
    let on = Place::FLAT;
    let [right, left, _] = TEE;
    let limit = SMOOTH_ANGLE.to_degrees();
    for (deg, open) in [(limit, true), (1.0, false)] {
        let near = fin(deg, 40.0);
        let at = near.middle(&on);
        for sides in 0..8 {
            let sheets = [
                left.facing(&on, bit(sides, 0), false),
                right.facing(&on, bit(sides, 1), false),
                toward(
                    near.plane(&on),
                    at,
                    if bit(sides, 2) { on.up } else { -on.up },
                ),
            ];
            // What the proof says of the floor's `-y` half and the third sheet.
            let of = |i: usize| {
                let f = sheets[i].faces().next().unwrap();
                (f.surface(), f.id(), !bit(sides, i))
            };
            let line = Curve::Line(Line::new(on.at, on.along).unwrap());
            let read = tangent_between(
                &line,
                Extent1d::new(0.0, 100.0).unwrap(),
                [of(0), of(2)],
                [None, None],
                SMOOTH_ANGLE,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(
                matches!(read, Tangency::Undecided { .. }),
                open,
                "{deg}: {read:?}"
            );
            for order in orders(3) {
                let case = format!("third at {deg} up {sides:03b} {order:?}");
                let b = sewn(&sheets, &order);
                let first = order.iter().copied().find(|&i| i < 2).unwrap();
                let floor = |i: usize| bit(sides, if open { i } else { first });
                let want = [floor(0), floor(1), bit(sides, 2)];
                let got = [
                    left.is_plus(&on, &b),
                    right.is_plus(&on, &b),
                    normal_at(&b, at).dot(on.up) > 0.0,
                ];
                assert_eq!(got, want, "{case}");
                let many = b.edges().filter(|e| e.fins().len() == 3).count();
                assert_eq!(many, 1, "{case}");
            }
        }
    }
}

/// Two sheets tangent to each other on one side of the line, one bending up from it and one
/// down, are no pair, for neither runs on into the other. A flat half across from them could
/// run on into either, so it has no partner. Every sheet keeps its side.
#[test]
fn sheets_that_leave_to_one_side_are_no_pair() {
    let on = Place::FLAT;
    let down = Place { up: -on.up, ..on };
    let [_, left, rib] = TEE;
    for third in [rib, left] {
        for sides in 0..8 {
            let bent = [curved(&on, 0.0), curved(&down, 0.0)];
            let given = bent.each_ref().map(|b| walls_up(b)[0]);
            assert!(given[0].0 > 0.0 && given[1].0 < 0.0);
            let [a, b] = [0, 1].map(|i| {
                if given[i].1 == bit(sides, i) {
                    bent[i].clone()
                } else {
                    over(&bent[i])
                }
            });
            let sheets = [a, b, third.facing(&on, bit(sides, 2), false)];
            for order in orders(3) {
                let case = format!("third at {} plus {sides:03b} {order:?}", third.deg);
                let b = sewn(&sheets, &order);
                assert_eq!(
                    b.edges().filter(|e| e.fins().len() == 3).count(),
                    1,
                    "{case}"
                );
                for (height, is) in walls_up(&b) {
                    assert_eq!(is, bit(sides, usize::from(height < 0.0)), "{case}");
                }
                assert_eq!(third.is_plus(&on, &b), bit(sides, 2), "{case}");
            }
        }
    }
}

/// The halves joined in two steps face as in one. A tee given as one body whose halves face
/// apart (an edit made it so) has no first of the two, and stays; the face turned over there
/// kept its place about the edge.
#[test]
fn a_later_half_turns_to_a_given_tee_and_a_tee_in_one_body_stays() {
    let on = Place::FLAT;
    let [right, left, rib] = TEE;
    let r = rib.facing(&on, false, false);
    for plus in [true, false] {
        let (a, b) = (
            left.facing(&on, plus, false),
            right.facing(&on, !plus, false),
        );
        let tee = sew(&[&sew(&[&a, &r]).done.body, &b]).done.body;
        assert_eq!([left, right].map(|f| f.is_plus(&on, &tee)), [plus; 2]);

        let doc = Document::default();
        let at = right.middle(&on);
        let half = tee.faces().find(|f| {
            let uses = &f.record().loops[0].uses;
            let ends = uses.iter().flat_map(|u| tee.edge(u.edge).unwrap().ends());
            let sum = ends.fold(Vec3::new(0.0, 0.0, 0.0), |s, v| {
                s + (tee.vertex(v).unwrap().point() - at)
            });
            sum.length() < 1e-6
        });
        let mut d = tee.edit();
        d.turn_over(&doc, &[half.unwrap().id()]).unwrap();
        let edited = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let shared = edited.edges().find(|e| e.fins().len() == 3).unwrap().id();
        assert_in_turn(&edited, shared, "turned in place");
        assert_clean(&edited, "turned in place");
        for body in [&edited, &sew(&[&edited]).done.body] {
            let sides = [left, right].map(|f| f.is_plus(&on, body));
            assert_eq!(sides, [plus, !plus]);
        }
    }
}

/// A closed shared edge: the flat sheets inside and outside a standing tube.
#[test]
fn flat_rings_either_side_of_a_tube_face_as_the_first() {
    let up_at = |b: &Brep, r: f64| {
        let on_ring = |f: &scx_brep::Face<'_>| {
            f.record().loops.iter().flat_map(|l| &l.uses).any(|u| {
                let v = b.edge(u.edge).unwrap().ends()[0];
                (b.vertex(v).unwrap().point().x - r).abs() < 1e-9
            })
        };
        b.faces()
            .find_map(|f| match f.surface() {
                Surface::Plane(p) if on_ring(&f) => Some(p.frame().z().z > 0.0),
                _ => None,
            })
            .unwrap()
    };
    let sheets = [
        annulus(4.0, 0.0, false),
        over(&annulus(16.0, 0.0, false)),
        tube(0.0, false),
    ];
    for order in orders(3) {
        let b = sewn(&sheets, &order);
        let first = order.iter().copied().find(|&i| i < 2).unwrap() == 0;
        assert_eq!([up_at(&b, 4.0), up_at(&b, 16.0)], [first; 2], "{order:?}");
    }
}

/// A sheet face turned over where three or four meet keeps its place about the edge: any
/// choice of the faces turned leaves the fins in the order they had, and in the order read
/// again from the turned surfaces.
#[test]
fn faces_turned_over_keep_their_order_about_an_edge_of_three_or_four() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let on = Place::tilted();
    for (fins, form) in [
        (&TEE[..], "tee"),
        (&ANGLED[..], "angled"),
        (&CROSS[..], "cross"),
    ] {
        for nurbs in [false, true] {
            let sheets: Vec<Brep> = fins
                .iter()
                .map(|f| if nurbs { f.nurbs(&on) } else { f.plane(&on) })
                .collect();
            let b = sew(&sheets.iter().collect::<Vec<_>>()).done.body;
            let shared = b.edges().find(|e| e.fins().len() > 2).unwrap();
            assert_eq!(shared.fins().len(), fins.len());
            let was: Vec<_> = shared.fins().collect();
            for picked in 1..1u32 << fins.len() {
                let case = format!("{form} nurbs {nurbs} turned {picked:04b}");
                let turned = |i: usize| bit(picked, i);
                let list: Vec<_> = (0..was.len())
                    .filter(|&i| turned(i))
                    .map(|i| was[i].face)
                    .collect();
                let mut d = b.edit();
                d.turn_over(&doc, &list).unwrap();
                let now: Vec<_> = d.edge(shared.id()).unwrap().fins().collect();
                for (i, (w, n)) in was.iter().zip(&now).enumerate() {
                    assert_eq!(n.face, w.face, "{case}");
                    assert_eq!(n.sense != w.sense, turned(i), "{case}");
                }
                let read = d.radial_order(shared.id(), zone).unwrap().fins;
                let start = now.iter().position(|f| *f == read[0]).unwrap();
                let mut round = now.clone();
                round.rotate_left(start);
                assert_eq!(read, round, "{case}");
                let done = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
                assert_in_turn(&done, shared.id(), &case);
                assert_clean(&done, &case);
            }
        }
    }
}
