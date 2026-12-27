// Written for solidcorex. Apache-2.0.
//! A sloped basin whose flat walls are written as NURBS patches, as a loft writes them, its
//! rim blended (row `PF835`; the pin's fillets cases `1080-*-sloped-basin-1-mm-rim-*` and
//! `5835-chamfer-sloped-basin-4-mm-rim-2-2-edges`). Each wall the blend ends on is proved its
//! plane and put on it, with the walls beside it.
//!
//! **Truth.** The slab 100 x 60 x 30 less the prismatoid from (20, y0)-(80, 50) at z = 30 to
//! (30, 20)-(70, 40) at z = 10; a blend of one rim edge is cut by the end walls
//! `x = 20 + (30 - z)/2` and `x = 80 - (30 - z)/2` continued, so it takes
//! `∫∫ (30 + z) dy dz` over its section. Areas are the pin's, measured on its own result.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)] // test

use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeOverflow, InsertError, Size, blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::relations;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The hexahedron between a lower and an upper ring, each counterclockwise from above.
fn prismatoid(lo: [Point3; 4], hi: [Point3; 4]) -> Brep {
    let corners: Vec<Point3> = lo.into_iter().chain(hi).collect();
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    cx_run(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap().body)
}

fn rect(x: [f64; 2], y: [f64; 2], z: f64) -> [Point3; 4] {
    [
        p(x[0], y[0], z),
        p(x[1], y[0], z),
        p(x[1], y[1], z),
        p(x[0], y[1], z),
    ]
}

/// A basin: its rectangle (x0, x1, y0, y1) at z = 30 and at z = 10.
#[derive(Clone, Copy)]
struct Basin {
    top: [f64; 4],
    floor: [f64; 4],
}

impl Basin {
    /// The corpus's, its front rim `y0` wide.
    const fn rim(y0: f64) -> Self {
        Self {
            top: [20.0, 80.0, y0, 50.0],
            floor: [30.0, 70.0, 20.0, 40.0],
        }
    }

    /// The four corners at height `z`: front left, front right, back right, back left.
    fn ring(&self, z: f64) -> [Point3; 4] {
        let t = (30.0 - z) / 20.0;
        let at = |k: usize| self.top[k] + (self.floor[k] - self.top[k]) * t;
        rect([at(0), at(1)], [at(2), at(3)], z)
    }
}

/// The slab less the basin, its walls planes.
fn basin(b: Basin) -> Brep {
    let slab = prismatoid(
        rect([0.0, 100.0], [0.0, 60.0], 0.0),
        rect([0.0, 100.0], [0.0, 60.0], 30.0),
    );
    let tool = prismatoid(b.ring(10.0), b.ring(31.0));
    cx_run(|cx| boolean(&slab, &tool, BooleanOp::Subtract, cx).unwrap().body)
}

/// The wall `k` of the basin: front, right, back, left.
fn wall(body: &Brep, b: Basin, k: usize) -> FaceId {
    let (lo, hi) = (b.ring(10.0), b.ring(30.0));
    let c = [lo[k], lo[(k + 1) % 4], hi[(k + 1) % 4], hi[k]];
    let mut found = body.faces().filter(|f| {
        c.iter().all(|q| {
            f.uses().any(|u| {
                let e = body.edge(u.record().edge).unwrap();
                [e.start(), e.end()]
                    .iter()
                    .any(|v| (v.point() - *q).length() < 1e-9)
            })
        })
    });
    let f = found.next().unwrap().id();
    assert!(found.next().is_none());
    f
}

/// The basin with each wall the bilinear patch on its four corners, wall `k` bulged by
/// `bulge[k]` at its middle (its edges stay where they are).
fn lofted(b: Basin, bulge: [f64; 4]) -> Brep {
    let body = basin(b);
    let mut draft = body.clone().into_draft();
    let (lo, hi) = (b.ring(10.0), b.ring(30.0));
    let mut walls = Vec::new();
    for (k, bulge) in bulge.into_iter().enumerate() {
        let f = wall(&body, b, k);
        let a = |q: Point3| [q.x, q.y, q.z];
        let (a0, a1, b0, b1) = (lo[k], lo[(k + 1) % 4], hi[k], hi[(k + 1) % 4]);
        let net = Net::new(2, 2, vec![a(a0), a(b0), a(a1), a(b1)]).unwrap();
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut patch = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        if bulge > 0.0 {
            patch = patch
                .elevate(ParamAxis::U, 1)
                .unwrap()
                .elevate(ParamAxis::V, 1)
                .unwrap();
            let n = (a1 - a0).cross(b0 - a0);
            let n = n * (1.0 / n.length());
            // the middle control point of 3 x 3 weighs a quarter at the middle
            let mut pts = patch.points().clone().into_points();
            let d = n * (4.0 * bulge);
            pts[4] = [pts[4][0] + d.x, pts[4][1] + d.y, pts[4][2] + d.z];
            patch = patch.with_points(Net::new(3, 3, pts).unwrap()).unwrap();
        }
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(patch));
        walls.push(f);
    }
    let doc = Document::default();
    for f in walls {
        draft
            .write_pcurves_fitting(
                f,
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The rim's edge on wall `k`.
fn rim(body: &Brep, b: Basin, k: usize) -> EdgeId {
    let hi = b.ring(30.0);
    let q = hi[k] + (hi[(k + 1) % 4] - hi[k]) * 0.5;
    let mut found = body.edges().filter(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - q).length() < 1e-9)
    });
    found.next().unwrap().id()
}

fn run(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: f64,
    section: Section,
) -> Result<Blended, InsertError> {
    run_with(body, edges, size, section, EdgeOverflow::default())
}

fn run_with(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: f64,
    section: Section,
    edge_overflow: EdgeOverflow,
) -> Result<Blended, InsertError> {
    let l = Length::from_mm(size);
    let size = if section == Section::Circle {
        Size::Radius(l)
    } else {
        Size::Chamfer(Chamfer::Equal(l))
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    cx_run(|cx| blend_with(body, &[ask], &opts, cx))
}

fn measures(b: &Brep) -> (f64, f64) {
    let acc = || RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut u, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let v = volume(b, acc(), &mut s, &mut u, &stop).unwrap().value;
    (v, area(b, acc(), &mut s, &mut u, &stop).unwrap().value)
}

/// A solid the checker finds nothing against, with no strip of no width in a face: the checker
/// does not see two edges of a face that lie on each other (PF906), so the straight ones are
/// looked at here.
fn sound(b: &Brep) {
    sound_owing(b, &[]);
}

/// [`sound`], the body owing at most the proofs `allowed` (a Boolean's own sampled steps).
fn sound_owing(b: &Brep, allowed: &[Owed]) {
    cx_run(|cx| {
        let report = scx_check::check(b, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(b, cx, Contacts::Refused).unwrap();
    });
    // what the body's records owe is of the kinds `allowed`, however often, and nothing where that is
    // empty (the uneven corners' run-out is decided up front, row PF1204, so no retry is owed
    // either). What the operation itself warns of is not read here ([`owes_only_its_reading`])
    let owed = scx_brep::op::sampled_warnings(b);
    assert!(
        owed.iter().all(|w| matches!(w.kind, scx_brep::op::WarningKind::Sampled { owed } if allowed.contains(&owed))),
        "{owed:?}"
    );
    let zone = b.resolution().zone().mm();
    for f in b.faces() {
        let ends: Vec<_> = (f.uses().map(|u| u.record().edge))
            .filter_map(|x| {
                let EdgeShape::Curve { curve, interval } = b.edge(x).unwrap().shape() else {
                    return None;
                };
                let [p, m, q] =
                    [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
                let off = (m - p).cross(q - p).length() / (q - p).length();
                (off <= zone).then_some((x, p, q))
            })
            .collect();
        for (i, &(x, p, q)) in ends.iter().enumerate() {
            let (d, len) = ((q - p) * (1.0 / (q - p).length()), (q - p).length());
            for &(y, r, s) in ends.iter().skip(i + 1).filter(|e| e.0 != x) {
                let (a, c) = ((r - p).dot(d), (s - p).dot(d));
                let (lo, hi) = (a.min(c).max(0.0), a.max(c).min(len));
                let at = |t: f64| r + (s - r) * ((t - a) / (c - a));
                let off = |t: f64| (at(t) - (p + d * t)).length();
                assert!(
                    hi - lo <= 10.0 * zone || off(lo).max(off(hi)) > zone,
                    "{:?}: {x:?} and {y:?} lie on each other over {}",
                    f.id(),
                    hi - lo
                );
            }
        }
    }
}

/// The operation that made a moved basin's chamfer warns of no proof but that its distances are
/// read between the stations: not that its wedge is unproved, as its walls are flat to a rounding.
fn owes_only_its_reading(got: &Blended) {
    let warned = &got.done.report.warnings;
    let read = |w: &scx_brep::op::Warning| {
        matches!(
            w.kind,
            scx_brep::op::WarningKind::Sampled {
                owed: Owed::ChamferAlong
            }
        )
    };
    assert!(warned.iter().all(read), "{warned:?}");
}

/// A case of the pin's corpus: front rim at `y0`, the rim edges blended, the size, the
/// section, the closed-form volume and the pin's area.
type Case = (f64, &'static [usize], f64, Section, f64, f64);

const CASES: [Case; 4] = [
    (
        1.0,
        &[0],
        1.0,
        Section::Chord,
        144_511.670_953_673_7,
        23_491.007_027_036_903,
    ),
    (
        1.0,
        &[0],
        0.5,
        Section::Chord,
        144_527.906_788_085_1,
        23_495.492_952_900_764,
    ),
    (
        1.0,
        &[0],
        0.5,
        Section::Circle,
        144_532.976_604_295,
        23_498.813_137_481_757,
    ),
    (
        4.0,
        &[0, 1],
        2.0,
        Section::Chord,
        145_957.326_944_909_7,
        23_467.228_438_604_852,
    ),
];

fn blended(body: &Brep, (y0, walls, size, section, ..): Case) -> Result<Blended, InsertError> {
    let edges = walls
        .iter()
        .map(|&k| rim(body, Basin::rim(y0), k))
        .collect();
    run(body, edges, size, section)
}

#[test]
fn a_rim_between_nurbs_walls_is_blended_on_their_planes() {
    for case in CASES {
        let (y0, _, _, _, vol, area) = case;
        let b = Basin::rim(y0);
        let body = lofted(b, [0.0; 4]);
        let got = blended(&body, case).unwrap();
        let out = &got.done.body;
        sound(out);
        let (v, a) = measures(out);
        assert!((v - vol).abs() <= 1e-9 * vol, "{v} != {vol}");
        assert!((a - area).abs() <= 1e-7 * area, "{a} != {area}");
        // what moved is told, and by how much at most
        let zone = out.resolution().zone().mm();
        for k in 0..4 {
            let f = wall(&body, b, k);
            let flat = matches!(out.face(f).unwrap().surface(), Surface::Plane(_));
            let told = got.done.changes.faces.touch(f).is_some();
            assert!(!flat || told, "wall {k}");
        }
        for v in body.vertices() {
            if let Some(w) = out.vertex(v.id()) {
                assert!((w.point() - v.point()).length() <= zone);
                let told = got.done.changes.vertices.touch(v.id()).is_some();
                assert!(told || w.point() == v.point(), "{:?}", v.id());
            }
        }
        for e in body.edges() {
            if let Some(x) = out.edge(e.id()) {
                let told = got.done.changes.edges.touch(e.id()).is_some();
                assert!(told || x.shape() == e.shape(), "{:?}", e.id());
                // an edge of a wall put on its plane is not traced again, but in the crease
                // trim, which the chamfer that reaches the slab's front takes
                let trimmed = case.2 == case.0;
                let line = |s: &EdgeShape| {
                    matches!(
                        s,
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                };
                assert!(
                    trimmed || line(x.shape()) || !line(e.shape()),
                    "{:?}",
                    e.id()
                );
            }
        }
    }
}

#[test]
fn a_rim_between_nurbs_walls_turned_about_an_oblique_axis() {
    for case in CASES {
        let b = Basin::rim(case.0);
        let body = lofted(b, [0.0; 4]);
        let edges: Vec<EdgeId> = case.1.iter().map(|&k| rim(&body, b, k)).collect();
        let straight = run(&body, edges.clone(), case.2, case.3).unwrap().done.body;
        for map in [relations::turned(), relations::mirrored()] {
            let body = relations::moved(&body, &map).unwrap();
            let got = run(&body, edges.clone(), case.2, case.3).unwrap();
            // a rounding off their planes, as in [`a_rail_resting_on_another_edge_ends_there`]
            let owed: &[Owed] = match case.3 {
                Section::Chord => &[Owed::ChamferAlong],
                _ => &[],
            };
            sound_owing(&got.done.body, owed);
            owes_only_its_reading(&got);
            assert_eq!(counts(&got.done.body), counts(&straight));
            let (v, a) = measures(&got.done.body);
            assert!((v - case.4).abs() <= 1e-9 * case.4, "{v} != {}", case.4);
            assert!((a - case.5).abs() <= 1e-7 * case.5, "{a} != {}", case.5);
        }
    }
}

/// The left wall bulged 1e-4, twenty times the bound a wall is proved a plane within: it is
/// never put on a plane, so the blend ends on its own net or is refused. The chamfer as wide as
/// the rim, 1, is refused at its bound (row PF4948): the size it names builds, on the net.
#[test]
fn a_curved_wall_at_the_end_is_not_flattened() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0, 0.0, 0.0, 1e-4]);
    let left = wall(&body, b, 3);
    for case in CASES.into_iter().filter(|c| c.0 == 1.0) {
        let on_the_net = |got: &Blended| {
            sound(&got.done.body);
            let wall = got.done.body.face(left).unwrap();
            assert!(matches!(wall.surface(), Surface::Nurbs(_)));
        };
        match blended(&body, case) {
            Ok(got) => {
                on_the_net(&got);
                // the bulge moves 4/9 of 1e-4 over the wall at most
                let v = measures(&got.done.body).0;
                assert!((v - case.4).abs() <= 0.1, "{v} != {}", case.4);
            }
            Err(InsertError::TooLarge { fits, .. }) => {
                assert!(
                    (fits - 0.99).abs() < 1e-6 && case.2 == 1.0,
                    "{case:?}: {fits}"
                );
                on_the_net(&blended(&body, (case.0, case.1, fits, case.3, 0.0, 0.0)).unwrap());
            }
            Err(e) => assert!(
                ["geom_run_out", "geom_rib_trace", "blend_unrolled"].contains(&e.name()),
                "{e:?}"
            ),
        }
    }
}

/// The volume of `b` with its front rim edge chamfered by a leg `s` on each face, the part
/// off the slab (y < 0) left out: the section at `z` is a rectangle between the end walls, so
/// its area is quadratic between the breakpoints and Simpson's rule is exact.
fn chamfered_volume(b: Basin, s: f64) -> f64 {
    let simpson = |f: &dyn Fn(f64) -> f64, a: f64, c: f64| {
        (c - a) / 6.0 * (f(a) + 4.0 * f(f64::midpoint(a, c)) + f(c))
    };
    let at = |z: f64| b.ring(z);
    let pocket = |z: f64| {
        let r = at(z);
        (r[1].x - r[0].x) * (r[2].y - r[1].y)
    };
    let lean = (b.floor[2] - b.top[2]) / 20.0;
    let l = (1.0 + lean * lean).sqrt();
    let (ty, wy, wz) = (b.top[2] - s, b.top[2] + s * lean / l, 30.0 - s / l);
    let chamfer = |z: f64| ty + (wy - ty) * (30.0 - z) / (30.0 - wz);
    let removed = |z: f64| {
        let r = at(z);
        (r[1].x - r[0].x) * (r[0].y - chamfer(z).max(0.0))
    };
    let z0 = 30.0 + ty / (wy - ty) * (30.0 - wz);
    let cut = if ty < 0.0 && z0 > wz {
        simpson(&removed, wz, z0) + simpson(&removed, z0, 30.0)
    } else {
        simpson(&removed, wz, 30.0)
    };
    180_000.0 - simpson(&pocket, 10.0, 30.0) - cut
}

/// The pin's `a_sloped_basin_rim_chamfer_past_the_slab_front_is_trimmed` and
/// `a_small_sloped_basin_rim_chamfer_is_unchanged` (WR-635): the front wall leans 1 in 2, the
/// others by `lean`, the rim `rim` wide, chamfered to a ball of radius `d`'s contacts.
#[test]
fn a_rim_chamfer_past_the_slab_front_is_trimmed() {
    for (rim_y, lean, d) in [
        (1.0, 0.0, 2.0),
        (1.0, 0.25, 2.0),
        (1.0, 0.25, 3.0),
        (0.5, 0.5, 4.0),
        (1.0, 0.25, 0.5),
    ] {
        let b = Basin {
            top: [20.0, 80.0, rim_y, 50.0],
            floor: [
                20.0 + 20.0 * lean,
                80.0 - 20.0 * lean,
                rim_y + 10.0,
                50.0 - 20.0 * lean,
            ],
        };
        // the contact is d / tan(alpha / 2) from the edge, alpha the material's angle
        let cos = -1.0 / 5.0_f64.sqrt();
        let s = d * ((1.0 + cos) / (1.0 - cos)).sqrt();
        let body = lofted(b, [0.0; 4]);
        let got = run(&body, vec![rim(&body, b, 0)], s, Section::Chord);
        let out = got.unwrap_or_else(|e| panic!("{rim_y} {lean} {d}: {e:?}"));
        sound(&out.done.body);
        let (v, want) = (measures(&out.done.body).0, chamfered_volume(b, s));
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{rim_y} {lean} {d}: {v} != {want}"
        );
    }
}

/// The pin's `sloped_basin_rim_rounds_fill_the_mitre_gap` (WR-644): rounds of 0.5 along two
/// and four rim edges, walls that lean differently at each corner, against the pin's closed
/// forms.
#[test]
fn rounds_on_walls_that_lean_differently_fill_the_gap_at_the_corner() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0; 4]);
    for (walls, faces, vol) in [(2, 13, 144_532.187_336), (4, 15, 144_530.427_909)] {
        let edges = (0..walls).map(|k| rim(&body, b, k)).collect();
        let got = run(&body, edges, 0.5, Section::Circle).unwrap().done.body;
        sound(&got);
        assert_eq!(got.faces().count(), faces);
        let v = measures(&got).0;
        assert!((v - vol).abs() < 2e-6, "{walls} edges: {v} != {vol}");
    }
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// A chamfer whose rail comes within the zone of the slab's front edge ends on that edge,
/// whichever side of it the rounding puts the rail: the front face reaches the chamfer, and
/// no strip of the rim is left between them. A rim left wider than the zone is kept, and a
/// rail 1.5 to 2 zones past the edge is trimmed there, as the pin builds it (row `PF983`).
/// A rail exactly one zone past still fails: the crease and the front edge, a hair over
/// the zone apart, join the same two points (row `PF990`).
#[test]
fn a_rail_resting_on_another_edge_ends_there() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0; 4]);
    let e = rim(&body, b, 0);
    let zone = body.resolution().zone().mm();
    for (s, map) in [
        (1.0, None),
        (0.31, Some(relations::scaled("scaled", 0.31))),
        (1.0, Some(relations::turned())),
        (1.0, Some(relations::mirrored())),
    ] {
        let moved = map.is_some();
        let body = map.map_or_else(|| body.clone(), |m| relations::moved(&body, &m).unwrap());
        for (zones, want) in [
            (-2.0, [12, 27, 18]),
            (-1.01, [12, 27, 18]),
            (-0.99, [12, 28, 18]),
            (0.0, [12, 28, 18]),
            (0.99, [12, 28, 18]),
            (1.0, [12, 28, 18]),
            (1.5, [12, 28, 18]),
            (2.0, [12, 28, 18]),
        ] {
            let leg = s + zones * zone;
            let got = run(&body, vec![e], leg, Section::Chord);
            let got = got.unwrap_or_else(|e| panic!("{s} {zones}: {e:?}"));
            // within the zone of the edge the rail rests on it; further, it rolls past, and that is said
            let passed = |w: &scx_brep::op::Warning| {
                matches!(
                    w.kind,
                    scx_brep::op::WarningKind::PickNotHonoured {
                        why: scx_brep::op::NotHonoured::EdgeRolledPast
                    }
                )
            };
            let mut got = got;
            let warned = &mut got.done.report.warnings;
            assert_eq!(warned.iter().any(passed), zones > 1.0, "{s} {zones}");
            warned.retain(|w| !passed(w));
            owes_only_its_reading(&got);
            let out = got.done.body;
            // moved, the walls' stored points are a rounding off one plane: nets, whose distances
            // are read between the stations and not proved (row PF1992, PF8080)
            let owed: &[Owed] = if moved { &[Owed::ChamferAlong] } else { &[] };
            sound_owing(&out, owed);
            assert_eq!(counts(&out), want, "{s} {zones}");
            // the front edge stays where it was, and the chamfer meets the front's plane off
            // it by at most this, along 60: what the faces' integral then lacks
            let gap = if zones > -1.0 {
                zones.abs() * zone
            } else {
                0.0
            };
            let left_out = 60.0 * s * gap * 10.0 * s;
            let (v, vol) = (measures(&out).0, s * s * s * chamfered_volume(b, leg / s));
            assert!(
                (v - vol).abs() <= 1e-9 * vol + left_out,
                "{s} {zones}: {v} != {vol}"
            );
        }
    }
}

/// The slab's front carries a block over part of its length, so the front edge is there only
/// beside the block. Where none of the rail runs beside it, its line alone does not stop the
/// rail; where a part does, that part leaves no strip.
#[test]
fn a_rail_beside_an_edge_that_is_not_there_is_not_resting() {
    let b = Basin::rim(1.0);
    let slab = lofted(b, [0.0; 4]);
    for (x, zones, want) in [
        ([10.0, 90.0], 0.0, [16, 39, 26]),
        ([10.0, 90.0], -0.5, [16, 39, 26]),
        ([10.0, 50.0], 0.0, [16, 40, 26]),
        ([30.0, 60.0], 0.0, [17, 41, 26]),
    ] {
        let block = prismatoid(rect(x, [-5.0, 0.0], 0.0), rect(x, [-5.0, 0.0], 30.0));
        let body = cx_run(|cx| boolean(&slab, &block, BooleanOp::Union, cx).unwrap().body);
        let leg = 1.0 + zones * body.resolution().zone().mm();
        let got = run(&body, vec![rim(&body, b, 0)], leg, Section::Chord).unwrap();
        let out = got.done.body;
        sound(&out);
        assert_eq!(counts(&out), want, "{x:?} {zones}");
        let (v, vol) = (
            measures(&out).0,
            chamfered_volume(b, leg) + (x[1] - x[0]) * 150.0,
        );
        assert!((v - vol).abs() <= 1e-9 * vol, "{x:?} {zones}: {v} != {vol}");
    }
}

/// A chamfer as wide as the rim with a second rim edge, beside it or across from it (row
/// `PF837`; refused before).
#[test]
fn a_rail_resting_with_a_second_blended_edge_is_built() {
    for k in [1, 2, 3] {
        blended_every_way(Basin::rim(1.0), &[0, k], 1.0, Section::Chord);
    }
}

/// The inside bend of an L-bracket rounded as wide as its two inside faces uses both up (the
/// pin's case `every-l-bracket-inside-bend-r35-uses-both-faces`, its volume by hand): that is
/// no rail resting on an edge. With two zones of each face left over it builds the same: the
/// pin names no fit there, and the faces narrower than the reach are consumed, the vertices
/// at their ends recording the certified gap to the rails they join.
#[test]
fn a_round_that_uses_both_faces_up_takes_them_whole() {
    let foot = prismatoid(
        rect([0.0, 40.0], [0.0, 20.0], 0.0),
        rect([0.0, 40.0], [0.0, 20.0], 5.0),
    );
    let upright = prismatoid(
        rect([0.0, 5.0], [0.0, 20.0], 0.0),
        rect([0.0, 5.0], [0.0, 20.0], 40.0),
    );
    let body = cx_run(|cx| boolean(&foot, &upright, BooleanOp::Union, cx).unwrap().body);
    let bend = edge_at(&body, p(5.0, 10.0, 5.0));
    let zone = body.resolution().zone().mm();
    for zones in [-0.5, 0.0] {
        let r = 35.0 + zones * zone;
        let out = run(&body, vec![bend], r, Section::Circle)
            .unwrap()
            .done
            .body;
        sound(&out);
        assert_eq!(counts(&out), [7, 15, 10], "{zones}");
        let vol = 7500.0 + 20.0 * (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
        let v = measures(&out).0;
        assert!((v - vol).abs() <= 1e-9 * vol, "{zones}: {v} != {vol}");
    }
    let r = 35.0 - 2.0 * zone;
    let out = run(&body, vec![bend], r, Section::Circle)
        .unwrap()
        .done
        .body;
    sound(&out);
    let vol = 7500.0 + 20.0 * (1.0 - std::f64::consts::FRAC_PI_4) * r * r;
    assert_eq!(counts(&out), [7, 15, 10]);
    let v = measures(&out).0;
    assert!((v - vol).abs() <= 1e-9 * vol, "{v} != {vol}");
}

/// A face whose vertices all lie between the edge and the rail is not used up where an arc
/// between two of them runs past the rail: the block's back edge stops at a half cylinder, and
/// the blend as wide as the block leaves the half disc beyond it.
#[test]
fn a_face_that_bulges_past_the_rail_is_not_used_up() {
    let block = prismatoid(
        rect([0.0, 100.0], [0.0, 10.0], 0.0),
        rect([0.0, 100.0], [0.0, 10.0], 30.0),
    );
    let post = cx_run(|cx| {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let f = Frame::new(p(50.0, 10.0, 0.0), z, x).unwrap();
        let [r, h] = [8.0, 30.0].map(Length::from_mm);
        scx_make::cylinder(&f, r, h, cx).unwrap().body
    });
    let body = cx_run(|cx| boolean(&block, &post, BooleanOp::Union, cx).unwrap().body);
    let front = edge_at(&body, p(50.0, 0.0, 30.0));
    let pi = std::f64::consts::PI;
    for (section, cut) in [(Section::Chord, 0.5), (Section::Circle, 1.0 - pi / 4.0)] {
        for (size, want) in [(9.0, [9, 21, 14]), (10.0, [9, 19, 12])] {
            let out = run(&body, vec![front], size, section).unwrap().done.body;
            sound(&out);
            assert_eq!(counts(&out), want, "{section:?} {size}");
            let vol = 30.0 * (1000.0 + 32.0 * pi) - 100.0 * cut * size * size;
            let v = measures(&out).0;
            assert!(
                (v - vol).abs() <= 1e-9 * vol,
                "{section:?} {size}: {v} != {vol}"
            );
        }
    }
}

/// The edge whose middle is `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let found = body.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - at).length() < 1e-9)
    });
    found.unwrap().id()
}

/// How far the blend of size `s` on a wall of lean `m` (run over depth) opens the basin
/// outwards at the depth `w`, from the rim's edge; the wall itself is at `-m w`. The depth
/// it ends at on the wall.
fn opened(m: f64, s: f64, section: Section, w: f64) -> (f64, f64) {
    let l = scx_num::fmath::hypot(m, 1.0);
    // the foot's distance from the edge on both faces: a round's is r / tan(phi / 2), phi the
    // material's angle, cos phi = -m / l
    let foot = match section {
        Section::Chord => s,
        _ => s * ((1.0 - m / l) / (1.0 + m / l)).sqrt(),
    };
    let end = foot / l;
    let u = if w >= end {
        -m * w
    } else if section == Section::Chord {
        foot - (foot + foot * m / l) * w / end
    } else {
        foot - (s * s - (s - w) * (s - w)).sqrt()
    };
    (u, end)
}

/// The volume of `b` with the rim edges `on` blended (front, right, back, left): at each
/// height the opening is a rectangle, each side moved out by its own blend and kept on the
/// slab, so the blends of two sides end on their crossing whatever the walls' leans. Its area
/// is integrated over the pieces between the depths where a side changes its form, each in
/// the square root of the depth into it (a round starts tangent to the top).
fn opened_volume(b: Basin, on: [bool; 4], s: f64, section: Section) -> f64 {
    let lean = [
        (b.floor[2] - b.top[2]) / 20.0,
        (b.top[1] - b.floor[1]) / 20.0,
        (b.top[3] - b.floor[3]) / 20.0,
        (b.floor[0] - b.top[0]) / 20.0,
    ];
    let out = |k: usize, w: f64| {
        if on[k] {
            opened(lean[k], s, section, w).0
        } else {
            -lean[k] * w
        }
    };
    let area = |w: f64| {
        let x = (b.top[1] + out(1, w)).min(100.0) - (b.top[0] - out(3, w)).max(0.0);
        let y = (b.top[3] + out(2, w)).min(60.0) - (b.top[2] - out(0, w)).max(0.0);
        x * y
    };
    let mut cuts = vec![0.0, 20.0];
    for k in 0..4 {
        if on[k] {
            cuts.push(opened(lean[k], s, section, 0.0).1);
        }
    }
    // where the front blend comes back onto the slab
    if on[0] && out(0, 0.0) > b.top[2] {
        let (mut lo, mut hi) = (0.0, opened(lean[0], s, section, 0.0).1);
        for _ in 0..80 {
            let mid = f64::midpoint(lo, hi);
            if out(0, mid) > b.top[2] {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        cuts.push(lo);
    }
    cuts.sort_by(f64::total_cmp);
    let n = 2000;
    let mut v = 180_000.0;
    for c in cuts.windows(2) {
        let (a, h) = (c[0], c[1] - c[0]);
        let f = |i: i32| {
            let t = f64::from(i) / f64::from(n);
            2.0 * t * h * area(a + h * t * t)
        };
        let sum: f64 = (0..=n)
            .map(|i| match i {
                i if i == 0 || i == n => f(i),
                i if i % 2 == 1 => 4.0 * f(i),
                _ => 2.0 * f(i),
            })
            .sum();
        v -= sum / (3.0 * f64::from(n));
    }
    v
}

/// The rim edges `walls` of `b` blended, each body of `lofted` and `basin`, as it stands and
/// turned and mirrored, in both edge orders: sound, the closed-form volume, and the same
/// area and counts every time. The area and the face, edge and vertex counts.
fn blended_every_way(b: Basin, walls: &[usize], s: f64, sec: Section) -> (f64, [usize; 3]) {
    let want = opened_volume(b, core::array::from_fn(|k| walls.contains(&k)), s, sec);
    let mut first: Option<(f64, [usize; 3])> = None;
    for body in [basin(b), lofted(b, [0.0; 4])] {
        let edges: Vec<EdgeId> = walls.iter().map(|&k| rim(&body, b, k)).collect();
        let back: Vec<EdgeId> = edges.iter().rev().copied().collect();
        for at in [
            body.clone(),
            relations::moved(&body, &relations::turned()).unwrap(),
            relations::moved(&body, &relations::mirrored()).unwrap(),
        ] {
            for edges in [&edges, &back] {
                let got = run(&at, edges.clone(), s, sec).unwrap().done.body;
                sound(&got);
                let (v, a) = measures(&got);
                assert!(
                    (v - want).abs() <= 1e-9 * want,
                    "{walls:?} {s}: {v} != {want}"
                );
                let n = counts(&got);
                let (a0, n0) = *first.get_or_insert((a, n));
                assert!((a - a0).abs() <= 1e-8 * a0, "{walls:?} {s}: {a} != {a0}");
                assert_eq!(n, n0, "{walls:?} {s}");
            }
        }
    }
    first.unwrap()
}

/// The equal-slope basin of the pin's corpus.
const EQUAL: Basin = Basin {
    top: [20.0, 80.0, 1.0, 50.0],
    floor: [30.0, 70.0, 11.0, 40.0],
};

/// Blends wider than the 1 mm front rim around the whole loop, each side sharing a corner
/// with two others and proved apart from the one across: the pin's corpus cases
/// `1080-chamfer-equal-slope-basin-1-mm-rim-loop-2` and `1080-fillet-...-loop-4`, whose area
/// and counts are the pin's (row `PF836`).
#[test]
fn rounds_wider_than_the_rim_meet_at_mirrored_corners() {
    for (s, sec, vol, area) in [
        (
            2.0,
            Section::Chord,
            139_957.660_264_330,
            23_625.998_571_234_6,
        ),
        (
            4.0,
            Section::Circle,
            140_114.735_145_088,
            23_671.171_793_138_6,
        ),
    ] {
        let want = opened_volume(EQUAL, [true; 4], s, sec);
        assert!((want - vol).abs() <= 1e-10 * vol, "{want} != {vol}");
        let (a, n) = blended_every_way(EQUAL, &[0, 1, 2, 3], s, sec);
        assert!((a - area).abs() <= 1e-7 * area, "{a} != {area}");
        assert_eq!(n, [15, 35, 22]);
    }
}

/// The R4 rounds of the equal-slope basin meet their faces tangentially along the contact
/// lines, the front one only its wall (its contact on the top would be past the slab's front,
/// which cuts it in a crease), and each other in four creases: the pin's
/// `equal_slope_basin_loop` (#2947), its points the case's `expected.continuity`.
#[test]
fn rounds_mitred_around_a_rim_are_tangent_along_their_contact_lines() {
    tangent_seams(
        EQUAL,
        &[0, 1, 2, 3],
        4,
        &[
            p(50.0, 2.105_573, 27.788_854),
            p(82.472_136, 27.0, 30.0),
            p(78.894_427, 27.0, 27.788_854),
            p(50.0, 52.472_136, 30.0),
            p(50.0, 48.894_427, 27.788_854),
            p(17.527_864, 27.0, 30.0),
            p(21.105_573, 27.0, 27.788_854),
        ],
    );
}

/// The pin's `sloped_basin_two_edges` and `sloped_basin_four_edges` (#2947): the walls lean
/// differently, and the crease at a corner is in the gap past the walls (row `PF837`).
#[test]
fn rounds_that_fill_an_uneven_corner_are_tangent_along_their_contact_lines() {
    let seams = [
        p(50.0, 2.182_752, 28.754_998),
        p(82.472_136, 27.0, 30.0),
        p(78.894_427, 27.0, 27.788_854),
        p(50.0, 52.472_136, 30.0),
        p(50.0, 48.894_427, 27.788_854),
        p(17.527_864, 27.0, 30.0),
        p(21.105_573, 27.0, 27.788_854),
    ];
    tangent_seams(Basin::rim(1.0), &[0, 1], 1, &seams[..3]);
    tangent_seams(Basin::rim(1.0), &[0, 1, 2, 3], 4, &seams);
}

/// The rim edges `walls` of `b` rounded 4: a tangent edge at each of `points` and no other, and
/// `corners` creases between two rounds.
fn tangent_seams(b: Basin, walls: &[usize], corners: usize, points: &[Point3]) {
    let body = lofted(b, [0.0; 4]);
    let edges = walls.iter().map(|&k| rim(&body, b, k)).collect();
    let got = run(&body, edges, 4.0, Section::Circle).unwrap().done.body;
    // the unit normal at `q` of a round or a flat face, up to its sign
    let normal = |f: FaceId, q: Point3| match got.face(f).unwrap().surface() {
        Surface::Plane(p) => (p.frame().z().as_vec(), false),
        Surface::Cylinder(c) => {
            let (d, z) = (q - c.frame().origin(), c.frame().z().as_vec());
            let out = d - z * d.dot(z);
            (out * (1.0 / out.length()), true)
        }
        s => panic!("{s:?}"),
    };
    let (mut seams, mut creases) = (Vec::new(), 0);
    for e in got.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a collapsed edge");
        };
        let q = curve.point(0.5 * (interval.min() + interval.max()));
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        let [(n, a), (m, b)] = [normal(faces[0], q), normal(faces[1], q)];
        let sin = n.cross(m).length();
        if a && b {
            assert!(sin > 1e-2, "the crease at {q:?} turns {sin}");
            creases += 1;
        } else if (a || b) && sin < 1e-7 {
            seams.push(e.id());
        }
    }
    assert_eq!((seams.len(), creases), (points.len(), corners));
    for &q in points {
        let off = |e: &EdgeId| {
            let e = got.edge(*e).unwrap();
            let (a, b) = (e.start().point(), e.end().point());
            (q - a).cross(b - a).length() / (b - a).length()
        };
        let on = seams.iter().filter(|e| off(e) < 1e-5).count();
        assert_eq!(on, 1, "{q:?}");
    }
}

/// An L-shaped block 5 high, its arm 1.5 wide: a blend of 2 on the arm's inner edge is off the
/// top face, whose far edge, 6.5 away, has one too. The two regions are proved apart and each
/// is taken away alone; the arm's is cut off at the arm's outer side.
#[test]
fn rounds_across_a_wide_face_are_proved_apart() {
    let block = |x: [f64; 2], y: [f64; 2]| prismatoid(rect(x, y, 0.0), rect(x, y, 5.0));
    let (arm, wide) = (
        block([0.0, 10.0], [0.0, 1.5]),
        block([0.0, 4.0], [0.0, 8.0]),
    );
    let body = cx_run(|cx| boolean(&arm, &wide, BooleanOp::Union, cx).unwrap().body);
    let edges: Vec<EdgeId> = [p(7.0, 1.5, 5.0), p(2.0, 8.0, 5.0)]
        .into_iter()
        .map(|q| {
            body.edges()
                .find(|e| (e.start().point().midpoint(e.end().point()) - q).length() < 1e-9)
                .unwrap()
                .id()
        })
        .collect();
    let back: Vec<EdgeId> = edges.iter().rev().copied().collect();
    let pi = core::f64::consts::PI;
    // the section, and its last 0.5 past the arm's outer side
    let tail = 1.0 - (0.25 * 3.75_f64.sqrt() + 2.0 * scx_num::fmath::asin(0.25));
    for (sec, section, past) in [
        (Section::Chord, 2.0, 0.125),
        (Section::Circle, 4.0 - pi, tail),
    ] {
        let want = 5.0 * (15.0 + 26.0) - 6.0 * (section - past) - 4.0 * section;
        for at in [
            body.clone(),
            relations::moved(&body, &relations::turned()).unwrap(),
            relations::moved(&body, &relations::mirrored()).unwrap(),
        ] {
            for edges in [&edges, &back] {
                let got = run(&at, edges.clone(), 2.0, sec).unwrap().done.body;
                sound(&got);
                let v = measures(&got).0;
                assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
            }
        }
    }
}

/// A 10 x 1.5 x 5 block, its four top edges blended at 2: the long sides' rounds mirror the
/// short sides' at every corner, and overlap each other over the top. The four take the
/// top whole, so the refusal names its depth, 0.75 less the fit margin (the pin's #2401
/// `polygon_fit`, decided before the corners).
#[test]
fn rounds_mirrored_at_their_corners_that_overlap_across_are_refused() {
    let ring = |z| rect([0.0, 10.0], [0.0, 1.5], z);
    let body = prismatoid(ring(0.0), ring(5.0));
    let top = |q: Point3| {
        body.edges()
            .find(|e| (e.start().point().midpoint(e.end().point()) - q).length() < 1e-9)
            .unwrap()
            .id()
    };
    let edges = vec![
        top(p(5.0, 0.0, 5.0)),
        top(p(10.0, 0.75, 5.0)),
        top(p(5.0, 1.5, 5.0)),
        top(p(0.0, 0.75, 5.0)),
    ];
    for sec in [Section::Chord, Section::Circle] {
        let err = run(&body, edges.clone(), 2.0, sec).unwrap_err();
        let InsertError::TooLarge { fits, .. } = err else {
            panic!("{err:?}");
        };
        let margin = 1000.0 * body.resolution().zone().mm();
        assert!((fits - (0.75 - margin)).abs() <= 1e-9, "{fits}");
    }
}

/// Far from the origin a rounding puts a net's own side off the plane beside it, and the two
/// cross partway along it: traced there, the line between them ended short of its end, and the
/// rim was refused (row PF838). It is kept, so the rim is blended as it is in place. The round is asked to
/// roll past the rim, which this trim is for (by default it keeps the rim, row `PF9311`).
#[test]
fn a_rim_between_nurbs_walls_is_blended_far_from_the_origin() {
    let b = Basin::rim(1.0);
    for (s, sec, want) in [
        (1.0, Section::Chord, [12, 28, 18]),
        (3.0, Section::Chord, [12, 30, 20]),
        (4.0, Section::Circle, [12, 30, 20]),
    ] {
        let volume = opened_volume(b, [true, false, false, false], s, sec);
        for body in [basin(b), lofted(b, [0.0; 4])] {
            let e = rim(&body, b, 0);
            for d in [1e4, 1e5, 1e6] {
                let mut m = relations::turned();
                m.affine = Affine::translation(Vec3::new(d, -d, d)) * m.affine;
                let at = relations::moved(&body, &m).unwrap();
                let law = if sec == Section::Circle {
                    EdgeOverflow::RollPast
                } else {
                    EdgeOverflow::default()
                };
                let g = run_with(&at, vec![e], s, sec, law)
                    .unwrap_or_else(|e| panic!("{s} {sec:?} at {d:e}: {e:?}"))
                    .done
                    .body;
                sound(&g);
                assert_eq!(counts(&g), want, "{s} {sec:?} at {d:e}");
                let got = measures(&g).0;
                assert!(
                    (got - volume).abs() <= 1e-9 * volume,
                    "{s} {sec:?} at {d:e}: {got} against {volume}"
                );
            }
        }
    }
}

/// Walls that lean differently at the corners (row `PF837`): the pin's corpus cases
/// `1080-fillet-sloped-basin-1-mm-rim-r4-2-edges`, `...-4-edges` and
/// `5835-chamfer-sloped-basin-1-mm-rim-2-two-edges`, whose area and counts are the pin's.
#[test]
fn rounds_wider_than_the_rim_fill_the_gap_at_uneven_corners() {
    for (walls, s, sec, vol, area, n) in [
        (
            &[0, 1][..],
            2.0,
            Section::Chord,
            144_372.054_184_239,
            23_423.253_564_064_4,
            [13, 33, 22],
        ),
        (
            &[0, 1],
            4.0,
            Section::Circle,
            144_461.196_347_891,
            23_461.035_875_239_5,
            [13, 33, 22],
        ),
        (
            &[0, 1, 2, 3],
            4.0,
            Section::Circle,
            144_347.325_817_682,
            23_405.938_729_244_6,
            [15, 37, 24],
        ),
    ] {
        let b = Basin::rim(1.0);
        let want = opened_volume(b, core::array::from_fn(|k| walls.contains(&k)), s, sec);
        assert!((want - vol).abs() <= 1e-10 * vol, "{want} != {vol}");
        let (a, got) = blended_every_way(b, walls, s, sec);
        assert!((a - area).abs() <= 1e-7 * area, "{a} != {area}");
        assert_eq!(got, n);
    }
}

/// The pin's corpus case `1080-fillet-sloped-basin-1-mm-rim-r4` under both settings (row `PF9311`): the 1 mm
/// rim's front edge is kept by default, though the basin's wall narrows between its neighbours, and
/// asked to roll past the round is the case's own body, the pin's. The kept ball is tangent to the
/// front wall and passes through `y = 0`, `z = 30`; its section is integrated over the length `30 + z`
/// between the end walls (`t_fillets.rs` `TRUTHS`).
#[test]
fn a_lone_round_wider_than_the_rim_keeps_it_unless_asked_to_roll_past() {
    let b = Basin::rim(1.0);
    for (nets, body) in [(false, basin(b)), (true, lofted(b, [0.0; 4]))] {
        for (law, want) in [
            (EdgeOverflow::KeepEdges, 144_516.393_592_123),
            (EdgeOverflow::RollPast, 144_511.514_675_570_4),
        ] {
            let e = vec![rim(&body, b, 0)];
            let got = run_with(&body, e.clone(), 4.0, Section::Circle, law).unwrap();
            sound(&got.done.body);
            let v = measures(&got.done.body).0;
            assert!((v - want).abs() <= 1e-10 * want, "{law:?}: {v} != {want}");
            // and turned, in place and far out (the kept rim on nets to a metre: the next test)
            let far: &[f64] = if nets && law == EdgeOverflow::KeepEdges {
                &[0.0, 1e2, 1e3]
            } else {
                &[0.0, 1e4, 1e5, 1e6]
            };
            for &d in far {
                let mut m = relations::turned();
                m.affine = Affine::translation(Vec3::new(d, -d, d)) * m.affine;
                let at = relations::moved(&body, &m).unwrap();
                let far = run_with(&at, e.clone(), 4.0, Section::Circle, law)
                    .unwrap_or_else(|e| panic!("{law:?} at {d:e}: {e:?}"));
                sound(&far.done.body);
                let v = measures(&far.done.body).0;
                assert!(
                    (v - want).abs() <= 1e-9 * want,
                    "{law:?} at {d:e}: {v} != {want}"
                );
            }
        }
    }
}

/// Controls for row `PF9811`: that rim kept on nets, turned and 1e4 or 1e5 out, is refused by name. The Boolean does not
/// find the walls' nets on the planes the round is built on. It is not rolled past there instead: the
/// shape does not depend on where the part stands. Once `PF9811` is cured both take the kept volume of
/// [`a_lone_round_wider_than_the_rim_keeps_it_unless_asked_to_roll_past`], and move there.
#[test]
fn pf9811_a_rim_kept_on_nets_far_out_is_refused_and_not_rolled_past() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0; 4]);
    for d in [1e4, 1e5] {
        let mut m = relations::turned();
        m.affine = Affine::translation(Vec3::new(d, -d, d)) * m.affine;
        let at = relations::moved(&body, &m).unwrap();
        let e = vec![rim(&body, b, 0)];
        let got = run_with(&at, e, 4.0, Section::Circle, EdgeOverflow::KeepEdges);
        match got {
            Err(InsertError::KeptEdge { .. }) => {}
            Err(e) => panic!("at {d:e}: refused as {e:?}"),
            Ok(g) => panic!("at {d:e}: built, {}", measures(&g.done.body).0),
        }
    }
}

/// Rounds that fit the rim at unequal corners (`1080-fillet-sloped-basin-1-mm-rim-r0-5-4-edges`)
/// are blended a million millimetres out as in place (row `PF837`): their rails leave past the
/// planar end face, so they run out there (row `BL23`) and the crease trim does not fill the
/// gap, in place or far (row `PF985`).
#[test]
fn rounds_that_fit_the_rim_at_uneven_corners_hold_far_from_the_origin() {
    let b = Basin::rim(1.0);
    let volume = opened_volume(b, [true; 4], 0.5, Section::Circle);
    for body in [basin(b), lofted(b, [0.0; 4])] {
        let es: Vec<_> = (0..4).map(|k| rim(&body, b, k)).collect();
        for d in [0.0, 1e6] {
            let mut m = relations::turned();
            m.affine = Affine::translation(Vec3::new(d, -d, d)) * m.affine;
            let at = relations::moved(&body, &m).unwrap();
            let g = run(&at, es.clone(), 0.5, Section::Circle)
                .unwrap_or_else(|e| panic!("at {d:e}: {e:?}"))
                .done
                .body;
            sound(&g);
            assert_eq!(counts(&g), [15, 34, 22], "at {d:e}");
            let got = measures(&g).0;
            assert!(
                (got - volume).abs() <= 1e-9 * volume,
                "at {d:e}: {got} against {volume}"
            );
        }
    }
}

/// Rounds of 4 wider than the rim at the uneven corners
/// (`1080-fillet-sloped-basin-1-mm-rim-r4-2-edges` and `...-4-edges`) are blended 1e5 and 1e6
/// mm out as in place, with the pin's counts (row `PF839`). Far out, rounding leans a round's
/// cylinder 1e-11 against the wall it rests on; the gap's Boolean read that as two lines
/// 2e-5 apart, not one tangent line, and refused the pair (`SsiPair` Uncertified at 1e6,
/// a loose section at 1e5).
#[test]
fn rounds_wider_than_the_rim_fill_the_gap_far_from_the_origin() {
    let b = Basin::rim(1.0);
    for (walls, n) in [(&[0, 1][..], [13, 33, 22]), (&[0, 1, 2, 3], [15, 37, 24])] {
        let on = core::array::from_fn(|k| walls.contains(&k));
        let volume = opened_volume(b, on, 4.0, Section::Circle);
        for body in [basin(b), lofted(b, [0.0; 4])] {
            let es: Vec<_> = walls.iter().map(|&k| rim(&body, b, k)).collect();
            for d in [1e5, 1e6] {
                let mut m = relations::turned();
                m.affine = Affine::translation(Vec3::new(d, -d, d)) * m.affine;
                let at = relations::moved(&body, &m).unwrap();
                let g = run(&at, es.clone(), 4.0, Section::Circle)
                    .unwrap_or_else(|e| panic!("{walls:?} at {d:e}: {e:?}"))
                    .done
                    .body;
                sound(&g);
                assert_eq!(counts(&g), n, "{walls:?} at {d:e}");
                let got = measures(&g).0;
                assert!(
                    (got - volume).abs() <= 1e-9 * volume,
                    "{walls:?} at {d:e}: {got} against {volume}"
                );
            }
        }
    }
}

/// The same rounds run out at the uneven corners by a route decided before anything is built
/// (row `PF1204`, `insert.rs` `runs_out_first`, which replaced scx's re-plan after a refused
/// first pass): nothing is tried twice, so neither the result nor its report owes
/// `Owed::ScxRetry`, and the rounds are the run-out's (the far-from-origin test's volumes).
#[test]
fn rounds_run_out_at_uneven_corners_decided_up_front_owe_no_retry() {
    use scx_brep::op::{WarningKind, sampled_warnings};
    use scx_num::cert::Owed;
    let retried = WarningKind::Sampled {
        owed: Owed::ScxRetry,
    };
    let b = Basin::rim(1.0);
    let body = basin(b);
    let es: Vec<_> = (0..4).map(|k| rim(&body, b, k)).collect();
    let done = run(&body, es, 0.5, Section::Circle).unwrap().done;
    assert!(
        !done.report.warnings.iter().any(|w| w.kind == retried),
        "{:?}",
        done.report.warnings
    );
    assert!(sampled_warnings(&done.body).is_empty());
    sound(&done.body);
}

/// The opening of a skewed basin: its corners at the top, counter-clockwise from the front
/// left, and each wall's lean inwards (front, right, back, left).
const SKEWED: ([[f64; 2]; 4], [f64; 4]) = (
    [[30.0, 1.0], [90.0, 1.0], [66.2, 21.0], [13.2, 21.0]],
    [0.6, 0.3, 0.4, 0.5],
);

/// The depth of the skewed basin.
const DEEP: f64 = 8.0;

/// The skewed basin's opening with each side moved outwards by `out`, kept on the slab.
fn skewed(out: [f64; 4]) -> Vec<[f64; 2]> {
    let mut poly = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 60.0], [0.0, 60.0]];
    for k in 0..4 {
        let (a, b) = (SKEWED.0[k], SKEWED.0[(k + 1) % 4]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l = scx_num::fmath::hypot(dx, dy);
        let inside = |q: [f64; 2]| ((q[1] - a[1]) * dx - (q[0] - a[0]) * dy) / l + out[k];
        let mut next = Vec::new();
        for i in 0..poly.len() {
            let (q, r) = (poly[i], poly[(i + 1) % poly.len()]);
            let (u, w) = (inside(q), inside(r));
            if u >= 0.0 {
                next.push(q);
            }
            if (u >= 0.0) != (w >= 0.0) {
                let t = u / (u - w);
                next.push([q[0] + (r[0] - q[0]) * t, q[1] + (r[1] - q[1]) * t]);
            }
        }
        poly = next;
    }
    poly
}

/// Corners of 40 and 130 degrees, the walls leaning differently at both: the rounds' prisms
/// meet farther from an acute corner than from a square one. The volume is the slab's less the
/// area of the opening integrated over the depth, each side moved out by its own blend.
#[test]
fn rounds_fill_the_gap_at_acute_and_obtuse_uneven_corners() {
    let ring = |w: f64| -> [Point3; 4] {
        let poly = skewed(SKEWED.1.map(|m| -m * w));
        // the corner nearest each of the top's
        SKEWED.0.map(|c| {
            let far = |q: &[f64; 2]| scx_num::fmath::hypot(q[0] - c[0], q[1] - c[1]);
            let q = poly
                .iter()
                .min_by(|a, b| far(a).total_cmp(&far(b)))
                .unwrap();
            p(q[0], q[1], 30.0 - w)
        })
    };
    let slab = prismatoid(
        rect([0.0, 100.0], [0.0, 60.0], 0.0),
        rect([0.0, 100.0], [0.0, 60.0], 30.0),
    );
    let tool = prismatoid(ring(DEEP), ring(-0.5));
    let body = cx_run(|cx| boolean(&slab, &tool, BooleanOp::Subtract, cx).unwrap().body);
    let edge = |k: usize| {
        let (a, b) = (SKEWED.0[k], SKEWED.0[(k + 1) % 4]);
        edge_at(&body, p(0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 30.0))
    };
    for (walls, s, sec) in [
        (&[0, 1][..], 2.0, Section::Chord),
        (&[0, 1], 3.0, Section::Circle),
        (&[0, 3], 2.0, Section::Chord),
        (&[0, 3], 3.0, Section::Circle),
        (&[0, 1, 3], 2.0, Section::Chord),
        (&[0, 1, 3], 3.0, Section::Circle),
    ] {
        let out = |w: f64| -> [f64; 4] {
            core::array::from_fn(|k| {
                let m = SKEWED.1[k];
                if walls.contains(&k) {
                    opened(m, s, sec, w).0
                } else {
                    -m * w
                }
            })
        };
        let area = |w: f64| {
            let q = skewed(out(w));
            let n = q.len();
            let twice = |i: usize| q[i][0] * q[(i + 1) % n][1] - q[(i + 1) % n][0] * q[i][1];
            0.5 * (0..n).map(twice).sum::<f64>()
        };
        let mut cuts = vec![0.0, DEEP];
        cuts.extend(walls.iter().map(|&k| opened(SKEWED.1[k], s, sec, 0.0).1));
        // where the front blend comes back onto the slab
        let (mut lo, mut hi) = (0.0, opened(SKEWED.1[0], s, sec, 0.0).1);
        for _ in 0..80 {
            let mid = f64::midpoint(lo, hi);
            if out(mid)[0] > 1.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        cuts.push(lo);
        cuts.sort_by(f64::total_cmp);
        let n = 4000;
        let mut want = 180_000.0;
        for c in cuts.windows(2) {
            let (a, h) = (c[0], c[1] - c[0]);
            // in the square root of the depth: a round starts tangent to the top
            let f = |i: i32| {
                let t = f64::from(i) / f64::from(n);
                2.0 * t * h * area(a + h * t * t)
            };
            let w = |i: i32| match i {
                i if i == 0 || i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            want -= (0..=n).map(|i| w(i) * f(i)).sum::<f64>() / (3.0 * f64::from(n));
        }
        let edges: Vec<EdgeId> = walls.iter().map(|&k| edge(k)).collect();
        let back: Vec<EdgeId> = edges.iter().rev().copied().collect();
        for at in [
            body.clone(),
            relations::moved(&body, &relations::turned()).unwrap(),
            relations::moved(&body, &relations::mirrored()).unwrap(),
        ] {
            for edges in [&edges, &back] {
                let got = run(&at, edges.clone(), s, sec)
                    .unwrap_or_else(|e| panic!("{walls:?} {s} {sec:?}: {e:?}"))
                    .done
                    .body;
                sound(&got);
                let v = measures(&got).0;
                assert!(
                    (v - want).abs() <= 1e-8 * want,
                    "{walls:?} {s} {sec:?}: {v} against {want}"
                );
            }
        }
    }
}

/// At a corner of unequal walls the crossing of a round and a chamfer is in no plane: refused,
/// in either order. The round 4 is wider than its wall, so it goes first (row `PF1271`), and the
/// chamfer, mitred to it at the top face's concave corner, goes first with it (row `PF1438`, the
/// pin's coupled pairs): the two go together and the corner refuses. Two rounds of unequal radii
/// there are built ([`unequal_rounds_at_an_uneven_corner_cross_as_the_pin_builds`]).
#[test]
fn a_round_and_a_chamfer_at_an_uneven_corner_are_refused() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0; 4]);
    let mm = Length::from_mm;
    let round = |k: usize, r: f64| BlendAsk {
        edges: vec![rim(&body, b, k)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let chamfer = |k: usize, d: f64| BlendAsk {
        edges: vec![rim(&body, b, k)],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    // the rims go together (rows PF1271, PF1438): Section for the round and the chamfer
    for asks in [
        [round(0, 4.0), chamfer(1, 2.0)],
        [chamfer(1, 2.0), round(0, 4.0)],
    ] {
        let got = cx_run(|cx| blend(&body, &asks, cx)).map(|_| ());
        assert!(
            matches!(got, Err(InsertError::ViaSetback { .. })),
            "{got:?}"
        );
    }
}

/// Row `PF1438`'s rest (the pin's crease trim at an uneven corner, its corpus body `b12` of
/// `1080-fillet-sloped-basin-1-mm-rim-r4-2-edges`): the front rim rounded 4, wider than its 1 mm
/// strip, and the right rim rounded 3 meet at the top face's concave corner, where no plane
/// mirrors one round onto the other. The two sheets meet along their crossing curve, the front
/// round creased on the slab's front face, with no corner patch: the pin's body, 50.271551536
/// off with 13 faces (the slab's 6, the 4 walls, the floor and the two rounds), and with the
/// radii swapped 62.879804016 off, read on the pin at 303f928276. The same on plane walls and
/// on the walls written as NURBS patches (each proved its plane), in either order of the asks.
#[test]
fn unequal_rounds_at_an_uneven_corner_cross_as_the_pin_builds() {
    let b = Basin::rim(1.0);
    for body in [basin(b), lofted(b, [0.0; 4])] {
        let v0 = measures(&body).0;
        let round = |k: usize, r: f64| BlendAsk {
            edges: vec![rim(&body, b, k)],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        for ([front, right], pin) in [([4.0, 3.0], 50.271_551_536), ([3.0, 4.0], 62.879_804_016)] {
            for asks in [
                [round(0, front), round(1, right)],
                [round(1, right), round(0, front)],
            ] {
                let got = cx_run(|cx| blend(&body, &asks, cx))
                    .unwrap_or_else(|e| panic!("{front} {right}: {e:?}"));
                let out = &got.done.body;
                sound_owing(out, &[Owed::NurbsEdgeFoot]);
                let off = v0 - measures(out).0;
                assert!(
                    (off - pin).abs() <= 1e-8 * pin,
                    "{front} {right}: {off} against {pin}"
                );
                assert_eq!(out.faces().count(), 13, "{front} {right}");
                // one made face per round, each its edge's
                let mut edges: Vec<EdgeId> =
                    got.made.iter().map(scx_blend::MadeFace::edge).collect();
                edges.sort_unstable();
                let mut want = vec![rim(&body, b, 0), rim(&body, b, 1)];
                want.sort_unstable();
                assert_eq!(edges, want, "{front} {right}");
            }
        }
    }
}

/// Row `PF1438` (the pin's coupled pairs, the fork's mitred pairs `9ba2b12`): the front rim
/// rounded 4, wider than its 1 mm wall, and the right rim rounded 4 asked apart are mitred at the
/// top face's concave corner, so the right round goes first with the front one: the two are one
/// pass, the body of the two edges asked as one (the corpus case
/// `1080-fillet-sloped-basin-1-mm-rim-r4-2-edges`, built and truth-checked; the pin's 72.1370
/// off, either way). Before, the right rim went second and was refused as meeting the front.
#[test]
fn rims_asked_apart_and_mitred_at_a_corner_go_first_together() {
    let b = Basin::rim(1.0);
    let body = lofted(b, [0.0; 4]);
    let round = |edges: Vec<EdgeId>| BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    };
    let (front, right) = (rim(&body, b, 0), rim(&body, b, 1));
    let v0 = measures(&body).0;
    let one = cx_run(|cx| blend(&body, &[round(vec![front, right])], cx)).unwrap();
    let want = measures(&one.done.body).0;
    for asks in [
        [round(vec![front]), round(vec![right])],
        [round(vec![right]), round(vec![front])],
    ] {
        let got = cx_run(|cx| blend(&body, &asks, cx)).unwrap();
        let out = &got.done.body;
        sound(out);
        let v = measures(out).0;
        assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
        assert!(((v0 - v) - 72.1370).abs() < 1e-4, "{}", v0 - v);
        assert_eq!(out.faces().count(), one.done.body.faces().count());
    }
}
