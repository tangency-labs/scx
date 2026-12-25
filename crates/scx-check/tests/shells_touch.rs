// Written for solidcorex. Apache-2.0.
//! Shells that touch (PF1120): a void that meets its solid's skin at a point or along a curve,
//! with no vertex or edge of the two shells shared there, is [`Finding::ShellsTouch`] under
//! [`Scope::Full`]. The recipe is the testkit cavity (the box `[0, 3]^3`, the void `[1, 2]^3`)
//! with its void turned and moved until a corner or an edge of it lies on the box's top face,
//! inside it.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord,
    LoopRecord, RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, Scope, Undecided, faces_touch_pairs};
use scx_curve::{Circle, Curve, Line, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Plane, Surface, UvMap};
use scx_testkit::bodies::{Kind, generate};

fn found(b: &Brep, scope: Scope) -> Findings {
    found_by(b, scope, Proofs::Prove)
}

/// [`found`] under the proof mode `proofs`.
fn found_by(b: &Brep, scope: Scope, proofs: Proofs) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

/// The cavity with its void moved by `map`, and the void's faces.
fn moved_void(
    map: impl Fn(&BTreeSet<VertexId>, &[(VertexId, Point3)]) -> Affine,
) -> (Brep, BTreeSet<FaceId>) {
    let mut d = generate(Kind::Cavity, 0, 1).unwrap().draft;
    let points: Vec<(VertexId, Point3)> = d.vertices().map(|v| (v.id(), v.point())).collect();
    let inside = |p: Point3| [p.x, p.y, p.z].iter().all(|&c| c > 0.25 && c < 2.75);
    let inner_v: BTreeSet<VertexId> = points
        .iter()
        .filter(|(_, p)| inside(*p))
        .map(|(v, _)| *v)
        .collect();
    assert_eq!(inner_v.len(), 8);
    let inner_e: BTreeSet<EdgeId> = d
        .edges()
        .filter(|e| e.ends().iter().all(|v| inner_v.contains(v)))
        .map(|e| e.id())
        .collect();
    let inner_f: BTreeSet<FaceId> = d
        .faces()
        .filter(|f| {
            f.record()
                .loops
                .iter()
                .all(|lp| lp.uses.iter().all(|u| inner_e.contains(&u.edge)))
        })
        .map(|f| f.id())
        .collect();
    assert_eq!(inner_f.len(), 6);
    let map = map(&inner_v, &points);
    for (v, p) in &points {
        if inner_v.contains(v) {
            d.vertex_mut(*v).unwrap().point = map.apply(*p);
        }
    }
    for e in &inner_e {
        let g = d.edge_mut(*e).unwrap();
        let EdgeShape::Curve { curve, .. } = &mut g.shape else {
            panic!("a cavity's edge is a curve");
        };
        let (moved, shift) = curve.transformed(&map).unwrap();
        assert_eq!(shift, ParamShift::NONE);
        *curve = moved;
    }
    for f in &inner_f {
        let rec = d.face_mut(*f).unwrap();
        let (moved, uv) = rec.surface.transformed(&map).unwrap();
        assert_eq!(uv, UvMap::IDENTITY);
        rec.surface = moved;
    }
    let b = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (b, inner_f)
}

/// `turn` about the void's centre, then up until its highest point is at `top`.
fn raised(turn: Affine, top: f64) -> (Brep, BTreeSet<FaceId>) {
    moved_void(|inner, points| {
        let high = inner
            .iter()
            .map(|v| turn.apply(points.iter().find(|(w, _)| w == v).unwrap().1).z)
            .fold(f64::NEG_INFINITY, f64::max);
        Affine::translation(Vec3::new(0.0, 0.0, top - high)) * turn
    })
}

fn centre() -> Point3 {
    Point3::new(1.5, 1.5, 1.5)
}

/// A corner up: the void's diagonal (1, 1, 1) turned onto z.
fn corner_up() -> Affine {
    let axis = Vec3::new(1.0, -1.0, 0.0);
    let angle = scx_num::fmath::acos(1.0 / 3.0f64.sqrt());
    Affine::rotation(centre(), axis, angle).unwrap()
}

/// An edge up: turned 45 degrees about x.
fn edge_up() -> Affine {
    Affine::rotation(
        centre(),
        Vec3::new(1.0, 0.0, 0.0),
        core::f64::consts::FRAC_PI_4,
    )
    .unwrap()
}

/// The touches found under [`Scope::Full`]: each pair (lower id first) with its witness.
fn touches(f: &Findings) -> Vec<(FaceId, FaceId, Point3)> {
    f.list
        .iter()
        .filter_map(|x| match x {
            Finding::ShellsTouch { a, b, witness, .. } => Some((*a, *b, *witness)),
            _ => None,
        })
        .collect()
}

/// The box's top face (z = 3).
fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| f.bounding_box().unwrap().min().z > 2.99)
        .unwrap()
        .id()
}

#[test]
fn a_void_corner_on_the_skin_touches_it_at_a_point() {
    // The corner at (1.5, 1.5, 3), inside the top face, on it and 1e-7 below (within the
    // allowance): the top meets the corner's three faces there and nowhere else.
    for at in [3.0, 3.0 - 1e-7] {
        let (b, void) = raised(corner_up(), at);
        let f = found(&b, Scope::Full);
        let t = top(&b);
        let got = touches(&f);
        assert_eq!(got.len(), 3, "{:?} {:?}", f.list, f.undecided);
        assert_eq!(f.list.len(), 3, "{:?}", f.list);
        assert!(f.undecided.is_empty(), "{:?}", f.undecided);
        for (a, c, w) in got {
            assert!(a == t || c == t, "{a:?} {c:?}");
            assert!(void.contains(&if a == t { c } else { a }));
            assert!((w - Point3::new(1.5, 1.5, 3.0)).length() < 1e-6, "{w:?}");
        }
        for scope in [Scope::Import, Scope::Stitched] {
            assert!(found(&b, scope).is_clean(), "{scope:?}");
        }
    }
}

#[test]
fn a_void_edge_on_the_skin_touches_it_along_a_line() {
    // The edge y = 1.5, z = 3 for x in [1, 2]: the top meets the void's two faces along it
    // and its two end faces at its ends.
    let (b, void) = raised(edge_up(), 3.0);
    let f = found(&b, Scope::Full);
    let t = top(&b);
    let got = touches(&f);
    assert_eq!(got.len(), 4, "{:?} {:?}", f.list, f.undecided);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    for (a, c, w) in got {
        assert!(a == t || c == t, "{a:?} {c:?}");
        assert!(void.contains(&if a == t { c } else { a }));
        assert!(
            (w.y - 1.5).abs() < 1e-6 && (w.z - 3.0).abs() < 1e-6,
            "{w:?}"
        );
        assert!((1.0 - 1e-6..=2.0 + 1e-6).contains(&w.x), "{w:?}");
    }
}

#[test]
fn a_void_past_the_allowance_from_the_skin_is_clean_and_one_through_it_crosses() {
    // 3e-5 below (three allowances) and 0.1 below: clean. 1e-4 through: the crossings,
    // not touches.
    for turn in [corner_up(), edge_up()] {
        for at in [3.0 - 3e-5, 2.9] {
            let f = found(&raised(turn, at).0, Scope::Full);
            assert!(f.is_clean(), "{at}: {:?} {:?}", f.list, f.undecided);
        }
        let f = found(&raised(turn, 3.0 + 1e-4).0, Scope::Full);
        assert!(!f.list.is_empty());
        assert!(
            f.list
                .iter()
                .all(|x| matches!(x, Finding::FacesCross { .. })),
            "{:?}",
            f.list
        );
    }
}

#[test]
fn the_unmoved_cavity_is_clean() {
    let (b, _) = moved_void(|_, _| Affine::IDENTITY);
    assert!(found(&b, Scope::Full).is_clean());
}

#[test]
fn checking_a_nurbs_void_still_finds_contacts_on_its_rim() {
    for (turn, count) in [(edge_up(), 4), (corner_up(), 3)] {
        let (body, void) = raised(turn, 3.);
        let mut draft = body.clone().into_draft();
        for id in &void {
            let face = body.face(*id).unwrap();
            let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
            draft.face_mut(*id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        }
        let b = draft
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        let f = found(&b, Scope::Full);
        let contacts = |f: &Findings| {
            touches(f)
                .into_iter()
                .map(|(a, b, _)| (a, b))
                .collect::<BTreeSet<_>>()
        };
        let expected = contacts(&found(&body, Scope::Full));
        assert_eq!(expected.len(), count);
        assert!(f.undecided.is_empty(), "{:?}", f.undecided);
        assert_eq!(f.list.len(), count);
        assert_eq!(contacts(&f), expected);
    }
}

/// `body` with the surfaces of `faces` as nets.
fn as_nets(body: &Brep, faces: &BTreeSet<FaceId>) -> Brep {
    let mut draft = body.clone().into_draft();
    for id in faces {
        let face = body.face(*id).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(*id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// `body` as it is, with its void, its skin and every face as nets.
fn twins(body: &Brep, void: &BTreeSet<FaceId>) -> [Brep; 4] {
    let all: BTreeSet<FaceId> = body.faces().map(|f| f.id()).collect();
    let skin = &all - void;
    [&BTreeSet::new(), void, &skin, &all].map(|f| as_nets(body, f))
}

/// Rows of a void turned with its corner or edge up, how far under the skin that is, and how many of
/// its faces touch the skin: the three at the corner, or the edge's own two and the two at its
/// ends, each that far from the skin at its nearest. The allowance is `1e-5`.
fn depths() -> Vec<(Affine, f64, usize)> {
    let of = |turn: Affine, n: usize| {
        [(1e-7, n), (5e-6, n), (9.9e-6, n), (1.01e-5, 0), (3e-5, 0)].map(|(d, n)| (turn, d, n))
    };
    // 0.01 rad from level its surface crosses the skin's 5e-4 off, but its high edge is as near.
    let tilt = Affine::rotation(centre(), Vec3::new(1.0, 0.0, 0.0), 0.01).unwrap();
    [of(corner_up(), 3), of(edge_up(), 4), of(tilt, 4)].concat()
}

/// Row PF6757: a void's corner or edge a hair inside the skin touches it on nets as on planes,
/// though its nets end short of where their surfaces would cross the skin.
#[test]
fn a_void_a_hair_inside_the_skin_touches_it_on_any_surface() {
    for (turn, below, want) in depths() {
        let (body, void) = raised(turn, 3.0 - below);
        for (k, b) in twins(&body, &void).iter().enumerate() {
            let f = found(b, Scope::Full);
            let (skin, got) = (top(b), touches(&f));
            let at = format!("{want} faces, {below} below, twin {k}");
            assert!(f.undecided.is_empty(), "{at}: {:?}", f.undecided);
            assert_eq!(f.list.len(), want, "{at}: {:?}", f.list);
            assert_eq!(got.len(), want, "{at}: {:?}", f.list);
            for (x, y, p) in got {
                assert!(x == skin && void.contains(&y), "{at}: {x:?} {y:?}");
                assert!((p.z - 3.0).abs() <= 1e-5, "{at}: {p:?}");
            }
        }
    }
}

/// The box `[0, 3]^3` and in it a tetrahedral void from the box's own corner `(0, 0, 3)`: to
/// `(2, 2, 3 - drop)` and to two points well inside. The two shells share that corner. The box's
/// faces as NURBS where `nets[0]`, the void's where `nets[1]`. Returns the body, the box's top
/// face and the void's: the two along the edge to the far point, the one leaving the far point
/// alone, and the one opposite the shared corner.
fn void_from_a_corner(drop: f64, nets: [bool; 2]) -> (Brep, FaceId, [FaceId; 4]) {
    void_from_near_a_corner(drop, 1.5, 0.0, nets)
}

/// [`void_from_a_corner`] with its two inner points `low` under the skin, and its three edges from
/// the shared corner starting `above` over it, within what the corner's place may be off by.
fn void_from_near_a_corner(
    drop: f64,
    low: f64,
    above: f64,
    nets: [bool; 2],
) -> (Brep, FaceId, [FaceId; 4]) {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let hollow = d.add_region(false).unwrap();
    let wall = d.add_shell(ShellRecord::new(solid)).unwrap();
    let lining = d.add_shell(ShellRecord::new(solid)).unwrap();
    let void = d.add_shell(ShellRecord::new(hollow)).unwrap();
    let mut pts: Vec<Point3> = (0..8)
        .map(|i| {
            let at = |bit: i32| 3.0 * f64::from(i >> bit & 1);
            Point3::new(at(0), at(1), at(2))
        })
        .collect();
    pts.extend([
        Point3::new(2.0, 2.0, 3.0 - drop),
        Point3::new(1.5, 0.5, 3.0 - low),
        Point3::new(0.5, 1.5, 3.0 - low),
    ]);
    // Where the void's edges start, past the box's own points.
    let start = pts[4] + Vec3::new(0.0, 0.0, above);
    let v: Vec<VertexId> = pts
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let mut edges: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    let mut face = |ring: &[usize], sides: [ShellId; 2]| {
        let mut uses = Vec::new();
        let mut pts = pts.clone();
        if ring.iter().any(|&i| i > 7) {
            pts[4] = start;
        }
        for (i, &a) in ring.iter().enumerate() {
            let b = ring[(i + 1) % ring.len()];
            let (lo, hi) = (a.min(b), a.max(b));
            let e = *edges.entry((lo, hi)).or_insert_with(|| {
                let curve = Curve::Line(Line::new(pts[lo], pts[hi] - pts[lo]).unwrap());
                let interval = Extent1d::new(0.0, 1.0).unwrap();
                let shape = EdgeShape::Curve { curve, interval };
                d.add_edge(EdgeGeom::new(shape, [v[lo], v[hi]])).unwrap()
            });
            uses.push((
                e,
                if a < b {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            ));
        }
        let (p, q, r) = (pts[ring[0]], pts[ring[1]], pts[ring[2]]);
        let plane = Frame::new(p, (q - p).cross(r - p), q - p).unwrap();
        let plane = Surface::Plane(Plane::new(plane));
        let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, sides, loops)).unwrap()
    };
    let skin = [
        [4, 5, 7, 6],
        [0, 2, 3, 1],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ]
    .map(|ring| face(&ring, [outside, wall]));
    // Each ring counter-clockwise from outside the void.
    let inner = [[4, 9, 8], [4, 8, 10], [4, 10, 9], [8, 9, 10]].map(|r| face(&r, [lining, void]));
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let mut d = b.clone().into_draft();
    for (ids, _) in [(&skin[..], nets[0]), (&inner[..], nets[1])]
        .iter()
        .filter(|x| x.1)
    {
        for &id in *ids {
            let f = b.face(id).unwrap();
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            d.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        }
    }
    (
        d.finish(&doc).map_err(|u| u.cause).unwrap().0,
        skin[0],
        inner,
    )
}

/// Row PF6386: the void's edge from the shared corner lies in the box's top face along its whole
/// length, so its two faces touch the top
/// along it and the face opposite the corner touches the
/// top at the edge's far end; the void's other face meets the top at the shared corner alone, no
/// touch. The same on planes and on nets. The strips cut beside a shared vertex lost the two
/// touches along the edge wherever a face was a net.
#[test]
fn a_void_edge_on_the_skin_from_a_shared_corner_touches_it() {
    // On the skin, and its far point half the allowance below it.
    for (drop, nets) in [0.0, 5e-6]
        .into_iter()
        .flat_map(|d| [[false; 2], [true, false], [false, true], [true; 2]].map(|n| (d, n)))
    {
        let (b, top, [left, right, _, end]) = void_from_a_corner(drop, nets);
        let f = found(&b, Scope::Full);
        let got = touches(&f);
        let pairs: BTreeSet<_> = got.iter().map(|&(a, c, _)| (a, c)).collect();
        let want = [left, right, end].map(|x| (top.min(x), top.max(x)));
        assert_eq!(pairs, BTreeSet::from(want), "{nets:?} {drop} {f:?}");
        assert!(f.undecided.is_empty(), "{nets:?} {:?}", f.undecided);
        // On the edge x = y, z = 3, past the shared corner.
        for (_, _, w) in got {
            assert!(
                (w.x - w.y).abs() < 1e-5 && (w.z - 3.0).abs() < 1e-5,
                "{w:?}"
            );
            assert!(w.x > 1e-5 && w.x < 2.0 + 1e-5, "{w:?}");
        }
    }
}

/// Row PF6758: the same void with its far point below the skin: the shells meet at the shared corner alone,
/// however slowly the edge leaves the skin, and nothing is reported or left open but the corner.
#[test]
fn a_void_leaving_the_skin_from_a_shared_corner_touches_nothing() {
    for nets in [[false; 2], [true, false], [false, true], [true; 2]] {
        for drop in [1.0, 0.1, 1e-2, 1e-3, 3e-5] {
            let f = found(&void_from_a_corner(drop, nets).0, Scope::Full);
            assert!(
                f.list
                    .iter()
                    .all(|x| matches!(x, Finding::VertexNotManifold { .. })),
                "{nets:?} {drop}: {:?}",
                f.list
            );
            assert!(f.undecided.is_empty(), "{nets:?} {drop}: {:?}", f.undecided);
        }
    }
}

/// Row PF6758: the void's edges start 9e-6 over the shared corner, within its place, and the edge
/// along the skin goes down through it 1.7e-4 out at a drop of 0.15 over 2.8, eight times as far as
/// the vertex reaches: the void's two faces there touch the skin beside the corner. One line of
/// theirs with it leaves their half-plane in the end, and the hold once took it all from there.
#[test]
fn a_void_edge_through_the_skin_beside_a_shared_corner_touches_it() {
    for nets in [[false; 2], [true, false], [false, true], [true; 2]] {
        let (b, top, [left, right, ..]) = void_from_near_a_corner(0.15, 1.5, 9e-6, nets);
        let f = found(&b, Scope::Full);
        let got = touches(&f);
        let pairs: BTreeSet<_> = got.iter().map(|&(a, c, _)| (a, c)).collect();
        let want = [left, right].map(|x| (top.min(x), top.max(x)));
        assert_eq!(pairs, BTreeSet::from(want), "{nets:?} {f:?}");
        assert!(f.undecided.is_empty(), "{nets:?} {:?}", f.undecided);
        for (_, _, w) in got {
            let out = (w - Point3::new(0.0, 0.0, 3.0)).length();
            assert!(out > 2e-5 && out < 1e-3, "{nets:?} {w:?}");
        }
    }
}

/// Row PF6386: the edge on the skin from the shared corner, its two faces at a sine of 0.345, 0.321
/// and 0.07 to the skin: they touch it on nets as on planes at any angle.
#[test]
fn a_void_edge_on_the_skin_touches_it_however_flat_its_faces_lie() {
    for (low, nets) in [0.26, 0.24, 0.05]
        .into_iter()
        .flat_map(|d| [[false; 2], [true, false], [false, true], [true; 2]].map(|n| (d, n)))
    {
        let (b, top, [left, right, _, end]) = void_from_near_a_corner(0.0, low, 0.0, nets);
        let f = found(&b, Scope::Full);
        let pairs: BTreeSet<_> = touches(&f).iter().map(|&(a, c, _)| (a, c)).collect();
        let want = [left, right, end].map(|x| (top.min(x), top.max(x)));
        assert_eq!(pairs, BTreeSet::from(want), "{low} {nets:?} {f:?}");
        assert!(f.undecided.is_empty(), "{low} {nets:?} {:?}", f.undecided);
    }
}

/// `body` with the triangular plane faces `faces` bowed by up to `h` along their normals, as
/// nets of degree three that keep the three edges where they are.
fn bowed(body: &Brep, faces: &[FaceId], h: f64) -> Brep {
    let mut draft = body.clone().into_draft();
    for &id in faces {
        let face = body.face(id).unwrap();
        let Surface::Plane(plane) = face.surface() else {
            panic!("a plane face")
        };
        let f = *plane.frame();
        let apart = |q: [f64; 2], p: [f64; 2]| (q[0] - p[0]).abs().max((q[1] - p[1]).abs()) > 1e-9;
        let mut at: Vec<[f64; 2]> = Vec::new();
        for u in face.uses() {
            for v in [u.edge().start(), u.edge().end()] {
                let d = v.point() - f.origin();
                let p = [d.dot(f.x().as_vec()), d.dot(f.y().as_vec())];
                if at.iter().all(|q| apart(*q, p)) {
                    at.push(p);
                }
            }
        }
        let [a, b, c] = at[..] else {
            panic!("three corners")
        };
        let cross = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| {
            (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        };
        let area = cross(a, b, c);
        let bx = face.uv_box().unwrap();
        let (lo, hi) = (bx.min(), bx.max());
        let node = |i: usize, lo: f64, hi: f64| lo + (hi - lo) * i as f64 / 3.0;
        // The bow at the 4 x 4 nodes, then as Bernstein coefficients, one way and the other.
        let mut z = [[0.0; 4]; 4];
        for (i, row) in z.iter_mut().enumerate() {
            for (j, z) in row.iter_mut().enumerate() {
                let p = [node(i, lo.x, hi.x), node(j, lo.y, hi.y)];
                *z = 27.0 * h * cross(b, c, p) * cross(c, a, p) * cross(a, b, p)
                    / (area * area * area);
            }
        }
        let bernstein = |f: [f64; 4]| {
            [
                f[0],
                (-5.0 * f[0] + 18.0 * f[1] - 9.0 * f[2] + 2.0 * f[3]) / 6.0,
                (2.0 * f[0] - 9.0 * f[1] + 18.0 * f[2] - 5.0 * f[3]) / 6.0,
                f[3],
            ]
        };
        let z = z.map(bernstein);
        let cols: [[f64; 4]; 4] =
            std::array::from_fn(|j| bernstein(std::array::from_fn(|i| z[i][j])));
        let mut points = Vec::new();
        for i in 0..4 {
            for (j, col) in cols.iter().enumerate() {
                let p = f.origin()
                    + f.x().as_vec() * node(i, lo.x, hi.x)
                    + f.y().as_vec() * node(j, lo.y, hi.y)
                    + f.z().as_vec() * col[i];
                points.push([p.x, p.y, p.z]);
            }
        }
        let knots = |lo: f64, hi: f64| KnotVector::new(3, [[lo; 4], [hi; 4]].concat()).unwrap();
        let net = NurbsSurface::new(
            knots(lo.x, hi.x),
            knots(lo.y, hi.y),
            Net::new(4, 4, points).unwrap(),
            None,
        )
        .unwrap();
        draft.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A void whose two faces along the edge are bowed by a micron, or by 0.05, is not read as flat,
/// and its shells still meet at the shared corner alone where the edge leaves the skin.
#[test]
fn a_bowed_void_leaving_the_skin_from_a_shared_corner_touches_nothing() {
    for h in [1e-6, 0.05, -0.05] {
        let (b, _, inner) = void_from_a_corner(1.0, [false; 2]);
        let f = found(&bowed(&b, &inner[..2], h), Scope::Full);
        let corner = |x: &Finding| matches!(x, Finding::VertexNotManifold { .. });
        assert!(f.list.iter().all(corner), "{h}: {:?}", f.list);
        assert!(f.undecided.is_empty(), "{h}: {:?}", f.undecided);
    }
}

/// That the Full check finds in `b` under Sample what it found under Prove, `f`, and that each face of a
/// pair Prove leaves undecided is owed there (row PF4322).
fn same_in_sample(b: &Brep, f: &Findings) {
    let other = found_by(b, Scope::Full, Proofs::Sample);
    assert_eq!(format!("{:?}", other.list), format!("{:?}", f.list));
    let (mut open, mut rest) = (BTreeSet::new(), Vec::new());
    for u in &f.undecided {
        match u {
            Undecided::FacesCross { a, b, .. }
            | Undecided::ShellsTouch { a, b, .. }
            | Undecided::SsiRefused { a, b, .. }
            | Undecided::FacesTangent { a, b, .. } => open.extend([*a, *b]),
            other => rest.push(other),
        }
    }
    let owed: BTreeSet<_> = other
        .unchecked
        .iter()
        .filter(|(_, o)| *o == Owed::CrossPairs)
        .map(|(e, _)| *e)
        .collect();
    assert_eq!(owed, open.into_iter().map(Entity::Face).collect());
    assert_eq!(format!("{:?}", other.undecided), format!("{rest:?}"));
}

/// Row PF6988: the void's edge from the shared corner in the skin, or half the allowance under it at
/// its far end, either of its two faces bowed, or both: they touch the skin along it, and the face
/// opposite the corner at its far end, as they do flat. The strips cut beside the shared vertex lost the edge on a face whose
/// domain it runs along.
#[test]
fn a_bowed_void_edge_on_the_skin_from_a_shared_corner_touches_it() {
    for h in [1e-6, 0.05, -0.05] {
        for drop in [0.0, 5e-6] {
            for bow in [0..1, 1..2, 0..2] {
                let (b, top, inner) = void_from_a_corner(drop, [false; 2]);
                let what = format!("{h} {drop} {bow:?}");
                let bent = bowed(&b, &inner[bow], h);
                let f = found(&bent, Scope::Full);
                same_in_sample(&bent, &f);
                let got = touches(&f);
                let pairs: BTreeSet<_> = got.iter().map(|&(a, c, _)| (a, c)).collect();
                let want = [inner[0], inner[1], inner[3]].map(|x| (top.min(x), top.max(x)));
                assert_eq!(pairs, BTreeSet::from(want), "{what} {f:?}");
                assert!(f.undecided.is_empty(), "{what} {:?}", f.undecided);
                for (_, _, w) in got {
                    assert!(
                        (w.x - w.y).abs() < 1e-5 && (w.z - 3.0).abs() < 1e-5,
                        "{w:?}"
                    );
                    assert!(w.x > 1e-5 && w.x < 2.0 + 1e-5, "{w:?}");
                }
            }
        }
    }
}

/// Rows PF6988 and PF7315: the same edge ending farther below the skin, either of its two faces bowed,
/// or both. At three allowances and more the faces meet it at the shared corner alone, however long the
/// edge stays within the allowance on its way out: a third of its length at three allowances. At one and
/// a half the edge is within twice the allowance all along, where a point beside it could be within the
/// allowance of both faces: left open, by name. The branch of a bowed face with the skin runs on beside
/// the edge, and was read as a touch where the domain of the face let it be traced.
#[test]
fn a_bowed_void_edge_leaving_the_skin_is_clean_past_twice_the_allowance() {
    for h in [1e-6, 0.05, -0.05] {
        for drop in [1e-2, 1e-3, 3e-5, 1.5e-5] {
            for bow in [0..1, 1..2, 0..2] {
                let (b, top, inner) = void_from_a_corner(drop, [false; 2]);
                let bent = &inner[bow];
                let body = bowed(&b, bent, h);
                let f = found(&body, Scope::Full);
                same_in_sample(&body, &f);
                let what = format!("{h} {drop} {bent:?}");
                let corner = |x: &Finding| matches!(x, Finding::VertexNotManifold { .. });
                assert!(f.list.iter().all(corner), "{what}: {:?}", f.list);
                let open: BTreeSet<_> = f
                    .undecided
                    .iter()
                    .map(|u| match u {
                        Undecided::ShellsTouch { a, b, .. } => (*a, *b),
                        _ => panic!("{what}: {u:?}"),
                    })
                    .collect();
                let near = bent.iter().filter(|_| drop < 2e-5);
                let want: BTreeSet<_> = near.map(|&x| (top.min(x), top.max(x))).collect();
                assert_eq!(open, want, "{what}: {:?}", f.undecided);
            }
        }
    }
}

/// Row PF6988: the edge that starts 9e-6 over the shared corner and goes through the skin beside it,
/// its two faces bowed: they touch the box's top there, as on planes, and nothing else: another edge of
/// theirs leaves the box's side from the same corner (row PF7315).
#[test]
fn a_bowed_void_edge_through_the_skin_beside_a_shared_corner_touches_it() {
    for h in [1e-6, 0.05, -0.05] {
        let (b, top, inner) = void_from_near_a_corner(0.15, 1.5, 9e-6, [false; 2]);
        let bent = bowed(&b, &inner[..2], h);
        let f = found(&bent, Scope::Full);
        same_in_sample(&bent, &f);
        let got = touches(&f);
        let pairs: BTreeSet<_> = got.iter().map(|&(a, c, _)| (a, c)).collect();
        let want = [inner[0], inner[1]].map(|x| (top.min(x), top.max(x)));
        assert_eq!(pairs, BTreeSet::from(want), "{h} {f:?}");
        let open = |u: &Undecided| matches!(u, Undecided::ShellsTouch { .. });
        assert!(!f.undecided.iter().any(open), "{h} {:?}", f.undecided);
    }
}

/// Two flat sheets through points of `at`, each on its ring, with no edge in common whatever
/// vertices they share; as nets where `nets` says.
fn two_sheets(at: &[[f64; 3]], rings: [&[usize]; 2], nets: bool) -> (Brep, [FaceId; 2]) {
    let doc = Document::default();
    let mut d = Draft::new();
    let pts: Vec<Point3> = at.iter().map(|&[x, y, z]| Point3::new(x, y, z)).collect();
    let v: BTreeMap<usize, VertexId> = rings
        .concat()
        .into_iter()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .map(|i| (i, d.add_vertex(VertexRecord::new(pts[i])).unwrap()))
        .collect();
    let faces = rings.map(|ring| {
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let uses: Vec<_> = (0..ring.len())
            .map(|i| {
                let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
                let curve = Curve::Line(Line::new(pts[a], pts[b] - pts[a]).unwrap());
                let interval = Extent1d::new(0.0, 1.0).unwrap();
                let shape = EdgeShape::Curve { curve, interval };
                let e = d.add_edge(EdgeGeom::new(shape, [v[&a], v[&b]])).unwrap();
                (e, Sense::Forward)
            })
            .collect();
        let p = pts[ring[0]];
        let n = (1..ring.len() - 1).fold(Vec3::new(0.0, 0.0, 0.0), |s, i| {
            s + (pts[ring[i]] - p).cross(pts[ring[i + 1]] - p)
        });
        let plane = Surface::Plane(Plane::new(Frame::new(p, n, pts[ring[1]] - p).unwrap()));
        let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [shell, shell], loops))
            .unwrap()
    });
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    if !nets {
        return (b, faces);
    }
    let mut d = b.clone().into_draft();
    for id in faces {
        let f = b.face(id).unwrap();
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    }
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, faces)
}

fn asked((b, [f, g]): &(Brep, [FaceId; 2])) -> (Vec<Finding>, Vec<Undecided>) {
    faces_touch_pairs(b, &[(*f, *g)], &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// Row PF6547: two rectangles at a right angle along one side, which each has as an edge of its
/// own. They cross nowhere, and what lies between the ends of the side is no vertex's, whether
/// they share both of its ends, one or none.
#[test]
fn faces_along_a_side_they_do_not_share_as_an_edge_touch() {
    let at = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 4.0, 0.0],
        [0.0, 4.0, 0.0],
        [2.0, 0.0, 4.0],
        [0.0, 0.0, 4.0],
        // a longer side for the second to run on past the first's end, and before it
        [3.0, 0.0, 0.0],
        [3.0, 0.0, 4.0],
        [-1.0, 0.0, 0.0],
        [-1.0, 0.0, 4.0],
    ];
    for (name, second) in [
        ("both ends", [0, 1, 4, 5]),
        ("one end", [0, 6, 7, 5]),
        ("neither", [8, 6, 7, 9]),
    ] {
        for nets in [false, true] {
            let (found, open) = asked(&two_sheets(&at, [&[0, 1, 2, 3], &second], nets));
            assert!(
                !found.is_empty() || !open.is_empty(),
                "{name}, nets {nets}: passed over"
            );
            assert!(
                found
                    .iter()
                    .all(|f| matches!(f, Finding::ShellsTouch { .. })),
                "{name}, nets {nets}: {found:?}"
            );
            if nets {
                continue;
            }
            let [Finding::ShellsTouch { witness: w, .. }] = found[..] else {
                panic!("{name}: {found:?} {open:?}")
            };
            // on the side, and off its ends
            assert!(w.y.abs() < 1e-5 && w.z.abs() < 1e-5, "{name}: {w:?}");
            assert!(w.x > 1e-5 && w.x < 2.0 - 1e-5, "{name}: {w:?}");
        }
    }
}

/// A sheet standing on a corner of a flat one, its edges there 3 and 5 long, comes down on it again
/// at a point 0.5 along: a touch there, however near the shared corner. Held up by 0.01 it is none.
#[test]
fn a_contact_that_comes_back_beside_a_shared_corner_is_a_touch() {
    let r = 0.5f64.sqrt();
    for (up, touch) in [(0.0, true), (0.01, false)] {
        // the upright sheet's teeth, along the flat one's diagonal
        let on = |s: f64, z: f64| [s * r, s * r, z];
        let at = [
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 4.0, 0.0],
            [0.0, 4.0, 0.0],
            on(0.3, 3.0),
            on(0.5, up),
            on(2.0, 3.0),
            on(2.0, 5.0),
            on(-1.0, 5.0),
        ];
        for nets in [false, true] {
            let (found, open) = asked(&two_sheets(&at, [&[0, 1, 2, 3], &[0, 4, 5, 6, 7, 8]], nets));
            if !touch {
                assert!(found.is_empty() && open.is_empty(), "{found:?} {open:?}");
                continue;
            }
            assert!(!found.is_empty() || !open.is_empty(), "nets {nets}");
            for f in &found {
                let Finding::ShellsTouch { witness, .. } = f else {
                    panic!("{f:?}")
                };
                let tip = Point3::new(0.5 * r, 0.5 * r, 0.0);
                assert!((*witness - tip).length() < 1e-4, "{witness:?}");
            }
        }
    }
}

/// A sheet that leaves a flat one from a corner they share at a hundredth, or a thousandth, of its
/// length stays within the allowance of it for a hundred, or a thousand, times that: it is proved to
/// leave, and is no touch. One that lies in it all along is.
#[test]
fn a_sheet_leaving_a_shared_corner_at_a_small_angle_does_not_touch() {
    for (rise, touch) in [(0.03, false), (0.003, false), (0.0, true)] {
        let at = [
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 4.0, 0.0],
            [0.0, 4.0, 0.0],
            [3.0, 3.0, rise],
            [3.0, 3.0, 3.0],
        ];
        for nets in [false, true] {
            let (found, open) = asked(&two_sheets(&at, [&[0, 1, 2, 3], &[0, 4, 5]], nets));
            assert_eq!(
                !found.is_empty() || !open.is_empty(),
                touch,
                "rise {rise}, nets {nets}: {found:?} {open:?}"
            );
        }
    }
}

/// A ramp up a step `h` high and the step's wall at the ramp's side: the ramp's edge runs in the
/// wall's plane, over the step, from one corner of the wall to another. It meets the wall at the two
/// corners alone.
#[test]
fn a_ramp_over_a_step_meets_its_wall_only_at_the_corners() {
    for h in [2.0, 0.5, 0.05] {
        let at = [
            [5.0, 0.0, 10.0],
            [10.0, 0.0, 10.0 - h],
            [10.0, 10.0, 10.0 - h],
            [5.0, 10.0, 10.0],
            [5.0, 0.0, 10.0 - h],
            [10.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 10.0],
        ];
        for nets in [false, true] {
            let (found, open) = asked(&two_sheets(&at, [&[0, 1, 2, 3], &[0, 4, 1, 5, 6, 7]], nets));
            // a net's side is not told beside an edge at so small an angle: left undecided there, or a
            // touch, never a crossing
            if nets && h < 0.5 {
                assert!(
                    found
                        .iter()
                        .all(|f| matches!(f, Finding::ShellsTouch { .. })),
                    "{found:?}"
                );
                continue;
            }
            assert!(
                found.is_empty() && open.is_empty(),
                "h {h}, nets {nets}: {found:?} {open:?}"
            );
        }
    }
}

/// The box `[0, 3]^3` and in it a cylindrical void of radius 1/2 and length 2 along `y`, its top
/// line `x = 1.5` in the box's top face, from the vertex at `y = 0.5` the two
/// share (a point loop in the top): the body, the box's top face and the cylinder's side.
fn cylinder_void_sharing_a_vertex() -> (Brep, FaceId, FaceId) {
    use core::f64::consts::{PI, TAU};
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let hollow = d.add_region(false).unwrap();
    let wall = d.add_shell(ShellRecord::new(solid)).unwrap();
    let lining = d.add_shell(ShellRecord::new(solid)).unwrap();
    let void = d.add_shell(ShellRecord::new(hollow)).unwrap();
    let pts: Vec<Point3> = (0..8)
        .map(|i| {
            let at = |bit: i32| 3.0 * f64::from(i >> bit & 1);
            Point3::new(at(0), at(1), at(2))
        })
        .collect();
    let v: Vec<VertexId> = pts
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    // The void's axis runs under the top line; its circles start at their lowest points.
    let r = Length::from_mm(0.5);
    let (y, up) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let axis = |at: f64| Point3::new(1.5, at, 2.5);
    let [top, low, far] = [
        axis(0.5) + up * 0.5,
        axis(0.5) - up * 0.5,
        axis(2.5) - up * 0.5,
    ]
    .map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let mut curved = |curve: Curve, lo: f64, hi: f64, ends: [VertexId; 2]| {
        let interval = Extent1d::new(lo, hi).unwrap();
        d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    };
    let circle = |at: f64| {
        let frame = Frame::new(axis(at), y, -up).unwrap();
        Curve::Circle(Circle::new(frame, r, Sense::Forward).unwrap())
    };
    let rise = curved(circle(0.5), 0.0, PI, [low, top]);
    let fall = curved(circle(0.5), PI, TAU, [top, low]);
    let end = curved(circle(2.5), 0.0, TAU, [far, far]);
    let seam = Line::new(axis(0.5) - up * 0.5, y * 2.0).unwrap();
    let seam = curved(Curve::Line(seam), 0.0, 1.0, [low, far]);
    let mut edges: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    let skin = [
        [4, 5, 7, 6],
        [0, 2, 3, 1],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ]
    .map(|ring: [usize; 4]| {
        let mut uses = Vec::new();
        for (i, &a) in ring.iter().enumerate() {
            let b = ring[(i + 1) % 4];
            let (lo, hi) = (a.min(b), a.max(b));
            let e = *edges.entry((lo, hi)).or_insert_with(|| {
                let line = Line::new(pts[lo], pts[hi] - pts[lo]).unwrap();
                curved(Curve::Line(line), 0.0, 1.0, [v[lo], v[hi]])
            });
            uses.push((
                e,
                if a < b {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            ));
        }
        let (p, q, w) = (pts[ring[0]], pts[ring[1]], pts[ring[2]]);
        let plane = Frame::new(p, (q - p).cross(w - p), q - p).unwrap();
        (Surface::Plane(Plane::new(plane)), uses)
    });
    let mut ids = Vec::new();
    for (surface, uses) in skin {
        let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
        let record = FaceRecord::new(surface, [outside, wall], loops);
        ids.push(d.add_face(record).unwrap());
    }
    let point = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [top, top]))
        .unwrap();
    // The top face's frame is the box's own `x` and `y` at the corner `(0, 0, 3)`.
    let at = UseGeom::Point(Point2::new(1.5, 0.5));
    let lone = LoopRecord::new(vec![EdgeUse::new(point, Sense::Forward, at)]);
    d.edit_face(ids[0], |f| f.loops.push(lone)).unwrap();
    let side = Cylinder::new(Frame::new(axis(0.5), y, -up).unwrap(), r, Sense::Forward).unwrap();
    let cap =
        |at: f64, out: Vec3| Surface::Plane(Plane::new(Frame::new(axis(at), out, -up).unwrap()));
    let (ahead, back) = (Sense::Forward, Sense::Reversed);
    for (surface, uses) in [
        (
            Surface::Cylinder(side),
            vec![
                (rise, ahead),
                (fall, ahead),
                (seam, ahead),
                (end, back),
                (seam, back),
            ],
        ),
        (cap(0.5, -y), vec![(fall, back), (rise, back)]),
        (cap(2.5, y), vec![(end, ahead)]),
    ] {
        let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
        let record = FaceRecord::new(surface, [lining, void], loops);
        ids.push(d.add_face(record).unwrap());
    }
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (body, ids[0], ids[6])
}

/// Row PF7363: a cylindrical void touching the skin along a line inside both faces, from a vertex
/// the two share. No rim but at that vertex is near the other face, yet the line past the vertex
/// is no contact of the vertex's: the shells touch along it.
#[test]
fn a_void_touching_the_skin_along_a_line_from_a_shared_vertex_touches_it() {
    let (b, top, side) = cylinder_void_sharing_a_vertex();
    let f = found(&b, Scope::Full);
    let got = touches(&f);
    assert!(
        got.iter()
            .any(|&(x, y, _)| (x, y) == (top.min(side), top.max(side))),
        "{f:?}"
    );
    for (_, _, w) in got {
        assert!(
            (w.x - 1.5).abs() < 1e-2 && (w.z - 3.0).abs() < 2e-5,
            "{w:?}"
        );
    }
}

/// The box with the void from its corner, emptied and filled again: the void shares one vertex with
/// the skin and stays a void, `27 - 4/6` of material between them.
#[test]
fn a_void_that_meets_the_skin_in_a_point_is_not_filled() {
    let doc = Document::default();
    let (body, ..) = void_from_a_corner(1.0, [false; 2]);
    let mut d = body.edit();
    for r in body.regions().filter(|r| r.is_solid()) {
        d.region_mut(r.id()).unwrap().solid = false;
    }
    let empty = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    assert!(!empty.regions().any(|r| r.is_solid()));
    let filled = empty.fill_closed_shells(&doc).unwrap();
    for (a, b) in filled.regions().zip(body.regions()) {
        assert_eq!((a.id(), a.is_solid()), (b.id(), b.is_solid()));
    }
    let v = scx_mass::volume(
        &filled,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 27.0 - 4.0 / 6.0;
    assert!((v - want).abs() < 1e-9 * want, "{v} {want}");
}
