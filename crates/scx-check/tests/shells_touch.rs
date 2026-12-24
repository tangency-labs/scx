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
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceRecord, RegionId,
    ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, Scope, Undecided};
use scx_curve::{Curve, Line, ParamShift};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface, UvMap};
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
