// Written for solidcorex. Apache-2.0.
//! Test 6, nested (PT304): the pin's `AssertValid` tests 8 (`find_infinite_region`) and 12
//! (`is_inner_shell_of`) on a block with a cavity, planar and as its NURBS twin (every face
//! the NURBS image of its surface, degree raised, so the rays go to the general
//! intersector): the cavity in place is proved (the rays decide, the boxes meeting); moved
//! out of its solid's skin (the boxes apart) or relabelled as a lump in the outside (the rays
//! decide), it is refused by the shell that lies on the wrong side, from a full contract and
//! from a scoped one.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, EdgeShape, FaceId, RegionId, ShellId, VertexId};
use scx_check::{
    Breach, Contacts, ContractError, Finding, Scope, Undecided, check, contract, contract_since,
};
use scx_curve::ParamShift;
use scx_num::budget::Stop;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, UvMap};
use scx_testkit::bodies::{Kind, generate};

fn run<T>(b: &Brep, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn full(b: &Brep) -> Result<(), ContractError> {
    run(b, |cx| contract(b, cx, Contacts::Refused)).map(|_| ())
}

/// What the Full check says of the shells' sides, proved and open.
fn sides(b: &Brep) -> (Vec<Finding>, Vec<Undecided>) {
    let found = run(b, |cx| check(b, cx, Scope::Full)).unwrap();
    let side = |f: &Finding| {
        matches!(
            f,
            Finding::InsideOut { .. } | Finding::ShellMisplaced { .. }
        )
    };
    let open = |u: &Undecided| {
        matches!(
            u,
            Undecided::InsideOut { .. } | Undecided::ShellMisplaced { .. }
        )
    };
    (
        found.list.into_iter().filter(side).collect(),
        found.undecided.into_iter().filter(open).collect(),
    )
}

fn scoped(b: &Brep, base: &Brep) -> Result<(), ContractError> {
    run(b, |cx| contract_since(b, base, cx, Contacts::Refused)).map(|_| ())
}

fn finish(d: Draft) -> Brep {
    d.finish_unoriented(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// `x`, or `to` when it is a rounding off it.
fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-12 { to } else { x }
}

/// `body` with every face the NURBS image of its surface over its uv box, in the same uv,
/// each direction's degree raised by one (BO23's twin, as `faces_cross_nurbs.rs` makes it).
fn twin(body: &Brep) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let b = f.uv_box().expect("a uv box");
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .expect("a box");
            let image = f
                .surface()
                .to_nurbs(&over)
                .unwrap()
                .elevate(ParamAxis::U, 1)
                .and_then(|s| s.elevate(ParamAxis::V, 1))
                .unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut d = body.clone().into_draft();
    for (id, s) in swaps {
        d.face_mut(id).unwrap().surface = s;
    }
    finish(d)
}

/// The generated block with a cavity, planar or its NURBS twin.
fn cavity(nurbs: bool) -> Brep {
    let b = finish(generate(Kind::Cavity, 0, 1).unwrap().draft);
    if nurbs { twin(&b) } else { b }
}

/// The cavity's parts: the solid region's skin and lining, the void region and its
/// shell, and the lining's faces, edges and vertices.
struct Parts {
    skin: ShellId,
    lining: ShellId,
    void: RegionId,
    faces: Vec<FaceId>,
    edges: Vec<EdgeId>,
    vertices: Vec<VertexId>,
}

fn parts(b: &Brep) -> Parts {
    let void = b
        .regions()
        .find(|r| !r.is_solid() && !r.is_outside())
        .unwrap();
    let faces: Vec<FaceId> = void
        .shells()
        .flat_map(|s| s.faces().map(|(f, _)| f.id()).collect::<Vec<_>>())
        .collect();
    let solid = b.regions().find(|r| r.is_solid()).unwrap();
    let lining = solid
        .shells()
        .find(|s| s.faces().any(|(f, _)| faces.contains(&f.id())))
        .unwrap()
        .id();
    let skin = solid.shells().find(|s| s.id() != lining).unwrap().id();
    let mut edges = BTreeSet::new();
    let mut vertices = BTreeSet::new();
    for &f in &faces {
        for u in b.face(f).unwrap().uses() {
            let e = u.edge();
            edges.insert(e.id());
            vertices.extend(e.ends());
        }
    }
    Parts {
        skin,
        lining,
        void: void.id(),
        faces,
        edges: edges.into_iter().collect(),
        vertices: vertices.into_iter().collect(),
    }
}

/// `b` with the cavity's lining moved by `map` (its vertices, edges and faces).
fn moved(b: &Brep, map: &Affine) -> Brep {
    let p = parts(b);
    let mut d = b.edit();
    for &v in &p.vertices {
        let rec = d.vertex_mut(v).unwrap();
        rec.point = map.apply(rec.point);
    }
    for &e in &p.edges {
        let g = d.edge_mut(e).unwrap();
        let EdgeShape::Curve { curve, .. } = &mut g.shape else {
            panic!("a cavity's edge is a curve");
        };
        let (c, shift) = curve.transformed(map).unwrap();
        assert_eq!(shift, ParamShift::NONE);
        *curve = c;
    }
    for &f in &p.faces {
        let rec = d.face_mut(f).unwrap();
        let (s, uv) = rec.surface.transformed(map).unwrap();
        assert_eq!(uv, UvMap::IDENTITY);
        rec.surface = s;
    }
    finish(d)
}

fn broken(r: Result<(), ContractError>) -> Breach {
    match r {
        Err(ContractError::Broken(b)) => b,
        other => panic!("not broken: {other:?}"),
    }
}

#[test]
fn a_cavity_in_place_is_proved() {
    for nurbs in [false, true] {
        let b = cavity(nurbs);
        full(&b).unwrap_or_else(|e| panic!("nurbs {nurbs}: {e:?}"));
        assert_eq!(sides(&b), (vec![], vec![]), "nurbs {nurbs}");
    }
}

/// The lining moved 20 out along x: the solid's cavity lies outside its skin (the pin's
/// test 12). Refused as the lining on the wrong side of the skin, from the full contract
/// and from a scoped one whose base, the cavity in place, was proved.
#[test]
fn a_cavity_outside_its_skin_is_refused() {
    for nurbs in [false, true] {
        let base = cavity(nurbs);
        let p = parts(&base);
        let out = moved(&base, &Affine::translation(Vec3::new(20.0, 0.0, 0.0)));
        let want = Breach::NotNested {
            shell: p.lining,
            other: p.skin,
        };
        assert_eq!(broken(full(&out)), want, "nurbs {nurbs}");
        let misplaced = Finding::ShellMisplaced { shell: p.lining };
        assert_eq!(sides(&out), (vec![misplaced], vec![]), "nurbs {nurbs}");
        full(&base).unwrap();
        let proved = run(&base, |cx| contract(&base, cx, Contacts::Refused)).unwrap();
        assert_eq!(
            broken(scoped(&out, proved.body())),
            want,
            "scoped, nurbs {nurbs}"
        );
    }
}

/// The cavity relabelled a lump in the outside (the pin's test 8, `find_infinite_region`):
/// the lining moved to the outside region and the void made solid. Every face still lies
/// between a solid and a void and every sign is right, so only the nesting refuses it: the
/// lining, a shell of the outside, lies inside the outside's other shell.
#[test]
fn a_lump_in_the_outside_inside_another_is_refused() {
    for nurbs in [false, true] {
        let base = cavity(nurbs);
        let p = parts(&base);
        let mut d = base.edit();
        d.shell_mut(p.lining).unwrap().region = base.outside().id();
        d.region_mut(p.void).unwrap().solid = true;
        let b = finish(d);
        let skin_outside = b
            .outside()
            .shells()
            .find(|s| s.id() != p.lining)
            .unwrap()
            .id();
        assert_eq!(
            broken(full(&b)),
            Breach::NotNested {
                shell: p.lining,
                other: skin_outside
            },
            "nurbs {nurbs}"
        );
        assert!(
            matches!(sides(&b), (list, open) if open.is_empty()
                && matches!(list[..], [Finding::ShellMisplaced { .. }])),
            "nurbs {nurbs}"
        );
    }
}

/// `scx_bodyq::shell_side` reads one shell: the cavity's middle is in the void beside the
/// lining and in the solid beside the skin (the lining not read), a point past the block is
/// unbounded of both, and a point on the lining is undecided.
#[test]
fn shell_side_reads_one_shell() {
    use scx_bodyq::{ShellSide, shell_box, shell_side};
    use scx_num::budget::Budget;
    for nurbs in [false, true] {
        let b = cavity(nurbs);
        let p = parts(&b);
        let side =
            |s: ShellId, x| shell_side(&b, s, x, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let lining_box = shell_box(&b, p.lining).unwrap().unwrap();
        let mid = lining_box.mid();
        assert_eq!(side(p.lining, mid), Some(ShellSide::Of(p.void)), "{nurbs}");
        let solid = b.regions().find(|r| r.is_solid()).unwrap().id();
        assert_eq!(side(p.skin, mid), Some(ShellSide::Of(solid)), "{nurbs}");
        let far = b.bounding_box().unwrap().max() + Vec3::new(1.0, 1.0, 1.0);
        assert_eq!(side(p.skin, far), Some(ShellSide::Unbounded));
        assert_eq!(side(p.lining, far), Some(ShellSide::Unbounded));
        let corner = b.vertex(p.vertices[0]).unwrap().point();
        assert_eq!(side(p.lining, corner), None, "{nurbs}");
        // A hair either side of the skin tells no side (PF8415), past the coincidence it does.
        let out = b.bounding_box().unwrap();
        let end = b
            .faces()
            .filter_map(|f| f.inner_point())
            .find(|q| (q.x - out.max().x).abs() < 1e-3)
            .unwrap();
        for d in [2e-6, -2e-6] {
            assert_eq!(side(p.skin, end + Vec3::X * d), None, "{nurbs} {d:e}");
        }
        let past = end + Vec3::X * 1e-4;
        assert_eq!(side(p.skin, past), Some(ShellSide::Unbounded), "{nurbs}");
    }
}
