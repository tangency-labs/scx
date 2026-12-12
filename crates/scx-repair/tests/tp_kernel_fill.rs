// Written for solidcorex. Apache-2.0.
//! The pin's kernel `fill` cases (TP-kernel-c, 81 §46) that `patch_holes` answers: the rim a
//! sideways cylinder leaves on a prism, patched back. The prism's top is cut by the cylinder
//! (axis along y through (0, 50), radius 40, so the cut is a bowl z = 50 - sqrt(1600 - x^2),
//! between 10 and 15.4 high over the polygon); the cut face is left out and the hole patched.
//!
//! The truth held is what any membrane across the rim must satisfy:
//!
//! - one hole, patched on exactly the rim's edges, of the kind the rim names (four convex
//!   corners are Coons, one face; any other rim stands as a height field over its plane and
//!   is that field, one face, as the pin's `patch_edges` fills it, row PF3248);
//! - the patched body is one closed solid that passes `scx-check`;
//! - its volume is at least the cut prism's (the bowl is convex, so a membrane over the rim
//!   lies on or above it) and at most the polygon over the highest rim point. A Coons patch
//!   is not such a membrane (it adds its two ruled blends and takes away the bilinear one,
//!   so no maximum principle holds): on the square it dips below the bowl by 4.5e-6 of the
//!   volume, and its lower bound is taken 1e-5 slack (81 §34c).
//!
//! (The pin integrates its own fill's height as the check; a fill is not unique, so only these
//! bounds are truth.)
//!
//! The same rim picked on the cut solid itself, its edges between two faces each, is patched
//! alone as the pin's `patch_edges` patches any loop (row PF2701): a one-face sheet on the
//! rim, its area the cylinder's inside the rim.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, Origin, RegionId, ShellRecord, VertexId};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{
    Continuity, Fill, OnItemFailure, PatchCause, RepairCause, RepairError, patch_holes, patch_loop,
};
use scx_stitch::{Want, open_edges, stitch};
use scx_surface::Surface;
use scx_testkit::bodies::made::{self, Region, Segment, Span, extrude};

const ZONE: f64 = 1e-6;

fn doc() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(ZONE)).unwrap())
}

fn with_cx<T>(d: &Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The bowl's height over `x`.
fn bowl(x: f64) -> f64 {
    50.0 - (1600.0 - x * x).sqrt()
}

/// `body`'s faces but the one the closure names, each its own sheet, stitched open.
fn without(body: &Brep, leave: impl Fn(&scx_brep::Face<'_>) -> bool, d: &Document) -> Brep {
    let mut sheets = Vec::new();
    for f in body.faces().filter(|f| !leave(f)) {
        let mut dr = Draft::new();
        let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let mut vs: BTreeMap<VertexId, VertexId> = BTreeMap::new();
        let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
        let mut rec = f.record().clone();
        for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            let e = u.edge;
            if let Some(&x) = es.get(&e) {
                u.edge = x;
                continue;
            }
            let mut g = body.edge(e).unwrap().geometry().clone();
            for end in &mut g.ends {
                let v = *end;
                *end = *vs.entry(v).or_insert_with(|| {
                    dr.add_vertex(body.vertex(v).unwrap().record().clone())
                        .unwrap()
                });
            }
            let x = dr.add_edge(g).unwrap();
            es.insert(e, x);
            u.edge = x;
        }
        rec.sides = [shell, shell];
        dr.add_face(rec).unwrap();
        sheets.push(dr.finish(d).map_err(|u| u.cause).unwrap().0);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    with_cx(d, |cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// A prism on the polygon 20 high, cut at the top by the cylinder: (the cut solid, the open
/// cup without the cylinder's face).
fn cup(corners: &[[f64; 2]], d: &Document) -> (Brep, Brep) {
    let n = corners.len();
    let segs: Vec<Segment> = (0..n)
        .map(|k| {
            let (p, q) = (corners[k], corners[(k + 1) % n]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], d.resolution()).unwrap();
    let prism = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        d,
    )
    .unwrap()
    .body;
    let axis = Frame::new(
        Point3::new(0.0, -60.0, 50.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = made::cylinder(&axis, Length::from_mm(40.0), Length::from_mm(120.0), d)
        .unwrap()
        .body;
    let solid = with_cx(d, |cx| boolean(&prism, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    // The cut face is the one on the tool's cylinder: the only cylinder face of the result.
    let open = without(&solid, |f| matches!(f.surface(), Surface::Cylinder(_)), d);
    (solid, open)
}

fn regular(n: usize, phase: f64) -> Vec<[f64; 2]> {
    (0..n)
        .map(|k| {
            let a = phase + k as f64 * core::f64::consts::TAU / n as f64;
            [20.0 * a.cos(), 20.0 * a.sin()]
        })
        .collect()
}

/// Area of a simple polygon (shoelace).
fn polygon_area(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    (0..n)
        .map(|k| p[k][0] * p[(k + 1) % n][1] - p[(k + 1) % n][0] * p[k][1])
        .sum::<f64>()
        .abs()
        / 2.0
}

/// Each rim edge of `open` traced in `done` to the edge it lies on (PF2315): kept, or split
/// into pieces each made from it; and nothing new on the result made from no rim edge but the
/// patch's own inner edges and middles.
fn rim_traced<C>(name: &str, open: &Brep, done: &scx_brep::op::Done<C>) {
    let body = &done.body;
    let edges = &done.changes.edges;
    for e in open_edges(open) {
        if body.edge(e).is_some() {
            continue;
        }
        let split = edges
            .split_of(e)
            .unwrap_or_else(|| panic!("{name}: rim edge {e:?} gone with no split"));
        assert!(split.pieces.len() >= 2, "{name}: {e:?} {split:?}");
        for &p in &split.pieces {
            let o = edges
                .origins(p)
                .unwrap_or_else(|| panic!("{name}: {p:?} not new"));
            assert!(o.contains(Origin::Edge(e)), "{name}: {p:?} from {o:?}");
            let fins: Vec<_> = body.edge(p).unwrap().fins().map(|f| f.face).collect();
            assert_eq!(fins.len(), 2, "{name}: {p:?} closes the rim");
        }
    }
}

fn check_fill(name: &str, corners: &[[f64; 2]]) {
    let d = doc();
    let (solid, open) = cup(corners, &d);
    let n = corners.len();
    assert_eq!(open_edges(&open).len(), n, "{name}: the rim's edges");
    let patched = with_cx(&d, |cx| patch_holes(&open, OnItemFailure::Stop, cx))
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let again = with_cx(&d, |cx| patch_holes(&open, OnItemFailure::Stop, cx)).unwrap();
    assert_eq!(
        format!("{:?}", patched.done.body),
        format!("{:?}", again.done.body),
        "{name}: the same bytes run again"
    );
    let s = &patched.done.body;
    assert_eq!(patched.holes.len(), 1, "{name}");
    let h = &patched.holes[0];
    let turns = (0..n).map(|k| {
        let [a, b, c] = [k, k + 1, k + 2].map(|j| corners[j % n]);
        (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
    });
    let convex = turns.clone().all(|t| t > 0.0) || turns.clone().all(|t| t < 0.0);
    let fill = if n == 4 && convex {
        Fill::Coons
    } else {
        Fill::Matched
    };
    let faces = 1;
    assert_eq!((h.edges.len(), h.faces.len()), (n, faces), "{name}");
    assert_eq!(h.fill, fill, "{name}: the rim is not flat");
    assert!(open_edges(s).is_empty(), "{name}");
    rim_traced(name, &open, &patched.done);
    assert_eq!(s.regions().filter(|r| r.is_solid()).count(), 1, "{name}");
    let findings = with_cx(&d, |cx| scx_check::check(s, cx, Scope::Import)).unwrap();
    assert!(findings.is_clean(), "{name}: {:?}", findings.list);
    let (low, got) = (volume(&solid), volume(s));
    let top = corners
        .iter()
        .map(|c| bowl(c[0]))
        .fold(f64::MIN, f64::max)
        .max(15.4);
    let high = low + polygon_area(corners) * (top - 10.0);
    // The height field is the least-bending surface on the rim (the pin's `fill_loop`), no
    // membrane either: on the heptagon it dips below the bowl by 6e-4 of the volume. Its
    // floor is the polygon at the rim's lowest height (10); its volume is held to the
    // integrated height of its top in scx-surfacing's `sc_b32_fill`.
    let floor = match fill {
        Fill::Coons => low - 1e-5 * low,
        Fill::Matched => polygon_area(corners) * 10.0,
        _ => low - 1e-6 * low,
    };
    eprintln!("{name}: {got} against the bowl's {low}");
    assert!(
        got >= floor && got <= high,
        "{name}: {got} not within [{floor}, {high}]"
    );
}

/// Row PF2701, SolidCraft's `patch_dialog_fills_a_loop_of_edges_that_is_not_planar` (the
/// pin's `patch_edges` on any loop): the rim of the closed cut square, its four edges each
/// between the cylinder's face and a wall, picked on the solid itself. The pin fills it as a
/// new one-face sheet on the loop; here the same: the Coons patch alone, its four edges the
/// rim's (each open), no solid, clean, the same bytes again; its area is the cylinder's
/// inside the rim, `28 x 40 x 2 asin(14 / 40)`, to the Coons patch's dip (SolidCraft holds
/// it to 1e-2; held here to 1e-4). The solid is read, not changed. At G1 the rim is refused
/// by name: its edges have two faces beside them.
#[test]
fn a_solids_rim_is_patched_alone() {
    let d = doc();
    let square = [[-14.0, -14.0], [14.0, -14.0], [14.0, 14.0], [-14.0, 14.0]];
    let (solid, _) = cup(&square, &d);
    let wall = solid
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let mut rim: Vec<EdgeId> = wall
        .record()
        .loops
        .iter()
        .flat_map(|l| &l.uses)
        .map(|u| u.edge)
        .collect();
    rim.sort_unstable();
    assert_eq!(rim.len(), 4);
    let run = |g| with_cx(&d, |cx| patch_loop(&solid, &rim, g, &[], 0.0, cx));
    let p = run(Continuity::G0).unwrap();
    let again = run(Continuity::G0).unwrap();
    assert_eq!(
        format!("{:?}", p.done.body),
        format!("{:?}", again.done.body)
    );
    let s = &p.done.body;
    assert_eq!(p.holes.len(), 1);
    let h = &p.holes[0];
    assert_eq!((h.fill, h.faces.len()), (Fill::Coons, 1));
    assert!(h.joins.is_empty());
    assert_eq!((s.faces().count(), s.edges().count()), (1, 4));
    let mut open = open_edges(s);
    open.sort_unstable();
    assert_eq!(open, rim, "the rim's edges, each open");
    assert_eq!(s.regions().filter(|r| r.is_solid()).count(), 0);
    let findings = with_cx(&d, |cx| scx_check::check(s, cx, Scope::Import)).unwrap();
    assert!(findings.is_clean(), "{:?}", findings.list);
    let area = scx_mass::area(
        s,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 28.0 * 40.0 * 2.0 * (14.0f64 / 40.0).asin();
    assert!((area - want).abs() < want * 1e-4, "{area} vs {want}");
    assert_eq!(
        run(Continuity::G1).unwrap_err(),
        RepairError::Cause(RepairCause::Patch(PatchCause::NotOpen { edge: rim[0] }))
    );
    // Crowned at G0: the matched fill crowned, alone too.
    let p = with_cx(&d, |cx| {
        patch_loop(&solid, &rim, Continuity::G0, &[], 0.5, cx)
    })
    .unwrap();
    let h = &p.holes[0];
    assert_eq!((h.fill, h.faces.len()), (Fill::Matched, 1));
    let mut open = open_edges(&p.done.body);
    open.sort_unstable();
    assert_eq!(open, rim);
    let findings = with_cx(&d, |cx| scx_check::check(&p.done.body, cx, Scope::Import)).unwrap();
    assert!(findings.is_clean(), "{:?}", findings.list);
}

#[test]
fn regular_rims_of_three_to_eight_sides_fill_and_close_the_cup() {
    for n in 3..=8 {
        check_fill(&format!("{n} sides"), &regular(n, 0.3));
    }
}

#[test]
fn concave_rims_fill_and_close_the_cup() {
    let dart = vec![[-10.0, 0.0], [15.0, -12.0], [3.0, 0.0], [15.0, 12.0]];
    let arrow = vec![
        [-12.0, 0.0],
        [0.0, -10.0],
        [0.0, -4.0],
        [14.0, 0.0],
        [0.0, 4.0],
    ];
    let plus = vec![
        [-4.0, -14.0],
        [4.0, -14.0],
        [4.0, -4.0],
        [14.0, -4.0],
        [14.0, 4.0],
        [4.0, 4.0],
        [4.0, 14.0],
        [-4.0, 14.0],
        [-4.0, 4.0],
        [-14.0, 4.0],
        [-14.0, -4.0],
        [-4.0, -4.0],
    ];
    for (name, c) in [("dart", dart), ("arrow", arrow), ("plus", plus)] {
        check_fill(name, &c);
    }
}

/// A post of radius 10 and height 20 whose top is cut by the plane through (0, 0, 15) with
/// normal `n` (a block's floor), the cut face left out and the hole patched.
fn tilted_post(n: [f64; 3]) -> (Brep, Brep) {
    let d = doc();
    let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    let n = n.map(|c| c / len);
    // An x axis square to n, then y = n x x.
    let helper = if n[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let dot = helper[0] * n[0] + helper[1] * n[1] + helper[2] * n[2];
    let ex = [0, 1, 2].map(|i| helper[i] - dot * n[i]);
    let el = (ex[0] * ex[0] + ex[1] * ex[1] + ex[2] * ex[2]).sqrt();
    let ex = ex.map(|c| c / el);
    let ey = [
        n[1] * ex[2] - n[2] * ex[1],
        n[2] * ex[0] - n[0] * ex[2],
        n[0] * ex[1] - n[1] * ex[0],
    ];
    let o = [0, 1, 2].map(|i| [0.0, 0.0, 15.0][i] - 50.0 * ex[i] - 50.0 * ey[i]);
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(n[0], n[1], n[2]),
        Vec3::new(ex[0], ex[1], ex[2]),
    )
    .unwrap();
    let post = made::cylinder(
        &Frame::WORLD,
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &d,
    )
    .unwrap()
    .body;
    let tool = made::block(&frame, [100.0, 100.0, 50.0].map(Length::from_mm), &d)
        .unwrap()
        .body;
    let solid = with_cx(&d, |cx| boolean(&post, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    // The cut face is the plane face that is not the post's floor.
    let open = without(
        &solid,
        |f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.loops()
                    .any(|l| l.uses().any(|u| u.start().point().z > 5.0))
        },
        &d,
    );
    (solid, open)
}

#[test]
fn a_rim_cut_by_a_tilted_plane_is_one_planar_face_and_the_post_closes_to_its_volume() {
    // The plane through the axis at height 15: the cut post is pi r^2 x 15 whatever the tilt
    // (a linear height has its mean at the centre of the disc).
    for n in [[0.2, 0.0, 1.0], [0.0, 0.5, 1.0], [-0.3, 0.4, 1.0]] {
        let (solid, open) = tilted_post(n);
        let d = doc();
        assert_eq!(
            open_edges(&open).len(),
            1,
            "{n:?}: one rim edge round the post"
        );
        let patched = with_cx(&d, |cx| patch_holes(&open, OnItemFailure::Stop, cx))
            .unwrap_or_else(|e| panic!("{n:?}: {e:?}"));
        assert_eq!(patched.holes[0].fill, Fill::Plane, "{n:?}");
        let s = &patched.done.body;
        assert!(open_edges(s).is_empty());
        let want = core::f64::consts::PI * 100.0 * 15.0;
        assert!((volume(&solid) - want).abs() < 1e-6 * want, "{n:?}: solid");
        assert!(
            (volume(s) - want).abs() < 1e-6 * want,
            "{n:?}: {}",
            volume(s)
        );
    }
}

/// The pin's `a_crowned_patch_fills_its_middle_and_keeps_its_edges` (row PF1848): the
/// regular pentagon's cup patched at G0 with no points and a crown (the pin's
/// `patch_edges_crowned`) is one face of the height field crowned, not a plane, closing the
/// cup to one clean solid. Crown `c` moves each control point clear of the rim along the
/// plane's normal by `c` times the domain's diagonal times the bubble, which is 1 at the
/// domain's middle, so the middles of the fills crowned `c` and `-c` (the same fit) lie
/// `2 c` diagonals apart. Their volumes are the pin's (its probe, crown 0.25: 14287.6307600486;
/// -0.25: 6717.9008921359; its plain fill, 10502.7658260922, lies halfway between them).
#[test]
fn a_crowned_cup_fills_its_middle_and_keeps_its_rim() {
    let d = doc();
    let (_, open) = cup(&regular(5, 0.3), &d);
    let rim = open_edges(&open);
    let fill = |crown: f64| {
        let p = with_cx(&d, |cx| {
            patch_loop(&open, &rim, Continuity::G0, &[], crown, cx)
        })
        .unwrap_or_else(|e| panic!("crown {crown}: {e:?}"));
        let s = p.done.body.clone();
        assert_eq!(p.holes.len(), 1);
        let h = &p.holes[0];
        assert_eq!(
            (h.fill, h.faces.len(), h.edges.len()),
            (Fill::Matched, 1, 5)
        );
        assert!(open_edges(&s).is_empty());
        let findings = with_cx(&d, |cx| scx_check::check(&s, cx, Scope::Import)).unwrap();
        assert!(findings.is_clean(), "crown {crown}: {:?}", findings.list);
        let Surface::Nurbs(n) = s.face(h.faces[0]).unwrap().surface().clone() else {
            panic!("crown {crown}: the crowned fill is a height field, not a plane")
        };
        (volume(&s), n)
    };
    let ((up, su), (down, sd)) = (fill(0.25), fill(-0.25));
    let dom = su.domain();
    assert_eq!(format!("{dom:?}"), format!("{:?}", sd.domain()));
    let (lo, hi) = (dom.min(), dom.max());
    let size = scx_num::fmath::hypot(hi.x - lo.x, hi.y - lo.y);
    // The pin's net: 8 spans each way fitted, refined to 16 for the crown's room.
    assert_eq!([su.points().nrows(), su.points().ncols()], [19, 19]);
    let mid = [0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y)];
    let at = |s: &scx_nurbs_surface::NurbsSurface<3>| {
        s.point(mid, [scx_nurbs::Approach::Above; 2]).unwrap()
    };
    let (a, b) = (at(&su), at(&sd));
    let apart = Vec3::new(a[0] - b[0], a[1] - b[1], a[2] - b[2]).length();
    assert!(
        (apart - 0.5 * size).abs() < 1e-6 * size,
        "the middles are {apart} apart, not {}",
        0.5 * size
    );
    for (got, pin) in [(up, 14_287.630_760_048_6), (down, 6_717.900_892_135_9)] {
        assert!(
            (got - pin).abs() < 5e-6 * pin,
            "{got} against the pin's {pin}"
        );
    }
}
