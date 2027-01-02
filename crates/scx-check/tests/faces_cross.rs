// Written for solidcorex. Apache-2.0.
//! Faces that cross (research 74 §3.3, CF3), on testkit bodies only. The recipe is a
//! cavity whose void is turned 45 degrees about z and pushed along x until its vertical
//! edge pokes `delta` through the outer +x wall. The wall crosses the void's four faces at
//! that edge: each side face (at 45 degrees to the wall) runs `delta sqrt 2` past the
//! crossing to the poking edge, and each of the top and bottom faces pokes a triangle tip
//! through, the middle of the crossing `delta / sqrt 2` from the tip's sides. At `10 acc`
//! all four are found, at `acc` the allowance, at `acc / 10` clean.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_4, SQRT_2};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, CrossProof, CrossWhy, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{CheckError, Finding, Findings, Scope, Taken, Undecided};
use scx_curve::ParamShift;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::UvMap;
use scx_testkit::bodies::made::{self, Span};
use scx_testkit::bodies::{Kind, generate};

pub(crate) const ACC: f64 = 1e-5;

fn finish(d: scx_brep::Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn run(b: &Brep, settings: &Settings, stop: &Stop, scope: Scope) -> Result<Findings, CheckError> {
    let doc = Document::with_resolution(b.resolution());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    scx_check::check(b, &mut cx, scope)
}

fn found(b: &Brep, scope: Scope) -> Findings {
    run(b, &Settings::new(), &Stop::new(), scope).unwrap()
}

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn crosses(f: &Findings) -> Vec<&Finding> {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::FacesCross { .. }))
        .collect()
}

/// The poking cavity: the body, the outer +x face, and the void's four faces at the poking
/// edge with their depths' truths (in id order).
pub(crate) fn poking(delta: f64) -> (Brep, FaceId, Vec<(FaceId, f64)>) {
    let made = poking_by(delta);
    assert_eq!(made.2.len(), 4);
    made
}

/// The same with the void's edge `delta` past the wall, or short of it, where no face is listed.
fn poking_by(delta: f64) -> (Brep, FaceId, Vec<(FaceId, f64)>) {
    let mut d = generate(Kind::Cavity, 0, 1).unwrap().draft;
    let points: Vec<(VertexId, Point3)> = d.vertices().map(|v| (v.id(), v.point())).collect();
    let lo = points.iter().fold([f64::INFINITY; 3], |m, (_, p)| {
        [m[0].min(p.x), m[1].min(p.y), m[2].min(p.z)]
    });
    let hi = points.iter().fold([f64::NEG_INFINITY; 3], |m, (_, p)| {
        [m[0].max(p.x), m[1].max(p.y), m[2].max(p.z)]
    });
    // Seed 0: the outer box [0, 3]^3, the void [1, 2]^3, unturned.
    assert_eq!((lo, hi), ([0.0; 3], [3.0; 3]));
    let inside = |p: Point3| {
        let c = [p.x, p.y, p.z];
        (0..3).all(|i| c[i] > lo[i] + 0.25 && c[i] < hi[i] - 0.25)
    };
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

    let centre = Point3::new(1.5, 1.5, 1.5);
    let turn = Affine::rotation(centre, Vec3::new(0.0, 0.0, 1.0), FRAC_PI_4).unwrap();
    let reach = inner_v
        .iter()
        .map(|v| turn.apply(points.iter().find(|(w, _)| w == v).unwrap().1).x)
        .fold(f64::NEG_INFINITY, f64::max);
    let map = Affine::translation(Vec3::new(hi[0] + delta - reach, 0.0, 0.0)) * turn;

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
        g.accuracy = recorded(ACC);
    }
    for f in &inner_f {
        let rec = d.face_mut(*f).unwrap();
        let (moved, uv) = rec.surface.transformed(&map).unwrap();
        assert_eq!(uv, UvMap::IDENTITY);
        rec.surface = moved;
    }
    let b = finish(d);

    // The outer +x face is the one whose box lies at x = 3; the void's faces at the
    // poking edge are the four whose boxes reach past it, the side faces those of height.
    let wall = b
        .faces()
        .find(|f| {
            !inner_f.contains(&f.id()) && {
                let bx = f.bounding_box().unwrap();
                bx.min().x > hi[0] - 0.1
            }
        })
        .unwrap()
        .id();
    let near: Vec<(FaceId, f64)> = b
        .faces()
        .filter(|f| inner_f.contains(&f.id()) && f.bounding_box().unwrap().max().x > hi[0])
        .map(|f| {
            let bx = f.bounding_box().unwrap();
            let side = bx.max().z - bx.min().z > 0.5;
            (f.id(), if side { delta * SQRT_2 } else { delta / SQRT_2 })
        })
        .collect();
    (b, wall, near)
}

/// The pair, lower id first.
fn pair(x: FaceId, y: FaceId) -> (FaceId, FaceId) {
    (x.min(y), x.max(y))
}

#[test]
fn a_void_poking_through_its_wall_is_found_past_its_reach_only() {
    // 10 acc: the wall crosses each near face.
    let (b, wall, near) = poking(10.0 * ACC);
    let f = found(&b, Scope::Full);
    let want: BTreeSet<_> = near.iter().map(|&(n, _)| pair(wall, n)).collect();
    let mut got = BTreeSet::new();
    for x in crosses(&f) {
        let Finding::FacesCross {
            a,
            b: c,
            witness,
            depth,
            allowed,
        } = x
        else {
            unreachable!()
        };
        // Pinned at exactly the tolerance until PF1179; the check now reads the one
        // coincidence reach the boolean reads: the tolerance and the rounding of the
        // copies past it at the largest coordinate the body's box reaches.
        assert_eq!(
            allowed.mm(),
            ACC + rounding_of_copies(reach_size(&b)).mm(),
            "{x:?}"
        );
        let truth = near.iter().find(|n| pair(wall, n.0) == (*a, *c)).unwrap().1;
        assert!(
            depth.lower() <= truth * (1.0 + 1e-9) && truth * (1.0 - 1e-9) <= depth.upper(),
            "{x:?}"
        );
        assert!((witness.x - 3.0).abs() <= 2.0 * ACC, "{x:?}");
        got.insert((*a, *c));
    }
    assert_eq!(got, want, "{:?} {:?}", f.list, f.undecided);
    assert_eq!(f.list.len(), 4, "{:?}", f.list);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);

    // acc: the side faces' depth sqrt 2 acc, just past the allowance. Whatever is said is
    // about the pairs.
    // A pair the crossing finds clean is a void touching its wall (PF1120).
    let (b, wall, near) = poking(ACC);
    let want: BTreeSet<_> = near.iter().map(|&(n, _)| pair(wall, n)).collect();
    let f = found(&b, Scope::Full);
    for x in &f.list {
        assert!(
            matches!(x, Finding::FacesCross { a, b, depth, .. }
                if want.contains(&(*a, *b)) && depth.lower() > ACC)
                || matches!(x, Finding::ShellsTouch { a, b, .. } if want.contains(&(*a, *b))),
            "{x:?}"
        );
    }
    for x in &f.undecided {
        assert!(
            matches!(x, Undecided::FacesCross { a, b, .. } | Undecided::ShellsTouch { a, b, .. }
                if want.contains(&(*a, *b))),
            "{x:?}"
        );
    }
    assert!(!f.is_clean());

    // acc / 10: depth within the allowance, no crossing; the void meets its wall within
    // coincidence at each near face, so its shell touches the skin there (PF1120).
    let (b, wall, near) = poking(ACC / 10.0);
    let want: BTreeSet<_> = near.iter().map(|&(n, _)| pair(wall, n)).collect();
    let f = found(&b, Scope::Full);
    let got: BTreeSet<_> = f
        .list
        .iter()
        .map(|x| match x {
            Finding::ShellsTouch { a, b, .. } => (*a, *b),
            o => panic!("not a touch: {o:?}"),
        })
        .collect();
    assert_eq!(got, want, "{:?} {:?}", f.list, f.undecided);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
}

#[test]
fn import_and_stitched_do_not_look_for_crossings() {
    let (b, _, _) = poking(10.0 * ACC);
    let full = found(&b, Scope::Full);
    for scope in [Scope::Import, Scope::Stitched] {
        let f = found(&b, scope);
        assert!(crosses(&f).is_empty(), "{scope:?}: {:?}", f.list);
        assert!(f.spent.work < full.spent.work);
    }
}

#[test]
fn valid_bodies_have_no_crossings() {
    for kind in [
        Kind::Block,
        Kind::Prism,
        Kind::Cylinder,
        Kind::Cone,
        Kind::Sphere,
        Kind::Torus,
        Kind::Holed,
        Kind::Cavity,
    ] {
        for (seed, size) in [(0, 1), (1, 1), (2, 1), (0, 2), (1, 3)] {
            let b = finish(generate(kind, seed, size).unwrap().draft);
            let f = found(&b, Scope::Full);
            assert!(
                f.is_clean(),
                "{kind:?} seed {seed} size {size}: {:?} {:?}",
                f.list,
                f.undecided
            );
        }
    }
}

/// Pairs of faces on one surface, and planes that meet, are settled by the short-cut in uv
/// (CF3b): on these valid bodies the search costs less than twice the Import scope (the
/// search in space alone cost up to a thousand times as much).
#[test]
fn one_surface_pairs_are_settled_in_uv() {
    for kind in [
        Kind::Block,
        Kind::Cylinder,
        Kind::Cone,
        Kind::Sphere,
        Kind::Torus,
        Kind::Cavity,
    ] {
        let b = finish(generate(kind, 1, 3).unwrap().draft);
        let import = found(&b, Scope::Import).spent.work;
        let doc = Document::with_resolution(b.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let cross = scx_check::faces_cross(&b, &mut cx).unwrap();
        assert!(cross.is_clean(), "{kind:?}");
        assert!(
            cross.spent.work < 2 * import,
            "{kind:?}: {import}, {}",
            cross.spent.work
        );
    }
}

#[test]
fn the_same_body_gives_the_same_findings() {
    let (b, _, _) = poking(10.0 * ACC);
    assert_eq!(found(&b, Scope::Full), found(&b, Scope::Full));
    let (b, _, _) = poking(ACC);
    assert_eq!(found(&b, Scope::Full), found(&b, Scope::Full));
}

/// A budget too small for the crossings leaves them undecided or ends `Exhausted`, and
/// never finds what is not there.
#[test]
fn a_small_budget_never_finds_a_false_crossing() {
    let (b, wall, near) = poking(10.0 * ACC);
    let want: BTreeSet<_> = near.iter().map(|&(n, _)| pair(wall, n)).collect();
    let full = found(&b, Scope::Full).spent.work;
    let import = found(&b, Scope::Stitched).spent.work;
    for limit in [import, import + 1, import + (full - import) / 4, full - 1] {
        match run(
            &b,
            &Settings::new().with_budget(limit),
            &Stop::new(),
            Scope::Full,
        ) {
            Err(CheckError::Exhausted { limit: l }) => assert_eq!(l, limit),
            Err(e) => panic!("{limit}: {e:?}"),
            Ok(f) => {
                for x in crosses(&f) {
                    let Finding::FacesCross { a, b, .. } = x else {
                        unreachable!()
                    };
                    assert!(want.contains(&(*a, *b)), "{limit}: {x:?}");
                }
                assert!(f.list.len() <= 4, "{limit}: {:?}", f.list);
                assert!(!f.is_clean(), "{limit}");
            }
        }
    }
}

/// `b` with every face on the exact spline copy of its surface.
fn on_nets(b: &Brep) -> Brep {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    for f in b.faces() {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        d.face_mut(f.id()).unwrap().surface = scx_surface::Surface::Nurbs(Arc::new(net));
    }
    for f in b.faces() {
        d.write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The gate's search (row PF13293) finds on the work it tells what it finds without a limit, and tells
/// the same work; one unit less ends it, as does any smaller budget, whatever was found by then.
#[test]
fn the_work_it_tells_is_the_work_it_needs() {
    let (poked, _, _) = poking(10.0 * ACC);
    let kinds = [
        Kind::Cylinder,
        Kind::Cone,
        Kind::Sphere,
        Kind::Torus,
        Kind::Cavity,
    ];
    let mut bodies: Vec<Brep> = kinds
        .map(|kind| finish(generate(kind, 1, 3).unwrap().draft))
        .into();
    // Two nets along a shared edge have a proof of their own kept for last.
    bodies.push(on_nets(&bodies[0]));
    bodies.push(on_nets(&bodies[4]));
    bodies.push(poked);
    for (i, b) in bodies.iter().enumerate() {
        let on = |limit: u64| {
            let doc = Document::with_resolution(b.resolution());
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::default(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::faces_cross(b, &mut cx)
        };
        let whole = on(u64::MAX).unwrap();
        let work = whole.spent.work;
        assert!(work > 1, "{i}");
        for more in [0, 1, work, 15 * work] {
            assert_eq!(on(work + more), Ok(whole.clone()), "{i}: {more}");
        }
        for limit in [0, 1, work / 4, work / 2, work - 1] {
            assert_eq!(on(limit), Err(CheckError::Exhausted { limit }), "{i}");
        }
    }
}

#[test]
fn a_stop_ends_it_cancelled() {
    let (b, _, _) = poking(10.0 * ACC);
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(&b, &Settings::new(), &stop, Scope::Full),
        Err(CheckError::Cancelled)
    );
}

/// `faces_cross_new` (row PF1445) asks only the pairs with a face not kept: with the void's
/// faces new it finds the wall's four crossings as `faces_cross` does; with the wall kept and
/// all but one near face kept, only that face's crossing; with every face kept it asks no
/// pair and spends nothing.
#[test]
fn kept_pairs_are_not_asked_again() {
    let (b, wall, near) = poking(10.0 * ACC);
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let whole = scx_check::faces_cross(&b, &mut cx).unwrap();
    let all: BTreeSet<FaceId> = b.faces().map(|f| f.id()).collect();
    let nears: BTreeSet<FaceId> = near.iter().map(|&(n, _)| n).collect();

    let outer: BTreeSet<FaceId> = all.iter().copied().filter(|f| !nears.contains(f)).collect();
    let fresh = scx_check::faces_cross_new(&b, &outer, &mut cx).unwrap();
    assert_eq!(fresh.list, whole.list);
    assert_eq!(fresh.list.len(), 4, "{:?}", fresh.list);
    assert!(fresh.undecided.is_empty(), "{:?}", fresh.undecided);

    let one = near[0].0;
    let mut kept = all.clone();
    kept.remove(&one);
    let single = scx_check::faces_cross_new(&b, &kept, &mut cx).unwrap();
    let got: Vec<_> = crosses(&single)
        .into_iter()
        .map(|x| match x {
            Finding::FacesCross { a, b: c, .. } => (*a, *c),
            _ => unreachable!(),
        })
        .collect();
    assert_eq!(got, vec![pair(wall, one)]);

    let none = scx_check::faces_cross_new(&b, &all, &mut cx).unwrap();
    assert!(none.is_clean(), "{:?} {:?}", none.list, none.undecided);
    assert_eq!(none.spent.work, 0);
}

/// `faces_cross_except` (row PF1465) asks every pair but those named, in either order: with
/// nothing named it finds what `faces_cross` finds; naming one crossing pair (high id first)
/// drops only that crossing; naming every crossing pair leaves the body clean.
#[test]
fn decided_pairs_are_not_asked() {
    let (b, _, _) = poking(10.0 * ACC);
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let whole = scx_check::faces_cross(&b, &mut cx).unwrap();
    let found: Vec<(FaceId, FaceId)> = crosses(&whole)
        .into_iter()
        .map(|x| match x {
            Finding::FacesCross { a, b: c, .. } => (*a, *c),
            _ => unreachable!(),
        })
        .collect();
    assert_eq!(found.len(), 4, "{:?}", whole.list);

    let none = scx_check::faces_cross_except(&b, &BTreeSet::new(), &mut cx).unwrap();
    assert_eq!(none.list, whole.list);
    assert_eq!(none.spent.work, whole.spent.work);

    let (a, c) = found[0];
    let one = scx_check::faces_cross_except(&b, &BTreeSet::from([(c, a)]), &mut cx).unwrap();
    let left: Vec<_> = crosses(&one)
        .into_iter()
        .map(|x| match x {
            Finding::FacesCross { a, b: c, .. } => (*a, *c),
            _ => unreachable!(),
        })
        .collect();
    assert_eq!(left, found[1..].to_vec());

    let every: BTreeSet<_> = found.iter().copied().collect();
    let clean = scx_check::faces_cross_except(&b, &every, &mut cx).unwrap();
    assert!(clean.is_clean(), "{:?} {:?}", clean.list, clean.undecided);
}

/// The largest coordinate `b`'s box reaches: the size the check reads the rounding of copies at.
fn reach_size(b: &Brep) -> f64 {
    b.bounding_box().map_or(0.0, |e| {
        [e.min(), e.max()]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0, |m: f64, x| m.max(x.abs()))
    })
}

/// Whether `x` is a face-pair finding, the one kind [`Scope::Feature`] leaves to
/// [`Scope::Full`] (PF2573).
fn face_pair(x: &Finding) -> bool {
    matches!(x, Finding::FacesCross { .. } | Finding::ShellsTouch { .. })
}

/// `b` with its lowest edge (the least top of its box, so on the outer box's floor)
/// recorded `mm` wide.
fn floor_edge_wide(b: &Brep, mm: f64) -> (Brep, EdgeId) {
    let top = |e: &scx_brep::Edge<'_>| e.bounding_box().unwrap().max().z;
    let e = b
        .edges()
        .min_by(|x, y| top(x).total_cmp(&top(y)))
        .unwrap()
        .id();
    let mut d = b.edit();
    d.edge_mut(e).unwrap().accuracy = recorded(mm);
    (finish(d), e)
}

/// PF2573: [`Scope::Feature`] asks every test of [`Scope::Full`] but the face pairs (the
/// pin's `CheckLevel::All` asks none). On the poking cavity, a real crossing past its reach
/// and nothing else, Full fails on the four crossings and Feature is clean at a fraction of
/// the work. With a floor edge of the outer box also recorded a fifth of a unit wide (past
/// the ratio limit), Feature is not clean, and only through that edge: its findings are
/// exactly Full's less the crossings. The void touching its wall within coincidence (a
/// `ShellsTouch` alone) is clean under Feature as well.
#[test]
fn feature_asks_everything_but_the_face_pairs() {
    let (b, _, _) = poking(10.0 * ACC);
    let full = found(&b, Scope::Full);
    assert_eq!(crosses(&full).len(), 4, "{:?}", full.list);
    let feature = found(&b, Scope::Feature);
    assert!(
        feature.is_clean(),
        "{:?} {:?}",
        feature.list,
        feature.undecided
    );
    assert!(feature.spent.work < full.spent.work);

    let (b, e) = floor_edge_wide(&b, 0.2);
    let full = found(&b, Scope::Full);
    assert_eq!(crosses(&full).len(), 4, "{:?}", full.list);
    let feature = found(&b, Scope::Feature);
    let [Finding::WideEdge { edge, .. }] = feature.list[..] else {
        panic!("{:?}", feature.list);
    };
    assert_eq!(edge, e);
    let rest: Vec<Finding> = full
        .list
        .iter()
        .filter(|x| !face_pair(x))
        .copied()
        .collect();
    assert_eq!(feature.list, rest);
    assert!(
        feature.undecided.iter().all(|u| full.undecided.contains(u)),
        "{:?}",
        feature.undecided
    );

    let (b, _, _) = poking(ACC / 10.0);
    assert!(found(&b, Scope::Full).list.iter().all(face_pair));
    let feature = found(&b, Scope::Feature);
    assert!(
        feature.is_clean(),
        "{:?} {:?}",
        feature.list,
        feature.undecided
    );
}

/// PF2573: on bodies with no face pair to find, Feature and Full agree finding for finding
/// and spend the same work but the pairs': the valid testkit bodies are clean under both,
/// and a block with one edge recorded wide fails both on that edge alone.
#[test]
fn feature_and_full_agree_where_no_faces_cross() {
    for kind in [
        Kind::Block,
        Kind::Cylinder,
        Kind::Torus,
        Kind::Holed,
        Kind::Cavity,
    ] {
        let b = finish(generate(kind, 1, 1).unwrap().draft);
        let (full, feature) = (found(&b, Scope::Full), found(&b, Scope::Feature));
        assert!(
            full.is_clean() && feature.is_clean(),
            "{kind:?}: {full:?} {feature:?}"
        );
        assert!(feature.spent.work <= full.spent.work, "{kind:?}");
    }
    let (b, e) = floor_edge_wide(&finish(generate(Kind::Block, 0, 1).unwrap().draft), 0.2);
    let (full, feature) = (found(&b, Scope::Full), found(&b, Scope::Feature));
    assert!(!feature.list.is_empty());
    assert_eq!(full.list, feature.list);
    assert_eq!(full.undecided, feature.undecided);
    assert!(
        feature
            .list
            .iter()
            .all(|x| matches!(x, Finding::WideEdge { edge, .. } if *edge == e)),
        "{:?}",
        feature.list
    );
}

/// PF2575: `check_since` at `Scope::Feature` asks the face pairs an edit could have changed.
/// The poking cavity read as an edit of the cavity it was made from (the void's eight
/// vertices, twelve edges and six faces moved): the four crossings `Scope::Full` finds are
/// found, though plain `Scope::Feature` asks no pair; only pairs with a void face are asked
/// (none of the outer box's six against each other); and the same body read as an edit of
/// itself asks no pair at all.
#[test]
fn an_edit_that_makes_faces_cross_is_caught_since_its_base() {
    let base = finish(generate(Kind::Cavity, 0, 1).unwrap().draft);
    let (b, wall, near) = poking(10.0 * ACC);
    let full = found(&b, Scope::Full);
    let full_cross: Vec<&Finding> = crosses(&full);
    assert_eq!(full_cross.len(), 4, "{:?}", full.list);
    assert!(crosses(&found(&b, Scope::Feature)).is_empty());

    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let since = scx_check::check_since(&b, &base, None, &[], &mut cx, Scope::Feature).unwrap();
    assert_eq!(crosses(&since), full_cross);
    for &(n, _) in &near {
        assert!(
            crosses(&since).iter().any(
                |x| matches!(x, Finding::FacesCross { a, b: c, .. } if (*a, *c) == pair(wall, n))
            ),
            "{n:?}"
        );
    }

    let moved: BTreeSet<FaceId> = b.changed_since(&base).unwrap().faces.into_iter().collect();
    assert_eq!(moved.len(), 6);
    let asked = scx_check::pairs_since(&b, &base);
    assert!(!asked.is_empty());
    assert!(
        asked
            .iter()
            .all(|(x, y)| moved.contains(x) || moved.contains(y)),
        "{asked:?}"
    );
    assert!(asked.len() < scx_check::pairs_since(&b, &nothing()).len());

    assert!(scx_check::pairs_since(&b, &b).is_empty());
    let same = scx_check::check_since(&b, &b, None, &[], &mut cx, Scope::Feature).unwrap();
    assert!(crosses(&same).is_empty());
    assert_eq!(same.list, found(&b, Scope::Feature).list);
}

/// The empty body: a base every face of a body is new against.
fn nothing() -> Brep {
    finish(scx_brep::Draft::new())
}

/// Feature asks of `b` as an edit of `base`, with `cross`.
fn since(b: &Brep, base: &Brep, cross: &[CrossProof]) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check_since(b, base, None, cross, &mut cx, Scope::Feature).unwrap()
}

/// PF2597 (research 101): a proof whose body is not the one checked proves nothing. A proof
/// made on the unpoked cavity naming every one of its pairs, handed to the check of the
/// poking cavity: the void's faces differ from the proof's body, so every pair with one of
/// them is asked and the four crossings are found as without the proof. The same proof
/// with every pair of the poking body itself, made on that body, is taken for every pair
/// (a live proof is believed; the op is answerable for it), and named in `pairs_taken`.
#[test]
fn a_stale_proof_cannot_hide_a_crossing() {
    let base = finish(generate(Kind::Cavity, 0, 1).unwrap().draft);
    let (b, _, near) = poking(10.0 * ACC);
    let full_cross = crosses(&found(&b, Scope::Full)).len();
    assert_eq!(full_cross, 4);

    let every = |x: &Brep| {
        let all = scx_check::pairs_since(x, &nothing());
        CrossProof::new(x, all.into_iter().map(|p| (p, CrossWhy::Met)))
    };
    let stale = every(&base);
    assert_eq!(
        crosses(&since(&b, &base, std::slice::from_ref(&stale))).len(),
        4
    );
    let (asked, taken) = scx_check::pairs_taken(&b, &base, &[stale]);
    assert_eq!(asked, scx_check::pairs_since(&b, &base));
    assert!(taken.iter().all(|(_, w)| *w == Taken::Tube));

    // a proof on the right body, with an edge of one void face recorded anew after it:
    // the faces at that edge are asked again, every other pair is still taken
    let face = near[0].0;
    let edge = b
        .face(face)
        .unwrap()
        .loops()
        .next()
        .unwrap()
        .uses()
        .next()
        .unwrap()
        .edge()
        .id();
    let at: BTreeSet<FaceId> = b.edge(edge).unwrap().fins().map(|f| f.face).collect();
    let mut d = b.edit();
    d.edge_mut(edge).unwrap().accuracy = recorded(2.0 * ACC);
    let after = finish(d);
    let live = every(&b);
    let (asked, _) = scx_check::pairs_taken(&after, &base, std::slice::from_ref(&live));
    assert!(!asked.is_empty());
    assert!(
        asked.iter().all(|(x, y)| at.contains(x) || at.contains(y)),
        "{asked:?}"
    );

    let (asked, taken) = scx_check::pairs_taken(&b, &base, std::slice::from_ref(&live));
    assert!(asked.is_empty(), "{asked:?}");
    assert!(taken.iter().all(|(_, w)| *w == Taken::Proof(CrossWhy::Met)));
    assert!(crosses(&since(&b, &base, &[live])).is_empty());
}

/// A rounded square, 20 mm, corners of 4 mm, extruded 10 mm: each corner's cylinder wall
/// meets its two flat walls along tangent lines, and the tube lemma (research 101) takes
/// those eight pairs from their surfaces: each plane lies at the radius from the axis. The
/// caps cross the axis, so their pairs with the corners are asked. Feature with the lemma
/// finds what Full finds on the face pairs (nothing).
#[test]
fn a_round_against_its_flat_supports_is_taken_by_the_tube_lemma() {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let (s, r) = (20.0, 4.0);
    let segs = vec![
        Segment::line(p(r, 0.0), p(s - r, 0.0)),
        Segment::arc(p(s - r, r), p(s - r, 0.0), p(s, r), Sense::Forward),
        Segment::line(p(s, r), p(s, s - r)),
        Segment::arc(p(s - r, s - r), p(s, s - r), p(s - r, s), Sense::Forward),
        Segment::line(p(s - r, s), p(r, s)),
        Segment::arc(p(r, s - r), p(r, s), p(0.0, s - r), Sense::Forward),
        Segment::line(p(0.0, s - r), p(0.0, r)),
        Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let mm = Length::from_mm;
    let made = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc).unwrap();
    let b = made.body;
    let walls = &made.faces.walls[0];
    let (asked, taken) = scx_check::pairs_taken(&b, &nothing(), &[]);
    let tube: BTreeSet<(FaceId, FaceId)> = taken
        .iter()
        .filter(|(_, w)| *w == Taken::Tube)
        .map(|(p, _)| *p)
        .collect();
    let want: BTreeSet<(FaceId, FaceId)> = (0..8)
        .filter(|i| i % 2 == 1)
        .flat_map(|i| {
            [
                pair(walls[i], walls[i - 1]),
                pair(walls[i], walls[(i + 1) % 8]),
            ]
        })
        .collect();
    assert_eq!(tube, want);
    assert_eq!(taken.len(), 8);
    for cap in [made.faces.start, made.faces.end] {
        for i in (1..8).step_by(2) {
            assert!(asked.contains(&pair(cap, walls[i])), "{cap:?} {i}");
        }
    }
    let full = found(&b, Scope::Full);
    let with = since(&b, &nothing(), &[]);
    let pairs = |f: &Findings| f.list.iter().filter(|x| face_pair(x)).count();
    assert_eq!(pairs(&with), pairs(&full));
    assert_eq!(pairs(&full), 0);
}

/// A rod of the ring's tube, its axis meeting the ring's centre circle but for a lean of 1e-9
/// (row PF7390): its wall is cut off half a millimetre past the points where the two tubes touch,
/// so all it holds of their crossing is a stretch where they cross at an angle. The two walls are
/// reported, with nothing left open.
#[test]
fn a_rod_through_a_rings_wall_beside_where_they_touch_crosses_it() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let ring = made::torus(&Frame::WORLD, mm(10.0), mm(1.0), &doc)
        .unwrap()
        .body;
    let along = Vec3::new(1.0, 0.0, 1e-9);
    let from = Point3::new(-14.0, 0.0, -4e-9);
    let rod = Frame::new(from, along, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let rod = made::cylinder(&rod, mm(1.0), mm(3.5), &doc).unwrap().body;
    let (both, _) = scx_brep::compound(&[&ring, &rod], &doc).unwrap();
    let f = found(&both, Scope::Full);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    let walls = |id: FaceId| {
        let s = both.face(id).unwrap().surface().clone();
        !matches!(s, scx_surface::Surface::Plane(_))
    };
    assert!(
        crosses(&f)
            .iter()
            .any(|x| matches!(x, Finding::FacesCross { a, b, .. } if walls(*a) && walls(*b))),
        "{:?}",
        f.list
    );
}

/// Review 1383X: the pairs of an edit for a caller that pays are [`scx_check::pairs_since`]'s, and every
/// look is paid for before it is taken: a payer that ends the search after `k` units has seen no more
/// than `k` pairs, those thrown away among them.
#[test]
fn pairs_since_by_pays_before_each_look() {
    let base = finish(generate(Kind::Cavity, 0, 1).unwrap().draft);
    let (b, wall, _) = poking(10.0 * ACC);
    for from in [&base, &nothing(), &b] {
        let all = scx_check::pairs_since(&b, from);
        let run = |limit: usize, keep: &dyn Fn(FaceId, FaceId) -> bool| {
            let (mut paid, mut seen) = (0, 0);
            let pay = |n: usize| {
                // nothing is looked at for the payment that is refused
                if paid + n > limit {
                    return Err(());
                }
                paid += n;
                Ok(())
            };
            let found = scx_check::pairs_since_by(&b, from, pay, |x, y| {
                seen += 1;
                keep(x.id(), y.id())
            });
            (found, paid, seen)
        };
        let (found, whole, seen) = run(usize::MAX, &|_, _| true);
        assert_eq!(found.as_ref(), Ok(&all));
        assert!(seen >= all.len());
        let of_wall = all.iter().copied().filter(|&(x, y)| x == wall || y == wall);
        let (found, paid, _) = run(usize::MAX, &|x, y| x == wall || y == wall);
        assert_eq!((found, paid), (Ok(of_wall.collect()), whole));
        // none kept, the same paid and seen
        assert_eq!(run(usize::MAX, &|_, _| false), (Ok(vec![]), whole, seen));
        // a body against itself shares every table: nothing is read and nothing paid
        assert_eq!(whole == 0, core::ptr::eq(from, &b));
        for limit in 0..whole {
            let (found, paid, by_then) = run(limit, &|_, _| false);
            assert_eq!(found, Err(()));
            assert!(paid <= limit && by_then <= paid.min(seen), "{limit}");
            // the pairs left are paid for one by one, none of them seen yet
            assert!(by_then + (whole - paid) >= seen, "{by_then} on {limit}");
        }
    }
}

/// The boxes looked at that no other meets are paid for too: a changed face alone in its corner is not free.
#[test]
fn a_search_that_finds_no_pair_is_paid_for() {
    let b = finish(generate(Kind::Cavity, 0, 1).unwrap().draft);
    let (mut paid, faces) = (0, b.faces().len());
    let pay = |n: usize| {
        paid += n;
        Ok::<_, ()>(())
    };
    let none = scx_check::pairs_since_by(&b, &nothing(), pay, |_, _| false);
    assert_eq!(none, Ok(vec![]));
    let records = faces + b.edges().len() + b.vertices().len();
    // itself, and a box over it, at the least
    assert!(paid >= records + 3 * faces, "{paid}");
}

/// Review 1383X: a list of pairs costs a unit each before any is asked, those of faces the body lacks too,
/// and a stop is heard while it is read.
#[test]
fn a_list_of_absent_faces_is_paid_for() {
    let (b, wall, near) = poking(10.0 * ACC);
    let absent = [pair(wall, near[0].0); 1000];
    let within = |list: &[(FaceId, FaceId)], b: &Brep, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let told = scx_check::faces_touch_pairs_within(b, list, 1 << 16, &mut budget, stop);
        (told, budget.used())
    };
    let none = (Ok((vec![], vec![])), 1000);
    assert_eq!(within(&absent, &nothing(), 1000, &Stop::new()), none);
    let short = (Err(CheckError::Exhausted { limit: 10 }), 11);
    assert_eq!(within(&absent, &nothing(), 10, &Stop::new()), short);
    let stop = Stop::new();
    stop.set();
    let stopped = (Err(CheckError::Cancelled), 0);
    assert_eq!(within(&absent, &nothing(), 1000, &stop), stopped);
    // and one there is asked as ever
    let one = [pair(wall, near[0].0)];
    let (told, used) = within(&one, &b, u64::MAX, &Stop::new());
    assert_eq!(told.unwrap().0.len(), 1);
    assert!(used > 1);
}

/// Two rods of radius 1.5 whose axes stand 2.1 zones apart, the first's top rim holding a vertex
/// recorded at 1.0575 zones: at that reach their walls are one band, at the coincidence they are two
/// walls that cross on two rulings (row PF9413). The rods share a height, so the rulings run inside
/// both walls half of it deep. 1.2 and 2 zones deep are found, and a millimetre; 0.8 zone, under the
/// reach, is not, nor is it left open.
#[test]
fn two_walls_that_cross_beside_a_loose_vertex_are_still_found() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let zone = doc.resolution().zone().mm();
    let rod = |y: f64, z: f64| {
        let f = Frame::new(
            Point3::new(0.0, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        made::cylinder(&f.unwrap(), mm(1.5), mm(3.0), &doc)
            .unwrap()
            .body
    };
    for (deep, crossing) in [
        (0.8 * zone, false),
        (1.2 * zone, true),
        (2.0 * zone, true),
        (1.0, true),
    ] {
        let (low, high) = (rod(0.0, 0.0), rod(-2.1 * zone, 3.0 - 2.0 * deep));
        let (both, _) = scx_brep::compound(&[&low, &high], &doc).unwrap();
        let mut d = both.edit();
        let rim: Vec<VertexId> = d
            .vertices()
            .filter(|v| (v.point() - Point3::new(1.5, 0.0, 3.0)).length() < 1e-9)
            .map(|v| v.id())
            .collect();
        let [v] = rim[..] else { panic!("{rim:?}") };
        d.vertex_mut(v).unwrap().accuracy = recorded(1.0575 * zone);
        let b = finish(d);
        let f = found(&b, Scope::Full);
        let wall = |id: FaceId| {
            let s = b.face(id).unwrap().surface();
            matches!(s, scx_surface::Surface::Cylinder(_))
        };
        let of_walls: Vec<(f64, f64, f64)> = f
            .list
            .iter()
            .filter_map(|x| match x {
                Finding::FacesCross {
                    a,
                    b,
                    depth,
                    allowed,
                    ..
                } if wall(*a) && wall(*b) => Some((depth.lower(), depth.upper(), allowed.mm())),
                _ => None,
            })
            .collect();
        let open = f
            .undecided
            .iter()
            .any(|x| matches!(x, Undecided::FacesCross { a, b, .. } if wall(*a) && wall(*b)));
        assert!(!open, "{deep:e}: {:?}", f.undecided);
        if !crossing {
            assert!(of_walls.is_empty(), "{deep:e}: {of_walls:?}");
            continue;
        }
        let [(lower, upper, allowed)] = of_walls[..] else {
            panic!("{deep:e}: {:?} {:?}", f.list, f.undecided)
        };
        assert!(allowed > 1.05 * zone, "{allowed:e}");
        assert!(
            lower > allowed && lower <= deep * (1.0 + 1e-6) && upper >= deep * (1.0 - 1e-6),
            "{deep:e}: {lower:e} to {upper:e}"
        );
    }
}

/// `b` checked as an edit of `base` by `check_edit`, or with its pairs of faces by `check_since`.
pub(crate) fn edited(
    b: &Brep,
    base: &Brep,
    earlier: Option<&Findings>,
    pairs: Option<&[CrossProof]>,
    proofs: Proofs,
) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match pairs {
        Some(cross) => scx_check::check_since(b, base, earlier, cross, &mut cx, Scope::Feature),
        None => scx_check::check_edit(b, base, earlier, &mut cx, Scope::Feature),
    }
    .unwrap()
}

/// The pairs of faces a check says cross, found now or before.
fn crossing(f: &Findings) -> BTreeSet<(FaceId, FaceId)> {
    let all = f.list.iter().chain(&f.carried);
    all.filter_map(|x| match *x {
        Finding::FacesCross { a, b, .. } => Some(pair(a, b)),
        _ => None,
    })
    .collect()
}

/// `b` with another record on `edge`.
pub(crate) fn touched(b: &Brep, edge: EdgeId, mm: f64) -> Brep {
    let mut d = b.edit();
    d.edge_mut(edge).unwrap().accuracy = recorded(mm);
    finish(d)
}

/// The edge of `face` that no face of `but` has.
fn edge_of(b: &Brep, face: FaceId, but: &[FaceId]) -> EdgeId {
    b.edges()
        .find(|e| e.fins().any(|f| f.face == face) && !e.fins().any(|f| but.contains(&f.face)))
        .unwrap()
        .id()
}

/// A body whose faces cross is proved by no chain of checks of its edits, whatever the first one asked, and whether
/// or not one between asked its pairs of faces. Where the first one told the crossings, every later one tells them.
#[test]
fn no_chain_of_checks_proves_a_body_whose_faces_cross() {
    let (b, wall, near) = poking(10.0 * ACC);
    let known: BTreeSet<_> = near.iter().map(|&(f, _)| pair(wall, f)).collect();
    let away = b.faces().map(|f| f.id()).find(|f| {
        let bx = b.face(*f).unwrap().bounding_box().unwrap();
        bx.max().x < 0.1
    });
    // an edit of a face that crosses nothing
    let other = touched(&b, edge_of(&b, away.unwrap(), &[wall]), 2.0 * ACC);
    let first = |proofs: Proofs, scope: Scope| {
        run(
            &b,
            &Settings::new().with_proofs(proofs),
            &Stop::new(),
            scope,
        )
        .unwrap()
    };
    for (proofs, scope, tells) in [
        (Proofs::Prove, Scope::Full, true),
        (Proofs::Prove, Scope::Feature, false),
        (Proofs::Prove, Scope::Import, false),
        (Proofs::Sample, Scope::Full, true),
        (Proofs::Sample, Scope::Feature, false),
    ] {
        let told = first(proofs, scope);
        assert_eq!(crossing(&told) == known, tells, "{proofs:?} {scope:?}");
        for now in [&b, &other] {
            let name = format!("{proofs:?} {scope:?} {}", std::ptr::eq(now, &raw const b));
            let narrow = edited(now, &b, Some(&told), None, Proofs::Prove);
            let twice = edited(now, now, Some(&narrow), None, Proofs::Prove);
            for (earlier, base) in [(&told, &b), (&narrow, now), (&twice, now)] {
                let since = edited(now, base, Some(earlier), Some(&[]), Proofs::Prove);
                assert!(!since.is_proved(), "{name}");
                let again = edited(now, now, Some(&since), Some(&[]), Proofs::Prove);
                assert!(!again.is_proved(), "{name}");
                let edit = edited(now, now, Some(&since), None, Proofs::Prove);
                assert!(!edit.is_proved(), "{name}");
                if tells {
                    for f in [&since, &again, &edit] {
                        assert_eq!(crossing(f), known, "{name}");
                    }
                }
            }
            if tells {
                assert_eq!(crossing(&narrow), known, "{name}");
                assert!(!narrow.is_proved(), "{name}");
            }
        }
    }
    for pairs in [None, Some(&[][..])] {
        assert!(!edited(&b, &b, None, pairs, Proofs::Prove).is_proved());
    }
}

/// The pairs of faces a check leaves undecided.
fn open_pairs(f: &Findings) -> Vec<&Undecided> {
    let of = |u: &&Undecided| {
        matches!(
            u,
            Undecided::FacesCross { .. }
                | Undecided::ShellsTouch { .. }
                | Undecided::SsiRefused { .. }
                | Undecided::FacesTangent { .. }
        )
    };
    f.undecided.iter().filter(of).collect()
}

/// Whether one of those ran out of its budget.
fn ran_short(f: &Findings) -> bool {
    open_pairs(f).iter().any(|u| u.ran_short())
}

/// A first check whose pairs of faces ran short hands that on: no grant gives a chain that proves the body.
#[test]
fn a_pair_search_that_ran_short_is_handed_on() {
    let (b, wall, near) = poking(10.0 * ACC);
    let known: BTreeSet<_> = near.iter().map(|&(f, _)| pair(wall, f)).collect();
    let free = found(&b, Scope::Full);
    assert_eq!(crossing(&free), known);
    let (mut short, step) = (0, (free.spent.work / 400).max(1));
    for grant in (0..=free.spent.work).step_by(usize::try_from(step).unwrap()) {
        let settings = Settings::new().with_budget(grant);
        let Ok(told) = run(&b, &settings, &Stop::new(), Scope::Full) else {
            continue;
        };
        assert!(!told.is_proved(), "{grant}");
        let narrow = edited(&b, &b, Some(&told), None, Proofs::Prove);
        let since = edited(&b, &b, Some(&narrow), Some(&[]), Proofs::Prove);
        for f in [&narrow, &since] {
            assert!(!f.is_proved(), "{grant}");
            assert_eq!(crossing(f), crossing(&told), "{grant}");
            assert_eq!(open_pairs(f), open_pairs(&told), "{grant}");
            let is_short =
                |u: &Undecided| matches!(u, Undecided::RadialOrder { .. }) && u.ran_short();
            let order = told.undecided.iter().any(is_short);
            assert!(f.ran_short() || !(order || ran_short(&told)), "{grant}");
        }
        short += usize::from(ran_short(&told));
    }
    assert!(short > 0);
}

/// An edit that moves the crossing faces apart takes the crossings away: a check of the pairs of faces finds none and
/// proves the body as the whole check does, and one that asks no pair says that they are unasked, and hands it on.
#[test]
fn a_crossing_whose_face_is_edited_is_not_told_again() {
    let (was, wall, near) = poking(10.0 * ACC);
    let (now, _, _) = poking_by(-0.5);
    let moved = scx_check::faces_since(&now, &was);
    assert!(!moved.contains(&wall) && near.iter().all(|(f, _)| moved.contains(f)));
    let whole = found(&now, Scope::Full);
    assert!(whole.is_proved(), "{whole:?}");
    let told = found(&was, Scope::Full);
    let since = edited(&now, &was, Some(&told), Some(&[]), Proofs::Prove);
    assert!(since.is_proved(), "{since:?}");

    let narrow = edited(&now, &was, Some(&told), None, Proofs::Prove);
    assert!(narrow.is_clean() && !narrow.is_proved(), "{narrow:?}");
    let owed: BTreeSet<_> = (narrow.unchecked.iter())
        .filter(|x| x.1 == scx_num::cert::Owed::CrossPairs)
        .map(|x| x.0)
        .collect();
    assert!(owed.contains(&scx_brep::Entity::Face(wall)), "{owed:?}");
    for pairs in [None, Some(&[][..])] {
        let next = edited(&now, &now, Some(&narrow), pairs, Proofs::Prove);
        assert!(next.is_clean() && !next.is_proved(), "{next:?}");
    }
}

/// On a body with no fault the chain is proved as long as every pair of faces was asked: an edit whose check asks none
/// leaves those of the faces it touched unasked, and a later check says so.
#[test]
fn the_pairs_of_faces_an_edit_left_unasked_are_owed_later() {
    let (b, wall, _) = poking_by(-0.5);
    let edge = edge_of(&b, wall, &[]);
    let (one, told) = (touched(&b, edge, 2.0 * ACC), found(&b, Scope::Full));
    assert!(told.is_proved());
    let same = edited(&b, &b, Some(&told), None, Proofs::Prove);
    assert!(edited(&b, &b, Some(&same), Some(&[]), Proofs::Prove).is_proved());
    let asked = edited(&one, &b, Some(&told), Some(&[]), Proofs::Prove);
    assert!(asked.is_proved(), "{asked:?}");
    assert!(edited(&one, &one, Some(&asked), Some(&[]), Proofs::Prove).is_proved());

    let unasked = edited(&one, &b, Some(&told), None, Proofs::Prove);
    // it is proved for what that check asks
    assert!(unasked.is_proved(), "{unasked:?}");
    let later = edited(&one, &one, Some(&unasked), Some(&[]), Proofs::Prove);
    assert!(later.is_clean() && !later.is_proved(), "{later:?}");
    let owes = |f: FaceId| {
        let at = (scx_brep::Entity::Face(f), scx_num::cert::Owed::CrossPairs);
        later.unchecked.contains(&at)
    };
    assert!(owes(wall), "{:?}", later.unchecked);
}

/// A proof that a pair is as an operand's check passed it stands only on that check's result. Where it found a
/// crossing, did not ask the pairs of faces, or was not handed in, the pair is asked. It is so too where the edit
/// touched every edge, and nothing else of the body before is left to owe.
#[test]
fn an_inherited_pair_is_asked_where_the_base_had_a_crossing() {
    let (b, wall, near) = poking(10.0 * ACC);
    let known: BTreeSet<_> = near.iter().map(|&(f, _)| pair(wall, f)).collect();
    let now = touched(&b, edge_of(&b, wall, &[]), 2.0 * ACC);
    assert!(scx_check::faces_since(&now, &b).contains(&wall));
    let all = known.iter().map(|&p| (p, CrossWhy::Inherited));
    let proofs = [CrossProof::new(&now, all)];
    let told = found(&b, Scope::Full);
    let since = edited(&now, &b, Some(&told), Some(&proofs), Proofs::Prove);
    assert_eq!(crossing(&since), known);
    // nobody has said that the operand's pairs are clear, so the four are asked and found here too
    let without = edited(&now, &b, None, Some(&proofs), Proofs::Prove);
    assert_eq!(crossing(&without), known);
    assert!(!without.is_proved());

    let mut d = b.edit();
    for e in b.edges() {
        d.edge_mut(e.id()).unwrap().accuracy = recorded(2.0 * ACC);
    }
    let now = finish(d);
    assert_eq!(scx_check::faces_since(&now, &b).len(), b.faces().count());
    let all = known.iter().map(|&p| (p, CrossWhy::Inherited));
    let proofs = [CrossProof::new(&now, all)];
    let scopes = [Scope::Import, Scope::Feature, Scope::Full];
    let told = scopes.map(|scope| found(&b, scope));
    for earlier in std::iter::once(None).chain(told.iter().map(Some)) {
        let first = edited(&now, &b, earlier, Some(&proofs), Proofs::Prove);
        let next = edited(&now, &now, Some(&first), Some(&[]), Proofs::Prove);
        for f in [&first, &next] {
            assert_eq!(crossing(f), known, "{:?}", earlier.map(|f| &f.list));
            assert!(!f.is_proved());
        }
    }
}
