// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel `repair.rs` sew test (PF3018, batch B23) on [`repair`]'s sew step, on
//! `sew.rs`'s box and lid in a document of zone 1e-4 mm. (Its
//! `repairs_off_vertex_curve_endpoints_near_other_topology_and_stale_trims` is `snap_ends.rs`'s
//! `ends_off_a_vertex_whose_ball_reaches_the_slot_wall_are_snapped`, the same notched block,
//! with its stale-trim tests.)
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, RegionId, ShellRecord, VertexId};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{OnItemFailure, Step, repair};
use scx_stitch::{Want, gather, open_edges, stitch};
use scx_testkit::bodies::made;

fn doc() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(1e-4)).unwrap())
}

fn with_cx<T>(d: &Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `body`'s faces, each its own sheet, the top (`top`) moved by each of `moves` in turn.
fn sheets(body: &Brep, top: scx_brep::FaceId, moves: &[Affine], d: &Document) -> Vec<(bool, Brep)> {
    body.faces()
        .map(|f| {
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
            let is_top = f.id() == top;
            if is_top {
                for m in moves {
                    dr.transform(m, d).unwrap();
                }
            }
            (is_top, dr.finish(d).map_err(|u| u.cause).unwrap().0)
        })
        .collect()
}

/// The open 10 x 20 x 30 box and its lid lifted 0.049 and tilted up about its edge x = 0 by
/// 0.00015 rad: 0.049 above the rim at x = 0, 0.049 + 10 sin 0.00015 (about 0.0505) at
/// x = 10. One body of two pieces, eight free edges.
fn tilted_lid(d: &Document) -> Brep {
    let made = made::block(&Frame::WORLD, [10.0, 20.0, 30.0].map(Length::from_mm), d).unwrap();
    let moves = [
        Affine::translation(Vec3::new(0.0, 0.0, 0.049)),
        Affine::rotation(
            Point3::new(0.0, 10.0, 30.049),
            Vec3::new(0.0, 1.0, 0.0),
            -0.00015,
        )
        .unwrap(),
    ];
    let all = sheets(&made.body, made.faces.top, &moves, d);
    let walls: Vec<&Brep> = all.iter().filter(|(t, _)| !t).map(|(_, b)| b).collect();
    let lid = &all.iter().find(|(t, _)| *t).unwrap().1;
    let open = with_cx(d, |cx| stitch(&walls, Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    with_cx(d, |cx| gather(&[&open, lid], cx)).unwrap().body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's `stitching_that_closes_unpaired_free_edges_clears_holes_from_report`
/// (`crates/kernel-solidcore/src/repair.rs`): the tilted lid's gaps run from 0.049 to about
/// 0.0505. SolidCraft asks 0.05 and its app's stitch widens that by 5% (`stitch_no_worse`, app
/// policy); scx sews exactly the gap asked. Asked 0.05, the edge x = 0 is sewn and the rest
/// stay open (named too far); asked the widest gap widened by 5% as SolidCraft does, the box
/// closes: no open edge (SolidCraft's no stale holes), six faces, a solid of volume within
/// the lid's wedge of 6000 (6000..6015), the check clean.
#[test]
fn stitching_that_closes_unpaired_free_edges_clears_holes_from_report() {
    let d = doc();
    let b = tilted_lid(&d);
    assert_eq!(open_edges(&b).len(), 8);
    let run = |gap: f64| {
        with_cx(&d, |cx| {
            repair(
                &b,
                &[
                    Step::Heal,
                    Step::Sew {
                        gap: Length::from_mm(gap),
                    },
                ],
                OnItemFailure::Skip,
                cx,
            )
        })
    };
    let short = run(0.05).unwrap();
    assert!(!open_edges(&short.body).is_empty());
    assert!(!short.report.skipped.is_empty());
    let widest = 0.049 + 10.0 * scx_num::fmath::sin(0.00015);
    let closed = run(widest * 1.05).unwrap();
    assert!(open_edges(&closed.body).is_empty());
    assert!(
        closed.report.skipped.is_empty(),
        "{:?}",
        closed.report.skipped
    );
    assert_eq!(closed.body.faces().count(), 6);
    let full = with_cx(&d, |cx| scx_check::check(&closed.body, cx, Scope::Full)).unwrap();
    assert!(full.is_clean(), "{:?} {:?}", full.list, full.undecided);
    assert_eq!(full.class, Class::Solid);
    let v = volume(&closed.body);
    assert!((6000.0..=6015.0).contains(&v), "{v}");
}
