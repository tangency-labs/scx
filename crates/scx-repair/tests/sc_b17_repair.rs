// Written for solidcorex. Apache-2.0.
//! SolidCraft's repair after a stitch that left a gap (PF3018 batch B17; SolidCraft
//! `crates/kernel-solidcore/src/repair.rs::post_stitch_gap_repair_merges_report_and_sews_cleanly`
//! at 3ca17ff6e4), restated on [`repair`]'s step list: the open box and its lid 0.03 mm above,
//! healed, sewn within 0.2 mm and its gaps held: one closed solid that passes a full check.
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
use scx_num::vector3d::Vec3;
use scx_repair::{OnItemFailure, Step, repair};
use scx_stitch::{Want, gather, stitch};
use scx_testkit::bodies::made;

/// The zone of the fixture: SolidCraft's 0.2 mm repair gap is under its ratio limit (1000
/// zones; a coarser gap is refused by name, `Gap`).
const ZONE: f64 = 2.5e-4;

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

/// `body`'s faces, each its own sheet, the top (`top`) moved by `lift` in z.
fn sheets(body: &Brep, top: scx_brep::FaceId, lift: f64, d: &Document) -> Vec<(bool, Brep)> {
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
                dr.transform(&Affine::translation(Vec3::new(0.0, 0.0, lift)), d)
                    .unwrap();
            }
            (is_top, dr.finish(d).map_err(|u| u.cause).unwrap().0)
        })
        .collect()
}

/// The 10 x 20 x 30 box's walls and floor stitched into one open sheet, and its lid `lift`
/// above it: one body of two pieces.
fn lidded(lift: f64, d: &Document) -> Brep {
    let made = made::block(&Frame::WORLD, [10.0, 20.0, 30.0].map(Length::from_mm), d).unwrap();
    let all = sheets(&made.body, made.faces.top, lift, d);
    let walls: Vec<&Brep> = all.iter().filter(|(t, _)| !t).map(|(_, b)| b).collect();
    let lid = &all.iter().find(|(t, _)| *t).unwrap().1;
    let open = with_cx(d, |cx| stitch(&walls, Want::Sheets, cx)).unwrap();
    with_cx(d, |cx| gather(&[&open.done.body, lid], cx))
        .unwrap()
        .body
}

/// SolidCraft's `post_stitch_gap_repair_merges_report_and_sews_cleanly`: the lidded box with
/// a 0.03 mm lid gap, repaired as SolidCraft's Repair Part with a 0.2 mm gap and the heal
/// first: heal, sew, and the gaps held. It comes back one closed solid of six faces, twelve
/// edges and eight vertices whose volume is the box's to within the lid's gap (`6000` to
/// `6000 + 10 20 0.03`), an edge's accuracy grown past the zone to hold the sewn gap, and
/// clean under a full check. SolidCraft also lifts one floor edge 3e-4 mm off its faces,
/// vertices and pcurves in the stitched record; scx's finish refuses such a record (an edge
/// off its vertices and pcurves past every accuracy), so that edge is left out here, and so
/// are SolidCraft's report counts and the checks its tolerance lets fail.
#[test]
fn post_stitch_gap_repair_heals_sews_and_holds_cleanly() {
    let d = doc();
    let part = lidded(0.03, &d);
    let steps = [
        Step::Heal,
        Step::Sew {
            gap: Length::from_mm(0.2),
        },
        Step::Hold {
            gap: Length::from_mm(0.2),
        },
    ];
    let done = with_cx(&d, |cx| repair(&part, &steps, OnItemFailure::Skip, cx))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let fixed = &done.body;
    assert_eq!(
        (
            fixed.faces().len(),
            fixed.edges().len(),
            fixed.vertices().len()
        ),
        (6, 12, 8)
    );
    assert_eq!(fixed.lumps().count(), 1);
    let v = scx_mass::volume(
        fixed,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (6000.0 - 1e-6..=6000.0 + 10.0 * 20.0 * 0.03 + 1e-6).contains(&v),
        "{v}"
    );
    let grown = fixed
        .edges()
        .filter_map(|e| e.geometry().accuracy.as_ref().map(|a| a.acc.length().mm()))
        .fold(0.0, f64::max);
    assert!(grown > ZONE, "the largest edge accuracy {grown}");
    let r = with_cx(&d, |cx| scx_check::check(fixed, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{r:?}");
}
