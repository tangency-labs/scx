// Written for solidcorex. Apache-2.0.
//! Row `PF800` for thicken and its spline rim: a sheet on a B-spline whose edges and uses
//! record a distance 1e-6 to 9e-6, inside the resolution, thickens as it does with none
//! (a record inside the resolution never tightens a check), and what the solid records
//! covers it: the checker's gaps are clean, the volume is the closed form's, and the same
//! after the solid is moved 10 mm. A record past the resolution on a rim goes
//! into the solid as it is, and one of 0.01 or more is refused.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, OffsetUnsupported, SheetWhy, Thicken, thicken};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn recorded(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

/// `z = x^2 / 8` over `|x| <= 4`, 10 long in y, as a sheet whose every edge and use records
/// `acc`.
fn trough(acc: f64) -> Brep {
    let row = |x: f64, z: f64| [[x, 0.0, z], [x, 10.0, z]];
    let rows = [row(-4.0, 2.0), row(0.0, -2.0), row(4.0, 2.0)];
    let knots = [vec![0.0; 3], vec![1.0; 3]].concat();
    let s = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, rows.iter().flatten().copied().collect()).unwrap(),
        None,
    )
    .unwrap();
    let doc = Document::default();
    let sheet = scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let mut d = sheet.edit();
    let edges: Vec<_> = sheet.edges().map(scx_brep::Edge::id).collect();
    for e in edges {
        d.edge_mut(e).unwrap().accuracy = Some(recorded(acc));
    }
    let faces: Vec<_> = sheet.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        for l in &mut d.face_mut(f).unwrap().loops {
            for u in &mut l.uses {
                u.bound = Some(recorded(acc));
            }
        }
    }
    d.finish(&doc).unwrap().0
}

/// The trough's solid on its side of the focus by `up`: the parabola's arc length `L` and turn
/// `pi / 2` give `h (t L - t^2 theta / 2)`.
fn trough_volume(up: f64) -> f64 {
    let l = 4.0 * 2f64.sqrt() + 4.0 * scx_num::fmath::ln(1.0 + 2f64.sqrt());
    10.0 * (up * l - up * up * PI / 4.0)
}

fn toward() -> Thicken {
    Thicken::Toward {
        point: Point3::new(0.0, 5.0, 0.5),
        thickness: mm(1.0),
    }
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` checks clean (gaps included) and is a solid.
fn sound(b: &Brep, what: &str) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
    assert_eq!(found.class, Class::Solid, "{what}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e:?}"));
}

#[test]
fn a_sheet_recording_a_distance_inside_the_resolution_thickens_and_closes_the_volume() {
    let doc = Document::default();
    for acc in [1e-6, 5e-6, 9e-6] {
        let what = format!("record {acc}");
        let sheet = trough(acc);
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = thicken(&sheet, toward(), Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        sound(&made, &what);
        // a face's rim records (its own, its edges' and vertices'): under research 98 (a1e) a
        // face no longer reads a use bound its edge's record already holds
        let largest = made
            .faces()
            .filter_map(scx_brep::Face::rim_accuracy)
            .map(|a| a.length().mm())
            .fold(0.0, f64::max);
        // the records go along with the sheet's into the solid
        assert!(
            largest >= acc * (1.0 - 1e-9),
            "{what}: the solid records {largest}"
        );
        // the net is within half the zone of the offset: that over the area at most
        let want = trough_volume(1.0);
        assert!(
            (vol(&made) - want).abs() <= 1e-6 * 110.0,
            "{what}: {}",
            vol(&made)
        );
        let mut d = made.edit();
        d.transform(&Affine::translation(Vec3::new(10.0, 10.0, 10.0)), &doc)
            .unwrap();
        let there = d.finish(&doc).unwrap().0;
        sound(&there, &format!("{what}, moved"));
        assert!(
            (vol(&there) - vol(&made)).abs() <= 1e-8,
            "{what}: moved {} against {}",
            vol(&there),
            vol(&made)
        );
    }
}

/// A gap past the resolution on the rim of a NURBS face is not taken for none: the solid has the sheet's
/// own rim with its record, and checks clean with it (scx#2769). From 0.01 on, where the check calls an
/// edge too wide, the sheet is refused at that edge.
#[test]
fn a_rim_recording_a_distance_past_the_resolution_keeps_it_and_a_wide_one_is_refused() {
    let doc = Document::default();
    let made = |acc: f64| {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        thicken(&trough(acc), toward(), Join::Extend, &mut cx).map(|done| done.body)
    };
    for acc in [2e-5, 1e-3, 9e-3] {
        let what = format!("record {acc}");
        let body = made(acc).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&body, &what);
        let kept = (body.edges())
            .filter(|e| {
                e.accuracy()
                    .is_some_and(|r| r.acc.length().mm() >= acc * (1.0 - 1e-9))
            })
            .count();
        assert_eq!(kept, 4, "{what}: the sheet's four edges");
        // the curves lie on the face for all their records say: the exact sheet's volume
        let want = trough_volume(1.0);
        assert!(
            (vol(&body) - want).abs() <= 1e-6 * 110.0,
            "{what}: {}",
            vol(&body)
        );
    }
    for acc in [0.0101, 0.1] {
        let refused = made(acc);
        assert!(
            matches!(
                refused,
                Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
                    SheetWhy::Edge { .. }
                )))
            ),
            "record {acc}: {refused:?}"
        );
    }
}
