// Written for solidcorex. Apache-2.0.
//! Row `PF4427`: an L sheet (two faces meeting at one straight edge, every other edge free)
//! chamfered or rounded along that edge past the sheets' width. The pin refuses it as too
//! large (`refuse_rollover_past_its_fit`, `RailLeavesFace`) naming the largest size whose
//! rails stay on their faces (`largest_size_on_its_faces`): the sheets' width 10 less its fit
//! margin, 9.99. A sheet's free edge bounds the rail as any other edge of the face; only the
//! face's own seam does not.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::block;
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The floor (`z = 0`) and the wall (`y = 0`) of the block 20 x 10 x 10: an L sheet whose
/// faces are 10 wide from the edge they share along x.
fn l_sheet() -> Brep {
    let doc = Document::default();
    let b = block(
        &Frame::WORLD,
        [mm(20.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let [_, right, back, left] = b.faces.sides;
    with_cx(|cx| {
        scx_local::remove_faces(&b.body, &[b.faces.top, right, back, left], cx)
            .unwrap()
            .done
            .body
    })
}

/// The edge the floor and the wall share (`y = z = 0`).
fn seam(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(0.5 * (interval.min() + interval.max()));
            p.y.abs() < 1e-9 && p.z.abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

fn blended(b: &Brep, size: Size, section: Section) -> Result<Brep, InsertError> {
    let asks = [BlendAsk {
        edges: vec![seam(b)],
        size,
        section,
    }];
    with_cx(|cx| blend_with(b, &asks, &BlendOptions::default(), cx).map(|o| o.done.body))
}

/// Refused as too large, naming the width 10: the floor used up exactly (row PF6138; the pin
/// names 9.99, its fit margin off).
fn assert_fits_10(got: Result<Brep, InsertError>, how: &str) {
    match got {
        Err(InsertError::TooLarge { fits, .. }) => {
            assert!((fits - 10.0).abs() < 1e-9, "{how}: fits {fits}");
        }
        other => panic!("{how}: {:?}", other.err()),
    }
}

/// The blend at the width named is clean under the full check (row PF6138, t2 1221zzMO).
fn full_clean_sheet(b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(report.is_clean(), "at the width: {report:?}");
}

#[test]
fn a_chamfer_past_an_l_sheets_width_names_the_width() {
    let b = l_sheet();
    for d in [10.2, 21.9, 500.0] {
        let got = blended(&b, Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
        assert_fits_10(got, &format!("chamfer {d}"));
    }
    let at = blended(&b, Size::Chamfer(Chamfer::Equal(mm(10.0))), Section::Chord);
    full_clean_sheet(&at.unwrap());
}

#[test]
fn a_round_past_an_l_sheets_width_names_the_width() {
    let b = l_sheet();
    let got = blended(&b, Size::Radius(mm(500.0)), Section::Circle);
    assert_fits_10(got, "round 500");
    let at = blended(&b, Size::Radius(mm(10.0)), Section::Circle);
    full_clean_sheet(&at.unwrap());
}

#[test]
fn a_chamfer_within_an_l_sheets_width_builds() {
    let b = l_sheet();
    let got = blended(&b, Size::Chamfer(Chamfer::Equal(mm(5.0))), Section::Chord);
    assert_eq!(got.unwrap().faces().len(), 3);
}
