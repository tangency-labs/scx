// Written for solidcorex. Apache-2.0.
//! A round onto a tangent round fits where its rail stays on the top (the pin's
//! `wr696_fit_sizes.rs::a_round_onto_a_tangent_round_fits_where_its_rail_stays_on_the_top`,
//! the fork's capi `scenario_round_onto_a_tangent_round_refused`).
//!
//! A 20 x 10 x 10 block, its back top edge rounded R3: the top is flat for 0 <= y <= 7, then
//! runs on tangentially into the round. The front top edge rounded R9 has its rail on the top
//! at y = 9, past the tangent edge at y = 7, and its ball (larger than the R3 round it would
//! roll inside) does not roll over onto it: the pin's crease trim refuses it across the
//! tangent edge (`CreaseAcrossTangentEdge`) and names where its rails stay on the top
//! (`note_fit_on_face`), 7: the top used up exactly (row PF6138; the pin names 7 less its fit
//! margin, a thousand of the edge's accuracy, 1e-5).
//! Built at a size that fits, the two rounds take `20 (1 - pi/4) (9 + r^2)` off the block.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// Where the front round's rail on the top stays on the top: the tangent edge at y = 7.
const ON_THE_TOP: f64 = 7.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(b: &Brep, e: EdgeId, r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// The block with its back top edge rounded R3 (the pin's `backed_block`).
fn backed_block() -> Brep {
    let b = made::block(
        &Frame::WORLD,
        [mm(20.0), mm(10.0), mm(10.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let back = edge_at(&b, Point3::new(10.0, 10.0, 10.0));
    round(&b, back, 3.0).unwrap()
}

fn front(b: &Brep) -> EdgeId {
    edge_at(b, Point3::new(10.0, 0.0, 10.0))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The front round `r` on the backed block builds one sound solid of the closed-form volume.
fn assert_builds(r: f64) {
    let b = backed_block();
    let got = round(&b, front(&b), r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "r {r}");
    let want = 2000.0 - 20.0 * (1.0 - PI / 4.0) * (9.0 + r * r);
    let v = vol(&got);
    assert!(
        (v - want).abs() <= 1e-6 * want,
        "r {r}: volume {v}, want {want}"
    );
}

#[test]
fn a_round_onto_a_tangent_round_fits_where_its_rail_stays_on_the_top() {
    let b = backed_block();
    let err = round(&b, front(&b), 9.0).expect_err("refused");
    assert_eq!(err.kind(), ErrorKind::Refused, "{err:?}");
    let InsertError::TooLarge { edge, fits, site } = &err else {
        panic!("{err:?}");
    };
    assert_eq!(*edge, front(&b));
    // the fork's `just_under(fit, 7.0)`, and the closed form
    assert!(
        (fits - ON_THE_TOP).abs() <= 1e-9 * ON_THE_TOP,
        "fit {fits}, the closed form {ON_THE_TOP}"
    );
    // on the top, at the tangent edge y = 7
    let site = site.unwrap();
    let at = site.at.unwrap();
    assert!(
        (at.y - ON_THE_TOP).abs() < 1e-6 && (at.z - 10.0).abs() < 1e-6,
        "the bound at {at:?}"
    );
    let top = b.face(site.face).unwrap();
    assert!(
        b.edge(front(&b))
            .unwrap()
            .fins()
            .any(|f| f.face == top.id())
    );
    // the named size builds, as does one inside it
    assert_builds(*fits);
    assert_builds(6.9);
    // clean under the full check at the size named (row PF6138, t2 1221zzMO)
    let at = round(&b, front(&b), *fits).unwrap();
    crate::sc::sound("at the fit", &at);
}
