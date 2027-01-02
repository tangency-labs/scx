// Written for solidcorex. Apache-2.0.
//! Row PF3160: an equal chamfer of 2.043 on a short line edge (2.896 long) where a plane top
//! z 41 meets a 45-degree chamfer face, each of whose ends is the apex of an earlier chamfer's
//! cone (SolidCraft's model before its feature 16). At each end the vertex holds the apex's
//! collapsed seam and four other edges: the cone, a plane between, and a side plane. Then a
//! round of 6.1 on the new chamfer's foot on the top (feature 17).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn body() -> Brep {
    let text = include_str!("data/apex_end_chamfer.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// The edge passing nearest `at`.
fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=200)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 200.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The chamfer or round of `edge`, checked a clean solid at `Scope::Full`.
fn blended(b: &Brep, edge: EdgeId, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    let body = with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e}"))
        .done
        .body;
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, scx_check::Class::Solid);
    body
}

/// Half the edge's length: its ends at `y = ±Y0`, on `z = 41`.
const Y0: f64 = 1.447_777_718_005_496_3;

/// The added material's volume, a section in `(x, z)` with area `area` and centroid height
/// `zbar` above `z = 41`, between the end faces' planes `y = ±(Y0 + 41 - z)`, at which the
/// pin closes the ends (each the side plane at the edge's end, the cone's apex left as is):
/// the length at height `z` above 41 is `2 Y0 - 2 z`.
fn between_end_planes(area: f64, zbar: f64) -> f64 {
    area * (2.0 * Y0 - 2.0 * zbar)
}

/// Feature 16, an equal chamfer of 2.043 of the concave edge where the top `z = 41` meets the
/// 45-degree face rising toward +x: the section is the triangle of legs 2.043 at 135 degrees.
/// Each end is crowded (four other edges and the apex's collapsed seam) beside a cone whose
/// apex is the vertex: the cap is on the side plane's plane, its normal read along the cone's
/// ruling, and the cone is proved clear of it by its rulings (refused `BL14g` before). Then
/// feature 17, a round of 6.1 of the chamfer's foot on the top: the section between the top,
/// the chamfer face 22.5 degrees up from it and the arc, closed by the same planes.
#[test]
fn chamfer_between_two_cone_apexes_builds() {
    let b = body();
    let whole = vol(&b);
    let e = edge_near(&b, Point3::new(-62.825_262_008_612_23, 0.0, 41.0));
    let d = 2.043;
    let c = blended(
        &b,
        e,
        Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        Section::Chord,
    );
    let v16 = vol(&c);
    let rise = d / 2.0_f64.sqrt();
    let want16 = between_end_planes(d * rise / 2.0, rise / 3.0);
    eprintln!("feature 16 adds {} (closed form {want16})", v16 - whole);
    // two volumes each to 1e-9 of the body's
    let tol = 2e-9 * whole;
    assert!(
        (v16 - whole - want16).abs() <= tol,
        "{} against {want16}",
        v16 - whole
    );
    assert_eq!(
        [c.faces().len(), c.edges().len()],
        [b.faces().len() + 1, b.edges().len() + 5]
    );

    let f = edge_near(&c, Point3::new(-62.825_262 - d, 0.0, 41.0));
    let r = 6.1;
    let g = blended(&c, f, Size::Radius(Length::from_mm(r)), Section::Circle);
    let v17 = vol(&g);
    let want17 = round_section(r, core::f64::consts::PI / 8.0);
    eprintln!("feature 17 adds {} (closed form {want17})", v17 - v16);
    assert!(
        (v17 - v16 - want17).abs() <= tol,
        "{} against {want17}",
        v17 - v16
    );
}

/// The same chamfer where each cone stands 4.8e-6 off its place, less than the tolerance, so that its apex is off
/// the vertex and off the side plane, on either side of it: built, and the same volume.
#[test]
fn a_cone_off_its_apex_by_less_than_the_tolerance_is_still_clear() {
    let text = include_str!("data/apex_end_chamfer.txt");
    for off in [4.8e-6, -4.8e-6] {
        let moved = [-1.447_777_718_000_785, 1.447_777_718_005_465_8_f64]
            .iter()
            .fold(text.to_owned(), |text, y| {
                let old = format!("live cone -59.82526200861221 {y} 41 ");
                assert_eq!(text.matches(&old).count(), 1);
                let new = format!("live cone -59.82526200861221 {} 41 ", y + y.signum() * off);
                text.replace(&old, &new)
            });
        let b = scx_record::read_text(&moved, &Document::default(), scx_record::Limits::default())
            .unwrap();
        let e = edge_near(&b, Point3::new(-62.825_262_008_612_23, 0.0, 41.0));
        let d = 2.043;
        let size = Size::Chamfer(Chamfer::Equal(Length::from_mm(d)));
        let added = vol(&blended(&b, e, size, Section::Chord)) - vol(&b);
        let rise = d / 2.0_f64.sqrt();
        let want = between_end_planes(d * rise / 2.0, rise / 3.0);
        assert!(
            (added - want).abs() <= 2e-9 * vol(&b),
            "{added} against {want}"
        );
    }
}

/// The volume a round of radius `r` adds in a concave corner turning by `th`, closed by the
/// end planes: the section's area `r² (tan(th/2) - th/2)` and its first moment about the top
/// in closed form. In the corner's axes (`s` along the top away from the chamfer, height `h`)
/// the arc's center is at `(t, r)`, `t = r tan(th/2)`; the section is the region under the arc
/// above the top for `0 ≤ s ≤ t`, and above the chamfer face for its part `s < 0`.
fn round_section(r: f64, th: f64) -> f64 {
    let t = r * fmath::tan(th / 2.0);
    let area = r * r * (fmath::tan(th / 2.0) - th / 2.0);
    // the section is the kite of the corner, the two tangent points and the arc's center, less
    // the sector at the center between the tangent points; its moment about the top (h = 0)
    // is theirs, each an area times its centroid's height
    let tangent_top = [t, 0.0];
    let tangent_side = [-t * fmath::cos(th), t * fmath::sin(th)];
    let center = [t, r];
    // the kite as two triangles (corner, tangent_top, center) and (corner, center,
    // tangent_side): area times centroid height
    let tri = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        let area = ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])).abs() / 2.0;
        area * (a[1] + b[1] + c[1]) / 3.0
    };
    let kite = tri([0.0, 0.0], tangent_top, center) + tri([0.0, 0.0], center, tangent_side);
    // the sector of angle th at the center, from straight down (to tangent_top) through th:
    // its centroid lies at 2 r sin(th/2) / (3 th/2) from the center along its bisector
    let sector_area = r * r * th / 2.0;
    let reach = 2.0 * r * fmath::sin(th / 2.0) / (1.5 * th);
    let sector = sector_area * (r - reach * fmath::cos(th / 2.0));
    let moment = kite - sector;
    area * 2.0 * Y0 - 2.0 * moment
}
