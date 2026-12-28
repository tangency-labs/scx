// Written for solidcorex. Apache-2.0.
//! A blend as wide as the face beside it, where both rails are whole circles (row `BL57`).
//! A tube's top rim rounded (or chamfered) by its wall's width: the rail on the top annulus
//! lands on the annulus's other rim, so the annulus has no width left. It is removed, and
//! the round (or chamfer) meets the other wall along that rim, one edge.
//!
//! Truths, a tube of radii 9 and 10, 20 high, size 1 (Pappus, by hand):
//! - the outer top rim rounded: the corner region `1 - π/4` has its centroid at radius
//!   `9 + (1/6)/(1 - π/4)`, so `V = 380π - 2π (9 (1 - π/4) + 1/6) = 362π - π/3 + 9π²/2`.
//!   The faces left: the outer wall (`2π·10·19`), the inner wall (`2π·9·20`), the bottom
//!   (`19π`) and the quarter torus (its arc of length `π/2` has its centroid at radius
//!   `9 + 2/π`): `A = 761π + 9π²`, 4 faces;
//! - the inner top rim rounded, mirrored: `V = 360π + π/3 + 5π²`, `A = 759π + 10π²`;
//! - the outer top rim chamfered: the triangle `1/2` with its centroid at radius `29/3`,
//!   `V = 380π - 29π/3`; the cone's band has slant `√2` between radii 9 and 10,
//!   `A = 759π + 19√2 π`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Blended, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::cylinder;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, SmoothOrder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The cylinder of radius `r` on the z axis from `z0` to `z1`.
fn cyl(r: f64, z0: f64, z1: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    cylinder(
        &frame,
        mm(r),
        mm(z1 - z0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The tube of radii 9 and 10 from z = 0 to 20.
fn tube() -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(
        &cyl(10.0, 0.0, 20.0),
        &cyl(9.0, -1.0, 21.0),
        BooleanOp::Subtract,
        &mut cx,
    )
    .unwrap()
    .body
}

/// The circle edges of radius `r` at height `z` about the z axis.
fn rim(body: &Brep, r: f64, z: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| {
                    let q = curve.point(*t);
                    (scx_num::fmath::hypot(q.x, q.y) - r).abs() < 1e-9 && (q.z - z).abs() < 1e-9
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Blended {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx).unwrap()
}

fn rel() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        rel(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        rel(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// Built, sound, of the volume and area given, with 4 faces, no plane left at the top, the
/// blend meeting the other wall along one edge at `r`, and bit-equal on a repeat.
fn check(asks: &[BlendAsk], v: f64, a: f64, r: f64) {
    let body = tube();
    let got = run(&body, asks);
    let b = got.done.body;
    sound(&b);
    close(vol(&b), v);
    close(surface_area(&b), a);
    assert_eq!(b.faces().len(), 4);
    assert!(b.faces().all(|f| match f.surface() {
        Surface::Plane(pl) => pl.frame().origin().z.abs() < 1e-9,
        _ => true,
    }));
    assert_eq!(rim(&b, r, 20.0).len(), 1);
    let again = run(&body, asks);
    assert_eq!(
        scx_record::encode(&b).unwrap(),
        scx_record::encode(&again.done.body).unwrap()
    );
}

#[test]
fn the_closed_forms_are_the_case_values() {
    // the pin corpus case's hand-derived volume (`5300-fillet-tube-rim-as-wide-as-its-wall`)
    assert!((362.0 * PI - PI / 3.0 + 4.5 * PI * PI - 1180.6226).abs() < 1e-4);
    let body = tube();
    close(vol(&body), 380.0 * PI);
    close(
        surface_area(&body),
        2.0 * 19.0 * PI + 400.0 * PI + 360.0 * PI,
    );
}

#[test]
fn a_tube_outer_rim_rounded_by_its_wall() {
    let body = tube();
    check(
        &[BlendAsk {
            edges: rim(&body, 10.0, 20.0),
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }],
        362.0 * PI - PI / 3.0 + 4.5 * PI * PI,
        761.0 * PI + 9.0 * PI * PI,
        9.0,
    );
}

#[test]
fn a_tube_inner_rim_rounded_by_its_wall() {
    let body = tube();
    check(
        &[BlendAsk {
            edges: rim(&body, 9.0, 20.0),
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }],
        360.0 * PI + PI / 3.0 + 5.0 * PI * PI,
        759.0 * PI + 10.0 * PI * PI,
        10.0,
    );
}

#[test]
fn a_tube_outer_rim_chamfered_by_its_wall() {
    let body = tube();
    check(
        &[BlendAsk {
            edges: rim(&body, 10.0, 20.0),
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        }],
        380.0 * PI - 29.0 * PI / 3.0,
        759.0 * PI + 19.0 * 2.0_f64.sqrt() * PI,
        9.0,
    );
}

/// The outer rim round of the tube turned and moved a million millimetres out
/// (`relations::far`, row `MR1j`). The rail on the top annulus runs along its inner rim, so
/// whether its rounded feet read in or out of the annulus once depended on where the body
/// stood: far out the trace saw it leave at once and refused (`AtSeam`). Now the far round
/// is the in-place round moved (the relation's measures and counts), sound, with 4 faces
/// and 4 vertices, as in place.
#[test]
fn a_tube_outer_rim_rounded_by_its_wall_far_out() {
    use scx_testkit::relations::{Outcome, equivariant, far, moved};
    let body = tube();
    let asks = [BlendAsk {
        edges: rim(&body, 10.0, 20.0),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let outcome = equivariant(&body, &far(), |x, _| Ok(run(x, &asks).done.body));
    assert!(matches!(outcome, Outcome::Holds), "{outcome:?}");
    let here = run(&body, &asks).done.body;
    let there = run(&moved(&body, &far()).unwrap(), &asks).done.body;
    sound(&there);
    assert_eq!(there.faces().len(), 4);
    assert_eq!(there.vertices().count(), here.vertices().count());
}

/// `body` with its one rim of radius `r` at the top cut into `n` arcs, the first starting at the
/// rim's own vertex.
fn in_arcs(body: &Brep, r: f64, n: u32) -> Brep {
    let at = rim(body, r, 20.0);
    let &[e] = at.as_slice() else {
        panic!("{at:?}")
    };
    let EdgeShape::Curve { interval, .. } = body.edge(e).unwrap().shape() else {
        panic!("no curve")
    };
    let mut draft = body.edit();
    // from the far end, so the edge keeps the arc from its start
    for k in (1..n).rev() {
        let t = interval.min() + interval.length() * f64::from(k) / f64::from(n);
        draft.split_edge(e, t).unwrap();
    }
    let done = draft.finish(&Document::with_resolution(body.resolution()));
    let out = done.map_err(|u| u.cause).unwrap().0;
    assert_eq!(rim(&out, r, 20.0).len(), n as usize);
    out
}

/// The tube's rim of radius `r` rounded short of its wall's width by `gap`, under `proofs`, and the
/// faces, edges on the other rim and definite findings of the full check.
fn short_of_the_wall(
    body: &Brep,
    r: f64,
    gap: f64,
    section: Section,
    proofs: Proofs,
) -> (Brep, [usize; 3]) {
    let doc = Document::with_resolution(body.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: rim(body, r, 20.0),
        size: Size::Radius(mm(1.0 - gap)),
        section,
    };
    let b = blend(body, &[ask], &mut cx)
        .unwrap_or_else(|x| {
            panic!(
                "{r} of {} arcs, {gap:e} {section:?} {proofs:?}: {x}",
                rim(body, r, 20.0).len()
            )
        })
        .done
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&b, &mut cx, Scope::Full).unwrap();
    let counts = [
        b.faces().count(),
        rim(&b, 19.0 - r, 20.0).len(),
        found.list.len(),
    ];
    (b, counts)
}

/// Row `PF7192`: a rim rounded short of its wall by a gap over the resolution (1e-5) and under the
/// reach two edges are one within. A G2 round's net ends at its rail, so the ring of the top that is
/// left stays, whether the wall's other rim is one circle or arcs; a circle's torus runs on past its
/// rail and takes the ring. Under the resolution a ring goes for both, in arcs too (row `PF7553`: a
/// G2 round's rail is a row of its net and no circle). The rounded rim may be in arcs of its own that
/// end elsewhere: the wall's rim is then cut where the round's faces meet. Nothing is found; whether
/// two rims 1.5e-5 apart cross the check may leave open.
///
/// The round of the outer rim takes off `2 pi a (10 - c)` and of the inner `2 pi a (9 + c)`, `a = (1 -
/// pi / 4) s^2` the section's area for either section and `c` its centroid's distance from the wall
/// it is on, so the two together `38 pi a`.
///
/// `parts`: the arcs of the wall's rim, those of the rounded one, and those of the rim the two become. A
/// round on nets has a face an arc; a circular one is one torus with one seam (row `PF7072`), and
/// cuts the wall's rim nowhere.
fn rings(gap: f64, section: Section, stands: bool, parts: &[(u32, u32, usize)]) {
    let plain = tube();
    for &(arcs, own, both) in parts {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let mut off = 0.0;
            for r in [10.0, 9.0] {
                let what = format!("{r} {gap:e} {section:?} in {arcs} and {own}, {proofs:?}");
                let body = in_arcs(&in_arcs(&plain, 19.0 - r, arcs), r, own);
                let (b, counts) = short_of_the_wall(&body, r, gap, section, proofs);
                // the walls, the floor and the rounds, and the ring if it stands
                let rounds = if section == Section::Circle {
                    1
                } else {
                    own as usize
                };
                let faces = 3 + rounds + usize::from(stands);
                let edges = if stands { arcs as usize } else { both };
                assert_eq!(counts, [faces, edges, 0], "{what}");
                off += 380.0 * PI - vol(&b);
            }
            let s = 1.0 - gap;
            let want = 38.0 * PI * (1.0 - PI / 4.0) * s * s;
            // a net is within 1e-6 of its round, over the two rounds' 187 mm2 (`19 pi` by the
            // quarter's `pi / 2`, twice)
            assert!(
                (off - want).abs() < 1.9e-4,
                "{gap:e} {arcs} {own}: {:e}",
                off - want
            );
        }
    }
}

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

#[test]
fn a_ring_stays_where_its_far_rim_would_be_off_the_round() {
    rings(1.5e-5, G2, true, &[(1, 1, 1), (3, 1, 3)]);
}

#[test]
fn a_ring_below_the_resolution_goes_beside_a_net() {
    rings(6e-6, G2, false, &[(1, 1, 1), (3, 1, 3)]);
}

#[test]
fn a_ring_beside_a_net_in_arcs_goes_where_the_rims_are_cut_apart() {
    rings(6e-6, G2, false, &[(2, 3, 4)]);
}

#[test]
fn a_ring_goes_beside_a_torus_that_runs_on() {
    rings(
        1.5e-5,
        Section::Circle,
        false,
        &[(1, 1, 1), (2, 1, 2), (3, 1, 3), (2, 3, 2)],
    );
}

/// Review 1240T: of two vertices the ring's going makes one, the wall's own stays, whatever the
/// curves: beside the round's own, 6e-6 off, the three vertices of the wall's rim keep their ids,
/// their places and their history (nothing made, removed or moved), as they do beside a rim that is
/// one circle: the arcs of the rounded one are one rim (row `PF9244`).
#[test]
fn the_walls_own_vertices_outlive_the_rounds() {
    let gap = 6e-6;
    let body = in_arcs(&in_arcs(&tube(), 9.0, 3), 10.0, 3);
    let on_rim = |b: &Brep| {
        let mut at: Vec<_> = rim(b, 9.0, 20.0)
            .into_iter()
            .flat_map(|e| {
                let e = b.edge(e).unwrap();
                [e.start(), e.end()].map(|v| (v.id(), v.point()))
            })
            .collect();
        at.sort_by_key(|(v, _)| *v);
        at.dedup();
        at
    };
    let was = on_rim(&body);
    assert_eq!(was.len(), 3);
    for section in [G2, Section::Circle] {
        let ask = BlendAsk {
            edges: rim(&body, 10.0, 20.0),
            size: Size::Radius(mm(1.0 - gap)),
            section,
        };
        let done = run(&body, &[ask]).done;
        assert_eq!(on_rim(&done.body), was, "{section:?}");
        let c = &done.changes.vertices;
        for (v, _) in &was {
            assert_eq!(c.kept(*v), [*v], "{section:?}");
            assert_eq!(c.origins(*v), None, "{section:?}");
        }
    }
}

/// Row `PF10289` (#786): a ring of the top as wide as the reach two edges are one within, twice the
/// resolution, goes into the other rim beside a round, as a narrower one and as a strip does; one
/// proved wider stays a face. Beside a chamfer each stays (row `PF7192`). The same a million millimetres out.
///
/// A round of `s` takes off `2 pi a (10 - c)`, `a = (1 - pi / 4) s^2` and `c = s (10 - 3 pi) / (12 -
/// 3 pi)` its centroid's distance from the wall; a chamfer `a = s^2 / 2` and `c = s / 3`.
#[test]
fn a_ring_as_wide_as_the_reach_goes_beside_a_round() {
    use scx_testkit::relations::{Outcome, equivariant, far};
    let body = tube();
    for (gap, faces) in [(1.9e-5, 4), (2e-5, 4), (2.1e-5, 5)] {
        let s = 1.0 - gap;
        let round = (Size::Radius(mm(s)), Section::Circle);
        let flat = (Size::Chamfer(Chamfer::Equal(mm(s))), Section::Chord);
        let (corner, at) = (1.0 - PI / 4.0, (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI));
        for ((size, section), a, c, faces) in
            [(round, corner, at, faces), (flat, 0.5, 1.0 / 3.0, 5)]
        {
            let asks = [BlendAsk {
                edges: rim(&body, 10.0, 20.0),
                size,
                section,
            }];
            let made = run(&body, &asks).done.body;
            sound(&made);
            let doc = Document::default();
            let found = scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Full);
            let found = found.unwrap();
            assert!(found.is_clean(), "{gap} {section:?}: {found:?}");
            assert_eq!(made.faces().len(), faces, "{gap} {section:?}");
            // only the vertex left of the two of a ring that went records anything: the ring's
            // width, where that is not proved within the 2e-5 any vertex is allowed
            let kept: Vec<f64> = made
                .vertices()
                .filter_map(|v| v.accuracy().map(|r| r.acc.length().mm()))
                .collect();
            if faces == 4 && gap > 1.95e-5 {
                assert!(
                    matches!(kept[..], [w] if w > gap && w < gap + 1e-13),
                    "{gap} {section:?}: {kept:?}"
                );
            } else {
                assert!(kept.is_empty(), "{gap} {section:?}: {kept:?}");
            }
            close(
                vol(&made),
                380.0 * PI - 2.0 * PI * a * s * s * (10.0 - c * s),
            );
            let there = equivariant(&body, &far(), |x, _| Ok(run(x, &asks).done.body));
            assert!(
                matches!(there, Outcome::Holds),
                "{gap} {section:?}: {there:?}"
            );
        }
    }
}
