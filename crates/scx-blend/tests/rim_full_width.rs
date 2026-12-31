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

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Origin};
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

fn upright(x: f64, y: f64, z: f64, seam: f64) -> Frame {
    let (s, c) = match seam {
        0.0 => (0.0, 1.0),
        90.0 => (1.0, 0.0),
        180.0 => (0.0, -1.0),
        _ => scx_num::fmath::sin_cos(seam.to_radians()),
    };
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap()
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn drilled(outer: f64, inner: f64) -> Brep {
    let cylinder_at = |r, z, h, angle| {
        cylinder(
            &upright(0.0, 0.0, z, angle),
            mm(r),
            mm(h),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    combine(
        &cylinder_at(14.0, 0.0, 10.0, outer),
        &cylinder_at(10.0, -1.0, 12.0, inner),
        BooleanOp::Subtract,
    )
}

fn both_rims(body: &Brep, z: f64, radius: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let edges: Vec<_> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .into_iter()
                .all(|t| (curve.point(t).z - z).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(edges.len() >= 2);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(radius)),
        section: Section::Circle,
    };
    let b = blend(body, &[ask], &mut cx)?.done.body;
    let report = scx_check::check(&b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    scx_check::contract(&b, &mut cx, Contacts::Refused).unwrap();
    Ok(b)
}

/// #642. Each corner takes a square less a quadrant. Its first moments about
/// the two walls cancel in the sum, so the two cuts cost 2π (14 + 10) A.
#[test]
fn the_two_rounds_meet_whatever_the_tube_seams() {
    for (outer, inner) in [
        (0., 0.),
        (37., 37.),
        (0., 1.),
        (0., 37.),
        (0., 90.),
        (0., 180.),
        (90., 0.),
    ] {
        let body = drilled(outer, inner);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = both_rims(&body, 10., 2., proofs)
                .unwrap_or_else(|e| panic!("{outer}/{inner} {proofs:?}: {e:?}"));
            close(vol(&b), 960. * PI - 48. * PI * 4. * (1. - PI / 4.));
            assert_eq!(b.faces().len(), 5);
            assert_eq!(rim(&b, 12., 10.).len(), if outer == inner { 1 } else { 2 });
        }
        for r in [2.0001, 2.5] {
            let err = both_rims(&body, 10., r, Proofs::Prove).unwrap_err();
            assert!(
                matches!(err, InsertError::TooLarge { fits, .. } if (fits-2.).abs() < 1e-9),
                "{outer}/{inner}, r={r}: {err:?}"
            );
        }
    }
}

#[test]
fn separate_seams_keep_the_flat_annulus_short_of_the_limit() {
    let body = drilled(0., 37.);
    for r in [1.9, 1.999, 1.9999] {
        let b = both_rims(&body, 10., r, Proofs::Prove).unwrap();
        close(vol(&b), 960. * PI - 48. * PI * r * r * (1. - PI / 4.));
        assert_eq!(b.faces().len(), 6);
    }
}

/// One rail meets an input rim with a different seam (#642). Both pieces of
/// that rim have to stay on the inner cylinder and on the quarter torus.
#[test]
fn one_round_reaches_an_existing_rim_at_a_different_seam() {
    let body = drilled(0., 37.);
    let ask = BlendAsk {
        edges: rim(&body, 14., 10.),
        size: Size::Radius(mm(4.)),
        section: Section::Circle,
    };
    let b = run(&body, &[ask]).done.body;
    sound(&b);
    assert_eq!(b.faces().len(), 4);
    assert_eq!(rim(&b, 10., 10.).len(), 2);
    close(
        vol(&b),
        960. * PI - 2. * PI * (10. * 16. * (1. - PI / 4.) + 64. / 6.),
    );
}

fn stadium(r: f64, z: f64, h: f64) -> Brep {
    let doc = Document::default();
    let mut body = scx_make::block(
        &upright(-10., -r, z, 0.),
        [20., 2. * r, h].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for (x, angle) in [(10., 0.), (-10., 180.)] {
        let end = cylinder(
            &upright(x, 0., z, angle),
            mm(r),
            mm(h),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        body = combine(&body, &end, BooleanOp::Union);
    }
    body
}

/// #642. The two straight runs each lose two corners over 20 mm. The
/// semicircular ends together lose those of a tube with radii 10 and 6.
#[test]
fn both_outlines_of_the_slot_round_in_one_call() {
    let body = combine(
        &stadium(10., 0., 12.),
        &stadium(6., -1., 14.),
        BooleanOp::Subtract,
    );
    for r in [1.9, 1.9999, 2.] {
        let b = both_rims(&body, 12., r, Proofs::Prove).unwrap_or_else(|e| panic!("r={r}: {e:?}"));
        let a = r * r * (1. - PI / 4.);
        close(vol(&b), (160. + 64. * PI) * 12. - (80. + 32. * PI) * a);
    }
}

/// What a round of radius `r` (`chamfer`: a chamfer of `r`) takes off the rim of radius `rim`, the
/// material `side` of it (-1 inside the rim, 1 outside): the corner's area by its centroid's circle.
fn off_rim(rim: f64, side: f64, r: f64, chamfer: bool) -> f64 {
    let (area, moment) = if chamfer {
        (r * r / 2.0, r * r * r / 6.0)
    } else {
        // a square less a quadrant, about the wall
        (
            r * r * (1.0 - PI / 4.0),
            r * r * r * (0.5 - PI / 4.0 + 1.0 / 3.0),
        )
    };
    2.0 * PI * (rim * area + side * moment)
}

fn size(r: f64, chamfer: bool) -> (Size, Section) {
    if chamfer {
        (Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord)
    } else {
        (Size::Radius(mm(r)), Section::Circle)
    }
}

/// PR #1028: which loop's edges stay follows the order asked; the shape does not in these cases: unequal rounds and
/// chamfers that share the wall of 4, either rim first, in one ask and one after the other. The
/// rails are new edges, so none is told as a piece of an old one, and both rims are gone.
#[test]
fn rounds_and_chamfers_meet_at_turned_seams_in_any_order() {
    let body = drilled(0., 37.);
    let rims = [14., 10.].map(|r| rim(&body, r, 10.));
    for (out, inn) in [
        ((1.5, false), (2.5, true)),
        ((3., true), (1., false)),
        ((1., true), (3., true)),
        ((0.5, false), (3.5, false)),
    ] {
        let want = 960. * PI - off_rim(14., -1., out.0, out.1) - off_rim(10., 1., inn.0, inn.1);
        let asks = [(14., out), (10., inn)].map(|(r, (s, chamfer))| {
            let (size, section) = size(s, chamfer);
            BlendAsk {
                edges: rim(&body, r, 10.),
                size,
                section,
            }
        });
        let [a, b] = asks;
        for (asks, one) in [
            (vec![a.clone(), b.clone()], true),
            (vec![b.clone(), a.clone()], true),
            (vec![a.clone(), b.clone()], false),
            (vec![b, a], false),
        ] {
            let what = format!("{out:?} {inn:?} {one}");
            let made = if one {
                let done = run(&body, &asks).done;
                let edges = &done.changes.edges;
                for e in rim(&done.body, 14. - out.0, 10.) {
                    let from = edges.origins(e).unwrap();
                    assert!(
                        !from.iter().any(|o| matches!(o, Origin::Edge(_))),
                        "{what}: {from:?}"
                    );
                }
                for &e in rims.iter().flatten() {
                    assert!(edges.kept(e).is_empty(), "{what}");
                }
                done.body
            } else {
                // the first leaves the other rim as it was, so its ask still names it
                let first = run(&body, &asks[..1]).done.body;
                run(&first, &asks[1..]).done.body
            };
            sound(&made);
            close(vol(&made), want);
            assert_eq!(made.faces().len(), 5, "{what}");
            assert_eq!(rim(&made, 14. - out.0, 10.).len(), 2, "{what}");
        }
    }
}

/// A wall wider than the two rounds by a gap: under what two edges are one within, the ring goes at
/// turned seams as at one seam; past it the flat annulus stays. The full check holds either.
#[test]
fn a_ring_goes_by_its_width_and_not_by_its_seams() {
    for (gap, faces) in [
        (1e-7, 5),
        (9e-6, 5),
        (1.5e-5, 5),
        (2.5e-5, 6),
        (1e-4, 6),
        (1e-3, 6),
    ] {
        for inner in [0., 37.] {
            let body = drilled(0., inner);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let r = 2. - gap / 2.;
                let b = both_rims(&body, 10., r, proofs)
                    .unwrap_or_else(|e| panic!("{gap:e} {inner} {proofs:?}: {e:?}"));
                assert_eq!(b.faces().len(), faces, "{gap:e} {inner} {proofs:?}");
                close(
                    vol(&b),
                    960. * PI - off_rim(14., -1., r, false) - off_rim(10., 1., r, false),
                );
            }
        }
    }
}

/// Row `PF10289` at turned seams (PR #1028, review 1359Y): a ring as wide as the reach, and one not
/// told from it a million millimetres out, goes as it does at one seam, whichever rim's edges are
/// kept, in one ask and one after the other. Each vertex left the ring's width off what now ends
/// there records it where that is not proved within the 2e-5 any vertex is allowed.
#[test]
fn a_ring_as_wide_as_the_reach_goes_at_turned_seams() {
    use scx_testkit::relations::{Outcome, equivariant, far};
    for inner in [0., 37.] {
        let body = drilled(0., inner);
        for (gap, faces) in [(1.9e-5, 5), (2e-5, 5), (2.1e-5, 6)] {
            let r = 2. - gap / 2.;
            let ask = |x: f64| BlendAsk {
                edges: rim(&body, x, 10.),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            for (first, second) in [(14., 10.), (10., 14.)] {
                let asks = [ask(first), ask(second)];
                for one in [true, false] {
                    let what = format!("{inner} {gap:e} {first} {one}");
                    let made = |body: &Brep| {
                        if one {
                            run(body, &asks).done.body
                        } else {
                            let made = run(body, &asks[..1]).done.body;
                            run(&made, &asks[1..]).done.body
                        }
                    };
                    let b = made(&body);
                    sound(&b);
                    let doc = Document::default();
                    let found = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full);
                    let found = found.unwrap();
                    assert!(found.is_clean(), "{what}: {found:?}");
                    assert_eq!(b.faces().len(), faces, "{what}");
                    let kept: Vec<f64> = b
                        .vertices()
                        .filter_map(|v| v.accuracy().map(|r| r.acc.length().mm()))
                        // the drilled body's own, a rounding
                        .filter(|w| *w > 1e-9)
                        .collect();
                    if faces == 5 && gap > 1.95e-5 {
                        assert!(
                            matches!(kept[..], [w] if w > gap && w < gap + 1e-13),
                            "{what}: {kept:?}"
                        );
                    } else {
                        assert!(kept.is_empty(), "{what}: {kept:?}");
                    }
                    close(
                        vol(&b),
                        960. * PI - off_rim(14., -1., r, false) - off_rim(10., 1., r, false),
                    );
                    let there = equivariant(&body, &far(), |x, _| Ok(made(x)));
                    assert!(matches!(there, Outcome::Holds), "{what}: {there:?}");
                }
            }
        }
    }
}

/// One call for `asks` on `body` in the mode `proofs`.
fn try_in(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx).map(|b| b.done.body)
}

/// The two rims of [`drilled`]'s wall of 4, each round taking half of what the two need past it.
fn past_the_wall(
    body: &Brep,
    outer: (f64, Section),
    bore: (f64, Section),
    over: f64,
) -> [BlendAsk; 2] {
    [(14., outer), (10., bore)].map(|(r, (s, section))| BlendAsk {
        edges: rim(body, r, 10.),
        size: Size::Radius(mm(s + over / 2.)),
        section,
    })
}

/// `asks` are refused by name on `body`: two of one size with a size that fits, which is returned,
/// others with both rims.
fn refused_by_name(body: &Brep, asks: &[BlendAsk; 2], proofs: Proofs) -> Option<f64> {
    let named = [asks[0].edges[0], asks[1].edges[0]];
    let same = asks[0].size == asks[1].size;
    match try_in(body, asks, proofs).err() {
        Some(InsertError::TooLarge { edge, fits, .. }) if same => {
            assert!(named.contains(&edge), "{proofs:?}: {edge:?}");
            assert!(fits > 1.9 && fits <= 2. + 1e-9, "{proofs:?}: {fits}");
            Some(fits)
        }
        Some(InsertError::BandsCross { edges, .. }) if !same => {
            assert!(named.iter().all(|e| edges.contains(e)), "{proofs:?}");
            None
        }
        other => panic!("{proofs:?} {asks:?}: {other:?}"),
    }
}

/// Row `PF11386`: rounds of a tube's two rims that need more than the wall holds, by more than the
/// 2e-5 within which two rims are one, are refused by name, whatever their sizes and seams and in
/// either order of the picks. The rails have passed each other: the loop that was outside is the
/// inside one, and a body came out with nothing between them. A size named as fitting builds. Up to
/// 2e-5 the rounds end on one circle, and a wall with room for both keeps its flat ring.
#[test]
fn rounds_that_need_more_than_the_wall_holds_are_refused() {
    let c = Section::Circle;
    for inner in [0., 37.] {
        let body = drilled(0., inner);
        for (so, si) in [(1.4, 2.6), (2., 2.)] {
            for over in [2.02e-5, 3e-5, 1e-3] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let mut asks = past_the_wall(&body, (so, c), (si, c), over);
                    for _ in 0..2 {
                        if let Some(fits) = refused_by_name(&body, &asks, proofs) {
                            let mut fit = asks.clone();
                            for ask in &mut fit {
                                ask.size = Size::Radius(mm(fits));
                            }
                            sound(&try_in(&body, &fit, proofs).unwrap());
                        }
                        asks.reverse();
                    }
                }
            }
            for (over, faces) in [(2e-5, 5), (-2.02e-5, 6)] {
                let b = run(&body, &past_the_wall(&body, (so, c), (si, c), over));
                let b = b.done.body;
                sound(&b);
                assert_eq!(b.faces().len(), faces, "{inner} {so} {si} {over:e}");
                let (so, si) = (so + over / 2., si + over / 2.);
                let v = 960. * PI - off_rim(14., -1., so, false) - off_rim(10., 1., si, false);
                close(vol(&b), v);
            }
        }
    }
}

/// Row `PF11386`: the same of curvature-continuous rounds, whose rails are nets, and of one beside a
/// plain round.
#[test]
fn smooth_rounds_that_need_more_than_the_wall_holds_are_refused() {
    let c = Section::Circle;
    for (inner, outer, bore, over, proofs, turned) in [
        (0., (2., G2), (2., G2), 3e-5, Proofs::Prove, false),
        (37., (1.4, G2), (2.6, G2), 2.02e-5, Proofs::Sample, true),
        (0., (1.4, G2), (2.6, G2), 1e-3, Proofs::Prove, false),
        (37., (2., G2), (2., c), 3e-5, Proofs::Sample, true),
    ] {
        let body = drilled(0., inner);
        let mut asks = past_the_wall(&body, outer, bore, over);
        if turned {
            asks.reverse();
        }
        refused_by_name(&body, &asks, proofs);
    }
}

/// Row `PF11386`: the size named for two curvature-continuous rounds is built.
#[test]
fn the_size_named_for_two_smooth_rounds_is_built() {
    let body = drilled(0., 0.);
    let mut asks = past_the_wall(&body, (2., G2), (2., G2), 3e-5);
    let fits = refused_by_name(&body, &asks, Proofs::Sample).unwrap();
    for ask in &mut asks {
        ask.size = Size::Radius(mm(fits));
    }
    sound(&try_in(&body, &asks, Proofs::Sample).unwrap());
}

/// A tube 10 high, `r` about the origin, its hole `ri` about the place `(x, y)`; the edges of its
/// top; and the volume left of it by plain rounds of `s` on both, each by itself.
fn off_axis(r: f64, ri: f64, [x, y]: [f64; 2], s: f64) -> (Brep, Vec<EdgeId>, f64) {
    let doc = Document::default();
    let rod = |x: f64, y: f64, z: f64, r: f64, h: f64| {
        let mut plain = PlainCx::new();
        let made = cylinder(&upright(x, y, z, 0.), mm(r), mm(h), &mut plain.cx(&doc));
        made.unwrap().body
    };
    let hole = rod(x, y, -1., ri, 12.);
    let body = combine(&rod(0., 0., 0., r, 10.), &hole, BooleanOp::Subtract);
    let top = body.edges().filter(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let ts = [interval.min(), interval.mid()];
        ts.iter().all(|&t| (curve.point(t).z - 10.).abs() < 1e-9)
    });
    let top: Vec<_> = top.map(scx_brep::Edge::id).collect();
    assert_eq!(top.len(), 2);
    let v = 10. * PI * (r * r - ri * ri) - off_rim(r, -1., s, false) - off_rim(ri, 1., s, false);
    (body, top, v)
}

/// The loops of the flat ring left at the top.
fn flat_loops(b: &Brep) -> usize {
    let top = |f: &scx_brep::Face<'_>| f.bounding_box().is_some_and(|b| b.z_min() > 9.9);
    b.faces().find(top).unwrap().loops().len()
}

/// Row `PF11386`: the rails of a tube's two rims cross in a narrow lens where the hole stands off
/// the axis, the wall too thin at one place alone. With the seam beside the deepest place the two
/// were made to touch there, one loop, though 3e-5 past each other: refused by name, as where they
/// pass all the way round, and like those one at 1.5e-5. Where the rounds end on their own crossing the flat is a crescent, a right
/// body (row `PF11501`: not at every seam). With more wall the flat ring stays whole.
#[test]
fn rounds_that_cross_at_one_place_of_a_tube_off_its_axis_are_refused() {
    let c = Section::Circle;
    for (at, off, section, over, loops) in [
        (0.3, 0.1, c, 3e-5, None),
        (0.3, 0.1, c, 1.5e-5, Some(1)),
        (217., 1e-3, c, 3e-5, None),
        (100., 0.1, c, 3e-5, Some(1)),
        (100., 0.1, G2, 3e-5, Some(1)),
        (100., 0.1, c, -1e-4, Some(2)),
    ] {
        let (y, x) = scx_num::fmath::sin_cos(f64::to_radians(at));
        let (body, edges, v) = off_axis(14., 10. - off + over, [off * x, off * y], 2.);
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(2.)),
            section,
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{at} {off} {section:?} {over:e} {proofs:?}");
            match try_in(&body, core::slice::from_ref(&ask), proofs) {
                Ok(b) => {
                    assert_eq!(
                        (Some(flat_loops(&b)), b.faces().len()),
                        (loops, 6),
                        "{what}"
                    );
                    sound(&b);
                    if section == c {
                        close(vol(&b), v);
                    }
                }
                Err(e) => assert!(
                    loops.is_none() && matches!(e, InsertError::TooLarge { .. }),
                    "{what}: {e:?}"
                ),
            }
        }
    }
}

/// Rows `PF11386`, `PF11501`: with a seam in the lens, 1e-3 deep, the two rounds end on their own
/// crossing there and the flat is a crescent of one loop: a right body, which the test of the two
/// rings leaves alone. (Seams elsewhere: refused, row `PF11501`.)
#[test]
fn rounds_that_meet_in_a_lens_at_a_seam_leave_a_crescent() {
    // two rounds of 1.7 on a wall of 3.399 at its thinnest, the hole 0.1 off the axis
    let (body, edges, v) = off_axis(15., 11.501, [0.1, 0.], 1.7);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.7)),
        section: Section::Circle,
    };
    let b = try_in(&body, &[ask], Proofs::Prove).unwrap();
    assert_eq!((b.faces().len(), flat_loops(&b)), (6, 1));
    close(vol(&b), v);
}

/// Row `PF11386`: a bore's rim and the straight side beside it, both rounded, the two rounds just
/// touching. With curvature-continuous rounds the rails are nets, and the straight one is not read as
/// a line: the body is right, and says that the two rails are not proved apart, under Prove too. With
/// circular rounds, or 1e-3 of flat between them, it owes nothing of the kind.
#[test]
fn smooth_rounds_of_a_bore_and_the_side_beside_it_that_touch_say_what_they_owe() {
    use scx_brep::op::{WarningKind, sampled_warnings};
    use scx_num::cert::Owed;
    let block = |x: f64| {
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let at = Frame::new(Point3::new(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at, [mm(30.), mm(20.), mm(10.)], &mut plain.cx(&doc));
        let bore = cylinder(
            &upright(x, 10., -1., 0.),
            mm(4.),
            mm(12.),
            &mut plain.cx(&doc),
        );
        combine(
            &block.unwrap().body,
            &bore.unwrap().body,
            BooleanOp::Subtract,
        )
    };
    let edges = |b: &Brep, on: &dyn Fn(Point3) -> bool| -> Vec<EdgeId> {
        let on = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = [interval.min(), interval.mid(), interval.max()];
                let mut at = at.iter().map(|&t| curve.point(t));
                at.all(|p| (p.z - 10.).abs() < 1e-9 && on(p))
            }
            EdgeShape::Collapsed => false,
        };
        b.edges().filter(on).map(scx_brep::Edge::id).collect()
    };
    for (section, wall, owes) in [
        (G2, 0., true),
        (G2, 1e-3, false),
        (Section::Circle, 0., false),
    ] {
        let x = 4. + 2. * 1.7 + wall;
        let body = block(x);
        let side = edges(&body, &|p| p.x.abs() < 1e-9);
        let mouth = edges(&body, &|p| {
            (scx_num::fmath::hypot(p.x - x, p.y - 10.) - 4.).abs() < 1e-9
        });
        assert!(side.len() == 1 && !mouth.is_empty());
        let asks = [side, mouth].map(|edges| BlendAsk {
            edges,
            size: Size::Radius(mm(1.7)),
            section,
        });
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = try_in(&body, &asks, proofs).unwrap();
            assert_eq!(b.faces().len(), 9, "{section:?} {wall} {proofs:?}");
            sound(&b);
            let owed = sampled_warnings(&b);
            let said = |w: &&scx_brep::op::Warning| {
                matches!(
                    w.kind,
                    WarningKind::Sampled {
                        owed: Owed::RimsApart
                    }
                )
            };
            let said: Vec<_> = owed.iter().filter(said).collect();
            assert_eq!(
                said.len(),
                usize::from(owes),
                "{section:?} {wall}: {owed:?}"
            );
            // it stands on an edge of the top, between the two rounds
            for w in said {
                let scx_brep::Entity::Edge(e) = w.entity else {
                    panic!("{w:?}");
                };
                let mut sides = b.edge(e).unwrap().fins();
                assert!(sides.any(|f| {
                    let top = b.face(f.face).unwrap();
                    matches!(top.surface(), Surface::Plane(_))
                        && top.bounding_box().unwrap().z_min() > 9.9
                }));
            }
        }
    }
}

/// A boss 14 x 20 less a hole of 10, `k` times the size, the seam of the hole's wall `turn` round from
/// the boss's, its foot at the height `up`.
fn bored_boss(k: f64, turn: f64, up: f64) -> Brep {
    let wall = |r: f64, z: f64, h: f64, seam: f64| {
        let (s, c) = scx_num::fmath::sin_cos(seam);
        let at = Frame::new(
            Point3::new(0., 0., up + z * k),
            Vec3::Z,
            Vec3::new(c, s, 0.),
        )
        .unwrap();
        cylinder(
            &at,
            mm(r * k),
            mm(h * k),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    combine(
        &wall(14., 0., 20., 0.),
        &wall(10., -1., 22., turn),
        BooleanOp::Subtract,
    )
}

/// The rim of radius `r k` at the height `top` of a [`bored_boss`] blended by `s k`.
fn blended(
    body: &Brep,
    top: f64,
    k: f64,
    r: f64,
    (s, chamfer): (f64, bool),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = size(s * k, chamfer);
    let edges = rim(body, r * k, top);
    assert!(!edges.is_empty());
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let b = blend(body, &[ask], &mut cx)?.done.body;
    let found = scx_check::check(&b, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    Ok(b)
}

/// Row `PF11782`, #2454: a round or a chamfer that uses up a flat ring, the seams of the two walls it
/// joins a hair apart on the ring. The reach the two rims are one within took two seam feet up to 2e-5
/// apart for one point, while a wall closes on its own ruling to the resolution alone: each spacing
/// from 1e-5 to 2e-5 was refused. Nearer than the resolution the feet are one vertex, farther apart
/// two, and the volume is the one of seams that agree. One rim is chamfered first and the other then
/// takes the ring that is left. (A spacing of the resolution itself is
/// [`feet_the_resolution_apart_are_refused_by_name`]'s.)
#[test]
fn a_ring_goes_however_near_the_two_seams_are() {
    for k in [0.01, 1., 1000.] {
        for (chamfered, other, side) in [(10., 14., -1.), (14., 10., 1.)] {
            for chamfer in [false, true] {
                let want = 1920. * PI
                    - off_rim(chamfered, -side, 1., true)
                    - off_rim(other, side, 3., chamfer);
                // where the ring's one rim lies, by its radius
                let at = if other > chamfered { 11. } else { 13. };
                for gap in [0., 9e-6, 1.1e-5, 1.5e-5, 2e-5, 2.1e-5, 1e-2] {
                    for gap in [gap, -gap] {
                        // a hair's edge on a body of 28 m is slow to check: two spacings there
                        if k == 1000. && (chamfer || ![1.1e-5, 2e-5].contains(&gap)) {
                            continue;
                        }
                        let turn = gap / (at * k);
                        for proofs in [Proofs::Prove, Proofs::Sample] {
                            let what = format!("{k} {other} {chamfer} {gap:e} {proofs:?}");
                            let body = bored_boss(k, turn, 0.);
                            let body =
                                blended(&body, 20. * k, k, chamfered, (1., true), proofs).unwrap();
                            let b = blended(&body, 20. * k, k, other, (3., chamfer), proofs)
                                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                            assert_eq!(b.faces().len(), 5, "{what}");
                            close(vol(&b) / (k * k * k), want);
                            let feet = rim(&b, at * k, 20. * k).len();
                            assert_eq!(feet, if gap.abs() < 1e-5 { 1 } else { 2 }, "{what}");
                            let off = b.vertices().filter_map(scx_brep::Vertex::accuracy);
                            assert!(off.map(|r| r.acc.length().mm()).all(|w| w < 1e-8), "{what}");
                        }
                    }
                }
            }
        }
    }
}

/// The same with both rims rounded in one ask, each by half the ring: the two rounds meet in the one
/// rim left, and the seams' feet on it are told apart as on a ring blended in two steps.
#[test]
fn two_rounds_meet_however_near_the_two_seams_are() {
    let want = 1920. * PI - off_rim(10., 1., 2., false) - off_rim(14., -1., 2., false);
    for gap in [0., 9e-6, 1.1e-5, 1.5e-5, 2e-5, 2.1e-5, 1e-2] {
        for gap in [gap, -gap] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{gap:e} {proofs:?}");
                let b = both_rims(&bored_boss(1., gap / 12., 0.), 20., 2., proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(b.faces().len(), 5, "{what}");
                close(vol(&b), want);
                let feet = rim(&b, 12., 20.).len();
                assert_eq!(feet, if gap.abs() < 1e-5 { 1 } else { 2 }, "{what}");
            }
        }
    }
}

/// The first of them moved 100 km up its axis, square to the rims: that takes nothing off how far apart
/// the feet are along them, so the same spacings are one vertex or two as at the origin. An allowance
/// for rounding that went by the height took feet 9.5e-6 apart for two there, and the edge between
/// them, shorter than the resolution, was refused.
#[test]
fn how_near_the_two_seams_are_is_told_far_up_the_axis_too() {
    let up = 1e8;
    let want = 1920. * PI - off_rim(10., 1., 1., true) - off_rim(14., -1., 3., false);
    for gap in [0., 9.5e-6, 1.1e-5, 1.5e-5] {
        for gap in [gap, -gap] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{gap:e} {proofs:?}");
                let body = bored_boss(1., gap / 11., up);
                let body = blended(&body, up + 20., 1., 10., (1., true), proofs).unwrap();
                let b = blended(&body, up + 20., 1., 14., (3., false), proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(b.faces().len(), 5, "{what}");
                close(vol(&b), want);
                let feet = rim(&b, 11., up + 20.).len();
                assert_eq!(feet, if gap.abs() < 1e-5 { 1 } else { 2 }, "{what}");
            }
        }
    }
}

/// The same ring 268 km up is refused by name; it was built before PF12016. The round's rail runs along the
/// ring's other rim, and that it is held there all along is proved on the places as they are stored: the
/// proof's allowance for their rounding goes by the height and takes up the resolution somewhere
/// between 140 km, where it still builds, and 268 km. To prove it, the two curves would have to be read from a place near them.
#[test]
fn a_full_width_round_268_km_up_is_refused_by_name() {
    let up = 268_435_456.;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = blended(
            &bored_boss(1., 0., up),
            up + 20.,
            1.,
            10.,
            (1., true),
            proofs,
        )
        .unwrap();
        let e = blended(&body, up + 20., 1., 14., (3., false), proofs).unwrap_err();
        assert!(
            matches!(
                e,
                InsertError::Plan(PlanError::Trace {
                    cause: TraceError::RegionUnproved { .. },
                    ..
                })
            ),
            "{proofs:?}: {e:?}"
        );
    }
}

/// Reviews 1387S and 1392R: feet the resolution apart, and a rounding less or more. Two feet are two only
/// where the vertices and the edge between them are stored farther apart than the resolution for certain:
/// a body with two vertices nearer than that was built far up the axis, where the check found them. A pair
/// that is not told is refused by its own name, at the origin as well; every one that is told builds, and
/// is clean ([`blended`] asks the Full check).
#[test]
fn feet_the_resolution_apart_are_refused_by_name() {
    let want = 1920. * PI - off_rim(10., 1., 1., true) - off_rim(14., -1., 3., false);
    for up in [0., 1e8] {
        for gap in [9.5e-6, 1e-5 - 1e-14, 1e-5, 1e-5 + 1e-14, 1.1e-5] {
            for gap in [gap, -gap] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{up} {gap:e} {proofs:?}");
                    let body = bored_boss(1., gap / 11., up);
                    let body = blended(&body, up + 20., 1., 10., (1., true), proofs).unwrap();
                    let got = blended(&body, up + 20., 1., 14., (3., false), proofs);
                    // a rounding more is told at the origin, where the places are stored finely enough
                    let near = (gap.abs() - 1e-5).abs() < 1e-13;
                    if near && (up > 0. || gap.abs() <= 1e-5) {
                        let e = got.unwrap_err();
                        assert!(matches!(e, InsertError::SeamFeet { .. }), "{what}: {e:?}");
                        continue;
                    }
                    let b = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_eq!(b.faces().len(), 5, "{what}");
                    close(vol(&b), want);
                    let feet = rim(&b, 11., up + 20.).len();
                    assert_eq!(feet, if gap.abs() < 1e-5 { 1 } else { 2 }, "{what}");
                }
            }
        }
    }
}

/// Review 1395R: a round 1.9e-5 short of the ring leaves a ring wider than the resolution, which is a
/// face of the body. With the two seams nearer than the resolution along it, the blend is refused by
/// name; it is not built without that face, as it was for a while. The control is a round 9e-6 short: what
/// is left there is thinner than the resolution and goes, for five faces at the same spacings.
#[test]
fn a_ring_wider_than_the_resolution_is_not_taken_away_under_near_seams() {
    for k in [0.01, 1., 1000.] {
        for gap in [9e-6, 9.5e-6] {
            for gap in [gap, -gap] {
                // slow there, as in [`a_ring_goes_however_near_the_two_seams_are`]
                if k == 1000. && gap != 9.5e-6 {
                    continue;
                }
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{k} {gap:e} {proofs:?}");
                    let body = bored_boss(k, gap / (11. * k), 0.);
                    let body = blended(&body, 20. * k, k, 10., (1., true), proofs).unwrap();
                    let round = |short: f64| {
                        blended(&body, 20. * k, k, 14., (3. - short / k, false), proofs)
                    };
                    let e = round(1.9e-5).unwrap_err();
                    assert!(
                        matches!(e, InsertError::RingBetween { .. }),
                        "{what}: {e:?}"
                    );
                    let b = round(9e-6).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_eq!(b.faces().len(), 5, "{what}");
                    let want = 1920. * PI
                        - off_rim(10., 1., 1., true)
                        - off_rim(14., -1., 3. - 9e-6 / k, false);
                    // the ring that went is that much of the round's rim, and no deeper
                    let v = vol(&b) / (k * k * k);
                    assert!((v - want).abs() <= 100. * 9e-6 / k, "{what}: {v} {want}");
                }
            }
        }
    }
}
