// Written for solidcorex. Apache-2.0.
//! Row PF9011: a shell of a block with a spline side, its whole top rim rounded. The spline's
//! round is moved in place on a fitted net, and its mitres with the straight sides' rounds end
//! at the rim's corners, where the two rounds touch under the flat: they were met on the net,
//! which moved their ends 1.2e-5 off the corners (an invalid body, or a refusal).
//!
//! The block is 20 by 10 by 10; the side `y = 10` is the natural cubic through (20, 10),
//! (15, 10 + h), (5, 10 + h), (0, 10). The volumes integrate its sections outside the kernel:
//! at each height the outline with every side moved in by its wall and round, the spline side
//! along its normals, cut by its neighbours (Gauss, 32 points a piece); a drafted side is moved
//! in by `z tan a` more. solidcore refuses every one of them (`Unsupported`), but for the
//! drafted block.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{Span, extrude_joined};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_offset::{BlendWhy, Join, JoinWhy, OffsetError, OffsetUnsupported, draft_faces, shell};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::Plane;
use scx_surface::blend::Section;

use crate::sc_b11::{at, face_at, mm, p2, sound, vol};

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block, its spline side leaned in by `deg` about the bottom, its top rim rounded `r`.
fn block(h: f64, deg: f64, r: f64, proofs: Proofs) -> Brep {
    let through = [[20.0, 10.0], [15.0, 10.0 + h], [5.0, 10.0 + h], [0.0, 10.0]];
    let through: Vec<_> = through.iter().map(|p| p2(p[0], p[1])).collect();
    let spans = fit_beziers(&through, Closure::Open).unwrap();
    let [p, q, s, t] = spans[1];
    let middle = [10.0, (p.y + 3.0 * (q.y + s.y) + t.y) / 8.0, 5.0];
    let mut sides = vec![
        Segment::line(p2(0.0, 0.0), p2(20.0, 0.0)),
        Segment::line(p2(20.0, 0.0), p2(20.0, 10.0)),
    ];
    sides.extend(
        spans
            .into_iter()
            .map(|[a, b, c, d]| Segment::cubic(a, b, c, d)),
    );
    sides.push(Segment::line(p2(0.0, 10.0), p2(0.0, 0.0)));
    // the spline's three spans are one curve
    let joins = vec![vec![false, false, false, true, true, false]];
    under(proofs, |cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let over = Span::new(mm(0.0), mm(10.0));
        let mut b = extrude_joined(&region, &joins, &at([0.0; 3]), over, cx)
            .unwrap()
            .body;
        if deg != 0.0 {
            let side = face_at(&b, middle);
            let floor = Plane::new(at([0.0; 3]));
            b = draft_faces(&b, &[side], &floor, UnitVec3::Z, deg.to_radians(), cx)
                .unwrap()
                .body;
        }
        let top = face_at(&b, [10.0, 5.0, 10.0]);
        let rim: Vec<_> = b.face(top).unwrap().uses().map(|u| u.edge().id()).collect();
        assert_eq!(rim.len(), 4);
        let ask = BlendAsk {
            edges: rim,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        blend(&b, &[ask], cx).unwrap().done.body
    })
}

/// The block shelled to the wall `t`, closed.
fn hollowed(b: &Brep, t: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    under(proofs, |cx| {
        shell(b, &[], mm(-t), Join::Extend, cx).map(|d| d.body)
    })
}

/// Each `[h, deg, r, t, volume]` in both modes: a clean solid of the volume, to 4e-7 of it (a
/// regression threshold: the walls stand on nets within 5e-6 mm of the exact offsets), its
/// two mitres owing both their debts.
fn holds(cases: &[[f64; 5]]) {
    for &[h, deg, r, t, want] in cases {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("h {h}, {deg} deg, r {r}, wall {t}, {proofs:?}");
            let made = hollowed(&block(h, deg, r, proofs), t, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            // the two mitres of the spline's round: the cubic between stations and the net owed
            let owing = made
                .edges()
                .filter_map(|e| e.geometry().accuracy.as_deref())
                .filter(|r| {
                    let owes = |o| r.basis.debts().iter().any(|b| b.owes() == Some(o));
                    owes(Owed::CreaseStations) && owes(Owed::MovedRound)
                })
                .count();
            assert_eq!(owing, 2, "{case}");
            let got = vol(&made);
            assert!(
                (got - want).abs() <= 4e-7 * want,
                "{case}: {got}, want {want}"
            );
        }
    }
}

#[test]
fn a_rim_round_beside_a_spline_ends_at_its_corners() {
    holds(&[
        [3.5, 0.0, 1.5, 1.0, 967.518_368],
        [3.5, 0.0, 1.5, 0.3, 319.017_833],
        [3.5, 0.0, 3.0, 1.0, 926.899_049],
        [3.5, 0.0, 0.5, 0.3, 327.191_273],
    ]);
}

/// The corners between the spline and the sides sharper than square, and all but square.
#[test]
fn a_sharper_corner_keeps_its_mitre() {
    holds(&[
        [-3.0, 0.0, 1.5, 1.0, 722.567_321],
        [0.2, 0.0, 1.5, 1.0, 830.596_561],
    ]);
}

/// On a leaning wall the round and the straight side's end at different heights, and the moved
/// mitre does not end over the old one's end.
#[test]
fn a_leaning_spline_wall_keeps_its_mitre() {
    holds(&[
        [3.5, 5.0, 1.5, 1.0, 942.751_014],
        [3.5, -5.0, 1.5, 1.0, 993.015_869],
    ]);
}

/// A side leaned outward, its round no larger than the wall (row PF9145): the round lies lower
/// on it than the straight sides' do and runs out convex onto the end walls. It drops as a
/// straight round there does, and the cavity is the sharp block's: no edge of a moved round is
/// left. With the bottom closed and open.
#[test]
fn an_outward_leaning_wall_s_round_thinner_than_the_wall_drops() {
    // lean, radius, wall, the volume closed and open
    let cases = [
        [-5.0, 0.5, 1.0, 1_018.325_731, 815.221_600],
        [-5.0, 1.0, 1.0, 1_007.479_851, 804.375_720],
        [-1.0, 0.5, 1.0, 995.816_965, 793.345_660],
        [-10.0, 1.5, 2.0, 1_778.821_390, 1_472.322_800],
    ];
    for [deg, r, t, closed, bottom] in cases {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = block(3.5, deg, r, proofs);
            let floor = face_at(&b, [10.0, 5.0, 0.0]);
            for (open, want) in [(vec![], closed), (vec![floor], bottom)] {
                let case = format!("{deg} deg, r {r}, wall {t}, open {open:?}, {proofs:?}");
                let made = under(proofs, |cx| shell(&b, &open, mm(-t), Join::Extend, cx))
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                    .body;
                sound(&case, &made);
                let got = vol(&made);
                assert!(
                    (got - want).abs() <= 4e-7 * want,
                    "{case}: {got}, want {want}"
                );
            }
        }
    }
}

/// Outward the corners move past the ends of the spline's round, which has nothing there:
/// refused, naming the round, in both modes.
#[test]
fn a_round_that_ends_short_of_its_moved_corner_is_named() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = hollowed(&block(3.5, 0.0, 0.5, proofs), -1.0, proofs);
        assert!(
            matches!(
                made,
                Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                    why: BlendWhy::Short,
                    ..
                }))
            ),
            "{proofs:?}: {made:?}"
        );
    }
}

/// A mitre a vertex cuts before it reaches a rail is refused, naming its first piece: nothing
/// there says how far along the section it runs.
#[test]
fn a_mitre_cut_before_its_rail_is_refused() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let b = block(3.5, 0.0, 1.5, proofs);
        // from the wall's corner (0, 10, 8.5) to the flat's
        let mitre = b
            .edges()
            .find(|e| {
                let near = |p: Point3, v: scx_brep::Vertex<'_>| p.distance(v.point()) < 1.0e-3;
                let low = Point3::new(0.0, 10.0, 8.5);
                (near(low, e.start()) && e.end().point().z > 9.9)
                    || (near(low, e.end()) && e.start().point().z > 9.9)
            })
            .unwrap();
        let EdgeShape::Curve { interval, .. } = mitre.shape() else {
            panic!("a curve");
        };
        let cut = under(proofs, |cx| {
            scx_local::split_edge(&b, mitre.id(), interval.mid(), cx)
                .unwrap()
                .done
                .body
        });
        let made = hollowed(&cut, 1.0, proofs);
        assert!(
            matches!(
                made,
                Err(OffsetError::Unsupported(OffsetUnsupported::Join {
                    edge: Some(_),
                    why: JoinWhy::Crease,
                }))
            ),
            "{proofs:?}: {made:?}"
        );
    }
}
