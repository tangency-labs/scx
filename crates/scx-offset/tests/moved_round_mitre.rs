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

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope, check};
use scx_make::{Span, extrude_joined};
use scx_num::budget::Stop;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_offset::{Join, OffsetError, draft_faces, shell};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::Plane;
use scx_surface::blend::Section;

use crate::chamfer_run_on::moved_pair_alone;
use crate::sc_b11::{at, face_at, mm, p2, sound, vol};

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The block, its spline side leaned in by `deg` about the bottom, its top rim rounded `r`.
fn block(h: f64, deg: f64, r: f64, proofs: Proofs) -> Brep {
    rimmed(h, deg, Size::Radius(mm(r)), Section::Circle, proofs)
}

/// The block of [`block`] with its top rim blended by `size` and `section`.
fn rimmed(h: f64, deg: f64, size: Size, section: Section, proofs: Proofs) -> Brep {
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
            b = draft_faces(
                &b,
                &[side],
                &floor,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(deg.to_radians()),
                cx,
            )
            .unwrap()
            .body;
        }
        let top = face_at(&b, [10.0, 5.0, 10.0]);
        let rim: Vec<_> = b.face(top).unwrap().uses().map(|u| u.edge().id()).collect();
        assert_eq!(rim.len(), 4);
        let ask = BlendAsk {
            edges: rim,
            size,
            section,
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
/// regression threshold: the walls stand on nets within 5e-6 mm of the exact offsets). The rounds
/// come off together and are rolled again at their new radius (row PF9058), so no mitre is an
/// edge moved with its round.
fn holds(cases: &[[f64; 5]]) {
    for &[h, deg, r, t, want] in cases {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("h {h}, {deg} deg, r {r}, wall {t}, {proofs:?}");
            let made = hollowed(&block(h, deg, r, proofs), t, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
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

/// A side leaned in, the rim chamfered 1.5 (row PF9010). At the corner the leaned wall's chamfer
/// ends 0.006 above the straight side's, and an edge 0.009 long between that chamfer and the
/// spline wall joins them. Moved in, the two heights change order: the edge goes, and one
/// between the spline's chamfer and the end wall takes its place. solidcore builds the two open
/// bodies (723.3843 and 1298.3879) and refuses the closed ones.
///
/// Every wall, chamfer and offset of them has one slope, so a section at any height is the
/// outline with each side moved in by one distance; the volumes integrate those sections.
#[test]
fn a_leaning_spline_wall_s_chamfer_turns_its_corner_edge() {
    // Each is checked in the mode it is made in. Under Prove the first and the last may leave one
    // question undecided: a proof that the spline wall and its chamfer meet nowhere but at the
    // edge they share stalls beside it (row PF9515).
    let cases = [
        (1.0, true, 723.384_322, true),
        (1.0, false, 924.721_417, false),
        (2.0, true, 1_298.387_930, false),
        (2.0, false, 1_596.295_929, true),
    ];
    for (t, opened, want, owes) in cases {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("wall {t}, open {opened}, {proofs:?}");
            let size = Size::Chamfer(Chamfer::Equal(mm(1.5)));
            let b = rimmed(3.5, 5.0, size, Section::Chord, proofs);
            let open = if opened {
                vec![face_at(&b, [10.0, 5.0, 0.0])]
            } else {
                vec![]
            };
            let made = under(proofs, |cx| shell(&b, &open, mm(-t), Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .body;
            let report = under(proofs, |cx| check(&made, cx, Scope::Full)).unwrap();
            if owes && proofs == Proofs::Prove {
                moved_pair_alone(&case, (&b, &made), &report);
            } else {
                assert!(
                    report.is_clean() && report.class == Class::Solid,
                    "{case}: {report:?}"
                );
            }
            let got = vol(&made);
            assert!(
                (got - want).abs() <= 4e-7 * want,
                "{case}: {got}, want {want}"
            );
        }
    }
}

/// Outward the corners move past the ends of the spline's round, which has nothing there: moved
/// in place it is refused as too short, rolled again it reaches them (row PF9058).
#[test]
fn a_round_whose_corners_move_past_its_ends_is_rolled_again() {
    holds(&[[3.5, 0.0, 0.5, -1.0, 1_287.107_840]]);
}

/// A mitre in two edges, cut by a vertex at its middle: the rounds beside it come off and are
/// rolled again (row PF9058), and the shell is the uncut mitre's.
#[test]
fn a_mitre_in_two_edges_is_made_again() {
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
        let made = hollowed(&cut, 1.0, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        sound(&format!("{proofs:?}"), &made);
        let (got, want) = (vol(&made), 967.518_368);
        assert!(
            (got - want).abs() <= 4e-7 * want,
            "{proofs:?}: {got}, want {want}"
        );
    }
}
