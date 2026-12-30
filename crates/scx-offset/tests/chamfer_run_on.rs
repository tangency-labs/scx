// Written for solidcorex. Apache-2.0.
//! Row PF9417: shells of a block with a leaning spline side, its whole top rim chamfered. The
//! spline side's chamfer runs on past the edge's ends along the curve its walls go on meeting in,
//! and past that by the curve's tangent line. Before, it was the curve's own last cubic carried on:
//! the chamfer's margin reached into that, its offset turned over there past the trimmed face
//! (`Flaw::Folds`), and outward the corners were not found.
//!
//! The block is 20 by 10 by 10; the side `y = 10` is the natural cubic through (20, 10),
//! (15, 13.5), (5, 13.5), (0, 10), leaned about the bottom. The volumes integrate its sections
//! outside the kernel: at each height the outline with every side and chamfer moved by the wall
//! along its own normal, cut by its neighbours (Gauss, 32 points a piece).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Findings, Scope, Undecided, check};
use scx_make::{Span, extrude_joined};
use scx_num::budget::Stop;
use scx_num::vector3d::UnitVec3;
use scx_offset::{Join, draft_faces, shell};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use crate::sc_b11::{at, face_at, mm, p2, vol};

/// The block, its spline side leaned in by `deg` about the bottom, its whole top rim chamfered
/// `c` along both faces.
fn chamfered(deg: f64, c: f64, settings: &Settings) -> Brep {
    let through = [[20.0, 10.0], [15.0, 13.5], [5.0, 13.5], [0.0, 10.0]];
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
    under(settings, |cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let over = Span::new(mm(0.0), mm(10.0));
        let b = extrude_joined(&region, &joins, &at([0.0; 3]), over, cx)
            .unwrap()
            .body;
        let side = face_at(&b, middle);
        let floor = Plane::new(at([0.0; 3]));
        let b = draft_faces(
            &b,
            &[side],
            &floor,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(deg.to_radians()),
            cx,
        )
        .unwrap()
        .body;
        let top = face_at(&b, [10.0, 5.0, 10.0]);
        let rim: Vec<_> = b.face(top).unwrap().uses().map(|u| u.edge().id()).collect();
        assert_eq!(rim.len(), 4);
        let ask = BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(c))),
            section: Section::Chord,
        };
        blend(&b, &[ask], cx).unwrap().done.body
    })
}

fn under<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

/// `[lean, chamfer, wall, volume]`, the wall outward where negative, closed: a clean solid of the
/// volume, to 4e-7 of it (a regression threshold), with geometry promotion on and off.
fn holds(cases: &[([f64; 4], &[Proofs])]) {
    for &([deg, c, t, want], modes) in cases {
        for &proofs in modes {
            for disabled in [false, true] {
                let case =
                    format!("{deg} deg, chamfer {c}, wall {t}, {proofs:?}, disabled {disabled}");
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(disabled);
                let b = chamfered(deg, c, &settings);
                let made = under(&settings, |cx| shell(&b, &[], mm(-t), Join::Extend, cx))
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                    .body;
                let report = under(&settings, |cx| check(&made, cx, Scope::Full)).unwrap();
                assert!(
                    report.is_clean() && report.class == Class::Solid,
                    "{case}: {report:?}"
                );
                let got = vol(&made);
                assert!(
                    (got - want).abs() <= 4e-7 * want,
                    "{case}: {got}, want {want}"
                );
            }
        }
    }
}

/// Built before with a fold in the moved chamfer past its trimmed face. (Under Prove the first
/// is built too, with one question of the full check undecided, as before.)
#[test]
fn a_moved_chamfer_does_not_fold_past_its_face() {
    let sampled = &[Proofs::Sample][..];
    holds(&[
        ([-5.0, 3.0, 1.5, 1_271.998_246], sampled),
        ([-5.0, 3.0, 3.0, 2_029.093_500], sampled),
        ([-5.0, 3.0, 4.0, 2_309.562_281], sampled),
    ]);
}

/// Refused before: moved outward, the chamfer of a side leaned inward had no corner to end at.
#[test]
fn an_inward_leaning_walls_chamfer_finds_its_corners_outward() {
    let both = &[Proofs::Prove, Proofs::Sample][..];
    holds(&[
        ([10.0, 3.0, -2.0, 2_581.209_102], both),
        ([5.0, 1.5, -2.0, 2_761.361_978], both),
        ([5.0, 3.0, -3.0, 4_451.243_154], both),
    ]);
}

/// Row PF9058: the moved chamfer's net folds 7 mm past the face, where the lines across the bent
/// rim cross: the net is cut to the face, and the check reads no fold (`Flaw::Folds`). Refused
/// before the corners of a chamfered rim could flip. At wall 3 the margin ends short of the fold.
#[test]
fn a_moved_chamfer_is_cut_where_its_net_folds_past_the_face() {
    let both = &[Proofs::Prove, Proofs::Sample][..];
    holds(&[
        ([10.0, 3.0, 3.0, 1_847.796_707], both),
        ([10.0, 3.0, 4.0, 2_079.322_105], both),
    ]);
}

/// `made`, a shell of `b` under Prove, is a solid with no finding, and `report` leaves nothing open but
/// whether its two faces on nets, the leaned wall moved and its chamfer moved, meet away from their
/// edge (row PF9515).
pub(crate) fn moved_pair_alone(case: &str, (b, made): (&Brep, &Brep), report: &Findings) {
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    let moved: Vec<_> = made
        .faces()
        .filter(|f| b.face(f.id()).is_none() && matches!(f.surface(), Surface::Nurbs(_)))
        .map(scx_brep::Face::id)
        .collect();
    let [wall, chamfer] = moved[..] else {
        panic!("{case}: {moved:?}");
    };
    assert!(
        report.undecided.iter().all(|u| matches!(
            *u,
            Undecided::SsiRefused { a, b, .. }
                if [a, b] == [wall, chamfer] || [a, b] == [chamfer, wall]
        )),
        "{case}: {:?}",
        report.undecided
    );
}

/// Row PF9515: built under Prove at the integral's volume and with no finding, one question of the
/// full check left open: whether the moved leaned wall and its moved chamfer meet anywhere but at
/// the edge they share. That pair alone may be left open. (Clean in Sample, as above.)
#[test]
fn only_the_moved_wall_and_its_chamfer_may_stay_undecided() {
    for (deg, c, t, opened, want) in [
        // proved clean before row PF9058
        (-5.0, 3.0, 4.0, false, 2_309.562_281),
        (-10.0, 1.5, -1.5, false, 2_071.369_468),
        (5.0, 3.0, 2.0, false, 1_490.637_624),
        (5.0, 1.5, 1.0, true, 723.384_322),
        (5.0, 1.5, 2.0, false, 1_596.295_929),
        (10.0, 3.0, 2.0, true, 1_156.063_120),
    ] {
        let case = format!("{deg} deg, chamfer {c}, wall {t}, open {opened}");
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let b = chamfered(deg, c, &settings);
        let open = if opened {
            vec![face_at(&b, [10.0, 5.0, 0.0])]
        } else {
            vec![]
        };
        let made = under(&settings, |cx| shell(&b, &open, mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{case}: {e:?}"))
            .body;
        let report = under(&settings, |cx| check(&made, cx, Scope::Full)).unwrap();
        moved_pair_alone(&case, (&b, &made), &report);
        let got = vol(&made);
        assert!(
            (got - want).abs() <= 4e-7 * want,
            "{case}: {got}, want {want}"
        );
    }
}
