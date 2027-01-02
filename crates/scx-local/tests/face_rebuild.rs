// Written for solidcorex. Apache-2.0.
//! Several faces rebuilt at once ([`edit_faces`], PF4576): the pin's `solidcore-ops`
//! `tests/face_cvs.rs` multi-face cases, on panels built here from plain values. Each result is
//! held to the check, its shared rows to bit-for-bit equality, its held rows and edges to the
//! input's own numbers, and each refusal by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_bodyq::{ContinuityTolerances, Order};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Contacts, Scope, contract};
use scx_local::{
    EdgeKind, EditLimits, EditReport, FaceRebuild, LocalCause, LocalError, LocalRefusal,
    NetRefusal, NetUnsupported, edit_faces, tied_points,
};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::rebuild::{knots_onto, row_of, uniform_on};
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::Surface;

use crate::common::with_cx;

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Sheet);
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn joined(sheets: &[&Brep]) -> Brep {
    with_cx(|cx| stitch(sheets, Want::Sheets, cx).unwrap())
        .done
        .body
}

fn nurbs_of(b: &Brep, face: FaceId) -> NurbsSurface<3> {
    let Surface::Nurbs(s) = b.face(face).unwrap().surface() else {
        panic!("not a NURBS face");
    };
    (**s).clone()
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The edges of `b` two faces use.
fn shared(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| e.uses().len() == 2)
        .map(scx_brep::Edge::id)
        .collect()
}

fn kinds(report: &EditReport) -> Vec<(EdgeId, EdgeKind)> {
    report.edges.iter().map(|e| (e.edge, e.kind)).collect()
}

/// A rebuild of face `face` of `b` into its own space: its degrees and spans.
fn own(b: &Brep, face: FaceId) -> FaceRebuild {
    let s = nurbs_of(b, face);
    let d = [s.degree(ParamAxis::U), s.degree(ParamAxis::V)];
    let n = [s.points().nrows(), s.points().ncols()];
    FaceRebuild {
        face,
        degree: d,
        spans: [n[0] - d[0], n[1] - d[1]],
    }
}

fn bezier(d: usize) -> KnotVector {
    let mut k = vec![0.0; d + 1];
    k.extend(vec![1.0; d + 1]);
    KnotVector::new(d, k).unwrap()
}

/// A cubic along x at `y`, its four control points at heights `z` (the pin's `cubic`).
fn cubic(y: f64, z: [f64; 4]) -> Vec<[f64; 3]> {
    (0..4).map(|i| [i as f64, y, z[i]]).collect()
}

/// The seam's cubic, at `y = 1`.
fn seam_cubic() -> Vec<[f64; 3]> {
    cubic(1.0, [0.0, 0.5, -0.5, 0.0])
}

/// A panel quadratic across its three sections (rows by u along y), each a cubic along x (v).
fn panel(sections: [Vec<[f64; 3]>; 3]) -> Brep {
    let pts: Vec<[f64; 3]> = sections.into_iter().flatten().collect();
    sheet(NurbsSurface::new(bezier(2), bezier(3), Net::new(3, 4, pts).unwrap(), None).unwrap())
}

/// Two panels (the pin's `sewn_panels`): `y` 0 to 1 and 1 to 2, sewn along the seam's cubic
/// at `y = 1`; with the faces, the first (`y <= 1`) first, and the seam edge.
fn sewn_panels() -> (Brep, [FaceId; 2], EdgeId) {
    let a = panel([
        cubic(0.0, [0.0; 4]),
        cubic(0.5, [0.2, 0.0, 0.0, 0.2]),
        seam_cubic(),
    ]);
    let b = panel([
        seam_cubic(),
        cubic(1.5, [0.0, 0.3, 0.3, 0.0]),
        cubic(2.0, [0.0; 4]),
    ]);
    let body = joined(&[&a, &b]);
    let fs = faces(&body);
    assert_eq!(fs.len(), 2);
    let y = |f| nurbs_of(&body, f).points().get(0, 0).unwrap()[1];
    let pair = if y(fs[0]) < y(fs[1]) {
        [fs[0], fs[1]]
    } else {
        [fs[1], fs[0]]
    };
    let [seam] = shared(&body)[..] else {
        panic!("one shared edge")
    };
    (body, pair, seam)
}

/// The pin's `sewn_panels_rebuilt_together_share_their_seam`: two sewn panels rebuilt
/// together into their own spaces share their seam: it is inner, its two rows one curve's
/// (tied), each panel within rounding of itself, and the open edges free.
#[test]
fn sewn_panels_rebuilt_together_share_their_seam() {
    let (body, [fa, fb], seam) = sewn_panels();
    let limits = EditLimits {
        tolerance: 1e-9,
        keep: Some(keep()),
    };
    let done =
        with_cx(|cx| edit_faces(&body, &[own(&body, fa), own(&body, fb)], &limits, cx)).unwrap();
    let kinds = kinds(&done.report);
    assert!(kinds.contains(&(seam, EdgeKind::Inner)), "{kinds:?}");
    assert_eq!(
        kinds.iter().filter(|k| k.1 == EdgeKind::Free).count(),
        6,
        "{kinds:?}"
    );
    assert!(done.report.faces.iter().all(|f| f.bound <= 1e-9));
    let after = &done.done.body;
    // the two rows along the seam are the same numbers
    let (sa, sb) = (nurbs_of(after, fa), nurbs_of(after, fb));
    assert_eq!(
        row_of(sa.points(), Boundary::UMax),
        row_of(sb.points(), Boundary::UMin)
    );
    let tied = tied_points(after).unwrap();
    assert!(
        tied.iter().any(|t| t.edge == seam && t.ties.is_ok()),
        "{tied:?}"
    );
    clean(after);
}

/// The pin's `a_panel_rebuilt_alone_holds_its_seam_or_names_it`: one sewn panel rebuilt alone
/// to a target that refines its seam's cubic (two spans) holds the seam exactly: the edge's
/// curve and the neighbour's surface are the input's own. A quadratic along the seam cannot
/// hold the cubic, and the seam it moves leaves the panel beside, so it is refused naming the
/// seam and that panel; both panels asked with other span counts along the seam are refused
/// naming the seam and both.
#[test]
fn a_panel_rebuilt_alone_holds_its_seam_or_names_it() {
    let (body, [fa, fb], seam) = sewn_panels();
    let limits = EditLimits {
        tolerance: 1.0,
        keep: None,
    };
    let refining = FaceRebuild {
        face: fa,
        degree: [2, 3],
        spans: [2, 2],
    };
    let done = with_cx(|cx| edit_faces(&body, &[refining], &limits, cx)).unwrap();
    let held = done.report.edges.iter().find(|e| e.edge == seam).unwrap();
    assert_eq!((held.kind, held.moved_at_most), (EdgeKind::Held, 0.0));
    let after = &done.done.body;
    assert_eq!(
        after.edge(seam).unwrap().shape(),
        body.edge(seam).unwrap().shape()
    );
    assert_eq!(nurbs_of(after, fb), nurbs_of(&body, fb));
    clean(after);
    // a quadratic along the seam (v) cannot hold the cubic
    let quadratic = FaceRebuild {
        degree: [2, 2],
        ..refining
    };
    let refused = with_cx(|cx| edit_faces(&body, &[quadratic], &limits, cx)).unwrap_err();
    assert!(
        matches!(
            refused,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::HeldEdge { edge, neighbour }))
                if edge == seam && neighbour == fb
        ),
        "{refused:?}"
    );
    // both panels, other span counts along the seam
    let wider = FaceRebuild {
        face: fb,
        degree: [2, 3],
        spans: [2, 3],
    };
    let refused = with_cx(|cx| edit_faces(&body, &[refining, wider], &limits, cx)).unwrap_err();
    let mut want = [fa, fb];
    want.sort_unstable();
    assert!(
        matches!(
            refused,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::SpansDiffer { edge, faces }))
                if edge == seam && faces == want
        ),
        "{refused:?}"
    );
}

/// A cubic's control points along x from `a` to `b`, as many as `knots` take, lifted by
/// `bow` most at the middle (the pin's `bowed_on`).
fn bowed_on(a: [f64; 3], b: [f64; 3], bow: f64, knots: &[f64]) -> Vec<[f64; 3]> {
    let n = knots.len() - 4;
    (0..n)
        .map(|i| {
            let t = i as f64 / (n - 1) as f64;
            let lift = 1.0 - (2.0 * t - 1.0).abs();
            [
                a[0] + (b[0] - a[0]) * t,
                a[1] + (b[1] - a[1]) * t,
                a[2] + (b[2] - a[2]) * t + bow * lift,
            ]
        })
        .collect()
}

/// Panels in a strip across y (the pin's `knot_strip`): panel `k` from `y = k` to `y = k + 1`,
/// straight across (u, degree 1) between two bowed cubics along x (v) on the knots
/// `knots[k]`, stitched. With the body and its panels' faces in order of y.
fn knot_strip(knots: &[&[f64]]) -> (Brep, Vec<FaceId>) {
    let line = |y: usize, k: &[f64]| {
        let z = [[0.5, 0.0], [0.0, 0.0], [0.0, 1.0], [0.0, 0.0], [0.5, 0.0]][y];
        let y = y as f64;
        bowed_on([0.0, y, z[0]], [4.0, y, z[1]], 0.3, k)
    };
    let panels: Vec<Brep> = knots
        .iter()
        .enumerate()
        .map(|(k, kn)| {
            let mut pts = line(k, kn);
            pts.extend(line(k + 1, kn));
            let cols = kn.len() - 4;
            sheet(
                NurbsSurface::new(
                    bezier(1),
                    KnotVector::new(3, kn.to_vec()).unwrap(),
                    Net::new(2, cols, pts).unwrap(),
                    None,
                )
                .unwrap(),
            )
        })
        .collect();
    let body = joined(&panels.iter().collect::<Vec<_>>());
    let mut fs = faces(&body);
    assert_eq!(fs.len(), knots.len());
    let y = |f| nurbs_of(&body, f).points().get(0, 0).unwrap()[1];
    fs.sort_by(|&a, &b| y(a).total_cmp(&y(b)));
    for (k, &f) in fs.iter().enumerate() {
        assert_eq!(nurbs_of(&body, f).knots(ParamAxis::V), knots[k]);
    }
    (body, fs)
}

/// Two cubic knot vectors along x: on `[0, 1]` with its middle knot at a half, and the same
/// with that knot `ulps` units in the last place up, on a domain starting at `from` (the pin's
/// `two_knot_vectors`).
fn two_knot_vectors(from: f64, ulps: usize) -> ([f64; 9], [f64; 9]) {
    let first = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let middle = (0..ulps).fold(from + 0.5, |k, _| f64::next_up(k));
    let to = from + 1.0;
    (first, [from, from, from, from, middle, to, to, to, to])
}

/// The pin's `held_knots_that_differ_are_refused_naming_the_faces`: two rebuilt faces sharing
/// an edge, each holding its curved outer row on a face not picked, whose held knots along the
/// shared edge differ, cannot share one knot vector without moving one held boundary: refused
/// naming the two faces. One unit in the last place apart on `[0, 1]`, or eight on a domain at
/// `1e7` (within the rounding a held row allows for placing a knot there).
#[test]
fn held_knots_that_differ_are_refused_naming_the_faces() {
    held_knots_refused(0.0, 1);
}

/// The far half of [`held_knots_that_differ_are_refused_naming_the_faces`]: eight ulps on a
/// domain at `1e7`.
#[test]
#[ignore = "scx stitch fits a cubic pcurve, not the iso line, on an edge between faces on different domains, so the face reads as trimmed; reported to main for a PF row"]
fn held_knots_that_differ_far_off_are_refused_naming_the_faces() {
    held_knots_refused(1e7, 8);
}

fn held_knots_refused(from: f64, ulps: usize) {
    {
        let (first, second) = two_knot_vectors(from, ulps);
        let (body, fs) = knot_strip(&[&first, &first, &second, &second]);
        let (a, b) = (fs[1], fs[2]);
        let limits = EditLimits {
            tolerance: 1e-3,
            keep: None,
        };
        let refused = with_cx(|cx| edit_faces(&body, &[own(&body, a), own(&body, b)], &limits, cx))
            .unwrap_err();
        let mut want = [a, b];
        want.sort_unstable();
        match refused {
            LocalError::Refused(LocalRefusal::Net(NetRefusal::SpansDiffer {
                mut faces, ..
            })) => {
                faces.sort_unstable();
                assert_eq!(faces, want, "{from} {ulps}");
            }
            other => panic!("{from} {ulps}: {other:?}"),
        }
    }
}

/// The pin's `a_held_boundary_is_kept_bit_for_bit_and_gives_its_knots`: with one held boundary
/// on the shared edge's knots and the other face refitted, the refitted face takes the held
/// face's knots (an ulp from its own) and the edit is made. The held boundary comes out bit for
/// bit: its face's knots, its row's points and its edge's curve, so the reported movement of 0
/// is exact; the two faces' shared rows are the same numbers, and every edge ties.
#[test]
fn a_held_boundary_is_kept_bit_for_bit_and_gives_its_knots() {
    let (first, second) = two_knot_vectors(0.0, 1);
    let (body, fs) = knot_strip(&[&first, &first, &second]);
    let (a, b) = (fs[1], fs[2]);
    let limits = EditLimits {
        tolerance: 1e-6,
        keep: None,
    };
    let done =
        with_cx(|cx| edit_faces(&body, &[own(&body, a), own(&body, b)], &limits, cx)).unwrap();
    let held: Vec<_> = done
        .report
        .edges
        .iter()
        .filter(|e| e.kind == EdgeKind::Held)
        .collect();
    let [held] = held[..] else {
        panic!("one held edge: {:?}", done.report)
    };
    assert_eq!(held.moved_at_most, 0.0);
    let after = &done.done.body;
    assert_eq!(
        after.edge(held.edge).unwrap().shape(),
        body.edge(held.edge).unwrap().shape()
    );
    let (was, na, nb) = (nurbs_of(&body, a), nurbs_of(after, a), nurbs_of(after, b));
    assert_eq!(na.knots(ParamAxis::V), was.knots(ParamAxis::V));
    assert_eq!(na.knots(ParamAxis::U), was.knots(ParamAxis::U));
    // the held row: `a`'s first across the strip (at y = 1)
    assert_eq!(row_of(was.points(), Boundary::UMin)[0][1], 1.0);
    assert_eq!(
        row_of(na.points(), Boundary::UMin),
        row_of(was.points(), Boundary::UMin)
    );
    // `b` takes `a`'s knots along the shared edge, and the rows there are one
    assert_eq!(nb.knots(ParamAxis::V), na.knots(ParamAxis::V));
    assert_eq!(
        row_of(na.points(), Boundary::UMax),
        row_of(nb.points(), Boundary::UMin)
    );
    let tied = tied_points(after).unwrap();
    assert_eq!(tied.len(), 2, "{tied:?}");
    assert!(tied.iter().all(|t| t.ties.is_ok()), "{tied:?}");
    clean(after);
}

/// The pin's `knots_carried_an_ulp_off_are_the_knots_counted_and_kept`: two panels on `[0, 3]`
/// and `[0, 1]` along the shared edge, five cubic spans each, rebuilt into their own spaces:
/// the knots go from the face of least id onto the other's domain (`knots_onto`), off its own
/// uniform knots by an ulp at 0.2, 0.4 and 0.6 one way round. The edit is made either way round,
/// each face on exactly the knots planned for it, the shared rows tied.
#[test]
#[ignore = "scx stitch fits a cubic pcurve, not the iso line, on an edge between faces on different domains, so the face reads as trimmed; reported to main for a PF row"]
fn knots_carried_an_ulp_off_are_the_knots_counted_and_kept() {
    let mut off = false;
    for domains in [[[0.0, 3.0], [0.0, 1.0]], [[0.0, 1.0], [0.0, 3.0]]] {
        let own_knots: Vec<Vec<f64>> = domains
            .iter()
            .map(|&d| uniform_on(8, 3, d).unwrap())
            .collect();
        let (body, fs) = knot_strip(&[&own_knots[0], &own_knots[1]]);
        let lead = usize::from(fs[1] < fs[0]);
        let carried = knots_onto(&own_knots[lead], &own_knots[1 - lead], false).unwrap();
        let mut planned = [own_knots[0].clone(), own_knots[1].clone()];
        planned[1 - lead] = carried;
        off |= (0..2).any(|k| planned[k] != own_knots[k]);
        let rebuild = |face| FaceRebuild {
            face,
            degree: [3, 3],
            spans: [5, 5],
        };
        let limits = EditLimits {
            tolerance: 1e-6,
            keep: None,
        };
        let done = with_cx(|cx| edit_faces(&body, &[rebuild(fs[0]), rebuild(fs[1])], &limits, cx))
            .unwrap();
        for k in 0..2 {
            let n = nurbs_of(&done.done.body, fs[k]);
            assert_eq!(
                n.knots(ParamAxis::V),
                planned[k].as_slice(),
                "{domains:?} {k}"
            );
        }
        let tied = tied_points(&done.done.body).unwrap();
        assert!(tied.iter().all(|t| t.ties.is_ok()), "{tied:?}");
    }
    assert!(off, "a knot carried an ulp off its face's own");
}

/// Arguments are refused before anything is read: no faces, a face twice, and more samples
/// than one face takes (the pin's `a_rebuild_s_arguments_are_refused_before_it_runs`, its
/// multi-face half).
#[test]
fn a_multi_face_rebuild_s_arguments_are_refused_before_it_runs() {
    let (body, [fa, _], _) = sewn_panels();
    let limits = EditLimits {
        tolerance: 1.0,
        keep: None,
    };
    let refused =
        |edits: &[FaceRebuild]| with_cx(|cx| edit_faces(&body, edits, &limits, cx)).unwrap_err();
    for edits in [&[][..], &[own(&body, fa), own(&body, fa)][..]] {
        assert!(
            matches!(
                refused(edits),
                LocalError::Refused(LocalRefusal::Net(NetRefusal::Rebuild))
            ),
            "{edits:?}"
        );
    }
    let dense = FaceRebuild {
        face: fa,
        degree: [3, 3],
        spans: [300, 300],
    };
    // 303 points each way, 1213 samples each way: 1213 squared
    assert!(matches!(
        refused(&[dense]),
        LocalError::Refused(LocalRefusal::Net(NetRefusal::TooManySamples {
            samples: 1_471_369,
            max: 1_048_576
        }))
    ));
}

/// A panel with a corner at the origin (the pin's `corner_panel`), quadratic each way: three
/// rows across, row `t` the quadratic from `across * t` to `along + across * t` bowed at its
/// middle by `bow * t`, so a spline, not a plane; its corner point at the origin moved by
/// `nudge`.
fn corner_panel(along: [f64; 3], across: [f64; 3], bow: [f64; 3], nudge: [f64; 3]) -> Brep {
    let mut pts = Vec::new();
    for t in [0.0, 0.5, 1.0] {
        let from: [f64; 3] = across.map(|x| x * t);
        let to: [f64; 3] = [0, 1, 2].map(|i| along[i] + from[i]);
        let mid: [f64; 3] = [0, 1, 2].map(|i| 0.5 * (from[i] + to[i]) + bow[i] * t);
        pts.extend([from, mid, to]);
    }
    for k in 0..3 {
        pts[0][k] += nudge[k];
    }
    sheet(NurbsSurface::new(bezier(2), bezier(2), Net::new(3, 3, pts).unwrap(), None).unwrap())
}

/// The net points of face `f` of `b` within a micrometre of the origin.
fn corner_points(b: &Brep, f: FaceId) -> Vec<[f64; 3]> {
    let s = nurbs_of(b, f);
    let n = s.points();
    (0..n.nrows())
        .flat_map(|i| (0..n.ncols()).map(move |j| (i, j)))
        .filter_map(|(i, j)| n.get(i, j).copied())
        .filter(|p| p.iter().all(|x| x.abs() < 1e-6))
        .collect()
}

/// The pin's `corner_agreed`: the panels stitched in the order `order` (which sets the body's
/// face and edge ids), the first two's corner points at the origin a nanometre or two off it
/// (within the stitch's tolerance, so the input is shut), all rebuilt together into their own
/// spaces: every edge between them is inner, every refit's corner point there is one point
/// bit for bit, and each inner edge ties.
fn corner_agreed(panels: &[([f64; 3], [f64; 3], [f64; 3])], order: &[usize]) {
    let nudges = [[1e-9, 0.0, 0.0], [0.0, 0.0, -2e-9]];
    let sheets: Vec<Brep> = panels
        .iter()
        .enumerate()
        .map(|(k, &(along, across, bow))| {
            corner_panel(
                along,
                across,
                bow,
                nudges.get(k).copied().unwrap_or([0.0; 3]),
            )
        })
        .collect();
    let given: Vec<&Brep> = order.iter().map(|&k| &sheets[k]).collect();
    let body = joined(&given);
    let fs = faces(&body);
    assert_eq!(fs.len(), panels.len());
    let before: Vec<_> = fs.iter().map(|&f| corner_points(&body, f)).collect();
    assert!(before.iter().all(|c| c.len() == 1), "{order:?}: {before:?}");
    let distinct = before.iter().filter(|c| c[0] != [0.0; 3]).count();
    assert_eq!(distinct, 2, "the corners differ to begin with: {before:?}");
    let all: Vec<FaceRebuild> = fs.iter().map(|&f| own(&body, f)).collect();
    let limits = EditLimits {
        tolerance: 1e-6,
        keep: None,
    };
    let done = with_cx(|cx| edit_faces(&body, &all, &limits, cx)).unwrap();
    let inner: Vec<EdgeId> = kinds(&done.report)
        .iter()
        .filter(|(_, kind)| *kind == EdgeKind::Inner)
        .map(|&(e, _)| e)
        .collect();
    assert_eq!(inner.len(), panels.len(), "{:?}", done.report);
    let after = &done.done.body;
    let at: Vec<_> = fs.iter().map(|&f| corner_points(after, f)).collect();
    assert!(
        at.iter().all(|c| c.len() == 1 && c[0] == at[0][0]),
        "{order:?}, one corner: {at:?}"
    );
    let tied = tied_points(after).unwrap();
    for e in &inner {
        assert!(
            tied.iter().any(|t| t.edge == *e && t.ties.is_ok()),
            "{order:?}, {e:?}: {tied:?}"
        );
    }
    clean(after);
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut all = Vec::new();
    for shorter in orders(n - 1) {
        for at in 0..n {
            let mut o = shorter.clone();
            o.insert(at, n - 1);
            all.push(o);
        }
    }
    all
}

/// The pin's `three_faces_rebuilt_at_one_corner_agree_on_it`: three panels at a box's corner,
/// on `z = 0`, `y = 0` and `x = 0`, rebuilt together: the rows copied across their shared
/// edges end at one agreed corner, whichever order the panels have their ids in.
#[test]
fn three_faces_rebuilt_at_one_corner_agree_on_it() {
    let panels = [
        ([3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 0.5]),
        ([3.0, 0.0, 0.0], [0.0, 0.0, 3.0], [0.0, 0.5, 0.0]),
        ([0.0, 3.0, 0.0], [0.0, 0.0, 3.0], [0.5, 0.0, 0.0]),
    ];
    for order in orders(3) {
        corner_agreed(&panels, &order);
    }
}

/// The pin's `four_faces_rebuilt_round_one_corner_agree_on_it`: four panels, one in each
/// quadrant round the origin, bowed up, agree on it too, whichever order: with two faces that
/// do not meet both before the two between them, a copy across one edge must not overwrite a
/// corner an earlier copy across another set.
#[test]
fn four_faces_rebuilt_round_one_corner_agree_on_it() {
    let bow = [0.0, 0.0, 0.5];
    let panels = [
        ([3.0, 0.0, 0.0], [0.0, 3.0, 0.0], bow),
        ([0.0, 3.0, 0.0], [-3.0, 0.0, 0.0], bow),
        ([-3.0, 0.0, 0.0], [0.0, -3.0, 0.0], bow),
        ([0.0, -3.0, 0.0], [3.0, 0.0, 0.0], bow),
    ];
    for order in orders(4) {
        corner_agreed(&panels, &order);
    }
}

/// The pin's `keep()`: G0 to 1e-3 mm, G1 to a degree, G2 to 1e-2 per mm.
fn keep() -> ContinuityTolerances {
    ContinuityTolerances {
        gap: Length::from_mm(1e-3),
        angle: 0.017_453_292_519_943_295,
        curvature: 1e-2,
        curvature_rate: 1e-1,
        curvature_accel: 1.0,
    }
}

/// The pin's `a_loose_edge_tolerance_does_not_let_an_edge_leave_its_neighbour`: an edge
/// follows a neighbour no edit gave only where it is proved on that neighbour's surface
/// within the body's zone, not within the edge's own accuracy. The sewn panels' seam given a
/// stated accuracy of 1 mm, one panel rebuilt quadratic along it (which cannot hold the cubic
/// seam, so the seam moves off the other panel by far more than the zone) is still refused
/// naming the seam and the panel it would leave.
#[test]
fn a_loose_edge_tolerance_does_not_let_an_edge_leave_its_neighbour() {
    let (body, [fa, fb], seam) = sewn_panels();
    let mut d = body.edit();
    d.edge_mut(seam).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(1.0)).unwrap(),
        basis: Basis::Stated,
    }));
    let body = d.finish(&Document::default()).unwrap().0;
    let limits = EditLimits {
        tolerance: 1.0,
        keep: None,
    };
    let quadratic = FaceRebuild {
        face: fa,
        degree: [2, 2],
        spans: [2, 2],
    };
    let refused = with_cx(|cx| edit_faces(&body, &[quadratic], &limits, cx)).unwrap_err();
    assert!(
        matches!(
            refused,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::HeldEdge { edge, neighbour }))
                if edge == seam && neighbour == fb
        ),
        "{refused:?}"
    );
}

/// A quadratic panel (rows by u, `y` 0 to 1, the seam's cubic last) and a straight one
/// sewn along the seam, the straight one going on along the quadratic's own cross tangent
/// there (its far row `2 s - q`, `s` the seam row and `q` the middle one), so the two meet
/// tangent, G1 (the pin's `tangent_panels`, its loft's sections taken as the rows); with the
/// quadratic face and the seam edge.
fn tangent_panels() -> (Brep, FaceId, EdgeId) {
    let middle = cubic(0.5, [0.2, 0.6, 0.6, 0.2]);
    let a = panel([cubic(0.0, [0.0; 4]), middle.clone(), seam_cubic()]);
    let on: Vec<[f64; 3]> = seam_cubic()
        .iter()
        .zip(&middle)
        .map(|(s, q)| [2.0 * s[0] - q[0], 2.0 * s[1] - q[1], 2.0 * s[2] - q[2]])
        .collect();
    let pts: Vec<[f64; 3]> = seam_cubic().into_iter().chain(on).collect();
    let b =
        sheet(NurbsSurface::new(bezier(1), bezier(3), Net::new(2, 4, pts).unwrap(), None).unwrap());
    let body = joined(&[&a, &b]);
    let quadratic = faces(&body)
        .into_iter()
        .find(|&f| nurbs_of(&body, f).degree(ParamAxis::U) == 2)
        .unwrap();
    let [seam] = shared(&body)[..] else {
        panic!("one shared edge")
    };
    (body, quadratic, seam)
}

/// The pin's `a_rebuild_that_breaks_a_tangent_seam_is_refused_under_keep`: the quadratic
/// panel rebuilt straight across keeps its seam (held: the cubic is in the new space along
/// it) but no longer meets its neighbour tangent: the panel's cross tangent at the seam
/// turns from `s - q` (at `x = 0` `(0, 0.5, -0.2)`) to the chord's `(0, 1, 0)`, about 22
/// degrees. Refused under `keep`, naming the seam, G1 before and less after; made when only
/// G0 is asked, the seam held. The straight refit is at most the middle row's lift off the
/// chord (0.175 at `x = 1`) from the panel; 2.5 takes its bound.
#[test]
fn a_rebuild_that_breaks_a_tangent_seam_is_refused_under_keep() {
    let (body, quadratic, seam) = tangent_panels();
    let asked = FaceRebuild {
        face: quadratic,
        degree: [1, 3],
        spans: [1, 1],
    };
    let kept = EditLimits {
        tolerance: 2.5,
        keep: Some(keep()),
    };
    let refused = with_cx(|cx| edit_faces(&body, &[asked], &kept, cx)).unwrap_err();
    assert!(
        matches!(
            refused,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::ContinuityLost {
                edge, before, after, angle_after_deg, ..
            })) if edge == seam && before >= Order::G1 && after < Some(before) && angle_after_deg > 1.0
        ),
        "{refused:?}"
    );
    let g0 = EditLimits {
        tolerance: 2.5,
        keep: None,
    };
    let done = with_cx(|cx| edit_faces(&body, &[asked], &g0, cx)).unwrap();
    let held = done.report.edges.iter().find(|e| e.edge == seam).unwrap();
    assert_eq!((held.kind, held.moved_at_most), (EdgeKind::Held, 0.0));
    // the angle the report gives: about 22 degrees at x = 0
    let angle = held.angle_after_deg.unwrap();
    assert!(angle > 20.0 && angle < 60.0, "{angle}");
    clean(&done.done.body);
}

/// A body checked clean, a solid.
fn clean_solid(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
}

/// The closed profile of `cubics` (each four control points, each ending where the next
/// starts) extruded 2 up from the `xy` plane and capped.
fn extruded(cubics: &[[[f64; 2]; 4]]) -> Brep {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let doc = Document::default();
    let segs = cubics
        .iter()
        .map(|c| Segment::Cubic {
            start: p(c[0]),
            c1: p(c[1]),
            c2: p(c[2]),
            end: p(c[3]),
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| {
        scx_make::extrude(
            &region,
            &at,
            Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

/// A cubic arch from `(from, 0)` to `(to, 0)`, its inner control points at height `rise`,
/// a quarter of the way in from each end (the pin's `wave` and `arch`).
fn arch(from: f64, to: f64, rise: f64) -> [[f64; 2]; 4] {
    [
        [from, 0.0],
        [from + (to - from) / 4.0, rise],
        [to - (to - from) / 4.0, rise],
        [to, 0.0],
    ]
}

/// The body's NURBS faces (its spline walls), in id order.
fn walls(b: &Brep) -> Vec<FaceId> {
    faces(b)
        .into_iter()
        .filter(|&f| matches!(b.face(f).unwrap().surface(), Surface::Nurbs(_)))
        .collect()
}

/// `f`'s own degrees and spans with the cubic direction's degree `along` and its spans
/// `spans_along`, the other direction one span.
fn along_cubic(b: &Brep, f: FaceId, along: usize, spans_along: usize) -> FaceRebuild {
    let s = nurbs_of(b, f);
    let k = usize::from(s.degree(ParamAxis::U) != 3);
    let mut degree = [s.degree(ParamAxis::U), s.degree(ParamAxis::V)];
    degree[k] = along;
    let mut spans = [1, 1];
    spans[k] = spans_along;
    FaceRebuild {
        face: f,
        degree,
        spans,
    }
}

/// The pin's `walls_rebuilt_together_share_their_held_corners_or_name_the_edge`: two cubic
/// waves from `(0, 0)` to `(4, 0)`, one arching to `y = 1.5`, one to `y = -1.5`, extruded 2
/// up and capped. The two walls rebuilt together into their own spaces hold every cap edge
/// exactly (four held) and share each vertical edge (two inner), whose rows are one curve's
/// (tied); the body stays a clean solid. With one wall's corner at `(4, 0, 0)` moved a
/// nanometre along x (within the zone), the two walls' held rows put that vertical edge's
/// end at two points, and the edit is refused naming the edge and the walls.
#[test]
fn walls_rebuilt_together_share_their_held_corners_or_name_the_edge() {
    let body = extruded(&[arch(0.0, 4.0, 3.0), arch(4.0, 0.0, -3.0)]);
    let ws = walls(&body);
    assert_eq!(ws.len(), 2);
    let limits = EditLimits {
        tolerance: 1e-9,
        keep: None,
    };
    let both = |b: &Brep| -> Vec<FaceRebuild> { ws.iter().map(|&f| own(b, f)).collect() };
    let done = with_cx(|cx| edit_faces(&body, &both(&body), &limits, cx)).unwrap();
    let k = kinds(&done.report);
    let inner: Vec<EdgeId> = k
        .iter()
        .filter(|(_, kind)| *kind == EdgeKind::Inner)
        .map(|&(e, _)| e)
        .collect();
    assert_eq!(inner.len(), 2, "{k:?}");
    assert_eq!(
        k.iter().filter(|(_, kind)| *kind == EdgeKind::Held).count(),
        4,
        "{k:?}"
    );
    let after = &done.done.body;
    let tied = tied_points(after).unwrap();
    for e in &inner {
        assert!(
            tied.iter().any(|t| t.edge == *e && t.ties.is_ok()),
            "{e}: {tied:?}"
        );
    }
    clean_solid(after);
    // one wall's corner at (4, 0, 0) a nanometre along x
    let s = nurbs_of(&body, ws[1]);
    let mut pts = s.points().clone();
    let corner = (0..pts.nrows())
        .find_map(|i| {
            let row = pts.row(i)?;
            let j = row
                .iter()
                .position(|p| (p[0] - 4.0).abs() + p[1].abs() + p[2].abs() < 1e-12)?;
            Some((i, j))
        })
        .expect("a corner at (4, 0, 0)");
    pts.row_mut(corner.0).unwrap()[corner.1][0] += 1e-9;
    let nudged = s.with_points(pts).unwrap();
    let mut d = body.edit();
    d.face_mut(ws[1]).unwrap().surface = Surface::Nurbs(Arc::new(nudged));
    let moved = d.finish(&Document::default()).unwrap().0;
    let refused = with_cx(|cx| edit_faces(&moved, &both(&moved), &limits, cx)).unwrap_err();
    match refused {
        LocalError::Unsupported(LocalCause::Net(NetUnsupported::CornerHeld { edge, faces })) => {
            assert!(inner.contains(&edge), "{edge}");
            let mut got = faces;
            got.sort_unstable();
            assert_eq!(got, [ws[0], ws[1]]);
        }
        other => panic!("{other:?}"),
    }
}

/// A crescent: a cubic arch over `(0, 0)` to `(4, 0)` rising 1.5 (control points at 2) and
/// a lower one back rising 0.75 (at 1), extruded 2 up and capped; with its outer wall (the
/// one reaching highest).
fn crescent() -> (Brep, FaceId) {
    let body = extruded(&[arch(0.0, 4.0, 2.0), arch(4.0, 0.0, 1.0)]);
    let highest = |f: FaceId| {
        nurbs_of(&body, f)
            .points()
            .points()
            .iter()
            .map(|p| p[1])
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let outer = walls(&body)
        .into_iter()
        .max_by(|&a, &b| highest(a).total_cmp(&highest(b)))
        .unwrap();
    (body, outer)
}

/// The pin's `a_rebuild_that_turns_a_solid_inside_out_is_refused`: the crescent's outer
/// wall rebuilt straight across (one linear span along the arch) is its chord `y = 0`,
/// within 3 of the arch (which rises 1.5), but the chord runs below the inner wall, which
/// rises 0.75 above it: every edge still closes (the caps follow the chord in their
/// planes), and the body turns inside out. Refused by the finished body's orientation test
/// (the pin's solid verdict by volume sign): about 4.2 cubic mm on the wrong side. Rebuilt as a quadratic on
/// four spans it stays a solid, and the contract at the kernel's edge proves it.
#[test]
fn a_rebuild_that_turns_a_solid_inside_out_is_refused() {
    let (body, outer) = crescent();
    with_cx(|cx| contract(&body, cx, Contacts::Refused)).unwrap();
    let limits = EditLimits {
        tolerance: 3.0,
        keep: None,
    };
    let flat = along_cubic(&body, outer, 1, 1);
    let refused = with_cx(|cx| edit_faces(&body, &[flat], &limits, cx)).unwrap_err();
    assert!(
        matches!(
            refused,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::InsideOut { volume })) if volume.abs() > 1.0
        ),
        "{refused:?}"
    );
    let quadratic = along_cubic(&body, outer, 2, 4);
    let made = with_cx(|cx| edit_faces(&body, &[quadratic], &limits, cx)).unwrap();
    with_cx(|cx| contract(&made.done.body, cx, Contacts::Refused)).unwrap();
}

/// The z axis at the origin.
fn upright() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn volume_of(b: &Brep) -> f64 {
    let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-10).unwrap())
        .with_about(Point3::ORIGIN);
    scx_mass::mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// Face `face` of `body` rebuilt within `tolerance`: the body, the report and the refit, which
/// is polynomial and whose certified bound is within the tolerance and no less than any of its
/// points' distance from the closed form `off` (a grid of 65 each way).
fn rebuilt(
    body: &Brep,
    face: FaceId,
    (degree, spans): ([usize; 2], [usize; 2]),
    tolerance: f64,
    off: impl Fn([f64; 3]) -> f64,
) -> (Brep, EditReport, f64) {
    let asked = FaceRebuild {
        face,
        degree,
        spans,
    };
    let limits = EditLimits {
        tolerance,
        keep: None,
    };
    let made = with_cx(|cx| edit_faces(body, &[asked], &limits, cx)).unwrap();
    let bound = made.report.faces[0].bound;
    assert!(bound > 0.0 && bound <= tolerance, "{bound}");
    let fit = nurbs_of(&made.done.body, face);
    assert!(!fit.is_rational());
    let d = fit.domain();
    let (u, v) = (d.x_interval(), d.y_interval());
    let mut most = 0.0_f64;
    for i in 0..=64_u8 {
        for j in 0..=64_u8 {
            let at = |lo: f64, hi: f64, k: u8| lo + (hi - lo) * f64::from(k) / 64.0;
            let side = |k: u8| {
                if k == 0 {
                    scx_nurbs::Approach::Above
                } else {
                    scx_nurbs::Approach::Below
                }
            };
            let uv = [at(u.min(), u.max(), i), at(v.min(), v.max(), j)];
            most = most.max(off(fit.point(uv, [side(i), side(j)]).unwrap()));
        }
    }
    assert!(most <= bound, "{most} past {bound}");
    (made.done.body, made.report, bound)
}

fn full_clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
}

fn count(report: &EditReport, kind: EdgeKind) -> usize {
    report.edges.iter().filter(|e| e.kind == kind).count()
}

/// The pin's `a_rational_net_is_rebuilt_non_rational_within_its_bound` (#34756): a sphere of
/// radius 5 (its exact form a rational net, a pole at each end) refitted to four cubic spans each
/// way within 0.5 mm. Every point within the bound of the sphere, its volume between those of the
/// spheres of radii `5 - bound` and `5 + bound`, and each pole one point still.
#[test]
fn a_sphere_is_rebuilt_to_a_polynomial_net() {
    let mm = Length::from_mm;
    let m = with_cx(|cx| scx_make::sphere(&upright(), mm(5.0), cx)).unwrap();
    let (body, report, bound) =
        rebuilt(&m.body, m.faces.face, ([3, 3], [4, 4]), 0.5, |[x, y, z]| {
            ((x * x + y * y + z * z).sqrt() - 5.0).abs()
        });
    let fit = nurbs_of(&body, m.faces.face);
    assert_eq!((fit.points().nrows(), fit.points().ncols()), (7, 7));
    let poles = Boundary::ALL
        .into_iter()
        .map(|side| row_of(fit.points(), side))
        .filter(|row| row.iter().all(|p| p == &row[0]))
        .count();
    assert_eq!(poles, 2, "{report:?}");
    full_clean(&body);
    let ball = |r: f64| 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
    let v = volume_of(&body);
    assert!(v > ball(5.0 - bound) && v < ball(5.0 + bound), "{v}");
}

/// The pin's `a_rational_wall_is_rebuilt_in_place_with_its_seam` (#34756), on a solid cylinder
/// (radius 5, height 10): eight cubic spans round miss the circle written as four rational
/// quarter arcs by 0.0580 mm at the same parameters (the pin's own least squares in plain
/// arithmetic), so the bound is at least that. The planar caps take the moved rims, the seam
/// stays one edge, and the volume is between the cylinders' of radii `5 - bound` and `5 + bound`.
#[test]
fn a_cylinder_wall_is_rebuilt_in_place_with_its_seam() {
    let mm = Length::from_mm;
    let m = with_cx(|cx| scx_make::cylinder(&upright(), mm(5.0), mm(10.0), cx)).unwrap();
    let (body, report, bound) =
        rebuilt(&m.body, m.faces.wall, ([3, 1], [8, 1]), 0.5, |[x, y, _]| {
            (hypot(x, y) - 5.0).abs()
        });
    assert!(bound >= 0.0579, "{bound}");
    assert_eq!(
        (
            count(&report, EdgeKind::Seam),
            count(&report, EdgeKind::Followed)
        ),
        (1, 2),
        "{report:?}"
    );
    full_clean(&body);
    let drum = |r: f64| 10.0 * std::f64::consts::PI * r * r;
    let v = volume_of(&body);
    assert!(v > drum(5.0 - bound) && v < drum(5.0 + bound), "{v}");
}

/// A cone of base radius 5 and height 10 to its apex: the refit keeps the apex, every
/// point within the bound of the cone (`|10 r + 5 z - 50| / √125` from its line of slope), and
/// the volume within the bound times 1.2 lateral areas of the cone's.
#[test]
fn a_cone_is_rebuilt_to_its_apex() {
    let mm = Length::from_mm;
    let m = with_cx(|cx| scx_make::cone(&upright(), [mm(5.0), mm(0.0)], mm(10.0), cx)).unwrap();
    let (body, _, bound) = rebuilt(&m.body, m.faces.wall, ([3, 1], [8, 1]), 0.5, |[x, y, z]| {
        (10.0 * hypot(x, y) + 5.0 * z - 50.0).abs() / 125.0_f64.sqrt()
    });
    // the exact form's apex row is one point to rounding, and so is the refit's
    let fit = nurbs_of(&body, m.faces.wall);
    let apex = Boundary::ALL.into_iter().any(|side| {
        row_of(fit.points(), side)
            .iter()
            .all(|&[x, y, z]| hypot(hypot(x, y), z - 10.0) < 1e-12)
    });
    assert!(apex, "{:?}", fit.points());
    let collapsed = body
        .edges()
        .filter(|e| matches!(e.shape(), scx_brep::EdgeShape::Collapsed))
        .count();
    assert_eq!(collapsed, 1, "the apex stays a pole");
    full_clean(&body);
    let pi = std::f64::consts::PI;
    let (cone, lateral) = (250.0 * pi / 3.0, pi * 5.0 * 125.0_f64.sqrt());
    let v = volume_of(&body);
    assert!((v - cone).abs() < 1.2 * bound * lateral, "{v} {cone}");
}

/// A ring torus of radii 10 and 3, closed both ways: both seams stay, every point within the
/// bound of the tube, and the volume between the tori's of minor radii `3 - bound` and
/// `3 + bound` (Pappus: `2 π² R r²`).
#[test]
fn a_torus_is_rebuilt_with_both_seams() {
    let mm = Length::from_mm;
    let m = with_cx(|cx| scx_make::torus(&upright(), mm(10.0), mm(3.0), cx)).unwrap();
    let (body, report, bound) =
        rebuilt(&m.body, m.faces.face, ([3, 3], [8, 8]), 0.5, |[x, y, z]| {
            (hypot(hypot(x, y) - 10.0, z) - 3.0).abs()
        });
    assert_eq!(count(&report, EdgeKind::Seam), 2, "{report:?}");
    full_clean(&body);
    let ring = |r: f64| 2.0 * std::f64::consts::PI * std::f64::consts::PI * 10.0 * r * r;
    let v = volume_of(&body);
    assert!(v > ring(3.0 - bound) && v < ring(3.0 + bound), "{v}");
}

/// The tolerance is met by refining the bound, not only by the whole patches' (#34756): a
/// cylinder wall's refit is kept at a tolerance halfway between the bound its patches give whole
/// and the one they give refined, and refused past its tolerance, with its bound, under the gap.
#[test]
fn a_rational_refit_is_kept_where_its_refined_bound_holds() {
    let mm = Length::from_mm;
    let m = with_cx(|cx| scx_make::cylinder(&upright(), mm(5.0), mm(10.0), cx)).unwrap();
    let form = with_cx(|cx| scx_make::editable_sheet(&m.body, m.faces.wall, cx))
        .unwrap()
        .unwrap();
    let exact = nurbs_of(&form.body, form.faces.face);
    let wall = |tolerance| {
        let asked = FaceRebuild {
            face: m.faces.wall,
            degree: [3, 1],
            spans: [8, 1],
        };
        let limits = EditLimits {
            tolerance,
            keep: None,
        };
        with_cx(|cx| edit_faces(&m.body, &[asked], &limits, cx))
    };
    let fit = nurbs_of(&wall(0.5).unwrap().done.body, m.faces.wall);
    let whole = fit.distance(&exact).unwrap();
    let refined = fit.distance_within(&exact, 0.0).unwrap();
    assert!(refined < whole, "{refined} {whole}");
    let between = 0.5 * (whole + refined);
    let bound = wall(between).unwrap().report.faces[0].bound;
    assert!(bound <= between, "{bound}");
    let refused = wall(0.05).unwrap_err();
    assert!(
        matches!(
            refused,
            LocalError::Refused(LocalRefusal::Net(NetRefusal::PastTolerance { bound, .. }))
                if bound >= 0.0579
        ),
        "{refused:?}"
    );
}

/// The profile through (10, 0), (15, 10), (12, 20) turned a whole turn about z (the issue's
/// revolve, #34063; here the quadratic through the three points): each circle four rational
/// quarter arcs, u round, v up.
fn whole_turn() -> Brep {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let round = [
        [1.0, 0.0, 1.0],
        [1.0, 1.0, h],
        [0.0, 1.0, 1.0],
        [-1.0, 1.0, h],
        [-1.0, 0.0, 1.0],
        [-1.0, -1.0, h],
        [0.0, -1.0, 1.0],
        [1.0, -1.0, h],
        [1.0, 0.0, 1.0],
    ];
    // the middle control point of a quadratic through m halfway is 2 m - (a + b) / 2
    let profile = [[10.0, 0.0], [19.0, 10.0], [12.0, 20.0]];
    let mut pts = Vec::new();
    let mut weights = Vec::new();
    for [x, y, w] in round {
        for [r, z] in profile {
            pts.push([r * x, r * y, z]);
            weights.push(w);
        }
    }
    let quarters = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    sheet(
        NurbsSurface::new(
            KnotVector::new(2, quarters).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 3, pts).unwrap(),
            Some(Net::new(9, 3, weights).unwrap()),
        )
        .unwrap(),
    )
}

/// The pin's `the_issue_s_whole_turn_is_rebuilt_or_refused_with_its_bound` and
/// `the_whole_turn_with_a_straight_profile_is_past_its_tolerance` (#34756). The boundary row is
/// the fit of its own circle of radius 10 alone, which eight cubic spans miss by 0.11599 mm and
/// 32 by 0.00520 (the pin's figures): refused past 0.001 mm at eight with a bound of at least the
/// first, kept within 0.05 mm at 32 with one of at least the second. A straight profile stays
/// within radius 12 of the axis where the face is at 15, so it is refused past 1 mm with a bound
/// of at least 3.
#[test]
fn a_whole_turn_is_rebuilt_or_refused_with_its_bound() {
    let body = whole_turn();
    let face = faces(&body)[0];
    let ask = |degree, spans, tolerance| {
        let asked = FaceRebuild {
            face,
            degree,
            spans,
        };
        let limits = EditLimits {
            tolerance,
            keep: None,
        };
        with_cx(|cx| edit_faces(&body, &[asked], &limits, cx))
    };
    for (degree, spans, tolerance, least) in
        [([3, 3], [8, 8], 0.001, 0.1159), ([3, 1], [8, 1], 1.0, 3.0)]
    {
        let refused = ask(degree, spans, tolerance).unwrap_err();
        assert!(
            matches!(
                refused,
                LocalError::Refused(LocalRefusal::Net(NetRefusal::PastTolerance { bound, .. }))
                    if bound >= least
            ),
            "{refused:?}"
        );
    }
    let made = ask([3, 3], [32, 8], 0.05).unwrap();
    let bound = made.report.faces[0].bound;
    assert!((0.0051..=0.05).contains(&bound), "{bound}");
    let fit = nurbs_of(&made.done.body, face);
    assert!(!fit.is_rational());
    assert_eq!((fit.points().nrows(), fit.points().ncols()), (35, 11));
    assert_eq!(
        (
            count(&made.report, EdgeKind::Seam),
            count(&made.report, EdgeKind::Free)
        ),
        (1, 2),
        "{:?}",
        made.report
    );
    clean(&made.done.body);
}

/// PF6709: a surface stored with weights that are all 1 (a sheet from an application that
/// always stores them) is its polynomial net: a panel of two sewn ones, rebuilt alone with its
/// seam refined, holds the seam exactly, as the panels without weights do, on the same net.
#[test]
fn a_panel_of_unit_weights_holds_its_seam_as_one_without() {
    let sections = [
        [
            cubic(0.0, [0.0; 4]),
            cubic(0.5, [0.2, 0.0, 0.0, 0.2]),
            seam_cubic(),
        ],
        [
            seam_cubic(),
            cubic(1.5, [0.0, 0.3, 0.3, 0.0]),
            cubic(2.0, [0.0; 4]),
        ],
    ];
    let limits = EditLimits {
        tolerance: 1e-9,
        keep: None,
    };
    let held = |weighted: bool| {
        let [a, b] = sections.clone().map(|rows| {
            let points = rows.into_iter().flatten().collect();
            let weights = weighted.then(|| Net::new(3, 4, vec![1.0; 12]).unwrap());
            let net = Net::new(3, 4, points).unwrap();
            sheet(NurbsSurface::new(bezier(2), bezier(3), net, weights).unwrap())
        });
        let body = joined(&[&a, &b]);
        let first = |&f: &FaceId| nurbs_of(&body, f).points().get(0, 0).unwrap()[1] == 0.0;
        let (mine, other): (Vec<_>, Vec<_>) = faces(&body).into_iter().partition(first);
        assert_eq!(nurbs_of(&body, mine[0]).is_rational(), weighted);
        let [seam] = shared(&body)[..] else {
            panic!("one shared edge")
        };
        let refining = FaceRebuild {
            face: mine[0],
            degree: [2, 3],
            spans: [2, 2],
        };
        let done = with_cx(|cx| edit_faces(&body, &[refining], &limits, cx)).unwrap();
        let edge = done.report.edges.iter().find(|e| e.edge == seam).unwrap();
        assert_eq!((edge.kind, edge.moved_at_most), (EdgeKind::Held, 0.0));
        let after = &done.done.body;
        assert_eq!(
            after.edge(seam).unwrap().shape(),
            body.edge(seam).unwrap().shape()
        );
        assert_eq!(nurbs_of(after, other[0]), nurbs_of(&body, other[0]));
        clean(after);
        nurbs_of(after, mine[0])
    };
    // the refit's samples are a quotient on the weighted net, so its inner points round apart
    let (with, without) = (held(true), held(false));
    assert_eq!(
        row_of(with.points(), Boundary::UMax),
        row_of(without.points(), Boundary::UMax)
    );
    for (p, q) in with.points().points().iter().zip(without.points().points()) {
        assert!(
            p.iter().zip(q).all(|(x, y)| (x - y).abs() < 1e-12),
            "{p:?} {q:?}"
        );
    }
}

/// A neighbour keeps its edge where the rational face's row along it is a polynomial curve on
/// the same numbers: a quarter turn's straight side (weights 1 along it) sewn to a plane-like
/// panel, the turn alone rebuilt. The edge is held: its curve and the panel's surface are the
/// input's own.
#[test]
fn a_rational_face_holds_a_row_of_weights_one() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let turn = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        line(),
        Net::new(
            3,
            2,
            vec![
                [5.0, 0.0, 0.0],
                [5.0, 0.0, 10.0],
                [5.0, 5.0, 0.0],
                [5.0, 5.0, 10.0],
                [0.0, 5.0, 0.0],
                [0.0, 5.0, 10.0],
            ],
        )
        .unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, h, h, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    // twisted, so no plane
    let panel = NurbsSurface::new(
        line(),
        line(),
        Net::new(
            2,
            2,
            vec![
                [5.0, 0.0, 0.0],
                [5.0, 0.0, 10.0],
                [5.0, -5.0, 0.0],
                [7.0, -5.0, 10.0],
            ],
        )
        .unwrap(),
        None,
    )
    .unwrap();
    let body = joined(&[&sheet(turn), &sheet(panel)]);
    let (turned, other): (Vec<_>, Vec<_>) = faces(&body)
        .into_iter()
        .partition(|&f| nurbs_of(&body, f).is_rational());
    let seam = shared(&body)[0];
    let (made, report, _) = rebuilt(&body, turned[0], ([3, 1], [4, 1]), 0.01, |[x, y, _]| {
        (hypot(x, y) - 5.0).abs()
    });
    assert!(
        kinds(&report).contains(&(seam, EdgeKind::Held)),
        "{report:?}"
    );
    assert_eq!(nurbs_of(&made, other[0]), nurbs_of(&body, other[0]));
    let ends = |b: &Brep| -> Vec<Point3> { b.vertices().map(scx_brep::Vertex::point).collect() };
    assert_eq!(ends(&made), ends(&body));
    clean(&made);
}

/// A tube of radius 5, wall 0.06 and height 10.5 whose top rim is chamfered down to its bore
/// (0.06 in, 0.5 up), turned round the z axis; with its outer wall.
fn chamfered_tube(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let ring = [q(4.94, 0.0), q(5.0, 0.0), q(5.0, 10.0), q(4.94, 10.5)];
    let sides = (0..ring.len())
        .map(|i| Segment::line(ring[i], ring[(i + 1) % ring.len()]))
        .collect();
    let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
    // the profile's y runs up the axis
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let b = scx_make::revolve(&region, &frame, scx_make::Turn::Full, cx)
        .unwrap()
        .body;
    let wall = b
        .faces()
        .find(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 5.0).abs() < 1e-9),
        )
        .unwrap()
        .id();
    (b, wall)
}

/// One limit holds the whole edit (PF5257): the outer wall refitted within 1e-4, whose top
/// edge is fitted anew on the chamfer's cone, spends work on that fit and then on the check of
/// the tube it makes. A limit that is enough for the larger of the two alone is not enough for
/// both.
#[test]
fn a_rebuild_s_fits_and_its_check_share_one_limit() {
    use scx_num::cert::Proofs;
    let d = Document::default();
    let stop = Stop::new();
    let run = |proofs: Proofs, limit: Option<u64>| {
        let settings = Settings::new().with_proofs(proofs);
        let (mut s, mut t) = (Scratch::new(), Scratch::new());
        let (b, wall) = chamfered_tube(&mut Cx::new(&d, &settings, &mut s, &stop, &NoTrace));
        let asked = FaceRebuild {
            face: wall,
            degree: [3, 1],
            spans: [256, 1],
        };
        let limits = EditLimits {
            tolerance: 1e-4,
            keep: None,
        };
        let held = limit.map_or(settings, |l| settings.with_budget(l));
        let mut cx = Cx::new(&d, &held, &mut t, &stop, &NoTrace);
        edit_faces(&b, &[asked], &limits, &mut cx).map(|r| (b, r.done))
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (before, whole) = run(proofs, None).unwrap();
        // the edit asks its check proving in every mode
        let proving = Settings::new().with_proofs(Proofs::Prove);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &proving, &mut scratch, &stop, &NoTrace);
        let check =
            scx_check::check_since(&whole.body, &before, None, &[], &mut cx, Scope::Feature)
                .unwrap()
                .spent
                .work;
        let fits = whole.report.work - check;
        assert!(check > 0 && fits > 0, "check {check}, fits {fits}");
        let short = run(proofs, Some(check.max(fits)));
        assert!(
            matches!(&short, Err(e) if e.kind() == scx_num::error::ErrorKind::Exhausted),
            "{proofs:?}, check {check}, fits {fits}: {:?}",
            short.map(|(_, r)| r.report)
        );
    }
}
