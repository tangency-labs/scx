// Written for solidcorex. Apache-2.0.
//! A face whose pcurves along its net's own sides are splines of two points, as solidcore's
//! records save them (PF11328): it is its whole net, and every edit of it gives what it gives
//! with lines there.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use crate::common::{doc, mm, plain, total_area, with_cx};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, FaceId, UseGeom};
use scx_check::Scope;
use scx_curve::Curve2;
use scx_local::{
    Continuation, LocalCause, LocalError, Measure, NetUnsupported, extend_sheet, face_net,
    move_face_cvs, rebuild_face, surface_net,
};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

fn knots(p: usize, a: f64, b: f64) -> KnotVector {
    let mut k = vec![a; p + 1];
    k.extend(vec![b; p + 1]);
    KnotVector::new(p, k).unwrap()
}

/// The biquadratic patch over `[0, 10]²` with its middle point 2 up, on the box
/// `[0.1, 0.7] x [0, 3]`: a sheet of one face with a line along each side.
fn patch() -> (Brep, FaceId) {
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if (i, j) == (1, 1) { 2.0 } else { 0.0 };
            pts.push([5.0 * f64::from(i), 5.0 * f64::from(j), z]);
        }
    }
    let s = NurbsSurface::new(
        knots(2, 0.1, 0.7),
        knots(2, 0.0, 3.0),
        Net::new(3, 3, pts).unwrap(),
        None,
    )
    .unwrap();
    let b = scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let f = b.faces().next().unwrap().id();
    (b, f)
}

/// `b` with each line pcurve of face `f` written as the spline `form` gives for its interval and
/// its two ends; how many there were.
fn rewritten(
    b: &Brep,
    f: FaceId,
    form: impl Fn(usize, [f64; 2], [[f64; 2]; 2]) -> NurbsCurve<2>,
) -> (Brep, usize) {
    let mut d = b.edit();
    let mut n = 0;
    for u in d
        .face_mut(f)
        .unwrap()
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
    {
        if let UseGeom::Pcurve { curve, interval } = &mut u.geom
            && let Curve2::Line(l) = &*curve
        {
            let t = [interval.min(), interval.max()];
            let c = form(n, t, t.map(|t| l.point(t).to_array()));
            *curve = Curve2::Nurbs(Arc::new(c));
            n += 1;
        }
    }
    (d.finish(&doc()).unwrap().0, n)
}

/// The segment itself: two points, degree 1.
fn segment(_: usize, [a, b]: [f64; 2], ends: [[f64; 2]; 2]) -> NurbsCurve<2> {
    NurbsCurve::new(knots(1, a, b), ends.to_vec(), None).unwrap()
}

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
}

/// The areas agree to the integrals' own accuracy.
fn same_area(a: &Brep, b: &Brep) {
    let (a, b) = (total_area(a), total_area(b));
    assert!((a - b).abs() <= 1e-12 * a, "{a} vs {b}");
}

fn points(b: &Brep, f: FaceId) -> Vec<[f64; 3]> {
    let net = surface_net(b, f, 1000).unwrap().surface;
    let p = net.points();
    (0..p.nrows())
        .flat_map(|i| (0..p.ncols()).map(move |j| (i, j)))
        .map(|(i, j)| *p.get(i, j).unwrap())
        .collect()
}

/// The sheet with its four lines written as segments reads untrimmed; a corner and an inner
/// point moved, a rebuild to degree 3 and an extension of a side give the nets and areas they give
/// with the lines.
#[test]
fn a_sheet_with_segments_along_its_sides_edits_as_with_lines() {
    let (lines, f) = patch();
    let (splines, n) = rewritten(&lines, f, segment);
    assert_eq!(n, 4);
    clean(&splines);
    let read = surface_net(&splines, f, 1000).unwrap();
    assert_eq!((read.trimmed, read.edit_refusal()), (None, None));
    let sides = |b: &Brep| with_cx(|cx| face_net(b, f, cx).unwrap().sides);
    assert_eq!(sides(&splines), sides(&lines));

    let moves = [((0, 0), [0.0, 0.0, 1.5]), ((1, 1), [5.0, 5.0, -1.0])];
    let [a, b] =
        [&lines, &splines].map(|s| with_cx(|cx| move_face_cvs(s, f, &moves, cx).unwrap().body));
    clean(&b);
    assert_eq!(points(&a, f), points(&b, f));
    same_area(&a, &b);
    // and once more on the result, whose untouched sides are segments still
    let again = with_cx(|cx| {
        move_face_cvs(&b, f, &[((2, 2), [10.0, 10.0, 1.0])], cx)
            .unwrap()
            .body
    });
    clean(&again);

    let [a, b] = [&lines, &splines].map(|s| {
        with_cx(|cx| {
            rebuild_face(s, f, (3, 3), (1, 1), 1e-6, cx)
                .unwrap()
                .done
                .body
        })
    });
    clean(&b);
    assert_eq!(points(&a, f), points(&b, f));

    let e = lines.edges().next().unwrap().id();
    let [a, b] = [&lines, &splines].map(|s| {
        with_cx(|cx| {
            extend_sheet(
                s,
                &[e],
                mm(1.0),
                Continuation::Natural,
                Measure::AllAlong,
                cx,
            )
            .unwrap()
            .body
        })
    });
    clean(&b);
    same_area(&a, &b);
}

/// A pcurve for an interval and its two ends.
type Form<'a> = &'a dyn Fn([f64; 2], [[f64; 2]; 2]) -> NurbsCurve<2>;

/// One control point a rounding off its side, three points along the side, and a spline bent off
/// it: trimmed, naming the edge, for the reading and for the edit.
#[test]
fn a_sheet_with_any_other_spline_along_a_side_stays_trimmed() {
    let (lines, f) = patch();
    let mid = |[a, b]: [[f64; 2]; 2]| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
    let three = |[a, b]: [f64; 2], pts: Vec<[f64; 2]>| {
        let k = KnotVector::new(1, vec![a, a, 0.5 * (a + b), b, b]).unwrap();
        NurbsCurve::new(k, pts, None).unwrap()
    };
    let off = |x: f64| if x > 0.0 { x.next_down() } else { 1e-300 };
    let forms: [Form<'_>; 3] = [
        &|t, [a, b]| {
            let across = usize::from(a[0] != b[0]);
            let mut b = b;
            b[across] = off(b[across]);
            segment(0, t, [a, b])
        },
        &|t, ends| three(t, vec![ends[0], mid(ends), ends[1]]),
        &|t, ends| {
            let m = mid(ends);
            three(t, vec![ends[0], [m[0] + 1e-9, m[1] + 1e-9], ends[1]])
        },
    ];
    for (k, form) in forms.into_iter().enumerate() {
        let (b, _) = rewritten(&lines, f, |i, t, ends| {
            if i == 2 {
                form(t, ends)
            } else {
                segment(i, t, ends)
            }
        });
        let why = surface_net(&b, f, 1000).unwrap().trimmed;
        let Some(NetUnsupported::Trimmed { face, edge }) = why else {
            panic!("form {k}: {why:?}");
        };
        let third = b.face(f).unwrap().uses().nth(2).unwrap().record().edge;
        assert_eq!((face, edge), (f, third), "form {k}");
        let refused = with_cx(|cx| move_face_cvs(&b, f, &[((1, 1), [5.0, 5.0, 3.0])], cx));
        assert!(
            matches!(&refused, Err(LocalError::Unsupported(LocalCause::Net(w))) if Some(*w) == why),
            "form {k}: {refused:?}"
        );
    }
}

/// A cylinder's wall (radius 5, height 10) with its seam's two lines written as segments has the
/// same net to edit as with the lines.
#[test]
fn a_cylinders_wall_with_segments_along_its_seam_has_its_net() {
    let m =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let f = m.faces.wall;
    let (b, n) = rewritten(&m.body, f, segment);
    assert_eq!(n, 2);
    let net = |b: &Brep| with_cx(|cx| face_net(b, f, cx).unwrap());
    assert_eq!(net(&b), net(&m.body));
}
