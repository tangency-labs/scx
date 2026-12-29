// Written for solidcorex. Apache-2.0.
//! Two spindles whose axes lie a hair to 45 degrees apart, joined (rows PF7135, PF7136).
#![allow(clippy::unwrap_used, clippy::panic)]
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::Turn;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The spindle about the axis at `lean` radians from z towards `turn` radians about z.
fn spindle(lean: f64, turn: f64, doc: Document) -> Brep {
    let axis = Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos());
    let out = Vec3::new(
        lean.cos() * turn.cos(),
        lean.cos() * turn.sin(),
        -lean.sin(),
    );
    revolved(Point3::ORIGIN, axis, out, doc)
}

/// The spindle about `axis` with its middle at `at` and its seam on the side `out`.
fn revolved(at: Point3, axis: Vec3, out: Vec3, doc: Document) -> Brep {
    wide(3.0, at, axis, out, doc)
}

/// [`revolved`], 20 long too and of radius `ring` at its widest.
fn wide(ring: f64, at: Point3, axis: Vec3, out: Vec3, doc: Document) -> Brep {
    let (lo, hi) = (Point2::new(0.0, -10.0), Point2::new(0.0, 10.0));
    let arc = Segment::arc(
        Point2::new((ring * ring - 100.0) / (2.0 * ring), 0.0),
        lo,
        hi,
        Sense::Forward,
    );
    let region = Region::new(vec![arc, Segment::line(hi, lo)], vec![], doc.resolution()).unwrap();
    let frame = Frame::new(at, out.cross(axis), out).unwrap();
    scx_make::revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The volumes of the union of `a` and `b` in both orders under `proofs`, each of `faces` faces, and
/// Full clean, the first `checked` of them.
fn joined_checked(
    what: &str,
    [a, b]: [&Brep; 2],
    faces: usize,
    proofs: Proofs,
    checked: usize,
) -> [f64; 2] {
    let mut left = checked;
    [("ab", a, b), ("ba", b, a)].map(|(order, a, b)| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = boolean(a, b, BooleanOp::Union, &mut cx)
            .unwrap_or_else(|e| panic!("{what} {order} {proofs:?}: {e:?}"))
            .body;
        if left > 0 {
            left -= 1;
            let full = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
            // Two revolutions met by the proving arm leave some checks undecided, as before these
            // rows.
            let open = matches!(proofs, Proofs::Prove) || full.undecided.is_empty();
            assert!(
                full.list.is_empty() && open,
                "{what} {order} {proofs:?}: {full:?}"
            );
        }
        assert_eq!(got.faces().len(), faces, "{what} {order} {proofs:?}");
        volume(&got)
    })
}

/// [`joined_checked`], both checked.
fn joined(what: &str, bodies: [&Brep; 2], faces: usize, proofs: Proofs) -> [f64; 2] {
    joined_checked(what, bodies, faces, proofs, 2)
}

/// [`joined`], each of the volume `want`.
fn joins(what: &str, bodies: [&Brep; 2], want: f64, proofs: Proofs) {
    of_volume(what, joined(what, bodies, 4, proofs), want, proofs);
}

fn of_volume(what: &str, v: [f64; 2], want: f64, proofs: Proofs) {
    assert!(
        v.iter().all(|v| (v - want).abs() <= 1e-7),
        "{what} {proofs:?}: {v:?} against {want}"
    );
}

/// Two equal spindles (arc radius 109/6, 20 long) whose tips lean `tilt` mm off z, the second
/// turned 45 degrees about z. The volumes are two quadratures outside the kernel, one in the
/// planes halfway between the axes and one from the axes themselves, that agree to 1e-9. Under
/// `Proofs::Sample`: at each crossing node, that the branches meet is read, not proved.
fn leaning(tilt: f64, want: f64) {
    leaning_checked(tilt, want, 2);
}

/// [`leaning`], the first `checked` of the two orders checked in full: nearer than ten microns one
/// Full check takes up to a minute, nearly all in the search for a crossing away from the edges.
fn leaning_checked(tilt: f64, want: f64, checked: usize) {
    let doc = Document::default();
    let a = spindle(tilt / 10.0, 0.0, doc);
    let b = spindle(tilt / 10.0, 45f64.to_radians(), doc);
    let what = format!("tilt {tilt}");
    let v = joined_checked(&what, [&a, &b], 4, Proofs::Sample, checked);
    of_volume(&what, v, want, Proofs::Sample);
}

#[test]
fn spindles_leaning_a_millimetre_join() {
    leaning(1.0, 329.801_244_058);
}

#[test]
fn spindles_leaning_three_tenths_join() {
    leaning(0.3, 315.491_251_559);
}

#[test]
fn spindles_leaning_45_degrees_join() {
    leaning(2.5 * std::f64::consts::PI, 423.508_043_650);
}

#[test]
fn spindles_leaning_a_tenth_join() {
    leaning(0.1, 311.324_323_793);
}

#[test]
fn spindles_leaning_45_microns_join() {
    leaning(0.045, 310.175_653_367);
}

#[test]
fn spindles_leaning_5_microns_join() {
    leaning_checked(0.005, 309.339_934_639, 1);
}

/// The user's own pair.
#[test]
fn spindles_leaning_under_half_a_micron_join() {
    leaning_checked(0.000_45, 309.244_864_710, 1);
}

/// The spindle on z and one leaning `deg` degrees from it towards x, its middle `up` along z:
/// they touch at (0, 3, 0) and (0, -3, 0). Each seam stands `seams` mm round the widest circle from
/// the first of them.
fn touching(deg: f64, seams: [f64; 2], up: f64, doc: Document) -> [Brep; 2] {
    let lean = deg.to_radians();
    let y = Vec3::new(0.0, 1.0, 0.0);
    let at = |axis: Vec3, off: f64, up: f64| {
        let turn = off / 3.0;
        let out = y * turn.cos() + axis.cross(y) * turn.sin();
        revolved(Point3::new(0.0, 0.0, up), axis, out, doc)
    };
    [
        at(Vec3::new(0.0, 0.0, 1.0), seams[0], 0.0),
        at(Vec3::new(lean.sin(), 0.0, lean.cos()), seams[1], up),
    ]
}

/// A quarter of the way round from the touch and more: a seam nowhere near it.
const AWAY: f64 = 4.0;

/// The unions at 2, 45 and 90 degrees, by an integral outside the kernel: `r^3 / 3` over the
/// directions nearer one axis (Gauss, 20 and 40 points a panel agree to 1e-9).
const UNIONS: [(f64, f64); 3] = [
    (2.0, 318.728_108_810),
    (45.0, 450.108_021_988),
    (90.0, 481.598_779_192),
];

/// [`touching`] joined at each of [`UNIONS`], the seams as given there.
fn joins_at(seams: [[f64; 2]; 3]) {
    let doc = Document::default();
    for ((deg, want), seams) in UNIONS.into_iter().zip(seams) {
        let [a, b] = touching(deg, seams, 0.0, doc);
        joins(&format!("{deg} {seams:?}"), [&a, &b], want, Proofs::Sample);
    }
}

/// A seam of either body, or of both, exactly through the point where the two touch.
#[test]
fn a_seam_runs_through_the_touch() {
    joins_at([[AWAY, 0.0], [0.0, 0.0], [0.0, AWAY]]);
}

/// `b`, each face on its surface's net over a whole turn.
fn net(b: &Brep, doc: Document) -> Brep {
    let mut draft = b.edit();
    for f in b.faces() {
        let v = f.uv_box().unwrap().y_interval();
        let turn = Extent2d::from_intervals(Extent1d::new(0.0, 1.0).unwrap(), v);
        let n = f.surface().to_nurbs(&turn).unwrap();
        let n = n.with_period(ParamAxis::U).unwrap();
        draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(n));
    }
    draft.finish(&doc).unwrap().0
}

/// The same join where the general method answers it: for nets, which no definition stands behind,
/// and under Prove. (Neither has a join with the seam a micron beside the touch.)
#[test]
fn a_seam_runs_through_the_touch_of_two_nets_and_under_prove() {
    let doc = Document::default();
    let (deg, want) = UNIONS[1];
    let [a, b] = touching(deg, [0.0, AWAY], 0.0, doc);
    let nets = [net(&a, doc), net(&b, doc)];
    joins("nets", [&nets[0], &nets[1]], want, Proofs::Sample);
    joins("nets", [&nets[0], &nets[1]], want, Proofs::Prove);
    joins("spindles", [&a, &b], want, Proofs::Prove);
}

/// A seam a micron or nine beside that point.
#[test]
fn a_seam_runs_beside_the_touch() {
    joins_at([[AWAY, 1e-3], [8.7e-3, AWAY], [1e-3, AWAY]]);
}

/// Both seams a tenth of a micron beside that point, 2 degrees apart: the vertices the trace leaves
/// about the touch say nothing of the way, and the edge along the ring does not go back by them.
#[test]
fn both_seams_a_tenth_of_a_micron_beside_the_touch() {
    let doc = Document::default();
    let (deg, want) = UNIONS[0];
    let [a, b] = touching(deg, [1e-4, 1e-4], 0.0, doc);
    joins("2 degrees", [&a, &b], want, Proofs::Sample);
}

/// A seam 1e-6 mm beside that point, nearer than either method tells two places apart: the crossing
/// there is the point of touch, and no edge turns back on itself. Under Prove too.
#[test]
fn a_seam_nearer_the_touch_than_two_places_runs_through_it() {
    let doc = Document::default();
    for (k, seams) in [(2, [AWAY, 1e-6]), (1, [1e-6, AWAY])] {
        let (deg, want) = UNIONS[k];
        let [a, b] = touching(deg, seams, 0.0, doc);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            joins(&format!("{deg} {seams:?}"), [&a, &b], want, proofs);
        }
    }
}

/// Both seams beside that point, crossing each other within the resolution of it: the point of both
/// faces there is one place with the touch.
#[test]
fn both_seams_run_beside_the_touch() {
    joins_at([[1e-7, 1e-7], [1e-8, 1e-8], [1e-6, 1e-6]]);
}

/// The middles 1e-6 mm apart along one axis, under the resolution: the touches stand 1.2 and 0.2
/// times that off the two widest circles.
#[test]
fn the_middles_stand_a_hair_apart_along_an_axis() {
    let doc = Document::default();
    for (deg, seams, want) in [
        (45.0, [0.0, 0.0], 450.108_021_988),
        (90.0, [AWAY, 2.5], 481.598_779_192),
    ] {
        let [a, b] = touching(deg, seams, 1e-6, doc);
        let v = joined(&format!("{deg} {seams:?}"), [&a, &b], 4, Proofs::Sample);
        // Moved along, a body of area under 400 changes the union by under 400 times the step.
        assert!(v.iter().all(|v| (v - want).abs() <= 4e-4), "{deg}: {v:?}");
    }
}

/// Two of one length and different widths, which touch and are not alike: one 0.3 mm wider that
/// holds the other's side from inside, at one point and across it elsewhere, their seams off the
/// point; and one 0.01 mm wider about the same axis, which holds the other and meets it at the two
/// apexes alone. The first volume is `r^3 / 3` over the directions from the narrower's middle (8, 16
/// and 32 panels lie within 3e-4), the second the wider spindle's own.
#[test]
fn spindles_of_two_widths_that_touch_join() {
    let doc = Document::default();
    let (o, y, z) = (Point3::ORIGIN, Vec3::Y, Vec3::Z);
    let a = revolved(o, z, y, doc);
    let lean = 45f64.to_radians();
    let axis = Vec3::new(lean.sin(), 0.0, lean.cos());
    let touching = wide(3.3, Point3::new(0.0, 0.3, 0.0), axis, y, doc);
    let v = joined("0.3 wider", [&a, &touching], 3, Proofs::Sample);
    assert!(v.iter().all(|v| (v - 498.2903).abs() <= 3e-4), "{v:?}");
    let holding = wide(3.01, o, z, Vec3::X, doc);
    let v = joined("0.01 wider", [&a, &holding], 1, Proofs::Sample);
    assert!(
        v.iter().all(|v| (v - 311.351_105_364).abs() <= 1e-7),
        "{v:?}"
    );
}

/// `a` and `b` under `op`, sampled, and Full clean where `checked`.
fn sampled(a: &Brep, b: &Brep, op: BooleanOp, checked: bool) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body;
    if checked {
        let full = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{op:?}: {full:?}"
        );
    }
    got
}

/// The part of `b` in the box between `lo` and `hi`.
fn within(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let doc = Document::default();
    let ([x, y, z], [p, q, r]) = (lo, hi);
    let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [p - x, q - y, r - z].map(scx_num::units::Length::from_mm);
    let block = scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    sampled(b, &block, BooleanOp::Intersect, false)
}

/// Whether `b` owes that a crossing read on the form of two spindles is the surfaces' own.
fn owes_the_form(b: &Brep) -> bool {
    let owed = scx_num::cert::Owed::BandNode;
    let kind = scx_brep::op::WarningKind::Sampled { owed };
    let marks = scx_brep::op::sampled_warnings(b);
    marks.iter().any(|w| w.kind == kind) || b.noted().iter().any(|n| n.owes() == Some(owed))
}

/// Two spindles 45 degrees apart cut back so that neither point where they touch is left, and no
/// node is written: the seam of the first is read on the form of the two all the same, and the
/// result says so. Once it crosses the part of the second that is left, once only what was cut away,
/// and once, cut back itself, it crosses no part of the second at all.
#[test]
fn an_edge_read_on_the_form_is_owed_away_from_the_nodes() {
    let doc = Document::default();
    let [a, b] = touching(45.0, [AWAY, AWAY], 0.0, doc);
    // Both walls are read through nets that stand off their definitions.
    for f in a.faces().chain(b.faces()) {
        let over = f.uv_box().unwrap();
        let (_, gap) = scx_surface::read_as(
            f.surface(),
            &over,
            1e-6,
            Proofs::Sample,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(gap > 0.0);
    }
    let slab = |x: f64| within(&b, [x, -2.0, -20.0], [20.0, 2.0, 20.0]);
    let top = within(&a, [-20.0, -20.0, 3.0], [20.0, 20.0, 20.0]);
    for (what, a, b) in [
        ("crossed", &a, &slab(-20.0)),
        ("past the cut", &a, &slab(-1.0)),
        ("not crossed", &top, &slab(-20.0)),
    ] {
        assert!(!owes_the_form(a) && !owes_the_form(b), "{what}");
        let whole = volume(a) + volume(b);
        for (a, b, checked) in [(a, b, true), (b, a, false)] {
            let (union, common) = (
                sampled(a, b, BooleanOp::Union, checked),
                sampled(a, b, BooleanOp::Intersect, checked),
            );
            assert!(owes_the_form(&union) && owes_the_form(&common), "{what}");
            let sum = volume(&union) + volume(&common);
            assert!((sum - whole).abs() <= 1e-6, "{what}: {sum} {whole}");
        }
    }
}

/// Two spindles square to each other and joined, the pair leaning so that a tip stands half a
/// millimetre off the axes, with a copy of itself turned `turn` degrees about z (PF11523), against
/// the union's, the common part's and the difference's volume. Each is an integral outside the kernel,
/// over the rays from the centre: each ray leaves a pair by the spindle whose axis is nearest.
fn crossed_with_a_copy(turn: f64, [union, common, less]: [f64; 3]) {
    let doc = Document::default();
    let lean = 0.05_f64.asin();
    let square = std::f64::consts::FRAC_PI_2;
    let pair = |turn: f64| {
        let [up, along] = [lean, lean + square].map(|l| spindle(l, turn, doc));
        sampled(&up, &along, BooleanOp::Union, false)
    };
    let (a, b) = (pair(0.0), pair(turn.to_radians()));
    for (op, want, faces) in [
        (BooleanOp::Union, union, 8),
        (BooleanOp::Intersect, common, 16),
        (BooleanOp::Subtract, less, 12),
    ] {
        // The difference is not checked: it touches itself at two of the points all four pass
        // through, whatever the turn, and the check names both.
        let got = sampled(&a, &b, op, !matches!(op, BooleanOp::Subtract));
        assert_eq!(got.faces().len(), faces, "{turn} {op:?}");
        let v = volume(&got);
        assert!(
            (v - want).abs() <= 1e-7,
            "{turn} {op:?}: {v} against {want}"
        );
    }
}

/// All four spindles pass through one point, four times over, and the edge of each two crosses the
/// other two there at a shallow angle. At 200 degrees, and at 160, two of those crossings were found
/// `1.0e-5` mm and more from the point, and the walk round the first spindle's face lost its way
/// among them.
#[test]
fn four_spindles_through_one_point_at_200_degrees_join() {
    crossed_with_a_copy(200.0, [584.445303041, 378.752255342, 102.846523850]);
}

/// [`four_spindles_through_one_point_at_200_degrees_join`], turned the other way.
#[test]
fn four_spindles_through_one_point_at_160_degrees_join() {
    crossed_with_a_copy(160.0, [584.445303041, 378.752255342, 102.846523850]);
}

/// The two upright spindles, a degree apart, touch where the others have cut them away: each tip's
/// extent ends at the touch and the tip itself does not reach it. The march between them stalled.
#[test]
fn spindles_that_touch_where_both_are_cut_away_join() {
    crossed_with_a_copy(20.0, [563.598560012, 399.598998372, 81.999780820]);
}
