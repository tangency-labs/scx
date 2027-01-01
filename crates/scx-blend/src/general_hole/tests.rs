// Written for solidcorex. Apache-2.0.
//! Unit and integration tests for Path B: General Hole (`H1` and `H2`).
//!
//! Covers:
//! - Analytic partial derivatives `(P_x, P_y)` verified against central finite differences
//!   (`< 1e-8`) for both `G1` and `G2` modes,
//! - Exact outer boundary interpolation and neighbour tangency of the Gregory surface,
//! - Milestone `H1`: cheaper interval-arithmetic no-fold proof on the `(1, 2, 3)` box corner
//!   (step count orders of magnitude below the `317,000` baseline) and immediate refutation of
//!   folded/inverted borders, plus budget and cancellation enforcement,
//! - Milestone `H2`: `20 x 20 x 20` box corner `(1, 2, 3)` built via `general_hole_fill` and
//!   stitched through `add_fill` (`blend_with_general_hole`), verified with `scx_check::Scope::Full`
//!   (0 faults, `Class::Solid`, 0 open edges), outer seam & internal spoke `G1` normal angles
//!   `< 1e-3` rad, and volume agreement against the reference `(1, 2, 3)` setback corner.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

use super::certify::certify_no_fold;
use super::eval::HoleEvaluator;
use super::sheet::build_sheet;
use super::{GeneralHoleError, GeneralHoleInput, HoleSide, SideOrder};
use crate::fill::{FillMade, general_hole_fill};
use crate::setback::{SetbackHole, setback_hole};
use crate::{
    BlendAsk, BlendOptions, CornerChoice, Size, blend, blend_with, blend_with_general_hole, plan,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn side_outward_normal(side: &HoleSide, p: Point3) -> Option<Vec3> {
    let raw = match &side.neighbour {
        Surface::Plane(pl) => pl.frame().z().as_vec(),
        Surface::Cylinder(cyl) => {
            let axis = cyl.frame().z().as_vec();
            let rel = p - cyl.frame().origin();
            let radial = rel - axis * rel.dot(axis);
            radial.normalized()?.as_vec()
        }
        Surface::Sphere(sph) => (p - sph.frame().origin()).normalized()?.as_vec(),
        _ => return None,
    };
    Some(if side.outward_flip { -raw } else { raw })
}

/// Builds a `20 x 20 x 20` axis-aligned box `[0, 20]^3`.
fn box_20() -> Brep {
    let frame = Frame::new(
        pt(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(20.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge near {q:?}");
    best.1.unwrap()
}

/// Builds the three edge asks at the `(20, 20, 20)` corner of `box_20()` with radii `(r1, r2, r3)`.
fn corner_asks_20(body: &Brep, radii: [f64; 3]) -> Vec<BlendAsk> {
    let mids = [
        pt(10.0, 20.0, 20.0),
        pt(20.0, 10.0, 20.0),
        pt(20.0, 20.0, 10.0),
    ];
    mids.iter()
        .zip(radii)
        .map(|(&q, r)| BlendAsk {
            edges: vec![edge_at(body, q)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect()
}

/// Extracts the `SetbackHole` and `GeneralHoleInput` at the `(20, 20, 20)` box corner with `radii`.
fn box_corner_hole(radii: [f64; 3]) -> (Brep, Vec<BlendAsk>, SetbackHole, GeneralHoleInput) {
    let body = box_20();
    let asks = corner_asks_20(&body, radii);
    let doc = Document::default();
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let pl = plan(&body, &asks, doc.resolution().approx(), &mut budget, &stop).unwrap();
    let corner = pl
        .corners()
        .iter()
        .find(|c| {
            body.vertex(c.vertex())
                .is_some_and(|v| (v.point() - pt(20.0, 20.0, 20.0)).length() < 1e-6)
        })
        .unwrap();
    let hole = setback_hole(
        &body,
        &pl,
        &asks,
        corner,
        &BlendOptions::default(),
        &mut budget,
        &stop,
    )
    .unwrap();
    let input = GeneralHoleInput::from_setback_hole(&body, &hole).unwrap();
    (body, asks, hole, input)
}

/// Computes the unit normal of a NURBS surface at `(u, v)`.
fn nurbs_unit_normal(s: &NurbsSurface<3>, u: f64, v: f64) -> Vec3 {
    let au = if u >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let av = if v >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let jet = s.jet::<1>([u, v], [au, av]).unwrap();
    let su = Vec3::from_array(jet.get(1, 0).unwrap());
    let sv = Vec3::from_array(jet.get(0, 1).unwrap());
    su.cross(sv).normalized().unwrap().as_vec()
}

/// Angle in radians between two unit normals (unsigned, accurate down to ~1e-16 rad).
fn normal_angle_rad(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b).abs())
}

#[test]
fn analytic_derivatives_match_central_finite_differences_g1() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let h = 1.0e-5;
    let mut max_err = 0.0_f64;

    // Test interior points across all 6 sectors, including near corners and near boundaries.
    for k in 0..eval.domain().n {
        for &u in &[0.05, 0.25, 0.5, 0.85, 0.96] {
            for &v in &[0.05, 0.25, 0.5, 0.85, 0.96] {
                let p = eval.domain().sector_point(k, u, v);
                let sample = eval.eval(p);
                let xp = eval.eval([p[0] + h, p[1]]).point;
                let xm = eval.eval([p[0] - h, p[1]]).point;
                let yp = eval.eval([p[0], p[1] + h]).point;
                let ym = eval.eval([p[0], p[1] - h]).point;
                let fd_x = (xp - xm) * (0.5 / h);
                let fd_y = (yp - ym) * (0.5 / h);
                let ex = (sample.px - fd_x).length();
                let ey = (sample.py - fd_y).length();
                max_err = max_err.max(ex).max(ey);
            }
        }
    }
    assert!(
        max_err < 1.0e-8,
        "G1 analytic derivative error vs central FD = {max_err:.3e} (expected < 1e-8)"
    );
}

#[test]
fn analytic_derivatives_match_central_finite_differences_g2_and_g2_requires_4_sides() {
    // 1. G2 on 6-sided box corner (1, 2, 3): derivatives match central FD to < 1e-8.
    let (_, _, _, mut input) = box_corner_hole([1.0, 2.0, 3.0]);
    for side in &mut input.sides {
        side.order = SideOrder::G2;
    }
    let eval = HoleEvaluator::new(&input).unwrap();
    let h = 1.0e-5;
    let mut max_err = 0.0_f64;
    for k in 0..eval.domain().n {
        for &u in &[0.1, 0.45, 0.85] {
            for &v in &[0.1, 0.45, 0.85] {
                let p = eval.domain().sector_point(k, u, v);
                let sample = eval.eval(p);
                let xp = eval.eval([p[0] + h, p[1]]).point;
                let xm = eval.eval([p[0] - h, p[1]]).point;
                let yp = eval.eval([p[0], p[1] + h]).point;
                let ym = eval.eval([p[0], p[1] - h]).point;
                let fd_x = (xp - xm) * (0.5 / h);
                let fd_y = (yp - ym) * (0.5 / h);
                max_err = max_err
                    .max((sample.px - fd_x).length())
                    .max((sample.py - fd_y).length());
            }
        }
    }
    assert!(
        max_err < 1.0e-8,
        "G2 analytic derivative error vs central FD = {max_err:.3e} (expected < 1e-8)"
    );

    // 2. G2 on 3 sides must be refused with G2NeedsFourSides.
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let verts = [pt(0.0, 0.0, 0.0), pt(1.0, 0.0, 0.0), pt(0.5, 1.0, 0.0)];
    let sides: Vec<HoleSide> = (0..3)
        .map(|i| {
            let a = verts[i];
            let b = verts[(i + 1) % 3];
            let line = Line::new(a, b - a).unwrap();
            let len = (b - a).length();
            HoleSide {
                curve: Curve::Line(line),
                over: Extent1d::new(0.0, len).unwrap(),
                neighbour: plane.clone(),
                outward_flip: false,
                order: SideOrder::G2,
            }
        })
        .collect();
    let tri = GeneralHoleInput {
        sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
    };
    let err = HoleEvaluator::new(&tri).unwrap_err();
    assert_eq!(err, GeneralHoleError::G2NeedsFourSides { count: 3 });
}

#[test]
fn gregory_surface_interpolates_outer_boundaries_and_is_g1_exact() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let mut max_pos_err = 0.0_f64;
    let mut max_ang_err = 0.0_f64;

    for (k, side) in input.sides.iter().enumerate() {
        // Test right half on sector k (u = 1, v in [0, 1]) -> side parameter s = 0.5 + 0.5*v.
        for step in 1..10 {
            let v = (step as f64) / 10.0;
            let s = 0.5 + 0.5 * v;
            let t = side.over.min() + s * (side.over.max() - side.over.min());
            let expected_pt = side.curve.point(t);
            let sample = eval.eval_sector(k, 1.0, v);
            max_pos_err = max_pos_err.max((sample.point - expected_pt).length());

            let surf_n = sample.pu.cross(sample.pv).normalized().unwrap().as_vec();
            let nb_n = side_outward_normal(side, expected_pt).unwrap();
            max_ang_err = max_ang_err.max(normal_angle_rad(surf_n, nb_n));
        }
    }
    assert!(
        max_pos_err < 1.0e-11,
        "Gregory outer boundary position error = {max_pos_err:.3e}"
    );
    assert!(
        max_ang_err < 1.0e-10,
        "Gregory outer boundary G1 angle error = {max_ang_err:.3e} rad"
    );
}

#[test]
fn h1_certify_no_fold_box_corner_1_2_3_and_refute_folded() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let mut budget = Budget::new(50_000);
    let stop = Stop::new();

    let cert = certify_no_fold(&input, &mut budget, &stop).unwrap();
    eprintln!(
        "[H1] box corner (1, 2, 3): proved={}, steps={}, min_dot_lo={:.6e} (baseline: 317,000)",
        cert.proved, cert.steps, cert.min_dot_lo
    );
    assert!(
        cert.proved,
        "expected (1, 2, 3) box corner to be proved fold-free: {cert:?}"
    );
    assert!(
        cert.min_dot_lo > 0.0,
        "min_dot_lo must be strictly positive"
    );
    assert!(
        cert.steps < 5_000,
        "H1 gate: expected cert.steps < 5_000 (vs 317,000 baseline), got {}",
        cert.steps
    );
    assert_eq!(budget.used(), cert.steps, "every step must charge budget");

    // 1. Deliberately inverted orientation (flipped viewing axis): refuted immediately.
    let mut inverted = input.clone();
    inverted.axis = -inverted.axis;
    let mut budget_inv = Budget::new(1_000);
    let cert_inv = certify_no_fold(&inverted, &mut budget_inv, &stop).unwrap();
    eprintln!(
        "[H1] inverted axis: proved={}, steps={}, min_dot_lo={:.6e}",
        cert_inv.proved, cert_inv.steps, cert_inv.min_dot_lo
    );
    assert!(!cert_inv.proved, "inverted axis must be refuted");
    assert!(
        cert_inv.steps <= 6,
        "expected immediate refutation in <= 6 steps, got {}",
        cert_inv.steps
    );

    // 2. Deliberately folded / self-overlapping 4-sided bowtie border: refuted in a handful of steps.
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let bowtie = [
        pt(0.0, 0.0, 0.0),
        pt(2.0, 0.0, 0.0),
        pt(0.0, 2.0, 0.0),
        pt(2.0, 2.0, 0.0),
    ];
    let folded_sides: Vec<HoleSide> = (0..4)
        .map(|i| {
            let a = bowtie[i];
            let b = bowtie[(i + 1) % 4];
            let dir = (b - a).normalized().unwrap();
            let line = Line::new(a, *dir).unwrap();
            HoleSide {
                curve: Curve::Line(line),
                over: Extent1d::new(0.0, (b - a).length()).unwrap(),
                neighbour: plane.clone(),
                outward_flip: false,
                order: SideOrder::G0,
            }
        })
        .collect();
    let folded_input = GeneralHoleInput {
        sides: folded_sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
    };
    let mut budget_fold = Budget::new(1_000);
    let cert_fold = certify_no_fold(&folded_input, &mut budget_fold, &stop).unwrap();
    eprintln!(
        "[H1] folded bowtie border: proved={}, steps={}, min_dot_lo={:.6e}",
        cert_fold.proved, cert_fold.steps, cert_fold.min_dot_lo
    );
    assert!(!cert_fold.proved, "folded bowtie border must be refuted");
    assert!(
        cert_fold.steps <= 20,
        "expected fast refutation of folded bowtie, got {} steps",
        cert_fold.steps
    );

    // 3. Cancellation via Stop must be honoured immediately.
    let cancelled = Stop::new();
    cancelled.set();
    let mut budget_stop = Budget::new(1_000);
    let err = certify_no_fold(&input, &mut budget_stop, &cancelled).unwrap_err();
    assert_eq!(err, GeneralHoleError::Stopped);
}

#[test]
fn h2_sheet_exact_c0_outer_g1_and_spoke_g1_box_corner_1_2_3() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let built = build_sheet(&input, &eval, Document::default()).unwrap();
    let n = input.sides.len();
    assert_eq!(built.surfaces.len(), n);
    assert_eq!(built.faces.len(), n);
    assert_eq!(built.rims.len(), n);

    let mut max_outer_gap = 0.0_f64;
    let mut max_outer_angle = 0.0_f64;
    let mut max_spoke_gap = 0.0_f64;
    let mut max_spoke_angle = 0.0_f64;

    // 1. Check all 6 outer seams (both halves of every side): exact C0 and G1 to neighbour!
    for (k, side) in input.sides.iter().enumerate() {
        let s_k = &built.surfaces[k];
        let s_prev = &built.surfaces[(k + n - 1) % n];

        for step in 1..20 {
            let t_half = (step as f64) / 20.0;

            // Right half (sector k, u = 1, v = t_half)
            let pr = Point3::from_array(
                s_k.point([1.0, t_half], [Approach::Below, Approach::Above])
                    .unwrap(),
            );
            let nr = nurbs_unit_normal(s_k, 1.0, t_half);
            let nb_nr = side_outward_normal(side, pr).unwrap();
            max_outer_angle = max_outer_angle.max(normal_angle_rad(nr, nb_nr));

            // Check distance to exact neighbour surface (plane or cylinder)
            max_outer_gap = max_outer_gap.max(point_to_neighbour_dist(&side.neighbour, pr));

            // Left half (sector k - 1, v = 1, u = t_half)
            let pl = Point3::from_array(
                s_prev
                    .point([t_half, 1.0], [Approach::Above, Approach::Below])
                    .unwrap(),
            );
            let nl = nurbs_unit_normal(s_prev, t_half, 1.0);
            let nb_nl = side_outward_normal(side, pl).unwrap();
            max_outer_angle = max_outer_angle.max(normal_angle_rad(nl, nb_nl));
            max_outer_gap = max_outer_gap.max(point_to_neighbour_dist(&side.neighbour, pl));
        }
    }

    // 2. Check all 6 internal spokes: C0 and G1 between sector k (v = 0) and sector k - 1 (u = 0).
    for k in 0..n {
        let s_k = &built.surfaces[k];
        let s_prev = &built.surfaces[(k + n - 1) % n];
        for step in 0..=20 {
            let t = (step as f64) / 20.0;
            let at = if t >= 1.0 {
                Approach::Below
            } else {
                Approach::Above
            };
            let pk = Point3::from_array(s_k.point([t, 0.0], [at, Approach::Above]).unwrap());
            let pp = Point3::from_array(s_prev.point([0.0, t], [Approach::Above, at]).unwrap());
            max_spoke_gap = max_spoke_gap.max((pk - pp).length());

            let nk = nurbs_unit_normal(s_k, t, 0.0);
            let np = nurbs_unit_normal(s_prev, 0.0, t);
            max_spoke_angle = max_spoke_angle.max(normal_angle_rad(nk, np));
        }
    }

    eprintln!(
        "[H2 sheet] max_outer_gap={max_outer_gap:.3e} mm, max_outer_g1={max_outer_angle:.3e} rad, \
         max_spoke_gap={max_spoke_gap:.3e} mm, max_spoke_g1={max_spoke_angle:.3e} rad"
    );
    assert!(
        max_outer_gap < 1.0e-11,
        "outer seam gap = {max_outer_gap:.3e} mm (expected exact C0)"
    );
    assert!(
        max_spoke_gap < 1.0e-12,
        "internal spoke gap = {max_spoke_gap:.3e} mm (expected exact C0)"
    );
    assert!(
        max_outer_angle < 1.0e-3,
        "outer seam G1 angle = {max_outer_angle:.3e} rad (expected < 1e-3)"
    );
    assert!(
        max_spoke_angle < 1.0e-3,
        "internal spoke G1 angle = {max_spoke_angle:.3e} rad (expected < 1e-3)"
    );
}

fn point_to_neighbour_dist(surface: &Surface, p: Point3) -> f64 {
    match surface {
        Surface::Plane(pl) => (p - pl.frame().origin()).dot(pl.frame().z().as_vec()).abs(),
        Surface::Cylinder(cyl) => {
            let rel = p - cyl.frame().origin();
            let axis = cyl.frame().z().as_vec();
            let rad = (rel - axis * rel.dot(axis)).length();
            (rad - cyl.radius().mm()).abs()
        }
        _ => 0.0,
    }
}

#[test]
fn h2_box_corner_1_2_3_stitched_in_body_check_full_g1_and_volume() {
    let (body, asks, hole, _) = box_corner_hole([1.0, 2.0, 3.0]);
    let doc = Document::default();
    let stop = Stop::new();

    // 1. Verify general_hole_fill directly returns FillMade::GeneralHole with cert.
    let mut b_fill = Budget::unlimited();
    let sf = general_hole_fill(&body, hole, &mut b_fill, &stop).unwrap();
    let FillMade::GeneralHole(gh) = &sf.made else {
        panic!("expected FillMade::GeneralHole, got {:?}", sf.made);
    };
    assert!(gh.cert.proved);
    assert!(gh.cert.steps < 5_000);
    assert!(sf.is_g1());
    assert_eq!(sf.faces().len(), 6);

    // 2. Build full solid via blend_with_general_hole (stitching through insert.rs::add_fill)
    //    using CornerChoice::Setback so both general_hole and the legacy reference build the
    //    exact same setback corner.
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let mut b_gen = Budget::unlimited();
    let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&body, &asks, &setback_opts, cx)
    })
    .unwrap();
    let gen_body = &gen_blended.done.body;
    assert_eq!(
        gen_blended.fills().len(),
        1,
        "expected 1 general-hole corner fill"
    );
    assert_eq!(
        gen_body.faces().len(),
        15,
        "expected 6 box + 3 blend + 6 general-hole quad faces"
    );

    // 3. Full scx_check::check(&body, cx, Scope::Full) -> 0 faults, Class::Solid, 0 open edges!
    let mut b_chk = Budget::unlimited();
    let check_report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(gen_body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        check_report.list.is_empty(),
        "scx_check(Scope::Full) reported faults: {:?}",
        check_report.list
    );
    assert_eq!(
        check_report.class,
        Class::Solid,
        "expected closed Class::Solid, got {:?}",
        check_report.class
    );
    assert_eq!(
        gen_body.regions().filter(|r| r.is_solid()).count(),
        1,
        "expected 1-lump solid (1 solid region)"
    );
    let open_edges = gen_body.edges().filter(|e| e.fins().count() != 2).count();
    assert_eq!(open_edges, 0, "expected 0 open edges, found {open_edges}");

    // 4. Measure volume of general_hole body and compare against the legacy (1, 2, 3) setback body!
    let acc = RelAccuracy::new(1.0e-7).unwrap();
    let gen_vol = volume(
        gen_body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;

    let mut b_ref = Budget::unlimited();
    let ref_setback = PlainCx::metered(&mut b_ref, &doc, &stop, |cx| {
        blend_with(&body, &asks, &setback_opts, cx)
    })
    .unwrap();
    let ref_setback_vol = volume(
        &ref_setback.done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;

    let mut b_roll = Budget::unlimited();
    let ref_roll =
        PlainCx::metered(&mut b_roll, &doc, &stop, |cx| blend(&body, &asks, cx)).unwrap();
    let ref_roll_vol = volume(
        &ref_roll.done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;

    // A setback corner trims back further from (20, 20, 20) than the rolling-ball corner,
    // so gen_vol must closely match ref_setback_vol and lie strictly below ref_roll_vol.
    let rel_diff = (gen_vol - ref_setback_vol).abs() / ref_setback_vol;
    let gen_centre = gen_body
        .vertices()
        .find(|v| v.edges().count() == 6)
        .map(|v| v.point());
    let ref_centre = ref_setback
        .done
        .body
        .vertices()
        .find(|v| v.edges().count() == 6)
        .map(|v| v.point());

    eprintln!(
        "[H2 body] gen_vol={gen_vol:.6} mm^3, ref_setback_vol={ref_setback_vol:.6} mm^3, \
         diff={:+.6} mm^3 ({:.4}%), ref_roll_vol={ref_roll_vol:.6} mm^3, \
         gen_faces={} (fills={}), ref_setback_faces={} (fills={}), ref_roll_faces={}, \
         gen_O={gen_centre:?}, ref_O={ref_centre:?}, cert_steps={}",
        gen_vol - ref_setback_vol,
        100.0 * rel_diff,
        gen_body.faces().len(),
        gen_blended.fills().len(),
        ref_setback.done.body.faces().len(),
        ref_setback.fills().len(),
        ref_roll.done.body.faces().len(),
        gh.cert.steps
    );

    assert!(
        gen_vol > 7900.0 && gen_vol < ref_roll_vol,
        "setback volume {gen_vol} outside physical bounds (7900, {ref_roll_vol})"
    );
    assert!(
        rel_diff < 1.0e-3,
        "general_hole setback volume {gen_vol:.6} deviates too far from legacy setback {ref_setback_vol:.6} ({:.4}%)",
        100.0 * rel_diff
    );
}

/// Computes Gaussian curvature `K` and principal curvatures `(k1, k2)` (`k1 <= k2`, signed
/// with respect to outward normal aligned with `axis`) of a NURBS surface at `(u, v)`.
fn surface_curvatures(s: &NurbsSurface<3>, u: f64, v: f64, outward_hint: Vec3) -> (f64, f64, f64) {
    let au = if u >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let av = if v >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let jet = s.jet::<2>([u, v], [au, av]).unwrap();
    let su = Vec3::from_array(jet.get(1, 0).unwrap());
    let sv = Vec3::from_array(jet.get(0, 1).unwrap());
    let suu = Vec3::from_array(jet.get(2, 0).unwrap());
    let suv = Vec3::from_array(jet.get(1, 1).unwrap());
    let svv = Vec3::from_array(jet.get(0, 2).unwrap());

    let mut n = su.cross(sv).normalized().unwrap().as_vec();
    if n.dot(outward_hint) < 0.0 {
        n = -n;
    }
    let e = su.dot(su);
    let f = su.dot(sv);
    let g = sv.dot(sv);
    let l = suu.dot(n);
    let m = suv.dot(n);
    let nn = svv.dot(n);
    let det1 = e * g - f * f;
    let k_gauss = (l * nn - m * m) / det1;
    let h_mean = 0.5 * (e * nn - 2.0 * f * m + g * l) / det1;
    let disc = (h_mean * h_mean - k_gauss).max(0.0);
    let root = scx_num::vector3d::sqrt(disc);
    (k_gauss, h_mean - root, h_mean + root)
}

#[test]
fn h2_box_corner_1_1_4_mild_dent_numbers_and_optional_svg() {
    let (body, asks, _hole, input) = box_corner_hole([1.0, 1.0, 4.0]);
    let doc = Document::default();
    let stop = Stop::new();

    // 1. H1 certification under locked Q#5=A (pure regularity a.(Px x Py) > 0).
    let mut b_cert = Budget::new(50_000);
    let cert = certify_no_fold(&input, &mut b_cert, &stop).unwrap();
    assert!(cert.proved, "(1, 1, 4) should certify fold-free: {cert:?}");
    assert!(cert.min_dot_lo > 0.0);

    // 2. Build sheet & inspect outer/spoke G1 + Gaussian / principal curvatures.
    let eval = HoleEvaluator::new(&input).unwrap();
    let built = build_sheet(&input, &eval, doc).unwrap();
    let n = input.sides.len();
    let outward_hint = Vec3::new(1.0, 1.0, 1.0).normalized().unwrap().as_vec();

    let mut max_outer_g1 = 0.0_f64;
    let mut max_spoke_g1 = 0.0_f64;
    let mut min_k_gauss = f64::INFINITY;
    let mut max_k_gauss = f64::NEG_INFINITY;
    let mut max_pos_principal = f64::NEG_INFINITY;
    let mut neg_k_samples = 0usize;
    let mut total_samples = 0usize;
    let mut max_dent_depth = 0.0_f64;

    for (k, side) in input.sides.iter().enumerate() {
        let s_k = &built.surfaces[k];
        let s_prev = &built.surfaces[(k + n - 1) % n];
        for step in 1..20 {
            let t = (step as f64) / 20.0;
            let pr = Point3::from_array(
                s_k.point([1.0, t], [Approach::Below, Approach::Above])
                    .unwrap(),
            );
            let nr = nurbs_unit_normal(s_k, 1.0, t);
            let nb = side_outward_normal(side, pr).unwrap();
            max_outer_g1 = max_outer_g1.max(normal_angle_rad(nr, nb));

            let nk = nurbs_unit_normal(s_k, t, 0.0);
            let np = nurbs_unit_normal(s_prev, 0.0, t);
            max_spoke_g1 = max_spoke_g1.max(normal_angle_rad(nk, np));
        }

        // Sample interior curvature over 15 x 15 grid per sector.
        for iu in 1..16 {
            let u = (iu as f64) / 16.0;
            for iv in 1..16 {
                let v = (iv as f64) / 16.0;
                let (kg, _k1, k2) = surface_curvatures(s_k, u, v, outward_hint);
                min_k_gauss = min_k_gauss.min(kg);
                max_k_gauss = max_k_gauss.max(kg);
                // With outward normal on a convex corner, convex principal curvatures are <= 0;
                // a positive principal curvature k2 > 0 indicates a local concave dent!
                max_pos_principal = max_pos_principal.max(k2);
                if kg < -1.0e-6 {
                    neg_k_samples += 1;
                }
                total_samples += 1;
            }
        }
    }

    // Measure dent depth along chord lines across the fill: maximum inward sag of P(t)
    // behind the chord connecting two points on the same sector iso-line (u or v).
    for s in &built.surfaces {
        for fixed_i in 1..10 {
            let f = (fixed_i as f64) / 10.0;
            let mut line_pts = Vec::with_capacity(21);
            for j in 0..=20 {
                let t = (j as f64) / 20.0;
                let a = if t >= 1.0 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                line_pts.push(Point3::from_array(
                    s.point([t, f], [a, Approach::Above]).unwrap(),
                ));
            }
            // Check local sag below any chord (i0, i1) along outward_hint.
            for i0 in 0..line_pts.len() {
                for i1 in (i0 + 2)..line_pts.len() {
                    let p0 = line_pts[i0];
                    let p1 = line_pts[i1];
                    for im in (i0 + 1)..i1 {
                        let frac = ((im - i0) as f64) / ((i1 - i0) as f64);
                        let chord = p0.lerp(p1, frac);
                        let sag = (chord - line_pts[im]).dot(outward_hint);
                        if sag > max_dent_depth {
                            max_dent_depth = sag;
                        }
                    }
                }
            }
        }
    }

    // 3. Stitch into body via blend_with_general_hole with CornerChoice::Setback,
    //    run Scope::Full, and compare volume against legacy setback fill.
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let mut b_gen = Budget::unlimited();
    let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&body, &asks, &setback_opts, cx)
    })
    .unwrap();
    let gen_body = &gen_blended.done.body;
    assert_eq!(
        gen_blended.fills().len(),
        1,
        "(1, 1, 4) expected 1 general-hole fill"
    );
    assert_eq!(
        gen_body.faces().len(),
        15,
        "(1, 1, 4) expected 6 box + 3 blend + 6 general-hole quad faces"
    );

    let mut b_chk = Budget::unlimited();
    let check_report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(gen_body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        check_report.list.is_empty(),
        "(1, 1, 4) Scope::Full faults: {:?}",
        check_report.list
    );
    assert_eq!(check_report.class, Class::Solid);
    assert_eq!(gen_body.regions().filter(|r| r.is_solid()).count(), 1);
    assert_eq!(
        gen_body.edges().filter(|e| e.fins().count() != 2).count(),
        0
    );

    let acc = RelAccuracy::new(1.0e-7).unwrap();
    let gen_vol = volume(
        gen_body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;

    let mut b_ref = Budget::unlimited();
    let ref_vol = PlainCx::metered(&mut b_ref, &doc, &stop, |cx| {
        blend_with(&body, &asks, &setback_opts, cx)
    })
    .ok()
    .map(|b| {
        volume(
            &b.done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value
    });

    eprintln!(
        "[1,1,4 Q#5] proved={}, steps={}, min_dot_lo={:.6e}, max_outer_g1={:.3e} rad, \
         max_spoke_g1={:.3e} rad, min_K={:.6e}, max_K={:.6e}, max_pos_kappa={:.6e} mm^-1, \
         neg_K_frac={:.2}% ({}/{}), max_dent_depth={:.6e} mm, gen_vol={:.6} mm^3, ref_vol={:?}",
        cert.proved,
        cert.steps,
        cert.min_dot_lo,
        max_outer_g1,
        max_spoke_g1,
        min_k_gauss,
        max_k_gauss,
        max_pos_principal,
        100.0 * (neg_k_samples as f64) / (total_samples as f64),
        neg_k_samples,
        total_samples,
        max_dent_depth,
        gen_vol,
        ref_vol
    );

    assert!(max_outer_g1 < 1.0e-3);
    assert!(max_spoke_g1 < 1.0e-3);

    // Optional SVG render dump for PR #4369 visual inspection when SCX_DUMP_114_SVG is set.
    if let Ok(path) = std::env::var("SCX_DUMP_114_SVG") {
        let svg = render_114_svg(
            &input,
            &built.surfaces,
            outward_hint,
            cert.steps,
            min_k_gauss,
            max_dent_depth,
            gen_vol,
        );
        std::fs::write(&path, svg).unwrap();
    }
}

/// Renders a clean 2-panel SVG of the `(1, 1, 4)` general hole corner:
/// left panel = isometric 3D quad mesh colored by Gaussian curvature sign (`K < 0` warm amber,
/// `K >= 0` cool blue), right panel = opposite spoke cross-sections through centre `O`.
fn render_114_svg(
    input: &GeneralHoleInput,
    surfaces: &[NurbsSurface<3>],
    outward_hint: Vec3,
    steps: u64,
    min_k: f64,
    dent_depth: f64,
    vol: f64,
) -> String {
    use core::fmt::Write as _;
    let mut svg = String::with_capacity(64_000);
    let _ = writeln!(
        svg,
        r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 540" width="1100" height="540" font-family="system-ui, -apple-system, sans-serif">"#
    );
    let _ = writeln!(
        svg,
        r##"  <rect width="1100" height="540" fill="#0f172a"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="28" y="34" fill="#f8fafc" font-size="18" font-weight="600">Path B General Hole — Box Corner r = (1, 1, 4) mm (Q#5 Curvature &amp; Mild Dent Inspection)</text>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="28" y="56" fill="#94a3b8" font-size="12">H1 cert: proved fold-free in {steps} steps | min K = {min_k:.4} mm⁻² | max chord dent sag = {dent_depth:.4} mm | solid volume = {vol:.4} mm³ (Scope::Full: 0 faults)</text>"##
    );

    // Isometric camera looking down (-1, -1, -1) toward corner (20, 20, 20).
    let cam_u = Vec3::new(-1.0, 1.0, 0.0).normalized().unwrap().as_vec();
    let cam_v = Vec3::new(-1.0, -1.0, 2.0).normalized().unwrap().as_vec();
    let cam_z = outward_hint;
    let origin = Point3::new(17.5, 17.5, 17.5);
    let proj = |p: Point3| -> (f64, f64, f64) {
        let d = p - origin;
        let x = 285.0 + d.dot(cam_u) * 44.0;
        let y = 268.0 - d.dot(cam_v) * 44.0;
        (x, y, d.dot(cam_z))
    };

    // Collect quads across all 6 sectors (12x12 grid per sector), painter-sorted back-to-front.
    let grid = 12usize;
    let mut quads: Vec<(f64, [(f64, f64); 4], f64, f64)> = Vec::new();
    let light = Vec3::new(0.4, 0.25, 0.88).normalized().unwrap().as_vec();
    for s in surfaces {
        for iu in 0..grid {
            let u0 = (iu as f64) / (grid as f64);
            let u1 = ((iu + 1) as f64) / (grid as f64);
            let um = 0.5 * (u0 + u1);
            for iv in 0..grid {
                let v0 = (iv as f64) / (grid as f64);
                let v1 = ((iv + 1) as f64) / (grid as f64);
                let vm = 0.5 * (v0 + v1);
                let eval_p = |u: f64, v: f64| {
                    let au = if u >= 1.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    let av = if v >= 1.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    Point3::from_array(s.point([u, v], [au, av]).unwrap())
                };
                let p00 = eval_p(u0, v0);
                let p10 = eval_p(u1, v0);
                let p11 = eval_p(u1, v1);
                let p01 = eval_p(u0, v1);
                let q00 = proj(p00);
                let q10 = proj(p10);
                let q11 = proj(p11);
                let q01 = proj(p01);
                let depth = 0.25 * (q00.2 + q10.2 + q11.2 + q01.2);
                let (kg, _, _) = surface_curvatures(s, um, vm, outward_hint);
                let mut nrm = nurbs_unit_normal(s, um, vm);
                if nrm.dot(outward_hint) < 0.0 {
                    nrm = -nrm;
                }
                let shade = 0.35 + 0.65 * nrm.dot(light).max(0.0);
                quads.push((
                    depth,
                    [
                        (q00.0, q00.1),
                        (q10.0, q10.1),
                        (q11.0, q11.1),
                        (q01.0, q01.1),
                    ],
                    kg,
                    shade,
                ));
            }
        }
    }
    quads.sort_by(|a, b| a.0.total_cmp(&b.0));

    let _ = writeln!(
        svg,
        r##"  <rect x="24" y="76" width="520" height="436" rx="8" fill="#1e293b" stroke="#334155"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="40" y="100" fill="#e2e8f0" font-size="13" font-weight="600">3D Isometric Patch — Colored by Gaussian Curvature K</text>"##
    );
    for (_, pts, kg, shade) in &quads {
        let (r, g, b) = if *kg < -1.0e-4 {
            let t = ((-*kg) / 0.12).min(1.0);
            (
                ((180.0 + 75.0 * t) * shade) as u8,
                ((155.0 - 75.0 * t) * shade) as u8,
                ((70.0 - 40.0 * t) * shade) as u8,
            )
        } else {
            let t = ((*kg) / 0.35).min(1.0);
            (
                ((70.0 + 30.0 * (1.0 - t)) * shade) as u8,
                ((145.0 + 60.0 * t) * shade) as u8,
                ((215.0 + 40.0 * t) * shade) as u8,
            )
        };
        let _ = writeln!(
            svg,
            r##"  <polygon points="{:.1},{:.1} {:.1},{:.1} {:.1},{:.1} {:.1},{:.1}" fill="rgb({r},{g},{b})" stroke="#0f172a" stroke-opacity="0.28" stroke-width="0.6"/>"##,
            pts[0].0, pts[0].1, pts[1].0, pts[1].1, pts[2].0, pts[2].1, pts[3].0, pts[3].1
        );
    }

    // Highlight internal spokes (v=0) and outer boundaries (u=1, v=1).
    for s in surfaces {
        for &(is_u, fixed, color, width) in &[
            (false, 0.0, "#f8fafc", 1.2),
            (true, 1.0, "#38bdf8", 2.0),
            (false, 1.0, "#38bdf8", 2.0),
        ] {
            let mut path = String::new();
            for j in 0..=16 {
                let t = (j as f64) / 16.0;
                let (u, v) = if is_u { (fixed, t) } else { (t, fixed) };
                let au = if u >= 1.0 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let av = if v >= 1.0 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let p = Point3::from_array(s.point([u, v], [au, av]).unwrap());
                let (x, y, _) = proj(p);
                let cmd = if j == 0 { "M" } else { "L" };
                let _ = write!(path, "{cmd}{x:.1},{y:.1} ");
            }
            let _ = writeln!(
                svg,
                r##"  <path d="{path}" fill="none" stroke="{color}" stroke-width="{width}" stroke-opacity="0.85"/>"##
            );
        }
    }

    // Legend on panel 1.
    let _ = writeln!(
        svg,
        r##"  <rect x="40" y="482" width="14" height="14" fill="#38bdf8"/><text x="60" y="494" fill="#cbd5e1" font-size="11">K ≥ 0 (convex)</text>"##
    );
    let _ = writeln!(
        svg,
        r##"  <rect x="170" y="482" width="14" height="14" fill="#f59e0b"/><text x="190" y="494" fill="#cbd5e1" font-size="11">K &lt; 0 (mild saddle / dent)</text>"##
    );
    let _ = writeln!(
        svg,
        r##"  <line x1="350" y1="489" x2="370" y2="489" stroke="#f8fafc" stroke-width="1.5"/><text x="376" y="494" fill="#cbd5e1" font-size="11">6 internal spokes</text>"##
    );

    // Panel 2: Spoke profiles from opposite midpoints through centre O (height along outward axis).
    let _ = writeln!(
        svg,
        r##"  <rect x="564" y="76" width="512" height="436" rx="8" fill="#1e293b" stroke="#334155"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="580" y="100" fill="#e2e8f0" font-size="12.5" font-weight="600">Opposite Spoke Profiles Through O (height along [1,1,1]/√3)</text>"##
    );

    // Plot all 3 opposite spoke pairs (k, k+3) projected to (signed radial distance s, height h).
    let side_desc = |idx: usize| -> String {
        match &input.sides[idx].curve {
            Curve::Circle(c) => format!("r={:.0} arc", c.radius().mm()),
            _ => "plane spring".to_owned(),
        }
    };
    let colors = ["#38bdf8", "#f59e0b", "#34d399"];
    let labels = [
        format!("Pair 0–3 ({} ↔ {})", side_desc(0), side_desc(3)),
        format!("Pair 1–4 ({} ↔ {})", side_desc(1), side_desc(4)),
        format!("Pair 2–5 ({} ↔ {})", side_desc(2), side_desc(5)),
    ];
    let p_center = Point3::from_array(surfaces[0].point([0.0, 0.0], [Approach::Above; 2]).unwrap());
    let mut all_s = Vec::new();
    let mut all_h = Vec::new();
    let mut curves_sh: Vec<Vec<(f64, f64)>> = Vec::new();

    for pair in 0..3 {
        let s_a = &surfaces[pair];
        let s_b = &surfaces[pair + 3];
        let mut pts_sh = Vec::new();
        for j in (0..=20).rev() {
            let t = (j as f64) / 20.0;
            let a = if t >= 1.0 {
                Approach::Below
            } else {
                Approach::Above
            };
            let p = Point3::from_array(s_a.point([t, 0.0], [a, Approach::Above]).unwrap());
            let d = p - p_center;
            let h = d.dot(outward_hint);
            let rad = (d - outward_hint * h).length();
            pts_sh.push((-rad, h));
            all_s.push(-rad);
            all_h.push(h);
        }
        for j in 1..=20 {
            let t = (j as f64) / 20.0;
            let a = if t >= 1.0 {
                Approach::Below
            } else {
                Approach::Above
            };
            let p = Point3::from_array(s_b.point([t, 0.0], [a, Approach::Above]).unwrap());
            let d = p - p_center;
            let h = d.dot(outward_hint);
            let rad = (d - outward_hint * h).length();
            pts_sh.push((rad, h));
            all_s.push(rad);
            all_h.push(h);
        }
        curves_sh.push(pts_sh);
    }

    let s_min = all_s.iter().copied().fold(f64::INFINITY, f64::min);
    let s_max = all_s.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let h_min = all_h.iter().copied().fold(f64::INFINITY, f64::min);
    let h_max = all_h.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let s_span = (s_max - s_min).max(1e-6);
    let h_span = (h_max - h_min).max(1e-6);

    let map_x = |s: f64| 604.0 + ((s - s_min) / s_span) * 440.0;
    let map_y = |h: f64| 430.0 - ((h - h_min) / h_span) * 280.0;

    // Grid lines
    let _ = writeln!(
        svg,
        r##"  <line x1="604" y1="430" x2="1044" y2="430" stroke="#475569" stroke-width="1"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <line x1="{:.1}" y1="140" x2="{:.1}" y2="430" stroke="#475569" stroke-dasharray="4,4" stroke-width="1"/>"##,
        map_x(0.0),
        map_x(0.0)
    );
    let _ = writeln!(
        svg,
        r##"  <text x="{:.1}" y="134" fill="#94a3b8" font-size="10" text-anchor="middle">Centre O</text>"##,
        map_x(0.0)
    );

    for (idx, pts_sh) in curves_sh.iter().enumerate() {
        let mut d_str = String::new();
        for (j, &(s_val, h_val)) in pts_sh.iter().enumerate() {
            let cmd = if j == 0 { "M" } else { "L" };
            let _ = write!(d_str, "{cmd}{:.1},{:.1} ", map_x(s_val), map_y(h_val));
        }
        let col = colors[idx];
        let _ = writeln!(
            svg,
            r##"  <path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"/>"##
        );
        let ly = 458 + idx * 17;
        let _ = writeln!(
            svg,
            r##"  <line x1="584" y1="{ly}" x2="604" y2="{ly}" stroke="{col}" stroke-width="2.5"/><text x="612" y="{}" fill="#cbd5e1" font-size="11">{}</text>"##,
            ly + 4,
            labels[idx]
        );
    }

    let _ = writeln!(svg, "</svg>");
    svg
}
