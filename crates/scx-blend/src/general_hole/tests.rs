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
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Located, Locus};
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
use scx_surface::{Plane, Sphere, Surface};
use scx_testkit::bodies::made;

use super::certify::{certify_no_fold, certify_sheet_no_fold};
use super::eval::HoleEvaluator;
use super::sheet::build_sheet;
use super::{GeneralHoleError, GeneralHoleInput, HoleSide, SideOrder};
use crate::fill::{FillError, FillMade, general_hole_fill};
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
                face: None,
            }
        })
        .collect();
    let tri = GeneralHoleInput {
        sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        tolerance: Document::default().resolution().approx(),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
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
    assert_eq!(
        budget.used(),
        cert.steps * (input.sides.len() as u64),
        "every step must charge budget proportionally to side count"
    );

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
                face: None,
            }
        })
        .collect();
    let folded_input = GeneralHoleInput {
        sides: folded_sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        tolerance: Document::default().resolution().approx(),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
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
    let built = build_sheet(
        &input,
        &eval,
        Document::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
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
    let built = build_sheet(&input, &eval, doc, &mut Budget::unlimited(), &stop).unwrap();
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

/// Review #1: Direct interval/Bernstein certification of `a . (S_u x S_v) > 0` on the built
/// rational degree-`(5, 5)` NURBS nets (plus `(0.5, 0.5, 8)` diagnostic check).
#[test]
fn review_1_direct_nurbs_net_certification_and_extreme_05_05_8() {
    let stop = Stop::new();

    for radii in [[1.0, 2.0, 3.0], [1.0, 1.0, 4.0], [0.5, 0.5, 8.0]] {
        let (body, _, hole, input) = box_corner_hole(radii);
        let mut budget = Budget::new(200_000);
        let fill_res = general_hole_fill(&body, hole, &mut budget, &stop);
        match &fill_res {
            Ok(sf) => {
                let FillMade::GeneralHole(gh) = &sf.made else {
                    panic!("expected FillMade::GeneralHole");
                };
                eprintln!(
                    "[Review #1 net cert] radii={radii:?}: proved={}, steps={}, min_dot_lo={:.6e}, \
                     budget_used={}, is_g1={}",
                    gh.cert.proved,
                    gh.cert.steps,
                    gh.cert.min_dot_lo,
                    budget.used(),
                    sf.is_g1()
                );
                assert!(gh.cert.proved);
                assert!(gh.cert.min_dot_lo > 0.0);
                assert!(sf.is_g1());

                // Flipping the axis must refute the built NURBS nets immediately in 1 step.
                let eval = HoleEvaluator::new(&input).unwrap();
                let built = build_sheet(
                    &input,
                    &eval,
                    Document::default(),
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap();
                let mut b_inv = Budget::new(100);
                let inv_cert =
                    certify_sheet_no_fold(&built.surfaces, -input.axis, &mut b_inv, &stop).unwrap();
                assert!(!inv_cert.proved, "inverted axis on NURBS nets must refute");
                assert_eq!(
                    inv_cert.steps, 1,
                    "inverted axis must fail on first midpoint"
                );
            }
            Err(err) => {
                eprintln!(
                    "[Review #1 net cert] radii={radii:?}: refused cleanly with {err} \
                     (budget_used={})",
                    budget.used()
                );
                // (1, 2, 3) and (1, 1, 4) MUST prove; (0.5, 0.5, 8) may prove or refuse cleanly.
                assert!(
                    radii == [0.5, 0.5, 8.0],
                    "expected radii={radii:?} to certify directly on NURBS nets, got {err}"
                );
            }
        }
    }
}

/// Review #2: Refuse unsupported `G1`/`G2` neighbour surfaces by name (with `Located`), and
/// return `is_g1() == false` whenever a hole contains a `G0` (chamfer) side.
#[test]
fn review_2_refuses_unsupported_g1_neighbour_and_g0_is_not_g1() {
    let stop = Stop::new();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let sphere = Surface::Sphere(
        Sphere::new(Frame::WORLD, mm(5.0), scx_num::frame::Sense::Forward).unwrap(),
    );

    // 1. 4-sided square with side 1 asking for G1 against a Sphere -> refused by name!
    let sq = [
        pt(0.0, 0.0, 0.0),
        pt(2.0, 0.0, 0.0),
        pt(2.0, 2.0, 0.0),
        pt(0.0, 2.0, 0.0),
    ];
    let sides: Vec<HoleSide> = (0..4)
        .map(|i| {
            let a = sq[i];
            let b = sq[(i + 1) % 4];
            let dir = (b - a).normalized().unwrap();
            let line = Line::new(a, *dir).unwrap();
            HoleSide {
                curve: Curve::Line(line),
                over: Extent1d::new(0.0, (b - a).length()).unwrap(),
                neighbour: if i == 1 {
                    sphere.clone()
                } else {
                    plane.clone()
                },
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
            }
        })
        .collect();
    let input = GeneralHoleInput {
        sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        tolerance: Document::default().resolution().approx(),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };
    let eval = HoleEvaluator::new(&input).unwrap();
    let err = build_sheet(
        &input,
        &eval,
        Document::default(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            GeneralHoleError::UnsupportedSideSurface { side: 1, .. }
        ),
        "expected UnsupportedSideSurface on side 1, got {err:?}"
    );
    assert!(
        !err.loci().is_empty(),
        "UnsupportedSideSurface must carry a Located locus"
    );

    // 2. A SetbackHole with a chamfer chord section (SideOrder::G0) builds cleanly and
    //    reports is_g1() == false!
    let (body, _, mut hole, _) = box_corner_hole([2.0, 2.0, 2.0]);
    let s0 = &mut hole.sections[0];
    let a = s0.ends[0];
    let b = s0.ends[1];
    let chord_dir = (b - a).normalized().unwrap();
    let chord_len = (b - a).length();
    let chord_normal = s0.along.cross(*chord_dir).normalized().unwrap();
    s0.form = crate::setback::SectionForm::Chord {
        normal: *chord_normal,
    };
    s0.curve = Curve::Line(Line::new(a, *chord_dir).unwrap());
    s0.over = Extent1d::new(0.0, chord_len).unwrap();

    let mut budget = Budget::new(200_000);
    let sf = general_hole_fill(&body, hole, &mut budget, &stop).unwrap();
    assert!(
        !sf.is_g1(),
        "general_hole_fill with a G0 chamfer side must report is_g1() == false"
    );
    let FillMade::GeneralHole(gh) = &sf.made else {
        panic!("expected FillMade::GeneralHole");
    };
    assert!(gh.cert.proved);
    assert!(!gh.all_g1);
}

/// Review #3: Flat `N = 3` triangles (both equilateral and scalene) certify cleanly on both
/// the Charrot–Gregory interpolant and the built degree-`(5, 5)` rational NURBS nets.
#[test]
fn review_3_flat_triangle_n3_certifies_cleanly() {
    let stop = Stop::new();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let axis = Vec3::new(0.0, 0.0, 1.0).normalized().unwrap();
    let tol = Document::default().resolution().approx();

    let triangles = [
        (
            "equilateral",
            [
                pt(0.0, 0.0, 0.0),
                pt(2.0, 0.0, 0.0),
                pt(1.0, 1.732_050_807_568_877_2, 0.0),
            ],
        ),
        (
            "scalene",
            [pt(0.0, 0.0, 0.0), pt(5.0, 0.0, 0.0), pt(1.2, 3.4, 0.0)],
        ),
    ];

    for (label, verts) in triangles {
        let sides: Vec<HoleSide> = (0..3)
            .map(|i| {
                let a = verts[i];
                let b = verts[(i + 1) % 3];
                let dir = (b - a).normalized().unwrap();
                let line = Line::new(a, *dir).unwrap();
                HoleSide {
                    curve: Curve::Line(line),
                    over: Extent1d::new(0.0, (b - a).length()).unwrap(),
                    neighbour: plane.clone(),
                    outward_flip: false,
                    order: SideOrder::G1,
                    face: None,
                }
            })
            .collect();
        let input = GeneralHoleInput {
            sides,
            axis,
            tolerance: tol,
            bulge_away_from: None,
            vertex: None,
            radii: Vec::new(),
        };

        let mut b_eval = Budget::new(50_000);
        let cert = certify_no_fold(&input, &mut b_eval, &stop).unwrap();
        eprintln!(
            "[Review #3 N=3 {label}] eval cert: proved={}, steps={}, min_dot_lo={:.6e}, budget={}",
            cert.proved,
            cert.steps,
            cert.min_dot_lo,
            b_eval.used()
        );
        assert!(
            cert.proved,
            "N=3 {label} triangle must certify fold-free: {cert:?}"
        );
        assert!(cert.min_dot_lo > 0.0 && cert.min_dot_lo.is_finite());

        // Also certify the built 3-sector NURBS sheet directly!
        let eval = HoleEvaluator::new(&input).unwrap();
        let mut b_sheet = Budget::new(50_000);
        let built = build_sheet(&input, &eval, Document::default(), &mut b_sheet, &stop).unwrap();
        let net_cert = certify_sheet_no_fold(&built.surfaces, axis, &mut b_sheet, &stop).unwrap();
        eprintln!(
            "[Review #3 N=3 {label}] net cert: proved={}, steps={}, min_dot_lo={:.6e}",
            net_cert.proved, net_cert.steps, net_cert.min_dot_lo
        );
        assert!(
            net_cert.proved,
            "N=3 {label} NURBS sheet must certify fold-free: {net_cert:?}"
        );
        assert!(net_cert.min_dot_lo > 0.0 && net_cert.min_dot_lo.is_finite());
    }
}

/// Review #4: `certify_no_fold` charges proportionally to `N`, and `build_sheet` honours both
/// `Budget` and `Stop`.
#[test]
fn review_4_proportional_budget_and_build_sheet_stop_budget() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();

    // build_sheet honours Stop immediately.
    let cancelled = Stop::new();
    cancelled.set();
    let err_stop = build_sheet(
        &input,
        &eval,
        Document::default(),
        &mut Budget::new(10_000),
        &cancelled,
    )
    .unwrap_err();
    assert_eq!(err_stop, GeneralHoleError::Stopped);

    // build_sheet honours tight Budget (6 sides requires > 5 units).
    let stop = Stop::new();
    let err_budget = build_sheet(
        &input,
        &eval,
        Document::default(),
        &mut Budget::new(5),
        &stop,
    )
    .unwrap_err();
    assert!(
        matches!(err_budget, GeneralHoleError::Exhausted(_)),
        "expected Exhausted on tiny build_sheet budget, got {err_budget:?}"
    );
}

/// Review #5: A `500 x 500` square whose side ends `0.4` mm short of the next is refused against
/// the body's own tolerance (`1e-5` mm) with a named, `Located` error.
#[test]
fn review_5_refuses_gap_over_body_tolerance_with_locus() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let tol = Document::default().resolution().approx();
    let sq = [
        pt(0.0, 0.0, 0.0),
        pt(500.0, 0.0, 0.0),
        pt(500.0, 500.0, 0.0),
        pt(0.0, 500.0, 0.0),
    ];
    let sides: Vec<HoleSide> = (0..4)
        .map(|i| {
            let a = sq[i];
            let b = sq[(i + 1) % 4];
            let dir = (b - a).normalized().unwrap();
            let full_len = (b - a).length();
            // Side 0 stops 0.4 mm short of corner (500, 0, 0).
            let len = if i == 0 { full_len - 0.4 } else { full_len };
            HoleSide {
                curve: Curve::Line(Line::new(a, *dir).unwrap()),
                over: Extent1d::new(0.0, len).unwrap(),
                neighbour: plane.clone(),
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
            }
        })
        .collect();
    let input = GeneralHoleInput {
        sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        tolerance: tol,
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };

    let err = certify_no_fold(&input, &mut Budget::new(10_000), &Stop::new()).unwrap_err();
    match &err {
        GeneralHoleError::DiscontinuousCorner {
            side,
            gap,
            tolerance,
            at,
        } => {
            assert_eq!(*side, 0);
            assert!(
                (*gap - 0.4).abs() < 1.0e-9,
                "expected 0.4 mm gap, got {gap}"
            );
            assert!((*tolerance - tol.mm()).abs() < 1.0e-12);
            assert!((*at - pt(499.8, 0.0, 0.0)).length() < 1.0e-9);
            assert_eq!(err.loci(), vec![Locus::Point(*at)]);
        }
        other => panic!("expected DiscontinuousCorner, got {other:?}"),
    }
    // Also verify FillError::from preserves Located loci.
    let fe = FillError::from(err);
    assert_eq!(fe.loci(), vec![Locus::Point(pt(499.8, 0.0, 0.0))]);
}

/// Computes exact depth of each sample point below the 3D convex hull of `pts` using exact
/// incremental 3D convex hull facets, returning `(max_depth, hollow_frac)`.
fn measure_convex_hull_depth(pts: &[Point3]) -> (f64, f64) {
    let n = pts.len();
    if n < 4 {
        return (0.0, 0.0);
    }
    // Build 3D convex hull via incremental beneath-beyond on a compact subset of extreme points
    // + all points.
    let mut sum = Vec3::ZERO;
    for &p in pts {
        sum += p.to_vec();
    }
    let center = Point3::ORIGIN + sum * (1.0 / (n as f64));
    let rel: Vec<Vec3> = pts.iter().map(|&p| p - center).collect();

    // Find 4 non-coplanar initial vertices (extremes along x, -x, farthest from line, farthest from plane).
    let i0 = (0..n)
        .max_by(|&a, &b| rel[a].x.total_cmp(&rel[b].x))
        .unwrap();
    let i1 = (0..n)
        .max_by(|&a, &b| {
            (rel[a] - rel[i0])
                .length()
                .total_cmp(&(rel[b] - rel[i0]).length())
        })
        .unwrap();
    let d01 = rel[i1] - rel[i0];
    let i2 = (0..n)
        .max_by(|&a, &b| {
            d01.cross(rel[a] - rel[i0])
                .length()
                .total_cmp(&d01.cross(rel[b] - rel[i0]).length())
        })
        .unwrap();
    let n012 = d01.cross(rel[i2] - rel[i0]);
    let i3 = (0..n)
        .max_by(|&a, &b| {
            (rel[a] - rel[i0])
                .dot(n012)
                .abs()
                .total_cmp(&(rel[b] - rel[i0]).dot(n012).abs())
        })
        .unwrap();

    #[derive(Clone, Copy)]
    struct Facet {
        v: [usize; 3],
        n: Vec3, // outward unit normal
        d: f64,  // n . v0
    }
    let make_facet = |a: usize, b: usize, c: usize, inside: Vec3| -> Option<Facet> {
        let mut nrm = (rel[b] - rel[a])
            .cross(rel[c] - rel[a])
            .normalized()?
            .as_vec();
        let mut tri = [a, b, c];
        if (inside - rel[a]).dot(nrm) > 0.0 {
            nrm = -nrm;
            tri.swap(1, 2);
        }
        Some(Facet {
            v: tri,
            n: nrm,
            d: nrm.dot(rel[tri[0]]),
        })
    };

    let tet_c = (rel[i0] + rel[i1] + rel[i2] + rel[i3]) * 0.25;
    let mut facets: Vec<Facet> = [(i0, i1, i2), (i0, i1, i3), (i0, i2, i3), (i1, i2, i3)]
        .into_iter()
        .filter_map(|(a, b, c)| make_facet(a, b, c, tet_c))
        .collect();

    let eps = 1.0e-11;
    for p_idx in 0..n {
        if p_idx == i0 || p_idx == i1 || p_idx == i2 || p_idx == i3 {
            continue;
        }
        let p = rel[p_idx];
        let mut visible = Vec::new();
        for (fi, f) in facets.iter().enumerate() {
            if f.n.dot(p) - f.d > eps {
                visible.push(fi);
            }
        }
        if visible.is_empty() {
            continue;
        }
        let mut is_vis = vec![false; facets.len()];
        for &fi in &visible {
            is_vis[fi] = true;
        }
        // Horizon edges: directed edges (u, v) of visible facets whose reverse (v, u) is not in
        // another visible facet.
        let mut edge_counts: std::collections::BTreeMap<(usize, usize), usize> =
            std::collections::BTreeMap::new();
        let mut dir_edges: Vec<(usize, usize)> = Vec::new();
        for &fi in &visible {
            let [a, b, c] = facets[fi].v;
            for (u, v) in [(a, b), (b, c), (c, a)] {
                let key = if u < v { (u, v) } else { (v, u) };
                *edge_counts.entry(key).or_insert(0) += 1;
                dir_edges.push((u, v));
            }
        }
        let mut next_facets: Vec<Facet> = facets
            .iter()
            .enumerate()
            .filter(|(fi, _)| !is_vis[*fi])
            .map(|(_, &f)| f)
            .collect();
        for (u, v) in dir_edges {
            let key = if u < v { (u, v) } else { (v, u) };
            if edge_counts.get(&key).copied() == Some(1)
                && let Some(nf) = make_facet(u, v, p_idx, tet_c)
            {
                next_facets.push(nf);
            }
        }
        facets = next_facets;
    }

    // Distance of each point p inside conv(pts) to its nearest hull facet:
    //   depth(p) = min_f (f.d - f.n . p).max(0.0).
    let mut max_depth = 0.0_f64;
    let mut hollow_count = 0usize;
    for &p in &rel {
        let mut d_min = f64::INFINITY;
        for f in &facets {
            let dist = (f.d - f.n.dot(p)).max(0.0);
            if dist < d_min {
                d_min = dist;
            }
        }
        if d_min.is_finite() {
            max_depth = max_depth.max(d_min);
            if d_min > 1.0e-7 {
                hollow_count += 1;
            }
        }
    }
    (max_depth, (hollow_count as f64) / (n as f64))
}

/// Evaluates Gaussian curvature K on a 25 x 25 grid per sector, plus exact convex-hull depth.
fn inspect_sheet_bulge(surfaces: &[NurbsSurface<3>]) -> (f64, f64, f64, f64) {
    let mut pts = Vec::with_capacity(surfaces.len() * 625);
    let mut neg_k = 0usize;
    let mut total_k = 0usize;
    let mut min_k = f64::INFINITY;
    for surf in surfaces {
        for iu in 0..25 {
            let u = (iu as f64) / 24.0;
            for iv in 0..25 {
                let v = (iv as f64) / 24.0;
                let j = surf.jet::<2>([u, v], [Approach::Above; 2]).unwrap();
                pts.push(Point3::from_array(j.point()));
                if iu > 0 && iu < 24 && iv > 0 && iv < 24 {
                    let su = Vec3::from_array(j.get(1, 0).unwrap());
                    let sv = Vec3::from_array(j.get(0, 1).unwrap());
                    let suu = Vec3::from_array(j.get(2, 0).unwrap());
                    let suv = Vec3::from_array(j.get(1, 1).unwrap());
                    let svv = Vec3::from_array(j.get(0, 2).unwrap());
                    let n_vec = su.cross(sv);
                    let n_len = n_vec.length();
                    if n_len > 1.0e-12 {
                        let e_ff = su.dot(su);
                        let f_ff = su.dot(sv);
                        let g_ff = sv.dot(sv);
                        let denom = (e_ff * g_ff - f_ff * f_ff) * n_len * n_len;
                        if denom > 1.0e-20 {
                            let l_ff = suu.dot(n_vec);
                            let m_ff = suv.dot(n_vec);
                            let n_ff = svv.dot(n_vec);
                            let k_gauss = (l_ff * n_ff - m_ff * m_ff) / denom;
                            min_k = min_k.min(k_gauss);
                            total_k += 1;
                            if k_gauss < -1.0e-6 {
                                neg_k += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    let (max_depth, hollow_frac) = measure_convex_hull_depth(&pts);
    let neg_k_frac = (neg_k as f64) / (total_k.max(1) as f64);
    (max_depth, hollow_frac, neg_k_frac, min_k)
}

/// Computes the diagonal `x = y` cut profile of the stitched general-hole sheet on the
/// `[0, 20]^3` corner: for each `below_top` (`z = 20 - below_top`), finds points on the sheet
/// near the plane `x = y` and returns the horizontal reach `x` (so `20 - x` is the inset from the
/// corner edge; on a convex non-overhanging corner, `x` increases strictly monotonically as
/// `below_top` increases, i.e., zero lean-back!).
fn measure_xy_diagonal_cut(
    surfaces: &[NurbsSurface<3>],
    below_tops: &[f64],
) -> Vec<(f64, Option<f64>)> {
    // Dense 65x65 triangulation per sector to intersect with `x = y` and `z = 20 - below_top`.
    let n_grid = 64usize;
    let mut segs_z_x: Vec<(f64, f64, f64, f64)> = Vec::new();
    for surf in surfaces {
        let mut grid = vec![vec![Point3::ORIGIN; n_grid + 1]; n_grid + 1];
        for iu in 0..=n_grid {
            let u = (iu as f64) / (n_grid as f64);
            let au = if iu == n_grid {
                Approach::Below
            } else {
                Approach::Above
            };
            for iv in 0..=n_grid {
                let v = (iv as f64) / (n_grid as f64);
                let av = if iv == n_grid {
                    Approach::Below
                } else {
                    Approach::Above
                };
                grid[iu][iv] = Point3::from_array(surf.point([u, v], [au, av]).unwrap());
            }
        }
        for iu in 0..n_grid {
            for iv in 0..n_grid {
                let tris = [
                    [grid[iu][iv], grid[iu + 1][iv], grid[iu + 1][iv + 1]],
                    [grid[iu][iv], grid[iu + 1][iv + 1], grid[iu][iv + 1]],
                ];
                for [a, b, c] in tris {
                    let fa = a.x - a.y;
                    let fb = b.x - b.y;
                    let fc = c.x - c.y;
                    let mut hits: Vec<Point3> = Vec::with_capacity(3);
                    for (p0, f0, p1, f1) in [(a, fa, b, fb), (b, fb, c, fc), (c, fc, a, fa)] {
                        if (f0 <= 0.0 && f1 >= 0.0) || (f0 >= 0.0 && f1 <= 0.0) {
                            let denom = f1 - f0;
                            if denom.abs() > 1.0e-14 {
                                let t = (-f0 / denom).clamp(0.0, 1.0);
                                hits.push(p0.lerp(p1, t));
                            }
                        }
                    }
                    if hits.len() >= 2 {
                        let p0 = hits[0];
                        let p1 = hits[1];
                        segs_z_x.push((p0.z, 0.5 * (p0.x + p0.y), p1.z, 0.5 * (p1.x + p1.y)));
                    }
                }
            }
        }
    }

    let mut out = Vec::with_capacity(below_tops.len());
    for &bt in below_tops {
        let z_target = 20.0 - bt;
        let mut best_x = None;
        for &(z0, x0, z1, x1) in &segs_z_x {
            if (z0 <= z_target && z1 >= z_target) || (z0 >= z_target && z1 <= z_target) {
                let denom = z1 - z0;
                if denom.abs() > 1.0e-14 {
                    let t = ((z_target - z0) / denom).clamp(0.0, 1.0);
                    let x_val = x0 + t * (x1 - x0);
                    best_x = Some(best_x.map_or(x_val, |cur: f64| cur.max(x_val)));
                }
            }
        }
        out.push((bt, best_x));
    }
    out
}

#[test]
fn option_b_bulge_table_five_sets() {
    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let cases = [
        [2.0, 2.0, 2.0],
        [1.0, 2.0, 3.0],
        [3.0, 3.0, 1.0],
        [1.0, 1.0, 4.0],
        [1.0, 1.0, 6.0],
    ];
    let below_tops = [0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0];

    for radii in cases {
        let (body, asks, hole, input) = box_corner_hole(radii);
        let eval = HoleEvaluator::new(&input).unwrap();
        let mut budget = Budget::new(500_000);
        let built = build_sheet(
            &input,
            &eval,
            Document::with_resolution(body.resolution()),
            &mut budget,
            &stop,
        )
        .unwrap();
        let nf = certify_sheet_no_fold(&built.surfaces, input.axis, &mut budget, &stop).unwrap();
        let bulge = crate::general_hole::certify::certify_sheet_bulge(
            &built.surfaces,
            input.bulge_away_from.unwrap(),
            input.tolerance.mm(),
            &mut budget,
            &stop,
        )
        .unwrap();
        let (hull_depth, hollow_frac, neg_k_frac, min_k) = inspect_sheet_bulge(&built.surfaces);
        let cut = measure_xy_diagonal_cut(&built.surfaces, &below_tops);

        // Full body stitch & Scope::Full check.
        let mut b_gen = Budget::unlimited();
        let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
            blend_with_general_hole(&body, &asks, &setback_opts, cx)
        })
        .unwrap();
        let mut b_chk = Budget::unlimited();
        let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
            scx_check::check(&gen_blended.done.body, cx, Scope::Full)
        })
        .unwrap();

        eprintln!(
            "[Option B table] radii={radii:?}: no_fold=({}, {}), bulge=({}, steps={}, depth={:.3e}), 25x25 hull_depth={:.6e} mm, hollow={:.2}%, neg_K={:.2}%, min_K={:.3e}, faults={}",
            nf.proved,
            nf.steps,
            bulge.proved,
            bulge.steps,
            bulge.max_hollow_depth,
            hull_depth,
            100.0 * hollow_frac,
            100.0 * neg_k_frac,
            min_k,
            report.list.len(),
        );
        let cut_str: Vec<String> = cut
            .iter()
            .map(|(bt, x)| match x {
                Some(xv) => format!("bt={bt}:x={xv:.4}"),
                None => format!("bt={bt}:-"),
            })
            .collect();
        eprintln!("  x=y cut: {}", cut_str.join(", "));

        assert!(nf.proved, "no_fold failed on {radii:?}");
        assert!(bulge.proved, "bulge proof failed on {radii:?}: {bulge:?}");
        assert!(
            bulge.max_hollow_depth < 1.0e-5,
            "bulge depth >= 1e-5 on {radii:?}: {}",
            bulge.max_hollow_depth
        );
        assert!(
            hull_depth < 1.0e-5,
            "25x25 hull_depth >= 1e-5 on {radii:?}: {hull_depth}"
        );
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "Scope::Full failed on {radii:?}: {:?}",
            report.list
        );
        // Verify x=y cut has zero overhang (x strictly non-decreasing as below_top increases).
        let mut prev_x: Option<f64> = None;
        for &(_, x_opt) in &cut {
            if let Some(xv) = x_opt {
                if let Some(px) = prev_x {
                    assert!(
                        xv >= px - 1.0e-4,
                        "overhang detected on x=y cut for {radii:?}: prev_x={px}, x={xv}"
                    );
                }
                prev_x = Some(xv);
            }
        }
        let _ = hole;
    }
}

#[test]
fn option_b_all_16_permutations_and_double_turned() {
    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    // Every distinct permutation of the 5 radius triples (1 + 6 + 3 + 3 + 3 = 16).
    let perms: [[f64; 3]; 16] = [
        [2.0, 2.0, 2.0],
        [1.0, 2.0, 3.0],
        [1.0, 3.0, 2.0],
        [2.0, 1.0, 3.0],
        [2.0, 3.0, 1.0],
        [3.0, 1.0, 2.0],
        [3.0, 2.0, 1.0],
        [3.0, 3.0, 1.0],
        [3.0, 1.0, 3.0],
        [1.0, 3.0, 3.0],
        [1.0, 1.0, 4.0],
        [1.0, 4.0, 1.0],
        [4.0, 1.0, 1.0],
        [1.0, 1.0, 6.0],
        [1.0, 6.0, 1.0],
        [6.0, 1.0, 1.0],
    ];

    let body = box_20();
    let acc = RelAccuracy::new(1.0e-6).unwrap();
    let mut ref_vols: std::collections::BTreeMap<[i32; 3], f64> = std::collections::BTreeMap::new();

    for radii in perms {
        let asks = corner_asks_20(&body, radii);
        let mut b_gen = Budget::unlimited();
        let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
            blend_with_general_hole(&body, &asks, &setback_opts, cx)
        })
        .unwrap_or_else(|e| panic!("perm {radii:?} failed: {e}"));

        let mut b_chk = Budget::unlimited();
        let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
            scx_check::check(&gen_blended.done.body, cx, Scope::Full)
        })
        .unwrap();
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "perm {radii:?} Scope::Full faults: {:?}",
            report.list
        );
        assert_eq!(gen_blended.fills().len(), 1);
        assert_eq!(gen_blended.fills()[0].faces.len(), 6);

        let mut key = [
            (radii[0] * 10.0) as i32,
            (radii[1] * 10.0) as i32,
            (radii[2] * 10.0) as i32,
        ];
        key.sort_unstable();
        let vol = volume(
            &gen_blended.done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        if let Some(&first_vol) = ref_vols.get(&key) {
            assert!(
                (vol - first_vol).abs() < 1.0e-2,
                "permutation volume mismatch on {radii:?}: {vol} vs {first_vol}"
            );
        } else {
            ref_vols.insert(key, vol);
        }
    }
    eprintln!("[Option B perms] all 16 permutations passed Scope::Full + continuous bulge proof!");

    // Double-turned about two axes (37 deg about X, then 53 deg about Y) + translated.
    let (sx, cx_a) = fmath::sin_cos(37.0_f64.to_radians());
    let (sy, cy_a) = fmath::sin_cos(53.0_f64.to_radians());
    let rot = |v: Vec3| -> Vec3 {
        // Rotate around X by 37 deg, then around Y by 53 deg.
        let vx = Vec3::new(v.x, cx_a * v.y - sx * v.z, sx * v.y + cx_a * v.z);
        Vec3::new(cy_a * vx.x + sy * vx.z, vx.y, -sy * vx.x + cy_a * vx.z)
    };
    let origin = pt(117.0, -43.0, 68.0);
    let x_dir = rot(Vec3::X);
    let y_dir = rot(Vec3::Y);
    let z_dir = rot(Vec3::Z);
    let frame = Frame::new(origin, z_dir, x_dir).unwrap();
    let turned_body = made::block(&frame, [mm(20.0); 3], &doc).unwrap().body;
    let to_world = |lx: f64, ly: f64, lz: f64| origin + x_dir * lx + y_dir * ly + z_dir * lz;

    for radii in [
        [1.0, 2.0, 3.0],
        [3.0, 3.0, 1.0],
        [1.0, 1.0, 4.0],
        [1.0, 1.0, 6.0],
    ] {
        let mids = [
            to_world(10.0, 20.0, 20.0),
            to_world(20.0, 10.0, 20.0),
            to_world(20.0, 20.0, 10.0),
        ];
        let asks: Vec<BlendAsk> = mids
            .iter()
            .zip(radii)
            .map(|(&q, r)| BlendAsk {
                edges: vec![edge_at(&turned_body, q)],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .collect();
        let mut b_gen = Budget::unlimited();
        let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
            blend_with_general_hole(&turned_body, &asks, &setback_opts, cx)
        })
        .unwrap_or_else(|e| panic!("double-turned {radii:?} failed: {e}"));

        let mut b_chk = Budget::unlimited();
        let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
            scx_check::check(&gen_blended.done.body, cx, Scope::Full)
        })
        .unwrap();
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "double-turned {radii:?} Scope::Full faults: {:?}",
            report.list
        );
        assert_eq!(gen_blended.fills().len(), 1);
        assert_eq!(gen_blended.fills()[0].faces.len(), 6);

        let vol = volume(
            &gen_blended.done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        let mut key = [
            (radii[0] * 10.0) as i32,
            (radii[1] * 10.0) as i32,
            (radii[2] * 10.0) as i32,
        ];
        key.sort_unstable();
        let ref_v = ref_vols[&key];
        assert!(
            (vol - ref_v).abs() < 1.0e-2,
            "double-turned volume mismatch on {radii:?}: {vol} vs {ref_v}"
        );
    }
    eprintln!("[Option B turned] all 4 double-turned + translated cases matched volumes & passed!");
}

#[test]
fn option_b_150_deg_wedge_1_1_4() {
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{Region, Segment, Span};

    let stop = Stop::new();
    let doc = Document::default();
    // 150-degree interior corner at (0, 0) in XY: edges along +X (0 deg) and 150 deg.
    let (s30, c30) = fmath::sin_cos(30.0_f64.to_radians());
    let p0 = Point2::new(0.0, 0.0);
    let p1 = Point2::new(25.0, 0.0);
    let p2 = Point2::new(25.0, 25.0);
    let p3 = Point2::new(-25.0, 25.0);
    let p4 = Point2::new(-25.0 * c30, 25.0 * s30);
    let segs = vec![
        Segment::line(p0, p1),
        Segment::line(p1, p2),
        Segment::line(p2, p3),
        Segment::line(p3, p4),
        Segment::line(p4, p0),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let wedge = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body;

    // Corner at (0, 0, 20): two top edges (r=1, r=1) and vertical edge (r=4).
    let asks = vec![
        BlendAsk {
            edges: vec![edge_at(&wedge, pt(12.5, 0.0, 20.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&wedge, pt(-12.5 * c30, 12.5 * s30, 20.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&wedge, pt(0.0, 0.0, 10.0))],
            size: Size::Radius(mm(4.0)),
            section: Section::Circle,
        },
    ];
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let mut b_gen = Budget::unlimited();
    let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&wedge, &asks, &setback_opts, cx)
    })
    .unwrap();
    let mut b_chk = Budget::unlimited();
    let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(&gen_blended.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "150-deg wedge (1,1,4) Scope::Full faults: {:?}",
        report.list
    );
    assert_eq!(gen_blended.fills().len(), 1);
    assert_eq!(gen_blended.fills()[0].faces.len(), 6);
    eprintln!("[Option B 150-deg wedge (1,1,4)] built + proved bulge + Scope::Full faults=0!");
}

#[test]
fn option_b_concave_pocket_and_mixed_sign() {
    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    // 1. Inner concave pocket corner at (8, 8, 8): [0, 20]^3 minus [8, 22]^3.
    let big = box_20();
    let cut_frame = Frame::new(pt(8.0, 8.0, 8.0), Vec3::Z, Vec3::X).unwrap();
    let cutout = made::block(&cut_frame, [mm(14.0); 3], &doc).unwrap().body;
    let mut b_bool = Budget::unlimited();
    let pocket = PlainCx::metered(&mut b_bool, &doc, &stop, |cx| {
        scx_boolean::boolean(&big, &cutout, scx_boolean::BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;

    let concave_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(14.0, 8.0, 8.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(8.0, 14.0, 8.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(8.0, 8.0, 14.0))],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        },
    ];
    let mut b_gen = Budget::unlimited();
    let concave_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&pocket, &concave_asks, &setback_opts, cx)
    })
    .unwrap();
    let mut b_chk = Budget::unlimited();
    let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(&concave_blended.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "concave pocket (1,2,3) Scope::Full faults: {:?}",
        report.list
    );
    assert_eq!(concave_blended.fills().len(), 1);
    assert_eq!(concave_blended.fills()[0].faces.len(), 6);
    eprintln!("[Option B concave pocket (1,2,3)] built + proved bulge + Scope::Full faults=0!");

    // 2. Mixed-sign corner on the same L-pocket at (8, 8, 20): vertical edge is concave,
    //    the two top edges along x=8 and y=8 are convex -> `bulge_away_from == None` so the
    //    bulge check is bypassed and only no-fold applies.
    let mixed_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(8.0, 8.0, 14.0))],
            size: Size::Radius(mm(1.5)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(8.0, 14.0, 20.0))],
            size: Size::Radius(mm(1.5)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(14.0, 8.0, 20.0))],
            size: Size::Radius(mm(1.5)),
            section: Section::Circle,
        },
    ];
    let mut b_pl = Budget::unlimited();
    let pl = plan(
        &pocket,
        &mixed_asks,
        doc.resolution().approx(),
        &mut b_pl,
        &stop,
    )
    .unwrap();
    if let Some(corner) = pl.corners().iter().find(|c| {
        pocket
            .vertex(c.vertex())
            .is_some_and(|v| (v.point() - pt(8.0, 8.0, 20.0)).length() < 1.0e-6)
    }) {
        let hole = setback_hole(
            &pocket,
            &pl,
            &mixed_asks,
            corner,
            &setback_opts,
            &mut b_pl,
            &stop,
        )
        .unwrap();
        let input = GeneralHoleInput::from_setback_hole(&pocket, &hole).unwrap();
        assert!(
            input.bulge_away_from.is_none(),
            "mixed-sign corner must set bulge_away_from = None"
        );
    }
}

#[test]
fn option_b_hollow_refusal_located_and_budget_stop() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, ParamAxis};

    let stop = Stop::new();
    let (body, _, _, input) = box_corner_hole([2.0, 2.0, 2.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let mut budget = Budget::new(500_000);
    let built = build_sheet(
        &input,
        &eval,
        Document::with_resolution(body.resolution()),
        &mut budget,
        &stop,
    )
    .unwrap();
    let e_away = input.bulge_away_from.unwrap();

    // Deliberately push the interior control points of every sector inward along `e_away` by
    // 0.5 mm to create a pronounced hollow dent, while keeping the outer boundaries fixed.
    let mut dented_surfaces = Vec::with_capacity(built.surfaces.len());
    for s in &built.surfaces {
        let p = s.degree(ParamAxis::U);
        let q = s.degree(ParamAxis::V);
        let rows = p + 1;
        let cols = q + 1;
        let wp = s.weighted_points().unwrap();
        let ws = s.weights().unwrap();
        let mut new_wp = Vec::with_capacity(rows * cols);
        let mut new_ws = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                let mut h = *wp.get(i, j).unwrap();
                let w = *ws.get(i, j).unwrap();
                if i <= 3 && j <= 3 {
                    let fade = (1.0 - (i as f64) / 4.0) * (1.0 - (j as f64) / 4.0);
                    let shift = 0.5 * fade * w;
                    h[0] += shift * e_away.as_vec().x;
                    h[1] += shift * e_away.as_vec().y;
                    h[2] += shift * e_away.as_vec().z;
                }
                new_wp.push(h);
                new_ws.push(w);
            }
        }
        let ku = KnotVector::new(p, s.knots(ParamAxis::U).to_vec()).unwrap();
        let kv = KnotVector::new(q, s.knots(ParamAxis::V).to_vec()).unwrap();
        dented_surfaces.push(
            NurbsSurface::from_homogeneous(
                ku,
                kv,
                Net::new(rows, cols, new_wp).unwrap(),
                Net::new(rows, cols, new_ws).unwrap(),
            )
            .unwrap(),
        );
    }

    let mut b_dent = Budget::new(200_000);
    let cert = crate::general_hole::certify::certify_sheet_bulge(
        &dented_surfaces,
        e_away,
        input.tolerance.mm(),
        &mut b_dent,
        &stop,
    )
    .unwrap();
    assert!(
        !cert.proved && cert.max_hollow_depth >= input.tolerance.mm(),
        "deliberately dented sheet must be refuted as hollow: {cert:?}"
    );
    assert!(
        cert.worst_at.x.is_finite() && cert.worst_at.y.is_finite() && cert.worst_at.z.is_finite()
    );

    // Check HollowCorner error formatting & Located implementation.
    let err = GeneralHoleError::HollowCorner {
        vertex: input.vertex,
        radii: input.radii.clone(),
        depth: cert.max_hollow_depth,
        tolerance: input.tolerance.mm(),
        at: cert.worst_at,
    };
    assert_eq!(err.kind(), scx_base::error::ErrorKind::Refused);
    assert_eq!(err.name(), "general_hole_hollow_corner");
    let msg = format!("{err}");
    assert!(msg.contains("hollow") && !msg.contains("VertexId("));
    let loci = err.loci();
    assert_eq!(loci.len(), 2, "expected [Vertex, Point] loci: {loci:?}");
    assert!(matches!(loci[1], Locus::Point(_)));

    // Check Budget enforcement on certify_sheet_bulge.
    let mut tiny_budget = Budget::new(2);
    let b_err = crate::general_hole::certify::certify_sheet_bulge(
        &built.surfaces,
        e_away,
        input.tolerance.mm(),
        &mut tiny_budget,
        &stop,
    )
    .unwrap_err();
    assert!(matches!(b_err, GeneralHoleError::Exhausted(_)));

    // Check Stop cancellation enforcement on certify_sheet_bulge.
    let cancelled = Stop::new();
    cancelled.set();
    let mut b_cancel = Budget::new(100_000);
    let s_err = crate::general_hole::certify::certify_sheet_bulge(
        &built.surfaces,
        e_away,
        input.tolerance.mm(),
        &mut b_cancel,
        &cancelled,
    )
    .unwrap_err();
    assert_eq!(s_err, GeneralHoleError::Stopped);
}
