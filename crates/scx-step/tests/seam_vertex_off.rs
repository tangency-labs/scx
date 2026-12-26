// Written for solidcorex. Apache-2.0.
//! A closed face whose seam vertex stands off the seam by more than the zone but within the
//! file's stated accuracy (PF4226): a rod, a frustum, a rod cut by an inclined plane, and a
//! tube in two closed B-spline halves, each side bounded by rims and the seam's ruling, a rim's
//! vertex a hair round from the ruling in a file of 0.01 mm. That rim then runs the hair past
//! the seam in the side's uv while the seam edge's uses end on it, and the face covered the
//! hair twice (`FaceWraps`); the pin reads each whole. The seam edge's uses are tilted onto the
//! rim's ends, their gap (the vertex's standoff) recorded. The files are written here, entity
//! by entity, in the shapes SolidCraft's Stealthchanger parts and spring have (cylinders 21 nm
//! and 3.2 um off, a cone 0.75 um off, a spline tube 0.13 to 0.4 um off). A sphere's band
//! and a torus (whose size across the seam is not affine along it) certify the tilt's gap
//! inside; past the accuracy the tilt is kept with the raise reported, as the pin raises its
//! edge (PF4265); a rim that only ends past the seam (the check reads each use
//! from its start) imports as written, as on main.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, settle};
use scx_mass::{MassError, MassUnsupported, RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_p21::parse;
use scx_step::{BuildError, Built, Note, ReadOptions, SolidOrSheet, build, read};

const R: f64 = 3.2;
const H: f64 = 10.0;

/// The side's kind.
#[derive(Clone, Copy, Debug)]
enum Side {
    /// A cylinder, its top rim a circle.
    Rod,
    /// A cone of half-angle 10 degrees widening upwards, its top rim a circle.
    Frustum,
    /// A cylinder cut at the top by a plane tilted 20 degrees about `y`, its top rim an
    /// ellipse.
    Tilted,
}

fn real(x: f64) -> String {
    format!("{x:.17E}")
}

fn p3(p: [f64; 3]) -> String {
    format!("({},{},{})", real(p[0]), real(p[1]), real(p[2]))
}

/// The top rim's radius about the axis.
fn top_radius(side: Side) -> f64 {
    match side {
        Side::Rod | Side::Tilted => R,
        Side::Frustum => R + H * 10f64.to_radians().tan(),
    }
}

/// The file: the side, the top rim's vertex `off` mm round from the seam's ruling, in a file
/// of `uncertainty` mm.
fn file(side: Side, off: f64, uncertainty: f64) -> String {
    let rt = top_radius(side);
    let d = off / rt;
    let th = 20f64.to_radians();
    let (surface, top_n, top_x, rim) = match side {
        Side::Rod => (
            format!("CYLINDRICAL_SURFACE('',#4,{})", real(R)),
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            format!("CIRCLE('',#7,{})", real(rt)),
        ),
        Side::Frustum => (
            format!(
                "CONICAL_SURFACE('',#4,{},{})",
                real(R),
                real(10f64.to_radians())
            ),
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            format!("CIRCLE('',#7,{})", real(rt)),
        ),
        Side::Tilted => (
            format!("CYLINDRICAL_SURFACE('',#4,{})", real(R)),
            [th.sin(), 0.0, th.cos()],
            [th.cos(), 0.0, -th.sin()],
            format!("ELLIPSE('',#7,{},{})", real(R / th.cos()), real(R)),
        ),
    };
    // The top rim's point at angle `a` about the axis.
    let top = |a: f64| match side {
        Side::Tilted => [R * a.cos(), R * a.sin(), H - R * a.cos() * th.tan()],
        _ => [rt * a.cos(), rt * a.sin(), H],
    };
    let (s0, v1) = (top(0.0), top(d));
    let l = ((s0[0] - R).powi(2) + s0[1].powi(2) + s0[2].powi(2)).sqrt();
    let ld = [(s0[0] - R) / l, s0[1] / l, s0[2] / l];
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('t','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5={surface};
#6=CARTESIAN_POINT('',(0.,0.,{h}));
#7=AXIS2_PLACEMENT_3D('',#6,#40,#41);
#8=PLANE('',#7);
#9=PLANE('',#4);
#10=CIRCLE('',#4,{r});
#11={rim};
#12=CARTESIAN_POINT('',({r},0.,0.));
#13=CARTESIAN_POINT('',{v1});
#14=VERTEX_POINT('',#12);
#15=VERTEX_POINT('',#13);
#16=VECTOR('',#42,1.);
#17=LINE('',#12,#16);
#18=EDGE_CURVE('',#14,#14,#10,.T.);
#19=EDGE_CURVE('',#15,#15,#11,.T.);
#20=EDGE_CURVE('',#14,#15,#17,.T.);
#21=ORIENTED_EDGE('',*,*,#18,.T.);
#22=ORIENTED_EDGE('',*,*,#20,.T.);
#23=ORIENTED_EDGE('',*,*,#19,.F.);
#24=ORIENTED_EDGE('',*,*,#20,.F.);
#25=EDGE_LOOP('',(#21,#22,#23,#24));
#26=FACE_OUTER_BOUND('',#25,.T.);
#27=ADVANCED_FACE('',(#26),#5,.T.);
#28=ORIENTED_EDGE('',*,*,#19,.T.);
#29=EDGE_LOOP('',(#28));
#30=FACE_OUTER_BOUND('',#29,.T.);
#31=ADVANCED_FACE('',(#30),#8,.T.);
#32=ORIENTED_EDGE('',*,*,#18,.F.);
#33=EDGE_LOOP('',(#32));
#34=FACE_OUTER_BOUND('',#33,.T.);
#35=ADVANCED_FACE('',(#34),#9,.F.);
#36=CLOSED_SHELL('',(#27,#31,#35));
#37=MANIFOLD_SOLID_BREP('Body1',#36);
#38=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#37),#70);
#40=DIRECTION('',{tn});
#41=DIRECTION('',{tx});
#42=DIRECTION('',{ld});
#70=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#71))GLOBAL_UNIT_ASSIGNED_CONTEXT((#72,#73))REPRESENTATION_CONTEXT('',''));
#71=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({unc}),#72,'','');
#72=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#73=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
ENDSEC;
END-ISO-10303-21;
",
        h = real(H),
        r = real(R),
        v1 = p3(v1),
        tn = p3(top_n),
        tx = p3(top_x),
        ld = p3(ld),
        unc = real(uncertainty),
    )
}

/// The file's one body, built in the default document under `proofs`, with whether a
/// `SolidFacesOut` decision was noted on it.
fn built_under(text: &str, proofs: Proofs) -> (Result<Built, BuildError>, bool) {
    let ex = parse(text).unwrap().exchange;
    let r = read(&ex, &ReadOptions::default()).unwrap();
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let stop = Stop::new();
    let mut scratch = Scratch::default();
    let mark = scratch.owed_mark();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut b = build(&ex, &r.bodies[0], &mut cx);
    let decided = b.as_mut().is_ok_and(|b| {
        let warnings = settle(&mut b.body, &mut scratch, mark);
        warnings.iter().any(|w| {
            w.kind
                == WarningKind::Decided {
                    owed: Owed::SolidFacesOut,
                }
        })
    });
    (b, decided)
}

/// The file's one body, built in the default document.
fn try_built(text: &str) -> Result<Built, BuildError> {
    let ex = parse(text).unwrap().exchange;
    let r = read(&ex, &ReadOptions::default()).unwrap();
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    build(&ex, &r.bodies[0], &mut cx)
}

fn vol(b: &Built) -> f64 {
    volume(
        &b.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The closed-form volume: a cylinder's, a frustum's, and the tilted cut's (its plane passes
/// through the axis at `H`, so the wedge it takes off matches the one it adds).
fn true_volume(side: Side) -> f64 {
    match side {
        Side::Rod | Side::Tilted => PI * R * R * H,
        Side::Frustum => {
            let rt = top_radius(side);
            PI * H * (R * R + R * rt + rt * rt) / 3.0
        }
    }
}

/// The tube's radius and each half's height.
const TUBE_R: f64 = 0.25;
const TUBE_H: f64 = 2.0;

/// A straight tube in two halves, each a closed uniform cubic B-spline in `u` (32 spans, its
/// knots at the circle's angles) and a line in `v`, joined at a circle whose vertex stands
/// `off` mm round from both halves' seam rulings, capped by two planes, in a file of
/// `uncertainty` mm: the spring's tube, straightened.
fn tube_file(off: f64, uncertainty: f64) -> String {
    let (r, h, m) = (TUBE_R, TUBE_H, 32usize);
    let th = 2.0 * PI / m as f64;
    // Control points at this radius put the curve through the circle at every knot.
    let rho = r * 6.0 / (4.0 + 2.0 * th.cos());
    let cp: Vec<[f64; 2]> = (0..m + 3)
        .map(|i| {
            let a = (i as f64 - 1.0) * th;
            [rho * a.cos(), rho * a.sin()]
        })
        .collect();
    let knots: Vec<String> = (0..m + 7).map(|k| real((k as f64 - 3.0) * th)).collect();
    let mut ents: Vec<String> = Vec::new();
    let mut e = |s: String| {
        ents.push(s);
        format!("#{}", 100 + ents.len())
    };
    let surf = |e: &mut dyn FnMut(String) -> String, z0: f64, z1: f64| {
        let rows: Vec<String> = cp
            .iter()
            .map(|p| {
                let a = e(format!("CARTESIAN_POINT('',{})", p3([p[0], p[1], z0])));
                let b = e(format!("CARTESIAN_POINT('',{})", p3([p[0], p[1], z1])));
                format!("({a},{b})")
            })
            .collect();
        e(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.T.,.F.,.F.,({}),(2,2),({}),({},{}),.UNSPECIFIED.)",
            rows.join(","),
            vec!["1"; knots.len()].join(","),
            knots.join(","),
            real(z0),
            real(z1)
        ))
    };
    let s0 = surf(&mut e, 0.0, h);
    let s1 = surf(&mut e, h, 2.0 * h);
    let z = e("DIRECTION('',(0.,0.,1.))".into());
    let x = e("DIRECTION('',(1.,0.,0.))".into());
    let mut ax = |zz: f64| {
        let o = e(format!("CARTESIAN_POINT('',{})", p3([0.0, 0.0, zz])));
        e(format!("AXIS2_PLACEMENT_3D('',{o},{z},{x})"))
    };
    let (a0, am, a2) = (ax(0.0), ax(h), ax(2.0 * h));
    let pb = e(format!("PLANE('',{a0})"));
    let pt = e(format!("PLANE('',{a2})"));
    let cb = e(format!("CIRCLE('',{a0},{})", real(r)));
    let cm = e(format!("CIRCLE('',{am},{})", real(r)));
    let ct = e(format!("CIRCLE('',{a2},{})", real(r)));
    let d = off / r;
    let mut vertex = |p: [f64; 3]| {
        let c = e(format!("CARTESIAN_POINT('',{})", p3(p)));
        (c.clone(), e(format!("VERTEX_POINT('',{c})")))
    };
    let (p0, v0) = vertex([r, 0.0, 0.0]);
    let (_, vm) = vertex([r * d.cos(), r * d.sin(), h]);
    let (_, v2) = vertex([r, 0.0, 2.0 * h]);
    let vec = e(format!("VECTOR('',{z},1.)"));
    let l0 = e(format!("LINE('',{p0},{vec})"));
    let p1 = e(format!("CARTESIAN_POINT('',{})", p3([r, 0.0, h])));
    let l1 = e(format!("LINE('',{p1},{vec})"));
    let eb = e(format!("EDGE_CURVE('',{v0},{v0},{cb},.T.)"));
    let em = e(format!("EDGE_CURVE('',{vm},{vm},{cm},.T.)"));
    let et = e(format!("EDGE_CURVE('',{v2},{v2},{ct},.T.)"));
    let e0 = e(format!("EDGE_CURVE('',{v0},{vm},{l0},.T.)"));
    let e1 = e(format!("EDGE_CURVE('',{vm},{v2},{l1},.T.)"));
    let face =
        |e: &mut dyn FnMut(String) -> String, uses: &[(&str, bool)], sf: &str, same: bool| {
            let oes: Vec<String> = uses
                .iter()
                .map(|(edge, s)| {
                    e(format!(
                        "ORIENTED_EDGE('',*,*,{edge},{})",
                        if *s { ".T." } else { ".F." }
                    ))
                })
                .collect();
            let lp = e(format!("EDGE_LOOP('',({}))", oes.join(",")));
            let fb = e(format!("FACE_OUTER_BOUND('',{lp},.T.)"));
            e(format!(
                "ADVANCED_FACE('',({fb}),{sf},{})",
                if same { ".T." } else { ".F." }
            ))
        };
    let f0 = face(
        &mut e,
        &[(&eb, true), (&e0, true), (&em, false), (&e0, false)],
        &s0,
        true,
    );
    let f1 = face(
        &mut e,
        &[(&em, true), (&e1, true), (&et, false), (&e1, false)],
        &s1,
        true,
    );
    let ft = face(&mut e, &[(&et, true)], &pt, true);
    let fb = face(&mut e, &[(&eb, false)], &pb, false);
    let sh = e(format!("CLOSED_SHELL('',({f0},{f1},{ft},{fb}))"));
    let br = e(format!("MANIFOLD_SOLID_BREP('Body1',{sh})"));
    e(format!("ADVANCED_BREP_SHAPE_REPRESENTATION('',({br}),#70)"));
    let data: Vec<String> = ents
        .iter()
        .enumerate()
        .map(|(i, s)| format!("#{}={s};", 101 + i))
        .collect();
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('t','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
{}
#70=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#71))GLOBAL_UNIT_ASSIGNED_CONTEXT((#72,#73))REPRESENTATION_CONTEXT('',''));
#71=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#72,'','');
#72=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#73=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
ENDSEC;
END-ISO-10303-21;
",
        data.join("\n"),
        real(uncertainty),
    )
}

/// The zone: a standoff within it needs no move.
const ZONE: f64 = 1e-5;

/// Built whole and Full-clean, its volume `truth` within 1e-6 of it, with each of `seams` (a
/// seam edge's entity, on the face's entity) moved onto its rim at both uses and its recorded
/// gap the vertex's standoff (the chord of the hair, certified with no more than the zone's
/// slack).
#[track_caller]
fn imports_with_the_standoff_recorded(
    text: &str,
    faces: usize,
    truth: f64,
    seams: &[(u64, u64)],
    off: f64,
) {
    let b = try_built(text).unwrap_or_else(|e| panic!("{off}: {e} ({})", e.name()));
    assert_eq!(b.kind, SolidOrSheet::Solid);
    assert_eq!(b.body.faces().len(), faces);
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    let v = vol(&b);
    assert!((v - truth).abs() <= 1e-6 * truth, "{v} vs {truth}");
    let mut moved: Vec<(u64, u64)> = Vec::new();
    for n in &b.notes {
        if let Note::OntoSeam { face, edge, bound } = n {
            moved.push((*face, *edge));
            let bound = bound.expect("a gap past the zone is recorded");
            assert!(bound >= off && bound <= off + ZONE, "{bound} for {off}");
        }
    }
    let want: Vec<(u64, u64)> = seams.iter().flat_map(|&s| [s, s]).collect();
    assert_eq!(moved, want);
}

#[track_caller]
fn side_imports(side: Side, off: f64) {
    imports_with_the_standoff_recorded(
        &file(side, off, 0.01),
        3,
        true_volume(side),
        &[(27, 20)],
        off,
    );
}

#[test]
fn a_rod_whose_top_vertex_stands_3_2_um_off_its_seam_imports() {
    side_imports(Side::Rod, 3.2e-3);
}

#[test]
fn a_rod_whose_top_vertex_stands_21_nm_off_its_seam_imports() {
    side_imports(Side::Rod, 2.1e-5);
}

#[test]
fn a_frustum_whose_top_vertex_stands_0_75_um_off_its_seam_imports() {
    side_imports(Side::Frustum, 7.5e-4);
}

#[test]
fn a_rod_cut_by_an_inclined_plane_whose_vertex_stands_3_2_um_off_its_seam_imports() {
    side_imports(Side::Tilted, 3.2e-3);
}

/// The tube's section's area, `1/2` the integral of `x dy - y dx` round its 32 cubic spans
/// (each a degree-5 integrand: three-point Gauss is exact).
fn tube_area() -> f64 {
    let (r, m) = (TUBE_R, 32usize);
    let th = 2.0 * PI / m as f64;
    let rho = r * 6.0 / (4.0 + 2.0 * th.cos());
    let p = |i: usize| {
        let a = i as f64 * th;
        [rho * a.cos(), rho * a.sin()]
    };
    let g = [
        (-(0.6f64).sqrt(), 5.0 / 9.0),
        (0.0, 8.0 / 9.0),
        ((0.6f64).sqrt(), 5.0 / 9.0),
    ];
    let mut area = 0.0;
    for j in 0..m {
        for &(x, w) in &g {
            let t = 0.5 * (x + 1.0);
            let b = [
                (1.0 - t).powi(3) / 6.0,
                (3.0 * t.powi(3) - 6.0 * t * t + 4.0) / 6.0,
                (-3.0 * t.powi(3) + 3.0 * t * t + 3.0 * t + 1.0) / 6.0,
                t.powi(3) / 6.0,
            ];
            let db = [
                -0.5 * (1.0 - t).powi(2),
                1.5 * t * t - 2.0 * t,
                -1.5 * t * t + t + 0.5,
                0.5 * t * t,
            ];
            let (mut q, mut dq) = ([0.0; 2], [0.0; 2]);
            for k in 0..4 {
                let c = p(j + k);
                for c_i in 0..2 {
                    q[c_i] += b[k] * c[c_i];
                    dq[c_i] += db[k] * c[c_i];
                }
            }
            area += 0.5 * w * 0.5 * (q[0] * dq[1] - q[1] * dq[0]);
        }
    }
    area
}

#[test]
fn a_spline_tube_whose_joint_vertex_stands_0_13_to_0_4_um_off_its_seams_imports() {
    let truth = tube_area() * 2.0 * TUBE_H;
    // The joint vertex round one way: the circle starts past the lower half's seam (its top
    // rim, read from there) and only ends past the upper half's, which imports as written.
    // The other way, the upper half's.
    for (off, seam) in [
        (1.3e-4, (277, 269)),
        (4e-4, (277, 269)),
        (-4e-4, (284, 270)),
    ] {
        imports_with_the_standoff_recorded(&tube_file(off, 0.01), 4, truth, &[seam], off.abs());
    }
}

/// Within the zone the face already covers its hair once (no move, as on main); a rim that
/// only ends past the seam imports as written.
#[test]
fn a_seam_vertex_within_the_zone_or_only_ending_past_it_stays() {
    let b = try_built(&file(Side::Rod, 3.2e-6, 0.01)).unwrap();
    assert!(!b.notes.iter().any(|n| matches!(n, Note::OntoSeam { .. })));
    // Round the other way, the top rim only ends past the seam: as written, as on main.
    let b = try_built(&file(Side::Rod, -3.2e-3, 0.01)).unwrap();
    assert!(!b.notes.iter().any(|n| matches!(n, Note::OntoSeam { .. })));
    assert!(b.findings.list.is_empty() && b.raised.is_empty());
}

/// Past the file's stated accuracy the tilt is kept as the pin keeps its clamped rim (PF4265):
/// the pin raises the edge's tolerance to cover the gap, with a warning. Built whole and
/// Full-clean, the volume the closed form's, each tilted use's certified gap the standoff's
/// chord (within the zone's slack) and reported as a raise from the file's 0.01 mm. A rod
/// 0.02, 0.5 and 0.7 mm off, a tube 0.02 mm off (the pin builds each; past 2/3 mm its 1 mm
/// cap, SMLib's, sends the 0.7 mm rod by another route, not ported: ruling 12-05).
#[test]
fn a_seam_vertex_past_the_accuracy_imports_with_the_raise_reported() {
    for (text, faces, truth, seam, off) in [
        (
            file(Side::Rod, 2e-2, 0.01),
            3,
            true_volume(Side::Rod),
            20,
            2e-2,
        ),
        (
            file(Side::Rod, 0.5, 0.01),
            3,
            true_volume(Side::Rod),
            20,
            0.5,
        ),
        (
            file(Side::Rod, 0.7, 0.01),
            3,
            true_volume(Side::Rod),
            20,
            0.7,
        ),
        (
            tube_file(2e-2, 0.01),
            4,
            tube_area() * 2.0 * TUBE_H,
            269,
            2e-2,
        ),
    ] {
        let b = try_built(&text).unwrap_or_else(|e| panic!("{off}: {e} ({})", e.name()));
        assert_eq!(b.kind, SolidOrSheet::Solid);
        assert_eq!(b.body.faces().len(), faces);
        assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
        assert!(
            b.findings.undecided.is_empty(),
            "{:?}",
            b.findings.undecided
        );
        let v = vol(&b);
        assert!((v - truth).abs() <= 1e-6 * truth, "{v} vs {truth}");
        let moved: Vec<(u64, f64)> = b
            .notes
            .iter()
            .filter_map(|n| match n {
                Note::OntoSeam { edge, bound, .. } => Some((*edge, bound.expect("recorded"))),
                _ => None,
            })
            .collect();
        assert_eq!(moved.len(), 2, "{off}: {moved:?}");
        for &(edge, bound) in &moved {
            assert_eq!(edge, seam);
            // The chord of the standoff's arc, certified with no more than the zone's slack.
            assert!(
                bound >= 0.99 * off && bound <= off + ZONE,
                "{bound} for {off}"
            );
            assert!(
                b.raised
                    .iter()
                    .any(|r| r.entity == edge && r.before == 0.01 && r.after == bound),
                "{off}: {:?}",
                b.raised
            );
        }
    }
}

/// A closed band on a doubly curved surface whose size across the closed direction is not
/// affine along the seam (the reviewer's case, PF4226 fix round).
#[derive(Clone, Copy, Debug)]
enum Band {
    /// A sphere of radius [`R`] between latitudes -72 and +72 degrees, its seam a meridian.
    Sphere,
    /// A torus of radii [`TORUS_R`] and [`TORUS_A`] in two halves, outer and inner, joined at
    /// their top and bottom circles, each half's seam a minor circle's arc.
    Torus,
}

const TORUS_R: f64 = 2.0;
const TORUS_A: f64 = 1.5;

/// The band's file: its top rim's vertex `off` mm round from the seam, in a file of
/// `uncertainty` mm.
fn band_file(band: Band, off: f64, uncertainty: f64) -> String {
    let mut ents: Vec<String> = Vec::new();
    let mut e = |s: String| {
        ents.push(s);
        format!("#{}", 100 + ents.len())
    };
    let z = e("DIRECTION('',(0.,0.,1.))".into());
    let x = e("DIRECTION('',(1.,0.,0.))".into());
    let my = e("DIRECTION('',(0.,-1.,0.))".into());
    let ax = |e: &mut dyn FnMut(String) -> String, o: [f64; 3], n: &str| {
        let c = e(format!("CARTESIAN_POINT('',{})", p3(o)));
        e(format!("AXIS2_PLACEMENT_3D('',{c},{n},{x})"))
    };
    let vertex = |e: &mut dyn FnMut(String) -> String, p: [f64; 3]| {
        let c = e(format!("CARTESIAN_POINT('',{})", p3(p)));
        e(format!("VERTEX_POINT('',{c})"))
    };
    // (rim radius, rim height) and the surface.
    let (rr, zt) = match band {
        Band::Sphere => {
            let lat = 72f64.to_radians();
            (R * lat.cos(), R * lat.sin())
        }
        Band::Torus => (TORUS_R, TORUS_A),
    };
    let a0 = ax(&mut e, [0.0, 0.0, 0.0], &z);
    let surf = match band {
        Band::Sphere => e(format!("SPHERICAL_SURFACE('',{a0},{})", real(R))),
        Band::Torus => e(format!(
            "TOROIDAL_SURFACE('',{a0},{},{})",
            real(TORUS_R),
            real(TORUS_A)
        )),
    };
    let ab = ax(&mut e, [0.0, 0.0, -zt], &z);
    let at = ax(&mut e, [0.0, 0.0, zt], &z);
    let pb = e(format!("PLANE('',{ab})"));
    let pt = e(format!("PLANE('',{at})"));
    let cb = e(format!("CIRCLE('',{ab},{})", real(rr)));
    let ct = e(format!("CIRCLE('',{at},{})", real(rr)));
    // The seam's circle, in the xz plane: a meridian, or the minor circle at `u = 0`.
    let (mo, mr) = match band {
        Band::Sphere => ([0.0, 0.0, 0.0], R),
        Band::Torus => ([TORUS_R, 0.0, 0.0], TORUS_A),
    };
    let am = ax(&mut e, mo, &my);
    let cm = e(format!("CIRCLE('',{am},{})", real(mr)));
    let d = off / rr;
    let vb = vertex(&mut e, [rr, 0.0, -zt]);
    let vt = vertex(&mut e, [rr * d.cos(), rr * d.sin(), zt]);
    let eb = e(format!("EDGE_CURVE('',{vb},{vb},{cb},.T.)"));
    let et = e(format!("EDGE_CURVE('',{vt},{vt},{ct},.T.)"));
    // Up the outside, and down the inside (the torus's inner half).
    let s_out = e(format!("EDGE_CURVE('',{vb},{vt},{cm},.T.)"));
    let s_in = e(format!("EDGE_CURVE('',{vt},{vb},{cm},.T.)"));
    let face =
        |e: &mut dyn FnMut(String) -> String, uses: &[(&str, bool)], sf: &str, same: bool| {
            let oes: Vec<String> = uses
                .iter()
                .map(|(edge, s)| {
                    e(format!(
                        "ORIENTED_EDGE('',*,*,{edge},{})",
                        if *s { ".T." } else { ".F." }
                    ))
                })
                .collect();
            let lp = e(format!("EDGE_LOOP('',({}))", oes.join(",")));
            let fb = e(format!("FACE_OUTER_BOUND('',{lp},.T.)"));
            e(format!(
                "ADVANCED_FACE('',({fb}),{sf},{})",
                if same { ".T." } else { ".F." }
            ))
        };
    let mut faces = vec![face(
        &mut e,
        &[(&eb, true), (&s_out, true), (&et, false), (&s_out, false)],
        &surf,
        true,
    )];
    match band {
        Band::Sphere => {
            faces.push(face(&mut e, &[(&et, true)], &pt, true));
            faces.push(face(&mut e, &[(&eb, false)], &pb, false));
        }
        Band::Torus => faces.push(face(
            &mut e,
            &[(&et, true), (&s_in, true), (&eb, false), (&s_in, false)],
            &surf,
            true,
        )),
    }
    let sh = e(format!("CLOSED_SHELL('',({}))", faces.join(",")));
    let br = e(format!("MANIFOLD_SOLID_BREP('Body1',{sh})"));
    e(format!("ADVANCED_BREP_SHAPE_REPRESENTATION('',({br}),#70)"));
    let data: Vec<String> = ents
        .iter()
        .enumerate()
        .map(|(i, s)| format!("#{}={s};", 101 + i))
        .collect();
    format!(
        "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('t','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
{}
#70=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#71))GLOBAL_UNIT_ASSIGNED_CONTEXT((#72,#73))REPRESENTATION_CONTEXT('',''));
#71=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#72,'','');
#72=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#73=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
ENDSEC;
END-ISO-10303-21;
",
        data.join("\n"),
        real(uncertainty),
    )
}

/// The band's closed-form volume: the sphere's slice between its rims, or the whole torus.
fn band_volume(band: Band) -> f64 {
    match band {
        Band::Sphere => {
            let z = R * 72f64.to_radians().sin();
            PI * (2.0 * R * R * z - 2.0 * z.powi(3) / 3.0)
        }
        Band::Torus => 2.0 * PI * PI * TORUS_R * TORUS_A * TORUS_A,
    }
}

/// The band's file, `off` mm off in a file of 0.01 mm, built whole and Full-clean, nothing
/// raised, its volume the closed form's within 1e-6, and the seam edges `tilted` (entities)
/// noted at both uses, each gap certified within [|off|, 0.01]: at least the standoff (the
/// tilt's ends), within the file's accuracy (inside, on these surfaces, it is more).
#[track_caller]
fn band_imports(band: Band, off: f64, tilted: &[u64]) {
    band_imports_upto(band, off, tilted, 0.01);
}

/// As [`band_imports`], but each tilted use's certified gap within [|off|, `upto`]; a gap past
/// the file's 0.01 mm is reported as a raise from 0.01 to that gap (PF4265: the pin raises the
/// edge's tolerance and warns), and only those.
#[track_caller]
fn band_imports_upto(band: Band, off: f64, tilted: &[u64], upto: f64) {
    let b = try_built(&band_file(band, off, 0.01))
        .unwrap_or_else(|e| panic!("{band:?} {off}: {e} ({})", e.name()));
    assert_eq!(b.kind, SolidOrSheet::Solid);
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        b.findings.undecided.is_empty(),
        "{:?}",
        b.findings.undecided
    );
    let (v, truth) = (vol(&b), band_volume(band));
    assert!((v - truth).abs() <= 1e-6 * truth, "{v} vs {truth}");
    let mut moved: Vec<u64> = Vec::new();
    let mut past: Vec<(u64, f64)> = Vec::new();
    for n in &b.notes {
        if let Note::OntoSeam { edge, bound, .. } = n {
            moved.push(*edge);
            let bound = bound.expect("a gap past the zone is recorded");
            assert!(bound >= off.abs() && bound <= upto, "{bound} for {off}");
            if bound > 0.01 {
                past.push((*edge, bound));
            }
        }
    }
    let want: Vec<u64> = tilted.iter().flat_map(|&e| [e, e]).collect();
    assert_eq!(moved, want, "{band:?} {off}");
    let raised: Vec<(u64, f64)> = b
        .raised
        .iter()
        .map(|r| {
            assert_eq!(r.before, 0.01, "{r:?}");
            (r.entity, r.after)
        })
        .collect();
    assert_eq!(raised, past, "{band:?} {off}");
}

/// A sphere's band (PF4226 review): the seam a meridian, the top rim's vertex a hair round
/// from it. Along the meridian the band is widest at the equator, so a tilt whose chord at the
/// rim is the standoff stands further off inside: 3.2 um off, the certified gap is 6.4 um,
/// within the file's 0.01 mm, and the tilt is kept; 9 um off it is 17.9 um, past it, and the
/// tilt is kept with the raise reported (PF4265: the pin raises the edge to 2.835e-2 mm with a
/// warning; main refuses). The other way round the rim only ends past the seam
/// and the band imports as written, unmoved, as on main.
#[test]
fn a_sphere_band_tilts_with_its_certified_gap_recorded_or_raised() {
    band_imports(Band::Sphere, 3.2e-3, &[124]);
    band_imports_upto(Band::Sphere, 9e-3, &[124], 0.02);
    band_imports(Band::Sphere, -3.2e-3, &[]);
    band_imports(Band::Sphere, -9e-3, &[]);
}

/// A torus in an outer and an inner half, both seams minor arcs from the bottom circle's vertex
/// to the top's, a hair round. The top rim starts past the outer half's seam one way and the
/// bottom rim past the inner half's the other way; each such half is tilted, the other left as
/// written. The outer half is widest at its middle: 9 um off its certified gap is 10.4 um,
/// past 0.01 mm, and it is kept with the raise reported (PF4265: the pin raises the edge to
/// 2.839e-2 mm with a warning; main refuses); the inner half narrows inwards and keeps its
/// 9 um tilt (main refuses it).
#[test]
fn a_torus_tilts_the_half_whose_rim_starts_past_its_seam() {
    band_imports(Band::Torus, 3.2e-3, &[124]);
    band_imports(Band::Torus, -3.2e-3, &[125]);
    band_imports_upto(Band::Torus, 9e-3, &[124], 0.02);
    band_imports(Band::Torus, -9e-3, &[125]);
}

/// Row PF4357 (`Owed::SolidFacesOut`): a spline tube whose seam vertex stands 0.7 mm round
/// from its seam, past the tube's 0.25 mm radius. The tilt's gap holds the volume enclosure at
/// zero, so under Prove the sign is undecided and the build refused (row PF4363); the pin keeps
/// the file's sides on its volume estimate (`solid_faces_out`) and builds it. Under Sample the
/// estimate keeps the sides: the tube is built, a solid of the closed form's volume, the
/// decision noted.
#[test]
fn a_tube_whose_seam_gap_holds_its_sign_undecided_keeps_its_sides_under_sample() {
    let truth = tube_area() * 2.0 * TUBE_H;
    let (b, decided) = built_under(&tube_file(0.7, 0.01), Proofs::Sample);
    let b = b.unwrap_or_else(|e| panic!("{e} ({})", e.name()));
    assert_eq!(b.kind, SolidOrSheet::Solid);
    let v = vol(&b);
    assert!((v - truth).abs() <= 1e-6 * truth, "{v} vs {truth}");
    assert!(decided, "the decision is noted");
    let (b, _) = built_under(&tube_file(0.7, 0.01), Proofs::Prove);
    let e = b.expect_err("under Prove an undecided sign refuses the build");
    assert!(
        matches!(
            e,
            BuildError::Mass {
                cause: MassError::Unsupported(MassUnsupported::SignUndecided { .. }),
                ..
            }
        ),
        "{e} ({})",
        e.name()
    );
}

/// `Owed::SolidFacesOut`'s twin: where Prove certifies the sign, the side the Sample arm keeps
/// is the one the sign proves, on the rods, tubes and bands above, and on a rod whose faces
/// are all written inside out (the estimate never turns a shell: its sign does, under both).
#[test]
fn a_shell_kept_by_its_estimate_is_the_side_its_sign_proves() {
    // Every face's sense turned: its sides written consistently, the material outside.
    let inside_out: String = file(Side::Rod, 3.2e-3, 0.01)
        .lines()
        .map(|l| {
            let l = if l.contains("ADVANCED_FACE") {
                l.replace(",.T.);", ",.X.);")
                    .replace(",.F.);", ",.T.);")
                    .replace(",.X.);", ",.F.);")
            } else {
                l.to_string()
            };
            l + "\n"
        })
        .collect();
    for text in [
        file(Side::Rod, 3.2e-3, 0.01),
        file(Side::Rod, 0.5, 0.01),
        file(Side::Frustum, 7.5e-4, 0.01),
        tube_file(2e-2, 0.01),
        band_file(Band::Sphere, 9e-3, 0.01),
        band_file(Band::Torus, 9e-3, 0.01),
        inside_out,
    ] {
        let (prove, marked) = built_under(&text, Proofs::Prove);
        let prove = prove.unwrap();
        assert!(!marked, "Prove decides nothing");
        let (sample, marked) = built_under(&text, Proofs::Sample);
        let sample = sample.unwrap();
        assert!(marked, "the decision is noted");
        let (p, s) = (vol(&prove), vol(&sample));
        assert!(p > 0.0 && (p - s).abs() <= 1e-9 * p, "{p} vs {s}");
    }
}
