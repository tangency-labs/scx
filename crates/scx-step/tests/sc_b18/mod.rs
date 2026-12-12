// Written for solidcorex. Apache-2.0.
//! The STEP text SolidCraft's kernel import tests write (`crates/kernel-solidcore/src/step_in/tests.rs`,
//! PF3018 batch B18), ported as they are: each file is written entity by entity from formulas.
//! The writers keep SolidCraft's names; `det_*` maps to [`scx_num::fmath`].

#![allow(
    dead_code,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::type_complexity
)]

use scx_num::fmath;
use scx_num::vector3d::Vec3;

/// SolidCraft's deterministic maths (`cad_geom::det::DetMath`) as [`scx_num::fmath`].
pub trait DetMath {
    fn det_sin(self) -> f64;
    fn det_cos(self) -> f64;
    fn det_asin(self) -> f64;
    fn det_acos(self) -> f64;
    fn det_hypot(self, other: f64) -> f64;
    fn det_powi(self, n: i32) -> f64;
    fn det_ln(self) -> f64;
}

impl DetMath for f64 {
    fn det_sin(self) -> f64 {
        fmath::sin(self)
    }
    fn det_cos(self) -> f64 {
        fmath::cos(self)
    }
    fn det_asin(self) -> f64 {
        fmath::asin(self)
    }
    fn det_acos(self) -> f64 {
        fmath::acos(self)
    }
    fn det_hypot(self, other: f64) -> f64 {
        fmath::hypot(self, other)
    }
    fn det_powi(self, n: i32) -> f64 {
        fmath::powi(self, n)
    }
    fn det_ln(self) -> f64 {
        fmath::ln(self)
    }
}

/// The washer of SolidCraft's STEP conformance set (`tests/step-conformance/washer.step`).
pub const WASHER: &str = include_str!("../data/washer.step");
/// The placed cylinder of the same set (`tests/step-conformance/cylinder_placed.step`).
pub const CYLINDER_PLACED: &str = include_str!("../data/cylinder_placed.step");

pub const TAIL: &str = "ENDSEC;\nEND-ISO-10303-21;\n";

pub const HEAD: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";

/// The same cylinder, with a cubic seam bowed along its tangent when `bend` is nonzero.
/// This changes only its internal parameter cut; its material remains a radius-5,
/// height-4 cylinder, of volume 100π and area 90π.
pub fn spline_band_step_with_seam(start: f64, bend: f64) -> String {
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, SQRT_2, TAU};
    let (r, h) = (5.0, 4.0);
    let mut out: Vec<String> = Vec::new();
    let mut add = |s: String| {
        out.push(format!("#{}={s};", out.len() + 1));
        out.len()
    };
    let point = |p: [f64; 3]| {
        format!(
            "CARTESIAN_POINT('',({:.16},{:.16},{:.16}))",
            p[0], p[1], p[2]
        )
    };
    // Four quarter arcs from angle `a0` at height `z`: on the circle at the quarters, at the
    // corners of their square between, weighted 1/√2 there.
    let quarters = |a0: f64, z: f64| -> Vec<([f64; 3], f64)> {
        (0..9)
            .map(|k| {
                let a = a0 + f64::from(k) * FRAC_PI_4;
                let (d, w) = if k % 2 == 0 {
                    (r, 1.0)
                } else {
                    (r * SQRT_2, FRAC_1_SQRT_2)
                };
                ([d * a.det_cos(), d * a.det_sin(), z], w)
            })
            .collect()
    };
    let quarter_knots = format!(
        "(0.,{FRAC_PI_2:.16},{:.16},{:.16},{TAU:.16})",
        2.0 * FRAC_PI_2,
        3.0 * FRAC_PI_2
    );
    let knots = format!("(3,2,2,2,3),{quarter_knots}");
    let ids = |v: &[usize]| {
        v.iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    let mut rim = |z: f64| {
        let pts = quarters(0.0, z);
        let p: Vec<usize> = pts.iter().map(|(p, _)| add(point(*p))).collect();
        let w: Vec<String> = pts.iter().map(|(_, w)| format!("{w:.16}")).collect();
        let curve = add(format!(
            "( BOUNDED_CURVE() B_SPLINE_CURVE(2,({}),.UNSPECIFIED.,.T.,.F.) B_SPLINE_CURVE_WITH_KNOTS({knots},.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({})) REPRESENTATION_ITEM('') )",
            ids(&p),
            w.join(",")
        ));
        let v = add(point([r, 0.0, z]));
        let v = add(format!("VERTEX_POINT('',#{v})"));
        (add(format!("EDGE_CURVE('',#{v},#{v},#{curve},.T.)")), v)
    };
    let ((bottom, v0), (top, v1)) = (rim(0.0), rim(h));
    let o = add(point([r, 0.0, 0.0]));
    let d = add("DIRECTION('',(0.,0.,1.))".into());
    let d = add(format!("VECTOR('',#{d},{h:.16})"));
    let line = add(format!("LINE('',#{o},#{d})"));
    let curve = if bend == 0.0 {
        line
    } else {
        let controls: Vec<_> = [
            [r, 0.0, 0.0],
            [r, bend, h / 3.0],
            [r, -bend, 2.0 * h / 3.0],
            [r, 0.0, h],
        ]
        .into_iter()
        .map(|p| add(point(p)))
        .collect();
        add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.)",
            ids(&controls)
        ))
    };
    let seam = add(format!("EDGE_CURVE('',#{v0},#{v1},#{curve},.T.)"));
    let (lo, hi) = (quarters(start, 0.0), quarters(start, h));
    let rows: Vec<String> = lo
        .iter()
        .zip(&hi)
        .map(|((a, _), (b, _))| format!("(#{},#{})", add(point(*a)), add(point(*b))))
        .collect();
    let weights: Vec<String> = lo
        .iter()
        .map(|(_, w)| format!("({w:.16},{w:.16})"))
        .collect();
    let wall = add(format!(
        "( BOUNDED_SURFACE() B_SPLINE_SURFACE(2,1,({}),.UNSPECIFIED.,.T.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),{quarter_knots},(0.,{h:.16}),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE() )",
        rows.join(","),
        weights.join(",")
    ));
    let mut plane = |z: f64| {
        let (o, n, x) = (
            add(point([0.0, 0.0, z])),
            add("DIRECTION('',(0.,0.,1.))".into()),
            add("DIRECTION('',(1.,0.,0.))".into()),
        );
        let a = add(format!("AXIS2_PLACEMENT_3D('',#{o},#{n},#{x})"));
        add(format!("PLANE('',#{a})"))
    };
    let (pb, pt) = (plane(0.0), plane(h));
    let mut face = |uses: &[(usize, bool)], surface: usize, sense: bool| {
        let oes: Vec<usize> = uses
            .iter()
            .map(|(e, o)| {
                add(format!(
                    "ORIENTED_EDGE('',*,*,#{e},{})",
                    if *o { ".T." } else { ".F." }
                ))
            })
            .collect();
        let l = add(format!("EDGE_LOOP('',({}))", ids(&oes)));
        let b = add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        add(format!(
            "ADVANCED_FACE('',(#{b}),#{surface},{})",
            if sense { ".T." } else { ".F." }
        ))
    };
    // Round the bottom counter-clockwise about +z, up the seam, back round the top and down the
    // seam: the wall's normal points out.
    let side = face(
        &[(bottom, true), (seam, true), (top, false), (seam, false)],
        wall,
        true,
    );
    let cap_b = face(&[(bottom, false)], pb, false);
    let cap_t = face(&[(top, true)], pt, true);
    let shell = add(format!("CLOSED_SHELL('',(#{side},#{cap_b},#{cap_t}))"));
    let solid = add(format!("MANIFOLD_SOLID_BREP('Band',#{shell})"));
    add(format!("SHAPE_REPRESENTATION('',(#{solid}),$)"));
    format!("{HEAD}{}\n{TAIL}", out.join("\n"))
}

/// A cylinder of radius 5 and height 4 as a general placement writes one (#18779): its wall an
/// exact rational spline closed round u whose knots start at angle `start`, bounded by the
/// file's own seam (a line at angle 0) and by rims that are rational spline circles starting at
/// their vertex there.
pub fn spline_band_step(start: f64) -> String {
    spline_band_step_with_seam(start, 0.0)
}

/// Entities written one by one, numbered as they come.
#[derive(Default)]
pub struct Entities(Vec<String>);

impl Entities {
    pub fn add(&mut self, e: impl Into<String>) -> usize {
        self.0.push(e.into());
        self.0.len()
    }
    pub fn axis(&mut self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> usize {
        let v = |p: [f64; 3]| format!("({:?},{:?},{:?})", p[0], p[1], p[2]);
        let o = self.add(format!("CARTESIAN_POINT('',{})", v(o)));
        let z = self.add(format!("DIRECTION('',{})", v(z)));
        let x = self.add(format!("DIRECTION('',{})", v(x)));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    pub fn vertex(&mut self, p: [f64; 3]) -> usize {
        let p = self.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p[0], p[1], p[2]
        ));
        self.add(format!("VERTEX_POINT('',#{p})"))
    }
    /// A face of one outer bound of `(edge, orientation)` uses.
    pub fn face(&mut self, uses: &[(usize, bool)], surface: usize) -> usize {
        let oes: Vec<String> = uses
            .iter()
            .map(|&(e, o)| {
                format!(
                    "#{}",
                    self.add(format!(
                        "ORIENTED_EDGE('',*,*,#{e},.{}.)",
                        if o { "T" } else { "F" }
                    ))
                )
            })
            .collect();
        let l = self.add(format!("EDGE_LOOP('',({}))", oes.join(",")));
        let b = self.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        self.add(format!("ADVANCED_FACE('',(#{b}),#{surface},.T.)"))
    }
    /// The file of one closed solid of `faces`, in millimetres.
    pub fn solid(mut self, faces: &[usize]) -> String {
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format!("CLOSED_SHELL('',({}))", list.join(",")));
        let brep = self.add(format!("MANIFOLD_SOLID_BREP('part',#{shell})"));
        let n = self.0.len();
        self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{}))REPRESENTATION_CONTEXT('',''))",
            n + 2,
            n + 3,
            n + 4
        ));
        self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-3),#{},'','')",
            n + 3
        ));
        self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        self.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{brep}),#{})",
            n + 1
        ));
        let body: String = self
            .0
            .iter()
            .enumerate()
            .map(|(i, e)| format!("#{}={e};\n", i + 1))
            .collect();
        format!("{HEAD}{body}{TAIL}")
    }
}

/// The knots without repeats, and how often each came.
pub fn distinct_knots(knots: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let (mut distinct, mut mults): (Vec<f64>, Vec<usize>) = (Vec::new(), Vec::new());
    for &k in knots {
        if distinct.last() == Some(&k) {
            if let Some(m) = mults.last_mut() {
                *m += 1;
            }
        } else {
            distinct.push(k);
            mults.push(1);
        }
    }
    (distinct, mults)
}

pub type P3 = [f64; 3];

/// A spline edge's `B_SPLINE_CURVE_WITH_KNOTS`, its points written first.
pub fn spline_curve(w: &mut Entities, points: &[P3], knots: &[f64]) -> usize {
    let ids: Vec<String> = points
        .iter()
        .map(|p| {
            format!(
                "#{}",
                w.add(format!(
                    "CARTESIAN_POINT('',({:?},{:?},{:?}))",
                    p[0], p[1], p[2]
                ))
            )
        })
        .collect();
    let (distinct, mults) = distinct_knots(knots);
    let list = |v: Vec<String>| v.join(",");
    w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
        ids.join(","),
        list(mults.iter().map(|m| m.to_string()).collect()),
        list(distinct.iter().map(|k| format!("{k:?}")).collect())
    ))
}

/// A tapered tube, radius 4 at z = 0 and 1 at z = 14, its wall one closed cubic B-spline surface
/// (degree 1 up the wall) whose section is the circle of four cubic Bezier quarter arcs (handles
/// `k = 4/3 (sqrt 2 - 1)`), `u` once round from the seam at angle 0. The wall is split in two
/// faces, each with its own copy of the surface: along the ruling `u = 1/2` and along the straight
/// line from the bottom edge at `u = bottom` to the top edge at `u = top` (each modulo 1: a small
/// negative value lies just short of the seam). Two planar caps close it. Every section edge is
/// an exact piece of the wall's bottom or top edge; the near-seam line turns by under a
/// thousandth of the period, so it lies on the wall to the square of that (under 1e-6 mm).
pub fn seam_split_tube_file(bottom: f64, top: f64) -> String {
    use std::f64::consts::FRAC_PI_2;
    let (r0, r1, h) = (4.0_f64, 1.0_f64, 14.0_f64);
    let k = 4.0 / 3.0 * (2.0_f64.sqrt() - 1.0);
    // One period of the unit section, 13 poles, the last the first.
    let mut unit: Vec<[f64; 2]> = vec![[1.0, 0.0]];
    for q in 0..4 {
        let (a, b) = (q as f64 * FRAC_PI_2, (q + 1) as f64 * FRAC_PI_2);
        let (p0, p3) = ([a.det_cos(), a.det_sin()], [b.det_cos(), b.det_sin()]);
        unit.push([p0[0] - k * a.det_sin(), p0[1] + k * a.det_cos()]);
        unit.push([p3[0] + k * b.det_sin(), p3[1] - k * b.det_cos()]);
        unit.push(p3);
    }
    unit[12] = unit[0];
    // de Casteljau: the part of the cubic Bezier `p` over [0, s].
    let split = |p: &[P3], s: f64| -> Vec<P3> {
        let lerp = |a: P3, b: P3| [0, 1, 2].map(|i| a[i] + s * (b[i] - a[i]));
        let (a, b, c) = (lerp(p[0], p[1]), lerp(p[1], p[2]), lerp(p[2], p[3]));
        let (d, e) = (lerp(a, b), lerp(b, c));
        vec![p[0], a, d, lerp(d, e)]
    };
    let reversed = |p: Vec<P3>| -> Vec<P3> { p.into_iter().rev().collect() };
    let mut w = Entities::default();
    // The section at height z, split at u = 1/2 and at `at`: (vertex at 1/2, its point, vertex
    // at `at`, its point, the edge from 1/2 round to `at`, the edge from `at` round to 1/2).
    let section = |w: &mut Entities, r: f64, z: f64, at: f64| {
        let pts: Vec<P3> = unit.iter().map(|p| [r * p[0], r * p[1], z]).collect();
        let (first, last) = (&pts[0..4], &pts[9..13]);
        let (end, upper, lower): (P3, (Vec<P3>, Vec<f64>), (Vec<P3>, Vec<f64>)) = if at < 0.0 {
            let s = 1.0 + 4.0 * at;
            let piece = split(last, s);
            let rest = reversed(split(&reversed(last.to_vec()), 1.0 - s));
            (
                piece[3],
                (
                    [&pts[6..10], &piece[1..]].concat(),
                    vec![
                        0.5,
                        0.5,
                        0.5,
                        0.5,
                        0.75,
                        0.75,
                        0.75,
                        1.0 + at,
                        1.0 + at,
                        1.0 + at,
                        1.0 + at,
                    ],
                ),
                (
                    [&rest[..], &pts[1..7]].concat(),
                    vec![
                        at, at, at, at, 0.0, 0.0, 0.0, 0.25, 0.25, 0.25, 0.5, 0.5, 0.5, 0.5,
                    ],
                ),
            )
        } else if at > 0.0 {
            let s = 4.0 * at;
            let piece = split(first, s);
            let rest = reversed(split(&reversed(first.to_vec()), 1.0 - s));
            (
                piece[3],
                (
                    [&pts[6..13], &piece[1..]].concat(),
                    vec![
                        0.5,
                        0.5,
                        0.5,
                        0.5,
                        0.75,
                        0.75,
                        0.75,
                        1.0,
                        1.0,
                        1.0,
                        1.0 + at,
                        1.0 + at,
                        1.0 + at,
                        1.0 + at,
                    ],
                ),
                (
                    [&rest[..], &pts[4..7]].concat(),
                    vec![at, at, at, at, 0.25, 0.25, 0.25, 0.5, 0.5, 0.5, 0.5],
                ),
            )
        } else {
            (
                pts[0],
                (
                    pts[6..13].to_vec(),
                    vec![0.5, 0.5, 0.5, 0.5, 0.75, 0.75, 0.75, 1.0, 1.0, 1.0, 1.0],
                ),
                (
                    pts[0..7].to_vec(),
                    vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.25, 0.25, 0.5, 0.5, 0.5, 0.5],
                ),
            )
        };
        let (v_half, v_end) = (w.vertex(pts[6]), w.vertex(end));
        let up = spline_curve(w, &upper.0, &upper.1);
        let low = spline_curve(w, &lower.0, &lower.1);
        let e_up = w.add(format!("EDGE_CURVE('',#{v_half},#{v_end},#{up},.T.)"));
        let e_low = w.add(format!("EDGE_CURVE('',#{v_end},#{v_half},#{low},.T.)"));
        (v_half, pts[6], v_end, end, e_up, e_low)
    };
    let (v_bh, b_half, v_bs, b_seam, e_bot_hi, e_bot_lo) = section(&mut w, r0, 0.0, bottom);
    let (v_th, t_half, v_ts, t_seam, e_top_hi, e_top_lo) = section(&mut w, r1, h, top);
    let line = |w: &mut Entities, from: usize, a: P3, to: usize, b: P3| {
        let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let p = w.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            a[0], a[1], a[2]
        ));
        let dir = w.add(format!(
            "DIRECTION('',({:?},{:?},{:?}))",
            d[0] / l,
            d[1] / l,
            d[2] / l
        ));
        let v = w.add(format!("VECTOR('',#{dir},{l:?})"));
        let c = w.add(format!("LINE('',#{p},#{v})"));
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{c},.T.)"))
    };
    let e_half = line(&mut w, v_bh, b_half, v_th, t_half);
    let e_seam = line(&mut w, v_bs, b_seam, v_ts, t_seam);
    let wall = |w: &mut Entities| {
        let rows: Vec<String> = unit
            .iter()
            .map(|p| {
                let a = w.add(format!(
                    "CARTESIAN_POINT('',({:?},{:?},0.0))",
                    r0 * p[0],
                    r0 * p[1]
                ));
                let b = w.add(format!(
                    "CARTESIAN_POINT('',({:?},{:?},{h:?}))",
                    r1 * p[0],
                    r1 * p[1]
                ));
                format!("(#{a},#{b})")
            })
            .collect();
        w.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.T.,.F.,.F.,(4,3,3,3,4),(2,2),(0.0,0.25,0.5,0.75,1.0),(0.0,1.0),.UNSPECIFIED.)",
            rows.join(",")
        ))
    };
    // The wall's normal points out, so both faces use it as it is, their loops counter-clockwise
    // in (u, v).
    let s_lo = wall(&mut w);
    let face_lo = w.face(
        &[
            (e_bot_lo, true),
            (e_half, true),
            (e_top_lo, false),
            (e_seam, false),
        ],
        s_lo,
    );
    let s_hi = wall(&mut w);
    let face_hi = w.face(
        &[
            (e_bot_hi, true),
            (e_seam, true),
            (e_top_hi, false),
            (e_half, false),
        ],
        s_hi,
    );
    let bottom_axis = w.axis([0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let bottom_plane = w.add(format!("PLANE('',#{bottom_axis})"));
    let bottom_cap = w.face(&[(e_bot_hi, false), (e_bot_lo, false)], bottom_plane);
    let top_axis = w.axis([0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top_plane = w.add(format!("PLANE('',#{top_axis})"));
    let top_cap = w.face(&[(e_top_lo, true), (e_top_hi, true)], top_plane);
    // The file states a distance accuracy of 1e-5 mm.
    w.solid(&[face_lo, face_hi, bottom_cap, top_cap])
        .replace("LENGTH_MEASURE(1.E-3)", "LENGTH_MEASURE(1.E-5)")
}

/// The volume of [`seam_split_tube_file`]'s tube: each section is the unit four-arc Bezier circle
/// scaled by r(z); one unit quarter arc from (1, 0) to (0, 1), poles (1, k) and (k, 1), encloses
/// `1/2 + 3k/5 - 3k²/20` with the two radii (Green's theorem on the cubic), so the unit section's
/// area is `A = 2 + 12k/5 - 3k²/5`, and r linear in z from 4 to 1 over 14 gives
/// `V = 14 A (16 + 4 + 1) / 3 = 98 A`.
pub fn seam_split_tube_volume() -> f64 {
    let k = 4.0 / 3.0 * (2.0_f64.sqrt() - 1.0);
    98.0 * (2.0 + 12.0 * k / 5.0 - 3.0 * k * k / 5.0)
}

/// `a x = b` for points, by elimination with the largest pivot of the column.
pub fn solve_points(mut a: Vec<Vec<f64>>, mut b: Vec<P3>) -> Vec<P3> {
    for c in 0..a.len() {
        let p = (c + 1..a.len()).fold(c, |best, r| {
            if a[r][c].abs() > a[best][c].abs() {
                r
            } else {
                best
            }
        });
        a.swap(c, p);
        b.swap(c, p);
        let d = a[c][c];
        a[c].iter_mut().for_each(|x| *x /= d);
        b[c].iter_mut().for_each(|x| *x /= d);
        let (pivot_row, pivot_point) = (a[c].clone(), b[c]);
        for (r, (row, point)) in a.iter_mut().zip(b.iter_mut()).enumerate() {
            if r != c && row[c] != 0.0 {
                let f = row[c];
                row.iter_mut()
                    .zip(&pivot_row)
                    .for_each(|(x, y)| *x -= f * y);
                point
                    .iter_mut()
                    .zip(&pivot_point)
                    .for_each(|(x, y)| *x -= f * y);
            }
        }
    }
    b
}

/// The knots of a clamped cubic spline of `n` control points, its spans equal over `[a, b]`.
pub fn clamped_knots(n: usize, a: f64, b: f64) -> Vec<f64> {
    let spans = n - 3;
    let mut knots = vec![a; 4];
    knots.extend((1..spans).map(|i| a + (b - a) * i as f64 / spans as f64));
    knots.extend([b; 4]);
    knots
}

/// The cubic B-spline basis function `i` of the knots `k` at `t`, the last knot included.
pub fn spline_basis(k: &[f64], i: usize, p: usize, t: f64) -> f64 {
    if p == 0 {
        let last = k[k.len() - 1];
        let inside = (k[i] <= t && t < k[i + 1])
            || (t == last && k[i] < t && t == k[i + 1] && k[i + 1] == last);
        return if inside { 1.0 } else { 0.0 };
    }
    let mut v = 0.0;
    let d = k[i + p] - k[i];
    if d > 0.0 {
        v += (t - k[i]) / d * spline_basis(k, i, p - 1, t);
    }
    let d = k[i + p + 1] - k[i + 1];
    if d > 0.0 {
        v += (k[i + p + 1] - t) / d * spline_basis(k, i + 1, p - 1, t);
    }
    v
}

/// The knots of a uniform periodic cubic of `n` spans: from -3 to `n + 3`, one apart.
pub fn periodic_knots(n: usize) -> Vec<f64> {
    (0..n + 7).map(|i| i as f64 - 3.0).collect()
}

/// The `n + 3` control points (the last three the first three again) of the uniform periodic
/// cubic on [`periodic_knots`] that passes through `through(k)` at each whole parameter `k` of
/// `0..n`.
pub fn periodic_through(n: usize, through: impl Fn(usize) -> P3) -> Vec<P3> {
    let knots = periodic_knots(n);
    let mut basis = vec![vec![0.0; n]; n];
    for (k, row) in basis.iter_mut().enumerate() {
        for j in 0..n + 3 {
            row[j % n] += spline_basis(&knots, j, 3, k as f64);
        }
    }
    let mut points = solve_points(basis, (0..n).map(through).collect());
    points.extend_from_within(0..3);
    points
}

pub fn cross3(a: P3, b: P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The file of a coil spring wire written as one face with two bounds and no seam (#20575, the
/// layout of the extra files there): a tube of radius 0.55 mm round two turns of a helix of radius
/// 7.5 mm about the z axis, one B-spline surface closed round the wire on uniform periodic knots
/// (6 spans round, `spans` along it, through points on a tube `scale` times the wire's radius), a
/// flat cap square to the wire at its start and a flat end at `z = z_cut`. The wire's face is
/// bounded by the cap's circle and the cut, each one closed edge round the wire on its exact tube,
/// and nothing joins the two.
pub fn two_bound_coil_wire_file(pitch: f64, spans: usize, scale: f64, z_cut: f64) -> String {
    use std::f64::consts::TAU;
    const R: f64 = 7.5;
    const TUBE: f64 = 0.55;
    const ROUND: usize = 6;
    const CUT_POINTS: usize = 96;
    let c = pitch / TAU;
    let l = R.det_hypot(c);
    // The tangent, the normal towards the axis and the binormal of the helix at the angle `a`.
    let frame = |a: f64| -> (P3, P3, P3) {
        let t = [-R * a.det_sin() / l, R * a.det_cos() / l, c / l];
        let n = [-a.det_cos(), -a.det_sin(), 0.0];
        (t, n, cross3(t, n))
    };
    let tube = |a: f64, phi: f64, rho: f64| -> P3 {
        let (_, n, b) = frame(a);
        let h = [R * a.det_cos(), R * a.det_sin(), c * a];
        [0, 1, 2].map(|i| h[i] + (n[i] * phi.det_cos() + b[i] * phi.det_sin()) * rho)
    };

    // The surface: round the wire through 6 points of each of its Greville rows along it, then
    // along it through those.
    let nv = spans + 3;
    let kv = clamped_knots(nv, 0.0, 2.0 * TAU);
    let gv: Vec<f64> = (0..nv)
        .map(|i| (kv[i + 1] + kv[i + 2] + kv[i + 3]) / 3.0)
        .collect();
    let av: Vec<Vec<f64>> = gv
        .iter()
        .map(|&t| (0..nv).map(|i| spline_basis(&kv, i, 3, t)).collect())
        .collect();
    let rows: Vec<Vec<P3>> = gv
        .iter()
        .map(|&a| {
            periodic_through(ROUND, |k| {
                tube(a, TAU * k as f64 / ROUND as f64, TUBE * scale)
            })
        })
        .collect();
    let net: Vec<Vec<P3>> = (0..ROUND + 3)
        .map(|k| solve_points(av.clone(), rows.iter().map(|r| r[k]).collect()))
        .collect();

    // The cut: where the tube meets the plane, round the wire, through as many points.
    let cut_at = |phi: f64| tube((z_cut - TUBE * phi.det_sin() * R / l) / c, phi, TUBE);
    let cut = periodic_through(CUT_POINTS, |k| cut_at(TAU * k as f64 / CUT_POINTS as f64));

    let mut w = Entities::default();
    let point = |w: &mut Entities, p: P3| {
        format!(
            "#{}",
            w.add(format!(
                "CARTESIAN_POINT('',({:?},{:?},{:?}))",
                p[0], p[1], p[2]
            ))
        )
    };
    let list = |v: Vec<String>| v.join(",");
    let ones = |n: usize| list(vec!["1".to_string(); n]);
    let knots = |k: &[f64]| list(k.iter().map(|x| format!("{x:?}")).collect());
    let surface_rows: Vec<String> = net
        .iter()
        .map(|row| {
            format!(
                "({})",
                list(row.iter().map(|p| point(&mut w, *p)).collect())
            )
        })
        .collect();
    let (v_knots, v_mults) = distinct_knots(&kv);
    let surface = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.T.,.F.,.F.,({}),({}),({}),({}),.UNSPECIFIED.)",
        list(surface_rows),
        ones(ROUND + 7),
        list(v_mults.iter().map(|m| m.to_string()).collect()),
        knots(&periodic_knots(ROUND)),
        knots(&v_knots)
    ));
    let (t0, n0, _) = frame(0.0);
    let v_ring = w.vertex(tube(0.0, 0.0, TUBE));
    let ring_axis = w.axis(tube(0.0, 0.0, 0.0), t0, n0);
    let ring = w.add(format!("CIRCLE('',#{ring_axis},{TUBE:?})"));
    let e_ring = w.add(format!("EDGE_CURVE('',#{v_ring},#{v_ring},#{ring},.T.)"));
    let cut_ids: Vec<String> = cut.iter().map(|p| point(&mut w, *p)).collect();
    let cut_curve = w.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.T.,.F.,({}),({}),.UNSPECIFIED.)",
        list(cut_ids),
        ones(CUT_POINTS + 7),
        knots(&periodic_knots(CUT_POINTS))
    ));
    let v_cut = w.vertex(cut_at(0.0));
    let e_cut = w.add(format!("EDGE_CURVE('',#{v_cut},#{v_cut},#{cut_curve},.T.)"));
    let bound = |w: &mut Entities, e: usize, forward: bool| {
        let oe = w.add(format!(
            "ORIENTED_EDGE('',*,*,#{e},.{}.)",
            if forward { "T" } else { "F" }
        ));
        let l = w.add(format!("EDGE_LOOP('',(#{oe}))"));
        w.add(format!("FACE_BOUND('',#{l},.T.)"))
    };
    // The surface's normal points out of the wire: round it (u) then along it (v).
    let (start, end) = (bound(&mut w, e_ring, true), bound(&mut w, e_cut, false));
    let wire = w.add(format!(
        "ADVANCED_FACE('',(#{start},#{end}),#{surface},.T.)"
    ));
    let cap_axis = w.axis(tube(0.0, 0.0, 0.0), [-t0[0], -t0[1], -t0[2]], n0);
    let cap_plane = w.add(format!("PLANE('',#{cap_axis})"));
    let cap = w.face(&[(e_ring, false)], cap_plane);
    let end_axis = w.axis([0.0, 0.0, z_cut], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let end_plane = w.add(format!("PLANE('',#{end_axis})"));
    let end_face = w.face(&[(e_cut, true)], end_plane);
    w.solid(&[wire, cap, end_face])
        .replace("LENGTH_MEASURE(1.E-3)", "LENGTH_MEASURE(1.E-5)")
}

/// The control points of the cubic spline on `knots` that passes through `through` at the knots'
/// Greville abscissae (the average of three knots in a row), one per control point.
pub fn spline_through(knots: &[f64], through: impl Fn(f64) -> P3) -> Vec<P3> {
    let n = knots.len() - 4;
    let at: Vec<f64> = (0..n)
        .map(|i| (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0)
        .collect();
    let basis: Vec<Vec<f64>> = at
        .iter()
        .map(|&t| (0..n).map(|i| spline_basis(knots, i, 3, t)).collect())
        .collect();
    let rhs: Vec<P3> = at.iter().map(|&t| through(t)).collect();
    solve_points(basis, rhs)
}

/// The file of a piece of coil spring wire, as a cad system writes one (#20575): a tube of radius
/// 0.55 mm round two turns of a helix of radius 7.5 mm about the z axis, one closed cubic
/// B-spline surface of `spans` spans along it (fitted through points on a tube `scale` times the
/// wire's radius, so a little off its edges when `scale` is not 1), a flat cap square to the wire at
/// its start, and a flat end `z = const` that cuts the wire where its helix angle is `cut`. The
/// edges lie on the wire's exact tube: the seam, the cap's circle and the two pieces of the cut.
pub fn coil_wire_file(pitch: f64, spans: usize, scale: f64, cut: f64) -> String {
    use std::f64::consts::PI;
    const R: f64 = 7.5;
    const TUBE: f64 = 0.55;
    let c = pitch / (2.0 * PI);
    let l = R.det_hypot(c);
    let top = 4.0 * PI;
    // The tangent, the outward normal and the binormal of the helix at the angle `a`.
    let frame = |a: f64| -> (P3, P3, P3) {
        let t = [-R * a.det_sin() / l, R * a.det_cos() / l, c / l];
        let n = [a.det_cos(), a.det_sin(), 0.0];
        (t, n, cross3(t, n))
    };
    // The point at angle `phi` round the wire's centre line at the helix angle `a`, `rho` out.
    let tube = |a: f64, phi: f64, rho: f64| -> P3 {
        let (_, n, b) = frame(a);
        let h = [R * a.det_cos(), R * a.det_sin(), c * a];
        [0, 1, 2].map(|i| h[i] + (n[i] * phi.det_cos() + b[i] * phi.det_sin()) * rho)
    };
    // The cut: the plane through the wire's centre line at the helix angle `cut`, where the
    // wire's tube meets it at helix angle `angle_at(phi)`.
    let cut_z = c * cut;
    let angle_at = |phi: f64| (cut_z + TUBE * phi.det_sin() * R / l) / c;
    // Its pieces run the other way round the wire from `phi`: `t = -phi`.
    let cut_point = |t: f64| tube(angle_at(-t), -t, TUBE);
    let cut_slope = |t: f64| -> P3 {
        let phi = -t;
        let a = angle_at(phi);
        let (tangent, n, b) = frame(a);
        let da = TUBE * phi.det_cos() * R / (l * c);
        let hp = [-R * a.det_sin(), R * a.det_cos(), c];
        let np = [-a.det_sin(), a.det_cos(), 0.0];
        let tp = [-R * a.det_cos() / l, -R * a.det_sin() / l, 0.0];
        let (bc, bd) = (cross3(tp, n), cross3(tangent, np));
        let bp = [0, 1, 2].map(|i| bc[i] + bd[i]);
        [0, 1, 2].map(|i| {
            -(hp[i] * da
                + (n[i] * (-phi.det_sin()) + b[i] * phi.det_cos()) * TUBE
                + (np[i] * phi.det_cos() + bp[i] * phi.det_sin()) * (TUBE * da))
        })
    };
    // A piece of the cut over `t` in `[a, b]`: cubic pieces through its points and slopes.
    let hermite = |a: f64, b: f64, pieces: usize| -> (Vec<P3>, Vec<f64>) {
        let h = (b - a) / pieces as f64;
        let mut points = Vec::new();
        for k in 0..=pieces {
            let t = a + k as f64 * h;
            let (p, d) = (cut_point(t), cut_slope(t));
            let lo = [0, 1, 2].map(|i| p[i] - d[i] * h / 3.0);
            let hi = [0, 1, 2].map(|i| p[i] + d[i] * h / 3.0);
            if k == 0 {
                points.extend([p, hi]);
            } else if k == pieces {
                points.extend([lo, p]);
            } else {
                points.extend([lo, hi]);
            }
        }
        let mut knots = vec![a; 4];
        for k in 1..pieces {
            knots.extend([a + k as f64 * h; 2]);
        }
        knots.extend([b; 4]);
        (points, knots)
    };

    // The surface: fitted through its Greville points on the tube `scale` times the radius, closed
    // by making its last row its first.
    let (nu, nv) = (9, spans + 3);
    let (ku, kv) = (clamped_knots(nu, -PI, PI), clamped_knots(nv, 0.0, top));
    let greville = |k: &[f64], n: usize| -> Vec<f64> {
        (0..n)
            .map(|i| (k[i + 1] + k[i + 2] + k[i + 3]) / 3.0)
            .collect()
    };
    let (gu, gv) = (greville(&ku, nu), greville(&kv, nv));
    let collocation = |k: &[f64], n: usize, at: &[f64]| -> Vec<Vec<f64>> {
        at.iter()
            .map(|&t| (0..n).map(|i| spline_basis(k, i, 3, t)).collect())
            .collect()
    };
    let (au, av) = (collocation(&ku, nu, &gu), collocation(&kv, nv, &gv));
    let mut net: Vec<Vec<P3>> = (0..nu)
        .map(|i| (0..nv).map(|j| tube(gv[j], gu[i], TUBE * scale)).collect())
        .collect();
    for j in 0..nv {
        let column = solve_points(au.clone(), net.iter().map(|row| row[j]).collect());
        for (row, value) in net.iter_mut().zip(column) {
            row[j] = value;
        }
    }
    for row in net.iter_mut() {
        *row = solve_points(av.clone(), row.clone());
    }
    net[nu - 1] = net[0].clone();

    // The edges.
    let mut w = Entities::default();
    let seam_knots = clamped_knots(19, 0.0, cut);
    let seam_points = spline_through(&seam_knots, |t| tube(t, PI, TUBE));
    let (piece_a, piece_b) = (hermite(-PI, -0.5 * PI, 8), hermite(-0.5 * PI, PI, 24));
    let v_seam0 = w.vertex(tube(0.0, PI, TUBE));
    let v_ring = w.vertex(tube(0.0, 0.0, TUBE));
    let v_seam1 = w.vertex(tube(cut, PI, TUBE));
    let v_cut = w.vertex(cut_point(-0.5 * PI));
    let (tangent, _, _) = frame(0.0);
    let ring_axis = w.axis([R, 0.0, 0.0], tangent, [1.0, 0.0, 0.0]);
    let ring = w.add(format!("CIRCLE('',#{ring_axis},{TUBE:?})"));
    let edge = |w: &mut Entities, from: usize, to: usize, curve: usize| {
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{curve},.T.)"))
    };
    let e_a = edge(&mut w, v_seam0, v_ring, ring);
    let e_b = edge(&mut w, v_ring, v_seam0, ring);
    let seam = spline_curve(&mut w, &seam_points, &seam_knots);
    let e_seam = edge(&mut w, v_seam0, v_seam1, seam);
    let curve_a = spline_curve(&mut w, &piece_a.0, &piece_a.1);
    let curve_b = spline_curve(&mut w, &piece_b.0, &piece_b.1);
    let e_c1 = edge(&mut w, v_seam1, v_cut, curve_a);
    let e_c2 = edge(&mut w, v_cut, v_seam1, curve_b);

    // The faces: the wire, the cap and the cut end.
    let rows: Vec<String> = net
        .iter()
        .map(|row| {
            let ids: Vec<String> = row
                .iter()
                .map(|p| {
                    format!(
                        "#{}",
                        w.add(format!(
                            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
                            p[0], p[1], p[2]
                        ))
                    )
                })
                .collect();
            format!("({})", ids.join(","))
        })
        .collect();
    let (u_knots, u_mults) = distinct_knots(&ku);
    let (v_knots, v_mults) = distinct_knots(&kv);
    let join = |v: Vec<String>| v.join(",");
    let surface = w.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.T.,.F.,.F.,({}),({}),({}),({}),.UNSPECIFIED.)",
        rows.join(","),
        join(u_mults.iter().map(|m| m.to_string()).collect()),
        join(v_mults.iter().map(|m| m.to_string()).collect()),
        join(u_knots.iter().map(|k| format!("{k:?}")).collect()),
        join(v_knots.iter().map(|k| format!("{k:?}")).collect())
    ));
    let wire = w.face(
        &[
            (e_a, true),
            (e_b, true),
            (e_seam, true),
            (e_c1, true),
            (e_c2, true),
            (e_seam, false),
        ],
        surface,
    );
    let cap_axis = w.axis(
        [R, 0.0, 0.0],
        [-tangent[0], -tangent[1], -tangent[2]],
        [1.0, 0.0, 0.0],
    );
    let cap_plane = w.add(format!("PLANE('',#{cap_axis})"));
    let cap = w.face(&[(e_b, false), (e_a, false)], cap_plane);
    let end_axis = w.axis([0.0, 0.0, cut_z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let end_plane = w.add(format!("PLANE('',#{end_axis})"));
    let end = w.face(&[(e_c2, false), (e_c1, false)], end_plane);
    // The file states a distance accuracy of 1e-5 mm, as cad systems do.
    w.solid(&[end, wire, cap])
        .replace("LENGTH_MEASURE(1.E-3)", "LENGTH_MEASURE(1.E-5)")
}

/// The volume of the closely wound coil wire of [`coil_wire_file`] (two turns of a tube of radius
/// 0.55 mm round a helix of radius 7.5 mm) below the plane `z = z_end`: the wire's tube integrated
/// over the helix angle, the radius and the angle round the wire, with the wire's own
/// `(R + s cos f) s` measure.
pub fn coil_wire_volume_below(pitch: f64, z_end: f64) -> f64 {
    use std::f64::consts::PI;
    let (radius, tube) = (7.5_f64, 0.55_f64);
    let c = pitch / (2.0 * PI);
    let (nt, ns, nf) = (800_usize, 16_usize, 48_usize);
    let mut sum = 0.0;
    for i in 0..nt {
        let z0 = c * (i as f64 + 0.5) / nt as f64 * 4.0 * PI;
        for j in 0..ns {
            let s = (j as f64 + 0.5) / ns as f64 * tube;
            for k in 0..nf {
                let f = (k as f64 + 0.5) / nf as f64 * 2.0 * PI;
                if z0 + s * f.det_sin() < z_end {
                    sum += (radius + s * f.det_cos()) * s;
                }
            }
        }
    }
    sum * (4.0 * PI / nt as f64) * (tube / ns as f64) * (2.0 * PI / nf as f64)
}

pub fn context(id: u64, unit: &str) -> String {
    format!(
        "#{id}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{}))REPRESENTATION_CONTEXT('',''));\n#{}=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#{},'','');\n#{}={unit};\n#{}=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n",
        id + 1,
        id + 2,
        id + 3,
        id + 1,
        id + 2,
        id + 2,
        id + 3
    )
}

/// A cylinder (radius 2, height 3) whose top is one circle starting at angle 0 and whose bottom is
/// four quarter arcs starting `shift` radians on from it, as a file written to its own rounding
/// has them. The side face winds round its axis, so a seam is added between the two start vertices.
pub fn cylinder_with_bottom_vertices_shifted(shift: f64) -> String {
    let (r, h) = (2.0_f64, 3.0_f64);
    let f = |x: f64| format!("{x:.17E}");
    let mut t = String::from(HEAD);
    t += "#10=CARTESIAN_POINT('',(0.,0.,0.));\n#11=CARTESIAN_POINT('',(0.,0.,3.));\n#12=DIRECTION('',(0.,0.,1.));\n#13=DIRECTION('',(1.,0.,0.));\n";
    t += "#14=AXIS2_PLACEMENT_3D('',#10,#12,#13);\n#15=AXIS2_PLACEMENT_3D('',#11,#12,#13);\n";
    t += &format!(
        "#16=CYLINDRICAL_SURFACE('',#14,{});\n#17=PLANE('',#14);\n#18=PLANE('',#15);\n",
        f(r)
    );
    // The top's one vertex, then the bottom's four.
    t += &format!(
        "#20=CARTESIAN_POINT('',({},0.,{}));\n#21=VERTEX_POINT('',#20);\n",
        f(r),
        f(h)
    );
    t += &format!(
        "#22=CIRCLE('',#15,{});\n#23=EDGE_CURVE('',#21,#21,#22,.T.);\n",
        f(r)
    );
    for k in 0..4 {
        let a = shift + f64::from(k) * std::f64::consts::FRAC_PI_2;
        t += &format!(
            "#{}=CARTESIAN_POINT('',({},{},0.));\n#{}=VERTEX_POINT('',#{});\n",
            30 + k,
            f(r * a.det_cos()),
            f(r * a.det_sin()),
            40 + k,
            30 + k
        );
        t += &format!(
            "#{}=CIRCLE('',#14,{});\n#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
            50 + k,
            f(r),
            60 + k,
            40 + k,
            40 + (k + 1) % 4,
            50 + k
        );
    }
    let bottom = |sense: &str| {
        (0..4)
            .map(|k| format!("#{}=ORIENTED_EDGE('',*,*,#{},{});\n", 70 + k, 60 + k, sense))
            .collect::<String>()
    };
    t += "#80=ORIENTED_EDGE('',*,*,#23,.F.);\n#81=EDGE_LOOP('',(#80));\n#82=FACE_OUTER_BOUND('',#81,.T.);\n";
    t += &bottom(".T.");
    t += "#83=EDGE_LOOP('',(#70,#71,#72,#73));\n#84=FACE_BOUND('',#83,.T.);\n#85=ADVANCED_FACE('',(#82,#84),#16,.T.);\n";
    t += "#86=ORIENTED_EDGE('',*,*,#23,.T.);\n#87=EDGE_LOOP('',(#86));\n#88=FACE_OUTER_BOUND('',#87,.T.);\n#89=ADVANCED_FACE('',(#88),#18,.T.);\n";
    t += "#90=ORIENTED_EDGE('',*,*,#63,.F.);\n#91=ORIENTED_EDGE('',*,*,#62,.F.);\n#92=ORIENTED_EDGE('',*,*,#61,.F.);\n#93=ORIENTED_EDGE('',*,*,#60,.F.);\n";
    t += "#94=EDGE_LOOP('',(#90,#91,#92,#93));\n#95=FACE_OUTER_BOUND('',#94,.T.);\n#96=ADVANCED_FACE('',(#95),#17,.F.);\n";
    t += "#97=CLOSED_SHELL('',(#85,#89,#96));\n#98=MANIFOLD_SOLID_BREP('Cyl',#97);\n#99=SHAPE_REPRESENTATION('',(#98),#100);\n";
    t += &context(100, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    t
}

/// The STEP of [`a_face_across_a_seam_moved_beside_a_knot_is_kept`]: made-up round numbers, the
/// ends of its arcs at `p0` and `p1` (x and y).
pub fn elliptic_patch_across_the_seam(p0: &str, p1: &str) -> String {
    format!(
        r#"ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('synthetic seam-crossing patch'),'2;1');
FILE_NAME('knot-multiplicity','2026-01-01T00:00:00',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));
ENDSEC;
DATA;
#1 = DIRECTION('',(0,0,1));
#2 = DIRECTION('',(1,0,0));
#3 = CARTESIAN_POINT('',(-0.7071067811865477,-0.7071067811865475,-0.0005));
#4 = CARTESIAN_POINT('',(-0.7071067811865477,-0.7071067811865475,0.5005));
#5 = CARTESIAN_POINT('',(-1.4071424945612296,-0.007071067811865284,-0.0005));
#6 = CARTESIAN_POINT('',(-1.4071424945612296,-0.007071067811865284,0.5005));
#7 = CARTESIAN_POINT('',(-0.700035713374682,0.7000357133746822,-0.0005));
#8 = CARTESIAN_POINT('',(-0.700035713374682,0.7000357133746822,0.5005));
#9 = CARTESIAN_POINT('',(0.007071067811865728,1.4071424945612296,-0.0005));
#10 = CARTESIAN_POINT('',(0.007071067811865728,1.4071424945612296,0.5005));
#11 = CARTESIAN_POINT('',(0.7071067811865477,0.7071067811865475,-0.0005));
#12 = CARTESIAN_POINT('',(0.7071067811865477,0.7071067811865475,0.5005));
#13 = CARTESIAN_POINT('',(1.4071424945612296,0.007071067811865284,-0.0005));
#14 = CARTESIAN_POINT('',(1.4071424945612296,0.007071067811865284,0.5005));
#15 = CARTESIAN_POINT('',(0.700035713374682,-0.7000357133746822,-0.0005));
#16 = CARTESIAN_POINT('',(0.700035713374682,-0.7000357133746822,0.5005));
#17 = CARTESIAN_POINT('',(-0.007071067811865728,-1.4071424945612296,-0.0005));
#18 = CARTESIAN_POINT('',(-0.007071067811865728,-1.4071424945612296,0.5005));
#19 = CARTESIAN_POINT('',(-0.7071067811865477,-0.7071067811865475,-0.0005));
#20 = CARTESIAN_POINT('',(-0.7071067811865477,-0.7071067811865475,0.5005));
#21 = ( BOUNDED_SURFACE() B_SPLINE_SURFACE(2,1,((#3,#4),(#5,#6),(#7,#8),(#9,#10),(#11,#12),(#13,#14),(#15,#16),(#17,#18),(#19,#20)),.UNSPECIFIED.,.T.,.F.,.U.) B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.5707963267948966,3.141592653589793,4.71238898038469,6.283185307179586),(-0.0005,0.5005),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.0,1.0),(0.7071067811865476,0.7071067811865476),(1.0,1.0),(0.7071067811865476,0.7071067811865476),(1.0,1.0),(0.7071067811865476,0.7071067811865476),(1.0,1.0),(0.7071067811865476,0.7071067811865476),(1.0,1.0))) REPRESENTATION_ITEM('') SURFACE() );
#22 = CARTESIAN_POINT('',({p0},0));
#23 = VERTEX_POINT('',#22);
#24 = CARTESIAN_POINT('',({p1},0));
#25 = VERTEX_POINT('',#24);
#26 = CARTESIAN_POINT('',({p1},0.5));
#27 = VERTEX_POINT('',#26);
#28 = CARTESIAN_POINT('',({p0},0.5));
#29 = VERTEX_POINT('',#28);
#30 = CARTESIAN_POINT('',(0,0,0));
#31 = DIRECTION('',(-0.7071067811865477,-0.7071067811865475,0.));
#32 = AXIS2_PLACEMENT_3D('',#30,#1,#31);
#33 = ELLIPSE('',#32,1.0,0.99);
#34 = EDGE_CURVE('',#25,#23,#33,.T.);
#35 = CARTESIAN_POINT('',({p1},0));
#36 = DIRECTION('',(0,0,1));
#37 = VECTOR('',#36,1.);
#38 = LINE('',#35,#37);
#39 = EDGE_CURVE('',#25,#27,#38,.T.);
#40 = CARTESIAN_POINT('',(0,0,0.5));
#41 = DIRECTION('',(-0.7071067811865477,-0.7071067811865475,0.));
#42 = AXIS2_PLACEMENT_3D('',#40,#1,#41);
#43 = ELLIPSE('',#42,1.0,0.99);
#44 = EDGE_CURVE('',#27,#29,#43,.T.);
#45 = CARTESIAN_POINT('',({p0},0));
#46 = DIRECTION('',(0,0,1));
#47 = VECTOR('',#46,1.);
#48 = LINE('',#45,#47);
#49 = EDGE_CURVE('',#23,#29,#48,.T.);
#50 = ORIENTED_EDGE('',*,*,#34,.F.);
#51 = ORIENTED_EDGE('',*,*,#39,.T.);
#52 = ORIENTED_EDGE('',*,*,#44,.T.);
#53 = ORIENTED_EDGE('',*,*,#49,.F.);
#54 = EDGE_LOOP('',(#50,#51,#52,#53));
#55 = FACE_OUTER_BOUND('',#54,.T.);
#56 = ADVANCED_FACE('',(#55),#21,.T.);
#57 = OPEN_SHELL('',(#56));
#58 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
#59 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );
#60 = ( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );
#61 = UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00001),#58,'distance_accuracy_value','maximum model space distance');
#62 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#61)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#58,#59,#60)) REPRESENTATION_CONTEXT('Context','3D') );
#63 = SHELL_BASED_SURFACE_MODEL('',(#57));
#64 = CARTESIAN_POINT('',(0,0,0));
#65 = AXIS2_PLACEMENT_3D('',#64,#1,#2);
#66 = ADVANCED_BREP_SHAPE_REPRESENTATION('synthetic',(#63,#65),#62);
ENDSEC;
END-ISO-10303-21;
"#
    )
}

pub fn product(pd: u64, name: &str) -> String {
    format!(
        "#{}=PRODUCT('{name}','{name}','',(#{}));\n#{}=PRODUCT_CONTEXT('',#9,'mechanical');\n#{}=PRODUCT_DEFINITION_FORMATION('','',#{});\n#{pd}=PRODUCT_DEFINITION('design','',#{},#8);\n#{}=PRODUCT_DEFINITION_SHAPE('','',#{pd});\n",
        pd + 1,
        pd + 2,
        pd + 2,
        pd + 3,
        pd + 1,
        pd + 3,
        pd + 4
    )
}

// A second product owns the mapped shape. It is the source of the copies in "row".
pub const MAPPED_CUBE_PRODUCT: &str = "\
#91=PRODUCT('cube','cube','',(#80));\n\
#92=PRODUCT_DEFINITION_FORMATION('','',#91);\n\
#93=PRODUCT_DEFINITION('design','',#92,#82);\n\
#94=PRODUCT_DEFINITION_SHAPE('','',#93);\n\
#95=SHAPE_DEFINITION_REPRESENTATION(#94,#60);\n";

/// A hand-written unit cube brep (`#100`…) in a representation with the given unit and items.
pub fn cube_entities() -> String {
    let mut s = String::new();
    let pts = [
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 1),
        (0, 1, 1),
    ];
    for (i, (x, y, z)) in pts.iter().enumerate() {
        s += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,{y}.,{z}.));\n#{}=VERTEX_POINT('',#{});\n",
            200 + i,
            210 + i,
            200 + i
        );
    }
    // 12 edges, each on the line through its two vertices (trimmed by them). Their directions
    // and vectors are #340 to #363, clear of the ids the assembly fixtures add (#600 on).
    let edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    for (k, (a, b)) in edges.iter().enumerate() {
        let (p, q) = (pts[*a], pts[*b]);
        let d = (q.0 - p.0, q.1 - p.1, q.2 - p.2);
        s += &format!(
            "#{}=DIRECTION('',({}.,{}.,{}.));\n#{}=VECTOR('',#{},1.);\n",
            340 + 2 * k,
            d.0,
            d.1,
            d.2,
            341 + 2 * k,
            340 + 2 * k
        );
        s += &format!(
            "#{}=LINE('',#{},#{});\n#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
            300 + k,
            200 + a,
            341 + 2 * k,
            320 + k,
            210 + a,
            210 + b,
            300 + k
        );
    }
    // Faces: (edge, forward?) loops counter-clockwise seen from outside, and plane frames.
    let faces: [(&[(usize, bool)], (i32, i32, i32), (i32, i32, i32)); 6] = [
        (
            &[(3, false), (2, false), (1, false), (0, false)],
            (0, 0, 0),
            (0, 0, -1),
        ),
        (
            &[(4, true), (5, true), (6, true), (7, true)],
            (0, 0, 1),
            (0, 0, 1),
        ),
        (
            &[(0, true), (9, true), (4, false), (8, false)],
            (0, 0, 0),
            (0, -1, 0),
        ),
        (
            &[(1, true), (10, true), (5, false), (9, false)],
            (1, 0, 0),
            (1, 0, 0),
        ),
        (
            &[(2, true), (11, true), (6, false), (10, false)],
            (1, 1, 0),
            (0, 1, 0),
        ),
        (
            &[(3, true), (8, true), (7, false), (11, false)],
            (0, 1, 0),
            (-1, 0, 0),
        ),
    ];
    let mut face_ids = Vec::new();
    for (f, (lp, o, n)) in faces.iter().enumerate() {
        let base = 400 + f * 20;
        let oes: Vec<String> = lp
            .iter()
            .enumerate()
            .map(|(j, (e, fwd))| {
                s += &format!(
                    "#{}=ORIENTED_EDGE('',*,*,#{},{});\n",
                    base + j,
                    320 + e,
                    if *fwd { ".T." } else { ".F." }
                );
                format!("#{}", base + j)
            })
            .collect();
        s += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            base + 5,
            oes.join(","),
            base + 6,
            base + 5
        );
        s += &format!(
            "#{}=CARTESIAN_POINT('',({}.,{}.,{}.));\n#{}=DIRECTION('',({}.,{}.,{}.));\n",
            base + 7,
            o.0,
            o.1,
            o.2,
            base + 8,
            n.0,
            n.1,
            n.2
        );
        s += &format!(
            "#{}=AXIS2_PLACEMENT_3D('',#{},#{},$);\n#{}=PLANE('',#{});\n",
            base + 9,
            base + 7,
            base + 8,
            base + 10,
            base + 9
        );
        s += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{},.T.);\n",
            base + 11,
            base + 6,
            base + 10
        );
        face_ids.push(format!("#{}", base + 11));
    }
    s += &format!(
        "#100=CLOSED_SHELL('',({}));\n#101=MANIFOLD_SOLID_BREP('Cube',#100);\n",
        face_ids.join(",")
    );
    s
}

pub fn mapped_cube_row(extra: &str) -> String {
    // A unit cube in its own representation (#60), placed at x = 0, 30 and 60 by three mapped
    // items of the part's representation (#70); #5033 repeats the placement at x = 30.
    let mut mapped = String::new();
    for (i, x) in [0, 30, 60, 30].iter().enumerate() {
        let b = 5000 + i * 10;
        mapped += &format!(
            "#{}=CARTESIAN_POINT('',({x}.,0.,0.));\n#{}=AXIS2_PLACEMENT_3D('',#{},$,$);\n",
            b,
            b + 1,
            b
        );
        mapped += &format!(
            "#{}=REPRESENTATION_MAP(#4000,#60);\n#{}=MAPPED_ITEM('',#{},#{});\n",
            b + 2,
            b + 3,
            b + 2,
            b + 1
        );
    }
    format!(
        "{HEAD}{}#4001=CARTESIAN_POINT('',(0.,0.,0.));\n#4000=AXIS2_PLACEMENT_3D('',#4001,$,$);\n#60=SHAPE_REPRESENTATION('cube',(#101,#4000),$);\n{mapped}#70=SHAPE_REPRESENTATION('row',(#5003,#5013,#5023,#5033,#4000),$);\n#80=PRODUCT_CONTEXT('',#81,'mechanical');\n#81=APPLICATION_CONTEXT('x');\n#82=PRODUCT_DEFINITION_CONTEXT('part definition',#81,'design');\n#83=PRODUCT('row','row','',(#80));\n#84=PRODUCT_DEFINITION_FORMATION('','',#83);\n#85=PRODUCT_DEFINITION('design','',#84,#82);\n#86=PRODUCT_DEFINITION_SHAPE('','',#85);\n#87=SHAPE_DEFINITION_REPRESENTATION(#86,#70);\n{extra}{TAIL}",
        cube_entities()
    )
}

pub fn nested_scaled_cube(mapped_items: &str) -> String {
    let row = mapped_cube_row(MAPPED_CUBE_PRODUCT)
        .replace("REPRESENTATION_MAP(#4000,#60)", "REPRESENTATION_MAP(#4000,#55)")
        .replace("#5003,#5013,#5023,#5033,#4000", mapped_items)
        .replace(
            "#5001=AXIS2_PLACEMENT_3D('',#5000,$,$)",
            "#5001=CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM('','',$,$,#4001,1.E160,$,1.E-80,1.E-80)",
        )
        .replace(
            "#5011=AXIS2_PLACEMENT_3D('',#5010,$,$)",
            "#5011=CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM('','',$,$,#4001,1.E-160,$,1.E80,1.E80)",
        );
    let nested = "\
        #55=SHAPE_REPRESENTATION('module',(#5103),$);\n\
        #5102=REPRESENTATION_MAP(#4000,#60);\n\
        #5103=MAPPED_ITEM('',#5102,#5001);\n";
    row.replace(TAIL, &format!("{nested}{TAIL}"))
}

/// `text` with `entities` added at the end of its data section.
pub fn stating(text: &str, entities: &str) -> String {
    let at = text.rfind("ENDSEC;").unwrap();
    format!("{}{entities}{}", &text[..at], &text[at..])
}

/// A validation property on `target` (a `PRODUCT_DEFINITION_SHAPE` or a `SHAPE_ASPECT`) stating
/// a volume of `volume` mm³ and a centre at `centre` mm, numbered from #300.
pub fn volume_and_centre(target: u64, volume: f64, centre: [f64; 3]) -> String {
    let [x, y, z] = centre;
    format!(
        "#300=PROPERTY_DEFINITION('geometric validation property','volume and centre',#{target});\n\
         #301=REPRESENTATION('',(#302,#303),#5);\n\
         #302=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({volume:?}),#304);\n\
         #303=CARTESIAN_POINT('centre point',({x:?},{y:?},{z:?}));\n\
         #304=DERIVED_UNIT((#305));\n#305=DERIVED_UNIT_ELEMENT(#1,3.);\n\
         #306=PROPERTY_DEFINITION_REPRESENTATION(#300,#301);\n"
    )
}

/// A planar bicubic patch whose v = 0 side is shrunk to `side` mm (a corner of a round written as
/// a four-sided patch, Poppy Humanoid's connectors write them), bounded by three edges, its
/// boundary iso curves counter-clockwise in (u, v): up the u = 1 side, back across v = 1, down
/// the u = 0 side. The two side edges end `side` apart at one vertex, the end of the u = 0 side,
/// whose tolerance covers that gap; the face tolerance (the file's 1e-6 mm) does not.
pub fn patch_with_a_side_shrunk(side: f64) -> String {
    let f = |x: f64| format!("{x:.17E}");
    // (i, j), i along u: the v = 0 row runs over `side`, the v = 1 row over 30 mm.
    let p = |i: usize, j: usize| {
        let v = j as f64 / 3.0;
        [
            (1.0 - v) * side * i as f64 / 3.0 + v * 10.0 * i as f64,
            30.0 * v,
            0.0,
        ]
    };
    let pt = |id: usize, q: [f64; 3]| {
        format!(
            "#{id}=CARTESIAN_POINT('',({},{},{}));\n",
            f(q[0]),
            f(q[1]),
            f(q[2])
        )
    };
    let mut t = String::from(HEAD);
    let mut rows = Vec::new();
    for i in 0..4 {
        rows.push(format!(
            "({})",
            (0..4)
                .map(|j| format!("#{}", 100 + i * 4 + j))
                .collect::<Vec<_>>()
                .join(",")
        ));
        for j in 0..4 {
            t += &pt(100 + i * 4 + j, p(i, j));
        }
    }
    t += &format!(
        "#10=B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.F.,.F.,.F.,(4,4),(4,4),(0.,1.),(0.,1.),.UNSPECIFIED.);\n",
        rows.join(",")
    );
    // A at (0, 0), C at (1, 1), B at (0, 1).
    for (k, q) in [p(0, 0), p(3, 3), p(0, 3)].into_iter().enumerate() {
        t += &pt(200 + k, q);
        t += &format!("#{}=VERTEX_POINT('',#{});\n", 210 + k, 200 + k);
    }
    let sides: [[(usize, usize); 4]; 3] = [
        [(3, 0), (3, 1), (3, 2), (3, 3)],
        [(3, 3), (2, 3), (1, 3), (0, 3)],
        [(0, 3), (0, 2), (0, 1), (0, 0)],
    ];
    for (k, side) in sides.iter().enumerate() {
        for (m, &(i, j)) in side.iter().enumerate() {
            t += &pt(300 + k * 4 + m, p(i, j));
        }
        let pts: Vec<String> = (0..4).map(|m| format!("#{}", 300 + k * 4 + m)).collect();
        t += &format!(
            "#{}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\n",
            400 + k,
            pts.join(",")
        );
        t += &format!(
            "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n#{}=ORIENTED_EDGE('',*,*,#{},.T.);\n",
            500 + k,
            210 + k,
            210 + (k + 1) % 3,
            400 + k,
            510 + k,
            500 + k
        );
    }
    t += "#520=EDGE_LOOP('',(#510,#511,#512));\n#521=FACE_OUTER_BOUND('',#520,.T.);\n#522=ADVANCED_FACE('',(#521),#10,.T.);\n";
    t += "#530=OPEN_SHELL('',(#522));\n#531=SHELL_BASED_SURFACE_MODEL('Corner',(#530));\n#532=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#531),#540);\n";
    t += &context(540, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    t
}

/// A ball of radius 5 and the plane z = 3 written as two faces sharing the plane's circle of
/// radius 4 about +z (run counter-clockwise about +z): the flat, on the plane with normal
/// `normal`, its loop the circle run `flat`; the sphere about `axis` (x axis `reference`), its
/// loop the circle run `rest`.
pub fn ball_cut_flat(normal: &str, flat: &str, rest: &str, axis: &str, reference: &str) -> String {
    let mut t = String::from(HEAD);
    t += &format!(
        "#1=CARTESIAN_POINT('',(0.,0.,3.));
#2=DIRECTION('',({normal}));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=PLANE('',#4);
"
    );
    t += "#26=DIRECTION('',(0.,0.,1.));
#27=AXIS2_PLACEMENT_3D('',#1,#26,#3);
#6=CIRCLE('',#27,4.);
";
    t += "#7=CARTESIAN_POINT('',(4.,0.,3.));
#8=VERTEX_POINT('',#7);
#9=EDGE_CURVE('',#8,#8,#6,.T.);
";
    t += &format!(
        "#10=ORIENTED_EDGE('',*,*,#9,{flat});
#11=EDGE_LOOP('',(#10));
#12=FACE_OUTER_BOUND('',#11,.T.);
#13=ADVANCED_FACE('Flat',(#12),#5,.T.);
"
    );
    t += &format!(
        "#14=CARTESIAN_POINT('',(0.,0.,0.));
#15=DIRECTION('',({axis}));
#16=DIRECTION('',({reference}));
#17=AXIS2_PLACEMENT_3D('',#14,#15,#16);
#18=SPHERICAL_SURFACE('',#17,5.);
"
    );
    t += &format!(
        "#19=ORIENTED_EDGE('',*,*,#9,{rest});
#20=EDGE_LOOP('',(#19));
#21=FACE_OUTER_BOUND('',#20,.T.);
#22=ADVANCED_FACE('Rest',(#21),#18,.T.);
"
    );
    t += "#23=CLOSED_SHELL('',(#13,#22));
#24=MANIFOLD_SOLID_BREP('Ball',#23);
#25=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#24),#70);
";
    t += &context(70, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    t
}

/// A STEP point: its number.
pub fn step_point(w: &mut Entities, p: [f64; 3]) -> usize {
    w.add(format!(
        "CARTESIAN_POINT('',({:?},{:?},{:?}))",
        p[0], p[1], p[2]
    ))
}

/// A line edge between two vertices (given with their places) along an axis-aligned or any straight run.
pub fn step_line_edge(
    w: &mut Entities,
    (v1, p): (usize, [f64; 3]),
    (v2, q): (usize, [f64; 3]),
) -> usize {
    let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
    let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let dir = w.add(format!(
        "DIRECTION('',({:?},{:?},{:?}))",
        d[0] / len,
        d[1] / len,
        d[2] / len
    ));
    let vec = w.add(format!("VECTOR('',#{dir},{len:?})"));
    let origin = step_point(w, p);
    let line = w.add(format!("LINE('',#{origin},#{vec})"));
    w.add(format!("EDGE_CURVE('',#{v1},#{v2},#{line},.T.)"))
}

/// The file's stated tolerance is 1e-5 mm, as Inventor writes it, not the builder's.
pub fn with_file_tolerance(text: String) -> String {
    text.replace("LENGTH_MEASURE(1.E-3)", "LENGTH_MEASURE(1.E-5)")
}

/// A quarter of a cylinder (radius 10, height 20) whose round face is an exact rational net
/// (weights 1, √½, 1 round the arc, one weight along it) ending `short` mm below the top edge.
pub fn quarter_cylinder_with_short_net(short: f64) -> String {
    let (r, h) = (10.0_f64, 20.0_f64);
    let mut w = Entities::default();
    let v = |w: &mut Entities, p: [f64; 3]| (w.vertex(p), p);
    let (o0, a0, b0) = (
        v(&mut w, [0.0, 0.0, 0.0]),
        v(&mut w, [r, 0.0, 0.0]),
        v(&mut w, [0.0, r, 0.0]),
    );
    let (oh, ah, bh) = (
        v(&mut w, [0.0, 0.0, h]),
        v(&mut w, [r, 0.0, h]),
        v(&mut w, [0.0, r, h]),
    );
    let arc = |w: &mut Entities, z: f64, from: usize, to: usize| {
        let a = w.axis([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let c = w.add(format!("CIRCLE('',#{a},{r:?})"));
        w.add(format!("EDGE_CURVE('',#{from},#{to},#{c},.T.)"))
    };
    let (arc_bottom, arc_top) = (arc(&mut w, 0.0, a0.0, b0.0), arc(&mut w, h, ah.0, bh.0));
    let (o0a0, o0b0, ohah, ohbh) = (
        step_line_edge(&mut w, o0, a0),
        step_line_edge(&mut w, o0, b0),
        step_line_edge(&mut w, oh, ah),
        step_line_edge(&mut w, oh, bh),
    );
    let (a0ah, b0bh, o0oh) = (
        step_line_edge(&mut w, a0, ah),
        step_line_edge(&mut w, b0, bh),
        step_line_edge(&mut w, o0, oh),
    );
    let top = h - short;
    let net = [
        [[r, 0.0, 0.0], [r, 0.0, top]],
        [[r, r, 0.0], [r, r, top]],
        [[0.0, r, 0.0], [0.0, r, top]],
    ];
    let ids: Vec<String> = net
        .iter()
        .map(|row| {
            format!(
                "({})",
                row.iter()
                    .map(|p| format!("#{}", step_point(&mut w, *p)))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect();
    let c = std::f64::consts::FRAC_1_SQRT_2;
    let surface = w.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,1,({}),.UNSPECIFIED.,.F.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS((3,3),(2,2),(0.0,1.0),(0.0,1.0),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(((1.0,1.0),({c:?},{c:?}),(1.0,1.0)))REPRESENTATION_ITEM('')SURFACE())",
        ids.join(",")
    ));
    let plane = |w: &mut Entities, o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        let a = w.axis(o, z, x);
        w.add(format!("PLANE('',#{a})"))
    };
    let round = w.face(
        &[
            (arc_bottom, true),
            (b0bh, true),
            (arc_top, false),
            (a0ah, false),
        ],
        surface,
    );
    let (p1, p2, p3, p4) = (
        plane(&mut w, [0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
        plane(&mut w, [0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        plane(&mut w, [0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        plane(&mut w, [0.0; 3], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    );
    let faces = [
        round,
        w.face(&[(o0b0, true), (arc_bottom, false), (o0a0, false)], p1),
        w.face(&[(ohah, true), (arc_top, true), (ohbh, false)], p2),
        w.face(
            &[(o0a0, true), (a0ah, true), (ohah, false), (o0oh, false)],
            p3,
        ),
        w.face(
            &[(o0oh, true), (ohbh, true), (b0bh, false), (o0b0, false)],
            p4,
        ),
    ];
    with_file_tolerance(w.solid(&faces))
}

/// A sector of a cylinder (radius 5, height 10) about z, `sweep` radians from `start` on the
/// wall's frame: a pie slice of the cylinder, its two sides through the axis.
pub fn cylinder_sector(start: f64, sweep: f64) -> String {
    let (r, h) = (5.0, 10.0);
    let p = |x: f64, y: f64, z: f64| format!("({x:.17},{y:.17},{z:.17})");
    let (a0, a1) = (start, start + sweep);
    let (c0, s0, c1, s1) = (a0.det_cos(), a0.det_sin(), a1.det_cos(), a1.det_sin());
    let line = |id: u32, from: (f64, f64, f64), to: (f64, f64, f64)| {
        let d = Vec3::new(to.0 - from.0, to.1 - from.1, to.2 - from.2);
        let u = d.normalized().unwrap();
        format!(
            "#{id}=LINE('',#{},#{});\n#{}=CARTESIAN_POINT('',{});\n#{}=VECTOR('',#{},{:.17});\n#{}=DIRECTION('',{});\n",
            id + 1,
            id + 2,
            id + 1,
            p(from.0, from.1, from.2),
            id + 2,
            id + 3,
            d.length(),
            id + 3,
            p(u.x, u.y, u.z)
        )
    };
    let (a_0, a_1, p0, p1, q0, q1) = (
        (0.0, 0.0, 0.0),
        (0.0, 0.0, h),
        (r * c0, r * s0, 0.0),
        (r * c0, r * s0, h),
        (r * c1, r * s1, 0.0),
        (r * c1, r * s1, h),
    );
    let mut lines = String::new();
    for (id, from, to) in [
        (100, a_0, a_1),
        (110, a_0, p0),
        (120, a_0, q0),
        (130, a_1, p1),
        (140, a_1, q1),
        (150, p0, p1),
        (160, q0, q1),
    ] {
        lines.push_str(&line(id, from, to));
    }
    format!(
        "{HEAD}
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=DIRECTION('',(0.,0.,-1.));
#5=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#6=AXIS2_PLACEMENT_3D('',#1,#4,#3);
#7=CARTESIAN_POINT('',(0.,0.,{h:?}));
#8=AXIS2_PLACEMENT_3D('',#7,#2,#3);
#10=VERTEX_POINT('',#11);
#11=CARTESIAN_POINT('',{});
#12=VERTEX_POINT('',#13);
#13=CARTESIAN_POINT('',{});
#14=VERTEX_POINT('',#15);
#15=CARTESIAN_POINT('',{});
#16=VERTEX_POINT('',#17);
#17=CARTESIAN_POINT('',{});
#18=VERTEX_POINT('',#19);
#19=CARTESIAN_POINT('',{});
#20=VERTEX_POINT('',#21);
#21=CARTESIAN_POINT('',{});
{lines}#30=CIRCLE('',#5,{r:?});
#31=CIRCLE('',#8,{r:?});
#40=EDGE_CURVE('',#10,#12,#100,.T.);
#41=EDGE_CURVE('',#10,#14,#110,.T.);
#42=EDGE_CURVE('',#10,#18,#120,.T.);
#43=EDGE_CURVE('',#12,#16,#130,.T.);
#44=EDGE_CURVE('',#12,#20,#140,.T.);
#45=EDGE_CURVE('',#14,#16,#150,.T.);
#46=EDGE_CURVE('',#18,#20,#160,.T.);
#47=EDGE_CURVE('',#14,#18,#30,.T.);
#48=EDGE_CURVE('',#16,#20,#31,.T.);
#50=CYLINDRICAL_SURFACE('',#5,{r:?});
#51=EDGE_LOOP('',(#200,#201,#202,#203));
#200=ORIENTED_EDGE('',*,*,#47,.T.);
#201=ORIENTED_EDGE('',*,*,#46,.T.);
#202=ORIENTED_EDGE('',*,*,#48,.F.);
#203=ORIENTED_EDGE('',*,*,#45,.F.);
#52=FACE_OUTER_BOUND('',#51,.T.);
#53=ADVANCED_FACE('Wall',(#52),#50,.T.);
#54=PLANE('',#6);
#55=EDGE_LOOP('',(#204,#205,#206));
#204=ORIENTED_EDGE('',*,*,#42,.T.);
#205=ORIENTED_EDGE('',*,*,#47,.F.);
#206=ORIENTED_EDGE('',*,*,#41,.F.);
#56=FACE_OUTER_BOUND('',#55,.T.);
#57=ADVANCED_FACE('Bottom',(#56),#54,.T.);
#58=PLANE('',#8);
#59=EDGE_LOOP('',(#207,#208,#209));
#207=ORIENTED_EDGE('',*,*,#43,.T.);
#208=ORIENTED_EDGE('',*,*,#48,.T.);
#209=ORIENTED_EDGE('',*,*,#44,.F.);
#60=FACE_OUTER_BOUND('',#59,.T.);
#61=ADVANCED_FACE('Top',(#60),#58,.T.);
#62=DIRECTION('',{});
#63=AXIS2_PLACEMENT_3D('',#1,#62,#2);
#64=PLANE('',#63);
#65=EDGE_LOOP('',(#210,#211,#212,#213));
#210=ORIENTED_EDGE('',*,*,#41,.T.);
#211=ORIENTED_EDGE('',*,*,#45,.T.);
#212=ORIENTED_EDGE('',*,*,#43,.F.);
#213=ORIENTED_EDGE('',*,*,#40,.F.);
#66=FACE_OUTER_BOUND('',#65,.T.);
#67=ADVANCED_FACE('Start',(#66),#64,.T.);
#68=DIRECTION('',{});
#69=AXIS2_PLACEMENT_3D('',#1,#68,#2);
#70=PLANE('',#69);
#71=EDGE_LOOP('',(#214,#215,#216,#217));
#214=ORIENTED_EDGE('',*,*,#40,.T.);
#215=ORIENTED_EDGE('',*,*,#44,.T.);
#216=ORIENTED_EDGE('',*,*,#46,.F.);
#217=ORIENTED_EDGE('',*,*,#42,.F.);
#72=FACE_OUTER_BOUND('',#71,.T.);
#73=ADVANCED_FACE('End',(#72),#70,.T.);
#80=CLOSED_SHELL('',(#53,#57,#61,#67,#73));
#81=MANIFOLD_SOLID_BREP('Sector',#80);
#82=SHAPE_REPRESENTATION('',(#81),$);
{TAIL}",
        p(a_0.0, a_0.1, a_0.2),
        p(a_1.0, a_1.1, a_1.2),
        p(p0.0, p0.1, p0.2),
        p(p1.0, p1.1, p1.2),
        p(q0.0, q0.1, q0.2),
        p(q1.0, q1.1, q1.2),
        p(s0, -c0, 0.0),
        p(-s1, c1, 0.0),
    )
}

/// A 20 × 30 × 10 mm block (in mm) whose 12 edges are straight cubic Béziers with the knots
/// (0, `span`), as Siemens NX writes them (`span` 1.020781457822E-07), and whose edge from
/// (0, 0, 0) to (20, 0, 0) is split at `split` mm from its start: a micro edge and the rest,
/// both on that edge's curve, used in its place by both its faces' loops.
pub fn bezier_block(span: &str, split: f64) -> String {
    let mut s = String::from(HEAD);
    let size = [20.0, 30.0, 10.0];
    let corners = [
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 1),
        (0, 1, 1),
    ];
    let pts: Vec<[f64; 3]> = corners
        .iter()
        .map(|&(x, y, z)| [x as f64 * size[0], y as f64 * size[1], z as f64 * size[2]])
        .collect();
    let xyz = |p: [f64; 3]| format!("({:.17E},{:.17E},{:.17E})", p[0], p[1], p[2]);
    let mut vertices: Vec<[f64; 3]> = pts.clone();
    vertices.push([split, 0.0, 0.0]);
    for (i, p) in vertices.iter().enumerate() {
        s += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=VERTEX_POINT('',#{});\n",
            200 + i,
            xyz(*p),
            220 + i,
            200 + i
        );
    }
    let edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];
    for (k, &(a, b)) in edges.iter().enumerate() {
        let (p, q) = (pts[a], pts[b]);
        let base = 1000 + 10 * k;
        let cps: Vec<String> = (0..4)
            .map(|j| {
                let t = j as f64 / 3.0;
                let c = [
                    p[0] + t * (q[0] - p[0]),
                    p[1] + t * (q[1] - p[1]),
                    p[2] + t * (q[2] - p[2]),
                ];
                s += &format!("#{}=CARTESIAN_POINT('',{});\n", base + j, xyz(c));
                format!("#{}", base + j)
            })
            .collect();
        s += &format!(
            "#{}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,{span}),.PIECEWISE_BEZIER_KNOTS.);\n",
            300 + k,
            cps.join(",")
        );
        if k == 0 {
            // The micro edge from the start vertex to the split vertex, then the rest (#332).
            s += "#320=EDGE_CURVE('',#220,#228,#300,.T.);\n#332=EDGE_CURVE('',#228,#221,#300,.T.);\n";
        } else {
            s += &format!(
                "#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
                320 + k,
                220 + a,
                220 + b,
                300 + k
            );
        }
    }
    // Edge 12 is the rest of edge 0; loops run counter-clockwise seen from outside.
    let faces: [(&[(usize, bool)], (i32, i32, i32), (i32, i32, i32)); 6] = [
        (
            &[(3, false), (2, false), (1, false), (12, false), (0, false)],
            (0, 0, 0),
            (0, 0, -1),
        ),
        (
            &[(4, true), (5, true), (6, true), (7, true)],
            (0, 0, 1),
            (0, 0, 1),
        ),
        (
            &[(0, true), (12, true), (9, true), (4, false), (8, false)],
            (0, 0, 0),
            (0, -1, 0),
        ),
        (
            &[(1, true), (10, true), (5, false), (9, false)],
            (1, 0, 0),
            (1, 0, 0),
        ),
        (
            &[(2, true), (11, true), (6, false), (10, false)],
            (1, 1, 0),
            (0, 1, 0),
        ),
        (
            &[(3, true), (8, true), (7, false), (11, false)],
            (0, 1, 0),
            (-1, 0, 0),
        ),
    ];
    let mut face_ids = Vec::new();
    for (fi, (lp, o, n)) in faces.iter().enumerate() {
        let base = 400 + fi * 20;
        let oes: Vec<String> = lp
            .iter()
            .enumerate()
            .map(|(j, (e, fwd))| {
                s += &format!(
                    "#{}=ORIENTED_EDGE('',*,*,#{},{});\n",
                    base + j,
                    320 + e,
                    if *fwd { ".T." } else { ".F." }
                );
                format!("#{}", base + j)
            })
            .collect();
        s += &format!(
            "#{}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{},.T.);\n",
            base + 5,
            oes.join(","),
            base + 6,
            base + 5
        );
        let o = [
            o.0 as f64 * size[0],
            o.1 as f64 * size[1],
            o.2 as f64 * size[2],
        ];
        s += &format!(
            "#{}=CARTESIAN_POINT('',{});\n#{}=DIRECTION('',({}.,{}.,{}.));\n",
            base + 7,
            xyz(o),
            base + 8,
            n.0,
            n.1,
            n.2
        );
        s += &format!(
            "#{}=AXIS2_PLACEMENT_3D('',#{},#{},$);\n#{}=PLANE('',#{});\n",
            base + 9,
            base + 7,
            base + 8,
            base + 10,
            base + 9
        );
        s += &format!(
            "#{}=ADVANCED_FACE('',(#{}),#{},.T.);\n",
            base + 11,
            base + 6,
            base + 10
        );
        face_ids.push(format!("#{}", base + 11));
    }
    s += &format!(
        "#100=CLOSED_SHELL('',({}));\n#101=MANIFOLD_SOLID_BREP('Bloco',#100);\n",
        face_ids.join(",")
    );
    s += "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n";
    s += &context(20, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    s += TAIL;
    s
}

/// [`bezier_block`] (split at 1 µm) with its first edge's curve, which the micro edge and the
/// rest of that edge share, lifted `lift` mm off the bottom face's plane: the reader gives both
/// edges the gap as their tolerance, which SMLib takes as a part, but its check refuses those
/// tolerances against the body's.
pub fn lifted_bezier_block(lift: f64) -> String {
    bezier_block("20.", 1e-3)
        .lines()
        .map(|l| match l.rsplit_once(',') {
            Some((head, _))
                if ["#1000=", "#1001=", "#1002=", "#1003="]
                    .iter()
                    .any(|p| l.starts_with(p)) =>
            {
                format!("{head},{lift:.17E}));\n")
            }
            _ => format!("{l}\n"),
        })
        .collect()
}

/// `block` (one solid `#101` in representation `#60`, as [`bezier_block`] writes it) as a part
/// placed twice in an assembly: once where the file defines it, and once 100 mm along x by a
/// CARTESIAN_TRANSFORMATION_OPERATOR_3D that scales it by `(sx, sy, sz)` (non-uniform when they
/// differ).
pub fn with_scaled_instance(block: &str, (sx, sy, sz): (f64, f64, f64)) -> String {
    let rep = "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101),#20);\n";
    assert!(block.contains(rep));
    let mut t = block
        .replace(
            rep,
            "#60=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#101,#65),#20);\n",
        )
        .replace(TAIL, "");
    t += "#8=PRODUCT_DEFINITION_CONTEXT('part definition',#9,'design');\n#9=APPLICATION_CONTEXT('');\n";
    t += &product(50, "Block");
    t += &product(70, "Assembly");
    t += "#61=SHAPE_DEFINITION_REPRESENTATION(#54,#60);\n#65=AXIS2_PLACEMENT_3D('',#66,$,$);\n#66=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += "#80=SHAPE_REPRESENTATION('',(#81),#20);\n#81=AXIS2_PLACEMENT_3D('',#82,$,$);\n#82=CARTESIAN_POINT('',(0.,0.,0.));\n";
    t += "#88=SHAPE_DEFINITION_REPRESENTATION(#74,#80);\n#67=CARTESIAN_POINT('',(100.,0.,0.));\n";
    let scaled = if sx == sy && sy == sz {
        format!("CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#67,{sx:.17E},$)")
    } else {
        format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM('','',$,$,#67,{sx:.17E},$,{sy:.17E},{sz:.17E})"
        )
    };
    for (k, placement) in [
        (
            0u64,
            "ITEM_DEFINED_TRANSFORMATION('','',#65,#81)".to_string(),
        ),
        (1, scaled),
    ] {
        let n = 600 + k * 10;
        t += &format!("#{n}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{k}','Block:{k}','',#70,#50,$);\n");
        t += &format!(
            "#{}=PRODUCT_DEFINITION_SHAPE('','',#{n});\n#{}={placement};\n",
            n + 1,
            n + 2
        );
        t += &format!(
            "#{}=(REPRESENTATION_RELATIONSHIP('','',#60,#80)REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{})SHAPE_REPRESENTATION_RELATIONSHIP());\n",
            n + 3,
            n + 2
        );
        t += &format!(
            "#{}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{},#{});\n",
            n + 4,
            n + 3,
            n + 1
        );
    }
    t += TAIL;
    t
}

/// The midpoint rule over n even steps of [a, b].
pub fn midpoint(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    (0..n).map(|i| f(a + (i as f64 + 0.5) * h)).sum::<f64>() * h
}

/// The 16-point Gauss-Legendre nodes and weights on [-1, 1].
pub fn gauss_legendre_16() -> ([f64; 16], [f64; 16]) {
    let half = [
        (0.0950125098376374, 0.1894506104550685),
        (0.2816035507792589, 0.1826034150449236),
        (0.4580167776572274, 0.1691565193950025),
        (0.6178762444026438, 0.1495959888165767),
        (0.755404408355003, 0.1246289712555339),
        (0.8656312023878318, 0.0951585116824928),
        (0.9445750230732326, 0.0622535239386479),
        (0.9894009349916499, 0.0271524594117541),
    ];
    let mut nodes = [0.0; 16];
    let mut weights = [0.0; 16];
    for (i, (x, w)) in half.into_iter().enumerate() {
        (nodes[2 * i], weights[2 * i]) = (x, w);
        (nodes[2 * i + 1], weights[2 * i + 1]) = (-x, w);
    }
    (nodes, weights)
}

#[derive(Default)]
pub struct Synthetic {
    text: String,
    next: u64,
}

impl Synthetic {
    pub fn add(&mut self, body: impl std::fmt::Display) -> u64 {
        use std::fmt::Write as _;
        self.next += 1;
        let _ = writeln!(self.text, "#{}={body};", self.next);
        self.next
    }

    pub fn point(&mut self, p: [f64; 3]) -> u64 {
        self.add(format_args!(
            "CARTESIAN_POINT('',({:.9},{:.9},{:.9}))",
            p[0], p[1], p[2]
        ))
    }

    pub fn direction(&mut self, d: [f64; 3]) -> u64 {
        let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        self.add(format_args!(
            "DIRECTION('',({:.12},{:.12},{:.12}))",
            d[0] / l,
            d[1] / l,
            d[2] / l
        ))
    }

    pub fn plane(&mut self, at: [f64; 3], normal: [f64; 3], x: [f64; 3]) -> u64 {
        let (o, z, x) = (self.point(at), self.direction(normal), self.direction(x));
        let frame = self.add(format_args!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        self.add(format_args!("PLANE('',#{frame})"))
    }

    pub fn vertex(&mut self, p: [f64; 3]) -> u64 {
        let p = self.point(p);
        self.add(format_args!("VERTEX_POINT('',#{p})"))
    }

    pub fn line_edge(&mut self, (va, pa): (u64, [f64; 3]), (vb, pb): (u64, [f64; 3])) -> u64 {
        let d = self.direction([pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]]);
        let v = self.add(format_args!("VECTOR('',#{d},1.)"));
        let o = self.point(pa);
        let l = self.add(format_args!("LINE('',#{o},#{v})"));
        self.add(format_args!("EDGE_CURVE('',#{va},#{vb},#{l},.T.)"))
    }

    /// A clamped cubic B-spline through `poles` as its control points, uniform knots.
    pub fn spline(&mut self, poles: &[[f64; 3]]) -> u64 {
        let ps: Vec<String> = poles
            .iter()
            .map(|p| format!("#{}", self.point(*p)))
            .collect();
        let spans = poles.len() - 3;
        let mults: Vec<String> = (0..=spans)
            .map(|i| if i == 0 || i == spans { "4" } else { "1" }.to_string())
            .collect();
        let knots: Vec<String> = (0..=spans).map(|i| format!("{i}.")).collect();
        self.add(format_args!(
            "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
            ps.join(","),
            mults.join(","),
            knots.join(",")
        ))
    }

    pub fn face(&mut self, uses: &[(u64, bool)], surface: u64) -> u64 {
        let oes: Vec<String> = uses
            .iter()
            .map(|(e, forward)| {
                format!(
                    "#{}",
                    self.add(format_args!(
                        "ORIENTED_EDGE('',*,*,#{e},{})",
                        if *forward { ".T." } else { ".F." }
                    ))
                )
            })
            .collect();
        let l = self.add(format_args!("EDGE_LOOP('',({}))", oes.join(",")));
        let b = self.add(format_args!("FACE_OUTER_BOUND('',#{l},.T.)"));
        self.add(format_args!("ADVANCED_FACE('',(#{b}),#{surface},.T.)"))
    }

    /// A closed shell over `sides` pieces round (`cx`, `cy`) from `z0` to `z1`: each side a plane
    /// (`poles` 0) or an extruded cubic B-spline of `poles` control points, its outline `radius`
    /// out with `waves` waves of a tenth of it.
    pub fn prism(
        &mut self,
        [cx, cy]: [f64; 2],
        radius: f64,
        sides: usize,
        poles: usize,
        waves: f64,
        [z0, z1]: [f64; 2],
    ) -> u64 {
        let at = |t: f64, z: f64| {
            let r = radius * (1.0 + 0.1 * (waves * t).det_sin());
            [cx + r * t.det_cos(), cy + r * t.det_sin(), z]
        };
        let corner = |i: usize| std::f64::consts::TAU * i as f64 / sides as f64;
        let bottom: Vec<(u64, [f64; 3])> = (0..sides)
            .map(|i| (self.vertex(at(corner(i), z0)), at(corner(i), z0)))
            .collect();
        let top: Vec<(u64, [f64; 3])> = (0..sides)
            .map(|i| (self.vertex(at(corner(i), z1)), at(corner(i), z1)))
            .collect();
        let ring = |s: &mut Self, ends: &[(u64, [f64; 3])], z: f64| -> Vec<(u64, Option<u64>)> {
            (0..sides)
                .map(|i| {
                    let (a, b) = (ends[i], ends[(i + 1) % sides]);
                    if poles == 0 {
                        (s.line_edge(a, b), None)
                    } else {
                        let pts: Vec<[f64; 3]> = (0..poles)
                            .map(|m| {
                                at(
                                    corner(i)
                                        + (corner(i + 1) - corner(i)) * m as f64
                                            / (poles - 1) as f64,
                                    z,
                                )
                            })
                            .collect();
                        let c = s.spline(&pts);
                        (
                            s.add(format_args!("EDGE_CURVE('',#{},#{},#{c},.T.)", a.0, b.0)),
                            Some(c),
                        )
                    }
                })
                .collect()
        };
        let low = ring(self, &bottom, z0);
        let high = ring(self, &top, z1);
        let up: Vec<u64> = (0..sides)
            .map(|i| self.line_edge(bottom[i], top[i]))
            .collect();
        let mut faces = Vec::new();
        for i in 0..sides {
            let j = (i + 1) % sides;
            let surface = match low[i].1 {
                Some(c) => {
                    let d = self.direction([0.0, 0.0, 1.0]);
                    let v = self.add(format_args!("VECTOR('',#{d},{:.9})", z1 - z0));
                    self.add(format_args!("SURFACE_OF_LINEAR_EXTRUSION('',#{c},#{v})"))
                }
                None => {
                    let (p, q) = (bottom[i].1, bottom[j].1);
                    let mid = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), z0];
                    self.plane(mid, [q[1] - p[1], p[0] - q[0], 0.0], [0.0, 0.0, 1.0])
                }
            };
            faces.push(self.face(
                &[
                    (low[i].0, true),
                    (up[j], true),
                    (high[i].0, false),
                    (up[i], false),
                ],
                surface,
            ));
        }
        let lid = self.plane([cx, cy, z1], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let uses: Vec<(u64, bool)> = high.iter().map(|e| (e.0, true)).collect();
        faces.push(self.face(&uses, lid));
        let floor = self.plane([cx, cy, z0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let uses: Vec<(u64, bool)> = low.iter().rev().map(|e| (e.0, false)).collect();
        faces.push(self.face(&uses, floor));
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        self.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")))
    }

    /// A solid with `n` × `n` cavities 10 mm apart: its outer shell a prism of `outer` sides and
    /// control points per side, `n` × 10 mm out from the grid's middle; each cavity one of
    /// `cavity`'s, 3 mm out ([`Synthetic::prism`]; 0 control points for planes).
    pub fn voided_block(
        &mut self,
        at: [f64; 2],
        n: usize,
        outer: [usize; 2],
        cavity: [usize; 2],
    ) -> u64 {
        let size = 10.0 * n as f64;
        let shell = self.prism(
            [at[0] + 0.5 * size, at[1] + 0.5 * size],
            size,
            outer[0],
            outer[1],
            11.0,
            [0.0, 20.0],
        );
        let mut voids = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let centre = [
                    at[0] + 10.0 * (i as f64 + 0.5),
                    at[1] + 10.0 * (j as f64 + 0.5),
                ];
                let inner = self.prism(centre, 3.0, cavity[0], cavity[1], 7.0, [5.0, 15.0]);
                voids.push(format!(
                    "#{}",
                    self.add(format_args!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)"))
                ));
            }
        }
        self.add(format_args!(
            "BREP_WITH_VOIDS('',#{shell},({}))",
            voids.join(",")
        ))
    }

    /// A clamped B-spline curve of `degree` on `poles`, uniform knots.
    pub fn spline_of_degree(&mut self, poles: &[[f64; 3]], degree: usize) -> u64 {
        let ps: Vec<String> = poles
            .iter()
            .map(|p| format!("#{}", self.point(*p)))
            .collect();
        let (mults, knots) = Self::clamped_knots(poles.len(), degree);
        self.add(format_args!("B_SPLINE_CURVE_WITH_KNOTS('',{degree},({}),.UNSPECIFIED.,.F.,.F.,({mults}),({knots}),.UNSPECIFIED.)", ps.join(",")))
    }

    /// A clamped uniform knot vector over `count` control points of `degree`, as STEP writes it:
    /// its multiplicities and its distinct knots.
    pub fn clamped_knots(count: usize, degree: usize) -> (String, String) {
        let spans = count - degree;
        let mults: Vec<String> = (0..=spans)
            .map(|i| if i == 0 || i == spans { degree + 1 } else { 1 }.to_string())
            .collect();
        let knots: Vec<String> = (0..=spans).map(|i| format!("{i}.")).collect();
        (mults.join(","), knots.join(","))
    }

    /// A block `length` x 10 x 10 mm from the origin whose top is one B-spline surface of
    /// `poles` x 2 control points (`degree` along x, 1 across), its poles a millimetre apart
    /// along x at height `top(x)`; the other five faces planes, the top's two long edges
    /// B-spline curves on its poles. `length` is `poles - 1`.
    pub fn spline_lid_block(
        &mut self,
        poles: usize,
        degree: usize,
        top: impl Fn(f64) -> f64,
    ) -> u64 {
        let length = (poles - 1) as f64;
        let (z0, z1) = (top(0.0), top(length));
        let corners = [
            [0.0, 0.0, 0.0],
            [length, 0.0, 0.0],
            [length, 10.0, 0.0],
            [0.0, 10.0, 0.0],
        ];
        let lids = [
            [0.0, 0.0, z0],
            [length, 0.0, z1],
            [length, 10.0, z1],
            [0.0, 10.0, z0],
        ];
        let low: Vec<(u64, [f64; 3])> = corners.iter().map(|p| (self.vertex(*p), *p)).collect();
        let high: Vec<(u64, [f64; 3])> = lids.iter().map(|p| (self.vertex(*p), *p)).collect();
        let [a, b, c, d] = [low[0], low[1], low[2], low[3]];
        let [ta, tb, tc, td] = [high[0], high[1], high[2], high[3]];
        let row = |y: f64| -> Vec<[f64; 3]> {
            (0..poles).map(|i| [i as f64, y, top(i as f64)]).collect()
        };
        let (front_poles, back_poles) = (row(0.0), row(10.0));
        let front_curve = self.spline_of_degree(&front_poles, degree);
        let back_curve = self.spline_of_degree(&back_poles, degree);
        let front = self.add(format_args!(
            "EDGE_CURVE('',#{},#{},#{front_curve},.T.)",
            ta.0, tb.0
        ));
        let back = self.add(format_args!(
            "EDGE_CURVE('',#{},#{},#{back_curve},.T.)",
            td.0, tc.0
        ));
        let (ab, bc, dc, da) = (
            self.line_edge(a, b),
            self.line_edge(b, c),
            self.line_edge(d, c),
            self.line_edge(d, a),
        );
        let (a_up, b_up, c_up, d_up) = (
            self.line_edge(a, ta),
            self.line_edge(b, tb),
            self.line_edge(c, tc),
            self.line_edge(d, td),
        );
        let (top_left, top_right) = (self.line_edge(ta, td), self.line_edge(tb, tc));
        let ids = |s: &mut Self, ps: &[[f64; 3]]| -> Vec<String> {
            ps.iter().map(|p| format!("#{}", s.point(*p))).collect()
        };
        let rows: Vec<String> = ids(self, &front_poles)
            .iter()
            .zip(ids(self, &back_poles))
            .map(|(f, k)| format!("({f},{k})"))
            .collect();
        let (mults, knots) = Self::clamped_knots(poles, degree);
        let lid = self.add(format_args!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',{degree},1,({}),.UNSPECIFIED.,.F.,.F.,.F.,({mults}),(2,2),({knots}),(0.,1.),.UNSPECIFIED.)",
            rows.join(",")
        ));
        let mut faces = vec![self.face(
            &[
                (front, true),
                (top_right, true),
                (back, false),
                (top_left, false),
            ],
            lid,
        )];
        let floor = self.plane([0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(&[(da, false), (dc, true), (bc, false), (ab, false)], floor));
        let near = self.plane([0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(ab, true), (b_up, true), (front, false), (a_up, false)],
            near,
        ));
        let far = self.plane([0.0, 10.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(d_up, true), (back, true), (c_up, false), (dc, false)],
            far,
        ));
        let left = self.plane([0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        faces.push(self.face(
            &[(a_up, true), (top_left, true), (d_up, false), (da, true)],
            left,
        ));
        let right = self.plane([length, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        faces.push(self.face(
            &[(bc, true), (c_up, true), (top_right, false), (b_up, false)],
            right,
        ));
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")));
        self.add(format_args!("MANIFOLD_SOLID_BREP('spline lid',#{shell})"))
    }

    /// A block 100 x 50 mm from the origin under the top z = 10 + 0.003 x², written as one
    /// B-spline surface (degree 2 along x, 1 across, 3 x 2 control points) split into two faces by
    /// one edge from (0, y₀) to (100, y₁) across it: a clamped uniform cubic B-spline of `poles`
    /// control points with x(t) = t and z(t) = 10 + 0.003 t² exactly (control x the Greville
    /// abscissae, control z the blossom of t²), so it lies on the top, and y(t) the spline on
    /// 25 + 10 sin(2π · 2 x / 100) at those abscissae, so its trim on the top is curved. The
    /// bottom and the four walls are planes; the top's edges at y = 0 and 50 quadratic Béziers.
    pub fn split_top_block(&mut self, poles: usize) -> u64 {
        let (l, w, h, c) = (100.0_f64, 50.0_f64, 10.0_f64, 0.003_f64);
        let top = |x: f64| h + c * x * x;
        let spans = poles - 3;
        let knot = |i: usize| l * (i.saturating_sub(3).min(spans)) as f64 / spans as f64;
        let wavy: Vec<[f64; 3]> = (0..poles)
            .map(|i| {
                let (a, b, k) = (knot(i + 1), knot(i + 2), knot(i + 3));
                let (x, x2) = ((a + b + k) / 3.0, (a * b + a * k + b * k) / 3.0);
                [
                    x,
                    25.0 + 10.0 * (2.0 * std::f64::consts::TAU * x / l).det_sin(),
                    h + c * x2,
                ]
            })
            .collect();
        let (p, q) = ([0.0, wavy[0][1], top(0.0)], [l, wavy[poles - 1][1], top(l)]);
        let pts = [
            [0.0, 0.0, 0.0],
            [l, 0.0, 0.0],
            [l, w, 0.0],
            [0.0, w, 0.0],
            [0.0, 0.0, top(0.0)],
            [l, 0.0, top(l)],
            [l, w, top(l)],
            [0.0, w, top(0.0)],
            p,
            q,
        ];
        let v: Vec<(u64, [f64; 3])> = pts.iter().map(|p| (self.vertex(*p), *p)).collect();
        let [a0, b0, c0, d0, a, b, cc, d, p, q] =
            [v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9]];
        let (a0b0, b0c0, c0d0, d0a0) = (
            self.line_edge(a0, b0),
            self.line_edge(b0, c0),
            self.line_edge(c0, d0),
            self.line_edge(d0, a0),
        );
        let (a0a, b0b, c0c, d0d) = (
            self.line_edge(a0, a),
            self.line_edge(b0, b),
            self.line_edge(c0, cc),
            self.line_edge(d0, d),
        );
        let (bq, qc, dp, pa) = (
            self.line_edge(b, q),
            self.line_edge(q, cc),
            self.line_edge(d, p),
            self.line_edge(p, a),
        );
        let parabola = |s: &mut Self, (va, pa): (u64, [f64; 3]), (vb, _): (u64, [f64; 3])| {
            let y = pa[1];
            let curve = s.spline_of_degree(&[[0.0, y, h], [l / 2.0, y, h], [l, y, top(l)]], 2);
            s.add(format_args!("EDGE_CURVE('',#{va},#{vb},#{curve},.T.)"))
        };
        let (ab, dc) = (parabola(self, a, b), parabola(self, d, cc));
        let wavy_curve = self.spline_of_degree(&wavy, 3);
        let pq = self.add(format_args!(
            "EDGE_CURVE('',#{},#{},#{wavy_curve},.T.)",
            p.0, q.0
        ));
        let net = [
            [0.0, 0.0, h],
            [0.0, w, h],
            [l / 2.0, 0.0, h],
            [l / 2.0, w, h],
            [l, 0.0, top(l)],
            [l, w, top(l)],
        ]
        .map(|p| self.point(p));
        let lid = self.add(format_args!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#{},#{}),(#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
            net[0], net[1], net[2], net[3], net[4], net[5]
        ));
        let mut faces = vec![
            self.face(&[(bq, true), (pq, false), (pa, true), (ab, true)], lid),
            self.face(&[(dp, true), (pq, true), (qc, true), (dc, false)], lid),
        ];
        let floor = self.plane(a0.1, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(d0a0, false), (c0d0, false), (b0c0, false), (a0b0, false)],
            floor,
        ));
        let front = self.plane(a0.1, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(a0b0, true), (b0b, true), (ab, false), (a0a, false)],
            front,
        ));
        let back = self.plane(d0.1, [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
        faces.push(self.face(&[(d0d, true), (dc, true), (c0c, false), (c0d0, true)], back));
        let left = self.plane(a0.1, [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
        faces.push(self.face(
            &[
                (a0a, true),
                (pa, false),
                (dp, false),
                (d0d, false),
                (d0a0, true),
            ],
            left,
        ));
        let right = self.plane(b0.1, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        faces.push(self.face(
            &[
                (b0c0, true),
                (c0c, true),
                (qc, false),
                (bq, false),
                (b0b, false),
            ],
            right,
        ));
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")));
        self.add(format_args!("MANIFOLD_SOLID_BREP('split top',#{shell})"))
    }

    /// Like [`Self::split_top_block`], but the splitting edge is a rational cubic B-spline of
    /// `3 * spans + 1` control points (C0 Bézier spans with alternating Möbius weights
    /// `[1, α, α², α³]` / `[α³, α², α, 1]`, which reparameterise each span without moving it off
    /// the top surface z = 10 + 0.003 x²). `spans = 1_728` gives 5,185 control points (#28105).
    pub fn rational_split_top_block(&mut self, spans: usize) -> u64 {
        let (l, w, h, c) = (100.0_f64, 50.0_f64, 10.0_f64, 0.003_f64);
        let top = |x: f64| h + c * x * x;
        let alpha = 1.2_f64;
        let even_w = [1.0, alpha, alpha * alpha, alpha * alpha * alpha];
        let odd_w = [even_w[3], even_w[2], even_w[1], even_w[0]];
        let mut poles = Vec::with_capacity(3 * spans + 1);
        let mut weights = Vec::with_capacity(3 * spans + 1);
        for k in 0..spans {
            let (a, b) = (
                l * k as f64 / spans as f64,
                l * (k + 1) as f64 / spans as f64,
            );
            let xs = [a, (2.0 * a + b) / 3.0, (a + 2.0 * b) / 3.0, b];
            let x2s = [
                a * a,
                (a * a + 2.0 * a * b) / 3.0,
                (2.0 * a * b + b * b) / 3.0,
                b * b,
            ];
            let ws = if k % 2 == 0 { even_w } else { odd_w };
            let start = usize::from(k > 0);
            for j in start..4 {
                let x = xs[j];
                poles.push([
                    x,
                    25.0 + 10.0 * (2.0 * std::f64::consts::TAU * x / l).det_sin(),
                    h + c * x2s[j],
                ]);
                weights.push(ws[j]);
            }
        }
        let (p, q) = (
            [0.0, poles[0][1], top(0.0)],
            [l, poles[poles.len() - 1][1], top(l)],
        );
        let pts = [
            [0.0, 0.0, 0.0],
            [l, 0.0, 0.0],
            [l, w, 0.0],
            [0.0, w, 0.0],
            [0.0, 0.0, top(0.0)],
            [l, 0.0, top(l)],
            [l, w, top(l)],
            [0.0, w, top(0.0)],
            p,
            q,
        ];
        let v: Vec<(u64, [f64; 3])> = pts.iter().map(|p| (self.vertex(*p), *p)).collect();
        let [a0, b0, c0, d0, a, b, cc, d, p, q] =
            [v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9]];
        let (a0b0, b0c0, c0d0, d0a0) = (
            self.line_edge(a0, b0),
            self.line_edge(b0, c0),
            self.line_edge(c0, d0),
            self.line_edge(d0, a0),
        );
        let (a0a, b0b, c0c, d0d) = (
            self.line_edge(a0, a),
            self.line_edge(b0, b),
            self.line_edge(c0, cc),
            self.line_edge(d0, d),
        );
        let (bq, qc, dp, pa) = (
            self.line_edge(b, q),
            self.line_edge(q, cc),
            self.line_edge(d, p),
            self.line_edge(p, a),
        );
        let parabola = |s: &mut Self, (va, pa): (u64, [f64; 3]), (vb, _): (u64, [f64; 3])| {
            let y = pa[1];
            let curve = s.spline_of_degree(&[[0.0, y, h], [l / 2.0, y, h], [l, y, top(l)]], 2);
            s.add(format_args!("EDGE_CURVE('',#{va},#{vb},#{curve},.T.)"))
        };
        let (ab, dc) = (parabola(self, a, b), parabola(self, d, cc));
        let ps: Vec<String> = poles
            .iter()
            .map(|pt| format!("#{}", self.point(*pt)))
            .collect();
        let mults: Vec<String> = (0..=spans)
            .map(|i| if i == 0 || i == spans { "4" } else { "3" }.to_string())
            .collect();
        let knots: Vec<String> = (0..=spans).map(|i| format!("{i}.")).collect();
        let ws: Vec<String> = weights
            .iter()
            .map(|weight| format!("{weight:.16}"))
            .collect();
        let wavy_curve = self.add(format_args!(
            "(BOUNDED_CURVE()B_SPLINE_CURVE(3,({}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS(({}),({}),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({}))REPRESENTATION_ITEM(''))",
            ps.join(","),
            mults.join(","),
            knots.join(","),
            ws.join(","),
        ));
        let pq = self.add(format_args!(
            "EDGE_CURVE('',#{},#{},#{wavy_curve},.T.)",
            p.0, q.0
        ));
        let net = [
            [0.0, 0.0, h],
            [0.0, w, h],
            [l / 2.0, 0.0, h],
            [l / 2.0, w, h],
            [l, 0.0, top(l)],
            [l, w, top(l)],
        ]
        .map(|p| self.point(p));
        let lid = self.add(format_args!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#{},#{}),(#{},#{}),(#{},#{})),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)",
            net[0], net[1], net[2], net[3], net[4], net[5]
        ));
        let mut faces = vec![
            self.face(&[(bq, true), (pq, false), (pa, true), (ab, true)], lid),
            self.face(&[(dp, true), (pq, true), (qc, true), (dc, false)], lid),
        ];
        let floor = self.plane(a0.1, [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(d0a0, false), (c0d0, false), (b0c0, false), (a0b0, false)],
            floor,
        ));
        let front = self.plane(a0.1, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        faces.push(self.face(
            &[(a0b0, true), (b0b, true), (ab, false), (a0a, false)],
            front,
        ));
        let back = self.plane(d0.1, [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
        faces.push(self.face(&[(d0d, true), (dc, true), (c0c, false), (c0d0, true)], back));
        let left = self.plane(a0.1, [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
        faces.push(self.face(
            &[
                (a0a, true),
                (pa, false),
                (dp, false),
                (d0d, false),
                (d0a0, true),
            ],
            left,
        ));
        let right = self.plane(b0.1, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        faces.push(self.face(
            &[
                (b0c0, true),
                (c0c, true),
                (qc, false),
                (bq, false),
                (b0b, false),
            ],
            right,
        ));
        let list: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.add(format_args!("CLOSED_SHELL('',({}))", list.join(",")));
        self.add(format_args!(
            "MANIFOLD_SOLID_BREP('rational split top',#{shell})"
        ))
    }

    /// The file: every item in one shape representation, in millimetres.
    pub fn file(mut self, items: &[u64]) -> String {
        let l = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let a = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let s = self.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
        let u = self.add(format_args!("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-05),#{l},'distance_accuracy_value','')"));
        let c = self.add(format_args!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{l},#{a},#{s}))REPRESENTATION_CONTEXT('',''))"
        ));
        let list: Vec<String> = items.iter().map(|i| format!("#{i}")).collect();
        self.add(format_args!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{c})",
            list.join(",")
        ));
        format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('synthetic','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.text
        )
    }
}

/// The stepped block of #25731 at an uncertainty of 1e-5 mm, written by the issue's CC0 script
/// (`tests/step-regressions/README.md`): the section (0,0) (10,0) (10,2) (5,2) (5,1) (0,1) in
/// (y, z), extruded from x = 0 to 10, 15 mm² × 10 = 150 mm³. `stepped_block_plain.step` has one
/// plain edge where the step face (y = 5) meets the lower top face (z = 1); in the lens files,
/// between x = 4.9999 and 5, that edge is two edges between the same two vertices, a line the top
/// face uses and an arc of radius R (in y = 5, over the top) the step face uses, and a face of the
/// plane y = 5 between them: R = 0.8128 in `stepped_block_lens.step`, and in
/// `stepped_block_wide_lens.step` R = (h² + s²) / 2s = 7.25e-5 for a sagitta s = 2e-5 over the
/// half chord h = 5e-5.
pub const STEPPED_BLOCK_PLAIN: &str = include_str!("../data/stepped_block_plain.step");
pub const STEPPED_BLOCK_LENS: &str = include_str!("../data/stepped_block_lens.step");
pub const STEPPED_BLOCK_WIDE_LENS: &str = include_str!("../data/stepped_block_wide_lens.step");

/// `a_bore_tangent_to_a_floor_imports_whichever_way_its_line_edges_are_paired`'s file (#20534):
/// a 30 × 30 × 12 block with a bore of radius 5 along y tangent to a slot's floor, the line at
/// the tangent written as two coincident edges (`per_side`) or as one edge out and back.
pub fn bore_tangent_to_floor(per_side: bool) -> String {
    let (zc, big, small) = (0.5_f64, 8.0_f64, 5.0_f64);
    let dy = |z: f64| (big * big - (z - zc) * (z - zc)).sqrt();
    let (top, bottom, mid) = (dy(6.0), dy(-6.0), dy(0.0));
    let mut w = Entities::default();
    let vertex = |w: &mut Entities, p: [f64; 3]| (p, w.vertex(p));
    let c = [
        vertex(&mut w, [-15.0, 0.0, -6.0]),
        vertex(&mut w, [-15.0, 0.0, 6.0]),
        vertex(&mut w, [-15.0, 30.0, -6.0]),
        vertex(&mut w, [-15.0, 30.0, 6.0]),
        vertex(&mut w, [15.0, 0.0, -6.0]),
        vertex(&mut w, [15.0, 0.0, 6.0]),
        vertex(&mut w, [15.0, 30.0, -6.0]),
        vertex(&mut w, [15.0, 30.0, 6.0]),
    ];
    let (p2, p4, p6, p8, p10, p12, p14, p16) = (c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]);
    let p18 = vertex(&mut w, [5.0, 15.0 - bottom, -6.0]);
    let p20 = vertex(&mut w, [5.0, 15.0 - top, 6.0]);
    let p22 = vertex(&mut w, [5.0, 15.0 + bottom, -6.0]);
    let p24 = vertex(&mut w, [5.0, 15.0 + top, 6.0]);
    let p26 = vertex(&mut w, [15.0, 15.0 - bottom, -6.0]);
    let p28 = vertex(&mut w, [15.0, 15.0 - top, 6.0]);
    let p30 = vertex(&mut w, [15.0, 15.0 + bottom, -6.0]);
    let p32 = vertex(&mut w, [15.0, 15.0 + top, 6.0]);
    let p34 = vertex(&mut w, [5.0, 15.0 - mid, 0.0]);
    let p36 = vertex(&mut w, [5.0, 15.0 + mid, 0.0]);
    let b0 = vertex(&mut w, [0.0, 0.0, -5.0]);
    let b30 = vertex(&mut w, [0.0, 30.0, -5.0]);
    let line = |w: &mut Entities, a: ([f64; 3], usize), b: ([f64; 3], usize)| {
        let d = [b.0[0] - a.0[0], b.0[1] - a.0[1], b.0[2] - a.0[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let p = w.add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            a.0[0], a.0[1], a.0[2]
        ));
        let dir = w.add(format!(
            "DIRECTION('',({:?},{:?},{:?}))",
            d[0] / len,
            d[1] / len,
            d[2] / len
        ));
        let vec = w.add(format!("VECTOR('',#{dir},{len:?})"));
        let curve = w.add(format!("LINE('',#{p},#{vec})"));
        w.add(format!("EDGE_CURVE('',#{},#{},#{curve},.T.)", a.1, b.1))
    };
    let arc_axis = |w: &mut Entities, x: f64| {
        let a = w.axis([x, 15.0, zc], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        w.add(format!("CIRCLE('',#{a},{big:?})"))
    };
    let (arc5, arc15) = (arc_axis(&mut w, 5.0), arc_axis(&mut w, 15.0));
    let arc = |w: &mut Entities, a: usize, b: usize, circle: usize| {
        w.add(format!("EDGE_CURVE('',#{a},#{b},#{circle},.T.)"))
    };
    let bore_circle = |w: &mut Entities, y: f64| {
        let a = w.axis([0.0, y, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]);
        w.add(format!("CIRCLE('',#{a},{small:?})"))
    };
    let (bc0, bc30) = (bore_circle(&mut w, 0.0), bore_circle(&mut w, 30.0));
    let e65 = line(&mut w, p34, p36);
    let e70 = line(&mut w, p34, p36);
    let e75 = line(&mut w, p24, p20);
    let e81 = arc(&mut w, p36.1, p24.1, arc5);
    let e82 = arc(&mut w, p20.1, p34.1, arc5);
    let e94 = line(&mut w, p22, p18);
    let e100 = arc(&mut w, p34.1, p18.1, arc5);
    let e101 = arc(&mut w, p22.1, p36.1, arc5);
    let e113 = line(&mut w, p4, p12);
    let e118 = line(&mut w, p12, p28);
    let e123 = line(&mut w, p28, p20);
    let e128 = line(&mut w, p32, p24);
    let e133 = line(&mut w, p16, p32);
    let e138 = line(&mut w, p8, p16);
    let e143 = line(&mut w, p4, p8);
    let e164 = line(&mut w, p2, p10);
    let e169 = line(&mut w, p10, p26);
    let e174 = line(&mut w, p26, p18);
    let e179 = line(&mut w, p30, p22);
    let e184 = line(&mut w, p14, p30);
    let e189 = line(&mut w, p6, p14);
    let e194 = line(&mut w, p2, p6);
    let e215 = line(&mut w, p10, p12);
    let e221 = arc(&mut w, p28.1, p26.1, arc15);
    let e233 = line(&mut w, p14, p16);
    let e239 = arc(&mut w, p30.1, p32.1, arc15);
    let e251 = line(&mut w, p6, p8);
    let e256 = line(&mut w, p2, p4);
    let e280 = arc(&mut w, b0.1, b0.1, bc0);
    let e296 = arc(&mut w, b30.1, b30.1, bc30);
    let plane = |w: &mut Entities, o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
        let a = w.axis(o, z, x);
        w.add(format!("PLANE('',#{a})"))
    };
    let face = |w: &mut Entities, bounds: &[&[(usize, bool)]], surface: usize, sense: bool| {
        let mut ids = Vec::new();
        for uses in bounds {
            let oes: Vec<String> = uses
                .iter()
                .map(|&(e, o)| {
                    format!(
                        "#{}",
                        w.add(format!(
                            "ORIENTED_EDGE('',*,*,#{e},.{}.)",
                            if o { "T" } else { "F" }
                        ))
                    )
                })
                .collect();
            let l = w.add(format!("EDGE_LOOP('',({}))", oes.join(",")));
            ids.push(format!("#{}", w.add(format!("FACE_BOUND('',#{l},.T.)"))));
        }
        w.add(format!(
            "ADVANCED_FACE('',({}),#{surface},.{}.)",
            ids.join(","),
            if sense { "T" } else { "F" }
        ))
    };
    let floor = plane(&mut w, [5.0, 15.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    // The line at the tangent: per side, the upper floor and the bore above it share one edge
    // and the lower floor and the bore below the other; otherwise the floors share one and the
    // bore's loop runs out and back on the other.
    let (upper_edge, lower_edge, bore_loop): (usize, usize, [(usize, bool); 2]) = if per_side {
        (e65, e70, [(e65, false), (e70, true)])
    } else {
        (e65, e65, [(e70, true), (e70, false)])
    };
    let upper = face(
        &mut w,
        &[&[(upper_edge, true), (e81, true), (e75, true), (e82, true)]],
        floor,
        true,
    );
    let lower = face(
        &mut w,
        &[&[
            (lower_edge, false),
            (e100, true),
            (e94, false),
            (e101, true),
        ]],
        floor,
        true,
    );
    let top_plane = plane(&mut w, [0.0, 0.0, 6.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let top_face = face(
        &mut w,
        &[&[
            (e113, true),
            (e118, true),
            (e123, true),
            (e75, false),
            (e128, false),
            (e133, false),
            (e138, false),
            (e143, false),
        ]],
        top_plane,
        true,
    );
    let bottom_plane = plane(&mut w, [0.0, 0.0, -6.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let bottom_face = face(
        &mut w,
        &[&[
            (e194, true),
            (e189, true),
            (e184, true),
            (e179, true),
            (e94, true),
            (e174, false),
            (e169, false),
            (e164, false),
        ]],
        bottom_plane,
        true,
    );
    let right = plane(&mut w, [15.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let right_front = face(
        &mut w,
        &[&[(e169, true), (e221, false), (e118, false), (e215, false)]],
        right,
        true,
    );
    let right_back_plane = plane(&mut w, [15.0, 30.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let right_back = face(
        &mut w,
        &[&[(e233, true), (e133, true), (e239, false), (e184, false)]],
        right_back_plane,
        true,
    );
    let left_plane = plane(&mut w, [-15.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let left = face(
        &mut w,
        &[&[(e256, true), (e143, true), (e251, false), (e194, false)]],
        left_plane,
        true,
    );
    let front_plane = plane(&mut w, [0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let front = face(
        &mut w,
        &[
            &[(e164, true), (e215, true), (e113, false), (e256, false)],
            &[(e280, true)],
        ],
        front_plane,
        true,
    );
    let back_plane = plane(&mut w, [0.0, 30.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let back = face(
        &mut w,
        &[
            &[(e251, true), (e138, true), (e233, false), (e189, false)],
            &[(e296, false)],
        ],
        back_plane,
        true,
    );
    let slot_axis = |w: &mut Entities| {
        let a = w.axis([5.0, 15.0, zc], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        w.add(format!("CYLINDRICAL_SURFACE('',#{a},{big:?})"))
    };
    let slot_a = slot_axis(&mut w);
    let wall_a = face(
        &mut w,
        &[&[
            (e101, false),
            (e179, false),
            (e239, true),
            (e128, true),
            (e81, false),
        ]],
        slot_a,
        false,
    );
    let slot_b = slot_axis(&mut w);
    let wall_b = face(
        &mut w,
        &[&[
            (e82, false),
            (e123, false),
            (e221, true),
            (e174, true),
            (e100, false),
        ]],
        slot_b,
        false,
    );
    let bore_axis = w.axis([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]);
    let bore_surface = w.add(format!("CYLINDRICAL_SURFACE('',#{bore_axis},{small:?})"));
    let bore = face(
        &mut w,
        &[&[(e280, false)], &bore_loop, &[(e296, true)]],
        bore_surface,
        false,
    );
    w.solid(&[
        upper,
        lower,
        top_face,
        bottom_face,
        right_front,
        right_back,
        left,
        front,
        back,
        wall_a,
        wall_b,
        bore,
    ])
}

/// `a_circle_edge_between_two_vertices_closer_than_the_tolerance_is_the_arc_between_them`'s
/// can: radius `r`, height `h`, its wall split by two rulings 0.6 µm apart.
pub fn sliver_can(r: f64, h: f64) -> String {
    let delta = 0.6e-3 / r;
    let (c, s) = (r * delta.det_cos(), r * delta.det_sin());
    format!(
        "{HEAD}
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#5=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#6=CARTESIAN_POINT('',(0.,0.,{h:?}));
#7=AXIS2_PLACEMENT_3D('',#6,#2,#3);
#10=CARTESIAN_POINT('',({r:?},0.,0.));
#11=CARTESIAN_POINT('',({c:?},{s:?},0.));
#12=CARTESIAN_POINT('',({r:?},0.,{h:?}));
#13=CARTESIAN_POINT('',({c:?},{s:?},{h:?}));
#14=VERTEX_POINT('',#10);
#15=VERTEX_POINT('',#11);
#16=VERTEX_POINT('',#12);
#17=VERTEX_POINT('',#13);
#20=CIRCLE('',#5,{r:?});
#21=CIRCLE('',#7,{r:?});
#22=VECTOR('',#2,1.);
#23=LINE('',#10,#22);
#24=LINE('',#11,#22);
#30=EDGE_CURVE('',#14,#15,#20,.T.);
#31=EDGE_CURVE('',#15,#14,#20,.T.);
#32=EDGE_CURVE('',#16,#17,#21,.T.);
#33=EDGE_CURVE('',#17,#16,#21,.T.);
#34=EDGE_CURVE('',#14,#16,#23,.T.);
#35=EDGE_CURVE('',#15,#17,#24,.T.);
#40=ORIENTED_EDGE('',*,*,#31,.F.);
#41=ORIENTED_EDGE('',*,*,#30,.F.);
#42=EDGE_LOOP('',(#40,#41));
#43=FACE_OUTER_BOUND('',#42,.T.);
#44=PLANE('',#5);
#45=ADVANCED_FACE('Bottom',(#43),#44,.F.);
#50=ORIENTED_EDGE('',*,*,#32,.T.);
#51=ORIENTED_EDGE('',*,*,#33,.T.);
#52=EDGE_LOOP('',(#50,#51));
#53=FACE_OUTER_BOUND('',#52,.T.);
#54=PLANE('',#7);
#55=ADVANCED_FACE('Top',(#53),#54,.T.);
#60=ORIENTED_EDGE('',*,*,#30,.T.);
#61=ORIENTED_EDGE('',*,*,#35,.T.);
#62=ORIENTED_EDGE('',*,*,#32,.F.);
#63=ORIENTED_EDGE('',*,*,#34,.F.);
#64=EDGE_LOOP('',(#60,#61,#62,#63));
#65=FACE_OUTER_BOUND('',#64,.T.);
#66=CYLINDRICAL_SURFACE('',#5,{r:?});
#67=ADVANCED_FACE('Sliver',(#65),#66,.T.);
#70=ORIENTED_EDGE('',*,*,#31,.T.);
#71=ORIENTED_EDGE('',*,*,#34,.T.);
#72=ORIENTED_EDGE('',*,*,#33,.F.);
#73=ORIENTED_EDGE('',*,*,#35,.F.);
#74=EDGE_LOOP('',(#70,#71,#72,#73));
#75=FACE_OUTER_BOUND('',#74,.T.);
#77=ADVANCED_FACE('Wall',(#75),#66,.T.);
#80=CLOSED_SHELL('',(#45,#55,#67,#77));
#81=MANIFOLD_SOLID_BREP('Can',#80);
#82=SHAPE_REPRESENTATION('',(#81),$);
{TAIL}"
    )
}

/// `a_degenerate_toroidal_band_imports_as_a_closed_body`'s file (#8270): the outer part of the
/// spindle torus of major 2 and minor 3 between z = ±1, closed by two flat caps.
pub fn degenerate_toroidal_band() -> String {
    let rim = 2.0 + 8f64.sqrt();
    let mut t = String::from(HEAD);
    t += "#1=DIRECTION('',(0.,0.,1.));\n#2=DIRECTION('',(1.,0.,0.));\n#3=DIRECTION('',(0.,0.,-1.));\n";
    t += "#4=CARTESIAN_POINT('',(0.,0.,0.));\n#5=AXIS2_PLACEMENT_3D('',#4,#1,#2);\n#6=DEGENERATE_TOROIDAL_SURFACE('',#5,2.,3.,.T.);\n";
    // The rims, each a circle about Z with one vertex at x = rim, and the caps' planes.
    for (n, z, normal) in [(10, 1.0, 1), (20, -1.0, 3)] {
        t += &format!(
            "#{n}=CARTESIAN_POINT('',(0.,0.,{z:.1}));\n#{}=AXIS2_PLACEMENT_3D('',#{n},#1,#2);\n",
            n + 1
        );
        t += &format!(
            "#{}=CIRCLE('',#{},{rim:.16});\n#{}=CARTESIAN_POINT('',({rim:.16},0.,{z:.1}));\n",
            n + 2,
            n + 1,
            n + 3
        );
        t += &format!(
            "#{}=VERTEX_POINT('',#{});\n#{}=EDGE_CURVE('',#{},#{},#{},.T.);\n",
            n + 4,
            n + 3,
            n + 5,
            n + 4,
            n + 4,
            n + 2
        );
        t += &format!(
            "#{}=AXIS2_PLACEMENT_3D('',#{n},#{normal},#2);\n#{}=PLANE('',#{});\n",
            n + 6,
            n + 7,
            n + 6
        );
    }
    // The band: its upper rim against the circle's sense, its lower rim with it. Each cap: its rim
    // in the sense that runs counterclockwise seen from outside.
    t += "#30=ORIENTED_EDGE('',*,*,#15,.F.);\n#31=EDGE_LOOP('',(#30));\n#32=FACE_OUTER_BOUND('',#31,.T.);\n";
    t += "#33=ORIENTED_EDGE('',*,*,#25,.T.);\n#34=EDGE_LOOP('',(#33));\n#35=FACE_BOUND('',#34,.T.);\n#36=ADVANCED_FACE('',(#32,#35),#6,.T.);\n";
    t += "#40=ORIENTED_EDGE('',*,*,#15,.T.);\n#41=EDGE_LOOP('',(#40));\n#42=FACE_OUTER_BOUND('',#41,.T.);\n#43=ADVANCED_FACE('',(#42),#17,.T.);\n";
    t += "#44=ORIENTED_EDGE('',*,*,#25,.F.);\n#45=EDGE_LOOP('',(#44));\n#46=FACE_OUTER_BOUND('',#45,.T.);\n#47=ADVANCED_FACE('',(#46),#27,.T.);\n";
    t += "#50=CLOSED_SHELL('',(#36,#43,#47));\n#51=MANIFOLD_SOLID_BREP('Band',#50);\n#52=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#51),#70);\n";
    t += &context(70, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    t
}

/// `a_face_no_shell_lists_is_a_one_face_sheet`'s file: a bare `FACE_SURFACE` of a triangle.
pub fn bare_triangle_face() -> String {
    format!(
        "{HEAD}
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('model','3D'));
#3=CARTESIAN_POINT('',(0.,0.,0.));
#4=CARTESIAN_POINT('',(9.,0.,0.));
#5=CARTESIAN_POINT('',(0.,7.,0.));
#6=POLY_LOOP('',(#3,#4,#5));
#7=FACE_OUTER_BOUND('',#6,.T.);
#8=DIRECTION('',(0.,0.,1.));
#9=DIRECTION('',(1.,0.,0.));
#10=AXIS2_PLACEMENT_3D('',#3,#8,#9);
#11=PLANE('',#10);
#12=FACE_SURFACE('',(#7),#11,.T.);
{TAIL}"
    )
}

/// `a_face_winding_two_turns_round_its_cylinder_imports_whole`'s wire: rectangular section
/// (radius `inner` to `outer`, `height` high) wound `turns` turns rising `pitch` a turn.
pub fn two_turn_wire(outer: f64, inner: f64, pitch: f64, height: f64, turns: usize) -> String {
    use std::f64::consts::TAU;
    let rise = pitch / TAU;
    let arcs = turns * 24;
    let step = TAU * turns as f64 / arcs as f64;
    let top = pitch * turns as f64;
    let mut t = String::from(HEAD);
    t += "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n#3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n";
    t += "#5=CYLINDRICAL_SURFACE('',#4,3.);\n#6=CYLINDRICAL_SURFACE('',#4,2.);\n";
    // The control points of the helix of `radius` from angle 0 at height `lift`.
    let controls = |radius: f64, lift: f64| -> Vec<[f64; 3]> {
        let point = |angle: f64| {
            [
                radius * angle.det_cos(),
                radius * angle.det_sin(),
                rise * angle + lift,
            ]
        };
        let slope = |angle: f64| [-radius * angle.det_sin(), radius * angle.det_cos(), rise];
        let mut points = vec![point(0.0)];
        for k in 0..arcs {
            let (a, b) = (k as f64 * step, (k + 1) as f64 * step);
            let (pa, pb, ta, tb) = (point(a), point(b), slope(a), slope(b));
            points.push(std::array::from_fn(|i| pa[i] + step / 3.0 * ta[i]));
            points.push(std::array::from_fn(|i| pb[i] - step / 3.0 * tb[i]));
            points.push(pb);
        }
        points
    };
    let mults: Vec<String> = (0..=arcs)
        .map(|k| if k == 0 || k == arcs { "4" } else { "3" }.to_string())
        .collect();
    let knots: Vec<String> = (0..=arcs)
        .map(|k| format!("{:.16}", k as f64 / arcs as f64))
        .collect();
    let mut next = 1000;
    // A helix as a curve: its points, then the curve over them.
    let mut helix = |t: &mut String, radius: f64, lift: f64| {
        let first = next;
        for c in controls(radius, lift) {
            *t += &format!(
                "#{next}=CARTESIAN_POINT('',({:.16},{:.16},{:.16}));\n",
                c[0], c[1], c[2]
            );
            next += 1;
        }
        let list: Vec<String> = (first..next).map(|i| format!("#{i}")).collect();
        *t += &format!(
            "#{next}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.);\n",
            list.join(","),
            mults.join(","),
            knots.join(",")
        );
        next += 1;
        next - 1
    };
    let (outer_low, outer_high) = (helix(&mut t, outer, 0.0), helix(&mut t, outer, height));
    let (inner_low, inner_high) = (helix(&mut t, inner, 0.0), helix(&mut t, inner, height));
    // The surface ruled from the helix of the inner radius to the one of the outer at `lift`.
    let mut ruled = |t: &mut String, lift: f64| {
        let mut rows = Vec::new();
        for (p, q) in controls(inner, lift).iter().zip(controls(outer, lift)) {
            let mut pair = Vec::new();
            for c in [*p, q] {
                *t += &format!(
                    "#{next}=CARTESIAN_POINT('',({:.16},{:.16},{:.16}));\n",
                    c[0], c[1], c[2]
                );
                pair.push(format!("#{next}"));
                next += 1;
            }
            rows.push(format!("({})", pair.join(",")));
        }
        *t += &format!(
            "#{next}=B_SPLINE_SURFACE_WITH_KNOTS('',3,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,({}),(2,2),({}),(0.,1.),.UNSPECIFIED.);\n",
            rows.join(","),
            mults.join(","),
            knots.join(",")
        );
        next += 1;
        next - 1
    };
    let (bottom_surface, top_surface) = (ruled(&mut t, 0.0), ruled(&mut t, height));
    // Vertices: from 10 the outer ones (low start, high start, low end, high end), from 20 the inner.
    for (base, radius) in [(10, outer), (20, inner)] {
        for (i, z) in [0.0, height, top, top + height].into_iter().enumerate() {
            t += &format!(
                "#{}=CARTESIAN_POINT('',({radius:.16},0.,{z:.16}));\n#{}=VERTEX_POINT('',#{});\n",
                base + 2 * i,
                base + 2 * i + 1,
                base + 2 * i
            );
        }
    }
    t += "#30=VECTOR('',#2,1.);\n#31=DIRECTION('',(1.,0.,0.));\n#32=VECTOR('',#31,1.);\n";
    t += "#33=LINE('',#10,#30);\n#34=LINE('',#14,#30);\n#35=LINE('',#20,#30);\n#36=LINE('',#24,#30);\n";
    t += "#37=LINE('',#20,#32);\n#38=LINE('',#22,#32);\n#39=LINE('',#24,#32);\n#40=LINE('',#26,#32);\n";
    // Edges 41 to 44 the helices (outer low, outer high, inner low, inner high), 45 to 48 the
    // lines up the axis (outer start, outer end, inner start, inner end), 49 to 52 the radial lines
    // (bottom start, top start, bottom end, top end).
    t += &format!(
        "#41=EDGE_CURVE('',#11,#15,#{outer_low},.T.);\n#42=EDGE_CURVE('',#13,#17,#{outer_high},.T.);\n#43=EDGE_CURVE('',#21,#25,#{inner_low},.T.);\n#44=EDGE_CURVE('',#23,#27,#{inner_high},.T.);\n"
    );
    t += "#45=EDGE_CURVE('',#11,#13,#33,.T.);\n#46=EDGE_CURVE('',#15,#17,#34,.T.);\n#47=EDGE_CURVE('',#21,#23,#35,.T.);\n#48=EDGE_CURVE('',#25,#27,#36,.T.);\n";
    t += "#49=EDGE_CURVE('',#21,#11,#37,.T.);\n#50=EDGE_CURVE('',#23,#13,#38,.T.);\n#51=EDGE_CURVE('',#25,#15,#39,.T.);\n#52=EDGE_CURVE('',#27,#17,#40,.T.);\n";
    // An edge's uses: 101 + 2·(edge − 41) along it, the next one against it.
    for e in 41..=52 {
        let o = 101 + 2 * (e - 41);
        t += &format!(
            "#{o}=ORIENTED_EDGE('',*,*,#{e},.T.);\n#{}=ORIENTED_EDGE('',*,*,#{e},.F.);\n",
            o + 1
        );
    }
    let (along, against) = (|e: usize| 101 + 2 * (e - 41), |e: usize| 102 + 2 * (e - 41));
    // The planes at the wire's start (facing -y) and end (facing +y).
    t += "#60=DIRECTION('',(0.,-1.,0.));\n#61=AXIS2_PLACEMENT_3D('',#1,#60,#31);\n#62=PLANE('',#61);\n";
    t += &format!(
        "#63=CARTESIAN_POINT('',(0.,0.,{top:.16}));\n#64=DIRECTION('',(0.,1.,0.));\n#65=AXIS2_PLACEMENT_3D('',#63,#64,#31);\n#66=PLANE('',#65);\n"
    );
    // Each face: its surface, whether its normal is the surface's, and its loop.
    let faces = [
        (5, true, [along(41), along(46), against(42), against(45)]),
        (6, false, [along(47), along(44), against(48), against(43)]),
        (
            bottom_surface,
            true,
            [along(43), along(51), against(41), against(49)],
        ),
        (
            top_surface,
            false,
            [along(50), along(42), against(52), against(44)],
        ),
        (62, true, [along(49), along(45), against(50), against(47)]),
        (66, true, [along(48), along(52), against(46), against(51)]),
    ];
    let mut shell = Vec::new();
    for (i, (surface, same_sense, uses)) in faces.into_iter().enumerate() {
        let n = 200 + 10 * i;
        let list: Vec<String> = uses.iter().map(|u| format!("#{u}")).collect();
        let sense = if same_sense { ".T." } else { ".F." };
        t += &format!(
            "#{n}=EDGE_LOOP('',({}));\n#{}=FACE_OUTER_BOUND('',#{n},.T.);\n#{}=ADVANCED_FACE('',(#{}),#{surface},{sense});\n",
            list.join(","),
            n + 1,
            n + 2,
            n + 1
        );
        shell.push(format!("#{}", n + 2));
    }
    t += &format!(
        "#300=CLOSED_SHELL('',({}));\n#301=MANIFOLD_SOLID_BREP('Wire',#300);\n#302=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#301),#310);\n",
        shell.join(",")
    );
    t += &context(310, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    t
}

/// `a_planar_face_with_a_slit_for_an_inner_bound_keeps_the_solid_closed`'s cube: the unit cube
/// whose top face has a second bound, one edge used `first` then `second`.
pub fn cube_with_slit(first: &str, second: &str) -> String {
    let mut entities = cube_entities();
    // The top face is #431: its outer bound #426 on the plane #430. The slit lies on it at z = 1.
    entities = entities.replace(
        "#431=ADVANCED_FACE('',(#426),#430,.T.);",
        "#431=ADVANCED_FACE('',(#426,#2005),#430,.T.);",
    );
    entities += "#2000=CARTESIAN_POINT('',(0.3,0.5,1.));\n#2001=VERTEX_POINT('',#2000);\n#2002=CARTESIAN_POINT('',(0.7,0.5,1.));\n#2003=VERTEX_POINT('',#2002);\n";
    entities += "#2010=DIRECTION('',(1.,0.,0.));\n#2011=VECTOR('',#2010,1.);\n#2012=LINE('',#2000,#2011);\n#2013=EDGE_CURVE('',#2001,#2003,#2012,.T.);\n";
    entities += &format!(
        "#2020=ORIENTED_EDGE('',*,*,#2013,{first});\n#2021=ORIENTED_EDGE('',*,*,#2013,{second});\n#2004=EDGE_LOOP('',(#2020,#2021));\n#2005=FACE_BOUND('',#2004,.T.);\n"
    );
    entities += &context(10, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    entities += "#9=ADVANCED_BREP_SHAPE_REPRESENTATION('Slit',(#101),#10);\n";
    format!("{HEAD}{entities}{TAIL}")
}

/// `a_ruled_spline_face_whose_side_shrinks_to_a_point_imports`'s panel (#14406): the face ruled
/// (2 × 1) between the quadratics `a` and `c`, which both start at the origin.
pub fn ruled_panel(a: [[f64; 3]; 3], c: [[f64; 3]; 3]) -> String {
    let mut t = String::from(HEAD);
    let point = |n: u64, p: [f64; 3]| {
        format!(
            "#{n}=CARTESIAN_POINT('',({:.6},{:.6},{:.6}));\n",
            p[0], p[1], p[2]
        )
    };
    // Vertices: the origin twice (#3 and #4), A's end and C's end.
    t += &(point(1, a[0]) + &point(2, a[2]) + &point(5, c[2]) + &point(6, c[0]));
    t += "#3=VERTEX_POINT('',#1);\n#4=VERTEX_POINT('',#6);\n#7=VERTEX_POINT('',#2);\n#8=VERTEX_POINT('',#5);\n";
    // A from #3 to #7, the straight side from #7 to #8, C from #4 to #8 (used backwards).
    t += &(point(10, a[0]) + &point(11, a[1]) + &point(12, a[2]));
    t += "#13=B_SPLINE_CURVE_WITH_KNOTS('',2,(#10,#11,#12),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.PIECEWISE_BEZIER_KNOTS.);\n";
    t += &(point(14, a[2]) + &point(15, c[2]));
    t += "#16=B_SPLINE_CURVE_WITH_KNOTS('',1,(#14,#15),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.PIECEWISE_BEZIER_KNOTS.);\n";
    t += &(point(17, c[0]) + &point(18, c[1]) + &point(19, c[2]));
    t += "#20=B_SPLINE_CURVE_WITH_KNOTS('',2,(#17,#18,#19),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.PIECEWISE_BEZIER_KNOTS.);\n";
    t += "#21=EDGE_CURVE('',#3,#7,#13,.T.);\n#22=EDGE_CURVE('',#7,#8,#16,.T.);\n#23=EDGE_CURVE('',#4,#8,#20,.T.);\n";
    t += "#24=ORIENTED_EDGE('',*,*,#21,.T.);\n#25=ORIENTED_EDGE('',*,*,#22,.T.);\n#26=ORIENTED_EDGE('',*,*,#23,.F.);\n";
    t += "#27=EDGE_LOOP('',(#24,#25,#26));\n#28=FACE_BOUND('',#27,.T.);\n";
    // The surface: rows along u (A's and C's control points side by side), v from A to C.
    for (i, (p, q)) in a.iter().zip(&c).enumerate() {
        t += &(point(30 + 2 * i as u64, *p) + &point(31 + 2 * i as u64, *q));
    }
    t += "#40=B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#30,#31),(#32,#33),(#34,#35)),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.PIECEWISE_BEZIER_KNOTS.);\n";
    t += "#41=ADVANCED_FACE('',(#28),#40,.T.);\n#42=OPEN_SHELL('',(#41));\n#43=SHELL_BASED_SURFACE_MODEL('Panel',(#42));\n";
    t += "#44=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#43),#70);\n";
    t += &context(70, "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    t += TAIL;
    t
}
