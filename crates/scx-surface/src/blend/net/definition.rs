// Written for solidcorex. Apache-2.0.
//! The blend's definition and its partials to second order at a point of its net
//! ([`BlendNet::definition_jet`]): the pin's `SmProceduralBlend::EvaluateDefinition`
//! (`blend::fillet_section::definition::evaluate_definition`, with `ls`, `lt` at most 2), which
//! its `surface::face_evaluation::principal_curvatures` reads through
//! `Surface::evaluate_geometric`, so a blend face's curvatures are its definition's, not its
//! net's (row PF5633).
//!
//! As the pin: one station solve at the spine parameter `t` (Newton's root from the rails'
//! seeds, [`station::sampled`]), then the station's series in `t` about it, then the section
//! exact in `tau`. Here the series is the one a sampled knot of the net reads ([`point_over`],
//! [`station_solved_on`]: the pin's `solve_after`, and on a spine knot the side `side` picks,
//! a foot on a support's knot line read on that side's piece, [`knot_lines`]), and the
//! section's homogeneous control points are [`exact_controls`]' over that series, so the
//! partials are the definition's to rounding: `d[i][j] = d^(i+j) S / dt^i dtau^j`, the control
//! points' Taylor coefficient `i` times `i!` and the section's Bernstein form differentiated `j`
//! times in `tau`, the rational form's partials by Leibniz's rule on `w S = A`.
//!
//! Pin-shape: the pin carries the series in `(sigma, dt)` as a truncated bivariate Taylor
//! model (`T2Of`) and the section's functions `phi_ik(t)` as series in `dt`; here the section's
//! control points are the series in `t` the net's certificate already builds, and the section's
//! own form in `tau` is differentiated in closed form (its Bernstein differences). The same
//! partials, one series solve fewer to port.
//!
//! Nothing is proved: the middles of the series' coefficients, as the pin's `f64` series. Not
//! sampled either: an evaluation of the definition at one point, exact to the rounding and the
//! station's Newton residual, as any surface's jet.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::super::section::SectionMemo;
use super::{
    BlendNet, Hom, Layout, Leader, OFF_LINES, Radii, breaks, exact_controls, feet_x, knot_lines,
    point_over, station, station_solved_on,
};

/// The series order the station is solved to: coefficients `0..=3` worked, one past the
/// second partial along `t`, as the pin's `ts = ls + 1` for the touch circle's `m'` (its
/// centre's first derivative, whose second the section's second partial reads).
const DEFINITION_ORDER: usize = 4;

/// A blend's definition and its partials to second order: `d[i][j] = d^(i+j) S / du^i dv^j`.
pub type DefinitionJet = [[Vec3; 3]; 3];

impl BlendNet {
    /// The blend's definition at the net's `(u, v)` and its partials to second order in the
    /// net's own `(u, v)` (module docs): the station at the spine parameter `t` the net's `u`
    /// reads through its leader ([`BlendNet::leader`]), the section at `tau = v`, and on a
    /// revolution net ([`Leader::Arcs`], `t` the spine's angle) the partials in `t` carried to
    /// `u` by the arcs' parameter's own derivatives. `side` picks the side of a spine knot the
    /// station is read on, as the net's spans at a knot read each side's.
    ///
    /// `None` where the station is not found or its series is not reached (a station the
    /// net's own knots read as differences there, [`super::sampled_knot`]), or a weight
    /// vanishes.
    #[must_use]
    pub fn definition_jet(&self, u: f64, v: f64, side: Approach) -> Option<DefinitionJet> {
        let blend = self.blend();
        if blend.hold_line().is_some() {
            return None;
        }
        let t = self.leader().t(u);
        let s = station::sampled(blend, t).ok()?;
        let x = feet_x(&s);
        let origin = s.centre - Point3::ORIGIN;
        let lines = if breaks::at_spine_knot(blend.spine(), t) {
            knot_lines(blend, t, side, x)
        } else {
            OFF_LINES
        };
        let ov = point_over(blend, t, side, x, lines)?;
        let sol = station_solved_on(blend, Ivl::from(t), side, x, lines, &ov, DEFINITION_ORDER)?;
        let c = exact_controls(
            blend,
            self.layout,
            &sol,
            origin,
            Radii::Apart,
            &mut SectionMemo::new(),
        )
        .ok()?;
        if c.len() != self.layout.controls() {
            return None;
        }
        let d = section_jet(self.layout, &c, v, origin)?;
        match self.leader() {
            Leader::Spine => Some(d),
            // `t = T(u)` the inverse of the arcs' parameter `U(t)`: `T' = 1 / U'`,
            // `T'' = -U'' / U'^3`, so `S_u = T' S_t` and `S_uu = T'^2 S_tt + T'' S_t`
            Leader::Arcs(a) => {
                let (_, [u1, u2]) = a.parameter_jet::<f64, 2>(t, side);
                let t1 = 1.0 / u1;
                let t2 = -u2 * t1 * t1 * t1;
                let [r0, r1, r2] = d;
                let row1 = r1.map(|p| p * t1);
                let mut row2 = r2;
                for (p, q) in row2.iter_mut().zip(r1) {
                    *p = *p * (t1 * t1) + q * t2;
                }
                let d = [r0, row1, row2];
                d.iter().flatten().all(|p| p.is_finite()).then_some(d)
            }
        }
    }
}

/// The section's rational form over the control points' series `c` (about `origin`) at
/// `tau`, with its partials to second order in the series' variable and in `tau`.
fn section_jet(
    layout: Layout,
    c: &[Hom<super::ser::Ser>],
    tau: f64,
    origin: Vec3,
) -> Option<DefinitionJet> {
    // the piece `tau` lies on, its own parameter and that parameter's rate in `tau`
    let (pts, s, rate) = match layout {
        Layout::TwoArcs if tau <= 0.5 => (c.get(..3)?, 2.0 * tau, 2.0),
        Layout::TwoArcs => (c.get(2..)?, 2.0 * tau - 1.0, 2.0),
        _ => (c, tau, 1.0),
    };
    // h[a][b]: the homogeneous point's partial `a` in t (coefficient `a` times `a!`) and `b`
    // in tau
    let h: [[[f64; 4]; 3]; 3] = core::array::from_fn(|a| {
        let fact = if a == 2 { 2.0 } else { 1.0 };
        let q: Vec<[f64; 4]> = pts
            .iter()
            .map(|p| p.each_ref().map(|x| x.at(a).mid() * fact))
            .collect();
        core::array::from_fn(|b| {
            let scale = (0..b).fold(1.0_f64, |m, _| m * rate);
            bezier_derivative(&q, s, b).map(|x| x * scale)
        })
    });
    let at = |a: usize, b: usize| h.get(a).and_then(|r| r.get(b)).copied();
    let w0 = at(0, 0)?[3];
    if !(w0.is_finite() && w0 != 0.0) {
        return None;
    }
    // w S = A: S_ab = (A_ab - sum over (i, j) != (0, 0) of C(a, i) C(b, j) w_ij S_(a-i)(b-j)) / w
    let binom = |n: usize, k: usize| if n == 2 && k == 1 { 2.0 } else { 1.0 };
    let mut d = [[Vec3::new(0.0, 0.0, 0.0); 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            let [x, y, z, _] = at(a, b)?;
            let mut num = Vec3::new(x, y, z);
            for i in 0..=a {
                for j in 0..=b {
                    if i == 0 && j == 0 {
                        continue;
                    }
                    let lower = d.get(a - i).and_then(|r| r.get(b - j)).copied()?;
                    num -= lower * (binom(a, i) * binom(b, j) * at(i, j)?[3]);
                }
            }
            *d.get_mut(a).and_then(|r| r.get_mut(b))? = num * (1.0 / w0);
        }
    }
    d[0][0] += origin;
    d.iter().flatten().all(|p| p.is_finite()).then_some(d)
}

/// The `b`-th derivative at `s` of the Bézier form over `q` (homogeneous points): `p! / (p -
/// b)!` times the form of degree `p - b` over the `b`-th differences, zero past the degree.
fn bezier_derivative(q: &[[f64; 4]], s: f64, b: usize) -> [f64; 4] {
    let Some(p) = q.len().checked_sub(1) else {
        return [f64::NAN; 4];
    };
    if b > p {
        return [0.0; 4];
    }
    let pair = |w: &[[f64; 4]], f: &dyn Fn(f64, f64) -> f64| -> [f64; 4] {
        match w {
            [x, y] => {
                let mut out = [0.0; 4];
                for ((o, a), b) in out.iter_mut().zip(x).zip(y) {
                    *o = f(*a, *b);
                }
                out
            }
            _ => [f64::NAN; 4],
        }
    };
    let mut diff: Vec<[f64; 4]> = q.to_vec();
    let mut scale = 1.0;
    for k in 0..b {
        scale *= (p - k) as f64;
        diff = diff.windows(2).map(|w| pair(w, &|x, y| y - x)).collect();
    }
    // de Casteljau
    while diff.len() > 1 {
        diff = diff
            .windows(2)
            .map(|w| pair(w, &|x, y| (1.0 - s) * x + s * y))
            .collect();
    }
    diff.first().map_or([f64::NAN; 4], |p| p.map(|x| x * scale))
}
