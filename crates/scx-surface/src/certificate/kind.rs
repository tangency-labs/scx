// Written for solidcorex. Apache-2.0.
//! The surface certificate: a NURBS surface within a bound of a plane, cylinder, cone, sphere
//! or torus (SU7's recognition certificate, moved here and shared; [`crate::recognize`]'s
//! module docs give the bounds).

use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;

use scx_algo::bernstein::Bounded;

use super::{EPS, Proof, defect, forms, local_net, max_ratio, sq, widen};
use crate::balance::{Balance, scaled};
use crate::cone::Cone;
use crate::cylinder::Cylinder;
use crate::error::SurfaceError;
use crate::nurbs_invert::{Hb, halved, patches, up};
use crate::plane::Plane;
use crate::sphere::Sphere;
use crate::surface::Surface;
use crate::torus::Torus;

/// The most pieces [`on_analytic`] bounds in all (research 75 R6: a fixed amount; past it
/// the surface is undecided).
const MAX_PIECES: usize = 1 << 16;
/// A piece with a corner within this share of the accuracy is not halved further: the bound
/// tends to the piece's largest distance as it is halved, but too slowly there to end.
const NEAR: f64 = 1.0 / 64.0;

/// An exact analytic surface a certificate compares a NURBS surface with.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Analytic {
    /// A plane.
    Plane(Plane),
    /// A cylinder.
    Cylinder(Cylinder),
    /// A cone (both nappes; a proof is of the nearer).
    Cone(Cone),
    /// A sphere.
    Sphere(Sphere),
    /// A torus.
    Torus(Torus),
}

impl Analytic {
    /// The analytic kind `s` is, or `None` for a NURBS or procedural surface.
    #[must_use]
    pub fn of(s: &Surface) -> Option<Self> {
        Some(match s {
            Surface::Plane(k) => Self::Plane(*k),
            Surface::Cylinder(k) => Self::Cylinder(*k),
            Surface::Cone(k) => Self::Cone(*k),
            Surface::Sphere(k) => Self::Sphere(*k),
            Surface::Torus(k) => Self::Torus(*k),
            Surface::Nurbs(_) | Surface::Procedural(_) => return None,
        })
    }

    fn placed(&self) -> Placed {
        let axes = |a: crate::common::Axes| (a.o, [a.x, a.y, a.z]);
        let (local, (origin, axes)) = match self {
            Self::Plane(k) => {
                let f = k.frame();
                (
                    Local::Plane,
                    (f.origin(), [f.x().as_vec(), f.y().as_vec(), f.z().as_vec()]),
                )
            }
            Self::Cylinder(k) => (Local::Cylinder { r: k.radius().mm() }, axes(k.axes())),
            Self::Sphere(k) => (Local::Sphere { r: k.radius().mm() }, axes(k.axes())),
            Self::Torus(k) => (
                Local::Torus {
                    big: k.major().mm(),
                    small: k.minor().mm(),
                },
                axes(k.axes()),
            ),
            Self::Cone(k) => {
                // `rho = r + k z`; a negative slope is the same cone about the opposite axis.
                let (o, [x, y, z]) = axes(k.axes());
                let (s, r) = (k.slope(), k.radius().mm());
                if s < 0.0 {
                    (Local::Cone { r, k: -s }, (o, [x, y, z * -1.0]))
                } else {
                    (Local::Cone { r, k: s }, (o, [x, y, z]))
                }
            }
        };
        Placed {
            local,
            origin,
            axes,
        }
    }
}

/// Whether every point of the NURBS surface `n` lies within `tol` of `kind` (research 75
/// §6.5's `rebuild_analytic`; SU7's certificate). The caller restricts `n` to the face's
/// extent first. Over each Bezier patch, in the kind's frame, the kind's implicit form in
/// the patch's homogeneous coordinates is a Bernstein form with a running error bound, and
/// the distance is bounded by its coefficients ([`crate::recognize`]'s module docs). A piece
/// whose bound is above `tol` is halved; a corner (a point of the surface) farther than
/// `tol` past its rounding refutes, with its parameters as the witness.
///
/// Each piece is one unit of `budget` and polls `stop`; past `2^16` pieces the surface is
/// [`Proof::Undecided`].
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set, and [`SurfaceError::Defect`] where a Bernstein form cannot be built (a degree
/// past [`scx_algo::bernstein::MAX_DEGREE`]).
pub fn on_analytic(
    n: &NurbsSurface<3>,
    kind: &Analytic,
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof<Point2>, SurfaceError> {
    prove(n, &kind.placed(), tol.reveal_length().mm(), budget, stop)
}

/// The kind in its frame, as the certificate reads it (world units).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Local {
    Plane,
    Sphere { r: f64 },
    Cylinder { r: f64 },
    Cone { r: f64, k: f64 },
    Torus { big: f64, small: f64 },
}

/// A kind and its frame: `origin` and the axes `x`, `y` and `z` (the kind's `z` its axis).
pub(crate) struct Placed {
    pub(crate) local: Local,
    pub(crate) origin: Point3,
    pub(crate) axes: [Vec3; 3],
}

/// [`on_analytic`] for a placed kind and an accuracy `acc` at least 0.
pub(crate) fn prove(
    n: &NurbsSurface<3>,
    placed: &Placed,
    acc: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof<Point2>, SurfaceError> {
    let mut worst = 0.0_f64;
    let mut reach = 0.0_f64;
    // Over the pieces left unproved: the largest bound, `None` where one has none.
    let mut open: Option<Option<f64>> = None;
    let mut pieces = 0_usize;
    for patch in patches(n) {
        let net = local_net(&patch.net, placed.origin, placed.axes);
        for (h, _) in &net {
            reach = reach.max((h[0].abs() + h[1].abs() + h[2].abs()) / h[3]);
        }
        // A patch whose weights fall steeply is bounded in its balanced form, the same
        // image (row `PF1835`); its pieces are then labelled by their fraction of the patch
        // and a witness is taken back to the surface's parameters.
        let (du, dv) = patch.degrees;
        let balanced = Balance::of((du + 1, dv + 1), [true; 2], |i, j| {
            net.get(i * (dv + 1) + j).map(|(h, _)| h[3])
        })
        .and_then(|b| balanced_net(&net, dv, b).map(|n| (b, n)));
        let (balance, start) = match balanced {
            Some((b, n)) => (Some(b), (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0), n)),
            None => (None, (patch.lo, patch.hi, net)),
        };
        let mut stack = vec![start];
        while let Some((lo, hi, net)) = stack.pop() {
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            pieces += 1;
            let (b, halve, split) = match piece_bound(&placed.local, &net, patch.degrees, acc)? {
                Verdict::Refuted { corner, by } => {
                    let at = match corner {
                        0 => lo,
                        1 => Point2::new(hi.x, lo.y),
                        2 => Point2::new(lo.x, hi.y),
                        _ => hi,
                    };
                    let at = balance.map_or(at, |b| b.param(at, patch.lo, patch.hi));
                    return Ok(Proof::Refuted {
                        at,
                        by: Length::from_mm(by),
                    });
                }
                Verdict::Bounded {
                    bound,
                    halve,
                    split,
                } => (bound, halve, split),
            };
            if let Some(b) = b
                && b <= acc
            {
                worst = worst.max(b);
                continue;
            }
            let m = lo.midpoint(hi);
            let su = lo.x < m.x && m.x < hi.x && split != Split::One(false);
            let sv = lo.y < m.y && m.y < hi.y && split != Split::One(true);
            if !(halve && (su || sv) && pieces < MAX_PIECES) {
                open = Some(match (open, b) {
                    (None, b) => b,
                    (Some(Some(l)), Some(b)) => Some(l.max(b)),
                    (Some(_), _) => None,
                });
                continue;
            }
            let mut parts = vec![(lo, hi, net)];
            if su {
                parts = parts
                    .into_iter()
                    .flat_map(|(lo, hi, net)| {
                        let (a, b) = halved(&net, patch.degrees, true);
                        [
                            (lo, Point2::new(m.x, hi.y), a),
                            (Point2::new(m.x, lo.y), hi, b),
                        ]
                    })
                    .collect();
            }
            if sv {
                parts = parts
                    .into_iter()
                    .flat_map(|(lo, hi, net)| {
                        let (a, b) = halved(&net, patch.degrees, false);
                        [
                            (lo, Point2::new(hi.x, m.y), a),
                            (Point2::new(lo.x, m.y), hi, b),
                        ]
                    })
                    .collect();
            }
            // Last pushed is first taken: the lowest corner first.
            stack.extend(parts.into_iter().rev());
        }
    }
    // The rounding of the frame's axes: `16 eps` of the frame's size.
    let sizes = match placed.local {
        Local::Plane => 0.0,
        Local::Sphere { r } | Local::Cylinder { r } | Local::Cone { r, .. } => r,
        Local::Torus { big, small } => big + small,
    };
    let total = |b: f64| Length::from_mm(up(b + 16.0 * EPS * (reach + sizes)));
    Ok(match open {
        Some(b) => Proof::Undecided {
            bound: b.map(|b| total(b.max(worst))),
        },
        None if total(worst).mm() <= acc => Proof::Proved {
            bound: total(worst),
        },
        None => Proof::Undecided {
            bound: Some(total(worst)),
        },
    })
}

/// `net` (row `i` along `u`, `dv + 1` points a row) with each coordinate and its error bound
/// scaled by `balance` ([`crate::balance`]): the same image. `None` where a value would not
/// scale exactly.
fn balanced_net(net: &[Hb], dv: usize, balance: Balance) -> Option<Vec<Hb>> {
    net.iter()
        .enumerate()
        .map(|(n, (h, e))| {
            let k = balance.at(n / (dv + 1), n % (dv + 1))?;
            let mut out = ([0.0; 4], [0.0; 4]);
            for (o, &x) in out.0.iter_mut().zip(h).chain(out.1.iter_mut().zip(e)) {
                *o = scaled(x, k)?;
            }
            Some(out)
        })
        .collect()
}

/// The piece's homogeneous forms in the kind's frame.
struct Forms {
    x: Bounded,
    y: Bounded,
    z: Bounded,
    w: Bounded,
}

enum Verdict {
    /// The corner (`0` the lowest, `1` past it in `u`, `2` in `v`, `3` the highest) is at
    /// least `by` from the kind, `by` above the accuracy.
    Refuted { corner: usize, by: f64 },
    /// The piece's bound (`None` where the bound's factor does not hold), whether halving
    /// may still prove it, and along which directions.
    Bounded {
        bound: Option<f64>,
        halve: bool,
        split: Split,
    },
}

/// The directions a piece is halved along.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Split {
    Both,
    /// Only `u` (`true`) or only `v` (`false`).
    One(bool),
}

/// The least and largest of `Z / w` over the piece: of its coefficients' quotients, each at
/// the end of its error that widens it.
fn ratio_range(net: &[Hb], k: usize) -> Option<(f64, f64)> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (h, e) in net {
        let (z, ez) = (h.get(k).copied()?, e.get(k).copied()?);
        let (wl, wh) = (h[3] - e[3], h[3] + e[3]);
        if !(wl > 0.0) {
            return None;
        }
        let (nl, nh) = (z - ez, z + ez);
        let l = if nl >= 0.0 { nl / wh } else { nl / wl };
        let u = if nh >= 0.0 { nh / wl } else { nh / wh };
        lo = lo.min(l - up(l.abs() * 2.0 * EPS));
        hi = hi.max(u + up(u.abs() * 2.0 * EPS));
    }
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// A lower bound of `rho = |(x, y)|` over the piece (0 where none is found): the piece is
/// inside its control points' hull, so `rho >= e . p` for the unit `e` along their mean,
/// at the least of the points.
fn radial_floor(net: &[Hb]) -> f64 {
    let pts: Vec<(f64, f64, f64)> = net
        .iter()
        .map(|(h, e)| {
            let wl = h[3] - e[3];
            let slack = if wl > 0.0 {
                (e[0] + e[1]) / wl + 4.0 * EPS * (h[0].abs() + h[1].abs()) / wl
            } else {
                f64::INFINITY
            };
            (h[0] / h[3], h[1] / h[3], slack)
        })
        .collect();
    let (mx, my) = pts
        .iter()
        .fold((0.0, 0.0), |(a, b), &(x, y, _)| (a + x, b + y));
    let len = (mx * mx + my * my).sqrt();
    if !(len > 0.0) {
        return 0.0;
    }
    let (ex, ey) = (mx / len, my / len);
    let lo = pts.iter().fold(f64::INFINITY, |m: f64, &(x, y, sl)| {
        m.min(ex * x + ey * y - sl - 4.0 * EPS * (x.abs() + y.abs()))
    });
    if lo.is_finite() { lo.max(0.0) } else { 0.0 }
}
/// The distance of the local point `(x, y, z)` from the kind, in floating point, and its
/// radial part `delta` (the quantity whose branch the bound needs).
fn distance(local: &Local, p: Vec3) -> (f64, f64) {
    let rho = (p.x * p.x + p.y * p.y).sqrt();
    match *local {
        Local::Plane => (p.z.abs(), 0.0),
        Local::Sphere { r } => {
            let d = (p.length() - r).abs();
            (d, d)
        }
        Local::Cylinder { r } => {
            let d = (rho - r).abs();
            (d, d)
        }
        Local::Cone { r, k } => {
            let s = r + k * p.z;
            let c = 1.0 / (1.0 + k * k).sqrt();
            // The foot on the cone's line lies on the nappe where `s + k^2 rho >= 0`.
            if s + k * k * rho >= 0.0 {
                ((rho - s).abs() * c, (rho - s).abs())
            } else {
                let apex = -r / k;
                let d = (rho * rho + (p.z - apex) * (p.z - apex)).sqrt();
                (d, f64::INFINITY)
            }
        }
        Local::Torus { big, small } => {
            let d = ((rho - big) * (rho - big) + p.z * p.z).sqrt();
            ((d - small).abs(), (d - small).abs())
        }
    }
}

/// [`bound`], and for a cone piece still open to halving its apex ball too ([`apex_ball`],
/// a proved bound of any piece of the cone, whose apex lies on it), the lesser of the two,
/// halved the way of the one taken. Not a retry: two proved bounds of one piece, the
/// lesser kept; the ball is not built where [`bound`] already proves the piece, or leaves it
/// without halving (a corner past the accuracy), since it could change neither verdict
/// there. The radial factor fails where the piece's least `r + k z` is a rounding above
/// zero (a form whose row lies on the apex, the fitted apex a rounding past it: PF1842),
/// and halving never lifts it, while the ball shrinks with the piece toward the apex.
fn piece_bound(
    local: &Local,
    net: &[Hb],
    degrees: (usize, usize),
    acc: f64,
) -> Result<Verdict, SurfaceError> {
    let verdict = bound(local, net, degrees, acc)?;
    if let Local::Cone { r, k } = *local
        && let Verdict::Bounded {
            bound: radial,
            halve: true,
            ..
        } = verdict
    {
        let ball = apex_ball(net, degrees, r, k, acc);
        if let Verdict::Bounded { bound: Some(b), .. } = ball
            && radial.is_none_or(|a| b < a)
        {
            return Ok(ball);
        }
    }
    Ok(verdict)
}

fn bound(
    local: &Local,
    net: &[Hb],
    degrees: (usize, usize),
    acc: f64,
) -> Result<Verdict, SurfaceError> {
    let (du, dv) = degrees;
    let at = |i: usize, j: usize| {
        net.get(i * (dv + 1) + j)
            .map_or(Vec3::splat(f64::NAN), |(h, _)| {
                Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
            })
    };
    let corners = [at(0, 0), at(du, 0), at(0, dv), at(du, dv)];
    let scale = corners
        .iter()
        .fold(0.0_f64, |m, c| m.max(c.max_dimension()));
    let margin = 64.0 * EPS * scale;
    let mut first_delta = f64::INFINITY;
    let mut seen = 0.0_f64;
    let mut beyond = false;
    for (i, (c, idx)) in corners
        .iter()
        .zip([0, du * (dv + 1), dv, du * (dv + 1) + dv])
        .enumerate()
    {
        let (d, delta) = distance(local, *c);
        if !(d <= acc + margin) {
            let by = floor_distance(local, *c, scale) - corner_slack(net.get(idx), *c);
            if by > acc {
                return Ok(Verdict::Refuted { corner: i, by });
            }
            beyond = true;
        }
        seen = seen.max(d);
        if i == 0 {
            first_delta = delta;
        }
    }
    if beyond {
        // A corner past the accuracy that its rounding leaves unrefuted: no bound proves
        // the piece, and halving keeps the corner.
        return Ok(Verdict::Bounded {
            bound: None,
            halve: false,
            split: Split::Both,
        });
    }
    let [x, y, z, w] = forms(net, degrees)?;
    let f = Forms { x, y, z, w };
    // The radial part's bound, the distance's share of it, and the factor's reach
    // `delta_max`: no more than twice the accuracy's radial reach, so the factor loses at
    // most that much.
    let (bd, share, delta_max) = match *local {
        Local::Plane => (max_ratio(&f.z, &f.w), 1.0, f64::INFINITY),
        Local::Sphere { r } | Local::Cylinder { r } => {
            let mut q = defect(sq(&f.x)?.add(&sq(&f.y)?))?;
            if matches!(local, Local::Sphere { .. }) {
                q = defect(q.add(&sq(&f.z)?))?;
            }
            let w2 = sq(&f.w)?;
            let r2 = r * r;
            let q = widen(
                defect(q.add_scaled(&w2, -r2))?,
                2.0 * EPS * r2 * w2.f.max_abs_coefficient(),
            );
            let dm = (r / 8.0).min(2.0 * acc);
            (
                max_ratio(&q, &w2).map(|b| up(b / ((2.0 * r - dm) * (1.0 - 2.0 * EPS)))),
                1.0,
                dm,
            )
        }
        Local::Cone { r, k } => {
            let Some((zl, zh)) = ratio_range(net, 2) else {
                return Ok(Verdict::Bounded {
                    bound: None,
                    halve: true,
                    split: Split::Both,
                });
            };
            let s_min = (r + (k * zl).min(k * zh)) * (1.0 - 4.0 * EPS)
                - 4.0 * EPS * (k * zl).abs().max((k * zh).abs());
            if !(s_min > 0.0) {
                return Ok(apex_ball(net, degrees, r, k, acc));
            }
            let w2 = sq(&f.w)?;
            let g = defect(f.w.scale(r).add_scaled(&f.z, k))?;
            let q = defect(defect(sq(&f.x)?.add(&sq(&f.y)?))?.sub(&sq(&g)?))?;
            let c = 1.0 / (1.0 + k * k).sqrt();
            let dm = (s_min / 8.0).min(2.0 * acc / c);
            (
                max_ratio(&q, &w2).map(|b| up(b / ((2.0 * s_min - dm) * (1.0 - 2.0 * EPS)))),
                c * (1.0 + 4.0 * EPS),
                dm,
            )
        }
        Local::Torus { big, small } => {
            let p = defect(sq(&f.x)?.add(&sq(&f.y)?))?;
            let w2 = sq(&f.w)?;
            let shift = big * big - small * small;
            let s = defect(defect(p.add(&sq(&f.z)?))?.add_scaled(&w2, shift))?;
            let s = widen(
                s,
                4.0 * EPS * (big * big + small * small) * w2.f.max_abs_coefficient(),
            );
            let pw = defect(p.mul(&w2))?;
            let four = 4.0 * big * big;
            let n = defect(sq(&s)?.add_scaled(&pw, -four))?;
            let n = widen(n, 4.0 * EPS * four * pw.f.max_abs_coefficient());
            let w4 = sq(&w2)?;
            let dm = (small.min(big - small) / 8.0).min(2.0 * acc);
            // `d_t'^2 >= (rho + R)^2`, with `rho` at least `R - r - delta` and at least the
            // piece's least reach from the axis along its control points' mean direction.
            let far = (2.0 * big - small - dm).max(radial_floor(net) + big);
            let lead = (2.0 * small - dm) * (far * far - small * small);
            (
                max_ratio(&n, &w4).map(|b| up(b / (lead * (1.0 - 8.0 * EPS)))),
                1.0,
                dm,
            )
        }
    };
    // The bound holds only where `delta` starts below its reach.
    if !(first_delta < delta_max) {
        return Ok(Verdict::Bounded {
            bound: None,
            halve: false,
            split: Split::Both,
        });
    }
    let bound = bd.filter(|&bd| bd < delta_max).map(|bd| up(bd * share));
    // A corner this close to the accuracy leaves the bound too little room to close.
    let halve = !bound.is_some_and(|b| b <= acc) && !(seen >= acc * (1.0 - NEAR));
    Ok(Verdict::Bounded {
        bound,
        halve,
        split: Split::Both,
    })
}

/// The bound of a cone piece that reaches its apex, where the radial factor fails: the
/// apex is on the cone, so a point's distance from it is at most its distance from the
/// apex, and the piece (positive weights) is inside its control points' hull, so at most
/// the largest of theirs, each widened by its rounding ([`corner_slack`]). The piece is
/// halved only along the direction in which the control points' distances from the apex
/// vary most: along the other (round the apex) halving leaves the bound where it is.
fn apex_ball(net: &[Hb], (du, dv): (usize, usize), r: f64, k: f64, acc: f64) -> Verdict {
    let apex = -r / k;
    let apex_slack = 4.0 * EPS * apex.abs();
    let reach = |idx: usize| {
        net.get(idx).map_or(f64::INFINITY, |hb| {
            let (h, _) = hb;
            let p = Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
            let d = Vec3::new(p.x, p.y, p.z - apex).length();
            up(d * (1.0 + 4.0 * EPS) + corner_slack(Some(hb), p) + apex_slack)
        })
    };
    let at = |i: usize, j: usize| reach(i * (dv + 1) + j);
    let ball = (0..=du)
        .flat_map(|i| (0..=dv).map(move |j| (i, j)))
        .fold(0.0_f64, |m, (i, j)| m.max(at(i, j)));
    // The largest spread of the reaches along each direction, the other held.
    let spread = |along_u: bool| {
        let (outer, inner) = if along_u { (dv, du) } else { (du, dv) };
        (0..=outer)
            .map(|o| {
                let (lo, hi) = (0..=inner).fold((f64::INFINITY, 0.0_f64), |(lo, hi), n| {
                    let d = if along_u { at(n, o) } else { at(o, n) };
                    (lo.min(d), hi.max(d))
                });
                hi - lo
            })
            .fold(0.0_f64, f64::max)
    };
    let bound = ball.is_finite().then_some(ball);
    Verdict::Bounded {
        bound,
        halve: !bound.is_some_and(|b| b <= acc),
        split: Split::One(spread(true) >= spread(false)),
    }
}

/// A lower bound of the distance of the local point `p` from the whole kind (the cone's
/// both nappes), less the rounding of its evaluation (`64 eps` of the sizes involved).
fn floor_distance(local: &Local, p: Vec3, scale: f64) -> f64 {
    let rho = (p.x * p.x + p.y * p.y).sqrt();
    let (d, size) = match *local {
        Local::Plane => (p.z.abs(), scale),
        Local::Sphere { r } => ((p.length() - r).abs(), scale + r),
        Local::Cylinder { r } => ((rho - r).abs(), scale + r),
        Local::Cone { r, k } => {
            // Each nappe lies on its line in the meridian half-plane, `rho = s` or
            // `rho = -s`, so the distance is at least the nearer line's.
            let s = r + k * p.z;
            let c = (1.0 / (1.0 + k * k).sqrt()) * (1.0 - 4.0 * EPS);
            ((rho - s.abs()).abs() * c, scale * (1.0 + k) + r)
        }
        Local::Torus { big, small } => {
            let d = ((rho - big) * (rho - big) + p.z * p.z).sqrt();
            ((d - small).abs(), scale + big + small)
        }
    };
    d - 64.0 * EPS * size
}

/// A bound of the distance of the corner `p`, as computed from the net's point `h`, from
/// the exact corner: each coordinate within `(e_k + |p_k| e_w) / (w - e_w)` and its
/// division's rounding; infinite where the weight is not proved positive.
fn corner_slack(h: Option<&Hb>, p: Vec3) -> f64 {
    let Some((h, e)) = h else {
        return f64::INFINITY;
    };
    let wl = h[3] - e[3];
    if !(wl > 0.0) {
        return f64::INFINITY;
    }
    let sum = p.x.abs() + p.y.abs() + p.z.abs();
    up((e[0] + e[1] + e[2] + sum * e[3]) / wl + 4.0 * EPS * sum)
}
