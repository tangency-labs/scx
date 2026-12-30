// Written for solidcorex. Apache-2.0.
//! Whether a move straight on takes a surface off itself: one rule for every caller that asks.

use scx_num::Resolution;
use scx_num::certified::gamma;
use scx_num::expansion::{Expansion, cross3, dot3, vec3};
use scx_num::fmath::hypot;
use scx_surface::Surface;

use super::Motion;

impl Motion {
    /// Whether this move straight on takes `surface` off itself: by the resolution `res` or more
    /// (D190). It is read from the translation asked for and the direction the surface keeps, never
    /// from places. So it is one answer wherever the body stands: far out the rounding of a stored
    /// place can hide a step of the resolution, or make one of less.
    ///
    /// What counts is the part of the translation that moves the surface: along a plane's normal,
    /// square to a cylinder's axis, all of it for a cone, a sphere or a torus. It is compared without
    /// rounding, on the translation and the direction as they are stored.
    ///
    /// The translation is stored rounded, so a step of exactly the resolution on a leaning direction can
    /// come out a last digit under it. A step is under the resolution only if every translation that the
    /// stored one can stand for is. A step and a slide are each rounded and then their sum is: each
    /// coordinate may be one last digit off, and moves the surface by that times its own share. One that
    /// moves the surface along itself has no share, so a slide straight along a hole's axis adds nothing.
    /// The digits of a leaning slide are coarser the longer it is: beside a very long one a step a little
    /// under the resolution counts, as the stored numbers can't tell it from the resolution. The direction
    /// is not quite of length one either: that is a few roundings of the resolution. A slide
    /// that is itself not quite along the surface is part of the step, however little it adds or takes.
    ///
    /// A part of exactly nothing is no step, however long the slide. Beside a slide so long that its last
    /// digit reaches the resolution (from about 1e11 at 1e-5), any other part counts.
    ///
    /// `None` for a turn, an offset, a translation that is not finite, and a spline or procedural
    /// surface: they are not judged here.
    #[must_use]
    pub fn steps_off(self, surface: &Surface, res: Resolution) -> Option<bool> {
        let t = self.translation().filter(|t| t.is_finite())?;
        let by = vec3(t);
        let square = |x: &Expansion| x.mul(x);
        // The part that counts, times the length of the direction it is told by, both squared; and the
        // share of it that each coordinate has.
        let (part, direction, share) = match surface {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                let z = vec3(n);
                let share = [n.x, n.y, n.z].map(f64::abs);
                (square(&dot3(&by, &z)), dot3(&z, &z), share)
            }
            Surface::Cylinder(c) => {
                let n = c.frame().z().as_vec();
                let z = vec3(n);
                let across = cross3(&by, &z);
                let share = [hypot(n.y, n.z), hypot(n.z, n.x), hypot(n.x, n.y)];
                (dot3(&across, &across), dot3(&z, &z), share)
            }
            Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
                (dot3(&by, &by), Expansion::of(1.0), [1.0; 3])
            }
            _ => return None,
        };
        if part.sign() == 0 {
            return Some(false);
        }
        let zone = res.zone().mm();
        // The largest number has none above it: its last digit is the one to the number below.
        let digit = |x: f64| {
            let (x, up) = (x.abs(), x.abs().next_up());
            if up.is_finite() {
                up - x
            } else {
                x - x.next_down()
            }
        };
        let stored = [t.x, t.y, t.z].into_iter().zip(share);
        let let_off = stored.fold(gamma(4) * zone, |sum, (x, by)| sum + digit(x) * by);
        let least = Expansion::of((zone - let_off).max(0.0));
        Some(part.sub(&square(&least).mul(&direction)).sign() >= 0)
    }
}
