// Written for solidcorex. Apache-2.0.
//! What a net beside the change is continued as, and what that owes (row PF9549).

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_surface::Surface;

/// A net's continuation that is taken in its place.
pub(super) struct Grown {
    pub(super) surface: Surface,
    /// What it owes: noted where it is taken, and only there.
    pub(super) owed: Vec<Owed>,
}

impl Grown {
    /// The continuation `x` of `s`, asked for over a face's box `fb`, holding over `to`. `None`
    /// where it goes no farther than `s` did. The net may have grown where the face's own box did
    /// not, on a side the face stops short of.
    pub(super) fn of(
        s: &Surface,
        fb: Extent2d,
        (x, to, owed): (Surface, Extent2d, Vec<Owed>),
    ) -> Option<Self> {
        let grown = match (&x, s) {
            (Surface::Nurbs(x), Surface::Nurbs(s)) => x.domain() != s.domain(),
            _ => false,
        };
        (grown || to != fb).then_some(Self { surface: x, owed })
    }
}

/// `s` continued Ruled past the face's box `fb` by `margin`
/// ([`scx_surface::extend_ruled_by_margin`]), short of where it crosses itself for a net that is
/// `carried` ([`scx_surface::ruled_short_of_crossing`]). `None` where it does not grow, or may
/// not be kept: then nothing is owed for it.
///
/// perf: the end rows of a carried net's continuation, compared once a side
pub(super) fn ruled(
    s: &Surface,
    fb: Extent2d,
    margin: f64,
    carried: bool,
    (budget, stop): (&mut Budget, &Stop),
) -> Option<Grown> {
    let (x, to, owed) = scx_surface::extend_ruled_by_margin(s, fb, margin, budget, stop);
    let x = match (carried, s, x) {
        (true, Surface::Nurbs(own), Surface::Nurbs(x)) => {
            Surface::Nurbs(scx_surface::ruled_short_of_crossing(x, own.domain())?)
        }
        (_, _, x) => x,
    };
    Grown::of(s, fb, (x, to, owed))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// A flat net with two corners drawn into its middle, longer than the face on it: the net
    /// grows on all four sides and the face's box on none, and what the growth owes goes with it.
    #[test]
    fn a_net_grown_beside_its_face_brings_what_it_owes() {
        let at = [-1.0, 0.0, 0.5, 1.0, 2.0];
        let points = (0..5)
            .flat_map(|i| (0..5).map(move |j| (i, j)))
            .map(|(i, j)| match (i, j) {
                (3, 1) | (1, 3) => [0.0; 3],
                _ => [at[i], at[j], 0.0],
            })
            .collect();
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.25, 1.5, 2.0, 2.0]).unwrap();
        let net = Net::new(5, 5, points).unwrap();
        let n = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let fb = Extent2d::from_bounds(1.0, 1.0, 1.5, 1.5).unwrap();
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let (_, to, _) = scx_surface::extend_ruled_by_margin(&s, fb, 0.125, &mut budget, &stop);
        assert_eq!(to, fb);
        let grown = ruled(&s, fb, 0.125, true, (&mut budget, &stop)).unwrap();
        let Surface::Nurbs(x) = &grown.surface else {
            panic!("not a net");
        };
        let whole = Extent2d::from_bounds(-0.25, -0.25, 2.0625, 2.0625).unwrap();
        assert_eq!(x.domain(), whole);
        assert_eq!(grown.owed, [Owed::SurfaceClosure]);
        // no growth, nothing owed
        assert!(ruled(&s, fb, 0.0, true, (&mut budget, &stop)).is_none());
    }
}
