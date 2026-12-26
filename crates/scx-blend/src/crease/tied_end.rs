// Written for solidcorex. Apache-2.0.
//! A straight round's end at a vertex between two planar end faces that one of its rails meets
//! at one place (row `PF7802`, solidcore #37816). The round is ended there on the stored plane
//! of one of them, so the places compared are the rails' own meetings with the two stored
//! planes. Planes moved through the vertex are not those: at a vertex within its tolerance of a
//! plane that leans little across the rail, the two meetings lie many tolerances apart.

use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};

/// The one of the two `rails` (a point and a direction) that tells the planes `ends` (a point
/// and a normal) apart, where the other meets both at one place: `None` where both do, or
/// neither, or where it is not shown which. `one` is the distance within which two places are
/// one, and each rail may lie up to `off` aside of where it is stored. Every number is enclosed.
pub(super) fn telling_rail(
    rails: [(Point3, Vec3); 2],
    ends: [(Point3, Vec3); 2],
    off: f64,
    one: f64,
) -> Option<usize> {
    let [a, b] = rails.map(|rail| apart(rail, ends, off));
    let (tied, told) = (|g: Ivl| g.mag() <= one, |g: Ivl| g.mig() > one);
    match (a?, b?) {
        (a, b) if tied(a) && told(b) => Some(1),
        (a, b) if told(a) && tied(b) => Some(0),
        _ => None,
    }
}

/// How far apart along the rail its meetings with the two planes are; `None` without a finite
/// bound (a rail along a plane).
fn apart((o, d): (Point3, Vec3), ends: [(Point3, Vec3); 2], off: f64) -> Option<Ivl> {
    let o = o.map(Ivl::from);
    let d = d.map(Ivl::from);
    // the rail's parameter at the plane, and how fast that goes as the rail moves aside
    let [(t0, w0), (t1, w1)] = ends.map(|(p, n)| {
        let n = n.map(Ivl::from);
        let along = n.dot(d);
        let w = n.map(|x| x / along);
        (w.dot(p.map(Ivl::from) - o), w)
    });
    let w = w0 - w1;
    let aside = Ivl::from(norm3_upper([w.x.mag(), w.y.mag(), w.z.mag()])) * Ivl::from(off);
    let aside = aside.mag();
    let gap = (t0 - t1 + Ivl::new(-aside, aside)) * d.dot(d).sqrt();
    gap.is_finite().then_some(gap)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An end at the origin of an edge along x, the feet 5 along y and z, one end plane square
    /// to the edge and the other `n . p = h`: the rail that tells them apart, for the rails
    /// in either order and the planes in either order.
    fn told(n: [f64; 3], h: f64) -> [Option<usize>; 4] {
        let n = Vec3::new(n[0], n[1], n[2]);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let rails = [
            (Point3::new(0.0, 5.0, 0.0), x),
            (Point3::new(0.0, 0.0, 5.0), x),
        ];
        let ends = [
            (Point3::ORIGIN, x),
            (Point3::ORIGIN + n * (h / n.dot(n)), n),
        ];
        let swapped = |a: [(Point3, Vec3); 2]| [a[1], a[0]];
        [
            telling_rail(rails, ends, 5e-6, 1e-5),
            telling_rail(swapped(rails), ends, 5e-6, 1e-5),
            telling_rail(rails, swapped(ends), 5e-6, 1e-5),
            telling_rail(swapped(rails), swapped(ends), 5e-6, 1e-5),
        ]
    }

    /// The vertex is within 4e-6 of `0.1 x + z = 4e-6`, and the y rail meets that plane 4e-5
    /// from the square one (review 1264A). Through the vertex the two would tie on it.
    #[test]
    fn a_tie_is_of_the_stored_planes_not_of_those_through_the_vertex() {
        assert_eq!(told([0.1, 0.0, 1.0], 4e-6), [None; 4]);
        // the plane a hair off the square one, 5e-6 aside at the edge: 2e-4 of lean per unit
        assert_eq!(
            told([1.0, 0.0, 2e-4], 5e-6),
            [Some(1), Some(0), Some(1), Some(0)]
        );
        assert_eq!(
            told([1.0, 2e-4, 0.0], -5e-6),
            [Some(0), Some(1), Some(0), Some(1)]
        );
    }

    /// A tie the rail's own place decides is none: through the vertex exactly, but a rail 5e-6
    /// aside of `0.1 x + z = 0` meets it 5e-5 away. Nor is one of both rails, of neither, or
    /// with a plane along a rail.
    #[test]
    fn a_tie_not_shown_is_none() {
        assert_eq!(told([0.1, 0.0, 1.0], 0.0), [None; 4]);
        assert_eq!(told([1.0, 0.0, 1e-7], 0.0), [None; 4]);
        assert_eq!(told([1.0, 1e-3, 1e-3], 0.0), [None; 4]);
        assert_eq!(told([0.0, 0.0, 1.0], 0.0), [None; 4]);
    }
}
