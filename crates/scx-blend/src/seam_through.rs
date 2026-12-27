// Written for solidcorex. Apache-2.0.
//! A bore's own seam where an opening parts it in two and a blend's end closes over the
//! opening's edges at both parts' feet (rows `PF9222`, `PF9223`).
//!
//! A bore through a wall's foot opens on the shelf and on the wall. The line its seam runs on
//! leaves the shelf at one foot, crosses the air in the foot's corner, and enters the wall at
//! the other: two edges of one line. A blend of the foot fills that corner, and where both its
//! rails end past the feet, the line between them meets the blend's surface
//!
//! * nowhere: the fill holds the whole gap, the two edges are one seam under the blend, and the
//!   end is one cut that the seam does not cross;
//! * twice (a round's hollow comes back over the line): each edge runs on to its own crossing,
//!   and the end is cut in three.
//!
//! Where one rail alone ends past a foot the line meets the end once, the case of row
//! `PF2610`. The seam is never moved.

use scx_brep::{EdgeGeom, EdgeShape, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;

/// Two edges of one curve and what lies between their feet, in the first's parameter.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Through {
    /// Between the two feet.
    pub(crate) gap: Extent1d,
    /// Both edges and the gap.
    pub(crate) whole: Extent1d,
    /// What takes the second edge's parameter to the first's (a turn of a closed curve).
    pub(crate) shift: f64,
}

/// `a` and `b`, each with its foot, read as one curve parted between the feet; `None` where
/// they are not two pieces of one stored curve that face each other across a gap.
pub(crate) fn through(a: (&EdgeGeom, VertexId), b: (&EdgeGeom, VertexId)) -> Option<Through> {
    let ((ca, ia, up), (cb, ib, b_up)) = (read(a)?, read(b)?);
    if up == b_up || ca != cb {
        return None;
    }
    let shift = ca.domain().period().map_or(0.0, |p| {
        // the least turn that puts `b` past `a`'s foot
        if up {
            p * ((ia.max() - ib.min()) / p).ceil()
        } else {
            -p * ((ib.max() - ia.min()) / p).ceil()
        }
    });
    let [lo, hi] = [ib.min() + shift, ib.max() + shift];
    let (gap, whole) = if up {
        ([ia.max(), lo], [ia.min(), hi])
    } else {
        ([hi, ia.min()], [lo, ia.max()])
    };
    let of = |[lo, hi]: [f64; 2]| Extent1d::new(lo, hi).filter(|x| x.length() > 0.0);
    let (gap, whole) = (of(gap)?, of(whole)?);
    if ca.domain().period().is_some_and(|p| whole.length() > p) {
        return None;
    }
    Some(Through { gap, whole, shift })
}

/// An edge's curve and interval, and whether `foot` is its end.
fn read((e, foot): (&EdgeGeom, VertexId)) -> Option<(&Curve, Extent1d, bool)> {
    let EdgeShape::Curve { curve, interval } = &e.shape else {
        return None;
    };
    let up = match e.ends {
        [s, t] if s == t => return None,
        [_, t] if t == foot => true,
        [s, _] if s == foot => false,
        _ => return None,
    };
    Some((curve, *interval, up))
}
