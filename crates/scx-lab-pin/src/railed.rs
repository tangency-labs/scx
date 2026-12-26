// Written for solidcorex. Apache-2.0.
//! The lab's railed loft (PF7396, [`scx_lab::railed`]) on the pin, as SolidCraft calls it for
//! three or more rails: `solidcore_ops::sweep::railed::loft_rails` of the sections' curves on
//! their planes and the rails as polylines, capped, held within `1e-4` of the loft's size. The
//! same call for one or two rails, which SolidCraft builds by stations of its own. Built in
//! world coordinates: the caller's placement is the identity.

use scx_lab::railed::Railed;
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::sweep::Curve;
use solidcore_ops::sweep::railed::{RailFit, RailLoft, RailSection, loft_rails, polyline_rail};

/// `l` built on the pin in world coordinates.
///
/// # Errors
///
/// [`ops::Error::Argument`] for a degenerate frame or a profile that makes no region (or, drawn
/// as one curve, has a piece not straight); the pin's loft's error.
pub fn make(l: &Railed) -> ops::Result<Body> {
    let mut sections = Vec::with_capacity(l.sections.len());
    for (k, (at, profile)) in l.sections.iter().enumerate() {
        let f = scx_lab::run::frame(at).ok_or(ops::Error::Argument)?;
        let curves = if l.nurbs {
            vec![polyline_rail(&l.outline(k).ok_or(ops::Error::Argument)?)?]
        } else {
            let plane = crate::loft::plane(&f);
            crate::loft::segments(profile)
                .ok_or(ops::Error::Argument)?
                .iter()
                .map(|s| Curve::from_seg2(s, &plane))
                .collect::<Option<Vec<_>>>()
                .ok_or(ops::Error::Argument)?
        };
        sections.push(RailSection {
            origin: f.origin().to_array(),
            normal: f.z().as_vec().to_array(),
            curves,
        });
    }
    let rails = l
        .rails
        .iter()
        .map(|r| polyline_rail(r))
        .collect::<ops::Result<Vec<_>>>()?;
    let how = RailLoft {
        fit: if l.stretch {
            RailFit::Stretch
        } else {
            RailFit::Scale
        },
        ..RailLoft::relative(1e-4)
    };
    loft_rails(&sections, &rails, &how)
}
