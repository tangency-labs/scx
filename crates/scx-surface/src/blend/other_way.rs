// Written for solidcorex. Apache-2.0.
//! A blend, its rail spans and its closed form read with the two supports in the other order
//! (row `PF9139`): the same point set, facing by the other support.
//!
//! Each struct is taken apart in full: a field added later does not compile here until it is
//! decided whether it goes with a support.

use std::sync::Arc;

use scx_nurbs_surface::ParamAxis;

use super::{Blend, ExactRound, KnotLine, Opens, RailSpan, Size, Uncut};

/// `[a, b]` as `[b, a]`.
fn swap<T>([a, b]: [T; 2]) -> [T; 2] {
    [b, a]
}

impl Size {
    /// The size with each support's own distance on the other: a chamfer of two distances keeps
    /// each on its face.
    fn other_way(&self) -> Self {
        match self {
            Self::Offsets(l) => Self::Offsets(swap(*l)),
            Self::Setbacks(l) => Self::Setbacks(swap(*l)),
            Self::Chords(l) => Self::Chords(swap(*l)),
            &Self::Angled {
                distance,
                angle,
                on,
            } => Self::Angled {
                distance,
                angle,
                on: 1 - on,
            },
            // one length, or one law, for both supports
            Self::Constant(_) | Self::ChordWidth(_) | Self::Law(_) => self.clone(),
        }
    }
}

impl Uncut {
    fn other_way(&self) -> Self {
        let Self { supports, cuts } = self;
        let line = |l: KnotLine| {
            let KnotLine {
                support,
                axis,
                knot,
            } = l;
            KnotLine {
                support: 1 - support,
                axis,
                knot,
            }
        };
        Self {
            supports: swap(supports.clone()),
            cuts: cuts.iter().map(|&(l, below)| (line(l), below)).collect(),
        }
    }
}

impl Blend {
    /// This blend with its supports in the other order, each with its side, rail and distance.
    #[must_use]
    pub fn other_way(&self) -> Self {
        let Self {
            supports,
            spine,
            leads,
            size,
            section,
            narrows,
            opens: Opens { into, over },
            uncut,
            creases,
            hold_line,
        } = self;
        Self {
            supports: swap(supports.clone()),
            spine: spine.clone(),
            leads: leads.clone(),
            size: size.other_way(),
            section: *section,
            narrows: *narrows,
            opens: Opens {
                into: swap(*into),
                over: *over,
            },
            uncut: uncut.as_deref().map(|u| Arc::new(u.other_way())),
            creases: *creases,
            hold_line: hold_line.as_deref().map(|hl| {
                Arc::new(super::HoldLine {
                    kept_support: 1 - hl.kept_support,
                    cliff_curve: hl.cliff_curve.clone(),
                    cliff_span: hl.cliff_span,
                    min_effective_r: hl.min_effective_r,
                    section: hl.section,
                })
            }),
        }
    }
}

impl RailSpan {
    /// This span with the two rails in the other order.
    #[must_use]
    pub fn other_way(&self) -> Self {
        let Self {
            t,
            controls,
            cells,
            deviation: [u1, v1, u2, v2],
            bound,
            fit,
        } = *self;
        Self {
            t,
            controls: swap(controls),
            cells: swap(cells),
            deviation: [u2, v2, u1, v1],
            bound: swap(bound),
            fit: swap(fit),
        }
    }
}

impl ExactRound {
    /// The same point set facing the other way, exactly ([`crate::Torus::reversed`]). `None` for a
    /// spindle's band, whose surface is a net.
    #[must_use]
    pub fn reversed(&self) -> Option<Self> {
        Some(match self {
            Self::Plane(s) => Self::Plane(s.reversed(ParamAxis::V).0),
            Self::Cylinder(s) => Self::Cylinder(s.reversed(ParamAxis::V).0),
            Self::Cone(s) => Self::Cone(s.reversed(ParamAxis::V).0),
            Self::Sphere(s) => Self::Sphere(s.reversed(ParamAxis::V).0),
            Self::Torus(s) => Self::Torus(s.reversed(ParamAxis::V).0),
            Self::Spindle(_) => return None,
        })
    }
}
