// Written for solidcorex. Apache-2.0.
//! The kinds of instruction for a region of a ply: what AP242 edition 4 calls a
//! `LIMITED_LENGTH_AREA_INDICATOR` (CAx-IF Composite Materials 4.4, section 4). Which of its
//! three groups a kind is in is the schema's word: a manufacturing edge is an area there.

use scx_p21::Instance;

use crate::unused::PLY_RULES;

/// What locates an instruction on its ply.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Region {
    /// An outline and a frame (`AREA_BASED_LLAI`, figure 34).
    Area,
    /// A curve (`LINE_BASED_LLAI`, figure 33).
    Line,
    /// A point (`POINT_BASED_LLAI`, figure 32).
    Point,
}

impl Region {
    /// The general kind of the group.
    const fn group(self) -> &'static str {
        match self {
            Self::Area => "AREA_BASED_LLAI",
            Self::Line => "LINE_BASED_LLAI",
            Self::Point => "POINT_BASED_LLAI",
        }
    }
}

/// Which instruction an [`Instruction`](super::Instruction) is. The splice areas with a gap or an
/// overlap of their own, and what a user defines, are none of these: they are read as
/// [`UnreadKind::Instruction`](super::UnreadKind::Instruction).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub enum InstructionKind {
    /// `NO_SPLICE_AREA`: no splice of two pieces lies in it.
    NoSpliceArea,
    /// `DARTING_AREA`: the ply may be darted in it.
    DartingArea,
    /// `FIBER_ORIENTATION_ANGLE_TOLERANCE_DEVIATION_AREA`.
    FiberAngleDeviationArea,
    /// `MANUFACTURING_EDGE_OF_PART`: an area by the schema, not a line.
    ManufacturingEdgeOfPart,
    /// `MANUFACTURING_EDGE_OF_PLY`: an area by the schema, not a line.
    ManufacturingEdgeOfPly,
    /// `PLY_DROP_OFF_STAY_OUT_AREA`: no ply ends in it.
    PlyDropOffStayOutArea,
    /// `PLY_WRINKLE_ALLOWANCE_AREA`.
    PlyWrinkleAllowanceArea,
    /// `POTTING_AREA`.
    PottingArea,
    /// `STITCHING_AREA`.
    StitchingArea,
    /// `SURFACE_POROSITY_ALLOWANCE_AREA`.
    SurfacePorosityAllowanceArea,
    /// `SURFACE_PREPARATION_AREA`.
    SurfacePreparationArea,
    /// `GUIDE_CURVE`: a line the ply is laid along.
    GuideCurve,
    /// `EDGE_SEALING`.
    EdgeSealing,
    /// `STRATEGY_POINT`: where laying the ply starts.
    StrategyPoint,
    /// `CORE_SAMPLE`: where a sample is taken.
    CoreSample,
}

impl InstructionKind {
    /// Every kind, the areas first.
    pub const ALL: [Self; 15] = [
        Self::NoSpliceArea,
        Self::DartingArea,
        Self::FiberAngleDeviationArea,
        Self::ManufacturingEdgeOfPart,
        Self::ManufacturingEdgeOfPly,
        Self::PlyDropOffStayOutArea,
        Self::PlyWrinkleAllowanceArea,
        Self::PottingArea,
        Self::StitchingArea,
        Self::SurfacePorosityAllowanceArea,
        Self::SurfacePreparationArea,
        Self::GuideCurve,
        Self::EdgeSealing,
        Self::StrategyPoint,
        Self::CoreSample,
    ];

    /// The entity's name.
    #[must_use]
    pub const fn entity(self) -> &'static str {
        match self {
            Self::NoSpliceArea => "NO_SPLICE_AREA",
            Self::DartingArea => "DARTING_AREA",
            Self::FiberAngleDeviationArea => "FIBER_ORIENTATION_ANGLE_TOLERANCE_DEVIATION_AREA",
            Self::ManufacturingEdgeOfPart => "MANUFACTURING_EDGE_OF_PART",
            Self::ManufacturingEdgeOfPly => "MANUFACTURING_EDGE_OF_PLY",
            Self::PlyDropOffStayOutArea => "PLY_DROP_OFF_STAY_OUT_AREA",
            Self::PlyWrinkleAllowanceArea => "PLY_WRINKLE_ALLOWANCE_AREA",
            Self::PottingArea => "POTTING_AREA",
            Self::StitchingArea => "STITCHING_AREA",
            Self::SurfacePorosityAllowanceArea => "SURFACE_POROSITY_ALLOWANCE_AREA",
            Self::SurfacePreparationArea => "SURFACE_PREPARATION_AREA",
            Self::GuideCurve => "GUIDE_CURVE",
            Self::EdgeSealing => "EDGE_SEALING",
            Self::StrategyPoint => "STRATEGY_POINT",
            Self::CoreSample => "CORE_SAMPLE",
        }
    }

    /// What locates it.
    #[must_use]
    pub const fn region(self) -> Region {
        match self {
            Self::GuideCurve | Self::EdgeSealing => Region::Line,
            Self::StrategyPoint | Self::CoreSample => Region::Point,
            _ => Region::Area,
        }
    }
}

/// The end of the name of what specifies an instruction: a definition of its own kind, for a
/// document.
pub(crate) const SPECIFICATION: &str = "_LLAI_SPECIFICATION";

/// The general kinds, which a complex instance lists beside its own: the one above all, and that
/// of each group.
const ANY: &str = "LIMITED_LENGTH_AREA_INDICATOR";
const GENERAL: [&str; 4] = [
    ANY,
    Region::Area.group(),
    Region::Line.group(),
    Region::Point.group(),
];

/// What a record of [`PLY_RULES`] is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Rule {
    /// An instruction that is read.
    Read(InstructionKind),
    /// What specifies one, by its name.
    Specification(&'static str),
    /// An instruction that is not read, by its name.
    Named(&'static str),
}

/// The name in [`PLY_RULES`], if it is one.
fn listed(name: &str) -> Option<&'static str> {
    let at = PLY_RULES.binary_search(&name).ok()?;
    PLY_RULES.get(at).copied()
}

/// Whether `e` is an instruction for a region of a ply or what specifies one, of any kind.
pub(super) fn is_rule(e: &Instance) -> bool {
    e.records().iter().any(|r| listed(&r.name).is_some())
}

/// What `e` is of these; `None` for anything else. One of two kinds at once, or of a kind and
/// another group than its own, which the schema rules out, is not read as either.
pub(super) fn rule(e: &Instance) -> Option<Rule> {
    let mut names = e.records().iter().filter_map(|r| listed(&r.name));
    let mut name = names.next()?;
    let mut several = false;
    for next in names {
        let general = GENERAL.contains(&next);
        if name == ANY || (GENERAL.contains(&name) && !general) {
            name = next;
        } else {
            several |= !general;
        }
    }
    if name.ends_with(SPECIFICATION) {
        return Some(Rule::Specification(name));
    }
    let mut all = InstructionKind::ALL.iter();
    let kind = all.find(|k| k.entity() == name).filter(|k| {
        let own = k.region().group();
        let known = [name, ANY, own];
        !several && (e.records().iter()).all(|r| listed(&r.name).is_none_or(|n| known.contains(&n)))
    });
    Some(kind.map_or(Rule::Named(name), |&k| Rule::Read(k)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every name of the list is read, specifies something that is in the list, or is one of the
    /// seven that are only named: the four general kinds, the two splices and the user's own.
    #[test]
    fn every_name_is_read_or_named() {
        let mut named = Vec::new();
        for &name in PLY_RULES {
            match rule(&Instance::simple(name, Vec::new())).unwrap() {
                Rule::Read(kind) => {
                    assert_eq!(kind.entity(), name);
                    let own = format!("{name}{SPECIFICATION}");
                    assert!(PLY_RULES.contains(&own.as_str()), "{own}");
                }
                Rule::Specification(own) => {
                    assert_eq!(own, name);
                    let of = name.strip_suffix(SPECIFICATION).unwrap();
                    assert!(PLY_RULES.contains(&of), "{of}");
                }
                Rule::Named(own) => {
                    assert_eq!(own, name);
                    named.push(name);
                }
            }
        }
        let mut expected = GENERAL.to_vec();
        expected.extend([
            "BUTT_SPLICE_AREA",
            "OVERLAP_SPLICE_AREA",
            "USER_DEFINED_LLAI",
        ]);
        expected.sort_unstable();
        assert_eq!(named, expected);
        for kind in InstructionKind::ALL {
            assert!(PLY_RULES.contains(&kind.entity()), "{kind:?}");
        }
    }
}
