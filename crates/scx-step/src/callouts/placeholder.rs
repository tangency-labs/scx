// Written for solidcorex. Apache-2.0.
//! The presentation placeholder (RP 4.1 §7.2): where a receiving system puts the annotation it
//! draws itself from the PMI record, with its leader lines.

use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, Param};

use super::reader::{Skips, elements, name_of, styled, text};
use super::strokes::take;
use super::{Budget, Skip, Skipped, point, word};

/// A place for an annotation that the file does not draw, or draws beside it.
#[derive(Clone, Debug, PartialEq)]
pub struct Placeholder {
    /// The `ANNOTATION_PLACEHOLDER_OCCURRENCE`, or its subtype with leader lines.
    pub entity: u64,
    /// The kind of PMI it is for, one of RP 4.1 Table 18's names; as the file has it.
    pub presents: String,
    /// What it is a place for.
    pub role: Role,
    /// Where it is: the origin at the left end of the annotation, half way up; x the reading
    /// direction, y up, z to the reader.
    pub at: Frame,
    /// The box the annotation's text fits in, without its leader lines.
    pub extent: Option<Extent>,
    /// The distance from a line of its text to the next, mm (`line_spacing`; the practice's
    /// text calls it the character height, and it is not that height); none where the file gives
    /// no positive length, as NIST's `ctc_02` does for its notes.
    pub line_spacing: Option<f64>,
    /// Points without a stated meaning; files of practice 4.0.7 and before put the ends and
    /// bends of leader lines here.
    pub points: Vec<Point3>,
    /// Its leader lines, in the order of the file.
    pub leaders: Vec<Leader>,
}

/// What a placeholder is a place for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// A dimension, tolerance or datum (`.GPS_DATA.`).
    Gps,
    /// Text (`.ANNOTATION_TEXT.`).
    Text,
}

/// A rectangle: its lower left corner with its x and y directions, and its size.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Extent {
    /// The corner, x along the width and y along the height.
    pub at: Frame,
    /// The size along x and y, mm.
    pub size: [f64; 2],
}

/// A leader line of a placeholder.
#[derive(Clone, Debug, PartialEq)]
pub struct Leader {
    /// Its entity.
    pub entity: u64,
    /// What it runs between.
    pub end: LeaderEnd,
    /// Its points: from the annotation (or, for an auxiliary line, from free space) to its end.
    /// The schema asks for two or more; NIST's `stc_08` has lines of one, the end alone.
    pub points: Vec<LeaderPoint>,
}

/// Where a leader line ends, and where it comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LeaderEnd {
    /// From the annotation to the model.
    Model,
    /// From the annotation to another annotation. The file does not say which one.
    Annotation,
    /// From free space to the model, beside another leader line: that one's entity.
    Auxiliary(u64),
}

/// A point of a leader line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LeaderPoint {
    /// Where it is.
    pub at: Point3,
    /// The symbol drawn at it.
    pub symbol: Symbol,
    /// The face it is on (an `APLL_POINT_WITH_SURFACE`), by entity id.
    pub face: Option<u64>,
}

/// The symbol at a point of a leader line (`des_apll_point_symbol`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Symbol {
    /// None.
    #[default]
    None,
    /// An arrowhead that points along the line.
    Arrow,
    /// The first of a pair of arrowheads between two points.
    PairForward,
    /// The second of the pair, which points back.
    PairReverse,
    /// A filled dot.
    Dot,
    /// A circle.
    Circle,
    /// A triangle, as at a datum feature.
    Triangle,
}

const SYMBOLS: [(Symbol, &str); 7] = [
    (Symbol::None, "NONE"),
    (Symbol::Arrow, "POSITIVE_ARROWHEAD"),
    (Symbol::PairForward, "INTERNAL_PAIR_FORWARD_ARROWHEAD"),
    (Symbol::PairReverse, "INTERNAL_PAIR_REVERSE_ARROWHEAD"),
    (Symbol::Dot, "DOT"),
    (Symbol::Circle, "CIRCLE"),
    (Symbol::Triangle, "TRIANGLE"),
];

impl Symbol {
    /// Its word in a file.
    #[must_use]
    pub fn word(self) -> &'static str {
        SYMBOLS.iter().find(|s| s.0 == self).map_or("NONE", |s| s.1)
    }

    fn of(word: &str) -> Option<Self> {
        SYMBOLS.iter().find(|s| s.1 == word).map(|s| s.0)
    }
}

/// The placeholder `id`; what of it does not read is listed in `skipped`, and it is refused
/// where it has no place.
pub(super) fn placeholder(
    ex: &Exchange,
    p42: &Reader<'_>,
    id: u64,
    left: &mut Budget,
    skipped: &mut Skips<'_>,
) -> Result<Placeholder, Skip> {
    // Styles and item, then role, line spacing, and the leader lines of the subtype.
    let e = ex.get(id).ok_or(Skip::Broken)?;
    let (own, of) = if e.is_complex() {
        let with = "ANNOTATION_PLACEHOLDER_OCCURRENCE_WITH_LEADER_LINE";
        (
            e.record("ANNOTATION_PLACEHOLDER_OCCURRENCE").unwrap_or(&[]),
            e.record(with).and_then(|p| p.first()),
        )
    } else {
        (e.params().get(3..).unwrap_or(&[]), e.params().get(5))
    };
    let set = styled(e)
        .1
        .and_then(|s| ex.get(s))
        .filter(|s| s.has("GEOMETRIC_SET"))
        .ok_or(Skip::Broken)?;
    let elements = elements(set, "GEOMETRIC_SET").unwrap_or(&[]);
    take(&mut left.entries, elements.len())?;
    let presents = text(name_of(set), left)?;
    let len = p42.units().len;
    let (mut at, mut extent, mut points) = (None, None, Vec::new());
    for item in elements {
        let Some((item, e)) = item.as_ref_id().and_then(|i| Some((i, ex.get(i)?))) else {
            skipped.push(broken(id));
            continue;
        };
        let read = match e.name() {
            "AXIS2_PLACEMENT_3D" => frame(p42, item).map(|f| at = at.or(Some(f))),
            "PLANAR_BOX" => boxed(ex, p42, item).map(|b| extent = extent.or(Some(b))),
            "CARTESIAN_POINT" => take(&mut left.points, 1).and_then(|()| {
                let p = p42.point(item).map_err(|_| Skip::Broken)?;
                points.push(point(p));
                Ok(())
            }),
            other => Err(Skip::Point(word(other))),
        };
        if let Err(why) = read {
            skipped.push(Skipped { entity: item, why });
        }
    }
    let role = match own.first().and_then(Param::as_enum) {
        Some("GPS_DATA") => Role::Gps,
        Some("ANNOTATION_TEXT") => Role::Text,
        _ => return Err(Skip::Broken),
    };
    let line_spacing = own
        .get(1)
        .and_then(measure)
        .map(|v| v * len)
        .filter(|v| v.is_finite() && *v > 0.0);
    let mut leaders = Vec::new();
    let lines = of.and_then(Param::as_list).unwrap_or(&[]);
    take(&mut left.entries, lines.len())?;
    for l in lines {
        let Some(l) = l.as_ref_id() else {
            skipped.push(broken(id));
            continue;
        };
        match leader(ex, len, l, &mut left.points) {
            Ok(l) => leaders.push(l),
            Err(why) => skipped.push(Skipped { entity: l, why }),
        }
    }
    Ok(Placeholder {
        entity: id,
        presents,
        role,
        at: at.ok_or(Skip::Placement)?,
        extent,
        line_spacing,
        points,
        leaders,
    })
}

const fn broken(entity: u64) -> Skipped {
    Skipped {
        entity,
        why: Skip::Broken,
    }
}

/// A measure's number, typed or not.
pub(crate) fn measure(p: &Param) -> Option<f64> {
    match p {
        Param::Typed { value, .. } => value.as_f64(),
        p => p.as_f64(),
    }
}

pub(crate) fn frame(p42: &Reader<'_>, id: u64) -> Result<Frame, Skip> {
    let p = p42.frame(id).map_err(|_| Skip::Placement)?;
    crate::geom::frame(&p).ok_or(Skip::Placement)
}

/// The `PLANAR_BOX` `id`: its corner's frame and its size.
pub(crate) fn boxed(ex: &Exchange, p42: &Reader<'_>, id: u64) -> Result<Extent, Skip> {
    let p = ex.get(id).ok_or(Skip::Broken)?.params();
    let size = |k: usize| {
        p.get(k)
            .and_then(measure)
            .map(|v| v * p42.units().len)
            .filter(|v| v.is_finite() && *v >= 0.0)
            .ok_or(Skip::Broken)
    };
    let size = [size(1)?, size(2)?];
    let at = p.get(3).and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
    Ok(Extent {
        at: frame(p42, at)?,
        size,
    })
}

fn leader(ex: &Exchange, len: f64, id: u64, left: &mut usize) -> Result<Leader, Skip> {
    let e = ex.get(id).ok_or(Skip::Broken)?;
    let p = e.params();
    let end = match e.name() {
        "ANNOTATION_TO_MODEL_LEADER_LINE" => LeaderEnd::Model,
        "ANNOTATION_TO_ANNOTATION_LEADER_LINE" => LeaderEnd::Annotation,
        "AUXILIARY_LEADER_LINE" => {
            LeaderEnd::Auxiliary(p.get(2).and_then(Param::as_ref_id).ok_or(Skip::Broken)?)
        }
        other => return Err(Skip::Point(word(other))),
    };
    let list = p.get(1).and_then(Param::as_list).ok_or(Skip::Broken)?;
    if list.is_empty() {
        return Err(Skip::Broken);
    }
    take(left, list.len())?;
    let points = list
        .iter()
        .map(|p| {
            let e = p
                .as_ref_id()
                .and_then(|p| ex.get(p))
                .filter(|e| matches!(e.name(), "APLL_POINT" | "APLL_POINT_WITH_SURFACE"))
                .ok_or(Skip::Broken)?;
            let p = e.params();
            let Some([x, y, z]) = p.get(1).and_then(Param::as_list) else {
                return Err(Skip::Broken);
            };
            let mm = |x: &Param| {
                x.as_f64()
                    .map(|x| x * len)
                    .filter(|x| x.is_finite())
                    .ok_or(Skip::Broken)
            };
            Ok(LeaderPoint {
                at: Point3::new(mm(x)?, mm(y)?, mm(z)?),
                symbol: p
                    .get(2)
                    .and_then(Param::as_enum)
                    .and_then(Symbol::of)
                    .ok_or(Skip::Broken)?,
                face: p.get(3).and_then(Param::as_ref_id),
            })
        })
        .collect::<Result<_, _>>()?;
    Ok(Leader {
        entity: id,
        end,
        points,
    })
}
