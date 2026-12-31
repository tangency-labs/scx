// Written for solidcorex. Apache-2.0.
//! A tapered extrusion with a straight foot (KC-4, SolidCraft's `extrude_tapered_between`
//! foot, `smlib_sweeps::extrude`'s foot branch): the walls stand straight for the foot's
//! height, then slope from the knee to the far end the taper gives from the base, so the end
//! cap is where the plain taper over the whole span puts it.
//!
//! As SolidCraft builds it: the prism of the foot ([`scx_make::extrude`]) and the tapered
//! extrusion from the knee ([`extrude`]) at the steeper angle `atan(d tan(a) / (d - f))`
//! (`d` the span's length, `f` the foot's, `a` the taper), united face to face across the
//! knee by one Boolean. Each face is traced through the union to its role.

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Mm, Warning, WarningKind};
use scx_brep::{Changes, Entity, FaceId, Operand, Origin, RegionId};
use scx_make::{Made, MakeError, Span};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_planar::{Region, SegmentRef};

use crate::extrude::touches;
use crate::{Taper, TaperError, extrude_joined};

/// The faces of a footed tapered extrusion, by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FootedFaces {
    /// The cap at the span's start, the region itself.
    pub start: FaceId,
    /// The caps at the span's end ([`crate::TaperFaces::ends`]).
    pub ends: Vec<FaceId>,
    /// The walls of each segment, `[loop][segment]` as [`crate::TaperFaces::walls`]: the
    /// foot's straight wall, then the sloping wall above the knee; for a segment held as several
    /// pieces, the one foot wall with each of its sloping walls.
    pub walls: Vec<Vec<Vec<[FaceId; 2]>>>,
    /// Each wall a corner rule inserted above the knee ([`crate::TaperFaces::corners`]).
    pub corners: Vec<(SegmentRef, FaceId)>,
    /// Each place the slope ends short of the span's end
    /// ([`crate::TaperFaces::warnings`]), its heights from the span's start.
    pub warnings: Vec<Warning>,
}

/// The places it ends short ([`scx_make::Record`]).
impl scx_make::Record for FootedFaces {
    fn warnings(&self) -> &[Warning] {
        &self.warnings
    }
}

/// Why no footed extrusion was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FootedError {
    /// The foot is not finite, or not more than the resolution above the start and below
    /// the end.
    Foot {
        /// The foot's height.
        foot: f64,
        /// The span's length.
        length: f64,
    },
    /// The foot's prism was not made.
    Prism(MakeError),
    /// The sloping part was not made.
    Slope(TaperError),
    /// The union across the knee was not made.
    Join(BooleanError),
    /// A face of a part has no single face in the union (the constructor's fault).
    Lost(Entity),
}

/// Extrudes `region` in `frame`'s `x, y` plane along `span` as [`crate::extrude`] does, its walls
/// first standing straight for `foot` from the start (module docs).
///
/// # Errors
///
/// [`FootedError::Foot`] for a foot not strictly inside the span by the resolution; the
/// parts' and the union's errors as [`FootedError::Prism`], [`FootedError::Slope`],
/// [`FootedError::Join`].
pub fn extrude_footed(
    region: &Region,
    frame: &Frame,
    span: Span,
    taper: Taper,
    foot: Length,
    cx: &mut Cx<'_>,
) -> Result<Made<FootedFaces>, FootedError> {
    extrude_footed_joined(region, &[], frame, span, taper, foot, cx)
}

/// [`extrude_footed`] with the region's segments known by the sides they were drawn as,
/// `joins` as [`extrude_joined`] reads them: the foot is [`scx_make::extrude_joined`]'s prism
/// and the slope [`extrude_joined`]'s, so a joined straight run has one foot wall and one
/// sloped wall.
///
/// # Errors
///
/// As [`extrude_footed`].
pub fn extrude_footed_joined(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    span: Span,
    taper: Taper,
    foot: Length,
    cx: &mut Cx<'_>,
) -> Result<Made<FootedFaces>, FootedError> {
    let zone = cx.doc.resolution().zone().mm();
    let (start, end) = (span.start.mm(), span.end.mm());
    let length = (end - start).abs();
    let f = foot.mm();
    if !(f.is_finite() && length.is_finite() && f > zone && length - f > zone) {
        return Err(FootedError::Foot { foot: f, length });
    }
    let way = if end > start { 1.0 } else { -1.0 };
    let knee = Length::from_mm(start + way * f);
    let prism = scx_make::extrude_joined(region, joins, frame, Span::new(span.start, knee), cx)
        .map_err(FootedError::Prism)?;
    // the far end where the taper over the whole span puts it (SolidCraft's `lean`)
    let angle = fmath::atan(length * fmath::tan(taper.angle) / (length - f));
    let slope = extrude_joined(
        region,
        joins,
        frame,
        Span::new(knee, span.end),
        Taper::new(angle, taper.corner),
        cx,
    )
    .map_err(FootedError::Slope)?;
    let done =
        boolean(&prism.body, &slope.body, BooleanOp::Union, cx).map_err(FootedError::Join)?;
    let low = |g: FaceId| traced(&done.changes, g, Operand::from_raw(0), true);
    let high = |g: FaceId| traced(&done.changes, g, Operand::from_raw(1), false);
    let walls = prism
        .faces
        .walls
        .iter()
        .zip(&slope.faces.walls)
        .map(|(a, b)| {
            a.iter()
                .zip(b)
                .map(|(&a, b)| b.iter().map(|&b| Ok([low(a)?, high(b)?])).collect())
                .collect::<Result<Vec<_>, FootedError>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    let pinches = |w: &Warning| matches!(w.kind, WarningKind::Pinched { .. });
    let touched = slope.faces.warnings.iter().any(pinches);
    let touched = touched.then(|| touches(&done.body));
    let faces = FootedFaces {
        start: low(prism.faces.start)?,
        ends: slope
            .faces
            .ends
            .iter()
            .map(|&g| high(g))
            .collect::<Result<_, _>>()?,
        walls,
        corners: slope
            .faces
            .corners
            .iter()
            .map(|&(s, g)| Ok((s, high(g)?)))
            .collect::<Result<_, FootedError>>()?,
        warnings: slope
            .faces
            .warnings
            .iter()
            // a touch is read from the whole body: the foot may join it
            .filter(|w| !pinches(w))
            .map(|&w| from_start(w, f, &done.changes))
            .chain(touched.into_iter().flatten())
            .collect(),
    };
    Ok(Made {
        body: done.body,
        faces,
    })
}

/// The slope's warning `w` as the whole's: its heights from the span's start, `foot` below
/// the knee, and its vertex by the union's id (the body as a whole where it has no one
/// vertex there).
fn from_start(w: Warning, foot: f64, changes: &Changes) -> Warning {
    let up = |h: Mm| Mm::new(foot + h.mm());
    let kind = match w.kind {
        WarningKind::EndedShort {
            at,
            reached,
            asked,
            lost,
            what,
        } => WarningKind::EndedShort {
            at,
            reached: reached.map(up),
            asked: up(asked),
            lost,
            what,
        },
        WarningKind::FaceUsedUp {
            at,
            after,
            clear,
            others,
        } => WarningKind::FaceUsedUp {
            at,
            after: after.map(up),
            clear,
            others,
        },
        kind => kind,
    };
    let was = Origin::Operand(Operand::from_raw(1), w.entity);
    let entity = changes
        .vertices
        .created
        .iter()
        .find(|(_, o)| o.as_slice().contains(&was))
        .map_or(Entity::Region(RegionId::OUTSIDE), |&(v, _)| {
            Entity::Vertex(v)
        });
    Warning { entity, kind }
}

/// Face `f` of `operand` in the union: itself where the Boolean edited that operand in place
/// (`edited`) and kept it, else the one face made from it.
fn traced(
    changes: &Changes,
    f: FaceId,
    operand: Operand,
    edited: bool,
) -> Result<FaceId, FootedError> {
    let faces = &changes.faces;
    let gone = faces.removed.contains(&f) || faces.split.iter().any(|s| s.from == f);
    if edited && !gone {
        return Ok(f);
    }
    let mut made = faces.created.iter().filter(|(_, o)| {
        o.as_slice().iter().any(|o| match *o {
            Origin::Operand(op, Entity::Face(g)) => op == operand && g == f,
            Origin::Face(g) => edited && g == f,
            _ => false,
        })
    });
    match (made.next(), made.next()) {
        (Some(&(g, _)), None) => Ok(g),
        _ => Err(FootedError::Lost(Entity::Face(f))),
    }
}
