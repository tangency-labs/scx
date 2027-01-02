// Written for solidcorex. Apache-2.0.
//! What another blend of the same call takes under a boss whose stock is put back (issue #4102, row `PF13372`).
//!
//! With `D` the part without its bosses, `R` the part blended and `C` the column under a boss's foot, the stock put
//! back is the piece of `(D ∩ C) \ R` that holds the foot. It may hold what the blends of the support's own edges
//! take, and nothing that only another blend takes. No box tells that: a small boss on the corner of a turned block
//! has its whole column in what the upright edge's round takes, and that round's face lies clear of it.
//!
//! It is told by the faces of `R` the piece lies against. Where a column leaves what the support's own blends take,
//! it does so on their faces, on the part's outside, or on a face of the part that the blend laid open, such as the
//! side of a taller block the picked edge runs into, or on a flat the blend closes its own cut with. In what
//! another blend takes it comes to that blend's face, or it too ends on a face of the part laid open, as a pillar on the wider foot of a block does. So:
//!
//! * against the face of another blend, that blend is in the way;
//! * against any other face of `R` below the support, the faces do not tell whose stock it is: the part is blended
//!   once more by the support's own blends alone, and the piece may have nothing in common with that body.
//!   What they have in common says that some other blend takes it, not which: every picked edge that was left
//!   out is named ([`KeepError::OneOfRounds`]). They are read off the asks and not off the made faces: a round
//!   wrapped round another keeps the arc it rounds, an edge of a body between that the caller never had. Where there is no such body, or the two are not compared, nothing is known of
//!   any of them, and the refusal carries what failed ([`KeepError::RoundsNotTold`]);
//! * against neither, it is the boss's.

use super::{
    BTreeSet, BlendAsk, Brep, Changes, Entity, FaceId, InsertError, KeepError, MadeFace, Origin,
    Point3, Surface, Vec3, Walk, paid_box, solids,
};
use scx_brep::{EdgeId, RegionId};

/// How far a plane's normal may lean from the support's and still be taken for its plane: rounding, no more.
const TILT: f64 = 1e-12;

/// The faces a call's blends made, by whether they are of the blends on a boss's own support.
pub(super) struct Near {
    /// The picked edges whose blends roll on the boss's support.
    edges: BTreeSet<EdgeId>,
    /// The faces of those, and of the corners at their ends.
    own: BTreeSet<FaceId>,
    /// The faces of all other blends and corners.
    pub(super) others: BTreeSet<FaceId>,
    /// All other picked edges.
    rest: BTreeSet<EdgeId>,
}

/// What a boss's piece lies against ([`Near::met`]).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(super) struct Met {
    /// The first face of another blend.
    pub(super) other: Option<FaceId>,
    /// Whether a face that is of no blend and no corner, and is not told to lie above the support, is there.
    pub(super) part: bool,
}

impl Near {
    /// Reads the edges the `asks` pick on `body`, the faces `made` of them and its `corners`: a blend is the
    /// support's own where its edge `rolls` on it.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(super) fn of(
        body: &Brep,
        asks: &[BlendAsk],
        (made, corners): (&[MadeFace], &[crate::MadeCorner]),
        rolls: impl Fn(EdgeId) -> bool,
        walk: &mut Walk<'_>,
    ) -> Result<Self, InsertError> {
        let (mut own, mut others) = (BTreeSet::new(), BTreeSet::new());
        let (mut edges, mut rest) = (BTreeSet::new(), BTreeSet::new());
        let read = |e: EdgeId, walk: &mut Walk<'_>| {
            walk.steps(1 + body.edge(e).map_or(0, |e| e.fins().count()))
        };
        for ask in asks {
            walk.step()?;
            for &e in &ask.edges {
                read(e, walk)?;
                let of = if rolls(e) { &mut edges } else { &mut rest };
                of.insert(e);
            }
        }
        let mut ends = BTreeSet::new();
        for m in made {
            read(m.edge, walk)?;
            let edge = body.edge(m.edge);
            if rolls(m.edge) {
                own.insert(m.face);
                ends.extend(edge.into_iter().flat_map(scx_brep::Edge::ends));
            } else {
                others.insert(m.face);
            }
        }
        for c in corners {
            walk.steps(1 + c.faces.len())?;
            let of = if ends.contains(&c.vertex) {
                &mut own
            } else {
                &mut others
            };
            of.extend(c.faces.iter().copied());
        }
        // a face that both name is the support's own, whichever is listed first
        walk.steps(others.len())?;
        others.retain(|f| !own.contains(f));
        Ok(Self {
            edges,
            own,
            others,
            rest,
        })
    }

    /// What the solids of `past` that are `kept` lie against. `past` is what a Boolean made of the column and, its
    /// second operand, the blended part, `c` its changes. The support's plane goes through `o` square to `up`.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(super) fn met(
        &self,
        past: &Brep,
        c: &Changes,
        kept: impl Fn(RegionId) -> bool,
        (o, up): (Point3, Vec3),
        walk: &mut Walk<'_>,
    ) -> Result<Met, InsertError> {
        let mut met = Met::default();
        if self.others.is_empty() {
            return Ok(met);
        }
        let zone = past.resolution().zone().mm();
        // what is left of the support, in one piece or more: its box is grown, and would reach below it. A net
        // lies within the hull of its poles
        let level = |p: Point3| (p - o).dot(up).abs() <= zone;
        let in_support = |face: scx_brep::Face<'_>, walk: &mut Walk<'_>| match face.surface() {
            Surface::Plane(p) => {
                let n: Vec3 = p.frame().z().into();
                Ok::<_, InsertError>(level(p.frame().origin()) && n.cross(up).length() <= TILT)
            }
            Surface::Nurbs(n) => {
                let poles = n.points().points();
                walk.steps(poles.len())?;
                Ok(poles.iter().all(|&p| level(Point3::from(p))))
            }
            _ => Ok(false),
        };
        let mut look = |f: FaceId, g: FaceId, walk: &mut Walk<'_>| -> Result<(), InsertError> {
            if self.own.contains(&g) {
                return Ok(());
            }
            let Some(face) = past.face(f) else {
                return Ok(());
            };
            if !solids(face).any(&kept) {
                return Ok(());
            }
            if self.others.contains(&g) {
                met.other = Some(met.other.map_or(g, |least| least.min(g)));
            } else if !met.part && !in_support(face, walk)? {
                // a box holds all of a face, a curved one's lowest place too
                let low = paid_box(face, true, walk)?;
                met.part = low.is_none_or(|b| {
                    (b.corners().into_iter()).any(|corner| (corner - o).dot(up) < -zone)
                });
            }
            Ok(())
        };
        let made = (c.faces.created.iter()).map(|(f, from)| (*f, from.as_slice()));
        let merged = (c.faces.merged.iter()).map(|m| (m.survivor, m.taken.as_slice()));
        for (f, from) in made.chain(merged) {
            walk.steps(1 + from.len())?;
            for g in from {
                if let Origin::Operand(op, Entity::Face(g)) = *g
                    && op.raw() == 1
                {
                    look(f, g, walk)?;
                }
            }
        }
        for one in &c.faces.coincident {
            walk.step()?;
            if one.operand.raw() == 1 {
                look(one.onto, one.entity, walk)?;
            }
        }
        Ok(met)
    }

    /// The refusals of a boss on `support` whose piece is not told by the faces it lies against.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(super) fn among(&self, support: FaceId, walk: &mut Walk<'_>) -> Result<Among, InsertError> {
        walk.steps(self.rest.len())?;
        Ok(Among {
            support,
            edges: self.rest.iter().copied().collect(),
        })
    }

    /// `asks` with the picked edges of the support's own blends alone, and the place of each in `asks`.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    pub(super) fn own_asks(
        &self,
        asks: &[BlendAsk],
        walk: &mut Walk<'_>,
    ) -> Result<(Vec<BlendAsk>, Vec<usize>), InsertError> {
        let (mut own, mut places) = (Vec::new(), Vec::new());
        for (place, ask) in asks.iter().enumerate() {
            walk.steps(1 + ask.edges.len())?;
            let edges: Vec<EdgeId> = (ask.edges.iter().copied())
                .filter(|e| self.edges.contains(e))
                .collect();
            if !edges.is_empty() {
                own.push(BlendAsk {
                    edges,
                    size: ask.size.clone(),
                    section: ask.section,
                });
                places.push(place);
            }
        }
        Ok((own, places))
    }
}

/// The other blends of a call, any of which may be in a boss's way ([`Near::among`]).
pub(super) struct Among {
    /// The face the boss stands on.
    support: FaceId,
    /// Their picked edges, least first.
    edges: Vec<EdgeId>,
}

impl Among {
    /// The piece has stock in common with the part blended by the support's own blends alone.
    pub(super) fn taken(self) -> InsertError {
        let Self { support, edges } = self;
        InsertError::Kept {
            face: support,
            cause: KeepError::OneOfRounds { support, edges },
        }
    }

    /// The piece was not compared with that body: `why`. A spent budget and a stop stay what they are.
    pub(super) fn not_told(self, why: InsertError) -> InsertError {
        if crate::carry_on::stops(why.kind()) {
            return why;
        }
        let Self { support, edges } = self;
        InsertError::Kept {
            face: support,
            cause: KeepError::RoundsNotTold {
                support,
                edges,
                why: Box::new(why),
            },
        }
    }
}
