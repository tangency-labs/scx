// Written for solidcorex. Apache-2.0.
//! The polylines and points of tessellated curve sets, edges, point sets and vertices. Their
//! indices name points of the coordinates list itself.

use scx_p21::{Exchange, Instance, Param};

use super::facets::coordinates;
use super::pieces::{Form, Piece};
use super::soup::{TessellatedCurve, TessellatedMesh, TessellatedPoints};
use super::{Malformed, TessellatedError, index};

/// A curve set, edge, point set or vertex as the file writes it.
pub(super) struct Lines<'a> {
    /// The `COORDINATES_LIST` and how many points it has.
    pub(super) list: u64,
    listed: usize,
    link: Option<u64>,
    /// The fewest points a run has: 2 of a polyline, 1 of a point set.
    fewest: usize,
    /// The runs: lists of indices, or one such list.
    many: &'a [Param],
    one: Option<&'a [Param]>,
}

impl<'a> Lines<'a> {
    /// Item `id`, `e`, of form `form`; `None` where that is none of these.
    pub(super) fn of(
        ex: &Exchange,
        id: u64,
        e: &'a Instance,
        form: Form,
    ) -> Option<Result<Self, TessellatedError>> {
        let (at, fewest) = match form {
            Form::Curves => (1, 2),
            Form::Points => (1, 1),
            Form::Edge => (2, 2),
            Form::Vertex => (2, 1),
            _ => return None,
        };
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        let p = form.attributes(e);
        let read = || {
            let list = p
                .get(0)
                .and_then(Param::as_ref_id)
                .ok_or_else(|| bad(Malformed::Coordinates))?;
            let listed = coordinates(ex, list)
                .ok_or_else(|| bad(Malformed::Coordinates))??
                .len();
            let given = p.get(at).ok_or_else(|| bad(Malformed::List))?;
            let whole = if form == Form::Vertex {
                core::slice::from_ref(given)
            } else {
                given.as_list().ok_or_else(|| bad(Malformed::List))?
            };
            let (many, one) = match form {
                Form::Curves => (whole, None),
                _ => (&[][..], Some(whole)),
            };
            Ok(Self {
                list,
                listed,
                link: form.link(e),
                fewest,
                many,
                one,
            })
        };
        Some(read())
    }

    /// Each run of indices, `None` where one is no list.
    fn runs(&self) -> impl Iterator<Item = Option<&'a [Param]>> {
        self.many
            .iter()
            .map(Param::as_list)
            .chain(self.one.map(Some))
    }

    /// How many indices the runs have, each checked.
    pub(super) fn check(&self) -> Result<usize, Malformed> {
        let mut corners = 0_usize;
        for run in self.runs() {
            let run = run
                .filter(|run| run.len() >= self.fewest)
                .ok_or(Malformed::Run)?;
            if run.iter().any(|i| index(i, self.listed).is_none()) {
                return Err(Malformed::Index);
            }
            corners += run.len();
        }
        if corners == 0 {
            return Err(Malformed::Run);
        }
        Ok(corners)
    }

    /// Adds the runs of `piece` to `mesh`; `at` gives the place in it of a point of the list.
    pub(super) fn fill(
        &self,
        piece: &Piece,
        mesh: &mut TessellatedMesh,
        mut at: impl FnMut(&mut TessellatedMesh, usize) -> Option<u32>,
    ) -> Option<()> {
        for run in self.runs() {
            let places = run?
                .iter()
                .map(|i| at(mesh, index(i, self.listed)?))
                .collect::<Option<Vec<u32>>>()?;
            let (entity, within, link) = (piece.id, piece.within, self.link);
            if self.fewest == 2 {
                mesh.curves.push(TessellatedCurve {
                    entity,
                    within,
                    link,
                    points: places,
                });
            } else {
                mesh.points.push(TessellatedPoints {
                    entity,
                    within,
                    link,
                    points: places,
                    normals: Vec::new(),
                    colours: Vec::new(),
                    intensities: Vec::new(),
                });
            }
        }
        Some(())
    }
}
