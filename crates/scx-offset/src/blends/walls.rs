// Written for solidcorex. Apache-2.0.
//! The two walls a round rolls on, each of one face or of several (row `PF10106`).
//!
//! A face of a body can be drawn as two, by a split nothing in its shape tells of. The round beside
//! it is the same round, so it is read, taken off and made again as beside the whole face, and the
//! split stays in the body. Faces along a round are one wall where they share an edge and are
//! proved to go on across it ([`goes_on`]), stored as nets or not. Pieces that meet nowhere (a slot
//! between them) are no one wall.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, Face, FaceId, Use};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, net_on_plane, same_surface};

use super::{BlendWhy, OffsetError, unsupported};

/// The plane of a flat face, and `None` for one not proved to lie in one within `zone`.
fn plane(face: Face<'_>, zone: f64) -> Option<(Point3, Vec3)> {
    match face.surface() {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        net @ Surface::Nurbs(_) => {
            let over = face.uv_box()?;
            let at = Point2::new(over.x_interval().mid(), over.y_interval().mid());
            let own = (
                net.point(at),
                net.normal(at, [Approach::Above; 2])?.as_vec(),
            );
            lies_on(face, own, zone).then_some(own)
        }
        _ => None,
    }
}

/// Whether the net `face` is proved within `zone` of the plane.
fn lies_on(face: Face<'_>, plane: (Point3, Vec3), zone: f64) -> bool {
    face.uv_box().is_some_and(|b| {
        let (u, v) = (b.x_interval(), b.y_interval());
        let over = [Ivl::new(u.min(), u.max()), Ivl::new(v.min(), v.max())];
        net_on_plane(face.surface(), over, plane, zone)
    })
}

/// The edges the faces `a` and `b` share.
fn shared(body: &Brep, a: FaceId, b: FaceId) -> Vec<EdgeId> {
    body.face(a)
        .into_iter()
        .flat_map(|f| f.uses().map(Use::edge).collect::<Vec<_>>())
        .filter(|e| e.fins().any(|n| n.face == b))
        .map(Edge::id)
        .collect()
}

/// Whether the faces `a` and `b` share an edge and are proved one wall across it: two flats that lie
/// in one plane within the zone; else one surface, or two proved tangent all along the edge
/// ([`crate::standing::tangent`]: an enclosure of their normals, not samples).
fn goes_on(body: &Brep, a: FaceId, b: FaceId, cx: &mut Cx<'_>) -> Result<bool, OffsetError> {
    let (Some(f), Some(g)) = (body.face(a), body.face(b)) else {
        return Ok(false);
    };
    let edges = shared(body, a, b);
    if edges.is_empty() {
        return Ok(false);
    }
    let over = f.bounding_box().zip(g.bounding_box());
    if over.is_some_and(|(a, b)| {
        same_surface(f.surface(), g.surface(), &a.union(b), body.resolution())
    }) {
        return Ok(true);
    }
    let zone = body.resolution().zone().mm();
    if let (Some(p), Some(q)) = (plane(f, zone), plane(g, zone)) {
        // (two plane faces were compared above)
        return Ok(match (f.surface(), g.surface()) {
            (_, Surface::Nurbs(_)) => lies_on(g, p, zone),
            (Surface::Nurbs(_), _) => lies_on(f, q, zone),
            _ => false,
        });
    }
    for e in edges {
        if !crate::standing::tangent(body, e, cx)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `faces` in groups of those that `joined` joins, one with another.
fn grouped<E>(
    faces: &BTreeSet<FaceId>,
    mut joined: impl FnMut(FaceId, FaceId) -> Result<bool, E>,
) -> Result<Vec<BTreeSet<FaceId>>, E> {
    let mut groups: Vec<BTreeSet<FaceId>> = Vec::new();
    for &g in faces {
        let mut own = BTreeSet::from([g]);
        let mut apart = Vec::new();
        for group in groups {
            let mut on = false;
            for &h in &group {
                on = joined(g, h)?;
                if on {
                    break;
                }
            }
            if on {
                own.extend(group);
            } else {
                apart.push(group);
            }
        }
        apart.push(own);
        groups = apart;
    }
    Ok(groups)
}

/// The faces of each of a round's two walls; neither is empty.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Walls {
    /// One face of each, its lowest.
    first: [FaceId; 2],
    all: [BTreeSet<FaceId>; 2],
}

impl From<[FaceId; 2]> for Walls {
    fn from(first: [FaceId; 2]) -> Self {
        Self {
            first,
            all: first.map(|f| BTreeSet::from([f])),
        }
    }
}

impl Walls {
    /// The walls of these faces; `None` where one has none.
    pub(super) fn new(all: [BTreeSet<FaceId>; 2]) -> Option<Self> {
        let [a, b] = &all;
        let first = [*a.first()?, *b.first()?];
        Some(Self { first, all })
    }

    /// The walls of the round `f` that the faces `along` it make up.
    ///
    /// **Cost.** Two faces are read as they are. More take a proof for each two that share an edge.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::Supports`] where they are not two walls; [`OffsetError::Stopped`] and
    /// [`OffsetError::Exhausted`].
    pub(super) fn of(
        body: &Brep,
        f: FaceId,
        along: &BTreeSet<FaceId>,
        cx: &mut Cx<'_>,
    ) -> Result<Self, OffsetError> {
        let walls = grouped(along, |g, h| {
            // (two faces can only be the two walls)
            Ok(along.len() > 2 && goes_on(body, g, h, cx)?)
        })?;
        <[BTreeSet<FaceId>; 2]>::try_from(walls)
            .ok()
            .and_then(Self::new)
            .ok_or_else(|| unsupported(f, BlendWhy::Supports))
    }

    /// The walls of these faces, those of each known to lie on one surface: `None` where one is not
    /// joined edge to edge, or a face is of both.
    pub(super) fn on_surfaces(body: &Brep, all: [BTreeSet<FaceId>; 2]) -> Option<Self> {
        let one = |w: &BTreeSet<FaceId>| {
            let joined = |g, h| Ok::<_, ()>(!shared(body, g, h).is_empty());
            grouped(w, joined).is_ok_and(|groups| groups.len() == 1)
        };
        let [a, b] = &all;
        (a.is_disjoint(b) && all.iter().all(one))
            .then(|| Self::new(all))
            .flatten()
    }

    /// The two faces, where each wall is one.
    pub(crate) fn pair(&self) -> Option<[FaceId; 2]> {
        self.all.iter().all(|w| w.len() == 1).then_some(self.first)
    }

    /// One face of each wall, for what every piece of it tells alike.
    pub(crate) const fn first(&self) -> [FaceId; 2] {
        self.first
    }

    /// The faces of each wall.
    pub(super) const fn each(&self) -> &[BTreeSet<FaceId>; 2] {
        &self.all
    }

    /// Every face of both.
    pub(crate) fn faces(&self) -> impl Iterator<Item = FaceId> + '_ {
        self.all.iter().flatten().copied()
    }

    pub(super) fn contains(&self, f: FaceId) -> bool {
        self.side(f).is_some()
    }

    /// The wall `f` is of.
    pub(super) fn side(&self, f: FaceId) -> Option<usize> {
        self.all.iter().position(|w| w.contains(&f))
    }

    /// Whether these are the walls `o`, in either order.
    pub(super) fn same(&self, o: &Self) -> bool {
        let ([a, b], [c, d]) = (&self.all, &o.all);
        (a == c && b == d) || (a == d && b == c)
    }

    /// Whether every face of these is one of `o`'s.
    pub(super) fn within(&self, o: &Self) -> bool {
        self.faces().all(|f| o.contains(f))
    }

    /// Whether the faces of each wall are asked alike, or none of them is: a wall moved in part
    /// is no wall of the round any more.
    pub(super) fn asked_alike(&self, asked: &BTreeMap<FaceId, Length>) -> bool {
        self.all.iter().all(|w| {
            let mut by = w.iter().map(|f| asked.get(f).map(|d| d.mm()));
            let first = by.next();
            by.all(|d| Some(d) == first)
        })
    }
}
